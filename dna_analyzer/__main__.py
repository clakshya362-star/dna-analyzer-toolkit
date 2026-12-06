"""Command-line entry point for DNA Analyzer."""

import argparse
import csv
import gzip
import json
from pathlib import Path
import sys
from zlib import error as ZlibError

from . import __version__, parse_sequences, summarize
from .paired import validate_pairs
from .quality import cycle_quality, dataset_summary, fastq_reports
from .report import render_html, sort_records


def read_source(path: Path) -> str:
    if path == Path("-"):
        return sys.stdin.buffer.read().decode("utf-8-sig")
    if path.suffix.lower() == ".gz":
        with gzip.open(path, "rt", encoding="utf-8-sig") as stream:
            return stream.read()
    return path.read_text(encoding="utf-8-sig")


def analyze_file(path: Path, require_fastq: bool) -> list[dict]:
    source = read_source(path)
    if require_fastq or source.startswith("@"):
        return list(fastq_reports(source.replace("\r\n", "\n")))
    return [summarize(name, sequence) for name, sequence in parse_sequences(source)]


def write_csv(rows: list[dict], delimiter: str = ",") -> None:
    flattened = []
    for row in rows:
        cells = row.copy()
        name = cells.get("name", "")
        if name.lstrip().startswith(("=", "+", "-", "@")):
            cells["name"] = "'" + name
        bases = cells.pop("bases", {})
        cells.update(bases)
        flattened.append(cells)
    columns = list(dict.fromkeys(key for row in flattened for key in row))
    writer = csv.DictWriter(sys.stdout, fieldnames=columns,
                            delimiter=delimiter, lineterminator="\n")
    writer.writeheader()
    writer.writerows(flattened)


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze DNA sequence composition and read quality.")
    parser.add_argument("--version", action="version", version=f"dna-analyzer {__version__}")
    parser.add_argument("file", type=Path, help="plain text, FASTA or FASTQ, optionally gzip-compressed, or - for stdin")
    views = parser.add_mutually_exclusive_group()
    views.add_argument("--summary", action="store_true", help="report dataset totals and length statistics")
    views.add_argument("--cycles", action="store_true", help="report FASTQ quality by read position")
    views.add_argument("--compare", type=Path, nargs="+", metavar="FILE",
                       help="summarize the input alongside additional files")
    views.add_argument("--paired-with", type=Path, metavar="R2",
                       help="validate that the input R1 and R2 FASTQ files are synchronized")
    formatting = parser.add_mutually_exclusive_group()
    formatting.add_argument("--json", dest="format", action="store_const", const="json", help="emit JSON")
    formatting.add_argument("--csv", dest="format", action="store_const", const="csv", help="emit CSV")
    formatting.add_argument("--html", type=Path, metavar="FILE", help="create a standalone HTML report")
    formatting.add_argument("--validate-only", dest="format", action="store_const",
                            const="validate", help="check input and print the number of valid records")
    parser.add_argument("--sort", choices=("name", "length", "gc"), help="sort records by name or descending metric")
    parser.add_argument("--fastq", action="store_true", help="require four-line Phred+33 FASTQ input")
    args = parser.parse_args()
    if args.summary and args.html:
        parser.error("--html already includes both the summary and the record table")
    if args.summary and args.format == "validate":
        parser.error("--summary cannot be combined with --validate-only")
    if args.cycles and (args.html or args.format == "validate" or args.sort):
        parser.error("--cycles supports text, JSON, or CSV in cycle order")
    if args.compare and (args.html or args.format == "validate" or args.sort):
        parser.error("--compare supports text, JSON, or CSV in input order")
    if args.paired_with:
        if args.html or args.format == "validate" or args.sort:
            parser.error("--paired-with supports text, JSON, or CSV")
        if args.file == args.paired_with:
            parser.error("paired-end validation requires two distinct inputs")
        try:
            pair_summary = validate_pairs(
                read_source(args.file).replace("\r\n", "\n"),
                read_source(args.paired_with).replace("\r\n", "\n"),
            )
        except (OSError, ValueError, EOFError, ZlibError) as error:
            parser.error(str(error))
        if args.format == "json":
            print(json.dumps(pair_summary, indent=2))
        else:
            write_csv([pair_summary], delimiter="," if args.format == "csv" else "\t")
        return
    if args.compare:
        paths = [args.file, *args.compare]
        if paths.count(Path("-")) > 1:
            parser.error("standard input can appear only once in a comparison")
        comparison = []
        for path in paths:
            try:
                file_summary = dataset_summary(analyze_file(path, args.fastq))
                comparison.append({"name": str(path), **file_summary})
            except (OSError, ValueError, EOFError, ZlibError) as error:
                parser.error(f"{path}: {error}")
        if args.format == "json":
            print(json.dumps(comparison, indent=2))
        else:
            write_csv(comparison, delimiter="," if args.format == "csv" else "\t")
        return
    try:
        if args.cycles:
            reports = cycle_quality(read_source(args.file).replace("\r\n", "\n"))
        else:
            reports = analyze_file(args.file, args.fastq)
    except (OSError, ValueError, EOFError, ZlibError) as error:
        parser.error(str(error))

    if args.format == "validate":
        print(f"Valid records: {len(reports)}")
        return

    if args.sort:
        sort_records(reports, args.sort)
    if args.html:
        try:
            report = render_html(reports)
            with args.html.open("x", encoding="utf-8") as output:
                output.write(report)
        except OSError as error:
            parser.error(str(error))
        return

    summary = dataset_summary(reports) if args.summary else None
    if args.format == "json":
        print(json.dumps(summary if args.summary else reports, indent=2))
        return
    if args.format == "csv":
        write_csv([summary] if summary is not None else reports)
        return
    if args.cycles:
        write_csv(reports, delimiter="\t")
        return
    if summary is not None:
        for label, value in summary.items():
            if label == "bases":
                value = "  ".join(f"{base}={count}" for base, count in value.items())
            elif isinstance(value, float):
                value = f"{value:.2f}" + ("%" if label.endswith("_percent") else "")
            print(f"{label}\t{'n/a' if value is None else value}")
        return

    for report in reports:
        counts = "  ".join(f"{base}={count}" for base, count in report["bases"].items())
        gc = report["gc_percent"]
        formatted_gc = "n/a" if gc is None else f"{gc:.2f}%"
        quality = ""
        if "mean_phred" in report:
            quality = f"  mean Phred={report['mean_phred']:.2f}  Q30={report['q30_percent']:.2f}%"
        print(f"{report['name']}  length={report['length']}  {counts}  GC={formatted_gc}{quality}")


if __name__ == "__main__":
    main()
