"""FASTQ validation and dataset-level quality-control statistics."""

from collections import Counter
from dataclasses import dataclass
from statistics import median
from typing import Iterator

from . import summarize


def fastq_records(source: str) -> Iterator[tuple[str, str, str]]:
    """Yield validated FASTQ names, normalized sequences and Phred+33 strings."""
    lines = source.split("\n")
    if lines[-1] == "":
        lines.pop()
    if not lines:
        raise ValueError("No FASTQ records found")
    for start in range(0, len(lines), 4):
        record = lines[start:start + 4]
        if len(record) != 4:
            raise ValueError(f"Line {start + 1}: incomplete FASTQ record")
        header, sequence, separator, scores = record
        name = header[1:].strip()
        if not header.startswith("@") or not name:
            raise ValueError(f"Line {start + 1}: expected a named @ header")
        if not sequence or any(base not in "ACGTNacgtn" for base in sequence):
            raise ValueError(f"Line {start + 2}: expected one line of A, C, G, T or N")
        if not separator.startswith("+") or separator[1:].strip() not in ("", name):
            raise ValueError(f"Line {start + 3}: expected + or + followed by the header name")
        if len(scores) != len(sequence) or any(not 33 <= ord(score) <= 126 for score in scores):
            raise ValueError(f"Line {start + 4}: expected one Phred+33 score per base")
        yield name, sequence.upper(), scores


def fastq_reports(source: str) -> Iterator[dict]:
    for name, sequence, scores in fastq_records(source):
        report = summarize(name, sequence)
        report["mean_phred"] = (sum(map(ord, scores)) - 33 * len(scores)) / len(scores)
        report["q30_bases"] = sum(ord(score) - 33 >= 30 for score in scores)
        report["q30_percent"] = 100 * report["q30_bases"] / len(scores)
        yield report


@dataclass
class CycleCounts:
    depth: int = 0
    phred_sum: int = 0
    q20: int = 0
    q30: int = 0
    unknown: int = 0


def cycle_quality(source: str) -> list[dict]:
    """Summarize quality by one-based read position across validated FASTQ records."""
    cycles: list[CycleCounts] = []
    for _, sequence, scores in fastq_records(source):
        cycles.extend(CycleCounts() for _ in range(len(cycles), len(scores)))
        for index, (base, score) in enumerate(zip(sequence, scores, strict=True)):
            cycle = cycles[index]
            phred = ord(score) - 33
            cycle.depth += 1
            cycle.phred_sum += phred
            cycle.q20 += phred >= 20
            cycle.q30 += phred >= 30
            cycle.unknown += base == "N"
    return [
        {
            "cycle": position,
            "reads": counts.depth,
            "mean_phred": counts.phred_sum / counts.depth,
            "q20_percent": 100 * counts.q20 / counts.depth,
            "q30_percent": 100 * counts.q30 / counts.depth,
            "unknown_percent": 100 * counts.unknown / counts.depth,
        }
        for position, counts in enumerate(cycles, start=1)
    ]


def dataset_summary(reports: list[dict]) -> dict:
    """Aggregate counts, base-weighted percentages and length statistics."""
    lengths = sorted((report["length"] for report in reports), reverse=True)
    total = sum(lengths)
    bases: Counter = Counter()
    for report in reports:
        bases.update(report["bases"])
    called = total - bases["N"]
    cumulative = 0
    for n50 in lengths:
        cumulative += n50
        if cumulative * 2 >= total:
            break
    summary = {
        "records": len(lengths),
        "total_bases": total,
        "min_length": lengths[-1],
        "max_length": lengths[0],
        "mean_length": total / len(lengths),
        "median_length": median(lengths),
        "n50": n50,
        "bases": dict(bases),
        "gc_percent": 100 * (bases["G"] + bases["C"]) / called if called else None,
        "unknown_percent": 100 * bases["N"] / total,
    }
    if "q30_bases" in reports[0]:
        q30 = sum(report["q30_bases"] for report in reports)
        summary["q30_bases"] = q30
        summary["q30_percent"] = 100 * q30 / total
    return summary
