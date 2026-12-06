# DNA Analyzer

DNA Analyzer is a Python command-line toolkit for sequence quality control. It supports plain-text DNA, FASTA, and FASTQ, with per-record metrics and dataset summaries in text, JSON, or CSV. It uses the Python standard library and includes synthetic FASTA and FASTQ examples.

## Run

Use Python 3.10 or newer and run these commands from the project folder.

```powershell
python -X utf8 -m dna_analyzer examples/sample.fasta
python -X utf8 -m dna_analyzer examples/sample.fasta --json
python -X utf8 -m dna_analyzer examples/sample.fastq --summary
python -X utf8 -m dna_analyzer examples/sample.fastq --csv > reads.csv
python -X utf8 -m dna_analyzer examples/sample.fasta --sort length --html quality-report.html
python -X utf8 -m dna_analyzer examples/sample.fastq --validate-only
python -X utf8 -m dna_analyzer examples/sample.fastq --cycles --csv > cycles.csv
python -X utf8 -m dna_analyzer examples/sample.fasta --compare examples/sample.fastq --csv > comparison.csv
python -X utf8 -m dna_analyzer --help
```

To install the CLI into your Python environment, run `python -m pip install .` from the project folder. Then run `dna-analyzer --version` or use `dna-analyzer` in place of `python -m dna_analyzer`. The installed package requires no runtime dependencies.

`--validate-only` checks every record and prints the count if the input is valid.

`--cycles` summarizes FASTQ reads by one-based position. It reports the number of reads reaching each position, mean Phred, Q20 and Q30 percentages, and unknown-base percentage. Each percentage uses only reads that reach that position, so short reads do not count against quality at later positions. Output is tab-separated by default, with CSV and JSON available through `--csv` and `--json`.

The HTML report includes a length histogram for the full dataset. Use it to see whether the dataset is dominated by one read length or spans several length ranges.

`--compare` produces one dataset summary per file in input order. Use it to compare yield, length, base composition, and available quality metrics across samples. FASTA and FASTQ can appear in the same comparison. FASTQ-only columns are blank for FASTA in CSV and omitted from FASTA objects in JSON. A comparison reports any invalid input before emitting results.

For paired-end sequencing, run `python -m dna_analyzer reads_R1.fastq.gz --paired-with reads_R2.fastq.gz --json`. The analyzer validates both FASTQ files, checks mate markers when present, and confirms that record identifiers match in order and that the files have equal record counts. The report gives the number of pairs and total bases for each mate file.

## Input formats

| Format | Accepted input |
| --- | --- |
| Plain text | One sequence, optionally wrapped across multiple lines |
| FASTA | One or more records beginning with `>sample name` |
| FASTQ | Four lines per record with an `@` header, sequence, `+` separator, and one Phred+33 character per base |

Use UTF-8 input. File paths ending in `.gz` are decompressed automatically. Use `-` as the input path to read uncompressed UTF-8 from standard input. A leading `@` selects FASTQ automatically. Pass `--fastq` to require FASTQ validation explicitly. Bases are case-insensitive and `N` represents an unknown base. Plain text and FASTA allow whitespace within sequences. FASTQ sequence and quality lines must stay on one line each.

## Metrics and exports

Length includes N. GC percentage is 100 × (G + C) ÷ (A + C + G + T). When all bases are N, the text report shows `n/a`, JSON uses `null`, and CSV leaves the cell empty.

FASTQ reports include mean Phred score, Q30 base count and Q30 percentage. Q30 counts scores of 30 or greater. Use `--summary` for record count, total bases, minimum, maximum, mean and median length, N50, aggregate base counts, GC percentage, unknown-base percentage, and aggregate Q30 for FASTQ. N50 is the record length at which the cumulative number of bases reaches at least half the dataset when records are sorted longest first. Dataset GC and Q30 use pooled counts.

JSON returns an array in input order for per-record reports and a single object for `--summary`. CSV puts A, C, G, T, and N in separate columns and adds a leading apostrophe to names beginning with a spreadsheet formula character. Use JSON to preserve original names exactly.

Use `--sort name` for alphabetical record order, `--sort length` for longest first, or `--sort gc` for highest GC first. Equal values keep their input order and undefined GC values appear last. Sorting changes record order in the report.

Open the HTML report in a browser to see base composition, length, and GC charts, a searchable metrics table, and a rotatable schematic double helix. FASTQ reports also chart Q30 by record. The length, GC, and Q30 charts show up to 20 records in the selected order. The name filter searches the full table and shows the number of matching records. The report works offline. Choose a new filename each time because the CLI protects existing files from being overwritten.

Invalid input returns exit code 2 and prints the error to standard error. Invalid bases include the input line number. The tool validates the full input before writing a report. Input and reports are held in memory, so choose files that fit in available memory.

## Test

```powershell
python -B -m unittest discover -s tests -v
```

GitHub Actions runs the suite and checks that the installed command can generate HTML. See [CONTRIBUTING.md](CONTRIBUTING.md) for the lint command and [CHANGELOG.md](CHANGELOG.md) for version history.

## Architecture

| Module | Responsibility |
| --- | --- |
| `dna_analyzer/__init__.py` | Parse plain text and FASTA, count bases, and compute per-record composition |
| `dna_analyzer/quality.py` | Validate FASTQ and compute read and dataset quality metrics |
| `dna_analyzer/paired.py` | Check paired-end FASTQ identifiers and synchronization |
| `dna_analyzer/report.py` | Order records and render the offline HTML report |
| `dna_analyzer/__main__.py` | Read inputs, dispatch analysis, and export results |

## Publish to a private GitHub repository

Create an empty GitHub repository, select **Private**, and copy its HTTPS clone URL. Leave the repository initialization options unchecked because this folder includes a README and ignore rules.

Run these commands from the project folder. Replace the placeholder URL with the private repository’s clone URL.

```powershell
git init -b main
git add -- .gitignore .github README.md CONTRIBUTING.md CHANGELOG.md pyproject.toml requirements-dev.txt dna_analyzer examples/sample.fasta examples/sample.fastq tests
git diff --cached --stat
git diff --cached
git commit -m "Build Python DNA Analyzer"
git remote add origin https://github.com/YOUR-ACCOUNT/dna-analyzer.git
git push -u origin main
```

Review the staged files before committing. The bundled examples are synthetic. Keep personal or unpublished sequence files outside the project folder.
