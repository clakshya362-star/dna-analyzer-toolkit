# Changelog

## Unreleased

- Added paired-end FASTQ synchronization checks with pair and base counts.

- Added batch QC comparison across plain-text, FASTA, and FASTQ inputs.
- Added branch coverage reporting with a 75% gate, type checks, and dependency auditing in CI.

- Added per-cycle FASTQ depth, mean Phred, Q20, Q30, and unknown-base reports.
- Added a full-dataset length histogram to HTML reports.

## 0.2.0

- Added an installable `dna-analyzer` command, a version flag, and validation-only mode.
- Added a name filter and per-read Q30 chart to the offline HTML report.
- Added automated tests, lint checks, and an installed-package smoke test to GitHub Actions.

## Initial version

- Added plain-text, FASTA, and FASTQ analysis with gzip and standard input support.
- Added per-record and dataset statistics, CSV and JSON exports, and an offline HTML report.
