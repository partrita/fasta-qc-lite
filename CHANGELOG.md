# Changelog

All notable changes to this project are documented here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and this project adheres to [Semantic Versioning](https://semver.org/).

## [0.1.0] - 2026-12-30

### Added

- `fasta-qc-lite stats <file...> [--format text|json|markdown] [--min-len N] [--max-n-pct N] [--fail-on-warn] [--output FILE]`
  — streams FASTA / FASTQ files (plain or gzip, auto-detected from magic bytes) and reports sequence
  count, length distribution (min, median, p90, max, mean, N50), GC content, ambiguous bases
  (`N`/`X` and other non-canonical letters), exact duplicate sequences, and for FASTQ the mean
  Phred+33 quality and `Q<20` read ratio.
- DNA / RNA / protein (AA) auto-detection per file; protein files get their own canonical alphabet
  and `n/a` GC%.
- Structural warnings (`malformed_record`, `empty_sequence`, `invalid_character`, `empty_file`) and
  threshold warnings (`--min-len`, `--max-n-pct`); `--fail-on-warn` turns any warning into exit `1`.
- Output formats: plain text, Markdown and JSON; `--format` is inferred from `--output` when omitted
  (`.json`, `.md`).
- Exit codes: `0` success, `1` warnings with `--fail-on-warn`, `2` input/option errors.
- Zero runtime dependencies (standard library only), Python 3.10+.
- Bundled examples (`examples/reads.fastq`, `contigs.fasta`, `run_demo.sh`) with byte-reproducible
  committed outputs (`report.txt`, `report.md`, `report.json`).
- `ci/ci.yml` workflow (matrix on Python 3.10–3.13, ruff, pytest, demo reproducibility, CLI smoke tests).
