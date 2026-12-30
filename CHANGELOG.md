# Changelog

All notable changes to this project are documented here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and this project adheres to [Semantic Versioning](https://semver.org/).

## [0.2.0] - 2026-12-30

### Changed

- **Rewritten in pure Rust** — the CLI is now a single statically linked binary (x86_64 Linux musl,
  652 KB, stripped) with no Python runtime, no libc and no C compiler needed. The v0.1.0 Python
  implementation remains in git history at tag `v0.1.0`.
- CLI parity preserved 1:1: every flag (`stats`, `--format text|json|markdown`, `--min-len`,
  `--max-n-pct`, `--fail-on-warn`, `--output`, `version`, `--version`), the text/Markdown/JSON
  report formats and all exit codes (`0`/`1`/`2`) are byte-identical to v0.1.0 output (only the
  embedded version string changed to `0.2.0`).
- Streaming engine rewritten with a built-in pure-Rust SHA-256 digest for exact duplicate detection
  and `flate2` + pure-Rust `zlib-rs` for gzip magic-byte detection/decompression. No `-sys` or
  proc-macro crates.
- Crate layout: `Cargo.toml`, `src/lib.rs` + `lib`/`main`, `tests/` (Rust integration tests replace
  the pytest suite), obsolete Python packaging (`pyproject.toml`, `src/fasta_qc_lite/`, pytest
  tests) removed.
- `examples/run_demo.sh` now runs the Rust binary (`FASTA_QC_LITE_BIN` or `target/.../fasta-qc-lite`)
  and the committed `examples/report.{txt,md,json}` were regenerated for `0.2.0`.
- `ci/ci.yml` rewritten for Rust CI: `cargo fmt --check`, `cargo clippy --all-targets -D warnings`,
  `cargo test --locked`, release build, demo-reproducibility diff, CLI exit-code smoke tests, and a
  static `x86_64-unknown-linux-musl` build job that uploads the binary as an artifact.

### Added

- **Benchmarks (Python v0.1.0 → Rust v0.2.0, warm median of 3 runs, byte-identical output):**
  - `stats` on 100,000 FASTQ reads (29.8 MB), text: **1.638 s → 0.161 s (10.2×)**
  - `stats` on 100,000 FASTQ reads (29.8 MB), JSON: **1.697 s → 0.163 s (10.4×)**
  - `stats` on 20,000 contigs FASTA (20.8 MB), JSON: **1.061 s → 0.127 s (8.3×)**
  - `stats` on 100,000 FASTQ reads gzipped (13.3 MB), JSON incl. gunzip: **1.750 s → 0.209 s (8.4×)**
- 132 Rust tests (5 SHA-256 unit tests, 61 QC/reader, 16 renderers, 12 statistics, 33 CLI, 5 bundled
  demo/examples) covering FASTA/FASTQ parsing, gzip, malformed records, molecule detection, pooling,
  thresholds, JSON/Markdown/text formatting and CLI exit codes.
- Prebuilt static binary asset attached to the GitHub Release: `fasta-qc-lite-x86_64-unknown-linux-musl`.

### Removed

- Python packaging and test files (`pyproject.toml`, `src/fasta_qc_lite/*.py`, pytest tests) —
  recover them from tag `v0.1.0`.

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
