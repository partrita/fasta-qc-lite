# fasta-qc-lite

[![CI](https://github.com/partrita/fasta-qc-lite/actions/workflows/ci.yml/badge.svg)](https://github.com/partrita/fasta-qc-lite/actions/workflows/ci.yml)
[![GitHub release](https://img.shields.io/github/release/partrita/fasta-qc-lite?color=blue)](https://github.com/partrita/fasta-qc-lite/releases)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-3776AB.svg?logo=python&logoColor=white)](pyproject.toml)
[![dependencies: none](https://img.shields.io/badge/dependencies-none*-brightgreen.svg)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-yellow.svg)](LICENSE)

**You have a FASTQ in one hand and a contig FASTA in the other, and no Biopython on the cluster login node.**

`fasta-qc-lite` streams FASTA and FASTQ files (plain or `.gz`) **offline** with **zero runtime
dependencies** and reports, in one table per file:

- sequence count, total bp and **length distribution** — min, median, p90, max, mean and **N50**,
- **GC content** and **ambiguous base (`N`/`X` and other non-canonical letters) counts and percent**,
- **exact duplicate sequences** (uppercase-normalised, SHA-256 compared while streaming),
- for FASTQ: **mean Phred quality** (Phred+33, base-weighted) and the **`Q<20` read ratio**,
- **DNA / RNA / protein (AA)** auto-detection per file — protein gets its own canonical alphabet and no GC%,
- `--min-len N` / `--max-n-pct N` **warnings** and a `--fail-on-warn` CI gate,
- safe handling of malformed records (skipped with a warning), empty sequences, invalid characters and empty files.

Output is plain **text**, **Markdown**, or **JSON**. Exit code `1` with `--fail-on-warn` turns any
warning into a CI failure.

<sub>`*` no runtime dependencies on Python 3.10+ — standard library only (`gzip`, `hashlib`, `re`), files are streamed line by line, nothing is uploaded anywhere.</sub>

## Install

No install needed — run straight from git with [`uvx`](https://docs.astral.sh/uv/):

```bash
uvx --from git+https://github.com/partrita/fasta-qc-lite fasta-qc-lite stats reads.fastq.gz
```

Or install it:

```bash
pip install git+https://github.com/partrita/fasta-qc-lite
# PyPI release is planned — until then install from git (or clone + pip install -e .)
```

## Quick start

```bash
fasta-qc-lite stats <file...> [--format text|json|markdown] [--min-len N] [--max-n-pct N]
                              [--fail-on-warn] [--output FILE]
fasta-qc-lite version
```

```bash
# 1) Quick look at a FASTQ and a contig assembly
fasta-qc-lite stats reads.fastq.gz contigs.fasta

# 2) CI gate: fail when any contig is shorter than 100 bp or ambiguous bases exceed 2 %
fasta-qc-lite stats contigs.fasta --min-len 100 --max-n-pct 2 --fail-on-warn

# 3) Machine-readable JSON and a Markdown summary
fasta-qc-lite stats reads.fastq contigs.fasta --format json --output qc.json
fasta-qc-lite stats reads.fastq contigs.fasta --format markdown --output qc.md
```

- `--format` defaults to `text`, or is inferred from `--output` (`.json` → JSON, `.md`/`.markdown` → Markdown).
- gzip is detected from the **magic bytes** (`1f 8b`), not the file extension — `data.gz`, `data.fasta.gz`
  and a gzipped file named `data.dat` all work.
- `--min-len` and `--max-n-pct` are disabled unless given; `--min-len 0` / `--max-n-pct 0` are valid.
- Works on Python 3.10–3.13.

### Exit codes

| Code | Meaning |
|---:|---|
| `0` | Success (no warnings with `--fail-on-warn`, or the flag was not given) |
| `1` | `--fail-on-warn` and at least one warning (the report is still printed/written before exiting) |
| `2` | Error: missing/unreadable file, directory, corrupt gzip, unrecognized format, bad option, unwritable `--output` |

### What is measured, exactly

- **Format** — the first non-blank line must start with `>` (FASTA) or `@` (FASTQ); anything else is
  exit `2`. FASTA may be multi-line and wrapped arbitrarily, with blank lines ignored and `;` comment
  lines skipped. FASTQ is the standard 4-line record (`@header`, sequence, `+...`, quality); multi-line
  FASTQ is not supported. A blank line between FASTQ records is ignored.
- **Sequence length** counts **residue letters only** (`A–Z`, case-insensitive). Whitespace and the
  gap/stop symbols `-`, `.`, `*` are ignored silently; any other character (digit, punctuation,
  non-ASCII) is ignored and reported once as an `invalid_character` warning.
- **Length statistics** come from a `{length: count}` histogram (memory bounded by the number of
  distinct lengths): median averages the two middle values for an even count; **p90** is the
  nearest-rank 90th percentile (`ceil(0.9 × n)`-th smallest); **N50** is the length of the sequence at
  which the cumulative length (longest first) reaches at least 50 % of the total (`null` when total is 0).
- **Molecule type** (per file, from all residue letters): if at least **5 %** of letters are outside
  `A C G T U N X`, it is `protein`; else if `U` is present and `T` is absent, `rna`; else `dna`
  (mixed `T`+`U` is classified by majority, with the minority letter counted as ambiguous).
  No residues at all → `unknown`.
- **GC%** = `(G + C) / canonical bases × 100` using the canonical alphabet of the detected type
  (`ACGT` for DNA, `ACGU` for RNA, the 20 standard amino acids for protein — protein reports `n/a`
  and pooling excludes protein files). `0` canonical bases → `n/a`.
- **Ambiguous bases** = residue letters outside the canonical alphabet of the detected type: `N`, `X`,
  IUPAC ambiguity codes, stray letters below the 5 % protein cutoff, `U` in DNA, etc. `ambiguous_pct`
  = ambiguous / all residue letters × 100; `n_count` and `x_count` are shown separately.
- **Duplicates** — exact sequence match after uppercasing (gap symbols ignored), compared by SHA-256
  digest while streaming; `duplicate_sequences` counts sequences identical to an earlier one in the
  same file (`unique_sequences = sequences - duplicate_sequences`). The pooled summary compares across
  all files too.
- **FASTQ quality** — Phred+33 (`ord(char) − 33`; characters outside `33–126` make the record
  malformed). `mean_phred` is base-weighted over all quality characters. A **low-quality read** is a
  read whose mean Phred is strictly below **20**; `low_quality_pct = low_quality_reads / FASTQ reads × 100`.
- **Pooled summary** (shown when more than one file is given) merges the length histograms,
  pools canonical/ambiguous letters and quality bases, and compares sequence digests across files.

### Warnings

| Code | Raised when |
|---|---|
| `min_len` | `--min-len N` is set and one or more sequences are shorter than `N` bp (reports count and shortest length) |
| `max_n_pct` | `--max-n-pct N` is set and the file's `ambiguous_pct` exceeds `N` (strictly greater) |
| `malformed_record` | FASTQ record skipped: missing `+` separator, sequence/quality length mismatch, quality character outside Phred+33, truncated record at EOF, or a non-`@` line where a header is expected (the parser resyncs at the next `@` line and continues) |
| `empty_sequence` | a record with no residues (counted as a length-0 sequence) |
| `invalid_character` | non-letter characters other than `- . *` and whitespace were ignored |
| `empty_file` | the file has no non-blank lines (format `unknown`, all metrics `null`) |

### In CI (GitHub Actions)

```yaml
- name: QC gate for contigs
  run: |
    uvx --from git+https://github.com/partrita/fasta-qc-lite fasta-qc-lite stats contigs.fasta.gz \
      --min-len 100 --max-n-pct 2 --format markdown --output qc.md --fail-on-warn
    cat qc.md >> "$GITHUB_STEP_SUMMARY"
```

The step exits `1` when any warning is raised, while the Markdown report is still written for the
step summary.

### Enabling the bundled CI workflow

GitHub Actions workflows cannot be pushed with the Pickle GitHub App token (no `workflows`
permission), so the workflow lives at [`ci/ci.yml`](ci/ci.yml). To enable it, either:

1. **GitHub web UI** — *Add file → Create new file*, path `.github/workflows/ci.yml`, paste the
   contents of `ci/ci.yml`, commit on `main`; or
2. **A token with `workflow` scope**:

```bash
mkdir -p .github/workflows
cp ci/ci.yml .github/workflows/ci.yml
git add .github/workflows/ci.yml
git commit -m "ci: enable GitHub Actions workflow"
git push
```

## Example output (from the bundled demo)

`examples/run_demo.sh` runs the CLI on two bundled samples — `examples/reads.fastq` (9 DNA reads,
Phred+33: 2 low-quality reads, 1 exact duplicate of `read_002`, 6 `N` bases, one 60 bp and one 90 bp
read) and `examples/contigs.fasta` (5 wrapped DNA contigs: 1,500 / 900 / 600 / 1,200 / 60 bp, with a
120-`N` run in `contig_3`) — and regenerates every committed output byte-for-byte. CI verifies
`git diff --exit-code -- examples/`.

```bash
bash examples/run_demo.sh
```

`fasta-qc-lite stats examples/reads.fastq examples/contigs.fasta --min-len 100 --max-n-pct 2 --format text --output examples/report.txt` (`examples/report.txt`):

```text
fasta-qc-lite 0.1.0 — FASTA/FASTQ quality report

Files analyzed : 2
Sequences      : 14
Total bases    : 5,300 bp
Thresholds     : --min-len 100 · --max-n-pct 2%
Warnings       : 3

Length distribution (bp)
  FILE                    SEQUENCES  MIN  MEDIAN    P90    MAX  TOTAL BP    N50
  examples/reads.fastq            9   60   120.0    150    150     1,040    120
  examples/contigs.fasta          5   60   900.0  1,500  1,500     4,260  1,200

Composition & duplicates
  FILE                    MOLECULE    GC%  AMBIG%    N  X  UNIQUE  DUP
  examples/reads.fastq    DNA       49.8%    0.6%    6  0       8    1
  examples/contigs.fasta  DNA       47.5%    2.8%  120  0       5    0

Quality (FASTQ, Phred+33; low quality = read mean Phred < 20)
  FILE                  READS  MEAN PHRED  Q<20 READS  Q<20 %
  examples/reads.fastq      9        31.4           2   22.2%

All files (pooled, 2 files)
  Length       : min 60 · median 130.0 · p90 1,200 · max 1,500 · mean 378.6 · N50 1,200
  Total        : 5,300 bp · 14 sequences · 13 unique · 1 duplicate
  Composition  : GC 48.0% · ambiguous 2.4% (N 126 · X 0)
  Quality      : mean Phred 31.4 · Q<20 reads 2/9 (22.2%)

Warnings (3)
  examples/reads.fastq [min_len] 2 sequence(s) shorter than --min-len 100 (min 60 bp)
  examples/contigs.fasta [min_len] 1 sequence(s) shorter than --min-len 100 (min 60 bp)
  examples/contigs.fasta [max_n_pct] ambiguous bases 2.8% exceed --max-n-pct 2%
```

`... --format markdown --output examples/report.md` (`examples/report.md`):

```markdown
## fasta-qc-lite — FASTA/FASTQ quality report

**2 file(s)** · **14 sequences** · **5,300 bp** · warnings: **3**

Thresholds: --min-len 100 · --max-n-pct 2%

### Length distribution (bp)

| File | Sequences | Min | Median | P90 | Max | Total bp | N50 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `examples/reads.fastq` | 9 | 60 | 120.0 | 150 | 150 | 1,040 | 120 |
| `examples/contigs.fasta` | 5 | 60 | 900.0 | 1,500 | 1,500 | 4,260 | 1,200 |

### Composition & duplicates

| File | Molecule | GC% | Ambiguous % | N | X | Unique | Duplicates |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `examples/reads.fastq` | DNA | 49.8% | 0.6% | 6 | 0 | 8 | 1 |
| `examples/contigs.fasta` | DNA | 47.5% | 2.8% | 120 | 0 | 5 | 0 |

### Quality (FASTQ)

| File | Reads | Mean Phred | Q<20 reads | Q<20 % |
| --- | ---: | ---: | ---: | ---: |
| `examples/reads.fastq` | 9 | 31.4 | 2 | 22.2% |

### All files (pooled, 2 files)

- **Length**: min 60 · median 130.0 · p90 1,200 · max 1,500 · mean 378.6 · N50 1,200
- **Total**: 5,300 bp · 14 sequences · 13 unique · 1 duplicate
- **Composition**: GC 48.0% · ambiguous 2.4% (N 126 · X 0)
- **Quality**: mean Phred 31.4 · Q<20 reads 2/9 (22.2%)

### Warnings (3)

- `examples/reads.fastq` · **min_len** · 2 sequence(s) shorter than --min-len 100 (min 60 bp)
- `examples/contigs.fasta` · **min_len** · 1 sequence(s) shorter than --min-len 100 (min 60 bp)
- `examples/contigs.fasta` · **max_n_pct** · ambiguous bases 2.8% exceed --max-n-pct 2%

---
<sub>fasta-qc-lite 0.1.0</sub>
```

`... --format json --output examples/report.json` (`examples/report.json`) — excerpt (summary + first file):

```json
{
  "tool": "fasta-qc-lite",
  "version": "0.1.0",
  "options": {
    "min_len": 100,
    "max_n_pct": 2.0
  },
  "summary": {
    "files": 2,
    "sequences": 14,
    "total_bp": 5300,
    "min_len": 60,
    "median_len": 130.0,
    "p90_len": 1200,
    "max_len": 1500,
    "mean_len": 378.6,
    "n50": 1200,
    "gc_pct": 48.0,
    "canonical_bases": 5174,
    "ambiguous_bases": 126,
    "ambiguous_pct": 2.4,
    "n_count": 126,
    "x_count": 0,
    "unique_sequences": 13,
    "duplicate_sequences": 1,
    "fastq_reads": 9,
    "quality_bases": 1040,
    "mean_quality": 31.4,
    "low_quality_reads": 2,
    "low_quality_pct": 22.2,
    "warnings": 3
  },
  "files": [
    {
      "path": "examples/reads.fastq",
      "format": "fastq",
      "compressed": false,
      "molecule": "dna",
      "sequences": 9,
      "total_bp": 1040,
      "min_len": 60,
      "median_len": 120.0,
      "p90_len": 150,
      "max_len": 150,
      "mean_len": 115.6,
      "n50": 120,
      "gc_pct": 49.8,
      "gc_bases": 515,
      "canonical_bases": 1034,
      "ambiguous_bases": 6,
      "ambiguous_pct": 0.6,
      "n_count": 6,
      "x_count": 0,
      "unique_sequences": 8,
      "duplicate_sequences": 1,
      "quality": {
        "bases": 1040,
        "mean_phred": 31.4,
        "low_quality_reads": 2,
        "low_quality_pct": 22.2
      },
      "warnings": [
        {
          "code": "min_len",
          "message": "2 sequence(s) shorter than --min-len 100 (min 60 bp)"
        }
      ]
    },
    {
      "path": "examples/contigs.fasta",
      "format": "fasta",
      "compressed": false,
      "molecule": "dna",
      "sequences": 5,
      "total_bp": 4260,
      "min_len": 60,
      "median_len": 900.0,
      "p90_len": 1500,
      "max_len": 1500,
      "mean_len": 852.0,
      "n50": 1200,
      "gc_pct": 47.5,
      "gc_bases": 1967,
      "canonical_bases": 4140,
      "ambiguous_bases": 120,
      "ambiguous_pct": 2.8,
      "n_count": 120,
      "x_count": 0,
      "unique_sequences": 5,
      "duplicate_sequences": 0,
      "quality": null,
      ...
  ],
  ...
}
```

The demo also checks: `stats contigs.fasta --min-len 100 --max-n-pct 2 --fail-on-warn` exits `1`,
`stats reads.fastq --max-n-pct 2 --fail-on-warn` exits `0`, an empty file exits `0` but `1` with
`--fail-on-warn`, missing files / non-sequence text / bad options exit `2`, and gzipping
`contigs.fasta` produces identical JSON stats (only `path`/`compressed` differ).

## Design notes & limitations

- **Streaming, but digests are kept**: only the length histogram, 26 letter counters, quality sums and
  one 32-byte SHA-256 digest per unique sequence stay in memory — the sequences themselves are never
  held (multi-line FASTA records are hashed line by line). For millions of reads the digest set is the
  main memory cost (~100 MB per 2–3 million unique reads).
- **Heuristics**: the molecule-type cut-off (5 % non-`ACGTUNX` letters → protein) and the
  "non-canonical letter = ambiguous" rule are simple heuristics meant for quick sanity checks, not
  validation. A DNA sequence with >5 % IUPAC ambiguity codes would be misread as protein.
- **4-line FASTQ only** (as emitted by Illumina, ONT basecallers, etc.); wrapped FASTQ is rejected
  record-by-record as malformed. Quality is assumed to be **Phred+33** (no Phred+64 detection).
- **Warnings are per file** for `--min-len` / `--max-n-pct`; `--max-n-pct` compares the file's
  ambiguous-base percentage (all non-canonical letters, not just literal `N`).
- **The first non-blank line must be a `>` or `@` header**; leading junk or a FASTA starting with a
  `;` comment is reported as an unrecognized format (exit `2`).
- Empty records count as length-0 sequences (they lower `min_len` and can trigger `--min-len`).

## Development

```bash
uv venv && uv pip install -e ".[dev]"
pytest            # 127 tests
ruff check .
bash examples/run_demo.sh   # regenerate examples/ (then `git diff --exit-code -- examples/`)
uv build          # wheel + sdist
```

## License

MIT © 2026 Taeyoon Kim — see [LICENSE](LICENSE).
