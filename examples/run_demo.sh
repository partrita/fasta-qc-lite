#!/usr/bin/env bash
# Regenerate the committed examples/ reports (report.txt, report.md, report.json)
# from the bundled FASTA/FASTQ samples. Inputs, thresholds and paths are fixed, so
# every output is byte-for-byte reproducible. Used by CI: after running,
# `git diff --exit-code -- examples/` must be clean.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT_DIR="${FASTA_QC_LITE_DEMO_OUT:-$ROOT/examples}"
mkdir -p "$OUT_DIR"
OUT_DIR="$(cd "$OUT_DIR" && pwd)"
PY="${PYTHON:-python3}"

if [ -n "${FASTA_QC_LITE_BIN:-}" ]; then
  BIN="$FASTA_QC_LITE_BIN"
elif [ -x "$ROOT/target/release/fasta-qc-lite" ]; then
  BIN="$ROOT/target/release/fasta-qc-lite"
elif [ -x "$ROOT/target/x86_64-unknown-linux-musl/release/fasta-qc-lite" ]; then
  BIN="$ROOT/target/x86_64-unknown-linux-musl/release/fasta-qc-lite"
elif command -v cargo >/dev/null 2>&1; then
  cargo build --release --quiet --manifest-path "$ROOT/Cargo.toml"
  BIN="$ROOT/target/release/fasta-qc-lite"
else
  echo "::error::no fasta-qc-lite binary found — set FASTA_QC_LITE_BIN or run 'cargo build --release'" >&2
  exit 1
fi

run() { $BIN "$@"; }

expect_exit() {
  local expected="$1"
  shift
  local status=0
  run "$@" >/dev/null 2>&1 || status=$?
  if [ "$status" -ne "$expected" ]; then
    echo "::error::expected exit $expected from '$*' but got $status" >&2
    exit 1
  fi
}

# Work inside a scratch directory whose relative layout is exactly "examples/<sample>",
# so reports always show the same relative paths no matter where the repo is checked out.
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
mkdir -p "$WORK/examples"
cp "$ROOT/examples/reads.fastq" "$ROOT/examples/contigs.fasta" "$WORK/examples/"
cd "$WORK"

# 1) the main report: FASTQ + FASTA, with thresholds chosen so contigs.fasta triggers both warnings
run stats examples/reads.fastq examples/contigs.fasta --min-len 100 --max-n-pct 2 \
  --format text --output examples/report.txt
run stats examples/reads.fastq examples/contigs.fasta --min-len 100 --max-n-pct 2 \
  --format markdown --output examples/report.md
run stats examples/reads.fastq examples/contigs.fasta --min-len 100 --max-n-pct 2 \
  --format json --output examples/report.json

# 2) exit codes: --fail-on-warn gate, clean pass, structural warnings, errors
expect_exit 1 stats examples/contigs.fasta --min-len 100 --max-n-pct 2 --fail-on-warn
expect_exit 1 stats examples/reads.fastq --min-len 100 --fail-on-warn
expect_exit 0 stats examples/reads.fastq --max-n-pct 2 --fail-on-warn
expect_exit 0 stats examples/reads.fastq --fail-on-warn
expect_exit 0 stats examples/reads.fastq examples/contigs.fasta --fail-on-warn
expect_exit 0 version
: > empty.fasta
expect_exit 0 stats empty.fasta
expect_exit 1 stats empty.fasta --fail-on-warn
printf 'not a sequence file\n' > notes.txt
expect_exit 2 stats missing.fasta
expect_exit 2 stats notes.txt
expect_exit 2 stats examples/reads.fastq --min-len -1
expect_exit 2 stats examples/reads.fastq --max-n-pct 101
expect_exit 2 stats examples/reads.fastq --format yaml

# 3) .gz is auto-detected and must not change the stats
gzip -c examples/contigs.fasta > examples/contigs.fasta.gz
expect_exit 0 stats examples/contigs.fasta.gz --fail-on-warn
run stats examples/contigs.fasta --format json --output plain.json
run stats examples/contigs.fasta.gz --format json --output gz.json
"$PY" - plain.json gz.json <<'PYCODE'
import json
import sys

plain = json.load(open(sys.argv[1], encoding="utf-8"))
gz = json.load(open(sys.argv[2], encoding="utf-8"))
assert plain["files"][0]["compressed"] is False
assert gz["files"][0]["compressed"] is True
plain["files"][0]["path"] = "x"
plain["files"][0]["compressed"] = True
gz["files"][0]["path"] = "x"
assert plain == gz, "gzipped input produced different stats"
PYCODE

# 4) no ANSI escape codes in any committed report
for name in report.txt report.md report.json; do
  if grep -q $'\x1b\[' "examples/$name"; then
    echo "::error::ANSI escape found in examples/$name" >&2
    exit 1
  fi
done

for name in report.txt report.md report.json; do
  cp "examples/$name" "$OUT_DIR/$name"
done

echo "examples regenerated: report.txt report.md report.json"
