"""Command-line interface for fasta-qc-lite."""

from __future__ import annotations

import argparse
import math
import sys

from . import __version__
from .qc import QcError, analyze_paths
from .render import render

_FORMATS = ("text", "json", "markdown")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="fasta-qc-lite",
        description=(
            "Offline, streaming FASTA/FASTQ (.gz) quality check: sequence count, length "
            "distribution (min/median/p90/max/N50), GC content, ambiguous bases, exact "
            "duplicates and Phred+33 quality. Zero dependencies."
        ),
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    stats_p = sub.add_parser(
        "stats",
        help="Summarize FASTA/FASTQ file(s)",
        description=(
            "Stream FASTA or FASTQ (plain or gzip, auto-detected from the magic bytes) and "
            "report length distribution, N50, GC%, ambiguous bases (N/X etc.), exact duplicate "
            "sequences, and for FASTQ mean Phred quality and the Q<20 read ratio."
        ),
    )
    stats_p.add_argument(
        "files",
        nargs="+",
        metavar="file",
        help="FASTA / FASTQ file(s); gzip (.gz) is detected automatically",
    )
    stats_p.add_argument(
        "--format",
        choices=_FORMATS,
        dest="fmt",
        help="output format (default: text, or inferred from --output extension)",
    )
    stats_p.add_argument(
        "--min-len",
        type=int,
        default=None,
        metavar="N",
        help="warn when any sequence is shorter than N bases",
    )
    stats_p.add_argument(
        "--max-n-pct",
        type=float,
        default=None,
        metavar="N",
        help="warn when ambiguous (N/X and other non-canonical) bases exceed N percent",
    )
    stats_p.add_argument(
        "--fail-on-warn",
        action="store_true",
        help="exit 1 when any warning is raised (CI gate)",
    )
    stats_p.add_argument("--output", metavar="FILE", help="write the report to FILE instead of stdout")

    sub.add_parser("version", help="print the version")
    return parser


def _infer_format(output: str | None) -> str:
    if not output:
        return "text"
    lowered = output.lower()
    if lowered.endswith(".json"):
        return "json"
    if lowered.endswith(".md") or lowered.endswith(".markdown"):
        return "markdown"
    return "text"


def _validate(args: argparse.Namespace) -> str | None:
    if args.min_len is not None and args.min_len < 0:
        return "--min-len must be >= 0"
    if args.max_n_pct is not None:
        if not math.isfinite(args.max_n_pct) or args.max_n_pct < 0 or args.max_n_pct > 100:
            return "--max-n-pct must be a finite number between 0 and 100"
    return None


def _run_stats(args: argparse.Namespace) -> int:
    problem = _validate(args)
    if problem:
        print(f"fasta-qc-lite: error: {problem}", file=sys.stderr)
        return 2
    try:
        analysis = analyze_paths(args.files, min_len=args.min_len, max_n_pct=args.max_n_pct)
    except QcError as exc:
        print(f"fasta-qc-lite: error: {exc}", file=sys.stderr)
        return 2

    exit_code = 1 if (args.fail_on_warn and analysis.summary.warnings > 0) else 0
    fmt = args.fmt or _infer_format(args.output)
    rendered = render(analysis, fmt, exit_code)

    if args.output:
        try:
            with open(args.output, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(rendered)
        except OSError as exc:
            print(
                f"fasta-qc-lite: error: cannot write {args.output}: {exc.strerror or exc}",
                file=sys.stderr,
            )
            return 2
    else:
        sys.stdout.write(rendered)
    return exit_code


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "version":
        print(f"fasta-qc-lite {__version__}")
        return 0
    if args.command == "stats":
        return _run_stats(args)
    parser.error(f"unknown command: {args.command}")
    return 2  # pragma: no cover - argparse.error raises SystemExit(2)
