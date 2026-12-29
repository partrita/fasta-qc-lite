"""Render an :class:`Analysis` as text, Markdown or JSON."""

from __future__ import annotations

import html
import json

from . import __version__
from .model import Analysis, FileStats, Summary, WarningItem

_MOLECULE_LABELS = {"dna": "DNA", "rna": "RNA", "protein": "AA", "unknown": "unknown"}


def _int(value: int | None) -> str:
    return "n/a" if value is None else f"{value:,}"


def _one(value: float | None) -> str:
    return "n/a" if value is None else f"{value:,.1f}"


def _pct(value: float | None) -> str:
    return "n/a" if value is None else f"{value:.1f}%"


def _num(value: float) -> str:
    return f"{value:g}"


def _molecule(value: str) -> str:
    return _MOLECULE_LABELS.get(value, value)


def _table(headers: list[str], rows: list[list[str]], aligns: list[str], indent: str = "  ") -> list[str]:
    widths = [len(h) for h in headers]
    for row in rows:
        for i, cell in enumerate(row):
            widths[i] = max(widths[i], len(cell))

    def fmt(cell: str, i: int) -> str:
        width = widths[i]
        if aligns[i] == "r":
            return cell.rjust(width)
        if aligns[i] == "c":
            return cell.center(width)
        return cell.ljust(width)

    lines = [indent + "  ".join(fmt(h, i) for i, h in enumerate(headers)).rstrip()]
    for row in rows:
        lines.append(indent + "  ".join(fmt(c, i) for i, c in enumerate(row)).rstrip())
    return lines


def _md_code(text: str) -> str:
    safe = text.replace("|", "\\|")
    if "`" in safe:
        return f"`` {safe} ``"
    return f"`{safe}`"


def _md_text(text: str) -> str:
    return html.escape(text, quote=False).replace("|", "\\|")


def _md_table(headers: list[str], rows: list[list[str]], aligns: list[str]) -> list[str]:
    def sep(align: str) -> str:
        if align == "r":
            return "---:"
        if align == "c":
            return ":---:"
        return "---"

    lines = ["| " + " | ".join(headers) + " |", "| " + " | ".join(sep(a) for a in aligns) + " |"]
    for row in rows:
        lines.append("| " + " | ".join(row) + " |")
    return lines


def _threshold_text(options: dict[str, object]) -> str | None:
    parts: list[str] = []
    min_len = options.get("min_len")
    max_n_pct = options.get("max_n_pct")
    if min_len is not None:
        parts.append(f"--min-len {min_len}")
    if max_n_pct is not None:
        parts.append(f"--max-n-pct {_num(float(max_n_pct))}%")
    return " · ".join(parts) if parts else None


def _pooled_lines_text(summary: Summary) -> list[str]:
    lines: list[str] = []
    lines.append(
        "  Length       : "
        f"min {_int(summary.min_len)} · median {_one(summary.median_len)} · "
        f"p90 {_int(summary.p90_len)} · max {_int(summary.max_len)} · "
        f"mean {_one(summary.mean_len)} · N50 {_int(summary.n50)}"
    )
    lines.append(
        "  Total        : "
        f"{summary.total_bp:,} bp · {summary.sequences} sequences · "
        f"{summary.unique_sequences:,} unique · {summary.duplicate_sequences:,} duplicate"
    )
    lines.append(
        "  Composition  : "
        f"GC {_pct(summary.gc_pct)} · ambiguous {_pct(summary.ambiguous_pct)} "
        f"(N {summary.n_count:,} · X {summary.x_count:,})"
    )
    if summary.quality_bases or summary.fastq_reads:
        lines.append(
            "  Quality      : "
            f"mean Phred {_one(summary.mean_quality)} · "
            f"Q<20 reads {summary.low_quality_reads}/{summary.fastq_reads} "
            f"({_pct(summary.low_quality_pct)})"
        )
    return lines


# --------------------------------------------------------------------------- text

def render_text(analysis: Analysis, exit_code: int = 0) -> str:
    summary = analysis.summary
    lines: list[str] = []
    lines.append(f"fasta-qc-lite {__version__} — FASTA/FASTQ quality report")
    lines.append("")
    lines.append(f"Files analyzed : {summary.files}")
    lines.append(f"Sequences      : {summary.sequences:,}")
    lines.append(f"Total bases    : {summary.total_bp:,} bp")
    thresholds = _threshold_text(analysis.options)
    if thresholds:
        lines.append(f"Thresholds     : {thresholds}")
    lines.append(f"Warnings       : {summary.warnings}")
    if exit_code == 1:
        lines.append(f"Warning gate   : FAILED ({summary.warnings} warning(s), --fail-on-warn)")

    lines.append("")
    lines.append("Length distribution (bp)")
    rows = [
        [
            f.path,
            f"{f.sequences:,}",
            _int(f.min_len),
            _one(f.median_len),
            _int(f.p90_len),
            _int(f.max_len),
            _int(f.total_bp),
            _int(f.n50),
        ]
        for f in analysis.files
    ]
    lines.extend(
        _table(
            ["FILE", "SEQUENCES", "MIN", "MEDIAN", "P90", "MAX", "TOTAL BP", "N50"],
            rows,
            ["l", "r", "r", "r", "r", "r", "r", "r"],
        )
    )

    lines.append("")
    lines.append("Composition & duplicates")
    rows = [
        [
            f.path,
            _molecule(f.molecule),
            _pct(f.gc_pct),
            _pct(f.ambiguous_pct),
            f"{f.n_count:,}",
            f"{f.x_count:,}",
            f"{f.unique_sequences:,}",
            f"{f.duplicate_sequences:,}",
        ]
        for f in analysis.files
    ]
    lines.extend(
        _table(
            ["FILE", "MOLECULE", "GC%", "AMBIG%", "N", "X", "UNIQUE", "DUP"],
            rows,
            ["l", "l", "r", "r", "r", "r", "r", "r"],
        )
    )

    fastq_files = [f for f in analysis.files if f.format == "fastq"]
    if fastq_files:
        lines.append("")
        lines.append("Quality (FASTQ, Phred+33; low quality = read mean Phred < 20)")
        rows = []
        for f in fastq_files:
            q = f.quality
            rows.append(
                [
                    f.path,
                    f"{f.sequences:,}",
                    _one(q.mean_phred if q else None),
                    f"{q.low_quality_reads:,}" if q else "0",
                    _pct(q.low_quality_pct if q else None),
                ]
            )
        lines.extend(
            _table(
                ["FILE", "READS", "MEAN PHRED", "Q<20 READS", "Q<20 %"],
                rows,
                ["l", "r", "r", "r", "r"],
            )
        )

    if len(analysis.files) > 1:
        lines.append("")
        lines.append(f"All files (pooled, {len(analysis.files)} files)")
        lines.extend(_pooled_lines_text(summary))

    if analysis.warnings:
        lines.append("")
        lines.append(f"Warnings ({len(analysis.warnings)})")
        for warning in analysis.warnings:
            lines.append(f"  {warning.file} [{warning.code}] {warning.message}")

    return "\n".join(lines) + "\n"


# ----------------------------------------------------------------------- markdown

def _md_warning(warning: WarningItem) -> str:
    return f"- {_md_code(warning.file)} · **{_md_text(warning.code)}** · {_md_text(warning.message)}"


def render_markdown(analysis: Analysis, exit_code: int = 0) -> str:
    summary = analysis.summary
    lines: list[str] = []
    lines.append("## fasta-qc-lite — FASTA/FASTQ quality report")
    lines.append("")
    lines.append(
        f"**{summary.files} file(s)** · **{summary.sequences:,} sequences** · "
        f"**{summary.total_bp:,} bp** · warnings: **{summary.warnings}**"
    )
    thresholds = _threshold_text(analysis.options)
    if thresholds:
        lines.append("")
        lines.append(f"Thresholds: {thresholds}")
    if exit_code == 1:
        lines.append("")
        lines.append(
            f"> **Warning gate: FAILED** — {summary.warnings} warning(s) with `--fail-on-warn`."
        )
    lines.append("")

    lines.append("### Length distribution (bp)")
    lines.append("")
    rows = [
        [
            _md_code(f.path),
            f"{f.sequences:,}",
            _int(f.min_len),
            _one(f.median_len),
            _int(f.p90_len),
            _int(f.max_len),
            _int(f.total_bp),
            _int(f.n50),
        ]
        for f in analysis.files
    ]
    lines.extend(
        _md_table(
            ["File", "Sequences", "Min", "Median", "P90", "Max", "Total bp", "N50"],
            rows,
            ["l", "r", "r", "r", "r", "r", "r", "r"],
        )
    )
    lines.append("")

    lines.append("### Composition & duplicates")
    lines.append("")
    rows = [
        [
            _md_code(f.path),
            _molecule(f.molecule),
            _pct(f.gc_pct),
            _pct(f.ambiguous_pct),
            f"{f.n_count:,}",
            f"{f.x_count:,}",
            f"{f.unique_sequences:,}",
            f"{f.duplicate_sequences:,}",
        ]
        for f in analysis.files
    ]
    lines.extend(
        _md_table(
            ["File", "Molecule", "GC%", "Ambiguous %", "N", "X", "Unique", "Duplicates"],
            rows,
            ["l", "l", "r", "r", "r", "r", "r", "r"],
        )
    )
    lines.append("")

    fastq_files = [f for f in analysis.files if f.format == "fastq"]
    if fastq_files:
        lines.append("### Quality (FASTQ)")
        lines.append("")
        rows = []
        for f in fastq_files:
            q = f.quality
            rows.append(
                [
                    _md_code(f.path),
                    f"{f.sequences:,}",
                    _one(q.mean_phred if q else None),
                    f"{q.low_quality_reads:,}" if q else "0",
                    _pct(q.low_quality_pct if q else None),
                ]
            )
        lines.extend(
            _md_table(
                ["File", "Reads", "Mean Phred", "Q<20 reads", "Q<20 %"],
                rows,
                ["l", "r", "r", "r", "r"],
            )
        )
        lines.append("")

    if len(analysis.files) > 1:
        lines.append(f"### All files (pooled, {len(analysis.files)} files)")
        lines.append("")
        lines.append(
            f"- **Length**: min {_int(summary.min_len)} · median {_one(summary.median_len)} · "
            f"p90 {_int(summary.p90_len)} · max {_int(summary.max_len)} · "
            f"mean {_one(summary.mean_len)} · N50 {_int(summary.n50)}"
        )
        lines.append(
            f"- **Total**: {summary.total_bp:,} bp · {summary.sequences:,} sequences · "
            f"{summary.unique_sequences:,} unique · {summary.duplicate_sequences:,} duplicate"
        )
        lines.append(
            f"- **Composition**: GC {_pct(summary.gc_pct)} · ambiguous {_pct(summary.ambiguous_pct)} "
            f"(N {summary.n_count:,} · X {summary.x_count:,})"
        )
        if summary.quality_bases or summary.fastq_reads:
            lines.append(
                f"- **Quality**: mean Phred {_one(summary.mean_quality)} · "
                f"Q<20 reads {summary.low_quality_reads}/{summary.fastq_reads} "
                f"({_pct(summary.low_quality_pct)})"
            )
        lines.append("")

    lines.append(f"### Warnings ({len(analysis.warnings)})")
    lines.append("")
    if analysis.warnings:
        for warning in analysis.warnings:
            lines.append(_md_warning(warning))
    else:
        lines.append("None.")
    lines.append("")
    lines.append("---")
    lines.append(f"<sub>fasta-qc-lite {__version__}</sub>")
    return "\n".join(lines) + "\n"


# --------------------------------------------------------------------------- json

def _file_dict(f: FileStats) -> dict:
    quality = None
    if f.quality is not None:
        quality = {
            "bases": f.quality.bases,
            "mean_phred": f.quality.mean_phred,
            "low_quality_reads": f.quality.low_quality_reads,
            "low_quality_pct": f.quality.low_quality_pct,
        }
    return {
        "path": f.path,
        "format": f.format,
        "compressed": f.compressed,
        "molecule": f.molecule,
        "sequences": f.sequences,
        "total_bp": f.total_bp,
        "min_len": f.min_len,
        "median_len": f.median_len,
        "p90_len": f.p90_len,
        "max_len": f.max_len,
        "mean_len": f.mean_len,
        "n50": f.n50,
        "gc_pct": f.gc_pct,
        "gc_bases": f.gc_bases,
        "canonical_bases": f.canonical_bases,
        "ambiguous_bases": f.ambiguous_bases,
        "ambiguous_pct": f.ambiguous_pct,
        "n_count": f.n_count,
        "x_count": f.x_count,
        "unique_sequences": f.unique_sequences,
        "duplicate_sequences": f.duplicate_sequences,
        "quality": quality,
        "warnings": [{"code": w.code, "message": w.message} for w in f.warnings],
    }


def analysis_to_dict(analysis: Analysis, exit_code: int = 0) -> dict:
    s = analysis.summary
    return {
        "tool": "fasta-qc-lite",
        "version": __version__,
        "options": {
            "min_len": analysis.options.get("min_len"),
            "max_n_pct": analysis.options.get("max_n_pct"),
        },
        "summary": {
            "files": s.files,
            "sequences": s.sequences,
            "total_bp": s.total_bp,
            "min_len": s.min_len,
            "median_len": s.median_len,
            "p90_len": s.p90_len,
            "max_len": s.max_len,
            "mean_len": s.mean_len,
            "n50": s.n50,
            "gc_pct": s.gc_pct,
            "canonical_bases": s.canonical_bases,
            "ambiguous_bases": s.ambiguous_bases,
            "ambiguous_pct": s.ambiguous_pct,
            "n_count": s.n_count,
            "x_count": s.x_count,
            "unique_sequences": s.unique_sequences,
            "duplicate_sequences": s.duplicate_sequences,
            "fastq_reads": s.fastq_reads,
            "quality_bases": s.quality_bases,
            "mean_quality": s.mean_quality,
            "low_quality_reads": s.low_quality_reads,
            "low_quality_pct": s.low_quality_pct,
            "warnings": s.warnings,
        },
        "files": [_file_dict(f) for f in analysis.files],
        "warnings": [
            {"file": w.file, "code": w.code, "message": w.message} for w in analysis.warnings
        ],
        "exit_code": exit_code,
    }


def render_json(analysis: Analysis, exit_code: int = 0) -> str:
    return json.dumps(analysis_to_dict(analysis, exit_code), indent=2, ensure_ascii=False) + "\n"


def render(analysis: Analysis, fmt: str, exit_code: int = 0) -> str:
    if fmt == "json":
        return render_json(analysis, exit_code)
    if fmt == "markdown":
        return render_markdown(analysis, exit_code)
    return render_text(analysis, exit_code)

