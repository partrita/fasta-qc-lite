from __future__ import annotations

import json
from pathlib import Path

import pytest

from fasta_qc_lite.qc import analyze_paths
from fasta_qc_lite.render import (
    _md_code,
    _md_text,
    analysis_to_dict,
    render,
    render_json,
    render_markdown,
    render_text,
)

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"


def _write(tmp_path, name: str, text: str):
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    return str(p)


def _fasta_analysis(tmp_path):
    fa = _write(tmp_path, "c.fasta", ">c1\n" + "GGCCAA" * 10 + "\n>c2\nACGT\n")
    return analyze_paths([fa], min_len=10, max_n_pct=5.0)


def _mixed_analysis(tmp_path):
    fa = _write(tmp_path, "c.fasta", ">c1\n" + "GGCC" * 25 + "\n")
    fq = _write(tmp_path, "r.fastq", "@r1\nGGGG\n+\nIIII\n@r2\nTTTT\n+\n4444\n")
    return analyze_paths([fa, fq], min_len=10, max_n_pct=2.0)


def test_render_text_contains_all_sections(tmp_path):
    text = render_text(_mixed_analysis(tmp_path))
    assert text.startswith("fasta-qc-lite 0.1.0 — FASTA/FASTQ quality report\n")
    assert "Files analyzed : 2" in text
    assert "Thresholds     : --min-len 10 · --max-n-pct 2%" in text
    assert "Length distribution (bp)" in text
    assert "Composition & duplicates" in text
    assert "Quality (FASTQ, Phred+33; low quality = read mean Phred < 20)" in text
    assert "All files (pooled, 2 files)" in text
    assert "Warnings (" in text
    assert "Warning gate" not in text
    assert "\x1b[" not in text


def test_render_text_single_file_has_no_pooled_section(tmp_path):
    text = render_text(_fasta_analysis(tmp_path))
    assert "All files (pooled" not in text
    assert "Quality (FASTQ" not in text
    assert "Warnings (1)" in text
    assert "c.fasta [min_len]" in text


def test_render_text_gate_failed_line(tmp_path):
    text = render_text(_fasta_analysis(tmp_path), exit_code=1)
    assert "Warning gate   : FAILED (1 warning(s), --fail-on-warn)" in text


def test_render_text_no_warnings_section_when_clean(tmp_path):
    fa = _write(tmp_path, "c.fasta", ">c1\nACGTACGT\n")
    text = render_text(analyze_paths([fa]))
    assert "Warnings       : 0" in text
    assert "Warnings (" not in text
    assert "Thresholds     :" not in text


def test_render_markdown_structure(tmp_path):
    md = render_markdown(_mixed_analysis(tmp_path))
    assert md.startswith("## fasta-qc-lite — FASTA/FASTQ quality report\n")
    assert "| File | Sequences | Min | Median | P90 | Max | Total bp | N50 |" in md
    assert "### Composition & duplicates" in md
    assert "### Quality (FASTQ)" in md
    assert "### All files (pooled, 2 files)" in md
    assert "### Warnings (" in md
    assert "<sub>fasta-qc-lite 0.1.0</sub>" in md


def test_render_markdown_gate_failed(tmp_path):
    md = render_markdown(_fasta_analysis(tmp_path), exit_code=1)
    assert "> **Warning gate: FAILED**" in md


def test_render_markdown_no_warnings_says_none(tmp_path):
    fa = _write(tmp_path, "c.fasta", ">c1\nACGTACGT\n")
    md = render_markdown(analyze_paths([fa]))
    assert "### Warnings (0)" in md
    assert "None." in md


def test_render_markdown_escapes_paths(tmp_path):
    fa = _write(tmp_path, "odd|name.fasta", ">c1\nACGT\n")
    md = render_markdown(analyze_paths([fa]))
    assert "odd\\|name.fasta" in md


def test_md_helpers():
    assert _md_code("a|b") == "`a\\|b`"
    assert _md_code("a`b") == "`` a`b ``"
    assert _md_text("a|b <c> & d") == "a\\|b &lt;c&gt; &amp; d"


def test_render_json_structure(tmp_path):
    analysis = _mixed_analysis(tmp_path)
    payload = json.loads(render_json(analysis, exit_code=1))
    assert payload["tool"] == "fasta-qc-lite"
    assert payload["version"] == "0.1.0"
    assert payload["exit_code"] == 1
    assert payload["options"] == {"min_len": 10, "max_n_pct": 2.0}
    assert payload["summary"]["files"] == 2
    assert payload["summary"]["sequences"] == 3
    assert payload["summary"]["total_bp"] == 108
    assert payload["summary"]["warnings"] == 1
    assert len(payload["files"]) == 2
    fasta_file, fastq_file = payload["files"]
    assert fasta_file["format"] == "fasta"
    assert fasta_file["quality"] is None
    assert fasta_file["warnings"] == []
    assert fastq_file["format"] == "fastq"
    assert fastq_file["warnings"][0]["code"] == "min_len"
    assert fastq_file["quality"] == {
        "bases": 8,
        "mean_phred": 29.5,
        "low_quality_reads": 1,
        "low_quality_pct": 50.0,
    }
    assert payload["warnings"] == [
        {
            "file": fastq_file["path"],
            "code": "min_len",
            "message": "2 sequence(s) shorter than --min-len 10 (min 4 bp)",
        }
    ]


def test_render_json_empty_file_nulls(tmp_path):
    empty = tmp_path / "empty.fasta"
    empty.write_text("", encoding="utf-8")
    payload = analysis_to_dict(analyze_paths([str(empty)]))
    f = payload["files"][0]
    assert f["format"] == "unknown"
    assert f["molecule"] == "unknown"
    assert f["sequences"] == 0
    assert f["min_len"] is None
    assert f["median_len"] is None
    assert f["n50"] is None
    assert f["gc_pct"] is None
    assert f["quality"] is None
    assert f["warnings"][0]["code"] == "empty_file"


def test_render_dispatch(tmp_path):
    analysis = _fasta_analysis(tmp_path)
    assert render(analysis, "text") == render_text(analysis)
    assert render(analysis, "markdown") == render_markdown(analysis)
    assert render(analysis, "json") == render_json(analysis)


@pytest.mark.parametrize("fmt", ["text", "markdown", "json"])
def test_example_values(fmt):
    analysis = analyze_paths(
        [str(EXAMPLES / "reads.fastq"), str(EXAMPLES / "contigs.fasta")],
        min_len=100,
        max_n_pct=2.0,
    )
    s = analysis.summary
    assert s.files == 2
    assert s.sequences == 14
    assert s.total_bp == 5300
    assert s.min_len == 60
    assert s.median_len == 130.0
    assert s.p90_len == 1200
    assert s.max_len == 1500
    assert s.n50 == 1200
    assert s.unique_sequences == 13
    assert s.duplicate_sequences == 1
    assert s.n_count == 126
    assert s.x_count == 0
    assert s.fastq_reads == 9
    assert s.low_quality_reads == 2
    assert s.low_quality_pct == 22.2
    assert s.warnings == 3
    assert [w.code for w in analysis.warnings] == ["min_len", "min_len", "max_n_pct"]
    reads, contigs = analysis.files
    assert reads.sequences == 9
    assert reads.duplicate_sequences == 1
    assert reads.unique_sequences == 8
    assert reads.quality is not None
    assert reads.quality.low_quality_reads == 2
    assert contigs.sequences == 5
    assert contigs.gc_pct == 47.5
    assert contigs.ambiguous_pct == 2.8
    rendered = render(analysis, fmt)
    if fmt == "json":
        parsed = json.loads(rendered)
        assert parsed["summary"]["sequences"] == 14
        assert parsed["exit_code"] == 0
    else:
        assert "5,300" in rendered
