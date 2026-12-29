from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
OUTPUTS = ("report.txt", "report.md", "report.json")


def _run_demo(tmp_path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["FASTA_QC_LITE_DEMO_OUT"] = str(tmp_path)
    env["FASTA_QC_LITE_BIN"] = f"{sys.executable} -m fasta_qc_lite"
    env["PYTHON"] = sys.executable
    return subprocess.run(
        ["bash", str(EXAMPLES / "run_demo.sh")],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def test_run_demo_reproduces_committed_examples(tmp_path):
    result = _run_demo(tmp_path)
    assert result.returncode == 0, result.stderr
    assert "examples regenerated" in result.stdout
    for name in OUTPUTS:
        fresh = (tmp_path / name).read_text(encoding="utf-8")
        committed = (EXAMPLES / name).read_text(encoding="utf-8")
        assert fresh == committed, f"{name} is stale — rerun examples/run_demo.sh"


def test_committed_json_report_values():
    payload = json.loads((EXAMPLES / "report.json").read_text(encoding="utf-8"))
    assert payload["options"] == {"min_len": 100, "max_n_pct": 2.0}
    s = payload["summary"]
    assert s["files"] == 2
    assert s["sequences"] == 14
    assert s["total_bp"] == 5300
    assert s["min_len"] == 60
    assert s["median_len"] == 130.0
    assert s["p90_len"] == 1200
    assert s["max_len"] == 1500
    assert s["n50"] == 1200
    assert s["gc_pct"] == 48.0
    assert s["ambiguous_bases"] == 126
    assert s["ambiguous_pct"] == 2.4
    assert s["unique_sequences"] == 13
    assert s["duplicate_sequences"] == 1
    assert s["fastq_reads"] == 9
    assert s["mean_quality"] == 31.4
    assert s["low_quality_reads"] == 2
    assert s["low_quality_pct"] == 22.2
    assert s["warnings"] == 3
    reads, contigs = payload["files"]
    assert reads["path"] == "examples/reads.fastq"
    assert reads["format"] == "fastq"
    assert reads["sequences"] == 9
    assert reads["duplicate_sequences"] == 1
    assert reads["mean_len"] == 115.6
    assert reads["gc_pct"] == 49.8
    assert reads["ambiguous_pct"] == 0.6
    assert reads["quality"] == {
        "bases": 1040,
        "mean_phred": 31.4,
        "low_quality_reads": 2,
        "low_quality_pct": 22.2,
    }
    assert contigs["path"] == "examples/contigs.fasta"
    assert contigs["format"] == "fasta"
    assert contigs["quality"] is None
    assert contigs["sequences"] == 5
    assert contigs["n50"] == 1200
    assert contigs["gc_pct"] == 47.5
    assert contigs["ambiguous_pct"] == 2.8
    assert [w["code"] for w in payload["warnings"]] == ["min_len", "min_len", "max_n_pct"]
    assert payload["exit_code"] == 0


def test_committed_text_report_contents():
    text = (EXAMPLES / "report.txt").read_text(encoding="utf-8")
    assert "Files analyzed : 2" in text
    assert "Total bases    : 5,300 bp" in text
    assert "examples/reads.fastq [min_len] 2 sequence(s) shorter than --min-len 100 (min 60 bp)" in text
    assert "examples/contigs.fasta [max_n_pct] ambiguous bases 2.8% exceed --max-n-pct 2%" in text
    assert "All files (pooled, 2 files)" in text
    assert "\x1b[" not in text


def test_committed_markdown_report_contents():
    md = (EXAMPLES / "report.md").read_text(encoding="utf-8")
    assert "### Length distribution (bp)" in md
    assert "### Quality (FASTQ)" in md
    assert "### Warnings (3)" in md
    assert "`examples/reads.fastq` | DNA | 49.8%" in md
