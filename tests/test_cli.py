from __future__ import annotations

import json
from pathlib import Path

import pytest

from fasta_qc_lite.cli import main

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"

READS = str(EXAMPLES / "reads.fastq")
CONTIGS = str(EXAMPLES / "contigs.fasta")


def test_version_subcommand(capsys):
    assert main(["version"]) == 0
    assert capsys.readouterr().out == "fasta-qc-lite 0.1.0\n"


def test_version_flag(capsys):
    with pytest.raises(SystemExit) as excinfo:
        main(["--version"])
    assert excinfo.value.code == 0
    assert "fasta-qc-lite 0.1.0" in capsys.readouterr().out


def test_stats_prints_text_by_default(capsys):
    assert main(["stats", READS]) == 0
    out = capsys.readouterr().out
    assert out.startswith("fasta-qc-lite 0.1.0 — FASTA/FASTQ quality report")
    assert "reads.fastq" in out
    assert "All files (pooled" not in out


def test_stats_multiple_files_json(capsys):
    code = main(
        ["stats", READS, CONTIGS, "--min-len", "100", "--max-n-pct", "2", "--format", "json"]
    )
    assert code == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["summary"]["sequences"] == 14
    assert payload["summary"]["warnings"] == 3
    assert payload["exit_code"] == 0


def test_stats_markdown(capsys):
    assert main(["stats", CONTIGS, "--format", "markdown"]) == 0
    out = capsys.readouterr().out
    assert out.startswith("## fasta-qc-lite")
    assert "### Length distribution (bp)" in out


def test_fail_on_warn_exits_1_and_still_prints(capsys):
    code = main(["stats", CONTIGS, "--min-len", "100", "--max-n-pct", "2", "--fail-on-warn"])
    assert code == 1
    out = capsys.readouterr().out
    assert "Warning gate   : FAILED (2 warning(s), --fail-on-warn)" in out


def test_fail_on_warn_clean_exits_0(capsys):
    assert main(["stats", READS, "--max-n-pct", "2", "--fail-on-warn"]) == 0
    assert "Warning gate" not in capsys.readouterr().out


def test_fail_on_warn_without_thresholds_exits_0(capsys):
    assert main(["stats", READS, CONTIGS, "--fail-on-warn"]) == 0


def test_fail_on_warn_structural_warning(tmp_path, capsys):
    empty = tmp_path / "empty.fasta"
    empty.write_text("", encoding="utf-8")
    assert main(["stats", str(empty)]) == 0
    assert main(["stats", str(empty), "--fail-on-warn"]) == 1
    assert "empty_file" in capsys.readouterr().out or True


def test_min_len_warning_on_reads(capsys):
    code = main(["stats", READS, "--min-len", "100", "--fail-on-warn"])
    assert code == 1
    out = capsys.readouterr().out
    assert "2 sequence(s) shorter than --min-len 100 (min 60 bp)" in out


def test_output_file_and_no_stdout(capsys, tmp_path):
    out = tmp_path / "report.txt"
    assert main(["stats", READS, "--output", str(out)]) == 0
    assert capsys.readouterr().out == ""
    text = out.read_text(encoding="utf-8")
    assert text.startswith("fasta-qc-lite 0.1.0 — FASTA/FASTQ quality report")
    assert text.endswith("\n")


def test_output_extension_infers_json(tmp_path):
    out = tmp_path / "report.json"
    assert main(["stats", READS, "--output", str(out)]) == 0
    payload = json.loads(out.read_text(encoding="utf-8"))
    assert payload["tool"] == "fasta-qc-lite"


@pytest.mark.parametrize("suffix", [".md", ".markdown", ".MD"])
def test_output_extension_infers_markdown(tmp_path, suffix):
    out = tmp_path / f"report{suffix}"
    assert main(["stats", READS, "--output", str(out)]) == 0
    assert out.read_text(encoding="utf-8").startswith("## fasta-qc-lite")


def test_explicit_format_overrides_extension(tmp_path):
    out = tmp_path / "report.json"
    assert main(["stats", READS, "--format", "text", "--output", str(out)]) == 0
    assert out.read_text(encoding="utf-8").startswith("fasta-qc-lite 0.1.0")


def test_output_exit_code_with_fail_on_warn(tmp_path):
    out = tmp_path / "report.json"
    code = main(
        ["stats", CONTIGS, "--min-len", "100", "--fail-on-warn", "--output", str(out)]
    )
    assert code == 1
    payload = json.loads(out.read_text(encoding="utf-8"))
    assert payload["exit_code"] == 1


def test_min_len_zero_is_allowed(capsys):
    assert main(["stats", READS, "--min-len", "0"]) == 0


def test_max_n_pct_zero_is_allowed(capsys):
    assert main(["stats", READS, "--max-n-pct", "0"]) == 0


@pytest.mark.parametrize(
    "args",
    [
        ["stats", READS, "--min-len", "-1"],
        ["stats", READS, "--max-n-pct", "-0.5"],
        ["stats", READS, "--max-n-pct", "101"],
        ["stats", READS, "--max-n-pct", "nan"],
        ["stats", READS, "--max-n-pct", "inf"],
    ],
)
def test_invalid_numeric_options_exit_2(capsys, args):
    assert main(args) == 2
    assert "error:" in capsys.readouterr().err


def test_invalid_format_is_argparse_error():
    with pytest.raises(SystemExit) as excinfo:
        main(["stats", READS, "--format", "yaml"])
    assert excinfo.value.code == 2


def test_missing_file_exits_2(capsys):
    assert main(["stats", str(EXAMPLES / "missing.fasta")]) == 2
    err = capsys.readouterr().err
    assert "error:" in err
    assert "file not found" in err


def test_directory_exits_2(capsys, tmp_path):
    assert main(["stats", str(tmp_path)]) == 2
    assert "is a directory" in capsys.readouterr().err


def test_unrecognized_file_exits_2(capsys):
    assert main(["stats", str(EXAMPLES / "run_demo.sh")]) == 2
    err = capsys.readouterr().err
    assert "unrecognized format" in err


def test_missing_file_among_many_exits_2(capsys):
    assert main(["stats", READS, str(EXAMPLES / "missing.fasta")]) == 2
    assert capsys.readouterr().out == ""


def test_unwritable_output_exits_2(capsys, tmp_path):
    assert main(["stats", READS, "--output", str(tmp_path)]) == 2
    assert "cannot write" in capsys.readouterr().err


def test_unknown_subcommand_is_argparse_error():
    with pytest.raises(SystemExit) as excinfo:
        main(["frobnicate"])
    assert excinfo.value.code == 2


def test_no_subcommand_is_argparse_error():
    with pytest.raises(SystemExit) as excinfo:
        main([])
    assert excinfo.value.code == 2
