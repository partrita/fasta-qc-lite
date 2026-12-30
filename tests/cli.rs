mod common;

use common::{example, run_cli, TempDir};

#[test]
fn version_subcommand() {
    let r = run_cli(&["version"]);
    assert_eq!(r.code, 0);
    assert_eq!(r.out, format!("fasta-qc-lite {}\n", fasta_qc_lite::VERSION));
}

#[test]
fn version_flag() {
    let r = run_cli(&["--version"]);
    assert_eq!(r.code, 0);
    assert_eq!(r.out, format!("fasta-qc-lite {}\n", fasta_qc_lite::VERSION));
}

#[test]
fn help_returns_zero() {
    let r = run_cli(&["--help"]);
    assert_eq!(r.code, 0);
    assert!(r.out.contains("stats"));
    let r = run_cli(&["stats", "--help"]);
    assert_eq!(r.code, 0);
    assert!(r.out.contains("--max-n-pct"));
}

#[test]
fn stats_prints_text_by_default() {
    let reads = example("reads.fastq");
    let r = run_cli(&["stats", &reads]);
    assert_eq!(r.code, 0);
    assert!(r.out.starts_with(&format!(
        "fasta-qc-lite {} — FASTA/FASTQ quality report",
        fasta_qc_lite::VERSION
    )));
    assert!(r.out.contains("reads.fastq"));
    assert!(!r.out.contains("All files (pooled"));
}

#[test]
fn stats_multiple_files_json() {
    let reads = example("reads.fastq");
    let contigs = example("contigs.fasta");
    let r = run_cli(&[
        "stats",
        &reads,
        &contigs,
        "--min-len",
        "100",
        "--max-n-pct",
        "2",
        "--format",
        "json",
    ]);
    assert_eq!(r.code, 0);
    assert!(r.out.contains("\"sequences\": 14"));
    assert!(r.out.contains("\"warnings\": 3"));
    assert!(r.out.contains("\"exit_code\": 0"));
}

#[test]
fn stats_markdown() {
    let contigs = example("contigs.fasta");
    let r = run_cli(&["stats", &contigs, "--format", "markdown"]);
    assert_eq!(r.code, 0);
    assert!(r.out.starts_with("## fasta-qc-lite"));
    assert!(r.out.contains("### Length distribution (bp)"));
}

#[test]
fn fail_on_warn_exits_1_and_still_prints() {
    let contigs = example("contigs.fasta");
    let r = run_cli(&[
        "stats",
        &contigs,
        "--min-len",
        "100",
        "--max-n-pct",
        "2",
        "--fail-on-warn",
    ]);
    assert_eq!(r.code, 1);
    assert!(r
        .out
        .contains("Warning gate   : FAILED (2 warning(s), --fail-on-warn)"));
}

#[test]
fn fail_on_warn_clean_exits_0() {
    let reads = example("reads.fastq");
    let r = run_cli(&["stats", &reads, "--max-n-pct", "2", "--fail-on-warn"]);
    assert_eq!(r.code, 0);
    assert!(!r.out.contains("Warning gate"));
}

#[test]
fn fail_on_warn_without_thresholds_exits_0() {
    let reads = example("reads.fastq");
    let contigs = example("contigs.fasta");
    let r = run_cli(&["stats", &reads, &contigs, "--fail-on-warn"]);
    assert_eq!(r.code, 0);
}

#[test]
fn fail_on_warn_structural_warning() {
    let d = TempDir::new();
    let empty = d.write("empty.fasta", "");
    assert_eq!(run_cli(&["stats", &empty]).code, 0);
    let r = run_cli(&["stats", &empty, "--fail-on-warn"]);
    assert_eq!(r.code, 1);
    assert!(r.out.contains("empty_file"));
}

#[test]
fn min_len_warning_on_reads() {
    let reads = example("reads.fastq");
    let r = run_cli(&["stats", &reads, "--min-len", "100", "--fail-on-warn"]);
    assert_eq!(r.code, 1);
    assert!(r
        .out
        .contains("2 sequence(s) shorter than --min-len 100 (min 60 bp)"));
}

#[test]
fn output_file_and_no_stdout() {
    let d = TempDir::new();
    let reads = example("reads.fastq");
    let out = d.join("report.txt");
    let out_s = out.to_string_lossy().into_owned();
    let r = run_cli(&["stats", &reads, "--output", &out_s]);
    assert_eq!(r.code, 0);
    assert_eq!(r.out, "");
    let text = std::fs::read_to_string(&out).unwrap();
    assert!(text.starts_with(&format!(
        "fasta-qc-lite {} — FASTA/FASTQ quality report",
        fasta_qc_lite::VERSION
    )));
    assert!(text.ends_with("\n"));
}

#[test]
fn output_extension_infers_json() {
    let d = TempDir::new();
    let reads = example("reads.fastq");
    let out = d.join("report.json");
    let r = run_cli(&["stats", &reads, "--output", out.to_str().unwrap()]);
    assert_eq!(r.code, 0);
    let text = std::fs::read_to_string(&out).unwrap();
    assert!(text.contains("\"tool\": \"fasta-qc-lite\""));
}

#[test]
fn output_extension_infers_markdown_variants() {
    let reads = example("reads.fastq");
    for suffix in [".md", ".markdown", ".MD"] {
        let d = TempDir::new();
        let out = d.join(&format!("report{}", suffix));
        let r = run_cli(&["stats", &reads, "--output", out.to_str().unwrap()]);
        assert_eq!(r.code, 0);
        let text = std::fs::read_to_string(&out).unwrap();
        assert!(text.starts_with("## fasta-qc-lite"), "suffix {}", suffix);
    }
}

#[test]
fn explicit_format_overrides_extension() {
    let d = TempDir::new();
    let reads = example("reads.fastq");
    let out = d.join("report.json");
    let r = run_cli(&[
        "stats",
        &reads,
        "--format",
        "text",
        "--output",
        out.to_str().unwrap(),
    ]);
    assert_eq!(r.code, 0);
    let text = std::fs::read_to_string(&out).unwrap();
    assert!(text.starts_with("fasta-qc-lite"));
}

#[test]
fn output_exit_code_with_fail_on_warn() {
    let d = TempDir::new();
    let contigs = example("contigs.fasta");
    let out = d.join("report.json");
    let r = run_cli(&[
        "stats",
        &contigs,
        "--min-len",
        "100",
        "--fail-on-warn",
        "--output",
        out.to_str().unwrap(),
    ]);
    assert_eq!(r.code, 1);
    let text = std::fs::read_to_string(&out).unwrap();
    assert!(text.contains("\"exit_code\": 1"));
}

#[test]
fn min_len_zero_is_allowed() {
    let reads = example("reads.fastq");
    assert_eq!(run_cli(&["stats", &reads, "--min-len", "0"]).code, 0);
}

#[test]
fn max_n_pct_zero_is_allowed() {
    let reads = example("reads.fastq");
    assert_eq!(run_cli(&["stats", &reads, "--max-n-pct", "0"]).code, 0);
}

#[test]
fn invalid_numeric_options_exit_2() {
    let reads = example("reads.fastq");
    for args in [
        vec!["stats", reads.as_str(), "--min-len", "-1"],
        vec!["stats", reads.as_str(), "--max-n-pct", "-0.5"],
        vec!["stats", reads.as_str(), "--max-n-pct", "101"],
        vec!["stats", reads.as_str(), "--max-n-pct", "nan"],
        vec!["stats", reads.as_str(), "--max-n-pct", "inf"],
    ] {
        let r = run_cli(&args);
        assert_eq!(r.code, 2, "{:?}", args);
        assert!(r.err.contains("error:"), "{:?}", args);
    }
}

#[test]
fn invalid_format_is_parse_error() {
    let reads = example("reads.fastq");
    let r = run_cli(&["stats", &reads, "--format", "yaml"]);
    assert_eq!(r.code, 2);
    assert!(r.err.contains("invalid choice"));
}

#[test]
fn missing_file_exits_2() {
    let missing = example("missing.fasta");
    let r = run_cli(&["stats", &missing]);
    assert_eq!(r.code, 2);
    assert!(r.err.contains("error:"));
    assert!(r.err.contains("file not found"));
}

#[test]
fn directory_exits_2() {
    let d = TempDir::new();
    let r = run_cli(&["stats", d.path().to_str().unwrap()]);
    assert_eq!(r.code, 2);
    assert!(r.err.contains("is a directory"));
}

#[test]
fn unrecognized_file_exits_2() {
    let demo = example("run_demo.sh");
    let r = run_cli(&["stats", &demo]);
    assert_eq!(r.code, 2);
    assert!(r.err.contains("unrecognized format"));
}

#[test]
fn missing_file_among_many_exits_2() {
    let reads = example("reads.fastq");
    let missing = example("missing.fasta");
    let r = run_cli(&["stats", &reads, &missing]);
    assert_eq!(r.code, 2);
    assert_eq!(r.out, "");
}

#[test]
fn unwritable_output_exits_2() {
    let d = TempDir::new();
    let reads = example("reads.fastq");
    let r = run_cli(&["stats", &reads, "--output", d.path().to_str().unwrap()]);
    assert_eq!(r.code, 2);
    assert!(r.err.contains("cannot write"));
}

#[test]
fn unknown_subcommand_is_parse_error() {
    let r = run_cli(&["frobnicate"]);
    assert_eq!(r.code, 2);
    assert!(r.err.contains("invalid choice"));
}

#[test]
fn no_subcommand_is_parse_error() {
    let r = run_cli(&[]);
    assert_eq!(r.code, 2);
}

#[test]
fn stats_without_files_is_parse_error() {
    let r = run_cli(&["stats"]);
    assert_eq!(r.code, 2);
    assert!(r.err.contains("required"));
}

#[test]
fn equals_syntax_is_supported() {
    let reads = example("reads.fastq");
    let r = run_cli(&["stats", &reads, "--format=json"]);
    assert_eq!(r.code, 0);
    assert!(r.out.contains("\"tool\": \"fasta-qc-lite\""));
}

#[test]
fn version_subcommand_rejects_extra_args() {
    let r = run_cli(&["version", "extra"]);
    assert_eq!(r.code, 2);
}

#[test]
fn invalid_min_len_value_exits_2() {
    let reads = example("reads.fastq");
    let r = run_cli(&["stats", &reads, "--min-len", "abc"]);
    assert_eq!(r.code, 2);
    assert!(r.err.contains("invalid int value"));
}

#[test]
fn missing_option_value_exits_2() {
    let reads = example("reads.fastq");
    let r = run_cli(&["stats", &reads, "--format"]);
    assert_eq!(r.code, 2);
    assert!(r.err.contains("expected one argument"));
}

#[test]
fn unknown_option_exits_2() {
    let reads = example("reads.fastq");
    let r = run_cli(&["stats", &reads, "--bogus"]);
    assert_eq!(r.code, 2);
    assert!(r.err.contains("unrecognized arguments"));
}
