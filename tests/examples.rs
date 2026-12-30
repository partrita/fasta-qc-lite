mod common;

use common::{example, TempDir};
use std::process::Command;

fn run_demo(out_dir: &TempDir) -> std::process::Output {
    let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let script = root.join("examples").join("run_demo.sh");
    Command::new("bash")
        .arg(script)
        .env("FASTA_QC_LITE_DEMO_OUT", out_dir.path())
        .env("FASTA_QC_LITE_BIN", env!("CARGO_BIN_EXE_fasta-qc-lite"))
        .env("PYTHON", "python3")
        .output()
        .expect("run examples/run_demo.sh")
}

#[test]
fn run_demo_reproduces_committed_examples() {
    let d = TempDir::new();
    let result = run_demo(&d);
    assert!(
        result.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    let stdout = String::from_utf8_lossy(&result.stdout);
    assert!(stdout.contains("examples regenerated"));
    let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    for name in ["report.txt", "report.md", "report.json"] {
        let fresh = std::fs::read_to_string(d.join(name)).unwrap();
        let committed = std::fs::read_to_string(root.join("examples").join(name)).unwrap();
        assert_eq!(
            fresh, committed,
            "{} is stale — rerun examples/run_demo.sh",
            name
        );
    }
}

#[test]
fn committed_text_report_contents() {
    let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(root.join("examples/report.txt")).unwrap();
    assert!(text.contains("Files analyzed : 2"));
    assert!(text.contains("Total bases    : 5,300 bp"));
    assert!(text.contains(
        "examples/reads.fastq [min_len] 2 sequence(s) shorter than --min-len 100 (min 60 bp)"
    ));
    assert!(text
        .contains("examples/contigs.fasta [max_n_pct] ambiguous bases 2.8% exceed --max-n-pct 2%"));
    assert!(text.contains("All files (pooled, 2 files)"));
    assert!(!text.contains("\x1b["));
}

#[test]
fn committed_markdown_report_contents() {
    let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let md = std::fs::read_to_string(root.join("examples/report.md")).unwrap();
    assert!(md.contains("### Length distribution (bp)"));
    assert!(md.contains("### Quality (FASTQ)"));
    assert!(md.contains("### Warnings (3)"));
    assert!(md.contains("`examples/reads.fastq` | DNA | 49.8%"));
}

#[test]
fn committed_json_report_values() {
    let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(root.join("examples/report.json")).unwrap();
    assert!(text.contains("\"min_len\": 100"));
    assert!(text.contains("\"max_n_pct\": 2.0"));
    assert!(text.contains("\"sequences\": 14"));
    assert!(text.contains("\"total_bp\": 5300"));
    assert!(text.contains("\"median_len\": 130.0"));
    assert!(text.contains("\"p90_len\": 1200"));
    assert!(text.contains("\"n50\": 1200"));
    assert!(text.contains("\"gc_pct\": 48.0"));
    assert!(text.contains("\"ambiguous_bases\": 126"));
    assert!(text.contains("\"ambiguous_pct\": 2.4"));
    assert!(text.contains("\"unique_sequences\": 13"));
    assert!(text.contains("\"duplicate_sequences\": 1"));
    assert!(text.contains("\"fastq_reads\": 9"));
    assert!(text.contains("\"mean_quality\": 31.4"));
    assert!(text.contains("\"low_quality_reads\": 2"));
    assert!(text.contains("\"low_quality_pct\": 22.2"));
    assert!(text.contains("\"warnings\": 3"));
    assert!(text.contains("\"exit_code\": 0"));
    assert!(text.contains(&format!("\"version\": \"{}\"", fasta_qc_lite::VERSION)));
}

#[test]
fn examples_inputs_exist() {
    assert!(std::path::Path::new(&example("reads.fastq")).exists());
    assert!(std::path::Path::new(&example("contigs.fasta")).exists());
    assert!(std::path::Path::new(&example("run_demo.sh")).exists());
}
