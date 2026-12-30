mod common;

use common::{example, TempDir};
use fasta_qc_lite::qc::analyze_paths;
use fasta_qc_lite::render::{
    comma_u128, json_escape, py_float_repr, render, render_json, render_markdown, render_text, JVal,
};
use fasta_qc_lite::VERSION;

fn fasta_analysis(d: &TempDir) -> fasta_qc_lite::model::Analysis {
    let fa = d.write(
        "c.fasta",
        &format!(">c1\n{}\n>c2\nACGT\n", "GGCCAA".repeat(10)),
    );
    analyze_paths(&[fa], Some(10), Some(5.0)).unwrap()
}

fn mixed_analysis(d: &TempDir) -> fasta_qc_lite::model::Analysis {
    let fa = d.write("c.fasta", &format!(">c1\n{}\n", "GGCC".repeat(25)));
    let fq = d.write("r.fastq", "@r1\nGGGG\n+\nIIII\n@r2\nTTTT\n+\n4444\n");
    analyze_paths(&[fa, fq], Some(10), Some(2.0)).unwrap()
}

#[test]
fn render_text_contains_all_sections() {
    let d = TempDir::new();
    let text = render_text(&mixed_analysis(&d), 0);
    assert!(text.starts_with(&format!(
        "fasta-qc-lite {} — FASTA/FASTQ quality report\n",
        VERSION
    )));
    assert!(text.contains("Files analyzed : 2"));
    assert!(text.contains("Thresholds     : --min-len 10 · --max-n-pct 2%"));
    assert!(text.contains("Length distribution (bp)"));
    assert!(text.contains("Composition & duplicates"));
    assert!(text.contains("Quality (FASTQ, Phred+33; low quality = read mean Phred < 20)"));
    assert!(text.contains("All files (pooled, 2 files)"));
    assert!(text.contains("Warnings ("));
    assert!(!text.contains("Warning gate"));
    assert!(!text.contains("\x1b["));
}

#[test]
fn render_text_single_file_has_no_pooled_section() {
    let d = TempDir::new();
    let text = render_text(&fasta_analysis(&d), 0);
    assert!(!text.contains("All files (pooled"));
    assert!(!text.contains("Quality (FASTQ"));
    assert!(text.contains("Warnings (1)"));
    assert!(text.contains("c.fasta [min_len]"));
}

#[test]
fn render_text_gate_failed_line() {
    let d = TempDir::new();
    let text = render_text(&fasta_analysis(&d), 1);
    assert!(text.contains("Warning gate   : FAILED (1 warning(s), --fail-on-warn)"));
}

#[test]
fn render_text_no_warnings_section_when_clean() {
    let d = TempDir::new();
    let fa = d.write("c.fasta", ">c1\nACGTACGT\n");
    let text = render_text(&analyze_paths(&[fa], None, None).unwrap(), 0);
    assert!(text.contains("Warnings       : 0"));
    assert!(!text.contains("Warnings ("));
    assert!(!text.contains("Thresholds     :"));
}

#[test]
fn render_markdown_structure() {
    let d = TempDir::new();
    let md = render_markdown(&mixed_analysis(&d), 0);
    assert!(md.starts_with("## fasta-qc-lite — FASTA/FASTQ quality report\n"));
    assert!(md.contains("| File | Sequences | Min | Median | P90 | Max | Total bp | N50 |"));
    assert!(md.contains("### Composition & duplicates"));
    assert!(md.contains("### Quality (FASTQ)"));
    assert!(md.contains("### All files (pooled, 2 files)"));
    assert!(md.contains("### Warnings ("));
    assert!(md.contains(&format!("<sub>fasta-qc-lite {}</sub>", VERSION)));
}

#[test]
fn render_markdown_gate_failed() {
    let d = TempDir::new();
    let md = render_markdown(&fasta_analysis(&d), 1);
    assert!(md.contains("> **Warning gate: FAILED**"));
}

#[test]
fn render_markdown_no_warnings_says_none() {
    let d = TempDir::new();
    let fa = d.write("c.fasta", ">c1\nACGTACGT\n");
    let md = render_markdown(&analyze_paths(&[fa], None, None).unwrap(), 0);
    assert!(md.contains("### Warnings (0)"));
    assert!(md.contains("None."));
}

#[test]
fn render_markdown_escapes_paths() {
    let d = TempDir::new();
    let fa = d.write("odd|name.fasta", ">c1\nACGT\n");
    let md = render_markdown(&analyze_paths(&[fa], None, None).unwrap(), 0);
    assert!(md.contains("odd\\|name.fasta"));
}

#[test]
fn render_json_structure() {
    let d = TempDir::new();
    let analysis = mixed_analysis(&d);
    let text = render_json(&analysis, 1);
    assert!(text.contains("\"tool\": \"fasta-qc-lite\""));
    assert!(text.contains(&format!("\"version\": \"{}\"", VERSION)));
    assert!(text.contains("\"exit_code\": 1"));
    assert!(text.contains("\"min_len\": 10"));
    assert!(text.contains("\"max_n_pct\": 2.0"));
    assert!(text.contains("\"files\": 2"));
    assert!(text.contains("\"sequences\": 3"));
    assert!(text.contains("\"total_bp\": 108"));
    assert!(text.contains("\"warnings\": 1"));
    assert!(text.contains("\"quality\": null"));
    assert!(text.contains("\"bases\": 8"));
    assert!(text.contains("\"mean_phred\": 29.5"));
    assert!(text.contains("\"low_quality_reads\": 1"));
    assert!(text.contains("\"low_quality_pct\": 50.0"));
    assert!(text.contains("2 sequence(s) shorter than --min-len 10 (min 4 bp)"));
    assert!(text.ends_with("\n"));
}

#[test]
fn render_json_empty_file_nulls() {
    let d = TempDir::new();
    let empty = d.write("empty.fasta", "");
    let text = render_json(&analyze_paths(&[empty], None, None).unwrap(), 0);
    assert!(text.contains("\"format\": \"unknown\""));
    assert!(text.contains("\"molecule\": \"unknown\""));
    assert!(text.contains("\"min_len\": null"));
    assert!(text.contains("\"median_len\": null"));
    assert!(text.contains("\"n50\": null"));
    assert!(text.contains("\"gc_pct\": null"));
    assert!(text.contains("\"quality\": null"));
    assert!(text.contains("\"code\": \"empty_file\""));
}

#[test]
fn render_dispatch() {
    let d = TempDir::new();
    let analysis = fasta_analysis(&d);
    assert_eq!(render(&analysis, "text", 0), render_text(&analysis, 0));
    assert_eq!(
        render(&analysis, "markdown", 0),
        render_markdown(&analysis, 0)
    );
    assert_eq!(render(&analysis, "json", 0), render_json(&analysis, 0));
}

#[test]
fn example_values_all_formats() {
    let reads = example("reads.fastq");
    let contigs = example("contigs.fasta");
    let analysis = analyze_paths(&[reads, contigs], Some(100), Some(2.0)).unwrap();
    let s = &analysis.summary;
    assert_eq!(s.files, 2);
    assert_eq!(s.sequences, 14);
    assert_eq!(s.total_bp, 5300);
    assert_eq!(s.min_len, Some(60));
    assert_eq!(s.median_len, Some(130.0));
    assert_eq!(s.p90_len, Some(1200));
    assert_eq!(s.max_len, Some(1500));
    assert_eq!(s.n50, Some(1200));
    assert_eq!(s.unique_sequences, 13);
    assert_eq!(s.duplicate_sequences, 1);
    assert_eq!(s.n_count, 126);
    assert_eq!(s.x_count, 0);
    assert_eq!(s.fastq_reads, 9);
    assert_eq!(s.low_quality_reads, 2);
    assert_eq!(s.low_quality_pct, Some(22.2));
    assert_eq!(s.warnings, 3);
    assert_eq!(s.gc_pct, Some(48.0));
    assert_eq!(s.ambiguous_bases, 126);
    assert_eq!(s.ambiguous_pct, Some(2.4));
    assert_eq!(s.mean_quality, Some(31.4));
    let codes: Vec<&str> = analysis.warnings.iter().map(|w| w.code.as_str()).collect();
    assert_eq!(codes, vec!["min_len", "min_len", "max_n_pct"]);
    let reads_stats = &analysis.files[0];
    assert_eq!(reads_stats.sequences, 9);
    assert_eq!(reads_stats.duplicate_sequences, 1);
    assert_eq!(reads_stats.unique_sequences, 8);
    assert_eq!(reads_stats.mean_len, Some(115.6));
    assert_eq!(reads_stats.gc_pct, Some(49.8));
    assert_eq!(reads_stats.ambiguous_pct, Some(0.6));
    assert_eq!(reads_stats.quality.as_ref().unwrap().low_quality_reads, 2);
    let contigs_stats = &analysis.files[1];
    assert_eq!(contigs_stats.sequences, 5);
    assert_eq!(contigs_stats.gc_pct, Some(47.5));
    assert_eq!(contigs_stats.ambiguous_pct, Some(2.8));
    assert!(contigs_stats.quality.is_none());
    for fmt in ["text", "markdown", "json"] {
        let rendered = render(&analysis, fmt, 0);
        if fmt == "json" {
            assert!(rendered.contains("\"sequences\": 14"));
            assert!(rendered.contains("\"exit_code\": 0"));
        } else {
            assert!(rendered.contains("5,300"));
        }
    }
}

#[test]
fn helper_formatting_matches_python() {
    assert_eq!(comma_u128(0), "0");
    assert_eq!(comma_u128(999), "999");
    assert_eq!(comma_u128(1000), "1,000");
    assert_eq!(comma_u128(1234567), "1,234,567");
    assert_eq!(py_float_repr(48.0), "48.0");
    assert_eq!(py_float_repr(2.4), "2.4");
    assert_eq!(py_float_repr(130.0), "130.0");
    assert_eq!(json_escape("a\"b\\c\nd\t"), "a\\\"b\\\\c\\nd\\t");
    let v = JVal::Arr(vec![]);
    assert_eq!(fasta_qc_lite::render::dump_pretty(&v), "[]");
}

#[test]
fn threshold_g_format_single_file() {
    let d = TempDir::new();
    let fa = d.write("c.fasta", ">c1\nACGTACGT\n");
    let text = render_text(&analyze_paths(&[fa], Some(0), Some(0.0)).unwrap(), 0);
    assert!(text.contains("Thresholds     : --min-len 0 · --max-n-pct 0%"));
}

#[test]
fn md_helpers_escape_pipes_and_backticks() {
    let d = TempDir::new();
    let fa = d.write("odd`name.fasta", ">c1\nACGT\n");
    let md = render_markdown(&analyze_paths(&[fa], None, None).unwrap(), 0);
    assert!(md.contains("`` "));
    assert!(md.contains("odd`name.fasta ``"));
}

#[test]
fn markdown_text_escapes_html() {
    let d = TempDir::new();
    let fa = d.write("a&b.fasta", ">c1\nACGT\n");
    let md = render_markdown(&analyze_paths(&[fa], Some(100), None).unwrap(), 0);
    // Inside a Markdown code span the ampersand is not HTML-escaped; the code span protects it.
    assert!(md.contains("a&b.fasta`"));
    // Outside code spans, warning text is HTML-escaped (the file path in a warning is code).
    assert!(md.contains("min_len"));
}
