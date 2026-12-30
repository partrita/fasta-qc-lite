mod common;

use common::TempDir;
use fasta_qc_lite::qc::{analyze_file, analyze_paths};
use flate2::write::GzEncoder;
use flate2::Compression;
use std::io::Write;

fn analyze(
    path: &str,
    min_len: Option<i64>,
    max_n_pct: Option<f64>,
) -> fasta_qc_lite::model::FileStats {
    analyze_file(path, None, min_len, max_n_pct).unwrap()
}

fn write_gz(dir: &TempDir, name: &str, text: &str) -> String {
    let p = dir.join(name);
    let mut enc = GzEncoder::new(Vec::new(), Compression::default());
    enc.write_all(text.as_bytes()).unwrap();
    let data = enc.finish().unwrap();
    std::fs::write(&p, data).unwrap();
    p.to_string_lossy().into_owned()
}

// ------------------------------------------------------------------ duplicates

#[test]
fn exact_duplicate_sequences_are_detected() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">s1\nACGT\n>s2\nACGT\n>s3\nacgt\n>s4\nTTTT\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.sequences, 4);
    assert_eq!(s.unique_sequences, 2);
    assert_eq!(s.duplicate_sequences, 2);
}

#[test]
fn triplicate_counts_two_duplicates() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">s1\nAAAA\n>s2\nAAAA\n>s3\nAAAA\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.unique_sequences, 1);
    assert_eq!(s.duplicate_sequences, 2);
}

// ------------------------------------------------------------------ thresholds

#[test]
fn min_len_warning_counts_short_sequences() {
    let d = TempDir::new();
    let text = format!(
        ">s1\n{}\n>s2\n{}\n>s3\n{}\n",
        "A".repeat(50),
        "C".repeat(60),
        "G".repeat(150)
    );
    let p = d.write("a.fasta", &text);
    let s = analyze(&p, Some(100), None);
    assert_eq!(s.warnings.len(), 1);
    assert_eq!(s.warnings[0].code, "min_len");
    assert_eq!(
        s.warnings[0].message,
        "2 sequence(s) shorter than --min-len 100 (min 50 bp)"
    );
}

#[test]
fn min_len_boundary_is_inclusive_pass() {
    let d = TempDir::new();
    let p = d.write("a.fasta", &format!(">s1\n{}\n", "A".repeat(100)));
    let s = analyze(&p, Some(100), None);
    assert!(s.warnings.is_empty());
}

#[test]
fn min_len_not_applied_without_option() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">s1\nA\n");
    assert!(analyze(&p, None, None).warnings.is_empty());
}

#[test]
fn max_n_pct_warning_when_exceeded() {
    let d = TempDir::new();
    let seq = format!("{}{}{}", "A".repeat(45), "C".repeat(45), "N".repeat(10));
    let p = d.write("a.fasta", &format!(">s1\n{}\n", seq));
    let s = analyze(&p, None, Some(2.0));
    assert_eq!(s.warnings.len(), 1);
    assert_eq!(s.warnings[0].code, "max_n_pct");
    assert_eq!(
        s.warnings[0].message,
        "ambiguous bases 10.0% exceed --max-n-pct 2%"
    );
}

#[test]
fn max_n_pct_boundary_equal_is_not_a_warning() {
    let d = TempDir::new();
    let seq = format!("{}{}{}", "A".repeat(50), "C".repeat(45), "N".repeat(5));
    let p = d.write("a.fasta", &format!(">s1\n{}\n", seq));
    let s = analyze(&p, None, Some(5.0));
    assert_eq!(s.ambiguous_pct, Some(5.0));
    assert!(s.warnings.is_empty());
}

#[test]
fn max_n_pct_not_applied_without_option() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">s1\nNNNN\n");
    assert!(analyze(&p, None, None).warnings.is_empty());
}

#[test]
fn both_threshold_warnings_in_code_order() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">s1\nNNNN\n");
    let s = analyze(&p, Some(10), Some(1.0));
    let codes: Vec<&str> = s.warnings.iter().map(|w| w.code.as_str()).collect();
    assert_eq!(codes, vec!["min_len", "max_n_pct"]);
}

// ------------------------------------------------------------------ molecule types

#[test]
fn dna_detection_and_gc() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">s1\nGGCCAA\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.molecule, "dna");
    assert_eq!(s.gc_pct, Some(66.7));
    assert_eq!(s.gc_bases, 4);
    assert_eq!(s.canonical_bases, 6);
    assert_eq!(s.ambiguous_bases, 0);
    assert_eq!(s.ambiguous_pct, Some(0.0));
}

#[test]
fn rna_detection_when_u_present_without_t() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">s1\nACGUACGU\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.molecule, "rna");
    assert_eq!(s.gc_pct, Some(50.0));
    assert_eq!(s.ambiguous_bases, 0);
}

#[test]
fn thymine_wins_when_no_uracil() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">s1\nACGTACGT\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.molecule, "dna");
    assert_eq!(s.gc_pct, Some(50.0));
}

#[test]
fn mixed_t_and_u_is_treated_as_dna_and_u_ambiguous() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">s1\nACGTU\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.molecule, "dna");
    assert_eq!(s.canonical_bases, 4);
    assert_eq!(s.ambiguous_bases, 1);
    assert_eq!(s.ambiguous_pct, Some(20.0));
}

#[test]
fn only_acgn_is_dna() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">s1\nACGN\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.molecule, "dna");
    assert_eq!(s.canonical_bases, 3);
    assert_eq!(s.ambiguous_bases, 1);
    assert_eq!(s.gc_pct, Some(66.7));
}

#[test]
fn protein_detection() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">p1\nMKVLAAGIVGLNLGGKX\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.molecule, "protein");
    assert_eq!(s.gc_pct, None);
    assert_eq!(s.gc_bases, 0);
    assert_eq!(s.canonical_bases, 16);
    assert_eq!(s.ambiguous_bases, 1);
    assert_eq!(s.x_count, 1);
    assert_eq!(s.ambiguous_pct, Some(5.9));
}

#[test]
fn protein_threshold_five_percent_boundary() {
    let d = TempDir::new();
    let seq = format!("{}{}", "A".repeat(95), "E".repeat(5));
    let p = d.write("a.fasta", &format!(">s1\n{}\n", seq));
    let s = analyze(&p, None, None);
    assert_eq!(s.molecule, "protein");
    assert_eq!(s.gc_pct, None);
}

#[test]
fn stray_letter_below_five_percent_stays_dna_ambiguous() {
    let d = TempDir::new();
    let seq = format!("{}{}E", "A".repeat(50), "C".repeat(49));
    let p = d.write("a.fasta", &format!(">s1\n{}\n", seq));
    let s = analyze(&p, None, None);
    assert_eq!(s.molecule, "dna");
    assert_eq!(s.ambiguous_bases, 1);
    assert_eq!(s.ambiguous_pct, Some(1.0));
    assert_eq!(s.gc_pct, Some(49.5));
}

#[test]
fn protein_x_counts_for_max_n_pct() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">p1\nMKVLAAGIVGLNLGGKXXXX\n");
    let s = analyze(&p, None, Some(10.0));
    assert_eq!(s.molecule, "protein");
    assert_eq!(s.ambiguous_pct, Some(20.0));
    assert_eq!(s.warnings.len(), 1);
    assert_eq!(s.warnings[0].code, "max_n_pct");
}

#[test]
fn all_ambiguous_sequence_is_dna_with_no_gc() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">s1\nNNNN\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.molecule, "dna");
    assert_eq!(s.canonical_bases, 0);
    assert_eq!(s.gc_pct, None);
    assert_eq!(s.ambiguous_bases, 4);
    assert_eq!(s.ambiguous_pct, Some(100.0));
    assert_eq!(s.n_count, 4);
}

#[test]
fn no_letters_gives_unknown_molecule() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">s1\n----\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.molecule, "unknown");
    assert_eq!(s.gc_pct, None);
    assert_eq!(s.ambiguous_pct, None);
    assert_eq!(s.sequences, 1);
    assert_eq!(s.total_bp, 0);
}

#[test]
fn n_and_x_are_counted_per_file() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">s1\nACGTNNNX\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.n_count, 3);
    assert_eq!(s.x_count, 1);
    assert_eq!(s.ambiguous_bases, 4);
    assert_eq!(s.canonical_bases, 4);
    assert_eq!(s.ambiguous_pct, Some(50.0));
    assert_eq!(s.gc_pct, Some(50.0));
}

// ------------------------------------------------------------------ pooling

#[test]
fn pooling_across_fasta_and_fastq() {
    let d = TempDir::new();
    let fa = d.write(
        "c.fasta",
        &format!(">c1\n{}\n>c2\n{}\n", "A".repeat(100), "C".repeat(300)),
    );
    let fq = d.write("r.fastq", "@r1\nGGGG\n+\nIIII\n@r2\nTTTT\n+\n4444\n");
    let analysis = analyze_paths(&[fa, fq], Some(4), Some(50.0)).unwrap();
    let s = &analysis.summary;
    assert_eq!(s.files, 2);
    assert_eq!(s.sequences, 4);
    assert_eq!(s.total_bp, 408);
    assert_eq!(s.min_len, Some(4));
    assert_eq!(s.max_len, Some(300));
    assert_eq!(s.n50, Some(300));
    assert_eq!(s.gc_pct, Some(74.5));
    assert_eq!(s.ambiguous_bases, 0);
    assert_eq!(s.ambiguous_pct, Some(0.0));
    assert_eq!(s.fastq_reads, 2);
    assert_eq!(s.quality_bases, 8);
    assert_eq!(s.mean_quality, Some(29.5));
    assert_eq!(s.low_quality_reads, 1);
    assert_eq!(s.low_quality_pct, Some(50.0));
    assert_eq!(s.unique_sequences, 4);
    assert_eq!(s.duplicate_sequences, 0);
    assert_eq!(s.warnings, 0);
    assert!(analysis.warnings.is_empty());
    assert_eq!(analysis.options.min_len, Some(4));
    assert_eq!(analysis.options.max_n_pct, Some(50.0));
}

#[test]
fn pooled_median_and_p90() {
    let d = TempDir::new();
    let fa = d.write(
        "a.fasta",
        &format!(">s1\n{}\n>s2\n{}\n", "A".repeat(10), "A".repeat(20)),
    );
    let fb = d.write(
        "b.fasta",
        &format!(">s1\n{}\n>s2\n{}\n", "A".repeat(30), "A".repeat(40)),
    );
    let s = analyze_paths(&[fa, fb], None, None).unwrap().summary;
    assert_eq!(s.median_len, Some(25.0));
    assert_eq!(s.p90_len, Some(40));
    assert_eq!(s.n50, Some(30));
}

#[test]
fn cross_file_duplicates_counted_in_summary_only() {
    let d = TempDir::new();
    let fa = d.write("a.fasta", ">s1\nACGT\n>s2\nGGGG\n");
    let fb = d.write("b.fasta", ">s1\nACGT\n>s2\nTTTT\n");
    let analysis = analyze_paths(&[fa, fb], None, None).unwrap();
    assert_eq!(analysis.files[0].duplicate_sequences, 0);
    assert_eq!(analysis.files[1].duplicate_sequences, 0);
    assert_eq!(analysis.summary.unique_sequences, 3);
    assert_eq!(analysis.summary.duplicate_sequences, 1);
}

#[test]
fn pooled_gc_excludes_protein_files() {
    let d = TempDir::new();
    let dna = d.write("d.fasta", ">s1\nGGGGCCCC\n");
    let prot = d.write("p.fasta", ">p1\nMKVLAAGIVGLNLGGK\n");
    let analysis = analyze_paths(&[dna, prot], None, None).unwrap();
    assert_eq!(analysis.files[1].molecule, "protein");
    assert_eq!(analysis.summary.gc_pct, Some(100.0));
    assert_eq!(analysis.summary.ambiguous_bases, 0);
}

#[test]
fn pooled_gc_is_none_when_no_nucleic_files() {
    let d = TempDir::new();
    let prot = d.write("p.fasta", ">p1\nMKVLAAGIVGLNLGGK\n");
    let analysis = analyze_paths(&[prot], None, None).unwrap();
    assert_eq!(analysis.summary.gc_pct, None);
    assert_eq!(analysis.summary.mean_quality, None);
    assert_eq!(analysis.summary.low_quality_pct, None);
    assert_eq!(analysis.summary.fastq_reads, 0);
}

#[test]
fn summary_warnings_flattened_with_file_names() {
    let d = TempDir::new();
    let f1 = d.write("a.fasta", ">s1\nACGTACGTAC\n");
    let f2 = d.write("b.fasta", ">s1\nNNNN\n");
    let analysis = analyze_paths(&[f1, f2.clone()], Some(10), Some(1.0)).unwrap();
    assert_eq!(analysis.summary.warnings, 2);
    let pairs: Vec<(String, String)> = analysis
        .warnings
        .iter()
        .map(|w| (w.file.clone(), w.code.clone()))
        .collect();
    assert_eq!(
        pairs,
        vec![
            (f2.clone(), "min_len".to_string()),
            (f2, "max_n_pct".to_string())
        ]
    );
}

#[test]
fn analyze_paths_keeps_input_order() {
    let d = TempDir::new();
    let f1 = d.write("b.fasta", ">s1\nACGT\n");
    let f2 = d.write("a.fasta", ">s1\nTTTT\n");
    let analysis = analyze_paths(&[f1.clone(), f2.clone()], None, None).unwrap();
    assert_eq!(analysis.files[0].path, f1);
    assert_eq!(analysis.files[1].path, f2);
}

// ------------------------------------------------------------------ FASTA reader

#[test]
fn fasta_multiline_record_lengths() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">seq1 first\nACGTAC\nGTAC\n\n>seq2\nGGGG\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.format, "fasta");
    assert_eq!(s.sequences, 2);
    assert_eq!(s.total_bp, 14);
    assert_eq!(s.min_len, Some(4));
    assert_eq!(s.max_len, Some(10));
    assert_eq!(s.median_len, Some(7.0));
    assert_eq!(s.molecule, "dna");
    assert!(s.warnings.is_empty());
    assert!(s.quality.is_none());
}

#[test]
fn fasta_crlf_line_endings() {
    let d = TempDir::new();
    let p = d.write_bytes("crlf.fasta", b">s1\r\nACGT\r\nAC\r\n>s2\r\nTTTT\r\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.sequences, 2);
    assert_eq!(s.total_bp, 10);
}

#[test]
fn fasta_comment_lines_are_skipped() {
    let d = TempDir::new();
    let p = d.write("c.fasta", ">s1\n; a comment ACGTACGT\nACGT\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.total_bp, 4);
    assert!(s.warnings.is_empty());
}

#[test]
fn sequence_data_before_first_header_is_unrecognized() {
    let d = TempDir::new();
    let p = d.write("bad.fasta", "ACGT\n>s1\nGGGG\n");
    let err = analyze_file(&p, None, None, None).unwrap_err();
    assert!(err.0.contains("unrecognized format"), "{}", err.0);
}

#[test]
fn fasta_header_without_sequence_is_empty_sequence_warning() {
    let d = TempDir::new();
    let p = d.write("e.fasta", ">s1\n>s2\nACGT\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.sequences, 2);
    assert_eq!(s.min_len, Some(0));
    assert_eq!(s.max_len, Some(4));
    assert_eq!(s.total_bp, 4);
    assert_eq!(s.warnings.len(), 1);
    assert_eq!(s.warnings[0].code, "empty_sequence");
    assert!(s.warnings[0].message.contains("first at line 1"));
}

#[test]
fn fasta_lowercase_and_gap_characters() {
    let d = TempDir::new();
    let p = d.write("g.fasta", ">s1\nac-gt..AC*GT\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.total_bp, 8);
    assert_eq!(s.gc_pct, Some(50.0));
    assert_eq!(s.ambiguous_bases, 0);
    assert!(s.warnings.is_empty());
}

#[test]
fn fasta_invalid_characters_are_counted_and_ignored() {
    let d = TempDir::new();
    let p = d.write("i.fasta", ">s1\nAC1GT\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.total_bp, 4);
    assert_eq!(s.warnings.len(), 1);
    assert_eq!(s.warnings[0].code, "invalid_character");
    assert!(s.warnings[0].message.contains("1 non-letter character"));
    assert!(s.warnings[0].message.contains("line 2"));
}

#[test]
fn fasta_gzip_is_detected_by_magic_bytes() {
    let d = TempDir::new();
    let text = ">s1\nACGTACGT\n>s2\nGGGG\n";
    let plain = analyze(&d.write("a.fasta", text), None, None);
    let gz = analyze(&write_gz(&d, "a.fasta.gz", text), None, None);
    assert!(gz.compressed);
    assert!(!plain.compressed);
    assert_eq!(gz.sequences, plain.sequences);
    assert_eq!(gz.total_bp, plain.total_bp);
    assert_eq!(gz.gc_pct, plain.gc_pct);
    assert_eq!(gz.n50, plain.n50);
    assert_eq!(gz.molecule, plain.molecule);
}

#[test]
fn gzip_detected_even_without_gz_extension() {
    let d = TempDir::new();
    let p = write_gz(&d, "compressed.dat", ">s1\nACGT\n");
    let s = analyze(&p, None, None);
    assert!(s.compressed);
    assert_eq!(s.sequences, 1);
}

// ------------------------------------------------------------------ FASTQ reader

#[test]
fn fastq_basic_stats_and_quality() {
    let d = TempDir::new();
    let p = d.write("r.fastq", "@r1\nACGT\n+\nIIII\n@r2\nGGGGCC\n+\n555555\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.format, "fastq");
    assert_eq!(s.sequences, 2);
    assert_eq!(s.total_bp, 10);
    let q = s.quality.unwrap();
    assert_eq!(q.bases, 10);
    assert_eq!(q.mean_phred, Some(28.0));
    assert_eq!(q.low_quality_reads, 0);
    assert_eq!(q.low_quality_pct, Some(0.0));
}

#[test]
fn fastq_low_quality_read_fraction() {
    let d = TempDir::new();
    let p = d.write(
        "r.fastq",
        "@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\n4444\n@r3\nACGT\n+\n5555\n",
    );
    let s = analyze(&p, None, None);
    let q = s.quality.unwrap();
    assert_eq!(q.low_quality_reads, 1);
    assert_eq!(q.low_quality_pct, Some(33.3));
    assert_eq!(q.mean_phred, Some(26.3));
}

#[test]
fn fastq_base_weighted_mean_quality() {
    let d = TempDir::new();
    let p = d.write("r.fastq", "@r1\nACGT\n+\nIIII\n@r2\nAC\n+\n55\n");
    let q = analyze(&p, None, None).quality.unwrap();
    assert_eq!(q.mean_phred, Some(33.3));
}

#[test]
fn fastq_plus_line_may_repeat_header() {
    let d = TempDir::new();
    let p = d.write("r.fastq", "@r1\nACGT\n+r1\nIIII\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.sequences, 1);
    assert!(s.warnings.is_empty());
}

#[test]
fn fastq_length_mismatch_skips_record_and_resyncs() {
    let d = TempDir::new();
    let p = d.write("r.fastq", "@bad\nACGT\n+\nIII\n@good\nGGGG\n+\nIIII\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.sequences, 1);
    assert_eq!(s.total_bp, 4);
    assert_eq!(s.warnings.len(), 1);
    assert_eq!(s.warnings[0].code, "malformed_record");
    assert!(s.warnings[0].message.contains("length mismatch"));
    assert_eq!(s.quality.unwrap().bases, 4);
}

#[test]
fn fastq_missing_plus_line_is_malformed() {
    let d = TempDir::new();
    let p = d.write("r.fastq", "@bad\nACGT\n=\nIIII\n@good\nGGGG\n+\nIIII\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.sequences, 1);
    assert_eq!(s.warnings[0].code, "malformed_record");
    assert!(s.warnings[0].message.contains("missing '+' separator line"));
}

#[test]
fn fastq_invalid_quality_character_is_malformed() {
    let d = TempDir::new();
    let p = d.write("r.fastq", "@bad\nACGT\n+\nII I\n@good\nGGGG\n+\nIIII\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.sequences, 1);
    assert_eq!(s.warnings[0].code, "malformed_record");
    assert!(s.warnings[0].message.contains("Phred+33"));
}

#[test]
fn fastq_truncated_record_at_eof() {
    let d = TempDir::new();
    let p = d.write("r.fastq", "@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.sequences, 1);
    assert_eq!(s.warnings[0].code, "malformed_record");
    assert!(s.warnings[0].message.contains("truncated"));
}

#[test]
fn fastq_stray_line_between_records_is_malformed() {
    let d = TempDir::new();
    let p = d.write(
        "r.fastq",
        "@r1\nACGT\n+\nIIII\nnot a header\n@r2\nGGGG\n+\nIIII\n",
    );
    let s = analyze(&p, None, None);
    assert_eq!(s.sequences, 2);
    assert_eq!(s.warnings[0].code, "malformed_record");
    assert!(s.warnings[0].message.contains("expected '@' FASTQ header"));
}

#[test]
fn fastq_blank_lines_between_records_are_ignored() {
    let d = TempDir::new();
    let p = d.write("r.fastq", "@r1\nACGT\n+\nIIII\n\n@r2\nGGGG\n+\nIIII\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.sequences, 2);
    assert!(s.warnings.is_empty());
}

#[test]
fn fastq_empty_sequence_record() {
    let d = TempDir::new();
    let p = d.write("r.fastq", "@r1\n\n+\n\n@r2\nACGT\n+\nIIII\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.sequences, 2);
    assert_eq!(s.min_len, Some(0));
    assert_eq!(s.max_len, Some(4));
    assert_eq!(s.warnings.len(), 1);
    assert_eq!(s.warnings[0].code, "empty_sequence");
    assert_eq!(s.quality.unwrap().bases, 4);
}

#[test]
fn fastq_invalid_character_in_sequence() {
    let d = TempDir::new();
    let p = d.write("r.fastq", "@r1\nAC1GT\n+\nIIIII\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.total_bp, 4);
    assert_eq!(s.warnings.len(), 1);
    assert_eq!(s.warnings[0].code, "invalid_character");
    assert_eq!(s.quality.unwrap().bases, 5);
}

#[test]
fn fastq_gzip() {
    let d = TempDir::new();
    let text = "@r1\nACGT\n+\nIIII\n@r2\nGGGG\n+\n4444\n";
    let plain = analyze(&d.write("r.fastq", text), None, None);
    let gz = analyze(&write_gz(&d, "r.fastq.gz", text), None, None);
    assert!(gz.compressed);
    assert_eq!(gz.sequences, plain.sequences);
    assert_eq!(
        gz.quality.as_ref().unwrap().mean_phred,
        plain.quality.as_ref().unwrap().mean_phred
    );
    assert_eq!(gz.quality.as_ref().unwrap().low_quality_reads, 1);
}

#[test]
fn fastq_lowercase_sequences_are_normalized() {
    let d = TempDir::new();
    let p = d.write("r.fastq", "@r1\nacgt\n+\nIIII\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.molecule, "dna");
    assert_eq!(s.gc_pct, Some(50.0));
}

// ------------------------------------------------------------------ errors / empty

#[test]
fn empty_file_is_safe_with_warning() {
    let d = TempDir::new();
    let p = d.write("empty.fasta", "");
    let s = analyze(&p, None, None);
    assert_eq!(s.format, "unknown");
    assert_eq!(s.sequences, 0);
    assert_eq!(s.total_bp, 0);
    assert_eq!(s.min_len, None);
    assert_eq!(s.median_len, None);
    assert_eq!(s.n50, None);
    assert_eq!(s.gc_pct, None);
    assert!(s.quality.is_none());
    assert_eq!(s.warnings.len(), 1);
    assert_eq!(s.warnings[0].code, "empty_file");
}

#[test]
fn whitespace_only_file_is_empty() {
    let d = TempDir::new();
    let p = d.write("blank.fasta", "\n   \n\t\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.format, "unknown");
    assert_eq!(s.warnings[0].code, "empty_file");
}

#[test]
fn unrecognized_content_raises() {
    let d = TempDir::new();
    let p = d.write("notes.txt", "hello world\n");
    let err = analyze_file(&p, None, None, None).unwrap_err();
    assert!(err.0.contains("unrecognized format"));
    assert!(err.0.contains("got 'hello world'"));
}

#[test]
fn missing_file_raises() {
    let err = analyze_file("/nonexistent/path/reads.fastq", None, None, None).unwrap_err();
    assert!(err.0.contains("file not found"));
}

#[test]
fn directory_raises() {
    let d = TempDir::new();
    let err = analyze_file(d.path().to_str().unwrap(), None, None, None).unwrap_err();
    assert!(err.0.contains("is a directory"));
}

#[test]
fn corrupt_gzip_raises() {
    let d = TempDir::new();
    let mut bytes = vec![0x1f, 0x8b, 0x08, 0x00];
    for _ in 0..4 {
        bytes.extend_from_slice(b"not really a gzip stream");
    }
    let p = d.write_bytes("broken.fasta.gz", &bytes);
    let err = analyze_file(&p, None, None, None).unwrap_err();
    assert!(err.0.contains("cannot read"));
}

#[test]
fn invalid_utf8_is_replaced_not_fatal() {
    let d = TempDir::new();
    let p = d.write_bytes("latin.fasta", b">s1\nAC\xffGT\n");
    let s = analyze(&p, None, None);
    assert_eq!(s.total_bp, 4);
    assert_eq!(s.warnings[0].code, "invalid_character");
}

#[test]
fn display_path_is_used() {
    let d = TempDir::new();
    let p = d.write("a.fasta", ">s1\nACGT\n");
    let s = analyze_file(&p, Some("examples/a.fasta"), None, None).unwrap();
    assert_eq!(s.path, "examples/a.fasta");
}

#[test]
fn normalize_sequence_matches_rules() {
    use fasta_qc_lite::qc::normalize_sequence;
    let (letters, invalid) = normalize_sequence("ac-gt..AC*GT");
    assert_eq!(letters, b"ACGTACGT");
    assert_eq!(invalid, 0);
    let (letters, invalid) = normalize_sequence("AC1GT");
    assert_eq!(letters, b"ACGT");
    assert_eq!(invalid, 1);
    let (letters, invalid) = normalize_sequence("a b\tc");
    assert_eq!(letters, b"ABC");
    assert_eq!(invalid, 0);
    let (_, invalid) = normalize_sequence("AC\u{00e9}GT");
    assert_eq!(invalid, 1);
}

#[test]
fn fmt_g_matches_python_percent_g() {
    use fasta_qc_lite::qc::fmt_g;
    assert_eq!(fmt_g(2.0), "2");
    assert_eq!(fmt_g(2.5), "2.5");
    assert_eq!(fmt_g(0.0), "0");
    assert_eq!(fmt_g(100.0), "100");
    assert_eq!(fmt_g(0.001), "0.001");
    assert_eq!(fmt_g(1e-5), "1e-05");
    assert_eq!(fmt_g(1234567.0), "1.23457e+06");
    assert_eq!(fmt_g(123.456), "123.456");
}
