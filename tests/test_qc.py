from __future__ import annotations

from fasta_qc_lite.qc import analyze_file, analyze_paths


def _write(tmp_path, name: str, text: str):
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    return p


# ------------------------------------------------------------------ duplicates


def test_exact_duplicate_sequences_are_detected(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\nACGT\n>s2\nACGT\n>s3\nacgt\n>s4\nTTTT\n")
    stats = analyze_file(p)
    assert stats.sequences == 4
    assert stats.unique_sequences == 2
    assert stats.duplicate_sequences == 2


def test_triplicate_counts_two_duplicates(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\nAAAA\n>s2\nAAAA\n>s3\nAAAA\n")
    stats = analyze_file(p)
    assert stats.unique_sequences == 1
    assert stats.duplicate_sequences == 2


# ------------------------------------------------------------------ thresholds


def test_min_len_warning_counts_short_sequences(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\n" + "A" * 50 + "\n>s2\n" + "C" * 60 + "\n>s3\n" + "G" * 150 + "\n")
    stats = analyze_file(p, min_len=100)
    codes = [w.code for w in stats.warnings]
    assert codes == ["min_len"]
    assert stats.warnings[0].message == "2 sequence(s) shorter than --min-len 100 (min 50 bp)"


def test_min_len_boundary_is_inclusive_pass(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\n" + "A" * 100 + "\n")
    stats = analyze_file(p, min_len=100)
    assert stats.warnings == []


def test_min_len_not_applied_without_option(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\nA\n")
    stats = analyze_file(p)
    assert stats.warnings == []


def test_max_n_pct_warning_when_exceeded(tmp_path):
    # 10 % ambiguous bases (10 N in 100)
    seq = "A" * 45 + "C" * 45 + "N" * 10
    p = _write(tmp_path, "a.fasta", f">s1\n{seq}\n")
    stats = analyze_file(p, max_n_pct=2.0)
    assert [w.code for w in stats.warnings] == ["max_n_pct"]
    assert stats.warnings[0].message == "ambiguous bases 10.0% exceed --max-n-pct 2%"


def test_max_n_pct_boundary_equal_is_not_a_warning(tmp_path):
    # exactly 5 % ambiguous (5 N in 100)
    seq = "A" * 50 + "C" * 45 + "N" * 5
    p = _write(tmp_path, "a.fasta", f">s1\n{seq}\n")
    stats = analyze_file(p, max_n_pct=5.0)
    assert stats.ambiguous_pct == 5.0
    assert stats.warnings == []


def test_max_n_pct_not_applied_without_option(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\nNNNN\n")
    stats = analyze_file(p)
    assert stats.warnings == []


def test_both_threshold_warnings_in_code_order(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\nNNNN\n")
    stats = analyze_file(p, min_len=10, max_n_pct=1.0)
    assert [w.code for w in stats.warnings] == ["min_len", "max_n_pct"]


# ------------------------------------------------------------------ molecule types


def test_dna_detection_and_gc(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\nGGCCAA\n")
    stats = analyze_file(p)
    assert stats.molecule == "dna"
    assert stats.gc_pct == 66.7
    assert stats.gc_bases == 4
    assert stats.canonical_bases == 6
    assert stats.ambiguous_bases == 0
    assert stats.ambiguous_pct == 0.0


def test_rna_detection_when_u_present_without_t(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\nACGUACGU\n")
    stats = analyze_file(p)
    assert stats.molecule == "rna"
    assert stats.gc_pct == 50.0
    assert stats.ambiguous_bases == 0


def test_thymine_wins_when_no_uracil(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\nACGTACGT\n")
    stats = analyze_file(p)
    assert stats.molecule == "dna"
    assert stats.gc_pct == 50.0


def test_mixed_t_and_u_is_treated_as_dna_and_u_ambiguous(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\nACGTU\n")
    stats = analyze_file(p)
    assert stats.molecule == "dna"
    assert stats.canonical_bases == 4
    assert stats.ambiguous_bases == 1
    assert stats.ambiguous_pct == 20.0


def test_only_acgn_is_dna(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\nACGN\n")
    stats = analyze_file(p)
    assert stats.molecule == "dna"
    assert stats.canonical_bases == 3
    assert stats.ambiguous_bases == 1
    assert stats.gc_pct == 66.7


def test_protein_detection(tmp_path):
    p = _write(tmp_path, "a.fasta", ">p1\nMKVLAAGIVGLNLGGKX\n")
    stats = analyze_file(p)
    assert stats.molecule == "protein"
    assert stats.gc_pct is None
    assert stats.gc_bases == 0
    assert stats.canonical_bases == 16
    assert stats.ambiguous_bases == 1
    assert stats.x_count == 1
    assert stats.ambiguous_pct == 5.9


def test_protein_threshold_five_percent_boundary(tmp_path):
    seq = "A" * 95 + "E" * 5  # 5 % non-nucleic letters -> protein
    p = _write(tmp_path, "a.fasta", f">s1\n{seq}\n")
    stats = analyze_file(p)
    assert stats.molecule == "protein"
    assert stats.gc_pct is None


def test_stray_letter_below_five_percent_stays_dna_ambiguous(tmp_path):
    seq = "A" * 50 + "C" * 49 + "E"
    p = _write(tmp_path, "a.fasta", f">s1\n{seq}\n")
    stats = analyze_file(p)
    assert stats.molecule == "dna"
    assert stats.ambiguous_bases == 1
    assert stats.ambiguous_pct == 1.0
    assert stats.gc_pct == 49.5


def test_protein_x_counts_for_max_n_pct(tmp_path):
    p = _write(tmp_path, "a.fasta", ">p1\nMKVLAAGIVGLNLGGKXXXX\n")
    stats = analyze_file(p, max_n_pct=10.0)
    assert stats.molecule == "protein"
    # 4 X of 20 letters = 20 %
    assert stats.ambiguous_pct == 20.0
    assert [w.code for w in stats.warnings] == ["max_n_pct"]


def test_all_ambiguous_sequence_is_dna_with_no_gc(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\nNNNN\n")
    stats = analyze_file(p)
    assert stats.molecule == "dna"
    assert stats.canonical_bases == 0
    assert stats.gc_pct is None
    assert stats.ambiguous_bases == 4
    assert stats.ambiguous_pct == 100.0
    assert stats.n_count == 4


def test_no_letters_gives_unknown_molecule(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\n----\n")
    stats = analyze_file(p)
    assert stats.molecule == "unknown"
    assert stats.gc_pct is None
    assert stats.ambiguous_pct is None
    assert stats.sequences == 1
    assert stats.total_bp == 0


def test_n_and_x_are_counted_per_file(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\nACGTNNNX\n")
    stats = analyze_file(p)
    assert stats.n_count == 3
    assert stats.x_count == 1
    assert stats.ambiguous_bases == 4
    assert stats.canonical_bases == 4
    assert stats.ambiguous_pct == 50.0
    assert stats.gc_pct == 50.0


# ------------------------------------------------------------------ pooling


def test_pooling_across_fasta_and_fastq(tmp_path):
    fa = _write(tmp_path, "c.fasta", ">c1\n" + "A" * 100 + "\n>c2\n" + "C" * 300 + "\n")
    fq = _write(tmp_path, "r.fastq", "@r1\nGGGG\n+\nIIII\n@r2\nTTTT\n+\n4444\n")
    analysis = analyze_paths([str(fa), str(fq)], min_len=4, max_n_pct=50.0)
    s = analysis.summary
    assert s.files == 2
    assert s.sequences == 4
    assert s.total_bp == 408
    assert s.min_len == 4
    assert s.max_len == 300
    assert s.n50 == 300
    # gc: fasta G+C = 300 / 400 canonical; fastq G+C = 4/8 -> 304/408 = 74.5 %
    assert s.gc_pct == 74.5
    assert s.ambiguous_bases == 0
    assert s.ambiguous_pct == 0.0
    assert s.fastq_reads == 2
    assert s.quality_bases == 8
    assert s.mean_quality == 29.5
    assert s.low_quality_reads == 1
    assert s.low_quality_pct == 50.0
    assert s.unique_sequences == 4
    assert s.duplicate_sequences == 0
    assert s.warnings == 0
    assert analysis.warnings == []
    assert analysis.options == {"min_len": 4, "max_n_pct": 50.0}


def test_pooled_median_and_p90(tmp_path):
    fa = _write(tmp_path, "a.fasta", ">s1\n" + "A" * 10 + "\n>s2\n" + "A" * 20 + "\n")
    fb = _write(tmp_path, "b.fasta", ">s1\n" + "A" * 30 + "\n>s2\n" + "A" * 40 + "\n")
    s = analyze_paths([str(fa), str(fb)]).summary
    assert s.median_len == 25.0
    assert s.p90_len == 40
    assert s.n50 == 30


def test_cross_file_duplicates_counted_in_summary_only(tmp_path):
    fa = _write(tmp_path, "a.fasta", ">s1\nACGT\n>s2\nGGGG\n")
    fb = _write(tmp_path, "b.fasta", ">s1\nACGT\n>s2\nTTTT\n")
    analysis = analyze_paths([str(fa), str(fb)])
    assert analysis.files[0].duplicate_sequences == 0
    assert analysis.files[1].duplicate_sequences == 0
    assert analysis.summary.unique_sequences == 3
    assert analysis.summary.duplicate_sequences == 1


def test_pooled_gc_excludes_protein_files(tmp_path):
    dna = _write(tmp_path, "d.fasta", ">s1\nGGGGCCCC\n")  # 100 % GC
    prot = _write(tmp_path, "p.fasta", ">p1\nMKVLAAGIVGLNLGGK\n")
    analysis = analyze_paths([str(dna), str(prot)])
    assert analysis.files[1].molecule == "protein"
    assert analysis.summary.gc_pct == 100.0
    # ambiguous pooled over all letters: protein has 0 ambiguous here
    assert analysis.summary.ambiguous_bases == 0


def test_pooled_gc_is_none_when_no_nucleic_files(tmp_path):
    prot = _write(tmp_path, "p.fasta", ">p1\nMKVLAAGIVGLNLGGK\n")
    analysis = analyze_paths([str(prot)])
    assert analysis.summary.gc_pct is None
    assert analysis.summary.mean_quality is None
    assert analysis.summary.low_quality_pct is None
    assert analysis.summary.fastq_reads == 0


def test_summary_warnings_flattened_with_file_names(tmp_path):
    f1 = _write(tmp_path, "a.fasta", ">s1\nACGTACGTAC\n")
    f2 = _write(tmp_path, "b.fasta", ">s1\nNNNN\n")
    analysis = analyze_paths([str(f1), str(f2)], min_len=10, max_n_pct=1.0)
    assert analysis.summary.warnings == 2
    assert [(w.file, w.code) for w in analysis.warnings] == [
        (str(f2), "min_len"),
        (str(f2), "max_n_pct"),
    ]


def test_analyze_paths_keeps_input_order(tmp_path):
    f1 = _write(tmp_path, "b.fasta", ">s1\nACGT\n")
    f2 = _write(tmp_path, "a.fasta", ">s1\nTTTT\n")
    analysis = analyze_paths([str(f1), str(f2)])
    assert [f.path for f in analysis.files] == [str(f1), str(f2)]
