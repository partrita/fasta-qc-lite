from __future__ import annotations

import gzip

import pytest

from fasta_qc_lite.qc import QcError, analyze_file


def _write(tmp_path, name: str, text: str):
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    return p


def _write_gz(tmp_path, name: str, text: str):
    p = tmp_path / name
    with gzip.open(p, "wt", encoding="utf-8") as fh:
        fh.write(text)
    return p


# ------------------------------------------------------------------ FASTA


def test_fasta_multiline_record_lengths(tmp_path):
    p = _write(
        tmp_path,
        "a.fasta",
        ">seq1 first\nACGTAC\nGTAC\n\n>seq2\nGGGG\n",
    )
    stats = analyze_file(p)
    assert stats.format == "fasta"
    assert stats.sequences == 2
    assert stats.total_bp == 14
    assert stats.min_len == 4
    assert stats.max_len == 10
    assert stats.median_len == 7.0
    assert stats.molecule == "dna"
    assert stats.warnings == []
    assert stats.quality is None


def test_fasta_crlf_line_endings(tmp_path):
    p = tmp_path / "crlf.fasta"
    p.write_bytes(b">s1\r\nACGT\r\nAC\r\n>s2\r\nTTTT\r\n")
    stats = analyze_file(p)
    assert stats.sequences == 2
    assert stats.total_bp == 10


def test_fasta_comment_lines_are_skipped(tmp_path):
    p = _write(tmp_path, "c.fasta", ">s1\n; a comment ACGTACGT\nACGT\n")
    stats = analyze_file(p)
    assert stats.total_bp == 4
    assert stats.warnings == []


def test_sequence_data_before_first_header_is_unrecognized(tmp_path):
    # Format detection reads the first non-blank line: stray sequence data before any '>' or '@'
    # header means the file is not FASTA/FASTQ -> exit 2 rather than a silently wrong report.
    p = _write(tmp_path, "bad.fasta", "ACGT\n>s1\nGGGG\n")
    with pytest.raises(QcError, match="unrecognized format"):
        analyze_file(p)


def test_fasta_header_without_sequence_is_empty_sequence_warning(tmp_path):
    p = _write(tmp_path, "e.fasta", ">s1\n>s2\nACGT\n")
    stats = analyze_file(p)
    assert stats.sequences == 2
    assert stats.min_len == 0
    assert stats.max_len == 4
    assert stats.total_bp == 4
    assert [w.code for w in stats.warnings] == ["empty_sequence"]
    assert "first at line 1" in stats.warnings[0].message


def test_fasta_lowercase_and_gap_characters(tmp_path):
    p = _write(tmp_path, "g.fasta", ">s1\nac-gt..AC*GT\n")
    stats = analyze_file(p)
    assert stats.total_bp == 8
    assert stats.gc_pct == 50.0
    assert stats.ambiguous_bases == 0
    assert stats.warnings == []


def test_fasta_invalid_characters_are_counted_and_ignored(tmp_path):
    p = _write(tmp_path, "i.fasta", ">s1\nAC1GT\n")
    stats = analyze_file(p)
    assert stats.total_bp == 4
    assert [w.code for w in stats.warnings] == ["invalid_character"]
    assert "1 non-letter character" in stats.warnings[0].message
    assert "line 2" in stats.warnings[0].message


def test_fasta_gzip_is_detected_by_magic_bytes(tmp_path):
    text = ">s1\nACGTACGT\n>s2\nGGGG\n"
    plain = analyze_file(_write(tmp_path, "a.fasta", text))
    gz = analyze_file(_write_gz(tmp_path, "a.fasta.gz", text))
    assert gz.compressed is True
    assert plain.compressed is False
    assert gz.sequences == plain.sequences
    assert gz.total_bp == plain.total_bp
    assert gz.gc_pct == plain.gc_pct
    assert gz.n50 == plain.n50
    assert gz.molecule == plain.molecule


def test_gzip_detected_even_without_gz_extension(tmp_path):
    p = _write_gz(tmp_path, "compressed.dat", ">s1\nACGT\n")
    stats = analyze_file(p)
    assert stats.compressed is True
    assert stats.sequences == 1


# ------------------------------------------------------------------ FASTQ


def test_fastq_basic_stats_and_quality(tmp_path):
    p = _write(
        tmp_path,
        "r.fastq",
        "@r1\nACGT\n+\nIIII\n@r2\nGGGGCC\n+\n555555\n",
    )
    stats = analyze_file(p)
    assert stats.format == "fastq"
    assert stats.sequences == 2
    assert stats.total_bp == 10
    assert stats.quality is not None
    assert stats.quality.bases == 10
    # r1: Q40 x4, r2: Q20 x6 -> base-weighted mean (160 + 120) / 10 = 28.0
    assert stats.quality.mean_phred == 28.0
    # Q20 exactly is not low quality (strictly < 20)
    assert stats.quality.low_quality_reads == 0
    assert stats.quality.low_quality_pct == 0.0


def test_fastq_low_quality_read_fraction(tmp_path):
    p = _write(
        tmp_path,
        "r.fastq",
        "@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\n4444\n@r3\nACGT\n+\n5555\n",
    )
    stats = analyze_file(p)
    assert stats.quality is not None
    # r1 Q40 (mean 40), r2 Q19 (low), r3 Q20 (not low)
    assert stats.quality.low_quality_reads == 1
    assert stats.quality.low_quality_pct == 33.3
    # (4*40 + 4*19 + 4*20) / 12 = 26.333 -> 26.3
    assert stats.quality.mean_phred == 26.3


def test_fastq_base_weighted_mean_quality(tmp_path):
    p = _write(
        tmp_path,
        "r.fastq",
        "@r1\nACGT\n+\nIIII\n@r2\nAC\n+\n55\n",
    )
    stats = analyze_file(p)
    assert stats.quality is not None
    # (4*40 + 2*20) / 6 = 33.333 -> 33.3
    assert stats.quality.mean_phred == 33.3


def test_fastq_plus_line_may_repeat_header(tmp_path):
    p = _write(tmp_path, "r.fastq", "@r1\nACGT\n+r1\nIIII\n")
    stats = analyze_file(p)
    assert stats.sequences == 1
    assert stats.warnings == []


def test_fastq_length_mismatch_skips_record_and_resyncs(tmp_path):
    p = _write(
        tmp_path,
        "r.fastq",
        "@bad\nACGT\n+\nIII\n@good\nGGGG\n+\nIIII\n",
    )
    stats = analyze_file(p)
    assert stats.sequences == 1
    assert stats.total_bp == 4
    assert [w.code for w in stats.warnings] == ["malformed_record"]
    assert "length mismatch" in stats.warnings[0].message
    assert stats.quality is not None
    assert stats.quality.bases == 4


def test_fastq_missing_plus_line_is_malformed(tmp_path):
    p = _write(
        tmp_path,
        "r.fastq",
        "@bad\nACGT\n=\nIIII\n@good\nGGGG\n+\nIIII\n",
    )
    stats = analyze_file(p)
    assert stats.sequences == 1
    assert [w.code for w in stats.warnings] == ["malformed_record"]
    assert "missing '+' separator line" in stats.warnings[0].message


def test_fastq_invalid_quality_character_is_malformed(tmp_path):
    p = _write(
        tmp_path,
        "r.fastq",
        "@bad\nACGT\n+\nII I\n@good\nGGGG\n+\nIIII\n",
    )
    stats = analyze_file(p)
    assert stats.sequences == 1
    assert [w.code for w in stats.warnings] == ["malformed_record"]
    assert "Phred+33" in stats.warnings[0].message


def test_fastq_truncated_record_at_eof(tmp_path):
    p = _write(tmp_path, "r.fastq", "@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\n")
    stats = analyze_file(p)
    assert stats.sequences == 1
    assert [w.code for w in stats.warnings] == ["malformed_record"]
    assert "truncated" in stats.warnings[0].message


def test_fastq_stray_line_between_records_is_malformed(tmp_path):
    p = _write(
        tmp_path,
        "r.fastq",
        "@r1\nACGT\n+\nIIII\nnot a header\n@r2\nGGGG\n+\nIIII\n",
    )
    stats = analyze_file(p)
    assert stats.sequences == 2
    assert [w.code for w in stats.warnings] == ["malformed_record"]
    assert "expected '@' FASTQ header" in stats.warnings[0].message


def test_fastq_blank_lines_between_records_are_ignored(tmp_path):
    p = _write(tmp_path, "r.fastq", "@r1\nACGT\n+\nIIII\n\n@r2\nGGGG\n+\nIIII\n")
    stats = analyze_file(p)
    assert stats.sequences == 2
    assert stats.warnings == []


def test_fastq_empty_sequence_record(tmp_path):
    p = _write(tmp_path, "r.fastq", "@r1\n\n+\n\n@r2\nACGT\n+\nIIII\n")
    stats = analyze_file(p)
    assert stats.sequences == 2
    assert stats.min_len == 0
    assert stats.max_len == 4
    assert [w.code for w in stats.warnings] == ["empty_sequence"]
    assert stats.quality is not None
    assert stats.quality.bases == 4


def test_fastq_invalid_character_in_sequence(tmp_path):
    p = _write(tmp_path, "r.fastq", "@r1\nAC1GT\n+\nIIIII\n")
    stats = analyze_file(p)
    assert stats.total_bp == 4
    assert [w.code for w in stats.warnings] == ["invalid_character"]
    assert stats.quality is not None
    assert stats.quality.bases == 5


def test_fastq_gzip(tmp_path):
    text = "@r1\nACGT\n+\nIIII\n@r2\nGGGG\n+\n4444\n"
    plain = analyze_file(_write(tmp_path, "r.fastq", text))
    gz = analyze_file(_write_gz(tmp_path, "r.fastq.gz", text))
    assert gz.compressed is True
    assert gz.sequences == plain.sequences == 2
    assert gz.quality is not None and plain.quality is not None
    assert gz.quality.mean_phred == plain.quality.mean_phred
    assert gz.quality.low_quality_reads == plain.quality.low_quality_reads == 1


def test_fastq_lowercase_sequences_are_normalized(tmp_path):
    p = _write(tmp_path, "r.fastq", "@r1\nacgt\n+\nIIII\n")
    stats = analyze_file(p)
    assert stats.molecule == "dna"
    assert stats.gc_pct == 50.0


# ------------------------------------------------------------------ errors / empty


def test_empty_file_is_safe_with_warning(tmp_path):
    p = _write(tmp_path, "empty.fasta", "")
    stats = analyze_file(p)
    assert stats.format == "unknown"
    assert stats.sequences == 0
    assert stats.total_bp == 0
    assert stats.min_len is None
    assert stats.median_len is None
    assert stats.n50 is None
    assert stats.gc_pct is None
    assert stats.quality is None
    assert [w.code for w in stats.warnings] == ["empty_file"]


def test_whitespace_only_file_is_empty(tmp_path):
    p = _write(tmp_path, "blank.fasta", "\n   \n\t\n")
    stats = analyze_file(p)
    assert stats.format == "unknown"
    assert [w.code for w in stats.warnings] == ["empty_file"]


def test_unrecognized_content_raises(tmp_path):
    p = _write(tmp_path, "notes.txt", "hello world\n")
    with pytest.raises(QcError, match="unrecognized format"):
        analyze_file(p)


def test_missing_file_raises():
    with pytest.raises(QcError, match="file not found"):
        analyze_file("/nonexistent/path/reads.fastq")


def test_directory_raises(tmp_path):
    with pytest.raises(QcError, match="is a directory"):
        analyze_file(tmp_path)


def test_corrupt_gzip_raises(tmp_path):
    p = tmp_path / "broken.fasta.gz"
    p.write_bytes(b"\x1f\x8b\x08\x00" + b"not really a gzip stream" * 4)
    with pytest.raises(QcError, match="cannot read"):
        analyze_file(p)


def test_truncated_gzip_raises(tmp_path):
    p = tmp_path / "trunc.fasta.gz"
    data = gzip.compress(b">s1\nACGT\n" * 50)
    p.write_bytes(data[:20])
    with pytest.raises(QcError, match="cannot read"):
        analyze_file(p)


def test_display_path_is_used(tmp_path):
    p = _write(tmp_path, "a.fasta", ">s1\nACGT\n")
    stats = analyze_file(p, display_path="examples/a.fasta")
    assert stats.path == "examples/a.fasta"
