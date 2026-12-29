"""Streaming FASTA / FASTQ (plain or gzip) QC engine — standard library only."""

from __future__ import annotations

import gzip
import hashlib
import re
import zlib
from collections import Counter
from itertools import chain
from pathlib import Path
from typing import TextIO

from .model import Analysis, FileStats, QualityStats, Summary, WarningItem
from .stats import LengthSummary, merge_histograms, summarize_lengths


class QcError(Exception):
    """Raised when an input file cannot be read or is not FASTA/FASTQ."""


DNA_CANONICAL = "ACGT"
RNA_CANONICAL = "ACGU"
AA_CANONICAL = "ACDEFGHIKLMNPQRSTVWY"
NUCLEIC_ALPHABET = frozenset("ACGTUNX")

_NON_LETTER_RE = re.compile(r"[^A-Z]")
_INVALID_RE = re.compile(r"[^A-Za-z\s\-.*]")

LOW_QUALITY_PHRED = 20.0


def _normalize_sequence(line: str) -> tuple[str, int]:
    """Return ``(uppercase residue letters, count of invalid characters)``.

    Letters are kept; whitespace and the gap/stop symbols ``-``, ``.`` and ``*`` are ignored
    without warning; any other character (digits, punctuation, non-ASCII) is counted as invalid.
    """
    invalid = len(_INVALID_RE.findall(line))
    letters = _NON_LETTER_RE.sub("", line.upper())
    return letters, invalid


def _open_stream(path: str, shown: str) -> tuple[TextIO, bool]:
    p = Path(path)
    if not p.exists():
        raise QcError(f"file not found: {shown}")
    if p.is_dir():
        raise QcError(f"is a directory: {shown}")
    try:
        with open(p, "rb") as fh:
            magic = fh.read(2)
    except OSError as exc:
        raise QcError(f"cannot read {shown}: {exc.strerror or exc}") from exc
    compressed = magic == b"\x1f\x8b"
    try:
        if compressed:
            return gzip.open(p, "rt", encoding="utf-8", errors="replace", newline=""), True
        return open(p, encoding="utf-8", errors="replace", newline=""), False
    except OSError as exc:
        raise QcError(f"cannot read {shown}: {exc.strerror or exc}") from exc


def _read_first_content_line(stream: TextIO) -> tuple[int, str] | None:
    for line_no, raw in enumerate(stream, start=1):
        if raw.strip():
            return line_no, raw
    return None


class _Accumulator:
    def __init__(self) -> None:
        self.sequences = 0
        self.hist: dict[int, int] = {}
        self.total_bp = 0
        self.letter_counts: list[int] = [0] * 26
        self.seen: set[bytes] = set()
        self.duplicates = 0
        self.quality_bases = 0
        self.quality_sum = 0
        self.low_quality_reads = 0
        self.malformed = 0
        self.first_malformed_line: int | None = None
        self.first_malformed_detail = ""
        self.empty_records = 0
        self.first_empty_line: int | None = None
        self.invalid_chars = 0
        self.first_invalid_line: int | None = None

    def add_letters(self, letters: str) -> None:
        if not letters:
            return
        counts = Counter(letters)
        for ch, count in counts.items():
            self.letter_counts[ord(ch) - 65] += count

    def add_record(
        self,
        length: int,
        digest: bytes,
        line_no: int,
        shared_seen: set[bytes] | None,
    ) -> None:
        self.sequences += 1
        self.hist[length] = self.hist.get(length, 0) + 1
        self.total_bp += length
        if length == 0:
            self.empty_records += 1
            if self.first_empty_line is None:
                self.first_empty_line = line_no
        if digest in self.seen:
            self.duplicates += 1
        else:
            self.seen.add(digest)
        if shared_seen is not None:
            shared_seen.add(digest)

    def add_malformed(self, line_no: int, detail: str) -> None:
        self.malformed += 1
        if self.first_malformed_line is None:
            self.first_malformed_line = line_no
            self.first_malformed_detail = detail

    def add_invalid(self, line_no: int, count: int) -> None:
        if count <= 0:
            return
        self.invalid_chars += count
        if self.first_invalid_line is None:
            self.first_invalid_line = line_no


def _scan_fasta(
    first_no: int,
    first_raw: str,
    stream: TextIO,
    acc: _Accumulator,
    shared_seen: set[bytes] | None,
) -> None:
    hasher = None
    record_len = 0
    record_line = first_no

    def flush() -> None:
        nonlocal hasher, record_len
        if hasher is not None:
            acc.add_record(record_len, hasher.digest(), record_line, shared_seen)
            hasher = None
            record_len = 0

    for line_no, raw in enumerate(chain([first_raw], stream), start=first_no):
        line = raw.rstrip("\r\n")
        if not line.strip():
            continue
        if line.startswith(">"):
            flush()
            hasher = hashlib.sha256()
            record_len = 0
            record_line = line_no
            continue
        if line.startswith(";"):
            continue
        if hasher is None:
            acc.add_malformed(line_no, "sequence data before the first '>' header")
            continue
        letters, invalid = _normalize_sequence(line)
        if invalid:
            acc.add_invalid(line_no, invalid)
        if letters:
            hasher.update(letters.encode("ascii"))
            record_len += len(letters)
            acc.add_letters(letters)
    flush()


def _scan_fastq(
    first_no: int,
    first_raw: str,
    stream: TextIO,
    acc: _Accumulator,
    shared_seen: set[bytes] | None,
) -> None:
    iterator = iter(enumerate(chain([first_raw], stream), start=first_no))
    for line_no, raw in iterator:
        line = raw.rstrip("\r\n")
        if not line.strip():
            continue
        if not line.startswith("@"):
            acc.add_malformed(line_no, "expected '@' FASTQ header")
            continue
        try:
            seq_no, seq_raw = next(iterator)
            _, plus_raw = next(iterator)
            _, qual_raw = next(iterator)
        except StopIteration:
            acc.add_malformed(line_no, "truncated FASTQ record at end of file")
            break
        plus_line = plus_raw.rstrip("\r\n")
        seq_line = seq_raw.rstrip("\r\n")
        qual_line = qual_raw.rstrip("\r\n")
        if not plus_line.startswith("+"):
            acc.add_malformed(line_no, "missing '+' separator line")
            continue
        if len(seq_line) != len(qual_line):
            acc.add_malformed(
                line_no,
                f"sequence/quality length mismatch ({len(seq_line)} != {len(qual_line)})",
            )
            continue
        if any(ord(ch) < 33 or ord(ch) > 126 for ch in qual_line):
            acc.add_malformed(line_no, "quality character outside Phred+33 range")
            continue
        letters, invalid = _normalize_sequence(seq_line)
        if invalid:
            acc.add_invalid(seq_no, invalid)
        if qual_line:
            q_sum = sum(ord(ch) - 33 for ch in qual_line)
            acc.quality_bases += len(qual_line)
            acc.quality_sum += q_sum
            if q_sum / len(qual_line) < LOW_QUALITY_PHRED:
                acc.low_quality_reads += 1
        if letters:
            acc.add_letters(letters)
        digest = hashlib.sha256(letters.encode("ascii")).digest()
        acc.add_record(len(letters), digest, line_no, shared_seen)


def _empty_file_stats(shown: str, compressed: bool) -> FileStats:
    return FileStats(
        path=shown,
        format="unknown",
        compressed=compressed,
        molecule="unknown",
        sequences=0,
        total_bp=0,
        min_len=None,
        median_len=None,
        p90_len=None,
        max_len=None,
        mean_len=None,
        n50=None,
        gc_pct=None,
        gc_bases=0,
        canonical_bases=0,
        ambiguous_bases=0,
        ambiguous_pct=None,
        n_count=0,
        x_count=0,
        unique_sequences=0,
        duplicate_sequences=0,
        quality=None,
        warnings=[
            WarningItem(
                file=shown,
                code="empty_file",
                message="file is empty (no FASTA/FASTQ records)",
            )
        ],
    )


def _finalize(
    shown: str,
    fmt: str,
    compressed: bool,
    acc: _Accumulator,
    min_len: int | None,
    max_n_pct: float | None,
) -> FileStats:
    lengths: LengthSummary = summarize_lengths(acc.hist)
    counts = {chr(65 + i): c for i, c in enumerate(acc.letter_counts) if c}
    total_letters = sum(acc.letter_counts)

    molecule = "unknown"
    canonical = 0
    gc_bases = 0
    gc_pct: float | None = None
    if total_letters > 0:
        other = sum(c for ch, c in counts.items() if ch not in NUCLEIC_ALPHABET)
        u_count = counts.get("U", 0)
        t_count = counts.get("T", 0)
        if other * 20 >= total_letters:
            molecule = "protein"
        elif u_count > 0 and t_count == 0:
            molecule = "rna"
        else:
            molecule = "dna"
        if molecule == "protein":
            canonical = sum(counts.get(ch, 0) for ch in AA_CANONICAL)
            gc_bases = 0
            gc_pct = None
        elif molecule == "rna":
            canonical = sum(counts.get(ch, 0) for ch in RNA_CANONICAL)
            gc_bases = counts.get("G", 0) + counts.get("C", 0)
            gc_pct = gc_bases / canonical * 100.0 if canonical else None
        else:
            canonical = sum(counts.get(ch, 0) for ch in DNA_CANONICAL)
            gc_bases = counts.get("G", 0) + counts.get("C", 0)
            gc_pct = gc_bases / canonical * 100.0 if canonical else None

    ambiguous = total_letters - canonical
    ambiguous_pct: float | None = ambiguous / total_letters * 100.0 if total_letters else None
    n_count = counts.get("N", 0)
    x_count = counts.get("X", 0)

    warnings: list[WarningItem] = []
    if acc.malformed:
        warnings.append(
            WarningItem(
                file=shown,
                code="malformed_record",
                message=(
                    f"{acc.malformed} malformed record(s) skipped "
                    f"(first at line {acc.first_malformed_line}: {acc.first_malformed_detail})"
                ),
            )
        )
    if acc.empty_records:
        warnings.append(
            WarningItem(
                file=shown,
                code="empty_sequence",
                message=(
                    f"{acc.empty_records} sequence(s) with no residues "
                    f"(first at line {acc.first_empty_line})"
                ),
            )
        )
    if acc.invalid_chars:
        warnings.append(
            WarningItem(
                file=shown,
                code="invalid_character",
                message=(
                    f"{acc.invalid_chars} non-letter character(s) ignored "
                    f"(first at line {acc.first_invalid_line})"
                ),
            )
        )
    if min_len is not None:
        short = sum(count for length, count in acc.hist.items() if length < min_len)
        if short:
            warnings.append(
                WarningItem(
                    file=shown,
                    code="min_len",
                    message=(
                        f"{short} sequence(s) shorter than --min-len {min_len} "
                        f"(min {lengths.min_len} bp)"
                    ),
                )
            )
    if max_n_pct is not None and ambiguous_pct is not None and ambiguous_pct > max_n_pct + 1e-9:
        warnings.append(
            WarningItem(
                file=shown,
                code="max_n_pct",
                message=(
                    f"ambiguous bases {ambiguous_pct:.1f}% exceed --max-n-pct {max_n_pct:g}%"
                ),
            )
        )

    quality: QualityStats | None = None
    if fmt == "fastq":
        mean_q = acc.quality_sum / acc.quality_bases if acc.quality_bases else None
        low_pct = acc.low_quality_reads / acc.sequences * 100.0 if acc.sequences else None
        quality = QualityStats(
            bases=acc.quality_bases,
            quality_sum=acc.quality_sum,
            mean_phred=round(mean_q, 1) if mean_q is not None else None,
            low_quality_reads=acc.low_quality_reads,
            low_quality_pct=round(low_pct, 1) if low_pct is not None else None,
        )

    return FileStats(
        path=shown,
        format=fmt,
        compressed=compressed,
        molecule=molecule,
        sequences=lengths.sequences,
        total_bp=lengths.total_bp,
        min_len=lengths.min_len,
        median_len=lengths.median_len,
        p90_len=lengths.p90_len,
        max_len=lengths.max_len,
        mean_len=lengths.mean_len,
        n50=lengths.n50,
        gc_pct=round(gc_pct, 1) if gc_pct is not None else None,
        gc_bases=gc_bases,
        canonical_bases=canonical,
        ambiguous_bases=ambiguous,
        ambiguous_pct=round(ambiguous_pct, 1) if ambiguous_pct is not None else None,
        n_count=n_count,
        x_count=x_count,
        unique_sequences=len(acc.seen),
        duplicate_sequences=acc.duplicates,
        quality=quality,
        warnings=warnings,
    )


def _analyze_file(
    path: str,
    *,
    display_path: str | None = None,
    min_len: int | None = None,
    max_n_pct: float | None = None,
    shared_seen: set[bytes] | None = None,
) -> tuple[FileStats, dict[int, int]]:
    shown = display_path if display_path is not None else str(path)
    stream, compressed = _open_stream(path, shown)
    acc = _Accumulator()
    try:
        first = _read_first_content_line(stream)
        if first is None:
            return _empty_file_stats(shown, compressed), {}
        first_no, first_raw = first
        head = first_raw.rstrip("\r\n")
        if head.startswith(">"):
            fmt = "fasta"
            _scan_fasta(first_no, first_raw, stream, acc, shared_seen)
        elif head.startswith("@"):
            fmt = "fastq"
            _scan_fastq(first_no, first_raw, stream, acc, shared_seen)
        else:
            raise QcError(
                f"{shown}: unrecognized format (expected FASTA '>' or FASTQ '@' header, "
                f"got {head[:20]!r})"
            )
    except QcError:
        raise
    except (OSError, EOFError, zlib.error) as exc:
        raise QcError(f"cannot read {shown}: {exc}") from exc
    finally:
        stream.close()
    stats = _finalize(shown, fmt, compressed, acc, min_len, max_n_pct)
    return stats, acc.hist


def analyze_file(
    path: str,
    *,
    display_path: str | None = None,
    min_len: int | None = None,
    max_n_pct: float | None = None,
) -> FileStats:
    """Analyze a single FASTA/FASTQ file."""
    stats, _ = _analyze_file(
        path, display_path=display_path, min_len=min_len, max_n_pct=max_n_pct
    )
    return stats


def analyze_paths(
    paths: list[str],
    *,
    min_len: int | None = None,
    max_n_pct: float | None = None,
) -> Analysis:
    """Analyze every path and pool the results into one :class:`Analysis`."""
    files: list[FileStats] = []
    hists: list[dict[int, int]] = []
    shared_seen: set[bytes] = set()
    for path in paths:
        stats, hist = _analyze_file(
            path,
            display_path=path,
            min_len=min_len,
            max_n_pct=max_n_pct,
            shared_seen=shared_seen,
        )
        files.append(stats)
        hists.append(hist)

    lengths = summarize_lengths(merge_histograms(hists))
    total_sequences = sum(f.sequences for f in files)
    nucleic = [f for f in files if f.molecule in ("dna", "rna")]
    canonical_nucleic = sum(f.canonical_bases for f in nucleic)
    gc_bases_nucleic = sum(f.gc_bases for f in nucleic)
    gc_pct = round(gc_bases_nucleic / canonical_nucleic * 100.0, 1) if canonical_nucleic else None
    canonical_all = sum(f.canonical_bases for f in files)
    ambiguous_all = sum(f.ambiguous_bases for f in files)
    total_letters = canonical_all + ambiguous_all
    ambiguous_pct = round(ambiguous_all / total_letters * 100.0, 1) if total_letters else None

    fastq_files = [f for f in files if f.format == "fastq"]
    fastq_reads = sum(f.sequences for f in fastq_files)
    quality_bases = sum(f.quality.bases for f in fastq_files if f.quality is not None)
    quality_sum = sum(f.quality.quality_sum for f in fastq_files if f.quality is not None)
    low_reads = sum(f.quality.low_quality_reads for f in fastq_files if f.quality is not None)
    mean_quality = round(quality_sum / quality_bases, 1) if quality_bases else None
    low_quality_pct = round(low_reads / fastq_reads * 100.0, 1) if fastq_reads else None

    unique_sequences = len(shared_seen)
    duplicate_sequences = total_sequences - unique_sequences
    warnings = [warning for f in files for warning in f.warnings]

    summary = Summary(
        files=len(files),
        sequences=total_sequences,
        total_bp=lengths.total_bp,
        min_len=lengths.min_len,
        median_len=lengths.median_len,
        p90_len=lengths.p90_len,
        max_len=lengths.max_len,
        mean_len=lengths.mean_len,
        n50=lengths.n50,
        gc_pct=gc_pct,
        canonical_bases=canonical_all,
        ambiguous_bases=ambiguous_all,
        ambiguous_pct=ambiguous_pct,
        n_count=sum(f.n_count for f in files),
        x_count=sum(f.x_count for f in files),
        unique_sequences=unique_sequences,
        duplicate_sequences=duplicate_sequences,
        fastq_reads=fastq_reads,
        quality_bases=quality_bases,
        mean_quality=mean_quality,
        low_quality_reads=low_reads,
        low_quality_pct=low_quality_pct,
        warnings=len(warnings),
    )
    return Analysis(
        files=files,
        summary=summary,
        warnings=warnings,
        options={"min_len": min_len, "max_n_pct": max_n_pct},
    )
