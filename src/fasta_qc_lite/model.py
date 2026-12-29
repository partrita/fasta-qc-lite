"""Data types produced by the QC engine and consumed by the renderers."""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class WarningItem:
    """One QC warning tied to a specific input file."""

    file: str
    code: str
    message: str


@dataclass
class QualityStats:
    """Phred+33 quality summary for one FASTQ file."""

    bases: int
    quality_sum: int = 0
    mean_phred: float | None = None
    low_quality_reads: int = 0
    low_quality_pct: float | None = None


@dataclass
class FileStats:
    """QC metrics for one FASTA/FASTQ file."""

    path: str
    format: str  # "fasta" | "fastq" | "unknown" (empty file)
    compressed: bool
    molecule: str  # "dna" | "rna" | "protein" | "unknown"
    sequences: int
    total_bp: int
    min_len: int | None
    median_len: float | None
    p90_len: int | None
    max_len: int | None
    mean_len: float | None
    n50: int | None
    gc_pct: float | None
    gc_bases: int
    canonical_bases: int
    ambiguous_bases: int
    ambiguous_pct: float | None
    n_count: int
    x_count: int
    unique_sequences: int
    duplicate_sequences: int
    quality: QualityStats | None
    warnings: list[WarningItem] = field(default_factory=list)


@dataclass
class Summary:
    """Pooled metrics across every analyzed file."""

    files: int
    sequences: int
    total_bp: int
    min_len: int | None
    median_len: float | None
    p90_len: int | None
    max_len: int | None
    mean_len: float | None
    n50: int | None
    gc_pct: float | None
    canonical_bases: int
    ambiguous_bases: int
    ambiguous_pct: float | None
    n_count: int
    x_count: int
    unique_sequences: int
    duplicate_sequences: int
    fastq_reads: int
    quality_bases: int
    mean_quality: float | None
    low_quality_reads: int
    low_quality_pct: float | None
    warnings: int


@dataclass
class Analysis:
    """Result of analyzing one or more files."""

    files: list[FileStats]
    summary: Summary
    warnings: list[WarningItem]
    options: dict[str, object] = field(default_factory=dict)
