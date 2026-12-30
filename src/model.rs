//! Data types produced by the QC engine and consumed by the renderers.

/// One QC warning tied to a specific input file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WarningItem {
    pub file: String,
    pub code: String,
    pub message: String,
}

/// Phred+33 quality summary for one FASTQ file.
#[derive(Debug, Clone, PartialEq)]
pub struct QualityStats {
    pub bases: u64,
    pub quality_sum: u64,
    pub mean_phred: Option<f64>,
    pub low_quality_reads: u64,
    pub low_quality_pct: Option<f64>,
}

/// QC metrics for one FASTA/FASTQ file.
#[derive(Debug, Clone, PartialEq)]
pub struct FileStats {
    pub path: String,
    /// `"fasta"`, `"fastq"` or `"unknown"` (empty file).
    pub format: String,
    pub compressed: bool,
    /// `"dna"`, `"rna"`, `"protein"` or `"unknown"`.
    pub molecule: String,
    pub sequences: u64,
    pub total_bp: u64,
    pub min_len: Option<u64>,
    pub median_len: Option<f64>,
    pub p90_len: Option<u64>,
    pub max_len: Option<u64>,
    pub mean_len: Option<f64>,
    pub n50: Option<u64>,
    pub gc_pct: Option<f64>,
    pub gc_bases: u64,
    pub canonical_bases: u64,
    pub ambiguous_bases: u64,
    pub ambiguous_pct: Option<f64>,
    pub n_count: u64,
    pub x_count: u64,
    pub unique_sequences: u64,
    pub duplicate_sequences: u64,
    pub quality: Option<QualityStats>,
    pub warnings: Vec<WarningItem>,
}

/// Pooled metrics across every analyzed file.
#[derive(Debug, Clone, PartialEq)]
pub struct Summary {
    pub files: usize,
    pub sequences: u64,
    pub total_bp: u64,
    pub min_len: Option<u64>,
    pub median_len: Option<f64>,
    pub p90_len: Option<u64>,
    pub max_len: Option<u64>,
    pub mean_len: Option<f64>,
    pub n50: Option<u64>,
    pub gc_pct: Option<f64>,
    pub canonical_bases: u64,
    pub ambiguous_bases: u64,
    pub ambiguous_pct: Option<f64>,
    pub n_count: u64,
    pub x_count: u64,
    pub unique_sequences: u64,
    pub duplicate_sequences: u64,
    pub fastq_reads: u64,
    pub quality_bases: u64,
    pub mean_quality: Option<f64>,
    pub low_quality_reads: u64,
    pub low_quality_pct: Option<f64>,
    pub warnings: usize,
}

/// Threshold options echoed in reports.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Options {
    pub min_len: Option<i64>,
    pub max_n_pct: Option<f64>,
}

/// Result of analyzing one or more files.
#[derive(Debug, Clone, PartialEq)]
pub struct Analysis {
    pub files: Vec<FileStats>,
    pub summary: Summary,
    pub warnings: Vec<WarningItem>,
    pub options: Options,
}
