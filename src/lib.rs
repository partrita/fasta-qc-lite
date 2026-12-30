//! fasta-qc-lite — offline streaming FASTA/FASTQ (.gz) quality check, pure Rust.

pub mod cli;
pub mod model;
pub mod qc;
pub mod render;
pub mod sha256;
pub mod stats;

/// Crate version (kept in sync with `Cargo.toml`).
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
