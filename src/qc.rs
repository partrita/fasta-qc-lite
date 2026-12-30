//! Streaming FASTA / FASTQ (plain or gzip) QC engine — pure Rust.

use std::collections::{BTreeMap, HashSet};
use std::fmt;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

use flate2::read::GzDecoder;

use crate::model::{Analysis, FileStats, Options, QualityStats, Summary, WarningItem};
use crate::sha256::{sha256, Sha256};
use crate::stats::{merge_histograms, round1, summarize_lengths, Hist, LengthSummary};

/// Raised when an input file cannot be read or is not FASTA/FASTQ.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QcError(pub String);

impl QcError {
    pub fn new(message: impl Into<String>) -> Self {
        QcError(message.into())
    }
}

impl fmt::Display for QcError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for QcError {}

const DNA_CANONICAL: &[u8] = b"ACGT";
const RNA_CANONICAL: &[u8] = b"ACGU";
const AA_CANONICAL: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
const NUCLEIC_ALPHABET: &[u8] = b"ACGTUNX";

const LOW_QUALITY_PHRED: f64 = 20.0;

/// Count of buffer lines consumed so far (1-based line numbers).
pub struct LineStream {
    reader: Box<dyn BufRead>,
    line_no: u64,
    shown: String,
}

impl LineStream {
    fn next_raw(&mut self) -> Option<Result<(u64, String), QcError>> {
        let mut buf = Vec::new();
        match self.reader.read_until(b'\n', &mut buf) {
            Ok(0) => None,
            Ok(_) => {
                self.line_no += 1;
                while matches!(buf.last(), Some(b'\n') | Some(b'\r')) {
                    buf.pop();
                }
                Some(Ok((
                    self.line_no,
                    String::from_utf8_lossy(&buf).into_owned(),
                )))
            }
            Err(e) => Some(Err(QcError::new(format!(
                "cannot read {}: {}",
                self.shown,
                io_strerror(&e)
            )))),
        }
    }
}

fn io_strerror(err: &io::Error) -> String {
    let text = err.to_string();
    match text.find(" (os error") {
        Some(idx) => text[..idx].to_string(),
        None => text,
    }
}

/// Return `(uppercase residue letters, count of invalid characters)`.
///
/// Letters are kept; whitespace and the gap/stop symbols `-`, `.` and `*` are ignored
/// without warning; any other character (digits, punctuation, non-ASCII) is counted as invalid.
pub fn normalize_sequence(line: &str) -> (Vec<u8>, u64) {
    let mut letters = Vec::with_capacity(line.len());
    let mut invalid: u64 = 0;
    if line.is_ascii() {
        for &b in line.as_bytes() {
            if b.is_ascii_alphabetic() {
                letters.push(b.to_ascii_uppercase());
            } else if b == b' '
                || b == b'\t'
                || b == b'\n'
                || b == b'\r'
                || b == 0x0b
                || b == 0x0c
                || b == b'-'
                || b == b'.'
                || b == b'*'
            {
                // silently ignored
            } else {
                invalid += 1;
            }
        }
    } else {
        for ch in line.chars() {
            if ch.is_ascii_alphabetic() {
                letters.push(ch.to_ascii_uppercase() as u8);
            } else {
                if !(ch.is_whitespace() || ch == '-' || ch == '.' || ch == '*') {
                    invalid += 1;
                }
                for upper in ch.to_uppercase() {
                    if upper.is_ascii_uppercase() {
                        letters.push(upper as u8);
                    }
                }
            }
        }
    }
    (letters, invalid)
}

fn open_stream(path: &str, shown: &str) -> Result<(LineStream, bool), QcError> {
    let p = Path::new(path);
    if !p.exists() {
        return Err(QcError::new(format!("file not found: {}", shown)));
    }
    if p.is_dir() {
        return Err(QcError::new(format!("is a directory: {}", shown)));
    }
    let mut file = match File::open(p) {
        Ok(f) => f,
        Err(e) => {
            return Err(QcError::new(format!(
                "cannot read {}: {}",
                shown,
                io_strerror(&e)
            )))
        }
    };
    let mut magic = [0u8; 2];
    let mut filled = 0usize;
    while filled < 2 {
        match file.read(&mut magic[filled..]) {
            Ok(0) => break,
            Ok(n) => filled += n,
            Err(e) => {
                return Err(QcError::new(format!(
                    "cannot read {}: {}",
                    shown,
                    io_strerror(&e)
                )))
            }
        }
    }
    if let Err(e) = file.seek(SeekFrom::Start(0)) {
        return Err(QcError::new(format!(
            "cannot read {}: {}",
            shown,
            io_strerror(&e)
        )));
    }
    let compressed = filled == 2 && magic[0] == 0x1f && magic[1] == 0x8b;
    let reader: Box<dyn BufRead> = if compressed {
        Box::new(BufReader::with_capacity(64 * 1024, GzDecoder::new(file)))
    } else {
        Box::new(BufReader::with_capacity(64 * 1024, file))
    };
    Ok((
        LineStream {
            reader,
            line_no: 0,
            shown: shown.to_string(),
        },
        compressed,
    ))
}

struct LineCursor<'a> {
    stream: &'a mut LineStream,
    pending: Option<(u64, String)>,
    first_no: u64,
}

impl<'a> LineCursor<'a> {
    fn new(stream: &'a mut LineStream, first_no: u64, first_raw: String) -> Self {
        LineCursor {
            stream,
            pending: Some((first_no, first_raw)),
            first_no,
        }
    }

    fn next_line(&mut self) -> Option<Result<(u64, String), QcError>> {
        if let Some(item) = self.pending.take() {
            return Some(Ok(item));
        }
        let _ = self.first_no;
        self.stream.next_raw()
    }
}

#[derive(Default)]
struct Accumulator {
    sequences: u64,
    hist: Hist,
    total_bp: u64,
    letter_counts: [u64; 26],
    seen: HashSet<[u8; 32]>,
    duplicates: u64,
    quality_bases: u64,
    quality_sum: u64,
    low_quality_reads: u64,
    malformed: u64,
    first_malformed_line: Option<u64>,
    first_malformed_detail: String,
    empty_records: u64,
    first_empty_line: Option<u64>,
    invalid_chars: u64,
    first_invalid_line: Option<u64>,
}

impl Accumulator {
    fn add_letters(&mut self, letters: &[u8]) {
        for &b in letters {
            if b.is_ascii_uppercase() {
                self.letter_counts[(b - b'A') as usize] += 1;
            }
        }
    }

    fn add_record(
        &mut self,
        length: u64,
        digest: [u8; 32],
        line_no: u64,
        shared_seen: &mut HashSet<[u8; 32]>,
    ) {
        self.sequences += 1;
        *self.hist.entry(length).or_insert(0) += 1;
        self.total_bp += length;
        if length == 0 {
            self.empty_records += 1;
            if self.first_empty_line.is_none() {
                self.first_empty_line = Some(line_no);
            }
        }
        if !self.seen.insert(digest) {
            self.duplicates += 1;
        }
        shared_seen.insert(digest);
    }

    fn add_malformed(&mut self, line_no: u64, detail: &str) {
        self.malformed += 1;
        if self.first_malformed_line.is_none() {
            self.first_malformed_line = Some(line_no);
            self.first_malformed_detail = detail.to_string();
        }
    }

    fn add_invalid(&mut self, line_no: u64, count: u64) {
        if count == 0 {
            return;
        }
        self.invalid_chars += count;
        if self.first_invalid_line.is_none() {
            self.first_invalid_line = Some(line_no);
        }
    }
}

fn scan_fasta(
    first_no: u64,
    first_raw: String,
    stream: &mut LineStream,
    acc: &mut Accumulator,
    shared_seen: &mut HashSet<[u8; 32]>,
) -> Result<(), QcError> {
    let mut hasher: Option<Sha256> = None;
    let mut record_len: u64 = 0;
    let mut record_line: u64 = first_no;
    let mut cursor = LineCursor::new(stream, first_no, first_raw);

    loop {
        let (line_no, raw) = match cursor.next_line() {
            None => break,
            Some(Ok(v)) => v,
            Some(Err(e)) => return Err(e),
        };
        if raw.trim().is_empty() {
            continue;
        }
        if raw.starts_with('>') {
            if let Some(h) = hasher.take() {
                acc.add_record(record_len, h.finalize(), record_line, shared_seen);
            }
            hasher = Some(Sha256::new());
            record_len = 0;
            record_line = line_no;
            continue;
        }
        if raw.starts_with(';') {
            continue;
        }
        if hasher.is_none() {
            acc.add_malformed(line_no, "sequence data before the first '>' header");
            continue;
        }
        let (letters, invalid) = normalize_sequence(&raw);
        if invalid > 0 {
            acc.add_invalid(line_no, invalid);
        }
        if !letters.is_empty() {
            if let Some(h) = hasher.as_mut() {
                h.update(&letters);
            }
            record_len += letters.len() as u64;
            acc.add_letters(&letters);
        }
    }
    if let Some(h) = hasher.take() {
        acc.add_record(record_len, h.finalize(), record_line, shared_seen);
    }
    Ok(())
}

fn scan_fastq(
    first_no: u64,
    first_raw: String,
    stream: &mut LineStream,
    acc: &mut Accumulator,
    shared_seen: &mut HashSet<[u8; 32]>,
) -> Result<(), QcError> {
    let mut cursor = LineCursor::new(stream, first_no, first_raw);
    loop {
        let (line_no, raw) = match cursor.next_line() {
            None => break,
            Some(Ok(v)) => v,
            Some(Err(e)) => return Err(e),
        };
        if raw.trim().is_empty() {
            continue;
        }
        if !raw.starts_with('@') {
            acc.add_malformed(line_no, "expected '@' FASTQ header");
            continue;
        }
        let seq = match cursor.next_line() {
            Some(Ok(v)) => v,
            Some(Err(e)) => return Err(e),
            None => {
                acc.add_malformed(line_no, "truncated FASTQ record at end of file");
                break;
            }
        };
        let plus = match cursor.next_line() {
            Some(Ok(v)) => v,
            Some(Err(e)) => return Err(e),
            None => {
                acc.add_malformed(line_no, "truncated FASTQ record at end of file");
                break;
            }
        };
        let qual = match cursor.next_line() {
            Some(Ok(v)) => v,
            Some(Err(e)) => return Err(e),
            None => {
                acc.add_malformed(line_no, "truncated FASTQ record at end of file");
                break;
            }
        };
        let (seq_no, seq_line) = seq;
        let plus_line = plus.1;
        let qual_line = qual.1;
        if !plus_line.starts_with('+') {
            acc.add_malformed(line_no, "missing '+' separator line");
            continue;
        }
        let seq_len = seq_line.chars().count();
        let qual_len = qual_line.chars().count();
        if seq_len != qual_len {
            acc.add_malformed(
                line_no,
                &format!(
                    "sequence/quality length mismatch ({} != {})",
                    seq_len, qual_len
                ),
            );
            continue;
        }
        let mut bad_qual = false;
        for ch in qual_line.chars() {
            let code = ch as u32;
            if !(33..=126).contains(&code) {
                bad_qual = true;
                break;
            }
        }
        if bad_qual {
            acc.add_malformed(line_no, "quality character outside Phred+33 range");
            continue;
        }
        let (letters, invalid) = normalize_sequence(&seq_line);
        if invalid > 0 {
            acc.add_invalid(seq_no, invalid);
        }
        if !qual_line.is_empty() {
            let q_sum: u64 = qual_line.chars().map(|c| c as u64 - 33).sum();
            acc.quality_bases += qual_len as u64;
            acc.quality_sum += q_sum;
            if (q_sum as f64 / qual_len as f64) < LOW_QUALITY_PHRED {
                acc.low_quality_reads += 1;
            }
        }
        if !letters.is_empty() {
            acc.add_letters(&letters);
        }
        let digest = sha256(&letters);
        acc.add_record(letters.len() as u64, digest, line_no, shared_seen);
    }
    Ok(())
}

fn empty_file_stats(shown: &str, compressed: bool) -> FileStats {
    FileStats {
        path: shown.to_string(),
        format: "unknown".to_string(),
        compressed,
        molecule: "unknown".to_string(),
        sequences: 0,
        total_bp: 0,
        min_len: None,
        median_len: None,
        p90_len: None,
        max_len: None,
        mean_len: None,
        n50: None,
        gc_pct: None,
        gc_bases: 0,
        canonical_bases: 0,
        ambiguous_bases: 0,
        ambiguous_pct: None,
        n_count: 0,
        x_count: 0,
        unique_sequences: 0,
        duplicate_sequences: 0,
        quality: None,
        warnings: vec![WarningItem {
            file: shown.to_string(),
            code: "empty_file".to_string(),
            message: "file is empty (no FASTA/FASTQ records)".to_string(),
        }],
    }
}

/// Python-like `%g` formatting (6 significant digits, trailing zeros stripped).
pub fn fmt_g(value: f64) -> String {
    if value.is_nan() {
        return "nan".to_string();
    }
    if value.is_infinite() {
        return if value > 0.0 { "inf" } else { "-inf" }.to_string();
    }
    if value == 0.0 {
        return if value.is_sign_negative() { "-0" } else { "0" }.to_string();
    }
    let precision: i32 = 6;
    let sci = format!("{:.*e}", (precision - 1) as usize, value);
    let (mantissa, exp_part) = sci.split_once('e').unwrap();
    let exp: i32 = exp_part.parse().unwrap();
    let negative = mantissa.starts_with('-');
    let digits: String = mantissa
        .trim_start_matches('-')
        .chars()
        .filter(|c| c.is_ascii_digit())
        .collect();
    let digits = digits.trim_end_matches('0');
    let digits = if digits.is_empty() { "0" } else { digits };
    let sign = if negative { "-" } else { "" };
    if exp < -4 || exp >= precision {
        let (first, rest) = digits.split_at(1);
        let mant = if rest.is_empty() {
            first.to_string()
        } else {
            format!("{}.{}", first, rest)
        };
        let exp_sign = if exp < 0 { '-' } else { '+' };
        format!("{}{}e{}{:02}", sign, mant, exp_sign, exp.abs())
    } else if exp >= 0 {
        let int_len = (exp + 1) as usize;
        if digits.len() <= int_len {
            let mut int_part = digits.to_string();
            int_part.push_str(&"0".repeat(int_len - digits.len()));
            format!("{}{}", sign, int_part)
        } else {
            format!("{}{}.{}", sign, &digits[..int_len], &digits[int_len..])
        }
    } else {
        let zeros = "0".repeat((-exp - 1) as usize);
        format!("{}0.{}{}", sign, zeros, digits)
    }
}

fn finalize_file(
    shown: &str,
    fmt: &str,
    compressed: bool,
    acc: &Accumulator,
    min_len: Option<i64>,
    max_n_pct: Option<f64>,
) -> FileStats {
    let lengths: LengthSummary = summarize_lengths(&acc.hist);
    let counts: [u64; 26] = acc.letter_counts;
    let total_letters: u64 = counts.iter().sum();

    let mut molecule = "unknown";
    let mut canonical: u64 = 0;
    let mut gc_bases: u64 = 0;
    let mut gc_pct: Option<f64> = None;
    if total_letters > 0 {
        let nucleic_sum: u64 = NUCLEIC_ALPHABET
            .iter()
            .map(|&b| counts[(b - b'A') as usize])
            .sum();
        let other = total_letters - nucleic_sum;
        let u_count = counts[(b'U' - b'A') as usize];
        let t_count = counts[(b'T' - b'A') as usize];
        if other * 20 >= total_letters {
            molecule = "protein";
        } else if u_count > 0 && t_count == 0 {
            molecule = "rna";
        } else {
            molecule = "dna";
        }
        if molecule == "protein" {
            canonical = AA_CANONICAL
                .iter()
                .map(|&b| counts[(b - b'A') as usize])
                .sum();
            gc_bases = 0;
            gc_pct = None;
        } else {
            let alphabet = if molecule == "rna" {
                RNA_CANONICAL
            } else {
                DNA_CANONICAL
            };
            canonical = alphabet.iter().map(|&b| counts[(b - b'A') as usize]).sum();
            gc_bases = counts[(b'G' - b'A') as usize] + counts[(b'C' - b'A') as usize];
            gc_pct = if canonical > 0 {
                Some(gc_bases as f64 / canonical as f64 * 100.0)
            } else {
                None
            };
        }
    }

    let ambiguous = total_letters - canonical;
    let ambiguous_pct_raw = if total_letters > 0 {
        Some(ambiguous as f64 / total_letters as f64 * 100.0)
    } else {
        None
    };
    let n_count = counts[(b'N' - b'A') as usize];
    let x_count = counts[(b'X' - b'A') as usize];

    let mut warnings: Vec<WarningItem> = Vec::new();
    if acc.malformed > 0 {
        warnings.push(WarningItem {
            file: shown.to_string(),
            code: "malformed_record".to_string(),
            message: format!(
                "{} malformed record(s) skipped (first at line {}: {})",
                acc.malformed,
                acc.first_malformed_line.unwrap_or(0),
                acc.first_malformed_detail
            ),
        });
    }
    if acc.empty_records > 0 {
        warnings.push(WarningItem {
            file: shown.to_string(),
            code: "empty_sequence".to_string(),
            message: format!(
                "{} sequence(s) with no residues (first at line {})",
                acc.empty_records,
                acc.first_empty_line.unwrap_or(0)
            ),
        });
    }
    if acc.invalid_chars > 0 {
        warnings.push(WarningItem {
            file: shown.to_string(),
            code: "invalid_character".to_string(),
            message: format!(
                "{} non-letter character(s) ignored (first at line {})",
                acc.invalid_chars,
                acc.first_invalid_line.unwrap_or(0)
            ),
        });
    }
    if let Some(min_len_value) = min_len {
        let short: u64 = acc
            .hist
            .iter()
            .filter(|(&length, _)| (length as i64) < min_len_value)
            .map(|(_, &count)| count)
            .sum();
        if short > 0 {
            warnings.push(WarningItem {
                file: shown.to_string(),
                code: "min_len".to_string(),
                message: format!(
                    "{} sequence(s) shorter than --min-len {} (min {} bp)",
                    short,
                    min_len_value,
                    lengths.min_len.unwrap_or(0)
                ),
            });
        }
    }
    if let (Some(max_n), Some(amb_pct)) = (max_n_pct, ambiguous_pct_raw) {
        if amb_pct > max_n + 1e-9 {
            warnings.push(WarningItem {
                file: shown.to_string(),
                code: "max_n_pct".to_string(),
                message: format!(
                    "ambiguous bases {:.1}% exceed --max-n-pct {}%",
                    amb_pct,
                    fmt_g(max_n)
                ),
            });
        }
    }

    let quality = if fmt == "fastq" {
        let mean_q = if acc.quality_bases > 0 {
            Some(acc.quality_sum as f64 / acc.quality_bases as f64)
        } else {
            None
        };
        let low_pct = if acc.sequences > 0 {
            Some(acc.low_quality_reads as f64 / acc.sequences as f64 * 100.0)
        } else {
            None
        };
        Some(QualityStats {
            bases: acc.quality_bases,
            quality_sum: acc.quality_sum,
            mean_phred: mean_q.map(round1),
            low_quality_reads: acc.low_quality_reads,
            low_quality_pct: low_pct.map(round1),
        })
    } else {
        None
    };

    FileStats {
        path: shown.to_string(),
        format: fmt.to_string(),
        compressed,
        molecule: molecule.to_string(),
        sequences: lengths.sequences,
        total_bp: lengths.total_bp,
        min_len: lengths.min_len,
        median_len: lengths.median_len,
        p90_len: lengths.p90_len,
        max_len: lengths.max_len,
        mean_len: lengths.mean_len,
        n50: lengths.n50,
        gc_pct: gc_pct.map(round1),
        gc_bases,
        canonical_bases: canonical,
        ambiguous_bases: ambiguous,
        ambiguous_pct: ambiguous_pct_raw.map(round1),
        n_count,
        x_count,
        unique_sequences: acc.seen.len() as u64,
        duplicate_sequences: acc.duplicates,
        quality,
        warnings,
    }
}

fn analyze_file_inner(
    path: &str,
    display_path: Option<&str>,
    min_len: Option<i64>,
    max_n_pct: Option<f64>,
    shared_seen: &mut HashSet<[u8; 32]>,
) -> Result<(FileStats, Hist), QcError> {
    let shown = display_path.unwrap_or(path);
    let (mut stream, compressed) = open_stream(path, shown)?;
    let mut acc = Accumulator::default();

    let first = loop {
        match stream.next_raw() {
            None => break None,
            Some(Ok((line_no, raw))) => {
                if !raw.trim().is_empty() {
                    break Some((line_no, raw));
                }
            }
            Some(Err(e)) => return Err(e),
        }
    };
    let Some((first_no, first_raw)) = first else {
        return Ok((empty_file_stats(shown, compressed), BTreeMap::new()));
    };
    let fmt = if first_raw.starts_with('>') {
        scan_fasta(first_no, first_raw, &mut stream, &mut acc, shared_seen)?;
        "fasta"
    } else if first_raw.starts_with('@') {
        scan_fastq(first_no, first_raw, &mut stream, &mut acc, shared_seen)?;
        "fastq"
    } else {
        let head: String = first_raw.chars().take(20).collect();
        return Err(QcError::new(format!(
            "{}: unrecognized format (expected FASTA '>' or FASTQ '@' header, got {})",
            shown,
            py_repr(&head)
        )));
    };
    let stats = finalize_file(shown, fmt, compressed, &acc, min_len, max_n_pct);
    Ok((stats, acc.hist))
}

/// Analyze a single FASTA/FASTQ file.
pub fn analyze_file(
    path: &str,
    display_path: Option<&str>,
    min_len: Option<i64>,
    max_n_pct: Option<f64>,
) -> Result<FileStats, QcError> {
    let mut shared = HashSet::new();
    let (stats, _) = analyze_file_inner(path, display_path, min_len, max_n_pct, &mut shared)?;
    Ok(stats)
}

/// Analyze every path and pool the results into one [`Analysis`].
pub fn analyze_paths(
    paths: &[String],
    min_len: Option<i64>,
    max_n_pct: Option<f64>,
) -> Result<Analysis, QcError> {
    let mut files: Vec<FileStats> = Vec::new();
    let mut hists: Vec<Hist> = Vec::new();
    let mut shared_seen: HashSet<[u8; 32]> = HashSet::new();
    for path in paths {
        let (stats, hist) =
            analyze_file_inner(path, Some(path), min_len, max_n_pct, &mut shared_seen)?;
        files.push(stats);
        hists.push(hist);
    }

    let lengths = summarize_lengths(&merge_histograms(hists.iter()));
    let total_sequences: u64 = files.iter().map(|f| f.sequences).sum();
    let nucleic: Vec<&FileStats> = files
        .iter()
        .filter(|f| f.molecule == "dna" || f.molecule == "rna")
        .collect();
    let canonical_nucleic: u64 = nucleic.iter().map(|f| f.canonical_bases).sum();
    let gc_bases_nucleic: u64 = nucleic.iter().map(|f| f.gc_bases).sum();
    let gc_pct = if canonical_nucleic > 0 {
        Some(round1(
            gc_bases_nucleic as f64 / canonical_nucleic as f64 * 100.0,
        ))
    } else {
        None
    };
    let canonical_all: u64 = files.iter().map(|f| f.canonical_bases).sum();
    let ambiguous_all: u64 = files.iter().map(|f| f.ambiguous_bases).sum();
    let total_letters = canonical_all + ambiguous_all;
    let ambiguous_pct = if total_letters > 0 {
        Some(round1(ambiguous_all as f64 / total_letters as f64 * 100.0))
    } else {
        None
    };

    let fastq_files: Vec<&FileStats> = files.iter().filter(|f| f.format == "fastq").collect();
    let fastq_reads: u64 = fastq_files.iter().map(|f| f.sequences).sum();
    let quality_bases: u64 = fastq_files
        .iter()
        .filter_map(|f| f.quality.as_ref())
        .map(|q| q.bases)
        .sum();
    let quality_sum: u64 = fastq_files
        .iter()
        .filter_map(|f| f.quality.as_ref())
        .map(|q| q.quality_sum)
        .sum();
    let low_reads: u64 = fastq_files
        .iter()
        .filter_map(|f| f.quality.as_ref())
        .map(|q| q.low_quality_reads)
        .sum();
    let mean_quality = if quality_bases > 0 {
        Some(round1(quality_sum as f64 / quality_bases as f64))
    } else {
        None
    };
    let low_quality_pct = if fastq_reads > 0 {
        Some(round1(low_reads as f64 / fastq_reads as f64 * 100.0))
    } else {
        None
    };

    let unique_sequences = shared_seen.len() as u64;
    let duplicate_sequences = total_sequences - unique_sequences;
    let warnings: Vec<WarningItem> = files.iter().flat_map(|f| f.warnings.clone()).collect();

    let summary = Summary {
        files: files.len(),
        sequences: total_sequences,
        total_bp: lengths.total_bp,
        min_len: lengths.min_len,
        median_len: lengths.median_len,
        p90_len: lengths.p90_len,
        max_len: lengths.max_len,
        mean_len: lengths.mean_len,
        n50: lengths.n50,
        gc_pct,
        canonical_bases: canonical_all,
        ambiguous_bases: ambiguous_all,
        ambiguous_pct,
        n_count: files.iter().map(|f| f.n_count).sum(),
        x_count: files.iter().map(|f| f.x_count).sum(),
        unique_sequences,
        duplicate_sequences,
        fastq_reads,
        quality_bases,
        mean_quality,
        low_quality_reads: low_reads,
        low_quality_pct,
        warnings: warnings.len(),
    };
    Ok(Analysis {
        files,
        summary,
        warnings,
        options: Options { min_len, max_n_pct },
    })
}

/// Python-style `repr()` of a string (used in the unrecognized-format error).
pub fn py_repr(text: &str) -> String {
    let use_double = text.contains('\'') && !text.contains('"');
    let quote = if use_double { '"' } else { '\'' };
    let mut out = String::with_capacity(text.len() + 2);
    out.push(quote);
    for ch in text.chars() {
        match ch {
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if c == quote => {
                out.push('\\');
                out.push(c);
            }
            c if (c as u32) < 0x20 || (c as u32) == 0x7f => {
                out.push_str(&format!("\\x{:02x}", c as u32));
            }
            c if c.is_control() => {
                out.push_str(&format!("\\u{:04x}", c as u32));
            }
            c => out.push(c),
        }
    }
    out.push(quote);
    out
}
