//! Render an [`Analysis`] as text, Markdown or JSON.

use crate::model::{Analysis, FileStats, Summary, WarningItem};
use crate::qc::fmt_g;
use crate::VERSION;

// --------------------------------------------------------------------------- helpers

/// Format an integer with thousands separators (`f"{value:,}"`).
pub fn comma_u128(value: u128) -> String {
    let digits = value.to_string();
    let mut out = String::with_capacity(digits.len() + digits.len() / 3);
    let len = digits.len();
    for (i, ch) in digits.chars().enumerate() {
        if i > 0 && (len - i) % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

fn fmt_int(value: Option<u64>) -> String {
    match value {
        None => "n/a".to_string(),
        Some(v) => comma_u128(v as u128),
    }
}

fn fmt_one(value: Option<f64>) -> String {
    match value {
        None => "n/a".to_string(),
        Some(v) => {
            if v.is_nan() {
                return "nan".to_string();
            }
            let text = format!("{:.1}", v);
            let (sign, body) = if let Some(rest) = text.strip_prefix('-') {
                ("-", rest)
            } else {
                ("", text.as_str())
            };
            let (int_part, frac) = body.split_once('.').unwrap_or((body, "0"));
            let int_num: u128 = int_part.parse().unwrap_or(0);
            format!("{}{}.{}", sign, comma_u128(int_num), frac)
        }
    }
}

fn fmt_pct(value: Option<f64>) -> String {
    match value {
        None => "n/a".to_string(),
        Some(v) => format!("{:.1}%", v),
    }
}

fn molecule_label(value: &str) -> &str {
    match value {
        "dna" => "DNA",
        "rna" => "RNA",
        "protein" => "AA",
        _ => value,
    }
}

fn ljust(text: &str, width: usize) -> String {
    let n = text.chars().count();
    if n >= width {
        text.to_string()
    } else {
        format!("{}{}", text, " ".repeat(width - n))
    }
}

fn rjust(text: &str, width: usize) -> String {
    let n = text.chars().count();
    if n >= width {
        text.to_string()
    } else {
        format!("{}{}", " ".repeat(width - n), text)
    }
}

fn table(headers: &[&str], rows: &[Vec<String>], aligns: &[char], indent: &str) -> Vec<String> {
    let mut widths: Vec<usize> = headers.iter().map(|h| h.chars().count()).collect();
    for row in rows {
        for (i, cell) in row.iter().enumerate() {
            widths[i] = widths[i].max(cell.chars().count());
        }
    }
    let fmt = |cell: &str, i: usize| -> String {
        match aligns[i] {
            'r' => rjust(cell, widths[i]),
            'c' => {
                let pad = widths[i].saturating_sub(cell.chars().count());
                let left = pad / 2;
                let right = pad - left;
                format!("{}{}{}", " ".repeat(left), cell, " ".repeat(right))
            }
            _ => ljust(cell, widths[i]),
        }
    };
    let mut lines: Vec<String> = Vec::new();
    let header_line: String = headers
        .iter()
        .enumerate()
        .map(|(i, h)| fmt(h, i))
        .collect::<Vec<_>>()
        .join("  ");
    lines.push(format!("{}{}", indent, header_line.trim_end()));
    for row in rows {
        let line: String = row
            .iter()
            .enumerate()
            .map(|(i, c)| fmt(c, i))
            .collect::<Vec<_>>()
            .join("  ");
        lines.push(format!("{}{}", indent, line.trim_end()));
    }
    lines
}

fn md_code(text: &str) -> String {
    let safe = text.replace('|', "\\|");
    if safe.contains('`') {
        format!("`` {} ``", safe)
    } else {
        format!("`{}`", safe)
    }
}

fn md_text(text: &str) -> String {
    let mut escaped = String::with_capacity(text.len());
    for ch in text.chars() {
        match ch {
            '&' => escaped.push_str("&amp;"),
            '<' => escaped.push_str("&lt;"),
            '>' => escaped.push_str("&gt;"),
            _ => escaped.push(ch),
        }
    }
    escaped.replace('|', "\\|")
}

fn md_table(headers: &[&str], rows: &[Vec<String>], aligns: &[char]) -> Vec<String> {
    let sep = |align: char| -> &'static str {
        match align {
            'r' => "---:",
            'c' => ":---:",
            _ => "---",
        }
    };
    let mut lines = vec![
        format!("| {} |", headers.join(" | ")),
        format!(
            "| {} |",
            aligns
                .iter()
                .map(|&a| sep(a))
                .collect::<Vec<_>>()
                .join(" | ")
        ),
    ];
    for row in rows {
        lines.push(format!("| {} |", row.join(" | ")));
    }
    lines
}

fn threshold_text(analysis: &Analysis) -> Option<String> {
    let mut parts: Vec<String> = Vec::new();
    if let Some(min_len) = analysis.options.min_len {
        parts.push(format!("--min-len {}", min_len));
    }
    if let Some(max_n_pct) = analysis.options.max_n_pct {
        parts.push(format!("--max-n-pct {}%", fmt_g(max_n_pct)));
    }
    if parts.is_empty() {
        None
    } else {
        Some(parts.join(" · "))
    }
}

fn pooled_lines_text(summary: &Summary) -> Vec<String> {
    let mut lines: Vec<String> = Vec::new();
    lines.push(format!(
        "  Length       : min {} · median {} · p90 {} · max {} · mean {} · N50 {}",
        fmt_int(summary.min_len),
        fmt_one(summary.median_len),
        fmt_int(summary.p90_len),
        fmt_int(summary.max_len),
        fmt_one(summary.mean_len),
        fmt_int(summary.n50)
    ));
    lines.push(format!(
        "  Total        : {} bp · {} sequences · {} unique · {} duplicate",
        comma_u128(summary.total_bp as u128),
        summary.sequences,
        comma_u128(summary.unique_sequences as u128),
        comma_u128(summary.duplicate_sequences as u128)
    ));
    lines.push(format!(
        "  Composition  : GC {} · ambiguous {} (N {} · X {})",
        fmt_pct(summary.gc_pct),
        fmt_pct(summary.ambiguous_pct),
        comma_u128(summary.n_count as u128),
        comma_u128(summary.x_count as u128)
    ));
    if summary.quality_bases > 0 || summary.fastq_reads > 0 {
        lines.push(format!(
            "  Quality      : mean Phred {} · Q<20 reads {}/{} ({})",
            fmt_one(summary.mean_quality),
            summary.low_quality_reads,
            summary.fastq_reads,
            fmt_pct(summary.low_quality_pct)
        ));
    }
    lines
}

// --------------------------------------------------------------------------- text

pub fn render_text(analysis: &Analysis, exit_code: i32) -> String {
    let summary = &analysis.summary;
    let mut lines: Vec<String> = Vec::new();
    lines.push(format!(
        "fasta-qc-lite {} — FASTA/FASTQ quality report",
        VERSION
    ));
    lines.push(String::new());
    lines.push(format!("Files analyzed : {}", summary.files));
    lines.push(format!(
        "Sequences      : {}",
        comma_u128(summary.sequences as u128)
    ));
    lines.push(format!(
        "Total bases    : {} bp",
        comma_u128(summary.total_bp as u128)
    ));
    if let Some(thresholds) = threshold_text(analysis) {
        lines.push(format!("Thresholds     : {}", thresholds));
    }
    lines.push(format!("Warnings       : {}", summary.warnings));
    if exit_code == 1 {
        lines.push(format!(
            "Warning gate   : FAILED ({} warning(s), --fail-on-warn)",
            summary.warnings
        ));
    }

    lines.push(String::new());
    lines.push("Length distribution (bp)".to_string());
    let rows: Vec<Vec<String>> = analysis
        .files
        .iter()
        .map(|f| {
            vec![
                f.path.clone(),
                comma_u128(f.sequences as u128),
                fmt_int(f.min_len),
                fmt_one(f.median_len),
                fmt_int(f.p90_len),
                fmt_int(f.max_len),
                fmt_int(Some(f.total_bp)),
                fmt_int(f.n50),
            ]
        })
        .collect();
    lines.extend(table(
        &[
            "FILE",
            "SEQUENCES",
            "MIN",
            "MEDIAN",
            "P90",
            "MAX",
            "TOTAL BP",
            "N50",
        ],
        &rows,
        &['l', 'r', 'r', 'r', 'r', 'r', 'r', 'r'],
        "  ",
    ));

    lines.push(String::new());
    lines.push("Composition & duplicates".to_string());
    let rows: Vec<Vec<String>> = analysis
        .files
        .iter()
        .map(|f| {
            vec![
                f.path.clone(),
                molecule_label(&f.molecule).to_string(),
                fmt_pct(f.gc_pct),
                fmt_pct(f.ambiguous_pct),
                comma_u128(f.n_count as u128),
                comma_u128(f.x_count as u128),
                comma_u128(f.unique_sequences as u128),
                comma_u128(f.duplicate_sequences as u128),
            ]
        })
        .collect();
    lines.extend(table(
        &[
            "FILE", "MOLECULE", "GC%", "AMBIG%", "N", "X", "UNIQUE", "DUP",
        ],
        &rows,
        &['l', 'l', 'r', 'r', 'r', 'r', 'r', 'r'],
        "  ",
    ));

    let fastq_files: Vec<&FileStats> = analysis
        .files
        .iter()
        .filter(|f| f.format == "fastq")
        .collect();
    if !fastq_files.is_empty() {
        lines.push(String::new());
        lines.push("Quality (FASTQ, Phred+33; low quality = read mean Phred < 20)".to_string());
        let rows: Vec<Vec<String>> = fastq_files
            .iter()
            .map(|f| match &f.quality {
                Some(q) => vec![
                    f.path.clone(),
                    comma_u128(f.sequences as u128),
                    fmt_one(q.mean_phred),
                    comma_u128(q.low_quality_reads as u128),
                    fmt_pct(q.low_quality_pct),
                ],
                None => vec![
                    f.path.clone(),
                    comma_u128(f.sequences as u128),
                    fmt_one(None),
                    "0".to_string(),
                    fmt_pct(None),
                ],
            })
            .collect();
        lines.extend(table(
            &["FILE", "READS", "MEAN PHRED", "Q<20 READS", "Q<20 %"],
            &rows,
            &['l', 'r', 'r', 'r', 'r'],
            "  ",
        ));
    }

    if analysis.files.len() > 1 {
        lines.push(String::new());
        lines.push(format!(
            "All files (pooled, {} files)",
            analysis.files.len()
        ));
        lines.extend(pooled_lines_text(summary));
    }

    if !analysis.warnings.is_empty() {
        lines.push(String::new());
        lines.push(format!("Warnings ({})", analysis.warnings.len()));
        for warning in &analysis.warnings {
            lines.push(format!(
                "  {} [{}] {}",
                warning.file, warning.code, warning.message
            ));
        }
    }

    lines.join("\n") + "\n"
}

// ----------------------------------------------------------------------- markdown

fn md_warning(warning: &WarningItem) -> String {
    format!(
        "- {} · **{}** · {}",
        md_code(&warning.file),
        md_text(&warning.code),
        md_text(&warning.message)
    )
}

pub fn render_markdown(analysis: &Analysis, exit_code: i32) -> String {
    let summary = &analysis.summary;
    let mut lines: Vec<String> = Vec::new();
    lines.push("## fasta-qc-lite — FASTA/FASTQ quality report".to_string());
    lines.push(String::new());
    lines.push(format!(
        "**{} file(s)** · **{} sequences** · **{} bp** · warnings: **{}**",
        summary.files,
        comma_u128(summary.sequences as u128),
        comma_u128(summary.total_bp as u128),
        summary.warnings
    ));
    if let Some(thresholds) = threshold_text(analysis) {
        lines.push(String::new());
        lines.push(format!("Thresholds: {}", thresholds));
    }
    if exit_code == 1 {
        lines.push(String::new());
        lines.push(format!(
            "> **Warning gate: FAILED** — {} warning(s) with `--fail-on-warn`.",
            summary.warnings
        ));
    }
    lines.push(String::new());

    lines.push("### Length distribution (bp)".to_string());
    lines.push(String::new());
    let rows: Vec<Vec<String>> = analysis
        .files
        .iter()
        .map(|f| {
            vec![
                md_code(&f.path),
                comma_u128(f.sequences as u128),
                fmt_int(f.min_len),
                fmt_one(f.median_len),
                fmt_int(f.p90_len),
                fmt_int(f.max_len),
                fmt_int(Some(f.total_bp)),
                fmt_int(f.n50),
            ]
        })
        .collect();
    lines.extend(md_table(
        &[
            "File",
            "Sequences",
            "Min",
            "Median",
            "P90",
            "Max",
            "Total bp",
            "N50",
        ],
        &rows,
        &['l', 'r', 'r', 'r', 'r', 'r', 'r', 'r'],
    ));
    lines.push(String::new());

    lines.push("### Composition & duplicates".to_string());
    lines.push(String::new());
    let rows: Vec<Vec<String>> = analysis
        .files
        .iter()
        .map(|f| {
            vec![
                md_code(&f.path),
                molecule_label(&f.molecule).to_string(),
                fmt_pct(f.gc_pct),
                fmt_pct(f.ambiguous_pct),
                comma_u128(f.n_count as u128),
                comma_u128(f.x_count as u128),
                comma_u128(f.unique_sequences as u128),
                comma_u128(f.duplicate_sequences as u128),
            ]
        })
        .collect();
    lines.extend(md_table(
        &[
            "File",
            "Molecule",
            "GC%",
            "Ambiguous %",
            "N",
            "X",
            "Unique",
            "Duplicates",
        ],
        &rows,
        &['l', 'l', 'r', 'r', 'r', 'r', 'r', 'r'],
    ));
    lines.push(String::new());

    let fastq_files: Vec<&FileStats> = analysis
        .files
        .iter()
        .filter(|f| f.format == "fastq")
        .collect();
    if !fastq_files.is_empty() {
        lines.push("### Quality (FASTQ)".to_string());
        lines.push(String::new());
        let rows: Vec<Vec<String>> = fastq_files
            .iter()
            .map(|f| match &f.quality {
                Some(q) => vec![
                    md_code(&f.path),
                    comma_u128(f.sequences as u128),
                    fmt_one(q.mean_phred),
                    comma_u128(q.low_quality_reads as u128),
                    fmt_pct(q.low_quality_pct),
                ],
                None => vec![
                    md_code(&f.path),
                    comma_u128(f.sequences as u128),
                    fmt_one(None),
                    "0".to_string(),
                    fmt_pct(None),
                ],
            })
            .collect();
        lines.extend(md_table(
            &["File", "Reads", "Mean Phred", "Q<20 reads", "Q<20 %"],
            &rows,
            &['l', 'r', 'r', 'r', 'r'],
        ));
        lines.push(String::new());
    }

    if analysis.files.len() > 1 {
        lines.push(format!(
            "### All files (pooled, {} files)",
            analysis.files.len()
        ));
        lines.push(String::new());
        lines.push(format!(
            "- **Length**: min {} · median {} · p90 {} · max {} · mean {} · N50 {}",
            fmt_int(summary.min_len),
            fmt_one(summary.median_len),
            fmt_int(summary.p90_len),
            fmt_int(summary.max_len),
            fmt_one(summary.mean_len),
            fmt_int(summary.n50)
        ));
        lines.push(format!(
            "- **Total**: {} bp · {} sequences · {} unique · {} duplicate",
            comma_u128(summary.total_bp as u128),
            comma_u128(summary.sequences as u128),
            comma_u128(summary.unique_sequences as u128),
            comma_u128(summary.duplicate_sequences as u128)
        ));
        lines.push(format!(
            "- **Composition**: GC {} · ambiguous {} (N {} · X {})",
            fmt_pct(summary.gc_pct),
            fmt_pct(summary.ambiguous_pct),
            comma_u128(summary.n_count as u128),
            comma_u128(summary.x_count as u128)
        ));
        if summary.quality_bases > 0 || summary.fastq_reads > 0 {
            lines.push(format!(
                "- **Quality**: mean Phred {} · Q<20 reads {}/{} ({})",
                fmt_one(summary.mean_quality),
                summary.low_quality_reads,
                summary.fastq_reads,
                fmt_pct(summary.low_quality_pct)
            ));
        }
        lines.push(String::new());
    }

    lines.push(format!("### Warnings ({})", analysis.warnings.len()));
    lines.push(String::new());
    if !analysis.warnings.is_empty() {
        for warning in &analysis.warnings {
            lines.push(md_warning(warning));
        }
    } else {
        lines.push("None.".to_string());
    }
    lines.push(String::new());
    lines.push("---".to_string());
    lines.push(format!("<sub>fasta-qc-lite {}</sub>", VERSION));
    lines.join("\n") + "\n"
}

// --------------------------------------------------------------------------- json

/// Minimal JSON value tree with Python-compatible pretty printing.
#[derive(Debug, Clone)]
pub enum JVal {
    Null,
    Bool(bool),
    Int(i64),
    UInt(u64),
    Float(f64),
    Str(String),
    Arr(Vec<JVal>),
    Obj(Vec<(String, JVal)>),
}

pub fn json_escape(text: &str) -> String {
    let mut out = String::with_capacity(text.len() + 2);
    for ch in text.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\u{08}' => out.push_str("\\b"),
            '\u{0c}' => out.push_str("\\f"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

pub fn py_float_repr(value: f64) -> String {
    if value.is_nan() {
        return "NaN".to_string();
    }
    if value.is_infinite() {
        return if value > 0.0 {
            "Infinity".to_string()
        } else {
            "-Infinity".to_string()
        };
    }
    let text = format!("{}", value);
    if text.contains('.') || text.contains('e') || text.contains('E') {
        text
    } else {
        format!("{}.0", text)
    }
}

fn dump_json(value: &JVal, indent: usize, out: &mut String) {
    match value {
        JVal::Null => out.push_str("null"),
        JVal::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
        JVal::Int(v) => out.push_str(&v.to_string()),
        JVal::UInt(v) => out.push_str(&v.to_string()),
        JVal::Float(v) => out.push_str(&py_float_repr(*v)),
        JVal::Str(s) => {
            out.push('"');
            out.push_str(&json_escape(s));
            out.push('"');
        }
        JVal::Arr(items) => {
            if items.is_empty() {
                out.push_str("[]");
                return;
            }
            out.push_str("[\n");
            let inner = indent + 2;
            for (i, item) in items.iter().enumerate() {
                out.push_str(&" ".repeat(inner));
                dump_json(item, inner, out);
                if i + 1 < items.len() {
                    out.push(',');
                }
                out.push('\n');
            }
            out.push_str(&" ".repeat(indent));
            out.push(']');
        }
        JVal::Obj(entries) => {
            if entries.is_empty() {
                out.push_str("{}");
                return;
            }
            out.push_str("{\n");
            let inner = indent + 2;
            for (i, (key, val)) in entries.iter().enumerate() {
                out.push_str(&" ".repeat(inner));
                out.push('"');
                out.push_str(&json_escape(key));
                out.push_str("\": ");
                dump_json(val, inner, out);
                if i + 1 < entries.len() {
                    out.push(',');
                }
                out.push('\n');
            }
            out.push_str(&" ".repeat(indent));
            out.push('}');
        }
    }
}

pub fn dump_pretty(value: &JVal) -> String {
    let mut out = String::new();
    dump_json(value, 0, &mut out);
    out
}

fn opt_u64(v: Option<u64>) -> JVal {
    match v {
        Some(x) => JVal::UInt(x),
        None => JVal::Null,
    }
}

fn opt_f64(v: Option<f64>) -> JVal {
    match v {
        Some(x) => JVal::Float(x),
        None => JVal::Null,
    }
}

fn file_json(f: &FileStats) -> JVal {
    let quality = match &f.quality {
        None => JVal::Null,
        Some(q) => JVal::Obj(vec![
            ("bases".to_string(), JVal::UInt(q.bases)),
            ("mean_phred".to_string(), opt_f64(q.mean_phred)),
            (
                "low_quality_reads".to_string(),
                JVal::UInt(q.low_quality_reads),
            ),
            ("low_quality_pct".to_string(), opt_f64(q.low_quality_pct)),
        ]),
    };
    let warnings = f
        .warnings
        .iter()
        .map(|w| {
            JVal::Obj(vec![
                ("code".to_string(), JVal::Str(w.code.clone())),
                ("message".to_string(), JVal::Str(w.message.clone())),
            ])
        })
        .collect();
    JVal::Obj(vec![
        ("path".to_string(), JVal::Str(f.path.clone())),
        ("format".to_string(), JVal::Str(f.format.clone())),
        ("compressed".to_string(), JVal::Bool(f.compressed)),
        ("molecule".to_string(), JVal::Str(f.molecule.clone())),
        ("sequences".to_string(), JVal::UInt(f.sequences)),
        ("total_bp".to_string(), JVal::UInt(f.total_bp)),
        ("min_len".to_string(), opt_u64(f.min_len)),
        ("median_len".to_string(), opt_f64(f.median_len)),
        ("p90_len".to_string(), opt_u64(f.p90_len)),
        ("max_len".to_string(), opt_u64(f.max_len)),
        ("mean_len".to_string(), opt_f64(f.mean_len)),
        ("n50".to_string(), opt_u64(f.n50)),
        ("gc_pct".to_string(), opt_f64(f.gc_pct)),
        ("gc_bases".to_string(), JVal::UInt(f.gc_bases)),
        ("canonical_bases".to_string(), JVal::UInt(f.canonical_bases)),
        ("ambiguous_bases".to_string(), JVal::UInt(f.ambiguous_bases)),
        ("ambiguous_pct".to_string(), opt_f64(f.ambiguous_pct)),
        ("n_count".to_string(), JVal::UInt(f.n_count)),
        ("x_count".to_string(), JVal::UInt(f.x_count)),
        (
            "unique_sequences".to_string(),
            JVal::UInt(f.unique_sequences),
        ),
        (
            "duplicate_sequences".to_string(),
            JVal::UInt(f.duplicate_sequences),
        ),
        ("quality".to_string(), quality),
        ("warnings".to_string(), JVal::Arr(warnings)),
    ])
}

pub fn analysis_to_jval(analysis: &Analysis, exit_code: i32) -> JVal {
    let s = &analysis.summary;
    let options = JVal::Obj(vec![
        (
            "min_len".to_string(),
            match analysis.options.min_len {
                Some(v) => JVal::Int(v),
                None => JVal::Null,
            },
        ),
        ("max_n_pct".to_string(), opt_f64(analysis.options.max_n_pct)),
    ]);
    let summary = JVal::Obj(vec![
        ("files".to_string(), JVal::UInt(s.files as u64)),
        ("sequences".to_string(), JVal::UInt(s.sequences)),
        ("total_bp".to_string(), JVal::UInt(s.total_bp)),
        ("min_len".to_string(), opt_u64(s.min_len)),
        ("median_len".to_string(), opt_f64(s.median_len)),
        ("p90_len".to_string(), opt_u64(s.p90_len)),
        ("max_len".to_string(), opt_u64(s.max_len)),
        ("mean_len".to_string(), opt_f64(s.mean_len)),
        ("n50".to_string(), opt_u64(s.n50)),
        ("gc_pct".to_string(), opt_f64(s.gc_pct)),
        ("canonical_bases".to_string(), JVal::UInt(s.canonical_bases)),
        ("ambiguous_bases".to_string(), JVal::UInt(s.ambiguous_bases)),
        ("ambiguous_pct".to_string(), opt_f64(s.ambiguous_pct)),
        ("n_count".to_string(), JVal::UInt(s.n_count)),
        ("x_count".to_string(), JVal::UInt(s.x_count)),
        (
            "unique_sequences".to_string(),
            JVal::UInt(s.unique_sequences),
        ),
        (
            "duplicate_sequences".to_string(),
            JVal::UInt(s.duplicate_sequences),
        ),
        ("fastq_reads".to_string(), JVal::UInt(s.fastq_reads)),
        ("quality_bases".to_string(), JVal::UInt(s.quality_bases)),
        ("mean_quality".to_string(), opt_f64(s.mean_quality)),
        (
            "low_quality_reads".to_string(),
            JVal::UInt(s.low_quality_reads),
        ),
        ("low_quality_pct".to_string(), opt_f64(s.low_quality_pct)),
        ("warnings".to_string(), JVal::UInt(s.warnings as u64)),
    ]);
    let files: Vec<JVal> = analysis.files.iter().map(file_json).collect();
    let warnings: Vec<JVal> = analysis
        .warnings
        .iter()
        .map(|w| {
            JVal::Obj(vec![
                ("file".to_string(), JVal::Str(w.file.clone())),
                ("code".to_string(), JVal::Str(w.code.clone())),
                ("message".to_string(), JVal::Str(w.message.clone())),
            ])
        })
        .collect();
    JVal::Obj(vec![
        ("tool".to_string(), JVal::Str("fasta-qc-lite".to_string())),
        ("version".to_string(), JVal::Str(VERSION.to_string())),
        ("options".to_string(), options),
        ("summary".to_string(), summary),
        ("files".to_string(), JVal::Arr(files)),
        ("warnings".to_string(), JVal::Arr(warnings)),
        ("exit_code".to_string(), JVal::Int(exit_code as i64)),
    ])
}

pub fn render_json(analysis: &Analysis, exit_code: i32) -> String {
    dump_pretty(&analysis_to_jval(analysis, exit_code)) + "\n"
}

pub fn render(analysis: &Analysis, fmt: &str, exit_code: i32) -> String {
    match fmt {
        "json" => render_json(analysis, exit_code),
        "markdown" => render_markdown(analysis, exit_code),
        _ => render_text(analysis, exit_code),
    }
}
