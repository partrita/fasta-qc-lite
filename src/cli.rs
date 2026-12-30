//! Command-line interface for fasta-qc-lite.

use std::fs::File;
use std::io::{self, Write};

use crate::model::Analysis;
use crate::qc::analyze_paths;
use crate::render::render;
use crate::VERSION;

const FORMATS: [&str; 3] = ["text", "json", "markdown"];
const PROG: &str = "fasta-qc-lite";

const TOP_HELP: &str = "\
usage: fasta-qc-lite [-h] [--version] {stats,version} ...

Offline, streaming FASTA/FASTQ (.gz) quality check: sequence count, length
distribution (min/median/p90/max/N50), GC content, ambiguous bases, exact
duplicates and Phred+33 quality. Pure Rust, single static binary.

positional arguments:
  {stats,version}
    stats          Summarize FASTA/FASTQ file(s)
    version        print the version

options:
  -h, --help       show this help message and exit
  --version        show program's version number and exit
";

const STATS_HELP: &str = "\
usage: fasta-qc-lite stats [-h] [--format {text,json,markdown}] [--min-len N]
                           [--max-n-pct N] [--fail-on-warn] [--output FILE]
                           file [file ...]

Stream FASTA or FASTQ (plain or gzip, auto-detected from the magic bytes) and
report length distribution, N50, GC%, ambiguous bases (N/X etc.), exact
duplicate sequences, and for FASTQ mean Phred quality and the Q<20 read ratio.

positional arguments:
  file                  FASTA / FASTQ file(s); gzip (.gz) is detected automatically

options:
  -h, --help            show this help message and exit
  --format {text,json,markdown}
                        output format (default: text, or inferred from --output extension)
  --min-len N           warn when any sequence is shorter than N bases
  --max-n-pct N         warn when ambiguous (N/X and other non-canonical) bases exceed N percent
  --fail-on-warn        exit 1 when any warning is raised (CI gate)
  --output FILE         write the report to FILE instead of stdout
";

fn usage_error(err: &mut dyn Write, message: &str) -> i32 {
    let _ = writeln!(err, "{}: error: {}", PROG, message);
    2
}

fn infer_format(output: Option<&str>) -> &'static str {
    let Some(path) = output else {
        return "text";
    };
    let lowered = path.to_lowercase();
    if lowered.ends_with(".json") {
        "json"
    } else if lowered.ends_with(".md") || lowered.ends_with(".markdown") {
        "markdown"
    } else {
        "text"
    }
}

#[derive(Debug, Default)]
struct StatsArgs {
    files: Vec<String>,
    fmt: Option<String>,
    min_len: Option<i64>,
    max_n_pct: Option<f64>,
    fail_on_warn: bool,
    output: Option<String>,
}

fn take_value(
    args: &[String],
    index: &mut usize,
    inline: Option<&str>,
    flag: &str,
    err: &mut dyn Write,
) -> Result<String, i32> {
    if let Some(v) = inline {
        return Ok(v.to_string());
    }
    *index += 1;
    if *index >= args.len() {
        return Err(usage_error(
            err,
            &format!("argument {}: expected one argument", flag),
        ));
    }
    Ok(args[*index].clone())
}

fn parse_stats_args(
    args: &[String],
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> Result<Option<StatsArgs>, i32> {
    let mut parsed = StatsArgs::default();
    let mut i = 0usize;
    let mut positional_only = false;
    while i < args.len() {
        let token = &args[i];
        if positional_only {
            parsed.files.push(token.clone());
            i += 1;
            continue;
        }
        if token == "--" {
            positional_only = true;
            i += 1;
            continue;
        }
        if token == "-h" || token == "--help" {
            let _ = out.write_all(STATS_HELP.as_bytes());
            return Ok(None);
        }
        if let Some(rest) = token.strip_prefix("--") {
            let (name, inline) = match rest.split_once('=') {
                Some((n, v)) => (n, Some(v)),
                None => (rest, None),
            };
            match name {
                "format" => {
                    let value = take_value(args, &mut i, inline, "--format", err)?;
                    if !FORMATS.contains(&value.as_str()) {
                        return Err(usage_error(
                            err,
                            &format!(
                                "argument --format: invalid choice: '{}' (choose from 'text', 'json', 'markdown')",
                                value
                            ),
                        ));
                    }
                    parsed.fmt = Some(value);
                }
                "min-len" => {
                    let value = take_value(args, &mut i, inline, "--min-len", err)?;
                    match value.trim().parse::<i64>() {
                        Ok(v) => parsed.min_len = Some(v),
                        Err(_) => {
                            return Err(usage_error(
                                err,
                                &format!("argument --min-len: invalid int value: '{}'", value),
                            ))
                        }
                    }
                }
                "max-n-pct" => {
                    let value = take_value(args, &mut i, inline, "--max-n-pct", err)?;
                    match value.trim().parse::<f64>() {
                        Ok(v) => parsed.max_n_pct = Some(v),
                        Err(_) => {
                            return Err(usage_error(
                                err,
                                &format!("argument --max-n-pct: invalid float value: '{}'", value),
                            ))
                        }
                    }
                }
                "fail-on-warn" => {
                    if inline.is_some() {
                        return Err(usage_error(
                            err,
                            "argument --fail-on-warn: ignored explicit argument",
                        ));
                    }
                    parsed.fail_on_warn = true;
                }
                "output" => {
                    let value = take_value(args, &mut i, inline, "--output", err)?;
                    parsed.output = Some(value);
                }
                _ => {
                    return Err(usage_error(
                        err,
                        &format!("unrecognized arguments: {}", token),
                    ));
                }
            }
            i += 1;
            continue;
        }
        if token.starts_with('-') && token != "-" {
            return Err(usage_error(
                err,
                &format!("unrecognized arguments: {}", token),
            ));
        }
        parsed.files.push(token.clone());
        i += 1;
    }
    if parsed.files.is_empty() {
        return Err(usage_error(
            err,
            "the following arguments are required: file",
        ));
    }
    Ok(Some(parsed))
}

fn validate(args: &StatsArgs) -> Option<String> {
    if let Some(min_len) = args.min_len {
        if min_len < 0 {
            return Some("--min-len must be >= 0".to_string());
        }
    }
    if let Some(max_n_pct) = args.max_n_pct {
        if !max_n_pct.is_finite() || !(0.0..=100.0).contains(&max_n_pct) {
            return Some("--max-n-pct must be a finite number between 0 and 100".to_string());
        }
    }
    None
}

fn io_strerror(err: &io::Error) -> String {
    let text = err.to_string();
    match text.find(" (os error") {
        Some(idx) => text[..idx].to_string(),
        None => text,
    }
}

fn run_stats(args: StatsArgs, out: &mut dyn Write, err: &mut dyn Write) -> i32 {
    if let Some(problem) = validate(&args) {
        return usage_error(err, &problem);
    }
    let analysis: Analysis = match analyze_paths(&args.files, args.min_len, args.max_n_pct) {
        Ok(a) => a,
        Err(exc) => return usage_error(err, &exc.0),
    };
    let exit_code: i32 = if args.fail_on_warn && analysis.summary.warnings > 0 {
        1
    } else {
        0
    };
    let fmt = match args.fmt.as_deref() {
        Some(f) => f,
        None => infer_format(args.output.as_deref()),
    };
    let rendered = render(&analysis, fmt, exit_code);

    if let Some(output) = &args.output {
        let write_result =
            File::create(output).and_then(|mut fh| fh.write_all(rendered.as_bytes()));
        if let Err(exc) = write_result {
            return usage_error(
                err,
                &format!("cannot write {}: {}", output, io_strerror(&exc)),
            );
        }
    } else if let Err(exc) = out.write_all(rendered.as_bytes()) {
        let _ = writeln!(
            err,
            "{}: error: cannot write stdout: {}",
            PROG,
            io_strerror(&exc)
        );
        return 2;
    }
    exit_code
}

/// Run the CLI with an explicit argument vector (excluding argv[0]).
pub fn run_with(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> i32 {
    if args.is_empty() {
        let _ = err.write_all(TOP_HELP.as_bytes());
        return usage_error(err, "the following arguments are required: {stats,version}");
    }
    let first = args[0].as_str();
    if first == "-h" || first == "--help" {
        let _ = out.write_all(TOP_HELP.as_bytes());
        return 0;
    }
    if first == "--version" {
        let _ = writeln!(out, "{} {}", PROG, VERSION);
        return 0;
    }
    match first {
        "version" => {
            if args.len() > 1 {
                if args[1] == "-h" || args[1] == "--help" {
                    let _ = out.write_all(TOP_HELP.as_bytes());
                    return 0;
                }
                return usage_error(
                    err,
                    &format!("unrecognized arguments: {}", args[1..].join(" ")),
                );
            }
            let _ = writeln!(out, "{} {}", PROG, VERSION);
            0
        }
        "stats" => match parse_stats_args(&args[1..], out, err) {
            Ok(None) => 0,
            Ok(Some(parsed)) => run_stats(parsed, out, err),
            Err(code) => code,
        },
        other => usage_error(
            err,
            &format!(
                "argument {{stats,version}}: invalid choice: '{}' (choose from 'stats', 'version')",
                other
            ),
        ),
    }
}

/// Run the CLI with the process arguments.
pub fn run(args: &[String]) -> i32 {
    let stdout = io::stdout();
    let stderr = io::stderr();
    let mut out = stdout.lock();
    let mut err = stderr.lock();
    run_with(args, &mut out, &mut err)
}
