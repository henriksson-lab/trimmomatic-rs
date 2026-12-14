use trimmomatic_rs::{Options, pipeline, trim::Trim};

use clap::{Args, CommandFactory, Parser, Subcommand, error::ErrorKind};
use std::ffi::OsString;
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

const STEPS: &str = "Long options also accept Java's single-dash spelling, for example -threads 4.

Steps:
  ILLUMINACLIP:fasta:seed:palindrome:simple[:minPrefix[:keepBothReads]]
  LEADING:quality  TRAILING:quality  SLIDINGWINDOW:width:quality
  CROP:length  HEADCROP:bases[:maxLength]  TAILCROP:bases[:maxLength]
  MINLEN:length  MAXLEN:length  AVGQUAL:quality  MAXINFO:length:strictness
  BASECOUNT:bases[:minimum[:maximum]]  TOPHRED33  TOPHRED64";

#[derive(Parser)]
#[command(
    name = "trimmomatic-rs",
    version = concat!(env!("CARGO_PKG_VERSION"), " (Trimmomatic 0.39 compatibility)"),
    propagate_version = true,
    about = "Trim reads in single-end or paired-end FASTQ files"
)]
struct Cli {
    #[command(subcommand)]
    mode: Mode,
}

#[derive(Subcommand)]
enum Mode {
    /// Trim single-end reads.
    #[command(
        name = "SE",
        args_override_self = true,
        override_usage = "trimmomatic-rs SE [OPTIONS] <INPUT> <OUTPUT> <STEP>...",
        after_help = STEPS
    )]
    SingleEnd {
        #[command(flatten)]
        common: Common,
    },
    /// Trim paired-end reads.
    #[command(
        name = "PE",
        args_override_self = true,
        override_usage = "trimmomatic-rs PE [OPTIONS] <IN1> <IN2> <OUT1P> <OUT1U> <OUT2P> <OUT2U> <STEP>...",
        after_help = STEPS
    )]
    PairedEnd {
        #[command(flatten)]
        common: Common,
        /// Warn about mismatched mate names.
        #[arg(long = "validatePairs")]
        validate_pairs: bool,
        /// Infer the mate name from the first input file.
        #[arg(long, value_name = "PATH", allow_hyphen_values = true)]
        basein: Option<PathBuf>,
        /// Derive the four output names from a single path.
        #[arg(long, value_name = "PATH", allow_hyphen_values = true)]
        baseout: Option<PathBuf>,
    },
}

#[derive(Args)]
struct Common {
    /// Number of trimming worker threads (default: up to four).
    #[arg(long, value_name = "N")]
    threads: Option<NonZeroUsize>,
    /// Read Phred+33 qualities (default: detect).
    #[arg(long, overrides_with = "phred64")]
    phred33: bool,
    /// Read Phred+64 qualities (default: detect).
    #[arg(long, overrides_with = "phred33")]
    phred64: bool,
    /// Suppress informational messages.
    #[arg(long)]
    quiet: bool,
    /// Record trimming coordinates.
    #[arg(long, value_name = "PATH", allow_hyphen_values = true)]
    trimlog: Option<PathBuf>,
    /// Write read counts and percentages.
    #[arg(long, value_name = "PATH", allow_hyphen_values = true)]
    summary: Option<PathBuf>,
    /// File paths followed by one or more trimming steps.
    #[arg(required = true, trailing_var_arg = true, value_name = "FILE|STEP")]
    operands: Vec<OsString>,
}

fn options_from_cli(mode: Mode) -> Result<Options, String> {
    let (paired, common, validate_pairs, basein, baseout) = match mode {
        Mode::SingleEnd { common } => (false, common, false, None, None),
        Mode::PairedEnd {
            common,
            validate_pairs,
            basein,
            baseout,
        } => (true, common, validate_pairs, basein, baseout),
    };
    let phred = if common.phred33 {
        Some(33)
    } else if common.phred64 {
        Some(64)
    } else {
        None
    };
    let mut operands = common.operands.into_iter();
    let input = match basein {
        Some(base) => templated_input(&base)?,
        None => files(&mut operands, if paired { 2 } else { 1 }, "input")?,
    };
    let output = match baseout {
        Some(base) => templated_output(&base)?,
        None => files(&mut operands, if paired { 4 } else { 1 }, "output")?,
    };
    let mut options = Options {
        paired,
        threads: common.threads.map_or_else(
            || std::thread::available_parallelism().map_or(1, |n| n.get().min(4)),
            NonZeroUsize::get,
        ),
        phred,
        quiet: common.quiet,
        validate_pairs,
        log: common.trimlog,
        summary: common.summary,
        input,
        output,
        steps: Vec::new(),
    };
    options.check_distinct_paths()?;
    options.steps = operands
        .map(|step| {
            let step = step
                .into_string()
                .map_err(|_| "a trimming step is not UTF-8")?;
            Trim::parse(&step)
        })
        .collect::<Result<_, _>>()?;
    if options.steps.is_empty() {
        return Err("supply at least one trimming step".into());
    }
    Ok(options)
}

fn files(
    args: &mut impl Iterator<Item = OsString>,
    count: usize,
    kind: &str,
) -> Result<Vec<PathBuf>, String> {
    (0..count)
        .map(|_| {
            args.next()
                .map(PathBuf::from)
                .ok_or_else(|| format!("expected {count} {kind} paths"))
        })
        .collect()
}

fn extension_split(path: &Path) -> Result<(&str, &str), String> {
    let name = path
        .file_name()
        .and_then(|value| value.to_str())
        .ok_or_else(|| format!("invalid filename {}", path.display()))?;
    let mut stem = name;
    while let Some(shorter) = [".fq", ".fastq", ".txt", ".gz", ".bz2", ".zip"]
        .into_iter()
        .find_map(|extension| stem.strip_suffix(extension))
    {
        stem = shorter;
    }
    Ok((stem, &name[stem.len()..]))
}

fn templated_input(path: &Path) -> Result<Vec<PathBuf>, String> {
    let (stem, extension) = extension_split(path)?;
    for (from, to) in [
        ("_R1_", "_R2_"),
        ("_f", "_r"),
        (".f", ".r"),
        ("_1", "_2"),
        (".1", ".2"),
    ] {
        if let Some(index) = stem.rfind(from) {
            let other = format!(
                "{}{to}{}{extension}",
                &stem[..index],
                &stem[index + from.len()..]
            );
            return Ok(vec![path.into(), path.with_file_name(other)]);
        }
    }
    Err(format!(
        "could not infer mate filename for {}",
        path.display()
    ))
}

fn templated_output(path: &Path) -> Result<Vec<PathBuf>, String> {
    let (stem, extension) = extension_split(path)?;
    Ok(["_1P", "_1U", "_2P", "_2U"]
        .map(|suffix| path.with_file_name(format!("{stem}{suffix}{extension}")))
        .into())
}

/// Java spells long flags with one dash. Translate those exact spellings
/// before handing arguments to clap, leaving flag values and operands intact.
fn legacy_options(args: &mut [OsString]) {
    let mut args = args.iter_mut();
    while let Some(arg) = args.next() {
        let Some(text) = arg.to_str() else { break };
        let (normalized, takes_value) = match text {
            "-threads" | "-trimlog" | "-summary" | "-basein" | "-baseout" => {
                (Some(format!("-{text}")), true)
            }
            "-phred33" | "-phred64" | "-quiet" | "-validatePairs" => {
                (Some(format!("-{text}")), false)
            }
            "--threads" | "--trimlog" | "--summary" | "--basein" | "--baseout" => (None, true),
            "--" => break,
            other if other.starts_with('-') => (None, false),
            _ => break,
        };
        if let Some(normalized) = normalized {
            *arg = normalized.into();
        }
        if takes_value {
            args.next();
        }
    }
}

fn main() -> ExitCode {
    let mut args: Vec<_> = std::env::args_os().collect();
    if args.iter().skip(1).take(2).any(|arg| arg == "-version") {
        println!("0.39");
        return ExitCode::SUCCESS;
    }
    if let Some(options) = args.get_mut(2..) {
        legacy_options(options);
    }
    let cli = Cli::parse_from(args);
    let command = match cli.mode {
        Mode::SingleEnd { .. } => "SE",
        Mode::PairedEnd { .. } => "PE",
    };
    let options = options_from_cli(cli.mode).unwrap_or_else(|error| {
        let mut cli = Cli::command();
        cli.build();
        cli.find_subcommand_mut(command)
            .expect("known subcommand")
            .error(ErrorKind::ValueValidation, error)
            .exit()
    });
    match pipeline::run(options) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("trimmomatic-rs: {error}");
            ExitCode::FAILURE
        }
    }
}
