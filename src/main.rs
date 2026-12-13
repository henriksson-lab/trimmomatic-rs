mod adapter;
mod fastq;
mod pipeline;
mod trim;

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use trim::{Trim, number};

const USAGE: &str = "Usage:
  trimmomatic-rs SE [options] <input> <output> <step>...
  trimmomatic-rs PE [options] <in1> <in2> <out1P> <out1U> <out2P> <out2U> <step>...

Options:
  -threads N                  Number of trimming worker threads
  -phred33 | -phred64          Quality encoding (default: detect)
  -trimlog PATH                Record trimming coordinates
  -summary PATH                Write read counts and percentages
  -quiet                       Suppress informational messages
  -validatePairs               Warn about mismatched mate names (PE)
  -basein PATH                 Infer the second input name (PE)
  -baseout PATH                Infer the four output names (PE)

Steps:
  ILLUMINACLIP:fasta:seed:palindrome:simple[:minPrefix[:keepBothReads]]
  LEADING:quality  TRAILING:quality  SLIDINGWINDOW:width:quality
  CROP:length  HEADCROP:bases[:maxLength]  TAILCROP:bases[:maxLength]
  MINLEN:length  MAXLEN:length  AVGQUAL:quality  MAXINFO:length:strictness
  BASECOUNT:bases[:minimum[:maximum]]  TOPHRED33  TOPHRED64
";

struct Options {
    paired: bool,
    threads: usize,
    phred: Option<i32>,
    quiet: bool,
    validate_pairs: bool,
    log: Option<PathBuf>,
    summary: Option<PathBuf>,
    input: Vec<PathBuf>,
    output: Vec<PathBuf>,
    steps: Vec<Trim>,
}

impl Options {
    fn parse(args: &[String]) -> Result<Self, String> {
        let paired = match args.first().map(String::as_str) {
            Some("PE") => true,
            Some("SE") => false,
            _ => return Err("select SE for single-end or PE for paired-end reads".into()),
        };
        let mut options = Self {
            paired,
            threads: std::thread::available_parallelism().map_or(1, |n| n.get().min(4)),
            phred: None,
            quiet: false,
            validate_pairs: false,
            log: None,
            summary: None,
            input: Vec::new(),
            output: Vec::new(),
            steps: Vec::new(),
        };
        let mut basein = None;
        let mut baseout = None;
        let mut cursor = args[1..].iter().peekable();
        while cursor
            .peek()
            .is_some_and(|argument| argument.starts_with('-'))
        {
            let option = cursor.next().unwrap();
            let mut value = || {
                cursor
                    .next()
                    .ok_or_else(|| format!("{option} requires a value"))
            };
            match option.as_str() {
                "--" => break,
                "-threads" => {
                    options.threads = number(value()?, "thread count")?;
                    if options.threads == 0 {
                        return Err("thread count must be positive".into());
                    }
                }
                "-phred33" => options.phred = Some(33),
                "-phred64" => options.phred = Some(64),
                "-quiet" => options.quiet = true,
                "-trimlog" => options.log = Some(PathBuf::from(value()?)),
                "-summary" => options.summary = Some(PathBuf::from(value()?)),
                "-validatePairs" if paired => options.validate_pairs = true,
                "-basein" if paired => basein = Some(value()?),
                "-baseout" if paired => baseout = Some(value()?),
                _ => return Err(format!("unknown option {option}")),
            }
        }
        let count = if paired { 2 } else { 1 };
        options.input = if let Some(base) = basein {
            templated_input(Path::new(base))?
        } else {
            files(&mut cursor, count, "input")?
        };
        options.output = if let Some(base) = baseout {
            templated_output(Path::new(base))?
        } else {
            files(&mut cursor, if paired { 4 } else { 1 }, "output")?
        };
        options.check_distinct_paths()?;
        options.steps = cursor
            .map(|step| Trim::parse(step))
            .collect::<Result<_, _>>()?;
        if options.steps.is_empty() {
            return Err("supply at least one trimming step".into());
        }
        Ok(options)
    }

    fn check_distinct_paths(&self) -> Result<(), String> {
        let mut used = BTreeSet::new();
        #[cfg(unix)]
        let mut inodes = BTreeSet::new();
        let all = self
            .input
            .iter()
            .chain(&self.output)
            .chain(&self.log)
            .chain(&self.summary);
        for (index, path) in all.enumerate() {
            let is_output = index >= self.input.len();
            let full = path
                .canonicalize()
                .or_else(|error| {
                    if error.kind() != std::io::ErrorKind::NotFound {
                        return Err(error);
                    }
                    if path.symlink_metadata().is_ok() {
                        return Err(error);
                    }
                    let parent = path
                        .parent()
                        .filter(|value| !value.as_os_str().is_empty())
                        .unwrap_or(Path::new("."));
                    let basename = path.file_name().ok_or(error)?;
                    Ok(parent.canonicalize()?.join(basename))
                })
                .map_err(|error| format!("{}: {error}", path.display()))?;
            if !used.insert(full.clone()) && is_output {
                return Err(format!(
                    "the path {} is used more than once",
                    path.display()
                ));
            }
            #[cfg(unix)]
            if let Ok(metadata) = full.metadata() {
                use std::os::unix::fs::MetadataExt;
                if !inodes.insert((metadata.dev(), metadata.ino())) && is_output {
                    return Err(format!(
                        "the file {} is used more than once",
                        path.display()
                    ));
                }
            }
        }
        Ok(())
    }
}

fn files<'a>(
    args: &mut impl Iterator<Item = &'a String>,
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

fn main() -> ExitCode {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args
        .iter()
        .take(2)
        .any(|arg| matches!(arg.as_str(), "-h" | "--help"))
    {
        print!("{USAGE}");
        return ExitCode::SUCCESS;
    }
    if args
        .iter()
        .take(2)
        .any(|arg| arg == "--version" || arg == "-version")
    {
        if args.iter().any(|arg| arg == "--version") {
            println!(
                "trimmomatic-rs {} (Trimmomatic 0.39 compatibility)",
                env!("CARGO_PKG_VERSION")
            );
        } else {
            println!("0.39");
        }
        return ExitCode::SUCCESS;
    }
    let options = match Options::parse(&args) {
        Ok(options) => options,
        Err(error) => {
            eprintln!("trimmomatic-rs: {error}\n\n{USAGE}");
            return ExitCode::from(2);
        }
    };
    match pipeline::run(options) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("trimmomatic-rs: {error}");
            ExitCode::FAILURE
        }
    }
}
