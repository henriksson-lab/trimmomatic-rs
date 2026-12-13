use crate::{
    Options,
    fastq::{Input, Output, Record},
    trim::Trim,
};
use rayon::prelude::*;
use regex::Regex;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::LazyLock;

const BATCH_SIZE: usize = 1024;

struct Job {
    first: Record,
    second: Option<Record>,
}

impl Job {
    fn trim(mut self, steps: &[Trim]) -> Result<Self, String> {
        for step in steps {
            step.apply(&mut self.first, self.second.as_mut())?;
        }
        Ok(self)
    }
}

pub fn run(options: Options) -> Result<(), String> {
    let path_error = |path: &Path, error| format!("{}: {error}", path.display());
    let mut inputs = options
        .input
        .iter()
        .map(|path| Input::open(path, options.phred).map_err(|error| path_error(path, error)));
    let mut first = inputs.next().unwrap()?;
    let mut second = inputs.next().transpose()?;
    if second
        .as_ref()
        .is_some_and(|input| input.phred != first.phred)
    {
        return Err("mate files have different detected quality encodings".into());
    }
    if options.phred.is_none() && !options.quiet {
        eprintln!("Quality encoding detected as phred{}", first.phred);
    }

    let pool = if options.threads == 1 {
        None
    } else {
        Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(options.threads)
                .build()
                .map_err(|error| format!("could not start trimming workers: {error}"))?,
        )
    };
    let mut output: Vec<_> = options
        .output
        .iter()
        .map(|path| Output::open(path).map_err(|error| path_error(path, error)))
        .collect::<Result<_, _>>()?;
    let mut log = options
        .log
        .as_deref()
        .map(|path| {
            File::create(path)
                .map(BufWriter::new)
                .map_err(|error| path_error(path, error))
        })
        .transpose()?;
    let mut stats = Stats::default();
    let mut saw_bad_name = false;
    loop {
        let mut batch = Vec::with_capacity(BATCH_SIZE);
        for _ in 0..BATCH_SIZE {
            let read = first
                .next()
                .map_err(|error| path_error(&options.input[0], error))?;
            let mate = second
                .as_mut()
                .map(|input| {
                    input
                        .next()
                        .map_err(|error| path_error(&options.input[1], error))
                })
                .transpose()?
                .flatten();
            if options.paired && read.is_some() != mate.is_some() {
                let position = stats.input + batch.len() + 1;
                return Err(format!(
                    "mate files contain different numbers of reads (at pair {position})"
                ));
            }
            let Some(read) = read else { break };
            if options.validate_pairs
                && !saw_bad_name
                && let Some(mate) = mate
                    .as_ref()
                    .filter(|mate| !valid_names(&read.name, &mate.name))
            {
                saw_bad_name = true;
                eprintln!(
                    "WARNING: Pair validation failed at record: {}",
                    stats.input + batch.len()
                );
                eprintln!("         Forward read: {}", read.name);
                eprintln!("         Reverse read: {}", mate.name);
            }
            batch.push(Job {
                first: read,
                second: mate,
            });
        }
        if batch.is_empty() {
            break;
        }

        let results: Vec<_> = if let Some(pool) = &pool {
            pool.install(|| {
                batch
                    .into_par_iter()
                    .map(|job| job.trim(&options.steps))
                    .collect()
            })
        } else {
            batch
                .into_iter()
                .map(|job| job.trim(&options.steps))
                .collect()
        };
        for job in results {
            let job = job?;
            if let Some(writer) = &mut log {
                job.first.write_log(writer).map_err(io_message)?;
                if let Some(mate) = &job.second {
                    mate.write_log(writer).map_err(io_message)?;
                }
            }
            stats.write(&job, &mut output).map_err(io_message)?;
        }
    }

    for (writer, path) in output.into_iter().zip(&options.output) {
        writer.finish().map_err(|error| path_error(path, error))?;
    }
    if let Some(mut log) = log {
        log.flush().map_err(io_message)?;
    }
    if let Some(path) = options.summary {
        std::fs::write(&path, stats.summary(options.paired))
            .map_err(|error| path_error(&path, error))?;
    }
    if !options.quiet {
        eprintln!("{}", stats.info(options.paired));
    }
    Ok(())
}

fn io_message(err: std::io::Error) -> String {
    err.to_string()
}

fn valid_names(forward: &str, reverse: &str) -> bool {
    static CASAVA: LazyLock<[Regex; 2]> = LazyLock::new(|| {
        [
            Regex::new(r"(?:.* )?([^:]+:[0-9]+:[0-9]+:[0-9]+:[0-9]+#[A-Z0-9]+).*").unwrap(),
            Regex::new(r"(?:.* )?([^:]+:[0-9]+:[A-Z0-9]+:[0-9]+:[0-9]+:[0-9]+:[0-9]+).*").unwrap(),
        ]
    });
    let canonical = |name| {
        CASAVA.iter().find_map(|pattern| {
            pattern
                .captures(name)
                .and_then(|capture| capture.get(1))
                .map(|key| key.as_str())
        })
    };
    if let (Some(a), Some(b)) = (canonical(forward), canonical(reverse)) {
        return a == b;
    }
    let a = forward.split(' ').next().unwrap_or("").as_bytes();
    let b = reverse.split(' ').next().unwrap_or("").as_bytes();
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(&x, &y)| x == y || (x, y) == (b'1', b'2'))
}

#[derive(Default)]
struct Stats {
    input: usize,
    both: usize,
    forward: usize,
    reverse: usize,
}

impl Stats {
    fn write(&mut self, job: &Job, outputs: &mut [Output]) -> std::io::Result<()> {
        self.input += 1;
        if let Some(mate) = &job.second {
            match (job.first.survives, mate.survives) {
                (true, true) => {
                    self.both += 1;
                    outputs[0].record(&job.first)?;
                    outputs[2].record(mate)?;
                }
                (true, false) => {
                    self.forward += 1;
                    outputs[1].record(&job.first)?;
                }
                (false, true) => {
                    self.reverse += 1;
                    outputs[3].record(mate)?;
                }
                (false, false) => {}
            }
        } else if job.first.survives {
            self.forward += 1;
            outputs[0].record(&job.first)?;
        }
        Ok(())
    }

    fn percent(&self, count: usize) -> String {
        if self.input == 0 {
            "NaN".into()
        } else {
            format!("{:.2}", 100.0 * count as f64 / self.input as f64)
        }
    }

    fn counts(&self, paired: bool) -> Vec<(&str, usize)> {
        let dropped = self.input - self.both - self.forward - self.reverse;
        if paired {
            vec![
                ("Both Surviving", self.both),
                ("Forward Only Surviving", self.forward),
                ("Reverse Only Surviving", self.reverse),
                ("Dropped", dropped),
            ]
        } else {
            vec![("Surviving", self.forward), ("Dropped", dropped)]
        }
    }

    fn summary(&self, paired: bool) -> String {
        use std::fmt::Write as _;
        let input = if paired {
            "Input Read Pairs"
        } else {
            "Input Reads"
        };
        let mut text = format!("{input}: {}\n", self.input);
        for (label, count) in self.counts(paired) {
            writeln!(
                text,
                "{label} Reads: {count}\n{label} Read Percent: {}",
                self.percent(count)
            )
            .unwrap();
        }
        text
    }

    fn info(&self, paired: bool) -> String {
        use std::fmt::Write as _;
        let input = if paired {
            "Input Read Pairs"
        } else {
            "Input Reads"
        };
        let mut text = format!("{input}: {}", self.input);
        for (label, count) in self.counts(paired) {
            write!(text, " {label}: {count} ({}%)", self.percent(count)).unwrap();
        }
        text
    }
}
