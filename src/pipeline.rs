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
use std::sync::{LazyLock, mpsc};

const BATCH_SIZE: usize = 1024;

struct Job {
    first: Record,
    second: Option<Record>,
}

impl Job {
    fn trim(mut self, steps: &[Trim]) -> Result<Self, String> {
        trim_records(steps, &mut self.first, self.second.as_mut())?;
        Ok(self)
    }
}

/// Apply a prepared trimming plan to one read or read pair in place.
/// Reuse the plan across caller-managed batches.
pub fn trim_records(
    steps: &[Trim],
    first: &mut Record,
    mut second: Option<&mut Record>,
) -> Result<(), String> {
    for step in steps {
        step.apply(first, second.as_deref_mut())?;
    }
    Ok(())
}

/// Which mates survive the trimming plan.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PairStatus {
    Both,
    ForwardOnly,
    ReverseOnly,
    Dropped,
}

impl PairStatus {
    fn from_reads(first: &Record, second: &Record) -> Self {
        match (first.survives, second.survives) {
            (true, true) => Self::Both,
            (true, false) => Self::ForwardOnly,
            (false, true) => Self::ReverseOnly,
            (false, false) => Self::Dropped,
        }
    }
}

/// A reusable ordered list of trimming steps.
pub struct Trimmer {
    steps: Vec<Trim>,
}

impl Trimmer {
    pub fn new(steps: Vec<Trim>) -> Self {
        Self { steps }
    }

    /// Apply the plan in place and report whether the read survived.
    pub fn trim_read(&self, read: &mut Record) -> Result<bool, String> {
        trim_records(&self.steps, read, None)?;
        Ok(read.survives)
    }

    /// Trim both mates together, including any paired adapter clipping.
    pub fn trim_pair(&self, first: &mut Record, second: &mut Record) -> Result<PairStatus, String> {
        trim_records(&self.steps, first, Some(second))?;
        Ok(PairStatus::from_reads(first, second))
    }

    /// Trim a batch in place. The caller can reuse the output vector across calls.
    /// On error, the output is cleared and some reads may already have been trimmed.
    pub fn trim_pairs(
        &self,
        pairs: &mut [[Record; 2]],
        outcomes: &mut Vec<PairStatus>,
    ) -> Result<(), String> {
        outcomes.clear();
        outcomes.reserve(pairs.len());
        for [first, second] in pairs {
            match self.trim_pair(first, second) {
                Ok(status) => outcomes.push(status),
                Err(error) => {
                    outcomes.clear();
                    return Err(error);
                }
            }
        }
        Ok(())
    }

    /// Trim a batch using an existing Rayon pool, keeping the input order.
    /// On error, the output is cleared and some reads may already have been trimmed.
    pub fn trim_pairs_with_pool(
        &self,
        pairs: &mut [[Record; 2]],
        outcomes: &mut Vec<PairStatus>,
        pool: &rayon::ThreadPool,
    ) -> Result<(), String> {
        outcomes.resize(pairs.len(), PairStatus::Dropped);
        let result = pool.install(|| {
            pairs
                .par_iter_mut()
                .zip(outcomes.par_iter_mut())
                .try_for_each(|([first, second], outcome)| {
                    *outcome = self.trim_pair(first, second)?;
                    Ok(())
                })
        });
        if result.is_err() {
            outcomes.clear();
        }
        result
    }
}

pub fn run(options: Options) -> Result<(), String> {
    let outputs = if options.paired { 4 } else { 1 };
    run_with_output_count(options, outputs)
}

/// Trim a pair of files and write only the reads whose mates also survive.
/// Supply two output paths in mate order. Logs and summaries still count all reads.
pub fn run_paired_only(options: Options) -> Result<(), String> {
    if !options.paired {
        return Err("paired-only output requires paired inputs".into());
    }
    run_with_output_count(options, 2)
}

fn run_with_output_count(options: Options, outputs: usize) -> Result<(), String> {
    let inputs = if options.paired { 2 } else { 1 };
    if options.input.len() != inputs || options.output.len() != outputs {
        return Err(format!(
            "expected {inputs} input and {outputs} output paths"
        ));
    }
    options.check_distinct_paths()?;
    let path_error = |path: &Path, error| format!("{}: {error}", path.display());
    let mut inputs = options
        .input
        .iter()
        .map(|path| Input::open(path, options.phred).map_err(|error| path_error(path, error)));
    let first = inputs.next().unwrap()?;
    let second = inputs.next().transpose()?;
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
    let mut write_batch = |batch: TrimmedBatch| -> Result<(), String> {
        for job in batch {
            let job = job?;
            if let Some(writer) = &mut log {
                job.first.write_log(writer).map_err(io_message)?;
                if let Some(mate) = &job.second {
                    mate.write_log(writer).map_err(io_message)?;
                }
            }
            stats.write(&job, &mut output).map_err(io_message)?;
        }
        Ok(())
    };
    if let Some(pool) = &pool {
        std::thread::scope(|scope| {
            // Overlap output compression with trimming while bounding queued reads.
            let (send, receive) = mpsc::sync_channel(2);
            let write_batch = &mut write_batch;
            let writer = std::thread::Builder::new()
                .name("trim-writer".into())
                .spawn_scoped(scope, move || {
                    for batch in receive {
                        write_batch(batch)?;
                    }
                    Ok::<_, String>(())
                })
                .map_err(|error| format!("could not start trim output thread: {error}"))?;
            let read_result = trim_batches(&options, first, second, Some(pool), |batch| {
                send.send(batch)
                    .map_err(|_| "trim output thread closed".to_string())
            });
            drop(send);
            let write_result = writer
                .join()
                .map_err(|_| "trim output thread panicked".to_string())?;
            write_result.and(read_result)
        })?;
    } else {
        trim_batches(&options, first, second, None, &mut write_batch)?;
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

type TrimmedBatch = Vec<Result<Job, String>>;

fn trim_batches(
    options: &Options,
    mut first: Input,
    mut second: Option<Input>,
    pool: Option<&rayon::ThreadPool>,
    mut emit: impl FnMut(TrimmedBatch) -> Result<(), String>,
) -> Result<(), String> {
    let path_error = |path: &Path, error| format!("{}: {error}", path.display());
    let mut saw_bad_name = false;
    let mut reads_seen = 0;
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
                let position = reads_seen + 1;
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
                eprintln!("WARNING: Pair validation failed at record: {}", reads_seen);
                eprintln!("         Forward read: {}", read.name);
                eprintln!("         Reverse read: {}", mate.name);
            }
            reads_seen += 1;
            batch.push(Job {
                first: read,
                second: mate,
            });
        }
        if batch.is_empty() {
            break;
        }

        let results: Vec<_> = if let Some(pool) = pool {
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
        emit(results)?;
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
            match PairStatus::from_reads(&job.first, mate) {
                PairStatus::Both => {
                    self.both += 1;
                    let reverse = if outputs.len() == 2 { 1 } else { 2 };
                    outputs[0].record(&job.first)?;
                    outputs[reverse].record(mate)?;
                }
                PairStatus::ForwardOnly => {
                    self.forward += 1;
                    if outputs.len() == 4 {
                        outputs[1].record(&job.first)?;
                    }
                }
                PairStatus::ReverseOnly => {
                    self.reverse += 1;
                    if outputs.len() == 4 {
                        outputs[3].record(mate)?;
                    }
                }
                PairStatus::Dropped => {}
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
