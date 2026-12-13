use bzip2::{Compression as BzCompression, read::MultiBzDecoder, write::BzEncoder};
use flate2::{Compression, read::MultiGzDecoder, write::GzEncoder};
use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::ops::Range;
use std::path::Path;

pub struct Record {
    pub name: String,
    sequence: Vec<u8>,
    comment: String,
    quality: Vec<u16>,
    span: Range<usize>,
    phred: i32,
    pub survives: bool,
}

impl Record {
    pub fn len(&self) -> usize {
        self.span.len()
    }

    pub fn bases(&self) -> &[u8] {
        &self.sequence[self.span.clone()]
    }

    pub fn scores(&self) -> impl ExactSizeIterator<Item = i32> + DoubleEndedIterator + '_ {
        self.bases()
            .iter()
            .zip(&self.quality[self.span.clone()])
            .map(|(&base, &quality)| {
                if base == b'N' {
                    0
                } else {
                    i32::from(quality) - self.phred
                }
            })
    }

    pub fn crop(&mut self, start: usize, len: usize) {
        let start = self.span.start + start;
        self.span = start..start + len;
    }

    pub fn convert_phred(&mut self, target: i32) {
        if self.phred != target {
            let shift = if target == 33 { -31 } else { 31 };
            for quality in &mut self.quality[self.span.clone()] {
                *quality = quality.wrapping_add_signed(shift);
            }
            self.phred = target;
        }
    }

    pub fn write_log(&self, out: &mut impl Write) -> io::Result<()> {
        if self.survives {
            writeln!(
                out,
                "{} {} {} {} {}",
                self.name,
                self.len(),
                self.span.start,
                self.span.end,
                self.sequence.len() - self.span.end
            )
        } else {
            writeln!(out, "{} 0 0 0 0", self.name)
        }
    }
}

pub struct Input {
    path: String,
    reader: BufReader<Box<dyn Read>>,
    pending: VecDeque<Record>,
    pub phred: i32,
}

impl Input {
    pub fn open(path: &Path, phred: Option<i32>) -> io::Result<Self> {
        let file = File::open(path)?;
        let name = path.to_string_lossy().to_lowercase();
        let data: Box<dyn Read> = if name.ends_with(".gz") {
            Box::new(MultiGzDecoder::new(file))
        } else if name.ends_with(".bz2") {
            Box::new(MultiBzDecoder::new(file))
        } else if name.ends_with(".zip") {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "ZIP archives are unsupported",
            ));
        } else {
            Box::new(file)
        };
        let mut input = Self {
            path: path.display().to_string(),
            reader: BufReader::with_capacity(64 * 1024, data),
            pending: VecDeque::new(),
            phred: phred.unwrap_or_default(),
        };
        if phred.is_none() {
            let (mut low, mut high) = (false, false);
            for _ in 0..10_000 {
                let Some(record) = input.read_one()? else {
                    break;
                };
                for &quality in &record.quality {
                    low |= (33..=58).contains(&quality);
                    high |= (80..=104).contains(&quality);
                }
                input.pending.push_back(record);
            }
            input.phred = match (low, high) {
                (true, false) => 33,
                (false, true) => 64,
                _ => {
                    return Err(input
                        .invalid("Unable to detect quality encoding. Use -phred33 or -phred64."));
                }
            };
        }
        Ok(input)
    }

    pub fn next(&mut self) -> io::Result<Option<Record>> {
        let mut record = match self.pending.pop_front() {
            Some(record) => Some(record),
            None => self.read_one()?,
        };
        if let Some(record) = &mut record {
            record.phred = self.phred;
        }
        Ok(record)
    }

    fn invalid(&self, reason: &str) -> io::Error {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{}: {reason}", self.path),
        )
    }

    fn line(&mut self) -> io::Result<Option<String>> {
        let mut line = String::new();
        if self.reader.read_line(&mut line)? == 0 {
            return Ok(None);
        }
        if line.ends_with('\n') {
            line.pop();
        }
        if line.ends_with('\r') {
            line.pop();
        }
        Ok(Some(line))
    }

    fn field(&mut self, field: &str, name: &str) -> io::Result<String> {
        self.line()?
            .ok_or_else(|| self.invalid(&format!("missing {field} line from record {name}")))
    }

    fn read_one(&mut self) -> io::Result<Option<Record>> {
        let Some(header) = self.line()? else {
            return Ok(None);
        };
        let name = header
            .strip_prefix('@')
            .ok_or_else(|| self.invalid(&format!("invalid FASTQ name line {header:?}")))?;
        let sequence = self.field("sequence", name)?;
        let plus = self.field("comment", name)?;
        let comment = plus
            .strip_prefix('+')
            .ok_or_else(|| self.invalid(&format!("invalid FASTQ comment line {plus:?}")))?;
        let quality: Vec<_> = self.field("quality", name)?.encode_utf16().collect();
        if !sequence.is_ascii() || sequence.len() != quality.len() {
            return Err(self.invalid(&format!(
                "record {name} must have ASCII bases and matching sequence and quality lengths"
            )));
        }
        let length = sequence.len();
        Ok(Some(Record {
            name: name.into(),
            sequence: sequence.into_bytes(),
            comment: comment.into(),
            quality,
            span: 0..length,
            phred: self.phred,
            survives: true,
        }))
    }
}

pub struct Output {
    encoding: Encoding,
    record_bytes: Vec<u8>,
}

enum Encoding {
    Plain(BufWriter<File>),
    Gzip(GzEncoder<BufWriter<File>>),
    Bzip(BzEncoder<BufWriter<File>>),
}

impl Output {
    pub fn open(path: &Path) -> io::Result<Self> {
        let stream = BufWriter::with_capacity(64 * 1024, File::create(path)?);
        let encoding = match path.extension().and_then(|extension| extension.to_str()) {
            Some("gz") => Encoding::Gzip(GzEncoder::new(stream, Compression::default())),
            Some("bz2") => Encoding::Bzip(BzEncoder::new(stream, BzCompression::best())),
            _ => Encoding::Plain(stream),
        };
        Ok(Self {
            encoding,
            record_bytes: Vec::new(),
        })
    }

    pub fn record(&mut self, record: &Record) -> io::Result<()> {
        self.record_bytes.clear();
        writeln!(self.record_bytes, "@{}", record.name)?;
        self.record_bytes.extend_from_slice(record.bases());
        writeln!(self.record_bytes, "\n+{}", record.comment)?;
        let quality = &record.quality[record.span.clone()];
        if quality.iter().all(|&value| value < 128) {
            self.record_bytes
                .extend(quality.iter().map(|&value| value as u8));
        } else {
            self.record_bytes
                .extend_from_slice(String::from_utf16_lossy(quality).as_bytes());
        }
        self.record_bytes.push(b'\n');
        let out: &mut dyn Write = match &mut self.encoding {
            Encoding::Plain(output) => output,
            Encoding::Gzip(output) => output,
            Encoding::Bzip(output) => output,
        };
        out.write_all(&self.record_bytes)
    }

    pub fn finish(self) -> io::Result<()> {
        let mut stream = match self.encoding {
            Encoding::Plain(stream) => stream,
            Encoding::Gzip(stream) => stream.finish()?,
            Encoding::Bzip(stream) => stream.finish()?,
        };
        stream.flush()
    }
}
