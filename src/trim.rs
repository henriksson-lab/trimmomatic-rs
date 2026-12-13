use crate::{adapter::AdapterClip, fastq::Record};
use std::str::FromStr;

pub enum Trim {
    Adapter(AdapterClip),
    Leading(i32),
    Trailing(i32),
    Crop(usize),
    EndCrop {
        head: bool,
        limits: [(usize, usize); 2],
    },
    SlidingWindow {
        window: usize,
        quality: f32,
    },
    MaxInfo(Box<MaxInformation>),
    MinLength(usize),
    MaxLength(usize),
    AvgQuality(i32),
    BaseCount {
        bases: Vec<u8>,
        minimum: i32,
        maximum: Option<i32>,
    },
    ToPhred(i32),
}

pub fn number<T: FromStr>(text: &str, name: &str) -> Result<T, String> {
    text.parse()
        .map_err(|_| format!("invalid {name}: {text:?}"))
}

impl Trim {
    pub fn parse(spec: &str) -> Result<Self, String> {
        let (mode, parameters) = spec.split_once(':').unwrap_or((spec, ""));
        if mode == "ILLUMINACLIP" {
            return Ok(Self::Adapter(AdapterClip::parse(parameters)?));
        }
        let args: Vec<_> = parameters.split(':').collect();
        let [one] = args.as_slice() else {
            return Self::parse_multiple(mode, &args);
        };
        Ok(match mode {
            "LEADING" => Self::Leading(number(one, "leading quality")?),
            "TRAILING" => Self::Trailing(number(one, "trailing quality")?),
            "CROP" => Self::Crop(number(one, "crop length")?),
            "MINLEN" => Self::MinLength(number(one, "minimum length")?),
            "MAXLEN" => Self::MaxLength(number(one, "maximum length")?),
            "AVGQUAL" => Self::AvgQuality(number(one, "average quality")?),
            "TOPHRED33" if parameters.is_empty() => Self::ToPhred(33),
            "TOPHRED64" if parameters.is_empty() => Self::ToPhred(64),
            _ => return Self::parse_multiple(mode, &args),
        })
    }

    fn parse_multiple(mode: &str, args: &[&str]) -> Result<Self, String> {
        match (mode, args) {
            ("SLIDINGWINDOW", [width, quality]) => {
                let window = number(width, "window width")?;
                let quality: f32 = number(quality, "window quality")?;
                if window == 0 || !quality.is_finite() {
                    return Err("SLIDINGWINDOW requires a positive width and finite quality".into());
                }
                Ok(Self::SlidingWindow { window, quality })
            }
            ("MAXINFO", [length, strictness]) => {
                let length = number(length, "target length")?;
                let strictness: f32 = number(strictness, "strictness")?;
                if !(0.0..=1.0).contains(&strictness) {
                    return Err("MAXINFO strictness must be between zero and one".into());
                }
                Ok(Self::MaxInfo(Box::new(MaxInformation::new(
                    length, strictness,
                ))))
            }
            ("HEADCROP" | "TAILCROP", [first, rest @ ..]) => {
                let unlimited = (i32::MAX / 2) as usize;
                let pair = |bases: &str, length: &str| {
                    Ok::<_, String>((
                        number(bases, "crop bases")?,
                        number(length, "crop maximum length")?,
                    ))
                };
                let limits = match rest {
                    [] => [(number(first, "crop bases")?, unlimited); 2],
                    [max] => [pair(first, max)?; 2],
                    [max, last, last_max] => [pair(first, max)?, pair(last, last_max)?],
                    [max, middle, middle_max, last, last_max] => {
                        pair(middle, middle_max)?;
                        [pair(first, max)?, pair(last, last_max)?]
                    }
                    _ => return Err(format!("invalid {mode} crop parameters")),
                };
                Ok(Self::EndCrop {
                    head: mode == "HEADCROP",
                    limits,
                })
            }
            ("BASECOUNT", [bases, remaining @ ..]) if remaining.len() <= 2 => {
                let minimum = remaining
                    .first()
                    .map(|x| number(x, "minimum count"))
                    .transpose()?
                    .unwrap_or(0);
                let maximum = remaining
                    .get(1)
                    .map(|x| number(x, "maximum count"))
                    .transpose()?;
                Ok(Self::BaseCount {
                    bases: bases.as_bytes().to_vec(),
                    minimum,
                    maximum,
                })
            }
            _ => Err(format!("unknown trimmer or invalid parameters: {mode}")),
        }
    }

    pub fn apply(&self, first: &mut Record, second: Option<&mut Record>) -> Result<(), String> {
        if let Self::Adapter(adapter) = self {
            adapter.apply(first, second);
        } else {
            self.one(first, 0)?;
            if let Some(record) = second {
                self.one(record, 1)?;
            }
        }
        Ok(())
    }

    fn one(&self, record: &mut Record, mate: usize) -> Result<(), String> {
        if !record.survives {
            return Ok(());
        }
        let len = record.len();
        let span = match self {
            Self::Leading(quality) => record
                .scores()
                .position(|value| value >= *quality)
                .map(|start| (start, len - start)),
            Self::Trailing(quality) => record
                .scores()
                .rposition(|value| value >= *quality)
                .filter(|&index| index > 0)
                .map(|index| (0, index + 1)),
            Self::Crop(limit) => Some((0, len.min(*limit))),
            Self::EndCrop { head, limits } => {
                let (bases, maximum) = limits[mate];
                let kept = len.saturating_sub(bases).min(maximum);
                (kept > 0).then_some((if *head { len - kept } else { 0 }, kept))
            }
            Self::SlidingWindow { window, quality } => {
                slide(&record.scores().collect::<Vec<_>>(), *window, *quality).map(|end| (0, end))
            }
            Self::MaxInfo(info) => info.cut(record)?.map(|end| (0, end)),
            Self::MinLength(limit) => (len >= *limit).then_some((0, len)),
            Self::MaxLength(limit) => (len <= *limit).then_some((0, len)),
            Self::AvgQuality(quality) => {
                let sum = record.scores().fold(0_i32, i32::wrapping_add);
                (sum >= quality.wrapping_mul(len as i32)).then_some((0, len))
            }
            Self::BaseCount {
                bases,
                minimum,
                maximum,
            } => {
                let count = record
                    .bases()
                    .iter()
                    .filter(|base| bases.contains(base))
                    .count() as i32;
                (count >= *minimum && maximum.is_none_or(|max| count <= max)).then_some((0, len))
            }
            Self::ToPhred(target) => {
                record.convert_phred(*target);
                Some((0, len))
            }
            Self::Adapter(_) => unreachable!("adapter clipping operates on the whole group"),
        };
        if let Some((start, len)) = span {
            record.crop(start, len);
        } else {
            record.survives = false;
        }
        Ok(())
    }
}

fn slide(scores: &[i32], width: usize, quality: f32) -> Option<usize> {
    if scores.len() < width {
        return None;
    }
    let required = quality * width as f32;
    let mut total = scores[..width]
        .iter()
        .copied()
        .fold(0_i32, i32::wrapping_add);
    if (total as f32) < required {
        return None;
    }
    let mut length = scores.len();
    for (index, (&expired, &entered)) in scores.iter().zip(&scores[width..]).enumerate() {
        total = total.wrapping_sub(expired).wrapping_add(entered);
        if (total as f32) < required {
            length = index + width;
            break;
        }
    }
    while length > 1 && (scores[length - 1] as f32) < quality {
        length -= 1;
    }
    Some(length)
}

pub struct MaxInformation {
    length_score: Vec<i64>,
    quality_score: [i64; 61],
}

impl MaxInformation {
    fn new(target: i32, strictness: f32) -> Self {
        let length: Vec<f64> = (1_i32..=1000)
            .map(|size| {
                let odds = f64::from(target.wrapping_sub(size)).exp();
                (1.0 / (1.0 + odds)).ln() + f64::from(size).ln() * f64::from(1.0 - strictness)
            })
            .collect();
        let quality: [f64; 61] = std::array::from_fn(|score| {
            (1.0 - 0.1_f64.powf((0.5 + score as f64) / 10.0)).ln() * f64::from(strictness)
        });
        let ratio = |values: &[f64]| {
            let max = values[1..]
                .iter()
                .fold(values[0], |max, value| max.max(value.abs()));
            i64::MAX as f64 / (max * 2000.0)
        };
        let norm = ratio(&length).max(ratio(&quality));
        Self {
            length_score: length
                .into_iter()
                .map(|value| (value * norm) as i64)
                .collect(),
            quality_score: quality.map(|value| (value * norm) as i64),
        }
    }

    fn cut(&self, record: &Record) -> Result<Option<usize>, String> {
        if record.len() > self.length_score.len() {
            return Err(format!(
                "MAXINFO supports reads up to {} bases: {}",
                self.length_score.len(),
                record.name
            ));
        }
        let mut maximum = -f64::MAX;
        let mut position = 0;
        let mut quality = 0_i64;
        for (index, score) in record.scores().enumerate() {
            quality = quality.wrapping_add(self.quality_score[score.clamp(0, 60) as usize]);
            let current = quality.wrapping_add(self.length_score[index]) as f64;
            if current >= maximum {
                maximum = current;
                position = index + 1;
            }
        }
        Ok((position != 0 && maximum != 0.0).then_some(position))
    }
}
