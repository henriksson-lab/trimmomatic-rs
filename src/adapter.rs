use crate::{fastq::Record, trim::number};
use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::fs;

const MATCH_SCORE: f32 = 0.60206;
const SEED: usize = 16;

/// Scoring and clipping settings for an adapter FASTA.
#[derive(Clone, Copy, Debug)]
pub struct AdapterClipConfig {
    pub seed_mismatches: u32,
    pub palindrome_score: i32,
    pub sequence_score: u32,
    pub minimum_prefix: usize,
    pub keep_both: bool,
}

impl AdapterClipConfig {
    pub fn new(seed_mismatches: u32, palindrome_score: i32, sequence_score: u32) -> Self {
        Self {
            seed_mismatches,
            palindrome_score,
            sequence_score,
            minimum_prefix: 8,
            keep_both: false,
        }
    }
}

pub struct AdapterClip {
    prefixes: Vec<(Vec<u8>, Vec<u8>)>,
    common: Vec<ClipSequence>,
    forward: Vec<ClipSequence>,
    reverse: Vec<ClipSequence>,
    seed_limit: u32,
    palindrome_score: f32,
    sequence_score: f32,
    minimum_overlap: usize,
    minimum_prefix: usize,
    keep_both: bool,
}

impl AdapterClip {
    pub fn parse(spec: &str) -> Result<Self, String> {
        let parts: Vec<_> = spec.split(':').collect();
        let [path, seed, palindrome, sequence, extra @ ..] = parts.as_slice() else {
            return Err(
                "ILLUMINACLIP requires path:seedMismatches:palindromeScore:simpleScore".into(),
            );
        };
        if extra.len() > 2 {
            return Err("ILLUMINACLIP accepts up to six parameters".into());
        }
        let mismatches: u32 = number(seed, "adapter seed mismatches")?;
        let palindrome_score: i32 = number(palindrome, "palindrome score")?;
        let sequence_score: u32 = number(sequence, "simple adapter score")?;
        let minimum_prefix = extra
            .first()
            .map(|x| number(x, "minimum prefix"))
            .transpose()?
            .unwrap_or(8);
        let keep_both = match extra.get(1) {
            None => false,
            Some(flag) if flag.eq_ignore_ascii_case("true") => true,
            Some(flag) if flag.eq_ignore_ascii_case("false") => false,
            _ => return Err("ILLUMINACLIP keepBothReads must be true or false".into()),
        };
        let text =
            fs::read_to_string(path).map_err(|error| format!("adapter FASTA {path}: {error}"))?;
        Self::from_fasta(
            &text,
            AdapterClipConfig {
                seed_mismatches: mismatches,
                palindrome_score,
                sequence_score,
                minimum_prefix,
                keep_both,
            },
        )
    }

    /// Prepare adapters directly from FASTA text.
    pub fn from_fasta(text: &str, config: AdapterClipConfig) -> Result<Self, String> {
        let AdapterClipConfig {
            seed_mismatches,
            palindrome_score,
            sequence_score,
            minimum_prefix,
            keep_both,
        } = config;
        let mut sequences = fasta(text)?;
        let paired: Vec<_> = sequences
            .keys()
            .filter_map(|name| name.strip_suffix("/1"))
            .filter(|name| {
                name.starts_with("Prefix") && sequences.contains_key(&format!("{name}/2"))
            })
            .map(str::to_owned)
            .collect();
        let prefixes = paired
            .into_iter()
            .map(|name| {
                let mut forward = sequences.remove(&format!("{name}/1")).unwrap();
                let mut reverse = sequences.remove(&format!("{name}/2")).unwrap();
                let length = forward.len().min(reverse.len());
                forward.drain(..forward.len() - length);
                reverse.drain(..reverse.len() - length);
                (forward, reverse)
            })
            .collect();

        let mut groups: [HashSet<Vec<u8>>; 3] = std::array::from_fn(|_| HashSet::new());
        for (name, bases) in sequences {
            let index = if name.ends_with("/1") {
                1
            } else if name.ends_with("/2") {
                2
            } else {
                0
            };
            groups[index].insert(bases);
        }
        let [common, forward, reverse] =
            groups.map(|group| group.into_iter().map(ClipSequence::new).collect());
        Ok(Self {
            prefixes,
            common,
            forward,
            reverse,
            seed_limit: seed_mismatches.saturating_mul(2),
            palindrome_score: palindrome_score as f32,
            sequence_score: sequence_score as f32,
            minimum_overlap: (sequence_score as f32 / MATCH_SCORE).min(15.0) as usize,
            minimum_prefix,
            keep_both,
        })
    }

    pub fn apply(&self, forward: &mut Record, reverse: Option<&mut Record>) {
        let mut prefix = None;
        if let Some(reverse) = reverse.as_deref()
            && forward.survives
            && reverse.survives
            && !self.prefixes.is_empty()
        {
            let q1: Vec<_> = forward.scores().collect();
            let q2: Vec<_> = reverse.scores().collect();
            prefix = self
                .prefixes
                .iter()
                .filter_map(|(p1, p2)| {
                    self.palindrome((p1, forward.bases(), &q1), (p2, reverse.bases(), &q2))
                })
                .min();
        }
        self.simple(forward, prefix, &self.forward);
        if let Some(reverse) = reverse {
            let keep = prefix.map(|length| if self.keep_both { length } else { 0 });
            self.simple(reverse, keep, &self.reverse);
        }
    }

    fn simple(&self, record: &mut Record, mut limit: Option<isize>, mate: &[ClipSequence]) {
        if !record.survives {
            return;
        }
        if limit.is_none_or(|value| value > 0) && (!mate.is_empty() || !self.common.is_empty()) {
            let seeds = pack(record.bases().iter().copied(), false, true);
            let scores: Vec<_> = record.scores().collect();
            for adapter in mate.iter().chain(&self.common) {
                if let Some(position) = adapter.offset(record.bases(), &scores, &seeds, self) {
                    limit = Some(limit.map_or(position, |previous| previous.min(position)));
                }
            }
        }
        match limit {
            Some(length) if length > 0 => record.crop(0, record.len().min(length as usize)),
            Some(_) => record.survives = false,
            None => {}
        }
    }

    fn palindrome(
        &self,
        (prefix1, read1, quality1): (&[u8], &[u8], &[i32]),
        (prefix2, read2, quality2): (&[u8], &[u8], &[i32]),
    ) -> Option<isize> {
        let width = prefix1.len();
        let left_length = width + read1.len();
        let right_length = width + read2.len();
        let packed1 = pack(prefix1.iter().chain(read1).copied(), false, false);
        let packed2 = pack(prefix2.iter().chain(read2).copied(), true, false);
        if width >= packed1.len().min(packed2.len()) {
            return None;
        }
        let mut reference = width;
        let mut count = width.saturating_sub(SEED);
        let mut test = count;
        let max_count = left_length
            .max(right_length)
            .saturating_sub(15)
            .saturating_sub(self.minimum_prefix);

        while count < max_count {
            let other = |left: u64, right: &[u64]| {
                right
                    .get(test)
                    .is_some_and(|&candidate| (candidate ^ left).count_ones() <= self.seed_limit)
            };
            if other(packed1[reference], &packed2) || other(packed2[reference], &packed1) {
                let total = count + width + SEED;
                let skip_left = total.saturating_sub(right_length);
                let skip_right = total.saturating_sub(left_length);
                let length = total - skip_left - skip_right;
                let base_quality = |prefix: &[u8], bases: &[u8], scores: &[i32], index: usize| {
                    if index < width {
                        (prefix[index], 100)
                    } else {
                        (bases[index - width], scores[index - width])
                    }
                };
                let mut score = 0.0_f32;
                for i in 0..length {
                    let (left, q1) = base_quality(prefix1, read1, quality1, i + skip_left);
                    let (right, q2) =
                        base_quality(prefix2, read2, quality2, skip_right + length - i - 1);
                    let right = complement(right);
                    if left != b'N' && right != b'N' {
                        score += if left == right {
                            MATCH_SCORE
                        } else {
                            (-q1.min(q2) / 10) as f32
                        };
                    }
                }
                if score >= self.palindrome_score {
                    return Some(total as isize - (2 * width) as isize);
                }
            }
            count += 1;
            if count % 2 == 0 && reference + 1 < packed1.len().min(packed2.len()) {
                reference += 1;
            } else {
                test += 1;
            }
        }
        None
    }
}

fn fasta(text: &str) -> Result<BTreeMap<String, Vec<u8>>, String> {
    let mut records = BTreeMap::new();
    let mut current: Option<String> = None;
    let mut bases = Vec::new();
    for line in text.lines() {
        if let Some(header) = line.strip_prefix('>') {
            if let Some(name) = current.take() {
                records.insert(name, std::mem::take(&mut bases));
            }
            current = Some(header.trim().split(['|', ' ']).next().unwrap_or("").into());
        } else if current.is_some() && !line.starts_with(';') {
            bases.extend_from_slice(line.trim().as_bytes());
        }
    }
    if let Some(name) = current {
        records.insert(name, bases);
    }
    if records.is_empty()
        || records
            .iter()
            .any(|(name, bases)| name.is_empty() || !bases.is_ascii() || bases.is_empty())
    {
        return Err("adapter FASTA must contain named, nonempty ASCII sequences".into());
    }
    Ok(records)
}

struct ClipSequence {
    sequence: Vec<u8>,
    seeds: Vec<u64>,
    stride: usize,
}

impl ClipSequence {
    fn new(sequence: Vec<u8>) -> Self {
        let short = sequence.len() < SEED;
        let stride = if sequence.len() >= 24 { 4 } else { 1 };
        let seeds = pack(sequence.iter().copied(), false, short)
            .into_iter()
            .step_by(stride)
            .collect();
        Self {
            sequence,
            seeds,
            stride,
        }
    }

    fn offset(
        &self,
        read: &[u8],
        scores: &[i32],
        read_seeds: &[u64],
        clip: &AdapterClip,
    ) -> Option<isize> {
        let short = self.sequence.len() < SEED;
        let seed_count = if short {
            self.seeds.len().saturating_sub(clip.minimum_overlap)
        } else {
            self.seeds.len()
        };
        let adapter_mask = if short {
            mask(self.sequence.len())
        } else {
            u64::MAX
        };
        let read_count = read.len().saturating_sub(clip.minimum_overlap);
        let seeds = &read_seeds[..read_count];
        let full_count = read.len().saturating_sub(SEED - 1).min(read_count);
        let (full, tail) = seeds.split_at(full_count);
        let search = SeedSearch {
            full,
            tail,
            read_length: read.len(),
            adapter: &self.seeds[..seed_count],
            adapter_mask,
            stride: self.stride,
            limit: clip.seed_limit,
        };
        let offsets = search.offsets();
        offsets.into_iter().find(|&offset| {
            let start_read = offset.max(0) as usize;
            let start_adapter = (-offset).max(0) as usize;
            let length = (read.len() - start_read).min(self.sequence.len() - start_adapter);
            if length <= clip.minimum_overlap {
                return false;
            }
            let mut maximum = 0.0_f32;
            let mut run = 0.0_f32;
            for i in 0..length {
                let a = read[start_read + i];
                let b = self.sequence[start_adapter + i];
                let value = if a == b'N' || b == b'N' {
                    0.0
                } else if a == b {
                    MATCH_SCORE
                } else {
                    -scores[start_read + i] as f32 / 10.0
                };
                // In v0.39 the iterator's "previous" entry at a negative run
                // is that same negative entry, so the positive-run merge never fires.
                if (run > 0.0 && value < 0.0) || (run < 0.0 && value > 0.0) {
                    maximum = maximum.max(run);
                    run = value;
                } else {
                    run += value;
                }
            }
            maximum.max(run) >= clip.sequence_score
        })
    }
}

struct SeedSearch<'a> {
    full: &'a [u64],
    tail: &'a [u64],
    read_length: usize,
    adapter: &'a [u64],
    adapter_mask: u64,
    stride: usize,
    limit: u32,
}

impl SeedSearch<'_> {
    fn offsets(&self) -> BTreeSet<isize> {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("popcnt") {
            // SAFETY: POPCNT was detected on this CPU.
            return unsafe { self.offsets_popcnt() };
        }
        self.collect()
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "popcnt")]
    fn offsets_popcnt(&self) -> BTreeSet<isize> {
        self.collect()
    }

    #[inline(always)]
    fn collect(&self) -> BTreeSet<isize> {
        let mut offsets = BTreeSet::new();
        for (i, &read_seed) in self.full.iter().enumerate() {
            for (j, &adapter_seed) in self.adapter.iter().enumerate() {
                if ((read_seed ^ adapter_seed) & self.adapter_mask).count_ones() <= self.limit {
                    offsets.insert(i as isize - (j * self.stride) as isize);
                }
            }
        }
        for (i, &read_seed) in self.tail.iter().enumerate() {
            let i = self.full.len() + i;
            let overlap_mask = mask(self.read_length - i) & self.adapter_mask;
            for (j, &adapter_seed) in self.adapter.iter().enumerate() {
                if ((read_seed ^ adapter_seed) & overlap_mask).count_ones() <= self.limit {
                    offsets.insert(i as isize - (j * self.stride) as isize);
                }
            }
        }
        offsets
    }
}

fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

fn pack(bases: impl Iterator<Item = u8>, reverse: bool, pad: bool) -> Vec<u64> {
    let size = bases.size_hint().0;
    let padding = if pad { 15 } else { 0 };
    let mut seeds = Vec::with_capacity((size + padding).saturating_sub(15));
    let mut seed = 0_u64;
    for (index, base) in bases.chain(std::iter::repeat_n(b'N', padding)).enumerate() {
        let code = match if reverse { complement(base) } else { base } {
            b'A' => 1,
            b'T' => 2,
            b'C' => 4,
            b'G' => 8,
            _ => 0,
        };
        seed = if reverse {
            (seed >> 4) | (code << 60)
        } else {
            (seed << 4) | code
        };
        if index >= 15 {
            seeds.push(seed);
        }
    }
    seeds
}

fn mask(length: usize) -> u64 {
    u64::MAX << ((SEED - length.min(SEED)) * 4)
}
