# Trimmomatic in Rust

A native Rust command-line port of the Trimmomatic v0.39 FASTQ trimming
pipeline. It runs single-end and paired-end reads in bounded batches, keeps
the input order in each output, and supports plain FASTQ, gzip, and bzip2.
The executable uses Rust codecs and trimming code throughout.

## Build and run

Use Rust 1.88 or newer.

```sh
cargo build --release --locked

target/release/trimmomatic-rs SE -threads 4 -phred33 \
  input.fq.gz trimmed.fq.gz LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36

target/release/trimmomatic-rs PE -threads 4 -phred33 \
  R1.fq.gz R2.fq.gz R1.paired.fq.gz R1.unpaired.fq.gz R2.paired.fq.gz R2.unpaired.fq.gz \
  ILLUMINACLIP:adapters.fa:2:30:10 SLIDINGWINDOW:4:15 MINLEN:36

target/release/trimmomatic-rs --help
```

With a fixed Phred offset, use `-phred33` or `-phred64`. Without an
explicit offset, the port applies the v0.39 histogram rule to the first
10,000 reads of each input. PE supports `-basein`, `-baseout`, and
`-validatePairs`. Both modes support `-trimlog`, `-summary`, and `-quiet`.

Steps run in command-line order. Supported steps are `ILLUMINACLIP` with
simple and palindrome clipping, `LEADING`, `TRAILING`, `HEADCROP`,
`TAILCROP`, `CROP`, `SLIDINGWINDOW`, `MAXINFO`, `MINLEN`, `MAXLEN`,
`AVGQUAL`, `BASECOUNT`, `TOPHRED33`, and `TOPHRED64`. Use a local
adapter FASTA with `ILLUMINACLIP`. Adapter FASTA files are supplied by the
user because upstream distributes Illumina sequences under separate terms.

## Compatibility scope

The port targets the four-line FASTQ format and the classic v0.39 SE/PE
interface. PE fails on unequal read counts. Input and output files must
be distinct to prevent accidental overwrite. ZIP archives, the separate
Pairomatic utility, and post-v0.39 CLI extensions are outside this scope.
Compressed files use native codec encoders, so parity is checked on
decompressed FASTQ.

## Verify against Java

Java 17 is used only to run the reference in this optional test suite.
The v0.39 source is pinned at `e77bb89c70f60cb139393a22e89af47c5c1c69e8`.

```sh
git clone --depth 1 --branch v0.39 https://github.com/usadellab/Trimmomatic.git /path/to/Trimmomatic
cargo build --locked
python3 tests/parity.py --upstream /path/to/Trimmomatic
```

The parity suite compares FASTQ records, trim logs, and summaries. It
covers ordered parallel processing, all classic trimmers, compression,
Phred detection, mate routing, and simple and palindrome adapter clipping.
It also checks malformed-input errors, protection against overwriting an
input, and Native CLI execution with an empty executable search path.

The same classic CLI cases also match the
[official Java v0.40 release](https://github.com/usadellab/Trimmomatic/releases/tag/v0.40).
To run that comparison, pass its JAR to `tests/parity.py --jar`.

Based on the [Usadel Lab Trimmomatic v0.39 source](https://github.com/usadellab/Trimmomatic/tree/v0.39).
The port is distributed under the GNU GPL. See [LICENSE](LICENSE).
