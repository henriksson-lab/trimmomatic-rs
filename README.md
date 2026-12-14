# trimmomatic-rs

A native Rust translation of Trimmomatic v0.39, pinned to upstream commit
`e77bb89c70f60cb139393a22e89af47c5c1c69e8`. It trims adapters and filters
single-end and paired-end FASTQ reads. [Upstream source](https://github.com/usadellab/Trimmomatic/tree/e77bb89c70f60cb139393a22e89af47c5c1c69e8)

## About this translation

This is an experimental, LLM-assisted port. The aim is to reproduce the
behavior of the pinned Java release so existing workflows can use a native
binary without installing a JVM. The port keeps read order within each output
and supports plain FASTQ, gzip, and bzip2.

Use the upstream documentation for trimming methods and adapter selection.
Report Rust-specific issues in this repository. For more on the translation
approach, see the [Henriksson Lab's Rust translation notes](https://github.com/henriksson-lab/rustification).

## Benchmark snapshot

These development measurements compare a release build with the pinned Java
v0.39 source on an Intel Xeon Gold 6138 running Linux and OpenJDK 19. Both
programs ran with the same worker count, CPU affinity, gzip input and output,
and Shovill trimming steps. SE used the first mate. PE wrote all four outputs.
We checked SHA-256 digests of the decompressed FASTQ files.
[Shovill test reads and adapter FASTA](https://github.com/tseemann/shovill/tree/9f0e6c72227309f2c95bc7ce22f804b587e84a0e)

Median wall time in seconds across three interleaved runs, with 50,000 reads
for SE and 50,000 pairs for PE. The checkpoint is `2b379ab`.

| Mode | Workers | Java v0.39 | Rust checkpoint | Optimized Rust |
| --- | ---: | ---: | ---: | ---: |
| SE | 1 | 5.47 | 7.64 | 2.94 |
| SE | 4 | 2.84 | 3.86 | 0.86 |
| PE | 1 | 9.00 | 17.35 | 5.22 |
| PE | 4 | 3.82 | 9.06 | 2.24 |

The larger run repeated the 50,000-pair fixture six times as concatenated gzip
members. The median of two alternating four-worker runs on 300,000 pairs was
14.89 s for Java and 9.91 s for Rust. These timings describe this fixture and
machine.

```text
ILLUMINACLIP:trimmomatic.fa:1:30:11 LEADING:3 TRAILING:3 MINLEN:30 TOPHRED33
```

## Build and run

Use Rust 1.88 or newer.

```sh
cargo build --features cli --release --locked
target/release/trimmomatic-rs --help
```

### Single-end reads

```sh
target/release/trimmomatic-rs SE -threads 4 -phred33 \
  input.fq.gz trimmed.fq.gz LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
```

### Paired-end reads

```sh
target/release/trimmomatic-rs PE -threads 4 -phred33 \
  R1.fq.gz R2.fq.gz R1.paired.fq.gz R1.unpaired.fq.gz R2.paired.fq.gz R2.unpaired.fq.gz \
  ILLUMINACLIP:adapters.fa:2:30:10 SLIDINGWINDOW:4:15 MINLEN:36
```

## Use as a library

The library builds without the `cli` feature. Construct an
`adapter::AdapterClip` from FASTA text with `AdapterClip::from_fasta`, then build
a `pipeline::Trimmer` from an ordered list of `trim::Trim` steps. Call
`trim_read` or `trim_pair` for individual records. Paired calls return a
`PairStatus` for routing the surviving reads.

For caller-managed batches, `trim_pairs` reuses a status vector and
`trim_pairs_with_pool` accepts an existing Rayon pool. Both keep results
in input order. Refill records with `fastq::Record::reset_fastq` to reuse
their storage. Read the trimmed bases and qualities directly or append FASTQ
to a caller-owned buffer with `append_fastq`. Use `pipeline::run_paired_only`
for paired input files when only pairs with two surviving mates are needed.

## Compatibility

The port follows the classic v0.39 SE and PE commands and runs trimming steps
in command-line order. The Clap CLI accepts both Java-style flags such as
`-threads` and long options such as `--threads`. Supported steps are
`ILLUMINACLIP` with simple and palindrome clipping, `LEADING`, `TRAILING`,
`HEADCROP`, `TAILCROP`, `CROP`, `SLIDINGWINDOW`, `MAXINFO`, `MINLEN`, `MAXLEN`,
`AVGQUAL`, `BASECOUNT`, `TOPHRED33`, and `TOPHRED64`. Supply a local adapter
FASTA for `ILLUMINACLIP`.

Use `-phred33` or `-phred64` to set the quality encoding explicitly.
Otherwise, the port applies the v0.39 detection rule to the first 10,000
reads of each input. Both modes support `-trimlog`, `-summary`, and `-quiet`.
PE also supports `-basein`, `-baseout`, and `-validatePairs`.

The input format is four-line FASTQ. PE requires equal read counts, and
input and output files must be distinct. On Unix, both unpaired outputs
may use `/dev/null`. ZIP archives, Pairomatic, and post-v0.39 CLI extensions
are outside the scope of this port. Compare compressed output after
decompression.

## Verify against Java

The optional parity suite uses Java 17 or newer to build and run the pinned
reference. It checks FASTQ records, trim logs, and summaries across all classic
trimmers, paired-read routing, and plain and compressed files.

```sh
git clone --depth 1 --branch v0.39 https://github.com/usadellab/Trimmomatic.git /path/to/Trimmomatic
cargo build --features cli --locked
python3 tests/parity.py --upstream /path/to/Trimmomatic
```

The same harness accepts a packaged upstream release through `--jar`. The
classic CLI cases have also been checked against the
[Java v0.40 release](https://github.com/usadellab/Trimmomatic/releases/tag/v0.40).

## License

The port is distributed under the GNU GPL. See [LICENSE](LICENSE).
