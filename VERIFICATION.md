# Verification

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
