#!/usr/bin/env python3
"""Compare Rust output with a local build of the pinned Java release."""

import argparse
import bz2
import gzip
import os
from pathlib import Path
import random
import subprocess
import tempfile

COMMIT = "e77bb89c70f60cb139393a22e89af47c5c1c69e8"


def run(arguments, **kwargs):
    env = os.environ | {"LC_ALL": "C.UTF-8", "TZ": "UTC"}
    return subprocess.run(arguments, check=True, capture_output=True, env=env, **kwargs)


def read(path):
    data = path.read_bytes()
    if path.suffix == ".gz":
        return gzip.decompress(data)
    if path.suffix == ".bz2":
        return bz2.decompress(data)
    return data


def fastq(name, bases, qualities, comment=""):
    return f"@{name}\n{bases}\n+{comment}\n{qualities}\n".encode()


def opposite(bases):
    return bases.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def verify(rust, java, root):
    def compare(name, inputs, steps, opts=("-phred33",), extension=".fq", threads=4):
        mode = "PE" if len(inputs) == 2 else "SE"
        result = []
        for folder, executable, workers in [("java", java, 1), ("rust", [rust], threads)]:
            directory = root / name / folder
            directory.mkdir(parents=True)
            count = 4 if mode == "PE" else 1
            outputs = [directory / f"out{i}{extension}" for i in range(count)]
            log = directory / "trim.log"
            summary = directory / "summary.txt"
            observed = run([*executable, mode, "-threads", str(workers), "-quiet", *opts,
                            "-trimlog", log, "-summary", summary, *inputs, *outputs, *steps])
            assert not observed.stdout and not observed.stderr, (name, folder, observed.stderr)
            result.append([read(path) for path in [*outputs, log, summary]])
        for i, (reference, candidate) in enumerate(zip(*result, strict=True)):
            assert reference == candidate, (name, i, reference[:500], candidate[:500])
        print(f"PASS {name}")
        return result[1]

    randomizer = random.Random(89019)
    random_records = []
    for i in range(1245):
        length = randomizer.randint(1, 100)
        bases = "".join(randomizer.choices("ACGTN", k=length))
        qualities = "".join(chr(33 + randomizer.randrange(46)) for _ in bases)
        random_records.append(fastq(f"random-{i} annotation", bases, qualities, "comment" if i % 2 else ""))
    original = root / "random.fq"
    original.write_bytes(b"".join(random_records))
    for step in ["LEADING:21", "TRAILING:16", "SLIDINGWINDOW:4:16.5", "MAXINFO:35:0.65",
                 "MAXINFO:35:0", "MAXINFO:35:1", "CROP:15", "HEADCROP:4:50", "TAILCROP:3:55",
                 "MINLEN:32", "MAXLEN:65", "AVGQUAL:20", "BASECOUNT:N:1:6",
                 "TOPHRED64", "CROP:0"]:
        threads = 1 if step in ("MAXINFO:35:0", "CROP:0") else 4
        compare(step.replace(":", "-"), [original], [step], threads=threads)

    packed = root / "input.fq.gz"
    packed.write_bytes(gzip.compress(b"".join(random_records[:700]))
                       + gzip.compress(b"".join(random_records[700:])))
    compare("gzip-multimember", [packed], ["LEADING:8", "SLIDINGWINDOW:4:12", "MINLEN:10"],
            opts=(), extension=".fq.gz")
    compressed = root / "input.fq.bz2"
    compressed.write_bytes(bz2.compress(original.read_bytes()))
    compare("bzip2", [compressed], ["MINLEN:10", "MAXLEN:50"], extension=".fq.bz2")

    encoded = root / "phred64.fq"
    encoded.write_bytes(fastq("64", "ACTGNA", "hh@@hh"))
    result = compare("phred64-auto-and-conversion", [encoded], ["TOPHRED33"], opts=())
    assert result[0] == fastq("64", "ACTGNA", "II!!II")

    first, second = root / "paired_1.fq", root / "paired_2.fq"
    sizes = [(9, 8), (9, 2), (2, 8), (2, 2)]
    first.write_bytes(b"".join(fastq(f"pair{i}/1", "A"*n, "I"*n) for i, (n, _) in enumerate(sizes)))
    second.write_bytes(b"".join(fastq(f"pair{i}/2", "C"*n, "I"*n) for i, (_, n) in enumerate(sizes)))
    paired = compare("paired-routing", [first, second], ["MINLEN:4"], opts=("-phred33", "-validatePairs"))
    assert [entry.splitlines()[0] for entry in paired[:4]] == [b"@pair0/1", b"@pair1/1", b"@pair0/2", b"@pair2/2"]
    compare("mate-specific-crops", [first, second], ["HEADCROP:1:6:2:5", "TAILCROP:1:9:3:9"])

    sample = root / "amplicon.fq"
    left = "AAAACTAAAAGAAAAAAA"
    adapters = {
        "short": "GTTCCACTGTCGA",
        "medium": "CGGATCACGTTAGCCCTAGA",
        "long": "GTCTTCAGGACGTGACTCGAATGTATCGTACGA",
    }
    for name, sequence in adapters.items():
        fa = root / f"{name}.fa"
        fa.write_text(f">{name} synthetic\n{sequence[:8]}\n{sequence[8:]}\n")
        bases = left + sequence
        sample.write_bytes(fastq(f"adapter-{name}", bases, "I"*len(bases)))
        result = compare(f"adapter-{name}", [sample], [f"ILLUMINACLIP:{fa}:2:30:6"])
        assert result[0] == fastq(f"adapter-{name}", left, "I"*len(left))

    fa = root / "mutated.fa"
    adapter = adapters["long"]
    fa.write_text(f">adapter\n{adapter}\n")
    data = []
    for i in range(120):
        head = "".join(randomizer.choices("ACGT", k=21))
        tail = list(adapter[:randomizer.randrange(7, len(adapter) + 1)])
        for j in randomizer.sample(range(len(tail)), i % 4):
            tail[j] = randomizer.choice("ACGTN")
        bases = head + "".join(tail)
        scores = "I" * len(head) + "".join(randomizer.choices("!#5I", k=len(tail)))
        data.append(fastq(f"mutation-{i}", bases, scores))
    sample.write_bytes(b"".join(data))
    compare("adapter-with-mismatches", [sample], [f"ILLUMINACLIP:{fa}:2:30:9"])

    fa = root / "prefix.fa"
    f, r = "AGTGTTCTGATCGAGC", "ATGGGCATCAGTATCC"
    fa.write_text(f">PrefixSynthetic/1\n{f}\n>PrefixSynthetic/2\n{r}\n")
    insert = "CTGCTGCGTAAAGTCCGTGTCAAGTAT"
    bases1, bases2 = insert + opposite(r), opposite(insert) + opposite(f)
    first.write_bytes(fastq("read-through/1", bases1, "I"*len(bases1)))
    second.write_bytes(fastq("read-through/2", bases2, "I"*len(bases2)))
    for keep in ["false", "true"]:
        result = compare(f"palindrome-keep-both-{keep}", [first, second],
                         [f"ILLUMINACLIP:{fa}:2:30:6:8:{keep}"])
        clipped = fastq("read-through/1", insert, "I"*len(insert))
        if keep == "false":
            assert result[:4] == [b"", clipped, b"", b""]
        else:
            assert result[:4] == [clipped, b"", fastq("read-through/2", opposite(insert), "I"*len(insert)), b""]

    for binary, stem in [(java, "java"), ([rust], "rust")]:
        directory = root / stem
        directory.mkdir()
        run([*binary, "PE", "-quiet", "-threads", "1", "-phred33", "-basein", first,
             "-baseout", directory / "sample.fq.gz", "MINLEN:1"])
    for suffix in ("1P", "1U", "2P", "2U"):
        paths = [root / stem / f"sample_{suffix}.fq.gz" for stem in ("java", "rust")]
        assert read(paths[0]) == read(paths[1])
    print("PASS basein-baseout")

    malformed = root / "broken.fq"
    malformed.write_bytes(b"@read\nACTG\n+\nIII\n")
    probe_output = root / "broken-out.fq"
    output = subprocess.run([rust, "SE", "-phred33", malformed, probe_output, "MINLEN:1"], capture_output=True)
    assert output.returncode != 0 and b"matching sequence and quality lengths" in output.stderr
    old_source = original.read_bytes()
    output = subprocess.run([rust, "SE", "-phred33", original, original, "MINLEN:1"], capture_output=True)
    assert output.returncode != 0 and original.read_bytes() == old_source
    probe_output = root / "native-no-java.fq"
    result = subprocess.run([rust, "SE", "-quiet", "-threads", "1", "-phred33", sample, probe_output, "MINLEN:1"],
                            env={"PATH": "", "JAVA_HOME": "/nonexistent"}, check=True, capture_output=True)
    assert not result.stderr and sample.read_bytes() == probe_output.read_bytes()
    print("PASS malformed input, alias protection, and JVM-free execution")

    result = run([rust, "PE", "--help"])
    assert b"--basein" in result.stdout and b"ILLUMINACLIP" in result.stdout
    assert run([rust, "-version"]).stdout == b"0.39\n"
    assert b"Trimmomatic 0.39 compatibility" in run([rust, "--version"]).stdout
    positional = root / "-threads"
    positional.write_bytes(sample.read_bytes())
    probe = root / "clap.fq"
    run([rust, "SE", "--quiet", "--phred64", "-phred33", "--threads", "1",
         "--", positional.name, probe, "MINLEN:1", "TOPHRED33"], cwd=root)
    assert positional.read_bytes() == probe.read_bytes()
    result = subprocess.run([rust, "SE", "-threads", "0", sample, probe, "MINLEN:1"], capture_output=True)
    assert result.returncode == 2 and b"--threads" in result.stderr
    print("PASS Clap help, versions, flag spellings, and option terminator")
    if os.name == "posix":
        expected = []
        for name, program in (("java", java), ("rust", [rust])):
            left, right = (root / f"{name}-null-{mate}.fq.gz" for mate in (1, 2))
            run([*program, "PE", "-quiet", "-phred33", first, second, left, "/dev/null",
                 right, "/dev/null", "MINLEN:4"])
            expected.append([read(left), read(right)])
        assert expected[0] == expected[1]
        print("PASS repeated null device outputs")
    if Path("/dev/full").exists():
        result = subprocess.run(
            [rust, "SE", "-threads", "4", "-phred33", original, "/dev/full", "MINLEN:1"],
            capture_output=True,
            timeout=10,
        )
        assert result.returncode == 1 and b"closed" not in result.stderr
        print("PASS parallel output write failure")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    reference = parser.add_mutually_exclusive_group(required=True)
    reference.add_argument("--upstream", type=Path, help="Local checkout of Trimmomatic v0.39")
    reference.add_argument("--jar", type=Path, help="Use a packaged Trimmomatic Java release")
    parser.add_argument("--binary", type=Path, default=Path("target/debug/trimmomatic-rs"))
    parser.add_argument("--jdk", type=Path, help="JDK to compile and run the reference")
    args = parser.parse_args()
    javac = args.jdk / "bin/javac" if args.jdk else "javac"
    java = args.jdk / "bin/java" if args.jdk else "java"
    with tempfile.TemporaryDirectory(prefix="trimmomatic-rs-parity-") as directory:
        root = Path(directory)
        if args.jar:
            verify(args.binary.resolve(), [java, "-jar", args.jar.resolve()], root)
            return
        upstream = args.upstream.resolve()
        current = run(["git", "-C", upstream, "rev-parse", "HEAD"]).stdout.decode().strip()
        if current != COMMIT:
            parser.error(f"upstream must be {COMMIT}, found {current}")
        assert not run(["git", "-C", upstream, "status", "--porcelain", "--untracked-files=no"]).stdout
        classes = root / "classes"
        classes.mkdir()
        lib = upstream / "lib/jbzip2-0.9.jar"
        src = sorted((upstream / "src").rglob("*.java"))
        run([javac, "--release", "17", "-cp", lib, "-d", classes, *src])
        verify(args.binary.resolve(), [java, "-cp", os.pathsep.join(map(str, (classes, lib))),
                                       "org.usadellab.trimmomatic.Trimmomatic"], root)


if __name__ == "__main__":
    main()
