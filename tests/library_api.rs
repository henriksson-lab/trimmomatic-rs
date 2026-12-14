use std::io;

use trimmomatic_rs::{
    adapter::{AdapterClip, AdapterClipConfig},
    fastq::Record,
    pipeline::{PairStatus, Trimmer},
    trim::Trim,
};

#[test]
fn reusable_pair_batches_keep_routing_and_fastq_order() -> Result<(), Box<dyn std::error::Error>> {
    let adapter = "AGATCGGAAGAGC";
    let clip = AdapterClip::from_fasta(
        &format!(">adapter\n{adapter}\n"),
        AdapterClipConfig::new(1, 30, 7),
    )?;
    let trimmer = Trimmer::new(vec![
        Trim::Adapter(clip),
        Trim::MinLength(8),
        Trim::ToPhred(33),
    ]);
    let record = |name: &str, bases: &str| {
        Record::from_fastq(
            name.into(),
            bases.as_bytes().to_vec(),
            name.into(),
            &vec![b'h'; bases.len()],
            64,
        )
    };
    let batch = || -> io::Result<_> {
        Ok([
            [
                record("both/1", &format!("GGCTATAC{adapter}"))?,
                record("both/2", "CCATTGGT")?,
            ],
            [
                record("forward/1", "TTTAGGCT")?,
                record("forward/2", "CTTG")?,
            ],
            [
                record("reverse/1", "TCG")?,
                record("reverse/2", "GGGTAGCT")?,
            ],
            [record("drop/1", "CAT")?, record("drop/2", "TGA")?],
        ])
    };
    let mut serial = batch()?;
    let mut statuses = Vec::new();
    trimmer.trim_pairs(&mut serial, &mut statuses)?;
    assert_eq!(
        statuses,
        [
            PairStatus::Both,
            PairStatus::ForwardOnly,
            PairStatus::ReverseOnly,
            PairStatus::Dropped
        ],
    );
    let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build()?;
    let mut parallel = batch()?;
    let mut reused = Vec::with_capacity(16);
    trimmer.trim_pairs_with_pool(&mut parallel, &mut reused, &pool)?;
    assert_eq!(statuses, reused);
    assert_eq!(reused.capacity(), 16);

    let mut fastq = Vec::new();
    let mut parallel_fastq = Vec::new();
    serial[0][0].append_fastq(&mut fastq);
    parallel[0][0].append_fastq(&mut parallel_fastq);
    assert_eq!(fastq, parallel_fastq);
    assert_eq!(fastq, b"@both/1\nGGCTATAC\n+both/1\nIIIIIIII\n");

    let dropped = &mut serial[3][0];
    dropped.reset_fastq("refilled", b"ACCGTCGT", "", b"IIIIIIII", 33)?;
    assert!(trimmer.trim_read(dropped)?);
    assert_eq!(dropped.bases(), b"ACCGTCGT");
    trimmer.trim_pairs(&mut [], &mut statuses)?;
    assert!(statuses.is_empty());
    Ok(())
}
