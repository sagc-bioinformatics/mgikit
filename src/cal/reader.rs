//! Parallel cal reader: feeds mgikit's processing workers with batches of FASTQ text,
//! in place of the fastq reader/decompressor threads.
//!
//! The lane is split into read tasks of `read_chunk_reads(batch_reads)` DNBs (a multiple
//! of `batch_reads`, never spanning two FOVs). Each reader thread claims the next task in
//! lane order, reads that DNB range from every cycle of the FOV in one read per cycle,
//! then formats it as batches of up to `batch_reads` reads (R2, the barcode read, and R1)
//! into recycled buffers and sends them. Large reads matter on network shares, where many
//! small reads are slow. Batches are whole records, so no partial-read carry-over is
//! needed. With one reader and one worker the reads are processed in lane order; with
//! more, batches are processed in whatever order they're ready (as with fastq input and
//! several workers).

use super::fastq::format_slice;
use super::input::CalInput;
use anyhow::{anyhow, Context, Result};
use crossbeam_channel::{Receiver, Sender};
use log::info;
use memchr::memchr_iter;
use std::fs::File;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Arc;
use std::thread::{self, JoinHandle};

/// What the workers receive: (R2 bytes, R2 text, R2 line ends, R1 bytes, R1 text, R1 line ends).
pub type Batch = (usize, Vec<u8>, Vec<usize>, usize, Vec<u8>, Vec<usize>);
/// Recycled buffers come back from the workers as (_, buffer).
pub type Empty = (usize, Vec<u8>);

/// Smallest read per task, in DNBs (cal2fastq's default chunk): 322 cycles x 64 KB reads.
const MIN_READ_DNBS: usize = 65_536;

/// DNBs per read task: whole batches, at least `MIN_READ_DNBS`.
fn read_chunk_reads(batch_reads: usize) -> usize {
    MIN_READ_DNBS.div_ceil(batch_reads) * batch_reads
}

/// One read task: DNBs `start..start+len` of FOV `fov`.
struct Task {
    fov: usize,
    start: usize,
    len: usize,
}

/// Spawn the readers. After the last batch, one end marker is sent per worker, also on
/// error (so the workers finish); the error is returned by the handle.
pub fn spawn_readers(
    cal: Arc<CalInput>,
    batch_reads: usize,
    threads: usize,
    workers: usize,
    empty_rb: Receiver<Empty>,
    empty_rp: Receiver<Empty>,
    full: Sender<Batch>,
) -> JoinHandle<Result<()>> {
    thread::spawn(move || {
        let batch_reads = batch_reads.max(1);
        let tasks = chunk_tasks(&cal, read_chunk_reads(batch_reads));
        let threads = threads.max(1);
        info!(
            "Cal reader: {} reads of up to {} DNBs, sent as batches of up to {} reads, {} reader threads.",
            tasks.len(),
            read_chunk_reads(batch_reads),
            batch_reads,
            threads
        );
        let next = AtomicUsize::new(0);
        let failed = AtomicBool::new(false);
        let results: Vec<Result<()>> = thread::scope(|scope| {
            let handles: Vec<_> = (0..threads)
                .map(|_| {
                    let (cal, tasks, next, failed) = (&cal, &tasks, &next, &failed);
                    let (empty_rb, empty_rp, full) = (&empty_rb, &empty_rp, &full);
                    scope.spawn(move || {
                        let result = read_tasks(
                            cal,
                            tasks,
                            batch_reads,
                            next,
                            failed,
                            empty_rb,
                            empty_rp,
                            full,
                        );
                        if result.is_err() {
                            failed.store(true, Ordering::Relaxed);
                        }
                        result
                    })
                })
                .collect();
            handles
                .into_iter()
                .map(|h| {
                    h.join()
                        .unwrap_or_else(|_| Err(anyhow!("cal reader thread panicked")))
                })
                .collect()
        });
        for _ in 0..workers {
            // A closed channel means the workers are gone already; nothing to signal.
            let _ = full.send((0, Vec::new(), Vec::new(), 0, Vec::new(), Vec::new()));
        }
        results.into_iter().collect::<Result<Vec<()>>>()?;
        info!("Cal reader is done!");
        Ok(())
    })
}

/// One reader thread: claim tasks until none are left (or another reader failed); send
/// each task's reads as batches of up to `batch_reads`.
#[allow(clippy::too_many_arguments)]
fn read_tasks(
    cal: &CalInput,
    tasks: &[Task],
    batch_reads: usize,
    next: &AtomicUsize,
    failed: &AtomicBool,
    empty_rb: &Receiver<Empty>,
    empty_rp: &Receiver<Empty>,
    full: &Sender<Batch>,
) -> Result<()> {
    let mut tile = Vec::new();
    let mut open: Option<(usize, File)> = None;
    loop {
        let i = next.fetch_add(1, Ordering::Relaxed);
        if i >= tasks.len() || failed.load(Ordering::Relaxed) {
            return Ok(());
        }
        let task = &tasks[i];
        let fov = &cal.fovs[task.fov];
        if open.as_ref().map(|(f, _)| *f) != Some(task.fov) {
            let file = File::open(&fov.path).with_context(|| fov.path.display().to_string())?;
            open = Some((task.fov, file));
        }
        let file = &open.as_ref().unwrap().1;
        fov.header
            .read_chunk(file, task.start, task.len, &mut tile)
            .with_context(|| fov.path.display().to_string())?;

        for offset in (0..task.len).step_by(batch_reads) {
            let len = batch_reads.min(task.len - offset);
            let (_, mut r2) = empty_rb.recv().context("cal reader: workers stopped")?;
            let (_, mut r1) = empty_rp.recv().context("cal reader: workers stopped")?;
            r1.clear();
            r2.clear();
            format_slice(
                &tile,
                task.len,
                offset,
                len,
                task.start + offset,
                &cal.geometry,
                &fov.prefix,
                &mut r1,
                &mut r2,
            );
            let (lines_r2, lines_r1) = (line_ends(&r2), line_ends(&r1));
            full.send((r2.len(), r2, lines_r2, r1.len(), r1, lines_r1))
                .map_err(|_| anyhow!("cal reader: workers stopped"))?;
        }
    }
}

fn line_ends(text: &[u8]) -> Vec<usize> {
    memchr_iter(b'\n', text).collect()
}

/// Every FOV split into read tasks of `chunk` DNBs, in lane order.
fn chunk_tasks(cal: &CalInput, chunk: usize) -> Vec<Task> {
    let mut tasks = Vec::new();
    for (fov, f) in cal.fovs.iter().enumerate() {
        let dnbs = f.header.dnbs as usize;
        for start in (0..dnbs).step_by(chunk) {
            let len = chunk.min(dnbs - start);
            tasks.push(Task { fov, start, len });
        }
    }
    tasks
}

#[cfg(test)]
mod tests {
    use super::super::input::CalOptions;
    use super::*;
    use crossbeam_channel::bounded;

    fn g400() -> Arc<CalInput> {
        let opts = CalOptions {
            cal_dir: format!(
                "{}/testing_data/cal/g400/L01/calFile",
                env!("CARGO_MANIFEST_DIR")
            ),
            flowcell: "V350421375".into(),
            lane: "L01".into(),
            read1_cycles: Some(64),
            read2_cycles: Some(75),
            barcode_len: Some(10),
            dual_barcode_len: Some(10),
            ..Default::default()
        };
        Arc::new(CalInput::open(&opts, None).unwrap())
    }

    /// Run the readers with `threads` and act as `workers` workers; return R1 and R2 text
    /// in the order received, and the number of end markers.
    fn collect(batch_reads: usize, threads: usize, workers: usize) -> (String, String, usize) {
        let (empty_tx_rb, empty_rx_rb) = bounded(4);
        let (empty_tx_rp, empty_rx_rp) = bounded(4);
        let (full_tx, full_rx) = bounded(4);
        for _ in 0..4 {
            empty_tx_rb.send((0, vec![0u8; 16])).unwrap();
            empty_tx_rp.send((0, vec![0u8; 16])).unwrap();
        }
        let handle = spawn_readers(
            g400(),
            batch_reads,
            threads,
            workers,
            empty_rx_rb,
            empty_rx_rp,
            full_tx,
        );
        let (mut r1, mut r2, mut ends) = (String::new(), String::new(), 0);
        while ends < workers {
            let (n2, b2, l2, n1, b1, l1): Batch = full_rx.recv().unwrap();
            if n2 == 0 && n1 == 0 {
                ends += 1;
                continue;
            }
            assert_eq!(
                (l2.len() % 4, l1.len(), *l2.last().unwrap()),
                (0, l2.len(), n2 - 1)
            );
            r2.push_str(std::str::from_utf8(&b2[..n2]).unwrap());
            r1.push_str(std::str::from_utf8(&b1[..n1]).unwrap());
            empty_tx_rb.send((0, b2)).unwrap();
            empty_tx_rp.send((0, b1)).unwrap();
        }
        handle.join().unwrap().unwrap();
        (r1, r2, ends)
    }

    fn expected(read: u8) -> String {
        let path = format!(
            "{}/testing_data/cal/g400/expected/V350421375_L01_read_{read}.fq",
            env!("CARGO_MANIFEST_DIR")
        );
        std::fs::read_to_string(path).unwrap()
    }

    fn sorted_records(text: &str) -> Vec<String> {
        let lines: Vec<&str> = text.lines().collect();
        let mut records: Vec<String> = lines.chunks(4).map(|r| r.join("\n")).collect();
        records.sort();
        records
    }

    #[test]
    fn read_chunks_are_whole_batches_of_at_least_64k() {
        assert_eq!(read_chunk_reads(10_625), 74_375);
        assert_eq!(read_chunk_reads(65_536), 65_536);
        assert_eq!(read_chunk_reads(100_000), 100_000);
        assert_eq!(read_chunk_reads(1), 65_536);
    }

    #[test]
    fn one_reader_keeps_lane_order() {
        for batch in [1, 2, 5, 100] {
            let (r1, r2, ends) = collect(batch, 1, 3);
            assert_eq!(
                (r1, r2, ends),
                (expected(1), expected(2), 3),
                "batch {batch}"
            );
        }
    }

    #[test]
    fn several_readers_give_the_same_reads() {
        let (r1, r2, _) = collect(1, 4, 2);
        assert_eq!(sorted_records(&r1), sorted_records(&expected(1)));
        assert_eq!(sorted_records(&r2), sorted_records(&expected(2)));
    }
}
