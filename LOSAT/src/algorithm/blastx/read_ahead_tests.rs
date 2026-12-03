use super::*;
use crate::blastinput::batch_reader::Wait;

/// A reader of endless batches without records.
struct Endless;

impl NextBatch<FastaRecord> for Endless {
    fn next_batch(
        &mut self,
        _batch_size: usize,
        _warn: &mut dyn FnMut(&[u8]) -> Result<()>,
        _wait: Wait<'_>,
    ) -> Result<Option<&[FastaRecord]>> {
        Ok(Some(&[]))
    }

    fn take_batch(&mut self) -> Vec<FastaRecord> {
        Vec::new()
    }
}

/// The thread reads ahead while its budget of units lasts, one batch at a time: at a bound of 4
/// units and batches of 3, it reads two (6 read and unwritten, `bound + m - 1`) and waits; one
/// unit written leaves 5 (no read), two more leave 3 (one batch read: 6 again). Each batch carries
/// the 3 units it charged, which the split asserts.
#[test]
fn the_thread_reads_ahead_while_its_unit_budget_lasts() {
    let (sender, receiver) = mpsc::channel();
    let mut reader = ReadAhead::new(
        QueryReader::Input(Box::new(Endless)),
        10_002,
        true,
        false,
        4,
        Box::new(|_| 3),
        &sender,
        |event| event,
    )
    .expect("the reader's thread starts");
    // The thread's events end when it ends.
    drop(sender);
    let mut batches = 0;
    let mut receive = |reader: &mut ReadAhead<'_>| {
        let event = receiver.recv().expect("the thread reads on its budget");
        assert!(matches!(
            reader.received(event),
            Some(ReadEvent::Batch(batch, Some(3), false)) if batch.is_empty()
        ));
        batches += 1;
    };
    // Below the bound, the thread reads without being asked: two batches.
    assert!(reader.pending(0));
    receive(&mut reader);
    assert!(reader.pending(3));
    receive(&mut reader);
    assert!(!reader.pending(6));
    // Units written give the thread its budget back: one batch once fewer than 4 are unwritten.
    reader.written(1);
    assert!(!reader.pending(5));
    reader.written(2);
    assert!(reader.pending(3));
    receive(&mut reader);
    assert!(!reader.pending(6));
    // Dropped, the reader stops its thread before its next read: the thread read the three
    // batches its budget allowed and no more.
    drop(reader);
    assert!(receiver.recv().is_err());
    assert_eq!(batches, 3);
}

/// Once the thread delivers a batch marked `last = true`, `pending()` turns false even below the
/// bound so the loop helps the pool instead of sleeping for `End`; `cut()` clears the mark.
#[test]
fn pending_stops_once_the_last_batch_is_received() {
    let (sender, _receiver) = mpsc::channel();
    let mut reader = ReadAhead::new(
        QueryReader::Input(Box::new(Endless)),
        10_002,
        true,
        false,
        4,
        Box::new(|_| 1),
        &sender,
        |event| event,
    )
    .expect("the reader's thread starts");
    assert!(reader.pending(1));
    assert!(matches!(
        reader.received(ReadEvent::Batch(Vec::new(), Some(1), true)),
        Some(ReadEvent::Batch(_, Some(1), true))
    ));
    assert!(!reader.pending(1));
    reader.cut(Box::new(Endless));
    assert!(!reader.pending(1));
    assert!(reader.in_place());
}

const TEST_TIMEOUT: std::time::Duration = std::time::Duration::from_secs(2);

fn start_unit_reader(bound: usize) -> (ReadAhead<'static>, mpsc::Receiver<ReadEvent>) {
    let (sender, receiver) = mpsc::channel();
    let reader = ReadAhead::new(
        QueryReader::Input(Box::new(Endless)),
        10_002,
        true,
        false,
        bound,
        Box::new(|_| 1),
        &sender,
        |event| event,
    )
    .expect("the reader's thread starts");
    (reader, receiver)
}

fn recv_unit_batch(reader: &mut ReadAhead<'_>, receiver: &mpsc::Receiver<ReadEvent>, label: &str) {
    let event = receiver
        .recv_timeout(TEST_TIMEOUT)
        .unwrap_or_else(|_| panic!("{label}"));
    assert!(matches!(
        reader.received(event),
        Some(ReadEvent::Batch(_, Some(1), false))
    ));
}

/// The reader thread's budget stays one unit past the loop's `bound` (`bound + 1`) while
/// `pending()` stays `unwritten < bound`, so the next batch is already read when a write brings
/// `in_flight` back to `bound`.
#[test]
fn the_thread_reads_one_unit_past_the_bound() {
    let (mut reader, receiver) = start_unit_reader(4);
    for i in 0..5 {
        recv_unit_batch(
            &mut reader,
            &receiver,
            &format!("expected bound + 1 = 5 batches at start, stopped at {i}"),
        );
    }
    assert!(!reader.pending(4));
    assert!(!reader.pending(5));
    // Writing one unit at 5 in flight leaves 4 == bound (`!pending(4)`) and lets the thread read
    // the 6th batch proactively.
    reader.written(1);
    recv_unit_batch(
        &mut reader,
        &receiver,
        "writing one unit credits the 6th batch",
    );
    drop(reader);
    assert!(receiver.recv_timeout(TEST_TIMEOUT).is_err());
}

/// `ReadEvent::Wait` is always emitted before a read that waits (`report.sync()` order), while
/// `NextBatch::if_unreadable()` is called to copy the reader only when `cin` is tied to standard
/// output (`cin_tied == true`).
#[test]
fn wait_event_forks_reader_only_when_cin_tied() {
    use std::sync::{
        atomic::{AtomicUsize, Ordering},
        Arc,
    };

    struct CountingWaitBatches {
        remaining: usize,
        reads: usize,
        forks: Arc<AtomicUsize>,
    }

    impl NextBatch<FastaRecord> for CountingWaitBatches {
        fn next_batch(
            &mut self,
            _batch_size: usize,
            _warn: &mut dyn FnMut(&[u8]) -> Result<()>,
            _wait: Wait<'_>,
        ) -> Result<Option<&[FastaRecord]>> {
            self.reads += 1;
            if self.remaining == 0 {
                return Ok(None);
            }
            self.remaining -= 1;
            Ok(Some(&[]))
        }

        fn take_batch(&mut self) -> Vec<FastaRecord> {
            Vec::new()
        }

        fn waits_before_next(&self) -> bool {
            self.reads > 0 && self.remaining > 0
        }

        fn if_unreadable(&self) -> Option<Box<dyn NextBatch<FastaRecord> + Send>> {
            if !self.waits_before_next() {
                return None;
            }
            self.forks.fetch_add(1, Ordering::Relaxed);
            Some(Box::new(Endless))
        }
    }

    for cin_tied in [false, true] {
        let forks = Arc::new(AtomicUsize::new(0));
        let reader = CountingWaitBatches {
            remaining: 2,
            reads: 0,
            forks: Arc::clone(&forks),
        };
        let (tx, rx) = mpsc::channel();
        let mut ahead = ReadAhead::new(
            QueryReader::Input(Box::new(reader)),
            10_002,
            true,
            cin_tied,
            4,
            Box::new(|_| 1),
            &tx,
            |event| event,
        )
        .expect("the reader's thread starts");
        drop(tx);
        let mut saw_wait = Vec::new();
        while let Ok(event) = rx.recv() {
            if let Some(ReadEvent::Wait(fork)) = ahead.received(event) {
                saw_wait.push(fork.is_some());
            }
        }
        assert_eq!(
            saw_wait,
            vec![cin_tied],
            "Wait event emitted once; carries fork only when cin_tied={cin_tied}"
        );
        assert_eq!(
            forks.load(Ordering::Relaxed),
            usize::from(cin_tied),
            "if_unreadable called only when cin_tied={cin_tied}"
        );
    }
}

/// Credits for written units are held until `written_units + bound + 1 > received_units` (avoiding
/// reader wakeups that would immediately block again during a multi-unit batch), still flush after
/// a `last == true` batch so the reader thread wakes to send `ReadEvent::End`, and stop once
/// `ReadEvent::End` arrives (`Source::Ended`).
#[test]
fn credits_are_coalesced_until_the_reader_can_read_again() {
    let (credits_tx, credits_rx) = mpsc::channel();
    let mut reader = ReadAhead {
        source: Source::Thread(credits_tx),
        batch_size: 10_002,
        bound: 4,
        local: VecDeque::new(),
        first: None,
        last_seen: false,
        received_units: 0,
        written_units: 0,
        held_credits: 0,
    };
    let next_credit = || credits_rx.try_recv().ok();
    // Receive one 10-unit batch: reader budget is bound + 1 = 5, so writes 1..5 leave
    // `written + 5 <= 10` and send no credit.
    assert!(reader
        .received(ReadEvent::Batch(Vec::new(), Some(10), false))
        .is_some());
    for _ in 0..5 {
        reader.written(1);
        assert_eq!(
            next_credit(),
            None,
            "no credit sent while received units still cover bound + 1"
        );
    }
    // The 6th write brings `written + 5 = 11 > 10` and flushes all 6 held credits in one send.
    reader.written(1);
    assert_eq!(next_credit(), Some(6));
    assert_eq!(next_credit(), None);
    // Receive a final 6-unit batch (`last == true`, total received 16): writes 7..11 hold credits
    // (`11 + 5 <= 16`), and write 12 (`12 + 5 = 17 > 16`) flushes them so the reader wakes to emit
    // `ReadEvent::End`.
    assert!(reader
        .received(ReadEvent::Batch(Vec::new(), Some(6), true))
        .is_some());
    for _ in 0..5 {
        reader.written(1);
        assert_eq!(next_credit(), None);
    }
    reader.written(1);
    assert_eq!(next_credit(), Some(6));
    // After `ReadEvent::End` arrives (`Source::Ended`), further writes send nothing.
    assert!(reader.received(ReadEvent::End(Ok(()))).is_some());
    reader.written(4);
    assert_eq!(next_credit(), None);
}

/// With `bound = 16` (`refill = bound / 4 = 4`), the reader thread reads 20 single-unit batches at
/// start; writes 1..3 hold their credits while more than `bound` units remain unwritten, and the
/// 4th write flushes all 4 credits in one burst so the thread reads batches 21..24 in one wakeup.
#[test]
fn burst_refill_coalesces_single_unit_writes_above_the_bound() {
    let (mut reader, receiver) = start_unit_reader(16);
    for i in 0..20 {
        recv_unit_batch(
            &mut reader,
            &receiver,
            &format!("expected bound + refill = 20 batches at start, stopped at {i}"),
        );
    }
    // Writes 1..3 leave 19, 18, 17 > 16 unwritten: credits are held and no batch arrives yet.
    for _ in 0..3 {
        reader.written(1);
    }
    assert_eq!(reader.held_credits, 3);
    assert!(receiver.try_recv().is_err());
    // The 4th write reaches 16 unwritten, flushes all 4 credits at once, and lets the thread read
    // 4 more batches in a single refill burst.
    reader.written(1);
    assert_eq!(reader.held_credits, 0);
    for i in 0..4 {
        recv_unit_batch(
            &mut reader,
            &receiver,
            &format!("expected 4 refill batches after burst credit, stopped at {i}"),
        );
    }
    drop(reader);
}
