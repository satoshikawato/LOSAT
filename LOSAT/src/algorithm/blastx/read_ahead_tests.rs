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
