use super::super::input_source::Wait;
use super::*;

/// A reader of endless batches without records.
struct Endless;

impl NextBatch for Endless {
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

/// The thread is asked for one batch at a time, while fewer than the bound's units are unwritten:
/// a batch of m units read at `bound - 1` unwritten makes `bound + m - 1` the most read and
/// unwritten, and no batch is read beyond them.
#[test]
fn the_thread_reads_one_batch_at_a_time_below_the_bound() {
    let (sender, receiver) = mpsc::channel();
    let mut reader = ReadAhead::new(
        QueryReader::Input(Box::new(Endless)),
        10_002,
        true,
        &sender,
        |event| event,
    )
    .expect("the reader's thread starts");
    // The thread's events end when it ends.
    drop(sender);
    let mut batches = 0;
    let mut receive = |reader: &mut ReadAhead<'_>| {
        let event = receiver.recv().expect("the thread was asked for a batch");
        assert!(matches!(
            reader.received(event),
            Some(ReadEvent::Batch(batch)) if batch.is_empty()
        ));
        batches += 1;
    };
    // Below the bound, asked however often: one batch.
    reader.ask(0, 4);
    reader.ask(0, 4);
    reader.ask(3, 4);
    assert!(reader.pending());
    receive(&mut reader);
    assert!(!reader.pending());
    // That batch's units made 4 or more unwritten: no batch until fewer than 4 are.
    reader.ask(4, 4);
    reader.ask(3 + 100, 4);
    assert!(!reader.pending());
    reader.ask(3, 4);
    reader.ask(3, 4);
    assert!(reader.pending());
    receive(&mut reader);
    // Dropped, the reader stops its thread before its next read: the thread read the two
    // batches it was asked for and no more.
    drop(reader);
    assert!(receiver.recv().is_err());
    assert_eq!(batches, 2);
}
