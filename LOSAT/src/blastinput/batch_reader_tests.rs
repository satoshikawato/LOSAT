//! Unit tests of the batch reader's cutter (`BatchCutter`).
use super::*;

/// A record of `length` letters that holds none (the cutter reads only its length).
struct Letters(usize);

impl BatchRecord for Letters {
    type Skipped = ();

    fn read<R: Read>(
        _source: &mut FastaInputSource<R>,
        _lowercase: bool,
        _warn: &mut dyn FnMut(&[u8]) -> std::io::Result<()>,
    ) -> std::result::Result<Self, ReadError> {
        unreachable!("the cutter is fed directly")
    }

    fn length(&self) -> usize {
        self.0
    }

    fn believed(&self) -> Option<&BelievedIds> {
        None
    }

    fn cut_into(
        self,
        _interval: Option<RecordInterval>,
        _settings: &CutSettings,
        batch: &mut Vec<Self>,
        _skipped: &mut Vec<()>,
    ) {
        batch.push(self);
    }

    fn attach_skipped(_batch: &mut [Self], _skipped: &mut Vec<()>) {}
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:138-166
/// NCBI's batch counts its letters in a `TSeqPos` (32 bits, unsigned): a record that carries the
/// count past 2^32 wraps it, and the batch reads on until the wrapped count reaches the batch
/// size, as `seq_range::next_counted_batch` cuts tblastn's batches. (A record of 2^32 letters needs
/// 64-bit lengths.)
#[cfg(target_pointer_width = "64")]
#[test]
fn cutter_count_wraps_at_two_to_the_32_letters_as_ncbis_tseqpos() {
    let settings = CutSettings {
        range: None,
        keep_whole: false,
        around: 0,
        keep_skipped: false,
        batch_size: 10,
        count: None,
        blank_batch: true,
        skip_cut_mark: false,
    };
    let mut cutter = BatchCutter::new(settings);
    // 5 letters, then 2^32 - 3: the count wraps to 2, below the size.
    assert!(!cutter.add_record(Letters(5), 10));
    assert!(!cutter.add_record(Letters((1usize << 32) - 3), 10));
    // 8 more: 10, the batch is cut with the three records.
    assert!(cutter.add_record(Letters(8), 10));
    let lengths: Vec<usize> = cutter.batch().iter().map(Letters::length).collect();
    assert_eq!(lengths, [5, (1usize << 32) - 3, 8]);
    // The tblastn count agrees on the same lengths.
    let lengths = [5, (1usize << 32) - 3, 8];
    assert_eq!(
        crate::blastinput::seq_range::next_counted_batch(3, 0, 10, &mut |record| lengths[record]),
        (3, true)
    );
}
