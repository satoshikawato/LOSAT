//! The query batches of a run as NCBI's batch loop reads them, one batch per turn: the records of
//! the shared reader (`fasta_reader::FastaInputSource`, NCBI's `CBlastFastaInputSource`) cut into
//! reader batches (`BatchCutter`), the reader of one batch per call (`BatchReader`, `NextBatch`),
//! and the run's wait before a read (`Wait`). One reader for every program that reads its query
//! input batch by batch; each program's record (`BatchRecord`) says how a record is read and how
//! `-query_loc` cuts it.
use anyhow::Result;
use std::io::Read;
use std::ops::DerefMut;

use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::blastinput::fasta_reader::{FastaInputSource, FastaRecord, ParseErrorCode, ReadError};
use crate::blastinput::query_batch::BatchCount;
use crate::blastinput::seq_range::{record_interval, RecordInterval, SequenceRange};

/// A program's query record as the batch reader reads and cuts it (`BatchCutter::add_record`):
/// BLASTX's (`algorithm::blastx::input::FastaRecord`, cut to its `-query_loc` interval as it is
/// read) and the shared reader's (`fasta_reader::FastaRecord`, TBLASTN's: kept whole).
pub(crate) trait BatchRecord: Sized {
    /// What a batch keeps of a record that the range skips (`CutSettings::keep_skipped`), given to
    /// the batch's first record (`attach_skipped`).
    type Skipped;

    /// The next record of `source`, its reader messages written to `warn` as they are read;
    /// `lowercase`: whether the record keeps its lowercase mask (`-lcase_masking`).
    fn read<R: Read>(
        source: &mut FastaInputSource<R>,
        lowercase: bool,
        warn: &mut dyn FnMut(&[u8]) -> std::io::Result<()>,
    ) -> std::result::Result<Self, ReadError>;

    /// The letters of the whole record.
    fn length(&self) -> usize;

    /// The Seq-ids `-parse_deflines` read (`BatchCount`), `None` without the option.
    fn believed(&self) -> Option<&BelievedIds>;

    /// The record added to its batch `batch` with its interval of the range (`None` without
    /// one), as `settings` cut it; a record that the range skips goes to `skipped` where the
    /// batch keeps it.
    fn cut_into(
        self,
        interval: Option<RecordInterval>,
        settings: &CutSettings,
        batch: &mut Vec<Self>,
        skipped: &mut Vec<Self::Skipped>,
    );

    /// The end of a batch read: the records that the range skipped (`skipped`, taken) go with its
    /// first record.
    fn attach_skipped(batch: &mut [Self], skipped: &mut Vec<Self::Skipped>);
}

/// TBLASTN's query record: its reader messages kept on the record (`FastaRecord::warnings`,
/// written with its batch's), its letters as read (lowercase kept), and the record kept whole in
/// its batch, a record that `-query_loc` skips too (the searched queries are cut from the batch's
/// records, `seq_range::cut_queries`).
impl BatchRecord for FastaRecord {
    type Skipped = ();

    fn read<R: Read>(
        source: &mut FastaInputSource<R>,
        _lowercase: bool,
        warn: &mut dyn FnMut(&[u8]) -> std::io::Result<()>,
    ) -> std::result::Result<Self, ReadError> {
        source.next_sequence(warn)
    }

    fn length(&self) -> usize {
        self.seq().len()
    }

    fn believed(&self) -> Option<&BelievedIds> {
        FastaRecord::believed(self)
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

    fn attach_skipped(_batch: &mut [Self], skipped: &mut Vec<()>) {
        skipped.clear();
    }
}

/// How a reader batch is cut: the range that cuts each record (`-query_loc`), whether a cut
/// record keeps its whole letters (the archive; BLASTX's `FastaRecord::cut_in_place`), the letters
/// on each side of its interval that it keeps (`FastaRecord::keep_around`), whether the batch keeps
/// the records that the range skips (`FastaRecord::skipped`), the letters of a batch, and under
/// `-parse_deflines` NCBI's count of the records (`BatchCount`).
#[derive(Clone)]
pub(crate) struct CutSettings {
    pub(crate) range: Option<SequenceRange>,
    pub(crate) keep_whole: bool,
    pub(crate) around: usize,
    pub(crate) keep_skipped: bool,
    /// The letters of each batch of `BatchCutter::add` and `read_source_batches`; a caller of
    /// `BatchReader::next_batch` gives the size of each batch with its call instead.
    pub(crate) batch_size: usize,
    pub(crate) count: Option<BatchCount>,
    /// Whether an input of no record (blank lines alone) gives one empty batch (NCBI's query
    /// factory refuses it, `Empty CBlastQueryVector`; every caller but ABI v1's).
    pub(crate) blank_batch: bool,
    /// Whether the reader's `IdScope` already marked each uncut record as it read it, so that a
    /// record that `range` cuts or skips does not hash its uncut letters a second time (BLASTX's
    /// `FastaRecord::uncut_query_mark`).
    pub(crate) skip_cut_mark: bool,
}

/// Where `read_source_batches` gives each batch.
pub(crate) type Deliver<'d, T> = &'d mut dyn FnMut(&[T]) -> Result<()>;

/// The run's wait before a read of its query input that may block (`ostream::before_read`):
/// whether the input can still be read (false: `cin`'s tie failed, `cin` is bad).
pub(crate) type Wait<'w> = &'w mut dyn FnMut() -> Result<bool>;

/// A read that does not wait: the input is in memory or read before the search, or the caller
/// has no report stream.
pub(crate) fn no_wait() -> Result<bool> {
    Ok(true)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:140-171
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:260-293
/// The reader batches of BLASTX's records (`add_record` each record in the order it was read,
/// `finish_batch` at the end), each given by `batch` once it is cut: the batch once it holds
/// `batch_size` letters or more, the rest at the end. With a range (`-query_loc`) the batch counts the length of the whole
/// record and cuts the record to its interval; a record whose interval starts more than one
/// letter past its end adds nothing and is not kept (it keeps its number: the reader counted it),
/// so the last batch can hold none (NCBI's query factory refuses it, `Empty CBlastQueryVector`).
/// Under `-parse_deflines` a record counts as NCBI's reader counts it (`BatchCount`: a repeated
/// id by its first record's letters). Each batch given is dropped (`clear`) or taken (`take_batch`):
/// one batch is held at a time, as NCBI's loop holds one.
pub(crate) struct BatchCutter<T: BatchRecord> {
    settings: CutSettings,
    batch: Vec<T>,
    /// The batch's records that the range skipped, for its first record (`FastaRecord::skipped`):
    /// NCBI's reader added them to its scope.
    skipped: Vec<T::Skipped>,
    /// The letters the batch has read (`size_read`, NCBI's `TSeqPos`: an unsigned 32-bit count,
    /// whose sum wraps past 2^32 letters as NCBI's does).
    letters: u32,
    /// The records the batch has read, kept or not.
    read: usize,
    /// Whether a batch has been cut.
    delivered: bool,
}

impl<T: BatchRecord> BatchCutter<T> {
    pub(crate) fn new(settings: CutSettings) -> Self {
        Self {
            settings,
            batch: Vec::new(),
            skipped: Vec::new(),
            letters: 0,
            read: 0,
            delivered: false,
        }
    }

    /// The next record read: cut to its interval and added to the batch, for a batch of
    /// `batch_size` letters: whether the batch now holds them, so that it is cut there (`batch`
    /// gives it until the next call of `add_record` or `clear`).
    pub(crate) fn add_record(&mut self, record: T, batch_size: usize) -> bool {
        let length = record.length();
        self.read += 1;
        let interval = self
            .settings
            .range
            .as_ref()
            .map(|range| record_interval(range, length));
        let skipped = matches!(interval, Some(RecordInterval::PastEnd));
        // A skipped record counts 0 and joins the scope (`BatchCount::count`). NCBI adds each
        // record's length (`TSeqPos`) to its `TSeqPos` count, modulo 2^32 (defined unsigned
        // arithmetic, copied as `seq_range::next_counted_batch` does).
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:138-166
        let counted = match self.settings.count.as_mut() {
            Some(count) => count.count(record.believed(), length, skipped),
            None if skipped => 0,
            None => length,
        };
        self.letters = self.letters.wrapping_add(counted as u32);
        record.cut_into(interval, &self.settings, &mut self.batch, &mut self.skipped);
        if self.letters as usize >= batch_size {
            self.cut_batch();
            self.letters = 0;
            self.read = 0;
            if let Some(count) = self.settings.count.as_mut() {
                count.end_batch();
            }
            return true;
        }
        false
    }

    /// The end of the records: whether a last batch is cut (`batch` gives it), even one that holds
    /// none because the range skipped its records (NCBI's query factory then refuses it). Input of
    /// no record (blank lines alone) gives one empty batch; the caller does not call this for an
    /// input that has nothing at all.
    pub(crate) fn finish_batch(&mut self) -> bool {
        let last = self.read > 0 || (self.settings.blank_batch && !self.delivered);
        if last {
            self.cut_batch();
        }
        last
    }

    /// The batch read ends: the records that the range skipped go with its first record.
    fn cut_batch(&mut self) {
        T::attach_skipped(&mut self.batch, &mut self.skipped);
        self.delivered = true;
    }

    /// The batch cut last (`add_record`, `finish_batch`).
    pub(crate) fn batch(&self) -> &[T] {
        &self.batch
    }

    /// The batch cut last, taken out (its records are moved, not copied): the cutter holds no
    /// batch until the next is cut.
    pub(crate) fn take_batch(&mut self) -> Vec<T> {
        std::mem::take(&mut self.batch)
    }

    /// A copy of this cutter between two batches (after `add_record` cut one, before the next
    /// record), which cuts the batches after it as this one would.
    #[cfg(feature = "parallel")]
    fn fork(&self) -> Self {
        debug_assert!(self.read == 0 && self.letters == 0 && self.skipped.is_empty());
        Self {
            settings: self.settings.clone(),
            batch: Vec::new(),
            skipped: Vec::new(),
            letters: 0,
            read: 0,
            delivered: self.delivered,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-261
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:931-938
    /// The batch cut last is dropped: NCBI's batch is local to one turn of the loop, and the batch
    /// read for the next turn replaces it.
    pub(crate) fn clear(&mut self) {
        self.batch.clear();
    }
}

/// A reader of a run's query batches (`native::run_query_batches`), one batch per call: the
/// command line's (`BatchReader`, over the query file or `cin`) or the library's
/// (`local::RecordBatches`, over records in memory).
pub(crate) trait NextBatch<T> {
    /// The next reader batch, of `batch_size` letters (the batch ends with the record that
    /// reaches them), `None` once the reading has ended, each record's messages going to `warn`
    /// as the record is read; the run waits (`wait`) where the read may block. The batch given
    /// before is dropped first (one batch is held at a time); the records of the returned batch
    /// stay until the next call or `take_batch`.
    fn next_batch(
        &mut self,
        batch_size: usize,
        warn: &mut dyn FnMut(&[u8]) -> Result<()>,
        wait: Wait<'_>,
    ) -> Result<Option<&[T]>>;

    /// The batch given last, taken out (its records are moved, not copied).
    #[cfg(feature = "parallel")]
    fn take_batch(&mut self) -> Vec<T>;

    /// Whether the next call of `next_batch` waits before it reads after a batch (`wait`): true
    /// after a batch that reached its size while the input's end has not been seen, false before
    /// the first batch, once the input's end was seen, and for records in memory.
    #[cfg(feature = "parallel")]
    fn waits_before_next(&self) -> bool {
        false
    }

    /// Where the next call of `next_batch` waits before it reads after a batch (`wait`) and the
    /// run's `cin` tie can find the input unreadable: a copy of this reader that reads on as this
    /// one does where that wait finds the input unreadable, without a wait
    /// (`FastaInputSource::fork_ended`). `None` where no such wait comes: before the first batch,
    /// once the input's end was seen, and for records in memory.
    #[cfg(feature = "parallel")]
    fn if_unreadable(&self) -> Option<Box<dyn NextBatch<T> + Send>> {
        None
    }

    /// Whether no batch follows the batch given last, known without a read or a wait: the reading
    /// ended with it, or its input's end was seen after it (`BatchReader::reading_ends`). `false`
    /// where that is not known before the next call (records in memory, which their loop reads on
    /// in place at once).
    #[cfg(feature = "parallel")]
    fn ends_reading(&mut self) -> bool {
        false
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-261
// NCBI reference (598d8ae6): c++/src/util/line_reader.cpp:100-104
/// The records of `source`, read one at a time and cut into reader batches (`BatchCutter`), one
/// batch per call of `next_batch` as NCBI's loop reads one per turn; an input without a line gives
/// no batch. A reader error is turned into the run's error by `error` (the command line's:
/// `ReadError::into_app_error`; ABI v1's: the reader's message as it is). The run waits (`wait`)
/// where NCBI's loop reads the input next: before the first read, and after each batch while the
/// input has not ended (the end of its stream was not seen, NCBI's `eofbit`: its next read is the
/// first of the next batch). Once the end was seen, with the last batch's last record, NCBI's loop
/// reads no more: its test of the end answers from the stream's state. Where the wait finds the
/// input unreadable (`cin` bad), the input ends there: the records read so far stay (the next
/// record's defline, read with the batch's last record, has no letters). A batch size of 0 reads
/// no record: after the wait, an input that has not ended gives one batch without a query (NCBI's
/// query factory refuses it, `Empty CBlastQueryVector`).
pub(crate) struct BatchReader<S, T: BatchRecord> {
    /// The source, borrowed (`read_source_batches`) or owned (`QueryStream::into_batches`).
    source: S,
    lowercase: bool,
    cutter: BatchCutter<T>,
    error: fn(ReadError) -> anyhow::Error,
    /// Where the next call of `next_batch` reads.
    at: ReaderAt,
}

/// Where a `BatchReader` reads next.
#[derive(Clone, Copy)]
enum ReaderAt {
    /// Its first read: the run waits before it.
    First,
    /// The read after a batch that reached its size: the run waits before it, unless the input's
    /// end was seen.
    AfterBatch,
    /// Nothing: the reading ended (the last batch was given, or an error).
    End,
}

/// The end of a reader batch at the reader's error (`BatchReader::next_batch_ended`): the error,
/// with the messages of the read that failed (NCBI writes them with the batch's, before its error).
pub(crate) struct ReadFailure {
    pub(crate) error: ReadError,
    pub(crate) warnings: Vec<u8>,
}

/// A reader batch taken out of the reader (`BatchReader::next_batch_ended`): its records and the
/// reader's error that ended it (`failure`; the records are those read before it).
pub(crate) struct ReaderBatch<T> {
    pub(crate) records: Vec<T>,
    pub(crate) failure: Option<ReadFailure>,
}

impl<R: Read, S: DerefMut<Target = FastaInputSource<R>>, T: BatchRecord> BatchReader<S, T> {
    pub(crate) fn new(
        source: S,
        lowercase: bool,
        settings: CutSettings,
        error: fn(ReadError) -> anyhow::Error,
    ) -> Self {
        Self {
            source,
            lowercase,
            cutter: BatchCutter::new(settings),
            error,
            at: ReaderAt::First,
        }
    }

    /// `NextBatch::next_batch`, the batch taken out with how its reading ended (`ReaderBatch`): a
    /// reader error ends the reading with the batch of the records read before it, which NCBI's
    /// loop reads in the turn that fails (the error of a read after a full batch: a batch without
    /// a record).
    pub(crate) fn next_batch_ended(
        &mut self,
        batch_size: usize,
        warn: &mut dyn FnMut(&[u8]) -> Result<()>,
        wait: Wait<'_>,
    ) -> Result<Option<ReaderBatch<T>>> {
        let Some(failure) = self.read_batch(batch_size, warn, wait)? else {
            return Ok(None);
        };
        Ok(Some(ReaderBatch {
            records: self.cutter.take_batch(),
            failure,
        }))
    }

    /// Whether no batch follows the batch read last: the reading ended with it, or, after a batch
    /// that reached its size, the input's end was seen, so that the next read reads nothing
    /// (`read_batch`); `input_ended` first, so that `end` does not wait for a line.
    #[cfg(feature = "parallel")]
    fn reading_ends(&mut self) -> bool {
        matches!(self.at, ReaderAt::End) || (self.source.input_ended() && self.source.end())
    }

    /// The next reader batch read into the cutter (`next_batch`): `None` once the reading has
    /// ended, else the batch with the reader's error that ended it, if any (the batch then holds
    /// the records read before the error).
    fn read_batch(
        &mut self,
        batch_size: usize,
        warn: &mut dyn FnMut(&[u8]) -> Result<()>,
        wait: Wait<'_>,
    ) -> Result<Option<Option<ReadFailure>>> {
        self.cutter.clear();
        match std::mem::replace(&mut self.at, ReaderAt::End) {
            ReaderAt::End => return Ok(None),
            ReaderAt::First => {
                if !wait()? {
                    self.source.end_input();
                }
                if self.source.end() {
                    return Ok(None);
                }
                // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:140-171
                if batch_size == 0 {
                    return Ok(Some(None));
                }
            }
            ReaderAt::AfterBatch => {
                if !self.source.input_ended() && !wait()? {
                    self.source.end_input();
                }
            }
        }
        while !self.source.end() {
            match next_record(&mut self.source, self.lowercase, warn) {
                Ok(Some(record)) => {
                    if self.cutter.add_record(record, batch_size) {
                        self.at = ReaderAt::AfterBatch;
                        return Ok(Some(None));
                    }
                }
                Ok(None) => break,
                Err(Failure::Write(written)) => return Err(written),
                Err(Failure::Reader(error, warnings)) => {
                    return Ok(Some(Some(ReadFailure { error, warnings })))
                }
            }
        }
        if !self.cutter.finish_batch() {
            return Ok(None);
        }
        Ok(Some(None))
    }
}

impl<R, S, T> NextBatch<T> for BatchReader<S, T>
where
    R: Read,
    S: DerefMut<Target = FastaInputSource<R>>,
    T: BatchRecord + Send + 'static,
    T::Skipped: Send + 'static,
{
    /// The size in the reader's `CutSettings` is not read. A reader error is the run's error
    /// (`error`), after the records of its batch read before it.
    fn next_batch(
        &mut self,
        batch_size: usize,
        warn: &mut dyn FnMut(&[u8]) -> Result<()>,
        wait: Wait<'_>,
    ) -> Result<Option<&[T]>> {
        let error = self.error;
        match self.read_batch(batch_size, warn, wait)? {
            None => Ok(None),
            Some(Some(failure)) => Err(error(failure.error)),
            Some(None) => Ok(Some(self.cutter.batch())),
        }
    }

    #[cfg(feature = "parallel")]
    fn take_batch(&mut self) -> Vec<T> {
        self.cutter.take_batch()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-261
    /// Whether a wait precedes the next read (after a batch whose input has not ended).
    #[cfg(feature = "parallel")]
    fn waits_before_next(&self) -> bool {
        matches!(self.at, ReaderAt::AfterBatch) && !self.source.input_ended()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-261
    /// The wait after a batch whose input has not ended; where it finds `cin` bad, NCBI's reader
    /// reads the defline put back with the batch's last record and nothing more.
    #[cfg(feature = "parallel")]
    fn if_unreadable(&self) -> Option<Box<dyn NextBatch<T> + Send>> {
        if !self.waits_before_next() {
            return None;
        }
        Some(Box::new(BatchReader {
            source: Box::new(self.source.fork_ended()),
            lowercase: self.lowercase,
            cutter: self.cutter.fork(),
            error: self.error,
            at: ReaderAt::AfterBatch,
        }))
    }

    #[cfg(feature = "parallel")]
    fn ends_reading(&mut self) -> bool {
        self.reading_ends()
    }
}

/// The batches of `source` (`BatchReader`), given to `deliver` in order: `next_batch` called to
/// the end of the reading.
pub(crate) fn read_source_batches<R, T>(
    source: &mut FastaInputSource<R>,
    lowercase: bool,
    settings: CutSettings,
    deliver: Deliver<'_, T>,
    warn: &mut dyn FnMut(&[u8]) -> Result<()>,
    wait: Wait<'_>,
    error: fn(ReadError) -> anyhow::Error,
) -> Result<()>
where
    R: Read,
    T: BatchRecord + Send + 'static,
    T::Skipped: Send + 'static,
{
    let batch_size = settings.batch_size;
    let mut reader = BatchReader::new(source, lowercase, settings, error);
    while let Some(batch) = reader.next_batch(batch_size, warn, wait)? {
        deliver(batch)?;
    }
    Ok(())
}

/// Why `next_record` read no record.
pub(crate) enum Failure {
    /// The reader's error, with the messages of the read that failed.
    Reader(ReadError, Vec<u8>),
    /// The error of the writer of the messages.
    Write(anyhow::Error),
}

/// The next record of `source` with its messages written to `warn`; `None` at the end the reader
/// signals with `eEOF` (only blank and comment lines were left). An `Err` is the reader's error,
/// or the error of `warn` where the messages could not be written.
pub(crate) fn next_record<R: Read, T: BatchRecord>(
    source: &mut FastaInputSource<R>,
    lowercase: bool,
    warn: &mut dyn FnMut(&[u8]) -> Result<()>,
) -> std::result::Result<Option<T>, Failure> {
    let mut written = None;
    // The messages of this read, for a read that fails (`Failure::Reader`).
    let mut messages = Vec::new();
    let read = T::read(source, lowercase, &mut |message| {
        messages.extend_from_slice(message);
        warn(message).map_err(|error| {
            written = Some(error);
            std::io::Error::other("a reader message was not written")
        })
    });
    match read {
        Ok(record) => Ok(Some(record)),
        Err(_) if written.is_some() => Err(Failure::Write(written.take().expect("checked"))),
        Err(ReadError::Parse {
            code: ParseErrorCode::Eof,
            ..
        }) => Ok(None),
        Err(error) => Err(Failure::Reader(error, messages)),
    }
}

#[cfg(test)]
#[path = "batch_reader_tests.rs"]
mod tests;
