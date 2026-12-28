//! BLASTX's reading of FASTA input: the readers of the other programs
//! (`blastinput::fasta_reader`, NCBI's `CBlastFastaInputSource`) read the records, an adapter
//! gives each its BLASTX form (`from_upper` / `from_shared_ref`), and one batch cutter (`BatchCutter`) makes the
//! reader batches of the command line (`QueryStream`) and of the library (`local::reader_batches`).
//! RPSTBLASTN reads its queries through the same stream.
use anyhow::Result;
use std::io::{Read, Seek};

use super::held_record::HeldRecord;
use super::input::{attach_skipped, FastaRecord, SkippedRecord};
use crate::blastinput::fasta_reader::{
    self, FastaInputSource, ParseErrorCode, ReadError, ReaderConfig,
};
use crate::blastinput::query_batch::{BatchCount, CountedBatch, QueryScopes};
use crate::blastinput::seq_range::{record_interval, RecordInterval, SequenceRange};

/// The scopes of the query records of a run under `-parse_deflines` (`QueryScopes`), which the
/// batches that a reader delivers join (`native::add_batch_scope`, `blast_xml::scan_queries`), and
/// whose run's scope the reader's count asks of the records before its batch
/// (`QueryScopes::run_scope`, `CutSettings::scopes`).
pub(crate) type ScopesCell = std::cell::RefCell<Option<QueryScopes>>;

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:1082-1090
/// BLASTX's record from the shared reader's `FastaInputSource::next_sequence_upper`: the residues
/// are already in upper case and the lowercase mask intervals (only when `-lcase_masking` is set)
/// come directly from the reader without a lowercase-and-rescan round trip; the local id, title
/// bytes, and source are moved.
pub(crate) fn from_upper(
    record: fasta_reader::FastaRecord,
    lowercase_masks: Vec<(i32, i32)>,
) -> FastaRecord {
    FastaRecord {
        internal_id: record.local_id,
        title: record.title,
        sequence: record.sequence,
        lowercase_masks,
        source: record.source,
        around: None,
        skipped: None,
    }
}

/// `from_shared` of a record that the caller keeps (the library's records, which the reader of
/// the other programs read or a caller made): its letters are copied, and a record of more than
/// `Int4` letters is refused, as the command line's reader refuses it.
pub(crate) fn from_shared_ref(
    record: &fasta_reader::FastaRecord,
    lowercase: bool,
) -> Result<FastaRecord> {
    if record.sequence.len() > i32::MAX as usize {
        anyhow::bail!("BLASTX sequence exceeds Int4 length");
    }
    Ok(adapt(
        record.local_id.clone(),
        record.title.clone(),
        record.sequence.clone(),
        record.source.clone(),
        lowercase,
    ))
}

fn adapt(
    internal_id: String,
    title: Vec<u8>,
    mut sequence: Vec<u8>,
    source: Option<Box<fasta_reader::RecordSource>>,
    lowercase: bool,
) -> FastaRecord {
    let mut lowercase_masks: Vec<(i32, i32)> = Vec::new();
    // A record without lower case (nearly every one) is a read of its letters and no more.
    if sequence.iter().any(u8::is_ascii_lowercase) {
        let mut next = 0;
        while let Some(start) = sequence[next..]
            .iter()
            .position(u8::is_ascii_lowercase)
            .map(|at| next + at)
        {
            let end = sequence[start..]
                .iter()
                .position(|letter| !letter.is_ascii_lowercase())
                .map_or(sequence.len(), |at| start + at);
            sequence[start..end].make_ascii_uppercase();
            if lowercase {
                // The length is at most `i32::MAX` (the readers refuse more).
                lowercase_masks.push((start as i32, end as i32 - 1));
            }
            next = end;
        }
    }
    FastaRecord {
        internal_id,
        title,
        sequence,
        lowercase_masks,
        source,
        around: None,
        skipped: None,
    }
}

/// How a reader batch is cut: the range that cuts each record (`-query_loc`), whether a cut
/// record keeps its whole letters (the archive, `FastaRecord::cut_in_place`), the letters on each
/// side of its interval that it keeps (`FastaRecord::keep_around`), whether the batch keeps the
/// records that the range skips (`FastaRecord::skipped`), the letters of a batch, and under
/// `-parse_deflines` NCBI's count of the records (`BatchCount`).
pub(crate) struct CutSettings<'r> {
    pub(crate) range: Option<&'r SequenceRange>,
    pub(crate) keep_whole: bool,
    pub(crate) around: usize,
    pub(crate) keep_skipped: bool,
    /// Whether each record that the range skips is kept whole too (`SkippedRecord::held`,
    /// `QueryStream::hold_skipped`).
    pub(crate) hold_skipped: bool,
    pub(crate) batch_size: usize,
    pub(crate) count: Option<BatchCount>,
    /// The scopes that the delivered batches join, whose run's scope `count` asks of the records
    /// before its batch (`BatchCount::count`'s `run`); `None` where no scopes take the batches.
    /// Borrowed for each count, between the deliveries, whose adds borrow it mutably.
    pub(crate) scopes: Option<&'r ScopesCell>,
    /// Whether an input of no record (blank lines alone) gives one empty batch (NCBI's query
    /// factory refuses it, `Empty CBlastQueryVector`; every caller but ABI v1's).
    pub(crate) blank_batch: bool,
}

/// Where a reader batch goes: its records, with what the count read of them under
/// `-parse_deflines` (`CountedBatch`, `BatchCount::take_counted`; `None` without a count), which
/// the batch's scopes take instead of reading the records again, and drop before its search.
pub(crate) type Deliver<'d> = &'d mut dyn FnMut(&[FastaRecord], Option<CountedBatch>) -> Result<()>;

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
/// The reader batches of BLASTX's records (`add` each record in the order it was read, `finish`
/// at the end), given to `deliver` in order: the batch once it holds `batch_size` letters or more,
/// the rest at the end. With a range (`-query_loc`) the batch counts the length of the whole
/// record and cuts the record to its interval; a record whose interval starts more than one
/// letter past its end adds nothing and is not kept (it keeps its number: the reader counted it),
/// so the last batch can hold none (NCBI's query factory refuses it, `Empty CBlastQueryVector`).
/// Under `-parse_deflines` a record counts as NCBI's reader counts it (`BatchCount`: a repeated
/// id by its first record's letters). Each delivered batch is dropped: one batch is held at a time,
/// as NCBI's loop holds one.
pub(crate) struct BatchCutter<'r> {
    settings: CutSettings<'r>,
    batch: Vec<FastaRecord>,
    /// The batch's records that the range skipped, for its first record (`FastaRecord::skipped`):
    /// NCBI's reader added them to its scope.
    skipped: Vec<SkippedRecord>,
    /// The letters the batch has read (`size_read`).
    letters: usize,
    /// The records the batch has read, kept or not.
    read: usize,
    /// Whether a batch has been delivered.
    delivered: bool,
}

impl<'r> BatchCutter<'r> {
    pub(crate) fn new(mut settings: CutSettings<'r>) -> Self {
        if let Some(count) = settings.count.as_mut() {
            count.sized(settings.batch_size);
        }
        Self {
            settings,
            batch: Vec::new(),
            skipped: Vec::new(),
            letters: 0,
            read: 0,
            delivered: false,
        }
    }

    /// The next record read: cut to its interval and added to the batch, which is delivered when
    /// it holds `batch_size` letters. Whether the batch was delivered.
    pub(crate) fn add(&mut self, mut record: FastaRecord, deliver: Deliver<'_>) -> Result<bool> {
        let settings = &mut self.settings;
        let length = record.sequence.len();
        self.read += 1;
        let interval = settings.range.map(|range| record_interval(range, length));
        let skipped = matches!(interval, Some(RecordInterval::PastEnd));
        // A skipped record counts 0 and joins the scope (`BatchCount::count`).
        let scopes = settings.scopes.map(std::cell::RefCell::borrow);
        self.letters += match settings.count.as_mut() {
            Some(count) => count.count(
                record.believed(),
                length,
                skipped,
                scopes
                    .as_deref()
                    .and_then(Option::as_ref)
                    .and_then(QueryScopes::run_scope),
            ),
            None if skipped => 0,
            None => length,
        };
        drop(scopes);
        match interval {
            None => self.batch.push(record),
            Some(RecordInterval::Letters { from, to }) => {
                // The letter before the interval is the only one outside it that a split query's
                // chunks read (`split::x_chunk_masks`); a record keeps its whole letters for it.
                let keep_whole = settings.keep_whole || record.lower_case_before(from);
                record.keep_around(from, to + 1, settings.around);
                record.cut_in_place(from, to + 1, keep_whole);
                self.batch.push(record);
            }
            Some(RecordInterval::Empty) => {
                record.cut_in_place(length, length, settings.keep_whole);
                self.batch.push(record);
            }
            Some(RecordInterval::PastEnd) => {
                if settings.keep_skipped {
                    self.skipped.push(SkippedRecord::of(
                        &record,
                        self.batch.len(),
                        settings.hold_skipped,
                    ));
                }
            }
        }
        if self.letters >= self.settings.batch_size {
            self.deliver_batch(deliver)?;
            self.letters = 0;
            self.read = 0;
            if let Some(count) = self.settings.count.as_mut() {
                count.end_batch();
            }
            return Ok(true);
        }
        Ok(false)
    }

    /// The end of the records: the batch being read is delivered, even when it holds none because
    /// the range skipped its records (NCBI's query factory then refuses it). Input of no record
    /// (blank lines alone) gives one empty batch; the caller does not call this for an input that
    /// has nothing at all.
    pub(crate) fn finish(&mut self, deliver: Deliver<'_>) -> Result<()> {
        if self.read > 0 || (self.settings.blank_batch && !self.delivered) {
            self.deliver_batch(deliver)?;
        }
        Ok(())
    }

    fn deliver_batch(&mut self, deliver: Deliver<'_>) -> Result<()> {
        attach_skipped(&mut self.batch, &mut self.skipped);
        self.delivered = true;
        // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-261
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:931-938
        // NCBI's batch is local to one turn of the loop: the batch read for the next turn
        // replaces it. What the count read of its records goes with it.
        let counted = self.settings.count.as_mut().map(BatchCount::take_counted);
        let result = deliver(&self.batch, counted);
        self.batch.clear();
        result
    }
}

/// How the search reads its query file: `-parse_deflines`, the search's ids and `-strand`
/// (`fasta_reader::ReaderConfig`). The read of the file before the search
/// (`blast_xml::prescan_queries`) reads it the same way, so that it sees the search's records and
/// titles and stops at the reader error that stops the search (under `-parse_deflines`, a first
/// line that is not a defline).
pub(crate) struct QueryStreamSettings {
    pub(crate) parse_deflines: bool,
    pub(crate) id_scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    pub(crate) strand: crate::report::archive::bioseq::SeqLocStrand,
    /// NCBI's data loaders (`ReaderConfig::data_loaders`).
    pub(crate) data_loaders: bool,
    /// The program of the reader's messages (`args::ProgramName`; BLASTX unless the run is
    /// RPSTBLASTN's).
    pub(crate) program: super::args::ProgramName,
    /// NCBI's count of the records into the batches (`QueryStream::batch_count`), from the first
    /// record on.
    pub(crate) batch_count: Option<BatchCount>,
}

impl QueryStreamSettings {
    /// The search's stream of the query file; `files`: the BLAST archive (outfmt 11) or
    /// the search strategy (`RecordFiles::keeps_deflines`) writes each record's defline line, and
    /// a record cut to a range keeps its whole letters.
    pub(crate) fn stream(
        &self,
        file: impl Into<crate::blastinput::input_files::InputFile>,
        files: crate::api::input::RecordFiles,
    ) -> QueryStream<crate::blastinput::input_files::InputFile> {
        let mut config = ReaderConfig::query(self.program.refusal, false, self.data_loaders)
            .with_record_files(files)
            .with_parse_deflines(self.parse_deflines);
        config.strand = self.strand;
        let mut source = FastaInputSource::from_file(file, config);
        source.set_id_scope(self.id_scope.clone());
        QueryStream {
            source,
            keep_whole: files.keeps_deflines(),
            around: 0,
            // The records that `-query_loc` skips join the scopes of the queries
            // (`input::scope_records`).
            keep_skipped: self.parse_deflines,
            hold_skipped: false,
            batch_count: self.batch_count.clone(),
        }
    }

    /// A stream of the query file for a read before the search: its ids go to a copy of the
    /// search's (`IdScope::copy`), so that the search reads its records into its ids as before.
    /// `files` as for `stream`.
    pub(crate) fn stream_before_search(
        &self,
        file: impl Into<crate::blastinput::input_files::InputFile>,
        files: crate::api::input::RecordFiles,
    ) -> QueryStream<crate::blastinput::input_files::InputFile> {
        self.stream_in_copy(file, files).0
    }

    /// `stream_before_search`, with the copy of the search's ids that its records go to: the
    /// read before the search finds the `-subject` records in it as the search does
    /// (`native::SubjectRecords::resolve`), so that it stops at the batch whose find the search
    /// refuses (line RG-XT item X7-6).
    pub(crate) fn stream_in_copy(
        &self,
        file: impl Into<crate::blastinput::input_files::InputFile>,
        files: crate::api::input::RecordFiles,
    ) -> (
        QueryStream<crate::blastinput::input_files::InputFile>,
        Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    ) {
        let mut stream = self.stream(file, files);
        let copy = self
            .id_scope
            .as_deref()
            .map(|scope| std::sync::Arc::new(scope.copy()));
        stream.source.set_id_scope(copy.clone());
        (stream, copy)
    }
}

/// The query records of one input, read one at a time and cut into reader batches
/// (`read_batches`).
pub(crate) struct QueryStream<R: Read> {
    source: FastaInputSource<R>,
    /// Whether a cut record keeps its whole letters (`CutSettings::keep_whole`): the archive's and
    /// the strategy's, and the found queries' where the run cannot read the query input again
    /// (`native::shows_found_letters`).
    pub(crate) keep_whole: bool,
    /// The letters on each side of its `-query_loc` interval that each record cut to it keeps
    /// (`FastaRecord::keep_around`, `empty_rows::query_letters_around`); 0 for none.
    pub(crate) around: usize,
    /// Whether the reader keeps the records that the `-query_loc` range skips
    /// (`FastaRecord::skipped`): NCBI's scope of a batch's prefetch holds them, which only the
    /// stop of a prefetch asks (`common::database::PrefetchQueries`), so the caller sets it where
    /// a prefetch of the run can stop (`BlastxDatabase::prefetch_can_stop`; review 5 of line DBID
    /// loadord, L2).
    pub(crate) keep_skipped: bool,
    /// Whether the reader keeps each record that it keeps for the scopes (`keep_skipped`) whole
    /// too (`SkippedRecord::held`): a later record with its ids reads its title, Seq-ids and
    /// letters where the run cannot read the query input again (`batch_views::query_read_again`).
    pub(crate) hold_skipped: bool,
    /// Under `-parse_deflines`, NCBI's count of the records into the reader batches
    /// (`BatchCount`); `None` counts each record by its own letters.
    batch_count: Option<BatchCount>,
}

impl<R: Read + Seek> QueryStream<R> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:856-873
    /// Whether the input holds white space only (`FastaInputSource::stream_is_empty`), before the
    /// first record is read.
    pub(crate) fn stream_is_empty(&mut self) -> bool {
        self.source.stream_is_empty()
    }
}

impl<R: Read> QueryStream<R> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:856-873 (cited at the read
    // before the search, `blast_xml::prescan_queries`: NCBI reads ahead on the argument's one stream
    // and puts it back at `orig_p`)
    /// The input this stream reads, given back: the bytes it buffered are dropped, so the caller
    /// puts the input's position where its next reading starts (`blast_xml::prescan_queries`, which
    /// reads the query file before the search and hands the same open file to the search).
    pub(crate) fn into_input(self) -> R {
        self.source.into_input()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-171
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-262
    /// Reads the records of the input to its end, cut into the reader batches of `batch_size`
    /// letters (`BatchCutter`), given to `deliver` in order, each record's messages going to
    /// `warn` as the record is read. Each batch is dropped once delivered, so that the read holds
    /// one batch, not the file (as NCBI's loop holds one; the read of the queries before the
    /// search, `blast_xml::prescan_queries`, has no NCBI counterpart). A reader error ends the
    /// read in the batch being read, which is never delivered, after the messages of its records
    /// and of the record the reader failed on; blank lines alone, an input without a record, are
    /// one batch without a query (NCBI's `Empty CBlastQueryVector`); an input without any line
    /// gives no batch. The run waits (`wait`, `read_source_batches`) before the first read and
    /// before the read of each next batch. `scopes`: the scopes that the batches join, which the
    /// count asks (`CutSettings::scopes`).
    pub(crate) fn read_batches(
        &mut self,
        lowercase: bool,
        batch_size: usize,
        range: Option<&SequenceRange>,
        scopes: Option<&ScopesCell>,
        deliver: Deliver<'_>,
        warn: &mut dyn FnMut(&[u8]) -> Result<()>,
        wait: Wait<'_>,
    ) -> Result<()> {
        let settings = CutSettings {
            range,
            keep_whole: self.keep_whole,
            around: self.around,
            keep_skipped: self.keep_skipped,
            hold_skipped: self.hold_skipped,
            batch_size,
            count: self.batch_count.take(),
            scopes,
            blank_batch: true,
        };
        read_source_batches(
            &mut self.source,
            lowercase,
            settings,
            deliver,
            warn,
            wait,
            ReadError::into_app_error,
        )
    }
}

// No NCBI counterpart: NCBI's scope holds every query record of the run.
/// A reading again of the records of a query input that the search reads or has read
/// (`native::batch_views::reread_query_records`), which goes on where it stopped.
pub(crate) struct RecordsAgain<R: Read> {
    stream: QueryStream<R>,
    /// The input records read so far.
    read: usize,
}

impl<R: Read> RecordsAgain<R> {
    /// The reading of `stream`, whose input is at its start.
    pub(crate) fn new(stream: QueryStream<R>) -> Self {
        Self { stream, read: 0 }
    }

    /// Whether the input records `inputs` (ascending) all lie after those read so far.
    pub(crate) fn all_ahead(&self, inputs: &[usize]) -> bool {
        inputs.first().is_none_or(|&first| first >= self.read)
    }

    /// The input records `inputs` (ascending, `all_ahead`), each whole, as a repeat reads it
    /// (`HeldRecord::of`, `around`), with its number; one that the input does not hold (any more), or
    /// that a reader error comes before, is left out.
    pub(crate) fn records(
        &mut self,
        inputs: &[usize],
        lowercase: bool,
        around: bool,
    ) -> Vec<(usize, HeldRecord)> {
        let Self { stream, read } = self;
        let mut records = Vec::with_capacity(inputs.len());
        // The input is read again after the read of the search: nothing waits, and its messages are
        // written already. The reading stops right after the last record asked.
        while records.len() < inputs.len() && !stream.source.end() {
            let next = next_record(&mut stream.source, lowercase, &mut |_| Ok(()));
            let Ok(Some(record)) = next else {
                break;
            };
            if inputs.binary_search(read).is_ok() {
                records.push((*read, HeldRecord::of(&record, around)));
            }
            *read += 1;
        }
        records
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-261
// NCBI reference (598d8ae6): c++/src/util/line_reader.cpp:100-104
/// The records of `source`, read one at a time and cut into reader batches (`BatchCutter`), given
/// to `deliver`; an input without a line gives no batch. A reader error is turned into the run's
/// error by `error` (the command line's: `ReadError::into_app_error`; ABI v1's: the reader's
/// message as it is). The run waits (`wait`) where NCBI's loop reads the input next: before the
/// first read, and after each batch delivered while the input has not ended (the end of its
/// stream was not seen, NCBI's `eofbit`: its next read is the first of the next batch). Once the
/// end was seen, with the last batch's last record, NCBI's loop reads no more: its test of the
/// end answers from the stream's state. Where the wait finds the input unreadable (`cin` bad),
/// the input ends there: the records read so far stay (the next record's defline, read with the
/// batch's last record, has no letters). A batch size of 0 reads no record: after the wait, an
/// input that has not ended gives one batch without a query (NCBI's query factory refuses it,
/// `Empty CBlastQueryVector`).
pub(crate) fn read_source_batches<R: Read>(
    source: &mut FastaInputSource<R>,
    lowercase: bool,
    settings: CutSettings<'_>,
    deliver: Deliver<'_>,
    warn: &mut dyn FnMut(&[u8]) -> Result<()>,
    wait: Wait<'_>,
    error: fn(ReadError) -> anyhow::Error,
) -> Result<()> {
    if !wait()? {
        source.end_input();
    }
    if source.end() {
        return Ok(());
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:140-171
    if settings.batch_size == 0 {
        return deliver(&[], None);
    }
    let mut cutter = BatchCutter::new(settings);
    while !source.end() {
        match next_record(source, lowercase, warn) {
            Ok(Some(record)) => {
                if cutter.add(record, deliver)? && !source.input_ended() && !wait()? {
                    source.end_input();
                }
            }
            Ok(None) => break,
            Err(Failure::Write(written)) => return Err(written),
            Err(Failure::Reader(failure)) => return Err(error(failure)),
        }
    }
    cutter.finish(deliver)
}

/// Why `next_record` read no record.
enum Failure {
    /// The reader's error.
    Reader(ReadError),
    /// The error of the writer of the messages.
    Write(anyhow::Error),
}

/// The next record of `source` with its messages written to `warn`; `None` at the end the reader
/// signals with `eEOF` (only blank and comment lines were left). An `Err` is the reader's error,
/// or the error of `warn` where the messages could not be written.
fn next_record<R: Read>(
    source: &mut FastaInputSource<R>,
    lowercase: bool,
    warn: &mut dyn FnMut(&[u8]) -> Result<()>,
) -> std::result::Result<Option<FastaRecord>, Failure> {
    let mut written = None;
    let read = source.next_sequence_upper(lowercase, &mut |message| {
        warn(message).map_err(|error| {
            written = Some(error);
            std::io::Error::other("a reader message was not written")
        })
    });
    match read {
        Ok((record, masks)) => Ok(Some(from_upper(record, masks))),
        Err(_) if written.is_some() => Err(Failure::Write(written.take().expect("checked"))),
        Err(ReadError::Parse {
            code: ParseErrorCode::Eof,
            ..
        }) => Ok(None),
        Err(error) => Err(Failure::Reader(error)),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:302-314
/// The records of LOSAT Web's ABI v1 input `data` (a subject), as the readers of the other programs
/// read bytes in memory (`FastaInputSource::from_bytes`), without the data loaders. A reader error
/// is the reader's message as it is (ABI v1 is frozen).
#[cfg(any(losat_web_abi_v1, test))]
pub(crate) fn read_web_subjects(
    data: &[u8],
    lowercase: bool,
    warn: &mut dyn FnMut(&[u8]) -> Result<()>,
) -> Result<Vec<FastaRecord>> {
    let mut source =
        FastaInputSource::from_bytes(data, ReaderConfig::subject("BLASTX", true, false));
    let mut records = Vec::new();
    while !source.end() {
        match next_record(&mut source, lowercase, warn) {
            Ok(Some(record)) => records.push(record),
            Ok(None) => break,
            Err(Failure::Write(written)) => return Err(written),
            Err(Failure::Reader(failure)) => return Err(failure.into()),
        }
    }
    Ok(records)
}

/// The query batches of LOSAT Web's ABI v1 input `data` (`read_source_batches`): no data loaders, the
/// reader's message as it is for an error, and blank lines alone give no batch (ABI v1 is frozen).
#[cfg(any(losat_web_abi_v1, test))]
pub(crate) fn read_web_queries(
    data: &[u8],
    lowercase: bool,
    batch_size: usize,
    deliver: Deliver<'_>,
    warn: &mut dyn FnMut(&[u8]) -> Result<()>,
) -> Result<()> {
    let mut source =
        FastaInputSource::from_bytes(data, ReaderConfig::query("BLASTX", false, false));
    let settings = CutSettings {
        range: None,
        keep_whole: false,
        around: 0,
        keep_skipped: false,
        hold_skipped: false,
        batch_size,
        count: None,
        scopes: None,
        blank_batch: false,
    };
    read_source_batches(
        &mut source,
        lowercase,
        settings,
        deliver,
        warn,
        &mut no_wait,
        anyhow::Error::from,
    )
}

#[cfg(test)]
pub(crate) use tests::{parse_fasta, read_fasta};

#[cfg(test)]
#[path = "input_source_tests.rs"]
mod tests;
