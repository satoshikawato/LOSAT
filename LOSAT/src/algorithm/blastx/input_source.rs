//! BLASTX's reading of FASTA input: the readers of the other programs
//! (`blastinput::fasta_reader`, NCBI's `CBlastFastaInputSource`) read the records, an adapter
//! gives each its BLASTX form (`from_upper` / `from_shared_ref`), and the batch reader of every
//! program (`blastinput::batch_reader`: its cutter `BatchCutter`, its reader `BatchReader`, which
//! gives one batch per call as NCBI's loop reads one per turn) makes the reader batches of the
//! command line (`QueryStream`) and of the library (`local::RecordBatches`), each a `NextBatch`,
//! from BLASTX's records (`BatchRecord`). RPSTBLASTN reads its queries through the same stream.
use anyhow::Result;
use std::io::{Read, Seek};

use super::input::{attach_skipped, FastaRecord, SkippedRecord};
use crate::blastinput::batch_reader::{
    read_source_batches, BatchReader, BatchRecord, CutSettings, Deliver, Wait,
};
use crate::blastinput::fasta_reader::{self, FastaInputSource, ReadError, ReaderConfig};
use crate::blastinput::query_batch::BatchCount;
use crate::blastinput::seq_range::{RecordInterval, SequenceRange};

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

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:140-171
/// BLASTX's record in the batch reader: read with its letters in upper case and its lowercase
/// mask (`from_upper`), and cut to its `-query_loc` interval as it is read; a record whose
/// interval starts more than one letter past its end adds nothing to its batch, and is kept for
/// the batch's first record (`FastaRecord::skipped`) where the batch keeps such records.
impl BatchRecord for FastaRecord {
    type Skipped = SkippedRecord;

    fn read<R: Read>(
        source: &mut FastaInputSource<R>,
        lowercase: bool,
        warn: &mut dyn FnMut(&[u8]) -> std::io::Result<()>,
    ) -> std::result::Result<Self, ReadError> {
        let (record, masks) = source.next_sequence_upper(lowercase, warn)?;
        Ok(from_upper(record, masks))
    }

    fn length(&self) -> usize {
        self.sequence.len()
    }

    fn believed(&self) -> Option<&crate::blastinput::fasta_reader::believed::BelievedIds> {
        FastaRecord::believed(self)
    }

    fn cut_into(
        mut self,
        interval: Option<RecordInterval>,
        settings: &CutSettings,
        batch: &mut Vec<Self>,
        skipped: &mut Vec<SkippedRecord>,
    ) {
        let length = self.sequence.len();
        match interval {
            None => batch.push(self),
            Some(RecordInterval::Letters { from, to }) => {
                // The letter before the interval is the only one outside it that a split query's
                // chunks read (`split::x_chunk_masks`); a record keeps its whole letters for it.
                let keep_whole = settings.keep_whole || self.lower_case_before(from);
                let cut_mark = (!keep_whole && !settings.skip_cut_mark)
                    .then(|| self.uncut_query_mark())
                    .flatten();
                self.keep_around(from, to + 1, settings.around);
                self.note_cut_mark(cut_mark);
                self.cut_in_place(from, to + 1, keep_whole);
                batch.push(self);
            }
            Some(RecordInterval::Empty) => {
                let cut_mark = (!settings.keep_whole && !settings.skip_cut_mark)
                    .then(|| self.uncut_query_mark())
                    .flatten();
                self.note_cut_mark(cut_mark);
                self.cut_in_place(length, length, settings.keep_whole);
                batch.push(self);
            }
            Some(RecordInterval::PastEnd) => {
                if settings.keep_skipped {
                    skipped.push(SkippedRecord::of(
                        &self,
                        batch.len(),
                        !settings.skip_cut_mark,
                    ));
                }
            }
        }
    }

    fn attach_skipped(batch: &mut [Self], skipped: &mut Vec<SkippedRecord>) {
        attach_skipped(batch, skipped);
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
    /// The search's stream of the query file; `keep_defline`: the BLAST archive (outfmt 11) or
    /// the search strategy writes each record's defline line, and a record cut to a range keeps
    /// its whole letters.
    pub(crate) fn stream(
        &self,
        file: impl Into<crate::blastinput::input_files::InputFile>,
        keep_defline: bool,
    ) -> QueryStream<crate::blastinput::input_files::InputFile> {
        let mut config = ReaderConfig::query(self.program.refusal, false, self.data_loaders)
            .with_defline(keep_defline)
            .with_parse_deflines(self.parse_deflines);
        config.strand = self.strand;
        let mut source = FastaInputSource::from_file(file, config);
        source.set_id_scope(self.id_scope.clone());
        QueryStream {
            source,
            keep_whole: keep_defline,
            around: 0,
            // The records that `-query_loc` skips join the scopes of the queries
            // (`input::scope_records`).
            keep_skipped: self.parse_deflines,
            batch_count: self.batch_count.clone(),
            has_id_scope: self.id_scope.is_some(),
        }
    }

    /// A stream of the query file for a read before the search: its ids go to a copy of the
    /// search's (`IdScope::copy`), so that it stops at the record the search refuses (a query
    /// with the id of a subject) and the search reads its records into its ids as before.
    #[cfg(test)]
    pub(crate) fn stream_before_search(
        &self,
        file: impl Into<crate::blastinput::input_files::InputFile>,
    ) -> QueryStream<crate::blastinput::input_files::InputFile> {
        let scope = self
            .id_scope
            .as_deref()
            .map(|scope| std::sync::Arc::new(scope.copy()));
        self.stream_before_search_with_id_scope(file, scope)
    }

    /// `stream_before_search` using an explicit `id_scope` copy so `prescan_queries` can share
    /// the same copy between the reader and `QueryScopes`.
    pub(crate) fn stream_before_search_with_id_scope(
        &self,
        file: impl Into<crate::blastinput::input_files::InputFile>,
        id_scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    ) -> QueryStream<crate::blastinput::input_files::InputFile> {
        let mut stream = self.stream(file, false);
        stream.has_id_scope = id_scope.is_some();
        stream.source.set_id_scope(id_scope);
        stream
    }
}

/// The query records of one input, read one at a time and cut into reader batches
/// (`read_batches`).
pub(crate) struct QueryStream<R: Read> {
    source: FastaInputSource<R>,
    /// Whether a cut record keeps its whole letters (`CutSettings::keep_whole`).
    keep_whole: bool,
    /// The letters on each side of its `-query_loc` interval that each record cut to it keeps
    /// (`FastaRecord::keep_around`, `empty_rows::query_letters_around`); 0 for none.
    pub(crate) around: usize,
    /// Whether the reader keeps the records that the `-query_loc` range skips
    /// (`FastaRecord::skipped`): NCBI's scope of a batch's prefetch holds them, which only the
    /// stop of a prefetch asks (`common::database::PrefetchQueries`), so the caller sets it where
    /// a prefetch of the run can stop (`BlastxDatabase::prefetch_can_stop`; review 5 of line DBID
    /// loadord, L2).
    pub(crate) keep_skipped: bool,
    /// Under `-parse_deflines`, NCBI's count of the records into the reader batches
    /// (`BatchCount`); `None` counts each record by its own letters.
    batch_count: Option<BatchCount>,
    /// Whether an `IdScope` is attached to `source` (already marks uncut records).
    has_id_scope: bool,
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
    /// gives no batch. The run waits (`wait`, `BatchReader`) before the first read and
    /// before the read of each next batch.
    pub(crate) fn read_batches(
        &mut self,
        lowercase: bool,
        batch_size: usize,
        range: Option<&SequenceRange>,
        deliver: Deliver<'_, FastaRecord>,
        warn: &mut dyn FnMut(&[u8]) -> Result<()>,
        wait: Wait<'_>,
    ) -> Result<()> {
        let settings = self.cut_settings(batch_size, range.copied());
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

    /// The batch reader of this stream (`read_batches` one batch per call), which owns it: the
    /// command line's reader of its query batches (`native::QueryReader::Input`).
    pub(crate) fn into_batches(
        mut self,
        lowercase: bool,
        batch_size: usize,
        range: Option<SequenceRange>,
    ) -> BatchReader<Box<FastaInputSource<R>>, FastaRecord> {
        let settings = self.cut_settings(batch_size, range);
        BatchReader::new(
            Box::new(self.source),
            lowercase,
            settings,
            ReadError::into_app_error,
        )
    }

    fn cut_settings(&mut self, batch_size: usize, range: Option<SequenceRange>) -> CutSettings {
        CutSettings {
            range,
            keep_whole: self.keep_whole,
            around: self.around,
            keep_skipped: self.keep_skipped,
            batch_size,
            count: self.batch_count.take(),
            blank_batch: true,
            skip_cut_mark: self.has_id_scope,
        }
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
        use crate::blastinput::batch_reader::{next_record, Failure};
        match next_record(&mut source, lowercase, warn) {
            Ok(Some(record)) => records.push(record),
            Ok(None) => break,
            Err(Failure::Write(written)) => return Err(written),
            Err(Failure::Reader(failure, _)) => return Err(failure.into()),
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
    deliver: Deliver<'_, FastaRecord>,
    warn: &mut dyn FnMut(&[u8]) -> Result<()>,
) -> Result<()> {
    let mut source =
        FastaInputSource::from_bytes(data, ReaderConfig::query("BLASTX", false, false));
    let settings = CutSettings {
        range: None,
        keep_whole: false,
        around: 0,
        keep_skipped: false,
        batch_size,
        count: None,
        blank_batch: false,
        skip_cut_mark: false,
    };
    read_source_batches(
        &mut source,
        lowercase,
        settings,
        deliver,
        warn,
        &mut crate::blastinput::batch_reader::no_wait,
        anyhow::Error::from,
    )
}

#[cfg(test)]
pub(crate) use tests::{parse_fasta, read_fasta};

#[cfg(test)]
#[path = "input_source_tests.rs"]
mod tests;
