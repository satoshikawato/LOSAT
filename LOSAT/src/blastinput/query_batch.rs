//! Query batches of a search (NCBI `CBlastInput::GetNextSeqBatch`).

use crate::blastinput::fasta_reader::believed::{Apart, BelievedIds};
use crate::blastinput::fasta_reader::{FastaRecord, ReadError};
use crate::blastinput::shown_ids::{contents_of, QueryNotes, ReadAs, ShownIds, ShownVerdict};
use crate::report::blast_xml::matrix::XmlMatrixFailure;
use crate::report::query_bioseq::OfSeveral;

/// The query batch size from the environment variable `BATCH_SIZE` (`value`; 0 when it is not
/// set: blastn then uses `CBatchSizeMixer`, the other programs their default). `Err` is the
/// `CStringException` of `NStr::StringToInt` (flags 0: an optional sign and decimal digits within
/// the range of an `int`, no spaces) for a value it cannot convert, an empty one too.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:85-91
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:99
pub(crate) fn get_query_batch_size(
    value: Option<&std::ffi::OsStr>,
) -> Result<i32, crate::ncbi_exception::NcbiException> {
    match value {
        None => Ok(0),
        Some(value) => crate::ncbi_str::string_to_int(value.as_encoded_bytes(), 0),
    }
}

/// NCBI's adaptive query batch size of blastn: the first batch aims at 1/200 of the target
/// hits, and each later batch at the target over the (mixed) ratio of successful ungapped
/// extensions per residue of the batches before.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:57-83
#[derive(Clone, Debug)]
pub struct BatchSizeMixer {
    target_hits: i32,
    ratio: f64,
    batch_size: i32,
    max_batch_size: i32,
}

impl BatchSizeMixer {
    const MIX_IN: f64 = 0.3;
    const MIN_BATCH_SIZE: i32 = 100;
    const MIN_TARGET_HITS: i32 = 1_000_000;

    pub fn new(max_batch_size: i32) -> Self {
        Self {
            target_hits: Self::MIN_TARGET_HITS,
            ratio: -1.0,
            batch_size: 5000,
            max_batch_size,
        }
    }

    pub fn set_target_hits(&mut self, target: i32) {
        self.target_hits = target.max(Self::MIN_TARGET_HITS);
        self.batch_size = self.target_hits / 200;
    }

    /// The next batch size; `hits` is the number of successful ungapped extensions of the
    /// batch just searched (`None` before the first batch).
    ///
    /// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:65-81
    /// The `(Int4)` conversion is the x86-64 one of the oracle (`INT_MIN` beyond `Int4`), so a
    /// batch with fewer than about 2.3 extensions per million target hits and residue is
    /// followed by the smallest batch.
    pub fn batch_size(&mut self, hits: Option<i32>) -> i32 {
        if let Some(hits) = hits.filter(|&hits| hits >= 0) {
            let ratio = f64::from(hits.wrapping_add(1)) / f64::from(self.batch_size);
            self.ratio = if self.ratio < 0.0 {
                ratio
            } else {
                Self::MIX_IN * ratio + (1.0 - Self::MIX_IN) * self.ratio
            };
            self.batch_size = crate::core::blast_util::ncbi_int4_from_double(
                f64::from(self.target_hits) / self.ratio,
            );
        }
        if self.batch_size > self.max_batch_size {
            self.batch_size = self.max_batch_size;
            self.ratio = -1.0;
        } else if self.batch_size < Self::MIN_BATCH_SIZE {
            self.batch_size = Self::MIN_BATCH_SIZE;
            self.ratio = -1.0;
        }
        self.batch_size
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:261-273
// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:298-300
/// The query batch sizes of a run's batch loop: a fixed size, or those of BLASTN's application
/// without `BATCH_SIZE` (`mixed`), which its `CBatchSizeMixer` gives: the first from the
/// database's total length, each later one from the successful initial extensions of the batch
/// before (`searched`). Which one a run has is its running application's (`Program::
/// fixed_query_batch_size`), whatever program's options it runs.
#[derive(Clone, Debug)]
pub(crate) enum LoopBatchSizes {
    Fixed(u32),
    Mixed { size: u32, mixer: BatchSizeMixer },
}

impl LoopBatchSizes {
    /// The sizes of BLASTN's application: `fixed_batch_size` is `BATCH_SIZE` (0 when it is not
    /// set; the application takes a size of 0 as no fixed size), `max_batch_size` the mixer's
    /// maximum (the chunk size of the options' program less 1000) and `total_length` the database's
    /// (`GetDbTotalLength`, which sets the target hits only when it is positive).
    pub(crate) fn of_blastn_app(
        fixed_batch_size: i32,
        max_batch_size: i32,
        total_length: i64,
    ) -> Self {
        if fixed_batch_size != 0 {
            return Self::Fixed(fixed_batch_size as u32);
        }
        let mut mixer = BatchSizeMixer::new(max_batch_size);
        if total_length > 0 {
            mixer.set_target_hits((total_length / 3000) as i32);
        }
        // `SetBatchSize` of the input, given `GetBatchSize` of the mixer, converts the `Int4` to
        // `TSeqPos`.
        let size = mixer.batch_size(None) as u32;
        Self::Mixed { size, mixer }
    }

    /// The size of the next batch (`TSeqPos`).
    pub(crate) fn current(&self) -> u32 {
        match self {
            Self::Fixed(size) | Self::Mixed { size, .. } => *size,
        }
    }

    /// Whether the sizes follow the extensions of each batch (read by the tblastx batch pipe,
    /// which only the parallel build has).
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    pub(crate) fn mixes(&self) -> bool {
        matches!(self, Self::Mixed { .. })
    }

    /// The batch just searched made `extensions` successful initial extensions (NCBI's `Int4`
    /// `good_init_extends` of the batch's diagnostics, `GetNumExtensions`).
    pub(crate) fn searched(&mut self, extensions: i32) {
        if let Self::Mixed { size, mixer } = self {
            *size = mixer.batch_size(Some(extensions)) as u32;
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2313
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-259 (each program's batch loop)
/// The query records that NCBI's scope holds while it reports a query batch under
/// `-parse_deflines` (`QueryScopes`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum QueryScopeSpan {
    /// The batch's records: the batch reader adds them to the scope, and the formatter empties
    /// it after the batch's reports.
    #[default]
    Batch,
    /// Every batch's: the formatter keeps them with `-subject` (bl2seq) and in outfmt 5, whose
    /// XML document it writes after the last batch (NCBI BLAST+ 2.17.0 then shows a reported
    /// database sequence with the id of a later batch's query as that query, or fails:
    /// `Q/SURVEY_Q1c.md` of line RG).
    Run,
}

impl QueryScopeSpan {
    /// The span of a search with `-subject` (`subject`) or a database, whose reports `xml`
    /// include outfmt 5 (where one call writes several formats, outfmt 5 among them gives the
    /// larger span; the maker of a held XML2 or JSON report still asks its batch's scope alone,
    /// `QueryScopes::of_query_batch`).
    pub(crate) fn of(subject: bool, xml: bool) -> Self {
        if subject || xml {
            QueryScopeSpan::Run
        } else {
            QueryScopeSpan::Batch
        }
    }
}

/// Whether one of the `-outfmt` values `outfmts` is outfmt 5 (`QueryScopeSpan::of`).
pub(crate) fn outfmts_have_xml<O: AsRef<[u8]>>(outfmts: impl IntoIterator<Item = O>) -> bool {
    use crate::blastinput::app::{parse_formatting_string, ReportFormat};
    outfmts.into_iter().any(|outfmt| {
        parse_formatting_string(outfmt)
            .is_ok_and(|choice| ReportFormat::from_number(choice.number) == Some(ReportFormat::Xml))
    })
}

/// Whether the `-outfmt` values `outfmts` of one call of a database search have both spans
/// (`QueryScopes::with_batch_starts`): outfmt 5, whose scope is the run's, beside another format,
/// whose scope is one batch's (`QueryScopeSpan::of`, `report::query_bioseq::FoundWriters::span_of`).
pub(crate) fn outfmts_have_both_spans<O: AsRef<[u8]>>(
    outfmts: impl IntoIterator<Item = O>,
) -> bool {
    let (mut xml, mut other) = (false, false);
    for outfmt in outfmts {
        if outfmts_have_xml([outfmt]) {
            xml = true;
        } else {
            other = true;
        }
    }
    xml && other
}

/// Whether the `-outfmt` values `outfmts` of one call of a database search have a description
/// table (outfmt 0 to 4, whose scope holds one batch) beside outfmt 5, whose scope is the run's
/// (`QueryScopes::with_batch_keys`: the description lines look a display id up in the reporting
/// batch's scope alone, `common::database::DisplayIdScope`).
pub(crate) fn outfmts_describe_beside_xml<O: AsRef<[u8]>>(
    outfmts: impl IntoIterator<Item = O>,
) -> bool {
    use crate::blastinput::app::{parse_formatting_string, ReportFormat};
    let (mut xml, mut described) = (false, false);
    for outfmt in outfmts {
        match parse_formatting_string(outfmt).map(|choice| ReportFormat::from_number(choice.number))
        {
            Ok(Some(ReportFormat::Xml)) => xml = true,
            Ok(Some(
                ReportFormat::Pairwise
                | ReportFormat::QueryAnchoredIdentities
                | ReportFormat::QueryAnchoredNoIdentities
                | ReportFormat::FlatQueryAnchoredIdentities
                | ReportFormat::FlatQueryAnchoredNoIdentities,
            )) => described = true,
            _ => {}
        }
    }
    xml && described
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:157-163 (cited at
// `seq_range::next_ranged_batch_end`)
/// NCBI's reader's count of the query records into its batches under `-parse_deflines`
/// (`CBlastInput::GetNextSeqBatch`): each record by the length of its id in the scope, where a
/// repeated id (`Meets::Repeat`) finds its first record, so that the repeat counts the first
/// record's letters. The scope is NCBI's (`QueryScopeSpan`): the formatter empties it after each
/// batch (`ResetScopeHistory`) but with `-subject` and outfmt 5. Every cut of the query batches
/// counts so (`next_batch`; BLASTX's readers by `count` and `end_batch`): the batch of the first
/// repeat is NCBI's, with the records that its set-up reads and its reader's error, where its
/// reader meets one (line WQA D10 round 6, 2026-11-20; review 4 of D10, M1). The batches before
/// it hold no repeat, and none follows it.
///
/// NCBI BLAST+ 2.17.0 (`fix-reader-error/r6/probe` of line WQA, 2026-11-20): with `BATCH_SIZE=60`,
/// a `q1` of 60 letters, a `q1` of 55 and a line that the reader refuses, blastp with `-subject`
/// counts the second `q1` by 60, searches it in a batch of its own and then stops with the
/// reader's error; with `-db` it counts it by its own 55 letters and its batch meets the error. A
/// third `q1` after the scope was emptied counts the letters of the second (`chainB50`), not the
/// first's (`chainB5`). A record whose ids meet the scope otherwise (`Meets::Other`) counts its
/// own letters (`>gi|5|lcl|q1` after `>q1`, review 4's probe `oth1`). A record that a `-query_loc`
/// range skips adds nothing but joins the scope, as the reader added it before the range's check:
/// a later `q1` of 60 letters after a skipped `q1` of 10 counts by 10 (`r6/probe/skip2`; `skip2c`
/// with another id counts 60).
#[derive(Debug, Clone)]
pub(crate) struct BatchCount {
    span: QueryScopeSpan,
    program: &'static str,
    scope: QueryScope,
    /// Scratch buffer for `scope_keys` reused across `count` calls to avoid per-record allocation.
    keys: Vec<u64>,
    /// Whether a record counted so far met the ids of an earlier record of its scope
    /// (`met_earlier`; read by TBLASTX's batch pipe only, which the native parallel build has).
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    met: bool,
    /// Where the count notes a record that meets an earlier batch's record
    /// (`later_batch_meets_earlier`): the scope's number of the first record of the batch being
    /// counted. `None`, nothing noted, in every search's own count.
    batch_first: Option<usize>,
    /// Whether a record counted so far met the ids of a record numbered below `batch_first`, or,
    /// past the first batch, met records without one record found (`Meets::Repeat` of several,
    /// `Meets::Other`).
    met_before: bool,
}

impl BatchCount {
    /// The count of a search whose scopes are `scopes` (`None` without `-parse_deflines`, whose
    /// records count their own letters).
    pub(crate) fn of(scopes: Option<&QueryScopes>) -> Option<Self> {
        scopes.map(|scopes| Self::new(scopes.span, scopes.program))
    }

    /// The count of a search as `QueryScopes::of_search` makes its scopes: `None` without
    /// `-parse_deflines` (`believed`).
    pub(crate) fn of_search(
        believed: bool,
        subject: bool,
        xml: bool,
        program: &'static str,
    ) -> Option<Self> {
        believed.then(|| Self::new(QueryScopeSpan::of(subject, xml), program))
    }

    /// The count of a search whose scopes span `span` (`QueryScopes::of_search`).
    pub(crate) fn new(span: QueryScopeSpan, program: &'static str) -> Self {
        Self {
            span,
            program,
            scope: QueryScope::default(),
            keys: Vec::new(),
            #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
            met: false,
            batch_first: None,
            met_before: false,
        }
    }

    /// The letters by which NCBI's reader counts a record with the ids `believed` (`None`: an id
    /// of the reader's own) and `length` letters into its batch, 0 where a `-query_loc` range
    /// skips it (`skipped`); the record joins the scope either way.
    pub(crate) fn count(
        &mut self,
        believed: Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
        length: usize,
        skipped: bool,
    ) -> usize {
        let own = if skipped { 0 } else { length };
        let Some(believed) = believed else {
            return own;
        };
        let meets = self
            .scope
            .meets_with_keys(&believed.ids, self.program, &mut self.keys);
        #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
        {
            self.met |= meets != Meets::New;
        }
        // A meeting that finds no one earlier record (of several, or by another kind of key)
        // counts in any batch after the first: which record NCBI's scope takes is not told here.
        // In the first batch no record is an earlier batch's.
        if let Some(first) = self.batch_first {
            self.met_before |= match meets {
                Meets::New => false,
                Meets::Repeat {
                    first: Some((record, _)),
                } => record < first,
                Meets::Repeat { first: None } | Meets::Other => first > 0,
            };
        }
        let counted = match meets {
            Meets::Repeat {
                first: Some((_, first)),
            } if !skipped => first,
            _ => own,
        };
        let record = (self.scope.records, length);
        self.scope.records += 1;
        if believed.ids.len() == 1 {
            self.scope
                .add_single_with_keys(&believed.ids[0], &self.keys, record);
        } else {
            self.scope.add_after_refusal(&believed.ids, record);
        }
        counted
    }

    /// Whether a record counted so far met the ids of an earlier record of its scope (a repeat or
    /// another meeting, `Meets`): the scopes of the batch loop may find, in that record's batch or
    /// a later one, a query that NCBI's set-up reads in its earlier record (`RepeatQuery`),
    /// which a program that plans its batches before its loop (TBLASTX's batch pipe) leaves to
    /// the loop.
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    pub(crate) fn met_earlier(&self) -> bool {
        self.met
    }

    /// The end of a batch: the formatter empties the scope after the batch's reports, but with
    /// `-subject` and outfmt 5 (`QueryScopeSpan::Batch`); a scope of the run settles the batch's
    /// ids (`QueryIndex::settle`).
    pub(crate) fn end_batch(&mut self) {
        match self.span {
            QueryScopeSpan::Batch => self.scope = QueryScope::default(),
            QueryScopeSpan::Run => self.scope.index.settle(),
        }
        if let Some(first) = self.batch_first.as_mut() {
            *first = self.scope.records;
        }
    }

    /// The query batch of the input that starts at input record `start`
    /// (`seq_range::next_ranged_batch`), each record counted by `count` (with `believed`, the ids
    /// of an input record), or by its own letters without one; whether it reached its size.
    pub(crate) fn next_batch(
        count: Option<&mut Self>,
        believed: &dyn Fn(
            usize,
        ) -> Option<
            std::sync::Arc<crate::blastinput::fasta_reader::believed::BelievedIds>,
        >,
        input_lengths: &[usize],
        skipped: &[bool],
        start: usize,
        batch_size: u32,
    ) -> (usize, bool) {
        let Some(count) = count else {
            return crate::blastinput::seq_range::next_ranged_batch(
                input_lengths,
                skipped,
                start,
                batch_size,
            );
        };
        let batch = crate::blastinput::seq_range::next_counted_batch(
            input_lengths.len(),
            start,
            batch_size,
            &mut |record| {
                count.count(
                    believed(record).as_deref(),
                    input_lengths[record],
                    skipped[record],
                )
            },
        );
        count.end_batch();
        batch
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313 (cited at
    // `QueryScopeSpan`: the formatter empties its scope after each batch, but in outfmt 5)
    /// Whether NCBI's reader of the query records `records` of a database search of `program`
    /// under `-parse_deflines` (`believed`, `believed_queries`: else no record meets another;
    /// `query_range`: `-query_loc`, whose records past their end it skips), cut into the batches
    /// of the sizes `sizes` (the program's, read only here), reads a record whose ids meet those
    /// of a record of an earlier batch (`Meets::Repeat` of that one record; `Meets::Repeat` of
    /// several and `Meets::Other`, which find no one record, in any batch after the first): from
    /// that record on,
    /// outfmt 5, whose scope NCBI's formatter keeps for the run, reads the queries otherwise than
    /// a format whose scope holds one batch (the repeat in the earlier record's letters, the
    /// batches cut by those letters), so a call of both reads them apart
    /// (`api::local_blast::ReportOutputs::search_spans_apart`). Up to that record both read alike,
    /// so the cut by the run's scope is each format's. BLASTN's application's sizes after its
    /// first batch follow the search (`LoopBatchSizes::Mixed`): past that batch any meeting
    /// counts. A count of the records alone, as each program's reader counts them: no search; a
    /// size that does not convert, or a single record, is no such read. The sizes are read only
    /// where some record meets an earlier one (`meets_any`), which records of distinct ids never
    /// do.
    pub(crate) fn later_batch_meets_earlier(
        program: &'static str,
        believed: bool,
        records: &[FastaRecord],
        query_range: Option<crate::blastinput::seq_range::SequenceRange>,
        sizes: impl FnOnce() -> anyhow::Result<LoopBatchSizes>,
    ) -> bool {
        use crate::blastinput::seq_range::{record_interval, RecordInterval};
        if !believed || records.len() < 2 {
            return false;
        }
        let lengths: Vec<usize> = records.iter().map(|record| record.seq().len()).collect();
        let skipped: Vec<bool> = lengths
            .iter()
            .map(|&length| {
                query_range
                    .is_some_and(|range| record_interval(&range, length) == RecordInterval::PastEnd)
            })
            .collect();
        let read = |count: &mut Self, start: usize, size: u32| {
            Self::next_batch(
                Some(count),
                &|record| records[record].believed_shared(),
                &lengths,
                &skipped,
                start,
                size,
            )
            .0
        };
        if !Self::meets_any(program, records.len(), &mut |count, start| {
            read(count, start, u32::MAX)
        }) {
            return false;
        }
        let Ok(sizes) = sizes() else {
            return false;
        };
        let mut count = Self::new(QueryScopeSpan::Run, program);
        count.batch_first = Some(0);
        let mut start = 0;
        while start < records.len() {
            let size = match &sizes {
                // The rest as one batch in which any meeting counts.
                LoopBatchSizes::Mixed { .. } if start > 0 => {
                    count.batch_first = Some(usize::MAX);
                    u32::MAX
                }
                sizes => sizes.current(),
            };
            let end = read(&mut count, start, size);
            if count.met_before {
                return true;
            }
            // A batch size of 0 reads no record: the run stops there.
            if end <= start {
                return false;
            }
            start = end;
        }
        false
    }

    /// Whether a record of the `records` records of a search of `program` meets the ids of an
    /// earlier one (`later_batch_meets_earlier`), the run read as one batch by `read` (of the count
    /// and the first record; the end of what it read).
    fn meets_any(
        program: &'static str,
        records: usize,
        read: &mut dyn FnMut(&mut Self, usize) -> usize,
    ) -> bool {
        let mut count = Self::new(QueryScopeSpan::Run, program);
        let mut start = 0;
        while start < records && !count.met_before {
            // Any record of the scope is an earlier one.
            count.batch_first = Some(usize::MAX);
            let end = read(&mut count, start);
            if end <= start {
                break;
            }
            start = end;
        }
        count.met_before
    }
}

/// The ids of the query records of one scope (`QueryScopes`) as NCBI's reader meets them, in one
/// key store, `index` (`seqid::relation::QueryIndex`, the one owner of the keys of a scope's ids;
/// review 2 of line XT item X7-2a-1, S1): whether an earlier record has a key that the reader's
/// questions read (`QueryIndex::holds`), the record first with each id
/// (`QueryIndex::first_holder`), whose letters are `letters`, and what the scope finds for a
/// reported sequence, by an id itself or weakly. The forms of the ids are `forms`.
#[derive(Clone, Debug, Default)]
pub(crate) struct QueryScope {
    /// The scope's records (by their number in the scope) with their ids:
    /// `seqid::defline_set::scope_keys` as its own keys, and `id_scope::kind_keys` (with the own
    /// kinds of `id_scope::name_other_kind_keys` and `id_scope::version_keys`, which
    /// `believed::duplicate_id`,
    /// `meets` and `add_other_form` ask) as its weak keys. Filled as
    /// `QueryScopes::add_batch_records` (or `BatchCount::count`) adds the records; where
    /// `QueryScopes::whole_run` answers what the scope finds, the reader's questions still ask this.
    index: crate::seqid::relation::QueryIndex,
    /// The letters of the scope's records by their number (0 for one without ids of its own), by
    /// which NCBI's reader counts a later record with an id of the first record with it
    /// (`Meets::Repeat`). Stored in 32 bits (`u32::MAX` overflows into `long_letters`) to halve
    /// per-record memory across large `-subject` / outfmt 5 runs.
    letters: Vec<u32>,
    /// Rare overflow entries `(record, letters)` for records with `letters >= u32::MAX as usize`;
    /// empty (zero heap allocation) in every normal run.
    long_letters: Vec<(usize, usize)>,
    /// The records of the batches added to the scope before the one being added.
    records: usize,
    /// The forms of the scope's ids (`id_scope::match_form`), by which an earlier id may be one of
    /// a record's in another form (`add_other_form`).
    forms: u8,
    /// The 2-bit name-kind presence mask (`id_scope::name_kind_bit`) of the scope's ids, by which
    /// `ScopeAdder::has_other_name_kind` skips hashing when no record of the opposite accession
    /// presence exists.
    name_kinds: u8,
    /// The handles of the scope's names without an accession, but for the name
    /// (`relation::name_alone_form`): of the first, and whether another has one unlike it
    /// (`add_other_form`).
    names_alone: Option<(u64, bool)>,
}

/// A query scope's key store as `believed::duplicate_id` adds the ids of the record `record` (its
/// number in the scope) to it.
struct ScopeAdder<'s> {
    index: &'s mut crate::seqid::relation::QueryIndex,
    name_kinds: &'s mut u8,
    record: usize,
}

impl crate::blastinput::fasta_reader::believed::SeenIds for ScopeAdder<'_> {
    fn holds(&self, key: u64) -> bool {
        self.index.holds(key)
    }

    fn has_other_name_kind(&self, id: &crate::seqid::ParsedSeqId) -> bool {
        let bit = crate::seqid::id_scope::name_kind_bit(id);
        if bit == 0 || *self.name_kinds & (bit ^ 0b11) == 0 {
            return false;
        }
        crate::seqid::id_scope::name_other_kind_keys(id)
            .is_some_and(|keys| keys.iter().any(|key| self.holds(*key)))
    }

    fn add_id(&mut self, id: &crate::seqid::ParsedSeqId, scope_keys: &[u64]) {
        *self.name_kinds |= crate::seqid::id_scope::name_kind_bit(id);
        self.index.add_keys(self.record, scope_keys, id);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:138-170
// (`CBlastInput::GetNextSeqBatch`, cited at `seq_range::next_ranged_batch_end`)
/// How the ids of a query record meet the ids of the records of its scope before it
/// (`QueryScope::meets`; line WQA D10 rounds 5 and 5r, 2026-11-20).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Meets {
    /// No id of an earlier record: the record is first in the scope with its ids, and NCBI's
    /// set-up reads its own letters.
    New,
    /// Every Seq-id of the record is one of an earlier record: NCBI's scope finds the earlier
    /// record by the id. Its reader counts the record into its batch by the earlier record's
    /// length (`GetLength` of the id in the scope, `BatchCount`), and its set-up reads the record's
    /// interval in the earlier record's letters. `first`: that record (its number in the scope) and
    /// its length, where the ids find one earlier record; `None` where they find two. NCBI BLAST+
    /// 2.17.0 (`r5r/probe` of line WQA D10, 2026-11-20): with `BATCH_SIZE=210`, a `q1` of 300 `X`
    /// (or `N`), then `q1` of 200 letters, `q4` of 200 `X`, `q2` of 400 letters and subjects too
    /// short for `-searchsp 1000`, every program writes `q1`'s Karlin-Altschul warning twice and
    /// the error of the subjects: the
    /// second `q1` fills a batch of its own, which is not searched, and `q4`'s warning goes with
    /// the failed batch of `q4` and `q2`.
    Repeat { first: Option<(usize, usize)> },
    /// Any other meeting: some ids new and some not, a name with and without an accession, an
    /// accession with and without a version (BLASTN). NCBI's scope finds a record by its best
    /// choice of the ids (`FindBestChoice`): its reader counted `>gi|5|lcl|q1` after `>q1` by its
    /// own letters (review 4 of D10, probe `oth1`), as `BatchCount` counts such a record.
    Other,
}

impl QueryScope {
    /// Adds the ids `ids` of a query record (`record`: its number in the scope and its letters) to
    /// `index` (`believed::duplicate_id`), or LOSAT's refusal of a record whose id another record
    /// of the scope has. Whether an earlier id of the scope may be one of `ids` in another form
    /// (`add_other_form`). `program` and `name` as `duplicate_id` reads them.
    fn add(
        &mut self,
        ids: &[crate::seqid::ParsedSeqId],
        record: (usize, usize),
        program: &str,
        name: &str,
    ) -> anyhow::Result<bool> {
        let mut adder = ScopeAdder {
            index: &mut self.index,
            name_kinds: &mut self.name_kinds,
            record: record.0,
        };
        if let Some(refusal) = crate::blastinput::fasta_reader::believed::duplicate_id(
            ids, &mut adder, "query", program, name,
        ) {
            return Err(refusal);
        }
        // `duplicate_id` keeps the version's kind of two BLASTN queries only.
        let mut other_form = false;
        for id in ids {
            other_form |= self.add_other_form(record.0, id);
        }
        self.note_letters(record);
        Ok(other_form)
    }

    /// Adds a single id whose `scope_keys` were just computed by `meets_with_keys`, avoiding a
    /// duplicate `scope_keys` pass for single-id records (`BatchCount::count`, `add_batch_records`).
    fn add_single_with_keys(
        &mut self,
        id: &crate::seqid::ParsedSeqId,
        keys: &[u64],
        record: (usize, usize),
    ) -> bool {
        self.name_kinds |= crate::seqid::id_scope::name_kind_bit(id);
        self.index.add_keys(record.0, keys, id);
        let other_form = self.add_other_form(record.0, id);
        self.note_letters(record);
        other_form
    }

    /// Notes the letters of `record` (its number in the scope and its letters).
    fn note_letters(&mut self, (number, letters): (usize, usize)) {
        if self.letters.len() <= number {
            self.letters.resize(number + 1, 0);
        }
        match u32::try_from(letters) {
            Ok(small) if small != u32::MAX => self.letters[number] = small,
            _ => self.note_long_letters(number, letters),
        }
    }

    #[cold]
    #[inline(never)]
    fn note_long_letters(&mut self, number: usize, letters: usize) {
        self.letters[number] = u32::MAX;
        if let Some((_, stored)) = self.long_letters.iter_mut().find(|(n, _)| *n == number) {
            *stored = letters;
        } else {
            self.long_letters.push((number, letters));
        }
    }

    /// The letters noted for `record` (`note_letters`).
    fn letter_count(&self, record: usize) -> usize {
        let len = self.letters[record];
        if len != u32::MAX {
            len as usize
        } else {
            self.long_letter_count(record)
        }
    }

    #[cold]
    #[inline(never)]
    fn long_letter_count(&self, record: usize) -> usize {
        self.long_letters
            .iter()
            .find_map(|&(n, len)| (n == record).then_some(len))
            .expect("long_letters holds every u32::MAX sentinel")
    }

    /// How the ids `ids` of a record meet those of the scope (`Meets`), by the kinds of
    /// `believed::duplicate_id`, reusing `keys` as the buffer for `scope_keys` (leaving the ids' keys
    /// in it, so that a single-id caller can pass `&keys` to `add_single_with_keys`).
    fn meets_with_keys(
        &self,
        ids: &[crate::seqid::ParsedSeqId],
        program: &str,
        keys: &mut Vec<u64>,
    ) -> Meets {
        let (mut known, mut new, mut other) = (false, false, false);
        // The earlier record of the scope that the ids find, while they find one only.
        let mut first: Option<Option<usize>> = None;
        keys.clear();
        for id in ids {
            let before = keys.len();
            crate::seqid::defline_set::scope_keys(id, keys);
            for &key in &keys[before..] {
                let Some(found) = self.index.first_holder(key) else {
                    new = true;
                    continue;
                };
                known = true;
                first = match first {
                    None => Some(Some(found)),
                    Some(earlier) if earlier == Some(found) => Some(earlier),
                    Some(_) => Some(None),
                };
            }
            other |= self.index.holds_other_name_kind(id);
            other |= program == "BLASTN"
                && crate::seqid::id_scope::version_keys(id)
                    .is_some_and(|(_, version)| self.index.holds(version));
        }
        // Each record added to `index` has its letters noted (`add`, `add_after_refusal`).
        let first = first
            .flatten()
            .map(|record| (record, self.letter_count(record)));
        match (known, new, other) {
            (false, _, false) => Meets::New,
            (true, false, false) => Meets::Repeat { first },
            _ => Meets::Other,
        }
    }

    /// Adds the ids `ids` of a record (its number in the scope and its letters) whatever the scope
    /// holds (a record after LOSAT's refusal in its batch, `QueryScopes::add_batch_records`).
    /// Whether an earlier id of the scope may be one of `ids` in another form (`add_other_form`).
    fn add_after_refusal(
        &mut self,
        ids: &[crate::seqid::ParsedSeqId],
        record: (usize, usize),
    ) -> bool {
        let mut other_form = false;
        for id in ids {
            self.name_kinds |= crate::seqid::id_scope::name_kind_bit(id);
            self.index.add(record.0, id);
            other_form |= self.add_other_form(record.0, id);
        }
        self.note_letters(record);
        other_form
    }

    /// Notes the form of the Seq-id `id` (`forms`, `names_alone`) of the record `record`, which `index`
    /// holds. Whether an earlier id of the scope may be `id` in another form, which `CSeq_id::Match` can
    /// take for it though `scope_keys` tells them apart (`id_scope::match_form`): its accession with the
    /// other kind of `version_keys`, asked only where the scope has ids of that form; for a PDB Seq-id, any
    /// of another form; for a name without an accession, the name of another handle (`emb||N` and
    /// `gb||N`), asked only where the scope has two such. A scope keeps nothing more per id for it.
    fn add_other_form(&mut self, record: usize, id: &crate::seqid::ParsedSeqId) -> bool {
        use crate::seqid::id_scope::{version_key, MATCH_FORMS_ACCESSION, MATCH_FORMS_PDB};
        if let Some(form) = crate::seqid::relation::name_alone_form(id) {
            let (first, unlike) = self.names_alone.get_or_insert((form, false));
            *unlike |= *first != form;
            return *unlike && self.index.holds_name_alone_before(id, record);
        }
        let form = crate::seqid::id_scope::match_form(id);
        if form & MATCH_FORMS_ACCESSION == 0 {
            // A PDB Seq-id, or one without an accession: no `version_keys`.
            let other_form = form != 0 && self.forms & MATCH_FORMS_PDB & !form != 0;
            self.forms |= form;
            return other_form;
        }
        let other_form = self.forms & MATCH_FORMS_ACCESSION & !form != 0
            && version_key(id, false).is_some_and(|other| self.index.holds(other));
        self.forms |= form;
        other_form
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:364-367
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395 (the
// record joins the scope before `x_FastaToSeqLoc` checks its range, 449-452, whose exception
// `CBlastInput::GetNextSeqBatch` drops the record for, blast_input.cpp:146-155)
/// The queries `records` as NCBI's reader added them to its scope, as its scope finds them
/// (`seqid::relation::QueryIndex`; each a record's local id and the ids that `-parse_deflines`
/// read, `None` without the option, numbered in order): the generated local ids
/// (`add_generated_ids`, the reader's `Query_N` of the whole input, which the records hold)
/// where the first record has no believed ids, else the ids of the records. One owner of such an
/// index of query records: the scope at a batch's prefetch (`common::database::PrefetchQueries`;
/// under `-parse_deflines` the title loads and the translated queries ask the run's scopes instead,
/// `QueryScopes::at_prefetch`) and the generated ids of a batch's check (`GeneratedQueries`).
pub(crate) fn index_of_shown<'r>(
    records: impl IntoIterator<Item = (&'r str, Option<&'r BelievedIds>)>,
) -> crate::seqid::relation::QueryIndex {
    let mut index = crate::seqid::relation::QueryIndex::default();
    add_shown(&mut index, 0, records);
    index
}

/// [`index_of_shown`] that keeps the later holders of a key, for the resolution of a test's finds.
#[cfg(test)]
pub(crate) fn index_for_finds<'r>(
    records: impl IntoIterator<Item = (&'r str, Option<&'r BelievedIds>)>,
) -> crate::seqid::relation::QueryIndex {
    let mut index = crate::seqid::relation::QueryIndex::default();
    index.keep_later_holders();
    add_shown(&mut index, 0, records);
    index
}

/// Adds the queries `records` to `index` as [`index_of_shown`] makes them, the first of them
/// numbered `first` (not below the number of the next query of `index`): generated local ids
/// where the first of `records` has no believed ids.
fn add_shown<'r>(
    index: &mut crate::seqid::relation::QueryIndex,
    first: usize,
    records: impl IntoIterator<Item = (&'r str, Option<&'r BelievedIds>)>,
) {
    let mut records = records.into_iter().peekable();
    let generated = records
        .peek()
        .is_none_or(|(_, believed)| believed.is_none());
    index.number_next(first);
    if generated {
        add_generated_ids(index, first, records.map(|(local_id, _)| local_id));
        return;
    }
    for (at, (_, believed)) in records.enumerate() {
        for id in believed.iter().flat_map(|believed| &believed.ids) {
            index.add(first + at, id);
        }
    }
}

/// `index_of_shown` of the query records `records` (`FastaRecord::local_id`,
/// `FastaRecord::believed`).
pub(crate) fn index_of_shown_records(
    records: &[FastaRecord],
) -> crate::seqid::relation::QueryIndex {
    index_of_shown(
        records
            .iter()
            .map(|record| (record.local_id.as_str(), record.believed())),
    )
}

/// The queries that NCBI's scope holds for the batch of the input records `batch` of `records`:
/// with those before it where the formatter keeps the scope (`xml`: outfmt 5). They are the records
/// that NCBI's reader added, those that `-query_loc` drops included, numbered in the run
/// (`FastaRecord::local_id`).
pub(crate) fn scope_of_input(
    xml: bool,
    records: &[FastaRecord],
    batch: std::ops::Range<usize>,
) -> crate::seqid::relation::QueryIndex {
    let first = if xml { 0 } else { batch.start };
    index_of_shown_records(&records[first..batch.end])
}

/// The queries of a scope as the loads of a batch ask them (`common::database::LoadScope`): the
/// batch's own, and in outfmt 5, whose scope the formatter keeps, those of the batches before,
/// which the run holds in one index. The two are asked one after the other, not joined: a copy
/// of the run's index for each batch would cost its batches times its queries.
#[derive(Default)]
pub(crate) struct ScopeQueries<'a> {
    batch: crate::seqid::relation::QueryIndex,
    kept: Option<Box<dyn std::ops::Deref<Target = crate::seqid::relation::QueryIndex> + 'a>>,
    /// Where the reports show the queries' ids ([`believed_queries`]) all of them, which the run's
    /// scopes hold already ([`QueryScopes::at_prefetch`]).
    finds: Option<crate::seqid::relation::FindsAtPrefetch<'a>>,
}

impl<'a> ScopeQueries<'a> {
    /// The queries `batch` of a scope that keeps none before.
    pub(crate) fn of_batch(batch: crate::seqid::relation::QueryIndex) -> Self {
        Self {
            batch,
            ..Self::default()
        }
    }

    /// The queries that the run's scopes `run`, which it has where the reports show the queries'
    /// ids ([`believed_queries`]), hold at the prefetch of the batch of the searched query `query`
    /// ([`QueryScopes::at_prefetch`]); where they hold none of its ids, those of `other`.
    pub(crate) fn of_scopes(
        run: Option<&'a QueryScopes>,
        query: usize,
        other: impl FnOnce() -> Self,
    ) -> Self {
        match run.and_then(|scopes| scopes.at_prefetch(query)) {
            Some(finds) => Self::of_finds(finds),
            None => other(),
        }
    }

    /// The queries `finds` that the run's scopes hold at the batch's prefetch.
    pub(crate) fn of_finds(finds: crate::seqid::relation::FindsAtPrefetch<'a>) -> Self {
        Self {
            finds: Some(finds),
            ..Self::default()
        }
    }

    /// The queries `kept` that the run's scope holds, the batch's among them.
    pub(crate) fn of_run(
        kept: impl std::ops::Deref<Target = crate::seqid::relation::QueryIndex> + 'a,
    ) -> Self {
        Self::default().and(Some(kept))
    }

    /// These queries and those of the batches before, `kept`.
    pub(crate) fn and(
        self,
        kept: Option<impl std::ops::Deref<Target = crate::seqid::relation::QueryIndex> + 'a>,
    ) -> Self {
        Self {
            kept: kept.map(|kept| Box::new(kept) as _),
            ..self
        }
    }

    fn any(&self, finds: impl Fn(&crate::seqid::relation::QueryIndex) -> bool) -> bool {
        finds(&self.batch) || self.kept.as_ref().is_some_and(|kept| finds(kept))
    }

    /// Whether the scope surely finds a query (`QueryIndex::surely_finds`) by the Seq-align id of a
    /// reported sequence with the keys `keys` and by its display id, where it has one: each by a
    /// query of either part (an own key's find is sure whatever the other part finds).
    pub(crate) fn surely_find_each(&self, keys: &crate::seqid::relation::ReportedKeys) -> bool {
        let shown = self.finds;
        (self.any(|queries| queries.surely_finds(keys))
            || shown.is_some_and(|finds| finds.surely_finds(keys)))
            && (keys.display.is_empty()
                || self.any(|queries| queries.surely_finds_display(keys))
                || shown.is_some_and(|finds| finds.surely_finds_display(keys)))
    }

    /// Whether the scope finds a query, surely or not (`QueryIndex::may_find`).
    pub(crate) fn may_find(&self, keys: &crate::seqid::relation::ReportedKeys) -> bool {
        self.any(|queries| queries.may_find(keys))
            || self.finds.is_some_and(|finds| finds.finds(keys))
    }
}

/// The scope of the records that a run has read, in one index that takes the records of each batch
/// once (outfmt 5; [`ScopeQueries`]).
#[derive(Default)]
pub(crate) struct GrownScope {
    /// The index and the number of records that it holds.
    held: std::cell::RefCell<(crate::seqid::relation::QueryIndex, usize)>,
}

impl GrownScope {
    /// The scope of the records `records`: those of the last call and the ones read since (made
    /// again where they are fewer).
    pub(crate) fn of(
        &self,
        records: &[FastaRecord],
    ) -> std::cell::Ref<'_, crate::seqid::relation::QueryIndex> {
        {
            let mut held = self.held.borrow_mut();
            if records.len() < held.1 {
                *held = Default::default();
            }
            let (index, len) = &mut *held;
            if *len < records.len() {
                let more = records[*len..].iter();
                add_shown(
                    index,
                    *len,
                    more.map(|record| (record.local_id.as_str(), record.believed())),
                );
                index.settle();
                *len = records.len();
            }
        }
        std::cell::Ref::map(self.held.borrow(), |held| &held.0)
    }

    /// The queries of the batch of the input records `batch` of `records`: with those before it
    /// where the scope keeps them (`xml`: outfmt 5).
    pub(crate) fn of_batch(
        &self,
        xml: bool,
        records: &[FastaRecord],
        batch: std::ops::Range<usize>,
    ) -> ScopeQueries<'_> {
        if xml {
            ScopeQueries::of_run(self.of(&records[..batch.end]))
        } else {
            ScopeQueries::of_batch(index_of_shown_records(&records[batch]))
        }
    }
}

/// `index_of_shown_records` of runs of records `numbered` (the first record's number, the
/// records; the runs in order, each first number not below the number after the run before),
/// each record numbered by its input record of the run, each run's ids generated or believed as
/// its first record's ([`add_shown`]), in one index: the scope of a batch with the records of the
/// batches before that the loop keeps (`report::query_bioseq::EarlierQueries`).
pub(crate) fn index_of_numbered_records<'r>(
    numbered: impl IntoIterator<Item = (usize, &'r [FastaRecord])>,
) -> crate::seqid::relation::QueryIndex {
    let mut index = crate::seqid::relation::QueryIndex::default();
    for (first, records) in numbered {
        add_shown(
            &mut index,
            first,
            records
                .iter()
                .map(|record| (record.local_id.as_str(), record.believed())),
        );
    }
    index
}

/// [`add_generated_ids`] of `local_ids` to a new index, numbered from 0: the scopes of the
/// batches of `AnchoredBatchScopes` and the scopes that the tests make.
pub(crate) fn index_of_generated_ids<'r>(
    local_ids: impl IntoIterator<Item = &'r str>,
) -> crate::seqid::relation::QueryIndex {
    let mut index = crate::seqid::relation::QueryIndex::default();
    add_generated_ids(&mut index, 0, local_ids);
    index
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.hpp:767 (`PHashNocase`: the
// scope finds a local string id in any case)
/// Adds to `index` the queries of records read without `-parse_deflines`, by their generated
/// local ids `local_ids` (`Query_N`, without `lcl|`; `believed::generated_ids`), numbered in order
/// from `first`: each found by its local string id in any case, as NCBI's scope finds one, with
/// its spelling (`QueryIndex::spells`).
fn add_generated_ids<'r>(
    index: &mut crate::seqid::relation::QueryIndex,
    first: usize,
    local_ids: impl IntoIterator<Item = &'r str>,
) {
    for (at, local_id) in local_ids.into_iter().enumerate() {
        for id in crate::blastinput::fasta_reader::believed::generated_ids(local_id) {
            index.add(first + at, &id);
        }
        index.add_spelling(local_id.as_bytes());
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:535-537 (c++/src/app/blast/tblastn_app.cpp:
// 224-226 likewise)
/// The query of a PSSM (`-in_pssm`), whose Bioseq NCBI adds to its scope with its Seq-ids `ids`,
/// as its scope finds it: its local id too, which the record of the PSSM's query shows without
/// `lcl|` (`pssm_search::PsiSearch::query_record`).
pub(crate) fn index_of_bioseq_ids(
    ids: &[crate::seqid::ParsedSeqId],
) -> crate::seqid::relation::QueryIndex {
    crate::seqid::relation::QueryIndex::of_shown(ids.iter().map(|id| (0, id)))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:629-652 (cited at
// `RepeatQuery`)
/// Line RG-KB item 7d: of a run's input records `believed` (`(input, &BelievedIds)` read before its
/// search, in one scope that spans the run: `QueryScopeSpan::Run`), those whose ids a later record
/// repeats (`Meets::Repeat`'s earlier record), ascending and distinct: the records that a later
/// batch's repeat reads (`RepeatQuery::first_input`), which an input that cannot be read again
/// keeps (`earlier_records::Keep::Listed`). Empty in a run without repeated ids. Uses one hash map
/// over the records' scope keys (`defline_set::scope_keys`): records that LOSAT refuses
/// (`believed::duplicate_id`) or that share only a key with an earlier record may be listed
/// (never missed), and a record never lists itself.
pub(crate) fn repeated_earlier_ids<'a>(
    believed: impl IntoIterator<
        Item = (
            usize,
            &'a crate::blastinput::fasta_reader::believed::BelievedIds,
        ),
    >,
    capacity: usize,
) -> Vec<usize> {
    use crate::seqid::model::{ObjectId, ParsedSeqId};
    use rustc_hash::{FxHashMap, FxHasher};
    use std::collections::hash_map::Entry;
    use std::hash::Hasher;
    // Fast path for non-numeric `Local(ObjectId::Str)` ids (case-insensitive, matching
    // `defline_set::match_keys`'s `tag_part` when `object_id_number` is `None`): avoids SipHash
    // per record. Any other Seq-id (or numeric local id) falls back to `scope_keys`.
    let mut seen_local: FxHashMap<u64, usize> =
        FxHashMap::with_capacity_and_hasher(capacity, Default::default());
    let mut seen_other: FxHashMap<u64, usize> = FxHashMap::default();
    let mut keys = Vec::new();
    let mut earlier = Vec::new();
    for (input, believed) in believed {
        for id in &believed.ids {
            if let ParsedSeqId::Local(ObjectId::Str(name)) = id {
                if !name
                    .first()
                    .is_some_and(|&c| c.is_ascii_digit() || c == b'+' || c == b'-')
                {
                    let mut hasher = FxHasher::default();
                    for &byte in name {
                        hasher.write_u8(byte.to_ascii_uppercase());
                    }
                    let key = hasher.finish();
                    match seen_local.entry(key) {
                        Entry::Occupied(entry) => {
                            let first = *entry.get();
                            if first < input {
                                earlier.push(first);
                            }
                        }
                        Entry::Vacant(entry) => {
                            entry.insert(input);
                        }
                    }
                    continue;
                }
            }
            keys.clear();
            crate::seqid::defline_set::scope_keys(id, &mut keys);
            for &key in &keys {
                match seen_other.entry(key) {
                    Entry::Occupied(entry) => {
                        let first = *entry.get();
                        if first < input {
                            earlier.push(first);
                        }
                    }
                    Entry::Vacant(entry) => {
                        entry.insert(input);
                    }
                }
            }
        }
    }
    earlier.sort_unstable();
    earlier.dedup();
    earlier
}

/// Line RG-KB item 7d: [`repeated_earlier_ids`] over `records`.
pub(crate) fn repeated_earlier(records: &[FastaRecord], _program: &'static str) -> Vec<usize> {
    repeated_earlier_ids(
        records
            .iter()
            .enumerate()
            .filter_map(|(input, record)| record.believed().map(|believed| (input, believed))),
        records.len(),
    )
}

/// The scopes of the query batches of one report, for the refusals of the query-anchored formats
/// (outfmt 0 to 4; `common::database::refuse_display_ids_of_queries`), one owner for
/// BLASTN's, BLASTX's, TBLASTN's and TBLASTX's reports where the run reads no Seq-ids of its
/// queries (no `-parse_deflines`, no PSSM query shown with its ids: the run then has no
/// `QueryScopes`, `common::database::display_id_scope_of`): the scope of each batch (`spans`: the
/// query records, by index, that NCBI's formatter adds to its scope for the batch's reports) holds
/// the generated local ids (`index_of_generated_ids`) of the batch's queries. A batch's scope is
/// made where a refusal first asks for it (`of_query`): a report whose sequences no query can
/// match asks for none.
pub(crate) struct AnchoredBatchScopes<'r> {
    ids: AnchoredIds<'r>,
    spans: Vec<std::ops::Range<usize>>,
    scopes: Vec<std::cell::OnceCell<crate::seqid::relation::QueryIndex>>,
    none: crate::seqid::relation::QueryIndex,
}

/// The local ids of the query records of `AnchoredBatchScopes`: the records, or the local ids
/// (BLASTX's records, which have their own type).
enum AnchoredIds<'r> {
    Records(&'r [FastaRecord]),
    LocalIds(&'r [&'r str]),
}

impl<'r> AnchoredBatchScopes<'r> {
    /// The scopes of the batches `spans` of the query records `records`: a span past the records
    /// is cut to them.
    pub(crate) fn new(records: &'r [FastaRecord], spans: Vec<std::ops::Range<usize>>) -> Self {
        Self::of(AnchoredIds::Records(records), spans)
    }

    /// `new` of the query records whose local ids are `local_ids` (BLASTX's records, which have
    /// their own type).
    pub(crate) fn of_local_ids(
        local_ids: &'r [&'r str],
        spans: Vec<std::ops::Range<usize>>,
    ) -> Self {
        Self::of(AnchoredIds::LocalIds(local_ids), spans)
    }

    fn of(ids: AnchoredIds<'r>, spans: Vec<std::ops::Range<usize>>) -> Self {
        Self {
            ids,
            scopes: spans.iter().map(|_| std::cell::OnceCell::new()).collect(),
            spans,
            none: crate::seqid::relation::QueryIndex::default(),
        }
    }

    /// The scopes of the batches that start at the query records `starts` (the first batch at 0
    /// whether or not `starts` lists it; each batch ends where the next starts, the last at the
    /// end of `records`).
    pub(crate) fn of_starts(records: &'r [FastaRecord], starts: &[usize]) -> Self {
        let mut starts: Vec<usize> = starts.to_vec();
        if starts.first() != Some(&0) {
            starts.insert(0, 0);
        }
        let spans = starts
            .iter()
            .enumerate()
            .map(|(index, &start)| start..starts.get(index + 1).copied().unwrap_or(records.len()))
            .collect();
        Self::new(records, spans)
    }

    /// The scope of the batch that holds the query record `query` (empty past the batches), made
    /// at its first use.
    pub(crate) fn of_query(&self, query: usize) -> &crate::seqid::relation::QueryIndex {
        let Some(batch) = self.spans.iter().position(|span| span.contains(&query)) else {
            return &self.none;
        };
        self.scopes[batch].get_or_init(|| {
            let span = &self.spans[batch];
            match self.ids {
                AnchoredIds::Records(records) => index_of_generated_ids(
                    records[span.start.min(records.len())..span.end.min(records.len())]
                        .iter()
                        .map(|record| record.local_id.as_str()),
                ),
                AnchoredIds::LocalIds(ids) => index_of_generated_ids(
                    ids[span.start.min(ids.len())..span.end.min(ids.len())]
                        .iter()
                        .copied(),
                ),
            }
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395 (the reader
// adds each record to its scope, priority 9, kPriority_Entry)
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313 (the formatter
// empties the scope after each batch, outfmt 5 excepted)
/// The queries that NCBI's scope holds where a batch's reports look a reported database sequence
/// up by its Seq-align id (line RG item X7, `report::query_bioseq::check`): it finds the query
/// before the BLAST database's loader (priority 80), so a sequence with a query's id shows as
/// that query. One owner of both kinds of such ids:
/// - `Shown`: under `-parse_deflines` (or with a PSSM query shown with its ids,
///   `believed_queries`), the run's scopes (`QueryScopes`), which hold the ids that the reports
///   show.
/// - `Generated`: otherwise, the local ids of the batch's records (`Query_N`, which the reader
///   generates, or the local id of a PSSM's query; `add_generated_ids`).
pub(crate) enum BatchQueries<'a> {
    Shown(&'a QueryScopes),
    Generated(GeneratedQueries<'a>),
}

impl<'a> BatchQueries<'a> {
    /// `Shown` of `scopes`, else `Generated` of `make` (`GeneratedQueries::new`).
    pub(crate) fn of(
        scopes: Option<&'a QueryScopes>,
        make: &'a dyn Fn() -> crate::seqid::relation::QueryIndex,
        later: Option<std::ops::Range<usize>>,
        batch: std::ops::Range<usize>,
    ) -> Self {
        match scopes {
            Some(scopes) => BatchQueries::Shown(scopes),
            None => BatchQueries::Generated(GeneratedQueries::new(make, later, batch)),
        }
    }

    /// These queries with the records of the scope's numbers (`GeneratedQueries::with_records`;
    /// `Shown` unchanged: its holders' records come from the caller's `SeenRun::record`).
    pub(crate) fn with_records(
        self,
        records: &'a dyn Fn(usize) -> Option<crate::report::query_bioseq::QueryRecordRef<'a>>,
        protein: bool,
    ) -> Self {
        match self {
            BatchQueries::Generated(generated) => {
                BatchQueries::Generated(generated.with_records(records, protein))
            }
            shown => shown,
        }
    }

    /// The result `checked` of the check of the batch's reported sequences against these queries
    /// (`report::query_bioseq::check`), as its caller gives it. A refusal of a sequence found by a
    /// generated id is held (`Ok(Some)`): the caller gives it after the batch's prefetch, whose
    /// error or refusal comes first, as NCBI's prefetch (`LoadSequencesToScope`) runs before the
    /// formatter that takes the query for the sequence: a lookup that fails on a file there stops
    /// the run with NCBI's error (`db.ldo.*.q1two.6`), and LOSAT's refusal of a stop that NCBI may
    /// not make keeps its place (`db.ldo.bx.query.6`, `db.ldo.tn.query.6`). A `-parse_deflines`
    /// refusal comes at once, in its place before the prefetch (line RG-KB item 12), whose notes
    /// (`FoundShown`) the batch's later checks read; where every format of the call (`refusals`,
    /// each as `query_bioseq::per_format` left it) has failed alone there or before, the call
    /// ends there (`FormatsAllFailed`, `FormatRefusals::end_if_all_failed`), as each format's run
    /// alone ended at its refusal, before the batch's prefetch, whose posts and lookup errors no
    /// such run reaches (line RG item X7-2h PR 1, review RV2H-2 N1). A held refusal's batch is
    /// prefetched first, as in the run alone.
    pub(crate) fn held<R: crate::report::query_bioseq::FormatRefusals + ?Sized>(
        &self,
        checked: anyhow::Result<()>,
        refusals: &R,
    ) -> anyhow::Result<Option<anyhow::Error>> {
        match (self, checked) {
            (BatchQueries::Shown(_), Ok(())) => refusals.end_if_all_failed().map(|()| None),
            (_, Ok(())) => Ok(None),
            (BatchQueries::Generated(_), Err(refusal)) => Ok(Some(refusal)),
            (BatchQueries::Shown(_), Err(refusal)) => Err(refusal),
        }
    }
}

/// The generated local ids that NCBI's scope holds for a batch's reports (`BatchQueries`), made
/// at the first reported sequence with a local Seq-align id (a generated id is local, so the
/// sequences of a database with parsed ids of other kinds ask nothing more): `make` gives the
/// scope of the batch's input records (those that `-query_loc` skips included, each with its
/// `Query_N` of the run, `FastaRecord::local_id`), in outfmt 5, whose scope the formatter keeps,
/// those of the whole run where the caller has them. `later`: in outfmt 5 where the caller does
/// not have the later records, the numbers `N` of their generated ids `Query_N` (to `usize::MAX`
/// where the caller does not know how many follow): such a sequence is a later batch's query,
/// which NCBI's kept scope then searches as that sequence (probe `b1.bp.q2x.f5` of line RG item
/// X7-1, 2026-11-27); LOSAT refuses it as a query of the scope. `batch`: the batch's input records
/// of the run, whose end is the number `N` of the last generated id `Query_N` that NCBI's scope
/// holds at the batch's prefetch (a later batch's query is not in it yet,
/// [`GeneratedQueries::held_at_prefetch`]) and whose start is that of the last batch before it
/// ([`GeneratedQueries::earlier_batch`]); `0..usize::MAX` where the scope is a PSSM's query, whose
/// id has no number of the run.
pub(crate) struct GeneratedQueries<'a> {
    make: &'a dyn Fn() -> crate::seqid::relation::QueryIndex,
    /// Boxed where it is made (at most once per batch, beside the allocations of its maps), so
    /// that `BatchQueries`, which holds this or a reference, stays small.
    scope: std::cell::OnceCell<Box<crate::seqid::relation::QueryIndex>>,
    later: Option<std::ops::Range<usize>>,
    /// The records of `make`'s scope by its numbers, and whether they are proteins, where the
    /// caller writes a found query's Bioseq (`with_records`, line RG item X7-2b).
    records: Option<FoundRecords<'a>>,
    batch: std::ops::Range<usize>,
}

/// `GeneratedQueries::with_records`: the record of each number of the batch's scope.
type FoundRecords<'a> = (
    &'a dyn Fn(usize) -> Option<crate::report::query_bioseq::QueryRecordRef<'a>>,
    bool,
);

impl<'a> GeneratedQueries<'a> {
    pub(crate) fn new(
        make: &'a dyn Fn() -> crate::seqid::relation::QueryIndex,
        later: Option<std::ops::Range<usize>>,
        batch: std::ops::Range<usize>,
    ) -> Self {
        Self {
            make,
            scope: std::cell::OnceCell::new(),
            later,
            records: None,
            batch,
        }
    }

    /// These queries with `records(item)`, the record of each number `item` of `make`'s scope (a
    /// protein where `protein`): the found query's Bioseq is then noted with each sequence that
    /// the scope finds (`report::query_bioseq::note_generated_find`), whose reports write it.
    pub(crate) fn with_records(
        self,
        records: &'a dyn Fn(usize) -> Option<crate::report::query_bioseq::QueryRecordRef<'a>>,
        protein: bool,
    ) -> Self {
        Self {
            records: Some((records, protein)),
            ..self
        }
    }

    /// The record of the query that the scope finds as `found` (`found`) and whether it is a
    /// protein, where the caller gave the records (`with_records`).
    pub(crate) fn found_record(
        &self,
        found: crate::seqid::relation::Found,
    ) -> Option<(crate::report::query_bioseq::QueryRecordRef<'a>, bool)> {
        let (records, protein) = self.records?;
        match found {
            crate::seqid::relation::Found::Query { item, .. } => Some((records(item)?, protein)),
            _ => None,
        }
    }

    /// The scope of the batch's records with the later batches' numbers (`later`), made at its
    /// first use.
    pub(crate) fn scope(&self) -> &crate::seqid::relation::QueryIndex {
        self.scope
            .get_or_init(|| Box::new((self.make)().with_later(self.later.clone())))
    }

    /// The query or queries that the scope finds for the reported database sequence `subject` by
    /// its Seq-align id (`QueryIndex::found`; a generated id is local, and a local id has no weak
    /// keys): the one lookup of the scope for it (`found_record` reads the answer).
    pub(crate) fn found(
        &self,
        subject: &crate::report::db_subject::ParsedSubject,
    ) -> Option<crate::seqid::relation::Found> {
        Self::found_by(|| self.scope(), subject)
    }

    /// The query or queries that the scope `scope` finds for `subject` as `found` does: the
    /// lookup of a scope that the caller keeps (`MakingScope` of the held reports' making).
    pub(crate) fn found_by<'s>(
        scope: impl FnOnce() -> &'s crate::seqid::relation::QueryIndex,
        subject: &crate::report::db_subject::ParsedSubject,
    ) -> Option<crate::seqid::relation::Found> {
        if !subject.alignment_id_is_local() {
            return None;
        }
        scope().found(subject.reported_keys())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395, 458-460
    // (the reader adds a batch's records to the scope as it reads them, before the batch's
    // search and prefetch)
    /// Whether NCBI's scope at the batch's prefetch holds the query that the scope finds for
    /// `subject` (`found`): a query of the batch or, in outfmt 5, of a batch before it, not a later
    /// batch's, which NCBI's reader has not read yet, so that its prefetch looks the sequence up
    /// and loads it (probe `x72a2/p1` of line RG item X7-2a-2, 2026-12-01: NCBI stops at its
    /// lookup, `db.ldo.bn.later.5`; review 2 of X7-2a-1, N1). Only such a find is noted for the
    /// prefetch (`report::query_bioseq::note_generated_find`).
    pub(crate) fn held_at_prefetch(
        &self,
        subject: &crate::report::db_subject::ParsedSubject,
    ) -> bool {
        subject
            .reported_keys()
            .generated
            .is_none_or(|number| number <= self.batch.end)
    }

    /// Whether the query that the scope finds for `subject` (`found`) is of a batch before this
    /// one (its generated id's number `N` is at most the batch's first, `batch`): in outfmt 5,
    /// whose scope NCBI keeps for the run; a format whose scope holds one batch does not find it
    /// (`report::query_bioseq::check`, line RG item X7-2h, lead answer L17).
    pub(crate) fn earlier_batch(&self, subject: &crate::report::db_subject::ParsedSubject) -> bool {
        subject
            .reported_keys()
            .generated
            .is_some_and(|number| number <= self.batch.start)
    }

    /// Whether the query that the scope finds for `subject` (`found`) has the Seq-align id's local
    /// string byte for byte (`QueryIndex::spells`; a later batch's query of outfmt 5 is
    /// `Query_N`): the reports that show the found query's id show the sequence's own there.
    pub(crate) fn spells(&self, subject: &crate::report::db_subject::ParsedSubject) -> bool {
        self.scope().spells(subject.reported_keys())
    }
}

/// Whether the reports of a search show the ids of its query records `records`: under
/// `-parse_deflines` (`parse_deflines`), and with `-in_pssm` (`pssm_query`) when the PSSM's query is
/// shown with its ids (`pssm_search::PsiSearch::query_record`: an id that is not one local id).
/// The scopes of such queries (`QueryScopes::of_search`) refuse what NCBI's scope mixes up.
pub(crate) fn believed_queries(
    parse_deflines: bool,
    pssm_query: bool,
    records: &[FastaRecord],
) -> bool {
    parse_deflines || (pssm_query && records.iter().any(|record| record.believed().is_some()))
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (cited at
// `IdScope::add_record`: the scope finds a subject's id among the queries)
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:466-492 (cited at
// `relation::mapper_synonyms`: BLASTX's and TBLASTN's remap takes the pair for one sequence)
/// The `-subject` records of a search under `-parse_deflines` that NCBI's scope finds as a query
/// with other contents (line RG-XT item X7-6, Owner Q-X76-15 = A, `DECISIONS.md` OQ-1130-XT): the
/// reports write them as the found query, as against a database (`report::query_bioseq::check`
/// with `Named::Record`, `FoundShown`), where LOSAT's writers write NCBI's bytes, and refuse them
/// otherwise (`id_scope::subject_find_refusal`, the words of the read's refusal). Resolved once
/// for a batch after its queries are read and before its search, only where a read added a record
/// that the scope finds as another (`IdScope::differs`): empty, with no allocation, in an ordinary
/// run, whose reports then ask nothing.
#[derive(Clone, Debug, Default)]
pub(crate) struct SubjectFinds {
    /// The subject indices of the records found, ascending.
    finds: Vec<u32>,
    /// By `finds`: the Seq-id that LOSAT's refusals of the record name (`named`), and whether the
    /// reports write a find of several queries (`check_name`).
    named: Vec<(crate::seqid::ParsedSeqId, OfSeveral)>,
    /// The scope's numbers of the queries found for the records of `finds`: the one query of a
    /// record, of any batch read, of several that hold its Seq-align id the one that NCBI's scope
    /// takes where `resolve` tells it, or, for SAM's letters, each of several that hold its display id,
    /// of the batch added last (`RunReads::from`): the queries whose letters a report reads in a
    /// record's place (`queries`).
    queries: Vec<usize>,
    /// The records of `finds` that a query repeats, where another query matches the id weakly
    /// (their subject indices, ascending; `report::query_bioseq::Named::Twin`).
    twins: Vec<u32>,
    /// Whether a record of `finds` is found by its Seq-align id, or is one of `twins`, which the
    /// reports of every format check (`asked_by`).
    asks_always: bool,
    /// The finds whose query's Bioseq the run's `-subject` archive writes in the record's place
    /// (`archived`): the record's subject index (ascending) and the query's number, the finds of
    /// one query by the Seq-align id that NCBI surely takes. Empty (no allocation) in an ordinary
    /// run and where the archive writes no find.
    archived: Vec<(u32, usize)>,
    /// The records that `resolve` refuses at a later batch than that of the query that NCBI finds
    /// them as (`deferred_refusal`): the record's subject index (ascending), that query's number
    /// and the id that the refusal names. TBLASTN's only.
    deferred: Vec<(u32, usize, crate::seqid::ParsedSeqId)>,
}

impl SubjectFinds {
    /// The finds of the `-subject` records `subjects` (their subject indices, ascending, and their
    /// records, `ParsedSubject::of_record`) read in the scope `scope`, against the queries of the
    /// batch's scope `queries` (`QueryScopes::of_query`; `record(item)`: the query record of each
    /// number of that scope), for the run's reports `writers` of `program`. A record that the
    /// scope's lookups of its Seq-align id or display id find a query for
    /// (`QueryFinds::record_found`) and that is not that query's record (`IdScope::collision`) is
    /// refused, in this order (a record that a query repeats is that query's: passed over, but
    /// where another query matches the id weakly it is found, for the reports' check to tell which
    /// of the two the first lookup took, `twins`):
    /// 1. BLASTX and TBLASTN, where the remap's mapper takes the record and the found query for one
    ///    sequence (`relation::mapper_synonyms` of their Seq-align ids, as
    ///    `serial::seqalign::subject_remap_stop`): NCBI stops with `eBadAlignment` in every format;
    /// 2. a find by the Seq-align id where the run writes the `-subject` archive
    ///    (`FoundWriter::SubjectArchive`), in which NCBI writes the found query's Bioseq: unless
    ///    the program's archive writes it (`FoundWriters::finds_of`) and the find is of one
    ///    numbered query that NCBI's exact rule surely
    ///    takes (`query_bioseq::holder_taken`), which `archived` keeps;
    /// 3. where a pairwise or query-anchored report of the run does not write such a find: a find
    ///    by the Seq-align id that it refuses (`FoundWriters::finds_of`), a find by the display id
    ///    whose title it does not write (`FoundWriters::describes_found`), and either in a program
    ///    whose pairwise report writes no `-subject` record's find
    ///    (`FoundWriters::pairwise_reads_subject_finds`).
    ///
    /// Before them, a record found by its Seq-align id as one query that is not in the run's first
    /// batch (its number at or past `read.start`, `QueryScopes::read_items`) is refused, in every
    /// program and format: NCBI's scope keeps a sequence's first lookup for the run (bl2seq never
    /// resets its history), so such a query shows the record as itself where a batch before looked
    /// its id up, or NCBI reads the query's letters in the record's and fails (review R-b of #1991,
    /// FINDING 1), and LOSAT's reports of a found record do not follow which batch looked the id
    /// up (line RG-XT item X7-6, fix round F1; of several queries of such batches, the reports' check
    /// refuses the record where a report looks it up, `report::query_bioseq::OfSeveral`; else each of
    /// them is searched itself, row `db.qlo.bn.sub.ownrep.f8`). So is one whose query of the id itself is of a
    /// later batch than another query, which the id matches weakly (an accession with a version for the
    /// record's without one; `QueryFinds::record_hidden`): NCBI's lookup in the batches between finds
    /// that other query and keeps it, and searches and shows the later one as it. The refusal names the
    /// other query (`RefusedFind::query`). A run that resolves each batch once it is read (BLASTN,
    /// TBLASTX, BLASTX) has reported the batches before by then, with the find, and stops at the later
    /// query's; one that reads its queries before it searches (`QueryBatches::resolve_run_finds`) stops
    /// at the other query's batch, since its reports ask the run's scope, which holds the later query
    /// already. TBLASTN stops at the later query's batch, as NCBI's remap may end the run before it
    /// (`eBadAlignment`, after a batch's search): the batches from the other query's on refuse the
    /// record where they report it (`deferred_refusal`). Where the later query repeats the record, the
    /// first lookup tells which of the two NCBI shows (`twins`): not refused here.
    ///
    /// Of several queries that find a record by its Seq-align id (`Found::Several`: that hold it, or
    /// that it matches weakly), the one that NCBI's scope takes by their ids is the found query
    /// (`QueryHolders::first_added`, the rule of a database search's queries: the first added that
    /// holds the id's own handle, else the first added of the better weak handle, one that the
    /// `-query_loc` range skips too), where it is in the run's first batch (`OfSeveral::FirstAdded`;
    /// line RG-XT item X7-2g-R3, NCBI BLAST+ 2.17.0 rows `db.x72g.*.sub.*`). Else (the ids tell none,
    /// a query of a later batch, whose record an earlier batch may have looked up, a run of several
    /// batches without the prefetch of each batch's sequences, `PRE_FETCH_SEQS_LIMIT`, or a query that
    /// rule 1's mapper takes for the record, where NCBI's remap and LOSAT's, `subject_remap_stop`, stop
    /// the batch that aligns them) no query is numbered: rule 2 refuses the record, and in the other
    /// formats the reports' check, where they show it (`OfSeveral::Refused`). A report that shows the
    /// first of several is a find of `ShownIds` ([`RefusedFormats::Every`]). One query found by the accession
    /// and version that it shares with the record is not the one that NCBI's scope takes where the
    /// record's id matches another better (`gb|X.1|` beside `gb|X|` for `emb|X|NAMEA`; on dev too, line
    /// RG-XT item subj-weak-better-version): such a run shows it another way (`ShownIds::note_otherwise`).
    ///
    /// A find by the display id is looked up by the
    /// description lines and by SAM alone (`report::query_bioseq::FoundWriter::display_lookup`),
    /// whose check follows the first lookup
    /// (`report::query_bioseq::FoundShown::describe_record`), so it passes here whatever the batch
    /// of its query. SAM writes a record that it names by a third id of its own that finds a query
    /// as itself (`ParsedSubject::sam_lookup`; `ShownIds::note_otherwise`), under a range where no
    /// row shows it (`report::query_bioseq::FoundShown::sam_shows_other`). What a report before a
    /// query's batch looked up may take that query's place in the search
    /// (`report::query_bioseq::check_replaced_queries`).
    /// A call that holds none of the run's first batch (`read.start` 0, `QueryScopes::after_calls`)
    /// does not know what the calls before it read and looked up: there a record that the scope
    /// finds as another (`IdScope::collision`) is refused in every case, also where no query of
    /// the call finds it, naming the record's id; and one that a query repeats, where another query
    /// of the run may hold it weakly by another id (`IdScope::finds_weakly`).
    ///
    /// A record that LOSAT refused with #2498 in every run (`refused_with_2498`), found or repeated by a
    /// query, stays refused in a run whose reports show an id another way than NCBI's (`ShownIds`).
    ///
    /// Where every query found is a copy of a subject (`IdScope::refuses_finds`), none is refused: a
    /// record that would be is no find, and shows as itself, and so is one whose first found query
    /// is not of the run's first batch, and one that a query repeats (`twins`). In the archive alone (outfmt 11) such a query's find is none
    /// beside two subjects of one weak family either, whether a later query hides it or not: NCBI's
    /// scope holds the subjects by then and lists each as itself (other formats of the call refuse
    /// the find, `RefusedFormats::ButArchive`). But where the id of a query after the first batch
    /// that is itself a subject finds another subject that the archive lists as itself before the
    /// query's copy (`ListedSubjects::finds_another_first`: a name with and without an accession, an
    /// accession with a version before the one without), NCBI takes that subject for the query,
    /// whether a record finds the query or not: the archive is refused at that query.
    ///
    /// Else the record is found (`finds`). Every record is judged: where some are refused, the
    /// refusal is the earliest found query's (`RefusedFind`, with the finds of the others), as the
    /// read's refusal of such a record came at the first query read that the scope found as it. The
    /// refusal names the id of the found query that the scope finds the record by
    /// (`IdScope::collision` of the query's ids), of several queries the one that NCBI's scope takes
    /// where one is numbered; a find of none numbered names, alike, the first query read (by number,
    /// below `read.end`) that the record's lookup finds by the same id and as weakly
    /// (`QueryIndex::finds_as` of a scope of that query's ids), where the read's refusal of the record
    /// came, not a query found as another record; else the record's id.
    ///
    /// Before all of them, in a run with a report that makes titles (`FoundWriter::makes_titles`)
    /// and two subject records of one weak family (`believed::SubjectPairs`): a pair with an
    /// untitled record is refused, and so is an untitled query, read so far, that is one with a
    /// record of a pair, at that query: the made titles read what the scope finds for the ids.
    pub(crate) fn resolve<'s, 'r>(
        scope: &crate::seqid::id_scope::IdScope,
        queries: crate::seqid::relation::QueryFinds<'_>,
        (read, reads): (std::ops::Range<usize>, RunReads<'_>),
        subjects: impl IntoIterator<
            Item = (u32, &'s crate::report::db_subject::ParsedSubject),
            IntoIter: Clone,
        >,
        record: &dyn Fn(usize) -> Option<crate::report::query_bioseq::QueryRecordRef<'r>>,
        writers: &crate::report::query_bioseq::FoundWriters<'_>,
        program: &str,
    ) -> Result<Self, RefusedFind> {
        use crate::report::db_subject::SamLookup;
        use crate::report::query_bioseq::{FoundWriter, WrittenFinds};
        use crate::seqid::id_scope::{Collision, ListedSubjects};
        use crate::seqid::relation::{Found, RecordFound};
        let mut resolved = Self::default();
        if !scope.resolves() {
            return Ok(resolved);
        }
        let reports = |pick: &dyn Fn(&FoundWriter<'_>) -> bool| writers.writers.iter().any(pick);
        let subjects = subjects.into_iter();
        let mut untitled_query = None;
        if (writers.writers.iter()).any(FoundWriter::makes_titles) {
            let titled = (subjects.clone())
                .map(|(_, subject)| (subject.bioseq_ids(), !subject.first_title().is_empty()));
            if let Some(pairs) = scope.subject_pairs(titled) {
                if let Some(error) = pairs.untitled_refusal(program) {
                    return Err(RefusedFind {
                        query: None,
                        error,
                        found: Box::new(resolved),
                        formats: RefusedFormats::MakingTitles,
                    });
                }
                // (Those before `from` were judged with their batch.)
                untitled_query = (reads.from..read.end).find_map(|item| {
                    let query = record(item).filter(|query| query.title.is_empty())?;
                    Some((item, pairs.query_refusal(&query.believed?.ids, program)?))
                });
            }
        }
        let listed = subjects.clone();
        let subjects = scope.differs().then_some(subjects);
        let refuses_finds = scope.refuses_finds();
        let pairwise = |writer: &FoundWriter<'_>| {
            matches!(writer, FoundWriter::Pairwise | FoundWriter::Anchored)
        };
        let archive = reports(&|writer| matches!(writer, FoundWriter::SubjectArchive));
        // The records that the archive lists as themselves, which NCBI's scope holds from the first
        // batch's archive on.
        let held = std::cell::OnceCell::new();
        let finds_another_first = |query: &crate::seqid::ParsedSeqId| {
            held.get_or_init(|| {
                let records: Vec<_> = (listed.clone()).map(|(_, subject)| Some(subject)).collect();
                let listing = crate::report::db_subject::archive_listed(
                    &records,
                    crate::report::db_subject::ArchiveQueries::Unknown,
                );
                ListedSubjects::of(
                    (records.iter().flatten().enumerate())
                        .filter(|&(index, _)| listing.listed(index) == index)
                        .map(|(_, subject)| subject.bioseq_ids()),
                )
            })
            .finds_another_first(query)
        };
        // Whether an archive alone shows a record found as the query `first`, of a later batch, as
        // itself.
        let archive_shows = |first: usize| {
            !scope.finds_apart()
                && (record(first).and_then(|query| query.believed))
                    .is_some_and(|query| !finds_another_first(&query.best))
        };
        let archive_alone = archive
            && (writers.writers.iter()).all(|writer| matches!(writer, FoundWriter::SubjectArchive));
        let writes_archive = writers.finds_of(&FoundWriter::SubjectArchive) == WrittenFinds::All;
        // The pairwise report and the query-anchored formats write a record's find where the
        // program's write a `-subject` record's (`FoundWriters::pairwise_reads_subject_finds`).
        let subject_rows = writers.pairwise_reads_subject_finds();
        let refuses_own = reports(&|writer| {
            pairwise(writer) && (!subject_rows || writers.finds_of(writer) == WrittenFinds::Refused)
        });
        let refuses_display = reports(&pairwise) && (!subject_rows || !writers.describes_found());
        let sam = reports(&|writer| matches!(writer, FoundWriter::Sam { .. }));
        let sam_letters = reports(
            &|writer| matches!(writer, FoundWriter::Sam { target_letters, .. } if *target_letters),
        );
        let mapper = matches!(program, "BLASTX" | "TBLASTN");
        // The queries read that hold a key of a find (`QueryHolders`), read on from the resolution
        // before at the first find that asks for them.
        let unkept = std::sync::Mutex::default();
        let holders = || {
            let kept = reads.holders.unwrap_or(&unkept).lock();
            let mut kept = kept.unwrap_or_else(std::sync::PoisonError::into_inner);
            kept.read_to(read.end, queries);
            kept
        };
        // Read one by one (no prefetch), a later batch's report can be the first to look an id up:
        // which of several queries NCBI shows then changes with the length of a title.
        let looked_up_first = read.is_empty()
            || crate::algorithm::common::database::prefetch_seqs_limit()
                .is_none_or(|limit| limit == i32::MAX);
        // Whether rule 1's mapper takes the record `subject` for the query `item`.
        let ids_of = |item: usize| record(item).and_then(|record| record.believed);
        let mapped = |subject: &crate::report::db_subject::ParsedSubject, item: usize| {
            mapper
                && ids_of(item).is_some_and(|query| {
                    crate::seqid::relation::mapper_synonyms(subject.alignment_id(), &query.best)
                })
        };
        // The found query's number of the refused record kept (`RefusedFind::query`), the id its
        // refusal names, and the formats that make it.
        type Refusal = (Option<usize>, crate::seqid::ParsedSeqId, RefusedFormats);
        let mut refusal: Option<Refusal> = None;
        // A find of none numbered is the first query's; of one query's finds, the first record's.
        let keep_earliest = |kept: &mut Option<Refusal>, find: Refusal| {
            let earliest = |query: Option<usize>| query.unwrap_or(0);
            if (kept.as_ref()).is_none_or(|&(kept, ..)| earliest(find.0) < earliest(kept)) {
                *kept = Some(find);
            }
        };
        // The earliest find of those that the run's ids may refuse, told after the last record, whose ids
        // they are too: that LOSAT refused with #2498 in every run, and that the archive writes of several
        // queries; and the formats that write one.
        let mut late: Option<Refusal> = None;
        let lines = reports(&pairwise).then(|| RefusedFormats::of_lines(program, reads.ranged));
        let refused_before =
            |found: RecordFound, keys: &crate::seqid::relation::ReportedKeys, differs| {
                let first = queries.first_holder(keys.of_find(found));
                let later = first.is_some_and(|first| first >= read.start);
                let hidden = (queries.record_hidden(keys))
                    .filter(|hidden| !reads.same_batch(hidden.first, hidden.hider));
                refused_with_2498(
                    (found, later && (differs || found.found.weak())),
                    hidden,
                    lines,
                )
                .map(|(of, by)| (of, by.or(first)))
            };
        let mut note_late = |(of, first): (RefusedFormats, Option<usize>),
                             named: &crate::seqid::ParsedSeqId| {
            let of = late.as_ref().map_or(of, |&(.., before)| before.max(of));
            keep_earliest(&mut late, (first, named.clone(), of));
            late.iter_mut().for_each(|late| late.2 = of);
        };
        let shown = reads.shown.filter(|shown| shown.takes_records());
        for (index, subject) in subjects.into_iter().flatten() {
            if let Some(shown) = shown {
                shown.note_record(subject.bioseq_ids());
            }
            let keys = subject.reported_keys();
            // The scope keeps the later holders of these alone (`QueryHolders`).
            debug_assert!([&keys.own, &keys.weak, &keys.display, &keys.display_weak]
                .into_iter()
                .flatten()
                .all(|&key| scope.subjects_ask(key)));
            // `None`: no query of the call finds the record (`unseen`).
            let mut found = queries.record_found(keys);
            let first_found = found;
            let unseen = found.is_none();
            let sam_other =
                sam && matches!(subject.sam_lookup(), SamLookup::Other(id) if queries.finds_id(id));
            // Without a range SAM writes the record itself, as before the item; under one the report's
            // check decides (`report::query_bioseq::check`).
            if sam_other && !reads.ranged {
                reads.shown.iter().for_each(|shown| shown.note_otherwise());
            }
            let sam_other = sam_other && reads.ranged && refuses_finds;
            if unseen && read.start > 0 && !sam_other {
                continue;
            }
            let ids = subject.bioseq_ids();
            // The place in `ids` of the id that finds a query, and whether no query of the file is
            // the record itself.
            let collision = scope.collision(ids, "subject");
            let (met, differs) = match collision {
                Collision::Differs { id } => (id, true),
                // The repeat is of a batch that the scope does not hold yet (the read before the
                // search met it): a query that the id matches weakly is found as any other, but by the
                // Seq-align id one of the run's first batch alone: a report before may have looked that id up.
                Collision::Shared(_)
                    if found.is_some_and(|find| {
                        find.found.weak()
                            && !(find.own
                                && queries
                                    .first_holder(&keys.weak)
                                    .is_some_and(|first| first >= read.start))
                    }) =>
                {
                    (0, false)
                }
                // Every query found is a copy of a subject: the record shows as itself.
                Collision::Shared(_) if !refuses_finds => continue,
                // What the calls before read and looked up is not known: another query of the run
                // may hold the record weakly.
                Collision::Shared(_) if read.start == 0 => match scope.finds_weakly(ids) {
                    Some(id) => (id, false),
                    None => continue,
                },
                // The record repeats a query: another query that its id matches weakly may be what
                // the first lookup took, before the repeat was read.
                Collision::Shared(_) => {
                    // By either id: the repeat holds both.
                    let weak = found.and_then(|_| {
                        let own = queries.found_weakly(keys).map(|found| (found, true));
                        let (found, own) =
                            own.or_else(|| Some((queries.display_found_weakly(keys)?, false)))?;
                        Some(RecordFound { found, own })
                    });
                    if let Some(weak) = weak {
                        let asked = AskedFind::of(index, weak, true);
                        let held = keys.of_find(weak);
                        let other = holders().first_of(queries, asked, held, read.end, |item| {
                            let query = record(item)?.believed?;
                            let id = query.ids.iter().find(|&id| {
                                index_of_bioseq_ids(std::slice::from_ref(id)).finds_as(keys, weak)
                            })?;
                            Some((item, id.clone()))
                        });
                        let (other, named) =
                            other.unwrap_or_else(|| (0, subject.alignment_id().clone()));
                        let repeat = match found {
                            Some(RecordFound {
                                found: Found::Query { item, weak: false },
                                ..
                            }) => Some(item),
                            _ => None,
                        };
                        // The archive looks every record up at the run's first batch: it finds the
                        // other query there where that batch does not hold the repeat too, of several
                        // the first.
                        let itself = |&first: &usize| {
                            let first = record(first).and_then(|record| record.believed);
                            first.is_some_and(|first| first.ids == ids)
                        };
                        let first_repeat =
                            repeat.or_else(|| queries.first_holder(&keys.own).filter(itself));
                        let archived_as_other = archive
                            && weak.own
                            && other < read.start
                            && first_repeat.is_none_or(|item| item >= read.start);
                        if archived_as_other {
                            refusal.get_or_insert((None, named, RefusedFormats::Archive));
                            continue;
                        }
                        let before = found.and_then(|found| refused_before(found, keys, false));
                        if let Some(before) = before {
                            note_late(before, &named);
                        }
                        resolved.finds.push(index);
                        resolved.named.push((named, OfSeveral::Refused));
                        resolved.twins.push(index);
                        resolved.asks_always = true;
                        resolved.queries.extend(repeat);
                    }
                    continue;
                }
                // (`SharedAndFound`: of a query alone.)
                Collision::None | Collision::SharedAndFound { .. } => continue,
            };
            let hidden = (queries.record_hidden(keys)).filter(|hidden| {
                differs && hidden.find.own && !reads.same_batch(hidden.first, hidden.hider)
            });
            if let Some(hidden) = hidden {
                found = Some(hidden.find);
            }
            let own = found.is_some_and(|find| find.own);
            // The query that NCBI's scope takes by the Seq-align id, of all that it finds.
            let taken = (differs && own && hidden.is_none())
                .then(|| holders().first_added(queries, (index, subject), read.end, record))
                .flatten();
            let several = found.is_some_and(|find| matches!(find.found, Found::Several { .. }));
            let item = match found {
                Some(RecordFound {
                    found: Found::Query { item, .. },
                    ..
                }) => Some(item),
                Some(RecordFound {
                    found: Found::Several { .. },
                    ..
                }) if looked_up_first && reads.shown.is_some() => {
                    taken.filter(|&item| item < read.start && !mapped(subject, item))
                }
                _ => None,
            };
            // Whether the check, which finds the queries by the ids that they show, writes the first of
            // several: also of a query that another one repeats, of which the scope finds one.
            let of_several = match item {
                Some(item) if looked_up_first && taken == Some(item) && item < read.start => {
                    OfSeveral::FirstAdded
                }
                _ => OfSeveral::Refused,
            };
            let query = item.and_then(ids_of);
            // The found query's number, of several the first one's, and whether it is of a later batch.
            // Such a find is none in the archive alone, also where a later query hides it, and in
            // every format where every query found is a copy of a subject.
            let first = item
                .filter(|_| !several)
                .or_else(|| queries.first_holder(keys.of_find(found?)));
            let later = first.is_some_and(|first| first >= read.start);
            let archive_shows = || {
                archive
                    && later
                    && (read.start > 0 || differs && hidden.is_none())
                    && first.is_some_and(archive_shows)
            };
            if (!refuses_finds && later) || (archive_alone && archive_shows()) {
                continue;
            }
            if !several && item.zip(taken).is_some_and(|(item, taken)| taken != item) {
                reads.shown.iter().for_each(|shown| shown.note_otherwise());
            }
            let met_id = |query: &'r crate::blastinput::fasta_reader::believed::BelievedIds| {
                scope
                    .collision(&query.ids, "query")
                    .other()
                    .and_then(|id| query.ids.get(id))
            };
            let named = match (item, found) {
                (Some(_), _) => query.and_then(met_id),
                // The first query read that the record's lookup finds as `found` does (a scope
                // of that one query, `QueryIndex::finds_as`).
                (None, Some(find)) => {
                    let asked = AskedFind::of(index, find, false);
                    holders().first_of(queries, asked, keys.of_find(find), read.end, |item| {
                        let query = record(item)?.believed?;
                        met_id(query)
                            .filter(|_| index_of_bioseq_ids(&query.ids).finds_as(keys, find))
                    })
                }
                (None, None) => None,
            }
            .unwrap_or(&ids[met])
            .clone();
            // An archive that writes the find (`archived`): one numbered query, taken by NCBI's
            // exact rule; of several, a find that the archive writes whatever its reports show.
            let archived = own
                && archive
                && writes_archive
                && item.is_some()
                && crate::report::query_bioseq::holder_taken(
                    found.is_some_and(|find| find.found.weak()),
                    subject.alignment_id(),
                    query,
                );
            let every = (unseen && !sam_other)
                || read.start == 0
                || hidden.is_some()
                || (own && item.is_some() && !several && later)
                || item.is_some_and(|item| mapped(subject, item));
            let by_lines = if own { refuses_own } else { refuses_display };
            let refused = match every {
                true if archive_shows() => Some(RefusedFormats::ButArchive),
                true => Some(RefusedFormats::Every),
                false if by_lines => Some(RefusedFormats::Lines),
                false => (own && archive && !archived && !archive_shows())
                    .then_some(RefusedFormats::Archive),
            };
            if let Some(formats) = refused {
                if !refuses_finds {
                    continue;
                }
                let deferred = hidden.filter(|_| program == "TBLASTN");
                if let Some(hidden) = deferred {
                    resolved.deferred.push((index, hidden.first, named.clone()));
                }
                let stop = deferred.map_or(first, |hidden| Some(hidden.hider));
                keep_earliest(&mut refusal, (stop, named, formats));
                continue;
            }
            let before = first_found.and_then(|found| refused_before(found, keys, differs));
            if let Some((of, by)) = before {
                let of = match of {
                    RefusedFormats::Every if archive_shows() => RefusedFormats::ButArchive,
                    of => of,
                };
                note_late((of, by), &named);
            }
            debug_assert!(resolved.finds.last().is_none_or(|&last| last < index));
            resolved.finds.push(index);
            resolved.named.push((named, of_several));
            resolved.asks_always |= own;
            match (item, found) {
                (Some(item), _) => resolved.queries.push(item),
                // SAM writes the letters of the one of them that NCBI takes: of the queries of the
                // batches before, their own batch's resolution gave the letters.
                (None, Some(find)) if !own && sam_letters => {
                    let holds = |&item: &usize| {
                        record(item)
                            .and_then(|query| query.believed)
                            .is_some_and(|query| {
                                index_of_bioseq_ids(&query.ids).finds_as(keys, find)
                            })
                    };
                    let kept = holders();
                    let held = keys.of_find(find);
                    let holding = kept.holding(queries, held, reads.from..read.end);
                    resolved.queries.extend(holding.filter(holds));
                }
                _ => {}
            }
            if let Some(item) = item.filter(|_| archived) {
                if several {
                    note_late(
                        (RefusedFormats::Every, first),
                        &resolved.named[resolved.named.len() - 1].0,
                    );
                }
                resolved.archived.push((index, item));
            }
        }
        // Where the run notes no ids, LOSAT does not tell.
        if let Some((query, named, of)) = late {
            let verdict = (reads.shown).map(|shown| shown.note_find(of));
            if verdict.is_none_or(|verdict| verdict.refuses_call(Some(writers))) {
                let formats = verdict.map_or(of, RefusedFormats::Shown);
                keep_earliest(&mut refusal, (query, named, formats));
            }
        }
        // A query after the first batch, itself a subject, for which NCBI's archive takes another
        // record.
        if archive && !scope.finds_apart() {
            let before = (refusal.as_ref()).map_or(read.end, |&(query, ..)| query.unwrap_or(0));
            let first = read.start.max(reads.from);
            let taken = (first..read.end.min(before)).find_map(|item| {
                let query = record(item)?.believed?;
                scope.collision(&query.ids, "query").shared()?;
                finds_another_first(&query.best).then(|| (item, query.best.clone()))
            });
            if let Some((item, best)) = taken {
                refusal = Some((Some(item), best, RefusedFormats::Archive));
            }
        }
        // The earlier query's refusal.
        let untitled_query = untitled_query.filter(|&(item, _)| {
            (refusal.as_ref()).is_none_or(|&(query, ..)| item < query.unwrap_or(0))
        });
        if let Some((item, error)) = untitled_query {
            return Err(RefusedFind {
                query: Some(item),
                error,
                found: Box::new(resolved),
                formats: RefusedFormats::MakingTitles,
            });
        }
        match refusal {
            None => Ok(resolved),
            Some((query, named, formats)) => Err(RefusedFind {
                query,
                error: crate::seqid::id_scope::subject_find_refusal(&named, program),
                found: Box::new(resolved),
                formats,
            }),
        }
    }

    /// The subject indices of the records found, ascending: the reports check each reported
    /// (query, record) of these (`report::query_bioseq::check` with `check_name`).
    pub(crate) fn finds(&self) -> &[u32] {
        &self.finds
    }

    /// Whether the reports `writers` have a pair of a found record to check
    /// (`report::query_bioseq::check`, `check_replaced_queries`): a record found by its display id
    /// alone is asked for by the writers that look that id up alone
    /// (`report::query_bioseq::FoundWriters::display_lookups`); for the others its check notes and
    /// refuses nothing, since no query of the scope has its Seq-align id.
    pub(crate) fn asked_by(&self, writers: &crate::report::query_bioseq::FoundWriters<'_>) -> bool {
        self.asks_always || !self.finds.is_empty() && writers.display_lookups().next().is_some()
    }

    /// The records found, each as `report::query_bioseq::check` names it (`check_name`): of the
    /// `-subject` records' parsed ids `parsed`, by subject index
    /// (`report::query_bioseq::check_replaced_queries`).
    pub(crate) fn records<'s>(
        &'s self,
        parsed: &'s [Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
    ) -> impl Iterator<
        Item = (
            crate::report::query_bioseq::Named<'s>,
            &'s crate::report::db_subject::ParsedSubject,
        ),
    > {
        self.finds.iter().filter_map(|&index| {
            Some((
                self.check_name(index)?,
                parsed.get(index as usize)?.as_deref()?,
            ))
        })
    }

    /// The found record `subject` (its subject index) as `report::query_bioseq::check` asks for
    /// it: `Named::Twin` where a query repeats it (`twins`), else `Named::Record`, of the Seq-id
    /// that LOSAT's refusals name (`named`), with whether a find of several queries is written
    /// (`resolve`); `None` for a record not found.
    pub(crate) fn check_name(
        &self,
        subject: u32,
    ) -> Option<crate::report::query_bioseq::Named<'_>> {
        use crate::report::query_bioseq::Named;
        let at = self.finds.binary_search(&subject).ok()?;
        let (named, several) = self.named.get(at)?;
        Some(match self.twins.binary_search(&subject) {
            Ok(_) => Named::Twin(named),
            Err(_) => Named::Record(named, *several),
        })
    }

    /// The scope's numbers (input records) of the queries found for the records of `finds` whose
    /// letters a report may read (BLASTN's batch keeps their letters for the reports, line RG-XT item
    /// X7-6).
    pub(crate) fn queries(&self) -> &[usize] {
        &self.queries
    }

    /// The finds whose found query's Bioseq the `-subject` archive writes in the record's place:
    /// (the record's subject index, ascending; the query's number in the scope, the number of its
    /// input record, which `resolve`'s `record` reads).
    pub(crate) fn archived(&self) -> &[(u32, usize)] {
        &self.archived
    }

    /// LOSAT's refusal of the first deferred record (`resolve`) that a batch whose input records
    /// end at `input_end` shows as an earlier or its own query: of the records `reported` (their
    /// subject indices), or of all where the batch writes the `-subject` archive (`archive`),
    /// which holds the unreported records too. `None` in the batches before that query's, which
    /// show the record as itself.
    pub(crate) fn deferred_refusal(
        &self,
        input_end: usize,
        archive: bool,
        reported: impl IntoIterator<Item = u32>,
        program: &str,
    ) -> Option<anyhow::Error> {
        let reached = |&&(_, hidden, _): &&(u32, usize, _)| hidden < input_end;
        // (Also the way out of an ordinary run: nothing is deferred.)
        let first = self.deferred.iter().find(reached)?;
        let (.., named) = if archive {
            first
        } else {
            reported.into_iter().find_map(|subject| {
                let at = self
                    .deferred
                    .binary_search_by_key(&subject, |&(index, ..)| index)
                    .ok()?;
                self.deferred.get(at).filter(reached)
            })?
        };
        Some(crate::seqid::id_scope::subject_find_refusal(named, program))
    }

    /// Whether no batch of a run asks these finds: none found, none deferred.
    pub(crate) fn is_empty(&self) -> bool {
        self.finds.is_empty() && self.deferred.is_empty()
    }

    /// The Seq-id that LOSAT's refusals of the found record `subject` (its subject index) name
    /// (`report::query_bioseq::Named::Record`); `None` for a record not found.
    pub(crate) fn named(&self, subject: u32) -> Option<&crate::seqid::ParsedSeqId> {
        let at = self.finds.binary_search(&subject).ok()?;
        self.named.get(at).map(|(id, _)| id)
    }

    /// The finds of a set of the one record `subject` (its subject index here) alone, whose subject
    /// index there is 0: deltablast's round 1 reports each record of a `-subject` set as a call of
    /// its own, whose HSP lists name the record as subject 0 (`psi_round::subject_results`). It
    /// holds no found query (`queries`, which BLASTN's batch reads alone).
    pub(crate) fn of_one(&self, subject: usize) -> Self {
        let named = u32::try_from(subject)
            .ok()
            .and_then(|subject| self.finds.binary_search(&subject).ok())
            .and_then(|at| self.named.get(at));
        match named {
            Some(named) => Self {
                finds: vec![0],
                named: vec![named.clone()],
                queries: Vec::new(),
                twins: match self.twins.binary_search(&(subject as u32)) {
                    Ok(_) => vec![0],
                    Err(_) => Vec::new(),
                },
                asks_always: self.asks_always,
                archived: Vec::new(),
                deferred: Vec::new(),
            },
            None => Self::default(),
        }
    }
}

/// The one statement of what LOSAT refused with #2498 in every run of a `-subject` record that
/// `SubjectFinds::resolve` writes: the reports that it refused, and the query that a query with the
/// record's id itself hid, if that decided it. The scope finds `found` for the record, first as a query of a
/// later batch than the run's first where `later` (of a record that a query repeats, weakly alone), and
/// `hidden` in the batches before that query's. `lines`: the reports with description lines, `None` in a
/// run without one. It refused
/// - a later query that it found alone, by either id, and several with the id itself, by the display id
///   in the reports with description lines;
/// - a find that a later query hid, by the display id in those reports alone;
///
/// and left several queries that the id matches weakly to the reports' check
/// (`report::query_bioseq::FoundShown::wrote_before`).
fn refused_with_2498(
    (found, later): (crate::seqid::relation::RecordFound, bool),
    hidden: Option<crate::seqid::relation::RecordHidden>,
    lines: Option<RefusedFormats>,
) -> Option<(RefusedFormats, Option<usize>)> {
    use crate::seqid::relation::Found;
    let of = |own: bool| {
        if own {
            Some(RefusedFormats::Every)
        } else {
            lines
        }
    };
    let weak = found.found.weak();
    let of_later = match (later, found.found) {
        (true, Found::Query { .. }) => Some(RefusedFormats::Every),
        (true, _) if !weak => of(found.own),
        _ => None,
    };
    let of_hidden = hidden
        .filter(|_| !weak)
        .and_then(|hidden| of(hidden.find.own));
    let by = hidden.filter(|_| of_hidden.is_some());
    Some((of_later.max(of_hidden)?, by.map(|hidden| hidden.first)))
}

/// The formats of a call that make a refusal of `SubjectFinds::resolve`, or that write a find which
/// LOSAT refused before (`ShownIds`): each as its command line alone would, so the others go on
/// (`QueryBatches::resolve_run_finds`, `report::query_bioseq::refuse_shown_batch`). In the order of
/// the wider one of two finds that one run writes: `Lines`, `ButArchive`, `Every`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum RefusedFormats {
    /// The reports with description lines (outfmt 0 to 4).
    Lines,
    /// The reports that make titles (`FoundWriter::makes_titles`).
    MakingTitles,
    /// The `-subject` archive.
    Archive,
    /// Every format but the `-subject` archive, which shows the record as itself.
    ButArchive,
    /// Every format, or, of a query of the first batch, the ones that the walk of each format
    /// alone tells.
    Every,
    /// Of the finds that the run's ids refuse (`ShownIds`), those that the ids and the finds read then
    /// tell.
    Shown(ShownVerdict),
}

impl RefusedFormats {
    /// Those of a find of the description lines that LOSAT refused with #2498, in a run of `program`,
    /// with a `-query_loc` range or not (`ranged`). Under a range DELTABLAST's reports show the types
    /// of the queries too: NCBI writes other statistics for `emb|X.1|` after `gb|Y.1|` of one series
    /// (NCBI BLAST+ 2.17.0, 2026-12-29), so what #2498 refused stays so beside them.
    pub(crate) fn of_lines(program: &str, ranged: bool) -> Self {
        match program == "DELTABLAST" && ranged {
            true => Self::Every,
            false => Self::Lines,
        }
    }

    /// Whether the format of `writer` makes the refusal.
    pub(crate) fn made_by(self, writer: &crate::report::query_bioseq::FoundWriter<'_>) -> bool {
        use crate::report::query_bioseq::{DisplayLookup, FoundWriter};
        let archive = matches!(writer, FoundWriter::SubjectArchive);
        match self {
            Self::Lines => writer.display_lookup() == Some(DisplayLookup::Lines),
            Self::Every => true,
            Self::MakingTitles => writer.makes_titles(),
            Self::ButArchive => !archive,
            Self::Archive => archive,
            Self::Shown(verdict) => verdict.refuses(writer),
        }
    }
}

/// What `SubjectFinds::resolve` refuses: the earliest found query's `-subject` record, a title
/// that a report makes, or a query that the archive takes for another record; with the query's
/// number, so that a run that reads its queries before it searches stops at that query's batch
/// (`QueryBatches::resolve_run_finds`), and the other records found, which the batches before it
/// write.
#[derive(Debug)]
pub(crate) struct RefusedFind {
    /// The found, or the untitled, query's number in the batch's scope (its input record, skipped
    /// ones too; of several queries, that of the first one read; of a deferred record, the later query's with
    /// its id); `None` for a find of none numbered and for a pair of subjects with an untitled
    /// record, which stop at the first batch.
    pub(crate) query: Option<usize>,
    /// LOSAT's refusal (`id_scope::subject_find_refusal`; of a made title,
    /// `believed::SubjectPairs::untitled_refusal` and `query_refusal`).
    pub(crate) error: anyhow::Error,
    /// The records found besides the refused ones, but for a find by a display id of a query of a
    /// later batch in a run that `ShownIds` refuses.
    pub(crate) found: Box<SubjectFinds>,
    /// The formats of the call that make the refusal.
    pub(crate) formats: RefusedFormats,
}

/// Gives the function the Seq-ids and the contents (`shown_ids::contents_of`; 0: not known) of the
/// queries of the scope with these numbers (ascending, of the batches before): those of them that the
/// caller of `QueryScopes::add_batch_records` still holds or reads again.
pub(crate) type EarlierIds<'a> = dyn Fn(&[usize], &mut dyn FnMut(&BelievedIds, u64)) + 'a;

/// Gives `list` the query `record` (`EarlierIds`).
pub(crate) fn give_query(record: &FastaRecord, list: &mut dyn FnMut(&BelievedIds, u64)) {
    if let Some(believed) = record.believed() {
        list(believed, contents_of(&record.title, record.seq()));
    }
}

/// The queries of a batch that have an id of an earlier one of their scope, whether each repeats that one,
/// and the first queries with those ids, by their numbers in the scope (`QueryScopes::add_records`): those
/// alone that `ShownIds` reads, since every other one shows as itself.
#[derive(Default)]
struct MetQueries {
    met: Vec<(usize, bool)>,
    firsts: Vec<usize>,
}

impl MetQueries {
    /// Reads them into `notes`, those of the batch `records` (from the number `before` in the scope;
    /// `contents`: of the query at a place of the batch) and those of the batches before that `earlier`
    /// gives. Where it does not give one, LOSAT does not tell how the scope shows. `notes` keeps none that
    /// a later batch is given again.
    #[cold]
    #[inline(never)]
    fn list<'r>(
        self,
        notes: &mut QueryNotes<'_>,
        (records, before): (
            impl Iterator<Item = (Option<&'r BelievedIds>, usize, bool)>,
            usize,
        ),
        contents: &dyn Fn(usize) -> u64,
        earlier: Option<&EarlierIds<'_>>,
    ) {
        let Self { met, mut firsts } = self;
        let mut keys = Vec::new();
        let mut list = |item: usize, believed: &BelievedIds, read: ReadAs| {
            keys.clear();
            for id in &believed.ids {
                crate::seqid::defline_set::scope_keys(id, &mut keys);
            }
            notes.note(item, believed, read, &keys);
        };
        firsts.sort_unstable();
        firsts.dedup();
        let (of_before, of_batch) =
            firsts.split_at(firsts.partition_point(|&first| first < before));
        let mut given = of_before.iter();
        if let Some(earlier) = earlier.filter(|_| !of_before.is_empty()) {
            earlier(of_before, &mut |believed, contents| {
                if let Some(&item) = given.next() {
                    // How it shows itself was read with its batch.
                    let read = ReadAs {
                        contents,
                        searched: false,
                        repeats: false,
                    };
                    list(item, believed, read);
                }
            });
        }
        let told = given.next().is_none();
        let (mut met, mut firsts) = (met.iter().peekable(), of_batch.iter().peekable());
        for (place, (believed, _, searched)) in records.enumerate() {
            if met.peek().is_none() && firsts.peek().is_none() {
                break;
            }
            let item = before + place;
            let first = firsts.next_if(|&&first| first == item).map(|_| false);
            let repeats = met.next_if(|(met, _)| *met == item);
            let repeats = repeats.map(|&(_, repeats)| repeats).or(first);
            if let Some((believed, repeats)) = believed.zip(repeats) {
                let read = ReadAs {
                    contents: contents(place),
                    searched,
                    repeats,
                };
                list(item, believed, read);
            }
        }
        if !told {
            notes.note_untold();
        }
        notes.end_batch();
    }
}

/// The scopes of the query records of a search under `-parse_deflines`, by searched query:
/// NCBI's scope finds a sequence by its id, so two queries of one scope with one id show as one
/// (the first: its letters are searched for both), and a reported database sequence with the id
/// of a query of its scope shows as that query (`DI7/DECISIONS.md` 8, 12 of the drop-in survey;
/// `common::database::refuse_id_of_a_query`). Full-id query repeats are searched in the earlier
/// record's letters (`RepeatQuery`); partial or split id matches and `psiblast` past-end repeats
/// stay refused.
#[derive(Debug)]
pub(crate) struct QueryScopes {
    span: QueryScopeSpan,
    /// The program whose rules of the scopes apply (BLASTN's, PSIBLAST's: `QueryScope::meets`,
    /// `believed::duplicate_id`).
    program: &'static str,
    /// The name in LOSAT's refusals: `program`, or the running application's where it runs
    /// another program's strategy with `program`'s engine (`named`).
    name: &'static str,
    /// The scopes of one batch (`QueryScopeSpan::Batch`) whose batch was added, each kept as the
    /// keys of its ids alone (`QueryIndex::finish`): their readers ask only whether a scope finds
    /// a query for a reported sequence and whether weakly (`of_query`; fix 4 of line XT item
    /// X7-2a-1, `remaining-gaps-20261112/X/xt/x7/x72a/fix4/CONSUMERS.md`).
    finished: Vec<crate::seqid::relation::ScopeKeySet>,
    /// The scope that the batches add their records to: with `QueryScopeSpan::Run` the run's one
    /// scope, else empty between the batches.
    adding: QueryScope,
    /// The first searched query of each scope.
    starts: Vec<usize>,
    /// With `QueryScopeSpan::Run`, where the call also writes outfmt 13 to 16 reports that NCBI
    /// makes after it drops their queries, or the description lines (outfmt 0 to 4) of a database
    /// search (`with_batch_keys`): each batch's first searched query and the keys of its records'
    /// ids alone, the scope of one batch that NCBI's formatter of those formats keeps
    /// (`of_query_batch`, `common::database::DisplayIdScope`).
    batch_keys: Option<Vec<(usize, crate::seqid::relation::ScopeKeySet)>>,
    /// With `QueryScopeSpan::Run`: each batch's first searched query and the number of its first
    /// record in the scope (`batch_items`, `read_span_of`, `taken_at`).
    batch_starts: Vec<(usize, usize)>,
    /// Whether `batch_of_find` and `batch_span_of` tell the batches of the run's scope apart
    /// (`with_batch_starts`).
    tells_batches: bool,
    /// Whether each number of the scope is that of a searched query of the run whose record gives
    /// the ids that the scope holds for it (`numbers_queries`): no record read is skipped, has no
    /// ids or repeats an earlier one's (whose view gives the earlier one's).
    numbered: bool,
    /// Whether a record read is one that the range skips (`skips_records`).
    skips: bool,
    /// With `QueryScopeSpan::Run` under `-query_loc`: the own keys (`defline_set::scope_keys`)
    /// that only records that the range skips have (`later_searched_holds`).
    only_skipped: rustc_hash::FxHashSet<u64>,
    /// The ids of every query of the run, for the reported database sequences where they come
    /// before the batches add theirs (`with_whole_run`).
    whole_run: Option<crate::seqid::relation::QueryIndex>,
    /// Whether a read before the search added every batch (`read_ahead`).
    read_ahead: bool,
    /// Whether the batch's input records already hold the views of `repeats` (`with_batch_repeats`,
    /// used by `api::run_batches` for cross-batch repeats whose earlier records live in an earlier
    /// batch outside the single-batch call).
    views_applied: bool,
    /// The batches that the search has added, and LOSAT's refusals that a reading before the
    /// search met (`read_ahead`, `with_refusal`), each with the number of batches added before
    /// the refusal's: the search's add of that batch gives it (`add_batch_records`).
    added: usize,
    refusals_ahead: std::collections::VecDeque<(usize, anyhow::Error)>,
    /// Where the run's BLAST XML family formats fail for a matrix name that NCBI's XML does not
    /// know (`with_xml_matrix_failure`), for the refusals that the failure takes
    /// (`ScopeRefusal::xml_takes`).
    xml_matrix: Option<XmlMatrixFailure>,
    /// What NCBI's set-up of a batch reads of each record (`SetUpReading`: `with_query_range`,
    /// `with_strand`).
    reading: SetUpReading,
    /// The filtering that reads a batch's letters before its records are set up (BLASTN's,
    /// `with_query_masks`).
    query_masks: QueryMasks,
    /// The Seq-ids of the run's searched queries as NCBI's formatter meets them where it holds a
    /// query's report (`HeldIds`, `xml_failing_query`).
    held: HeldIds,
    /// The input records that the batches added before the one being added (skipped ones too),
    /// and the input record of the first record of the last scope: a record's number in its
    /// scope from there is its input record (`RepeatQuery::first_input`).
    input_records: usize,
    scope_input: usize,
    /// The input records of the run's first batch (skipped ones too): the scope's numbers below it
    /// are that batch's queries (`read_items`); 0 in a call after others of one run
    /// (`after_calls`), which holds none of them.
    first_end: usize,
    /// Whether the scope is of a call after others of one run (`after_calls`).
    after_calls: bool,
    /// The searched queries of the batches added that repeat an earlier record's ids in a batch
    /// that NCBI searches (`RepeatQuery`), ascending; empty in a run without them.
    repeats: Vec<(usize, RepeatQuery)>,
    /// The queries that the resolutions of the run's finds (`SubjectFinds::resolve`) have read for
    /// the finds of several queries; empty in a run without such a find.
    holders: std::sync::Mutex<QueryHolders>,
    /// What the refusal of the run's finds reads of its ids: in a database search with a `-query_loc`
    /// range (`with_query_range`), and in a `-subject` search that finds a record as a query, or in BLASTX
    /// may find one (`with_subject_ids`); `None` in every other run.
    shown: Option<std::sync::Arc<ShownIds>>,
    /// The ids of the readers of a `-subject` search (`with_subject_ids`): of the queries that have a key
    /// after another one the scope keeps those that a lookup of a subject record asks
    /// (`QueryHolders`); none in every other search.
    subject_ids: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    /// The first record of the first batch with a query that met one of a batch before in a read whose
    /// caller could not give that one: from it on, `shown` reads the queries that repeat an earlier one as
    /// the search adds their batches (`add_records`, `add_deferred`).
    deferred: Option<usize>,
    /// The queries that the tests added (`add_batch`), by number.
    #[cfg(test)]
    read: Vec<(usize, FastaRecord)>,
    /// Whether NCBI makes reports of the run after it drops their query from its scope
    /// (`with_dropped_queries`).
    drops_queries: bool,
}

/// What `SubjectFinds::resolve` reads of the run besides its scope (`QueryScopes::read_items`): the
/// first record of the batch added last, in a program that resolves the finds of each batch
/// (`from`; 0: every batch's), the queries that the run's resolutions read (`holders`),
/// `QueryScopes::shown`, which the `-subject` records join (`shown`), and where the batches start
/// (`batches`).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct RunReads<'s> {
    from: usize,
    holders: Option<&'s std::sync::Mutex<QueryHolders>>,
    shown: Option<&'s ShownIds>,
    /// Whether the run has a `-query_loc` range.
    ranged: bool,
    /// The batches added (`QueryScopes::batch_starts`).
    batches: &'s [(usize, usize)],
}

impl<'s> RunReads<'s> {
    /// [`QueryScopes::same_batch`].
    fn same_batch(&self, first: usize, second: usize) -> bool {
        batch_of(self.batches, first) == batch_of(self.batches, second)
    }

    /// These of a run whose scope has the batches `batches`.
    #[cfg(test)]
    pub(crate) fn of_batches(self, batches: &'s [(usize, usize)]) -> Self {
        RunReads { batches, ..self }
    }
}

/// The place in `batches` (`QueryScopes::batch_starts`) of the batch of the record `item` of the
/// run's scope, counted from 1.
fn batch_of(batches: &[(usize, usize)], item: usize) -> usize {
    batches.partition_point(|&(_, first)| first <= item)
}

/// The queries of a run that hold a key by which one of its `-subject` records is looked up, for the
/// resolutions of its finds (`SubjectFinds::resolve`), which ask for the queries that a find is of.
/// The run's scope tells of such a key the first query that holds it and, in the order added, the later
/// ones (`QueryFinds::first_holder`, `QueryFinds::later_holders`; `QueryScopes::subject_ids`), so no
/// query's ids are read for it. Kept from resolution to resolution
/// (`QueryScopes::holders`), so that each later holder is read here once, not at every batch after it
/// for every record found, and each find passes a query that is not its first (`first_of`) once.
#[derive(Debug, Default)]
pub(crate) struct QueryHolders {
    /// By key, the scope's numbers of the queries that hold it after its first one, ascending.
    by_key: rustc_hash::FxHashMap<u64, Vec<usize>>,
    /// The scope's later holders before it are read.
    read: usize,
    /// By find, the number below which no query is its first (`first_of`).
    passed: rustc_hash::FxHashMap<AskedFind, usize>,
    /// By the record's subject index, what `first_added` told.
    taken: rustc_hash::FxHashMap<u32, TakenQuery>,
}

/// Of the queries that the Seq-align id of a `-subject` record finds, the one that NCBI's scope takes
/// (`QueryHolders::first_added`).
#[derive(Debug, Default)]
struct TakenQuery {
    /// The queries that hold a key of the id, ascending, and whether the caller did not give one.
    held: Vec<usize>,
    gone: bool,
    /// Their handles, each added once, where the keys tell no query (`QueryFinds::first_added`).
    handles: crate::seqid::relation::KeptHandles,
    /// The query taken of `held`, which stays while they do.
    query: Option<usize>,
}

/// A find of a `-subject` record whose first query `QueryHolders::first_of` gives.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct AskedFind {
    /// The record's subject index.
    record: u32,
    /// As `RecordFound::own` and `Found::weak`.
    own: bool,
    weak: bool,
    /// Whether the first query is asked beside one that repeats the record (`SubjectFinds::twins`).
    twin: bool,
}

impl AskedFind {
    fn of(record: u32, find: crate::seqid::relation::RecordFound, twin: bool) -> Self {
        AskedFind {
            record,
            own: find.own,
            weak: find.found.weak(),
            twin,
        }
    }
}

impl QueryHolders {
    /// Reads the later holders of the scope `queries` among its numbers before `end` that are not
    /// read yet.
    fn read_to(&mut self, end: usize, queries: crate::seqid::relation::QueryFinds<'_>) {
        let later = queries.later_holders();
        let later =
            later.expect("the scope of a `-subject` search (`QueryScopes::with_subject_ids`)");
        while let Some(&(key, item)) = later.get(self.read).filter(|&&(_, item)| item < end) {
            self.read += 1;
            let holders = self.by_key.entry(key).or_default();
            if holders.last() != Some(&item) {
                holders.push(item);
            }
        }
    }

    /// What `test` gives of the first query of the find `asked`, by the keys `keys`: the first of
    /// the queries read before `end` that hold one of them for which it gives something. The
    /// answer of a query is the same at every batch from its own on, so the queries that gave
    /// nothing are not asked again.
    fn first_of<T>(
        &mut self,
        queries: crate::seqid::relation::QueryFinds<'_>,
        asked: AskedFind,
        keys: &[u64],
        end: usize,
        test: impl Fn(usize) -> Option<T>,
    ) -> Option<T> {
        let passed = self.passed.get(&asked).copied().unwrap_or(0);
        let mut held = self.holding(queries, keys, passed..end);
        let first = held.find_map(|item| Some((item, test(item)?)));
        drop(held);
        let (passed, first) = match first {
            Some((item, first)) => (item, Some(first)),
            None => (passed.max(end), None),
        };
        self.passed.insert(asked, passed);
        first
    }

    /// The queries read of the scope's numbers `numbers` that hold one of the keys `keys` in the scope
    /// `queries`, each once, ascending.
    fn holding<'s>(
        &'s self,
        queries: crate::seqid::relation::QueryFinds<'_>,
        keys: &[u64],
        numbers: std::ops::Range<usize>,
    ) -> impl Iterator<Item = usize> + 's {
        let mut firsts: Vec<usize> = (keys.iter())
            .filter_map(|&key| queries.first_holder(&[key]))
            .filter(|first| numbers.contains(first))
            .collect();
        firsts.sort_unstable_by(|first, other| other.cmp(first));
        let mut lists: Vec<&'s [usize]> = (keys.iter())
            .filter_map(|key| self.by_key.get(key))
            .map(|list| &list[list.partition_point(|&item| item < numbers.start)..])
            .collect();
        std::iter::from_fn(move || {
            let later = lists.iter().filter_map(|list| list.first());
            let next = later.chain(firsts.last()).min().copied();
            let next = next.filter(|&next| next < numbers.end)?;
            while firsts.last() == Some(&next) {
                firsts.pop();
            }
            for list in &mut lists {
                if list.first() == Some(&next) {
                    *list = &list[1..];
                }
            }
            Some(next)
        })
    }

    /// The query, by its number in the scope `queries` of the queries read, below `end`, that NCBI's
    /// scope takes of those that the Seq-align id of the `-subject` record `subject` (its subject
    /// index and ids) finds, by its keys (`QueryFinds::first_added`; `record` gives the ids of each).
    /// The keys tell the queries that the id can find, so no other is asked; `None` where the ids tell
    /// none, or where the caller does not give one of them.
    pub(crate) fn first_added<'r>(
        &mut self,
        queries: crate::seqid::relation::QueryFinds<'_>,
        (index, subject): (u32, &crate::report::db_subject::ParsedSubject),
        end: usize,
        record: &dyn Fn(usize) -> Option<crate::report::query_bioseq::QueryRecordRef<'r>>,
    ) -> Option<usize> {
        let id = subject.alignment_id();
        let keys = subject.reported_keys();
        let keys: Vec<u64> = keys.own.iter().chain(&keys.weak).copied().collect();
        let held: Vec<usize> = self.holding(queries, &keys, 0..end).collect();
        let taken = self.taken.entry(index).or_default();
        if !held.starts_with(&taken.held) {
            *taken = TakenQuery::default();
        }
        let new = &held[taken.held.len()..];
        if new.is_empty() {
            return taken.query;
        }
        let believed = |item: usize| record(item).and_then(|query| query.believed);
        taken.gone |= !new.iter().all(|&item| believed(item).is_some());
        let ids_of = &|item: usize| {
            believed(item)
                .map_or(&[][..], |query| &query.ids[..])
                .iter()
        };
        let from = |from: usize| {
            held[held.partition_point(|&item| item < from)..]
                .iter()
                .copied()
        };
        taken.query = match taken.gone {
            true => None,
            false => (taken.handles).first_added(queries, id, (from, end), ids_of),
        };
        taken.held = held;
        taken.query
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:629-652
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:474-482
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:532-545
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:482-512
/// A searched query whose ids repeat those of an earlier record of its scope (`Meets::Repeat`)
/// in a batch that NCBI searches. NCBI's scope finds the query's Bioseq by its id: the earlier
/// record (`first_input`), whose title, Seq-ids and length every report of the query shows
/// (`Query= q1 a`, outfmt 0's `Length=`, the XML family's definition, the id of its warnings,
/// the archive's Bioseq), and whose letters `SetupQueries_OMF` reads in the query's own interval
/// (`CBlastSeqVectorOM`). Where the interval passes that record's end (`past_end`,
/// `SetUpRead::PastFirst`) the read fails: NCBI posts `CSeqVector_CI: cannot locate segment at
/// <pos>` (`message`) as the query's warning, invalidates its contexts (which keep the length of
/// the interval) and goes on, so the batch's other queries are searched and this one reports no
/// hits; within that record's letters (`SetUpRead::InFirst`) the query is searched in them. NCBI
/// BLAST+ 2.17.0 (probe 1 of line RG-KB item 7b, probe 4 of item 7d): `>q1` of 30 letters then
/// `>q1` of 80 in one batch, exit 0, `Warning: [blastp] q1 a: CSeqVector_CI: cannot locate
/// segment at 30`; `>q1` of 80 letters then `>q1` of 30 other letters, the second searched in
/// the first's first 30 and shown as `Query= q1 a`, `Length=80`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct RepeatQuery {
    /// Where the read stops in the interval of a query read past its earlier record's end
    /// (`SetUpRead::PastFirst`); `None` for a query read within that record's letters.
    pub(crate) past_end: Option<usize>,
    /// The earlier record: its input record, numbered as the records were added to the scopes
    /// from the first (`QueryScopes::add_batch`: the run's input records, skipped ones too), and
    /// its letters (the whole record).
    pub(crate) first_input: usize,
    pub(crate) first_length: usize,
}

impl RepeatQuery {
    /// The query's warning where its read passes its earlier record's end, as `SetupQueries_OMF`
    /// posts it (`None` for a query read within that record's letters, which posts none).
    pub(crate) fn message(self) -> Option<String> {
        self.past_end
            .map(|pos| format!("{PAST_FIRST_MESSAGE} {pos}"))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:629-640
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2771-2791
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1041-1043
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:1023-1025
    /// The searched record `record` of the query as the program's set-up and reports meet it,
    /// whose earlier record is `first` (the input record, whole): the title, the Seq-ids and the
    /// defline of `first`, whose Bioseq NCBI's scope finds for the id (the archive's Bioseq of the
    /// query is `first`'s: its letters are kept for it, `archive_letters`), and its own interval's
    /// length of letters (`set_up_parts`). NCBI's set-up keeps the interval's length in the
    /// query's contexts (the batch's average query length of the linking cutoffs and its total
    /// length read them). The program writes the warning of a query read past its earlier record
    /// (`message`) where it would write that of a context without a Karlin-Altschul block, and
    /// outfmt 0's `Length=` of the earlier record (`first_length`). The lower-case runs stay the
    /// record's own (`set_up_source`).
    #[cold]
    #[inline(never)]
    pub(crate) fn set_up_view(
        self,
        record: &mut crate::blastinput::fasta_reader::FastaRecord,
        first: &crate::blastinput::fasta_reader::FastaRecord,
        nucleotide: bool,
    ) {
        let own_runs = record.archive_lowercase_runs();
        let first_letters = first.archive_letters();
        let own_letters = record.archive_letters();
        let apart = Apart::of(own_letters, first_letters, record.title == first.title);
        self.set_up_parts(
            &mut record.title,
            &mut record.sequence,
            (&first.title, first_letters),
            nucleotide,
        );
        Self::set_up_source(
            record.source.as_deref_mut(),
            first.source.as_deref(),
            first_letters,
            (own_runs, apart),
        );
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1102-1134 (the request's
    // `LCaseMask`: the reader's mask of the query's own record)
    /// The source of the query's record (`source`; `None`: the reader keeps none) as the earlier
    /// record's (`first`, whose whole letters are `first_letters`): its defline and its Seq-ids,
    /// and where the reader keeps the deflines (the archive's and the search strategy's Bioseqs,
    /// `ReaderConfig::with_defline`) its letters, which the archive's Bioseq of the query holds
    /// (`FastaRecord::archive_letters`, the scope's Bioseq for the id), with the lower-case runs
    /// of the query's own record (`own`, whole record: `RecordSource::own_runs`), which
    /// NCBI's reader masks for `-lcase_masking` (the archive's and the request's `LCaseMask`), and
    /// what the query's record had of the earlier one's (`Apart::of`). The
    /// one producer of these for every program's records.
    pub(crate) fn set_up_source(
        source: Option<&mut crate::blastinput::fasta_reader::RecordSource>,
        first: Option<&crate::blastinput::fasta_reader::RecordSource>,
        first_letters: &[u8],
        own: (Vec<(i32, i32)>, Apart),
    ) {
        Self::set_up_source_of(
            source,
            first.map(|first| (first.defline.as_slice(), first.believed.as_ref())),
            || std::borrow::Cow::Borrowed(first_letters),
            own,
        );
    }

    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:619-645
    /// `set_up_source` of an earlier record held as its source's `defline` and `believed` ids
    /// (`first`; `None`: it has none), whose whole letters `first_letters` makes, only where they
    /// are read (a record with a defline). The query keeps the Seq-ids of its own record
    /// (`RecordSource::set_own_ids`), whose best is the id of its Seq-loc whatever the scope holds
    /// (`FastaRecord::seq_loc_believed`). The earlier record's ids bring their mark of the Seq-hist
    /// alignment (`BelievedIds::hist`): the archive writes the earlier record's Bioseq for the
    /// query, with the alignment of a first word with a range that `-parse_deflines` read as its
    /// ids (NCBI BLAST+ 2.17.0 `blastn -parse_deflines -outfmt 11` of `>rq:10-40 t` and a later
    /// `>lcl|Query_1 x`: both Bioseqs of the archive are the first, Seq-hist included; row
    /// `db.pd.blastn.range.rep.11`, line RG-XT unit U11).
    #[cold]
    #[inline(never)]
    pub(crate) fn set_up_source_of<'l>(
        source: Option<&mut crate::blastinput::fasta_reader::RecordSource>,
        first: Option<(
            &[u8],
            Option<&std::sync::Arc<crate::blastinput::fasta_reader::believed::BelievedIds>>,
        )>,
        first_letters: impl FnOnce() -> std::borrow::Cow<'l, [u8]>,
        (own_runs, apart): (Vec<(i32, i32)>, Apart),
    ) {
        let (Some(source), Some((defline, believed))) = (source, first) else {
            return;
        };
        defline.clone_into(&mut source.defline);
        let own_ids = std::mem::replace(&mut source.believed, believed.cloned());
        source.set_own_ids(own_ids);
        source.mark_apart(apart);
        if !defline.is_empty() {
            source.set_repeat_uncut(first_letters().into_owned(), own_runs);
        }
    }

    /// `set_up_view` of a record held as its `title` and `letters` (BLASTX's and RPSTBLASTN's
    /// records, which have their own type), of the earlier record's title and whole letters
    /// (`first`): the title of `first`, and the interval's letters as NCBI's set-up reads them. A
    /// query read past its earlier record's end has none (its buffer stays zeros): a run of as
    /// many `X` (a protein query) or `N` (`nucleotide`), a context of which is invalid for every
    /// program as NCBI's invalidated one is (its Karlin-Altschul block fails: no positive score; no
    /// word of it enters the lookup table), leaving the set-up of the other queries NCBI's. A query
    /// read within its earlier record's letters has those, in the case of its own (the lower case
    /// of `-lcase_masking` is the reader's mask of the query's own record), and beyond that
    /// record's end, outside the searched interval of a `-query_loc` range, the filler.
    #[cold]
    #[inline(never)]
    pub(crate) fn set_up_parts(
        self,
        title: &mut Vec<u8>,
        letters: &mut [u8],
        (first_title, first_letters): (&[u8], &[u8]),
        nucleotide: bool,
    ) {
        first_title.clone_into(title);
        let filler = if nucleotide { b'N' } else { b'X' };
        if self.past_end.is_some() {
            letters.fill(filler);
            return;
        }
        for (letter, first) in letters.iter_mut().zip(
            first_letters
                .iter()
                .map(Some)
                .chain(std::iter::repeat(None)),
        ) {
            *letter = match first {
                Some(first) if letter.is_ascii_lowercase() => first.to_ascii_lowercase(),
                Some(first) => first.to_ascii_uppercase(),
                None => filler,
            };
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2392 (cited at
// `blast_xml::matrix::XmlMatrixFailure`)
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:713-719
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2393-2413
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:462-463 (a query's
// Seq-id: the best of its record's ids)
/// The Seq-ids of a run's searched queries as NCBI's XML family formatter (outfmt 5, 13 to 16)
/// meets them (`QueryScopes::xml_show`, `QueryScopes::xml_failing_query`). A query's Seq-id is the
/// best of its record's ids (`BelievedIds::best`), and two match as `CSeq_id::Match` finds them
/// (`seqid::defline_set::compare` gives `Sic::Yes`), whatever the scope holds: a record whose ids
/// are all an earlier record's (`Meets::Repeat`) may still be of another Seq-id
/// (`>emb|A1.1|ref|NP_1.1|` then `>ref|NP_1.1|`, review F2 of line RG-KB item 7), and two records
/// that the scope tells apart may match (`ref|NP_1.1|` and `ref|NP_1|`, `pdb|1ABC|A` and
/// `pdb|1ABC|`; line RG-KB item 7c).
///
/// - The label: NCBI shows the result of a query with the id, title and length of the first query
///   of the result's batch whose Seq-id matches the result's (`labels`: where that is an earlier
///   query).
/// - The held report (the XML2 and JSON documents of a `-subject` search): NCBI accumulates the
///   results whose Seq-id matches that of the held report's first result (`lead`), across
///   batches, into one report (`joins`); the first result of a Seq-id that does not match makes
///   the held report and leads the next. The run's first such result is NCBI's `F` (`second`,
///   `XmlMatrixFailure::SecondQueryOrEnd`).
///
/// Only the queries that match an earlier one are listed: a run whose Seq-ids all differ keeps
/// nothing per query, and compares a query's Seq-id with another only where the scope allows a
/// match (`Meets`, or another form of an earlier id, `QueryScope::add_other_form`; a query of a
/// batch with the lead of an earlier batch while the held report is that batch's). The run's, not
/// a batch's.
#[derive(Debug, Default)]
struct HeldIds {
    /// Once a batch added the run's first searched query: the first searched query of the held
    /// report of the last query noted, and its Seq-id (`None`: a query without ids of its own,
    /// whose local id no other query has).
    lead: Option<(usize, Option<crate::seqid::ParsedSeqId>)>,
    /// The run's first searched query whose Seq-id does not match the first's (NCBI's `F`).
    second: Option<usize>,
    /// The searched queries whose result joins the held report of the queries before it,
    /// ascending.
    joins: Vec<usize>,
    /// Each searched query whose result shows an earlier searched query of its batch, ascending.
    labels: Vec<Label>,
    /// The first searched query of each batch of several searched queries whose Seq-id matches
    /// that of the lead of the held report that the batch's last query's result is in
    /// (`QueryBatches::rounds_join`), ascending.
    rounds_joins: Vec<usize>,
}

/// A searched query whose result shows an earlier searched query of its batch (`HeldIds::labels`).
#[derive(Debug)]
struct Label {
    query: usize,
    /// The earlier query whose id, title and length the result shows.
    shown: usize,
}

/// The lead of the held report as the queries of a batch meet it (`HeldIds::note`): `None` while
/// it is the lead of an earlier batch (`HeldIds::lead`), then a query of the batch and its Seq-id,
/// borrowed from the batch's records (`HeldIds::lead` takes it at the batch's end).
type BatchLead<'r> = Option<(usize, Option<&'r crate::seqid::ParsedSeqId>)>;

impl HeldIds {
    /// Notes the searched query `query` with the Seq-id `id` (`None`: no ids of its own), which
    /// an earlier searched query of its batch may match where `candidate` (its ids meet the scope
    /// other than `Meets::New`, or `QueryScope::add_other_form`); `earlier` gives the Seq-ids of
    /// the searched queries of its batch before it from the first on that may match it, in order,
    /// that one being the run's query `from`. Whether it is the run's first.
    fn note<'r>(
        &mut self,
        lead: &mut BatchLead<'r>,
        query: usize,
        id: Option<&'r crate::seqid::ParsedSeqId>,
        candidate: bool,
        (from, earlier): (
            usize,
            impl Iterator<Item = Option<&'r crate::seqid::ParsedSeqId>>,
        ),
    ) -> bool {
        let matches = Self::matches;
        if candidate {
            if let Some(shown) = earlier
                .enumerate()
                .find_map(|(n, other)| matches(other, id).then_some(n))
            {
                let shown = from + shown;
                self.labels.push(Label { query, shown });
            }
        }
        let joins = match (&*lead, &self.lead) {
            (Some((_, lead_id)), _) => candidate && matches(*lead_id, id),
            (None, Some((_, lead_id))) => matches(lead_id.as_ref(), id),
            (None, None) => {
                *lead = Some((query, id));
                return true;
            }
        };
        if joins {
            self.joins.push(query);
        } else {
            self.second.get_or_insert(query);
            *lead = Some((query, id));
        }
        false
    }

    /// Whether two searched queries' Seq-ids (`None`: no ids of its own) match as NCBI's
    /// formatter compares them (`CSeq_id::Match`, `seqid::defline_set::compare` gives `Sic::Yes`):
    /// the one test of the labels, the joins and `rounds_joins`.
    fn matches(
        a: Option<&crate::seqid::ParsedSeqId>,
        b: Option<&crate::seqid::ParsedSeqId>,
    ) -> bool {
        a.zip(b).is_some_and(|(a, b)| {
            crate::seqid::defline_set::compare(a, b) == crate::seqid::defline_set::Sic::Yes
        })
    }

    /// Notes the end of the batch whose `searched` searched queries start at `batch_start`, of
    /// Seq-id `first` (`HeldIds::note`): the held report's lead as the batch's queries left it
    /// (`lead`, `None` where it is an earlier batch's) becomes the run's, and a batch of several
    /// searched queries whose first's Seq-id matches that lead's is noted in `rounds_joins`.
    fn end_batch(
        &mut self,
        lead: BatchLead<'_>,
        batch_start: usize,
        first: Option<&crate::seqid::ParsedSeqId>,
        searched: usize,
    ) {
        if let Some((query, id)) = lead {
            self.lead = Some((query, id.cloned()));
        }
        let joins = self
            .lead
            .as_ref()
            .is_some_and(|(_, lead_id)| Self::matches(lead_id.as_ref(), first));
        if searched > 1 && joins {
            self.rounds_joins.push(batch_start);
        }
    }

    /// Whether NCBI's run formats the batch of the searched queries that start at `batch_start`
    /// before its XML failure `failure`, or fails in it (`holds_first`: the batch holds the run's
    /// first searched query). NCBI then shows nothing that the letters of the batch's records with
    /// an earlier record's id decide, wherever they stand in the batch: its set-up reads each as
    /// its interval in the earlier record's letters (`refused_batch_error`), and none of their
    /// results reaches a report that NCBI writes, nor the failure's own output (its batches'
    /// reader messages and posts, the XML2 and JSON documents' start).
    ///
    /// - `FirstQuery`: the batch of the run's first searched query, whose first result fails.
    /// - `SecondQueryOrEnd`: every batch up to that of the run's first searched query of another
    ///   Seq-id (`second`, NCBI's `F`), or every batch where there is none (the run fails at its
    ///   end): a result before `F` is of the first query's Seq-id and accumulated with its held
    ///   report, `F`'s result makes that report and fails, a result after `F` in its batch is
    ///   formatted after the failure. NCBI BLAST+ 2.17.0 (review of line RG-KB item 7, probes
    ///   `short`, `equal`, `mixed`): `BATCH_SIZE=100 -subject -outfmt 15` with `>q1` of 257
    ///   letters, then `>q1` of 200 (or 257) other letters in a batch of its own, fails with
    ///   `unsupported score matrix`; where the later batch's set-up fails instead (probe `long_new`,
    ///   the repeat longer than the first `q1` and alone in its batch: `CSeqVector_CI: cannot
    ///   locate segment at 200`, blast_setup_cxx.cpp:632-652), so does LOSAT's
    ///   (`refused_batch_error`).
    fn reaches(&self, failure: XmlMatrixFailure, holds_first: bool, batch_start: usize) -> bool {
        match failure {
            XmlMatrixFailure::FirstQuery => holds_first,
            XmlMatrixFailure::SecondQueryOrEnd => {
                self.second.is_none_or(|second| second >= batch_start)
            }
        }
    }
}

/// Where a run's BLAST XML family formats fail for a matrix name that NCBI's XML does not know
/// (`XmlMatrixFailure`): the run's searched query (0-based, in the run's order) in whose batch NCBI
/// fails as it formats it, or the run's end. Only the scopes' owner makes it
/// (`QueryScopes::xml_failing_query`), so every consumer reads the query of the one rule.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct XmlFailingQuery {
    /// `None`: a held report that only the run's end makes.
    query: Option<usize>,
}

impl XmlFailingQuery {
    /// The failing query; `None` for a held report that only the run's end makes.
    pub(crate) fn query(self) -> Option<usize> {
        self.query
    }

    /// Whether NCBI fails while it formats the batch of the run's searched queries `batch`.
    pub(crate) fn fails_in(self, batch: std::ops::Range<usize>) -> bool {
        self.query.is_some_and(|query| batch.contains(&query))
    }

    /// Whether NCBI fails at the end of a run whose batches searched `searched` queries and ended
    /// without an error: its epilog makes the held report, of queries of one Seq-id.
    pub(crate) fn fails_at_end(self, searched: usize) -> bool {
        searched > 0 && self.query.is_none_or(|query| query >= searched)
    }
}

/// How NCBI's XML family formatter (outfmt 5, 13 to 16) shows the result of a searched query, as
/// the one owner of the rule decides it for every program (`QueryScopes::xml_show`, `HeldIds`;
/// the default without `-parse_deflines`, whose queries' local ids are their own).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct XmlShow {
    /// The earlier searched query of the result's batch whose id, title and length the result
    /// shows (the run's number; the call's with `QueryScopesFrom::xml_show`); `None`: its own,
    /// or the query of `before`.
    pub(crate) label: Option<usize>,
    /// With `QueryScopesFrom::xml_show`, the label where it stands before the call's first query
    /// (the run's number): a call of psiblast's rounds searches and reports one query of a
    /// deltablast batch (`psi_round`), whose label may be an earlier query of the batch, which
    /// the call reads from the run's searched queries (`blast_xml::BlastpXml::run_queries`).
    pub(crate) before: Option<usize>,
    /// Whether the result joins the held report of the queries before it where the XML2 and JSON
    /// documents hold their reports (`blast_xml::XmlQuery::joins_held`).
    pub(crate) joins_held: bool,
}

/// How NCBI's set-up of a refused batch reads one of the batch's records (`ScopeRefusal`), where
/// LOSAT follows it (`QueryScopes::add_batch_records`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SetUpRead {
    /// A record that a `-query_loc` range skips: NCBI's reader drops it from the batch, so it is
    /// never set up, searched or formatted.
    Skipped,
    /// A searched record whose interval has 0 letters (an empty record, or `-query_loc` starting
    /// at the record's length): `SetupQueries_OMF` posts `Sequence contains no data` and
    /// invalidates its contexts.
    Empty,
    /// A searched record first in the scope with its ids: its own letters (`has_context`: its
    /// interval length is at least one initial context, 3 bases in translated-query programs).
    Own { has_context: bool },
    /// A searched record whose ids find one earlier record (`Meets::Repeat`) with at least the
    /// end of its searched interval: its interval in that record's letters (`has_context`: its
    /// interval length is at least one initial context). `first`: the earlier record (its number
    /// in the scope) and its length.
    InFirst {
        has_context: bool,
        first: (usize, usize),
    },
    /// Such a record whose searched interval passes the earlier record's end: the read stops at
    /// `pos` in the `CSeqVector` (`0` on `-strand minus`, else `first.saturating_sub(from)`), and
    /// `SetupQueries_OMF` posts `CSeqVector_CI: cannot locate segment at <pos>` and invalidates
    /// its contexts. `first`: the earlier record (its number in the scope) and its length.
    PastFirst { pos: usize, first: (usize, usize) },
}

/// What NCBI's set-up of a batch reads of each of its records (`read`): the search's `-query_loc`
/// range, the strand it reads, and the letters of the shortest interval with an initial context.
#[derive(Clone, Copy, Debug)]
struct SetUpReading {
    /// The `-query_loc` range of the search (`QueryScopes::with_query_range`), by which NCBI cuts
    /// each searched record's `CSeq_loc` interval (`x_FastaToSeqLoc`).
    query_range: Option<crate::blastinput::seq_range::SequenceRange>,
    /// The strand of a nucleotide query that the search reads (`QueryScopes::with_strand`): on
    /// `-strand minus` NCBI's `CSeqMap_CI::x_Push` reads from the interval's upper end.
    strand: crate::algorithm::blastn::args::QueryStrand,
    /// One letter, or one codon in the programs that translate the query (`s_QueryInfo_SetContext`
    /// gives a shorter frame no letters).
    min_context_len: usize,
}

impl SetUpReading {
    /// The reading of a search of `program` without `-query_loc`, on both strands.
    fn of_program(program: &str) -> Self {
        Self {
            query_range: None,
            strand: crate::algorithm::blastn::args::QueryStrand::Both,
            min_context_len: if matches!(program, "BLASTX" | "TBLASTX" | "RPSTBLASTN") {
                3
            } else {
                1
            },
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:433-460
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:175-255
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:485-652
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:482-512
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:567-577
    // NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:483-507
    // NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:695-718
    /// How NCBI's set-up reads a record of `length` letters whose ids meet the scope as `meets`
    /// (`Meets::New` for one without ids of its own) and that is searched (`is_searched`: not
    /// skipped by a `-query_loc` range): its interval of the record (`x_FastaToSeqLoc`), read in the
    /// record's own letters or in its earlier record's (`CBlastSeqVectorOM`). `None` for a record
    /// that LOSAT does not follow there (`Meets::Other`, or a repeat whose ids find two earlier
    /// records).
    fn read(self, meets: Meets, length: usize, is_searched: bool) -> Option<SetUpRead> {
        use crate::blastinput::seq_range::{record_interval, RecordInterval};
        if !is_searched {
            return Some(SetUpRead::Skipped);
        }
        let (from, end) = match self
            .query_range
            .map(|range| record_interval(&range, length))
        {
            None => (0, length),
            Some(RecordInterval::Letters { from, to }) => (from, to + 1),
            Some(RecordInterval::Empty | RecordInterval::PastEnd) => (length, length),
        };
        let has_context = end.saturating_sub(from) >= self.min_context_len;
        match meets {
            _ if end <= from => Some(SetUpRead::Empty),
            Meets::New => Some(SetUpRead::Own { has_context }),
            Meets::Repeat { first: Some(first) } if end <= first.1 => {
                Some(SetUpRead::InFirst { has_context, first })
            }
            Meets::Repeat { first: Some(first) } => Some(SetUpRead::PastFirst {
                pos: match self.strand {
                    crate::algorithm::blastn::args::QueryStrand::Minus => 0,
                    _ => first.1.saturating_sub(from),
                },
                first,
            }),
            Meets::Repeat { first: None } | Meets::Other => None,
        }
    }

    /// The reads of `records`, records that are first in the scope with their ids or have none of
    /// their own (`read` with `Meets::New`).
    fn of_new_records<R>(
        self,
        records: impl Iterator<Item = (R, usize, bool)>,
    ) -> impl Iterator<Item = SetUpRead> {
        records.map(move |(_, length, is_searched)| {
            self.read(Meets::New, length, is_searched)
                .expect("a new record is followed")
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:176-230
// NCBI reference (598d8ae6): c++/src/algo/blast/api/dust_filter.cpp:164-189
// NCBI reference (598d8ae6): c++/src/algo/blast/api/repeats_filter_cxx.cpp:307-373
/// The filtering that reads a batch's letters before its records are set up
/// (`CBlastQuerySourceOM::x_CalculateMasks`, BLASTN only): DUST, then repeat filtering
/// (`-filtering_db`), then WindowMasker. Each record's set-up asks for the batch's masks
/// (`s_GetRestrictedBlastSeqLocs`), and the masks are made for every record of the batch at once,
/// until a making of them passes, so where it fails every searched record of the batch gets that
/// failure as its message, and none has a valid context. DUST and WindowMasker read the records in
/// the batch's order and fail at the first whose interval passes its earlier record's end
/// (`SetUpRead::PastFirst`). Repeat filtering searches the batch's records in a search of its own
/// without DUST (`Blast_FindRepeatFilterLoc`), whose set-up fails where the batch's would without
/// filtering, with the text of that failure (NCBI BLAST+ 2.17.0, probes 1 and 2 of line RG-KB item
/// 7b: `blastn` with two such records in a batch, `CSeqVector_CI: cannot locate segment at 90`
/// twice with DUST or WindowMasker, at 90 and at 135 with `-dust no`, and that pair of messages as
/// the message of each record with `-dust no -filtering_db`; probe 3 `blastn.sub.pfE.fd.f6`: with
/// DUST and `-filtering_db`, a batch whose searched records are all empty passes DUST and fails
/// the repeat search, `Warning: Warning: Sequence contains no data  ` for each).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum QueryMasks {
    /// No filtering reads the letters (`-dust no` without repeat or WindowMasker filtering; every
    /// program but BLASTN).
    #[default]
    None,
    /// DUST (`-dust`, on by default), or WindowMasker without DUST and repeat filtering: the first
    /// mask made reads the records in the batch's order; where it passes, the repeat search
    /// follows (`then_repeats`: DUST with `-filtering_db`).
    Reads { then_repeats: bool },
    /// Repeat filtering without DUST: its search's set-up of the batch.
    Repeats,
}

impl QueryMasks {
    /// BLASTN's filtering of the query letters: DUST (`dust`), repeat filtering (`repeats`) or
    /// WindowMasker (`window_masker`; NCBI's arguments take at most one of these two).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:460-466
    pub(crate) fn of_blastn(dust: bool, repeats: bool, window_masker: bool) -> Self {
        match (dust, repeats, window_masker) {
            (true, then_repeats, _) => Self::Reads { then_repeats },
            (false, false, true) => Self::Reads {
                then_repeats: false,
            },
            (false, true, _) => Self::Repeats,
            (false, false, false) => Self::None,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:518-652
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:65-80
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1013-1025
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:535-560
/// NCBI's `SetupQueries_OMF` of a refused batch whose searched records it reads as `reads`, with
/// the batch's filtering `masks`: each record whose read throws gets the exception's text as its
/// message and its contexts are invalid (`s_InvalidateQueryContexts`; a record past its earlier
/// record's end: `CSeqVector_CI: cannot locate segment at <pos>`; one without letters: `Sequence
/// contains no data`); a context of no letters is invalid too (a translated query below one codon,
/// `s_QueryInfo_SetContext`). Where no context is valid and a record has a message, NCBI throws
/// the messages of the batch (`report::query_warnings::push_search_message`) with exit 3, before
/// the batch's `BLAST_MainSetUp` and the subjects' checks: that error, `None` where a context stays
/// valid and the set-up goes on (`refused_batch_error`).
#[cold]
#[inline(never)]
fn setup_queries_failure(
    reads: &[SetUpRead],
    masks: QueryMasks,
) -> Option<crate::cli::NativeError> {
    use crate::ncbi_exception::Severity;
    use crate::report::query_warnings::{each_query_error, push_search_message};
    let searched = || reads.iter().filter(|&&read| read != SetUpRead::Skipped);
    let searched_count = searched().count();
    let past_first = searched().find_map(|&read| match read {
        SetUpRead::PastFirst { pos, .. } => Some(pos),
        _ => None,
    });
    // The set-up without filtering: each record's own message, where no context is valid.
    let own_messages = || -> Option<Vec<u8>> {
        if searched().any(|&read| {
            matches!(
                read,
                SetUpRead::Own { has_context: true }
                    | SetUpRead::InFirst {
                        has_context: true,
                        ..
                    }
            )
        }) {
            return None;
        }
        let mut messages = Vec::new();
        for &read in searched() {
            match read {
                SetUpRead::Empty => push_search_message(
                    &mut messages,
                    Severity::Warning,
                    NO_DATA_MESSAGE.as_bytes(),
                ),
                SetUpRead::PastFirst { pos, .. } => push_search_message(
                    &mut messages,
                    Severity::Warning,
                    format!("{PAST_FIRST_MESSAGE} {pos}").as_bytes(),
                ),
                SetUpRead::Skipped | SetUpRead::Own { .. } | SetUpRead::InFirst { .. } => {}
            }
        }
        (!messages.is_empty()).then_some(messages)
    };
    // The repeat search's set-up of the batch throws its messages (`CBlastException`), which each
    // searched record's set-up posts.
    let repeats = || own_messages().map(|messages| each_query_error(&messages, searched_count));
    let own =
        || own_messages().map(|messages| crate::blastinput::app::engine_native_error(&messages));
    match masks {
        QueryMasks::None => own(),
        QueryMasks::Reads { then_repeats } => past_first
            .map(|pos| {
                each_query_error(
                    format!("{PAST_FIRST_MESSAGE} {pos}").as_bytes(),
                    searched_count,
                )
            })
            .or_else(|| if then_repeats { repeats() } else { own() }),
        QueryMasks::Repeats => repeats(),
    }
}

/// NCBI's view of the input records `records` of the batches added (`scopes`; `ordinal`: the input
/// record of a searched query), where a searched query repeats an earlier record's ids in a batch
/// that NCBI searches: that query's record as NCBI's set-up and reports hold it
/// (`RepeatQuery::set_up_view` of its whole record, so that a `-query_loc` cut of it is too).
/// `None` where no query does: a run without such a batch copies nothing. The program searches and
/// reports the views in place of the records it read (the batches, which the records decided,
/// stay).
pub(crate) fn repeat_views(
    scopes: Option<&QueryScopes>,
    records: &[FastaRecord],
    ordinal: impl Fn(usize) -> usize,
    nucleotide: bool,
) -> Option<Vec<FastaRecord>> {
    let scopes = scopes?;
    if scopes.views_applied || scopes.repeats.is_empty() {
        return None;
    }
    let repeats = &scopes.repeats;
    let mut views = records.to_vec();
    for &(query, repeat) in repeats {
        let (Some(first), Some(view)) = (
            records.get(repeat.first_input),
            views.get_mut(ordinal(query)),
        ) else {
            continue;
        };
        repeat.set_up_view(view, first, nucleotide);
    }
    Some(views)
}

/// `repeat_views` where the program adds the views batch by batch: the repeats of the searched
/// queries `queries` set up in `views` (by searched query: a copy of the searched records
/// `searched`, made at the first batch with a repeat), each from its own input record of
/// `records` (`ordinal`: the input record of a searched query) and its earlier record, and cut
/// again to its interval with `-query_loc` (`range`). A run without a repeat copies nothing, and
/// one with repeats copies its searched records once (finding A-F3 of review rv1 of line RG-KB
/// item 7d: a copy of every record at each batch with a repeat before).
pub(crate) fn add_repeat_views(
    views: &mut Option<Vec<FastaRecord>>,
    scopes: Option<&QueryScopes>,
    (records, searched): (&[FastaRecord], &[FastaRecord]),
    ordinal: impl Fn(usize) -> usize,
    range: Option<&crate::blastinput::seq_range::SequenceRange>,
    (queries, nucleotide): (std::ops::Range<usize>, bool),
) {
    if scopes.is_some_and(QueryScopes::views_applied) {
        return;
    }
    let repeats = QueryScopes::repeats_in(scopes, queries);
    if repeats.is_empty() {
        return;
    }
    let views = views.get_or_insert_with(|| searched.to_vec());
    for &(query, repeat) in repeats {
        let (Some(first), Some(record), Some(view)) = (
            records.get(repeat.first_input),
            records.get(ordinal(query)),
            views.get_mut(query),
        ) else {
            continue;
        };
        let mut whole = record.clone();
        repeat.set_up_view(&mut whole, first, nucleotide);
        let cut = match range {
            Some(range) => {
                crate::blastinput::seq_range::cut_queries(std::slice::from_ref(&whole), range)
                    .records
                    .pop()
            }
            None => Some(whole),
        };
        if let Some(cut) = cut {
            *view = cut;
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:157-163 (cited at
// `BatchCount`)
/// `input` with the length that NCBI's reader counts for each searched query that repeats an
/// earlier record's ids in a batch that NCBI searches (`RepeatQuery`): the earlier record's
/// letters (`BatchCount`), so that every cut of the batches after the reading (`QueryInput::batches`)
/// is the reader's: the repeat fills its batch as the reader filled it, where its own letters
/// would not (line RG-KB item 7d: BATCH_SIZE=30, a `q1` of 30 letters, a `q1` of 20 and a `q2`
/// read as three batches, not as two). The records' letters, the placements and the skipped
/// records stay.
pub(crate) fn repeat_counted_input(
    scopes: Option<&QueryScopes>,
    mut input: crate::blastinput::seq_range::QueryInput,
) -> crate::blastinput::seq_range::QueryInput {
    let Some(scopes) = scopes else {
        return input;
    };
    for &(query, repeat) in &scopes.repeats {
        let record = input.ordinal(query);
        if let Some(counted) = input.input_lengths.get_mut(record) {
            *counted = repeat.first_length;
        }
    }
    input
}

/// Whether NCBI's search of `program` goes on past the repeats `repeats` of a batch whose set-up
/// keeps a valid context (`QueryScopes::add_batch_records`), so that LOSAT searches the batch as
/// NCBI does (`RepeatQuery`). PSIBLAST's batches hold one query each, so its repeats are of an
/// earlier batch and only a scope that spans the run (`-subject`, outfmt 5) meets them: NCBI BLAST+
/// 2.17.0 searches a query read within its earlier record's letters there, and crashes (SIGSEGV)
/// where one reads past their end (probe 4 of line RG-KB item 7d), whose batch stays refused.
/// DELTABLAST goes on to its PSSM engine, which fails a batch at its first query read past its
/// earlier record's end (`read_deltablast_query_batches`).
fn follows_repeats(program: &str, repeats: &[(usize, RepeatQuery)]) -> bool {
    match program {
        "PSIBLAST" => repeats.iter().all(|(_, repeat)| repeat.past_end.is_none()),
        _ => true,
    }
}

/// The searched queries of a batch read as `reads` (by record of the batch; the first searched is
/// the run's `first_searched`, the scope's first record the input record `scope_input`) whose ids
/// repeat an earlier record's (`RepeatQuery`: read past that record's end or within its letters);
/// `None` where there is none.
#[cold]
#[inline(never)]
fn repeat_queries(
    reads: &[SetUpRead],
    first_searched: usize,
    scope_input: usize,
) -> Option<Vec<(usize, RepeatQuery)>> {
    let repeats: Vec<(usize, RepeatQuery)> = reads
        .iter()
        .filter(|&&read| read != SetUpRead::Skipped)
        .enumerate()
        .filter_map(|(searched, &read)| {
            let (past_end, (record, letters)) = match read {
                SetUpRead::PastFirst { pos, first } => (Some(pos), first),
                SetUpRead::InFirst { first, .. } => (None, first),
                _ => return None,
            };
            Some((
                first_searched + searched,
                RepeatQuery {
                    past_end,
                    first_input: scope_input + record,
                    first_length: letters,
                },
            ))
        })
        .collect();
    (!repeats.is_empty()).then_some(repeats)
}

/// LOSAT's refusal of a query record with the id of another query record of its scope
/// (`QueryScope::add`), with how NCBI's set-up of the refused record's batch (NCBI's batch,
/// `BatchCount`) reads each of the batch's records. The run stops at that batch in one form in
/// every program, the command line's and the library's (line WQA D10 rounds 5 and 6, 2026-11-20;
/// `refused_batch_error`).
#[derive(Clone, Debug)]
pub(crate) struct ScopeRefusal {
    message: String,
    /// By record of the batch, as `QueryScopes::add_batch_records` took them: how NCBI's set-up of
    /// the batch reads it (`SetUpRead`), where LOSAT can follow NCBI's set-up of every searched
    /// record of the batch; `None` otherwise.
    reads: Option<Vec<SetUpRead>>,
    /// NCBI's `SetupQueries_OMF` failure (`CSeqVector_CI: cannot locate segment at ...` and
    /// `Sequence contains no data` in batch order, exit 3) where every searched record of the
    /// batch lacks a valid initial context after `SetupQueries_OMF` and at least one posted a
    /// message (`setup_queries_error`; `None` for PSIBLAST and DELTABLAST).
    setup_failure: Option<crate::cli::NativeError>,
    /// Whether NCBI's run formats the batch before its XML failure for the run's matrix name, or
    /// fails in it (`QueryScopes::with_xml_matrix_failure`, `HeldIds::reaches`): where the batch's
    /// set-up passes, NCBI has then shown nothing that the letters of the batch's repeated records
    /// decide, the refusal gives way to the failure (`refused_batch_error`), and the reading goes
    /// on past the batch (`read_query_batches`). Always `false` when `setup_failure` is
    /// set, because NCBI stops at this batch before reaching any later batch.
    xml_takes: bool,
    /// The batch's searched queries that repeat an earlier record's ids (`RepeatQuery`, by the
    /// run's searched-query number), where LOSAT follows NCBI's set-up of every searched record of
    /// the batch and each refusal of the batch is of such a repeat (`None` otherwise; `repeats`).
    repeats: Option<Vec<(usize, RepeatQuery)>>,
}

impl std::fmt::Display for ScopeRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for ScopeRefusal {}

impl ScopeRefusal {
    /// The refusal that the error `error` is, if it is one.
    pub(crate) fn of(error: &anyhow::Error) -> Option<&ScopeRefusal> {
        error.downcast_ref::<ScopeRefusal>()
    }

    /// The records of the batch that NCBI's set-up reads with their own letters (`SetUpRead::Own`),
    /// by record of the batch, where there is one; `None` otherwise.
    pub(crate) fn setup_records(&self) -> Option<Vec<bool>> {
        self.records_matching(|read| matches!(read, SetUpRead::Own { .. }))
    }

    /// The records of the batch whose `SetUpRead` satisfies `pred`, by record of the batch, where
    /// at least one does and LOSAT follows the set-up of the batch's records.
    fn records_matching(&self, pred: impl Fn(SetUpRead) -> bool) -> Option<Vec<bool>> {
        let reads = self.reads.as_deref()?;
        reads
            .iter()
            .any(|&each| pred(each))
            .then(|| reads.iter().map(|&each| pred(each)).collect())
    }

    /// NCBI's `SetupQueries_OMF` engine error (exit 3) for this batch, when every searched record
    /// fails `SetupQueries_OMF` or has zero-length initial contexts and at least one posts a
    /// warning (`CSeqVector_CI: cannot locate segment at ...` / `Sequence contains no data`).
    pub(crate) fn setup_queries_error(&self) -> Option<anyhow::Error> {
        self.setup_failure.clone().map(Into::into)
    }

    /// Whether the run's XML failure for its matrix name may take the refusal (`xml_takes`): the
    /// readers read on past its batch, whose set-up then decides (`refused_batch_error`).
    pub(crate) fn xml_takes(&self) -> bool {
        self.xml_takes
    }

    /// The batch's repeats (`RepeatQuery`, by the run's searched-query number) where LOSAT follows
    /// NCBI's set-up of every searched record of the batch and each of its refusals is of a repeat;
    /// `None` otherwise. NCBI's request of the batch (`-export_search_strategy`: `SaveSearchStrategy`,
    /// before `CLocalBlast` sets the batch up) holds each as NCBI's scope finds it
    /// (`RepeatQuery::set_up_view`), also where the set-up then fails (`setup_queries_error`): the
    /// program writes that request with their views before the batch's stop (`refused_batch_error`).
    pub(crate) fn repeats(&self) -> Option<&[(usize, RepeatQuery)]> {
        self.repeats.as_deref()
    }

    /// Whether the error `error` is a refusal that keeps its batch's repeats (`repeats`): NCBI's
    /// set-up of the batch fails after its `-export_search_strategy` request, which holds them.
    pub(crate) fn keeps_repeats(error: &anyhow::Error) -> bool {
        Self::of(error).is_some_and(|refusal| refusal.repeats().is_some())
    }

    /// The batch's repeats and the number of its searched queries where NCBI's set-up of the batch
    /// fails (`setup_queries_error`) after its request, which holds the views of the repeats
    /// (`repeats`); `None` for every other refusal, which comes before the request
    /// (`refused_batch_error`).
    fn viewed_failure(&self) -> Option<(&[(usize, RepeatQuery)], usize)> {
        self.setup_failure.as_ref()?;
        let searched = self
            .reads
            .as_ref()?
            .iter()
            .filter(|read| !matches!(read, SetUpRead::Skipped))
            .count();
        Some((self.repeats.as_deref()?, searched))
    }
}

/// What NCBI's set-up of a refused batch does (`refused_batch_error`), as the program follows it
/// from the records of the batch that it is given.
#[derive(Debug)]
pub(crate) enum BatchSetUp {
    /// The set-up fails for the subjects, with NCBI's error (`cli::NativeError`) or LOSAT's.
    Fails(anyhow::Error),
    /// The set-up passes with a valid context: NCBI searches the batch.
    Searched,
    /// None of the given records has a valid Karlin-Altschul context (such as all `X` or `N`
    /// letters, or fewer than one codon in a translated query), and the batch is not split into
    /// chunks; `subjects_pass` is whether the run's subjects themselves pass set-up (so neither
    /// NCBI nor LOSAT fails on the subjects whether or not a repeat's slice has a valid context).
    NoValidContext { subjects_pass: bool },
    /// A set-up that LOSAT does not follow (a batch that NCBI splits into chunks, RPS-BLAST's
    /// database files, psiblast).
    Unknown,
}

impl From<Option<anyhow::Error>> for BatchSetUp {
    /// The set-up of a program that tells only its failure: `Unknown` where it passes.
    fn from(error: Option<anyhow::Error>) -> Self {
        error.map_or(Self::Unknown, Self::Fails)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:259-276 (each program's batch loop)
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:485-652 (`SetupQueries_OMF`)
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:969-980 (`BLAST_GapAlignSetUp`)
/// The stop of a query batch that LOSAT refuses for two queries of one scope with one id
/// (`refusal`), in NCBI's order of the batch (line WQA D10 round 5, 2026-11-20; review 3 of D10,
/// M1); `Ok` where the batch is searched as NCBI searches it, its refusal given way to the run's
/// XML failure. The caller has written the reports of the batches before and the batch's reader
/// messages, and acted on the batch's checks before its set-up that read no query letters (NCBI's:
/// the environment of the query splitter, a batch of queries without letters, BLASTN's
/// WindowMasker file, TBLASTX's matrix name).
///
/// - Where NCBI's `SetupQueries_OMF` leaves no valid initial context and posts at least one
///   message (`ScopeRefusal::setup_queries_error`: searched records all `PastFirst`, empty, or
///   below one codon in translated queries), NCBI stops with that `CBlastException::eSetup` error
///   (exit 3, `Warning: CSeqVector_CI: cannot locate segment at <pos> ` / `Warning: Sequence
///   contains no data ` in batch order), before `BLAST_MainSetUp` and subject checks (line RG-KB
///   item 7b). With `-export_search_strategy` (`export`) NCBI writes the batch's request first
///   (`SaveSearchStrategy`), with the views of its repeats (`ScopeRefusal::repeats`), which the
///   program writes before this stop (`QueryScopes::view_failing_batch`; line RG-KB item 7d).
/// - Else, with `-export_search_strategy`, the refusal comes before the batch's request: NCBI's
///   request holds the letters of the earlier record for the repeated id, which LOSAT does not
///   view in such a batch, so no request of the batch is written (with one batch, the file stays
///   empty).
/// - Else NCBI sets the batch up (`BLAST_MainSetUp`, which reads the query letters, then
///   `BLAST_GapAlignSetUp`) and fails it where the set-up fails for its subjects: the average
///   subject length against `-searchsp` or `OLD_FSC`, the hit-saving parameters, the first read of
///   a database. Those errors are the run's, the same for every batch with a valid context, and a
///   batch without one is not searched (`CheckInternalData`), its warnings written: where the
///   records that NCBI's set-up of the batch reads with their own letters
///   (`ScopeRefusal::setup_records`: those first in the scope with their ids, where LOSAT can
///   follow NCBI's set-up of every record of the batch) have a valid context, NCBI's set-up of the
///   batch has one too and fails with that error, whatever the repeated records' letters, and the
///   failed batch's warnings are not written. `setup` is the program's set-up of those records (by
///   record of the batch, `BatchSetUp`).
/// - Else, where that set-up passes with a valid context (or finds no valid context while the
///   run's subjects themselves pass set-up, `NoValidContext { subjects_pass: true }`: line RG-KB
///   item 7b, review 2 B2) and the run's BLAST XML family formats fail for its matrix name where
///   NCBI has shown nothing that the repeated records' letters decide (`ScopeRefusal::xml_takes`),
///   NCBI does not fail the batch (suppressing query warnings in XML) and fails as it formats: the
///   batch proceeds (`Ok`), and the program's formats give the failure
///   (`blast_xml::matrix::XmlMatrixFailure`; NCBI BLAST+ 2.17.0, probe 2 of line RG-KB item 7:
///   `-parse_deflines -matrix blosum62` with two queries of one id in the first batch, exit 3 and
///   `BLAST engine error: unsupported score matrix` as without the repeat).
/// - Else, in a batch without such records whose refusal the XML failure takes, `setup` is the
///   program's set-up of the repeats that NCBI reads within their earlier records' letters
///   (`SetUpRead::InFirst`), with their own letters: NCBI's contexts of them have those lengths,
///   only their letters differ. Where that set-up passes (`Searched`, or
///   `NoValidContext { subjects_pass: true }`, review 2 B1), the run's subjects pass their checks,
///   so NCBI's set-up of the batch gives no error regardless of whether the earlier records'
///   letters have a valid context, and nothing of the batch is written before the failure: `Ok`
///   (review F1 of line RG-KB item 7: `>q1` of 257 letters, then `>q1` of 200 in a later batch,
///   `-subject -outfmt 15`). Where it does not, NCBI's result would depend on the Karlin-Altschul
///   parameters of the earlier records' letters (a context of theirs makes the subjects' error
///   come, none leaves the batch unsearched): the refusal.
/// - Else the refusal, before the batch's search.
pub(crate) fn refused_batch_error(
    refusal: anyhow::Error,
    export: bool,
    setup: impl FnOnce(&[bool]) -> BatchSetUp,
) -> anyhow::Result<()> {
    let Some(scope_refusal) = ScopeRefusal::of(&refusal) else {
        return Err(refusal);
    };
    match scope_refusal.setup_queries_error() {
        Some(error) if !export || scope_refusal.viewed_failure().is_some() => return Err(error),
        _ if export => return Err(refusal),
        _ => {}
    }
    let xml_takes = scope_refusal.xml_takes;
    if let Some(own) = scope_refusal.setup_records() {
        return match setup(&own) {
            BatchSetUp::Fails(error) if error.is::<crate::cli::NativeError>() => Err(error),
            BatchSetUp::Searched
            | BatchSetUp::NoValidContext {
                subjects_pass: true,
            } if xml_takes => Ok(()),
            _ => Err(refusal),
        };
    }
    match scope_refusal
        .records_matching(|read| matches!(read, SetUpRead::InFirst { .. }))
        .filter(|_| xml_takes)
        .map(|repeats| setup(&repeats))
    {
        Some(
            BatchSetUp::Searched
            | BatchSetUp::NoValidContext {
                subjects_pass: true,
            },
        ) => Ok(()),
        _ => Err(refusal),
    }
}

/// What a call of `api::run_batches`, which searches one batch of the run, takes of the batches
/// before: the refusal of its batch (`refusal`), or the repeats of its queries where one is of an
/// earlier batch's record (`repeats`; their views are already set on the batch's records), and
/// under `-query_loc` the run's ids (`shown`).
#[derive(Clone, Debug, Default)]
pub(crate) struct BatchScope {
    pub(crate) refusal: Option<ScopeRefusal>,
    pub(crate) repeats: Vec<(usize, RepeatQuery)>,
    pub(crate) shown: Option<std::sync::Arc<ShownIds>>,
}

/// LOSAT's refusal of a batch that brings ids which NCBI shows another way into a run that wrote a
/// find (`QueryScopes::add_batch_records`, `ShownIds`).
#[derive(Clone, Debug)]
pub(crate) struct ShownRefusal {
    text: String,
    verdict: ShownVerdict,
}

impl ShownRefusal {
    /// The result `added` of a batch's add without this refusal, and this refusal, which a caller of
    /// several formats gives to each that it is of (`report::query_bioseq::refuse_shown_batch`).
    pub(crate) fn split(added: anyhow::Result<()>) -> (anyhow::Result<()>, Option<Self>) {
        match added.map_err(anyhow::Error::downcast) {
            Ok(()) => (Ok(()), None),
            Err(Ok(refusal)) => (Ok(()), Some(refusal)),
            Err(Err(error)) => (Err(error), None),
        }
    }

    /// Whether it is of the format of `writer`.
    pub(crate) fn made_by(&self, writer: &crate::report::query_bioseq::FoundWriter<'_>) -> bool {
        self.verdict.refuses(writer)
    }
}

impl std::fmt::Display for ShownRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.text)
    }
}

impl std::error::Error for ShownRefusal {}

impl QueryScopes {
    /// No scope yet: the batches add theirs (`add_batch`).
    pub(crate) fn new(span: QueryScopeSpan, program: &'static str) -> Self {
        Self {
            span,
            program,
            name: program,
            finished: Vec::new(),
            adding: QueryScope::default(),
            starts: Vec::new(),
            batch_keys: None,
            batch_starts: Vec::new(),
            tells_batches: false,
            numbered: true,
            skips: false,
            only_skipped: Default::default(),
            whole_run: None,
            read_ahead: false,
            views_applied: false,
            added: 0,
            refusals_ahead: Default::default(),
            xml_matrix: None,
            reading: SetUpReading::of_program(program),
            query_masks: QueryMasks::None,
            held: HeldIds::default(),
            input_records: 0,
            scope_input: 0,
            first_end: 0,
            after_calls: false,
            repeats: Vec::new(),
            holders: Default::default(),
            shown: None,
            subject_ids: None,
            deferred: None,
            #[cfg(test)]
            read: Vec::new(),
            drops_queries: false,
        }
    }

    /// The scopes that a read of the queries before the search made with the search's batches
    /// (BLASTX's, whose reader gives the batches one at a time): the batches of the search add
    /// nothing again (`add_batch_records`). Where the read met LOSAT's refusals of two queries with
    /// one id (`refusals`: each with the batches the read added before the refusal's batch, in the
    /// order of the batches; the read goes on past a refusal that the run's XML failure may take,
    /// `ScopeRefusal::xml_takes`, and ends at any other), the search's add of each such batch gives
    /// its refusal: the run stops at that batch after the reports of the batches before, as where
    /// the batches add theirs, so that an error of NCBI's in the search of a batch before comes
    /// first (line WQA D10 round 4, 2026-11-20: blastx `-outfmt 5` with subjects too short for
    /// `-searchsp`, NCBI BLAST+ 2.17.0), unless the XML failure takes it (`refused_batch_error`).
    pub(crate) fn read_ahead(mut self, refusals: Vec<(usize, anyhow::Error)>) -> Self {
        self.read_ahead = true;
        self.added = 0;
        self.refusals_ahead = refusals.into();
        self
    }

    /// The scopes of a call of the library that searches one batch of a run (`api::run_batches`):
    /// `refusal` is LOSAT's refusal of the batch that the library's scope of the run's batches
    /// met (`ScopeRefusal`, with the batches before the call's), which the call's add of its batch
    /// gives, as the command line's add of that batch gives it (line WQA D10 round 5, 2026-11-20).
    #[cfg(test)]
    pub(crate) fn with_refusal(mut self, refusal: Option<ScopeRefusal>) -> Self {
        self.refusals_ahead = refusal
            .map(|refusal| (0, refusal.into()))
            .into_iter()
            .collect();
        self
    }

    /// With what the library hands a call of one batch (`BatchScope`).
    pub(crate) fn with_batch_scope(mut self, scope: Option<BatchScope>) -> Self {
        let Some(scope) = scope else {
            return self;
        };
        self.shown = scope.shown;
        if let Some(refusal) = scope.refusal {
            self.refusals_ahead = std::iter::once((0, refusal.into())).collect();
        } else if !scope.repeats.is_empty() {
            self.repeats = scope.repeats;
            self.views_applied = true;
            self.read_ahead = true;
        }
        self
    }

    /// With `after`, the scope of a call after others of one run (`api::run_batches`' calls after
    /// the first, `first_query_ordinal` above 0): none of its queries is of the run's first batch,
    /// so every query read is of a later one (`read_items` from 0, `SubjectFinds::resolve`).
    pub(crate) fn after_calls(mut self, after: bool) -> Self {
        self.after_calls = after;
        self
    }

    /// Whether the batch records already hold the views of `repeats` (`with_batch_scope`).
    pub(crate) fn views_applied(&self) -> bool {
        self.views_applied
    }

    /// With `failure`, where the run's BLAST XML family formats fail for a matrix name that NCBI's
    /// XML does not know (`blast_xml::matrix::xml_formatting_failure`, the program's decision; `None`
    /// for a name it knows): the refusals of the batches that the failure takes before NCBI shows
    /// anything of their repeated records' letters are marked (`ScopeRefusal::xml_takes`).
    pub(crate) fn with_xml_matrix_failure(mut self, failure: Option<XmlMatrixFailure>) -> Self {
        self.xml_matrix = failure;
        self
    }

    /// With `keep` and the run's span (`QueryScopeSpan::Run`, where the call also writes BLAST
    /// XML): each batch keeps the keys of its records' ids alone, the scope of one batch
    /// (`batch_keys_of`) that two readers ask: the maker of an outfmt 13 to 16 report that NCBI
    /// makes after it drops its queries (`report::blast_xml2::queries_dropped`: psiblast and
    /// deltablast against a database; a psiblast library call, which writes outfmt 5 with them
    /// from one search; review 31 of line RG item X7-2c, C2-1; `of_query_batch`), and the
    /// description lines (outfmt 0 to 4) of a database search beside outfmt 5
    /// (`outfmts_describe_beside_xml`), which look a display id up in the reporting batch's scope
    /// alone (`common::database::DisplayIdScope`; review rv2011b M2 of line RG-KB). Other calls,
    /// `-subject` searches among them, keep none (review 32, R32a F1).
    pub(crate) fn with_batch_keys(mut self, keep: bool) -> Self {
        if keep && self.span == QueryScopeSpan::Run {
            self.batch_keys = Some(Vec::new());
        }
        self
    }

    /// With `tell` and the run's span (a database search whose call writes outfmt 5, whose scope
    /// NCBI keeps for the run): the scopes tell of which batch a find is (`batch_of_find`) and
    /// each batch's own queries (`batch_span_of`), for the formats beside outfmt 5 whose scope
    /// holds one batch (`report::query_bioseq::FoundWriters::span_of`), which do not find an
    /// earlier batch's query (line RG item X7-2h, lead answer L17), and for outfmt 5's find of
    /// another batch's query that is the reported sequence's own record
    /// (`report::query_bioseq::SeenRun::other_batches`, line RG-XT item X7-2h-V3). BLASTP, BLASTN
    /// and TBLASTX ask for it in every database search; BLASTX and TBLASTN, whose queries are never
    /// a database sequence's own record, only beside another format (`outfmts_have_both_spans`).
    /// Other calls do not ask.
    pub(crate) fn with_batch_starts(mut self, tell: bool) -> Self {
        self.tells_batches |= tell && self.span == QueryScopeSpan::Run;
        self
    }

    /// The scopes whose refusals name `name` (`blastinput::app::Program::name` of the running
    /// application, where it runs another program's strategy with this program's engine); the
    /// rules of the scopes stay the program's (`program`).
    pub(crate) fn named(mut self, name: &'static str) -> Self {
        self.name = name;
        self
    }

    /// With `query_range` (`-query_loc`), by which NCBI forms each record's `CSeq_loc` interval
    /// (`x_FastaToSeqLoc`, blast_fasta_input.cpp:433-460).
    pub(crate) fn with_query_range(
        mut self,
        query_range: Option<crate::blastinput::seq_range::SequenceRange>,
    ) -> Self {
        self.reading.query_range = query_range;
        if query_range.is_some() {
            self.shown.get_or_insert_default();
        }
        self
    }

    /// With the ids `scope` of a search's readers. A `-subject` search notes its ids (`shown`; from the calls
    /// before, where the library gave theirs, `BatchScope::shown`) where a query was read that finds a
    /// record as another one (`IdScope::differs`), the only runs with a find. Every program has read its
    /// queries by now but BLASTX, which reads them batch by batch and always notes them. A database search
    /// notes them under a range (`with_query_range`).
    pub(crate) fn with_subject_ids(
        mut self,
        scope: Option<&std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    ) -> Self {
        let Some(scope) = scope.filter(|scope| scope.has_subjects()) else {
            return self;
        };
        self.subject_ids = Some(scope.clone());
        self.adding.index.keep_later_holders();
        if scope.differs() || self.program == "BLASTX" {
            self.shown.get_or_insert_default();
        } else {
            self.shown = None;
        }
        self
    }

    /// With `drops`: whether the run writes XML2 or JSON reports of queries that NCBI drops from
    /// its scope before (`report::blast_xml2::queries_dropped`; `reports_after_drop`).
    pub(crate) fn with_dropped_queries(mut self, drops: bool) -> Self {
        self.drops_queries = drops;
        self
    }

    /// With `strand` (`-strand` of a nucleotide query): on the minus strand NCBI's
    /// `CSeqMap_CI::x_Push` reads from the upper end of the interval first.
    pub(crate) fn with_strand(
        mut self,
        strand: crate::algorithm::blastn::args::QueryStrand,
    ) -> Self {
        self.reading.strand = strand;
        self
    }

    /// With `query_masks`, the filtering that reads each batch's letters before its records are
    /// set up (`QueryMasks`; BLASTN's `QueryMasks::of_blastn`).
    pub(crate) fn with_query_masks(mut self, query_masks: QueryMasks) -> Self {
        self.query_masks = query_masks;
        self
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:259-276 (`SaveSearchStrategy`
    // before `CLocalBlast` sets the batch up)
    /// With `-export_search_strategy`, the batch of LOSAT's refusal `refusal` whose set-up NCBI
    /// fails after its request (`ScopeRefusal::viewed_failure`): its repeats join the scopes', so
    /// that the program's views (`repeat_views`) hold them in the batch's request as in NCBI's, and
    /// the number of its searched queries, whose request the program writes before the batch's
    /// stop (`refused_batch_error`). `None`, nothing added, for any other refusal.
    pub(crate) fn view_failing_batch(&mut self, refusal: &anyhow::Error) -> Option<usize> {
        let (repeats, searched) = ScopeRefusal::of(refusal)?.viewed_failure()?;
        self.repeats.extend_from_slice(repeats);
        Some(searched)
    }

    /// The batch `batch` of the input records `records` (`add_batch_of`), whose first searched
    /// query is `first_searched`, that NCBI's check of a batch stops after its reader has added the
    /// batch's records to the scope and its request is made (`read_batches`' `batch_error`, whose
    /// request the program writes: `QueryBatches::stop_batch`): its repeats join the scopes', so
    /// that the program's views (`repeat_views`) hold them in that request as NCBI's scope finds
    /// them, the earlier record's Bioseq (NCBI BLAST+ 2.17.0, probe 5 of line RG-KB item 7d:
    /// psiblast `-subject` with `>q1` of 30 letters, a record without letters and `>q1` of 80,
    /// whose second batch stops with `PSI-BLAST only accepts one protein sequence as query`). The
    /// check comes before the batch's set-up, so LOSAT's refusal of the batch never comes, and no
    /// result of the batch is formatted: the XML family's notes (`HeldIds`) stay those of the
    /// batches before.
    fn add_stopped_batch(
        &mut self,
        records: (&[FastaRecord], &[bool]),
        batch: std::ops::Range<usize>,
        first_searched: usize,
    ) {
        let held = std::mem::take(&mut self.held);
        let refusal = self.add_batch_of(records, batch, first_searched).err();
        self.held = held;
        if let Some(repeats) = refusal
            .as_ref()
            .and_then(ScopeRefusal::of)
            .and_then(ScopeRefusal::repeats)
        {
            self.repeats.extend_from_slice(repeats);
        }
    }

    /// Whether the searched query `query` of the batches added repeats an earlier record's ids in
    /// a batch that NCBI searches (`RepeatQuery`; `scopes`: the run's scopes, `None` without
    /// `-parse_deflines`).
    #[inline]
    pub(crate) fn repeat(scopes: Option<&Self>, query: usize) -> Option<RepeatQuery> {
        let scopes = scopes?;
        if scopes.repeats.is_empty() {
            return None;
        }
        find_repeat(&scopes.repeats, query)
    }

    /// Whether a later batch's query can repeat the ids of an earlier batch's record that the
    /// scopes do not know of yet: they span the run (`QueryScopeSpan::Run`) and no read before the
    /// search added every batch (`read_ahead`).
    pub(crate) fn repeats_unknown_ahead(&self) -> bool {
        self.span == QueryScopeSpan::Run && !self.read_ahead
    }

    /// The searched queries of `queries` (the run's numbers) that repeat earlier records' ids
    /// (`repeat`), ascending: empty in a run without them (`scopes`: `None` without
    /// `-parse_deflines`). The one cut of the store by queries (`call_repeats` too).
    pub(crate) fn repeats_in(
        scopes: Option<&Self>,
        queries: std::ops::Range<usize>,
    ) -> &[(usize, RepeatQuery)] {
        let Some(repeats) = scopes.map(|scopes| scopes.repeats.as_slice()) else {
            return &[];
        };
        let from = repeats.partition_point(|&(query, _)| query < queries.start);
        let to = repeats.partition_point(|&(query, _)| query < queries.end);
        &repeats[from..to.max(from)]
    }

    /// The query of the run's XML failure `failure`, of the batches added (`scopes`: the run's
    /// scopes, `None` without `-parse_deflines`), the one answer of every program: the run's first
    /// searched query (`FirstQuery`), or where the report is held (`SecondQueryOrEnd`) the run's
    /// first searched query whose Seq-id does not match the first's (`HeldIds`; none of the batches
    /// added: the run's end), without the scopes the second, each query's local id its own.
    pub(crate) fn xml_failing_query(
        scopes: Option<&Self>,
        failure: XmlMatrixFailure,
    ) -> XmlFailingQuery {
        let query = match failure {
            XmlMatrixFailure::FirstQuery => Some(0),
            XmlMatrixFailure::SecondQueryOrEnd => {
                scopes.map_or(Some(1), |scopes| scopes.held.second)
            }
        };
        XmlFailingQuery { query }
    }

    /// How NCBI's XML family formatter shows the result of the run's searched query `query`, of
    /// the batches added (`scopes`: the run's scopes, `None` without `-parse_deflines`), the one
    /// answer of every program (`XmlShow`, `HeldIds`).
    pub(crate) fn xml_show(scopes: Option<&Self>, query: usize) -> XmlShow {
        let Some(held) = scopes.map(|scopes| &scopes.held) else {
            return XmlShow::default();
        };
        if held.labels.is_empty() && held.joins.is_empty() {
            return XmlShow::default();
        }
        let label = held
            .labels
            .binary_search_by_key(&query, |label| label.query)
            .ok()
            .map(|at| held.labels[at].shown);
        XmlShow {
            label,
            before: None,
            joins_held: held.joins.binary_search(&query).is_ok(),
        }
    }

    /// Whether the batch of several searched queries that starts at the run's searched query
    /// `first` ends with a held report whose lead's Seq-id that query's matches (`HeldIds::end_batch`;
    /// `scopes`: the run's scopes, `None` without `-parse_deflines`, where each query's local id is
    /// its own).
    pub(crate) fn first_matches_lead(scopes: Option<&Self>, first: usize) -> bool {
        scopes.is_some_and(|scopes| scopes.held.rounds_joins.binary_search(&first).is_ok())
    }

    /// With `QueryScopeSpan::Run`, `whole_run`: the ids of every query of the run as NCBI's scope
    /// finds them, which `of_query` gives. A reader that gives the batches one at a time
    /// (BLASTX's) collects them before the search, where NCBI writes outfmt 5 after the last batch:
    /// its scope then holds every batch's queries for the reported database sequences of the first.
    /// The batches still add their ids to their scope's index, which the reader's questions ask
    /// (`QueryScope::meets`, two queries with one id: `duplicate_id`); `of_query` answers from
    /// `whole_run`.
    pub(crate) fn with_whole_run(mut self, whole_run: crate::seqid::relation::QueryIndex) -> Self {
        if self.span == QueryScopeSpan::Run {
            self.whole_run = Some(whole_run);
        }
        self
    }

    /// `new` for a search whose reports show the ids of its queries (`believed`, `believed_queries`;
    /// `None` otherwise), with `QueryScopeSpan::of` of `subject` and `xml`.
    pub(crate) fn of_search(
        believed: bool,
        subject: bool,
        xml: bool,
        program: &'static str,
    ) -> Option<Self> {
        believed.then(|| Self::new(QueryScopeSpan::of(subject, xml), program))
    }

    /// `add_batch_apart` of the batch `records`, after those that this added.
    #[cfg(test)]
    pub(crate) fn add_batch(
        &mut self,
        records: &[FastaRecord],
        skipped: &[bool],
        first_searched: usize,
    ) -> anyhow::Result<()> {
        let first = self.input_records;
        let mut read = std::mem::take(&mut self.read);
        read.retain(|&(at, _)| at < first);
        let added = self.add_batch_apart((records, skipped), first_searched, &|items, list| {
            for (_, record) in read.iter().filter(|(at, _)| items.contains(at)) {
                give_query(record, list);
            }
        });
        let numbered = records.iter().cloned().enumerate();
        read.extend(numbered.map(|(place, record)| (first + place, record)));
        self.read = read;
        added
    }

    /// Adds the batch of the records `batch` of the input records `input`, whose first searched query is
    /// `first_searched` (a new scope, or with `Run` the one scope), or LOSAT's refusal of a
    /// record with the id of another of the scope (`ScopeRefusal`). The batch is NCBI's
    /// (`BatchCount`); `skipped`: by record of `input`, whether a `-query_loc` range skips it. The records
    /// before `batch` are those that the batches before added.
    pub(crate) fn add_batch_of(
        &mut self,
        (input, skipped): (&[FastaRecord], &[bool]),
        batch: std::ops::Range<usize>,
        first_searched: usize,
    ) -> anyhow::Result<()> {
        let of_batch = (&input[batch.clone()], &skipped[batch]);
        self.add_batch_apart(of_batch, first_searched, &|items, list| {
            for record in items.iter().filter_map(|&item| input.get(item)) {
                give_query(record, list);
            }
        })
    }

    /// `add_batch_of` of the batch `records` (`skipped`, by record of it), whose caller gives those of the
    /// batches before (`earlier`).
    pub(crate) fn add_batch_apart(
        &mut self,
        (records, skipped): (&[FastaRecord], &[bool]),
        first_searched: usize,
        earlier: &EarlierIds<'_>,
    ) -> anyhow::Result<()> {
        let each = records.iter().zip(skipped);
        self.add_records(
            each.map(|(record, &skipped)| (record.believed(), record.seq().len(), !skipped)),
            first_searched,
            &|place| contents_of(&records[place].title, records[place].seq()),
            Some(earlier),
        )
    }

    /// `add_batch_records` of a batch whose records are all searched, or whose searched queries
    /// the run's reports do not ask (`api::run_batches`, whose reports are tabular).
    #[cfg(test)]
    pub(crate) fn add_batch_ids<'r>(
        &mut self,
        records: impl IntoIterator<
            Item = (
                Option<&'r crate::blastinput::fasta_reader::believed::BelievedIds>,
                usize,
            ),
            IntoIter: Clone,
        >,
        first_searched: usize,
    ) -> anyhow::Result<()> {
        self.add_batch_records(
            records
                .into_iter()
                .map(|(believed, length)| (believed, length, true)),
            first_searched,
            None,
        )
    }

    /// `add_batch` of the records of a batch by their ids (`BelievedIds`, `None` without ids of
    /// their own), the letters of each whole record and whether it is searched (not skipped by a
    /// `-query_loc` range; BLASTX's reader has records of its own). A refused batch's other
    /// records are added too, for what NCBI's set-up of the batch reads (`ScopeRefusal`).
    ///
    /// The batch is NCBI's: its reader counts a repeated record by its earlier record's letters
    /// (`BatchCount`, which every cut of the batches takes). NCBI's set-up of the batch reads each
    /// searched record that is first in the scope with its ids (`Meets::New`) with its own
    /// letters, and a repeat (`Meets::Repeat`) as its interval in the earlier record's letters,
    /// whichever batch holds that record; a record that a range skips is not set up, and its
    /// repeat of one earlier record is no refusal (decision KB-B52-R1). The refusal
    /// holds how it reads each (`ScopeRefusal`, `SetUpRead`), where every searched repeat of the
    /// batch is one that LOSAT can follow there: no searched record meets the scope otherwise
    /// (`Meets::Other`, whose record NCBI finds by its best choice of the ids), every repeat finds
    /// one earlier record, and in BLASTN no repeat is longer than its earlier record (NCBI's set-up
    /// of blastn reads the repeat's interval past the earlier record's letters and stops there:
    /// `BLAST engine error: ... CSeqVector_CI: cannot locate segment`, `r5/probe`; the other
    /// programs set such a batch up as the others where another context is valid,
    /// `db.pd.q1c.bp.avglong.subj.6`). Else the batch is refused before its set-up (line WQA D10
    /// round 6, 2026-11-20; review 4 of D10, M1). The refusal also tells whether the run's XML
    /// failure takes it (`ScopeRefusal::xml_takes`, `HeldIds::reaches`), and the searched queries'
    /// Seq-ids are noted for the XML family formats (`HeldIds`; `records` is walked again from the
    /// batch's start only for a query whose ids may match an earlier one: `Meets` other than
    /// `Meets::New`, or another form of an earlier id, `QueryScope::add_other_form`).
    pub(crate) fn add_batch_records<'r>(
        &mut self,
        records: impl IntoIterator<
            Item = (
                Option<&'r crate::blastinput::fasta_reader::believed::BelievedIds>,
                usize,
                bool,
            ),
            IntoIter: Clone,
        >,
        first_searched: usize,
        earlier: Option<&EarlierIds<'_>>,
    ) -> anyhow::Result<()> {
        self.add_records(records, first_searched, &|_| 0, earlier)
    }

    /// `add_batch_records` of the records `records`, `contents` of each by its place (0: not known).
    ///
    /// Where the run notes its ids (`shown`), those of a query are read (`MetQueries::list`) only where it
    /// has an id of an earlier one of its scope, with those of the first queries that hold its ids: a query
    /// without shows as itself. `earlier` gives the first ones of the batches before, which the scope
    /// numbers as the input does (`None`: a read before the search that no longer holds them; the search,
    /// which reads them again for the repeats, reads the ids then: `add_deferred`).
    fn add_records<'r>(
        &mut self,
        records: impl IntoIterator<
            Item = (
                Option<&'r crate::blastinput::fasta_reader::believed::BelievedIds>,
                usize,
                bool,
            ),
            IntoIter: Clone,
        >,
        first_searched: usize,
        contents: &dyn Fn(usize) -> u64,
        earlier: Option<&EarlierIds<'_>>,
    ) -> anyhow::Result<()> {
        let batch = self.added;
        self.added += 1;
        if self
            .refusals_ahead
            .front()
            .is_some_and(|&(refused, _)| refused == batch)
        {
            let (_, refusal) = self.refusals_ahead.pop_front().expect("checked above");
            return Err(refusal);
        }
        if self.read_ahead {
            return self.add_deferred(batch, records, contents, earlier);
        }
        let first_batch = self.starts.is_empty();
        if first_batch || self.span == QueryScopeSpan::Batch {
            // `adding` is empty: the run's first batch, or the last batch's scope finished.
            self.starts.push(first_searched);
            self.scope_input = self.input_records;
        }
        let scope = &mut self.adding;
        let before = scope.records;
        self.numbered &= before == first_searched;
        let mut message: Option<String> = None;
        // Whether a refusal of the batch is of a record that is not a repeat NCBI's set-up
        // follows (`SetUpRead::InFirst`, `SetUpRead::PastFirst`): such a refusal stays.
        let mut unexplained = false;
        // By record of the batch, how NCBI's set-up reads it (`SetUpRead`), while every searched
        // record is one that LOSAT can follow there (`None` once one is not). Empty until the
        // batch's first record that meets the scope (`meets` other than `Meets::New`), when the
        // records before it are read as the new ones they are (`SetUpReading::of_new_records`), or
        // until a refusal of a batch of new records only: a batch that is not refused and holds
        // no repeat (every run without repeated ids) reads none.
        let mut reads = Some(Vec::new());
        let reading = self.reading;
        let mut records_read = 0;
        // The searched queries of the batch so far, whether the batch holds the run's first, and
        // the held report's lead as they meet it.
        let mut searched = 0;
        let mut holds_first = false;
        let mut lead: BatchLead<'r> = None;
        let mut first_id = None;
        let records = records.into_iter();
        let batch_records = records.clone();
        // The letters of the batch's records: in one block of their number for a new scope (of one
        // batch), by doubling for the run's (review 3 of line XT item X7-2a-1, N3).
        let letters = (before + records.size_hint().0).saturating_sub(scope.letters.len());
        scope.letters.reserve(letters);
        let mut keys = Vec::new();
        let mut notes = self.shown.as_deref().map(ShownIds::of_queries);
        let mut met = MetQueries::default();
        // The places of the batch's records that the range skips, and by scope key the first place of a
        // record of the batch whose id a batch before holds.
        let mut skipped: Vec<usize> = Vec::new();
        let mut held_before = rustc_hash::FxHashMap::<u64, usize>::default();
        for (place, (believed, length, is_searched)) in records.enumerate() {
            records_read = place + 1;
            let meets = believed
                .map(|believed| scope.meets_with_keys(&believed.ids, self.program, &mut keys));
            let read_meets = meets.unwrap_or(Meets::New);
            if let (Some(notes), Some(believed)) = (&mut notes, believed) {
                let repeats = matches!(read_meets, Meets::Repeat { .. });
                notes.note_spellings(believed, repeats, &keys);
                if read_meets != Meets::New {
                    met.met.push((before + place, repeats));
                    let firsts = keys.iter().filter_map(|&key| scope.index.first_holder(key));
                    met.firsts.extend(firsts);
                }
            }
            // The first place of the batch whose record has one of a repeat's keys: no query before it
            // has the Seq-id of this one, but in another form of the id.
            let mut from = if read_meets == Meets::Other { 0 } else { place };
            if matches!(read_meets, Meets::Repeat { .. }) {
                for &key in &keys {
                    let first = scope.index.first_holder(key).map(|first| {
                        (first.checked_sub(before))
                            .unwrap_or_else(|| *held_before.entry(key).or_insert(place))
                    });
                    from = from.min(first.unwrap_or(place));
                }
            }
            self.numbered &= is_searched && !matches!(meets, None | Some(Meets::Repeat { .. }));
            self.skips |= !is_searched;
            if let Some(batch_reads) = reads
                .as_mut()
                .filter(|batch_reads| read_meets != Meets::New || !batch_reads.is_empty())
            {
                if batch_reads.is_empty() {
                    batch_reads.extend(reading.of_new_records(batch_records.clone().take(place)));
                }
                match reading.read(read_meets, length, is_searched) {
                    Some(read) => batch_reads.push(read),
                    None => reads = None,
                }
            }
            // Whether an earlier id of the scope may be one of the record's in another form.
            let mut other_form = false;
            if let Some(believed) = believed {
                // No key to take back in a run whose range has skipped no record so far.
                let notes = !(is_searched && self.only_skipped.is_empty())
                    && self.reading.query_range.is_some();
                if self.span == QueryScopeSpan::Run && notes {
                    note_only_skipped(
                        &mut self.only_skipped,
                        &scope.index,
                        &believed.ids,
                        is_searched,
                    );
                }
                let record = (before + place, length);
                other_form = if unexplained {
                    scope.add_after_refusal(&believed.ids, record)
                } else if believed.ids.len() == 1 && meets == Some(Meets::New) {
                    scope.add_single_with_keys(&believed.ids[0], &keys, record)
                } else {
                    match scope.add(&believed.ids, record, self.program, self.name) {
                        Ok(other_form) => other_form,
                        Err(error) => {
                            // `duplicate_id` stopped at the id it refuses: the record's other keys.
                            let repeat = matches!(meets, Some(Meets::Repeat { first: Some(_) }));
                            // A repeat that a `-query_loc` range skips is no refusal (decision
                            // KB-B52-R1): NCBI's reader adds it to the scope and throws for its
                            // range before counting or setting it up (`blast_fasta_input.cpp:395`,
                            // `:450-453`; the loop passes over it, `blast_input.cpp:153-155`), so
                            // only a lookup of the scope meets it, which finds the first added of
                            // the records with the id (`report::query_bioseq::SpanHolders::
                            // first_added`, item b5-2 of line RG-KB). One that meets the scope
                            // otherwise stays refused, as a searched one.
                            if is_searched || !repeat {
                                unexplained |= !repeat;
                                message.get_or_insert_with(|| error.to_string());
                            }
                            scope.add_after_refusal(&believed.ids, record)
                        }
                    }
                };
                if let Some(ids) = &self.subject_ids {
                    (scope.index).retain_later_holders(before + place, |key| ids.subjects_ask(key));
                }
            }
            if is_searched {
                let id = believed.map(|believed| &believed.best);
                let candidate = other_form || (id.is_some() && meets != Some(Meets::New));
                let from = if other_form { 0 } else { from };
                let before_from = from - skipped.partition_point(|&skipped| skipped < from);
                let earlier = batch_records
                    .clone()
                    .take(place)
                    .skip(from)
                    .filter(|&(_, _, searched)| searched)
                    .map(|(believed, _, _)| believed.map(|believed| &believed.best));
                let earlier = (first_searched + before_from, earlier);
                let query = first_searched + searched;
                if searched == 0 {
                    first_id = id;
                }
                holds_first |= self.held.note(&mut lead, query, id, candidate, earlier);
                searched += 1;
            } else {
                skipped.push(place);
            }
        }
        if let Some(notes) = notes.as_mut().filter(|_| !met.met.is_empty()) {
            let of_before = met.firsts.iter().any(|&first| first < before);
            if earlier.is_none() && (of_before || self.deferred.is_some()) {
                self.deferred.get_or_insert(before);
            } else {
                met.list(notes, (batch_records.clone(), before), contents, earlier);
            }
        }
        drop(notes);
        scope.records += records_read;
        self.input_records += records_read;
        if first_batch && !self.after_calls {
            self.first_end = self.input_records;
        }
        match self.span {
            QueryScopeSpan::Run => {
                scope.index.settle();
                self.batch_starts.push((first_searched, before));
                if let Some(batch_keys) = self.batch_keys.as_mut() {
                    let batch = crate::seqid::relation::QueryIndex::of_shown(
                        batch_records
                            .clone()
                            .enumerate()
                            .filter_map(|(place, (believed, _, _))| {
                                Some((before + place, believed?))
                            })
                            .flat_map(|(item, believed)| {
                                believed.ids.iter().map(move |id| (item, id))
                            }),
                    );
                    batch_keys.push((first_searched, batch.finish()));
                }
            }
            // A scope of one batch takes no more records: its keys alone stay for `of_query`, and
            // its records' letters go before the batch's search (review 1 of line XT item X7-2a-1,
            // S2; fix 4).
            QueryScopeSpan::Batch => {
                let finished = std::mem::take(&mut self.adding).index.finish();
                self.finished.push(finished);
                if let Some(shown) = &self.shown {
                    shown.end_scope();
                }
            }
        }
        self.held
            .end_batch(lead, first_searched, first_id, searched);
        let Some(message) = message else {
            return Ok(self.shown_batch()?);
        };
        // A refused batch none of whose records met the scope (`duplicate_id` also meets an id
        // twice in one record): each read as a new one.
        if let Some(batch_reads) = reads.as_mut().filter(|batch_reads| batch_reads.is_empty()) {
            batch_reads.extend(reading.of_new_records(batch_records));
        }
        let fails = reads
            .as_deref()
            .and_then(|batch_reads| setup_queries_failure(batch_reads, self.query_masks));
        let set_up = fails.is_none();
        // NCBI crashes (SIGSEGV) where PSIBLAST's set-up of such a batch fails (NCBI BLAST+
        // 2.17.0, probe 1 of line RG-KB item 7b): it stays refused. DELTABLAST's domain search
        // fails with `SetupQueries_OMF`'s message as the others do (probe 5 of line RG-KB item 7d:
        // `-num_iterations 2`, a repeat read past its earlier record alone in its batch).
        let setup_failure = fails.filter(|_| self.program != "PSIBLAST");
        // Where a context stays valid, NCBI's set-up reads each repeat in its earlier record's
        // letters, or invalidates it where the read passes that record's end, and goes on: a batch
        // whose refusals are all of such repeats is searched as NCBI searches it (`RepeatQuery`;
        // line RG-KB item 7d), where the program's search follows it (`follows_repeats`). Else the
        // refusal keeps them (`ScopeRefusal::repeats`).
        let mut repeats = reads
            .as_deref()
            .filter(|_| !unexplained)
            .and_then(|batch_reads| repeat_queries(batch_reads, first_searched, self.scope_input));
        if let Some(repeats) =
            repeats.take_if(|repeats| set_up && follows_repeats(self.program, repeats))
        {
            self.repeats.extend(repeats);
            return Ok(self.shown_batch()?);
        }
        let xml_takes = setup_failure.is_none()
            && self
                .xml_matrix
                .is_some_and(|failure| self.held.reaches(failure, holds_first, first_searched));
        Err(ScopeRefusal {
            message,
            reads,
            setup_failure,
            xml_takes,
            repeats,
        }
        .into())
    }

    /// Reads the ids of the queries that the read before the search left (`deferred`) of the run's batch
    /// `batch` of the records `records`, as `add_records` does. The scope of the run, which holds the later
    /// batches too, tells which repeat an earlier one: a key keeps its first query. A batch with a query that
    /// meets the scope otherwise (`Meets::Other`) was refused.
    fn add_deferred<'r>(
        &self,
        batch: usize,
        records: impl IntoIterator<Item = (Option<&'r BelievedIds>, usize, bool), IntoIter: Clone>,
        contents: &dyn Fn(usize) -> u64,
        earlier: Option<&EarlierIds<'_>>,
    ) -> anyhow::Result<()> {
        let (Some(shown), Some(deferred), Some(&(_, before))) =
            (&self.shown, self.deferred, self.batch_starts.get(batch))
        else {
            return Ok(());
        };
        if before < deferred {
            return Ok(());
        }
        let records = records.into_iter();
        let mut met = MetQueries::default();
        let mut keys = Vec::new();
        for (place, (believed, ..)) in records.clone().enumerate() {
            let item = before + place;
            keys.clear();
            for id in believed.iter().flat_map(|believed| &believed.ids) {
                crate::seqid::defline_set::scope_keys(id, &mut keys);
            }
            let firsts = (keys.iter()).filter_map(|&key| self.adding.index.first_holder(key));
            let listed = met.firsts.len();
            met.firsts.extend(firsts.filter(|&first| first < item));
            if met.firsts.len() > listed {
                met.met.push((item, true));
            }
        }
        if met.met.is_empty() {
            return Ok(());
        }
        met.list(
            &mut shown.of_queries(),
            (records, before),
            contents,
            earlier,
        );
        Ok(self.shown_batch()?)
    }

    /// What the refusal of the finds of a `-query_loc` search reads of the run's ids; `None` without
    /// a range.
    pub(crate) fn ids_under_range(&self) -> Option<&ShownIds> {
        (self.shown.as_deref()).filter(|_| self.reading.query_range.is_some())
    }

    /// Notes that the description lines write a find that LOSAT refused with #2498 (not `written`) or
    /// before it; whether they are refused there (`ShownIds::note_find`; where it notes no ids, LOSAT
    /// does not tell).
    pub(crate) fn refuses_shown_line(&self, written: bool) -> bool {
        let of = match written {
            true => RefusedFormats::Lines,
            false => RefusedFormats::of_lines(self.program, self.reading.query_range.is_some()),
        };
        (self.shown.as_deref()).is_none_or(|shown| {
            shown
                .note_find(of)
                .refuses(&crate::report::query_bioseq::FoundWriter::Pairwise)
        })
    }

    /// What the refusal of a `-subject` record that several queries find reads of the run's ids;
    /// `None` where it notes none, so that LOSAT does not tell.
    pub(crate) fn ids_of_several(&self) -> Option<&ShownIds> {
        self.shown.as_deref()
    }

    /// Notes that BLASTN's archive or SAM shows an id another way than NCBI's, or that LOSAT does not
    /// tell; its refusal in a run with a find that a report without description lines writes
    /// (`shown_batch`).
    pub(crate) fn note_shown_otherwise(&self) -> anyhow::Result<()> {
        use crate::report::query_bioseq::FoundWriter;
        self.shown.iter().for_each(|shown| shown.note_otherwise());
        match self.shown_batch() {
            Err(refusal) if refusal.made_by(&FoundWriter::Table(None)) => Err(refusal.into()),
            _ => Ok(()),
        }
    }

    /// Whether the run, where it notes its ids, has read one of the family `family`.
    pub(crate) fn has_read_family(&self, family: &crate::seqid::mask_handle::PackedFamily) -> bool {
        self.shown
            .as_deref()
            .is_some_and(|shown| shown.has_read_family(family))
    }

    /// Whether NCBI makes reports of the run after it drops their query from its scope
    /// (`with_dropped_queries`), which then finds the query's id among the database's sequences.
    pub(crate) fn reports_after_drop(&self) -> bool {
        self.drops_queries
    }

    /// LOSAT's refusal of the batch added last where it gives a run with a find an id that NCBI shows
    /// another way (`ShownIds`).
    fn shown_batch(&self) -> Result<(), ShownRefusal> {
        let verdict = (self.shown.as_ref())
            .map(|shown| shown.verdict())
            .filter(|verdict| verdict.refuses_some());
        let Some(verdict) = verdict else {
            return Ok(());
        };
        Err(ShownRefusal {
            text: format!(
                "a query batch under -parse_deflines {}; this is not supported by LOSAT's {}",
                crate::blastinput::shown_ids::REFUSED,
                self.name
            ),
            verdict,
        })
    }

    /// `with_whole_run` of the ids of the input records `records` (every query of the run), where
    /// NCBI's scope holds them when the reports read the database sequences (outfmt 5) and the
    /// batches are cut as the search goes (blastn's, tblastx's loops).
    pub(crate) fn with_whole_run_of(self, records: &[FastaRecord]) -> Self {
        if self.span != QueryScopeSpan::Run {
            return self;
        }
        let whole_run = crate::seqid::relation::QueryIndex::of_shown(
            records
                .iter()
                .enumerate()
                .filter_map(|(item, record)| Some((item, record.believed()?)))
                .flat_map(|(item, believed)| believed.ids.iter().map(move |id| (item, id))),
        );
        self.with_whole_run(whole_run)
    }

    /// The scope's numbers (input records, skipped ones too) of the queries read: those of the
    /// run's first batch end at `start` (0 in a call after others of one run, `after_calls`),
    /// those of the batches added at `end`, with what else `SubjectFinds::resolve` reads:
    /// `by_batch` where the batches before were resolved each as it was added. The search adds its batches one by one also after a read of
    /// them all (`read_ahead`), whose later ones are not read here.
    pub(crate) fn read_items(&self, by_batch: bool) -> (std::ops::Range<usize>, RunReads<'_>) {
        let first_of = |batch: usize| self.batch_starts.get(batch).map(|&(_, first)| first);
        let end = first_of(self.added).unwrap_or(self.input_records);
        let last = self.added.checked_sub(1).filter(|_| by_batch);
        let from = last.and_then(first_of).unwrap_or(0);
        let reads = RunReads {
            from,
            holders: Some(&self.holders),
            shown: self.shown.as_deref(),
            ranged: self.reading.query_range.is_some(),
            batches: &self.batch_starts,
        };
        (self.first_end..end, reads)
    }

    /// The scope of the searched query `query` (of the batches added; `whole_run` if set), as
    /// NCBI's scope finds its queries for a reported sequence.
    pub(crate) fn of_query(&self, query: usize) -> crate::seqid::relation::QueryFinds<'_> {
        use crate::seqid::relation::QueryFinds;
        if let Some(whole_run) = &self.whole_run {
            return QueryFinds::Index(whole_run);
        }
        if self.span == QueryScopeSpan::Run {
            return QueryFinds::Index(&self.adding.index);
        }
        let after = self.starts.partition_point(|&start| start <= query);
        QueryFinds::Keys(&self.finished[after.saturating_sub(1)])
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2376-2394
    /// The scope of the batch of the searched query `query` alone, which NCBI's formatter of
    /// outfmt 13 to 16 keeps (it empties its scope after each batch, `ResetScopeHistory`): `of_query`
    /// of a scope of one batch, and with the run's span the batch's keys of `with_batch_keys`
    /// (`of_query` without them).
    pub(crate) fn of_query_batch(&self, query: usize) -> crate::seqid::relation::QueryFinds<'_> {
        self.batch_keys_of(query)
            .unwrap_or_else(|| self.of_query(query))
    }

    /// The keys of the batch of the searched query `query` that the batches keep
    /// (`with_batch_keys`): the scope of that batch alone. `None` where they keep none.
    pub(crate) fn batch_keys_of(
        &self,
        query: usize,
    ) -> Option<crate::seqid::relation::QueryFinds<'_>> {
        let batches = self.batch_keys.as_ref()?;
        let after = batches.partition_point(|&(start, _)| start <= query);
        let (_, keys) = batches.get(after.checked_sub(1)?)?;
        Some(crate::seqid::relation::QueryFinds::Keys(keys))
    }

    /// `batch_items` where the scopes tell the batches apart (`with_batch_starts`), else `None`:
    /// each format's scope is then the one asked.
    pub(crate) fn batch_records_of(&self, query: usize) -> Option<std::ops::Range<usize>> {
        self.tells_batches
            .then(|| self.batch_items(query))
            .flatten()
    }

    /// Which batch holds what the scope of the searched query `query` finds (`of_query`):
    /// `BatchOfFind::Reporting` of every find where the scopes do not tell the batches apart
    /// (`with_batch_starts`), as each format's scope is then the one asked.
    pub(crate) fn batch_of_find(
        &self,
        query: usize,
        found: crate::seqid::relation::Found,
    ) -> BatchOfFind {
        use crate::seqid::relation::Found;
        let Some(items) = self.batch_records_of(query) else {
            return BatchOfFind::Reporting;
        };
        match found {
            Found::Query { item, .. } if item < items.start => BatchOfFind::Earlier,
            Found::Query { item, .. } if item >= items.end => BatchOfFind::Later,
            Found::Query { .. } | Found::Unnumbered { .. } => BatchOfFind::Reporting,
            Found::Later => BatchOfFind::Later,
            Found::Several { .. } => BatchOfFind::Untold,
        }
    }

    /// The numbers in the run's scope of the records of the batch of the searched query `query`:
    /// to the next batch's first, or of the last batch added to the scope's last (a later one's
    /// records are only in `whole_run`). `None` before the first batch and in a scope of one
    /// batch, which numbers no record.
    fn batch_items(&self, query: usize) -> Option<std::ops::Range<usize>> {
        let after = self
            .batch_starts
            .partition_point(|&(start, _)| start <= query);
        let &(_, first) = self.batch_starts.get(after.checked_sub(1)?)?;
        let end = self
            .batch_starts
            .get(after)
            .map_or(self.adding.records, |&(_, next)| next);
        Some(first..end)
    }

    /// The queries that NCBI's scope holds at the prefetch of the batch of the searched query
    /// `query` (`common::database::PrefetchQueries`), its batch added: the records of the batch,
    /// those that a `-query_loc` range skips included, and with the run's span those of the
    /// batches before it; not a later batch's that the scope holds already (a read before the
    /// search, RPSTBLASTN's window). `None` where the scopes hold no ids of the batch (a batch
    /// whose records hold the views of repeats of another call, `with_batch_scope`; no run reaches
    /// that: such a call has no database, and only a database search asks this).
    pub(crate) fn at_prefetch(
        &self,
        query: usize,
    ) -> Option<crate::seqid::relation::FindsAtPrefetch<'_>> {
        use crate::seqid::relation::{FindsAtPrefetch, QueryFinds};
        if self.views_applied {
            return None;
        }
        Some(match self.span {
            QueryScopeSpan::Run => FindsAtPrefetch::new(
                QueryFinds::Index(&self.adding.index),
                self.batch_items(query)?.end,
            ),
            // The keys of the batch alone, which number no query.
            QueryScopeSpan::Batch => FindsAtPrefetch::new(self.of_query(query), usize::MAX),
        })
    }

    /// `batch_of_find` of `found`, what the scope of the searched query `query` finds by the
    /// display id of a sequence with the scope keys `keys` (`QueryFinds::display_found`), with the
    /// find that it is of ([`Self::batch_alone_find`] of the display id).
    pub(crate) fn batch_of_display_find(
        &self,
        query: usize,
        keys: &crate::seqid::relation::ReportedKeys,
        found: crate::seqid::relation::Found,
    ) -> (crate::seqid::relation::Found, BatchOfFind) {
        self.batch_alone_find(query, found, |finds| finds.display_found_weakly(keys))
    }

    /// `batch_of_display_find` of what the scope finds by the Seq-align id of the sequence
    /// (`QueryFinds::found`): a format whose scope holds one batch beside outfmt 5 finds no later
    /// batch's query (`report::query_bioseq::check`; line RG item X7-2h, review RV2H-1 B2-1).
    pub(crate) fn batch_of_seq_align_find(
        &self,
        query: usize,
        keys: &crate::seqid::relation::ReportedKeys,
        found: crate::seqid::relation::Found,
    ) -> (crate::seqid::relation::Found, BatchOfFind) {
        self.batch_alone_find(query, found, |finds| finds.found_weakly(keys))
    }

    /// `batch_of_find` of `found`, with the find that it is of: a query that has the id itself in
    /// another batch hides one that the scope of `query`'s batch alone matches weakly (`weakly`,
    /// the lookup of that id without the own keys), and that find is given then.
    fn batch_alone_find(
        &self,
        query: usize,
        found: crate::seqid::relation::Found,
        weakly: impl FnOnce(
            crate::seqid::relation::QueryFinds<'_>,
        ) -> Option<crate::seqid::relation::Found>,
    ) -> (crate::seqid::relation::Found, BatchOfFind) {
        let batch = self.batch_of_find(query, found);
        if !found.weak() && matches!(batch, BatchOfFind::Earlier | BatchOfFind::Later) {
            if let Some(weak) = weakly(self.of_query(query)) {
                let of_weak = self.batch_of_find(query, weak);
                if matches!(of_weak, BatchOfFind::Reporting | BatchOfFind::Untold) {
                    return (weak, of_weak);
                }
            }
        }
        (found, batch)
    }

    /// The searched queries of the scope of the searched query `query` (`of_query`): those of its
    /// batch, from the batch's first to the next batch's first (the last batch's to no end), or
    /// every query with `whole_run` or one scope of the run (`QueryScopeSpan::Run`). The owner of
    /// the query Bioseqs that the scope finds walks them (`report::query_bioseq::FoundShown`).
    pub(crate) fn span_of(&self, query: usize) -> std::ops::Range<usize> {
        if self.whole_run.is_some() {
            return 0..usize::MAX;
        }
        span_among(&self.starts, |&start| start, query)
    }

    /// `span_of` of a format whose scope holds the batch of the searched query `query` alone, as
    /// its command line alone asks it: the batch's span also where the call keeps the run's scope
    /// for its outfmt 5 (`with_batch_starts`). The description lines (outfmt 0 to 4) look a
    /// display id up there (`report::query_bioseq::FoundShown::note_described`; line RG item
    /// X7-2h, review RV2H-1 B2-1).
    pub(crate) fn batch_span_of(&self, query: usize) -> std::ops::Range<usize> {
        if self.tells_batches {
            span_among(&self.batch_starts, |&(start, _)| start, query)
        } else {
            self.span_of(query)
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:984-1057, 1769-1785
    /// The searched queries of the scope of the searched query `query` (`span_of`) that NCBI has
    /// read into it where `query` is reported: to the end of `query`'s batch, in the run's scope
    /// (`QueryScopeSpan::Run`) those of the batches before too. The queries among which a lookup
    /// at that report resolves an id (`report::query_bioseq::FirstReports`).
    pub(crate) fn read_span_of(&self, query: usize) -> std::ops::Range<usize> {
        let span = self.span_of(query);
        let batch = span_among(&self.batch_starts, |&(first, _)| first, query);
        span.start..batch.end.min(span.end)
    }

    /// The number of records that the run's scope holds at the report of the searched query `query`
    /// (those of `read_span_of`, the skipped ones too): the same after later batches are added,
    /// where the span of the last batch added has no end yet.
    pub(crate) fn read_records_of(&self, query: usize) -> usize {
        let next = (self.batch_starts).partition_point(|&(first, _)| first <= query);
        (self.batch_starts.get(next)).map_or(self.input_records, |&(_, record)| record)
    }

    /// Whether a find of the run's scope gives the searched query by its number, with the ids that
    /// its record gives (`numbered`): a reader of the found query then reads no other record.
    pub(crate) fn numbers_queries(&self) -> bool {
        self.numbered && self.whole_run.is_none()
    }

    /// Whether the `-query_loc` range skips a record of the batches added.
    pub(crate) fn skips_records(&self) -> bool {
        self.skips
    }

    /// Whether the run's scope holds a batch after that of the searched query `query`: in a program
    /// that reads its queries before its search.
    pub(crate) fn holds_later_batches(&self, query: usize) -> bool {
        self.read_records_of(query) < self.input_records
    }

    /// Whether the record `item` of the run's scope is of a later batch than the run's first.
    pub(crate) fn is_of_later_batch(&self, item: usize) -> bool {
        item >= self.first_end
    }

    /// Whether the records `first < second` of the run's scope are of one batch.
    pub(crate) fn same_batch(&self, first: usize, second: usize) -> bool {
        batch_of(&self.batch_starts, first) == batch_of(&self.batch_starts, second)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:984-1057, 1769-1785
    /// What a lookup of the id with the own keys `own` and the weak keys `weak` takes at the report
    /// of the searched query `query`, of the records that the run's scope holds then (those of
    /// `read_span_of`, the skipped ones too): a query of the id itself (`Some(false)`), one that the
    /// id matches weakly alone (`Some(true)`), or none, the sequence itself. Of the run's keys, so
    /// also where the caller holds none of those queries' records.
    pub(crate) fn taken_at(&self, query: usize, own: &[u64], weak: &[u64]) -> Option<bool> {
        let finds = self.of_query(query);
        let end = self.read_records_of(query);
        let held = |keys| finds.first_holder(keys).is_some_and(|first| first < end);
        held(own).then_some(false).or(held(weak).then_some(true))
    }

    /// Whether the run's scope tells that `taken_at` is the sequence itself; `false` of the scope
    /// of one batch, which keeps no record's number.
    pub(crate) fn takes_none_at(&self, query: usize, own: &[u64], weak: &[u64]) -> bool {
        self.span == QueryScopeSpan::Run && self.taken_at(query, own, weak).is_none()
    }

    /// Whether a searched query of the batches added has one of the own keys `own` of an id
    /// (`defline_set::scope_keys`), and none of the run's first batch has: NCBI looks that query
    /// up by the id, so where a report before its batch looked the id up, its scope gives the
    /// Bioseq that it resolved then for the query
    /// (`report::query_bioseq::check_replaced_queries`).
    pub(crate) fn later_searched_holds(&self, query: usize, own: &[u64]) -> bool {
        let finds = self.of_query(query);
        finds
            .first_holder(own)
            .is_some_and(|first| first >= self.first_end)
            && own.iter().any(|key| {
                !self.only_skipped.contains(key) && finds.first_holder(&[*key]).is_some()
            })
    }

    /// The scopes of the searched queries from `first`, as one call that searches them numbers
    /// them (`of_query` of its index).
    pub(crate) fn numbered_from(&self, first: usize) -> QueryScopesFrom<'_> {
        QueryScopesFrom {
            scopes: self,
            first,
        }
    }
}

/// Notes the ids `ids` of a record that joins the scope `index` (before it is added) in the keys
/// `only_skipped` that only records that a `-query_loc` range skips have: a skipped record's
/// (`is_searched` false) where no record has the key yet, none that a searched record has.
fn note_only_skipped(
    only_skipped: &mut rustc_hash::FxHashSet<u64>,
    index: &crate::seqid::relation::QueryIndex,
    ids: &[crate::seqid::ParsedSeqId],
    is_searched: bool,
) {
    let mut keys = Vec::new();
    for id in ids {
        crate::seqid::defline_set::scope_keys(id, &mut keys);
    }
    for key in keys {
        if is_searched {
            only_skipped.remove(&key);
        } else if !index.holds(key) {
            only_skipped.insert(key);
        }
    }
}

/// The searched queries of the batch that holds the searched query `query`, of the batches
/// `batches` (in order, by `start_of` the first searched query of each): to the next batch's
/// first, the last batch's to no end.
fn span_among<T>(
    batches: &[T],
    start_of: impl Fn(&T) -> usize,
    query: usize,
) -> std::ops::Range<usize> {
    let after = batches.partition_point(|batch| start_of(batch) <= query);
    let start = after
        .checked_sub(1)
        .and_then(|batch| batches.get(batch))
        .map_or(0, &start_of);
    start..batches.get(after).map_or(usize::MAX, start_of)
}

#[cold]
#[inline(never)]
fn query_messages_in_cold(
    scopes: &QueryScopes,
    seq: &[u8],
    query: usize,
    valid: bool,
    identity: Option<crate::report::query_warnings::IdentityReset>,
    empty_database: bool,
) -> Vec<String> {
    crate::report::query_warnings::messages_of(
        seq,
        crate::report::query_warnings::QueryRead::Protein,
        QueryScopes::repeat(Some(scopes), query),
        valid,
        identity,
        empty_database,
    )
}

/// The batch of a query that the run's scope finds for a database sequence that a searched query
/// reports, where the call also writes formats whose scope holds that query's batch alone
/// (`QueryScopes::batch_of_find`; line RG item X7-2h): such a format finds a query of its batch
/// only.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum BatchOfFind {
    /// The batch that reports the sequence.
    Reporting,
    /// A batch before it.
    Earlier,
    /// A batch after it.
    Later,
    /// Not told: several queries (`Found::Several`), each of any batch.
    Untold,
}

/// `QueryScopes` of the searched queries from `first` (`QueryScopes::numbered_from`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct QueryScopesFrom<'a> {
    scopes: &'a QueryScopes,
    first: usize,
}

impl<'a> QueryScopesFrom<'a> {
    /// The scope of the call's query `query`.
    pub(crate) fn of_query(&self, query: usize) -> crate::seqid::relation::QueryFinds<'a> {
        self.scopes.of_query(self.first + query)
    }

    /// `QueryScopes::batch_keys_of` of the call's query `query`.
    pub(crate) fn batch_keys_of(
        &self,
        query: usize,
    ) -> Option<crate::seqid::relation::QueryFinds<'a>> {
        self.scopes.batch_keys_of(self.first + query)
    }

    /// `QueryScopes::at_prefetch` of the batch of the call's first query.
    pub(crate) fn at_prefetch(&self) -> Option<crate::seqid::relation::FindsAtPrefetch<'a>> {
        self.scopes.at_prefetch(self.first)
    }

    /// `QueryScopes::batch_of_display_find` of the call's query `query`.
    pub(crate) fn batch_of_display_find(
        &self,
        query: usize,
        keys: &crate::seqid::relation::ReportedKeys,
        found: crate::seqid::relation::Found,
    ) -> (crate::seqid::relation::Found, BatchOfFind) {
        self.scopes
            .batch_of_display_find(self.first + query, keys, found)
    }

    /// The run's scopes, whose queries are the run's (`QueryScopes::xml_failing_query`).
    pub(crate) fn run(&self) -> &'a QueryScopes {
        self.scopes
    }

    /// The run's searched query of the call's first query.
    pub(crate) fn first(&self) -> usize {
        self.first
    }

    /// `QueryScopes::xml_show` of the call's query `query`, its label numbered as the call numbers
    /// its queries where it is one of them (a call that holds whole batches), else in `before`.
    pub(crate) fn xml_show(&self, query: usize) -> XmlShow {
        let show = QueryScopes::xml_show(Some(self.scopes), self.first + query);
        let (label, before) = match show.label {
            Some(label) if label < self.first => (None, Some(label)),
            label => (label.map(|label| label - self.first), None),
        };
        XmlShow {
            label,
            before,
            ..show
        }
    }

    /// `query_warnings::query_messages` of the call's query `query`, keeping the non-repeat path
    /// identical to `query_warnings::query_messages` and outlining repeat lookups.
    #[inline]
    pub(crate) fn query_messages(
        &self,
        seq: &[u8],
        query: usize,
        valid: bool,
        identity: Option<crate::report::query_warnings::IdentityReset>,
        empty_database: bool,
    ) -> Vec<String> {
        if !self.scopes.repeats.is_empty() {
            query_messages_in_cold(
                self.scopes,
                seq,
                self.first + query,
                valid,
                identity,
                empty_database,
            )
        } else {
            crate::report::query_warnings::query_messages(
                seq,
                valid,
                identity.is_some(),
                empty_database,
            )
        }
    }

    /// `QueryScopes::repeat` of the call's query `query`.
    #[inline]
    pub(crate) fn repeat(&self, query: usize) -> Option<RepeatQuery> {
        QueryScopes::repeat(Some(self.scopes), self.first + query)
    }
}

/// Borrowed slice of repeated queries for a call (`repeat_slice`, `repeat_slice_from`):
/// empty on runs without repeats so output loops hoist `!repeats.is_empty()` outside query loops.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RepeatSlice<'a> {
    repeats: &'a [(usize, RepeatQuery)],
    first: usize,
}

impl<'a> RepeatSlice<'a> {
    pub(crate) const EMPTY: Self = Self {
        repeats: &[],
        first: 0,
    };

    #[inline]
    pub(crate) fn is_empty(self) -> bool {
        self.repeats.is_empty()
    }

    #[inline]
    pub(crate) fn get(self, query: usize) -> Option<RepeatQuery> {
        if self.repeats.is_empty() {
            return None;
        }
        find_repeat(self.repeats, self.first + query)
    }
}

/// The `RepeatQuery` of the searched query `query` (the run's number) in `repeats`, the store of
/// `QueryScopes` (ascending by query): the one search of it, of `QueryScopes::repeat` and
/// `RepeatSlice::get`, which test first that the store holds any.
#[cold]
#[inline(never)]
fn find_repeat(repeats: &[(usize, RepeatQuery)], query: usize) -> Option<RepeatQuery> {
    repeats
        .binary_search_by_key(&query, |&(searched, _)| searched)
        .ok()
        .map(|at| repeats[at].1)
}

/// Borrowed slice of repeated queries of `scopes` (`None` without `-parse_deflines`).
#[inline]
pub(crate) fn repeat_slice(scopes: Option<&QueryScopes>) -> RepeatSlice<'_> {
    match scopes {
        Some(scopes) => RepeatSlice {
            repeats: &scopes.repeats,
            first: 0,
        },
        None => RepeatSlice::EMPTY,
    }
}

/// Borrowed slice of repeated queries for a call's `QueryScopesFrom` (`None` without
/// `-parse_deflines`).
#[inline]
pub(crate) fn repeat_slice_from(scopes: Option<QueryScopesFrom<'_>>) -> RepeatSlice<'_> {
    match scopes {
        Some(scopes) => RepeatSlice {
            repeats: &scopes.scopes.repeats,
            first: scopes.first,
        },
        None => RepeatSlice::EMPTY,
    }
}

/// The call's queries below `count`, numbered as the call numbers them, whose ids repeat an
/// earlier record's, with their `RepeatQuery`, ascending (`scopes`: the call's, `None` without
/// `-parse_deflines`). A report makes what every query shows as for any query, then sets what
/// these show: none in a call without them, so no query tests its scope.
pub(crate) fn call_repeats<'s>(
    scopes: Option<QueryScopesFrom<'s>>,
    count: usize,
) -> impl Iterator<Item = (usize, RepeatQuery)> + 's {
    let first = scopes.map_or(0, |scopes| scopes.first);
    QueryScopes::repeats_in(scopes.map(|scopes| scopes.scopes), first..first + count)
        .iter()
        .map(move |&(searched, repeat)| (searched - first, repeat))
}

/// `call_repeats` of a call that holds the run's queries from its first (`scopes`: the run's).
pub(crate) fn run_repeats(
    scopes: Option<&QueryScopes>,
    count: usize,
) -> impl Iterator<Item = (usize, RepeatQuery)> + '_ {
    call_repeats(run_scopes(scopes), count)
}

/// The scopes of a call that holds the run's queries from its first (`scopes`: the run's,
/// `QueryBatches::query_scopes`), numbered as the run numbers its searched queries: a view that
/// asks nothing (the lookups made through it count where they are made).
pub(crate) fn run_scopes(scopes: Option<&QueryScopes>) -> Option<QueryScopesFrom<'_>> {
    scopes.map(|scopes| QueryScopesFrom { scopes, first: 0 })
}

/// Calls `fix` for each of `call_repeats(scopes, count)`, out of line: a report makes what every
/// query shows as for any query, then sets what these show. A call of a run without repeated ids
/// tests `scopes` once.
#[inline]
pub(crate) fn fix_call_repeats(
    scopes: Option<QueryScopesFrom<'_>>,
    count: usize,
    fix: impl FnMut(usize, RepeatQuery),
) {
    if scopes.is_some_and(|from| !from.scopes.repeats.is_empty()) {
        fix_each_repeat(call_repeats(scopes, count), fix);
    }
}

/// `fix_call_repeats` of a call that holds the run's queries from its first (`scopes`: the run's).
#[inline]
pub(crate) fn fix_run_repeats(
    scopes: Option<&QueryScopes>,
    count: usize,
    fix: impl FnMut(usize, RepeatQuery),
) {
    if scopes.is_some_and(|scopes| !scopes.repeats.is_empty()) {
        fix_each_repeat(run_repeats(scopes, count), fix);
    }
}

#[cold]
#[inline(never)]
fn fix_each_repeat(
    repeats: impl Iterator<Item = (usize, RepeatQuery)>,
    mut fix: impl FnMut(usize, RepeatQuery),
) {
    for (query, repeat) in repeats {
        fix(query, repeat);
    }
}

/// The length that NCBI's tabular rows show (`qlen`, outfmt 7's) for each of a call's queries
/// whose searched lengths are `lengths`: its own, or for a query whose ids repeat an earlier
/// record's that record's (`RepeatQuery::first_length`; `scopes`: the call's, `None` without
/// `-parse_deflines`). Made once per call: `lengths` itself where no query of the call shows
/// another length, so the report reads one length per query and tests no scope per query.
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:880-887
pub(crate) fn shown_lengths<'l>(
    scopes: Option<QueryScopesFrom<'_>>,
    lengths: &'l [usize],
) -> std::borrow::Cow<'l, [usize]> {
    let mut shown = std::borrow::Cow::Borrowed(lengths);
    for (query, repeat) in call_repeats(scopes, lengths.len()) {
        if lengths[query] != repeat.first_length {
            shown.to_mut()[query] = repeat.first_length;
        }
    }
    shown
}

/// `QueryScopesFrom::xml_show` of the call's query `query` where the call has the run's scopes
/// (`None` without `-parse_deflines`: the default).
pub(crate) fn xml_show_of(scopes: Option<QueryScopesFrom<'_>>, query: usize) -> XmlShow {
    scopes.map_or_else(XmlShow::default, |scopes| scopes.xml_show(query))
}

/// The call's query whose id, title and length NCBI's XML family formats show for the call's query
/// `query` (`XmlShow::label`, else the query itself) in a call that holds whole batches (every
/// call but those of psiblast's rounds, `xml_shown_record`): the record whose texts decide where
/// NCBI's XML stream cuts the result's outfmt 5 report
/// (`blast_xml::names::iteration_cut_before_hits`).
pub(crate) fn xml_shown_of(scopes: Option<QueryScopesFrom<'_>>, query: usize) -> usize {
    let show = xml_show_of(scopes, query);
    debug_assert!(show.before.is_none(), "a call that holds whole batches");
    show.label.unwrap_or(query)
}

/// The record whose id, title and length NCBI's XML family formats show for the call's query
/// `query` (`XmlShow`): the call's record of its label, else its own (`call`: the call's searched
/// queries), or the run's searched query of `XmlShow::before` (`run`: the run's searched queries,
/// which the calls of psiblast's rounds have, `psi_round`). `None` where that record is not in
/// hand.
pub(crate) fn xml_shown_record<'r, R>(
    scopes: Option<QueryScopesFrom<'_>>,
    query: usize,
    call: &'r [R],
    run: Option<&'r [R]>,
) -> Option<&'r R> {
    let show = xml_show_of(scopes, query);
    match show.before {
        Some(before) => run?.get(before),
        None => call.get(show.label.unwrap_or(query)),
    }
}

/// Where the held report of the last of a call's `queries` starts (`blast_xml::written_queries`):
/// that query, or the first of the queries before it whose results it joins
/// (`XmlShow::joins_held`), 0 where it starts in an earlier call; the last query without the run's
/// scopes (`None` without `-parse_deflines`).
pub(crate) fn held_start_of(scopes: Option<QueryScopesFrom<'_>>, queries: usize) -> usize {
    let mut start = queries.saturating_sub(1);
    if let Some(scopes) = scopes {
        while start > 0 && scopes.xml_show(start).joins_held {
            start -= 1;
        }
    }
    start
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:708-719
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2413
/// Whether the names of the call's query `query` (`0..reports`) are never shown by any of the
/// call's written reports (`0..reports`; `holds_back`: the call writes `-subject` XML2/JSON held
/// reports alone, where a joining result shows the held report's lead instead of its own batch
/// label): no `QueryText` title is then generated or refused for it
/// (`blast_xml::names::labelled_query_text`). Ordinary runs (no labels and no joins) return
/// `false` without per-query work.
pub(crate) fn names_unshown_in(
    scopes: Option<QueryScopesFrom<'_>>,
    reports: usize,
    holds_back: bool,
    query: usize,
) -> bool {
    let Some(scopes) = scopes else {
        return false;
    };
    let held = &scopes.scopes.held;
    if held.labels.is_empty() && held.joins.is_empty() {
        return false;
    }
    let show = scopes.xml_show(query);
    if show.label.is_none() && show.before.is_none() && !(holds_back && show.joins_held) {
        return false;
    }
    let abs = scopes.first + query;
    let end = scopes.first + reports;
    !held.labels.iter().any(|label| {
        label.shown == abs
            && label.query < end
            && !(holds_back && held.joins.binary_search(&label.query).is_ok())
    })
}

/// A batch's stop at the program's set-up error of its queries (`QueryBatches::stop_set_up`):
/// deltablast's PSSM engine, which NCBI runs for each query of the batch in turn after the
/// batch's domain search (`psi_round::search_delta_batch` up to the failing query).
#[derive(Debug)]
pub(crate) struct SetUpStop {
    /// The query of the batch (counted from the batch's first) whose set-up fails.
    pub(crate) at: usize,
}

/// The query batches as NCBI's batch loop reads them, up to the batch that stops the run.
pub(crate) struct QueryBatches {
    /// The reader's messages of each batch's records (skipped ones too), before the
    /// report of the batch's first searched query, by searched query.
    pub(crate) warnings: Vec<Vec<u8>>,
    /// The input records and the searched queries of the batches that NCBI searches.
    pub(crate) input_done: usize,
    pub(crate) searched_done: usize,
    /// Where each of those batches starts: (first input record, first searched query).
    pub(crate) starts: Vec<(usize, usize)>,
    /// What stops the run at the batch after them: the messages that NCBI writes as it
    /// reads that batch, and its error.
    pub(crate) stop: Option<(Vec<u8>, anyhow::Error)>,
    /// The searched queries of that batch when NCBI's set-up of its search fails (`batch_error`:
    /// every query without letters): NCBI made the batch's query factory, so its search strategy
    /// request is written (`SaveSearchStrategy` before `CLocalBlast::Run`, blastp_app.cpp:259-276).
    /// `None` when the reading or an empty batch stops the run (no request).
    pub(crate) stop_batch: Option<std::ops::Range<usize>>,
    /// Under `-parse_deflines`, the scopes of those batches' queries (`QueryScopes`).
    pub(crate) query_scopes: Option<QueryScopes>,
    /// Whether `stop` is LOSAT's refusal of two queries of one scope with one id, in the first
    /// batch that has them before any batch that NCBI fails at its reading (`QueryScopes::
    /// add_batch`). It stops the run at that batch as NCBI's errors do, after the reports of the
    /// batches before, so that an error of NCBI's in their search comes first (line WQA D10
    /// round 4, 2026-11-20: psiblast's query without Karlin-Altschul parameters, blastp's
    /// subjects too short for `-searchsp`); the caller's own stops of an earlier batch replace it.
    pub(crate) scope_refusal: bool,
    /// Where `stop` is the program's set-up error of its batch's queries (`read_batches`'
    /// `set_up_error`: deltablast's PSSM engine), what NCBI meets before it
    /// (`psi_round::search_delta_batch` up to the failing query). `None` for every other stop.
    pub(crate) stop_set_up: Option<SetUpStop>,
    /// LOSAT's refusals of two queries of one scope with one id that the run's XML failure for its
    /// matrix name may take (`ScopeRefusal::xml_takes`), each with its batch (in `starts`): the
    /// reading went on past them, and the program's set-up of each batch decides whether the run
    /// stops there (`resolve_refusals`).
    pub(crate) xml_refusals: Vec<(usize, anyhow::Error)>,
}

impl QueryBatches {
    /// Where the batch of the searched query `query` starts: (first input record, first
    /// searched query). Every batch in `starts` holds at least one searched query.
    pub(crate) fn start_of(&self, query: usize) -> (usize, usize) {
        let after = self
            .starts
            .partition_point(|&(_, searched)| searched <= query);
        self.starts[after.saturating_sub(1)]
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471
    /// The finds of the `-subject` records `parsed` (their reports' records, by subject index) in
    /// the scope `scope` of a run under `-parse_deflines` that reads its queries, the input
    /// records `input` (the scope's numbers), before it searches, against the scope of its first
    /// batch (`QueryScopeSpan::Run`), for the run's reports `writers` of `program`
    /// (`SubjectFinds::resolve`): `None` where no batch is searched or no record is found. A refused
    /// find stops the run at the batch of its found query, as the read's refusal of the record did
    /// there, after the reports of the batches before, which write the other records' finds
    /// (`stop_at_refused_find`; line RG-XT item X7-6): a record found as a query of a later batch
    /// than the first is refused there, and shows as itself in the batches before; one whose id a
    /// query of a later batch has itself stops the run at the found query's batch, not at that
    /// one's (`SubjectFinds::resolve`; TBLASTN's at that one's, with
    /// `SubjectFinds::deferred_refusal` before it).
    ///
    /// Each format of the run is judged as its command line alone (`query_bioseq::per_format`,
    /// line RG item X7-2h; `refusals`, 1:1 with `writers.writers`): a refusal that the reports'
    /// writers make (`SubjectFinds::resolve`'s rules 2 and 3) is of a query of the first batch, so
    /// it stops the format's run alone before any row: it fails the call or that format alone, and
    /// the run goes on with the formats that stay. A refusal of the first batch that no writer
    /// makes (rule 1, the remap's mapper) is the run's: it fails the call at its first batch,
    /// under `FailsAlone` too (`query_bioseq::per_format_or_run_wide`, lead answer L12). A stop at
    /// a later batch (a find not in the first batch, no writer's) is every format's alike and
    /// stops the run there, as before; one that some of the call's formats do not make
    /// (`RefusedFind::formats`: an untitled query's, a find that the archive shows as itself, a
    /// query that the archive takes for another record) fails the formats that make it before the
    /// run's first batch, and the others go on.
    #[cold]
    #[inline(never)]
    pub(crate) fn resolve_run_finds<R: crate::report::query_bioseq::FormatRefusals + ?Sized>(
        &mut self,
        scope: &crate::seqid::id_scope::IdScope,
        parsed: &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
        input: &[FastaRecord],
        (writers, refusals): (&crate::report::query_bioseq::FoundWriters<'_>, &mut R),
        program: &str,
    ) -> Option<SubjectFinds> {
        let &first = self.starts.first()?;
        let scopes = self.query_scopes.as_ref()?;
        let record = |item: usize| {
            Some(crate::report::query_bioseq::QueryRecordRef::of(
                input.get(item)?,
            ))
        };
        // The first searched query of the batch of the found query's input record; past the
        // batches searched, none (an earlier stop holds).
        let (starts, input_done, searched_done) =
            (&self.starts, self.input_done, self.searched_done);
        let stop_of = |refused: &RefusedFind| {
            refused.query.map_or(first.1, |item| {
                if item >= input_done {
                    return searched_done;
                }
                let batch = starts.partition_point(|&(input, _)| input <= item);
                starts[batch.saturating_sub(1)].1
            })
        };
        let call = &writers.writers;
        let others_go_on =
            |refused: &RefusedFind| !call.iter().all(|writer| refused.formats.made_by(writer));
        // A walk of the formats `writers`: the finds and the later batch's stop where it refuses
        // a find at a later batch; `Err` where it refuses one of the first batch, or where other
        // formats of the call go on (not of the walk of no writer, which asks for the run's own
        // refusal).
        let walk = |writers: &crate::report::query_bioseq::FoundWriters<'_>,
                    _: crate::report::query_bioseq::FormatWalk|
         -> anyhow::Result<(SubjectFinds, Option<(usize, anyhow::Error)>)> {
            match SubjectFinds::resolve(
                scope,
                scopes.of_query(first.1),
                scopes.read_items(false),
                parsed.iter().enumerate().filter_map(|(index, subject)| {
                    Some((u32::try_from(index).ok()?, subject.as_deref()?))
                }),
                &record,
                writers,
                program,
            ) {
                Ok(finds) => Ok((finds, None)),
                Err(refused) => match stop_of(&refused) {
                    query
                        if query == first.1
                            || (!writers.writers.is_empty() && others_go_on(&refused)) =>
                    {
                        Err(refused.error)
                    }
                    query => Ok((*refused.found, Some((query, refused.error)))),
                },
            }
        };
        // Where every format has now failed alone, the call stops at its first batch too
        // (`query_bioseq::ended_if_all_failed`), as each format's run alone did, before the
        // batch's search strategy request and search (line RG item X7-2h PR 1, audit of the
        // `-subject` finds checks).
        let judged =
            crate::report::query_bioseq::per_format_or_run_wide(writers, &mut *refusals, walk);
        let (finds, stop) =
            match crate::report::query_bioseq::ended_if_all_failed(judged, &*refusals) {
                Ok(resolved) => resolved,
                // A format that fails the call, the run's refusal, or the end of a call whose
                // formats have all failed alone: the run stops at its first batch, as the
                // format's own run.
                Err(error) => (SubjectFinds::default(), Some((first.1, error))),
            };
        if let Some((query, error)) = stop {
            self.stop_at_refused_find(query, error);
        }
        // No batch is reported before the stop: no find is read.
        (!finds.is_empty() && !self.starts.is_empty()).then_some(finds)
    }

    /// Stops the run at the batch of its searched query `query` with `error`, LOSAT's refusal of a
    /// `-subject` record that the scope finds as that query (`resolve_run_finds`): the state that
    /// the read's refusal of the record left, which the run's query reading stopped at that batch
    /// (`QueryReading::Error`; the batch's reader messages go with it, the batches after it are not
    /// read). A query past the batches that the run searches changes nothing (an earlier stop
    /// holds).
    pub(crate) fn stop_at_refused_find(&mut self, query: usize, error: anyhow::Error) {
        if query >= self.searched_done || self.starts.is_empty() {
            return;
        }
        let batch = self
            .starts
            .partition_point(|&(_, searched)| searched <= query)
            .saturating_sub(1);
        let start = self.starts[batch];
        let warnings = self
            .warnings
            .get_mut(start.1)
            .map(std::mem::take)
            .unwrap_or_default();
        self.starts.truncate(batch);
        self.xml_refusals.retain(|&(at, _)| at < batch);
        self.input_done = start.0;
        self.searched_done = start.1;
        self.stop_batch = None;
        self.scope_refusal = false;
        self.stop_set_up = None;
        self.stop = Some((warnings, error));
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:259-262
    /// Where the searched queries of the run's first batch with a search strategy request end:
    /// the first searched batch, else the batch whose set-up fails (`stop_batch`); `None` when
    /// the run stops before it makes a query factory.
    pub(crate) fn first_request_end(&self) -> Option<usize> {
        match self.starts.first() {
            Some(_) => Some(self.searched_span(0).end),
            None => self.stop_batch.as_ref().map(|span| span.end),
        }
    }

    /// Where the searched queries end of the batch whose formatting NCBI fails for a matrix name
    /// its BLAST XML report data does not know (`blast_xml::matrix::XmlMatrixFailure`): the
    /// search strategy's last request (`StrategyExport::stop_after`). The batch of the run's first
    /// searched query (as `first_request_end`), or where the report is held
    /// (`XmlMatrixFailure::SecondQueryOrEnd`) of NCBI's next query of another Seq-id
    /// (`QueryScopes::xml_failing_query` of the batches' scopes); `None` when a held report fails
    /// at the run's end or the run stops before: every request that the run makes is written
    /// (probe K/k4f: `-subject` 13-16 with one query and an empty second batch wrote both requests
    /// and stopped with that batch's error).
    pub(crate) fn xml_matrix_request_end(&self, failure: XmlMatrixFailure) -> Option<usize> {
        match QueryScopes::xml_failing_query(self.query_scopes.as_ref(), failure).query() {
            Some(0) => self.first_request_end(),
            Some(query) => (query < self.searched_done).then(|| self.searched_span(query).end),
            None => None,
        }
    }

    /// The stops of LOSAT's refusals of two queries of one scope with one id, in the one form of
    /// every program (`refused_batch_error`, `export`: `-export_search_strategy`), where the
    /// program's own stops before have been acted on: each refusal that the run's XML failure may
    /// take (`xml_refusals`, in the order of the batches) stops the run at its batch unless
    /// `setup` (the program's set-up of the batch's records that NCBI's set-up reads with their own
    /// letters, with the batch's start: first input record, first searched query) passes, then the
    /// refusal that stopped the reading (`scope_refusal`) gives its stop. A stop replaces the
    /// batches from its own (`stop`; the batch's reader messages go with it).
    pub(crate) fn resolve_refusals(
        &mut self,
        export: bool,
        mut setup: impl FnMut((usize, usize), &[bool]) -> BatchSetUp,
    ) {
        for (batch, refusal) in std::mem::take(&mut self.xml_refusals) {
            // A stop of the program's before the batch has ended the batches there.
            let Some(&start) = self.starts.get(batch) else {
                break;
            };
            if let Err(error) = refused_batch_error(refusal, export, |first| setup(start, first)) {
                let warnings = std::mem::take(&mut self.warnings[start.1]);
                self.starts.truncate(batch);
                self.input_done = start.0;
                self.searched_done = start.1;
                self.stop_batch = None;
                self.scope_refusal = !error.is::<crate::cli::NativeError>();
                self.stop_set_up = None;
                self.stop = Some((warnings, error));
                return;
            }
        }
        if !self.scope_refusal {
            return;
        }
        let Some((warnings, refusal)) = self.stop.take() else {
            return;
        };
        let start = (self.input_done, self.searched_done);
        // With `-export_search_strategy` the request of a batch whose set-up fails holds the views
        // of its repeats (`QueryScopes::view_failing_batch`): the program writes it (`stop_batch`).
        // A refusal that the XML failure takes has no such failure (`ScopeRefusal::xml_takes`).
        if let Some(searched) = self
            .query_scopes
            .as_mut()
            .filter(|_| export)
            .and_then(|scopes| scopes.view_failing_batch(&refusal))
        {
            self.stop_batch = Some(start.1..start.1 + searched);
        }
        // The reading stopped at a refusal that the XML failure does not take, so `Ok` cannot come.
        let error = refused_batch_error(refusal, export, |first| setup(start, first))
            .expect_err("a refusal that the XML failure takes does not stop the reading");
        self.scope_refusal = !error.is::<crate::cli::NativeError>();
        self.stop_set_up = None;
        self.stop = Some((warnings, error));
    }

    /// The searched queries before this one that IDENTITY's reset of the composition mode warns
    /// (`reset`): the first batch's (`searched_done` with one batch or none), as NCBI resets the
    /// options that every batch reuses at the first batch; none without the reset.
    pub(crate) fn identity_warned(&self, reset: bool) -> usize {
        if !reset {
            return 0;
        }
        self.starts
            .get(1)
            .map_or(self.searched_done, |&(_, searched)| searched)
    }

    /// The searched queries of the batch of the searched query `query`.
    pub(crate) fn searched_span(&self, query: usize) -> std::ops::Range<usize> {
        let after = self
            .starts
            .partition_point(|&(_, searched)| searched <= query);
        let end = self
            .starts
            .get(after)
            .map_or(self.searched_done, |&(_, searched)| searched);
        self.start_of(query).1..end
    }

    /// The input records of the batch of the searched query `query` (those that NCBI's reader
    /// adds to the scope with it, `searched_span`'s batch).
    pub(crate) fn input_span(&self, query: usize) -> std::ops::Range<usize> {
        let after = self
            .starts
            .partition_point(|&(_, searched)| searched <= query);
        let end = self
            .starts
            .get(after)
            .map_or(self.input_done, |&(input, _)| input);
        self.start_of(query).0..end
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2363-2394
    /// The first searched query of the held report whose results the result of the searched query
    /// `query` joins (the query of NCBI's `m_AccumulatedResults[0]`, the report's lead, whose
    /// Seq-id the later results match to join): `query`, or the first of the queries before it, of
    /// its batch or of earlier ones, whose results it joins (`XmlShow::joins_held`, the one owner
    /// of the joins); `query` itself without the run's scopes (no `-parse_deflines`: each query's
    /// generated local id is its own). The report shows another query (`report_query`).
    pub(crate) fn held_lead(&self, query: usize) -> usize {
        let scopes = self.query_scopes.as_ref();
        let mut lead = query;
        while lead > 0 && QueryScopes::xml_show(scopes, lead).joins_held {
            lead -= 1;
        }
        lead
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2367-2373
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2395-2401
    /// The searched query whose id, title and length the held report led by the searched query
    /// `lead` (`held_lead`) shows, NCBI's `m_AccumulatedQueries[0]`: the first query of the lead's
    /// batch whose Seq-id matches the lead's (`XmlShow::label`, else the lead itself), so the
    /// batch's first query where that one matches (R7c3 cells `b2`/`b4`) and the lead where the
    /// report starts in an earlier batch with the lead first there (R7c cell `k1`).
    pub(crate) fn report_query(&self, lead: usize) -> usize {
        QueryScopes::xml_show(self.query_scopes.as_ref(), lead)
            .label
            .unwrap_or(lead)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:466-540
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2376-2394
    /// With rounds (deltablast's `-num_iterations 0`, whose batches hold several queries), whether
    /// the first query's later rounds, which NCBI formats after the round 1 of every query of the
    /// batch of the searched queries `span`, join the held report that the batch's round 1s end
    /// with (`dropped_run`): where the first query's Seq-id matches that report's lead's
    /// (`held_lead` of the batch's last query, `QueryScopes::first_matches_lead`), as the whole
    /// batch's first query of a run that starts there (R7c3 cells `a1`-`a8`) or the batch's first
    /// query before a run of another query (cells `b1`-`b4`). That report then holds them and is
    /// made after NCBI drops the batch; else the later rounds make it in the scope and lead their
    /// own.
    pub(crate) fn rounds_join(&self, span: std::ops::Range<usize>) -> bool {
        span.len() > 1 && QueryScopes::first_matches_lead(self.query_scopes.as_ref(), span.start)
    }

    /// With rounds, the queries whose round 1 is in the report that ends the batch of several
    /// searched queries `span` (the `ScopeRecords::dropped` of each round 1's call), as the batch's
    /// first query's round 1 decides (`first_aligned`: whether it has alignments, `None` before
    /// its outcome): the batch's trailing joined run (`dropped_run`) where that query has no later
    /// round or its later rounds join the run's report (`rounds_join`); else none, as its later
    /// rounds make that report in NCBI's scope and end the batch with a report of their own.
    pub(crate) fn rounds_dropped_run(
        &self,
        span: std::ops::Range<usize>,
        first_aligned: Option<bool>,
    ) -> Option<DroppedRun> {
        match first_aligned {
            Some(false) => Some(self.dropped_run(span)),
            _ if self.rounds_join(span.clone()) => Some(self.dropped_run(span)),
            _ => None,
        }
    }

    /// The `DroppedRun` of the batch of the searched queries `span` (not empty): from the first of
    /// its queries whose results the held report of its last query holds (`held_lead`, the
    /// batch's first where that report starts in an earlier batch) to its end.
    pub(crate) fn dropped_run(&self, span: std::ops::Range<usize>) -> DroppedRun {
        DroppedRun {
            start: self.held_lead(span.end - 1).max(span.start),
            end: span.end,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2363-2394
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291
/// The searched queries of a batch whose results NCBI's XML2 and JSON formatter shows in the held
/// report that it makes after it dropped the batch from its scope (`ResetScopeHistory`; the next
/// batch's first result that does not join the report, or the epilog, makes it): the batch's
/// trailing joined run (`QueryBatches::dropped_run`), a run of one query where its last query's
/// result joins no result of the batch before it. Each result of the run is formatted after the
/// drop: the scope is asked for the Seq-align's query id, its own Seq-loc id
/// (`blast_engine::refuse_held_xml2_reports`), and the report shows the id, title and length of
/// its first query (`QueryBatches::held_lead`). A result that joins a held report of an earlier
/// batch while its own batch is in NCBI's scope is not in it (the query of its `Hsp`s is its own
/// record, R7c cell `k1_unv_ref_f15`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct DroppedRun {
    start: usize,
    end: usize,
}

impl DroppedRun {
    /// The run of the one searched query `query` (deltablast's batch with rounds: its first
    /// query's later rounds end it, in the report of its batch's round 1s where
    /// `QueryBatches::rounds_join`).
    pub(crate) fn one(query: usize) -> Self {
        Self {
            start: query,
            end: query + 1,
        }
    }

    /// The run's searched queries.
    pub(crate) fn queries(self) -> std::ops::Range<usize> {
        self.start..self.end
    }

    /// Whether the run holds the searched query `query`.
    pub(crate) fn contains(self, query: usize) -> bool {
        self.queries().contains(&query)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-171
// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:378-380
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:632-652
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1013-1025
/// Reads the query batches as NCBI's loop reads them (`input` and `searched` are the
/// records read and the queries searched, `seq_range::cut_queries`): a batch counts the
/// whole records up to the batch size, and the reader's messages of its records come
/// before the report of its first searched query. The run stops at the first batch that
/// NCBI fails, after the reports of the batches before (without the epilog) and the
/// messages of that batch's records:
/// - the reading ends there with a reader error (or LOSAT's rejection of a Seq-id line);
/// - the batch has no query (a batch size of 0, a batch of records that `-query_loc`
///   skips, or a batch that an `eEOF` ends before its first record): `Empty
///   CBlastQueryVector`;
/// - the batch's query splitter, made before its setup, cannot convert `CHUNK_SIZE` or (where
///   it splits, `reads_overlap`: not RPS-BLAST) `OVERLAP_CHUNK_SIZE`
///   (`app::check_query_split_environment`): the first batch stops there;
/// - every query of the batch has no letters: the context of a protein query is valid at
///   the set-up exactly when it has letters, so NCBI's set-up fails with one `Sequence
///   contains no data` per query (`GetMessage` puts the severity first) and `CATCH_ALL`
///   writes `BLAST engine error: ` (exit 3).
///
/// A batch whose queries have letters but no Karlin-Altschul parameters is set up and not
/// searched (`run_resolved_in_pool`).
///
/// Under `-parse_deflines` (`query_scopes`, without a batch yet) each batch that NCBI searches
/// adds its records to the scopes (`QueryScopes::add_batch`); LOSAT's refusal of two of one scope
/// with one id stops the run at that batch (`QueryBatches::scope_refusal`), after the batch's
/// errors of NCBI's own reading (a batch that NCBI does not search reports nothing of its scope),
/// unless the run's XML failure for its matrix name may take it (`ScopeRefusal::xml_takes`): the
/// reading then goes on, and the program's set-up of the batch decides
/// (`QueryBatches::xml_refusals`, `resolve_refusals`).
pub(crate) fn read_query_batches(
    input_records: &[FastaRecord],
    searched: &[FastaRecord],
    input: &crate::blastinput::seq_range::QueryInput,
    reading: QueryReading,
    batch_size: u32,
    reads_overlap: bool,
    query_scopes: Option<QueryScopes>,
) -> QueryBatches {
    read_batches(
        input_records,
        searched,
        input,
        reading,
        batch_size,
        &|batch| {
            crate::blastinput::app::check_query_split_environment(false, reads_overlap)
                .err()
                .or_else(|| no_data_batch_error(batch))
        },
        &|_, _, _| None,
        query_scopes,
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:468
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_impl.cpp:88-92
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:636-649
/// psiblast's query batches (`read_query_batches` with a batch size of 1): a batch holds one
/// query with letters and the queries without letters before it. Each batch is a `CPsiBlast` of
/// its own, which takes exactly one query: a batch of several (a query without letters and the
/// next) stops the run with `BLAST engine error: PSI-BLAST only accepts one protein sequence as
/// query` (exit 3). A batch of one query without letters (the last records, or a `-query_loc`
/// interval that starts just past its record's end) crashes NCBI 2.17.0's psiblast (SIGSEGV);
/// LOSAT rejects it there. A query whose Karlin-Altschul parameters cannot be computed stops the
/// run at its batch too (`blast_engine.rs` `search_after_formatter`). The query splitter of the
/// batch's search (`CPsiBlast::Run`, after the constructor's check) stops the first batch where it
/// cannot convert `CHUNK_SIZE` or `OVERLAP_CHUNK_SIZE` (`app::check_query_split_environment`).
///
/// With `-phi_pattern` and one round (`phi_local`) NCBI searches each batch with `CLocalBlast`, not
/// `CPsiBlast`: a batch of a query without letters and the next is PHI-BLAST's search of the
/// batch (`phi_hooks::PhiBatch`), and a batch of queries without letters only stops the run with
/// blastp's error of its set-up (`read_query_batches`: `Sequence contains no data`, exit 3).
/// With rounds against `-subject` (`PsiblastPhi::SubjectRounds`) every batch fails first at
/// NCBI's second `SetOptions` of the rounds (`Empty CBlastQueryVector`, exit 3), before
/// `CPsiBlast` takes it.
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:211-258
pub(crate) fn read_psiblast_query_batches(
    input_records: &[FastaRecord],
    searched: &[FastaRecord],
    input: &crate::blastinput::seq_range::QueryInput,
    reading: QueryReading,
    query_scopes: Option<QueryScopes>,
    phi: PsiblastPhi,
) -> QueryBatches {
    read_batches(
        input_records,
        searched,
        input,
        reading,
        1,
        &|batch| {
            match phi {
                PsiblastPhi::Local => {
                    return crate::blastinput::app::check_query_split_environment(false, true)
                        .err()
                        .or_else(|| no_data_batch_error(batch));
                }
                PsiblastPhi::SubjectRounds => {
                    return Some(crate::blastinput::app::engine_error(
                        "Empty CBlastQueryVector",
                    ));
                }
                PsiblastPhi::None => {}
            }
            psiblast_batch_error(batch).or_else(|| {
                crate::blastinput::app::check_query_split_environment(false, true).err()
            })
        },
        &|_, _, _| None,
        query_scopes,
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:211-229
// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
/// How psiblast's `-phi_pattern` sets up a query batch (`read_psiblast_query_batches`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PsiblastPhi {
    /// No pattern, or rounds against a database: `CPsiBlast` takes the batch.
    None,
    /// One round (`phi_local`): PHI-BLAST's search of the batch (`CLocalBlast`).
    Local,
    /// Rounds against `-subject`: NCBI's second `SetOptions` reads the `-subject` set again from
    /// the stream that it read to its end, so the batch fails there, before `CPsiBlast` checks it.
    SubjectRounds,
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:236-242
// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:83-135
/// deltablast's query batches (`read_query_batches` with deltablast's batch size: NCBI's 10000
/// letters or `BATCH_SIZE`, 1 with `-num_iterations` above 1). The domain search, an RPS-BLAST
/// search of the whole batch, comes first: its query splitter, then its set-up, which fails as
/// blastp's where no query of the batch has a valid context (every query without letters, or read
/// past the end of the earlier record whose ids it repeats: `QueryScopes::add_batch_records`).
/// Then the PSSM engine makes each query's profile in batch order and fails the batch at its
/// first query without letters or read past that end (`deltablast_pssm_error`). A batch the
/// scopes refuse keeps its refusal before any set-up error, as rpsblast's: the domain search's
/// lines (an alias's id list, a title's reopen) come from the hits of letters that NCBI's scope
/// picks for a record LOSAT cannot follow.
pub(crate) fn read_deltablast_query_batches(
    input_records: &[FastaRecord],
    searched: &[FastaRecord],
    input: &crate::blastinput::seq_range::QueryInput,
    reading: QueryReading,
    batch_size: u32,
    query_scopes: Option<QueryScopes>,
) -> QueryBatches {
    read_batches(
        input_records,
        searched,
        input,
        reading,
        batch_size,
        &|batch| {
            crate::blastinput::app::check_query_split_environment(false, true)
                .err()
                .or_else(|| no_data_batch_error(batch))
        },
        &deltablast_pssm_error,
        query_scopes,
    )
}

/// A program's set-up error of a batch, with the query that fails (counted from the batch's
/// first): its searched queries, the run's number of the first, the repeats among them
/// (`QueryScopes::repeats_in`).
type SetUpError =
    dyn Fn(&[FastaRecord], usize, &[(usize, RepeatQuery)]) -> Option<(usize, anyhow::Error)>;

/// `read_query_batches`, where the batch errors after those of NCBI's batch reader (a reader
/// error, `Empty CBlastQueryVector`) are `batch_error` of the batch's searched queries, then, once
/// the scopes have taken the batch, `set_up_error` of those queries (`SetUpError`): the errors of a
/// set-up that reads the queries as NCBI's scope holds them (deltablast's PSSM engine). Where the
/// scopes refuse the batch (not as the run's XML failure may take it), the refusal stands before
/// any set-up error: a batch that NCBI's PSSM engine fails runs the steps before it, the batch's
/// domain search over every query, whose hits and lines a record the scopes cannot follow
/// decides with letters LOSAT does not know (fix round 1 of line RL4 item
/// deltablast-rpsdb-nomatrix-row, NCBI 2.17.0 probes `u4`, `u5`, `u6`).
#[allow(clippy::too_many_arguments)]
fn read_batches(
    input_records: &[FastaRecord],
    searched: &[FastaRecord],
    input: &crate::blastinput::seq_range::QueryInput,
    mut reading: QueryReading,
    batch_size: u32,
    batch_error: &dyn Fn(&[FastaRecord]) -> Option<anyhow::Error>,
    set_up_error: &SetUpError,
    mut query_scopes: Option<QueryScopes>,
) -> QueryBatches {
    let mut warnings: Vec<Vec<u8>> = vec![Vec::new(); searched.len()];
    let mut starts = Vec::new();
    // Whether what ended the reading after the records (`reading`) has come.
    let mut reading_ended = false;
    let mut input_start = 0;
    // NCBI's reader's count of the records into the batches (`BatchCount`).
    let mut count = BatchCount::of(query_scopes.as_ref());
    // The refusals that the run's XML failure may take (`QueryBatches::xml_refusals`).
    let mut xml_refusals = Vec::new();
    // The reader is at the end of its input after the last record, unless an `eEOF` or an
    // error ends the reading there; that comes in the batch being read when the records
    // run out before the batch reaches its size, and otherwise in a batch of its own.
    while input_start < input.input_lengths.len()
        || (reading.reads_past_records() && !reading_ended)
    {
        let (input_end, reached_size) = BatchCount::next_batch(
            count.as_mut(),
            &|record| input_records[record].believed_shared(),
            &input.input_lengths,
            &input.skipped,
            input_start,
            batch_size,
        );
        let std::ops::Range { start, end } = input.searched_in(input_start..input_end);
        let reading_ends_here =
            input_end == input.input_lengths.len() && !reached_size && reading.reads_past_records();
        // `CFastaReader` writes its messages about a batch's records (their lines and
        // titles) when it reads them, after the report of the batch before.
        let mut batch_warnings: Vec<u8> = input_records[input_start..input_end]
            .iter()
            .flat_map(|record| record.warnings.iter().copied())
            .collect();
        let mut stop_error = None;
        if reading_ends_here {
            reading_ended = true;
            if let QueryReading::Error {
                error,
                warnings: error_warnings,
            } = std::mem::replace(&mut reading, QueryReading::End)
            {
                batch_warnings.extend_from_slice(&error_warnings);
                stop_error = Some(error.into_app_error());
            }
        }
        if stop_error.is_none() && start == end {
            stop_error = Some(crate::blastinput::app::engine_error(
                "Empty CBlastQueryVector",
            ));
        }
        let mut stop_batch = None;
        if stop_error.is_none() {
            stop_error = batch_error(&searched[start..end]);
            if stop_error.is_some() {
                stop_batch = Some(start..end);
                if let Some(scopes) = query_scopes.as_mut() {
                    let records = (input_records, &input.skipped[..]);
                    scopes.add_stopped_batch(records, input_start..input_end, start);
                }
            }
        }
        if let Some(error) = stop_error {
            return QueryBatches {
                warnings,
                input_done: input_start,
                searched_done: start,
                starts,
                stop: Some((batch_warnings, error)),
                stop_batch,
                query_scopes,
                scope_refusal: false,
                stop_set_up: None,
                xml_refusals,
            };
        }
        // LOSAT's refusal, which the records alone decide, stops the run at this batch before its
        // search, after the reports of the batches before and the messages of its records, as
        // NCBI's errors of a batch do (`QueryBatches::scope_refusal`; drop-in survey DECISIONS 44,
        // the Owner's 2026-11-03 (b): no check before the search, extended to each program,
        // Owner-delegated; the form the Owner chose for TBLASTX's X2c refusal, Q-X2c, 2026-11-16).
        // An error of NCBI's in the search of a batch before comes first (line WQA D10 round 4,
        // 2026-11-20). A refusal that the run's
        // XML failure for its matrix name may take (`ScopeRefusal::xml_takes`) waits for the
        // program's set-up of the batch (`QueryBatches::resolve_refusals`), and the reading goes on
        // as NCBI's does where the set-up passes.
        let mut refused = false;
        if let Some(scopes) = query_scopes.as_mut() {
            let batch = input_start..input_end;
            let records = (input_records, &input.skipped[..]);
            if let Err(refusal) = scopes.add_batch_of(records, batch, start) {
                refused = true;
                if ScopeRefusal::of(&refusal).is_some_and(ScopeRefusal::xml_takes) {
                    xml_refusals.push((starts.len(), refusal));
                } else {
                    return QueryBatches {
                        warnings,
                        input_done: input_start,
                        searched_done: start,
                        starts,
                        stop: Some((batch_warnings, refusal)),
                        stop_batch: None,
                        query_scopes,
                        scope_refusal: true,
                        stop_set_up: None,
                        xml_refusals,
                    };
                }
            }
        }
        // NCBI made the batch's query factory before this set-up (`stop_batch`).
        let repeats = QueryScopes::repeats_in(query_scopes.as_ref(), start..end);
        if let Some((at, error)) = (!refused)
            .then(|| set_up_error(&searched[start..end], start, repeats))
            .flatten()
        {
            return QueryBatches {
                warnings,
                input_done: input_start,
                searched_done: start,
                starts,
                stop: Some((batch_warnings, error)),
                stop_batch: Some(start..end),
                query_scopes,
                scope_refusal: false,
                stop_set_up: Some(SetUpStop { at }),
                xml_refusals,
            };
        }
        warnings[start].extend_from_slice(&batch_warnings);
        starts.push((input_start, start));
        input_start = input_end;
    }
    QueryBatches {
        warnings,
        input_done: input_start,
        searched_done: searched.len(),
        starts,
        stop: None,
        stop_batch: None,
        query_scopes,
        scope_refusal: false,
        stop_set_up: None,
        xml_refusals,
    }
}

/// The error of a blastp or tblastn batch whose queries all have no letters: one `Sequence
/// contains no data` per query (`read_query_batches`).
fn no_data_batch_error(batch: &[FastaRecord]) -> Option<anyhow::Error> {
    if !batch.iter().all(|record| record.seq().is_empty()) {
        return None;
    }
    Some(
        crate::report::query_warnings::each_query_error(NO_DATA_MESSAGE.as_bytes(), batch.len())
            .into(),
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:105-130
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_psi_priv.c:861-877
/// The error of deltablast's PSSM engine for a batch whose domain search was set up
/// (`read_deltablast_query_batches`; `batch`: its searched queries, the first the run's `first`,
/// and the repeats among them): the engine makes each query's profile in batch order, and the first
/// query without letters fails with `Bad argument to function detected` (exit 3; NCBI 2.17.0,
/// probes `e1s`, `e2_0`, `ees`, `see` of line PS item PS13a's fix round 1), the first read past the
/// end of the earlier record whose ids it repeats (`RepeatQuery::past_end`, whose sequence holds
/// gap residues there) with `Gap found in query sequence` (probe 5 of line RG-KB item 7d, rows
/// `deltablast.*.it1`).
/// The failing query comes with the error (counted from the batch's first: `SetUpStop::at`); the
/// queries before it, whose letters this reading does not judge, have their own steps first
/// (`psi_round::search_delta_batch`).
fn deltablast_pssm_error(
    batch: &[FastaRecord],
    first: usize,
    repeats: &[(usize, RepeatQuery)],
) -> Option<(usize, anyhow::Error)> {
    let past_end = |at: usize| {
        repeats
            .iter()
            .any(|&(query, repeat)| query == first + at && repeat.past_end.is_some())
    };
    for (at, record) in batch.iter().enumerate() {
        if record.seq().is_empty() {
            return Some((
                at,
                crate::blastinput::app::engine_error("Bad argument to function detected"),
            ));
        }
        if past_end(at) {
            return Some((
                at,
                crate::blastinput::app::engine_error("Gap found in query sequence"),
            ));
        }
    }
    None
}

/// The error of a psiblast batch that `CPsiBlast` does not take (`read_psiblast_query_batches`).
fn psiblast_batch_error(batch: &[FastaRecord]) -> Option<anyhow::Error> {
    match batch {
        [query] if query.seq().is_empty() => Some(anyhow::anyhow!(
            "a query without letters alone in its batch (a last record without residues, or a -query_loc interval that starts just past the end of its record), with which NCBI BLAST+'s psiblast crashes, is not supported by LOSAT's PSIBLAST"
        )),
        [_] => None,
        _ => Some(crate::blastinput::app::engine_error(
            "PSI-BLAST only accepts one protein sequence as query",
        )),
    }
}

/// How the reading of the queries of a search ended, after its records.
#[derive(Debug)]
pub(crate) enum QueryReading {
    /// The records of `run_local`: an input without records is NCBI's `Query is Empty!`
    /// (the inputs of the ABI are read as regular files).
    Records,
    /// The CLI's reader reached the end of its input (`CBlastInput::End()`); without
    /// records, no query batch is read.
    End,
    /// The CLI's reader found only blank and comment lines where it expected a record
    /// (`eEOF`), which ends the batch being read.
    BlankLines,
    /// The CLI's reader failed on the record after the last one read (a reader error, or
    /// LOSAT's explicit rejection of a line that NCBI would fetch as a Seq-id), after
    /// writing `warnings`.
    Error { error: ReadError, warnings: Vec<u8> },
}

impl QueryReading {
    /// Whether NCBI's reader reads on after the last record (`End()` is false): an `eEOF`
    /// or an error then comes in the batch being read.
    pub(crate) fn reads_past_records(&self) -> bool {
        matches!(self, QueryReading::BlankLines | QueryReading::Error { .. })
    }
}

/// NCBI's message for a query or subject without letters.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup.hpp:190-198
pub(crate) const NO_DATA_MESSAGE: &str = "Sequence contains no data";

// NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:711-715
/// The text of NCBI's exception where a read of a query's interval passes the end of the record
/// whose letters it reads (`SetUpRead::PastFirst`), before the position in the interval.
pub(crate) const PAST_FIRST_MESSAGE: &str = "CSeqVector_CI: cannot locate segment at";

#[cfg(test)]
#[path = "query_batch_tests.rs"]
mod tests;
