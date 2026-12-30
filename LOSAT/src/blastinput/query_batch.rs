//! Query batches of a search (NCBI `CBlastInput::GetNextSeqBatch`).

use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::blastinput::fasta_reader::{FastaRecord, ReadError};
use crate::report::blast_xml::matrix::XmlMatrixFailure;
use crate::report::query_bioseq::HolderRecord;

mod dust_binds;
mod scope_feed;
pub(crate) use dust_binds::{none_loaded, DustAsks, EarlierQuery, ScopeSubjects};
pub(crate) use scope_feed::{give_loaded, ToldLines};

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

/// Whether every report of the `-outfmt` values `outfmts` of a `-subject` search looks the records
/// that it shows up in NCBI's scope: outfmt 8, 9 and 12 write the Seq-aligns alone.
pub(crate) fn outfmts_look_records_up<O: AsRef<[u8]>>(
    outfmts: impl IntoIterator<Item = O>,
) -> bool {
    use crate::blastinput::app::parse_formatting_string;
    outfmts.into_iter().all(|outfmt| {
        parse_formatting_string(outfmt).is_ok_and(|choice| !matches!(choice.number, 8 | 9 | 12))
    })
}

/// Whether no report of the `-outfmt` values `outfmts` of a `-subject` search looks a record that it
/// shows up in NCBI's scope (`outfmts_look_records_up`; the archive, outfmt 11, writes every record).
pub(crate) fn outfmts_look_no_record_up<O: AsRef<[u8]>>(
    outfmts: impl IntoIterator<Item = O>,
) -> bool {
    !(outfmts.into_iter()).any(|outfmt| outfmts_look_records_up([outfmt]))
}

/// Whether no report of the `-outfmt` values `outfmts` writes a query's own Seq-id where NCBI's scope
/// finds an earlier query for it: the Seq-aligns (outfmt 8, 9 and 12) and the archive (11) do.
pub(crate) fn outfmts_write_found_queries<O: AsRef<[u8]>>(
    outfmts: impl IntoIterator<Item = O>,
) -> bool {
    use crate::blastinput::app::parse_formatting_string;
    outfmts.into_iter().all(|outfmt| {
        parse_formatting_string(outfmt)
            .is_ok_and(|choice| !matches!(choice.number, 8 | 9 | 11 | 12))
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
///
/// The one reader of the query records under `-parse_deflines` (line RG-XT item
/// pp-names-distinct-bioseq, the cost round of its p4ab): each record is read once, here, for the
/// count and for the scopes of the queries (`QueryScopes`), which take what the count read of the
/// batch (`take_counted`, `CountedBatch`) instead of reading its records again, in every
/// program's batch loop: the count meets each record with its scope (`QueryScope::meetings`)
/// and adds it there as the scopes add it (`QueryScope::add`, with LOSAT's refusal of a record
/// whose id another record of the scope has; `name`: the name in that refusal). The count adds
/// each batch's records to a part of its own (`scope`, from the batch's first record): with the
/// batch's span that part is the batch's scope; with the run's span it asks the records before
/// the batch of the run's scope of `QueryScopes` (`QueryScopes::run_scope`, the `run` of `count`),
/// which takes the part where the batch joins it (`QueryScope::absorb`), so that the run's records
/// are kept once for both readers (review 3 of the item, F7). A count of the run's span that no
/// scopes take from (`later_batch_meets_earlier`, TBLASTX's plan of its batch pipe) keeps them
/// itself in its one scope (`alone`), as every count of the run did before.
#[derive(Debug, Clone)]
pub(crate) struct BatchCount {
    span: QueryScopeSpan,
    program: &'static str,
    name: &'static str,
    /// The part of the batch being counted: the batch's scope (`QueryScopeSpan::Batch`), or the
    /// batch's records of the run's scope (`QueryScope::first`: the batch's first record); of a
    /// count `alone`, the run's records.
    scope: QueryScope,
    /// Whether the count keeps the run's records itself (`scope`, from the run's first record):
    /// with the run's span, the count was given no scope of the run (`count`'s `run`).
    alone: bool,
    /// Scratch buffer for `scope_keys` reused across `count` calls to avoid per-record allocation.
    keys: Vec<u64>,
    /// Scratch buffer of the handles of a record's ids (`seqid::relation::query_handle_into`),
    /// reused across `count` calls.
    handles: crate::seqid::relation::RecordHandles,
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
    /// `Meets::Other`) or is first with the handle of an own key that an earlier record holds by
    /// another handle.
    met_before: bool,
    /// What the count read of the records of the batch being counted (since `next_batch` began
    /// it or `take_counted` took the one before), for the batch's scope in `QueryScopes`.
    batch: CountedBatch,
    /// Once a record is counted otherwise than the own keys of the ids alone count it
    /// (`QueryScope::meetings`), so that the batches that they alone would cut are not the count's
    /// from there on: with the batch's span, every record since that record's batch began, by its
    /// keys (`by_key`). Empty with the run's span, whose keys are one scope's whatever the cuts.
    keyed: Option<Box<QueryScope>>,
    /// The letters of the batch being counted as the own keys alone count them, and the size of a
    /// batch (`sized`; without one no batch of theirs ends before the count's): their first batch
    /// after `keyed` is the count's up to `key_cut`.
    key_letters: usize,
    batch_size: usize,
    /// Whether a batch of either count has ended since `keyed`: until then both read the same
    /// records as one batch, and what the own keys alone tell of a record is `meetings`'.
    key_cut: bool,
    /// Whether the first batch of the own keys after `keyed` ends with the record just counted.
    key_ends_here: bool,
    /// Whether the size of each batch follows the search of the one before (`with_sizes`).
    size_follows: bool,
    /// The handles of the batch's ids that a record of a batch before holds in another form, of
    /// which the log of the run's scope does not know yet which query they are
    /// (`dust_binds::note_unfollowed`).
    unfollowed: Vec<Vec<u8>>,
    /// Whether `unfollowed` is asked: of a loop that reads its batches by the scope's log
    /// (`QueryScopes::count_dusted`).
    follows: bool,
}

/// What a `BatchCount` read of the records of one batch, its one reader, for the batch's scope in
/// `QueryScopes` (`QueryScopes::add_batch_records`, which reads no record again): how each record
/// met its scope (`RecordRead`, of the records whose read is not that of a new record alone), the
/// first refusal of the batch and whether it is one that NCBI's set-up does not follow, and the
/// count's part of the batch (`BatchCount::take_counted` moves it here): with
/// `QueryScopeSpan::Batch` the batch's scope itself, which the count made of the batch's records
/// alone, with `QueryScopeSpan::Run` the batch's records, which the run's scope takes. Per batch:
/// the count begins a new one with each batch (`BatchCount::next_batch`), and the scopes drop the
/// one they took with the batch. An ordinary run (no record meets another) keeps no read and
/// allocates nothing more here.
#[derive(Clone, Debug, Default)]
pub(crate) struct CountedBatch {
    /// The records counted: every record of the batch, those without ids of their own and those
    /// that a `-query_loc` range skips among them.
    records: usize,
    /// By the record's place in the batch (ascending), the reads that are not `RecordRead::NEW`.
    reads: Vec<(usize, RecordRead)>,
    /// LOSAT's refusal of the batch's first record whose id another record of the scope has
    /// (`QueryScope::add`; the repeat of one earlier record by a record that a `-query_loc` range
    /// skips is none, decision KB-B52-R1): its message.
    refusal: Option<String>,
    /// Whether a refusal of the batch is of a record that is not a repeat NCBI's set-up follows
    /// (`SetUpRead::InFirst`, `SetUpRead::PastFirst`): such a refusal stays, and the records after
    /// it are added whatever the scope holds (`QueryScope::add_after_refusal`).
    unexplained: bool,
    /// Whether the refusal is of a record that the scope has taken for one that is no query, or may
    /// have (`refuse_asked`).
    asked: bool,
    /// The count's part of the batch: with `QueryScopeSpan::Batch` the scope of the batch's
    /// records alone, which `QueryScopes` keeps as its batch's, with `QueryScopeSpan::Run` the
    /// batch's records, which the run's scope takes (`QueryScopes::add_batch_records`,
    /// `QueryScope::absorb`).
    scope: Option<QueryScope>,
    /// Where the first batch that the own keys of the ids alone cut elsewhere (`BatchCount::keyed`)
    /// ends within this one: the records before.
    key_end: Option<usize>,
    /// The name in the refusal (`BatchCount::name`), which is the scopes' (`QueryScopes::name`).
    name: &'static str,
}

/// How a record that a `BatchCount` counted met the records of its scope before it, as the scopes
/// of the queries read it (`CountedBatch`): `meets` (`Meets::New` for a record without ids of its
/// own), whether an earlier id of the scope may be one of the record's in another form
/// (`QueryScope::add_version_form`, `QueryHandles::add`), and `by_key`: how the record meets them
/// by the own keys of the ids alone, where that is another meeting (`QueryScope::meetings`): what
/// the handles alone tell of the record (`QueryScopes::handles_decide`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct RecordRead {
    meets: Meets,
    other_form: bool,
    by_key: Option<Meets>,
}

impl RecordRead {
    /// The read of a record first in the scope with its ids, or without ids of its own.
    const NEW: Self = Self {
        meets: Meets::New,
        other_form: false,
        by_key: None,
    };
}

impl BatchCount {
    /// The count of a search whose scopes are `scopes` (`None` without `-parse_deflines`, whose
    /// records count their own letters), with the scopes' span, program and name.
    pub(crate) fn of(scopes: Option<&QueryScopes>) -> Option<Self> {
        scopes.map(|scopes| {
            let count = Self::new(scopes.span, scopes.program);
            count.named(scopes.name)
        })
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
            name: program,
            scope: QueryScope::default(),
            alone: false,
            keys: Vec::new(),
            handles: crate::seqid::relation::RecordHandles::default(),
            #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
            met: false,
            batch_first: None,
            met_before: false,
            batch: CountedBatch::default(),
            keyed: None,
            key_letters: 0,
            batch_size: usize::MAX,
            key_cut: false,
            key_ends_here: false,
            size_follows: false,
            unfollowed: Vec::new(),
            follows: false,
        }
    }

    /// The count of batches of `batch_size` letters (`key_letters`).
    pub(crate) fn sized(&mut self, batch_size: usize) {
        self.batch_size = batch_size;
    }

    /// The count of the batches of a loop with the sizes `sizes` (`size_follows`).
    pub(crate) fn with_sizes(mut self, sizes: &LoopBatchSizes) -> Self {
        self.size_follows = matches!(sizes, LoopBatchSizes::Mixed { .. });
        self
    }

    /// The count whose refusals name `name`, as the scopes' (`QueryScopes::named`).
    pub(crate) fn named(mut self, name: &'static str) -> Self {
        self.name = name;
        self
    }

    /// The letters by which NCBI's reader counts a record with the ids `believed` (`None`: an id
    /// of the reader's own) and `length` letters into its batch, 0 where a `-query_loc` range
    /// skips it (`skipped`); the record joins the scope either way, with its number there (every
    /// record has one, as in `QueryScopes`). How it met the scope is noted for the batch's scope
    /// in `QueryScopes` (`CountedBatch`, `take_counted`), where it is not a new record's. `run`:
    /// with the run's span, the run's scope of the queries (`QueryScopes::run_scope`), whose
    /// records before the batch's are the scope's before the count's part; `None` in a count that
    /// no scopes take from, which keeps them itself (`alone`), and with the batch's span.
    pub(crate) fn count(
        &mut self,
        believed: Option<&BelievedIds>,
        length: usize,
        skipped: bool,
        run: Option<&QueryScope>,
    ) -> usize {
        let own = if skipped { 0 } else { length };
        let place = self.batch.records;
        self.batch.records += 1;
        let number = self.scope.next_record();
        self.scope.records += 1;
        let earlier = match self.span {
            QueryScopeSpan::Batch => None,
            QueryScopeSpan::Run => {
                self.alone = run.is_none();
                run
            }
        };
        let Some(believed) = believed else {
            self.note_key_letters(own);
            return own;
        };
        self.handles.make(&believed.ids);
        let mut meetings = |handles: &crate::seqid::relation::RecordHandles| {
            (self.scope).meetings(earlier, believed, handles, self.program, &mut self.keys)
        };
        let (mut meets, mut by_key) = meetings(&self.handles);
        let apart = by_key != meets && !matches!(meets, Meets::Repeat { first: Some(_) });
        let by_title = match apart {
            true => (self.scope).reads_by_own_keys(earlier, believed, &self.handles),
            false => Some(false),
        };
        if by_title != Some(false) {
            self.handles.read_by_own_keys();
            (meets, by_key) = meetings(&self.handles);
            if by_title.is_none() {
                meets = Meets::Other;
            }
        } else if let Meets::Repeat {
            first: Some((first, _)),
        } = meets
        {
            if (self.scope).repeats_another_title(earlier, believed, &self.handles, first) {
                meets = Meets::Other;
            }
        }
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
            _ if skipped => own,
            Meets::Repeat {
                first: Some((_, first)),
            } => first,
            _ => own,
        };
        let resolved = QueryScope::resolved_letters(earlier, believed);
        let counted = resolved.filter(|_| !skipped).unwrap_or(counted);
        let record = (number, length);
        let past_another = self.scope.handles.past_another_handle();
        let key_counted = match by_key {
            Meets::Repeat {
                first: Some((_, first)),
            } if !skipped => first,
            _ => own,
        };
        // A record that the range skips is not read by its ids: one that by their own keys is an
        // earlier record's repeat is what a lookup of the scope meets, as that one's is.
        let key_repeat = matches!(by_key, Meets::Repeat { first: Some(_) });
        let by_key = self.by_key(believed, by_key, record);
        let batch = &mut self.batch;
        let other_form = if batch.unexplained {
            self.scope
                .add_after_refusal(earlier, &believed.ids, &self.handles, record)
        } else if believed.ids.len() == 1 && meets == Meets::New {
            self.scope.add_single_with_keys(
                earlier,
                &believed.ids[0],
                self.handles.get(0),
                &self.keys,
                record,
            )
        } else {
            match self.scope.add(
                earlier,
                (believed, meets),
                &self.handles,
                record,
                self.program,
                self.name,
            ) {
                Ok(other_form) => other_form,
                Err(error) => {
                    // `duplicate_id` stopped at the id it refuses: the record's other keys.
                    let repeat =
                        matches!(meets, Meets::Repeat { first: Some(_) }) || skipped && key_repeat;
                    // A skipped record's (`-query_loc`) repeat of one earlier record is no refusal
                    // (decision KB-B52-R1): NCBI's reader adds it to the scope and throws for
                    // its range before counting or setting it up (`blast_fasta_input.cpp:395`,
                    // `:450-453`; the loop passes over it, `blast_input.cpp:153-155`), so only a
                    // lookup of the scope meets it, which finds the first added of the records
                    // with the id (`report::query_bioseq::SpanHolders::first_added`, item b5-2
                    // of line RG-KB). One that meets the scope otherwise stays refused, as a
                    // searched one.
                    if !(skipped && repeat) {
                        batch.unexplained |= !repeat;
                        batch.refusal.get_or_insert_with(|| error.to_string());
                    }
                    self.scope
                        .add_after_refusal(earlier, &believed.ids, &self.handles, record)
                }
            }
        };
        #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
        {
            // The titles of its reports may read a later query as this one (`tell_reports`).
            self.met |= other_form && self.span == QueryScopeSpan::Run;
        }
        if let Some(run) = earlier.filter(|_| other_form && self.follows) {
            let handles = (&believed.ids[..], &self.handles);
            dust_binds::note_unfollowed(&mut self.unfollowed, run, self.scope.first, handles);
        }
        // A query that is first with the handle of an own key that an earlier one holds by another:
        // outfmt 5 may read it as that one (`QueryScopes::keep_finds`), a format whose scope holds
        // one batch never does.
        self.met_before |= self.batch_first.is_some_and(|first| first > 0)
            && self.scope.handles.past_another_handle() > past_another;
        let read = RecordRead {
            meets,
            other_form,
            by_key: Some(by_key).filter(|&by_key| by_key != meets),
        };
        if read != RecordRead::NEW {
            batch.reads.push((place, read));
        }
        self.note_keyed(meets, by_key, (counted, skipped));
        self.note_key_letters(key_counted);
        counted
    }

    /// `by_key`, how the record `record` (its number and its letters) with the ids `believed` meets
    /// the scope by the own keys alone, once the batches that these cut are not the count's
    /// (`keyed`, to which it adds the record; `key_cut`): the batch of theirs that holds the record
    /// starts at a record that the count does not know, so it is read as one that does not tell its
    /// earlier record (`Meets::Repeat` of several) where such a batch may hold the record as one in
    /// part an earlier record's, or longer than that. Of the kept records, one that alone holds
    /// every key of the record is in that batch or not: a whole repeat, or a new record. Where a key
    /// has several holders, the batch may hold the later one alone, of some of the keys.
    fn by_key(
        &mut self,
        believed: &BelievedIds,
        by_key: Meets,
        (_, length): (usize, usize),
    ) -> Meets {
        let Some(keyed) = self.keyed.as_deref_mut() else {
            return by_key;
        };
        let mut met = by_key;
        let mut open = false;
        if self.span == QueryScopeSpan::Batch {
            if self.key_cut {
                (_, met) =
                    keyed.meetings(None, believed, &self.handles, self.program, &mut self.keys);
                open = matches!(met, Meets::Other | Meets::Repeat { first: None })
                    || keyed.index.several_hold(&believed.ids);
            }
            let number = keyed.next_record();
            keyed.records += 1;
            keyed.add_after_refusal(None, &believed.ids, &self.handles, (number, length));
        }
        match met {
            _ if !self.key_cut => by_key,
            _ if open => Meets::Repeat { first: None },
            Meets::Repeat {
                first: Some((_, first)),
            } if length > first => Meets::Repeat { first: None },
            _ => by_key,
        }
    }

    /// Counts the record just counted by `counted` letters into the batch that the own keys alone
    /// cut (`key_letters`), and notes that batch's end where it comes before the count's
    /// (`key_cut`).
    fn note_key_letters(&mut self, counted: usize) {
        self.key_letters = self.key_letters.saturating_add(counted);
        self.key_ends_here =
            self.keyed.is_some() && !self.key_cut && self.key_letters >= self.batch_size;
        if self.key_ends_here {
            self.key_cut = true;
            self.batch.key_end = Some(self.batch.records);
        }
    }

    /// Notes that the cuts part (`keyed`) at the record just counted, which met its scope as
    /// `meets`, and by the own keys alone as `by_key`: where these count another number of letters
    /// than `counted`, and where the batch sizes follow the searches (`size_follows`), where they
    /// read other letters.
    fn note_keyed(&mut self, meets: Meets, by_key: Meets, (counted, skipped): (usize, bool)) {
        let Meets::Repeat {
            first: Some((_, first)),
        } = by_key
        else {
            return;
        };
        let parts = by_key != meets && (first != counted || self.size_follows);
        if parts && !skipped && self.keyed.is_none() {
            self.keyed = Some(Box::new(match self.span {
                QueryScopeSpan::Batch => self.scope.clone(),
                QueryScopeSpan::Run => QueryScope::default(),
            }));
        }
    }

    /// What the count read of the records counted since the batch began (`CountedBatch`), for
    /// the batch's scope in `QueryScopes` (`QueryScopes::add_counted_batch`), which reads no
    /// record again; the count's part of the batch goes with it (`CountedBatch::scope`: with
    /// `QueryScopeSpan::Batch` the batch's scope, with `QueryScopeSpan::Run` the batch's records,
    /// which the run's scope takes), but of a count that keeps the run's records itself (`alone`:
    /// no scopes take its batches).
    pub(crate) fn take_counted(&mut self) -> CountedBatch {
        match self.span {
            QueryScopeSpan::Batch => self.close_batch_scope(),
            QueryScopeSpan::Run if self.alone => {}
            QueryScopeSpan::Run => self.close_run_part(),
        }
        let mut batch = std::mem::take(&mut self.batch);
        batch.name = self.name;
        batch
    }

    /// The count of the records `records` (each its ids, its letters and whether it is searched:
    /// not skipped by a `-query_loc` range, as `QueryScopes::add_batch_records` takes them) as one
    /// batch, and what it read of them (`take_counted`); `run` as `count`'s.
    pub(crate) fn count_batch<'r>(
        &mut self,
        records: impl IntoIterator<Item = (Option<&'r BelievedIds>, usize, bool)>,
        run: Option<&QueryScope>,
    ) -> CountedBatch {
        self.batch = CountedBatch::default();
        for (believed, length, is_searched) in records {
            self.count(believed, length, !is_searched, run);
        }
        let counted = self.take_counted();
        self.end_batch();
        counted
    }

    /// A scope of one batch ends with its batch (`QueryScopeSpan::Batch`): it goes to the batch's
    /// reads (`CountedBatch::scope`) where the count counted a record of the batch.
    fn close_batch_scope(&mut self) {
        let scope = std::mem::take(&mut self.scope);
        if self.batch.records > 0 && self.batch.scope.is_none() {
            self.batch.scope = Some(scope);
        }
    }

    /// The count's part of a batch of the run's scope goes to the batch's reads
    /// (`CountedBatch::scope`) where the count counted a record of the batch; the next part starts
    /// after its records.
    fn close_run_part(&mut self) {
        if self.batch.records > 0 && self.batch.scope.is_none() {
            let next = QueryScope::starting_at(self.scope.next_record());
            self.batch.scope = Some(std::mem::replace(&mut self.scope, next));
        }
    }

    /// Whether a record counted so far met the ids of an earlier record of its scope (a repeat or
    /// another meeting, `Meets`), or with the run's span is first with the handle of an own key
    /// that an earlier record holds by another (`QueryScopes::keep_finds`): the scopes of the batch
    /// loop may find, in that record's batch or a later one, a query that NCBI's set-up reads in
    /// its earlier record (`RepeatQuery`), which a program that plans its batches before its loop
    /// (TBLASTX's batch pipe) leaves to the loop.
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    pub(crate) fn met_earlier(&self) -> bool {
        self.met
            || (self.span == QueryScopeSpan::Run && self.scope.handles.past_another_handle() > 0)
    }

    /// The end of a batch: the formatter empties the scope after the batch's reports, but with
    /// `-subject` and outfmt 5 (`QueryScopeSpan::Batch`: the scope goes with the batch's reads,
    /// `take_counted`); a count of the run's span that keeps the run's records itself (`alone`)
    /// settles their ids (`QueryIndex::settle`), else the run's scope of `QueryScopes` takes the
    /// count's part of the batch (`take_counted`). Where the own keys end their batch at the same
    /// record, both counts start the next batch there, as if none had parted before (`keyed`), but
    /// for its size where that follows the search of the batch's letters (`size_follows`): the
    /// records from there on are then kept as the own keys may cut them.
    pub(crate) fn end_batch(&mut self) {
        self.key_letters = 0;
        if std::mem::take(&mut self.key_ends_here) {
            self.keyed = self.size_follows.then(Default::default);
            self.key_cut = self.size_follows;
        } else if let Some(keyed) = self.keyed.as_deref_mut() {
            self.key_cut = true;
            keyed.index.settle();
        }
        match self.span {
            QueryScopeSpan::Batch => self.close_batch_scope(),
            QueryScopeSpan::Run if self.alone => self.scope.index.settle(),
            QueryScopeSpan::Run => {}
        }
        if let Some(first) = self.batch_first.as_mut() {
            *first = self.scope.next_record();
        }
    }

    /// The query batch of the input that starts at input record `start`
    /// (`seq_range::next_ranged_batch`), each record counted by `count` (with `believed`, the ids
    /// of an input record, and `scopes`, the scopes of the queries that take the count's batches,
    /// whose run's scope is `count`'s `run`), or by its own letters without one; whether it reached
    /// its size.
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
        scopes: Option<&QueryScopes>,
    ) -> (usize, bool) {
        let Some(count) = count else {
            return crate::blastinput::seq_range::next_ranged_batch(
                input_lengths,
                skipped,
                start,
                batch_size,
            );
        };
        // What the count reads of the batch's records (`take_counted`): what it read of a batch
        // before that no scope took goes.
        count.batch = CountedBatch::default();
        count.unfollowed.clear();
        count.sized(batch_size as usize);
        let run = scopes.and_then(QueryScopes::run_scope);
        let batch = crate::blastinput::seq_range::next_counted_batch(
            input_lengths.len(),
            start,
            batch_size,
            &mut |record| {
                count.count(
                    believed(record).as_deref(),
                    input_lengths[record],
                    skipped[record],
                    run,
                )
            },
        );
        count.end_batch();
        batch
    }

    /// `next_batch` of a loop whose queries DUST reads (`asks`; `None`: no DUST), each batch after
    /// the reports of the one before: `count` reads a query that DUST bound to one of a batch
    /// before by that one's letters (`QueryScopes::count_dusted`).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn next_dusted_batch(
        scopes: Option<&mut QueryScopes>,
        count: Option<&mut Self>,
        believed: &dyn Fn(usize) -> Option<std::sync::Arc<BelievedIds>>,
        (input_lengths, skipped): (&[usize], &[bool]),
        start: usize,
        batch_size: u32,
        asks: Option<&DustAsks<'_>>,
    ) -> (usize, bool) {
        let next = |count: Option<&mut Self>, scopes: Option<&QueryScopes>| {
            Self::next_batch(
                count,
                believed,
                input_lengths,
                skipped,
                start,
                batch_size,
                scopes,
            )
        };
        if !scopes.as_deref().is_some_and(QueryScopes::follows_batches) || asks.is_none() {
            return next(count, scopes.as_deref());
        }
        let (Some(count), Some(scopes), Some(asks)) = (count, scopes, asks) else {
            unreachable!("scopes of the queries' ids come with a count");
        };
        let batch =
            scopes.count_dusted(count, asks, |count, scopes| next(Some(count), Some(scopes)));
        // The count of the first batch asks nothing of the log.
        scopes.open_log(asks, believed, (input_lengths.len(), batch.0));
        batch
    }

    /// The state of a count that keeps no record of the run itself before it reads a batch.
    fn mark(&self) -> CountMark {
        CountMark {
            first: self.scope.next_record(),
            keyed: self.keyed.is_some(),
            key_letters: self.key_letters,
            key_cut: self.key_cut,
            key_ends_here: self.key_ends_here,
            #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
            met: self.met,
            met_before: self.met_before,
        }
    }

    /// Takes the batch read since `mark` back, to read it again.
    fn back_to(&mut self, mark: CountMark) {
        debug_assert!(self.span == QueryScopeSpan::Run && !self.alone);
        self.scope = QueryScope::starting_at(mark.first);
        self.batch = CountedBatch::default();
        // Of the run's span it holds nothing (`BatchCount::note_keyed`).
        self.keyed = mark.keyed.then(Default::default);
        self.key_letters = mark.key_letters;
        self.key_cut = mark.key_cut;
        self.key_ends_here = mark.key_ends_here;
        #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
        {
            self.met = mark.met;
        }
        self.met_before = mark.met_before;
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
        // A count alone: no scopes of the queries take its batches (`alone`).
        let read = |count: &mut Self, start: usize, size: u32| {
            Self::next_batch(
                Some(count),
                &|record| records[record].believed_shared(),
                &lengths,
                &skipped,
                start,
                size,
                None,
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

/// Where a count of the run's scope was before it read a batch (`BatchCount::mark`).
struct CountMark {
    first: usize,
    keyed: bool,
    key_letters: usize,
    key_cut: bool,
    key_ends_here: bool,
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    met: bool,
    met_before: bool,
}

/// The ids of the query records of one scope (`QueryScopes`) as NCBI's reader meets them, in one
/// key store, `index` (`seqid::relation::QueryIndex`, the one owner of the keys of a scope's ids;
/// review 2 of line XT item X7-2a-1, S1): the record first with each key, which the reader's
/// questions read (`QueryIndex::first_holder`: whether an earlier record has the key, and which),
/// whose letters are `letters`, and what the scope finds for a reported sequence, by an id itself
/// or weakly. The forms of the ids are `forms`.
///
/// A scope of the run (`QueryScopeSpan::Run`) is one store of every batch's records for both of
/// its readers (line RG-XT item pp-names-distinct-bioseq, review 3 F7): the batches' count
/// (`BatchCount`) adds each batch's records to a part of its own (a scope whose records start at
/// `first`), asking the records before them of the run's scope (`earlier` of the questions below,
/// of which the records numbered below `first` are asked: a scope read before the search holds
/// every record of the run), and the run's scope takes the part (`absorb`) where the batch joins
/// it (`QueryScopes::add_batch_records`).
#[derive(Clone, Debug, Default)]
pub(crate) struct QueryScope {
    /// The number of the scope's first record: 0, or of a count's part of a batch of the run's
    /// scope, that batch's first record.
    first: usize,
    /// The scope's records (by their number in the scope) with their ids:
    /// `seqid::defline_set::scope_keys` as its own keys, and `id_scope::kind_keys` (with the own
    /// kinds of `id_scope::name_other_kind_keys` and `id_scope::version_keys`, which
    /// `believed::duplicate_id`,
    /// `meets` and `add_version_form` ask) as its weak keys. Filled as `BatchCount::count` adds
    /// the records (a scope of one batch goes from there to `QueryScopes`; the run's scope of
    /// `QueryScopes` takes each batch's part, `absorb`).
    index: crate::seqid::relation::QueryIndex,
    /// The handles of the scope's ids whose own key also holds other handles
    /// (`seqid::relation::QueryHandles`), by which NCBI's reader tells their records apart: its
    /// questions alone ask them. They go with the scope; a scope of one batch that `QueryScopes`
    /// keeps keeps its `index` keys alone (`QueryIndex::finish`), the run's scope keeps them while
    /// the run reads its records (`QueryScopes::end_reading`).
    handles: crate::seqid::relation::QueryHandles,
    /// The own keys of the ids of the record being added (`ScopeAdder::here`), a buffer kept so
    /// that a record of several ids allocates none of its own.
    record_keys: Vec<u64>,
    /// The letters of the scope's records by their number from `first` (0 for one without ids of
    /// its own), by which NCBI's reader counts a later record with an id of the first record with
    /// it (`Meets::Repeat`). Stored in 32 bits (`u32::MAX` overflows into `long_letters`) to halve
    /// per-record memory across large `-subject` / outfmt 5 runs.
    letters: Vec<u32>,
    /// Rare overflow entries `(record, letters)` for records with `letters >= u32::MAX as usize`
    /// (by their number in the scope); empty (zero heap allocation) in every normal run.
    long_letters: Vec<(usize, usize)>,
    /// The scope's records from `first`: the records of the batches added to a scope of
    /// `QueryScopes` before the one being added, or the records that a count added.
    records: usize,
    /// The forms of the scope's ids (`id_scope::match_form`), by which an earlier id may be one of
    /// a record's in another form (`add_version_form`).
    forms: u8,
    /// The 2-bit name-kind presence mask (`id_scope::name_kind_bit`) of the scope's ids, by which
    /// `ScopeAdder::has_other_name_kind` skips hashing when no record of the opposite accession
    /// presence exists.
    name_kinds: u8,
    /// Of the run's scope of `QueryScopes`: what NCBI's scope has resolved
    /// (`seqid::scope_log::ScopeLog`), by the finds that the reports told
    /// (`QueryScopes::keep_finds`) and by BLASTN's DUST (`QueryScopes::bind_dusted`), which a
    /// count's part asks of `earlier`; `None` in a run without either, and in every other scope.
    log: Option<Box<crate::seqid::scope_log::ScopeLog>>,
    /// Of the run's scope of a program that tells `log` none of its reports: the queries that these
    /// title (`QueryScopes::with_untitled_queries`); `None` in every other scope.
    untitled: Option<Box<UntitledQueries>>,
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3136-3205
/// The queries without a title of a run whose reports write one of them (`BelievedIds::is_untitled`):
/// NCBI asks the scope for the synonyms of such a query there, which binds `gb|X.1|` to
/// `gb|X.1|KCNA` before a later batch brings it. A program that tells its reports to the scope's log
/// (BLASTN, TBLASTX: `scope_feed`) reads such a later query by that log; every other program reads it
/// by the own keys of its ids alone (`QueryScope::reads_by_own_keys`), which do not tell a name beside
/// an accession: as a repeat of the first query with them.
#[derive(Clone, Debug, Default)]
struct UntitledQueries {
    /// Whether the reports write the title of each query, and whether a later batch's result has to
    /// come before they do (`report::lookup_order::Lookups::titles_queries`); whether they write that
    /// of each hit, and the queries' as hits alone.
    of_queries: Option<bool>,
    of_hits: bool,
    /// Of BLASTX and TBLASTN, whose remap stops at most pairs with a record found as a query: such a
    /// record counts as shown.
    shows_found: bool,
    /// Of a database search: a sequence of the database may have made the handle of any Seq-id.
    of_database: bool,
    /// By the number of the query in the scope, a bit: whether its title is written by the batch that
    /// is read next.
    titled: Vec<u64>,
    /// Alike: whether its title may be written, as that of a `-subject` record of other contents that
    /// the scope finds it for, where a report shows that record.
    unsure: Vec<u64>,
    /// The queries of the batch added last whose title waits for the next batch's results.
    held: Vec<usize>,
    /// By the number of the query in the scope, a bit: whether it has another Seq-id than its Seq-loc's
    /// (`gi|6|gb|X.1|`), which no set-up looks up.
    of_several_ids: Vec<u64>,
}

impl UntitledQueries {
    /// Of reports that ask the scope in the orders `orders`; `None` where these write no title.
    fn of(
        orders: &[crate::report::lookup_order::Lookups],
        (program, subject): (&str, bool),
    ) -> Option<Self> {
        let of_queries = (orders.iter())
            .filter_map(|order| order.titles_queries())
            .reduce(|one, other| one && other);
        let of_hits = orders.iter().any(|order| order.titles_hits_alone());
        (of_queries.is_some() || of_hits).then(|| Self {
            of_queries,
            of_hits,
            shows_found: matches!(program, "BLASTX" | "TBLASTN"),
            of_database: !subject,
            ..Self::default()
        })
    }

    fn set(bits: &mut Vec<u64>, query: usize) {
        let word = query / 64;
        if bits.len() <= word {
            bits.resize(word + 1, 0);
        }
        bits[word] |= 1 << (query % 64);
    }

    fn holds(bits: &[u64], query: usize) -> bool {
        let word = bits.get(query / 64);
        word.is_some_and(|word| word >> (query % 64) & 1 != 0)
    }

    fn mark(&mut self, query: usize) {
        Self::set(&mut self.titled, query);
    }

    /// Whether the handle of the Seq-loc id of `believed`, an accession with a name or a release, was
    /// there before the query was read: a `-subject` record made it, or a sequence of the database may
    /// have.
    fn existed(&self, believed: &BelievedIds) -> bool {
        self.of_database || believed.marks.named_by_subject()
    }

    /// Whether a report of a batch before writes the title of the query: `None` where it may.
    fn is_titled(&self, query: usize) -> Option<bool> {
        let titled = Self::holds(&self.titled, query);
        (titled || !Self::holds(&self.unsure, query)).then_some(titled)
    }

    /// Notes the batch of the records `records` (`QueryScopes::add_batch_records`), of which its
    /// count read `reads` and whose first is numbered `first`. A hit is such a query where a
    /// `-subject` record is the same one (`BelievedIds::shared`), and may be where the scope finds it
    /// for another (`ReadMarks::found`). The hits of a held document are titled with the next batch's
    /// results: a query past the first batch may be one of a query before.
    fn note_batch<'r>(
        &mut self,
        records: impl Iterator<Item = (Option<&'r BelievedIds>, usize, bool)>,
        first: usize,
        reads: &[(usize, RecordRead)],
    ) {
        for query in std::mem::take(&mut self.held) {
            self.mark(query);
        }
        for (place, (believed, _, is_searched)) in records.enumerate() {
            if believed.is_some_and(|ids| ids.ids.len() > 1) {
                Self::set(&mut self.of_several_ids, first + place);
            }
            let Some(ids) = believed.filter(|ids| is_searched && ids.is_read_untitled()) else {
                continue;
            };
            let repeats = (reads.binary_search_by_key(&place, |&(at, _)| at))
                .is_ok_and(|at| matches!(reads[at].1.meets, Meets::Repeat { .. }));
            if repeats {
                continue;
            }
            let found = ids.marks.found();
            let of_hits = self.of_hits || self.of_queries == Some(true) && first > 0;
            let is_hit = ids.shared.is_some() || self.shows_found && self.of_hits && found;
            if self.of_queries == Some(false) || of_hits && is_hit {
                self.mark(first + place);
                continue;
            }
            if of_hits && found {
                Self::set(&mut self.unsure, first + place);
            }
            if self.of_queries.is_some() {
                self.held.push(first + place);
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:984-1057
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1785
/// A find that NCBI's scope keeps for the run (outfmt 5) where a query of a later batch is first
/// with the reported sequence's own Seq-id: the report looked the id up when the scope held a query
/// of its own key by another handle only (`gb|X.1|KCNA`, reported with `gb|X.1|`), and a scope
/// keeps what an id's first lookup found when a batch adds its queries (`x_ClearCacheOnNewData`
/// marks only the ids without a Bioseq). So its reader and its set-up find that query for the later
/// one's id: NCBI counts, searches and shows the later query (`gb|X.1|`) as a repeat of it
/// (`RepeatQuery`). Told by the report's check (`report::query_bioseq::check`), taken by the run's
/// scope before it reads the later query (`QueryScopes::keep_finds`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct KeptFind {
    /// The handle of the reported Seq-id (`seqid::relation::query_handle_into`).
    handle: Vec<u8>,
    /// The query found for it: its number in the run's scope.
    pub(crate) query: usize,
}

/// A find of a `-subject` record that a report may tell (`QueryScopes::record_finds_to_expect`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct RecordFind {
    pub(crate) find: KeptFind,
    /// The record's subject index.
    pub(crate) record: u32,
    /// The later batch's query that the find decides (its number in the run's scope).
    pub(crate) later: usize,
}

/// The records of a query scope before the part that a count adds to (`QueryScope::first`): the
/// scope that holds them, `None` where the part's records are the scope's first. The questions of
/// the part ask it of the records numbered below the part's first alone (`QueryScope`).
type Earlier<'s> = Option<&'s QueryScope>;

/// The first record before `below` of the scope `earlier` that holds the key `key`
/// (`QueryIndex::first_holder`; a scope's first holder of a key is the least record that holds it,
/// so the records from `below` on decide nothing here).
fn earlier_holder(earlier: Earlier<'_>, below: usize, key: u64) -> Option<usize> {
    earlier?
        .index
        .first_holder(key)
        .filter(|&first| first < below)
}

/// The handles of the scope `earlier` before the part whose first record is `below`
/// (`seqid::relation::HandlesBefore`).
fn handles_before(earlier: Earlier<'_>, below: usize) -> crate::seqid::relation::HandlesBefore<'_> {
    crate::seqid::relation::HandlesBefore {
        store: earlier.map(|earlier| &earlier.handles),
        below,
    }
}

/// The query that the run's scope `earlier` has resolved the handle `handle` to though it does not
/// hold it (`ScopeLog::takes`).
fn kept_query(earlier: Earlier<'_>, handle: Option<&[u8]>) -> Option<usize> {
    earlier?.log.as_deref()?.takes(handle?)
}

/// A query scope's key store as `believed::duplicate_id` adds the ids `ids` of the record `record`
/// (its number in the scope), whose handles are `id_handles` (`seqid::relation::query_handle_into`,
/// by id), to it: the part of a count from `first` on, after the scope's records `earlier`.
struct ScopeAdder<'s> {
    earlier: Earlier<'s>,
    first: usize,
    index: &'s mut crate::seqid::relation::QueryIndex,
    handles: &'s mut crate::seqid::relation::QueryHandles,
    name_kinds: &'s mut u8,
    record: usize,
    ids: &'s [crate::seqid::ParsedSeqId],
    /// The record's Seq-loc id (`BelievedIds::best`).
    best: &'s crate::seqid::ParsedSeqId,
    id_handles: &'s crate::seqid::relation::RecordHandles,
    /// The own keys of the record's ids added so far (`QueryScope::record_keys`, emptied).
    here: &'s mut Vec<u64>,
    /// Whether an earlier record holds an own key of an id added but not its handle
    /// (`QueryHandles::add`).
    other_handle: bool,
    /// Whether the record's Seq-loc id is its own (`Meets::New`), whatever its other ids find: the
    /// reader and the set-up look that one id up alone.
    read_as_itself: bool,
}

impl<'s> ScopeAdder<'s> {
    /// The handle of `id`, one of the record's `ids` (`duplicate_id` asks of those alone).
    fn handle(&self, id: &crate::seqid::ParsedSeqId) -> Option<&'s [u8]> {
        let at = self
            .ids
            .iter()
            .position(|held| std::ptr::eq(held, id))
            .expect("duplicate_id asks of the record's own ids");
        let handles: &'s crate::seqid::relation::RecordHandles = self.id_handles;
        handles.get(at)
    }

    /// The first record of the scope, before the part or in it, that holds the key `key`.
    fn holder(&self, key: u64) -> Option<usize> {
        earlier_holder(self.earlier, self.first, key).or_else(|| self.index.first_holder(key))
    }
}

impl crate::blastinput::fasta_reader::believed::SeenIds for ScopeAdder<'_> {
    fn holds(&self, key: u64) -> bool {
        self.holder(key).is_some()
    }

    // Another id of the record with an own key of `id` stays one id twice, as before the handles.
    fn holds_id(&self, id: &crate::seqid::ParsedSeqId, scope_keys: &[u64]) -> bool {
        let handle = self.handle(id);
        // A record whose Seq-loc id NCBI's scope resolved to an earlier one is that one's repeat.
        if *id == *self.best && kept_query(self.earlier, handle).is_some() {
            return true;
        }
        let before = handles_before(self.earlier, self.first);
        scope_keys.iter().any(|&key| {
            self.here.contains(&key)
                || !self.read_as_itself
                    && self.holder(key).is_some_and(|first| {
                        self.handles.first_holder(before, handle, first).is_some()
                    })
        })
    }

    fn has_other_name_kind(&self, id: &crate::seqid::ParsedSeqId) -> bool {
        let kinds = *self.name_kinds | self.earlier.map_or(0, |earlier| earlier.name_kinds);
        crate::seqid::relation::holds_other_name_kind(kinds, id, |key| self.holds(key))
    }

    fn add_id(&mut self, id: &crate::seqid::ParsedSeqId, scope_keys: &[u64]) {
        *self.name_kinds |= crate::seqid::id_scope::name_kind_bit(id);
        let handle = self.handle(id);
        let within = self.index.add_keys(self.record, scope_keys, id);
        self.other_handle |= QueryScope::add_handle(
            self.handles,
            self.earlier,
            self.first,
            (self.record, handle),
            scope_keys,
            within,
        );
        self.here.extend_from_slice(scope_keys);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:138-170
// (`CBlastInput::GetNextSeqBatch`, cited at `seq_range::next_ranged_batch_end`)
/// How the ids of a query record meet the ids of the records of its scope before it
/// (`QueryScope::meets`; line WQA D10 rounds 5 and 5r, 2026-11-20).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Meets {
    /// No id of an earlier record (an id whose own key holds other handles too, by its handle,
    /// `seqid::relation::QueryHandles`): the record is first in the scope with its ids, and NCBI's
    /// set-up reads its own letters. Also a record whose Seq-loc id is so, and whose ids all have the
    /// own keys of one earlier record: `gb|X.1|KCNA|ref|Y.1|` after `gb|X.1||ref|Y.1|`.
    New,
    /// Every Seq-id of the record is one of an earlier record (by its handle, as for `New`; another
    /// id than the record's Seq-loc id may be held by its own key alone): NCBI's scope finds the
    /// earlier record by the id. Its reader counts the record into its batch by the earlier
    /// record's length (`GetLength` of the id in the scope, `BatchCount`), and its set-up reads the
    /// record's interval in the earlier record's letters. `first`: that record (its number in the
    /// scope) and its length, by the record's Seq-loc id (`BelievedIds::best`), the one id that
    /// NCBI's reader and set-up look up: `gi|1|gb|Y.1|` after `gi|1|gb|X.1|` and `gi|2|gb|Y.1|`
    /// repeats the first (NCBI BLAST+ 2.17.0, 2026-12-27, six programs); `None` where the keys of
    /// that id find two.
    /// NCBI BLAST+ 2.17.0 (`r5r/probe` of line WQA D10, 2026-11-20): with `BATCH_SIZE=210`, a `q1`
    /// of 300 `X` (or `N`), then `q1` of 200 letters, `q4` of 200 `X`, `q2` of 400 letters and
    /// subjects too short for `-searchsp 1000`, every program writes `q1`'s Karlin-Altschul warning
    /// twice and the error of the subjects: the second `q1` fills a batch of its own, which is not
    /// searched, and `q4`'s warning goes with the failed batch of `q4` and `q2`.
    Repeat { first: Option<(usize, usize)> },
    /// Any other meeting: some ids new and some not, a name with and without an accession, an
    /// accession with and without a version (BLASTN). NCBI's scope finds a record by its best
    /// choice of the ids (`FindBestChoice`): its reader counted `>gi|5|lcl|q1` after `>q1` by its
    /// own letters (review 4 of D10, probe `oth1`), as `BatchCount` counts such a record.
    Other,
}

impl QueryScope {
    /// An empty scope whose first record is numbered `first` (`QueryScope::first`).
    fn starting_at(first: usize) -> Self {
        Self {
            first,
            ..Self::default()
        }
    }

    /// The number of the record after the scope's last.
    fn next_record(&self) -> usize {
        self.first + self.records
    }

    /// The first record of the scope, of those before its part in `earlier` or of its own, that
    /// holds the key `key` (`QueryIndex::first_holder`).
    fn first_holder(&self, earlier: Earlier<'_>, key: u64) -> Option<usize> {
        earlier_holder(earlier, self.first, key).or_else(|| self.index.first_holder(key))
    }

    /// Whether a record of the scope, before its part in `earlier` or of its own, has the key
    /// `key` (`QueryIndex::first_holder`).
    fn holds(&self, earlier: Earlier<'_>, key: u64) -> bool {
        self.first_holder(earlier, key).is_some()
    }

    /// Whether a record of the scope (`earlier` and its own) has the same name as `id` with the
    /// opposite accession presence (`seqid::relation::holds_other_name_kind`).
    fn holds_other_name_kind(&self, earlier: Earlier<'_>, id: &crate::seqid::ParsedSeqId) -> bool {
        let kinds =
            self.index.name_kinds() | earlier.map_or(0, |earlier| earlier.index.name_kinds());
        crate::seqid::relation::holds_other_name_kind(kinds, id, |key| self.holds(earlier, key))
    }

    /// Adds `handle`, the handle of an id of the record `record` that the part from `first` on
    /// adds after the scope's records `earlier` (`QueryHandles::add`), to `handles`: `own`, the
    /// id's own keys, which the part's index added with the first record `within` of the part that
    /// held one. Whether an earlier record holds an own key of the id and no earlier record its
    /// handle. The records before the part are asked only for an id with a handle.
    fn add_handle(
        handles: &mut crate::seqid::relation::QueryHandles,
        earlier: Earlier<'_>,
        first: usize,
        (record, handle): (usize, Option<&[u8]>),
        own: &[u64],
        within: Option<usize>,
    ) -> bool {
        if handle.is_none() {
            return false;
        }
        let before = own
            .iter()
            .filter_map(|&key| earlier_holder(earlier, first, key))
            .min();
        handles.add(
            handles_before(earlier, first),
            record,
            handle,
            before.or(within),
        )
    }

    /// Adds the ids `believed` of a query record (`record`: its number in the scope and its
    /// letters), whose handles are `handles` (`seqid::relation::query_handle_into`, by id), to
    /// `index` (`believed::duplicate_id`), or LOSAT's refusal of a record whose id another record
    /// of the scope (`earlier` and its own) has, or whose Seq-loc id the run's scope keeps as an
    /// earlier record (`kept_query`). Whether an earlier id of the scope may be one of the
    /// record's in another form (`add_version_form`). `meets`: how the record meets the scope.
    /// `program` and `name` as `duplicate_id` reads them.
    fn add(
        &mut self,
        earlier: Earlier<'_>,
        (believed, meets): (&BelievedIds, Meets),
        handles: &crate::seqid::relation::RecordHandles,
        record: (usize, usize),
        program: &str,
        name: &str,
    ) -> anyhow::Result<bool> {
        let ids = &believed.ids[..];
        self.record_keys.clear();
        let mut adder = ScopeAdder {
            earlier,
            first: self.first,
            index: &mut self.index,
            handles: &mut self.handles,
            name_kinds: &mut self.name_kinds,
            record: record.0,
            ids,
            best: &believed.best,
            id_handles: handles,
            here: &mut self.record_keys,
            other_handle: false,
            read_as_itself: meets == Meets::New,
        };
        if let Some(refusal) = crate::blastinput::fasta_reader::believed::duplicate_id(
            ids, &mut adder, "query", program, name, false,
        ) {
            return Err(refusal);
        }
        // `duplicate_id` keeps the version's kind of two BLASTN queries only.
        let mut other_form = adder.other_handle;
        for id in ids {
            other_form |= self.add_version_form(earlier, id);
        }
        self.note_letters(record);
        Ok(other_form)
    }

    /// Adds a single id whose `scope_keys` were just computed by `meetings`, avoiding a
    /// duplicate `scope_keys` pass for single-id records (`BatchCount::count`); `handle`: its
    /// handle (`seqid::relation::query_handle_into`); `earlier` as `add`'s.
    fn add_single_with_keys(
        &mut self,
        earlier: Earlier<'_>,
        id: &crate::seqid::ParsedSeqId,
        handle: Option<&[u8]>,
        keys: &[u64],
        record: (usize, usize),
    ) -> bool {
        self.name_kinds |= crate::seqid::id_scope::name_kind_bit(id);
        let within = self.index.add_keys(record.0, keys, id);
        let other_handle = Self::add_handle(
            &mut self.handles,
            earlier,
            self.first,
            (record.0, handle),
            keys,
            within,
        );
        let other_form = self.add_version_form(earlier, id) || other_handle;
        self.note_letters(record);
        other_form
    }

    /// Notes the letters of `record` (its number in the scope and its letters).
    fn note_letters(&mut self, (number, letters): (usize, usize)) {
        let at = number - self.first;
        if self.letters.len() <= at {
            self.letters.resize(at + 1, 0);
        }
        match u32::try_from(letters) {
            Ok(small) if small != u32::MAX => self.letters[at] = small,
            _ => self.note_long_letters(number, letters),
        }
    }

    #[cold]
    #[inline(never)]
    fn note_long_letters(&mut self, number: usize, letters: usize) {
        self.letters[number - self.first] = u32::MAX;
        if let Some((_, stored)) = self.long_letters.iter_mut().find(|(n, _)| *n == number) {
            *stored = letters;
        } else {
            self.long_letters.push((number, letters));
        }
    }

    /// The letters noted for `record` (`note_letters`), of the scope's records before its part
    /// (`earlier`) or of its own.
    fn letter_count(&self, earlier: Earlier<'_>, record: usize) -> usize {
        match earlier.filter(|_| record < self.first) {
            Some(earlier) => earlier.own_letter_count(record),
            None => self.own_letter_count(record),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:157-163
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2951
    /// The letters by which NCBI's reader counts a record with the ids `believed` where the run's
    /// scope `earlier` has resolved its Seq-loc id before the batch: those of what it
    /// is resolved to (`GetSequenceLength`), a query or a `-subject` record, whichever query the
    /// readers read for it (`ScopeLog::read_as`, which the walk of the batch decides). `None` where
    /// nothing resolved it, or the log does not know to what. A database sequence tells none: a
    /// later query that has its id is that sequence, or the report that shows it refuses
    /// (`report::query_bioseq::check`).
    fn resolved_letters(earlier: Earlier<'_>, believed: &BelievedIds) -> Option<usize> {
        use crate::seqid::scope_log::{form_of, Answer, Taken};
        let earlier = earlier?;
        let log = earlier.log.as_deref()?;
        match log.resolved_to(&form_of(&believed.best)?)? {
            Answer::Of(Taken::Query(query)) => Some(earlier.own_letter_count(query)),
            Answer::Of(taken) => log.letters_of(taken),
            Answer::Untold => None,
        }
    }

    /// The letters noted for `record`, one of these records.
    fn own_letter_count(&self, record: usize) -> usize {
        let len = self.letters[record - self.first];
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

    /// How the ids `believed` of a record, whose handles are `handles`
    /// (`seqid::relation::query_handle_into`, by id), meet those of the scope (`Meets`: the records
    /// before its part, `earlier`, and its own), by the kinds of `believed::duplicate_id`, reusing
    /// `keys` as the scratch buffer for `scope_keys` (leaving the last id's keys in `keys` so a
    /// single-id caller can pass `&keys` to `add_single_with_keys`). An id meets an earlier record
    /// by its handle (`handles`, where its own key holds other handles too): one held by its own
    /// key alone is the id of a record of its own to NCBI's reader where it is the record's Seq-loc
    /// id (`BelievedIds::best`, by which the reader reads the record), else neither new nor met.
    /// The earlier record of a repeat is that of the Seq-loc id, whatever its other ids find. A
    /// Seq-loc id that the run's scope keeps as an earlier record (`kept_query`) meets that one;
    /// another id of the record that it keeps so is neither (the reader does not look it up).
    /// Second: how the record meets them by the own keys of all its ids alone, of which none tells
    /// two handles apart (`RecordRead::by_key`).
    fn meetings(
        &self,
        earlier: Earlier<'_>,
        believed: &BelievedIds,
        handles: &crate::seqid::relation::RecordHandles,
        program: &str,
        keys: &mut Vec<u64>,
    ) -> (Meets, Meets) {
        let (mut known, mut new, mut other) = (false, false, false);
        // Whether the record's Seq-loc id is held by its own key alone.
        let mut best_alone = false;
        // The earlier record of the scope that the Seq-loc id finds, while its keys find one only.
        let mut first: Option<Option<usize>> = None;
        // Of every id by its keys alone: as `new`, `other` and `first`.
        let (mut key_new, mut key_other) = (false, false);
        let mut key_first: Option<Option<usize>> = None;
        let met = |first: Option<Option<usize>>, found: usize| match first {
            None => Some(Some(found)),
            Some(earlier) if earlier == Some(found) => Some(earlier),
            Some(_) => Some(None),
        };
        let before = handles_before(earlier, self.first);
        debug_assert_eq!(believed.ids.len(), handles.id_count());
        for (id, handle) in believed.ids.iter().zip(handles.each()) {
            keys.clear();
            crate::seqid::defline_set::scope_keys(id, keys);
            let kept = kept_query(earlier, handle);
            if let Some(kept) = kept.filter(|_| *id == believed.best) {
                known = true;
                first = met(first, kept);
            }
            for &key in keys.iter() {
                let Some(found) = self.first_holder(earlier, key) else {
                    key_new = true;
                    new |= kept.is_none();
                    continue;
                };
                key_first = met(key_first, found);
                if kept.is_some() {
                    continue;
                }
                let Some(found) = self.handles.first_holder(before, handle, found) else {
                    best_alone |= *id == believed.best;
                    continue;
                };
                known = true;
                if *id == believed.best {
                    first = met(first, found);
                }
            }
            let other_kind = self.holds_other_name_kind(earlier, id)
                || (program == "BLASTN"
                    && crate::seqid::id_scope::version_keys(id)
                        .is_some_and(|(_, version)| self.holds(earlier, version)));
            key_other |= other_kind;
            other |= other_kind && kept.is_none();
        }
        // Each record added to `index` has its letters noted (`add`, `add_after_refusal`).
        let meeting = |known: bool, new: bool, other: bool, first: Option<Option<usize>>| {
            let first = first
                .flatten()
                .map(|record| (record, self.letter_count(earlier, record)));
            match (known, new, other) {
                (false, _, false) => Meets::New,
                (true, false, false) => Meets::Repeat { first },
                _ => Meets::Other,
            }
        };
        let by_key = meeting(key_first.is_some(), key_new, key_other, key_first);
        // A record whose Seq-loc id is its own beside an earlier one's of that key is read by that
        // id alone, where its other ids are all of that earlier record's: they find that one.
        if best_alone && !other && matches!(by_key, Meets::Repeat { first: Some(_) }) {
            return (Meets::New, by_key);
        }
        (meeting(known, new || best_alone, other, first), by_key)
    }

    /// Whether the reader reads a query with the ids `believed`, whose handles are `handles`, by the own
    /// keys of its ids alone: its Seq-loc id, which no query of the scope holds itself, is a synonym of
    /// the first query with its own key, whose title a report of a batch before writes
    /// (`UntitledQueries`); `None` where one may, and it is refused. One with a name is so where a
    /// `-subject` record made its handle before, or a database sequence that a report loaded, which is
    /// not known: it is read as LOSAT reads every query of one accession.
    #[cold]
    #[inline(never)]
    fn reads_by_own_keys(
        &self,
        earlier: Earlier<'_>,
        believed: &BelievedIds,
        handles: &crate::seqid::relation::RecordHandles,
    ) -> Option<bool> {
        use crate::seqid::mask_handle::AccessionForm;
        let Some((earlier, untitled)) =
            earlier.and_then(|earlier| Some((earlier, earlier.untitled.as_deref()?)))
        else {
            return Some(false);
        };
        let best = believed.ids.iter().position(|id| *id == believed.best);
        let own = best.and_then(|at| AccessionForm::of(handles.get(at)?));
        let Some(own) = own.filter(|own| !own.is_named() || untitled.existed(believed)) else {
            return Some(false);
        };
        let is_of =
            |held: &[u8]| AccessionForm::of(held).is_some_and(|held| held.reverse_matches(&own));
        let keys = crate::seqid::relation::OwnKeys::of(&believed.best);
        (keys.keys().iter())
            .find_map(|&key| earlier_holder(Some(earlier), self.first, key))
            .filter(|&first| earlier.handles.first_holds_like(first, is_of))
            .map_or(Some(false), |first| untitled.is_titled(first))
    }

    /// Whether a query with the ids `believed`, whose handles are `handles`, that repeats the query
    /// `first` may be another one to NCBI: its Seq-loc id, an accession without a name, is one of
    /// several ids of `first`, by which no set-up looks that one up, so that the title of a query with
    /// a name beside the accession binds it (`UntitledQueries`; `gi|6|gb|X.1|`, `gi|5|gb|X.1|KCNA`
    /// without a title, `gb|X.1|`). It is refused.
    #[cold]
    #[inline(never)]
    fn repeats_another_title(
        &self,
        earlier: Earlier<'_>,
        believed: &BelievedIds,
        handles: &crate::seqid::relation::RecordHandles,
        first: usize,
    ) -> bool {
        use crate::seqid::mask_handle::AccessionForm;
        let Some((earlier, untitled)) =
            earlier.and_then(|earlier| Some((earlier, earlier.untitled.as_deref()?)))
        else {
            return false;
        };
        // The batch's own records are not noted yet.
        if first < self.first && !UntitledQueries::holds(&untitled.of_several_ids, first) {
            return false;
        }
        let best = believed.ids.iter().position(|id| *id == believed.best);
        let own = best.and_then(|at| AccessionForm::of(handles.get(at)?));
        let Some(own) = own.filter(|own| !own.is_named()) else {
            return false;
        };
        let is_of = |held: &[u8]| {
            AccessionForm::of(held)
                .is_some_and(|held| held.is_named() && held.reverse_matches(&own))
        };
        let keys = crate::seqid::relation::OwnKeys::of(&believed.best);
        let mut of_key =
            (keys.keys().iter()).filter_map(|&key| earlier_holder(Some(earlier), self.first, key));
        let may_bind = |held: usize| untitled.is_titled(held) != Some(false);
        of_key.any(|held| may_bind(held) && earlier.handles.first_holds_like(held, is_of))
            || earlier.handles.others_like(is_of).any(may_bind)
    }

    /// The first of `meetings`.
    #[cfg(test)]
    fn meets_with_keys(
        &self,
        earlier: Earlier<'_>,
        believed: &BelievedIds,
        handles: &crate::seqid::relation::RecordHandles,
        program: &str,
        keys: &mut Vec<u64>,
    ) -> Meets {
        self.meetings(earlier, believed, handles, program, keys).0
    }

    /// Adds the ids `ids` of a record (its number in the scope and its letters), whose handles are
    /// `handles` (`seqid::relation::query_handle_into`, by id), whatever the scope holds (a record
    /// after LOSAT's refusal in its batch, `BatchCount::count`); `earlier` as `add`'s. Whether an
    /// earlier id of the scope may be one of `ids` in another form (`add_version_form`).
    fn add_after_refusal(
        &mut self,
        earlier: Earlier<'_>,
        ids: &[crate::seqid::ParsedSeqId],
        handles: &crate::seqid::relation::RecordHandles,
        record: (usize, usize),
    ) -> bool {
        let mut other_form = false;
        debug_assert_eq!(ids.len(), handles.id_count());
        for (id, handle) in ids.iter().zip(handles.each()) {
            self.name_kinds |= crate::seqid::id_scope::name_kind_bit(id);
            let own = crate::seqid::relation::OwnKeys::of(id);
            let within = self.index.add_keys(record.0, own.keys(), id);
            other_form |= Self::add_handle(
                &mut self.handles,
                earlier,
                self.first,
                (record.0, handle),
                own.keys(),
                within,
            );
            other_form |= self.add_version_form(earlier, id);
        }
        self.note_letters(record);
        other_form
    }

    /// Notes the form of the Seq-id `id` (`forms`), which `index` holds. Whether an earlier id of
    /// the scope (`earlier` and its own) may be `id` in another form, which `CSeq_id::Match` can
    /// take for it though `scope_keys` tells them apart (`id_scope::match_form`): its accession
    /// with the other kind of `version_keys`, asked only where the scope has ids of that form; for
    /// a PDB Seq-id, any of another form. A scope keeps nothing more per id for it.
    fn add_version_form(&mut self, earlier: Earlier<'_>, id: &crate::seqid::ParsedSeqId) -> bool {
        use crate::seqid::id_scope::{version_key, MATCH_FORMS_ACCESSION, MATCH_FORMS_PDB};
        let form = crate::seqid::id_scope::match_form(id);
        let forms = self.forms | earlier.map_or(0, |earlier| earlier.forms);
        if form & MATCH_FORMS_ACCESSION == 0 {
            // A PDB Seq-id, or one without an accession: no `version_keys`.
            let other_form = form != 0 && forms & MATCH_FORMS_PDB & !form != 0;
            self.forms |= form;
            return other_form;
        }
        let other_form = forms & MATCH_FORMS_ACCESSION & !form != 0
            && version_key(id, false).is_some_and(|other| self.holds(earlier, other));
        self.forms |= form;
        other_form
    }

    /// Adds the records of `part`, a count's part of the batch after these records (whose first,
    /// `QueryScope::first`, is the next record here), as if they had been added here
    /// (`QueryScopes::add_batch_records`): their keys (`QueryIndex::absorb`), handles and letters.
    fn absorb(&mut self, part: QueryScope) {
        debug_assert_eq!(
            part.first,
            self.next_record(),
            "the part's records come next"
        );
        self.records = part.next_record() - self.first;
        self.index.absorb(&part.index);
        self.handles.absorb(part.handles);
        if !part.letters.is_empty() {
            self.letters.resize(part.first - self.first, 0);
            self.letters.extend_from_slice(&part.letters);
        }
        self.long_letters.extend(part.long_letters);
        self.forms |= part.forms;
        self.name_kinds |= part.name_kinds;
    }

    /// Drops what only the reader asks of the scope (its first records' handles, `letters`): no
    /// record is added to it any more (`QueryScopes::end_reading`). Its keys stay for what it
    /// finds, and the handles that a record holds first after another handle of their own key
    /// (`QueryScopes::later_batch_holds`).
    fn end_reading(&mut self) {
        self.handles.end_reading();
        self.letters = Vec::new();
        self.long_letters = Vec::new();
        self.record_keys = Vec::new();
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
/// under `-parse_deflines` blastx and rpstblastn ask the run's scopes instead,
/// `QueryScopes::at_prefetch`) and the generated ids of a batch's check (`GeneratedQueries`).
pub(crate) fn index_of_shown<'r>(
    records: impl IntoIterator<Item = (&'r str, Option<&'r BelievedIds>)>,
) -> crate::seqid::relation::QueryIndex {
    let mut index = crate::seqid::relation::QueryIndex::default();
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
/// over the records' scope keys (`defline_set::scope_keys`), an accession's whatever its version:
/// records that LOSAT refuses (`believed::duplicate_id`) or that share only a key with an earlier
/// record may be listed (never missed), and a record never lists itself. Of the records that share
/// a key, each that is the first with its handle is listed where a later one has the key: that one
/// may repeat it (`gb|X.1|KCNA`, `emb|X.1|`, then `emb|X.1|`), and what DUST and the reports asked
/// of it may decide the later one's reading (`DustAsks::earlier`; `gb|X.2|` before `gb|X.1|` too).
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
    // Of the records after the first with a key: the handles met, and by key the first record of
    // each that no later one has listed yet.
    let mut handles: rustc_hash::FxHashSet<Vec<u8>> = Default::default();
    let mut unlisted: FxHashMap<u64, Vec<usize>> = FxHashMap::default();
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
            match crate::seqid::id_scope::version_keys(id) {
                // The key of either kind of version stands for the accession.
                Some((own, other)) => keys.push(own.min(other)),
                None => crate::seqid::defline_set::scope_keys(id, &mut keys),
            }
            for &key in &keys {
                match seen_other.entry(key) {
                    Entry::Occupied(entry) => {
                        let first = *entry.get();
                        if first < input {
                            earlier.push(first);
                            let others = unlisted.entry(key).or_default();
                            earlier.extend(others.drain(..).filter(|&other| other < input));
                            let mut handle = Vec::new();
                            if crate::seqid::relation::query_handle_into(id, &mut handle)
                                && handles.insert(handle)
                            {
                                others.push(input);
                            }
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
            .is_none_or(|number| number.get() <= self.batch.end)
    }

    /// Whether the query that the scope finds for `subject` (`found`) is of a batch before this
    /// one (its generated id's number `N` is at most the batch's first, `batch`): in outfmt 5,
    /// whose scope NCBI keeps for the run; a format whose scope holds one batch does not find it
    /// (`report::query_bioseq::check`, line RG item X7-2h, lead answer L17).
    pub(crate) fn earlier_batch(&self, subject: &crate::report::db_subject::ParsedSubject) -> bool {
        subject
            .reported_keys()
            .generated
            .is_some_and(|number| number.get() <= self.batch.start)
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

/// The query (its number in the run's scope) that the list of the run's first archive finds for the
/// `-subject` record of the Seq-id `id`: the one that the set-up of its batch resolved the id to
/// (`QueryScopes::resolved_query`), else the first of `queries` with the id's own handle, else the
/// one at which NCBI's walk of the handles that the id matches ends. `queries`: the queries read of
/// a key by which the id is looked up, ascending, with the ids `ids_of`. `None` where LOSAT does
/// not know which.
fn listed_query<'q>(
    scopes: Option<&QueryScopes>,
    id: &crate::seqid::ParsedSeqId,
    queries: impl Iterator<Item = usize>,
    ids_of: &impl Fn(usize) -> Option<&'q BelievedIds>,
) -> Option<usize> {
    use crate::seqid::relation::{weak_match_choice, weak_match_holds};
    use crate::seqid::scope_log::form_of;
    if let Some(resolved) = scopes.and_then(|scopes| scopes.resolved_query(id)) {
        return resolved;
    }
    let own = form_of(id);
    let mut forms = rustc_hash::FxHashSet::default();
    let mut handles = Vec::new();
    for query in queries {
        for held in &ids_of(query)?.ids {
            let form = form_of(held);
            if form.is_some() && form == own {
                return Some(query);
            }
            // Each handle is the first query's that has it.
            if weak_match_holds(id, held) && forms.insert(form) {
                handles.push((held, query));
            }
        }
    }
    weak_match_choice(&handles)
}

/// What the resolution of a batch's `-subject` finds asks of the queries read
/// ([`SubjectFinds::resolve`], [`QueryScopes::read_finds`]).
#[derive(Clone)]
pub(crate) struct ReadFinds<'q> {
    /// The scope in which the records are looked up.
    pub(crate) queries: crate::seqid::relation::QueryFinds<'q>,
    /// The scope's numbers of the queries read (`QueryScopes::read_finds`).
    pub(crate) read: std::ops::Range<usize>,
    /// The first of them that no resolution of the run's finds before this one read: the first
    /// record of the batch added last, in a program that resolves the finds of each batch, else 0.
    pub(crate) from: usize,
    /// The scopes that tell a later batch's query of a record's own handle
    /// (`QueryScopes::later_own_handle`); `None` in a test whose queries are of one batch.
    pub(crate) scopes: Option<&'q QueryScopes>,
    /// Whether the records' `-subject_loc` interval starts past their first letter
    /// (`Placements::moves_records`).
    pub(crate) moved: bool,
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
    /// By `finds`: the Seq-id that LOSAT's refusals of the record name (`named`).
    named: Vec<crate::seqid::ParsedSeqId>,
    /// The scope's numbers of the queries found for the records of `finds`: the one query of a
    /// record, of any batch read, or, for SAM's letters, each of several that hold its display id,
    /// of the batch added last (`ReadFinds::from`): the queries whose letters a report reads in a
    /// record's place (`queries`).
    queries: Vec<usize>,
    /// The records of `finds` that a query repeats, where another query matches the id weakly
    /// (their subject indices, ascending; `report::query_bioseq::TwinOf::weak`).
    twins: Vec<u32>,
    /// The records that a query repeats, those of `twins` too, and those that a report before showed
    /// as themselves, in a run whose `-subject_loc` interval starts past their first letter: their
    /// subject indices, ascending, each with its Seq-align id (`report::query_bioseq::TwinOf::moved`).
    moved: Vec<(u32, crate::seqid::ParsedSeqId)>,
    /// Whether a record of `finds` is found by its Seq-align id, or is one of `twins`, or there is
    /// one of `moved`, which the reports of every format check (`asked_by`).
    asks_always: bool,
    /// The finds whose query's Bioseq the run's `-subject` archive writes in the record's place
    /// (`archived`): the record's subject index (ascending) and the query's number, the finds of
    /// one query by the Seq-align id that NCBI surely takes. Empty (no allocation) in an ordinary
    /// run and where the archive writes no find.
    archived: Vec<(u32, usize)>,
    /// Of `finds`, the records whose id a later batch's query has, in a run that LOSAT follows only
    /// where no report shows them (`unfollowed`), ascending.
    unshown: Vec<u32>,
    /// The queries read (the scope's numbers) whose Seq-loc id NCBI's Seq-aligns write with the
    /// type of a Seq-id read before it (`QueryScopes::gives_other_type`), and the records whose own
    /// id they write so, in a run that writes them (outfmt 8, 9, 11 and 12), each with the id that
    /// the refusal of its hits names (`unfollowed`).
    retyped: Vec<(usize, crate::seqid::ParsedSeqId)>,
    retyped_records: Vec<(u32, crate::seqid::ParsedSeqId)>,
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
    ///    (`FoundWriters::pairwise_reads_subject_finds`). Where a query of a batch still to be read
    ///    repeats the record, these only in a report that shows the record
    ///    (`report::query_bioseq::check`): from that query's batch on the record is that query's.
    ///
    /// Before them, a record found by its Seq-align id as one query that is not in the run's first
    /// batch (its number at or past `read.start`, `ReadFinds`) is refused, in every program and
    /// format, but where the reports told that find (`QueryScopes::record_kept`):
    /// NCBI's scope keeps a sequence's first lookup for the run (bl2seq never resets its history),
    /// so such a query shows the record as itself where a batch before looked its id up, or NCBI
    /// reads the query's letters in the record's and fails (review R-b of #1991, FINDING 1), and
    /// LOSAT's reports of a found record do not follow which batch looked the id up (line RG-XT item
    /// X7-6, fix round F1; of several queries, the reports' check refuses the record,
    /// `report::query_bioseq::OfSeveral`). A find by the display id is looked up by the description
    /// lines and by SAM alone (`report::query_bioseq::FoundWriter::display_lookup`), whose check
    /// follows the first lookup (`report::query_bioseq::FoundShown::describe_record`), so it passes
    /// here whatever the batch of its query. A record that SAM names by a third id of its own that
    /// finds a query is refused (`ParsedSubject::sam_lookup`). What a report before a query's batch
    /// looked up may take that query's place in the search
    /// (`report::query_bioseq::check_replaced_queries`).
    /// So is a record whose own handle a query past the first batch is the first to hold, while an
    /// earlier query holds its own key by another handle (`QueryScopes::later_own_handle`;
    /// `gb|X.1|KCNA`, then `gb|X.1|` in a later batch, for the record `gb|X.1|`): NCBI reads that
    /// query as the earlier one where a batch before looked the record's id up, else as itself
    /// (`KeptFind`). BLASTN and TBLASTX, whose loops know by then what the batches before
    /// reported, follow the first (`QueryScopes::record_kept`: the record then stays found as that
    /// query) and the second unless a report then shows the record, or one before showed it as
    /// itself (`unfollowed`), after which NCBI reads the later query as the record. blastp and
    /// one-round psiblast search the run once to learn which finds its first batch's reports tell
    /// (`blastp::blast_engine::kept_finds::told_record_finds`), read it by those, and follow the
    /// second as BLASTN does. tblastn follows the second alone, as do psiblast's and deltablast's
    /// rounds in outfmt 8, 9 and 12, where only their PSSMs look records up; BLASTX neither. Every
    /// program refuses a record one of whose ids BLASTN's DUST may have bound to a query past the
    /// first batch before a later one has it (`QueryScopes::dust_may_bind`). That refusal
    /// is the earlier query's, whose batch's report may show the record as it. A call that holds
    /// none of the run's first batch (`read.start` 0, `QueryScopes::after_calls`) does not know what
    /// the calls before it read and looked up: there a record that the scope finds as another
    /// (`IdScope::collision`) is refused in every case, also where no query of the call finds it,
    /// naming the record's id.
    ///
    /// Else the record is found (`finds`). Every record is judged: where some are refused, the
    /// refusal is the earliest found query's (`RefusedFind`, with the finds of the others), as the
    /// read's refusal of such a record came at the first query read that the scope found as it. The
    /// refusal names the id of the found query that the scope finds the record by
    /// (`IdScope::collision` of the query's ids); a find of several queries or of none numbered
    /// names, alike, the first query read (by number, below `read.end`) that the record's lookup
    /// finds by the same id and as weakly (`QueryIndex::finds_as` of a scope of that query's ids),
    /// where the read's refusal of the record came, not a query found as another record; else the
    /// record's id.
    pub(crate) fn resolve<'s, 'r>(
        scope: &crate::seqid::id_scope::IdScope,
        read: ReadFinds<'_>,
        subjects: impl IntoIterator<Item = (u32, &'s crate::report::db_subject::ParsedSubject)>,
        record: &dyn Fn(usize) -> Option<crate::report::query_bioseq::QueryRecordRef<'r>>,
        writers: &crate::report::query_bioseq::FoundWriters<'_>,
        program: &str,
    ) -> Result<Self, RefusedFind> {
        let subjects = &mut subjects.into_iter();
        Self::resolve_records(scope, read, subjects, record, writers, program)
    }

    /// [`Self::resolve`], one copy for the records of every caller.
    fn resolve_records<'s, 'r>(
        scope: &crate::seqid::id_scope::IdScope,
        ReadFinds {
            queries,
            read,
            scopes,
            from,
            moved,
        }: ReadFinds<'_>,
        subjects: &mut dyn Iterator<Item = (u32, &'s crate::report::db_subject::ParsedSubject)>,
        record: &dyn Fn(usize) -> Option<crate::report::query_bioseq::QueryRecordRef<'r>>,
        writers: &crate::report::query_bioseq::FoundWriters<'_>,
        program: &str,
    ) -> Result<Self, RefusedFind> {
        use crate::report::db_subject::SamLookup;
        use crate::report::query_bioseq::{FoundWriter, WrittenFinds};
        use crate::seqid::id_scope::Collision;
        use crate::seqid::relation::{Found, RecordFound};
        let mut resolved = Self::default();
        if !scope.differs() {
            return Ok(resolved);
        }
        let reports = |pick: &dyn Fn(&FoundWriter<'_>) -> bool| writers.writers.iter().any(pick);
        let pairwise = |writer: &FoundWriter<'_>| {
            matches!(writer, FoundWriter::Pairwise | FoundWriter::Anchored)
        };
        let archive = reports(&|writer| matches!(writer, FoundWriter::SubjectArchive));
        let writes_archive = writers.finds_of(&FoundWriter::SubjectArchive) == WrittenFinds::All;
        let refuses_own = writers.refuses_subject_finds();
        let refuses_display = writers.refuses_subject_titles();
        let sam = reports(&|writer| matches!(writer, FoundWriter::Sam { .. }));
        let sam_letters = reports(
            &|writer| matches!(writer, FoundWriter::Sam { target_letters, .. } if *target_letters),
        );
        let seq_aligns = archive || reports(&|writer| matches!(writer, FoundWriter::Annots));
        let mapper = matches!(program, "BLASTX" | "TBLASTN");
        // The queries read that hold a key of a find of several (`QueryHolders`), read on from the
        // resolution before at the first such find.
        let unkept = std::sync::Mutex::default();
        let holders = || {
            let kept = scopes.map_or(&unkept, |scopes| &scopes.holders).lock();
            let mut kept = kept.unwrap_or_else(std::sync::PoisonError::into_inner);
            kept.read_to(read.end, scope, record);
            kept
        };
        let looks_display_id_up = sam || reports(&pairwise);
        let looks_none_up = !mapper && writers.looks_no_record_up();
        let mut later_forms = None;
        // The Seq-ids of each query at hand, and its Seq-loc id.
        let ids_of = |item: usize| record(item).and_then(|query| query.own_ids());
        let best_of = |item: usize| Some(&ids_of(item)?.best);
        // Of two types under one handle NCBI writes the one that was read first for both.
        let retyped = |id: &crate::seqid::ParsedSeqId| {
            seq_aligns && scopes.is_some_and(|scopes| scopes.gives_other_type(id))
        };
        if seq_aligns {
            let read = (from..read.end).filter_map(|item| Some((item, best_of(item)?)));
            let read = read.filter(|(_, id)| retyped(id));
            (resolved.retyped).extend(read.map(|(item, id)| (item, id.clone())));
        }
        // The found query's number of the refused record kept (`RefusedFind::query`), and the id
        // its refusal names.
        type Refusal = (Option<usize>, crate::seqid::ParsedSeqId);
        let mut refusal: Option<Refusal> = None;
        // A find of several queries or of none numbered is the first query's; of one query's finds,
        // the first record's.
        let keep_earliest = |kept: &mut Option<Refusal>, find: Refusal| {
            let earliest = |query: Option<usize>| query.unwrap_or(0);
            if (kept.as_ref()).is_none_or(|&(kept, _)| earliest(find.0) < earliest(kept)) {
                *kept = Some(find);
            }
        };
        for (index, subject) in subjects {
            let keys = subject.reported_keys();
            // `None`: no query of the call finds the record (`unseen`). A record that a report of
            // an earlier batch showed as a query stays that one, and one that it showed as itself
            // stays so.
            let kept = scopes.and_then(|scopes| scopes.record_kept(subject.alignment_id()));
            let is_itself = |id| scopes.is_some_and(|scopes| scopes.is_shown_as_itself(index, id));
            // A record cut by the interval, for the queries of its Seq-id: the reports' check decides.
            let note_moved = |resolved: &mut Self| {
                if moved {
                    let id = subject.alignment_id().clone();
                    resolved.moved.push((index, id));
                    resolved.asks_always = true;
                }
            };
            let ids = subject.bioseq_ids();
            if retyped(subject.alignment_id()) {
                let id = subject.alignment_id().clone();
                resolved.retyped_records.push((index, id));
            }
            if is_itself(subject.alignment_id())
                && (subject.display_other_id())
                    .is_none_or(|id| is_itself(id) || !queries.finds_id(id))
            {
                note_moved(&mut resolved);
                continue;
            }
            let found = match kept {
                Some(item) => Some(RecordFound {
                    found: Found::Query { item, weak: false },
                    own: true,
                }),
                None => queries.record_found(keys),
            };
            let unseen = found.is_none();
            let sam_other = match sam.then(|| subject.sam_lookup()) {
                Some(SamLookup::Other(id)) => Some(id).filter(|id| queries.finds_id(id)),
                _ => None,
            };
            // The first query of the own key of a record's id that a later batch's query has: a
            // report of its batch may show the record.
            let first_with = |id: &crate::seqid::ParsedSeqId| {
                scopes?.later_read_by_report(id, &best_of)?;
                scopes?.first_with_own_key(id)
            };
            // DUST looks no record up: it binds each id of the record that a masked query's match,
            // also one that no report looks up.
            let bound = ids.iter().find_map(|id| {
                let scopes = scopes.filter(|scopes| scopes.dust_may_bind(id))?;
                scopes.later_own_handle(id, &best_of)?;
                scopes.first_with_own_key(id)
            });
            let titled = scopes.and_then(|scopes| {
                scopes.read_by_title(subject, &mut later_forms, read.clone(), &best_of)
            });
            let unread = bound.or(titled).is_none() && sam_other.is_none();
            if unseen && read.start > 0 && unread {
                continue;
            }
            // The place in `ids` of the id that finds a query, and whether a query of a batch still
            // to be read repeats the record.
            let (met, repeats_later) = match scope.collision(ids, "subject") {
                Collision::Differs { id } => (id, false),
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
                    (0, true)
                }
                // The record repeats a query: another query that its id matches weakly may be what
                // the first lookup took, before the repeat was read.
                Collision::Shared(_) => {
                    note_moved(&mut resolved);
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
                        let other = holders().first_of(asked, held, read.end, |item| {
                            let query = ids_of(item)?;
                            let id = query.ids.iter().find(|&id| {
                                index_of_bioseq_ids(std::slice::from_ref(id)).finds_as(keys, weak)
                            })?;
                            Some((item, id.clone()))
                        });
                        let (other, named) =
                            other.unwrap_or_else(|| (0, subject.alignment_id().clone()));
                        let repeat = match queries.record_found(keys) {
                            Some(RecordFound {
                                found: Found::Query { item, .. },
                                ..
                            }) => Some(item),
                            _ => None,
                        };
                        // What the calls before looked up is not known. The archive looks every
                        // record up at the run's first batch: it finds the other query there where
                        // that batch does not hold the repeat too.
                        let itself = |&first: &usize| ids_of(first).is_some_and(|of| of.ids == ids);
                        let first_repeat =
                            repeat.or_else(|| queries.first_holder(&keys.own).filter(itself));
                        let archived_as_other = archive
                            && weak.own
                            && other < read.start
                            && first_repeat.is_none_or(|item| item >= read.start);
                        if read.start == 0 || archived_as_other {
                            refusal.get_or_insert((None, named));
                            continue;
                        }
                        resolved.finds.push(index);
                        resolved.named.push(named);
                        resolved.twins.push(index);
                        resolved.asks_always = true;
                        resolved.queries.extend(repeat);
                    }
                    continue;
                }
                Collision::None => continue,
            };
            let own = found.is_some_and(|find| find.own);
            // A record's display id may be that query's too: a description line and SAM look it up
            // (review RVPPOE E2), and only the first keeps its find here (`display_find_to_keep`).
            let display = (subject.display_other_id()).filter(|_| looks_display_id_up);
            let (later, display) = (
                first_with(subject.alignment_id()).or(titled),
                display.and_then(first_with),
            );
            // SAM's lines that LOSAT does not follow: followed only where no report shows the record,
            // else refused, the first query's.
            let sam = sam && scopes.is_some_and(|scopes| scopes.sam_unsure(subject, &ids_of));
            // Reports of the Seq-align id alone look no record up, where no PSSM of the run reads its
            // letters: each query is itself, but for its type where an info has two: followed only
            // where no report shows the record, as by the own keys alone the later query finds it
            // again.
            if looks_none_up && bound.is_none() && (later.is_some() || display.is_some()) {
                if scopes.is_some_and(QueryScopes::has_unfollowed_ids) {
                    resolved.asks_always = true;
                    resolved.finds.push(index);
                    resolved.named.push(subject.alignment_id().clone());
                    resolved.unshown.push(index);
                }
                continue;
            }
            // A run that no report shows the record in has each query as itself (the archive
            // writes every record), but for a record found as one query past the first batch: a
            // report before that query's batch may have shown it. Psiblast's and deltablast's runs,
            // where a PSSM alone looks records up, resolve their finds once for every batch.
            let checked = scopes.is_some_and(|scopes| scopes.shown_checked);
            let found_later = found.is_some_and(
                |find| matches!(find.found, Found::Query { item, .. } if item >= read.start),
            );
            let display_followed =
                display.is_none() || scopes.is_some_and(|scopes| scopes.display_finds);
            // A call after others of one run does not know what their reports showed.
            let by_pssm = !mapper && writers.shows_seq_aligns_alone();
            let follows = checked && !archive && (!found_later || by_pssm) && read.start > 0;
            if (later.is_some() || display.is_some() || sam)
                && follows
                && display_followed
                && bound.is_none()
            {
                resolved.asks_always = true;
                resolved.finds.push(index);
                resolved.named.push(subject.alignment_id().clone());
                resolved.unshown.push(index);
                continue;
            }
            let sam = sam.then_some(0);
            if let Some(first) = later.or(display).or(sam).or(bound) {
                if refusal
                    .as_ref()
                    .is_none_or(|&(kept, _)| first < kept.unwrap_or(0))
                {
                    refusal = Some((Some(first), subject.alignment_id().clone()));
                }
                continue;
            }
            let (item, query) = match found {
                Some(RecordFound {
                    found: Found::Query { item, .. },
                    ..
                }) => (Some(item), ids_of(item)),
                _ => (None, None),
            };
            let met_id =
                |query: &'r crate::blastinput::fasta_reader::believed::BelievedIds| match scope
                    .collision(&query.ids, "query")
                {
                    Collision::Differs { id } => query.ids.get(id),
                    _ => None,
                };
            let named = match (item, found) {
                (Some(_), _) => query.and_then(met_id),
                // The first query read that the record's lookup finds as `found` does (a scope
                // of that one query, `QueryIndex::finds_as`).
                (None, Some(find)) => {
                    let asked = AskedFind::of(index, find, false);
                    holders().first_of(asked, keys.of_find(find), read.end, |item| {
                        let query = ids_of(item)?;
                        met_id(query)
                            .filter(|_| index_of_bioseq_ids(&query.ids).finds_as(keys, find))
                    })
                }
                (None, None) => None,
            }
            .unwrap_or(&ids[met])
            .clone();
            // An archive that writes the find (`archived`): one numbered query, taken by NCBI's
            // exact rule; beside another query that the id matches weakly, the one at which the
            // archive's lookup ends (`listed_query`).
            let takes = own
                && archive
                && writes_archive
                && crate::report::query_bioseq::holder_taken(
                    found.is_some_and(|find| find.found.weak()),
                    subject.alignment_id(),
                    query,
                );
            let archived = item.filter(|_| takes).and_then(|item| {
                let beside = queries.found_weakly(keys).is_some_and(
                    |other| !matches!(other, Found::Query { item: other, .. } if other == item),
                );
                if !beside || kept.is_some() {
                    return Some(item);
                }
                let held = [&keys.own[..], &keys.weak[..]].concat();
                let holders = holders();
                let holding = holders.holding(&held, 0..read.start);
                listed_query(scopes, subject.alignment_id(), holding, &ids_of)
            });
            // Such a find of a later batch's query stays refused, and the hits of any in Seq-aligns
            // (`SubjectFinds::retyped`).
            let types_apart = || {
                let query = query.filter(|_| item >= Some(read.start));
                (scopes.zip(query)).is_some_and(|(scopes, query)| {
                    scopes.has_types_apart((ids, subject.alignment_id()), query)
                })
            };
            let refused = unseen
                || sam_other.is_some()
                || read.start == 0
                || types_apart()
                || (own && item.is_some_and(|item| kept.is_none() && item >= read.start))
                || (mapper
                    && query.is_some_and(|query| {
                        crate::seqid::relation::mapper_synonyms(subject.alignment_id(), &query.best)
                    }))
                || (own && archive && archived.is_none())
                // Of a record that a query still to be read repeats, the reports' check decides: a
                // batch that does not show it does not look it up.
                || (own && refuses_own && !repeats_later)
                || (!own && refuses_display && !repeats_later);
            if refused {
                keep_earliest(&mut refusal, (item, named));
                continue;
            }
            debug_assert!(resolved.finds.last().is_none_or(|&last| last < index));
            resolved.finds.push(index);
            resolved.named.push(named);
            resolved.asks_always |= own || repeats_later;
            match (item, found) {
                (Some(item), _) => resolved.queries.push(item),
                // SAM writes the letters of the one of them that NCBI takes: of the queries of the
                // batches before, their own batch's resolution gave the letters.
                (None, Some(find)) if !own && sam_letters => {
                    let holds = |&item: &usize| {
                        ids_of(item).is_some_and(|query| {
                            index_of_bioseq_ids(&query.ids).finds_as(keys, find)
                        })
                    };
                    let kept = holders();
                    let holding = kept.holding(keys.of_find(find), from..read.end);
                    resolved.queries.extend(holding.filter(holds));
                }
                _ => {}
            }
            if let Some(listed) = archived {
                resolved.archived.push((index, listed));
                resolved
                    .queries
                    .extend(archived.filter(|_| item != archived));
            }
        }
        match refusal {
            None => Ok(resolved),
            Some((query, named)) => Err(RefusedFind {
                query,
                error: crate::seqid::id_scope::subject_find_refusal(&named, program),
                found: Box::new(resolved),
            }),
        }
    }

    /// The subject indices of the records found, ascending: the reports check each reported
    /// (query, record) of these (`report::query_bioseq::check` with `check_name`).
    pub(crate) fn finds(&self) -> &[u32] {
        &self.finds
    }

    /// Whether the reports have no record to check.
    pub(crate) fn is_empty(&self) -> bool {
        self.finds.is_empty() && self.moved.is_empty()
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
    /// it: `Named::Twin` where a query repeats it (`twins`, `moved`), else `Named::Record`, of the
    /// Seq-id that LOSAT's refusals name (`named`); `None` for a record not found.
    pub(crate) fn check_name(
        &self,
        subject: u32,
    ) -> Option<crate::report::query_bioseq::Named<'_>> {
        use crate::report::query_bioseq::{Named, TwinOf};
        let moved = self
            .moved
            .binary_search_by_key(&subject, |&(at, _)| at)
            .ok();
        let weak = self.twins.binary_search(&subject).is_ok();
        let twin = TwinOf {
            weak,
            moved: moved.is_some(),
            included: true,
        };
        match (self.named(subject), moved) {
            (Some(named), _) if weak => Some(Named::Twin(named, twin)),
            (Some(named), _) => Some(Named::Record(named)),
            (None, moved) => Some(Named::Twin(&self.moved[moved?].1, twin)),
        }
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

    /// LOSAT's refusal of the reports of `hit_lists`, the pairs of a searched query and a record that
    /// a batch's reports show, where one is of a record that it follows only unshown (`unshown`) or
    /// has an id of `retyped`, or where a report of a batch before may have shown such a record
    /// (`shown_before`, of its subject index), which a later batch's query is read as from then on:
    /// as itself, or as a query where the run keeps no find of its reports
    /// (`QueryScopes::with_record_finds`).
    pub(crate) fn unfollowed(
        &self,
        hit_lists: impl IntoIterator<Item = (usize, u32)>,
        shown_before: impl Fn(u32) -> bool,
        scopes: &QueryScopes,
        program: &str,
    ) -> Option<anyhow::Error> {
        if self.unshown.is_empty() && !self.is_retyped() {
            return None;
        }
        let before = (self.unshown.iter().copied()).find(|&record| shown_before(record));
        let refused = |(query, record): (usize, u32)| {
            let unshown = self.unshown.binary_search(&record).ok();
            (unshown.and_then(|_| self.named(record)))
                .or_else(|| self.retyped_id((query, record), scopes))
        };
        let named = match before {
            Some(record) => self.named(record),
            None => hit_lists.into_iter().find_map(refused),
        };
        Some(crate::seqid::id_scope::subject_find_refusal(
            named?, program,
        ))
    }

    /// Whether a Seq-align would have an id of `retyped`.
    fn is_retyped(&self) -> bool {
        !(self.retyped.is_empty() && self.retyped_records.is_empty())
    }

    /// The id that the refusal of the hit of the searched query `query` on the record `record` names,
    /// where one of the two is of `retyped`.
    fn retyped_id(
        &self,
        (query, record): (usize, u32),
        scopes: &QueryScopes,
    ) -> Option<&crate::seqid::ParsedSeqId> {
        let records = &self.retyped_records;
        if let Ok(at) = records.binary_search_by_key(&record, |&(at, _)| at) {
            return Some(&records[at].1);
        }
        (self.retyped.iter())
            .find(|&&(item, _)| scopes.holder_of(item) == HolderRecord::Searched(query))
            .map(|(_, named)| named)
    }

    /// [`Self::unfollowed`] of the pairs `hits` that a report shows without a lookup of their records.
    pub(crate) fn retyped_refusal(
        &self,
        mut hits: impl Iterator<Item = (usize, u32)>,
        scopes: &QueryScopes,
        program: &str,
    ) -> Option<anyhow::Error> {
        if !self.is_retyped() {
            return None;
        }
        let named = hits.find_map(|hit| self.retyped_id(hit, scopes))?;
        Some(crate::seqid::id_scope::subject_find_refusal(named, program))
    }

    /// The Seq-id that LOSAT's refusals of the found record `subject` (its subject index) name
    /// (`report::query_bioseq::Named::Record`); `None` for a record not found.
    pub(crate) fn named(&self, subject: u32) -> Option<&crate::seqid::ParsedSeqId> {
        let at = self.finds.binary_search(&subject).ok()?;
        self.named.get(at)
    }

    /// The finds of a set of the one record `subject` (its subject index here) alone, whose subject
    /// index there is 0: deltablast's round 1 reports each record of a `-subject` set as a call of
    /// its own, whose HSP lists name the record as subject 0 (`psi_round::subject_results`). It
    /// holds no found query (`queries`, which BLASTN's batch reads alone); a record that LOSAT
    /// follows only unshown stays one (`unfollowed`).
    pub(crate) fn of_one(&self, subject: usize) -> Self {
        let named = u32::try_from(subject)
            .ok()
            .and_then(|subject| self.named(subject));
        let moved = (self.moved.iter())
            .filter(|&&(at, _)| at as usize == subject)
            .map(|(_, id)| (0, id.clone()));
        let moved: Vec<_> = moved.collect();
        let retyped_records: Vec<_> = (self.retyped_records.iter())
            .filter(|&&(at, _)| at as usize == subject)
            .map(|(_, id)| (0, id.clone()))
            .collect();
        match named {
            Some(named) => Self {
                finds: vec![0],
                named: vec![named.clone()],
                twins: match self.twins.binary_search(&(subject as u32)) {
                    Ok(_) => vec![0],
                    Err(_) => Vec::new(),
                },
                moved,
                asks_always: self.asks_always,
                retyped: self.retyped.clone(),
                retyped_records,
                unshown: (self.unshown.iter())
                    .filter(|&&unshown| unshown as usize == subject)
                    .map(|_| 0)
                    .collect(),
                ..Self::default()
            },
            None => Self {
                asks_always: !moved.is_empty(),
                moved,
                retyped: self.retyped.clone(),
                retyped_records,
                ..Self::default()
            },
        }
    }
}

/// LOSAT's refusal of a `-subject` record that a batch's scope finds as a query
/// (`SubjectFinds::resolve`): the refusal of the earliest found query's record, the found query's
/// number, so that a run that reads its queries before it searches stops at that query's batch
/// (`QueryBatches::resolve_run_finds`), and the other records found, which the batches before it
/// write.
#[derive(Debug)]
pub(crate) struct RefusedFind {
    /// The found query's number in the batch's scope (`Found::Query`: its input record, skipped
    /// ones too); `None` for a find of several queries or of none numbered, which stops at the
    /// first batch.
    pub(crate) query: Option<usize>,
    /// LOSAT's refusal (`id_scope::subject_find_refusal`).
    pub(crate) error: anyhow::Error,
    /// The records found besides the refused ones.
    pub(crate) found: Box<SubjectFinds>,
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
    /// The first searched query of each scope, and the input record of the scope's first record
    /// (`input_records` then): a record's number in the scope from there is its input record
    /// (`RepeatQuery::first_input`).
    starts: Vec<(usize, usize)>,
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
    /// With `QueryScopeSpan::Run` under `-query_loc`: the own keys (`defline_set::scope_keys`)
    /// that only records that the range skips have (`later_searched_holds`).
    only_skipped: rustc_hash::FxHashSet<u64>,
    /// The ids of every query of the run, for the reported database sequences where they come
    /// before the batches add theirs (`with_whole_run`).
    whole_run: Option<crate::seqid::relation::QueryIndex>,
    /// The handles of the queries of `whole_run` that a query holds first after another handle of
    /// their own key (`later_batch_holds`): none in a run whose queries share no own key.
    whole_run_handles: crate::seqid::relation::QueryHandles,
    /// Whether the program reads a later batch as the finds of the reports before it have it
    /// (`with_finds_kept`).
    finds_kept: bool,
    /// Whether the program reads a later batch as the finds of the `-subject` records reported
    /// before it have it (`with_record_finds`).
    record_finds: bool,
    /// Whether it follows also the finds of the records' display ids (`with_record_finds`).
    display_finds: bool,
    /// Whether a report may look a record up after the last batch (`with_held_reports`).
    looks_up_late: bool,
    /// Whether no query is written by its own Seq-id where the scope finds an earlier one
    /// (`with_queries_as_found`).
    writes_found_queries: bool,
    /// Whether the program's check of the reported `-subject` records refuses those that it
    /// follows only unshown (`SubjectFinds::unfollowed`): the programs of `with_record_finds`.
    shown_checked: bool,
    /// Whether the finds kept are those that an earlier walk of the run's reports told, which the
    /// next walk tells again (`keep_finds_ahead`).
    finds_ahead: bool,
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
    /// The input records that the batches added before the one being added (skipped ones too).
    input_records: usize,
    /// The input records of the run's first batch (skipped ones too): the scope's numbers below it
    /// are that batch's queries (`read_finds`); 0 in a call after others of one run
    /// (`after_calls`), which holds none of them.
    first_end: usize,
    /// Whether the scope is of a call after others of one run (`after_calls`).
    after_calls: bool,
    /// The searched queries of the batches added that repeat an earlier record's ids in a batch
    /// that NCBI searches (`RepeatQuery`), ascending; empty in a run without them.
    repeats: Vec<(usize, RepeatQuery)>,
    /// With `QueryScopeSpan::Batch`: the log of each scope in which BLASTN's DUST bound an id, by
    /// the scope's number (`bind_dusted`); empty in every other run.
    batch_logs: Vec<(usize, Box<crate::seqid::scope_log::ScopeLog>)>,
    /// The queries that SAM looks up by their accession, not by their Seq-loc id, and finds as
    /// another record than the one that their batch reads (`report::lookup_order::named_query`), by
    /// input record, each with that record's letters (`None`: not known); empty in every other run.
    named_queries: Vec<(usize, Option<usize>)>,
    /// The searched queries of the batch added last that NCBI reads past the end of the `-subject`
    /// record that each is, by input record, with their Seq-loc ids (`bind_dusted`): the search reads
    /// them as themselves where no report shows a query without a hit (`refuse_past_records`).
    past_records: Vec<(usize, crate::seqid::ParsedSeqId)>,
    /// What the log of the run's scope is fed with (`scope_feed::LogFeed`), once it follows the
    /// batches.
    log_feed: Option<Box<scope_feed::LogFeed>>,
    /// Whether two queries of `whole_run` share an accession, both with a version or both without
    /// one, or a name (`QueryIndex::shares_kinds`).
    whole_run_shares: Option<bool>,
    /// Whether two queries of the run may have one accession in two forms or versions, known before
    /// the first batch (`with_whole_run_of`): the log then follows them from there on
    /// (`scope_feed`).
    logs_from_start: bool,
    /// Of the run's scope: the accessions that its records before the first id of an accession alone
    /// have in several versions (`of_several_versions`), read once there is such an id.
    versions_before: Option<rustc_hash::FxHashSet<crate::seqid::scope_log::AccessionKey>>,
    /// The warnings of the run's scope at the set-up of the call's one batch, in place of those of
    /// the call's own scope (`BatchScope::Dusted`).
    dust_warnings: Option<Vec<u8>>,
    /// The types of the Seq-ids that the run read (the queries' of the batches added, the
    /// `-subject` records', `with_subject_types`) and reported (`refuse_reported_types`), by the
    /// infos that their handles share, and whether the scopes read a batch by what the handles
    /// alone tell of its records (`handles_decide`): such a run is refused where an info has two
    /// types of which its output writes one (`types_written`, `unfollowed_ids`).
    types: std::sync::Mutex<crate::seqid::mask_handle::InfoTypes>,
    types_written: crate::seqid::mask_handle::TypesWritten,
    /// `Self::subject_forms`, once asked.
    subject_forms: Option<u8>,
    /// The first query's Seq-id that its record has twice.
    doubled: Option<crate::seqid::ParsedSeqId>,
    handles_read: bool,
    /// The queries of the run's scope (by their number in it) that a later one repeats by the own
    /// keys of its ids, which by them is that query, whether by its handles too
    /// (`refuse_unfollowed_record`).
    key_repeated: rustc_hash::FxHashSet<usize>,
    /// The `-subject` records that the reports have shown (`refuse_unfollowed_record`), for the
    /// later batches (`note_key_repeats`).
    records_shown_as: std::sync::Mutex<RecordsShownAs>,
    /// The count of the batches with records that come without what a count read of them
    /// (`add_batch_records` of `None`: the tests' batches), made at the first such batch with the
    /// scopes' span, program and name (`BatchCount::of`), which asks the run's scope as a loop's
    /// count does (`run_scope`): each batch is read once, by the loop's count
    /// (`BatchCount::take_counted`) or by this one. A batch without records needs no count
    /// (`count_own`; the empty batch that BLASTX's loop takes). `None` in every run whose loop
    /// counts its batches.
    own_count: Option<Box<BatchCount>>,
    /// The input records of the batches added that the `-query_loc` range skips, ascending: what
    /// tells a scope's record number from a searched query's (`holder_of`, `item_of`).
    skipped: Vec<usize>,
    /// The queries that the resolutions of the run's finds (`SubjectFinds::resolve`) have read for
    /// the finds of several queries; empty in a run without such a find.
    holders: std::sync::Mutex<QueryHolders>,
}

/// The queries of a run that hold a key by which one of its `-subject` records is looked up
/// (`IdScope::asked_query_keys`), by that key, for the resolutions of its finds of several queries
/// (`SubjectFinds::resolve`), which ask for the queries that a find is of. The run's scope tells of
/// such a key only the first query that holds it (`ScopeIndex`), and an ordinary run keeps no more.
/// Kept from resolution to resolution (`QueryScopes::holders`), so that each query read is read
/// here once, not at every batch after it for every record found, and each find passes a query that
/// is not its first (`first_of`) once.
#[derive(Debug, Default)]
struct QueryHolders {
    /// By key, the scope's numbers of the queries that hold it, ascending.
    by_key: rustc_hash::FxHashMap<u64, Vec<usize>>,
    /// The scope's numbers below it are read.
    read: usize,
    /// By find, the number below which no query is its first (`first_of`).
    passed: rustc_hash::FxHashMap<AskedFind, usize>,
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
    /// Reads the queries (the scope's numbers) before `end` that are not read yet: `record` gives
    /// the ids of each, `None` for one that no `-subject` record's id matches, at its batch and
    /// after it alike.
    fn read_to<'r>(
        &mut self,
        end: usize,
        scope: &crate::seqid::id_scope::IdScope,
        record: &dyn Fn(usize) -> Option<crate::report::query_bioseq::QueryRecordRef<'r>>,
    ) {
        for item in self.read..end {
            let Some(query) = record(item).and_then(|record| record.own_ids()) else {
                continue;
            };
            scope.asked_query_keys(&query.ids, |key| {
                let holders = self.by_key.entry(key).or_default();
                if holders.last() != Some(&item) {
                    holders.push(item);
                }
            });
        }
        self.read = self.read.max(end);
    }

    /// What `test` gives of the first query of the find `asked`, by the keys `keys`: the first of
    /// the queries read before `end` that hold one of them for which it gives something. The
    /// answer of a query is the same at every batch from its own on, so the queries that gave
    /// nothing are not asked again.
    fn first_of<T>(
        &mut self,
        asked: AskedFind,
        keys: &[u64],
        end: usize,
        test: impl Fn(usize) -> Option<T>,
    ) -> Option<T> {
        let passed = self.passed.get(&asked).copied().unwrap_or(0);
        let first = (self.holding(keys, passed..end)).find_map(|item| Some((item, test(item)?)));
        let (passed, first) = match first {
            Some((item, first)) => (item, Some(first)),
            None => (passed.max(end), None),
        };
        self.passed.insert(asked, passed);
        first
    }

    /// The queries read of the scope's numbers `numbers` that hold one of the keys `keys`, each
    /// once, ascending.
    fn holding<'s>(
        &'s self,
        keys: &[u64],
        numbers: std::ops::Range<usize>,
    ) -> impl Iterator<Item = usize> + 's {
        let mut lists: Vec<&'s [usize]> = (keys.iter())
            .filter_map(|key| self.by_key.get(key))
            .map(|list| &list[list.partition_point(|&item| item < numbers.start)..])
            .collect();
        std::iter::from_fn(move || {
            let next = (lists.iter().filter_map(|list| list.first()).min().copied())
                .filter(|&next| next < numbers.end)?;
            for list in &mut lists {
                if list.first() == Some(&next) {
                    *list = &list[1..];
                }
            }
            Some(next)
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:629-652
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:474-482
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:532-545
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:482-512
/// A searched query whose ids repeat those of an earlier record of its scope (`Meets::Repeat`)
/// in a batch that NCBI searches. NCBI's scope finds the query's Bioseq by its id: the earlier
/// record (`first_input`), whose title, Seq-ids and length every report of the query shows
/// (`Query= q1 a`, outfmt 0's `Length=`, the XML family's definition, the title in its warnings,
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
    /// from the first (`QueryScopes::add_counted_batch`: the run's input records, skipped ones
    /// too), and its letters (the whole record).
    pub(crate) first_input: usize,
    pub(crate) first_length: usize,
}

/// The queries as which reports have shown `-subject` records (`QueryScopes::records_shown_as`).
#[derive(Debug, Default)]
struct RecordsShownAs {
    queries: rustc_hash::FxHashSet<usize>,
    /// Whether one of them was shown where the own keys of the ids alone find several queries, or as
    /// a query that another one repeats by them.
    several: bool,
    /// The records (by subject index) shown as a query that NCBI's scope finds, or a like query, by
    /// its allocator (`QueryScopes::record_shown_like`).
    like: rustc_hash::FxHashSet<u32>,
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
        let like = crate::blastinput::fasta_reader::RecordParts::common(
            (&record.title, record.archive_letters()),
            (&first.title, first_letters),
        );
        self.set_up_parts(
            &mut record.title,
            &mut record.sequence,
            (&first.title, first_letters),
            nucleotide,
        );
        if let Some(source) = record.source.as_deref_mut() {
            source.note_own_like(like);
        }
        Self::set_up_source(
            record.source.as_deref_mut(),
            first.source.as_deref(),
            first_letters,
            own_runs,
        );
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1102-1134 (the request's
    // `LCaseMask`: the reader's mask of the query's own record)
    /// The source of the query's record (`source`; `None`: the reader keeps none) as the earlier
    /// record's (`first`, whose whole letters are `first_letters`): its defline and its Seq-ids,
    /// and where the reader keeps the deflines (the archive's and the search strategy's Bioseqs,
    /// `ReaderConfig::with_defline`) its letters, which the archive's Bioseq of the query holds
    /// (`FastaRecord::archive_letters`, the scope's Bioseq for the id), with the lower-case runs
    /// of the query's own record (`own_runs`, whole record: `RecordSource::own_runs`), which
    /// NCBI's reader masks for `-lcase_masking` (the archive's and the request's `LCaseMask`). The
    /// one producer of these for every program's records.
    pub(crate) fn set_up_source(
        source: Option<&mut crate::blastinput::fasta_reader::RecordSource>,
        first: Option<&crate::blastinput::fasta_reader::RecordSource>,
        first_letters: &[u8],
        own_runs: Vec<(i32, i32)>,
    ) {
        Self::set_up_source_of(
            source,
            first.map(|first| (first.defline.as_slice(), first.believed.as_ref())),
            || std::borrow::Cow::Borrowed(first_letters),
            own_runs,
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
        own_runs: Vec<(i32, i32)>,
    ) {
        let (Some(source), Some((defline, believed))) = (source, first) else {
            return;
        };
        defline.clone_into(&mut source.defline);
        let own_ids = std::mem::replace(&mut source.believed, believed.cloned());
        source.set_own_ids(own_ids);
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
/// match (`Meets`, or another form of an earlier id, `QueryScope::add_version_form`; a query of a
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
    /// other than `Meets::New`, or `QueryScope::add_version_form`); `earlier` gives the Seq-ids of
    /// the searched queries of its batch before it, in order, the first being the run's query
    /// `batch_start`. Whether it is the run's first.
    fn note<'r>(
        &mut self,
        lead: &mut BatchLead<'r>,
        query: usize,
        id: Option<&'r crate::seqid::ParsedSeqId>,
        candidate: bool,
        earlier: impl Iterator<Item = Option<&'r crate::seqid::ParsedSeqId>>,
        batch_start: usize,
    ) -> bool {
        let matches = Self::matches;
        if candidate {
            if let Some(shown) = earlier
                .enumerate()
                .find_map(|(n, other)| matches(other, id).then_some(n))
            {
                let shown = batch_start + shown;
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
    /// that LOSAT does not follow there (`Meets::Other`, or a repeat whose Seq-loc id finds two
    /// earlier records).
    fn read(self, meets: Meets, length: usize, is_searched: bool) -> Option<SetUpRead> {
        if !is_searched {
            return Some(SetUpRead::Skipped);
        }
        let (from, end) = self.interval(length);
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

    /// The interval (its first letter and its end) of a searched record of `length` letters
    /// (`x_FastaToSeqLoc`).
    fn interval(self, length: usize) -> (usize, usize) {
        use crate::blastinput::seq_range::{record_interval, RecordInterval};
        match self
            .query_range
            .map(|range| record_interval(&range, length))
        {
            None => (0, length),
            Some(RecordInterval::Letters { from, to }) => (from, to + 1),
            Some(RecordInterval::Empty | RecordInterval::PastEnd) => (length, length),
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
    /// `CountedBatch::asked`.
    asked: bool,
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

    /// Whether the refusal is of a query that NCBI's scope takes for a `-subject` record or a
    /// database sequence, or that LOSAT does not know (`CountedBatch::refuse_asked`): the reports of
    /// NCBI's run go on with it.
    pub(crate) fn is_asked(&self) -> bool {
        self.asked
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

/// Single-batch library hand-off (`api::run_batches`): either a batch refusal (`Refusal`) or
/// pre-applied repeats (`Repeats`, including repeats referencing an earlier batch whose views are
/// already set on the batch's records).
#[derive(Clone, Debug)]
pub(crate) enum BatchScope {
    Refusal(ScopeRefusal),
    Repeats(Vec<(usize, RepeatQuery)>),
    /// `Repeats` of a BLASTN batch, empty where none refers to an earlier batch, with the warnings
    /// that NCBI's scope of the run writes at its set-up (`QueryScopes::bind_dusted`).
    Dusted(Vec<(usize, RepeatQuery)>, Vec<u8>),
}

impl QueryScopes {
    /// No scope yet: the batches add theirs (`add_counted_batch`).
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
            only_skipped: Default::default(),
            whole_run: None,
            whole_run_handles: crate::seqid::relation::QueryHandles::default(),
            finds_kept: false,
            record_finds: false,
            looks_up_late: false,
            display_finds: false,
            writes_found_queries: false,
            shown_checked: false,
            finds_ahead: false,
            read_ahead: false,
            views_applied: false,
            added: 0,
            refusals_ahead: Default::default(),
            xml_matrix: None,
            reading: SetUpReading::of_program(program),
            query_masks: QueryMasks::None,
            held: HeldIds::default(),
            input_records: 0,
            first_end: 0,
            after_calls: false,
            repeats: Vec::new(),
            batch_logs: Vec::new(),
            named_queries: Vec::new(),
            past_records: Vec::new(),
            log_feed: None,
            whole_run_shares: None,
            logs_from_start: false,
            versions_before: None,
            dust_warnings: None,
            types: Default::default(),
            types_written: Default::default(),
            subject_forms: None,
            doubled: None,
            handles_read: false,
            key_repeated: rustc_hash::FxHashSet::default(),
            records_shown_as: Default::default(),
            own_count: None,
            skipped: Vec::new(),
            holders: Default::default(),
        }
    }

    /// With the Seq-ids `subjects` of the `-subject` records (`None`: a record without ids of its
    /// own), which NCBI's scope holds before the first query (`types`), in a run whose output writes
    /// the types `written` (`report::query_bioseq::FoundWriters::types_written`; a PSSM or strategy
    /// file writes all).
    pub(crate) fn with_subject_types<'r>(
        mut self,
        written: crate::seqid::mask_handle::TypesWritten,
        subjects: impl IntoIterator<Item = Option<&'r BelievedIds>>,
    ) -> Self {
        self.types_written = written;
        let types = self.types.get_mut();
        let types = types.unwrap_or_else(std::sync::PoisonError::into_inner);
        for believed in subjects.into_iter().flatten() {
            types.note((&believed.ids, &believed.best), written, (false, true));
        }
        self
    }

    /// Notes the Seq-ids of every definition line of the database sequences `reported` that the run
    /// reports (`types`; NCBI reads the lines of a sequence that it loads), or
    /// LOSAT's refusal of a run read by what the handles alone tell (`handles_decide`) in which an
    /// info has two types. Of any other run nothing is read here: a program whose loop reads
    /// a batch after the reports of the one before gives those of all batches so far (`reported`),
    /// or notes them all (`always`).
    pub(crate) fn refuse_reported_types<'s>(
        &self,
        reported: impl IntoIterator<Item = &'s crate::report::db_subject::ParsedSubject>,
        always: bool,
    ) -> anyhow::Result<()> {
        if !self.handles_read && !always {
            return Ok(());
        }
        let mut types = self.lock_types();
        for subject in reported {
            for line in subject.deflines() {
                let ids = (&line.ids[..], subject.alignment_id());
                types.note(ids, self.types_written, (false, true));
            }
        }
        drop(types);
        if self.handles_read {
            self.refuse_unfollowed_ids()?;
        }
        Ok(())
    }

    /// Whether the ids of a `-subject` record, with its Seq-align id (`record`), and those of the
    /// query `query` that the scope finds for it give one info two types of which the output writes
    /// one (`unfollowed_ids` of the two alone).
    fn has_types_apart(
        &self,
        record: (&[crate::seqid::ParsedSeqId], &crate::seqid::ParsedSeqId),
        query: &BelievedIds,
    ) -> bool {
        let mut types = crate::seqid::mask_handle::InfoTypes::default();
        types.note(record, self.types_written, (false, true));
        // Not a query's named ids without their names, as which DUST asks for them: the record was
        // read before it, and the output writes them with their own type.
        let query = (&query.ids[..], &query.best);
        types.note(query, self.types_written, (false, true));
        types.mixed().is_some()
    }

    /// Whether NCBI writes the handle of the Seq-id `id` of a `-subject` record or a query with another
    /// type than its own, which one read before it gave its info
    /// (`mask_handle::InfoTypes::gives_other_type`; the scope reads the records before the queries).
    fn gives_other_type(&self, id: &crate::seqid::ParsedSeqId) -> bool {
        self.lock_types().gives_other_type(id)
    }

    fn lock_types(&self) -> std::sync::MutexGuard<'_, crate::seqid::mask_handle::InfoTypes> {
        (self.types.lock()).unwrap_or_else(std::sync::PoisonError::into_inner)
    }

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1161-1185
    /// LOSAT's refusal of a run in which two Seq-ids of one info have two types
    /// (`mask_handle::InfoTypes`) and its output writes one: NCBI writes both with the type of the
    /// first that made the info,
    /// for as long as a handle keeps it, which LOSAT does not follow; and of one in which a query
    /// record has one Seq-id twice (`doubled`), which NCBI's reader drops. Asked where the handles
    /// alone decide how the run is read (`handles_decide`, `report::query_bioseq::check`): of every
    /// other run the ids are written with their own types, and such a record is searched (line
    /// RG-XT items search-mixed-alternative-sseqid and doubled-query-id).
    fn unfollowed_ids(&self) -> Option<String> {
        let mut shown = Vec::new();
        if let Some(id) = &self.doubled {
            crate::seqid::label::fasta(id, &mut shown);
            return Some(format!(
                "a query record has the Seq-id {} twice, beside query records of one accession in \
                 two forms under -parse_deflines (NCBI BLAST+ drops the record); this is not \
                 supported by LOSAT's {}",
                String::from_utf8_lossy(&shown),
                self.name
            ));
        }
        crate::seqid::label::fasta(self.lock_types().mixed()?, &mut shown);
        Some(format!(
            "the Seq-id {} shares its accession's prefix, number of digits and version with a \
             Seq-id of another of the types gb, emb and dbj, beside query records of one accession \
             in two forms under -parse_deflines (NCBI BLAST+ may write it with the other type); \
             this is not supported by LOSAT's {}",
            String::from_utf8_lossy(&shown),
            self.name
        ))
    }

    /// Whether the run has Seq-ids that LOSAT does not follow (`unfollowed_ids`).
    pub(crate) fn has_unfollowed_ids(&self) -> bool {
        self.doubled.is_some() || self.lock_types().mixed().is_some()
    }

    /// `unfollowed_ids` as an error, for a caller that reads the run by what the handles alone tell.
    pub(crate) fn refuse_unfollowed_ids(&self) -> anyhow::Result<()> {
        match self.unfollowed_ids() {
            Some(refusal) => Err(anyhow::anyhow!(refusal)),
            None => Ok(()),
        }
    }

    /// LOSAT's refusal of a `-subject` record that a report shows, where the run has Seq-ids that
    /// LOSAT does not follow (`refuse_unfollowed_ids`) and what the record's lookup finds in the
    /// run's scope (`found`) is several queries by the own keys of the ids, or one that a query of
    /// any batch repeats by them (`key_repeated`), whole or for its handles alone to tell. A run whose
    /// repeat or whose second type comes with a batch still to be read is refused where the scope
    /// takes that batch (`note_key_repeats`).
    pub(crate) fn refuse_unfollowed_record(
        &self,
        found: crate::seqid::relation::Found,
    ) -> anyhow::Result<()> {
        let shown = self.records_shown_as.lock();
        let mut shown = shown.unwrap_or_else(std::sync::PoisonError::into_inner);
        if let crate::seqid::relation::Found::Query { item, .. } = found {
            shown.queries.insert(item);
            if !self.key_repeated.contains(&item) {
                return Ok(());
            }
        }
        shown.several = true;
        drop(shown);
        self.refuse_unfollowed_ids()
    }

    /// Whether the first report that showed the `-subject` record of subject index `record` took a
    /// query for it that NCBI's scope finds, or a like query, by the addresses that its allocator
    /// gives (`report::query_bioseq`): the scope keeps that find, whichever it is, for the later
    /// reports.
    pub(crate) fn record_shown_like(&self, record: u32) -> bool {
        let shown = self.records_shown_as.lock();
        let shown = shown.unwrap_or_else(std::sync::PoisonError::into_inner);
        shown.like.contains(&record)
    }

    /// Notes such a first report of the record `record` (`record_shown_like`).
    pub(crate) fn note_record_shown_like(&self, record: u32) {
        let shown = self.records_shown_as.lock();
        let mut shown = shown.unwrap_or_else(std::sync::PoisonError::into_inner);
        shown.like.insert(record);
    }

    /// Notes the queries that the batch `counted` repeats by the own keys of its ids
    /// (`key_repeated`). Whether a report has shown a `-subject` record as one of these or one of the
    /// batches before, or where those keys find several queries (`records_shown_as`).
    fn note_key_repeats(&mut self, counted: &CountedBatch) -> bool {
        let shown = self.records_shown_as.get_mut();
        let shown = shown.unwrap_or_else(std::sync::PoisonError::into_inner);
        for (_, read) in &counted.reads {
            if let Meets::Repeat {
                first: Some((first, _)),
            } = read.by_key.unwrap_or(read.meets)
            {
                shown.several |= shown.queries.contains(&first);
                self.key_repeated.insert(first);
            }
        }
        shown.several
    }

    /// Whether the handles of the ids alone tell how the batch `records` (`counted`: what its count
    /// read) is read: by the own keys of the ids, which do not tell a name or a type beside an
    /// accession, a record meets several earlier ones or one in part (`Meets`), or is a repeat
    /// whose read past its earlier record's end stops the batch or psiblast's and deltablast's
    /// run.
    fn handles_decide<'r>(
        &self,
        counted: &CountedBatch,
        records: impl Iterator<Item = (Option<&'r BelievedIds>, usize, bool)>,
    ) -> bool {
        if (counted.reads.iter()).all(|(_, read)| read.by_key.is_none()) {
            return false;
        }
        let mut counted_reads = counted.reads.iter().peekable();
        let mut reads = Vec::new();
        for (place, (_, length, is_searched)) in records.enumerate() {
            let read = counted_reads
                .next_if(|&&(at, _)| at == place)
                .map_or(RecordRead::NEW, |&(_, read)| read);
            let by_key = read.by_key.unwrap_or(read.meets);
            if matches!(by_key, Meets::Other | Meets::Repeat { first: None }) {
                return true;
            }
            reads.extend(self.reading.read(by_key, length, is_searched));
        }
        let past_end = |read: &SetUpRead| matches!(read, SetUpRead::PastFirst { .. });
        let one_query = matches!(self.program, "PSIBLAST" | "DELTABLAST");
        let stops = |reads: &[SetUpRead]| {
            reads.iter().any(past_end)
                && (one_query || setup_queries_failure(reads, self.query_masks).is_some())
        };
        // The batch, and the one that the keys end within it.
        stops(&reads) || (counted.key_end).is_some_and(|end| stops(&reads[..end]))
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

    /// Single-batch library hand-off (`api::run_batches`): attaches either a batch refusal
    /// (`BatchScope::Refusal`) or pre-applied repeats (`BatchScope::Repeats`, including repeats
    /// referencing an earlier batch outside the single-batch call, whose views are already set on
    /// the batch's records).
    pub(crate) fn with_batch_scope(mut self, scope: Option<BatchScope>) -> Self {
        let scope = match scope {
            Some(BatchScope::Dusted(repeats, warnings)) => {
                self.dust_warnings = Some(warnings);
                Some(BatchScope::Repeats(repeats))
            }
            scope => scope,
        };
        match scope {
            Some(BatchScope::Refusal(refusal)) => {
                self.refusals_ahead = std::iter::once((0, refusal.into())).collect();
            }
            Some(BatchScope::Repeats(repeats)) if !repeats.is_empty() => {
                self.repeats = repeats;
                self.views_applied = true;
                self.read_ahead = true;
            }
            Some(BatchScope::Repeats(_) | BatchScope::Dusted(..)) | None => {}
        }
        self
    }

    /// With `after`, the scope of a call after others of one run (`api::run_batches`' calls after
    /// the first, `first_query_ordinal` above 0): none of its queries is of the run's first batch,
    /// so every query read is of a later one (`read_finds` from 0, `SubjectFinds::resolve`).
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

    /// With `kept` and the run's span: the program reads each batch as the finds that the reports
    /// before it told have it (`find_to_keep`, `keep_finds`). BLASTP's, with psiblast's and
    /// deltablast's, BLASTN's and TBLASTX's database searches whose formats all keep the run's
    /// scope (outfmt 5; a call that writes others too searches them apart where a later batch may
    /// be read so, `BatchCount::later_batch_meets_earlier`).
    pub(crate) fn with_finds_kept(mut self, kept: bool) -> Self {
        self.finds_kept = kept && self.span == QueryScopeSpan::Run;
        self
    }

    /// Of a program that does not tell the scope's log its reports (every one but BLASTN and TBLASTX),
    /// with the run's `-outfmt` values `outfmts` of a search of the shape `call`: a query that NCBI's
    /// scope then has as an untitled one of a batch before is read by the own keys of its ids
    /// (`UntitledQueries`).
    pub(crate) fn with_untitled_queries<O: AsRef<[u8]>>(
        mut self,
        outfmts: impl IntoIterator<Item = O>,
        (subject, iterative): (bool, bool),
    ) -> Self {
        if self.span == QueryScopeSpan::Run {
            let call = crate::report::lookup_order::CallShape {
                subject,
                iterative,
                archive_after_prefetch: false,
                sorted: false,
            };
            let orders = crate::report::lookup_order::Lookups::of_call(outfmts, call);
            self.adding.untitled =
                UntitledQueries::of(&orders, (self.program, subject)).map(Box::new);
        }
        self
    }

    /// With `found_only`, the run writes no query by its own Seq-id where NCBI's scope finds an
    /// earlier query for it (`outfmts_write_found_queries`, and no search strategy request or PSSM
    /// file): the type of such an id is written nowhere (`types`).
    pub(crate) fn with_queries_as_found(mut self, found_only: bool) -> Self {
        self.writes_found_queries = found_only;
        self
    }

    /// With `follows` and the run's span: the program reads each batch as the finds of the `-subject`
    /// records that the reports before it told have it (`record_find_to_keep`): BLASTN's, whose
    /// loop reads a batch after the reports' checks of the one before, and blastp's and one-round
    /// psiblast's, which read all batches so before the search (`record_finds_to_expect`), and
    /// TBLASTX's. Without `looked_up`, where a report writes the Seq-align id alone (outfmt 8, 9 and
    /// 12), which looks no record up, the later query is itself to NCBI (review RVPPOE E1), but
    /// where psiblast's one round saves its PSSM, which looks up the records that it takes.
    /// `described`: every report looks up the display id too of each record that it shows (outfmt 0
    /// to 4, whose description lines are not fewer than the hits), whose find the program follows
    /// alike (`display_find_to_keep`). tblastn's batches, and those of psiblast's and deltablast's
    /// rounds in outfmt 8, 9 and 12, are read by no such find (`looked_up` false): they write a run
    /// whose reports do not show the record, or whose PSSMs do not take it
    /// (`SubjectFinds::unfollowed`).
    pub(crate) fn with_record_finds(
        mut self,
        follows: bool,
        looked_up: bool,
        described: bool,
    ) -> Self {
        self.shown_checked = follows && self.span == QueryScopeSpan::Run;
        self.record_finds = self.shown_checked && looked_up;
        self.display_finds = self.record_finds && described;
        self
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-773
    /// With `held`, a report of the run is an XML2 or JSON document (outfmt 13 to 16), made after
    /// the last batch: its records are looked up at their batch's prefetch, but not where
    /// `PRE_FETCH_SEQS_LIMIT` may turn that off. Such a run is then read by no find that its reports
    /// tell (`with_record_finds`), as one whose reports look no record up: refused where a report
    /// shows a record of a later batch's query, or one that is found as a query (`looks_up_late`).
    pub(crate) fn with_held_reports(mut self, held: bool) -> Self {
        if held && !matches!(crate::blastinput::app::prefetch_seqs_limit(), Ok(None)) {
            (self.record_finds, self.display_finds) = (false, false);
            self.looks_up_late = true;
        }
        self
    }

    /// Whether a report may look a `-subject` record up with the later batches' queries in the scope
    /// (`with_held_reports`).
    pub(crate) fn looks_up_late(&self) -> bool {
        self.looks_up_late
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:984-1057
    /// The run's scope keeps the finds `finds` (`KeptFind`), before the first query whose id one is
    /// the find of is read: that query, and every later one of its handle, is then read as a
    /// repeat of the query found (`Meets::Repeat`). A handle keeps its first find.
    pub(crate) fn keep_finds(&mut self, finds: Vec<KeptFind>) {
        if finds.is_empty() {
            return;
        }
        let log = self.adding.log.get_or_insert_with(Default::default);
        log.begin_batch(self.batch_starts.len());
        for find in finds {
            log.tell(find.handle, find.query);
        }
    }

    /// The finds that `keep_finds` kept: each handle and its query.
    fn kept_finds(&self) -> impl Iterator<Item = (&[u8], usize)> {
        self.adding.log.iter().flat_map(|log| log.told())
    }

    /// Whether the batches added are read by finds of the reports (`keep_finds`), or their reports
    /// may tell one (`finds_to_expect` of `records` and `reported`): a run searched together, whose
    /// reports are then checked before the first is written.
    pub(crate) fn reads_by_finds(
        &self,
        records: &[FastaRecord],
        reported: impl Fn(&crate::seqid::ParsedSeqId) -> bool,
    ) -> bool {
        self.finds_kept
            && (self.kept_finds().next().is_some()
                || !self.finds_to_expect(records, reported).is_empty())
    }

    /// Whether a report of the run may tell a find that a later batch's reading follows
    /// (`find_to_keep`), of the batches added: a query is first with the handle of an own key that
    /// an earlier query holds by another. None under a `-query_loc` range, whose reports refuse
    /// such a find (`find_to_keep`).
    pub(crate) fn may_keep_finds(&self) -> bool {
        self.finds_kept
            && self.reading.query_range.is_none()
            && self.adding.handles.past_another_handle() > 0
    }

    /// The finds that the reports of the batches added may tell (`KeptFind`), of the input records
    /// `records`: of each id that a query is first with the handle of, and whose own key a query of
    /// an earlier batch holds by another, where the search may report a sequence of it (`reported`)
    /// and the scope does not keep its find, as the first query with that key.
    pub(crate) fn finds_to_expect(
        &self,
        records: &[FastaRecord],
        reported: impl Fn(&crate::seqid::ParsedSeqId) -> bool,
    ) -> Vec<KeptFind> {
        let mut finds = Vec::new();
        if !self.may_keep_finds() {
            return finds;
        }
        let mut before = None;
        for holder in self.adding.handles.past_another_records() {
            // A record is listed once for each such handle, one after the other.
            if before.replace(holder) == Some(holder) {
                continue;
            }
            let (Some(batch), Some(believed)) = (
                self.batch_records_of(holder),
                // Its own ids: a query that repeats an earlier one by its Seq-loc id may be the first
                // with the handle of another id, which a later query then reads.
                records.get(holder).and_then(FastaRecord::seq_loc_believed),
            ) else {
                continue;
            };
            for id in &believed.ids {
                let Some(first) = self
                    .first_with_own_key(id)
                    .filter(|&first| first < batch.start)
                else {
                    continue;
                };
                let mut handle = Vec::new();
                if self.adding.handles.first_past_another_handle(id) == Some(holder)
                    && !self.keeps(id)
                    && reported(id)
                    && crate::seqid::relation::query_handle_into(id, &mut handle)
                {
                    finds.push(KeptFind {
                        handle,
                        query: first,
                    });
                }
            }
        }
        finds
    }

    /// `keep_finds`; with `ahead` of the finds that a walk of the reports of every batch told, for
    /// another walk of them all: it tells them again (`later_batch_holds`), so that the program
    /// knows whether the batches were read by them (`reads_by`).
    pub(crate) fn keep_finds_ahead(&mut self, finds: Vec<KeptFind>, ahead: bool) {
        self.finds_ahead |= ahead;
        self.keep_finds(finds);
    }

    /// Whether the finds `told` by the run's reports are those that its batches were read with
    /// (each may be told by several reports; a handle keeps its first find, as in `keep_finds`).
    pub(crate) fn reads_by(&self, told: &[KeptFind]) -> bool {
        let mut first_told = rustc_hash::FxHashMap::default();
        for find in told {
            first_told
                .entry(find.handle.as_slice())
                .or_insert(find.query);
        }
        self.kept_finds().count() == first_told.len()
            && (self.kept_finds()).all(|(handle, query)| first_told.get(handle) == Some(&query))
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

    /// The batch of the input records `records` (`skipped` as `add_counted_batch`'s), whose first
    /// searched query is `first_searched`, that NCBI's check of a batch stops after its reader has
    /// added the batch's records to the scope and its request is made (`read_batches`'
    /// `batch_error`, whose request the program writes: `QueryBatches::stop_batch`): its repeats
    /// join the scopes', so that the program's views (`repeat_views`) hold them in that request as
    /// NCBI's scope finds them, the earlier record's Bioseq (NCBI BLAST+ 2.17.0, probe 5 of line
    /// RG-KB item 7d: psiblast `-subject` with `>q1` of 30 letters, a record without letters and
    /// `>q1` of 80, whose second batch stops with `PSI-BLAST only accepts one protein sequence as
    /// query`). The check comes before the batch's set-up, so LOSAT's refusal of the batch never
    /// comes, and no result of the batch is formatted: the XML family's notes (`HeldIds`) stay
    /// those of the batches before.
    fn add_stopped_batch(
        &mut self,
        records: &[FastaRecord],
        skipped: &[bool],
        first_searched: usize,
        counted: Option<CountedBatch>,
    ) {
        let held = std::mem::take(&mut self.held);
        let refusal = self
            .add_counted_batch(records, skipped, first_searched, counted)
            .err();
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

    /// The place among the records (skipped ones too) of the scope of the searched queries `span`
    /// (`span_of`; `batch_span_of`, one batch's) of the earlier record that the scope finds for the
    /// own Seq-id of the searched query `query` (`repeat`). `None` for a query that finds itself,
    /// as one does in a scope that does not hold its earlier record.
    #[inline]
    pub(crate) fn earlier_place(
        &self,
        query: usize,
        span: &std::ops::Range<usize>,
    ) -> Option<usize> {
        let repeat = Self::repeat(Some(self), query)?;
        let starts = if self.tells_batches {
            &self.batch_starts
        } else {
            &self.starts
        };
        let after = starts.partition_point(|&(start, _)| start <= span.start);
        let first = after.checked_sub(1).map_or(0, |scope| starts[scope].1);
        repeat.first_input.checked_sub(first)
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

    /// Adds the batch of the input records `records`, whose first searched query is
    /// `first_searched` (a new scope, or with `Run` the one scope), or LOSAT's refusal of a
    /// record with the id of another of the scope (`ScopeRefusal`). The batch is NCBI's
    /// (`BatchCount`); `skipped`: by record, whether a `-query_loc` range skips it. `counted`:
    /// what the batch's count read of its records (`BatchCount::take_counted`), which the scopes
    /// take instead of reading the records again (`add_batch_records`).
    pub(crate) fn add_counted_batch(
        &mut self,
        records: &[FastaRecord],
        skipped: &[bool],
        first_searched: usize,
        counted: Option<CountedBatch>,
    ) -> anyhow::Result<()> {
        self.add_batch_records(
            records
                .iter()
                .zip(skipped)
                .map(|(record, &skipped)| (record.believed(), record.seq().len(), !skipped)),
            first_searched,
            counted,
        )
    }

    /// `add_counted_batch` of a batch that no count counted: the scopes' own count reads it
    /// (`own_count`).
    #[cfg(test)]
    pub(crate) fn add_batch(
        &mut self,
        records: &[FastaRecord],
        skipped: &[bool],
        first_searched: usize,
    ) -> anyhow::Result<()> {
        self.add_counted_batch(records, skipped, first_searched, None)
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

    /// `add_counted_batch` of the records of a batch by their ids (`BelievedIds`, `None` without
    /// ids of their own), the letters of each whole record and whether it is searched (not skipped
    /// by a `-query_loc` range; BLASTX's reader has records of its own), with what the batch's
    /// count read of them (`counted`, `BatchCount::take_counted`; `None`: the scopes' own count
    /// reads them, `own_count`). The scopes read no record again: a scope of one batch is the
    /// count's (`CountedBatch::scope`), and the run's scope takes the count's part of the batch
    /// (`QueryScope::absorb`: the records' keys, for what it finds, `of_query`, and their handles
    /// and letters, which the count asks of the batches before its next, `run_scope`); how each
    /// record met its scope, the refusal and whether NCBI's set-up follows it are the count's
    /// (`CountedBatch`). A refused
    /// batch's other records are in the scope too, for what NCBI's set-up of the batch reads
    /// (`ScopeRefusal`).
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
    /// `Meets::New`, or another form of an earlier id, `QueryScope::add_version_form`).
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
        counted: Option<CountedBatch>,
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
            return Ok(());
        }
        let records = records.into_iter();
        let batch_records = records.clone();
        let mut counted = match counted {
            Some(counted) => counted,
            None => self.count_own(records.clone()),
        };
        debug_assert!(
            counted.records == 0 || (counted.name == self.name && counted.scope.is_some()),
            "the count's refusals name the scopes' name, its part of the batch comes with it"
        );
        {
            let written = self.types_written;
            let types = self.types.get_mut();
            let types = types.unwrap_or_else(std::sync::PoisonError::into_inner);
            // DUST asks the scope for each id of a masked query without its name too
            // (`dust_binds`), which makes the info of a named id, once the batch is read.
            let dusted = matches!(self.query_masks, QueryMasks::Reads { .. })
                && written != crate::seqid::mask_handle::TypesWritten::None;
            for named in [false, true].into_iter().take(1 + usize::from(dusted)) {
                let mut reads = counted.reads.iter().peekable();
                for (place, (believed, _, _)) in batch_records.clone().enumerate() {
                    // A query of one Seq-id that repeats an earlier one is written as that one alone.
                    let read = reads.next_if(|&&(at, _)| at == place);
                    let Some(believed) = believed else {
                        continue;
                    };
                    let ids = &believed.ids[..];
                    let repeats = self.writes_found_queries
                        && read.is_some_and(|(_, read)| {
                            matches!(read.meets, Meets::Repeat { first: Some(_) }) && ids.len() == 1
                        });
                    types.note((ids, &believed.best), written, (named, !repeats));
                    if !named && ids.len() > 1 && self.doubled.is_none() {
                        self.doubled = crate::seqid::relation::doubled_id(ids).cloned();
                    }
                }
            }
        }
        self.handles_read |= self.handles_decide(&counted, batch_records.clone());
        self.handles_read |= self.span == QueryScopeSpan::Run && self.note_key_repeats(&counted);
        if let Some(message) = self.unfollowed_ids().filter(|_| self.handles_read) {
            counted.refusal = Some(message);
            counted.unexplained = true;
        }
        let first_batch = self.starts.is_empty();
        if first_batch || self.span == QueryScopeSpan::Batch {
            // `adding` is empty: the run's first batch, or the last batch's scope finished.
            self.starts.push((first_searched, self.input_records));
        }
        // The number in the scope of the batch's first record: a scope of one batch is the count's
        // scope of the batch's records alone; the run's scope takes the count's part of the batch,
        // the records' keys, handles and letters, whose questions the count asked of it
        // (`BatchCount`, `run_scope`): what the scope finds for the reports (`of_query`) is the
        // same as of the records' ids added one by one.
        let before = match self.span {
            QueryScopeSpan::Batch => {
                self.adding = counted.scope.take().unwrap_or_default();
                0
            }
            QueryScopeSpan::Run => {
                let before = self.adding.records;
                if let Some(part) = counted.scope.take() {
                    self.adding.absorb(part);
                }
                if let Some(untitled) = self.adding.untitled.as_deref_mut() {
                    untitled.note_batch(batch_records.clone(), before, &counted.reads);
                }
                before
            }
        };
        self.numbered &= before == first_searched;
        let message = counted.refusal.take();
        // Whether a refusal of the batch is of a record that is not a repeat NCBI's set-up
        // follows (`SetUpRead::InFirst`, `SetUpRead::PastFirst`): such a refusal stays.
        let (unexplained, asked) = (counted.unexplained, counted.asked);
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
        // The count's reads of the records that are not new ones alone, by place (ascending).
        let mut counted_reads = counted.reads.iter().peekable();
        for (place, (believed, length, is_searched)) in records.enumerate() {
            records_read = place + 1;
            let read = counted_reads
                .next_if(|&&(at, _)| at == place)
                .map_or(RecordRead::NEW, |&(_, read)| read);
            let read_meets = read.meets;
            self.numbered &=
                is_searched && believed.is_some() && !matches!(read_meets, Meets::Repeat { .. });
            if !is_searched {
                self.skipped.push(self.input_records + place);
            }
            if let Some(batch_reads) = reads
                .as_mut()
                .filter(|batch_reads| read_meets != Meets::New || !batch_reads.is_empty())
            {
                if batch_reads.is_empty() {
                    batch_reads.extend(reading.of_new_records(batch_records.clone().take(place)));
                }
                match reading.read(read_meets, length, is_searched) {
                    Some(set_up) => batch_reads.push(set_up),
                    None => reads = None,
                }
            }
            if let Some(believed) = believed {
                // No key to take back in a run whose range has skipped no record so far.
                let notes = !(is_searched && self.only_skipped.is_empty())
                    && self.reading.query_range.is_some();
                if self.span == QueryScopeSpan::Run && notes {
                    note_only_skipped(
                        &mut self.only_skipped,
                        &self.adding.index,
                        (&believed.ids, before + place),
                        is_searched,
                    );
                }
            }
            if is_searched {
                let id = believed.map(|believed| &believed.best);
                let candidate = read.other_form || (id.is_some() && read_meets != Meets::New);
                let earlier = batch_records
                    .clone()
                    .take(place)
                    .filter(|&(_, _, searched)| searched)
                    .map(|(believed, _, _)| believed.map(|believed| &believed.best));
                let query = first_searched + searched;
                if searched == 0 {
                    first_id = id;
                }
                holds_first |=
                    self.held
                        .note(&mut lead, query, id, candidate, earlier, first_searched);
                searched += 1;
            }
        }
        debug_assert_eq!(
            counted.records, records_read,
            "the count read the batch's records"
        );
        self.input_records += records_read;
        if first_batch && !self.after_calls {
            self.first_end = self.input_records;
        }
        match self.span {
            QueryScopeSpan::Run => {
                debug_assert_eq!(
                    self.adding.records,
                    before + records_read,
                    "the run's scope took the count's part of the batch's records"
                );
                self.adding.index.settle();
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
            }
        }
        self.held
            .end_batch(lead, first_searched, first_id, searched);
        let Some(message) = message else {
            return Ok(());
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
        let scope_input = self.starts.last().map_or(0, |&(_, input)| input);
        let mut repeats = reads
            .as_deref()
            .filter(|_| !unexplained)
            .and_then(|batch_reads| repeat_queries(batch_reads, first_searched, scope_input));
        if let Some(repeats) =
            repeats.take_if(|repeats| set_up && follows_repeats(self.program, repeats))
        {
            self.repeats.extend(repeats);
            return Ok(());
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
            asked,
        }
        .into())
    }

    /// What the scopes' own count read of the records `records` of a batch that comes without
    /// what its count read (`add_batch_records` of `None`; `own_count`, made at the first such
    /// batch with records: with the run's scope, before any record of the run, so that it reads
    /// every record). A batch without records reads nothing: no count is made for it.
    fn count_own<'r>(
        &mut self,
        records: impl Iterator<
                Item = (
                    Option<&'r crate::blastinput::fasta_reader::believed::BelievedIds>,
                    usize,
                    bool,
                ),
            > + Clone,
    ) -> CountedBatch {
        if records.clone().next().is_none() {
            return CountedBatch::default();
        }
        debug_assert!(
            self.own_count.is_some()
                || self.span == QueryScopeSpan::Batch
                || self.adding.records == 0,
            "the run's scope counts its records by one count from the first"
        );
        if self.own_count.is_none() {
            self.own_count = BatchCount::of(Some(&*self)).map(Box::new);
        }
        let run = (self.span == QueryScopeSpan::Run).then_some(&self.adding);
        let count = self.own_count.as_deref_mut().expect("made above");
        count.count_batch(records, run)
    }

    /// The run's scope (`QueryScopeSpan::Run`): every batch's records added so far, of which the
    /// batches' count asks the records before its batch (`BatchCount::count`'s `run`); `None` with
    /// the batch's span, whose count reads each batch's records alone.
    pub(crate) fn run_scope(&self) -> Option<&QueryScope> {
        (self.span == QueryScopeSpan::Run).then_some(&self.adding)
    }

    /// The end of the reading of the run's records (`read_batches`, which counts and adds every
    /// batch before the search): the run's scope drops what only its reader asks
    /// (`QueryScope::end_reading`); its keys stay for what it finds.
    pub(crate) fn end_reading(&mut self) {
        if self.span == QueryScopeSpan::Run {
            self.adding.end_reading();
        }
    }

    /// `with_whole_run` of the ids of the input records `records` (every query of the run), where
    /// NCBI's scope holds them when the reports read the database sequences (outfmt 5) and the
    /// batches are cut as the search goes (blastn's, tblastx's loops), with their
    /// `whole_run_handles`.
    pub(crate) fn with_whole_run_of(mut self, records: &[FastaRecord]) -> Self {
        use crate::seqid::id_scope::{match_form, version_key, MATCH_FORM_VERSIONLESS};
        if self.span != QueryScopeSpan::Run {
            return self;
        }
        let ids_of = |item: usize| {
            records[item]
                .believed()
                .map_or(&[][..], |believed| &believed.ids)
        };
        let mut whole_run = crate::seqid::relation::QueryIndex::default();
        // The ids of an accession alone, by the key of one with a version.
        let mut versionless = Vec::new();
        for item in 0..records.len() {
            for id in ids_of(item) {
                if match_form(id) == MATCH_FORM_VERSIONLESS {
                    versionless.extend(version_key(id, false));
                }
                let own = crate::seqid::relation::OwnKeys::of(id);
                if let Some(first) = whole_run.add_keys(item, own.keys(), id) {
                    self.whole_run_handles
                        .note_past_another_handle(item, id, ids_of(first));
                }
            }
        }
        self.whole_run_shares = Some(whole_run.shares_kinds());
        self.logs_from_start = whole_run.shares_kinds()
            || self.whole_run_handles.past_another_handle() > 0
            || (versionless.iter()).any(|&key| whole_run.first_holder(key).is_some());
        whole_run.settle();
        self.with_whole_run(whole_run)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:984-1057
    /// Whether, of the run's scope, a query of a batch after that of the searched query `first`
    /// is the first that holds the id `id` itself, by its handle, while an earlier query holds
    /// its own key by another handle (`gb|X.1|KCNA`, then `gb|X.1|` for `id` `gb|X.1|`), and the
    /// scope does not keep the find of `id` yet (`keep_finds`), or keeps it from a walk before
    /// (`keep_finds_ahead`), to be told again: NCBI's scope then finds an earlier query for `id`
    /// where `first`'s report looks it up, and keeps that find when it adds the later one
    /// (`report::query_bioseq::check`). A record that a `-query_loc` range skips counts too.
    /// `false` where the scopes do not tell the batches apart (`with_batch_starts`), as
    /// `batch_of_find` then tells no batch.
    pub(crate) fn later_batch_holds(&self, first: usize, id: &crate::seqid::ParsedSeqId) -> bool {
        let handles = match &self.whole_run {
            Some(_) => &self.whole_run_handles,
            None => &self.adding.handles,
        };
        handles
            .first_past_another_handle(id)
            .zip(self.batch_records_of(first))
            .is_some_and(|(holder, batch)| holder >= batch.end)
            && (self.finds_ahead || !self.keeps(id))
    }

    /// Whether the run's scope keeps the find of the Seq-id `id` (`keep_finds`).
    fn keeps(&self, id: &crate::seqid::ParsedSeqId) -> bool {
        if self.adding.log.is_none() {
            return false;
        }
        let mut handle = Vec::new();
        crate::seqid::relation::query_handle_into(id, &mut handle)
            && kept_query(Some(&self.adding), Some(&handle)).is_some()
    }

    /// The find that NCBI's scope keeps for the Seq-id `id`, which a later batch's query holds
    /// first (`later_batch_holds`), where the report of the searched query `first` looked it up
    /// first and the scope found the query `found`. `None` where the program does not read its
    /// later batches by it (`with_finds_kept`; under a `-query_loc` range none does), and where the
    /// scope did not hold `found` at that lookup.
    pub(crate) fn find_to_keep(
        &self,
        first: usize,
        id: &crate::seqid::ParsedSeqId,
        found: HolderRecord,
    ) -> Option<KeptFind> {
        if !self.finds_kept || self.reading.query_range.is_some() {
            return None;
        }
        let query = self.item_of(found);
        let held = self.batch_records_of(first)?.end;
        let mut handle = Vec::new();
        (query < held && crate::seqid::relation::query_handle_into(id, &mut handle))
            .then_some(KeptFind { handle, query })
    }

    /// The find that NCBI's scope keeps for the run once a report has shown a `-subject` record of
    /// the Seq-align id `id` as the query `found`: a later batch's query with the record's handle is
    /// read as that one. `None` where the scope keeps it, and where the program does not read its
    /// batches by it (`with_record_finds`; under a `-query_loc` range none does).
    pub(crate) fn record_find_to_keep(
        &self,
        id: &crate::seqid::ParsedSeqId,
        found: HolderRecord,
    ) -> Option<KeptFind> {
        let mut handle = Vec::new();
        (self.follows_record_finds()
            && (self.finds_ahead || !self.keeps(id))
            && crate::seqid::relation::query_handle_into(id, &mut handle))
        .then(|| KeptFind {
            handle,
            query: self.item_of(found),
        })
    }

    /// Whether the program reads its later batches by the finds of the `-subject` records that its
    /// reports tell (`with_record_finds`): under a `-query_loc` range none does.
    fn follows_record_finds(&self) -> bool {
        self.record_finds && self.reading.query_range.is_none()
    }

    /// `record_find_to_keep` of a record's display id `id`, which a description line looked up and
    /// found the query `found` for: `None` where a report of the run may not look it up
    /// (`with_record_finds`).
    pub(crate) fn display_find_to_keep(
        &self,
        id: &crate::seqid::ParsedSeqId,
        found: HolderRecord,
    ) -> Option<KeptFind> {
        self.record_find_to_keep(id, found)
            .filter(|_| self.display_finds)
    }

    /// The Seq-ids of the `-subject` record `subject` whose finds the program follows
    /// (`with_record_finds`): the Seq-align id, and the display id that a description line looks up.
    fn followed_ids<'s>(
        &self,
        subject: &'s crate::report::db_subject::ParsedSubject,
    ) -> impl Iterator<Item = &'s crate::seqid::ParsedSeqId> {
        let display = (subject.display_other_id()).filter(|_| self.display_finds);
        std::iter::once(subject.alignment_id()).chain(display)
    }

    /// The finds of the `-subject` records `records` (by subject index) that the reports of a batch
    /// may tell (`record_find_to_keep`), for a program that reads all batches before it searches:
    /// each where a query past the first batch is the first with the handle of an id that the
    /// reports look up (`later_own_handle`), as an earlier query, the first with its own key. Told
    /// where the first report that shows the record is of the earlier query's batch or a later one,
    /// before the later query's. The run is read by those that a search of it as read without them tells
    /// (`blastp::blast_engine::kept_finds::told_record_finds`, `keep_finds_ahead`), and refused
    /// where its own reports do not tell them before that later query's batch
    /// (`record_find_untold`).
    pub(crate) fn record_finds_to_expect<'s, 'r>(
        &self,
        records: impl IntoIterator<Item = (u32, &'s crate::report::db_subject::ParsedSubject)>,
        best: &dyn Fn(usize) -> Option<&'r crate::seqid::ParsedSeqId>,
    ) -> Vec<RecordFind> {
        let mut expected = Vec::new();
        if !self.follows_record_finds() {
            return expected;
        }
        for (record, subject) in records {
            expected.extend(self.followed_ids(subject).filter_map(|id| {
                // A query of a batch between that holds the id itself is what the report finds.
                let later = (self.later_own_handle(id, best)).filter(|&later| {
                    self.adding.handles.first_past_another_handle(id) == Some(later)
                })?;
                let query = (self.first_with_own_key(id)).filter(|&first| first < later)?;
                let mut handle = Vec::new();
                crate::seqid::relation::query_handle_into(id, &mut handle).then_some(RecordFind {
                    find: KeptFind { handle, query },
                    record,
                    later,
                })
            }));
        }
        expected
    }

    /// Whether the run was read by a find of the `-subject` record `subject`
    /// (`record_finds_to_expect`) that its reports did not tell as the first of that id
    /// before the batch of the later query that it decides: `told`, the finds in the order of the
    /// reports, each with the end of the input records of its report's batch.
    pub(crate) fn record_find_untold<'r>(
        &self,
        subject: &crate::report::db_subject::ParsedSubject,
        told: &[(KeptFind, usize)],
        best: &dyn Fn(usize) -> Option<&'r crate::seqid::ParsedSeqId>,
    ) -> bool {
        if !self.finds_ahead {
            return false;
        }
        let mut handle = Vec::new();
        self.followed_ids(subject).any(|id| {
            let Some(query) = self.record_kept(id) else {
                return false;
            };
            handle.clear();
            let first = (crate::seqid::relation::query_handle_into(id, &mut handle))
                .then(|| told.iter().find(|(find, _)| find.handle == handle))
                .flatten();
            // A later query whose batch is not searched (its set-up fails) is not at hand: that
            // batch comes after the reports.
            !first.is_some_and(|(find, end)| {
                find.query == query
                    && (self.first_read_by(id, best)).is_none_or(|later| *end <= later)
            })
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:131-142, 440-452
    /// Whether LOSAT does not follow NCBI's SAM of the `-subject` record `subject`, whose accession
    /// a query has (`ids`: the Seq-ids of each query at hand): its target lines take one line for
    /// the queries that a repeated id joins though their other ids differ, where one of them has an
    /// id of the record (a query that is not at hand has none). A record that a report before showed
    /// as a query (`record_kept`), or whose Seq-align id is a query's GI, is that query in every
    /// line, whose Bioseq NCBI looks up again by its accession, as it does each query of the batch:
    /// followed where each of these finds itself. The query that the record's display id finds is
    /// followed by the reports (`report::query_bioseq::DisplayLookup::Rows`).
    fn sam_unsure<'r>(
        &self,
        subject: &crate::report::db_subject::ParsedSubject,
        ids: &dyn Fn(usize) -> Option<&'r BelievedIds>,
    ) -> bool {
        use crate::seqid::relation::OwnKeys;
        // An id whose own key is its handle (a GI) finds the first query that has it, read by it.
        let of_own_handle = |id: &crate::seqid::ParsedSeqId| {
            (!crate::seqid::relation::query_handle_into(id, &mut Vec::new()))
                .then(|| self.first_with_own_key(id))
                .flatten()
        };
        let align = subject.alignment_id();
        if let Some(kept) = (self.record_kept(align)).or_else(|| of_own_handle(align)) {
            // The scope keeps another query for an id of the query `item`.
            let hidden = |item: usize| {
                ids(item).is_some_and(|query| {
                    (query.ids.iter()).any(|id| self.record_kept(id).is_some_and(|by| by != item))
                })
            };
            let batch = self.batch_starts.last().map_or(0, |&(_, first)| first);
            let read_as = |item: usize| match self.holder_of(item) {
                HolderRecord::Searched(query) => {
                    let repeat = find_repeat(&self.repeats, query);
                    Some(repeat.map_or(item, |repeat| repeat.first_input))
                }
                HolderRecord::Skipped(_) => None,
            };
            return hidden(kept) || (batch..self.input_records).filter_map(read_as).any(hidden);
        }
        let looked_up =
            || std::iter::once(subject.alignment_id()).chain(subject.display_other_id());
        let held = looked_up().any(|id| self.first_with_own_key(id).is_some());
        let related = |query: &BelievedIds| {
            query.ids.iter().any(|own| {
                let own = OwnKeys::of(own);
                looked_up().any(|id| {
                    let id = OwnKeys::of(id);
                    id.keys().iter().any(|key| own.keys().contains(key))
                })
            })
        };
        let joined = || {
            self.repeats.iter().any(|&(query, repeat)| {
                let item = self.item_of(HolderRecord::Searched(query));
                match (ids(item), ids(repeat.first_input)) {
                    (Some(own), Some(first)) => {
                        own.ids != first.ids && (related(own) || related(first))
                    }
                    (Some(one), None) | (None, Some(one)) => related(one),
                    (None, None) => false,
                }
            })
        };
        held && joined()
    }

    /// The query as which a report of an earlier batch showed the `-subject` record of the
    /// Seq-align id `id` (`record_kept`); `None` in a run read by finds that its reports have yet
    /// to tell (`record_finds_to_expect`).
    pub(crate) fn record_shown(&self, id: &crate::seqid::ParsedSeqId) -> Option<HolderRecord> {
        let kept = (!self.finds_ahead).then(|| self.record_kept(id)).flatten();
        kept.map(|item| self.holder_of(item))
    }

    /// The query as which the scope keeps the `-subject` record of the Seq-align id `id`
    /// (`record_find_to_keep`), if any: its number in the run's scope.
    fn record_kept(&self, id: &crate::seqid::ParsedSeqId) -> Option<usize> {
        let mut handle = Vec::new();
        (self.record_finds && crate::seqid::relation::query_handle_into(id, &mut handle))
            .then(|| kept_query(Some(&self.adding), Some(&handle)))
            .flatten()
    }

    /// The query that the reports read for the run's input record `item`
    /// (`report::query_bioseq`, whose queries are the run's searched ones, by their own numbers): a
    /// scope numbers its records, those that a `-query_loc` range skips too, by their input records
    /// (of a scope of one batch from the batch's first, `starts`). This and its inverse `item_of`
    /// are the one place where a record's number becomes a searched query's.
    pub(crate) fn holder_of(&self, item: usize) -> HolderRecord {
        match self.skipped.binary_search(&item) {
            Ok(_) => HolderRecord::Skipped(item),
            Err(before) => HolderRecord::Searched(item - before),
        }
    }

    /// Notes that SAM finds the query of the input record `record` as another record of `letters`
    /// letters (`named_queries`).
    fn note_named(&mut self, record: usize, letters: Option<usize>) {
        if self
            .named_queries
            .last()
            .is_none_or(|&(last, _)| last < record)
        {
            self.named_queries.push((record, letters));
        }
    }

    /// The letters of the record that SAM finds for the searched query `query` by its accession,
    /// where it is not the record that the query's batch reads (`named_queries`).
    fn named_letters(&self, query: usize) -> Option<Option<usize>> {
        if self.named_queries.is_empty() {
            return None;
        }
        let record = self.item_of(HolderRecord::Searched(query));
        let at = (self.named_queries).binary_search_by_key(&record, |&(named, _)| named);
        Some(self.named_queries[at.ok()?].1)
    }

    /// LOSAT's refusal of a batch with the searched queries `queries` whose reports are SAM, of a
    /// query that SAM finds as another record (`named_queries`) of which it writes more than the
    /// query's length (told with each query), or whose length LOSAT does not know.
    pub(crate) fn refuse_named_queries(
        &self,
        queries: impl IntoIterator<Item = (usize, bool)>,
    ) -> anyhow::Result<()> {
        if self.named_queries.is_empty() {
            return Ok(());
        }
        let refused = |(query, writes_more): (usize, bool)| {
            (self.named_letters(query)).is_some_and(|of| writes_more || of.is_none())
        };
        anyhow::ensure!(
            !queries.into_iter().any(refused),
            "a query record has the accession of another record of its scope under -parse_deflines, by \
             which SAM (outfmt 17) looks it up (NCBI BLAST+ writes the other record's length and with \
             SQ its letters); this is not supported by LOSAT's {}",
            self.name
        );
        Ok(())
    }

    /// The input record of the query `holder` (`holder_of`).
    fn item_of(&self, holder: HolderRecord) -> usize {
        let query = match holder {
            HolderRecord::Skipped(item) => return item,
            HolderRecord::Searched(query) => query,
        };
        // As many searched queries come before the skipped record at `at` as its number less `at`.
        let (mut low, mut high) = (0, self.skipped.len());
        while low < high {
            let at = (low + high) / 2;
            if self.skipped[at] - at <= query {
                low = at + 1;
            } else {
                high = at;
            }
        }
        query + low
    }

    /// Whether the record `holder` is one of the batch of the searched query `query`; `true` where
    /// the scopes do not tell the batches apart (`with_batch_starts`).
    pub(crate) fn in_batch_of(&self, query: usize, holder: HolderRecord) -> bool {
        self.batch_records_of(query)
            .is_none_or(|batch| batch.contains(&self.item_of(holder)))
    }

    /// The records of the batch of the searched query `query`, by their numbers in the run's scope
    /// (`batch_items`). `None` where the scopes do not tell the batches apart
    /// (`with_batch_starts`).
    fn batch_records_of(&self, query: usize) -> Option<std::ops::Range<usize>> {
        self.tells_batches
            .then(|| self.batch_items(query))
            .flatten()
    }

    /// The first query past the run's first batch (its number in the run's scope, `first_end`)
    /// whose Seq-loc id has the handle of the Seq-id `id` (`best(item)`: that id of each query
    /// at hand), where an earlier query holds the own key of `id` by another handle and the scope
    /// does not keep the find of `id` (`SubjectFinds::resolve`): what a report found for `id`
    /// decides how NCBI reads it. A query that has the handle by another id only is read by its
    /// Seq-loc id (`gi|5|gb|X.1|` by the gi).
    pub(crate) fn later_own_handle<'r>(
        &self,
        id: &crate::seqid::ParsedSeqId,
        best: &dyn Fn(usize) -> Option<&'r crate::seqid::ParsedSeqId>,
    ) -> Option<usize> {
        (!self.keeps(id))
            .then(|| self.first_read_by(id, best))
            .flatten()
    }

    /// `later_own_handle` of an id `id` that the run's reports look up. Also where the scope keeps
    /// DUST's find of `id` and the reports tell no find (`follows_record_finds`): a report before
    /// DUST may have resolved `id` to another query, as which NCBI then reads each later one. A
    /// record that a `-query_loc` range skips is not read.
    pub(crate) fn later_read_by_report<'r>(
        &self,
        id: &crate::seqid::ParsedSeqId,
        best: &dyn Fn(usize) -> Option<&'r crate::seqid::ParsedSeqId>,
    ) -> Option<usize> {
        if !self.keeps(id) || !self.record_finds || self.follows_record_finds() {
            return self.later_own_handle(id, best);
        }
        self.first_read_by(id, &|item| {
            best(item).filter(|_| matches!(self.holder_of(item), HolderRecord::Searched(_)))
        })
    }

    /// The first query past the run's first batch that NCBI reads as the `-subject` record `subject`
    /// where a report before its batch has written the record's title, in a program that tells the
    /// scope's log no report: the record has no title of its own, and its scope is asked for its
    /// synonyms (`UntitledQueries`), which are its ids, with and without their names. `later`: those
    /// queries by their handles, made at the first such record. A record that shows a query of its
    /// Seq-align id is another matter (`SubjectFinds::resolve`), as is a repeat of an earlier query.
    fn read_by_title<'r>(
        &self,
        subject: &crate::report::db_subject::ParsedSubject,
        later: &mut Option<rustc_hash::FxHashMap<Vec<u8>, usize>>,
        read: std::ops::Range<usize>,
        best: &dyn Fn(usize) -> Option<&'r crate::seqid::ParsedSeqId>,
    ) -> Option<usize> {
        use crate::seqid::mask_handle::AccessionForm;
        use crate::seqid::scope_log::form_of;
        let untitled = self.adding.untitled.as_deref()?;
        if !subject.is_untitled_record() {
            return None;
        }
        // A held document has the title of a hit of the first batch with the next one's results.
        let held = !untitled.of_hits && untitled.of_queries == Some(true);
        let third = self.batch_starts.get(2).map(|&(_, first)| first);
        let read = match held {
            true => third.unwrap_or(read.end)..read.end,
            false => read,
        };
        let later = later.get_or_insert_with(|| {
            let mut forms = rustc_hash::FxHashMap::default();
            for item in read {
                let HolderRecord::Searched(query) = self.holder_of(item) else {
                    continue;
                };
                if find_repeat(&self.repeats, query).is_none() {
                    if let Some(form) = best(item).and_then(form_of) {
                        forms.entry(form).or_insert(item);
                    }
                }
            }
            forms
        });
        let others = subject.bioseq_ids().iter();
        let forms = (others.filter(|&id| id != subject.alignment_id())).filter_map(form_of);
        let synonyms = forms.flat_map(|form| {
            let nameless = AccessionForm::of(&form).and_then(|form| form.nameless());
            std::iter::once(form).chain(nameless)
        });
        synonyms.filter_map(|form| later.get(&form).copied()).min()
    }

    /// `later_own_handle`, whether or not the scope keeps the find of `id`.
    fn first_read_by<'r>(
        &self,
        id: &crate::seqid::ParsedSeqId,
        best: &dyn Fn(usize) -> Option<&'r crate::seqid::ParsedSeqId>,
    ) -> Option<usize> {
        use crate::seqid::relation::query_handle_into;
        let first = self.adding.handles.first_past_another_handle(id)?;
        let (mut handle, mut own) = (Vec::new(), Vec::new());
        if !query_handle_into(id, &mut handle) {
            return None;
        }
        (first.max(self.first_end)..self.input_records).find(|&item| {
            own.clear();
            best(item).is_some_and(|best| query_handle_into(best, &mut own) && own == handle)
        })
    }

    /// The first query with an own key of the Seq-id `id` (its number in the run's scope).
    fn first_with_own_key(&self, id: &crate::seqid::ParsedSeqId) -> Option<usize> {
        (crate::seqid::relation::OwnKeys::of(id).keys().iter())
            .filter_map(|&key| self.adding.index.first_holder(key))
            .min()
    }

    /// Whether every query with an own key of the Seq-id `id` comes after the batch of the searched
    /// query `query`: a lookup of `id` at that one's report finds none.
    pub(crate) fn is_read_later(&self, id: &crate::seqid::ParsedSeqId, query: usize) -> bool {
        (self.first_with_own_key(id)).is_some_and(|first| first >= self.read_records_of(query))
    }

    /// What the resolution of a batch's `-subject` finds asks of the queries read
    /// (`SubjectFinds::resolve`), in the scope of the searched query `query` (`of_query`): the
    /// scope's numbers (input records, skipped ones too) of the run's first batch end at
    /// `read.start` (0 in a call after others of one run, `after_calls`), those of the batches added
    /// at `read.end`; `by_batch`: the batches before were resolved each as it was added
    /// (`ReadFinds::from`). The search adds its batches one by one also after a read of them all
    /// (`read_ahead`), whose later ones are not read here. `moved`: `ReadFinds::moved`.
    pub(crate) fn read_finds(&self, query: usize, by_batch: bool, moved: bool) -> ReadFinds<'_> {
        let first_of = |batch: usize| self.batch_starts.get(batch).map(|&(_, first)| first);
        let last = self.added.checked_sub(1).filter(|_| by_batch);
        ReadFinds {
            queries: self.of_query(query),
            read: self.first_end..first_of(self.added).unwrap_or(self.input_records),
            from: last.and_then(first_of).unwrap_or(0),
            scopes: Some(self),
            moved,
        }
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
        let after = self.starts.partition_point(|&(start, _)| start <= query);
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

    /// Which batch holds what the scope of the searched query `query` finds (`of_query`):
    /// `BatchOfFind::Reporting` of every find where the scopes do not tell the batches apart
    /// (`with_batch_starts`), as each format's scope is then the one asked.
    pub(crate) fn batch_of_find(
        &self,
        query: usize,
        found: crate::seqid::relation::Found,
    ) -> BatchOfFind {
        use crate::seqid::relation::Found;
        let Some(batch) = self.batch_records_of(query) else {
            return BatchOfFind::Reporting;
        };
        match found {
            Found::Query { item, .. } if item < batch.start => BatchOfFind::Earlier,
            Found::Query { item, .. } if item >= batch.end => BatchOfFind::Later,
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
        span_among(&self.starts, |&(start, _)| start, query)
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

/// Notes the ids `ids` of the record `record` of the run's scope, whose keys and those of its
/// batch are in `index`, in the keys `only_skipped` that only records that a `-query_loc` range
/// skips have (the records in their order): a skipped record's (`is_searched` false) where no
/// record before it has the key, none that a searched record has.
fn note_only_skipped(
    only_skipped: &mut rustc_hash::FxHashSet<u64>,
    index: &crate::seqid::relation::QueryIndex,
    (ids, record): (&[crate::seqid::ParsedSeqId], usize),
    is_searched: bool,
) {
    let mut keys = Vec::new();
    for id in ids {
        crate::seqid::defline_set::scope_keys(id, &mut keys);
    }
    for key in keys {
        if is_searched {
            only_skipped.remove(&key);
        } else if index.first_holder(key).is_none_or(|first| first >= record) {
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

    /// `QueryScopes::named_letters` of the call's query `query`, where they are known.
    pub(crate) fn named_letters(&self, query: usize) -> Option<usize> {
        self.scopes.named_letters(self.first + query)?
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
    /// add_counted_batch`). It stops the run at that batch as NCBI's errors do, after the reports
    /// of the batches before, so that an error of NCBI's in their search comes first (line WQA D10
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
    /// than the first is refused there, and shows as itself in the batches before. `moved`:
    /// `ReadFinds::moved`.
    ///
    /// Each format of the run is judged as its command line alone (`query_bioseq::per_format`,
    /// line RG item X7-2h; `refusals`, 1:1 with `writers.writers`): a refusal that the reports'
    /// writers make (`SubjectFinds::resolve`'s rules 2 and 3) is of a query of the first batch, so
    /// it stops the format's run alone before any row: it fails the call or that format alone, and
    /// the run goes on with the formats that stay. A refusal of the first batch that no writer
    /// makes (rule 1, the remap's mapper) is the run's: it fails the call at its first batch,
    /// under `FailsAlone` too (`query_bioseq::per_format_or_run_wide`, lead answer L12). A stop at
    /// a later batch (a find not in the first batch, no writer's) is every format's alike and
    /// stops the run there, as before.
    #[cold]
    #[inline(never)]
    pub(crate) fn resolve_run_finds<R: crate::report::query_bioseq::FormatRefusals + ?Sized>(
        &mut self,
        scope: &crate::seqid::id_scope::IdScope,
        parsed: &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
        input: &[FastaRecord],
        (writers, refusals): (&crate::report::query_bioseq::FoundWriters<'_>, &mut R),
        (program, moved): (&str, bool),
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
        // A walk of the formats `writers`: the finds and the later batch's stop where it refuses
        // a find at a later batch; `Err` where it refuses one of the first batch.
        let walk = |writers: &crate::report::query_bioseq::FoundWriters<'_>,
                    _: crate::report::query_bioseq::FormatWalk|
         -> anyhow::Result<(SubjectFinds, Option<(usize, anyhow::Error)>)> {
            match SubjectFinds::resolve(
                scope,
                scopes.read_finds(first.1, false, moved),
                parsed.iter().enumerate().filter_map(|(index, subject)| {
                    Some((u32::try_from(index).ok()?, subject.as_deref()?))
                }),
                &record,
                writers,
                program,
            ) {
                Ok(finds) => Ok((finds, None)),
                Err(refused) => match stop_of(&refused) {
                    query if query == first.1 => Err(refused.error),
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
        let read = !finds.is_empty() || finds.is_retyped();
        (read && !self.starts.is_empty()).then_some(finds)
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

    /// The searched queries of each batch, in order.
    pub(crate) fn searched_spans(&self) -> impl Iterator<Item = std::ops::Range<usize>> + '_ {
        (self.starts.iter()).map(move |&(_, start)| self.searched_span(start))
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
/// adds its records to the scopes (`QueryScopes::add_counted_batch`); LOSAT's refusal of two of one
/// scope with one id stops the run at that batch (`QueryBatches::scope_refusal`), after the batch's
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
    reading: QueryReading,
    batch_size: u32,
    batch_error: &dyn Fn(&[FastaRecord]) -> Option<anyhow::Error>,
    set_up_error: &SetUpError,
    query_scopes: Option<QueryScopes>,
) -> QueryBatches {
    let mut batches = read_batch_records(
        input_records,
        searched,
        input,
        reading,
        batch_size,
        batch_error,
        set_up_error,
        query_scopes,
    );
    // The count and the adds of the batches are done before the search: the run's scope keeps
    // what it finds alone (`QueryScopes::end_reading`), as the count's own scope went here before
    // (review 3 of line RG-XT item pp-names-distinct-bioseq, F7).
    if let Some(scopes) = batches.query_scopes.as_mut() {
        scopes.end_reading();
    }
    batches
}

/// `read_batches` before the end of its reading.
#[allow(clippy::too_many_arguments)]
fn read_batch_records(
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
            query_scopes.as_ref(),
        );
        // What the count read of the batch's records, for the scopes (read once).
        let mut counted = count.as_mut().map(BatchCount::take_counted);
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
                    scopes.add_stopped_batch(
                        &input_records[input_start..input_end],
                        &input.skipped[input_start..input_end],
                        start,
                        counted.take(),
                    );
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
            if let Err(refusal) = scopes.add_counted_batch(
                &input_records[input_start..input_end],
                &input.skipped[input_start..input_end],
                start,
                counted.take(),
            ) {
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

    /// How the reading ended, once more, for a program that reads its batches again
    /// between two of them (`KeptFind`).
    pub(crate) fn again(&self) -> Self {
        match self {
            QueryReading::Records => QueryReading::Records,
            QueryReading::End => QueryReading::End,
            QueryReading::BlankLines => QueryReading::BlankLines,
            QueryReading::Error { error, warnings } => QueryReading::Error {
                error: error.again(),
                warnings: warnings.clone(),
            },
        }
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
