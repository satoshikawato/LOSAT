//! Query batches of a search (NCBI `CBlastInput::GetNextSeqBatch`).

use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::blastinput::fasta_reader::{FastaRecord, ReadError};
use crate::report::blast_xml::matrix::XmlMatrixFailure;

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
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum QueryScopeSpan {
    /// The batch's records: the batch reader adds them to the scope, and the formatter empties
    /// it after the batch's reports.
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
    /// larger span).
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
        let counted = match self.scope.meets(&believed.ids, self.program) {
            Meets::Repeat { first: Some(first) } if !skipped => self.scope.letters[first],
            _ => own,
        };
        let record = (self.scope.records, length);
        self.scope.records += 1;
        self.scope.add_after_refusal(&believed.ids, record);
        counted
    }

    /// The end of a batch: the formatter empties the scope after the batch's reports, but with
    /// `-subject` and outfmt 5 (`QueryScopeSpan::Batch`); a scope of the run settles the batch's
    /// ids (`QueryIndex::settle`).
    pub(crate) fn end_batch(&mut self) {
        match self.span {
            QueryScopeSpan::Batch => self.scope = QueryScope::default(),
            QueryScopeSpan::Run => self.scope.index.settle(),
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
}

/// The ids of the query records of one scope (`QueryScopes`) as NCBI's reader meets them, in one
/// key store, `index` (`seqid::relation::QueryIndex`, the one owner of the keys of a scope's ids;
/// review 2 of line XT item X7-2a-1, S1): whether an earlier record has a key that the reader's
/// questions read (`QueryIndex::holds`), the record first with each id
/// (`QueryIndex::first_holder`), whose letters are `letters` and mark `marks`, and what the scope
/// finds for a reported sequence, by an id itself or weakly. The forms of the ids are `forms`.
#[derive(Clone, Debug, Default)]
pub(crate) struct QueryScope {
    /// The scope's records (by their number in the scope) with their ids:
    /// `seqid::defline_set::scope_keys` as its own keys, and `id_scope::kind_keys` (with the own
    /// kinds of `id_scope::name_keys` and `id_scope::version_keys`, which `believed::duplicate_id`,
    /// `meets` and `add_version_form` ask) as its weak keys. Filled as
    /// `QueryScopes::add_batch_records` (or `BatchCount::count`) adds the records; where
    /// `QueryScopes::whole_run` answers what the scope finds, the reader's questions still ask this.
    /// A record that `add` takes for an earlier record again (`repeats_record`) adds no ids: the
    /// scope finds the earlier record for both.
    index: crate::seqid::relation::QueryIndex,
    /// The letters of the scope's records by their number (0 for one without ids of its own), by
    /// which NCBI's reader counts a later record with an id of the first record with it
    /// (`Meets::Repeat`).
    letters: Vec<usize>,
    /// The marks (`RecordMark`) of the records that `add` added, by their number (`None` for one
    /// without written ids or not added by `add`): populated only for a streaming `Run` scope that
    /// has neither prior records in hand nor an `IdScope`. Empty on every `Batch` scope and every
    /// `Run` scope with prior records or `IdScope`.
    marks: Vec<Option<crate::seqid::id_scope::RecordMark>>,
    /// The records of the batches added to the scope before the one being added.
    records: usize,
    /// The forms of the scope's ids (`id_scope::match_form`), by which an earlier id may be one of
    /// a record's in another form (`add_version_form`).
    forms: u8,
    /// The 2-bit name-kind presence mask (`id_scope::name_kind_bit`) of the scope's ids, by which
    /// `ScopeAdder::has_other_name_kind` skips hashing when no record of the opposite accession
    /// presence exists.
    name_kinds: u8,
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
    /// interval in the earlier record's letters. `first`: that earlier record's number in the
    /// scope (whose length is `QueryScope::letters[first]`), where the ids find one earlier
    /// record; `None` where they find two. NCBI BLAST+ 2.17.0 (`r5r/probe` of line WQA
    /// D10, 2026-11-20): with `BATCH_SIZE=210`, a `q1` of 300 `X` (or `N`), then `q1` of 200
    /// letters, `q4` of 200 `X`, `q2` of 400 letters and subjects too short for `-searchsp 1000`,
    /// every program writes `q1`'s Karlin-Altschul warning twice and the error of the subjects: the
    /// second `q1` fills a batch of its own, which is not searched, and `q4`'s warning goes with
    /// the failed batch of `q4` and `q2`.
    Repeat { first: Option<usize> },
    /// Any other meeting: some ids new and some not, a name with and without an accession, an
    /// accession with and without a version (BLASTN). NCBI's scope finds a record by its best
    /// choice of the ids (`FindBestChoice`): its reader counted `>gi|5|lcl|q1` after `>q1` by its
    /// own letters (review 4 of D10, probe `oth1`), as `BatchCount` counts such a record.
    Other,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395 (each
// record joins the scope) and 438-463 (its Seq-loc: its own interval, of the Bioseq its id finds)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:783-791 (`qlen`: the
// length of the Bioseq that the query's id finds)
/// A searched query record of a batch whose ids all find one earlier record of its scope
/// (`Meets::Repeat`) though its letters, title or defline are not that record's
/// (`QueryScope::repeats_record`), and whose searched interval lies within the earlier record's
/// letters (`SetUpRead::InFirst`, `SetUpRead::Empty`): NCBI's scope holds both records under one
/// id and finds the earlier one, so its set-up reads the record's own interval in the earlier
/// record's letters, and its formatter shows the earlier record's ids, title and length for it.
/// The program searches and shows it so (`FastaRecord::in_first`); the record's own lower-case
/// mask (`-lcase_masking`) and reader messages stay its own. NCBI BLAST+ 2.17.0 (probe of line
/// DBID item U1e, `R/ad63/dupq/probe`, 1278 cases: every program, `-db` and `-subject`, one batch
/// and `BATCH_SIZE=1`, outfmt 0 to 18 and `blast_formatter`): a repeat of 140 letters after a
/// record of 146 is searched in letters 1 to 140 of the first, shown as `Query= u1 first` with
/// `Length=146` (tabular `qlen` 146, `qcovs` of 146, `qcovhsp` of its own 140), its e-values of
/// its own length.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct RepeatInFirst {
    /// The record's place in the batch's records.
    pub(crate) place: usize,
    /// Where the earlier record is.
    pub(crate) first: RecordAt,
}

/// Where an earlier record of a scope is (`RepeatInFirst::first`): in the run's records before
/// the batch (`QueryScopes::add_batch_with_prior`'s `prior`, by index) or in the batch's own
/// records (by place).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RecordAt {
    Prior(usize),
    Batch(usize),
}

impl RecordAt {
    /// The record of the run's input records `records` that this is, for a batch that starts at
    /// the input record `batch_start` (`prior` being the records before it).
    pub(crate) fn input_index(self, batch_start: usize) -> usize {
        match self {
            Self::Prior(index) => index,
            Self::Batch(place) => batch_start + place,
        }
    }
}

/// Source record carried by [`ScopeRecord`] so title, defline, letters, and mark are read only on
/// the cold `Meets::Repeat` / `store_marks` path (zero per-record field reads on normal runs).
#[derive(Clone, Copy)]
enum ScopeSource<'r> {
    #[cfg(test)]
    None,
    FastaSearched(&'r FastaRecord),
    FastaSkipped(&'r FastaRecord),
    Blastx(&'r crate::algorithm::blastx::input::FastaRecord),
    BlastxSkipped(&'r crate::algorithm::blastx::input::SkippedRecord),
}

struct ScopeIdentity<'r> {
    title: &'r [u8],
    defline: &'r [u8],
    letters: Option<&'r [u8]>,
    mark: Option<crate::seqid::id_scope::RecordMark>,
}

/// Borrowed view of one query record for `QueryScopes::add_batch_records`: carries the ids,
/// length, and a reference to the source record (encoding `is_searched` and supplying title,
/// defline, letters, and mark only when `QueryScope::meets` returns `Meets::Repeat` or
/// `store_marks` is active; zero per-record memory or hashing when no id repeats).
#[derive(Clone, Copy)]
pub(crate) struct ScopeRecord<'r> {
    pub(crate) believed: Option<&'r BelievedIds>,
    pub(crate) length: usize,
    source: ScopeSource<'r>,
}

impl<'r> ScopeRecord<'r> {
    /// View of a `FastaRecord` (its assembled letters already map `U` to `T` and expand `>?`
    /// gaps; lower-case mask stays in ASCII case).
    pub(crate) fn of_fasta(record: &'r FastaRecord, is_searched: bool) -> Self {
        Self {
            believed: record.believed(),
            length: record.seq().len(),
            source: if is_searched {
                ScopeSource::FastaSearched(record)
            } else {
                ScopeSource::FastaSkipped(record)
            },
        }
    }

    /// View of a searched BLASTX `FastaRecord`.
    pub(crate) fn of_blastx(record: &'r crate::algorithm::blastx::input::FastaRecord) -> Self {
        Self {
            believed: record.believed(),
            length: record.placement().length,
            source: ScopeSource::Blastx(record),
        }
    }

    /// View of a `-query_loc`-skipped BLASTX record.
    pub(crate) fn of_blastx_skipped(
        record: &'r crate::algorithm::blastx::input::SkippedRecord,
    ) -> Self {
        Self {
            believed: record.believed.as_deref(),
            length: record.length,
            source: ScopeSource::BlastxSkipped(record),
        }
    }

    pub(crate) fn is_searched(&self) -> bool {
        !matches!(
            self.source,
            ScopeSource::FastaSkipped(_) | ScopeSource::BlastxSkipped(_)
        )
    }

    fn identity(&self) -> ScopeIdentity<'r> {
        match self.source {
            #[cfg(test)]
            ScopeSource::None => ScopeIdentity {
                title: &[],
                defline: &[],
                letters: None,
                mark: None,
            },
            ScopeSource::FastaSearched(record) | ScopeSource::FastaSkipped(record) => {
                ScopeIdentity {
                    title: record.title(),
                    defline: record
                        .source
                        .as_deref()
                        .map_or(&[][..], |source| source.defline.as_slice()),
                    letters: Some(record.seq()),
                    mark: None,
                }
            }
            ScopeSource::Blastx(record) => {
                let placement = record.placement();
                let defline = record
                    .source
                    .as_deref()
                    .map_or(&[][..], |source| source.defline.as_slice());
                let (letters, mark) = if let Some(uncut) = record
                    .source
                    .as_deref()
                    .and_then(|source| source.uncut.as_deref())
                {
                    (Some(uncut), None)
                } else if placement.offset == 0 && placement.length == record.sequence.len() {
                    (Some(record.sequence.as_slice()), None)
                } else {
                    (
                        None,
                        record.around.as_deref().and_then(|around| around.mark),
                    )
                };
                ScopeIdentity {
                    title: &record.title,
                    defline,
                    letters,
                    mark,
                }
            }
            ScopeSource::BlastxSkipped(record) => ScopeIdentity {
                title: &[],
                defline: &[],
                letters: None,
                mark: record.mark,
            },
        }
    }

    /// Whether `self` and `other` are the same query record (written parsed ids, exact Seq-id
    /// list, title, kept defline where set, and upper-case assembled letters).
    ///
    /// Matches [`crate::seqid::id_scope::RecordMark::of_query`] (which hashes the same fields when
    /// a record's letters are no longer in memory, e.g. after a `-query_loc` cut or in a streaming
    /// `-db -outfmt 5` retry pass). Differs from [`crate::seqid::id_scope::RecordMark::new`] used
    /// by `-subject` `IdScope`: without `keep_defline` (archive/strategy), `FastaRecord` does not
    /// store raw defline bytes so normal `-db` runs pay zero extra per-record allocation, meaning
    /// `>lcl|q1 t` and `>q1 t` with identical parsed Seq-ids, title, and letters compare equal
    /// here (as in NCBI's non-archive Bioseq) while `-subject` `IdScope` refuses them.
    pub(crate) fn same(&self, other: &Self) -> bool {
        let (Some(a), Some(b)) = (self.believed, other.believed) else {
            return false;
        };
        if !a.written_ids || !b.written_ids {
            return false;
        }
        let (ai, bi) = (self.identity(), other.identity());
        match (ai.letters, bi.letters) {
            (Some(al), Some(bl)) => {
                a.ids == b.ids
                    && ai.title == bi.title
                    && ai.defline == bi.defline
                    && al.eq_ignore_ascii_case(bl)
            }
            _ => self
                .query_mark_of(a, ai)
                .zip(other.query_mark_of(b, bi))
                .is_some_and(|(am, bm)| am == bm),
        }
    }

    /// Hash mark for streaming `Run`-scope comparisons where an earlier batch's records were
    /// dropped and no `IdScope` is attached.
    pub(crate) fn query_mark(&self) -> Option<crate::seqid::id_scope::RecordMark> {
        let believed = self.believed.filter(|believed| believed.written_ids)?;
        self.query_mark_of(believed, self.identity())
    }

    fn query_mark_of(
        &self,
        believed: &BelievedIds,
        id: ScopeIdentity<'r>,
    ) -> Option<crate::seqid::id_scope::RecordMark> {
        id.mark.or_else(|| {
            id.letters.map(|letters| {
                crate::seqid::id_scope::RecordMark::of_query(
                    &believed.ids,
                    id.title,
                    id.defline,
                    letters,
                )
            })
        })
    }
}

/// Internal signal returned by `QueryScopes::add_batch_records` when `defer_marks` is active
/// (a streaming `-db -outfmt 5` prescan without `prior` or `IdScope`) and a record repeats an
/// earlier batch's Seq-id: the caller rewinds the seekable query file and re-runs once with
/// per-record marks enabled, keeping zero per-record cost on normal runs without cross-batch
/// duplicate ids.
#[derive(Debug)]
pub(crate) struct CrossBatchMarksNeeded;

impl std::fmt::Display for CrossBatchMarksNeeded {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("cross-batch query repeat requires per-record marks")
    }
}

impl std::error::Error for CrossBatchMarksNeeded {}

/// Result of checking whether a query record repeats an earlier record of the scope.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RepeatCheck {
    No,
    Yes,
    NeedMarks,
}

impl QueryScope {
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395 (each
    // record joins the scope) and 438-463 (its Seq-loc: the best of its ids, its own interval)
    /// Adds the ids `ids` of a query record (`record`: its number in the scope and its letters) to
    /// `index` (`believed::duplicate_id`), or LOSAT's refusal of a record whose id another record
    /// of the scope has. Whether an earlier id of the scope may be one of `ids` in another form
    /// (`add_version_form`). `program` and `name` as `duplicate_id` reads them.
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
            other_form |= self.add_version_form(id);
        }
        self.note_letters(record);
        Ok(other_form)
    }

    /// Cold branch of `add_batch_records` when `meets` is `Meets::Repeat { first: Some(first) }`.
    /// Whether an earlier id of the scope may be one of the record's in another form, and whether
    /// the record is searched in the earlier record's letters (`RepeatInFirst`): a record of other
    /// letters, title or defline whose searched interval NCBI's set-up reads within the earlier
    /// record (`read`: `SetUpRead::InFirst`, or `SetUpRead::Empty`), where `first_in_hand` (the
    /// caller holds the earlier record's letters). A record that a `-query_loc` range skips
    /// (`SetUpRead::Skipped`) is never set up: it joins the scope as such a repeat does. Any other
    /// such record (`SetUpRead::PastFirst`, or the earlier record's letters not in hand) is
    /// LOSAT's refusal (`add`).
    #[cold]
    #[inline(never)]
    fn add_matching_repeat<'r>(
        &mut self,
        cur: &ScopeRecord<'r>,
        ids: &[crate::seqid::ParsedSeqId],
        record: (usize, usize),
        (first, first_in_hand): (usize, bool),
        read: Option<SetUpRead>,
        earlier: &dyn Fn(usize) -> Option<ScopeRecord<'r>>,
        id_scope: Option<&crate::seqid::id_scope::IdScope>,
        store_marks: bool,
        defer_marks: bool,
        program: &str,
        name: &str,
    ) -> anyhow::Result<(bool, bool)> {
        match self.repeats_record(cur, record.0, first, earlier, id_scope, defer_marks) {
            RepeatCheck::Yes => Ok((self.add_repeat(ids, record), false)),
            RepeatCheck::NeedMarks => Err(CrossBatchMarksNeeded.into()),
            RepeatCheck::No if read == Some(SetUpRead::Skipped) => {
                Ok((self.add_repeat(ids, record), false))
            }
            RepeatCheck::No
                if first_in_hand
                    && matches!(read, Some(SetUpRead::InFirst { .. } | SetUpRead::Empty)) =>
            {
                Ok((self.add_repeat(ids, record), true))
            }
            RepeatCheck::No => {
                let other_form = self.add(ids, record, program, name)?;
                if store_marks {
                    self.note_mark(record.0, cur.query_mark());
                }
                Ok((other_form, false))
            }
        }
    }

    /// Notes an accepted exact repeat (`repeats_record`): adds no ids to `index` (the scope keeps
    /// finding the earlier record for both), updates version forms and letters.
    #[cold]
    #[inline(never)]
    fn add_repeat(&mut self, ids: &[crate::seqid::ParsedSeqId], record: (usize, usize)) -> bool {
        let mut other_form = false;
        for id in ids {
            other_form |= self.add_version_form(id);
        }
        self.note_letters(record);
        other_form
    }

    /// Stores `mark` for `number` on a streaming `Run` retry pass (`store_marks`).
    #[cold]
    #[inline(never)]
    fn note_mark(&mut self, number: usize, mark: Option<crate::seqid::id_scope::RecordMark>) {
        if let Some(mark) = mark {
            if self.marks.len() <= number {
                self.marks.resize(number + 1, None);
            }
            self.marks[number] = Some(mark);
        }
    }

    /// Whether the query record `cur` is the earlier record `first` of the scope that its ids find
    /// again (`Meets::Repeat { first: Some(first) }`): its parsed ids, title, kept defline (where
    /// set) and upper-case letters match that record's (a lower-case mask aside, which stays each
    /// record's own). NCBI's scope holds both records under one id; its set-up reads the repeat's
    /// own interval in the earlier record's letters, and its formatter shows the earlier record's
    /// title and length for it, which are the repeat's own: LOSAT searches and shows the repeat as
    /// read (NCBI BLAST+ 2.17.0, probe of line DBID item U1d: concatenated QIIME2 representative
    /// sequences whose md5 ids repeat with their letters, every program and format).
    #[cold]
    #[inline(never)]
    fn repeats_record<'r>(
        &self,
        cur: &ScopeRecord<'r>,
        ordinal: usize,
        first: usize,
        earlier: &dyn Fn(usize) -> Option<ScopeRecord<'r>>,
        id_scope: Option<&crate::seqid::id_scope::IdScope>,
        defer_marks: bool,
    ) -> RepeatCheck {
        if !cur.believed.is_some_and(|believed| believed.written_ids) {
            return RepeatCheck::No;
        }
        if let Some(scope) = id_scope {
            return if scope.is_exact_query_repeat(ordinal) {
                RepeatCheck::Yes
            } else {
                RepeatCheck::No
            };
        }
        if let Some(prev) = earlier(first) {
            return if prev.same(cur) {
                RepeatCheck::Yes
            } else {
                RepeatCheck::No
            };
        }
        if defer_marks {
            return RepeatCheck::NeedMarks;
        }
        if cur
            .query_mark()
            .is_some_and(|mark| self.marks.get(first) == Some(&Some(mark)))
        {
            RepeatCheck::Yes
        } else {
            RepeatCheck::No
        }
    }

    /// Notes the letters of `record` (its number in the scope and its letters).
    fn note_letters(&mut self, (number, letters): (usize, usize)) {
        if self.letters.len() <= number {
            self.letters.resize(number + 1, 0);
        }
        self.letters[number] = letters;
    }

    /// How the ids `ids` of a record meet those of the scope (`Meets`), by the kinds of
    /// `believed::duplicate_id`.
    fn meets(&self, ids: &[crate::seqid::ParsedSeqId], program: &str) -> Meets {
        let mut keys = Vec::new();
        let (mut known, mut new, mut other) = (false, false, false);
        // The earlier record of the scope that the ids find, while they find one only.
        let mut first: Option<Option<usize>> = None;
        for id in ids {
            keys.clear();
            crate::seqid::defline_set::scope_keys(id, &mut keys);
            for &key in &keys {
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
        match (known, new, other) {
            (false, _, false) => Meets::New,
            (true, false, false) => Meets::Repeat {
                first: first.flatten(),
            },
            _ => Meets::Other,
        }
    }

    /// Adds the ids `ids` of a record (its number in the scope and its letters) whatever the scope
    /// holds (a record after LOSAT's refusal in its batch, `QueryScopes::add_batch_records`).
    /// Whether an earlier id of the scope may be one of `ids` in another form (`add_version_form`).
    fn add_after_refusal(
        &mut self,
        ids: &[crate::seqid::ParsedSeqId],
        record: (usize, usize),
    ) -> bool {
        let mut other_form = false;
        for id in ids {
            self.name_kinds |= crate::seqid::id_scope::name_kind_bit(id);
            self.index.add(record.0, id);
            other_form |= self.add_version_form(id);
        }
        self.note_letters(record);
        other_form
    }

    /// Notes the form of the Seq-id `id` (`forms`), which `index` holds. Whether an earlier id of
    /// the scope may be `id` in another form, which `CSeq_id::Match` can take for it though
    /// `scope_keys` tells them apart (`id_scope::match_form`): its accession with the other kind of
    /// `version_keys`, asked only where the scope has ids of that form; for a PDB Seq-id, any of
    /// another form. A scope keeps nothing more per id for it.
    fn add_version_form(&mut self, id: &crate::seqid::ParsedSeqId) -> bool {
        use crate::seqid::id_scope::{version_key, MATCH_FORMS_ACCESSION, MATCH_FORMS_PDB};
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
/// (`index_of_generated_ids`, the reader's `Query_N` of the whole input, which the records hold)
/// where the first record has no believed ids, else the ids of the records. One owner of the
/// scope of query records: the scopes of the query-anchored formats (`AnchoredBatchScopes`), the
/// scope at a batch's prefetch (`common::database::PrefetchQueries`) and the generated ids of a
/// batch's check (`GeneratedQueries`).
pub(crate) fn index_of_shown<'r>(
    records: impl IntoIterator<Item = (&'r str, Option<&'r BelievedIds>)>,
) -> crate::seqid::relation::QueryIndex {
    let mut records = records.into_iter().peekable();
    let generated = records
        .peek()
        .is_none_or(|(_, believed)| believed.is_none());
    if generated {
        return index_of_generated_ids(records.map(|(local_id, _)| local_id));
    }
    let mut index = crate::seqid::relation::QueryIndex::default();
    for (item, (_, believed)) in records.enumerate() {
        for id in believed.iter().flat_map(|believed| &believed.ids) {
            index.add(item, id);
        }
    }
    index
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

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.hpp:767 (`PHashNocase`: the
// scope finds a local string id in any case)
/// The queries of records read without `-parse_deflines`, by their generated local ids
/// `local_ids` (`Query_N`, without `lcl|`; `believed::generated_ids`), numbered in order: each
/// found by its local string id in any case, as NCBI's scope finds one, with its spelling
/// (`QueryIndex::spells`).
pub(crate) fn index_of_generated_ids<'r>(
    local_ids: impl IntoIterator<Item = &'r str>,
) -> crate::seqid::relation::QueryIndex {
    let mut index = crate::seqid::relation::QueryIndex::default();
    for (item, local_id) in local_ids.into_iter().enumerate() {
        for id in crate::blastinput::fasta_reader::believed::generated_ids(local_id) {
            index.add(item, &id);
        }
        index.add_spelling(local_id.as_bytes());
    }
    index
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

/// The scopes of the query batches of one report, for the refusals of the query-anchored formats
/// (outfmt 0 to 4; `common::database::refuse_display_ids_of_queries`), one owner for
/// BLASTN's and TBLASTN's reports: the scope of each batch (`spans`: the query records, by index,
/// that NCBI's formatter adds to its scope for the batch's reports) holds the generated local
/// ids (`index_of_generated_ids`) of queries read without `-parse_deflines` (`generated`:
/// the first query has no `believed` ids), or the ids of the queries that the reports show
/// (`index_of_shown`: `-parse_deflines`, a PSSM query shown with its ids). A batch's scope
/// is made where a refusal first asks for it (`of_query`): a report whose sequences no query can
/// match asks for none.
pub(crate) struct AnchoredBatchScopes<'r> {
    generated: bool,
    ids: AnchoredIds<'r>,
    spans: Vec<std::ops::Range<usize>>,
    scopes: Vec<std::cell::OnceCell<crate::seqid::relation::QueryIndex>>,
    none: crate::seqid::relation::QueryIndex,
}

/// The ids of the query records of `AnchoredBatchScopes`: the records, or their local ids and
/// `-parse_deflines` Seq-ids (BLASTX's records, which have their own type).
enum AnchoredIds<'r> {
    Records(&'r [FastaRecord]),
    Ids(&'r [(&'r str, Option<&'r BelievedIds>)]),
}

impl<'r> AnchoredBatchScopes<'r> {
    /// The scopes of the batches `spans` of the query records `records` (`of_ids` of their ids).
    pub(crate) fn new(records: &'r [FastaRecord], spans: Vec<std::ops::Range<usize>>) -> Self {
        let generated = records
            .first()
            .is_none_or(|record| record.believed().is_none());
        Self::of(generated, AnchoredIds::Records(records), spans)
    }

    /// `new` of the query records whose local ids and `-parse_deflines` Seq-ids are `ids` (BLASTX's
    /// records, which have their own type): a span past the records is cut to them;
    /// `index_of_shown` of each (every record is read with `-parse_deflines` or none is).
    pub(crate) fn of_ids(
        ids: &'r [(&'r str, Option<&'r BelievedIds>)],
        spans: Vec<std::ops::Range<usize>>,
    ) -> Self {
        let generated = ids.first().is_none_or(|(_, believed)| believed.is_none());
        Self::of(generated, AnchoredIds::Ids(ids), spans)
    }

    fn of(generated: bool, ids: AnchoredIds<'r>, spans: Vec<std::ops::Range<usize>>) -> Self {
        Self {
            generated,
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

    /// Whether the queries were read without `-parse_deflines` (their generated ids).
    pub(crate) fn generated(&self) -> bool {
        self.generated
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
                AnchoredIds::Records(records) => index_of_shown(
                    records[span.start.min(records.len())..span.end.min(records.len())]
                        .iter()
                        .map(|record| (record.local_id.as_str(), record.believed())),
                ),
                AnchoredIds::Ids(ids) => index_of_shown(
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
///   generates, or the local id of a PSSM's query; `index_of_generated_ids`).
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
        prefetch_end: usize,
    ) -> Self {
        match scopes {
            Some(scopes) => BatchQueries::Shown(scopes),
            None => BatchQueries::Generated(GeneratedQueries::new(make, later, prefetch_end)),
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
    /// (`FoundShown`) the batch's later checks read.
    pub(crate) fn held(
        &self,
        checked: anyhow::Result<()>,
    ) -> anyhow::Result<Option<anyhow::Error>> {
        match (self, checked) {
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
/// X7-1, 2026-11-27); LOSAT refuses it as a query of the scope. `prefetch_end`: the number `N` of
/// the last generated id `Query_N` that NCBI's scope holds at the batch's prefetch, that of the
/// batch's last input record (`usize::MAX` where the scope is a PSSM's query, whose id has no
/// number of the run): a later batch's query is not in it yet ([`GeneratedQueries::held_at_prefetch`]).
pub(crate) struct GeneratedQueries<'a> {
    make: &'a dyn Fn() -> crate::seqid::relation::QueryIndex,
    /// Boxed where it is made (at most once per batch, beside the allocations of its maps), so
    /// that `BatchQueries`, which holds this or a reference, stays small.
    scope: std::cell::OnceCell<Box<crate::seqid::relation::QueryIndex>>,
    later: Option<std::ops::Range<usize>>,
    prefetch_end: usize,
}

impl<'a> GeneratedQueries<'a> {
    pub(crate) fn new(
        make: &'a dyn Fn() -> crate::seqid::relation::QueryIndex,
        later: Option<std::ops::Range<usize>>,
        prefetch_end: usize,
    ) -> Self {
        Self {
            make,
            scope: std::cell::OnceCell::new(),
            later,
            prefetch_end,
        }
    }

    /// The scope of the batch's records with the later batches' numbers (`later`), made at its
    /// first use.
    pub(crate) fn scope(&self) -> &crate::seqid::relation::QueryIndex {
        self.scope
            .get_or_init(|| Box::new((self.make)().with_later(self.later.clone())))
    }

    /// Whether the scope finds a query for the reported database sequence `subject` by its
    /// Seq-align id (`QueryIndex::found`; a generated id is local, and a local id has no weak
    /// keys).
    pub(crate) fn finds(&self, subject: &crate::report::db_subject::ParsedSubject) -> bool {
        subject.alignment_id_is_local() && self.scope().found(subject.reported_keys()).is_some()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395, 458-460
    // (the reader adds a batch's records to the scope as it reads them, before the batch's
    // search and prefetch)
    /// Whether NCBI's scope at the batch's prefetch holds the query that the scope finds for
    /// `subject` (`finds`): a query of the batch or, in outfmt 5, of a batch before it, not a later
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
            .is_none_or(|number| number <= self.prefetch_end)
    }

    /// Whether the query that the scope finds for `subject` (`finds`) has the Seq-align id's local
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

/// The scopes of the query records of a search under `-parse_deflines`, by searched query:
/// NCBI's scope finds a sequence by its id, so two queries of one scope with one id show as one
/// (the first: its letters are searched for both), and a reported database sequence with the id
/// of a query of its scope shows as that query (`DI7/DECISIONS.md` 8, 12 of the drop-in survey;
/// `common::database::refuse_id_of_a_query`). LOSAT refuses both, except a query that repeats the
/// earlier one as written, its defline and its letters: what NCBI finds again is that query's own
/// record, which LOSAT searches and shows as read (`QueryScope::repeats_record`).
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
    /// The ids of every query of the run, for the reported database sequences where they come
    /// before the batches add theirs (`with_whole_run`).
    whole_run: Option<crate::seqid::relation::QueryIndex>,
    /// Whether a read before the search added every batch (`read_ahead`).
    read_ahead: bool,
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
    /// The search's `IdScope` (with `-subject`), which already records exact query repeats during
    /// reading so `QueryScopeSpan::Run` needs no separate per-record marks even when earlier
    /// batches are dropped.
    id_scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    /// When true on a streaming `QueryScopeSpan::Run` without `prior` or `id_scope` (BLASTX /
    /// RPSTBLASTN `-db -outfmt 5` prescan), skip storing per-record marks and return
    /// [`CrossBatchMarksNeeded`] only if an actual cross-batch duplicate id is encountered.
    defer_marks: bool,
    /// Whether the program searches and shows a repeat in its earlier record's letters
    /// (`RepeatInFirst`, `with_repeats_in_first`): else LOSAT refuses it.
    repeats_in_first: bool,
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
        let matches = |a: Option<&crate::seqid::ParsedSeqId>,
                       b: Option<&crate::seqid::ParsedSeqId>| {
            a.zip(b).is_some_and(|(a, b)| {
                crate::seqid::defline_set::compare(a, b) == crate::seqid::defline_set::Sic::Yes
            })
        };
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
    /// interval length is at least one initial context).
    InFirst { has_context: bool },
    /// Such a record whose searched interval passes the earlier record's end: the read stops at
    /// `pos` in the `CSeqVector` (`0` on `-strand minus`, else `first.saturating_sub(from)`), and
    /// `SetupQueries_OMF` posts `CSeqVector_CI: cannot locate segment at <pos>` and invalidates
    /// its contexts.
    PastFirst { pos: usize },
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
    fn read(
        self,
        meets: Meets,
        letters: &[usize],
        length: usize,
        is_searched: bool,
    ) -> Option<SetUpRead> {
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
            Meets::Repeat { first: Some(first) } if end <= letters[first] => {
                Some(SetUpRead::InFirst { has_context })
            }
            Meets::Repeat { first: Some(first) } => Some(SetUpRead::PastFirst {
                pos: match self.strand {
                    crate::algorithm::blastn::args::QueryStrand::Minus => 0,
                    _ => letters[first].saturating_sub(from),
                },
            }),
            Meets::Repeat { first: None } | Meets::Other => None,
        }
    }

    /// The reads of `records`, records that are first in the scope with their ids or have none of
    /// their own (`read` with `Meets::New`).
    fn of_new_records<'r, I: Iterator<Item = ScopeRecord<'r>>>(
        self,
        records: I,
    ) -> impl Iterator<Item = SetUpRead> + use<'r, I> {
        records.map(move |record| {
            self.read(Meets::New, &[], record.length, record.is_searched())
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
fn setup_queries_failure(
    reads: &[SetUpRead],
    masks: QueryMasks,
) -> Option<crate::cli::NativeError> {
    use crate::ncbi_exception::Severity;
    use crate::report::query_warnings::{each_query_error, push_search_message};
    let searched = || reads.iter().filter(|&&read| read != SetUpRead::Skipped);
    let searched_count = searched().count();
    let past_first = searched().find_map(|&read| match read {
        SetUpRead::PastFirst { pos } => Some(pos),
        _ => None,
    });
    // The set-up without filtering: each record's own message, where no context is valid.
    let own_messages = || -> Option<Vec<u8>> {
        if searched().any(|&read| {
            matches!(
                read,
                SetUpRead::Own { has_context: true } | SetUpRead::InFirst { has_context: true }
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
                SetUpRead::PastFirst { pos } => push_search_message(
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
/// - With `-export_search_strategy` (`export`) the refusal comes before the batch's request: NCBI's
///   request holds the letters of the earlier record for the repeated id (`SaveSearchStrategy`),
///   so no request of the batch is written (with one batch, the file stays empty).
/// - Else, where NCBI's `SetupQueries_OMF` leaves no valid initial context and posts at least one
///   message (`ScopeRefusal::setup_queries_error`: searched records all `PastFirst`, empty, or
///   below one codon in translated queries), NCBI stops with that `CBlastException::eSetup` error
///   (exit 3, `Warning: CSeqVector_CI: cannot locate segment at <pos> ` / `Warning: Sequence
///   contains no data ` in batch order), before `BLAST_MainSetUp` and subject checks (line RG-KB
///   item 7b).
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
    if export {
        return Err(refusal);
    }
    let Some(scope_refusal) = ScopeRefusal::of(&refusal) else {
        return Err(refusal);
    };
    if let Some(error) = scope_refusal.setup_queries_error() {
        return Err(error);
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
            whole_run: None,
            read_ahead: false,
            added: 0,
            refusals_ahead: Default::default(),
            xml_matrix: None,
            reading: SetUpReading::of_program(program),
            query_masks: QueryMasks::None,
            held: HeldIds::default(),
            id_scope: None,
            defer_marks: false,
            repeats_in_first: false,
        }
    }

    /// The scopes of a program that searches and shows a repeat whose letters, title or defline
    /// are not its earlier record's as NCBI does (`RepeatInFirst`, given by `add_batch_records`):
    /// the readers of the batches that apply them (`QueryBatches::in_first`). The programs whose
    /// batch loops do not yet apply them refuse such a repeat by name.
    pub(crate) fn with_repeats_in_first(mut self) -> Self {
        self.repeats_in_first = true;
        self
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
        // The prescan's copied `IdScope` is no longer needed once all batches have been added.
        self.id_scope = None;
        self
    }

    /// The scopes of a call of the library that searches one batch of a run (`api::run_batches`):
    /// `refusal` is LOSAT's refusal of the batch that the library's scope of the run's batches
    /// met (`ScopeRefusal`, with the batches before the call's), which the call's add of its batch
    /// gives, as the command line's add of that batch gives it (line WQA D10 round 5, 2026-11-20).
    pub(crate) fn with_refusal(mut self, refusal: Option<ScopeRefusal>) -> Self {
        self.refusals_ahead = refusal
            .map(|refusal| (0, refusal.into()))
            .into_iter()
            .collect();
        self
    }

    /// With `failure`, where the run's BLAST XML family formats fail for a matrix name that NCBI's
    /// XML does not know (`blast_xml::matrix::xml_formatting_failure`, the program's decision; `None`
    /// for a name it knows): the refusals of the batches that the failure takes before NCBI shows
    /// anything of their repeated records' letters are marked (`ScopeRefusal::xml_takes`).
    pub(crate) fn with_xml_matrix_failure(mut self, failure: Option<XmlMatrixFailure>) -> Self {
        self.xml_matrix = failure;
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

    /// With `id_scope`, the `-subject` search's `IdScope`, so `QueryScope::repeats_record` can
    /// reuse its query-repeat marks without keeping a separate per-record mark table.
    pub(crate) fn with_id_scope(
        mut self,
        id_scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    ) -> Self {
        self.id_scope = id_scope;
        self
    }

    /// Defers per-record mark hashing/storage on a streaming `QueryScopeSpan::Run` without
    /// `prior` or `id_scope`: returns [`CrossBatchMarksNeeded`] only if an actual cross-batch
    /// repeat is seen, so normal runs without cross-batch duplicate ids pay zero per-record cost.
    pub(crate) fn with_deferred_marks(mut self, defer_marks: bool) -> Self {
        self.defer_marks = defer_marks;
        self
    }

    #[cfg(test)]
    pub(crate) fn has_stored_marks(&self) -> bool {
        !self.adding.marks.is_empty()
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
    /// (`BatchCount`); `skipped`: by record, whether a `-query_loc` range skips it.
    #[cfg(test)]
    pub(crate) fn add_batch(
        &mut self,
        records: &[FastaRecord],
        skipped: &[bool],
        first_searched: usize,
    ) -> anyhow::Result<Vec<RepeatInFirst>> {
        self.add_batch_with_prior(records, skipped, None, first_searched)
    }

    /// `add_batch` with `prior`: the run's input records before this batch (in reader order,
    /// starting at 0), when already held in memory. In `QueryScopeSpan::Run`, comparing a
    /// cross-batch repeat directly against `prior` avoids keeping any per-record mark table.
    pub(crate) fn add_batch_with_prior(
        &mut self,
        records: &[FastaRecord],
        skipped: &[bool],
        prior: Option<&[FastaRecord]>,
        first_searched: usize,
    ) -> anyhow::Result<Vec<RepeatInFirst>> {
        self.add_batch_records(
            records
                .iter()
                .zip(skipped)
                .map(|(record, &skipped)| ScopeRecord::of_fasta(record, !skipped)),
            prior,
            first_searched,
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
    ) -> anyhow::Result<Vec<RepeatInFirst>> {
        self.add_batch_records(
            records.into_iter().map(|(believed, length)| ScopeRecord {
                believed,
                length,
                source: ScopeSource::None,
            }),
            None,
            first_searched,
        )
    }

    /// `add_batch` of the records of a batch as [`ScopeRecord`] views (BLASTX's reader has
    /// records of its own). A refused batch's other records are added too, for what NCBI's set-up
    /// of the batch reads (`ScopeRefusal`).
    ///
    /// The batch is NCBI's: its reader counts a repeated record by its earlier record's letters
    /// (`BatchCount`, which every cut of the batches takes). NCBI's set-up of the batch reads each
    /// searched record that is first in the scope with its ids (`Meets::New`) with its own
    /// letters, and a repeat (`Meets::Repeat`) as its interval in the earlier record's letters,
    /// whichever batch holds that record; a record that a range skips is not set up. The refusal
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
        records: impl IntoIterator<Item = ScopeRecord<'r>, IntoIter: Clone>,
        prior: Option<&'r [FastaRecord]>,
        first_searched: usize,
    ) -> anyhow::Result<Vec<RepeatInFirst>> {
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
            return Ok(Vec::new());
        }
        if self.starts.is_empty() || self.span == QueryScopeSpan::Batch {
            // `adding` is empty: the run's first batch, or the last batch's scope finished.
            self.starts.push(first_searched);
        }
        let id_scope = (self.span == QueryScopeSpan::Run)
            .then_some(self.id_scope.as_deref())
            .flatten();
        let defer_marks = self.defer_marks;
        let store_marks = self.span == QueryScopeSpan::Run
            && prior.is_none()
            && id_scope.is_none()
            && !defer_marks;
        let scope = &mut self.adding;
        let before = scope.records;
        let mut message: Option<String> = None;
        // By record of the batch, how NCBI's set-up reads it (`SetUpRead`), while every searched
        // record is one that LOSAT can follow there (`None` once one is not). Empty until the
        // batch's first record that meets the scope (`meets` other than `Meets::New`), when the
        // records before it are read as the new ones they are (`SetUpReading::of_new_records`), or
        // until a refusal of a batch of new records only: a batch that is not refused and holds
        // no repeat (every run without repeated ids) reads none.
        let mut reads = Some(Vec::new());
        // The batch's searched records that NCBI's set-up reads in an earlier record's letters
        // (`RepeatInFirst`): none in a run without repeated ids.
        let mut repeats = Vec::new();
        let reading = self.reading;
        let mut records_read = 0;
        // The searched queries of the batch so far, whether the batch holds the run's first, and
        // the held report's lead as they meet it.
        let mut searched = 0;
        let mut holds_first = false;
        let mut lead: BatchLead<'r> = None;
        let records = records.into_iter();
        let batch_records = records.clone();
        let earlier_record = |first: usize| -> Option<ScopeRecord<'r>> {
            if first >= before {
                batch_records.clone().nth(first - before)
            } else {
                prior.and_then(|records| {
                    records
                        .get(first)
                        .map(|record| ScopeRecord::of_fasta(record, true))
                })
            }
        };
        // The letters of the batch's records: in one block of their number for a new scope (of one
        // batch), by doubling for the run's (review 3 of line XT item X7-2a-1, N3).
        let letters = (before + records.size_hint().0).saturating_sub(scope.letters.len());
        scope.letters.reserve(letters);
        for (place, cur) in records.enumerate() {
            records_read = place + 1;
            let meets = cur
                .believed
                .map(|believed| scope.meets(&believed.ids, self.program));
            let read_meets = meets.unwrap_or(Meets::New);
            if let Some(batch_reads) = reads
                .as_mut()
                .filter(|batch_reads| read_meets != Meets::New || !batch_reads.is_empty())
            {
                if batch_reads.is_empty() {
                    batch_reads.extend(reading.of_new_records(batch_records.clone().take(place)));
                }
                match reading.read(read_meets, &scope.letters, cur.length, cur.is_searched()) {
                    Some(read) => batch_reads.push(read),
                    None => reads = None,
                }
            }
            // Whether an earlier id of the scope may be one of the record's in another form.
            let mut other_form = false;
            if let Some(believed) = cur.believed {
                let record = (before + place, cur.length);
                other_form = if message.is_some() {
                    scope.add_after_refusal(&believed.ids, record)
                } else if let Some(Meets::Repeat { first: Some(first) }) = meets {
                    let read =
                        reading.read(read_meets, &scope.letters, cur.length, cur.is_searched());
                    let first_at = if first >= before {
                        RecordAt::Batch(first - before)
                    } else {
                        RecordAt::Prior(first)
                    };
                    let first_in_hand = self.repeats_in_first
                        && match first_at {
                            RecordAt::Batch(_) => true,
                            RecordAt::Prior(first) => {
                                prior.is_some_and(|prior| first < prior.len())
                            }
                        };
                    match scope.add_matching_repeat(
                        &cur,
                        &believed.ids,
                        record,
                        (first, first_in_hand),
                        read,
                        &earlier_record,
                        id_scope,
                        store_marks,
                        defer_marks,
                        self.program,
                        self.name,
                    ) {
                        Ok((other_form, in_first)) => {
                            if in_first {
                                repeats.push(RepeatInFirst {
                                    place,
                                    first: first_at,
                                });
                            }
                            other_form
                        }
                        Err(error) if error.is::<CrossBatchMarksNeeded>() => return Err(error),
                        Err(error) => {
                            message = Some(error.to_string());
                            scope.add_after_refusal(&believed.ids, record)
                        }
                    }
                } else {
                    match scope.add(&believed.ids, record, self.program, self.name) {
                        Ok(other_form) => {
                            if store_marks {
                                scope.note_mark(record.0, cur.query_mark());
                            }
                            other_form
                        }
                        Err(error) => {
                            // `duplicate_id` stopped at the id it refuses: the record's other keys.
                            message = Some(error.to_string());
                            scope.add_after_refusal(&believed.ids, record)
                        }
                    }
                };
            }
            if cur.is_searched() {
                let id = cur.believed.map(|believed| &believed.best);
                let candidate = other_form || (id.is_some() && meets != Some(Meets::New));
                let earlier = batch_records
                    .clone()
                    .take(place)
                    .filter(ScopeRecord::is_searched)
                    .map(|record| record.believed.map(|believed| &believed.best));
                let query = first_searched + searched;
                holds_first |=
                    self.held
                        .note(&mut lead, query, id, candidate, earlier, first_searched);
                searched += 1;
            }
        }
        scope.records += records_read;
        match self.span {
            QueryScopeSpan::Run => scope.index.settle(),
            // A scope of one batch takes no more records: its keys alone stay for `of_query`, and
            // its records' letters go before the batch's search (review 1 of line XT item X7-2a-1,
            // S2; fix 4).
            QueryScopeSpan::Batch => {
                let finished = std::mem::take(&mut self.adding).index.finish();
                self.finished.push(finished);
            }
        }
        if let Some((query, id)) = lead {
            self.held.lead = Some((query, id.cloned()));
        }
        let Some(message) = message else {
            return Ok(repeats);
        };
        // A refused batch none of whose records met the scope (`duplicate_id` also meets an id
        // twice in one record): each read as a new one.
        if let Some(batch_reads) = reads.as_mut().filter(|batch_reads| batch_reads.is_empty()) {
            batch_reads.extend(reading.of_new_records(batch_records));
        }
        // NCBI crashes (SIGSEGV) where PSIBLAST's set-up of such a batch fails (NCBI BLAST+
        // 2.17.0, probe 1 of line RG-KB item 7b), and DELTABLAST fails in its domain search rather
        // than with `SetupQueries_OMF`'s message (NCBI BLAST+ 2.17.0, `-num_iterations 1` and `2`
        // probes of PR #1664 dev merge): both stay refused.
        let setup_failure = reads
            .as_deref()
            .filter(|_| !matches!(self.program, "PSIBLAST" | "DELTABLAST"))
            .and_then(|batch_reads| setup_queries_failure(batch_reads, self.query_masks));
        let xml_takes = setup_failure.is_none()
            && self
                .xml_matrix
                .is_some_and(|failure| self.held.reaches(failure, holds_first, first_searched));
        Err(ScopeRefusal {
            message,
            reads,
            setup_failure,
            xml_takes,
        }
        .into())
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

    /// The searched queries of the scope of the searched query `query` (`of_query`): those of its
    /// batch, from the batch's first to the next batch's first (the last batch's to no end), or
    /// every query with `whole_run` or one scope of the run (`QueryScopeSpan::Run`). The owner of
    /// the query Bioseqs that the scope finds walks them (`report::query_bioseq::FoundShown`).
    pub(crate) fn span_of(&self, query: usize) -> std::ops::Range<usize> {
        if self.whole_run.is_some() {
            return 0..usize::MAX;
        }
        let after = self.starts.partition_point(|&start| start <= query);
        let start = after
            .checked_sub(1)
            .and_then(|batch| self.starts.get(batch))
            .copied()
            .unwrap_or(0);
        start..self.starts.get(after).copied().unwrap_or(usize::MAX)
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
    /// LOSAT's refusals of two queries of one scope with one id that the run's XML failure for its
    /// matrix name may take (`ScopeRefusal::xml_takes`), each with its batch (in `starts`): the
    /// reading went on past them, and the program's set-up of each batch decides whether the run
    /// stops there (`resolve_refusals`).
    pub(crate) xml_refusals: Vec<(usize, anyhow::Error)>,
    /// The searched records of those batches that NCBI's set-up reads in an earlier record's
    /// letters, and its formatter shows as that record (`RepeatInFirst`): each as (its input
    /// record, the earlier input record), in order (`in_first`).
    pub(crate) repeats: Vec<(usize, usize)>,
}

impl QueryBatches {
    /// The searched queries `searched` (of the input records `input_records`, as `input` places
    /// them) as NCBI's set-up searches them and its formatter shows them: each of `repeats` read
    /// in its earlier record's letters (`FastaRecord::in_first`), and where its length is not that
    /// record's, `input`'s placements of the searched queries with where its letters lie in that
    /// record (`seq_range::Placements`: the length that the reports show, NCBI's Bioseq of the
    /// id). `searched` as it is in a run without such records.
    pub(crate) fn in_first<'s>(
        &self,
        input_records: &[FastaRecord],
        searched: std::borrow::Cow<'s, [FastaRecord]>,
        input: &mut crate::blastinput::seq_range::QueryInput,
    ) -> std::borrow::Cow<'s, [FastaRecord]> {
        in_first_records(&self.repeats, input_records, searched, input)
    }
}

/// `QueryBatches::in_first` of the repeats `repeats` (each as its input record and the earlier
/// input record), for every reader of the batches (`read_batches`, the streaming loops).
pub(crate) fn in_first_records<'s>(
    repeats: &[(usize, usize)],
    input_records: &[FastaRecord],
    mut searched: std::borrow::Cow<'s, [FastaRecord]>,
    input: &mut crate::blastinput::seq_range::QueryInput,
) -> std::borrow::Cow<'s, [FastaRecord]> {
    use crate::blastinput::seq_range::RecordPlacement;
    if repeats.is_empty() {
        return searched;
    }
    let records = searched.to_mut();
    for &(repeat, first) in repeats {
        let Ok(query) = input.ordinals.binary_search(&repeat) else {
            continue;
        };
        let record = records[query].in_first(&input_records[first]);
        let length = input_records[first].seq().len();
        if length != record.seq().len() || input.placements.ranged() {
            if !input.placements.ranged() {
                input.placements.0 = records
                    .iter()
                    .map(|record| RecordPlacement {
                        offset: 0,
                        length: record.seq().len(),
                    })
                    .collect();
            }
            input.placements.0[query] = RecordPlacement {
                offset: record.source.as_ref().map_or(0, |source| source.cut_from),
                length,
            };
        }
        records[query] = record;
    }
    searched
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
        // The reading stopped at a refusal that the XML failure does not take, so `Ok` cannot come.
        let error = refused_batch_error(refusal, export, |first| setup(start, first))
            .expect_err("a refusal that the XML failure takes does not stop the reading");
        self.scope_refusal = !error.is::<crate::cli::NativeError>();
        self.stop = Some((warnings, error));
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
/// run at its batch too (`blast_engine.rs` `search`). The query splitter of the batch's search
/// (`CPsiBlast::Run`, after the constructor's check) stops the first batch where it cannot convert
/// `CHUNK_SIZE` or `OVERLAP_CHUNK_SIZE` (`app::check_query_split_environment`).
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
// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:83-91
/// deltablast's query batches (`read_query_batches` with deltablast's batch size: NCBI's 10000
/// letters or `BATCH_SIZE`, 1 with `-num_iterations` above 1). The domain search, an RPS-BLAST
/// search of the whole batch, comes first: its query splitter, then its set-up, which fails where
/// a query of the batch has no letters (`deltablast_batch_error`).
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
                .or_else(|| deltablast_batch_error(batch))
        },
        query_scopes,
    )
}

/// `read_query_batches`, where the batch errors after those of NCBI's batch reader (a reader
/// error, `Empty CBlastQueryVector`) are `batch_error` of the batch's searched queries.
fn read_batches(
    input_records: &[FastaRecord],
    searched: &[FastaRecord],
    input: &crate::blastinput::seq_range::QueryInput,
    mut reading: QueryReading,
    batch_size: u32,
    batch_error: &dyn Fn(&[FastaRecord]) -> Option<anyhow::Error>,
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
    // The records that NCBI's set-up reads in an earlier record's letters (`QueryBatches::repeats`).
    let mut repeats = Vec::new();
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
            stop_batch = stop_error.is_some().then_some(start..end);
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
                xml_refusals,
                repeats,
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
        if let Some(scopes) = query_scopes.as_mut() {
            match scopes.add_batch_with_prior(
                &input_records[input_start..input_end],
                &input.skipped[input_start..input_end],
                Some(&input_records[..input_start]),
                start,
            ) {
                Ok(batch_repeats) => repeats.extend(batch_repeats.into_iter().map(|repeat| {
                    (
                        input_start + repeat.place,
                        repeat.first.input_index(input_start),
                    )
                })),
                Err(refusal) if ScopeRefusal::of(&refusal).is_some_and(ScopeRefusal::xml_takes) => {
                    xml_refusals.push((starts.len(), refusal));
                }
                Err(refusal) => {
                    return QueryBatches {
                        warnings,
                        input_done: input_start,
                        searched_done: start,
                        starts,
                        stop: Some((batch_warnings, refusal)),
                        stop_batch: None,
                        query_scopes,
                        scope_refusal: true,
                        xml_refusals,
                        repeats,
                    };
                }
            }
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
        xml_refusals,
        repeats,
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

/// The error of a deltablast batch with a query without letters (`read_deltablast_query_batches`):
/// where every query has none, blastp's (`no_data_batch_error`); where others have letters, the
/// domain search's set-up fails with `Bad argument to function detected` (exit 3; NCBI 2.17.0,
/// probes `e1s`, `e2_0`, `ees`, `see` of line PS item PS13a's fix round 1).
fn deltablast_batch_error(batch: &[FastaRecord]) -> Option<anyhow::Error> {
    if !batch.iter().any(|record| record.seq().is_empty()) {
        return None;
    }
    no_data_batch_error(batch).or_else(|| {
        Some(crate::blastinput::app::engine_error(
            "Bad argument to function detected",
        ))
    })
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
