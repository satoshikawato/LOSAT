//! The request of one query batch (`Blast4-queue-search-request`) as the archive (outfmt 11) and
//! the search strategy file (`-export_search_strategy`) take it, made from the batch's records: one
//! builder for the five programs, with what differs between them (the molecules and the frames of
//! the `LCaseMask` parameters) as the run's `RequestPolicy`.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:571-573,618-622
//! `CExportStrategy` makes the request of a batch from its query factory: the batch's Bioseqs and
//! Seq-locs, the `-query_loc` interval of its first query, and the user's masks (the lower case of
//! `-lcase_masking`), with the `-subject` sequences (`x_Process_SearchDb`).

use std::sync::Arc;

use anyhow::Result;

use super::bioseq::{BioseqInput, BioseqLetters};
use super::masks::{Frame, MaskEntry};
use super::strategy::StrategyExport;
use super::writer::{RequestInputs, RequestQueries, SubjectBioseqs};
use crate::blastinput::seq_range::RecordPlacement;
use crate::report::serial::pssm::PssmWithParameters;

/// What a request reads of a query or subject record. No NCBI counterpart: LOSAT has two record
/// types (`blastinput::fasta_reader::FastaRecord`, BLASTX's `blastx::input::FastaRecord`).
pub(crate) trait RequestRecord: Sync {
    /// The record as the Bioseq of a request, of molecule `protein`, with its defline line (the
    /// line as read, else `>` and the title); a query of `-parse_deflines` with an id that is not
    /// local also as the Seq-loc of its searched interval (`seq_loc`).
    fn bioseq(&self, protein: bool) -> BioseqInput<'_>;
    /// The number of letters searched (those of a `-query_loc` interval).
    fn searched_len(&self) -> usize;
    /// The lower-case runs `[from, to]` of the whole record (those of `-lcase_masking`), in the
    /// record's coordinates.
    fn lowercase_runs(&self) -> Vec<(i32, i32)>;
    /// The mask of the record in frame `frame` with `intervals`.
    fn mask(&self, frame: Frame, intervals: Vec<(i32, i32)>) -> MaskEntry;
}

impl RequestRecord for crate::blastinput::fasta_reader::FastaRecord {
    fn bioseq(&self, protein: bool) -> BioseqInput<'_> {
        BioseqInput {
            id: &self.local_id,
            ids: self.believed().map(|ids| ids.ids.as_slice()),
            seq_loc: self.archive_seq_loc(),
            defline: super::defline_of(self),
            title: &self.title,
            letters: BioseqLetters::Ascii(self.archive_letters()),
            protein,
            hist: self.archive_hist(),
        }
    }

    fn searched_len(&self) -> usize {
        self.sequence.len()
    }

    fn lowercase_runs(&self) -> Vec<(i32, i32)> {
        self.archive_lowercase_runs()
    }

    fn mask(&self, frame: Frame, intervals: Vec<(i32, i32)>) -> MaskEntry {
        MaskEntry {
            id: self.local_id.clone(),
            best: self.seq_loc_believed().map(|ids| ids.best.clone()),
            frame,
            intervals,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1102-1134
// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1084-1085
/// How the lower-case runs of a query (the user's mask of `-lcase_masking`) become the request's
/// `LCaseMask` parameters: one `Blast4-mask` per query, or per frame change of a translated
/// query, from the user's mask of the query, which holds each run once for a protein query and
/// once for each strand (`plus1`, `minus1`) for a nucleotide query.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum LcaseFrames {
    /// A protein query (BLASTP, TBLASTN): one `notset` mask with every run.
    NotSet,
    /// A nucleotide query that is not translated (BLASTN): one `plus1` mask with every run twice,
    /// for the plus and the minus strand.
    PlusTwice,
    /// A translated query (BLASTX, TBLASTX): the frame changes at every interval of the user's
    /// mask, so each run is a mask in `plus1` and one in `minus1`.
    PlusAndMinus,
}

impl LcaseFrames {
    /// The `LCaseMask` parameters of `records`, in order (a record without lower case has none).
    fn masks<R: RequestRecord>(self, records: &[R]) -> Vec<MaskEntry> {
        let mut masks = Vec::new();
        for record in records {
            let runs = record.lowercase_runs();
            match self {
                LcaseFrames::NotSet if !runs.is_empty() => {
                    masks.push(record.mask(Frame::NotSet, runs));
                }
                LcaseFrames::PlusTwice if !runs.is_empty() => {
                    let twice = runs.iter().flat_map(|&run| [run, run]).collect();
                    masks.push(record.mask(Frame::Plus1, twice));
                }
                LcaseFrames::PlusAndMinus => {
                    for run in runs {
                        for frame in [Frame::Plus1, Frame::Minus1] {
                            masks.push(record.mask(frame, vec![run]));
                        }
                    }
                }
                _ => {}
            }
        }
        masks
    }
}

/// What the requests of a program's run take from the program: the molecules of the queries and
/// of the subjects, and how the lower-case runs become the `LCaseMask` parameters (`None`: the
/// request has none, as without `-lcase_masking`, or the caller writes its own, BLASTN's archive;
/// BLASTX's reader keeps runs only with `-lcase_masking`, so its policy is always `PlusAndMinus`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct RequestPolicy {
    pub query_protein: bool,
    pub subject_protein: bool,
    pub lcase: Option<LcaseFrames>,
}

/// The queries that NCBI's scope finds for `-subject` records whose places the archive gives
/// their Bioseqs (line RG-XT item X7-6c, `RunRequests::with_found`): the run's
/// `SubjectFinds::archived` (the record's subject index, the query's number in the scope, which is
/// its input record's) and the input records `R` that hold those queries (the readers' records,
/// BLASTX's own: `RequestRecord`). The default holds none (an ordinary run, `-db`).
pub(crate) struct FoundQueries<'a, R = crate::blastinput::fasta_reader::FastaRecord> {
    pub archived: &'a [(u32, usize)],
    pub records: FoundRecords<'a, R>,
}

impl<R> Clone for FoundQueries<'_, R> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<R> Copy for FoundQueries<'_, R> {}

impl<R> Default for FoundQueries<'_, R> {
    fn default() -> Self {
        FoundQueries {
            archived: &[],
            records: FoundRecords::default(),
        }
    }
}

/// The input records that hold the queries of `FoundQueries::archived`, by their numbers.
pub(crate) enum FoundRecords<'a, R = crate::blastinput::fasta_reader::FastaRecord> {
    /// The input records from the number `.1` on (a run's, a call's or a batch's).
    From(&'a [R], usize),
    /// Input records kept apart, by number ascending (BLASTN's records of the batches taken out of
    /// a store that a later batch's finds read, `TakenFindRecords::related`; BLASTX's of the run's
    /// first batch, `SubjectRecords::archived_queries`).
    Kept(&'a [(usize, R)]),
}

impl<R> Clone for FoundRecords<'_, R> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<R> Copy for FoundRecords<'_, R> {}

impl<R> Default for FoundRecords<'_, R> {
    fn default() -> Self {
        FoundRecords::From(&[], 0)
    }
}

impl<'a, R> FoundRecords<'a, R> {
    /// The input record numbered `item`, `None` where these records do not hold it.
    pub(crate) fn get(self, item: usize) -> Option<&'a R> {
        match self {
            FoundRecords::From(records, first) => records.get(item.checked_sub(first)?),
            FoundRecords::Kept(kept) => kept
                .binary_search_by_key(&item, |&(at, _)| at)
                .ok()
                .map(|at| &kept[at].1),
        }
    }
}

impl<'a, R: RequestRecord + 'a> FoundQueries<'a, R> {
    /// `requests` with the found queries' Bioseqs in their records' places.
    pub(crate) fn requests(self, requests: RunRequests<'a>) -> RunRequests<'a> {
        requests.with_found(self.archived, |item| self.records.get(item))
    }
}

/// The requests of a run's query batches (or of the batches of one call that writes their
/// archives): the policy, the `-subject` records, whose Bioseqs every request holds (each made where
/// it is written; `None` for `-db`), the record that the archive lists in each one's place
/// (`with_listing`),
/// the found queries' Bioseqs in the places of the records the scope finds as queries (`with_found`)
/// and the PSSM of a PSSM query (`with_pssm_query`).
pub(crate) struct RunRequests<'a> {
    policy: RequestPolicy,
    subjects: Option<Box<dyn SubjectBioseqs + 'a>>,
    /// The run's `db_subject::archive_listed` of the `-subject` records, which the archive writes
    /// (`with_listing`); each record its own for the search strategy and for `-db`.
    listed: &'a crate::report::db_subject::ArchiveListing,
    /// The found queries' Bioseqs for the archive's slots of the `-subject` records that the scope
    /// finds as a query (`with_found`): the found records only, by subject index ascending; empty
    /// (no allocation) in an ordinary run.
    found: Vec<(u32, BioseqInput<'a>)>,
    /// The PSSM that every request holds in place of the batch's queries (`with_pssm_query`).
    pssm: Option<Arc<PssmWithParameters>>,
}

/// `-subject` records of molecule `protein`.
struct Records<'a, R> {
    records: &'a [R],
    protein: bool,
}

impl<R: RequestRecord> SubjectBioseqs for Records<'_, R> {
    fn count(&self) -> usize {
        self.records.len()
    }

    fn bioseq(&self, index: usize) -> BioseqInput<'_> {
        BioseqInput {
            seq_loc: None,
            ..self.records[index].bioseq(self.protein)
        }
    }
}

impl<'a> RunRequests<'a> {
    /// The requests of a run of `policy`, with the `-subject` records `subjects` (`None` for `-db`).
    pub(crate) fn new<R: RequestRecord>(policy: RequestPolicy, subjects: Option<&'a [R]>) -> Self {
        let protein = policy.subject_protein;
        let subjects = subjects.map(|records| Records { records, protein });
        Self::of_subjects(
            policy,
            subjects.map(|records| Box::new(records) as Box<dyn SubjectBioseqs + 'a>),
        )
    }

    /// `new` of `-subject` records that make their Bioseqs themselves (`None` for `-db`).
    pub(crate) fn of_subjects(
        policy: RequestPolicy,
        subjects: Option<Box<dyn SubjectBioseqs + 'a>>,
    ) -> Self {
        RunRequests {
            policy,
            listed: crate::report::db_subject::ArchiveListing::own(),
            found: Vec::new(),
            subjects,
            pssm: None,
        }
    }

    /// The requests of the archive of a run whose `-subject` records the archive lists as
    /// `listing` (the run's `db_subject::archive_listed`, which the run checked before the search).
    pub(crate) fn with_listing(
        mut self,
        listing: &'a crate::report::db_subject::ArchiveListing,
    ) -> Self {
        self.listed = listing;
        self
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471
    /// The requests of the archive of a run whose `-subject` records the scope finds as queries
    /// (`archived`: `SubjectFinds::archived`, resolved for the run's first batch): the archive
    /// writes the found query's Bioseq in each such record's place, as NCBI's scope gives it for
    /// the record's id. `query(item)` is the run's input record numbered `item`, the one that
    /// `SubjectFinds::resolve` judged (it outlives the requests); its Bioseq has the query's own
    /// molecule and no `-query_loc` interval. Every batch's archive of the call lists the same
    /// ones (NCBI probe P4 of line RG-XT item X7-6c: a later batch's archive too).
    pub(crate) fn with_found<R: RequestRecord + 'a>(
        mut self,
        archived: &[(u32, usize)],
        query: impl Fn(usize) -> Option<&'a R>,
    ) -> Self {
        self.found = archived
            .iter()
            .filter_map(|&(subject, item)| {
                let record = query(item);
                // A found query that the caller does not hold would leave the record's own
                // Bioseq in its place, which NCBI does not write.
                debug_assert!(record.is_some(), "the found query {item} is held");
                Some((
                    subject,
                    BioseqInput {
                        seq_loc: None,
                        ..record?.bioseq(self.policy.query_protein)
                    },
                ))
            })
            .collect();
        self
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:338-340
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:307
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:281-288
    /// The requests of a run whose query is a PSSM (psiblast's and tblastn's `-in_pssm`, `pssm`:
    /// the object as the application read it, `PsiSearch::request`): each request's queries are
    /// the PSSM (`queries pssm`), with no `-query_loc` range (the option excludes `-in_pssm`) and no
    /// `LCaseMask` (`x_Process_Pssm` takes no query masks). `None` keeps the batches' queries.
    pub(crate) fn with_pssm_query(mut self, pssm: Option<Arc<PssmWithParameters>>) -> Self {
        self.pssm = pssm;
        self
    }

    /// Calls `each` with the request of the batch of `queries` (each cut to its `-query_loc`;
    /// `first_placement` is where the first one's letters lie in its record, `None` without a
    /// range): the archive adds its results to it (`BatchArchive`), the search strategy writes it.
    pub(crate) fn with_batch<R: RequestRecord, T>(
        &self,
        queries: &[R],
        first_placement: Option<RecordPlacement>,
        each: impl FnOnce(&RequestInputs<'_>) -> T,
    ) -> T {
        if let Some(pssm) = self.pssm.as_deref() {
            return each(&RequestInputs {
                queries: RequestQueries::Pssm(pssm),
                subjects: self.subjects.as_deref(),
                listed_subjects: self.listed,
                found_subjects: &self.found,
                required: None,
                lcase_masks: &[],
            });
        }
        let query_inputs: Vec<BioseqInput<'_>> = queries
            .iter()
            .map(|record| record.bioseq(self.policy.query_protein))
            .collect();
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:587-605
        // `RequiredStart` / `RequiredEnd`: the interval of the batch's first query when its length
        // is not that of the request's first Bioseq (whose letters are the whole ones of the
        // Bioseq that the scope holds for the query's id): a range cut it to less than its
        // record, or the query repeats an earlier record's ids (`query_batch::RepeatQuery`: that
        // record's Bioseq) and its interval has another length (NCBI BLAST+ 2.17.0, probe 4 of
        // line RG-KB item 7d: `>q1` of 80 letters first in the second batch of a `-subject` search
        // after `>q1` of 30 in the first, `RequiredEnd 79`).
        let required = queries
            .first()
            .zip(query_inputs.first())
            .and_then(|(query, input)| {
                let offset = first_placement.map_or(0, |placement| placement.offset);
                let cut = query.searched_len();
                (cut != input.letters.len()).then_some((offset as i32, (offset + cut) as i32 - 1))
            });
        let lcase_masks = self
            .policy
            .lcase
            .map_or_else(Vec::new, |frames| frames.masks(queries));
        each(&RequestInputs {
            queries: RequestQueries::Bioseqs(&query_inputs),
            subjects: self.subjects.as_deref(),
            listed_subjects: self.listed,
            found_subjects: &self.found,
            required,
            lcase_masks: &lcase_masks,
        })
    }

    /// Writes the search strategy's request of the batch of `queries` (`with_batch`), whose first
    /// query is the run's query `first_query`, where NCBI writes it (`StrategyExport::write_with`):
    /// a request already written (a search of the batches again) or after the run's stop is not
    /// made. NCBI's posts of the bytes that ASN.1 text replaced in it wait in `strategy` for the
    /// run to write them where the batch starts (`StrategyExport::take_posts`).
    pub(crate) fn write<R: RequestRecord>(
        &self,
        strategy: &StrategyExport,
        first_query: usize,
        queries: &[R],
        first_placement: Option<RecordPlacement>,
    ) -> Result<()> {
        strategy
            .write_with(first_query..first_query + queries.len(), |write| {
                self.with_batch(queries, first_placement, |request| write(request))
            })
            .map(drop)
    }
}

#[cfg(test)]
#[path = "requests_tests.rs"]
mod tests;
