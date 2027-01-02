//! The parts of a search's results, one per search call of the engine: the whole search, or with
//! psiblast's or deltablast's rounds one part per round of each query
//! (`FormatObserver::round_begin`), and in deltablast's round 1 against several `-subject` records
//! one per record. Each part has its own hit list, HSP numbers, statistics and database ranks; this
//! is where `run_collect` and `run_batches` turn them into the records of the whole search.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:250-285 (cited at
//! `local_blast::FormatObserver::round_begin`: each round's `CSearchResultSet`, formatted with its
//! iteration number)
#![warn(missing_docs, unused)]

use std::sync::Arc;

use super::input::Inputs;
use super::local_blast::{FoundSubject, PhiOccurrence, ReportedSubject};
use super::program::Program;
use super::run::{
    query_ordinal, records, HspRecord, QueryMessage, QueryRounds, QueryStats, SharedRecords,
};
use super::view::SubjectRow;
use crate::blastinput::seq_range::SequenceRange;
use crate::record::FastaRecord;
use crate::report::blast_xml::XmlStats;
use crate::report::query_warnings::SearchMessage;
use crate::report::subject_scores::{SubjectScores, TableRow};
use crate::report::PairwiseHit;

/// One search call's part of the results.
struct Part {
    /// NCBI's round number: 1 in a search without rounds.
    round: u32,
    /// The searched query of a round, which the call numbers 0; 0 in a search without rounds,
    /// whose calls number the searched queries themselves.
    query: usize,
    /// The `-subject` record that the call numbers 0 (`FormatObserver::round_begin`): 0 but in
    /// deltablast's round 1 against several records.
    subject: usize,
    /// By the call's query number: the statistics.
    query_stats: Vec<Option<QueryStats>>,
    /// The sequences that a database search's hit list names, by the call's ranks.
    database_subjects: Option<Vec<ReportedSubject>>,
    /// The pairs of the call's hit list whose subjects the reports write with another sequence's
    /// record (`FormatObserver::found_subjects`): a query that the scope finds for the subject,
    /// or (tblastn with query batches) a holder of the query's batch alone; `None` for a call
    /// without them.
    found_subjects: Option<Vec<FoundSubject>>,
    /// PHI-BLAST's result of each HSP of the call's hit list, its query and pattern occurrence
    /// (`FormatObserver::phi_occurrences`); `None` for a call without a pattern.
    occurrences: Option<Vec<PhiOccurrence>>,
}

impl Part {
    fn new(query: usize, round: u32, subject: usize) -> Self {
        Self {
            round,
            query,
            subject,
            query_stats: Vec::new(),
            database_subjects: None,
            found_subjects: None,
            occurrences: None,
        }
    }

    /// The part's place among the records: a query's rounds follow one another, and the records of
    /// `-subject` in a round.
    fn place(&self) -> (usize, u32, usize) {
        (self.query, self.round, self.subject)
    }
}

/// The values of the description table that one search call handed over.
struct PartScores {
    /// The part of the call.
    part: usize,
    /// The part's searched query (`Part::query`), which the values number 0.
    query: usize,
    /// `FormatObserver::subject_scores`.
    values: Vec<SubjectScores>,
}

/// The parts of one search, from the observer's events (`FormatObserver`), and the queries whose
/// rounds converged.
pub(super) struct Parts {
    parts: Vec<Part>,
    /// The part that the events now fill: the last, or one that began before
    /// (`FormatObserver::round_again`, `FormatObserver::round_result`).
    current: usize,
    /// Whether the search has rounds (a `round_begin` came).
    rounds: bool,
    /// Whether the search hands over the values of the description table of each subject
    /// (`FormatObserver::wants_subject_scores`, `Inputs::subject_rows`).
    rows: bool,
    /// The values of the description table of each subject of a call's hit list
    /// (`FormatObserver::subject_scores`), in the order of the parts; empty where the search does
    /// not hand them over. They are kept apart from the parts, so that a search without them
    /// holds and finishes its parts as one that cannot hand them over (`finish`, `rows`).
    scores: Vec<PartScores>,
    /// The searched queries whose rounds converged.
    converged: Vec<usize>,
    /// The query of a PSSM search (`FormatObserver::pssm_query`), which the inputs do not hold.
    /// Boxed: a search's parts move by value.
    pssm_query: Option<Box<FastaRecord>>,
    /// The search messages of the queries, in the order of the events: `q_idx` counts the
    /// searched queries until the search ends (`take_messages`).
    pub(super) messages: Vec<QueryMessage>,
    /// A result whose events came without its beginning (`round_result`): `finish` fails.
    fault: Option<String>,
}

/// The records of a search's parts (`Parts::finish`).
pub(super) struct Finished {
    /// The HSPs of every part, by query, round and `-subject` record of the part (`Part::place`):
    /// `index` counts over them from the `first_index` given.
    pub(super) hsps: Vec<HspRecord>,
    /// The parts in the order of `hsps`: each part's number in the order in which the parts began,
    /// and how many of `hsps` it holds.
    pub(super) lengths: Vec<(usize, usize)>,
    /// By query record of the inputs: the statistics of its first round.
    pub(super) query_stats: Vec<Option<QueryStats>>,
    /// By query record of the inputs: its rounds.
    pub(super) rounds: Vec<QueryRounds>,
    /// The search messages, by query record of the inputs and round (`Parts::take_messages`).
    pub(super) query_messages: Vec<QueryMessage>,
}

impl Parts {
    /// A search's parts before any event: one part, the whole search. `rows`: whether the search
    /// hands over the values of the description table of each subject (`Inputs::subject_rows`).
    pub(super) fn new(rows: bool) -> Self {
        Self {
            parts: vec![Part::new(0, 1, 0)],
            current: 0,
            rounds: false,
            rows,
            scores: Vec::new(),
            converged: Vec::new(),
            pssm_query: None,
            messages: Vec::new(),
            fault: None,
        }
    }

    /// The part that the call now running fills.
    pub(super) fn current(&self) -> usize {
        self.current
    }

    /// The part that the events now fill.
    fn current_mut(&mut self) -> &mut Part {
        &mut self.parts[self.current]
    }

    /// `FormatObserver::round_begin`: the next call is round `round` of the searched query
    /// `query`; its hit list numbers the `-subject` records from `subject` on, in a round 1 against
    /// several records that record alone. The first round of the search takes the part that no
    /// call has filled yet.
    pub(super) fn round_begin(&mut self, query: usize, round: u32, subject: usize) {
        if self.rounds {
            self.parts.push(Part::new(query, round, subject));
            self.current = self.parts.len() - 1;
        } else {
            self.rounds = true;
            self.parts[0] = Part::new(query, round, subject);
        }
    }

    /// `FormatObserver::round_result`: the events fill the part of this query, round and subject,
    /// which began before. One that did not is a fault of the engine (`finish`).
    pub(super) fn round_result(&mut self, query: usize, round: u32, subject: usize) {
        let place = (query, round, subject);
        // A batch's results come in the order in which they began: the part after the current one,
        // or for the first result a part before it.
        let next = self.current + 1;
        let part = match self.parts.get(next) {
            Some(part) if part.place() == place => Some(next),
            _ => self.parts[..next]
                .iter()
                .rposition(|part| part.place() == place),
        };
        match part {
            Some(part) => self.current = part,
            None => {
                self.fault.get_or_insert_with(|| {
                    format!("the result {place:?} (query, round, subject) did not begin")
                });
            }
        }
    }

    /// `FormatObserver::round_again`: the events fill the part of the search's `nth` round (from
    /// 0) again, which began before (the run alone of a format of a call, `api::alone`).
    pub(super) fn round_again(&mut self, nth: usize) {
        if nth < self.parts.len() {
            self.current = nth;
        }
    }

    /// `FormatObserver::query_stats`.
    pub(super) fn query_stats(&mut self, q_idx: usize, stats: XmlStats) {
        let part = self.current_mut();
        if part.query_stats.len() <= q_idx {
            part.query_stats.resize(q_idx + 1, None);
        }
        part.query_stats[q_idx] = QueryStats::of_context(stats);
    }

    /// `FormatObserver::search_messages`. In a round 1 against several `-subject` records the first
    /// record's result has the round's messages, and the later ones have none
    /// (`PsiRoundIo::later_subject`).
    pub(super) fn search_messages(&mut self, q_idx: usize, messages: Vec<SearchMessage>) {
        let part = self.current_mut();
        let (q_idx, round) = (part.query + q_idx, part.round);
        self.messages
            .extend(messages.into_iter().map(|message| QueryMessage {
                q_idx,
                round,
                severity: message.severity,
                text: message.text,
            }));
    }

    /// The search messages received so far, by query record of the inputs (`ordinals`, as
    /// `finish`'s) and round, those of one query and round in the order of its warning. Also those
    /// of a search that ended before its results.
    pub(super) fn take_messages(&mut self, ordinals: Option<&[usize]>) -> Vec<QueryMessage> {
        let mut messages = std::mem::take(&mut self.messages);
        for message in &mut messages {
            message.q_idx = query_ordinal(ordinals, message.q_idx);
        }
        // Stable: NCBI's order within a query stays.
        messages.sort_by_key(|message| (message.q_idx, message.round));
        messages
    }

    /// `FormatObserver::database_subjects`.
    pub(super) fn database_subjects(&mut self, subjects: Vec<ReportedSubject>) {
        self.current_mut().database_subjects = Some(subjects);
    }

    /// `FormatObserver::found_subjects`.
    pub(super) fn found_subjects(&mut self, subjects: Vec<FoundSubject>) {
        self.current_mut().found_subjects = Some(subjects);
    }

    /// `FormatObserver::rounds_converged`.
    pub(super) fn rounds_converged(&mut self, query: usize) {
        self.converged.push(query);
    }

    /// `FormatObserver::pssm_query`.
    pub(super) fn pssm_query(&mut self, query: &FastaRecord) {
        self.pssm_query = Some(Box::new(query.clone()));
    }

    /// `FormatObserver::phi_occurrences`.
    pub(super) fn phi_occurrences(&mut self, occurrences: Vec<PhiOccurrence>) {
        self.current_mut().occurrences = Some(occurrences);
    }

    /// `FormatObserver::wants_subject_scores`.
    pub(super) fn wants_subject_scores(&self) -> bool {
        self.rows
    }

    /// `FormatObserver::subject_scores`: the values of the hit list of the part that the call now
    /// running fills.
    pub(super) fn subject_scores(&mut self, values: Vec<SubjectScores>) {
        let part = self.current();
        let query = self.parts[part].query;
        match self.scores.last_mut() {
            Some(last) if last.part == part => last.values = values,
            _ => self.scores.push(PartScores {
                part,
                query,
                values,
            }),
        }
    }

    /// `finish`, and the rows of the subjects of the records in the description table where the
    /// calls handed over its values (`SubjectRow`, in the order of their first records; empty
    /// where none did). Once the caller of `inputs` asked to stop, records are left out
    /// (`run::records`): the call asks after it.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn finish_with_rows(
        mut self,
        program: Program,
        inputs: Inputs<'_>,
        hits: Vec<Arc<Vec<PairwiseHit>>>,
        query_range: Option<SequenceRange>,
        ordinals: Option<&[usize]>,
        first_index: usize,
    ) -> Result<(Finished, Vec<SubjectRow>), String> {
        let scores = std::mem::take(&mut self.scores);
        // The records take the hit lists; `rows` finds the values by the lists' subject numbers.
        let subjects: Vec<Vec<u32>> = match scores.is_empty() {
            true => Vec::new(),
            false => hits
                .iter()
                .map(|list| list.iter().map(|hit| hit.hit.s_idx).collect())
                .collect(),
        };
        let finished = self.finish(program, inputs, hits, query_range, ordinals, first_index)?;
        let rows = rows(&scores, &subjects, ordinals, &finished);
        Ok((finished, rows))
    }

    /// The records of the parts, from the hit lists that the calls handed over (`hits`, one per
    /// call, in the order of the calls), with `index` counted from `first_index`, in the order of
    /// `Part::place`: that of the calls but with deltablast's `-num_iterations 0`, which searches
    /// round 1 of every query of a batch before the first query's next round; the statistics
    /// and rounds of each query of `inputs`, whose searched queries are `ordinals`
    /// (`run::searched_queries`); the query of a PSSM search is the one the search reported
    /// (`pssm_query`). A search that handed over no hit list has no records. The lists end here:
    /// each record takes its hit's aligned rows (`run::records`). The error is a fault
    /// of the engine: a search of rounds whose hit lists are not one per round, events of a result
    /// that did not begin, a PSSM search with hits that reported no query.
    #[allow(clippy::too_many_arguments)]
    fn finish(
        mut self,
        program: Program,
        inputs: Inputs<'_>,
        hits: Vec<Arc<Vec<PairwiseHit>>>,
        query_range: Option<SequenceRange>,
        ordinals: Option<&[usize]>,
        first_index: usize,
    ) -> Result<Finished, String> {
        if let Some(fault) = self.fault.take() {
            return Err(fault);
        }
        if !hits.is_empty() && hits.len() != self.parts.len() {
            return Err(format!(
                "{} hit lists for {} parts of the search",
                hits.len(),
                self.parts.len()
            ));
        }
        let query_messages = self.take_messages(ordinals);
        let inputs = match (&self.pssm_query, inputs.query_file) {
            (Some(query), Some(_)) => Inputs {
                query: std::slice::from_ref(&**query),
                ..inputs
            },
            (None, Some(_)) if hits.iter().any(|list| !list.is_empty()) => {
                return Err("a PSSM search reported hits but not its query".to_string());
            }
            _ => inputs,
        };
        let mut hsps = Vec::new();
        let mut lengths = Vec::with_capacity(self.parts.len());
        let mut shared = SharedRecords::new(inputs);
        let mut lists: Vec<_> = hits.into_iter().enumerate().collect();
        lists.sort_by_key(|&(part, _)| self.parts[part].place());
        for (number, list) in lists {
            let part = &self.parts[number];
            // The search has ended and its report code has dropped the list: this is the last
            // reference, so the records take the list and nothing is copied.
            debug_assert_eq!(
                Arc::strong_count(&list),
                1,
                "a hit list held after its search"
            );
            let mut records = records(
                program,
                inputs,
                Arc::unwrap_or_clone(list),
                query_range,
                ordinals,
                (
                    part.database_subjects.as_deref(),
                    part.found_subjects.as_deref(),
                ),
                (part.query, part.subject, part.occurrences.as_deref()),
                &mut shared,
            );
            for record in records.iter_mut() {
                record.index += first_index + hsps.len();
                record.round = part.round;
            }
            lengths.push((number, records.len()));
            // The first part's records are taken as they are: most searches have no other.
            if hsps.is_empty() {
                hsps = records;
            } else {
                hsps.append(&mut records);
            }
        }
        let queries = inputs.query_count();
        let mut query_stats = vec![None; queries];
        let mut round_stats: Vec<Vec<Option<QueryStats>>> = vec![Vec::new(); queries];
        // The results of a round's `-subject` records have the round's statistics: the first's.
        for part in self.parts.iter().filter(|part| part.subject == 0) {
            for (q_idx, stats) in part.query_stats.iter().enumerate() {
                let ordinal = query_ordinal(ordinals, part.query + q_idx);
                if ordinal >= queries {
                    continue;
                }
                if part.round == 1 {
                    query_stats[ordinal] = *stats;
                }
                round_stats[ordinal].push(*stats);
            }
        }
        let rounds = round_stats
            .into_iter()
            .enumerate()
            .map(|(ordinal, mut stats)| {
                // A query without a round has the statistics of `query_stats` (`None`).
                if stats.is_empty() {
                    stats.push(query_stats[ordinal]);
                }
                QueryRounds {
                    stats,
                    converged: self
                        .converged
                        .iter()
                        .any(|&query| query_ordinal(ordinals, query) == ordinal),
                }
            })
            .collect();
        Ok(Finished {
            hsps,
            lengths,
            query_stats,
            rounds,
            query_messages,
        })
    }
}

/// The rows of the subjects of `finished`'s records in the description table, from the values that
/// the calls handed over, `scores` (in the order of the parts), and the subject numbers of the
/// calls' hit lists, `subjects` (`Hit::s_idx`; one record per HSP, in their order): one for each
/// run of HSPs of one query and subject
/// (`QueryHits::subjects`; in psiblast's PHI-BLAST round, of one pattern occurrence too, whose
/// table has a row of its own for the subject) that has a row, at its first record, in the order
/// of the records. The query is the record's (`HspRecord::q_idx`, `records`; `ordinals` as
/// there): in the PHI-BLAST round the one whose result holds the table, which is not the hit
/// list's where a query searched without letters (an empty record, or an empty `-query_loc`
/// interval) heads the batch (`SubjectScores::q_idx`).
fn rows(
    scores: &[PartScores],
    subjects: &[Vec<u32>],
    ordinals: Option<&[usize]>,
    finished: &Finished,
) -> Vec<SubjectRow> {
    let mut rows = Vec::new();
    if scores.is_empty() {
        return rows;
    }
    let mut first = 0;
    for &(part, length) in &finished.lengths {
        let records = &finished.hsps[first..first + length];
        first += length;
        let Ok(at) = scores.binary_search_by_key(&part, |of| of.part) else {
            continue;
        };
        let PartScores { query, values, .. } = &scores[at];
        // Each subject by query, subject and pattern occurrence (`HspRecord::occurrence`).
        let by_subject: std::collections::HashMap<(usize, u32, Option<u32>), TableRow> = values
            .iter()
            .filter_map(|values| {
                let q_idx = query_ordinal(ordinals, query + values.q_idx as usize);
                Some(((q_idx, values.s_idx, values.occurrence), values.row?))
            })
            .collect();
        let subjects: Vec<_> = subjects[part]
            .iter()
            .zip(records)
            .map(|(&s_idx, record)| (record.q_idx, s_idx, record.occurrence))
            .collect();
        let mut at = 0;
        for subject in subjects.chunk_by(|left, right| left == right) {
            if let Some(&row) = by_subject.get(&subject[0]) {
                rows.push(SubjectRow {
                    first: records[at].index,
                    row,
                });
            }
            at += subject.len();
        }
    }
    rows
}

#[cfg(test)]
#[path = "parts_tests.rs"]
mod tests;
