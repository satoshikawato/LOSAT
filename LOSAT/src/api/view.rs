//! The results of a search by query and by subject: views of the flat HSP list.
//!
//! The final hit list holds a query's HSPs together and, in them, the HSPs of a subject in one
//! result set together, as NCBI's result set holds a `CSearchResults` per query and a Seq-align
//! set per subject, so these views are ranges of it and copy nothing. With psiblast's or
//! deltablast's rounds a query's HSPs hold each round together, round 1 first, as NCBI formats one
//! result set per round; with `Inputs::phi_pattern`, round 1 holds each pattern occurrence's HSPs
//! in turn (`HspRecord::occurrence`), so a subject's HSPs there can lie in several runs.
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_results.hpp:361-386
#![warn(missing_docs, unused)]

use super::run::{HspRecord, Outcome, QueryMessage, QueryRounds, QueryStats};
use crate::report::subject_scores::TableRow;

/// The results of one query of a search: of all its rounds, or of one (`QueryHits::rounds`).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct QueryHits<'a> {
    /// The index of the query record in the inputs.
    pub q_idx: usize,
    /// The query's statistics (`Outcome::query_stats`, with psiblast's or deltablast's rounds round
    /// 1's); in the view of one round, that round's (`QueryRounds::stats`).
    pub stats: Option<&'a QueryStats>,
    /// The query's HSPs, in the order of the hit list. Empty for a query without hits.
    pub hsps: &'a [HspRecord],
    /// `None` for the HSPs of all the query's rounds, the round in the view of one round.
    pub round: Option<u32>,
    /// The statistics of the rounds of the view, from its first round.
    round_stats: &'a [Option<QueryStats>],
}

/// The consecutive HSPs of one query against one subject in one round (`QueryHits::subjects`):
/// with `Inputs::phi_pattern`, round 1 gives a subject one for each pattern occurrence that found
/// it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct SubjectHits<'a> {
    /// The index of the query record in the inputs.
    pub q_idx: usize,
    /// The index of the subject record in the inputs.
    pub s_idx: usize,
    /// The HSPs of the pair, in the order of the hit list.
    pub hsps: &'a [HspRecord],
    /// The round of the HSPs (`HspRecord::round`): 1 in a search without rounds.
    pub round: u32,
}

/// The row of a subject in NCBI's description table (`Outcome::subject_row`): the subject whose
/// first HSP is the record `first` (`HspRecord::index`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct SubjectRow {
    /// The `HspRecord::index` of the subject's first HSP.
    pub(super) first: usize,
    /// The row's values.
    pub(super) row: TableRow,
}

/// The HSPs of query `q_idx` in a hit list, which is in the order of the queries.
fn hsps_of_query(hsps: &[HspRecord], q_idx: usize) -> &[HspRecord] {
    let start = hsps.partition_point(|hsp| hsp.q_idx < q_idx);
    let end = start + hsps[start..].partition_point(|hsp| hsp.q_idx == q_idx);
    &hsps[start..end]
}

/// The messages of the query of `query` in `messages`, which are by query and round: of its round,
/// or of all rounds.
pub(super) fn messages_of<'m>(
    messages: &'m [QueryMessage],
    query: &QueryHits<'_>,
) -> &'m [QueryMessage] {
    let (first, last) = query.round.map_or((0, u32::MAX), |round| (round, round));
    let start = messages.partition_point(|m| (m.q_idx, m.round) < (query.q_idx, first));
    let end =
        start + messages[start..].partition_point(|m| (m.q_idx, m.round) <= (query.q_idx, last));
    &messages[start..end]
}

/// The row of `subject` among `rows` (`SubjectRow`, in the order of `first`), the rows of a result
/// whose HSPs are `hsps` (`Outcome::subject_row`, `Batch::subject_row`): `None` where the result
/// has no rows, where `subject` is not a view of `hsps`, and where its subject has no row.
pub(super) fn subject_row<'a>(
    hsps: &[HspRecord],
    rows: &'a [SubjectRow],
    subject: &SubjectHits<'_>,
) -> Option<&'a TableRow> {
    if rows.is_empty() || !hsps.as_ptr_range().contains(&subject.hsps.as_ptr()) {
        return None;
    }
    let first = subject.hsps.first()?.index;
    rows.binary_search_by_key(&first, |row| row.first)
        .ok()
        .map(|at| &rows[at].row)
}

/// The results of query `q_idx` in a hit list, with its statistics and its rounds.
pub(super) fn query_hits<'a>(
    hsps: &'a [HspRecord],
    q_idx: usize,
    stats: Option<&'a QueryStats>,
    rounds: Option<&'a QueryRounds>,
) -> QueryHits<'a> {
    QueryHits {
        q_idx,
        stats,
        hsps: hsps_of_query(hsps, q_idx),
        round: None,
        round_stats: rounds.map_or(&[], |rounds| &rounds.stats),
    }
}

impl<'a> QueryHits<'a> {
    /// The runs of consecutive HSPs of this query with one subject and round, in the order of the
    /// hit list: the best first, round after round (a subject found again in a later round comes
    /// again there). With `Inputs::phi_pattern`, round 1 lists each pattern occurrence's hits in
    /// turn (`HspRecord::occurrence`), and a run holds the HSPs of one occurrence, so a subject
    /// found for several occurrences comes once for each. In deltablast with subject records
    /// (`Inputs::new`), round 1 has the subjects in the order of the inputs, as its reports do,
    /// not the best first.
    pub fn subjects(&self) -> impl Iterator<Item = SubjectHits<'a>> + 'a {
        let q_idx = self.q_idx;
        self.hsps
            .chunk_by(|left, right| {
                left.s_idx == right.s_idx
                    && left.round == right.round
                    && left.occurrence == right.occurrence
            })
            .map(move |hsps| SubjectHits {
                q_idx,
                s_idx: hsps[0].s_idx,
                hsps,
                round: hsps[0].round,
            })
    }

    /// The first of `subjects()` for subject `s_idx`: its HSPs in the first round where it has
    /// any; with `Inputs::phi_pattern`, in round 1 only those of the first pattern occurrence that
    /// found it.
    pub fn subject(&self, s_idx: usize) -> Option<SubjectHits<'a>> {
        self.subjects().find(|subject| subject.s_idx == s_idx)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1474-1476
    /// The results of each round of this query, round 1 first, each with its HSPs and its
    /// statistics (`QueryRounds::stats`): one for a search without rounds, also a round without
    /// hits. The view of one round gives itself.
    pub fn rounds(&self) -> impl Iterator<Item = QueryHits<'a>> + 'a {
        let this = *self;
        let first = self.round.unwrap_or(1);
        (0..self.round_stats.len()).map(move |offset| {
            let round = first + offset as u32;
            let start = this.hsps.partition_point(|hsp| hsp.round < round);
            let end = start + this.hsps[start..].partition_point(|hsp| hsp.round == round);
            QueryHits {
                q_idx: this.q_idx,
                stats: this.round_stats[offset].as_ref(),
                hsps: &this.hsps[start..end],
                round: Some(round),
                round_stats: &this.round_stats[offset..offset + 1],
            }
        })
    }
}

impl Outcome {
    /// The results of each query record of the inputs, in their order, also of those without
    /// hits.
    pub fn queries(&self) -> impl Iterator<Item = QueryHits<'_>> + '_ {
        self.query_stats.iter().enumerate().map(|(q_idx, stats)| {
            query_hits(&self.hsps, q_idx, stats.as_ref(), self.rounds.get(q_idx))
        })
    }

    /// The results of query record `q_idx` of the inputs.
    pub fn query(&self, q_idx: usize) -> Option<QueryHits<'_>> {
        let stats = self.query_stats.get(q_idx)?;
        Some(query_hits(
            &self.hsps,
            q_idx,
            stats.as_ref(),
            self.rounds.get(q_idx),
        ))
    }

    /// The search messages of a query of this outcome (`Outcome::query_messages`): of all its
    /// rounds, or of the round that `query` shows (`QueryHits::rounds`). Empty for a query without
    /// messages. The query is found by `QueryHits::q_idx` and `QueryHits::round`, so the view of
    /// another search gives the messages that this one has at that place.
    pub fn messages_of(&self, query: &QueryHits<'_>) -> &[QueryMessage] {
        messages_of(&self.query_messages, query)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1560
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4247-4316
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:502
    /// The values of `subject`'s row in NCBI's description table of its query and round, where the
    /// call asks for them (`Inputs::subject_rows`): the table's columns Max Score, Total Score,
    /// Query Cover, E value and Per. Ident, as NCBI's Web table names them, which `-outfmt 0
    /// -sorthits` writes as "Score (Bits)", "Total Score", "Query cover", "E Value" and "Max
    /// Ident" (the identity as a whole number). `max_score`, `total_score`, `e_value` and
    /// `percent_identity` are not rounded, `query_cover` is a whole percent (99 where the rounded
    /// value is above 100; `None` for a query of length 0, below). They are those of the table
    /// that `-outfmt 0 -sorthits` of the search writes, made by the search from the hit list of
    /// the subject's HSPs, whatever the formats and `-num_descriptions` are. Of two HSPs of one
    /// bit score, the row shows the one that `-sorthits` and `-sorthsps` of the argv put first in
    /// blastn, blastp, blastx, tblastn and tblastx; the others apply neither (NCBI's set no sort
    /// of their reports), and their row shows the first of the two in the order of the hit list.
    /// Subjects that the table shows in one row each have that row's values, whatever the formats:
    /// those whose HSPs follow each other in the order in which the table reads them (the search's,
    /// or that of `-sorthits` and `-sorthsps`), and whose Seq-align ids NCBI BLAST+ takes for one
    /// sequence (copies of one record in two databases, or `gb|X00001|` and `gb|X00001.1|`). In
    /// blastn, blastp, blastx, rpsblast, rpstblastn and tblastx, only copies of one database record
    /// that follow each other share a row: `gb|X00001|` and `gb|X00001.1|`, and two `-subject`
    /// records, each have a row of their own. A subject whose HSPs are in more than one row has the
    /// first of them. The tables of psiblast, deltablast, rpsblast and rpstblastn have no such
    /// columns: their values are those that `blast_formatter -outfmt 0 -sorthits 0` writes (for each
    /// round of a search with rounds, and a subject of each round has that round's).
    /// `percent_identity` is of the Seq-align's
    /// identities, which in rpsblast and rpstblastn leave out the masked letters of the query that
    /// `HspRecord::num_ident` counts. The PHI-BLAST round of psiblast's search of a pattern
    /// (`Inputs::phi_pattern`, round 1) has a table per pattern occurrence, and a subject the
    /// values of its occurrence's table (`HspRecord::occurrence`), made as that of a round
    /// (`blast_formatter` reads no archive of such a search), also where outfmt 0 writes `No hits
    /// found` and no table because the query's first occurrence has no hits. In that round
    /// `percent_identity` is 0: NCBI's PHI-BLAST search counts no identities for the table to read
    /// (the HSP records count those of the alignment).
    ///
    /// Query Cover divides the letters that the HSPs cover by the length of the query record, that
    /// of the report's `Length=` line (with `-parse_deflines`, for an id that more than one record
    /// has, that of the first of them), not by the range of `-query_loc` as outfmt 6's `qcovs` and
    /// `HspRecord::query_length` do: a 100-letter HSP of `-query_loc 1-100` on a 200-letter record
    /// covers 50 here and 100 in `qcovs`. It is rounded to a whole percent, where `qcovs` adds 0.5
    /// below 99 only, so a cover from 99.5 % to below 100 % is 100 here and 99 there. A query
    /// record without letters has no cover to divide: its `query_cover` is `None` and the text
    /// `N/A`, as outfmt 6's `qcovs` has it there without `-query_loc` (NCBI's table divides by the
    /// length 0, which gives no defined value). Only the PHI-BLAST round has hits under such a
    /// record, where it comes before the query searched (`HspRecord::q_idx`). Where the table (not
    /// blastn's, blastp's, blastx's, rpsblast's, rpstblastn's or tblastx's) shows in one row
    /// subjects whose Seq-ids match but which are not one FASTA id (`-subject` records under
    /// `-parse_deflines`, such as `emb||X` and `gb||X`), each of them has the row's cover, of the
    /// HSPs of all of them, where `qcovs` writes that cover on the rows of the first and `N/A` on
    /// those of the later ones.
    ///
    /// `None`: where the call does not ask for them; where NCBI's table has no row for the subject,
    /// as its read of the subject's HSPs throws (BLASTX's and TBLASTN's HSP whose row is empty or
    /// starts with a gap, TBLASTN's HSP whose Std-segs have no accurate lengths, BLASTN's gapped
    /// HSP whose query row lies left of the record); and for a subject that is not one of this
    /// outcome's (`queries`, `query`; a clone's subjects are the clone's).
    ///
    /// The row is looked up when this is called (a binary search in the result's rows), so the
    /// views of a call that does not read the rows do nothing for them.
    pub fn subject_row(&self, subject: &SubjectHits<'_>) -> Option<&TableRow> {
        subject_row(&self.hsps, &self.subject_rows, subject)
    }
}
