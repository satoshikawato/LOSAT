//! The hit list and events of a search that its program makes in several calls of consecutive
//! queries (blastp's and psiblast's parts of a run, `blastp::blast_engine::RunPart`), joined for
//! the caller's receivers (`ReportOutputs::hits`, `ReportOutputs::observer`) as one search gives
//! them: one hit list, whose queries, HSPs and database sequences are numbered over the calls.
//!
//! No NCBI counterpart: the library's records.

use std::io::Write;
use std::sync::Arc;

use super::local_blast::{
    FormatObserver, FormatOutput, FoundSubject, HitsSink, HspIndex, ReportOutputs, ReportedSubject,
};
use crate::record::FastaRecord;
use crate::report::blast_xml::XmlStats;
use crate::report::subject_scores::SubjectScores;
use crate::report::PairwiseHit;

/// What the calls so far gave of the hit list, numbered as one search's; `None`: what no call gave.
#[derive(Default)]
pub(crate) struct JoinedRecords {
    hits: Option<Vec<PairwiseHit>>,
    /// The database sequences of each call after those of the call before: one that several calls
    /// report stands once for each.
    subjects: Option<Vec<ReportedSubject>>,
    /// Sorted by pair, as each call's (`FoundSubject::of`): the calls' queries follow one another.
    found: Vec<FoundSubject>,
    scores: Option<Vec<SubjectScores>>,
    occurrences: Option<Vec<u32>>,
}

impl JoinedRecords {
    /// `search`, a call of the queries from the search's query `first_query` on, of `outputs`: its
    /// hit list and what the observer tells of that list are kept for `hand_over`, the observer's
    /// other events go to the caller's as the events of the whole search. A call that fails gives
    /// no records: its program reports its batches by another call, or the search fails.
    pub(crate) fn call(
        &mut self,
        outputs: &mut ReportOutputs<'_>,
        first_query: usize,
        search: impl FnOnce(&mut ReportOutputs<'_>) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        let ReportOutputs {
            other_outfmts,
            formats,
            diagnostics,
            later_warnings,
            hits,
            observer,
            html_posts,
        } = outputs;
        let mut lists: Vec<Arc<Vec<PairwiseHit>>> = Vec::new();
        let mut on_hits = |list| lists.push(list);
        let mut call_observer = observer.as_deref_mut().map(|inner| CallObserver {
            inner,
            first_query,
            first_hsp: self.hits.as_ref().map_or(0, Vec::len),
            told: JoinedRecords::default(),
        });
        let (result, refusals) = {
            let mut view = ReportOutputs {
                other_outfmts,
                formats: formats
                    .iter_mut()
                    .map(|format| FormatOutput {
                        outfmt: format.outfmt,
                        sink: format.sink.reborrow(),
                        refusal: std::mem::take(&mut format.refusal),
                    })
                    .collect(),
                diagnostics: &mut **diagnostics,
                later_warnings: later_warnings.as_deref_mut(),
                hits: hits.is_some().then_some(&mut on_hits as &mut HitsSink<'_>),
                observer: call_observer
                    .as_mut()
                    .map(|observer| observer as &mut (dyn FormatObserver + Send)),
                html_posts: html_posts
                    .as_deref_mut()
                    .map(|posts| posts as &mut (dyn Write + Send)),
            };
            let result = search(&mut view);
            (result, view.into_refusals())
        };
        for (format, refusal) in formats.iter_mut().zip(refusals) {
            format.refusal = refusal;
        }
        result?;
        let told = call_observer.map_or_else(JoinedRecords::default, |observer| observer.told);
        self.add(first_query, lists, told);
        Ok(())
    }

    /// Adds the hit lists `lists` of a call of the queries from `first_query` on, with what its
    /// observer was told of them (`told`, in the call's numbers).
    fn add(&mut self, first_query: usize, lists: Vec<Arc<Vec<PairwiseHit>>>, told: JoinedRecords) {
        let query = u32::try_from(first_query).expect("a query index fits q_idx");
        let subject = self.subjects.as_ref().map_or(0, Vec::len);
        let subject = u32::try_from(subject).expect("a subject index fits s_idx");
        for list in lists {
            let list = Arc::try_unwrap(list).unwrap_or_else(|shared| shared.as_ref().clone());
            let hits = self.hits.get_or_insert_default();
            hits.extend(list.into_iter().map(|mut record| {
                record.hit.q_idx += query;
                record.hit.s_idx += subject;
                record
            }));
        }
        self.found.extend(told.found.into_iter().map(|mut found| {
            found.pair.0 += query;
            found.pair.1 += subject;
            found
        }));
        if let Some(scores) = told.scores {
            let all = self.scores.get_or_insert_default();
            all.extend(scores.into_iter().map(|mut scores| {
                scores.q_idx += query;
                scores.s_idx += subject;
                scores
            }));
        }
        if let Some(subjects) = told.subjects {
            (self.subjects.get_or_insert_default()).extend(subjects);
        }
        if let Some(occurrences) = told.occurrences {
            (self.occurrences.get_or_insert_default()).extend(occurrences);
        }
    }

    /// Hands the records over to the receivers of `outputs`, in the order of one search's.
    pub(crate) fn hand_over(self, outputs: &mut ReportOutputs<'_>) {
        let mut observer = outputs.observer.as_deref_mut();
        if let Some(observer) = observer.as_deref_mut() {
            if let Some(occurrences) = self.occurrences {
                observer.phi_occurrences(occurrences);
            }
            if let Some(subjects) = self.subjects {
                observer.database_subjects(subjects);
            }
        }
        if let (Some(sink), Some(hits)) = (outputs.hits.as_mut(), self.hits) {
            sink(Arc::new(hits));
        }
        if let Some(observer) = observer {
            if !self.found.is_empty() {
                observer.found_subjects(self.found);
            }
            if let Some(scores) = self.scores {
                observer.subject_scores(scores);
            }
        }
    }
}

/// The caller's observer of one call of a search (`JoinedRecords::call`), which numbers the
/// queries from `first_query` and the HSPs from `first_hsp`; what the call tells of its hit list is
/// kept in `told`, in the call's numbers.
struct CallObserver<'a> {
    inner: &'a mut (dyn FormatObserver + Send),
    first_query: usize,
    first_hsp: HspIndex,
    told: JoinedRecords,
}

impl FormatObserver for CallObserver<'_> {
    fn hsp_begin(&mut self, format: usize, hsp: HspIndex) {
        self.inner.hsp_begin(format, self.first_hsp + hsp);
    }

    fn hsp_end(&mut self, format: usize, hsp: HspIndex) {
        self.inner.hsp_end(format, self.first_hsp + hsp);
    }

    fn subject_begin(&mut self, format: usize, first_hsp: HspIndex) {
        self.inner.subject_begin(format, self.first_hsp + first_hsp);
    }

    fn subject_end(&mut self, format: usize, first_hsp: HspIndex) {
        self.inner.subject_end(format, self.first_hsp + first_hsp);
    }

    fn query_stats(&mut self, q_idx: usize, stats: XmlStats) {
        self.inner.query_stats(self.first_query + q_idx, stats);
    }

    fn queries_begin(&mut self) {
        self.inner.queries_begin();
    }

    fn batch_extensions(&mut self, extensions: i32) {
        self.inner.batch_extensions(extensions);
    }

    fn database_subjects(&mut self, subjects: Vec<ReportedSubject>) {
        self.told.subjects = Some(subjects);
    }

    fn found_subjects(&mut self, subjects: Vec<FoundSubject>) {
        self.told.found = subjects;
    }

    fn wants_subject_scores(&self) -> bool {
        self.inner.wants_subject_scores()
    }

    fn subject_scores(&mut self, scores: Vec<SubjectScores>) {
        self.told.scores = Some(scores);
    }

    fn pssm_query(&mut self, query: &FastaRecord) {
        self.inner.pssm_query(query);
    }

    fn round_begin(&mut self, query: usize, round: u32) {
        self.inner.round_begin(self.first_query + query, round);
    }

    fn rounds_converged(&mut self, query: usize) {
        self.inner.rounds_converged(self.first_query + query);
    }

    fn phi_occurrences(&mut self, occurrences: Vec<u32>) {
        self.told.occurrences = Some(occurrences);
    }
}
