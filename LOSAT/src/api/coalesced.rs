//! Explicit submission queue for the BLASTP database experiment.
//! Each submitted record gets its own regular format-6 outcome. The queue
//! uses the engine's existing multi-query lookup and its database scan.
//! Search options and the database are fixed for the lifetime of the queue.

use super::{run_collect, FastaRecord, Inputs, Outcome, Program, Report, Search};

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411-1411
// The formatter writes query results in input order. The per-call ownership
// of those bytes is a library concern. Use the formatter's ranges, including
// the final newline, so splitting does not parse or reformat any scores.
/// Split one standard tabular outcome by input position. Empty queries retain
/// their result slots. Batch diagnostics are attached once to the first slot
/// for aggregate comparisons only. The queue retries diagnostics separately.
pub fn split_tabular(mut outcome: Outcome, count: usize) -> Result<Vec<Outcome>, String> {
    if count == 0
        || outcome.reports.len() != 1
        || outcome.query_stats.len() != count
        || outcome.rounds.len() != count
    {
        return Err("unexpected number of reports or query records".into());
    }
    let report = outcome.reports.pop().unwrap();
    if report.outfmt != "6"
        || report.spans.len() != outcome.hsps.len()
        || report.subject_headings.len() != outcome.hsps.len()
        || report.subject_headings.iter().any(Option::is_some)
    {
        return Err("expected one standard tabular report".into());
    }
    let mut results = Vec::with_capacity(count);
    for (stats, rounds) in outcome.query_stats.into_iter().zip(outcome.rounds) {
        results.push(Outcome {
            reports: vec![Report {
                outfmt: report.outfmt.clone(),
                bytes: Vec::new(),
                spans: Vec::new(),
                subject_headings: Vec::new(),
            }],
            hsps: Vec::new(),
            query_stats: vec![stats],
            rounds: vec![rounds],
            diagnostics: Vec::new(),
        });
    }
    results[0].diagnostics = outcome.diagnostics;
    let mut offset = 0;
    let mut previous = 0;
    for (index, mut hsp) in outcome.hsps.into_iter().enumerate() {
        if hsp.index != index || hsp.q_idx < previous || hsp.q_idx >= count {
            return Err("unexpected HSP order".into());
        }
        previous = hsp.q_idx;
        let slot = &mut results[previous];
        let dst = &mut slot.reports[0];
        let span = report.spans[index].as_ref().ok_or("missing tabular row")?;
        if span.start != offset || span.end <= offset || span.end > report.bytes.len() {
            return Err("noncontiguous tabular row".into());
        }
        let start = dst.bytes.len();
        dst.bytes.extend_from_slice(&report.bytes[span.clone()]);
        dst.spans.push(Some(start..dst.bytes.len()));
        dst.subject_headings.push(None);
        offset = span.end;
        // The database OID, query-local rank, score and identifiers stay intact.
        hsp.q_idx = 0;
        hsp.index = slot.hsps.len();
        slot.hsps.push(hsp);
    }
    if offset != report.bytes.len() {
        return Err("unassigned tabular bytes".into());
    }
    Ok(results)
}

// No NCBI counterpart: this is a client-side queue of separate submissions.
/// Experimental, caller-flushed queue of requests sharing a search and DB.
/// The caller bounds queue size. Records are copied on submission.
pub struct Coalesced<'a> {
    search: &'a Search,
    db: &'a str,
    queries: Vec<FastaRecord>,
}

impl<'a> Coalesced<'a> {
    /// Start an empty group of requests for a stable DB.
    pub fn new(search: &'a Search, db: &'a str) -> Self {
        Self {
            search,
            db,
            queries: Vec::new(),
        }
    }

    /// Queue one request. No query runs before the caller flushes the group.
    pub fn submit(&mut self, query: &FastaRecord) {
        self.queries.push(query.clone());
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
    // Limit grouping to ordinary, named BLASTP inputs. Avoid changing id scope
    // or retrying options that have file side effects. Never split a warning
    // stream between callers by guessing where a message came from.
    fn eligible(&self) -> bool {
        self.search.program() == Program::Blastp
            && !self.search.dry_run()
            && self.search.argv().iter().all(|arg| {
                !matches!(
                    arg.trim_start_matches('-').split('=').next(),
                    Some("parse_deflines" | "query_loc" | "logfile" | "conffile")
                )
            })
            && self.queries.iter().all(|q| {
                !q.title().is_empty()
                    && q.warnings.is_empty()
                    && !q.seq().is_empty()
                    && q.seq().iter().any(|&x| !matches!(x, b'X' | b'x'))
            })
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
    /// Return one outcome per submission, in order, and the number of requests
    /// run separately as a fallback. A singleton needs only one ordinary call.
    /// A failed individual request fails the flush with its diagnostic.
    pub fn flush(self) -> Result<(Vec<Outcome>, usize), String> {
        let n = self.queries.len();
        if n > 1 && self.eligible() {
            let inputs = Inputs::database(&self.queries, self.db);
            if let Ok(combined) = run_collect(self.search, inputs, &["6"]) {
                if combined.diagnostics.is_empty() {
                    if let Ok(parts) = split_tabular(combined, n) {
                        return Ok((parts, 0));
                    }
                }
            }
        }
        let mut results = Vec::with_capacity(n);
        for query in &self.queries {
            let inputs = Inputs::database(std::slice::from_ref(query), self.db);
            let outcome = run_collect(self.search, inputs, &["6"]).map_err(|e| e.to_string())?;
            results.push(outcome);
        }
        Ok((results, if n > 1 { n } else { 0 }))
    }
}
