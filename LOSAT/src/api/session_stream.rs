//! Independent BLASTP requests against one immutable local database, format 6.
//! This client-side scheduler adds no search or scoring options. The consumer
//! owns the existing session. Submissions from other threads use a rendezvous.
//! There is no unbounded staging queue in front of the current group.
use super::{Error, FastaRecord, Outcome, Program, SearchSession};
use crate::api::Report;
use std::sync::mpsc::{sync_channel, Receiver, RecvTimeoutError, SyncSender};
use std::time::{Duration, Instant};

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

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:215-219
// Limits apply to each input slice submitted to the existing BLASTP path.
// The waiting policy is local to the client, not a BLAST parameter.
#[derive(Clone, Copy, Debug)]
pub struct Caps {
    pub queries: usize,
    pub residues: usize,
    /// Maximum intentional accumulation time after the first admission.
    /// Zero disables waiting. No bound on execution time or OS scheduling.
    pub wait: Duration,
}

struct Offer {
    q: FastaRecord,
    ack: SyncSender<()>,
}

/// An acknowledged submission has entered the current group. Time blocked on
/// the producer (including previous searches) is separate from the group clock.
#[derive(Clone)]
pub struct Submitter {
    tx: SyncSender<Offer>,
    residues: usize,
}

/// Pass to serve on the session thread. Drop all submitters to flush and stop.
pub struct Inbox {
    caps: Caps,
    rx: Receiver<Offer>,
}

/// Reject empty limits without starting a worker.
pub fn channel(caps: Caps) -> Result<(Submitter, Inbox), Error> {
    if caps.queries == 0 || caps.residues == 0 {
        return Err(Error::Argv(b"positive queue limits required".to_vec()));
    }
    let (tx, rx) = sync_channel(0);
    Ok((Submitter { tx, residues: caps.residues }, Inbox { caps, rx }))
}

impl Submitter {
    /// Never split a single record across searches. Oversize input is an error.
    pub fn submit(&self, q: FastaRecord) -> Result<(), Error> {
        if q.seq().len() > self.residues {
            return Err(Error::Argv(b"query exceeds the residue limit".to_vec()));
        }
        let (ack, accepted) = sync_channel(1);
        let closed = || Error::Search(b"BLASTP session closed".to_vec());
        self.tx.send(Offer { q, ack }).map_err(|_| closed())?;
        accepted.recv().map_err(|_| closed())
    }
}

/// Observed limits and reasons for dispatch, independent of engine subdivision.
#[derive(Default, Debug)]
pub struct Counts {
    pub groups: usize,
    pub by_count: usize,
    pub by_letters: usize,
    pub by_timer: usize,
    pub by_end: usize,
    pub by_guard: usize,
    pub peak_queries: usize,
    pub peak_letters: usize,
    pub max_age: Duration,
    pub max_late: Duration,
    pub retries: usize,
}

fn ordinary(q: &FastaRecord) -> bool {
    !q.title().is_empty() && q.warnings.is_empty()
        && q.seq().iter().any(|&x| !matches!(x, b'X' | b'x'))
}

impl SearchSession<'_> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411-1411
    /// Consume a bounded stream, returning one local outcome per admitted query.
    /// Use one producer thread or more and a non-reentrant ordered sink. Fatal
    /// search or sink errors close the inbox. Pending producers then see EOF.
    pub fn serve(
        &mut self,
        inbox: Inbox,
        mut sink: impl FnMut(usize, Outcome) -> Result<(), Error>,
    ) -> Result<Counts, Error> {
        if self.search.program() != Program::Blastp || self.search.dry_run()
            || self.pattern.is_some() || self.search.argv().iter().any(|v| {
                matches!(v.trim_start_matches('-').split('=').next(),
                    Some("parse_deflines" | "query_loc" | "logfile" | "conffile"))
            })
        {
            return Err(Error::Argv(b"ordinary BLASTP database searches only".to_vec()));
        }
        let Inbox { caps, rx } = inbox;
        let limit = caps.queries.min(self.limits.max_queries);
        let mut stats = Counts::default();
        let mut group = Vec::new();
        let mut pending: Option<Offer> = None;
        let mut index = self.schedule().queries;
        loop {
            let Some(first) = pending.take().or_else(|| rx.recv().ok()) else { break };
            let mut letters = first.q.seq().len();
            let mut cost = super::estimate(Program::Blastp, letters, self.output_per_query);
            let can_join = ordinary(&first.q);
            group.push(first.q);
            let start = Instant::now();
            let _ = first.ack.send(());
            loop {
                if !can_join { stats.by_guard += 1; break; }
                if group.len() == limit { stats.by_count += 1; break; }
                if letters == caps.residues { stats.by_letters += 1; break; }
                let left = caps.wait.saturating_sub(start.elapsed());
                if left.is_zero() { stats.by_timer += 1; break; }
                let offer = match rx.recv_timeout(left) {
                    Ok(item) => item,
                    Err(RecvTimeoutError::Timeout) => { stats.by_timer += 1; break; }
                    Err(RecvTimeoutError::Disconnected) => { stats.by_end += 1; break; }
                };
                let n = offer.q.seq().len();
                let add = super::estimate(Program::Blastp, n, self.output_per_query);
                if start.elapsed() >= caps.wait {
                    stats.by_timer += 1;
                } else if n > caps.residues - letters {
                    stats.by_letters += 1;
                } else if !ordinary(&offer.q) || add > self.limits.estimated_bytes.saturating_sub(cost) {
                    stats.by_guard += 1;
                } else {
                    letters += n;
                    cost = cost.saturating_add(add);
                    group.push(offer.q);
                    let _ = offer.ack.send(());
                    continue;
                }
                // Not admitted until the next group's clock starts.
                pending = Some(offer);
                break;
            }
            let age = start.elapsed();
            stats.max_age = stats.max_age.max(age);
            stats.max_late = stats.max_late.max(age.saturating_sub(caps.wait));
            stats.groups += 1;
            stats.peak_queries = stats.peak_queries.max(group.len());
            stats.peak_letters = stats.peak_letters.max(letters);
            let n = group.len();
            let mut emit = |out: Outcome| {
                let r = sink(index, out);
                index += 1;
                r
            };
            if n == 1 {
                emit(self.run_request(&group, &["6"])?)?;
            } else {
                let before = self.schedule;
                let split = self.run_request(&group, &["6"]).ok()
                    .filter(|out| out.diagnostics.is_empty())
                    .and_then(|out| split_tabular(out, n).ok());
                if let Some(parts) = split {
                    for part in parts { emit(part)?; }
                } else {
                    // A failed split has delivered nothing. Re-run separately
                    // to assign warnings and failures to the correct input.
                    self.schedule = before;
                    stats.retries += n;
                    for one in group.chunks(1) {
                        emit(self.run_request(one, &["6"])?)?;
                    }
                }
            }
            group.clear();
        }
        Ok(stats)
    }
}
