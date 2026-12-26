//! Experimental caller-side batching of independent standard BLASTP requests.
//! Supply immutable database metadata. The process budget is soft. This never
//! changes an engine option or truncates a search. Use an isolated process
//! for independent telemetry and hard limits.
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:215-219,257-288
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:65-81
// Only smoothing observed work is shared with the nucleotide mixer.
// The policy, queue and telemetry are LOSAT experiments.
use super::{
    stream::{split_tabular, Caps, Counts},
    Error, FastaRecord, Outcome, Program, SearchSession,
};
use std::{
    collections::VecDeque,
    sync::{
        atomic::{AtomicU64, Ordering::Relaxed},
        Arc, Condvar, Mutex,
    },
    time::{Duration, Instant},
};

static WORK: [AtomicU64; 6] = [const { AtomicU64::new(0) }; 6];
pub(crate) fn record(scan: u64, saved: u64, ungapped: u64, gapped: u64, lookup: u64, trace: u64) {
    for (slot, value) in WORK
        .iter()
        .zip([scan, saved, ungapped, gapped, lookup, trace])
    {
        if value != 0 {
            slot.fetch_add(value, Relaxed);
        }
    }
}
/// Preliminary wall ns, saved initial hits, ungapped attempts, preliminary
/// gapped calls, foreground lookup setup ns and final hit processing ns.
pub fn work() -> [u64; 6] {
    std::array::from_fn(|i| WORK[i].load(Relaxed))
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Policy {
    Static,
    Feedback,
    Hybrid,
}

#[derive(Clone, Copy, Debug)]
pub struct Config {
    pub policy: Policy,
    pub caps: Caps,
    pub budget: usize,
    pub db_letters: u64,
    pub db_records: u64,
    /// Optional input hints. Zero means unknown, never a limit.
    pub queries: usize,
    pub letters: usize,
    pub slots: usize,
    /// Optional observer of peak live requested bytes since last call.
    pub heap_window: Option<fn() -> usize>,
}

#[derive(Debug, Default)]
pub struct Observation {
    pub group: usize,
    pub n: usize,
    pub aa: usize,
    pub target: usize,
    pub estimated: usize,
    pub rss: usize,
    pub anon: usize,
    pub file: usize,
    pub heap: usize,
    pub hsps: usize,
    pub output: usize,
    pub work: [u64; 6],
    pub elapsed: Duration,
    pub oldest: Duration,
    pub stage: usize,
    pub predicted_per_q: usize,
}
struct State {
    pending: VecDeque<(Instant, FastaRecord, usize)>,
    bytes: usize,
    aa: usize,
    senders: usize,
    closed: bool,
    peak: usize,
}
struct Shared {
    state: Mutex<State>,
    cv: Condvar,
    cfg: Config,
}
pub struct Sender(Arc<Shared>);
pub struct Inbox(Arc<Shared>);
#[derive(Clone)]
pub struct Cancel(Arc<Shared>);

fn bad(s: &str) -> Error {
    Error::Argv(s.as_bytes().to_vec())
}
fn closed() -> Error {
    Error::Search(b"adaptive session cancelled or closed".to_vec())
}
impl Shared {
    fn close(&self) {
        let mut s = self.state.lock().unwrap();
        s.closed = true;
        s.pending.clear();
        self.cv.notify_all();
    }
}
impl Drop for Inbox {
    fn drop(&mut self) {
        self.0.close();
    }
}
impl Cancel {
    pub fn cancel(&self) {
        self.0.close();
    }
}
impl Clone for Sender {
    fn clone(&self) -> Self {
        self.0.state.lock().unwrap().senders += 1;
        Self(self.0.clone())
    }
}
impl Drop for Sender {
    fn drop(&mut self) {
        let mut s = self.0.state.lock().unwrap();
        s.senders -= 1;
        if s.senders == 0 {
            self.0.cv.notify_all();
        }
    }
}
impl Sender {
    /// Blocks until capacity is available. Timestamp marks queue insertion.
    /// Concurrent producers are ordered by successful insertion.
    pub fn submit(&self, q: FastaRecord) -> Result<Instant, Error> {
        let shared = &*self.0;
        let c = shared.cfg;
        let aa = q.seq().len();
        let weight = q
            .sequence
            .capacity()
            .saturating_add(q.title.capacity())
            .saturating_add(q.local_id.capacity())
            .saturating_add(q.warnings.capacity())
            .saturating_add(256)
            .saturating_add(q.source.as_ref().map_or(0, |src| {
                src.defline
                    .capacity()
                    .saturating_add(64)
                    .saturating_add(src.uncut_letters().map_or(0, |v| v.len()))
                    .saturating_add(src.own_runs().map_or(0, std::mem::size_of_val))
            }));
        if aa > c.caps.residues || weight > c.budget / 16 {
            return Err(bad("record exceeds staging limits"));
        }
        let mut s = shared.state.lock().unwrap();
        while !s.closed
            && (s.pending.len() >= c.slots
                || weight > c.budget / 16 - s.bytes
                || aa > c.caps.residues - s.aa)
        {
            s = shared.cv.wait(s).unwrap();
        }
        if s.closed {
            return Err(closed());
        }
        let at = Instant::now();
        s.pending.push_back((at, q, weight));
        s.aa += aa;
        s.bytes += weight;
        s.peak = s.peak.max(s.pending.len());
        shared.cv.notify_all();
        Ok(at)
    }
}
pub fn channel(cfg: Config) -> Result<(Sender, Inbox, Cancel), Error> {
    if cfg.slots == 0 || cfg.caps.queries == 0 || cfg.caps.residues == 0 || cfg.budget == 0 {
        return Err(bad("positive queue limits and budget required"));
    }
    let shared = Arc::new(Shared {
        state: Mutex::new(State {
            pending: VecDeque::new(),
            bytes: 0,
            aa: 0,
            senders: 1,
            closed: false,
            peak: 0,
        }),
        cv: Condvar::new(),
        cfg,
    });
    Ok((
        Sender(shared.clone()),
        Inbox(shared.clone()),
        Cancel(shared),
    ))
}

const M: usize = 1 << 20;
fn resident() -> [usize; 3] {
    let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    ["VmRSS:", "RssAnon:", "RssFile:"].map(|k| {
        status
            .lines()
            .find_map(|l| l.strip_prefix(k))
            .and_then(|v| v.split_whitespace().next()?.parse::<usize>().ok())
            .unwrap_or(0)
            * 1024
    })
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:65-81
// The coefficients are priors from the bounded-session pilot, not BLAST settings.
struct Control {
    target: usize,
    initial: usize,
    extra: f64,
    load: f64,
    base: usize,
}
impl Control {
    fn new(c: Config, threads: usize, rss: usize) -> Self {
        let db = (c.db_letters as f64 + 32.0 * c.db_records as f64) / 1e6;
        let mean = if c.queries == 0 || c.letters == 0 {
            30.0
        } else {
            c.letters as f64 / c.queries as f64
        };
        let base = (22 * M + threads.min(4096) * 2 * M).max(rss.saturating_add(8 * M));
        let mut initial = if c.policy == Policy::Feedback {
            96
        } else {
            ((80.0 + 8.0 * db)
                * (30.0 / mean.max(30.0)).sqrt()
                * (threads.max(1) as f64 / 4.0).powf(0.25)) as usize
        }
        .clamp(1, c.caps.queries);
        if c.policy != Policy::Feedback && c.queries > 0 {
            initial = c.queries.div_ceil(c.queries.div_ceil(initial));
        }
        Self {
            target: initial,
            initial,
            extra: 0.,
            load: 0.,
            base,
        }
    }
    fn estimate(&self, n: usize, aa: usize, staged: usize) -> usize {
        self.base
            .saturating_add(n.saturating_mul(16 * 1024 + self.extra as usize))
            .saturating_add(aa.saturating_mul(1024))
            .saturating_add(staged)
    }
    fn update(&mut self, c: Config, o: &Observation) {
        if c.policy == Policy::Static {
            return;
        }
        let n = o.n as f64;
        let [scan, saved, ungapped, gapped, _, _] = o.work;
        let frac = (scan as f64 / o.elapsed.as_nanos().max(1) as f64).min(1.);
        let density = (o.hsps as f64 / (48. * n))
            .max(o.output as f64 / (4096. * n))
            .max(gapped as f64 / (1500. * n))
            .max(saved as f64 / (2500. * n))
            .max(ungapped as f64 / (300000. * n));
        self.load = 0.7 * self.load + 0.3 * density;
        let peak = o.heap.saturating_add(o.file).max(o.rss);
        let unexplained = peak.saturating_sub(self.base + o.aa * 1024 + o.n * 16384) as f64 / n;
        let next = (o.output as f64 * 2.0 + o.hsps as f64 * 1024.0) / n;
        self.extra = next
            .max(unexplained)
            .max(0.7 * self.extra)
            .min(c.budget as f64 / 2.0);
        let pressure = peak as f64 / c.budget as f64;
        let ceiling = if c.policy == Policy::Hybrid {
            self.initial.saturating_mul(2)
        } else {
            c.caps.queries
        };
        if pressure > 0.87 || density > 1.0 || self.load > 1.0 {
            let safe = (c.budget.saturating_sub(self.base) as f64
                / (16384. + self.extra + o.aa as f64 * 1024. / n)) as usize;
            let floor = if pressure > 0.87 { 1 } else { 16.min(safe) };
            self.target = (self.target.min(o.n) / 2)
                .max(floor)
                .min(safe)
                .max(1)
                .min(c.caps.queries);
        } else if pressure < 0.76 && self.load < 0.7 && o.n >= self.target {
            let add = if frac > 0.5 { 64 } else { 16 };
            self.target = self
                .target
                .saturating_add(add)
                .min(ceiling)
                .min(c.caps.queries);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
// Join clean inputs only. A warning or an unsplittable outcome is retried
// before delivery. A pending query never moves past an earlier request.
impl SearchSession<'_> {
    pub fn serve_adaptive(
        &mut self,
        inbox: Inbox,
        mut sink: impl FnMut(usize, Outcome) -> Result<(), Error>,
        mut observe: impl FnMut(&Observation) -> Result<(), Error>,
    ) -> Result<Counts, Error> {
        if self.search.program() != Program::Blastp
            || self.search.dry_run()
            || self.pattern.is_some()
            || self.search.argv().iter().any(|v| {
                matches!(
                    v.trim_start_matches('-').split('=').next(),
                    Some("parse_deflines" | "query_loc" | "logfile" | "conffile")
                )
            })
        {
            return Err(bad("adaptive queue supports ordinary BLASTP only"));
        }
        let sh = &*inbox.0;
        let mut c = sh.cfg;
        c.caps.queries = c.caps.queries.min(self.limits.max_queries);
        if c.budget > self.limits.estimated_bytes {
            return Err(bad("queue exceeds session budget"));
        }
        let threads = super::super::run::num_threads(&self.search.any_subject());
        let mut ctl = Control::new(c, threads, resident()[0]);
        if c.budget <= ctl.base {
            return Err(bad("budget below session working-set estimate"));
        }
        let mut stats = Counts::default();
        let mut group = Vec::new();
        let mut index = self.schedule.queries;
        loop {
            let mut o = Observation {
                group: stats.groups,
                target: ctl.target,
                ..Default::default()
            };
            let mut first = None;
            let mut stage = 0usize;
            let mut s = sh.state.lock().unwrap();
            loop {
                if s.closed {
                    return Err(closed());
                }
                if group.len() >= ctl.target {
                    stats.by_count += 1;
                    break;
                }
                if o.aa >= c.caps.residues {
                    stats.by_letters += 1;
                    break;
                }
                let left = first.map(|t: Instant| c.caps.wait.saturating_sub(t.elapsed()));
                if let Some((at, q, weight)) = s.pending.front() {
                    // Already queued inputs require no extra accumulation time.
                    // Never admit a record arriving after the first deadline.
                    if first.is_some_and(|t| at.duration_since(t) >= c.caps.wait) {
                        stats.by_timer += 1;
                        break;
                    }
                    let clean = !q.title().is_empty()
                        && q.warnings.is_empty()
                        && q.seq().iter().any(|&x| !matches!(x, b'X' | b'x'));
                    if !clean && !group.is_empty() {
                        stats.by_guard += 1;
                        break;
                    }
                    let aa = q.seq().len();
                    if aa > c.caps.residues - o.aa {
                        stats.by_letters += 1;
                        break;
                    }
                    let estimate =
                        ctl.estimate(group.len() + 1, o.aa + aa, stage.saturating_add(*weight));
                    if estimate > c.budget - c.budget / 16 {
                        if group.is_empty() {
                            return Err(bad("estimated singleton exceeds soft budget"));
                        }
                        stats.by_guard += 1;
                        break;
                    }
                    o.estimated = estimate;
                    let (accepted, q, w) = s.pending.pop_front().unwrap();
                    first.get_or_insert(accepted);
                    stage += w;
                    s.bytes -= w;
                    s.aa -= aa;
                    o.aa += aa;
                    group.push(q);
                    sh.cv.notify_all();
                    if !clean {
                        stats.by_guard += 1;
                        break;
                    }
                } else if s.senders == 0 {
                    if group.is_empty() {
                        return Ok(stats);
                    }
                    stats.by_end += 1;
                    break;
                } else if let Some(dt) = left {
                    if dt.is_zero() {
                        stats.by_timer += 1;
                        break;
                    }
                    s = sh.cv.wait_timeout(s, dt).unwrap().0;
                } else {
                    s = sh.cv.wait(s).unwrap();
                }
            }
            o.stage = s.peak;
            drop(s);
            o.oldest = first.unwrap().elapsed();
            o.n = group.len();
            stats.max_age = stats.max_age.max(o.oldest);
            stats.max_late = stats.max_late.max(o.oldest.saturating_sub(c.caps.wait));
            stats.peak_queries = stats.peak_queries.max(o.n);
            stats.peak_letters = stats.peak_letters.max(o.aa);
            stats.groups += 1;
            let before = self.schedule;
            let initial = work();
            if let Some(f) = c.heap_window {
                f();
            }
            let t = Instant::now();
            let mut emit = |out: Outcome| {
                if sh.state.lock().unwrap().closed {
                    return Err(closed());
                }
                o.hsps += out.hsps.len();
                o.output += out.reports[0].bytes.len();
                sink(index, out)?;
                index += 1;
                Ok(())
            };
            if o.n == 1 {
                emit(self.run_request(&group, &["6"])?)?;
            } else if let Some(parts) = self
                .run_request(&group, &["6"])
                .ok()
                .filter(|v| v.diagnostics.is_empty())
                .and_then(|v| split_tabular(v, o.n).ok())
            {
                for v in parts {
                    emit(v)?;
                }
            } else {
                self.schedule = before;
                stats.retries += o.n;
                for q in group.chunks(1) {
                    emit(self.run_request(q, &["6"])?)?;
                }
            }
            o.elapsed = t.elapsed();
            let end = work();
            o.work = std::array::from_fn(|i| end[i].wrapping_sub(initial[i]));
            [o.rss, o.anon, o.file] = resident();
            o.heap = c.heap_window.map_or(0, |f| f());
            ctl.update(c, &o);
            o.predicted_per_q = ctl.extra as usize;
            observe(&o)?;
            group.clear();
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:215-219
#[cfg(test)]
mod tests {
    use super::*;
    fn cfg() -> Config {
        Config {
            policy: Policy::Hybrid,
            caps: Caps {
                queries: 128,
                residues: 600,
                wait: Duration::from_millis(5),
            },
            budget: 64 * M,
            db_letters: 10000000,
            db_records: 33000,
            queries: 0,
            letters: 0,
            slots: 1,
            heap_window: None,
        }
    }
    fn q() -> FastaRecord {
        FastaRecord::new("q", b"q", b"ARWRCDEYALHMVKGN")
    }
    #[test]
    fn stage_limit_and_cancel() {
        let (tx, _rx, cancel) = channel(cfg()).unwrap();
        assert!(tx
            .submit(FastaRecord::new("q", b"title", &[b'A'; 601]))
            .is_err());
        tx.submit(q()).unwrap();
        let h = std::thread::spawn(move || tx.submit(q()));
        cancel.cancel();
        assert!(h.join().unwrap().is_err());
        assert!(channel(Config { slots: 0, ..cfg() }).is_err());
    }
    #[test]
    fn pressure_and_density_reduce_work() {
        let mut ctl = Control::new(cfg(), 4, 0);
        let n = ctl.target;
        ctl.update(
            cfg(),
            &Observation {
                n,
                aa: n * 30,
                hsps: n * 100,
                ..Default::default()
            },
        );
        assert!(ctl.target < n);
        assert!(ctl.estimate(2, 300, 0) > ctl.estimate(2, 30, 0));
    }
    #[test]
    fn too_small_before_db_access() {
        let s = crate::api::validate(Program::Blastp, &[]).unwrap();
        let (tx, rx, _) = channel(Config { budget: M, ..cfg() }).unwrap();
        tx.submit(q()).unwrap();
        drop(tx);
        let r = super::super::with_search_session(
            &s,
            "unused",
            None,
            super::super::Limits {
                max_queries: 2,
                estimated_bytes: M,
            },
            |sess| sess.serve_adaptive(rx, |_, _| unreachable!(), |_| unreachable!()),
        );
        assert!(matches!(r, Err(Error::Argv(_))));
    }
    #[test]
    fn singleton_formats_and_sink_failure() {
        let s = crate::api::validate(Program::Blastp, &[]).unwrap();
        let db = "tests/db_search/delta/dbs";
        let fasta = std::fs::read("tests/db_search/delta/q_dbfirst.faa").unwrap();
        let input = crate::api::read_inputs(&s, &fasta, &[]).unwrap().0;
        let q = &input[..1];
        let limits = super::super::Limits {
            max_queries: 16,
            // The full debug test host shares its RSS with thousands of other
            // tests. Exercise delivery here, independently of the admission
            // error checked by too_small_before_db_access.
            estimated_bytes: usize::MAX,
        };
        super::super::with_search_session(&s, db, None, limits, |sess| {
            for fmt in ["0", "7", "6 qseqid sseqid qseq sseq evalue score"] {
                let reference =
                    crate::api::run_collect(&s, crate::api::Inputs::database(q, db), &[fmt])?;
                assert_eq!(reference, sess.run_request(q, &[fmt])?);
            }
            let (tx, rx, _) = channel(Config {
                slots: 8,
                budget: resident()[0].saturating_add(256 * M),
                caps: Caps {
                    residues: 36000,
                    ..cfg().caps
                },
                ..cfg()
            })?;
            for _ in 0..3 {
                tx.submit(q[0].clone())?;
            }
            drop(tx);
            let mut seen = 0;
            let r = sess.serve_adaptive(
                rx,
                |_, _| {
                    seen += 1;
                    Err(Error::Search(b"test sink stopped".to_vec()))
                },
                |_| Ok(()),
            );
            assert!(
                matches!(&r, Err(Error::Search(msg)) if msg == b"test sink stopped"),
                "expected the sink error, got {r:?}"
            );
            assert_eq!(seen, 1);
            Ok(())
        })
        .unwrap();
    }
}
