//! Linux benchmark driver. All paths use the same System allocator and sink.
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
use anyhow::{ensure, Result};
use losat::api::{
    read_inputs, run_collect,
    session::{
        adaptive::{self, Config, Policy},
        counters,
        stream::{channel, Caps, Counts},
        with_search_session, Limits,
    },
    validate, Error, FastaRecord, Inputs, Outcome, Program,
};
use std::{
    alloc::{GlobalAlloc, Layout, System},
    fs::File,
    io::{BufRead, BufReader, BufWriter, Write},
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
    time::{Duration, Instant},
};

struct Meter;
static LIVE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);
static WINDOW: AtomicUsize = AtomicUsize::new(0);
static TOTAL: AtomicUsize = AtomicUsize::new(0);
fn add(n: usize) {
    let v = LIVE.fetch_add(n, Relaxed) + n;
    TOTAL.fetch_add(n, Relaxed);
    if v > PEAK.load(Relaxed) {
        PEAK.fetch_max(v, Relaxed);
    }
    if v > WINDOW.load(Relaxed) {
        WINDOW.fetch_max(v, Relaxed);
    }
}
fn interval() -> usize {
    WINDOW.swap(LIVE.load(Relaxed), Relaxed)
}
// SAFETY: ptr and Layout are passed through unchanged to System. The only
// extra operations are nonallocating counters. Failed realloc keeps the old size.
unsafe impl GlobalAlloc for Meter {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc(l) };
        if !p.is_null() {
            add(l.size());
        }
        p
    }
    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc_zeroed(l) };
        if !p.is_null() {
            add(l.size());
        }
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        LIVE.fetch_sub(l.size(), Relaxed);
        unsafe { System.dealloc(p, l) }
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
        let out = unsafe { System.realloc(p, l, n) };
        if !out.is_null() {
            LIVE.fetch_sub(l.size(), Relaxed);
            add(n);
        }
        out
    }
}
#[global_allocator]
static ALLOC: Meter = Meter;
fn err(e: std::io::Error) -> Error {
    Error::Search(e.to_string().into_bytes())
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let mode = a[1].as_str();
    let db = a[2].as_str();
    let mut args = vec!["-num_threads", a[5].as_str()];
    if a[12] != "0" {
        args.extend(["-max_target_seqs", a[12].as_str()]);
    }
    let s = validate(Program::Blastp, &args)?;
    let records = if mode == "S" {
        Vec::new()
    } else {
        read_inputs(&s, &std::fs::read(&a[3])?, &[])?.0
    };
    let budget = a[9].parse::<usize>()? << 20;
    let caps = Caps {
        queries: a[6].parse()?,
        residues: a[7].parse()?,
        wait: Duration::from_millis(a[8].parse()?),
    };
    let writer = |ext: &str| File::create(format!("{}.{ext}", a[4])).map(BufWriter::new);
    let mut send = writer("sent")?;
    let mut recv = writer("received")?;
    let mut groups = writer("groups")?;
    writeln!(groups,"group,n,aa,target,estimated,rss,anon,file,heap,hsps,output,prelim_ns,saved,ungapped,gapped,lookup_ns,trace_ns,elapsed_ns,oldest_ns,peak_slots,extra_per_q")?;
    let mut tsv = writer("tsv")?;
    let mut meta = writer("meta")?;
    let mut diag = writer("diag")?;
    let mut done = 0usize;
    let mut hsps = 0usize;
    let mut io_time = Duration::ZERO;
    let mut first_out = Duration::ZERO;
    let mut blocked = Duration::ZERO;
    let mut max_block = Duration::ZERO;
    let mut stats = Counts::default();
    let before = counters();
    let start = Instant::now();
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411-1411
    // Compare all bytes, plus a per-query debug trace with local offsets. The
    // existing whole batch is never expanded into a second Vec of Outcomes.
    let mut sink = |base: usize, out: Outcome| -> Result<(), Error> {
        let at = Instant::now();
        assert_eq!(base, done);
        if done == 0 {
            first_out = start.elapsed();
        }
        let stamp = at.duration_since(start).as_nanos();
        let report = &out.reports[0];
        assert_eq!(report.outfmt, "6");
        assert_eq!(out.reports.len(), 1);
        assert_eq!(report.spans.len(), out.hsps.len());
        assert_eq!(report.subject_headings.len(), out.hsps.len());
        assert!(report.subject_headings.iter().all(Option::is_none));
        assert_eq!(out.query_stats.len(), out.rounds.len());
        let write = || -> std::io::Result<()> {
            tsv.write_all(&report.bytes)?;
            diag.write_all(&out.diagnostics)?;
            let mut hits = out.hsps.into_iter().enumerate().peekable();
            let mut pos = 0;
            for (i, (info, rounds)) in out.query_stats.into_iter().zip(out.rounds).enumerate() {
                writeln!(recv, "{stamp}")?;
                writeln!(meta, "Q {done} {info:?} {rounds:?}")?;
                let mut local = 0;
                let from = pos;
                while hits.peek().is_some_and(|(_, h)| h.q_idx == i) {
                    let (j, mut h) = hits.next().unwrap();
                    assert_eq!(j, h.index);
                    let span = report.spans[j].as_ref().unwrap();
                    assert_eq!(span.start, pos);
                    assert!(span.end > pos && span.end <= report.bytes.len());
                    h.index = local;
                    h.q_idx = 0;
                    writeln!(
                        meta,
                        "H {} {} {} {} {h:?}",
                        pos - from,
                        span.end - from,
                        h.bit_score.to_bits(),
                        h.e_value.to_bits()
                    )?;
                    pos = span.end;
                    local += 1;
                    hsps += 1;
                }
                done += 1;
            }
            assert!(hits.next().is_none());
            assert_eq!(pos, report.bytes.len());
            Ok(())
        };
        write().map_err(|e| Error::Search(e.to_string().into_bytes()))?;
        io_time += at.elapsed();
        Ok(())
    };
    match mode {
        "batch" | "single" => {
            let step = if mode == "batch" { records.len() } else { 1 };
            for (i, chunk) in records.chunks(step).enumerate() {
                let stamp = start.elapsed().as_nanos();
                for _ in chunk {
                    writeln!(send, "{stamp},{stamp},0")?;
                }
                let x = run_collect(&s, Inputs::database(chunk, db), &["6"])?;
                sink(i * step, x)?;
                stats.groups += 1;
            }
        }
        "queue" | "reuse" | "A" | "B" | "C" | "D" | "S" => {
            let limits = Limits {
                max_queries: caps.queries,
                estimated_bytes: if budget == 0 { usize::MAX } else { budget },
            };
            let cfg = Config {
                caps,
                budget,
                policy: match mode {
                    "A" => Policy::Static,
                    "B" => Policy::Feedback,
                    _ => Policy::Hybrid,
                },
                db_letters: a[10].parse()?,
                db_records: a[11].parse()?,
                queries: records.len(),
                letters: records.iter().map(|q| q.seq().len()).sum(),
                slots: if mode == "D" { 1 } else { caps.queries },
                // RSS-targeted mode. Lazy allocations can exceed the resident
                // budget without being touched. Still measure live heap independently.
                heap_window: None,
            };
            with_search_session(&s, db, None, limits, |session| {
                if mode == "reuse" {
                    for (i, q) in records.chunks(1).enumerate() {
                        let t = start.elapsed().as_nanos();
                        writeln!(send, "{t},{t},0").map_err(err)?;
                        sink(i, session.run_request(q, &["6"])?)?;
                        stats.groups += 1;
                    }
                    return Ok(());
                }
                let input = &records;
                let path = &a[3];
                let sender = &mut send;
                std::thread::scope(|scope| -> Result<(), Error> {
                    let (old, new) = if mode == "queue" {
                        (Some(channel(caps)?), None)
                    } else {
                        (None, Some(adaptive::channel(cfg)?))
                    };
                    let (ot, or) = old.map_or((None, None), |(tx, rx)| (Some(tx), Some(rx)));
                    let (nt, nr) = new.map_or((None, None), |(tx, rx, _)| (Some(tx), Some(rx)));
                    let prod = scope.spawn(move || -> Result<_, Error> {
                        let mut total = Duration::ZERO;
                        let mut peak = Duration::ZERO;
                        let mut submit = |q: FastaRecord| -> Result<(), Error> {
                            let t = Instant::now();
                            let accepted = if let Some(tx) = &ot {
                                tx.submit(q)?;
                                Instant::now()
                            } else {
                                nt.as_ref().unwrap().submit(q)?
                            };
                            let dt = t.elapsed();
                            total += dt;
                            peak = peak.max(dt);
                            writeln!(
                                sender,
                                "{},{},{}",
                                t.duration_since(start).as_nanos(),
                                accepted.duration_since(start).as_nanos(),
                                dt.as_nanos()
                            )
                            .map_err(err)
                        };
                        if mode == "S" {
                            // Only the benchmark's validated two-line ASCII FASTA generator.
                            let mut lines = BufReader::new(File::open(path).map_err(err)?).lines();
                            let mut id = 0usize;
                            while let Some(title) = lines.next() {
                                id += 1;
                                let title = title.map_err(err)?;
                                let seq = lines.next().expect("two-line FASTA").map_err(err)?;
                                submit(FastaRecord::new(
                                    format!("Query_{id}"),
                                    title.strip_prefix('>').unwrap().as_bytes(),
                                    seq.as_bytes(),
                                ))?;
                            }
                        } else {
                            for q in input {
                                submit(q.clone())?;
                            }
                        }
                        Ok((total, peak))
                    });
                    stats = if let Some(rx) = or {
                        session.serve(rx, &mut sink)?
                    } else {
                        session.serve_adaptive(nr.unwrap(),&mut sink,|o|{
                            let [p,h,u,g,l,t]=o.work;
                            writeln!(groups,"{},{},{},{},{},{},{},{},{},{},{},{p},{h},{u},{g},{l},{t},{},{},{},{}",
                                o.group,o.n,o.aa,o.target,o.estimated,o.rss,o.anon,o.file,interval(),o.hsps,o.output,
                                o.elapsed.as_nanos(),o.oldest.as_nanos(),o.stage,o.predicted_per_q).map_err(err)
                        })?
                    };
                    (blocked, max_block) = prod.join().expect("sender")?;
                    Ok(())
                })?;
                assert!(stats.peak_queries <= caps.queries && stats.peak_letters <= caps.residues);
                Ok(())
            })?;
        }
        _ => anyhow::bail!("unknown route"),
    }
    let elapsed = start.elapsed();
    let wall = elapsed.saturating_sub(io_time);
    let after = counters();
    let [opens, reuses, blocks, loaded, reads, bytes, pools, walks, _] =
        std::array::from_fn::<_, 9, _>(|i| after[i].wrapping_sub(before[i]));
    if mode != "S" {
        assert_eq!(records.len(), done);
    }
    tsv.flush()?;
    meta.flush()?;
    diag.flush()?;
    let status = std::fs::read_to_string("/proc/self/status")?;
    let rss: u64 = status
        .lines()
        .find_map(|l| l.strip_prefix("VmHWM:"))
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap()
        .parse()?;
    let peak_heap = PEAK.load(Relaxed);
    let total_heap = TOTAL.load(Relaxed);
    let live_heap = LIVE.load(Relaxed);
    send.flush()?;
    recv.flush()?;
    groups.flush()?;
    let mut lat = writer("latency")?;
    writeln!(lat, "submit_ns,accepted_ns,block_ns,return_ns,latency_ns")?;
    let reader = |ext: &str| File::open(format!("{}.{ext}", a[4])).map(BufReader::new);
    let mut sent = reader("sent")?.lines();
    let mut count = 0;
    for t in reader("received")?.lines() {
        let end = t?.parse::<u128>()?;
        let row = sent.next().unwrap()?;
        let begin = row.split(',').next().unwrap().parse::<u128>()?;
        writeln!(lat, "{row},{end},{}", end - begin)?;
        count += 1;
    }
    ensure!(count == done && sent.next().is_none());
    lat.flush()?;
    let mut fields = Vec::<String>::new();
    macro_rules! field {
        ($k:ident, $v:expr) => {
            fields.push(format!("\"{}\":{}", stringify!($k), $v))
        };
    }
    field!(wall_ns, wall.as_nanos());
    field!(sink_ns, io_time.as_nanos());
    field!(total_ns, elapsed.as_nanos());
    field!(rss_kib, rss);
    field!(first_ns, first_out.as_nanos());
    field!(blocked_ns, blocked.as_nanos());
    field!(max_block_ns, max_block.as_nanos());
    field!(queries, done);
    field!(hsps, hsps);
    field!(opens, opens);
    field!(reuses, reuses);
    field!(pools, pools);
    field!(blocks, blocks);
    field!(loaded, loaded);
    field!(reads, reads);
    field!(read_bytes, bytes);
    field!(walks, walks);
    field!(groups, stats.groups);
    field!(count_flush, stats.by_count);
    field!(residue_flush, stats.by_letters);
    field!(timer_flush, stats.by_timer);
    field!(end_flush, stats.by_end);
    field!(guard_flush, stats.by_guard);
    field!(largest_q, stats.peak_queries);
    field!(largest_aa, stats.peak_letters);
    field!(max_age_ns, stats.max_age.as_nanos());
    field!(late_ns, stats.max_late.as_nanos());
    field!(retries, stats.retries);
    field!(peak_heap, peak_heap);
    field!(live_heap, live_heap);
    field!(total_heap, total_heap);
    let [p, h, u, g, l, t] = adaptive::work();
    field!(prelim_ns, p);
    field!(saved, h);
    field!(ungapped, u);
    field!(gapped, g);
    field!(lookup_ns, l);
    field!(trace_ns, t);
    println!("RESULT {{{}}}", fields.join(","));
    Ok(())
}
