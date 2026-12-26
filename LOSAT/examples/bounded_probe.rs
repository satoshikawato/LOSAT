//! Linux one-shot measurement. The engine settings and output sink are identical
//! across routes. A queue returns per-request outcomes inside the measured path.
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
use anyhow::{ensure, Result};
use losat::api::{
    read_inputs, run_collect, validate, Error, Inputs, Outcome, Program,
    session::{counters, with_search_session, Limits, stream::{channel, Caps, Counts}},
};
use std::{fs::File, io::{BufWriter, Write}, time::{Duration, Instant}};

fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let mode = a[1].as_str();
    let db = a[2].as_str();
    let s = validate(Program::Blastp, &["-num_threads", a[5].as_str()])?;
    let (records, _) = read_inputs(&s, &std::fs::read(&a[3])?, &[])?;
    ensure!(!records.is_empty());
    let test = a[9] == "1";
    let caps = Caps { queries: a[6].parse()?, residues: a[7].parse()?,
                      wait: Duration::from_millis(a[8].parse()?) };
    let writer = |ext: &str| File::create(format!("{}.{ext}",a[4])).map(BufWriter::new);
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
        if done == 0 { first_out = start.elapsed(); }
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
            for (i,(info, rounds)) in out.query_stats.into_iter().zip(out.rounds).enumerate() {
                writeln!(meta, "Q {done} {info:?} {rounds:?}")?;
                let mut local = 0;
                let from = pos;
                while hits.peek().is_some_and(|(_,h)| h.q_idx == i) {
                    let (j,mut h) = hits.next().unwrap();
                    assert_eq!(j,h.index);
                    let span = report.spans[j].as_ref().unwrap();
                    assert_eq!(span.start,pos);
                    assert!(span.end > pos && span.end <= report.bytes.len());
                    h.index = local;
                    h.q_idx = 0;
                    writeln!(meta, "H {} {} {h:?}",pos-from,span.end-from)?;
                    pos = span.end;
                    local += 1;
                    hsps += 1;
                }
                done += 1;
            }
            assert!(hits.next().is_none());
            assert_eq!(pos,report.bytes.len());
            Ok(())
        };
        write().map_err(|e| Error::Search(e.to_string().into_bytes()))?;
        io_time += at.elapsed();
        Ok(())
    };
    match mode {
        "batch" | "single" => {
            let step = if mode == "batch" { records.len() } else { 1 };
            for (i,chunk) in records.chunks(step).enumerate() {
                let x = run_collect(&s, Inputs::database(chunk,db), &["6"])?;
                sink(i*step,x)?;
                stats.groups += 1;
            }
        }
        "queue" | "reuse" => {
            let limits = Limits { max_queries: caps.queries, estimated_bytes: usize::MAX };
            with_search_session(&s, db, None, limits, |session| {
                if mode == "reuse" {
                    for (i, q) in records.chunks(1).enumerate() {
                        sink(i, session.run_request(q, &["6"])?)?;
                        stats.groups += 1;
                    }
                } else {
                    let (tx, rx) = channel(caps)?;
                    let input = records.as_slice();
                    std::thread::scope(|scope| -> Result<(), Error> {
                        let prod = scope.spawn(move || {
                            let mut total = Duration::ZERO;
                            let mut peak = Duration::ZERO;
                            for (i,q) in input.iter().enumerate() {
                                if test && i == 1 { std::thread::sleep(Duration::from_millis(35)); }
                                let t = Instant::now();
                                if tx.submit(q.clone()).is_err() { return None; }
                                let elapsed = t.elapsed();
                                total += elapsed;
                                peak = peak.max(elapsed);
                            }
                            Some((total,peak))
                        });
                        stats = session.serve(rx, &mut sink)?;
                        (blocked,max_block) = prod.join().unwrap()
                            .ok_or_else(|| Error::Search(b"producer stopped".to_vec()))?;
                        Ok(())
                    })?;
                    assert!(stats.peak_queries <= caps.queries && stats.peak_letters <= caps.residues);
                    assert_eq!(stats.groups, stats.by_count+stats.by_letters+stats.by_timer+
                               stats.by_guard+stats.by_end);
                    if test { assert!(stats.by_timer > 0); }
                }
                assert_eq!(session.schedule().queries,records.len());
                Ok(())
            })?;
        }
        _ => anyhow::bail!("unknown route"),
    }
    let elapsed = start.elapsed();
    let wall = elapsed.saturating_sub(io_time);
    let after = counters();
    let [opens,reuses,blocks,loaded,reads,bytes,pools,walks,_] =
        std::array::from_fn::<_,9,_>(|i| after[i].wrapping_sub(before[i]));
    assert_eq!(records.len(), done);
    tsv.flush()?; meta.flush()?; diag.flush()?;
    let status = std::fs::read_to_string("/proc/self/status")?;
    let rss: u64 = status.lines().find_map(|l| l.strip_prefix("VmHWM:"))
        .unwrap().split_whitespace().next().unwrap().parse()?;
    let mut fields = Vec::<String>::new();
    macro_rules! field {
        ($k:ident, $v:expr) => { fields.push(format!("\"{}\":{}", stringify!($k), $v)) };
    }
    field!(wall_ns,wall.as_nanos()); field!(sink_ns,io_time.as_nanos());
    field!(total_ns,elapsed.as_nanos()); field!(rss_kib,rss);
    field!(first_ns,first_out.as_nanos()); field!(blocked_ns,blocked.as_nanos());
    field!(max_block_ns,max_block.as_nanos()); field!(queries,done);
    field!(hsps,hsps); field!(opens,opens); field!(reuses,reuses);
    field!(pools,pools); field!(blocks,blocks); field!(loaded,loaded);
    field!(reads,reads); field!(read_bytes,bytes); field!(walks,walks);
    field!(groups,stats.groups); field!(count_flush,stats.by_count);
    field!(residue_flush,stats.by_letters); field!(timer_flush,stats.by_timer);
    field!(end_flush,stats.by_end); field!(guard_flush,stats.by_guard);
    field!(largest_q,stats.peak_queries); field!(largest_aa,stats.peak_letters);
    field!(max_age_ns,stats.max_age.as_nanos()); field!(late_ns,stats.max_late.as_nanos());
    field!(retries,stats.retries);
    println!("RESULT {{{}}}", fields.join(","));
    Ok(())
}
