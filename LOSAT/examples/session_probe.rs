//! Experimental-session Linux measurement driver. Each invocation is one process.
//! The same parser, engine, serializer and instrumentation are used for all routes.
use anyhow::{ensure, Result};
use losat::api::{
    read_inputs, run_collect, validate, Error, Inputs, Outcome, Program,
    session::{counters, with_search_session, Limits, Schedule},
};
use std::{
    fs::{self, File},
    io::{BufWriter, Write},
    ops::Range,
    time::{Duration, Instant},
};

fn memory() -> (u64, u64) {
    let status = fs::read_to_string("/proc/self/status").unwrap_or_default();
    let value = |key: &str| -> u64 {
        status.lines().find_map(|line| line.strip_prefix(key))
            .and_then(|s| s.split_whitespace().next()?.parse().ok()).unwrap_or(0)
    };
    (value("VmHWM:"), value("RssAnon:"))
}

fn cpu() -> u64 {
    // Linux /proc/self/stat fields 14 + 15. Resolution is one USER_HZ tick.
    let s = fs::read_to_string("/proc/self/stat").unwrap_or_default();
    let ticks: u64 = s.rsplit_once(") ").map_or(0, |(_, suffix)| {
        suffix.split_whitespace().skip(11).take(2)
            .filter_map(|field| field.parse::<u64>().ok()).sum()
    });
    #[cfg(target_os = "linux")]
    let hz = rustix::param::clock_ticks_per_second() as u64;
    #[cfg(not(target_os = "linux"))]
    let hz = 100u64;
    ticks.saturating_mul(1_000_000_000) / hz.max(1)
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 9, "route program db fasta output threads max_queries budget_KiB [args]");
    let mode = a[1].as_str();
    let program = Program::parse(&a[2])?;
    let db = &a[3];
    let output = &a[5];
    let mut extra = &a[9..];
    let mut pattern = None;
    if extra.first().is_some_and(|v| v == "--session-phi") {
        pattern = Some(fs::read(&extra[1])?);
        extra = &extra[2..];
    }
    let mut options = vec!["-num_threads", a[6].as_str()];
    options.extend(extra.iter().map(String::as_str));
    let search = validate(program, &options)?;
    let (records, _) = read_inputs(&search, &fs::read(&a[4])?, &[])?;
    ensure!(!records.is_empty(), "empty probe input");
    let mut limits = Limits {
        max_queries: a[7].parse()?,
        estimated_bytes: a[8].parse::<usize>()?.checked_mul(1024).unwrap_or(usize::MAX),
    };
    if mode == "reuse" {
        limits.max_queries = 1;
    } else if mode == "shared" {
        limits = Limits { max_queries: usize::MAX, estimated_bytes: usize::MAX };
    }
    let mut report = BufWriter::new(File::create(output)?);
    let mut meta = BufWriter::new(File::create(format!("{output}.meta"))?);
    let mut diag = BufWriter::new(File::create(format!("{output}.diag"))?);
    let mut hsps = 0usize;
    let mut peak_anon = memory().1;
    let mut sink_wall = Duration::ZERO;
    let mut sink_cpu = 0u64;
    // Keep the compact query metadata separate so that its order never
    // depends on how many HSP chunks were delivered.
    let mut query_meta = Vec::<u8>::new();
    let mut round_meta = Vec::<u8>::new();
    let mut receive = |group: Range<usize>, result: Outcome| -> Result<(), Error> {
        let started = Instant::now();
        let cpu0 = cpu();
        peak_anon = peak_anon.max(memory().1);
        let count = result.hsps.len();
        let write = || -> std::io::Result<()> {
            report.write_all(&result.reports[0].bytes)?;
            diag.write_all(&result.diagnostics)?;
            for mut hit in result.hsps {
                hit.q_idx += group.start;
                hit.index += hsps;
                writeln!(meta, "H {hit:?}")?;
            }
            hsps += count;
            for stats in result.query_stats {
                writeln!(query_meta, "Q {stats:?}")?;
            }
            for round in result.rounds {
                writeln!(round_meta, "R {round:?}")?;
            }
            Ok(())
        };
        write().map_err(|e| Error::Search(e.to_string().into_bytes()))?;
        sink_cpu += cpu().saturating_sub(cpu0);
        sink_wall += started.elapsed();
        Ok(())
    };
    let before = counters();
    let cpu0 = cpu();
    let started = Instant::now();
    let schedule = match mode {
        "batch" | "single" => {
            let mut plan = Schedule::default();
            let step = if mode == "single" { 1 } else { records.len() };
            for chunk in records.chunks(step) {
                let mut inputs = Inputs::database(chunk, db);
                if let Some(p) = &pattern {
                    inputs = inputs.phi_pattern(p);
                }
                let result = run_collect(&search, inputs, &["6"])?;
                receive(plan.queries..plan.queries + chunk.len(), result)?;
                plan.queries += chunk.len();
                plan.groups += 1;
            }
            plan
        }
        "reuse" | "session" | "shared" | "whole" => {
            with_search_session(&search, db, pattern.as_deref(), limits, |session| {
                if mode == "whole" {
                    let result = session.run_request(&records, &["6"])?;
                    receive(0..records.len(), result)?;
                } else if mode == "reuse" {
                    for one in records.chunks(1) {
                        session.run_ready(one, &["6"], &mut receive)?;
                    }
                } else {
                    session.run_ready(&records, &["6"], &mut receive)?;
                }
                Ok(session.schedule())
            })?
        }
        _ => anyhow::bail!("unknown route {mode}"),
    };
    let wall = started.elapsed().saturating_sub(sink_wall).as_nanos();
    let process = cpu().saturating_sub(cpu0).saturating_sub(sink_cpu);
    let after = counters();
    let delta = std::array::from_fn::<_, 9, _>(|i| after[i].wrapping_sub(before[i]));
    let [opens, hits, blocks, loaded, reads, bytes, pools, walks, profiles] = delta;
    meta.write_all(&query_meta)?;
    meta.write_all(&round_meta)?;
    meta.flush()?;
    report.flush()?;
    diag.flush()?;
    let (rss, anon) = memory();
    peak_anon = peak_anon.max(anon);
    let Schedule { queries, groups, largest_estimate, oversize_singletons } = schedule;
    println!("SAMPLE {wall} {process} {rss} {peak_anon} {queries} {groups} {opens} {hits} {blocks} {loaded} {reads} {bytes} {hsps} {pools} {largest_estimate} {oversize_singletons} {walks} {profiles}");
    Ok(())
}
