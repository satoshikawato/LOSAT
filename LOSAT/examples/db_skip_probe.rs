//! Linux timing driver for scripts/bench_db_skip.py. One timed run_collect per request.
//! Compare the full Debug representation of Outcome, including all report bytes,
//! query statistics, diagnostics and HSP fields, outside the measured intervals.
use losat::api::{read_inputs, run_collect, validate, Inputs, Program};
use std::fs;
use std::io::Write;
use std::time::Instant;

fn thread_cpu_ns() -> u64 {
    fs::read_to_string("/proc/thread-self/schedstat")
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap()
}

fn peak_rss_kib() -> u64 {
    fs::read_to_string("/proc/self/status")
        .unwrap()
        .lines()
        .find_map(|line| line.strip_prefix("VmHWM:"))
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-112
// Observe replacement of subject scans outside the time interval.
fn stats() -> (usize, usize, usize, usize, usize) {
    #[cfg(all(feature = "experimental-db-skip", unix))]
    {
        let (oids, residues, bytes) =
            losat::api::database_index_stats().expect("missing database scope or view");
        let (scans, positions) = losat::api::database_direct_stats().unwrap_or_default();
        (oids, residues, bytes, scans, positions)
    }
    #[cfg(not(all(feature = "experimental-db-skip", unix)))]
    {
        (0, 0, 0, 0, 0)
    }
}

fn mu_stats() -> (usize, usize, usize) {
    #[cfg(all(feature = "experimental-db-skip", unix))]
    { losat::api::database_mu_stats().unwrap_or_default() }
    #[cfg(not(all(feature = "experimental-db-skip", unix)))]
    { (0, 0, 0) }
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let [_, mode, task, db, input, output] = args.as_slice() else {
        panic!("expected MODE TASK DB QUERIES OUTPUT");
    };
    let search = validate(
        Program::Blastp,
        &["-task", task.as_str(), "-num_threads", "1"],
    )
    .unwrap();
    let (queries, _) = read_inputs(&search, &fs::read(input).unwrap(), b"").unwrap();
    assert_eq!(queries.len(), 17);
    // A separate warm throughput experiment includes thread creation and join.
    let four = std::env::var_os("MU_BENCH_FOUR").is_some();
    let run = || {
        let mut timing = [0u128; 2];
        let mut cpu = [0u64; 2];
        let mut hsps = 0;
        let mut reports = Vec::new();
        let mut before = (0, 0, 0, 0, 0);
        for (i, record) in queries.iter().take(if four { 1 } else { 17 }).enumerate() {
            let inputs = Inputs::database(std::slice::from_ref(record), db.as_str());
            let j = usize::from(i > 0);
            let cpu_start = thread_cpu_ns();
            let start = Instant::now();
            let outcome = run_collect(&search, inputs, &["6"]).unwrap();
            timing[j] += start.elapsed().as_nanos();
            cpu[j] += thread_cpu_ns().saturating_sub(cpu_start);
            if i == 0 {
                before = stats();
                assert_eq!((before.3, before.4), (0, 0), "expected a cold first search");
            }
            hsps += outcome.hsps.len();
            reports.push(outcome);
        }
        if four {
            let start = Instant::now();
            // A single thread primes the shared DB cache. Four workers each
            // execute four independent API calls. Keep query order on join.
            std::thread::scope(|scope| {
                let mut handles = Vec::new();
                for chunk in queries[1..].chunks_exact(4) {
                    let search = &search;
                    let work = move || {
                        let t = thread_cpu_ns();
                        let outcomes: Vec<_> = chunk.iter().map(|record| {
                            let inputs = Inputs::database(std::slice::from_ref(record), db.as_str());
                            run_collect(search, inputs, &["6"]).unwrap()
                        }).collect();
                        (outcomes, thread_cpu_ns().saturating_sub(t))
                    };
                    #[cfg(all(feature = "experimental-db-skip", unix))]
                    let work = losat::api::database_query_worker(work);
                    handles.push(scope.spawn(work));
                }
                for handle in handles {
                    let (outcomes, elapsed) = handle.join().unwrap();
                    cpu[1] += elapsed;
                    for outcome in outcomes {
                        hsps += outcome.hsps.len();
                        reports.push(outcome);
                    }
                }
            });
            timing[1] = start.elapsed().as_nanos();
        }
        let after = stats();
        let rss = peak_rss_kib();
        let mut writer = std::io::BufWriter::new(fs::File::create(output).unwrap());
        for report in reports {
            writeln!(writer, "{report:?}").unwrap();
        }
        writer.flush().unwrap();
        let (ns, joined, calls) = mu_stats();
        println!(
            "SAMPLE {} {} {} {} {} {} {} {} {} {} {} {ns} {joined} {calls}",
            timing[0], timing[1], after.0 - before.0, after.1 - before.1,
            after.2, cpu[0], cpu[1], rss, hsps, after.3 - before.3, after.4 - before.4
        );
    };
    match mode.as_str() {
        #[cfg(not(feature = "experimental-db-skip"))]
        "plain" => run(),
        #[cfg(all(feature = "experimental-db-skip", unix))]
        "words" => losat::api::with_database_word_index(run),
        #[cfg(all(feature = "experimental-db-skip", unix))]
        "pairs" => losat::api::with_database_two_hit_index(run),
        #[cfg(all(feature = "experimental-db-skip", unix))]
        "direct" => losat::api::with_database_direct_index(run),
        #[cfg(all(feature = "experimental-db-skip", unix))]
        "mu" | "compact" => losat::api::with_database_mu_index(mode == "compact", run),
        _ => panic!("build does not support mode {mode}"),
    }
}
