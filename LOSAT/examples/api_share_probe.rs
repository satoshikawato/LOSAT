//! One Linux sample per process for scripts/bench_api_share.py.
//! NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
//! Plain and batched baselines use the normal search and formatter.

use losat::api::{read_inputs, run_collect, shared_scan, split_tabular, validate,
                 Coalesced, Inputs, Outcome, Program};
use std::fs;
use std::io::{BufWriter, Write};
use std::time::Instant;

fn peak() -> u64 {
    fs::read_to_string("/proc/self/status").unwrap().lines()
        .find_map(|s| s.strip_prefix("VmHWM:")).unwrap()
        .split_whitespace().next().unwrap().parse().unwrap()
}

// USER_HZ = 100 on the Linux x86-64 runner. Includes finished worker threads.
fn cpu() -> u64 {
    let text = fs::read_to_string("/proc/self/stat").unwrap();
    text.rsplit_once(") ").unwrap().1.split_whitespace()
        .skip(11).take(2).map(|s| s.parse::<u64>().unwrap()).sum::<u64>() * 10_000_000
}

enum Answers { Single(Vec<Outcome>), Batch(Outcome) }

fn main() {
    let a: Vec<_> = std::env::args().collect();
    let mode = a[1].as_str();
    let threads = if matches!(mode, "shared" | "concurrent") { "1" } else { a[2].as_str() };
    let db = a[3].as_str();
    let path = a[5].as_str();
    let mut argv = vec!["-num_threads", threads];
    argv.extend(a[6..].iter().map(String::as_str));
    let search = validate(Program::Blastp, &argv).unwrap();
    let (queries, _) = read_inputs(&search, &fs::read(&a[4]).unwrap(), b"").unwrap();
    let mut fallback = 0;
    let c0 = cpu();
    let start = Instant::now();
    let results = match mode {
        "single" => Answers::Single(queries.iter().map(|q| {
            run_collect(&search, Inputs::database(std::slice::from_ref(q), db), &["6"]).unwrap()
        }).collect()),
        "batch" => Answers::Batch(run_collect(&search, Inputs::database(&queries, db), &["6"]).unwrap()),
        "coalesce" => {
            let mut group = Coalesced::new(&search, db);
            for q in &queries { group.submit(q); }
            let (values, n) = group.flush().unwrap();
            fallback = n;
            Answers::Single(values)
        }
        "shared" | "concurrent" => {
            let mut group = shared_scan::SharedScan::new(&search, db);
            for q in &queries { group.submit(q); }
            Answers::Single(group.flush(mode == "shared").unwrap())
        }
        _ => panic!("unknown mode"),
    };
    let ns = start.elapsed().as_nanos();
    let cpu_ns = cpu().saturating_sub(c0);
    let hwm = peak();
    fs::write(format!("{path}.stop"), b"stop").unwrap();
    let [passes, blocks, oids, bytes, reuse, detached] = shared_scan::counters();
    let mut tsv = BufWriter::new(fs::File::create(format!("{path}.tsv")).unwrap());
    let mut outcomes = match results {
        Answers::Single(values) => {
            for value in &values { tsv.write_all(&value.reports[0].bytes).unwrap(); }
            values
        }
        Answers::Batch(value) => {
            tsv.write_all(&value.reports[0].bytes).unwrap();
            split_tabular(value, queries.len()).unwrap()
        }
    };
    tsv.flush().unwrap();
    assert_eq!(outcomes.len(), queries.len());
    let hsps: usize = outcomes.iter().map(|s| s.hsps.len()).sum();
    let mut debug = BufWriter::new(fs::File::create(path).unwrap());
    // Batch has one diagnostic byte stream. Save all bytes in order.
    let mut diagnostics = Vec::new();
    for value in &mut outcomes {
        diagnostics.append(&mut value.diagnostics);
        writeln!(debug, "{value:?}").unwrap();
    }
    writeln!(debug, "{diagnostics:?}").unwrap();
    debug.flush().unwrap();
    let fallbacks = fallback as u64 + detached;
    println!("SAMPLE {ns} {cpu_ns} {hwm} {passes} {blocks} {oids} {bytes} {reuse} {hsps} {fallbacks}");
}
