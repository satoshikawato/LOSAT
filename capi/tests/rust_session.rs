//! The times of the same calls as trial.c's `time`, made by Rust's session in the same build
//! profile: `rust_session DB QUERY CALLS`. Without arguments (a plain `cargo test`) it does nothing.

use std::time::Instant;

use engine::api::{open_session, read_input_records, validate, Program};

fn main() {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    let [database, query, calls] = arguments.as_slice() else {
        return;
    };
    let query = std::fs::read(query).unwrap();
    let calls: usize = calls.parse().unwrap();
    let search = validate(Program::Blastp, &["-evalue", "1e-5", "-num_threads", "1"]).unwrap();
    let mut session = open_session(&search, database, &mut std::io::sink()).unwrap();
    let mut bytes = 0;
    let mut call = || {
        let records = read_input_records(&search, &query, b"").unwrap();
        let outcome = session
            .run_collect_written(records.queries(), &["6"])
            .unwrap();
        bytes += outcome.reports[0].bytes.len();
    };
    call();
    let start = Instant::now();
    (0..calls).for_each(|_| call());
    let each = start.elapsed().as_secs_f64() * 1e3 / calls as f64;
    println!("rust {each:.4} ms a call, {bytes} bytes");
}
