//! Example client for the experimental streaming-result library API.
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
use losat::api::{combined::{run_combined, Budget}, read_inputs, validate, Error, Program};
use std::{env, fs, io::{BufWriter, Write}};
fn main() -> anyhow::Result<()> {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a[1], "blastp");
    let get = |k: &str| a[a.iter().position(|x| x == k).unwrap() + 1].as_str();
    assert_eq!(get("-outfmt"), "6");
    let s = validate(Program::Blastp, &["-num_threads", get("-num_threads")])?;
    let (query, _) = read_inputs(&s, &fs::read(get("-query"))?, b"")?;
    let n = query.len();
    let mut out = BufWriter::new(fs::File::create(get("-out"))?);
    let budget = Budget::new(env::var("LOSAT_COMBO_MIB")?.parse()?);
    let mut done = 0;
    let stats = run_combined(&s, get("-db"), query.into_iter().map(Ok), budget, |base, result| {
        assert_eq!(base, done);
        done += result.query_stats.len();
        out.write_all(&result.reports[0].bytes)
            .and_then(|_| std::io::stderr().write_all(&result.diagnostics))
            .map_err(|e| Error::Search(e.to_string().into_bytes()))
    })?;
    out.flush()?;
    assert_eq!(done, n);
    if env::var("LOSAT_BP_REPORT").as_deref() == Ok("1") {
        eprintln!("[COMBINED] api {stats:?}");
    }
    Ok(())
}
