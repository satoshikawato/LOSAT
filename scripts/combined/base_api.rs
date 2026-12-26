//! Benchmark adapter for the unchanged public API, not a search implementation.
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
use losat::api::{read_inputs, run_collect, validate, Inputs, Program};
use std::{env, fs, io::Write};

fn main() -> anyhow::Result<()> {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a[1], "blastp");
    let get = |k: &str| a[a.iter().position(|x| x == k).unwrap() + 1].as_str();
    assert_eq!(get("-outfmt"), "6");
    let s = validate(Program::Blastp, &["-num_threads", get("-num_threads")])?;
    let (query, _) = read_inputs(&s, &fs::read(get("-query"))?, b"")?;
    let out = run_collect(&s, Inputs::database(&query, get("-db")), &["6"])?;
    fs::write(get("-out"), &out.reports[0].bytes)?;
    std::io::stderr().write_all(&out.diagnostics)?;
    Ok(())
}
