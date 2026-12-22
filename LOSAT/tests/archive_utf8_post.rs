//! NCBI's once-per-run warning of a UTF8String header (803.10, a UTF8String read where a
//! VisibleString is expected) in a library call that writes the BLAST archive (outfmt 11) after
//! another format of the same search: the archive is that of a call of outfmt 11 alone, whose run
//! posts the warning where its own reads make it, also where the first format's own reads of the
//! subjects posted it to the call's diagnostics at an earlier query (`SeqDb::claim_utf8_post`,
//! `Utf8Read::post`), and the diagnostics are those of a call of the first format alone.
//!
//! The database lists (`tests/db_search/t5`, `make_t5.py --dup-only`) hold `gb|DUP00001.1|` twice:
//! at OID 0 (`pdo_none`, `ndo_none`) with a UTF8String title, at OID 1 (`pds`, `nds`). The first
//! query hits OID 1, whose Seq-align id the first format's prefetch looks up (the lookup gives
//! OID 0 first and reads its header); the second hits OID 0, whose Seq-aligns read its header.
//! With one query batch both reads are of the first query's batch; under `BATCH_SIZE=1` the
//! archive's own run makes its read at the second query. psiblast searches one query at a time
//! (`tests/psiblast_archive_join.rs` `UTF8_LATER` holds its cases of rounds). Each environment
//! runs in a child process of this test binary, as the variables are the process's.

use std::process::Command;

use losat::api::{read_inputs, run, validate, Inputs, Program};

/// The variable that marks the child process, which makes the calls of the environment it names.
const CHILD: &str = "ARCHIVE_UTF8_POST_CHILD";

/// Each program with its database list and its two query files.
const PROGRAMS: [(Program, &str, [&str; 2]); 6] = [
    (
        Program::Blastp,
        "tests/db_search/t5/pdo_none tests/db_search/t5/pds",
        ["tests/db_search/t5/hd_q0.faa", "tests/db_search/t5/hd_q1.faa"],
    ),
    (
        Program::Tblastn,
        "tests/db_search/t5/ndo_none tests/db_search/t5/nds",
        ["tests/db_search/t5/hd_q0.faa", "tests/db_search/t5/hd_q1.faa"],
    ),
    (
        Program::Blastn,
        "tests/db_search/t5/ndo_none tests/db_search/t5/nds",
        ["tests/db_search/t5/hd_q0.fna", "tests/db_search/t5/hd_q1.fna"],
    ),
    (
        Program::Blastx,
        "tests/db_search/t5/pdo_none tests/db_search/t5/pds",
        ["tests/db_search/t5/hd_q0.fna", "tests/db_search/t5/hd_q1.fna"],
    ),
    (
        Program::Tblastx,
        "tests/db_search/t5/ndo_none tests/db_search/t5/nds",
        ["tests/db_search/t5/hd_q0.fna", "tests/db_search/t5/hd_q1.fna"],
    ),
    (
        Program::Psiblast,
        "tests/db_search/t5/pdo_none tests/db_search/t5/pds",
        ["tests/db_search/t5/hd_q0.faa", "tests/db_search/t5/hd_q1.faa"],
    ),
];

/// The formats written before the archive: tables that read no subject (`6` and `7` with a field
/// list of the query and the scores), and the default table, which LOSAT refuses alone on these
/// database lists (it writes the record of OID 0 for OID 1's id). The pairwise report (`0`) is
/// not listed: tblastn, blastn, blastx and tblastx refuse `[0, 11]` with another text than `0`
/// alone.
const FIRST_FORMATS: [&str; 3] = [
    "6 qseqid evalue bitscore",
    "7 qseqid evalue bitscore",
    "6",
];

/// The environments: the reader's defaults, and one query a batch with the prefetch's limit unset,
/// at 0 (each report reads its subjects one by one) and at `INT_MAX` (psiblast's archive alone
/// prefetches too).
const ENVS: [(&str, &[(&str, &str)]); 4] = [
    ("plain", &[]),
    ("batch1", &[("BATCH_SIZE", "1")]),
    (
        "batch1_pf0",
        &[("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")],
    ),
    (
        "batch1_pfmax",
        &[("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "2147483647")],
    ),
];

/// The reports of `formats` of one call of `run` on the two queries of `program`'s database
/// list, its diagnostics and its error text (empty without one).
fn call(
    program: Program,
    database: &str,
    queries: &[&str; 2],
    formats: &[&str],
) -> (Vec<Vec<u8>>, Vec<u8>, String) {
    let options: &[&str] = match program {
        Program::Psiblast => &["-evalue", "1e-5", "-num_iterations", "1"],
        _ => &["-evalue", "1e-5"],
    };
    let search = validate(program, options).unwrap();
    let query: Vec<u8> = queries
        .iter()
        .flat_map(|path| std::fs::read(path).unwrap())
        .collect();
    let (records, _) = read_inputs(&search, &query, &[]).unwrap();
    let inputs = Inputs::database(&records, database).named(queries[0], "ignored");
    let mut writers: Vec<Vec<u8>> = formats.iter().map(|_| Vec::new()).collect();
    let mut diagnostics = Vec::new();
    let result = {
        let mut reports: Vec<(&str, &mut (dyn std::io::Write + Send))> = formats
            .iter()
            .copied()
            .zip(writers.iter_mut())
            .map(|(outfmt, writer)| (outfmt, writer as &mut (dyn std::io::Write + Send)))
            .collect();
        run(&search, inputs, &mut reports, &mut diagnostics)
    };
    let error = result.err().map_or_else(String::new, |error| error.to_string());
    (writers, diagnostics, error)
}

/// The calls of the environment the child runs in: of every program, the archive of each first
/// format and outfmt 11 is that of outfmt 11 alone (where the first format alone does not fail),
/// and the diagnostics and the error are those of the first format alone. Without `CHILD` it does
/// nothing.
#[test]
fn child_calls() {
    let Some(env) = std::env::var_os(CHILD) else {
        return;
    };
    let env = env.to_string_lossy();
    let mut differences = Vec::new();
    for (program, database, queries) in PROGRAMS {
        let (alone, _, alone_error) = call(program, database, &queries, &["11"]);
        let posts = |bytes: &[u8]| String::from_utf8_lossy(bytes).matches("803.10").count();
        println!(
            "{env} {program}: archive alone {} bytes, 803.10 x{}, error {alone_error:?}",
            alone[0].len(),
            posts(&alone[0])
        );
        for first in FIRST_FORMATS {
            let context = format!("{env}, {program}, [{first}, 11]");
            let (reports, diagnostics, error) = call(program, database, &queries, &[first, "11"]);
            let (_, first_diagnostics, first_error) = call(program, database, &queries, &[first]);
            // Where the first format alone fails (LOSAT's refusal of the record of OID 0 that
            // its rows write), the call fails with its error before the archive.
            if first_error.is_empty() && reports[1] != alone[0] {
                differences.push(format!(
                    "{context}: the archive: {} bytes, alone {}, first difference at {:?}",
                    reports[1].len(),
                    alone[0].len(),
                    reports[1].iter().zip(&alone[0]).position(|(a, b)| a != b)
                ));
            }
            if diagnostics != first_diagnostics || error != first_error {
                differences.push(format!(
                    "{context}: the diagnostics\n{}error {error:?}\n--- {first} alone\n{}error {first_error:?}",
                    String::from_utf8_lossy(&diagnostics),
                    String::from_utf8_lossy(&first_diagnostics)
                ));
            }
        }
    }
    assert!(differences.is_empty(), "{}", differences.join("\n"));
}

/// Every environment of `ENVS` in a child process (`child_calls`), with none of the variables
/// that change what the reader prefetches or how it batches but its own.
#[test]
fn the_archive_after_another_format_posts_where_its_own_run_does() {
    for (label, vars) in ENVS {
        let mut command = Command::new(std::env::current_exe().expect("test binary"));
        for (name, _) in std::env::vars_os() {
            let text = name.to_string_lossy();
            if text.starts_with("LOSAT_")
                || text.starts_with("NCBI")
                || matches!(&*text, "PRE_FETCH_SEQS_LIMIT" | "BATCH_SIZE" | "BLASTDB")
            {
                command.env_remove(name);
            }
        }
        let test = match module_path!().split_once("::") {
            Some((_, path)) => format!("{path}::child_calls"),
            None => "child_calls".to_string(),
        };
        let output = command
            .envs(vars.iter().copied())
            .env(CHILD, label)
            .args([test.as_str(), "--exact", "--nocapture", "--test-threads", "1"])
            .output()
            .expect("run the child");
        let stdout = String::from_utf8_lossy(&output.stdout);
        assert!(
            output.status.success() && stdout.contains(" 1 passed;"),
            "child {label}: {stdout}\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
}
