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
//! (`tests/psiblast_archive_join.rs` `UTF8_LATER` holds its cases of rounds). The searches of
//! `FAILING` then fail at the second query: the archive is the error archive of outfmt 11 alone.
//! Each environment runs in a child process of this test binary, as the variables are the
//! process's.
//!
//! deltablast writes no archive after another format: the library does not run it and its
//! command line writes one format. Its archive alone, whose posts its run of two rounds makes at
//! the prefetch where the prefetch's limit is `INT_MAX`, is checked on the command line
//! (`deltablast_archive_posts_where_ncbi_does`).

use std::io::Write;
use std::process::{Command, Stdio};

use losat::api::{read_inputs, run, validate, Inputs, Program};

/// The variable that marks the child process, which makes the calls of the environment it names.
const CHILD: &str = "ARCHIVE_UTF8_POST_CHILD";

/// Each program with its database list and its two query files.
const PROGRAMS: [(Program, &str, [&str; 2]); 6] = [
    (
        Program::Blastp,
        "tests/db_search/t5/pdo_none tests/db_search/t5/pds",
        [
            "tests/db_search/t5/hd_q0.faa",
            "tests/db_search/t5/hd_q1.faa",
        ],
    ),
    (
        Program::Tblastn,
        "tests/db_search/t5/ndo_none tests/db_search/t5/nds",
        [
            "tests/db_search/t5/hd_q0.faa",
            "tests/db_search/t5/hd_q1.faa",
        ],
    ),
    (
        Program::Blastn,
        "tests/db_search/t5/ndo_none tests/db_search/t5/nds",
        [
            "tests/db_search/t5/hd_q0.fna",
            "tests/db_search/t5/hd_q1.fna",
        ],
    ),
    (
        Program::Blastx,
        "tests/db_search/t5/pdo_none tests/db_search/t5/pds",
        [
            "tests/db_search/t5/hd_q0.fna",
            "tests/db_search/t5/hd_q1.fna",
        ],
    ),
    (
        Program::Tblastx,
        "tests/db_search/t5/ndo_none tests/db_search/t5/nds",
        [
            "tests/db_search/t5/hd_q0.fna",
            "tests/db_search/t5/hd_q1.fna",
        ],
    ),
    (
        Program::Psiblast,
        "tests/db_search/t5/pdo_none tests/db_search/t5/pds",
        [
            "tests/db_search/t5/hd_q0.faa",
            "tests/db_search/t5/hd_q1.faa",
        ],
    ),
];

/// The options of `program`'s calls of `PROGRAMS`.
fn options_of(program: Program) -> &'static [&'static str] {
    match program {
        Program::Psiblast => &["-evalue", "1e-5", "-num_iterations", "1"],
        _ => &["-evalue", "1e-5"],
    }
}

/// Searches of `PROGRAMS`' first query, then a second one whose batch fails after its read of
/// OID 0's UTF8String title: NCBI's warning is in the error archive of outfmt 11 alone, which
/// only the archive's own post of that read gives the archive of `[first, 11]` at `BATCH_SIZE=1`,
/// where the first format's prefetch of the first query posted the warning before. Their options
/// are those of each case. A subject listed after those of `PROGRAMS` whose header NCBI's read
/// fails on, which the second query's Seq-aligns read after OID 0: `pz_dmg` (`make_t5.py
/// --dmg-only`) for blastp and blastx, and record 1 of the version 4 `nhd_vstr` for tblastn
/// (`make_t5.py --header-only`, its taxid tag a VisibleString). BLASTX's Smith-Waterman redo that
/// fails the batch of `w.fna` after its fetch of a UTF8String title (`bnsw_fail`, as the manifest
/// rows `db.t5d.blastx.nsw.fail.*`).
const FAILING: [(Program, &str, [&str; 2], &[&str]); 4] = [
    (
        Program::Blastp,
        "tests/db_search/t5/pdo_none tests/db_search/t5/pds tests/db_search/t5/pz_dmg",
        [
            "tests/db_search/t5/hd_q0.faa",
            "tests/db_search/t5/hd_q1.faa",
        ],
        &["-evalue", "1e-5"],
    ),
    (
        Program::Blastx,
        "tests/db_search/t5/pdo_none tests/db_search/t5/pds tests/db_search/t5/pz_dmg",
        [
            "tests/db_search/t5/hd_q0.fna",
            "tests/db_search/t5/hd_q1.fna",
        ],
        &["-evalue", "1e-5"],
    ),
    (
        Program::Tblastn,
        "tests/db_search/t5/ndo_none tests/db_search/t5/nds tests/db_search/t5/nhd_vstr",
        [
            "tests/db_search/t5/hd_q0.faa",
            "tests/db_search/t5/hd_q1.faa",
        ],
        &["-evalue", "1e-5"],
    ),
    (
        Program::Blastx,
        "tests/db_search/t5/pdo_none tests/db_search/t5/pds tests/db_search/t5/bnsw_fail",
        ["tests/db_search/t5/hd_q0.fna", "tests/fasta/x4b2/w.fna"],
        &[
            "-negative_seqidlist",
            "tests/db_search/x4b2/neg.txt",
            "-searchsp",
            "1000",
            "-evalue",
            "1e4",
            "-sum_stats",
            "false",
            "-use_sw_tback",
        ],
    ),
];

/// The formats written before the archive: tables that read no subject (`6` and `7` with a field
/// list of the query and the scores), and the default table, which LOSAT refuses alone on these
/// database lists (it writes the record of OID 0 for OID 1's id). The pairwise report (`0`) is
/// not listed: tblastn, blastn, blastx and tblastx refuse `[0, 11]` with another text than `0`
/// alone.
const FIRST_FORMATS: [&str; 3] = ["6 qseqid evalue bitscore", "7 qseqid evalue bitscore", "6"];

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

/// The reports of `formats` of one call of `run` with `options` on the two queries of
/// `program`'s database list, its diagnostics and its error text (empty without one).
fn call(
    (program, options): (Program, &[&str]),
    database: &str,
    queries: &[&str; 2],
    formats: &[&str],
) -> (Vec<Vec<u8>>, Vec<u8>, String) {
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
    let error = result
        .err()
        .map_or_else(String::new, |error| error.to_string());
    (writers, diagnostics, error)
}

/// The calls of the environment the child runs in: of every program of `PROGRAMS` and every
/// search of `FAILING`, the archive of each first format and outfmt 11 is that of outfmt 11 alone
/// (where the first format alone does not fail, or fails with the error of the archive alone: the
/// search's), and the diagnostics and the error are those of the first format alone. Without
/// `CHILD` it does nothing.
#[test]
fn child_calls() {
    let Some(env) = std::env::var_os(CHILD) else {
        return;
    };
    let env = env.to_string_lossy();
    let mut differences = Vec::new();
    let searches = PROGRAMS
        .iter()
        .map(|&(program, database, queries)| (program, database, queries, options_of(program)))
        .map(|search| (search, false))
        .chain(FAILING.iter().map(|&search| (search, true)));
    for ((program, database, queries, options), fails) in searches {
        let run_formats = |formats: &[&str]| call((program, options), database, &queries, formats);
        let (alone, _, alone_error) = run_formats(&["11"]);
        let posts = |bytes: &[u8]| String::from_utf8_lossy(bytes).matches("803.10").count();
        println!(
            "{env} {program} on {database}: archive alone {} bytes, 803.10 x{}, error {alone_error:?}",
            alone[0].len(),
            posts(&alone[0])
        );
        if fails && (alone_error.is_empty() || posts(&alone[0]) == 0) {
            differences.push(format!(
                "{env}, {program} on {database}: outfmt 11 alone does not fail after the warning"
            ));
        }
        for first in FIRST_FORMATS {
            let context = format!("{env}, {program} on {database}, [{first}, 11]");
            let (reports, diagnostics, error) = run_formats(&[first, "11"]);
            let (_, first_diagnostics, first_error) = run_formats(&[first]);
            // Where the first format alone fails otherwise (LOSAT's refusal of the record of
            // OID 0 that its rows write), the call fails with its error before the archive.
            if (first_error.is_empty() || first_error == alone_error) && reports[1] != alone[0] {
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

/// Removes from `command` the variables that change what the reader prefetches or how it
/// batches, and LOSAT's and NCBI's switches: it runs with none of them but those its caller sets.
/// `LOSAT_BLASTX_WORKER_LOG` stays: a binary built with the `blastx-worker-probe` feature
/// (`cargo test --all-features`, as in CI) needs that file name, and it selects nothing.
fn without_reader_variables(command: &mut Command) {
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && text != "LOSAT_BLASTX_WORKER_LOG")
            || text.starts_with("NCBI")
            || matches!(&*text, "PRE_FETCH_SEQS_LIMIT" | "BATCH_SIZE" | "BLASTDB")
        {
            command.env_remove(name);
        }
    }
}

/// Every environment of `ENVS` in a child process (`child_calls`), with none of the variables
/// that change what the reader prefetches or how it batches but its own.
#[test]
fn the_archive_after_another_format_posts_where_its_own_run_does() {
    for (label, vars) in ENVS {
        let mut command = Command::new(std::env::current_exe().expect("test binary"));
        without_reader_variables(&mut command);
        let test = match module_path!().split_once("::") {
            Some((_, path)) => format!("{path}::child_calls"),
            None => "child_calls".to_string(),
        };
        let output = command
            .envs(vars.iter().copied())
            .env(CHILD, label)
            .args([
                test.as_str(),
                "--exact",
                "--nocapture",
                "--test-threads",
                "1",
            ])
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

/// deltablast's domain database (the deltablast suite's).
const DELTABLAST_RPSDB: &str = "tests/db_search/delta/deltatest";

/// deltablast's runs of outfmt 11 alone on blastp's database list and queries of `PROGRAMS`:
/// `-num_iterations`, `PRE_FETCH_SEQS_LIMIT` (unset, or `INT_MAX`), the number of archives the
/// output holds and the indices of the archives that hold the warning, as NCBI BLAST+ 2.17.0
/// writes them. One round writes one archive, which holds the warning of its reads. Two rounds
/// write an archive of each query's each round (q0's two, then q1's two): with the limit unset
/// the archive alone does not prefetch, and the read of q1's Seq-aligns posts the warning in
/// q1's first archive; at `INT_MAX` q0's prefetch posts it in q0's first archive.
const DELTABLAST_RUNS: [(&str, Option<&str>, usize, &[usize]); 4] = [
    ("1", None, 1, &[0]),
    ("1", Some("2147483647"), 1, &[0]),
    ("2", None, 4, &[2]),
    ("2", Some("2147483647"), 4, &[0]),
];

/// deltablast's archive on the command line (`DELTABLAST_RUNS`): the warning in the archive where
/// NCBI's run puts it, once, and once on the diagnostics. The blastp engine writes deltablast's
/// posts as it makes them (`posts_as_made`), and the archive saves a prefetch's posts only where
/// a run of the archive alone prefetches too (`ResolvedBlastpArgs::archive_prefetches`).
#[test]
fn deltablast_archive_posts_where_ncbi_does() {
    let (_, database, queries) = PROGRAMS[0];
    let query: Vec<u8> = queries
        .iter()
        .flat_map(|path| std::fs::read(path).unwrap())
        .collect();
    let mut differences = Vec::new();
    for (iterations, limit, count, posted) in DELTABLAST_RUNS {
        let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
        without_reader_variables(&mut command);
        if let Some(limit) = limit {
            command.env("PRE_FETCH_SEQS_LIMIT", limit);
        }
        let mut child = command
            .current_dir(env!("CARGO_MANIFEST_DIR"))
            .args(["deltablast", "-db", database, "-rpsdb", DELTABLAST_RPSDB])
            .args([
                "-evalue",
                "1e-5",
                "-num_iterations",
                iterations,
                "-outfmt",
                "11",
            ])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .expect("run losat deltablast");
        // The queries on the standard input, which is closed after them.
        child
            .stdin
            .take()
            .expect("the standard input")
            .write_all(&query)
            .expect("write the queries");
        let output = child.wait_with_output().expect("losat deltablast's output");
        let stdout = String::from_utf8_lossy(&output.stdout);
        let stderr = String::from_utf8_lossy(&output.stderr);
        let archives: Vec<&str> = stdout.split("Blast4-archive ::= {").skip(1).collect();
        let found: Vec<usize> = archives
            .iter()
            .enumerate()
            .flat_map(|(index, archive)| {
                std::iter::repeat_n(index, archive.matches("803.10").count())
            })
            .collect();
        if !output.status.success()
            || archives.len() != count
            || found != posted
            || stderr.matches("803.10").count() != 1
        {
            differences.push(format!(
                "-num_iterations {iterations}, PRE_FETCH_SEQS_LIMIT {limit:?}: rc {:?}, {} \
                 archives (expected {count}), the warning in archives {found:?} (expected \
                 {posted:?})\n{stderr}",
                output.status.code(),
                archives.len()
            ));
        }
    }
    assert!(differences.is_empty(), "{}", differences.join("\n"));
}
