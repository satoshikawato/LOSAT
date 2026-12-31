//! BLASTP `-culling_limit` (`src/algorithm/blastp/blast_engine/culling.rs`) on whole searches:
//! the option is read as NCBI reads it (non-negative, hexadecimal too, 0 is no culling), the
//! search with it culls (the preliminary writer and the pipe of `hspfilter_culling.c`), and the
//! report does not depend on the thread count or on the subject source (`-subject` or `-db`). That the bytes equal NCBI's
//! is the business of the parity probe (`O3b`); the unit tests of `culling.rs` pin the key, the
//! length of the tree, the shape of the final hit list and the order of the pipe.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/hspfilter_culling.c (the 300 subjects of
//! `e2e_many_subject.faa` hold related proteins; NCBI 2.17.0 keeps 300 / 1 / 2 / 5 rows of
//! them with no limit / 1 / 2 / 5, outfmt 6).

use std::path::PathBuf;

use crate::support::{fasta, losat, makeblastdb, scratch, LosatCommand, Run, TempPath};

fn fixture(name: &str) -> PathBuf {
    fasta("outfmt0").join(name)
}

/// The subject database of the fixture, in a directory of its own.
struct Db {
    _dir: TempPath,
    name: String,
}

impl Db {
    fn new() -> Self {
        let dir = scratch("blastp_culling");
        let name = makeblastdb(
            &fixture("e2e_many_subject.faa"),
            "prot",
            &dir.join("many"),
            &[],
        );
        Db { _dir: dir, name }
    }
}

fn subject_search(extra: &[&str], env: &[(&str, &str)]) -> Run {
    losat()
        .arg("blastp")
        .query(fixture("e2e_many_query.faa"))
        .subject(fixture("e2e_many_subject.faa"))
        .args(["-outfmt", "6"])
        .args(extra)
        .vars(env)
        .run()
}

fn db_search(db: &Db, extra: &[&str], env: &[(&str, &str)]) -> Run {
    losat()
        .arg("blastp")
        .query(fixture("e2e_many_query.faa"))
        .db(&db.name)
        .args(["-outfmt", "6"])
        .args(extra)
        .vars(env)
        .run()
}

fn rows(run: &Run) -> usize {
    assert_eq!(run.code, Some(0), "{}", run.stderr);
    run.text().lines().count()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3292-3333: `-culling_limit` is an integer
// with the constraint `>= 0`; the parser reads hexadecimal values (blastn's fixture
// `culling.hex_0x2`) and a negative or non-numeric value is an argument error.
#[test]
fn the_option_is_read_as_ncbi_reads_it() {
    for (value, expected) in [("0", 300), ("1", 1), ("2", 2), ("0x2", 2)] {
        let run = subject_search(&["-culling_limit", value], &[]);
        assert_eq!(rows(&run), expected, "{value}");
    }
    for bad in ["-1", "1.5", "abc", "2147483648"] {
        let run = subject_search(&["-culling_limit", bad], &[]);
        assert_eq!(run.code, Some(1), "{bad}: {}", run.stderr);
        assert!(
            !run.stderr.contains("is not supported by"),
            "{bad}: {}",
            run.stderr
        );
    }
}

// NCBI `SetCullingLimit` of 0 is ignored: the report is the one without the option.
#[test]
fn a_limit_of_zero_is_no_culling() {
    let none = subject_search(&[], &[]);
    let zero = subject_search(&["-culling_limit", "0"], &[]);
    assert_eq!(none.stdout, zero.stdout);
    assert_eq!(rows(&none), 300);
}

// hspfilter_culling.c: with a limit of 1 or 2 the related subjects are dominated by the best
// HSPs of the query's tree, in the preliminary stage and again after the traceback.
#[test]
fn the_limit_culls_the_related_subjects() {
    assert_eq!(rows(&subject_search(&["-culling_limit", "1"], &[])), 1);
    assert_eq!(rows(&subject_search(&["-culling_limit", "2"], &[])), 2);
    assert_eq!(rows(&subject_search(&["-culling_limit", "5"], &[])), 5);
}

// The report does not depend on the thread count or on the subject source.
#[test]
fn the_report_is_the_same_at_every_thread_count_and_source() {
    let db = Db::new();
    for limit in ["1", "2", "5"] {
        let reference = subject_search(&["-culling_limit", limit], &[]);
        assert_eq!(rows(&reference), limit.parse::<usize>().unwrap());
        for threads in ["1", "4", "8", "16"] {
            let args = ["-culling_limit", limit, "-num_threads", threads];
            let subject = subject_search(&args, &[]);
            assert_eq!(
                subject.stdout, reference.stdout,
                "{limit} -subject {threads}"
            );
            let database = db_search(&db, &args, &[]);
            assert_eq!(database.stdout, reference.stdout, "{limit} -db {threads}");
        }
    }
}

// A query split into chunks has a writer for each chunk (CHUNK_SIZE as NCBI's environment
// variable): the query of the fixture is shorter than the chunk, so every chunk size runs the
// same search; this pins that a split search with the option runs and reports.
#[test]
fn a_split_query_search_runs_with_the_option() {
    let split = subject_search(
        &["-culling_limit", "1"],
        &[("CHUNK_SIZE", "100"), ("OVERLAP_CHUNK_SIZE", "20")],
    );
    assert!(rows(&split) >= 1);
}
