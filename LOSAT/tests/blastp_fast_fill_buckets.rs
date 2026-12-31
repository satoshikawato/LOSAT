//! blastp-fast's flat compressed table filled by buckets of cells (`LOSAT_X_BPFFILL`,
//! `src/algorithm/tblastx/lookup/x_clut_direct.rs` `x_try_build_flat_by_buckets`) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175
//! The switch is in the strict set (on unless it is `0`). The bucket fill builds the table of the
//! count-and-fill builder slot for slot (the lib test `x_bucket_fill_is_the_count_and_fill_build`),
//! so the property under test is that the report does not depend on it, for subjects read from
//! FASTA (`-subject`) and from a database (`-db`). That reports equal NCBI's is the business of the
//! BLASTP fixtures. `LOSAT_X_REACH` shows the side each run took: at one thread (and at any thread
//! count in a build without the `parallel` feature) the serial builder runs and takes the bucket
//! fill (its other side needs a query of 2^22 letters or more given to one table); at two threads
//! the pool builds the table and no side is recorded, nor with the reference compressed table
//! (`LOSAT_X_BPCLUT=0`) or with exact blastp, which builds no compressed table.
//!
//! The dense query is the first 30 proteins of AP027131 (9,948 residues; its table uses 30.9 % of
//! the cells, cells of more than 5 offsets among them), the sparse one its first protein (455
//! residues; 1.66 %); the subjects are the first 150 proteins of the related AP027133.

use std::path::PathBuf;

use crate::support::{
    fasta, first_records, losat, makeblastdb, scratch, LosatCommand, Reach, Run, TempPath,
};

const SWITCH: &str = "LOSAT_X_BPFFILL";
const OFF: (&str, &str) = ("LOSAT_X_BPFFILL", "0");
const REFERENCE_TABLE: (&str, &str) = ("LOSAT_X_BPCLUT", "0");

/// The inputs of the searches, removed when dropped.
struct Inputs {
    _dir: TempPath,
    dense: PathBuf,
    sparse: PathBuf,
    subject: PathBuf,
    db: String,
}

impl Inputs {
    fn new() -> Self {
        let dir = scratch("blastp_fast_fill_buckets_inputs");
        let dense = dir.join("dense.faa");
        let sparse = dir.join("sparse.faa");
        let subject = dir.join("subject.faa");
        std::fs::write(&dense, first_records(&fasta("AP027131.faa"), 30)).unwrap();
        std::fs::write(&sparse, first_records(&fasta("AP027131.faa"), 1)).unwrap();
        std::fs::write(&subject, first_records(&fasta("AP027133.faa"), 150)).unwrap();
        let db = makeblastdb(&subject, "prot", &dir.join("db"), &[]);
        Inputs {
            _dir: dir,
            dense,
            sparse,
            subject,
            db,
        }
    }
}

/// `blastp` with `env` and `LOSAT_X_REACH` set to a directory of its own: the run, and the reach
/// files that show the sides of the switch it recorded.
fn blastp(args: &[&str], env: &[(&str, &str)]) -> (Run, Reach) {
    let reach = Reach::new("fast_fill_buckets");
    let run = losat()
        .arg("blastp")
        .args(args)
        .vars(env)
        .vars(&[reach.var()])
        .run();
    (run, reach)
}

/// Default and `=0` give the same report and messages for blastp-fast on `-subject` and `-db` at 1
/// and 2 threads, and so does the reference compressed table on one case; the serial builder (one
/// thread, or a build without threads) takes the bucket fill, the pool's build (two threads) and the
/// reference table record no side, and `=0` records nothing.
#[test]
fn blastp_fast_reports_do_not_depend_on_the_bucket_fill() {
    let inputs = Inputs::new();
    let subject = inputs.subject.to_str().unwrap();
    let db = inputs.db.as_str();
    for (query, dense) in [(&inputs.dense, true), (&inputs.sparse, false)] {
        let query = query.to_str().unwrap();
        for (source, target) in [("-subject", subject), ("-db", db)] {
            for threads in ["1", "2"] {
                let case = format!("dense {dense} {source} n{threads}");
                let args = [
                    "-task",
                    "blastp-fast",
                    "-query",
                    query,
                    source,
                    target,
                    "-outfmt",
                    "6",
                    "-evalue",
                    "10",
                    "-num_threads",
                    threads,
                ];
                let (on, on_reach) = blastp(&args, &[]);
                assert_eq!(on.code, Some(0), "{case}: {}", on.stderr);
                assert!(!on.stdout.is_empty(), "{case}: no hits");
                let serial = threads == "1" || !cfg!(feature = "parallel");
                assert_eq!(
                    on_reach.sides(SWITCH),
                    (serial, false),
                    "{case}: default's side"
                );
                let mut arms = vec![("off", OFF)];
                if dense && source == "-subject" && threads == "1" {
                    arms.push(("reference table", REFERENCE_TABLE));
                }
                for (label, env) in arms {
                    let (run, reach) = blastp(&args, &[env]);
                    assert_eq!(run.code, Some(0), "{case} {label}: {}", run.stderr);
                    assert!(run.stdout == on.stdout, "{case} {label}: report differs");
                    assert_eq!(run.stderr, on.stderr, "{case} {label}: messages");
                    assert_eq!(reach.sides(SWITCH), (false, false), "{case} {label}: side");
                }
            }
        }
    }
}

/// Exact blastp builds no compressed table: the same report with `=0`, and no side recorded.
#[test]
fn exact_blastp_records_no_bucket_fill_side() {
    let inputs = Inputs::new();
    let args = [
        "-query",
        inputs.sparse.to_str().unwrap(),
        "-subject",
        inputs.subject.to_str().unwrap(),
        "-outfmt",
        "6",
    ];
    let (on, on_reach) = blastp(&args, &[]);
    assert_eq!(on.code, Some(0), "{}", on.stderr);
    assert!(!on.stdout.is_empty(), "no hits");
    assert_eq!(on_reach.sides(SWITCH), (false, false), "default's side");
    let (off, off_reach) = blastp(&args, &[OFF]);
    assert_eq!(off.code, Some(0), "{}", off.stderr);
    assert!(off.stdout == on.stdout, "report differs");
    assert_eq!(off_reach.sides(SWITCH), (false, false), "=0 records a side");
}
