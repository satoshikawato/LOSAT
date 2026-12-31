//! What blastp holds during its composition-based redo: the search's store of SEG-masked subject
//! ranges emptied after a window of the redo in windows once it holds the switch's number of
//! entries (`LOSAT_X_BPSEGWIN`, `src/algorithm/blastp/x_redo_par.rs` `x_bp_seg_win`), and the lookup table dropped before the
//! redo where no later block's build takes its vectors (`LOSAT_X_BPLKDROP`,
//! `src/algorithm/blastp/blast_engine.rs` `x_lookup_after_prelim`), and the vectors of a block's
//! table taken by the next block's own build where no table is built ahead (`LOSAT_X_BPLKREUSE`,
//! `src/algorithm/blastp/x_query_blocks.rs` `x_bp_aa_block_spare`), on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1635-1636
//! Both switches are in the strict set (on unless `0`) and change only what is kept in memory: a
//! masked range is a function of its subject, range and SEG parameters, so a window that masks a
//! range again gets the same bytes (the lib test
//! `windows_with_the_seg_store_emptied_after_each_equal_windows_with_one_store`), and nothing reads
//! the lookup table after the preliminary stage. So the property under test is that the report,
//! the messages and the exit code do not depend on them, with subjects read from FASTA (`-subject`)
//! and from a database (`-db`), at 1 and 2 threads. That reports equal NCBI's is the business of
//! the BLASTP fixtures. `LOSAT_X_REACH` shows the side each run took: the store is emptied where
//! the redo runs in windows (`LOSAT_X_BPREDOPAR`: more than one thread) and the store holds the
//! switch's number of entries after a window (built in 4,096; these searches hold fewer, and
//! `LOSAT_X_BPSEGWIN=2` empties it), and kept otherwise;
//! the table is dropped by a search of all queries and by the last blocks of the block search
//! (`LOSAT_X_BPQBLOCK`), and kept by a block whose table's vectors a later block's build takes
//! (more than one thread: the build ahead of the block after the next, `LOSAT_X_BPLKPAHEAD`; one
//! thread: the next block's own build, `LOSAT_X_BPLKREUSE`, which records its side per block
//! search: its own at one thread, the other where the tables are built ahead).
//!
//! The query is the first 30 proteins of AP027131 (9,948 residues: one query batch), the subjects
//! the first 150 proteins of the related AP027133. The block search reads the first 100 proteins
//! (30,926 residues), with `LOSAT_X_BPQBLOCK=1`: one block per query batch.

use std::path::PathBuf;

use crate::support::{
    expect_counts, fasta, losat, makeblastdb, record_texts, scratch, LosatCommand, Reach, TempPath,
};

const SEG_WIN: &str = "LOSAT_X_BPSEGWIN";
const LK_DROP: &str = "LOSAT_X_BPLKDROP";
const LK_REUSE: &str = "LOSAT_X_BPLKREUSE";
const BLOCKS: (&str, &str) = ("LOSAT_X_BPQBLOCK", "1");

/// Records `from..to` (0-based) of a FASTA file of `tests/fasta`, as text.
fn records(name: &str, from: usize, to: usize) -> String {
    record_texts(&fasta(name))[from..to].concat()
}

/// The inputs of the searches, in a directory of their own.
struct Inputs {
    _dir: TempPath,
    query: PathBuf,
    /// The first 100 proteins, for the block search.
    blocks_query: PathBuf,
    subject: PathBuf,
    db: PathBuf,
}

impl Inputs {
    fn new() -> Self {
        let dir = scratch("blastp_redo_memory");
        let query = dir.join("query.faa");
        let blocks_query = dir.join("blocks_query.faa");
        let subject = dir.join("subject.faa");
        std::fs::write(&query, records("AP027131.faa", 0, 30)).unwrap();
        std::fs::write(&blocks_query, records("AP027131.faa", 0, 100)).unwrap();
        std::fs::write(&subject, records("AP027133.faa", 0, 150)).unwrap();
        let db = dir.join("db");
        makeblastdb(&subject, "prot", &db, &[]);
        Inputs {
            _dir: dir,
            query,
            blocks_query,
            subject,
            db,
        }
    }
}

struct Run {
    stdout: Vec<u8>,
    stderr: String,
    code: Option<i32>,
    /// The sides each switch's run recorded: (new, ref) of `SEG_WIN`, `LK_DROP` and `LK_REUSE`.
    seg_win: (bool, bool),
    lk_drop: (bool, bool),
    lk_reuse: (bool, bool),
}

/// `blastp` with `env` and `LOSAT_X_REACH` set to a directory of its own.
fn blastp(args: &[&str], env: &[(&str, &str)]) -> Run {
    let reach = Reach::new("blastp_redo_memory");
    let run = losat()
        .arg("blastp")
        .args(args)
        .vars(env)
        .vars(&[reach.var()])
        .run();
    // A run that failed may have written no reach file: the tests assert its status first.
    let sides = |switch| match run.code {
        Some(0) => reach.sides(switch),
        _ => (false, false),
    };
    let (seg_win, lk_drop, lk_reuse) = (sides(SEG_WIN), sides(LK_DROP), sides(LK_REUSE));
    Run {
        stdout: run.stdout,
        stderr: run.stderr,
        code: run.code,
        seg_win,
        lk_drop,
        lk_reuse,
    }
}

/// Default, `LOSAT_X_BPSEGWIN=2` and `=0` give the same report and messages for exact blastp on
/// `-subject` and `-db` at 1 and 2 threads. The default keeps the store (fewer than 4,096
/// entries); `=2` empties it after a window at 2 threads (the redo in windows) and not at 1; `=0`
/// records nothing.
#[test]
fn blastp_reports_do_not_depend_on_emptying_the_seg_store_after_each_window() {
    let inputs = Inputs::new();
    let query = inputs.query.to_str().unwrap();
    let subject = inputs.subject.to_str().unwrap();
    let db = inputs.db.to_str().unwrap();
    for (source, target) in [("-subject", subject), ("-db", db)] {
        for threads in ["1", "2"] {
            let case = format!("{source} n{threads}");
            let args = [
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
            let on = blastp(&args, &[]);
            assert_eq!(on.code, Some(0), "{case}: {}", on.stderr);
            assert!(!on.stdout.is_empty(), "{case}: no hits");
            assert_eq!(on.seg_win, (false, true), "{case}: default's side");
            let windows = threads == "2";
            for (value, side) in [("2", (windows, !windows)), ("0", (false, false))] {
                let arm = blastp(&args, &[(SEG_WIN, value)]);
                assert_eq!(arm.code, Some(0), "{case} ={value}: {}", arm.stderr);
                assert!(arm.stdout == on.stdout, "{case} ={value}: report differs");
                assert_eq!(arm.stderr, on.stderr, "{case} ={value}: messages");
                assert_eq!(arm.seg_win, side, "{case} ={value}: side");
            }
        }
    }
}

/// Default and `LOSAT_X_BPLKDROP=0` give the same report and messages for exact blastp and
/// blastp-fast on `-subject` and `-db`: in one search of all queries at 1 and 2 threads, and in
/// blocks at 2 threads. The table is dropped before the redo by every search except exact blastp's
/// blocks whose table's vectors a later block's build takes (all but the last two). In blocks,
/// blastp-fast's table of every block but the last goes to the next block's build after the
/// preliminary stage, before the switch (item SC2d), so only the last block records a side: the
/// dropped one. `=0` records nothing.
#[test]
fn blastp_reports_do_not_depend_on_dropping_the_lookup_table_before_the_redo() {
    let inputs = Inputs::new();
    let subject = inputs.subject.to_str().unwrap();
    let db = inputs.db.to_str().unwrap();
    for task in ["blastp", "blastp-fast"] {
        for (source, target) in [("-subject", subject), ("-db", db)] {
            for (threads, blocks) in [("1", false), ("2", false), ("2", true)] {
                let query = if blocks {
                    inputs.blocks_query.to_str().unwrap()
                } else {
                    inputs.query.to_str().unwrap()
                };
                let case = format!("{task} {source} n{threads} blocks {blocks}");
                let args = [
                    "-task",
                    task,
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
                let env: &[(&str, &str)] = if blocks { &[BLOCKS] } else { &[] };
                let on = blastp(&args, env);
                assert_eq!(on.code, Some(0), "{case}: {}", on.stderr);
                assert!(!on.stdout.is_empty(), "{case}: no hits");
                let kept = blocks && task == "blastp";
                assert_eq!(on.lk_drop, (true, kept), "{case}: default's side");
                let off = blastp(&args, &[env, &[(LK_DROP, "0")]].concat());
                assert_eq!(off.code, Some(0), "{case} off: {}", off.stderr);
                assert!(off.stdout == on.stdout, "{case} off: report differs");
                assert_eq!(off.stderr, on.stderr, "{case} off: messages");
                assert_eq!(off.lk_drop, (false, false), "{case} off: side");
            }
        }
    }
}

/// Default and `LOSAT_X_BPLKREUSE=0` give the same report and messages for exact blastp on
/// `-subject` and `-db` in blocks, at 1 and 2 threads. At 1 thread each block's build takes the
/// vectors of the block before: every block but the last keeps its table to its search's end and
/// the last drops it before the redo (`LOSAT_X_BPLKDROP` records both sides; with `=0` every block
/// drops it). At 2 threads the tables are built ahead (`LOSAT_X_BPLKPAHEAD`), and the switch
/// records its other side. `=0` records nothing.
#[test]
fn blastp_reports_do_not_depend_on_reusing_the_vectors_of_the_block_before() {
    let inputs = Inputs::new();
    let query = inputs.blocks_query.to_str().unwrap();
    let subject = inputs.subject.to_str().unwrap();
    let db = inputs.db.to_str().unwrap();
    for (source, target) in [("-subject", subject), ("-db", db)] {
        for threads in ["1", "2"] {
            let case = format!("{source} n{threads}");
            let args = [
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
            let one = threads == "1";
            let on = blastp(&args, &[BLOCKS]);
            assert_eq!(on.code, Some(0), "{case}: {}", on.stderr);
            assert!(!on.stdout.is_empty(), "{case}: no hits");
            assert_eq!(on.lk_reuse, (one, !one), "{case}: default's side");
            assert_eq!(on.lk_drop, (true, true), "{case}: LK_DROP's sides");
            let off = blastp(&args, &[BLOCKS, (LK_REUSE, "0")]);
            assert_eq!(off.code, Some(0), "{case} off: {}", off.stderr);
            assert!(off.stdout == on.stdout, "{case} off: report differs");
            assert_eq!(off.stderr, on.stderr, "{case} off: messages");
            assert_eq!(off.lk_reuse, (false, false), "{case} off: side");
            assert_eq!(off.lk_drop, (true, !one), "{case} off: LK_DROP's sides");
        }
    }
}

/// The `kept=` and `reused=` counts of the `[X_STATS] WIDEPOOL` line in `stderr`: the backbones
/// and overflows of dropped tables of 4-letter words kept for the next build, and those a build
/// took (`src/algorithm/tblastx/lookup/x_pair_lut_wide.rs` `XWideBlocks`).
fn wide_blocks(stderr: &str) -> [u64; 2] {
    expect_counts(stderr, "[X_STATS] WIDEPOOL ", ["kept", "reused"])
}

/// Exact blastp `-word_size 4` in blocks at one thread: each block's table of 4-letter words,
/// dropped before the redo (`LOSAT_X_BPLKDROP`; its vectors are not reused), gives its mapped
/// backbone and overflow to the next block's build, which takes them, where they are mapped
/// (64-bit Linux with glibc); with `LOSAT_X_WIDEPOOL=0` none is kept. The reports are the same.
#[test]
fn word_size_4_tables_give_their_blocks_to_the_next_block_s_build() {
    let inputs = Inputs::new();
    let args = [
        "-query",
        inputs.blocks_query.to_str().unwrap(),
        "-subject",
        inputs.subject.to_str().unwrap(),
        "-word_size",
        "4",
        "-outfmt",
        "6",
        "-evalue",
        "10",
        "-num_threads",
        "1",
    ];
    let env = [BLOCKS, ("LOSAT_X_STATS", "1")];
    let on = blastp(&args, &env);
    assert_eq!(on.code, Some(0), "{}", on.stderr);
    assert!(!on.stdout.is_empty(), "no hits");
    let off = blastp(&args, &[&env[..], &[("LOSAT_X_WIDEPOOL", "0")]].concat());
    assert_eq!(off.code, Some(0), "off: {}", off.stderr);
    assert!(off.stdout == on.stdout, "off: report differs");
    let keeps = cfg!(all(
        target_os = "linux",
        target_env = "gnu",
        target_pointer_width = "64"
    ));
    let [kept, reused] = wide_blocks(&on.stderr);
    assert_eq!(
        (kept > 0, reused > 0),
        (keeps, keeps),
        "default: {kept} kept, {reused} reused"
    );
    assert_eq!(wide_blocks(&off.stderr), [0, 0], "LOSAT_X_WIDEPOOL=0");
}
