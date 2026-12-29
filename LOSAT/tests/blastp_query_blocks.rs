//! The blastp search in blocks of whole query batches with `LOSAT_X_BPQBLOCK`
//! (`src/algorithm/blastp/x_query_blocks.rs`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on by default, with blocks of
//! 50,000 query letters, unless its variable is `0`; a positive number in the variable sets the
//! size of a block. With it on, a search
//! whose only report is tabular format 6 searches its queries block by block and writes each
//! block's rows before it searches the next block (also outfmt 0 and 7 and the other formats:
//! `blastp_query_blocks_fmt.rs`). Every test states the default it runs with:
//! these tests compare the rows with the search of all queries (`LOSAT_X_BPQBLOCK=0`) and check,
//! from the `[TIMING] blastp_total` lines that each search of a query set prints with
//! `LOSAT_TIMING`, that the block path ran (a search per block, more than the reference's) or did
//! not (the same number), not only that the report is equal. `BATCH_SIZE` (NCBI's query batch
//! size) makes small batches, so that a few queries make several batches and blocks. The same
//! comparisons run with `-db` on a database of the subject proteome made with `losat makeblastdb`.
//!
//! The searches run four of the fixture's 101 queries (`queries`), except the default test's
//! (blocks of 50,000 letters need all of them) and the split batch's (five, `queries_with_split`).
//! The block plan reads no other size whose outcome the four change (it needs more than one block,
//! the `Int8` search space of the database and the longest query, the diagonal table's window, the
//! batches' split sizes and, for blastp-fast, their words: the table's build closes a block on them
//! at a batch boundary, `x_cut_in_build`). Two rules of other default switches that read sizes are
//! not reached by the four: a table built ahead that passes the largest before it by more than a
//! half (`LOSAT_X_BPLKPAHEAD`: `blastp_lookup_ahead.rs`) and several redo windows that end inside
//! queries (`LOSAT_X_BPREDOPAR`: the default test, `blastp_redo_par.rs`).
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-287

use std::ffi::OsStr;
use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::{worker_log_if_unset, TempFile};

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

const SWITCH_OFF: (&str, &str) = ("LOSAT_X_BPQBLOCK", "0");
/// The batches of `queries`: {BDT62581.1}, {BDT62582.1, BDT62583.1}, {BDT62584.1} (a batch takes
/// records while it holds fewer letters).
const BATCH: (&str, &str) = ("BATCH_SIZE", "500");
/// `LOSAT_X_BPQBLOCK` for blocks of several batches of `queries` (a block takes batches while it
/// holds fewer letters): {BDT62581.1 to BDT62583.1} (1,595 letters) and {BDT62584.1}. `1` makes a
/// block per batch, three.
const TWO_BLOCKS: &str = "1000";
const EXACT: &[&str] = &["-outfmt", "6"];
const FAST: &[&str] = &["-task", "blastp-fast", "-outfmt", "6"];

/// The queries of the searches here but the default test's, in a directory of the test `tag` (the
/// tests run at once; the test removes it): four consecutive records of `MeenMJNV.faa`, BDT62581.1
/// (698 letters, one subject), BDT62582.1 (268, another), BDT62583.1 (629, no hits) and BDT62584.1
/// (944, five subjects), three batches of `BATCH`. One search costs 0.1-0.25 CPU s (one of all 101
/// queries 2-8 s).
fn queries(tag: &str) -> PathBuf {
    let text = std::fs::read_to_string(fixture("MeenMJNV.faa")).unwrap();
    let records: Vec<String> = text
        .split('>')
        .filter(|record| !record.is_empty())
        .map(|record| format!(">{record}"))
        .collect();
    let first = records
        .iter()
        .position(|record| record.starts_with(">BDT62581.1 "))
        .expect("the record is in the fixture");
    let dir = std::env::temp_dir().join(format!("losat-bpqblock-q-{tag}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("queries.faa");
    std::fs::write(&path, records[first..first + 4].concat()).unwrap();
    path
}

/// NCBI's query chunk size for `queries_with_split`: its batch of 3,131 letters is split into two
/// chunks of 1,616 (`calculate_num_chunks`, overlap 100), which NCBI does not split again.
const SPLIT: (&str, &str) = ("CHUNK_SIZE", "1500");

/// The queries of `queries` with BDT62547.1 (3,131 letters, rows across both of its chunks) after
/// BDT62581.1: the batches of `BATCH` are {BDT62581.1}, {BDT62547.1}, {BDT62582.1, BDT62583.1} and
/// {BDT62584.1}, the second split with `SPLIT`; blocks of `TWO_BLOCKS` letters are {BDT62581.1,
/// BDT62547.1} and the other three, so the split batch comes after a batch of its block.
fn queries_with_split(tag: &str) -> PathBuf {
    let path = queries(tag);
    let text = std::fs::read_to_string(fixture("MeenMJNV.faa")).unwrap();
    let long = text
        .split('>')
        .find(|record| record.starts_with("BDT62547.1 "))
        .map(|record| format!(">{record}"))
        .expect("the record is in the fixture");
    let four = std::fs::read_to_string(&path).unwrap();
    let second = four[1..].find('>').expect("four records") + 1;
    std::fs::write(
        &path,
        format!("{}{long}{}", &four[..second], &four[second..]),
    )
    .unwrap();
    path
}

/// The blocks of `queries` in blocks of `letters`.
fn blocks(letters: &str) -> usize {
    match letters {
        "1" => 3,
        TWO_BLOCKS => 2,
        _ => unreachable!("blocks of {letters}"),
    }
}

/// One blastp run of `query` against the subject proteome (the fixture pair is two related
/// nimavirus proteomes) with the given variables as its only `LOSAT_*` variables that choose a code
/// path, and `extra` arguments.
fn blastp(
    query: &Path,
    threads: u32,
    vars: &[(&str, &str)],
    extra: &[&str],
) -> (Vec<u8>, usize, Option<TempFile>) {
    let subject = fixture("MejoMJNV.faa");
    blastp_against(
        query,
        &[OsStr::new("-subject"), subject.as_os_str()],
        threads,
        vars,
        extra,
    )
}

/// `blastp` with the subject arguments `subject` (`-subject FILE` or `-db NAME`).
/// `LOSAT_BLASTX_WORKER_LOG` stays: a binary built with the `blastx-worker-probe` feature
/// (`cargo test --all-features`, as in CI) needs that file name as soon as a search has more
/// than one thread, and it selects nothing; without the caller's value a file of the tests is
/// named. `BATCH_SIZE` is the test's own. The run must exit
/// with 0. Returns the standard output and the number of `[TIMING] blastp_total` lines.
fn blastp_against(
    query: &Path,
    subject: &[&OsStr],
    threads: u32,
    vars: &[(&str, &str)],
    extra: &[&str],
) -> (Vec<u8>, usize, Option<TempFile>) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG")
            || text == "BATCH_SIZE"
            || text == "CHUNK_SIZE"
            || text == "OVERLAP_CHUNK_SIZE"
        {
            command.env_remove(name);
        }
    }
    let log = worker_log_if_unset(&mut command, "blastp_query_blocks_worker");
    let output = command
        .arg("blastp")
        .arg("-query")
        .arg(query)
        .args(subject)
        .args(["-evalue", "0.001"])
        .args(["-num_threads", &threads.to_string()])
        .args(extra)
        .env("LOSAT_TIMING", "1")
        .envs(vars.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success(),
        "{vars:?} threads {threads}: {stderr}"
    );
    let searches = stderr
        .lines()
        .filter(|line| line.starts_with("[TIMING] blastp_total:"))
        .count();
    (output.stdout, searches, log)
}

/// Each case (the task's arguments, the threads, the block letters): its rows in blocks of
/// `queries` are the rows of the search of all of them at the same thread count, from one search
/// per block (the reference: one).
fn assert_block_rows(query: &Path, subject: &[&OsStr], cases: &[(&[&str], u32, &str)]) {
    for &(task, threads, letters) in cases {
        let what = format!(
            "{:?} {task:?} threads {threads} blocks of {letters}",
            subject[0]
        );
        let (reference, reference_searches, _log) =
            blastp_against(query, subject, threads, &[BATCH, SWITCH_OFF], task);
        assert!(!reference.is_empty(), "the fixture pair has rows");
        assert_eq!(reference_searches, 1, "{what}: the reference");
        let (rows, searches, _log) = blastp_against(
            query,
            subject,
            threads,
            &[BATCH, ("LOSAT_X_BPQBLOCK", letters)],
            task,
        );
        assert!(rows == reference, "{what}: rows differ");
        assert_eq!(searches, blocks(letters), "{what}: searches");
    }
}

// The rows of the block search are the rows of the search of all queries. One case per path (CI
// time): each lookup table (exact blastp here, blastp-fast's compressed table below), one thread
// and four (the pool encodes the subjects for all blocks, `x_bp_encode_block_subjects`, and
// computes the contexts' Karlin blocks), blocks of one batch (`1`) and of several (`TWO_BLOCKS`).
// Each combination of the three runs once: with `-subject` here and below, and with `-db` in
// `database_blocks_write_the_rows_of_the_search_of_all_queries`. NCBI's default batches (10,000
// letters) take the same paths with fewer blocks (the default test: the fixture's queries split
// none of them, a split needs a batch of at least 19,800 letters, `calculate_num_chunks`).
#[test]
fn blocks_write_the_rows_of_the_search_of_all_queries() {
    let subject = fixture("MejoMJNV.faa");
    let subject = [OsStr::new("-subject"), subject.as_os_str()];
    let query = queries("rows");
    assert_block_rows(&query, &subject, &[(EXACT, 1, "1"), (EXACT, 4, TWO_BLOCKS)]);
    std::fs::remove_dir_all(query.parent().unwrap()).unwrap();
}

// blastp-fast's compressed lookup table: each block builds its own (exactness argument for the
// compressed scan in `x_query_blocks.rs`); with the defaults a block closes in the table's build
// (`x_cut_in_build`, at a batch boundary), with no count of its batches' words before it.
#[test]
fn blastp_fast_blocks_write_the_rows_of_the_search_of_all_queries() {
    let subject = fixture("MejoMJNV.faa");
    let subject = [OsStr::new("-subject"), subject.as_os_str()];
    let query = queries("fast");
    assert_block_rows(&query, &subject, &[(FAST, 1, TWO_BLOCKS), (FAST, 4, "1")]);
    std::fs::remove_dir_all(query.parent().unwrap()).unwrap();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:219-283
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:206-215
// A batch that NCBI splits (`CHUNK_SIZE`) inside a block: the block's search searches the batch's
// chunks, each with its own lookup table, after the block's batch before it; the block's own
// table holds no word of the split batch and is freed before the chunks (`CallTableWords`). The
// rows are the rows of the search of all queries, from one search per block. Each lookup table:
// exact blastp at one thread, blastp-fast at four (which builds the next block's table ahead).
#[test]
fn a_split_batch_in_a_block_writes_the_rows_of_the_search_of_all_queries() {
    let subject = fixture("MejoMJNV.faa");
    let subject = [OsStr::new("-subject"), subject.as_os_str()];
    let query = queries_with_split("split");
    for (task, threads) in [(EXACT, 1), (FAST, 4)] {
        let what = format!("{task:?} threads {threads}");
        let (reference, reference_searches, _log) =
            blastp_against(&query, &subject, threads, &[BATCH, SPLIT, SWITCH_OFF], task);
        assert!(
            String::from_utf8_lossy(&reference)
                .lines()
                .any(|row| row.starts_with("BDT62547.1\t")),
            "{what}: the split query has rows"
        );
        let (rows, searches, _log) = blastp_against(
            &query,
            &subject,
            threads,
            &[BATCH, SPLIT, ("LOSAT_X_BPQBLOCK", TWO_BLOCKS)],
            task,
        );
        assert!(rows == reference, "{what}: rows differ");
        assert_eq!(
            searches,
            reference_searches + 1,
            "{what}: a search per block (two)"
        );
    }
    std::fs::remove_dir_all(query.parent().unwrap()).unwrap();
}

// With a lowered threshold blastp-fast's blocks also close on the words of their tables, in the
// table's build (`x_cut_in_build`; `x_bp_compressed_block_pass1` in `x_clut_block.rs` makes the
// cut): at `-threshold 7` the first two batches of `queries` hold more words than four per backbone
// cell plus the largest batch's, so the blocks of `TWO_BLOCKS` letters become a block per batch
// (three searches, at `-threshold 9` they stay two), and the rows are those of the search of all
// queries. Four threads. (`LOSAT_X_BPFFILL=0` counts the words before the blocks, `x_word_blocks`:
// the unit tests of that function.)
#[test]
fn blastp_fast_blocks_close_on_the_words_of_a_lowered_threshold() {
    let subject = fixture("MejoMJNV.faa");
    let subject = [OsStr::new("-subject"), subject.as_os_str()];
    let query = queries("words");
    let task: &[&str] = &["-task", "blastp-fast", "-threshold", "7", "-outfmt", "6"];
    let (reference, reference_searches, _log) =
        blastp_against(&query, &subject, 4, &[BATCH, SWITCH_OFF], task);
    assert!(!reference.is_empty(), "the fixture pair has rows");
    assert_eq!(reference_searches, 1, "the reference");
    let (rows, searches, _log) = blastp_against(
        &query,
        &subject,
        4,
        &[BATCH, ("LOSAT_X_BPQBLOCK", TWO_BLOCKS)],
        task,
    );
    assert!(rows == reference, "rows differ");
    assert_eq!(searches, blocks("1"), "a block per batch");
    std::fs::remove_dir_all(query.parent().unwrap()).unwrap();
}

#[test]
fn blocks_write_the_rows_to_one_output_file() {
    let dir = std::env::temp_dir().join(format!("losat-bpqblock-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("rows.tsv");
    let path_text = path.to_str().unwrap();
    let custom = "6 qseqid sseqid pident length evalue bitscore qlen slen";
    let query = queries("out");
    let (reference, _, _log) = blastp(&query, 1, &[BATCH, SWITCH_OFF], &["-outfmt", custom]);
    let (stdout, searches, _log) = blastp(
        &query,
        1,
        &[BATCH, ("LOSAT_X_BPQBLOCK", "1")],
        &["-outfmt", custom, "-out", path_text],
    );
    assert!(stdout.is_empty());
    assert_eq!(searches, blocks("1"));
    assert!(
        std::fs::read(&path).unwrap() == reference,
        "the -out file differs"
    );
    std::fs::remove_dir_all(&dir).unwrap();
    std::fs::remove_dir_all(query.parent().unwrap()).unwrap();
}

// One block (a block size above the queries' letters) takes the search of all queries, for outfmt
// 6 and 7 (the block search of outfmt 7 with several blocks: `blastp_query_blocks_fmt.rs`).
#[test]
fn one_block_takes_the_search_of_all_queries() {
    let query = queries("other");
    // Four threads: the one block's reports run after its search on the block's thread, beside no
    // search (`x_block_overlap::x_last_tail`).
    for (letters, outfmt, threads) in [
        ("100000000", "6", 1),
        ("100000000", "7", 1),
        ("100000000", "7", 4),
    ] {
        let (reference, reference_searches, _log) =
            blastp(&query, threads, &[BATCH, SWITCH_OFF], &["-outfmt", outfmt]);
        let (report, searches, _log) = blastp(
            &query,
            threads,
            &[BATCH, ("LOSAT_X_BPQBLOCK", letters)],
            &["-outfmt", outfmt],
        );
        assert!(
            report == reference,
            "outfmt {outfmt} blocks of {letters}: the report differs"
        );
        assert_eq!(
            searches, reference_searches,
            "outfmt {outfmt} blocks of {letters}: not the search of all queries"
        );
    }
    std::fs::remove_dir_all(query.parent().unwrap()).unwrap();
}

// The search strategy that `-export_search_strategy` writes (a request per batch, with the
// batch's searched space) is the strategy of the search of all queries when each block's final
// stage and reports run beside the next block's search (`x_block_overlap`: a block's search sets
// the searched spaces of its requests, which its reports write), at one thread (one after the
// other) and at four (beside), in blocks of one batch and of several.
#[test]
fn the_blocks_export_the_search_strategy_of_the_search_of_all_queries() {
    let query = queries("strategy");
    let dir = query.parent().unwrap().to_path_buf();
    let strategy_of = |threads: u32, vars: &[(&str, &str)], name: &str| {
        let file = dir.join(name);
        let (rows, searches, _log) = blastp(
            &query,
            threads,
            vars,
            &[
                "-outfmt",
                "6",
                "-export_search_strategy",
                file.to_str().expect("a UTF-8 temporary path"),
            ],
        );
        let strategy = std::fs::read(&file).expect("the strategy file");
        (rows, searches, strategy)
    };
    for (threads, letters) in [(1, "1"), (4, "1"), (4, TWO_BLOCKS)] {
        let what = format!("threads {threads} blocks of {letters}");
        let (reference, reference_searches, reference_strategy) =
            strategy_of(threads, &[BATCH, SWITCH_OFF], "all.asn");
        assert_eq!(reference_searches, 1, "{what}: the reference");
        assert!(!reference_strategy.is_empty(), "{what}: a strategy");
        let (rows, searches, strategy) = strategy_of(
            threads,
            &[BATCH, ("LOSAT_X_BPQBLOCK", letters)],
            "blocks.asn",
        );
        assert!(rows == reference, "{what}: rows differ");
        assert_eq!(searches, blocks(letters), "{what}: searches");
        assert!(
            strategy == reference_strategy,
            "{what}: the strategy differs"
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// One blastp run with unified P-values (`-comp_based_stats 2u`, outfmt 6, one thread) of a query
/// file of `tests/fasta/x5` against the proteome `PajaWSV.faa`, in batches of `batch` letters and
/// blocks of `block`: the exit status, the standard output, the lines of the standard error that
/// are LOSAT's refusal, and the number of searches (`[TIMING] blastp_total` lines).
fn blastp_unified_p(
    query: &str,
    batch: &str,
    block: &str,
    extra: &[&str],
) -> (Option<i32>, Vec<u8>, Vec<String>, usize) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG")
            || text == "BATCH_SIZE"
            || text == "CHUNK_SIZE"
            || text == "OVERLAP_CHUNK_SIZE"
        {
            command.env_remove(name);
        }
    }
    let _log = worker_log_if_unset(&mut command, "blastp_query_blocks_worker");
    let output = command
        .arg("blastp")
        .arg("-query")
        .arg(fixture(query))
        .arg("-subject")
        .arg(fixture("PajaWSV.faa"))
        .args(["-comp_based_stats", "2u", "-outfmt", "6"])
        .args(["-num_threads", "1"])
        .args(extra)
        .env("LOSAT_TIMING", "1")
        .env("BATCH_SIZE", batch)
        .env("LOSAT_X_BPQBLOCK", block)
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    let searches = stderr
        .lines()
        .filter(|line| line.starts_with("[TIMING] blastp_total:"))
        .count();
    let refusals = stderr
        .lines()
        .filter(|line| line.contains("unified P-values"))
        .map(str::to_owned)
        .collect();
    (output.status.code(), output.stdout, refusals, searches)
}

// Unified P-values (`-comp_based_stats 2u`). LOSAT refuses a query batch in which a query is
// followed by one without a search space (PD-LOSAT-NCBI-DEFECTS), after the reports of the
// batches before (`ErrorAfterBatchReports`): in the block search the refusal is the block's that
// holds the batch, after the reports of the blocks before, as the search of all queries writes it.
// With `-searchsp` or without, the search runs in blocks (the order of this refusal and a later
// `-use_sw_tback` failure in one block: `tests/blastp_sw_tback.rs`
// `d_e_x5_a_later_blocks_failure_is_written_as_in_one_search`). No NCBI counterpart: the block
// search is LOSAT's.
#[test]
fn unified_p_values_without_a_search_space_are_refused_in_their_block_as_in_one_search() {
    // `x5/aba2x.faa` in batches of 140 letters: {A, B}, then {A again, 50 X}, which is refused
    // after the rows of the first batch, the same with blocks of one batch (`1`) and without.
    let reference = blastp_unified_p("x5/aba2x.faa", "140", "0", &[]);
    assert_eq!(reference.0, Some(1), "{:?}", reference.2);
    assert!(
        !reference.1.is_empty(),
        "the rows of the batch before the refused one"
    );
    assert!(
        reference.2.len() == 1
            && reference.2[0].contains("for query again_BDT63085.1, which is followed")
            && reference.2[0].contains("(allx: no residue that can be scored"),
        "{:?}",
        reference.2
    );
    let blocks = blastp_unified_p("x5/aba2x.faa", "140", "1", &[]);
    assert_eq!(blocks.0, reference.0);
    assert!(
        blocks.1 == reference.1,
        "the rows before the refusal differ"
    );
    assert_eq!(blocks.2, reference.2);

    // `x5/ab.faa` in batches of 100 letters: {A}, {B}; nothing to refuse. With `-searchsp` and
    // without, a search per block.
    for (extra, block_searches) in [
        (&[][..], 2),
        (&["-searchsp", "100000000", "-evalue", "1000"][..], 2),
    ] {
        let reference = blastp_unified_p("x5/ab.faa", "100", "0", extra);
        let blocks = blastp_unified_p("x5/ab.faa", "100", "1", extra);
        assert_eq!(reference.0, Some(0), "{extra:?}");
        assert_eq!(blocks.0, Some(0), "{extra:?}");
        assert!(!reference.1.is_empty(), "{extra:?}: the queries have rows");
        assert!(blocks.1 == reference.1, "{extra:?}: rows differ");
        assert_eq!(reference.3, 1, "{extra:?}: the reference");
        assert_eq!(blocks.3, block_searches, "{extra:?}: searches");
    }
}

// The default: with no variable the block is 50,000 query letters (the fixture's queries have
// 77,448: two blocks), and `LOSAT_X_BPQBLOCK=0` searches all queries together. How a value
// switch reads its variable (a value that is not a positive number is the built-in size) is
// `state` and `given`, unit-tested in `src/utils/xswitch.rs`. The only test of all 101 queries
// here, in `BATCH_SIZE` 3000 (21 batches). `x_bp_qblock` is one value, read by the block plan for
// `-subject` and `-db` alike (`-db` in blocks: below).
#[test]
fn the_default_searches_in_blocks_of_50000_letters() {
    let threads = 4;
    let all = fixture("MeenMJNV.faa");
    let batch = ("BATCH_SIZE", "3000");
    let (reference, reference_searches, _log) = blastp(&all, threads, &[batch, SWITCH_OFF], EXACT);
    assert!(!reference.is_empty(), "the fixture pair has rows");
    let (rows, searches, _log) = blastp(&all, threads, &[batch], EXACT);
    assert!(rows == reference, "the default: rows differ");
    assert_eq!(
        searches,
        reference_searches + 1,
        "the default: two blocks of at least 50,000 letters"
    );
}

/// A protein database of the subject proteome, made with `losat makeblastdb` in a directory of the
/// test (`tag` names it); returns the database name.
fn subject_database(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("losat-bpqblock-db-{tag}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let name = dir.join("MejoMJNV");
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .arg("makeblastdb")
        .arg("-in")
        .arg(fixture("MejoMJNV.faa"))
        .args(["-dbtype", "prot"])
        .arg("-out")
        .arg(&name)
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    name
}

// `-db`: the database's subjects are searched one after the other on one diagonal table
// (exactness argument in `x_query_blocks.rs`), and each block's call checks the definition lines
// of the subjects it reports before its own first byte (decision X-98-1). The combinations of
// lookup table, threads and block letters that `-subject` does not run above.
#[test]
fn database_blocks_write_the_rows_of_the_search_of_all_queries() {
    let db = subject_database("rows");
    let subject = [OsStr::new("-db"), db.as_os_str()];
    let query = queries("db-rows");
    assert_block_rows(
        &query,
        &subject,
        &[
            (EXACT, 1, TWO_BLOCKS),
            (EXACT, 4, "1"),
            (FAST, 1, "1"),
            (FAST, 4, TWO_BLOCKS),
        ],
    );
    std::fs::remove_dir_all(db.parent().unwrap()).unwrap();
    std::fs::remove_dir_all(query.parent().unwrap()).unwrap();
}

// The exact blastp search with `-db`, in blocks and in the search of all queries: the rows of the
// search with `LOSAT_X_BPGAP` and the block search off (`EXACT_OFF`) against the default's. The
// runs at the default's block size are in `TWO_BLOCKS` here (the default size needs all 101
// queries: `the_default_searches_in_blocks_of_50000_letters`). One case per path: the runs at four
// threads, and at one thread the default in blocks of one letter (whose `-db` subject loop at one
// thread is sequential, `database.rs` `search_blocks`). The experiments' thread gates are left to
// their own tests; the default in blocks at one thread with `-db`:
// `database_blocks_write_the_rows_...` above.
#[test]
fn database_search_with_the_exact_blastp_experiments() {
    const EXACT_OFF: [(&str, &str); 3] = [BATCH, ("LOSAT_X_BPGAP", "0"), SWITCH_OFF];
    let db = subject_database("exact");
    let subject = [OsStr::new("-db"), db.as_os_str()];
    let query = queries("exact");
    let two_blocks = ("LOSAT_X_BPQBLOCK", TWO_BLOCKS);
    /// A run's variables and its searches.
    type Run<'a> = (Vec<(&'a str, &'a str)>, usize);
    let cases: [(u32, Vec<Run>); 2] = [
        (
            4,
            vec![
                (vec![BATCH, two_blocks], blocks(TWO_BLOCKS)),
                (vec![BATCH, SWITCH_OFF], 1),
            ],
        ),
        (
            1,
            vec![(vec![BATCH, ("LOSAT_X_BPQBLOCK", "1")], blocks("1"))],
        ),
    ];
    for (threads, runs) in &cases {
        let threads = *threads;
        let (reference, reference_searches, _log) =
            blastp_against(&query, &subject, threads, &EXACT_OFF, EXACT);
        assert_eq!(
            reference_searches, 1,
            "-db threads {threads}: the reference"
        );
        for (vars, expected) in runs {
            let (rows, searches, _log) = blastp_against(&query, &subject, threads, vars, EXACT);
            assert!(
                rows == reference,
                "-db threads {threads} {vars:?}: rows differ"
            );
            assert_eq!(
                searches, *expected,
                "-db threads {threads} {vars:?}: searches"
            );
        }
    }
    std::fs::remove_dir_all(db.parent().unwrap()).unwrap();
    std::fs::remove_dir_all(query.parent().unwrap()).unwrap();
}

/// One blastp run of `query` against the database `tests/db_search/nz_reppo` (line DBID L1d) with
/// `BLASTDB` the taxonomy database `taxdb` of `tests/seqdb/taxdb`, one query per batch,
/// `LOSAT_X_BPQBLOCK` = `blocks` (`1`: blocks of one batch, the default is on; `0`: the search of
/// all queries) and outfmt `outfmt`: the exit code, the standard output, the standard error
/// without its `[TIMING]` lines and the number of `[TIMING] blastp_total` lines.
fn blastp_xml2_cache(
    query: &Path,
    taxdb: &str,
    outfmt: &str,
    blocks: &str,
) -> (Option<i32>, Vec<u8>, String, usize) {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG")
            || text.starts_with("BLAST")
            || text == "BATCH_SIZE"
            || text == "PRE_FETCH_SEQS_LIMIT"
        {
            command.env_remove(name);
        }
    }
    let output = command
        .arg("blastp")
        .arg("-query")
        .arg(query)
        .arg("-db")
        .arg(root.join("tests/db_search/nz_reppo"))
        .args(["-seg", "no", "-comp_based_stats", "0", "-evalue", "1e-3"])
        .args(["-num_threads", "1", "-outfmt", outfmt])
        .env("BLASTDB", root.join("tests/seqdb/taxdb").join(taxdb))
        .env("BATCH_SIZE", "1")
        .env("LOSAT_X_BPQBLOCK", blocks)
        .env("LOSAT_TIMING", "1")
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr);
    let searches = stderr
        .lines()
        .filter(|line| line.starts_with("[TIMING] blastp_total:"))
        .count();
    let messages = stderr
        .lines()
        .filter(|line| !line.starts_with("[TIMING]"))
        .map(|line| format!("{line}\n"))
        .collect();
    (output.status.code(), output.stdout, messages, searches)
}

/// Line DBID L1d review 1 Low 1: the XML2 and JSON reports (outfmt 13 to 16) on a volume that
/// holds 99990, the damaged last entry of `offset_last_past_end`, and 150 of its slot of NCBI's
/// taxonomy cache (`nz_reppo`) follow that slot through the loads of every batch, and may be
/// refused at a batch whose prefetch NCBI orders by addresses, which can be in a later block.
/// `qx` (no hits) then `qN` (a1, 99990) make two blocks. Since line NP item O4b2-6 the damaged one
/// writes NCBI BLAST+ 2.17.0's two offset errors (its ordinal ids fix the order of the loads; row
/// `db.nz.cq.x.bp.reppo.b1.qx.16` freezes NCBI's bytes of this run) instead of a refusal. Since
/// the block search runs on every database (line RG-X item BP-MANYQ-MEM), the run searches the two
/// blocks one by one, with the exit code, bytes and messages of the search of all queries
/// (`LOSAT_X_BPQBLOCK=0`), on the damaged taxonomy database and on a healthy one.
#[test]
fn an_xml2_run_on_the_taxonomy_cache_slot_is_searched_in_blocks_as_in_one_search() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir = std::env::temp_dir().join(format!("losat-bpqblock-xml2cache-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let query = dir.join("queries.faa");
    let qx = std::fs::read_to_string(root.join("tests/db_search/nz_qx.faa")).unwrap();
    let rep = std::fs::read_to_string(root.join("tests/db_search/nz_rep_q.faa")).unwrap();
    let q_n: String = rep
        .lines()
        .take(2)
        .map(|line| format!("{line}\n"))
        .collect();
    assert!(q_n.starts_with(">qN\n"), "{q_n}");
    std::fs::write(&query, qx + &q_n).unwrap();
    for (taxdb, outfmt) in [
        ("good", "16"),
        ("offset_last_past_end", "15"),
        ("offset_last_past_end", "16"),
    ] {
        let (code, stdout, stderr, searches) = blastp_xml2_cache(&query, taxdb, outfmt, "1");
        let (one_code, one_stdout, one_stderr, one_searches) =
            blastp_xml2_cache(&query, taxdb, outfmt, "0");
        assert_eq!(code, Some(0), "{taxdb} outfmt {outfmt}: {stderr}");
        assert_eq!(searches, 2, "{taxdb} outfmt {outfmt}: two blocks");
        assert_eq!(
            one_searches, 1,
            "{taxdb} outfmt {outfmt}: the search of all queries"
        );
        assert_eq!(code, one_code, "{taxdb} outfmt {outfmt}");
        assert!(
            stdout == one_stdout,
            "{taxdb} outfmt {outfmt}: the bytes differ"
        );
        assert_eq!(stderr, one_stderr, "{taxdb} outfmt {outfmt}");
        assert!(!stdout.is_empty(), "{taxdb} outfmt {outfmt}");
        if taxdb == "good" {
            continue;
        }
        assert_eq!(
            stderr.matches("Offset error at end of taxdb file.").count(),
            2,
            "outfmt {outfmt}: {stderr}"
        );
        assert!(
            !stderr.contains("256-slot taxonomy cache"),
            "outfmt {outfmt}: {stderr}"
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
