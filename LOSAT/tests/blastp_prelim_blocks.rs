//! The preliminary stage of blastp's search of all queries in blocks of whole query batches with
//! `LOSAT_X_BPQBLOCK` (`src/algorithm/blastp/blast_engine.rs`: `x_prelim_block_plan`;
//! `blast_engine/prelim_run.rs`: the block loop of `run_preliminary`, item SC8b-2).
//!
//! The reports that the block search (`blastp_query_blocks.rs`) does not write come from the search
//! of all queries: outfmt 10, 18 and 20, a custom outfmt 7 that reads more of `-db`'s definition
//! lines, `-query_loc`, and others. That search runs its preliminary stage block by block, each
//! block a call with its own lookup table, and joins the blocks' hit lists before the redo and the
//! reports, which run over all queries as after one table. These tests compare the standard output,
//! the standard error (without its `[TIMING]` lines) and the exit status with the search of all
//! queries with one table (`LOSAT_X_BPQBLOCK=0`), and read from `LOSAT_X_REACH` that the blocks ran
//! (the switch's own side; the reference side is recorded too, by the block search's plan, which
//! does not take these reports) or did not. `BATCH_SIZE` (NCBI's query batch size) makes small
//! batches, so that a few queries make several batches and blocks.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-276

use std::ffi::OsStr;
use std::path::{Path, PathBuf};
#[cfg(target_os = "linux")]
use std::process::Command;

#[cfg(target_os = "linux")]
mod llvm_profile;
use crate::support::temp::{empty_home, expected_losat_bytes, InLosatWords};
use crate::support::{
    crate_dir, fasta, fixture, losat, makeblastdb, mejo_database, record_texts, scratch, test_file,
    LosatCommand, Reach, Run, TempFile, TempPath,
};

const SWITCH_OFF: (&str, &str) = ("LOSAT_X_BPQBLOCK", "0");
/// The batches of `queries(4)`: {BDT62581.1}, {BDT62582.1, BDT62583.1}, {BDT62584.1} (a batch takes
/// records while it holds fewer letters).
const BATCH: (&str, &str) = ("BATCH_SIZE", "500");
/// `LOSAT_X_BPQBLOCK` for blocks of several batches of `queries(4)`: {BDT62581.1 to BDT62583.1}
/// (1,595 letters) and {BDT62584.1}. `1` makes a block per batch, three.
const TWO_BLOCKS: &str = "1000";
/// `TWO_BLOCKS` for `-query_loc 10-300` (291 letters a query, 1,164 in all, one block at 1,000):
/// {BDT62581.1 to BDT62583.1} (873 letters) and {BDT62584.1}.
const TWO_BLOCKS_LOC: &str = "500";

/// `count` consecutive records of `MeenMJNV.faa` from BDT62581.1 (698 letters, one subject),
/// BDT62582.1 (268, another), BDT62583.1 (629, no hits), BDT62584.1 (944, five subjects), ... in a
/// directory of the test `tag` (the returned guard's).
fn queries(tag: &str, count: usize) -> (PathBuf, TempPath) {
    let records = record_texts(&fasta("MeenMJNV.faa"));
    let first = records
        .iter()
        .position(|record| record.starts_with(">BDT62581.1 "))
        .expect("the record is in the fixture");
    queries_of(tag, &records[first..first + count].concat())
}

/// A query file of `text` in a directory of the test `tag`.
fn queries_of(tag: &str, text: &str) -> (PathBuf, TempPath) {
    let dir = scratch(&format!("losat-bpprelim-q-{tag}"));
    let path = dir.join("queries.faa");
    std::fs::write(&path, text).unwrap();
    (path, dir)
}

/// `<program> -query <query> <subject...> -evalue 0.001 -num_threads <threads> <extra...>`, run in
/// `LOSAT/`, with the given variables as its only `LOSAT_*` and batch variables. `program` is
/// `blastp` or `psiblast` (whose one round takes the block search too).
fn search(
    program: &str,
    query: &Path,
    subject: &[&OsStr],
    threads: u32,
    vars: &[(&str, &str)],
    extra: &[&str],
) -> Run {
    let run = losat()
        .current_dir(crate_dir())
        .arg(program)
        .query(query)
        .args(subject)
        .args(["-evalue", "0.001"])
        .threads(threads)
        .args(extra)
        .env("LOSAT_TIMING", "1")
        .vars(vars)
        .run();
    without_timing(run)
}

/// The run with its standard error without the `[TIMING]` lines.
fn without_timing(mut run: Run) -> Run {
    run.stderr = run.messages();
    run
}

/// Runs the case of blastp with one table (`LOSAT_X_BPQBLOCK=0`) and with blocks of `letters`
/// (`LOSAT_X_BPQBLOCK=<letters>`, `None`: the switch's default of 50,000 letters), both with
/// `vars`; asserts that both write the same bytes and end the same way, and returns the second run
/// and its reach directory (`Reach::sides("LOSAT_X_BPQBLOCK")`: (the blocks ran, one table ran);
/// a run writes it when it ends with 0).
fn same_as_one_table(
    query: &Path,
    subject: &[&OsStr],
    threads: u32,
    vars: &[(&str, &str)],
    letters: Option<&str>,
    extra: &[&str],
) -> (Reach, Run) {
    let (reach, run, _) = same_files_as_one_table(
        None,
        ("blastp", query),
        subject,
        threads,
        vars,
        letters,
        extra,
    );
    (reach, run)
}

/// Files by name.
type Files = Vec<(String, Vec<u8>)>;

/// `same_as_one_table` for a `program` (`search`) and for runs that write into `directory` too: also
/// asserts that both runs leave the same files there, which it removes and returns.
fn same_files_as_one_table(
    directory: Option<&Path>,
    (program, query): (&str, &Path),
    subject: &[&OsStr],
    threads: u32,
    vars: &[(&str, &str)],
    letters: Option<&str>,
    extra: &[&str],
) -> (Reach, Run, Files) {
    let take_files = || -> Files {
        let paths = directory.into_iter().flat_map(|directory| {
            let entries = std::fs::read_dir(directory).unwrap();
            entries.map(|entry| entry.unwrap().path())
        });
        let mut files: Files = paths
            .map(|path| {
                let bytes = std::fs::read(&path).unwrap();
                std::fs::remove_file(&path).unwrap();
                let name = path.file_name().unwrap().to_string_lossy();
                (name.into_owned(), bytes)
            })
            .collect();
        files.sort();
        files
    };
    let what = format!(
        "{program} {:?} {extra:?} {vars:?} threads {threads} blocks {letters:?}",
        subject[0]
    );
    let mut off = vars.to_vec();
    off.push(SWITCH_OFF);
    let reference = search(program, query, subject, threads, &off, extra);
    let files = take_files();
    let reach = Reach::new("bpprelim");
    let mut on = vars.to_vec();
    on.push(reach.var());
    if let Some(letters) = letters {
        on.push(("LOSAT_X_BPQBLOCK", letters));
    }
    let run = search(program, query, subject, threads, &on, extra);
    assert_eq!(run.code, reference.code, "{what}: {}", run.stderr);
    assert!(run.stdout == reference.stdout, "{what}: the report differs");
    assert_eq!(
        run.stderr, reference.stderr,
        "{what}: standard error differs"
    );
    assert!(take_files() == files, "{what}: the files differ");
    (reach, run, files)
}

// The reports that only the search of all queries writes, with `-subject`, in blocks of the
// preliminary stage: each lookup table (exact blastp's words of 3 and of 4, blastp-fast's
// compressed table), one thread and four, blocks of one batch (`1`) and of several (`TWO_BLOCKS`);
// outfmt 10 (CSV), 18 (the organism report) and 20 (CSV with a header line), and the ordinary
// traceback of `-comp_based_stats 0` (which takes each list's query from the list's place among
// all queries, so it does not check the join's rebase: `the_join_moves_each_list_to_its_query`
// does). One case per path (CI time).
#[test]
fn reports_of_the_search_of_all_queries_with_blocks_of_the_preliminary_stage() {
    let subject = fasta("MejoMJNV.faa");
    let subject = [OsStr::new("-subject"), subject.as_os_str()];
    let (query, _dir) = queries("subject", 4);
    let cases: [(&[&str], u32, &str); 7] = [
        (&["-comp_based_stats", "0", "-outfmt", "10"], 1, TWO_BLOCKS),
        (&["-outfmt", "10"], 1, "1"),
        (&["-outfmt", "18"], 4, TWO_BLOCKS),
        (&["-outfmt", "20 qseqid sseqid evalue bitscore"], 4, "1"),
        (&["-task", "blastp-fast", "-outfmt", "10"], 4, TWO_BLOCKS),
        (&["-task", "blastp-fast", "-outfmt", "18"], 1, "1"),
        (&["-word_size", "4", "-outfmt", "10"], 4, TWO_BLOCKS),
    ];
    for (extra, threads, letters) in cases {
        let (reach, run) =
            same_as_one_table(&query, &subject, threads, &[BATCH], Some(letters), extra);
        assert_eq!(run.code, Some(0), "{extra:?}: {}", run.stderr);
        assert!(
            !run.stdout.is_empty(),
            "{extra:?}: the fixture pair has rows"
        );
        let sides = reach.sides("LOSAT_X_BPQBLOCK");
        assert!(
            sides.0,
            "{extra:?} threads {threads}: the blocks did not run: {sides:?}"
        );
    }
}

// The join of the blocks' hit lists moves each list and its HSPs to their query among all queries
// (`query_split::rebase_hit_list`): the list's index and each HSP's query index, context and query
// length. The queries with rows are BDT62581.1 (698 letters) and BDT62582.1 (268) in the first block
// of `TWO_BLOCKS` (the second block of `1`), and BDT62584.1 (944) in the last, and the ordinary
// traceback (`-comp_based_stats 0`) reads both:
// - without the Gumbel block (`OLD_FSC`) each HSP gets the e-value of its list's query's search
//   space (`list.query_index`, `blast_engine/traceback.rs`), and the queries' spaces differ: a list
//   left with its index in its block reads another query's;
// - `-qcov_hsp_perc 50` keeps the HSPs that cover half of their query's length (the HSP's
//   `query_length`): BDT62582.1's HSP of 221 letters and BDT62584.1's of 376 to 446 letters are
//   kept or dropped on the length of the query they name.
// Blocks of one batch and of several, one thread and four, `-subject` and `-db`.
#[test]
fn the_join_moves_each_list_to_its_query() {
    let fasta = fasta("MejoMJNV.faa");
    let fasta = [OsStr::new("-subject"), fasta.as_os_str()];
    let (_db_dir, db) = mejo_database("losat-bpprelim-db-join", &[]);
    let db = [OsStr::new("-db"), db.as_os_str()];
    let (query, _dir) = queries("join", 4);
    let old_fsc: &[(&str, &str)] = &[BATCH, ("OLD_FSC", "1")];
    let space: &[&str] = &["-comp_based_stats", "0", "-outfmt", "10"];
    let coverage: &[&str] = &[
        "-comp_based_stats",
        "0",
        "-qcov_hsp_perc",
        "50",
        "-outfmt",
        "10",
    ];
    let cases: [(&[&OsStr], u32, &[(&str, &str)], &str, &[&str]); 8] = [
        (&fasta, 1, old_fsc, TWO_BLOCKS, space),
        (&fasta, 4, old_fsc, "1", space),
        (&db, 1, old_fsc, "1", space),
        (&db, 4, old_fsc, TWO_BLOCKS, space),
        (&fasta, 1, &[BATCH], "1", coverage),
        (&fasta, 4, &[BATCH], TWO_BLOCKS, coverage),
        (&db, 1, &[BATCH], TWO_BLOCKS, coverage),
        (&db, 4, &[BATCH], "1", coverage),
    ];
    for (subject, threads, vars, letters, extra) in cases {
        let what = format!(
            "{:?} {extra:?} {vars:?} threads {threads} blocks {letters}",
            subject[0]
        );
        let (reach, run) = same_as_one_table(&query, subject, threads, vars, Some(letters), extra);
        assert_eq!(run.code, Some(0), "{what}: {}", run.stderr);
        assert!(!run.stdout.is_empty(), "{what}: the fixture pair has rows");
        let sides = reach.sides("LOSAT_X_BPQBLOCK");
        assert_eq!(
            sides,
            (true, true),
            "{what}: the blocks of the preliminary stage did not run"
        );
    }
}

/// One case of `cases_with_blocks`: the subject arguments, the threads, the variables beside
/// `BATCH`, the blocks (`LOSAT_X_BPQBLOCK`) and the arguments.
type BlockCase<'a> = (
    &'a [&'a OsStr],
    u32,
    &'a [(&'a str, &'a str)],
    &'a str,
    &'a [&'a str],
);

/// Runs each case against one table (`same_as_one_table`, with `BATCH`), and asserts that it ends
/// with 0, writes rows and runs the preliminary stage of the search of all queries in blocks: both
/// sides of the switch, the block search's plan refused (its reference side) and the blocks of the
/// preliminary stage (its new side); a run of the block search records the new side only.
fn cases_with_blocks(query: &Path, cases: &[BlockCase<'_>]) {
    for &(subject, threads, vars, letters, extra) in cases {
        let mut all = vec![BATCH];
        all.extend_from_slice(vars);
        let (reach, run) = same_as_one_table(query, subject, threads, &all, Some(letters), extra);
        let what = format!(
            "{:?} {extra:?} {vars:?} threads {threads} blocks {letters}",
            subject[0]
        );
        assert_eq!(run.code, Some(0), "{what}: {}", run.stderr);
        assert!(!run.stdout.is_empty(), "{what}: the fixture pair has rows");
        let sides = reach.sides("LOSAT_X_BPQBLOCK");
        assert_eq!(
            sides,
            (true, true),
            "{what}: the blocks of the preliminary stage did not run"
        );
    }
}

// The hit-saving options that act inside a block's call: `-culling_limit` (each block's call has
// its own culling writer, `culling::PrelimCulling`, which equals one writer of all queries because
// the culling keeps one tree per query; the limit 1 drops most of the fixture pair's 27 rows) and
// `-max_target_seqs 1` (the preliminary hit list's size). One thread and four, `-subject` and
// `-db`, blocks of one batch and of several.
#[test]
fn culling_and_hit_list_sizes_with_blocks() {
    let fasta = fasta("MejoMJNV.faa");
    let fasta = [OsStr::new("-subject"), fasta.as_os_str()];
    let (_db_dir, db) = mejo_database("losat-bpprelim-db-cull", &[]);
    let db = [OsStr::new("-db"), db.as_os_str()];
    let (query, _dir) = queries("cull", 4);
    let culling: &[&str] = &["-culling_limit", "1", "-outfmt", "10"];
    let max_targets: &[&str] = &["-max_target_seqs", "1", "-outfmt", "10"];
    cases_with_blocks(
        &query,
        &[
            (&fasta, 1, &[], TWO_BLOCKS, culling),
            (&fasta, 4, &[], "1", culling),
            (&db, 1, &[], "1", culling),
            (&db, 4, &[], TWO_BLOCKS, culling),
            (&fasta, 4, &[], TWO_BLOCKS, max_targets),
            (&db, 1, &[], "1", max_targets),
        ],
    );
}

// Batches that the call of all queries treats as a whole, inside blocks other than the first:
// - a batch that NCBI splits into query chunks (`CHUNK_SIZE=800`: the batches {BDT62582.1,
//   BDT62583.1}, 897 letters, and {BDT62584.1}, 944): the block scans the batch, and the call of
//   all queries searches its chunks after the join (`search_split_query_batches`), whose lists
//   replace the block's;
// - a batch of invalid queries only (an all-X record of 600 letters after BDT62581.1), which NCBI
//   does not search: with blocks of one batch it is a block of its own, of invalid queries only;
// - an invalid-only first batch with a database whose sequence file cannot be read
//   (`arch_sprot_nopsq`): the unsearched batch is reported, then the read error of the first block
//   that searches, made by the call of all queries (`preliminary_search_error`), exit 3.
#[test]
fn split_and_unsearched_batches_with_blocks() {
    let fasta = fasta("MejoMJNV.faa");
    let fasta = [OsStr::new("-subject"), fasta.as_os_str()];
    let (_db_dir, db) = mejo_database("losat-bpprelim-db-split", &[]);
    let db = [OsStr::new("-db"), db.as_os_str()];
    let outfmt: &[&str] = &["-outfmt", "10"];
    let split: &[(&str, &str)] = &[("CHUNK_SIZE", "800")];
    let (query, _dir) = queries("split", 4);
    cases_with_blocks(
        &query,
        &[
            (&fasta, 1, split, TWO_BLOCKS, outfmt),
            (&fasta, 4, split, "1", outfmt),
            (&db, 1, split, "1", outfmt),
            (&db, 4, split, TWO_BLOCKS, outfmt),
        ],
    );
    let real = std::fs::read_to_string(&query).unwrap();
    let first_end = real[1..].find('>').unwrap() + 1;
    let all_x = format!(">allx all X\n{}\n", "X".repeat(600));
    let text = format!("{}{all_x}{}", &real[..first_end], &real[first_end..]);
    let (mid, _mid_dir) = queries_of("split-mid", &text);
    cases_with_blocks(
        &mid,
        &[
            (&fasta, 1, &[], "1", outfmt),
            (&fasta, 4, &[], TWO_BLOCKS, outfmt),
            (&db, 4, &[], "1", outfmt),
            (&db, 1, &[], TWO_BLOCKS, outfmt),
        ],
    );
    let (first, _first_dir) = queries_of("split-first", &format!("{all_x}{real}"));
    let nopsq = [
        OsStr::new("-db"),
        OsStr::new("tests/db_search/arch_sprot_nopsq"),
    ];
    for threads in [1, 4] {
        let (_, run) = same_as_one_table(&first, &nopsq, threads, &[BATCH], Some("1"), outfmt);
        assert_eq!(run.code, Some(3), "threads {threads}: {}", run.stderr);
        assert!(
            run.stderr
                .ends_with("LOSAT engine error: Database memory map file error\n"),
            "threads {threads}: {}",
            run.stderr
        );
    }
}

/// `text` with the letters at offsets `from..to` of every sequence (each record's letters on one
/// line) in lower case.
fn lower_case(text: &str, from: usize, to: usize) -> String {
    text.lines()
        .map(|line| {
            if line.starts_with('>') || line.len() <= from {
                format!("{line}\n")
            } else {
                let to = to.min(line.len());
                format!(
                    "{}{}{}\n",
                    &line[..from],
                    line[from..to].to_ascii_lowercase(),
                    &line[to..]
                )
            }
        })
        .collect()
}

// `-lcase_masking`, lower-case letters in the queries (offsets 40 to 100) and in the subjects (20 to
// 60): the queries' masks are in the frames each block takes from the call of all queries, and the
// subjects' scan ranges are made once by that call for its blocks. Outfmt 10, and 7 and 0 with
// `-query_loc` (without it the block search writes them); one thread and four.
#[test]
fn lcase_masking_with_blocks() {
    let (query, _dir) = queries("lcase", 4);
    let text = std::fs::read_to_string(&query).unwrap();
    let joined: String = text
        .split('>')
        .filter(|record| !record.is_empty())
        .map(|record| {
            let (title, letters) = record.split_once('\n').unwrap();
            format!(">{title}\n{}\n", letters.replace('\n', ""))
        })
        .collect();
    let (query, _lc_dir) = queries_of("lcase-q", &lower_case(&joined, 40, 100));
    let subjects = std::fs::read_to_string(fasta("MejoMJNV.faa")).unwrap();
    let subjects: String = subjects
        .split('>')
        .filter(|record| !record.is_empty())
        .map(|record| {
            let (title, letters) = record.split_once('\n').unwrap();
            format!(">{title}\n{}\n", letters.replace('\n', ""))
        })
        .collect();
    let (subject, _subject_dir) = queries_of("lcase-s", &lower_case(&subjects, 20, 60));
    let subject = [OsStr::new("-subject"), subject.as_os_str()];
    cases_with_blocks(
        &query,
        &[
            (
                &subject,
                1,
                &[],
                TWO_BLOCKS,
                &["-lcase_masking", "-outfmt", "10"],
            ),
            (
                &subject,
                4,
                &[],
                "1",
                &["-lcase_masking", "-query_loc", "10-300", "-outfmt", "7"],
            ),
            (
                &subject,
                4,
                &[],
                TWO_BLOCKS_LOC,
                &["-lcase_masking", "-query_loc", "10-300", "-outfmt", "0"],
            ),
        ],
    );
}

// `-seqidlist` and `-negative_seqidlist` (a database made with `-parse_seqids`): the call of all
// queries ranks the listed subjects after the join (`ListedSubjects`); the list keeps subjects with
// rows of the first block's queries and of the last block's (BDT62772.1, BDT62777.1, BDT62780.1),
// the negative list the others. One thread and four.
#[test]
fn seqidlist_with_blocks() {
    let (db_dir, db) = mejo_database("losat-bpprelim-db-ids", &["-parse_seqids"]);
    let db = [OsStr::new("-db"), db.as_os_str()];
    let ids = db_dir.join("ids.txt");
    std::fs::write(&ids, "BDT62772.1\nBDT62777.1\nBDT62780.1\nBDT62750.1\n").unwrap();
    let ids = ids.to_str().unwrap();
    let (query, _dir) = queries("ids", 4);
    cases_with_blocks(
        &query,
        &[
            (
                &db,
                1,
                &[],
                TWO_BLOCKS,
                &["-seqidlist", ids, "-outfmt", "10"],
            ),
            (&db, 4, &[], "1", &["-seqidlist", ids, "-outfmt", "10"]),
            (
                &db,
                4,
                &[],
                TWO_BLOCKS,
                &["-negative_seqidlist", ids, "-outfmt", "10"],
            ),
        ],
    );
}

// The reports that send a `-query_loc` run to the search of all queries (the block search does not
// take `-query_loc`): outfmt 0, 5 (XML) and 11 (the archive); and the lookup tables of another
// matrix (PAM70) and of the word sizes 2 (exact blastp's direct table) and 5 (the compressed table
// of `-task blastp`), outfmt 10. One thread and four, `-subject`.
#[test]
fn query_loc_reports_and_other_tables_with_blocks() {
    let fasta = fasta("MejoMJNV.faa");
    let fasta = [OsStr::new("-subject"), fasta.as_os_str()];
    let (query, _dir) = queries("tables", 4);
    cases_with_blocks(
        &query,
        &[
            (
                &fasta,
                1,
                &[],
                "1",
                &["-query_loc", "10-300", "-outfmt", "0"],
            ),
            (
                &fasta,
                4,
                &[],
                TWO_BLOCKS_LOC,
                &["-query_loc", "10-300", "-outfmt", "5"],
            ),
            (
                &fasta,
                4,
                &[],
                "1",
                &["-query_loc", "10-300", "-outfmt", "11"],
            ),
            (
                &fasta,
                1,
                &[],
                TWO_BLOCKS,
                &["-matrix", "PAM70", "-outfmt", "10"],
            ),
            (&fasta, 4, &[], "1", &["-word_size", "2", "-outfmt", "10"]),
            (&fasta, 1, &[], "1", &["-word_size", "5", "-outfmt", "10"]),
        ],
    );
}

// `-db`: each block reads the database (`database::search_blocks`); the lists name the sequences by
// their ordinal ids, which the call of all queries ranks after the join (`ListedSubjects::x_list`).
// Exact blastp and blastp-fast, one thread and four, and a custom outfmt 7 whose `sallseqid` reads
// more of the definition lines than the block search takes.
#[test]
fn database_reports_with_blocks_of_the_preliminary_stage() {
    let (_db_dir, db) = mejo_database("losat-bpprelim-db-rows", &[]);
    let subject = [OsStr::new("-db"), db.as_os_str()];
    let (query, _dir) = queries("db", 4);
    let cases: [(&[&str], u32, &str); 3] = [
        (&["-outfmt", "10"], 4, TWO_BLOCKS),
        (&["-task", "blastp-fast", "-outfmt", "10"], 1, "1"),
        (
            &["-outfmt", "7 qseqid sallseqid evalue bitscore"],
            1,
            TWO_BLOCKS,
        ),
    ];
    for (extra, threads, letters) in cases {
        let (reach, run) =
            same_as_one_table(&query, &subject, threads, &[BATCH], Some(letters), extra);
        assert_eq!(run.code, Some(0), "{extra:?}: {}", run.stderr);
        assert!(
            !run.stdout.is_empty(),
            "{extra:?}: the fixture pair has rows"
        );
        let sides = reach.sides("LOSAT_X_BPQBLOCK");
        assert!(
            sides.0,
            "{extra:?} threads {threads}: the blocks did not run: {sides:?}"
        );
    }
}

// `-query_loc` (which the block search does not take): each query is its interval, and the batches
// count the whole records (`seq_range::QueryInput::batches`); a block's input is the records of its
// batches (`QueryInput::slice`). Outfmt 6, one thread and four.
#[test]
fn query_loc_takes_blocks_of_the_preliminary_stage() {
    let subject = fasta("MejoMJNV.faa");
    let subject = [OsStr::new("-subject"), subject.as_os_str()];
    let (query, _dir) = queries("loc", 4);
    for threads in [1, 4] {
        let extra = ["-query_loc", "10-300", "-outfmt", "6"];
        let (reach, run) =
            same_as_one_table(&query, &subject, threads, &[BATCH], Some("1"), &extra);
        assert_eq!(run.code, Some(0), "threads {threads}: {}", run.stderr);
        assert!(!run.stdout.is_empty(), "the fixture pair has rows");
        let sides = reach.sides("LOSAT_X_BPQBLOCK");
        assert!(
            sides.0,
            "threads {threads}: the blocks did not run: {sides:?}"
        );
    }
}

// `-word_size 4` at the default block of 50,000 letters: sixteen queries (8,709 letters) are one
// block of letters, but their table's words pass the most of a block (`x_aa_one_block_splits`), so
// the blocks close on their words (`x_word_blocks`, counted on the pool at four threads) and the
// preliminary stage runs in more than one block.
#[test]
fn word_size_4_blocks_close_on_their_words() {
    let subject = fasta("MejoMJNV.faa");
    let subject = [OsStr::new("-subject"), subject.as_os_str()];
    let (query, _dir) = queries("w4", 16);
    for threads in [1, 4] {
        let extra = ["-word_size", "4", "-outfmt", "10"];
        let (reach, run) = same_as_one_table(&query, &subject, threads, &[BATCH], None, &extra);
        assert_eq!(run.code, Some(0), "threads {threads}: {}", run.stderr);
        assert!(!run.stdout.is_empty(), "the fixture pair has rows");
        let sides = reach.sides("LOSAT_X_BPQBLOCK");
        assert!(
            sides.0,
            "threads {threads}: the blocks did not run: {sides:?}"
        );
    }
}

// A first batch whose queries are all invalid (two all-X records of 450 letters fill a batch of
// `BATCH`): NCBI does not search it, which is a property of the batch, and a block holds whole
// batches; its queries are reported as before (outfmt 10 writes nothing for them). And one block
// (a block size above the queries' letters): the search of all queries with one table, its
// reference side only.
#[test]
fn an_unsearched_first_batch_and_one_block() {
    let subject = fasta("MejoMJNV.faa");
    let subject = [OsStr::new("-subject"), subject.as_os_str()];
    let real = std::fs::read_to_string(queries("unsrch-real", 4).0).unwrap();
    let mut text = String::new();
    for index in 0..2 {
        text.push_str(&format!(">allx{index} all X\n{}\n", "X".repeat(450)));
    }
    text.push_str(&real);
    let (query, _dir) = queries_of("unsrch", &text);
    for threads in [1, 4] {
        let extra = ["-outfmt", "10"];
        let (reach, run) =
            same_as_one_table(&query, &subject, threads, &[BATCH], Some("1"), &extra);
        assert_eq!(run.code, Some(0), "threads {threads}: {}", run.stderr);
        let sides = reach.sides("LOSAT_X_BPQBLOCK");
        assert!(
            sides.0,
            "threads {threads}: the blocks did not run: {sides:?}"
        );
        let (reach, _) = same_as_one_table(
            &query,
            &subject,
            threads,
            &[BATCH],
            Some("100000000"),
            &extra,
        );
        assert_eq!(
            reach.sides("LOSAT_X_BPQBLOCK"),
            (false, true),
            "threads {threads}: one block"
        );
    }
}

// A database that the search cannot read: its errors come where one table gives them. Without a
// sequence file (`arch_sprot_nopsq`) the first block's read fails (`PreliminaryReadError`), and
// the search of all queries makes the error with its own batches and reports
// (`preliminary_search_error`); a database without sequences (`tests/seqdb/db/empty`) fails in the
// set-up of the search of all queries, before the first block. Outfmt 10 and 18, one thread and
// four.
#[test]
fn a_database_that_cannot_be_read_fails_as_with_one_table() {
    let (query, _dir) = queries("dberr", 4);
    for (db, extra) in [
        ("tests/db_search/arch_sprot_nopsq", ["-outfmt", "10"]),
        ("tests/db_search/arch_sprot_nopsq", ["-outfmt", "18"]),
        ("tests/seqdb/db/empty", ["-outfmt", "10"]),
    ] {
        for threads in [1, 4] {
            let subject = [OsStr::new("-db"), OsStr::new(db)];
            let (_, run) =
                same_as_one_table(&query, &subject, threads, &[BATCH], Some("1"), &extra);
            assert_eq!(
                run.code,
                Some(3),
                "{db} {extra:?} threads {threads}: {}",
                run.stderr
            );
            assert!(
                run.stderr
                    .ends_with("LOSAT engine error: Database memory map file error\n"),
                "{db} {extra:?} threads {threads}: {}",
                run.stderr
            );
        }
    }
}

// NCBI's frozen bytes of a report of the search of all queries with several query batches
// (`db.of18.bp.batch.of18`: outfmt 18, `BATCH_SIZE=100`, `tests/db_search_manifest/blastp.tsv`):
// written in blocks of one batch each (`LOSAT_X_BPQBLOCK=1`), at one thread and four.
#[test]
fn the_frozen_ncbi_rows_of_several_batches_are_written_in_blocks() {
    let (rows, block_runs) = frozen_rows_with_blocks(
        "blastp.tsv",
        |row| row.starts_with("db.of18.bp.batch."),
        &[Some("1")],
    );
    assert_eq!((rows, block_runs), (1, 2));
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:216, 257
// NCBI searches each query batch alone (reviews 3 and 4 of M4b-3b, H1, L2, L3): `-db_hard_mask`
// sequences that LOSAT searches on NCBI's table of each batch (`db_search/dbmaskp`: `ov_th10`,
// `ov_thm20`, `ov_th10f`, sequences on a new table whose entries that no sequence wrote a query's
// hits reach; `ov_s2`, `ov_nb`, kept apart because their walks read back; `ov_zt`, `ov_ztl` in the
// one-hit scan, NCBI's ring of each batch) have NCBI's one-thread bytes in one batch and in
// several: q1 then q (`q1q.faa`) in one batch and in two (BATCH_SIZE=50), q1, q, q1b, qb (`q4.faa`)
// in three (BATCH_SIZE=50), and a query of 10,000 letters then q (`qbig10000.faa`) in two at
// BLASTP's default batch size. With one table of all queries (`LOSAT_X_BPQBLOCK=0`), a block per
// batch (`1`), blocks of 120 letters (two batches of `q4.faa`, then one) and the switch's default,
// at 1 and 4 threads; each arm's blocks ran exactly where it plans two or more.
#[test]
fn hard_mask_rows_of_several_batches_have_ncbis_bytes_with_and_without_blocks() {
    let (rows, block_runs) = frozen_rows_with_blocks(
        "blastp.pmask.tsv",
        |row| {
            row.starts_with("db.pmask.bp.hard.ov_")
                && [".q1q.", ".q4.", ".qbig10000."]
                    .iter()
                    .any(|queries| row.contains(queries))
        },
        &[None, Some("0"), Some("1"), Some("120")],
    );
    // The arms with blocks, at each thread count: `1` in the 11 rows of two or more batches,
    // `120` in the 3 rows of `q4.faa` and in `qbig10000.faa`'s.
    assert_eq!((rows, block_runs), (15, 2 * (11 + 4)));
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:216, 257
// Sequences whose load by their own Seq-id throws in NCBI (the inputs of #2087), in runs of several
// batches: each batch's reports see the queries of the scopes that NCBI's format reads at that
// moment, and a stop comes after the reports of the batches before it. NCBI's frozen bytes, standard
// error and exit status with one table (`0`), a block per batch (`1`) and the switch's default.
#[test]
fn rows_whose_loads_throw_have_ncbis_bytes_with_and_without_blocks() {
    let arms = [None, Some("0"), Some("1")];
    // A query of another batch holds the id (`pm`: the later one, `pyr`: the first one): its own
    // batch writes the query's record, the other batch meets the throw (outfmt 0, 1, 6, 7).
    let (rows, block_runs) = frozen_rows_with_blocks(
        "blastp.thr.tsv",
        |row| row.contains(".pm.b1.") || row.contains(".pyr.b1."),
        &arms,
    );
    assert_eq!((rows, block_runs), (9, 2 * 9));
    // No query holds it: the prefetch or the formatter of the second batch stops the run.
    let (rows, block_runs) = frozen_rows_with_blocks(
        "blastp.pdbchain.tsv",
        |row| row.contains(".two.bs1.") || row.contains(".tagdualx.blastp.bs1."),
        &arms,
    );
    assert_eq!((rows, block_runs), (5, 2 * 5));
    // The formats whose scopes outlive a batch, and the organism report, which the preliminary
    // blocks write: XML (an earlier batch's queries stay), JSON (a report is written after the next
    // batch's queries came), outfmt 18; the holder of the id first and second.
    let (rows, block_runs) = frozen_rows_with_blocks(
        "blastp.pdbchain.tsv",
        |row| row.starts_with("db.pdbchain.held.blastp."),
        &arms,
    );
    assert_eq!((rows, block_runs), (5, 2 * 5));
}

/// A hit whose load by its id throws in NCBI, where a query of one batch holds its id and the
/// prefetch is off: blastp and psiblast write each hit as its own record (#2709) and look no id up,
/// so nothing throws: the search of all queries and a block per batch write its length, id and
/// title, as NCBI BLAST+ 2.17.0 does where the sequence has an id that no query has (blastp
/// 2027-01-01, psiblast 2027-01-02, the database made again with `pdb|9ZZ9|A`, its id put back in the
/// output).
#[test]
fn the_length_of_a_hit_whose_load_throws_is_written_in_blocks() {
    let directory = "tests/db_search/pdbchain";
    let query = format!("{directory}/q_pdb1ab1_n0.faa");
    let database = format!("{directory}/pdbdual");
    let run = |program: &str, block: &str, outfmt: &str| {
        program_args(
            program,
            Path::new(&query),
            &[OsStr::new("-db"), OsStr::new(&database)],
            1,
            &[
                ("BATCH_SIZE", "1"),
                ("PRE_FETCH_SEQS_LIMIT", "0"),
                ("LOSAT_X_BPQBLOCK", block),
            ],
            &["-parse_deflines", "-outfmt", outfmt],
        )
    };
    let lengths = "pdb|1AB1|A\t220\n".repeat(4) + &"qn0\t220\n".repeat(4);
    let lengths = lengths.as_str();
    let records = "pdb|1AB1|A\tgb|AB600003.1|\t220\tafter\n\
                   pdb|1AB1|A\tgb|AB600001.1|\t220\tfirst\n\
                   pdb|1AB1|A\tpdb|1AB1|A\t220\tdual\n\
                   pdb|1AB1|A\tgb|AB600004.1|\t220\talt\n\
                   qn0\tgb|AB600001.1|\t220\tfirst\n\
                   qn0\tgb|AB600003.1|\t220\tafter\n\
                   qn0\tpdb|1AB1|A\t220\tdual\n\
                   qn0\tgb|AB600004.1|\t220\talt\n";
    for program in ["psiblast", "blastp"] {
        for block in ["0", "1"] {
            for (outfmt, ncbi) in [
                ("6 qseqid slen", lengths),
                ("6 qseqid sseqid slen stitle", records),
            ] {
                let run = run(program, block, outfmt);
                assert_eq!(
                    (run.code, run.text().as_str(), run.stderr.as_str()),
                    (Some(0), ncbi, ""),
                    "{program} {outfmt} LOSAT_X_BPQBLOCK={block}"
                );
            }
        }
    }
}

/// Sequences that are no copies of one record follow each other in the hits of the second query alone
/// (`psort_hs`, rows `db.sortjoin.<program>.hs.*.reject`): each is written as the record that it is,
/// in a block of its own as in the search of all queries, and in psiblast's rounds. The rows are
/// those of NCBI BLAST+ 2.17.0 for the same sequences under ids that do not meet.
#[test]
fn hits_that_only_an_id_joins_are_written_apart_in_every_block() {
    let ids = test_file("db_search/ids");
    let query = TempFile::new("losat-bpprelim-apart", "two.faa");
    let second = std::fs::read_to_string(ids.join("psort_q.faa")).unwrap();
    std::fs::write(&query, format!(">none\n{}\n{second}", "GSTNQ".repeat(12))).unwrap();
    let subject = [
        OsStr::new("-db"),
        OsStr::new("tests/db_search/ids/psort_hs"),
    ];
    let first = "psq1\tgb|JHT00001|\t160\trecord one again\t91\n";
    let others = "psq1\tgb|JHT00001.1|\t160\trecord one\t61\n\
                  psq1\tgb|JHT00001.2|\t160\trecord one, new\t40\n";
    let round_2 = format!(
        "{first}{others}{}{others}\nSearch has CONVERGED!\n",
        first.replace("\t91", "\t92")
    );
    for (program, extra, ncbi) in [
        ("blastp", &[][..], format!("{first}{others}")),
        ("blastp", &["-max_target_seqs", "1"][..], first.to_string()),
        ("psiblast", &[][..], format!("{first}{others}")),
        ("psiblast", &["-num_iterations", "2"][..], round_2),
        (
            "psiblast",
            &["-max_target_seqs", "1"][..],
            first.to_string(),
        ),
    ] {
        for block in ["0", "1"] {
            let vars = [("BATCH_SIZE", "1"), ("LOSAT_X_BPQBLOCK", block)];
            let outfmt = "6 qseqid sseqid slen stitle nident";
            let mut args = vec!["-evalue", "1e-10", "-outfmt", outfmt];
            args.extend(extra);
            let run = program_args(program, &query, &subject, 1, &vars, &args);
            let what = format!(
                "{program} {extra:?} LOSAT_X_BPQBLOCK={block}: {}",
                run.stderr
            );
            assert_eq!((run.code, run.text().as_str()), (Some(0), &*ncbi), "{what}");
            assert!(!run.stderr.contains("rror: "), "{what}");
        }
    }
}

/// The letters of each of NCBI's query batches of the FASTA file `query` (relative to `LOSAT/`)
/// at `batch_size`: a batch takes queries while it holds fewer letters, and the query that brings
/// it to `batch_size` or more is its last (`db_search_fixtures.py` `query_batches`).
fn batch_letters(query: &Path, batch_size: usize) -> Vec<usize> {
    let text = std::fs::read_to_string(crate_dir().join(query)).unwrap();
    let (mut batches, mut letters, mut open) = (Vec::new(), 0, false);
    for record in text.split('>').filter(|record| !record.is_empty()) {
        letters += record
            .lines()
            .skip(1)
            .map(|line| line.trim().len())
            .sum::<usize>();
        open = true;
        if letters >= batch_size {
            batches.push(letters);
            (letters, open) = (0, false);
        }
    }
    if open {
        batches.push(letters);
    }
    batches
}

/// Whether `LOSAT_X_BPQBLOCK` `block` (`None`: unset, the default of 50,000 letters; `0`: off)
/// plans blocks for queries in the batches `batches` (`batch_letters`): a block of whole batches
/// closes at the first batch end where it holds `block` letters or more (`x_query_blocks`), and one
/// block is the search of all queries with one table.
fn plans_blocks(batches: &[usize], block: Option<&str>) -> bool {
    let block: usize = block.map_or(50_000, |value| value.parse().unwrap());
    if block == 0 {
        return false;
    }
    let (mut blocks, mut held) = (0, 0);
    for &letters in batches {
        held += letters;
        if held >= block {
            (blocks, held) = (blocks + 1, 0);
        }
    }
    blocks + usize::from(held > 0) > 1
}

/// Runs the frozen `ncbi` rows of the manifest file `file` (in `tests/db_search_manifest`) whose ids
/// `select` takes at 1 and 4 threads with each `LOSAT_X_BPQBLOCK` of `blocks` (`None`: unset, the
/// switch's default), and asserts NCBI's frozen bytes, standard error and exit status, and from
/// `LOSAT_X_REACH` that the blocks ran in each arm that plans two or more for the row's query
/// batches (`plans_blocks`; `BATCH_SIZE` among the row's variables, else BLASTP's 10,000) and in no
/// other (read for rows of exit status 0): a row of one batch plans none, and `0` searches all
/// queries with one table. Returns the number of rows and of runs that plan blocks.
fn frozen_rows_with_blocks(
    file: &str,
    select: impl Fn(&str) -> bool,
    blocks: &[Option<&str>],
) -> (usize, usize) {
    let manifest = std::fs::read_to_string(test_file("db_search_manifest").join(file)).unwrap();
    let mut lines = manifest.lines().filter(|line| !line.starts_with('#'));
    let columns: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let column = |name: &str| columns.iter().position(|c| *c == name).unwrap();
    let (id, program, db, query, extra, format, rc) = (
        column("row_id"),
        column("program"),
        column("db"),
        column("query"),
        column("extra_args"),
        column("outfmt"),
        column("rc"),
    );
    let frozen = fixture("db_search");
    let (mut rows, mut block_runs) = (0, 0);
    for line in lines {
        let cells: Vec<&str> = line.split('\t').collect();
        let row = cells[id];
        if !select(row) {
            continue;
        }
        let expected_err = std::fs::read_to_string(frozen.join(format!("{row}.err")))
            .unwrap_or_default()
            .in_losat_words();
        let expected_out =
            expected_losat_bytes(std::fs::read(frozen.join(format!("{row}.out"))).unwrap());
        // `NAME=VALUE` tokens are variables of the run, the others arguments.
        let (variables, arguments): (Vec<&str>, Vec<&str>) = cells[extra]
            .split_whitespace()
            .partition(|token| token.contains('='));
        let variables: Vec<(&str, &str)> = variables
            .iter()
            .map(|token| token.split_once('=').unwrap())
            .collect();
        let batch_size = variables
            .iter()
            .find(|(name, _)| *name == "BATCH_SIZE")
            .map_or(10_000, |(_, value)| value.parse().unwrap());
        // psiblast searches its queries one by one.
        let batch_size = if cells[program] == "psiblast" {
            1
        } else {
            batch_size
        };
        let batches = batch_letters(Path::new(cells[query]), batch_size);
        let mut args = arguments.clone();
        args.extend(["-outfmt", cells[format]]);
        for threads in [1, 4] {
            for block in blocks {
                let subject = [OsStr::new("-db"), OsStr::new(cells[db])];
                let reach = Reach::new("bpprelim-frozen");
                let mut vars = variables.clone();
                if let Some(block) = *block {
                    vars.push(("LOSAT_X_BPQBLOCK", block));
                }
                vars.push(reach.var());
                let what = format!("{row} threads {threads} LOSAT_X_BPQBLOCK {block:?}");
                let run = program_args(
                    cells[program],
                    Path::new(cells[query]),
                    &subject,
                    threads,
                    &vars,
                    &args,
                );
                assert_eq!(
                    run.code.map(|code| code.to_string()).as_deref(),
                    Some(cells[rc]),
                    "{what}: {}",
                    run.stderr
                );
                assert!(
                    run.stdout == expected_out,
                    "{what}: the bytes of NCBI differ"
                );
                assert_eq!(run.stderr, expected_err, "{what}: standard error differs");
                let planned = plans_blocks(&batches, *block);
                // A run that ends with an error writes no reach file.
                if cells[rc] == "0" {
                    assert_eq!(
                        reach.sides("LOSAT_X_BPQBLOCK").0,
                        planned,
                        "{what}: batches of {batches:?} letters, blocks planned: {planned}"
                    );
                }
                block_runs += usize::from(planned);
            }
        }
        rows += 1;
    }
    (rows, block_runs)
}

/// `losat <program>` as `blastp` runs it, without the `-evalue 0.001` that `blastp` adds (a frozen
/// row's arguments are its own).
fn program_args(
    program: &str,
    query: &Path,
    subject: &[&OsStr],
    threads: u32,
    vars: &[(&str, &str)],
    args: &[&str],
) -> Run {
    let home = scratch("losat-bpprelim-home");
    let mut command = losat();
    command.current_dir(crate_dir());
    empty_home(&mut command, &*home);
    let run = command
        .arg(program)
        .query(query)
        .args(subject)
        .args(args)
        .threads(threads)
        .env("LOSAT_TIMING", "1")
        .vars(vars)
        .run();
    without_timing(run)
}

/// A database `name` in `dir` of the records `records` (their definition line's ids, their
/// letters), made with parsed Seq-ids.
fn parsed_database(dir: &Path, name: &str, records: &[(&[&str], String)]) -> PathBuf {
    let text: String = records
        .iter()
        .enumerate()
        .map(|(record, (ids, letters))| {
            let lines: Vec<String> = ids
                .iter()
                .map(|id| format!("{id} title {record}"))
                .collect();
            format!(">{}\n{letters}\n", lines.join("\x01"))
        })
        .collect();
    let (input, path) = (dir.join(format!("{name}.faa")), dir.join(name));
    std::fs::write(&input, text).unwrap();
    makeblastdb(&input, "prot", &path, &["-parse_seqids"]);
    path
}

/// `count` amino acids that no other sequence of the test resembles (a fixed generator).
fn random_letters(seed: u64, count: usize) -> String {
    let mut state = seed;
    (0..count)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            char::from(b"ACDEFGHIKLMNPQRSTVWY"[(state >> 33) as usize % 20])
        })
        .collect()
}

/// An input whose ids NCBI's lookup gives to other records, by the loads before it
/// (`OtherRecords::new`): a block's call of psiblast refused what the search of all queries wrote.
/// blastp and psiblast write each hit as its own record (#2709): they look no id up, and no block
/// alone refuses a run that the search of all queries writes.
struct OtherRecords {
    dir: TempPath,
    /// Three queries, for blocks of one batch of one query (`BATCH_SIZE=1`, blocks of `1`).
    short: PathBuf,
    /// The same with 60,000 letters more each, for the default blocks.
    long: PathBuf,
    /// The names of the databases, for `-db`.
    databases: String,
}

impl OtherRecords {
    /// Input M1 of review 13 of #2201: `gb|JHT00001.1|` and `gb|JHT00001.2|` are definition lines
    /// of one record, which NCBI's lookup of `gb|JHT00001|` gives where a query loads it. The
    /// first query makes a block of its own; its letters begin with `lead`.
    fn new(tag: &str, lead: &str) -> Self {
        let text = std::fs::read_to_string(fasta("MeenMJNV.faa")).unwrap();
        let found: String = text
            .split('>')
            .find(|record| record.starts_with("BDT62581.1 "))
            .expect("the record is in the fixture")
            .lines()
            .skip(1)
            .collect();
        let subject = |seed: u64, letters: usize| {
            let (before, after) = (random_letters(seed, 20), random_letters(seed + 50, 20));
            format!("{before}{}{after}", &found[..letters])
        };
        let queries_with = |pad: &str| {
            [("psq0", lead), ("gb|JHT00001.9|", ""), ("psq1", "")]
                .map(|(id, lead)| format!(">{id} q\n{lead}{found}{pad}\n"))
                .concat()
        };
        let (short, dir) = queries_of(tag, &queries_with(""));
        let long = dir.join("long.faa");
        std::fs::write(&long, queries_with(&random_letters(99, 60_000))).unwrap();
        let first = parsed_database(
            &dir,
            "m2a",
            &[
                (&["gb|JHT00001.1|", "gb|JHT00001.2|"], subject(1, 120)),
                (&["gb|JHT00001|"], subject(2, 90)),
            ],
        );
        let second = parsed_database(&dir, "m2b", &[(&["gb|JHT00001.2|"], subject(3, 60))]);
        let databases = format!("{} {}", first.display(), second.display());
        Self {
            dir,
            short,
            long,
            databases,
        }
    }
}

/// Hits whose ids NCBI's lookup gives to other records are written in the blocks with the bytes of the
/// search of all queries, in every report that names the queries of a subject (the pairwise
/// reports, their HTML, with no descriptions or no alignments, and the tables that merge a subject's
/// hits), on standard output and in a file, and no block hands the run over. psiblast takes no blocks
/// for outfmt 13 to 16 against a database with parsed Seq-ids (`x_handed_on_loads`). The hand-over
/// (`blast_engine/x_hand_over.rs`): `a_run_that_both_searches_refuse_keeps_the_posts_of_its_failed_write`.
#[test]
fn hits_of_other_records_ids_are_written_in_blocks() {
    let input = OtherRecords::new("handover", "");
    let database = [OsStr::new("-db"), OsStr::new(&input.databases)];
    let directory = input.dir.join("out");
    std::fs::create_dir(&directory).unwrap();
    let out = directory.join("report");
    let to_file = ["-out", out.to_str().unwrap()];
    let cases: [(&str, &[&str]); 17] = [
        ("0", &[]),
        ("0", &["-html"]),
        ("0", &["-num_alignments", "0"]),
        ("0", &["-num_descriptions", "0"]),
        ("0", &to_file),
        ("1", &[]),
        ("2", &["-html"]),
        ("3", &[]),
        ("4", &[]),
        ("6 std qcovs", &[]),
        ("7 std qcovs", &to_file),
        ("13", &to_file),
        ("14", &to_file),
        ("15", &[]),
        ("16", &to_file),
        ("6", &[]),
        ("11", &[]),
    ];
    for (outfmt, options) in cases {
        let mut extra = vec!["-parse_deflines", "-outfmt", outfmt];
        extra.extend(options);
        for program in ["psiblast", "blastp"] {
            let in_blocks = program == "blastp" || !matches!(outfmt, "13" | "14" | "15" | "16");
            for (query, block, batch) in [
                (&input.short, Some("1"), Some(("BATCH_SIZE", "1"))),
                (&input.long, None, None),
            ] {
                let vars: Vec<(&str, &str)> = batch.into_iter().collect();
                let (reach, run, files) = same_files_as_one_table(
                    Some(&directory),
                    (program, query),
                    &database,
                    1,
                    &vars,
                    block,
                    &extra,
                );
                let case = format!("{program} {extra:?}, blocks {block:?}: {}", run.stderr);
                assert_eq!(run.code, Some(0), "{case}");
                let sides = reach.sides("LOSAT_X_BPQBLOCK");
                assert_eq!(sides, (in_blocks, !in_blocks), "{case}");
                // The report, and with outfmt 13 and 14 a file for each query.
                let count = match (options.contains(&"-out"), outfmt) {
                    (false, _) => 0,
                    (true, "13" | "14") => 4,
                    (true, _) => 1,
                };
                assert_eq!(files.len(), count, "{case}");
                assert_eq!(run.stdout.is_empty(), count > 0, "{case}");
            }
        }
    }
    // Lookups that NCBI cuts at two sequences (input M3 of review 13 of #2201).
    let database = "tests/db_search/ids/psort_h2 tests/db_search/ids/psort_hr";
    let query = test_file("db_search/ids/psort_qb.faa");
    let vars = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "2")];
    let database = [OsStr::new("-db"), OsStr::new(database)];
    for program in ["psiblast", "blastp"] {
        let (reach, run, _) = same_files_as_one_table(
            None,
            (program, &query),
            &database,
            1,
            &vars,
            Some("1"),
            &["-outfmt", "5"],
        );
        let case = format!("{program} outfmt 5: {}", run.stderr);
        assert_eq!(run.code, Some(0), "{case}");
        let sides = reach.sides("LOSAT_X_BPQBLOCK");
        assert_eq!(sides, (true, false), "{case}");
    }
}

/// What a block wrote to standard error and NCBI writes once in a run is written once (review 14 of
/// #2201, P1 and P2): the warning of a title that is a UTF8String, and the line of an alias file's id
/// list, whose first request of sequences the first block makes. Also where a later block is refused
/// and hands the run over to the search of all queries, which refuses it too: the texts stay before
/// that search's error.
#[test]
fn blocks_write_the_texts_of_their_first_block_once() {
    let lead = random_letters(7, 120);
    let input = OtherRecords::new("handovertexts", &lead);
    let titled = parsed_database(&input.dir, "titled", &[(&["gb|JHU00001.1|"], lead.clone())]);
    // The title's tag, VisibleString, becomes UTF8String's.
    let headers = titled.with_extension("phr");
    let mut bytes = std::fs::read(&headers).unwrap();
    let at = bytes
        .windows(3)
        .position(|bytes| bytes == b"\xa0\x80\x1a")
        .expect("the title of the record");
    bytes[at + 2] = 0x0c;
    std::fs::write(&headers, bytes).unwrap();
    std::fs::write(input.dir.join("ids.txt"), "JHU00001.1\n\x0c\x0c\n").unwrap();
    let alias = "TITLE al\nDBLIST titled\nSEQIDLIST ids.txt\nNSEQ 1\nLENGTH 120\n";
    std::fs::write(input.dir.join("al.pal"), alias).unwrap();
    let databases = format!("{} {}", input.dir.join("al").display(), input.databases);
    let database = [OsStr::new("-db"), OsStr::new(&databases)];
    for (program, outfmt) in [
        ("psiblast", "0"),
        ("psiblast", "1"),
        ("psiblast", "7 std qcovs"),
        ("blastp", "0"),
        ("blastp", "1"),
        ("blastp", "15"),
    ] {
        let extra = ["-parse_deflines", "-outfmt", outfmt];
        for (query, block, batch) in [
            (&input.short, Some("1"), Some(("BATCH_SIZE", "1"))),
            (&input.long, None, None),
        ] {
            let vars: Vec<(&str, &str)> = batch.into_iter().collect();
            let (reach, run, _) =
                same_files_as_one_table(None, (program, query), &database, 1, &vars, block, &extra);
            let case = format!(
                "{program} outfmt {outfmt}, blocks {block:?}: {}",
                run.stderr
            );
            assert_eq!(run.code, Some(0), "{case}");
            let sides = reach.sides("LOSAT_X_BPQBLOCK");
            assert_eq!(sides, (true, false), "{case}");
            for text in ["UTF8String", "is not a valid seqid"] {
                assert_eq!(run.stderr.matches(text).count(), 1, "{case}");
            }
        }
    }
    // A second query whose hit has a title of punctuation: refused in its block and in the search of
    // all queries.
    let second = random_letters(8, 120);
    let queries = input.dir.join("refused.faa");
    std::fs::write(&queries, format!(">q0\n{lead}\n>q1\n{second}\n")).unwrap();
    let (records, punctuation) = (input.dir.join("punct.faa"), input.dir.join("punct"));
    std::fs::write(&records, format!(">gb|TIT00001.1| , ,\n{second}\n")).unwrap();
    makeblastdb(&records, "prot", &punctuation, &["-parse_seqids"]);
    let databases = format!(
        "{} {}",
        input.dir.join("al").display(),
        punctuation.display()
    );
    let database = [OsStr::new("-db"), OsStr::new(&databases)];
    for program in ["psiblast", "blastp"] {
        for outfmt in ["0", "1"] {
            let run = |letters| {
                let vars = [("BATCH_SIZE", "1"), ("LOSAT_X_BPQBLOCK", letters)];
                search(program, &queries, &database, 1, &vars, &["-outfmt", outfmt])
            };
            let (reference, blocks) = (run("0"), run("1"));
            let case = format!("{program} outfmt {outfmt}: {}", blocks.stderr);
            assert_eq!((reference.code, blocks.code), (Some(1), Some(1)), "{case}");
            let error = reference.stderr.lines().last().unwrap();
            assert!(error.contains("title of punctuation"), "{case}");
            assert!(blocks.stderr.ends_with(&format!("{error}\n")), "{case}");
            for text in ["UTF8String", "is not a valid seqid", error] {
                assert_eq!(blocks.stderr.matches(text).count(), 1, "{case}");
            }
        }
    }
}

/// The search strategy of a run in blocks: each batch's request is written once, in the order of the
/// search of all queries, to a file, to standard output beside an `-out` file and among the reports on
/// standard output.
#[test]
fn blocks_write_each_strategy_request_once() {
    let input = OtherRecords::new("handoverstrategy", "");
    let database = [OsStr::new("-db"), OsStr::new(&input.databases)];
    let directory = input.dir.join("out");
    std::fs::create_dir(&directory).unwrap();
    let (strategy, out) = (directory.join("strategy.asn"), directory.join("out.txt"));
    let (strategy, out) = (strategy.to_str().unwrap(), out.to_str().unwrap());
    let vars = [("BATCH_SIZE", "1")];
    for (program, outfmt) in [
        ("psiblast", "0"),
        ("psiblast", "7 std qcovs"),
        ("blastp", "0"),
        ("blastp", "15"),
    ] {
        for (count, options) in [
            (1, vec!["-export_search_strategy", strategy]),
            (0, vec!["-export_search_strategy", "-"]),
            (1, vec!["-export_search_strategy", "-", "-out", out]),
        ] {
            let mut extra = vec!["-parse_deflines", "-outfmt", outfmt];
            extra.extend(options);
            let (reach, run, files) = same_files_as_one_table(
                Some(&directory),
                (program, &input.short),
                &database,
                1,
                &vars,
                Some("1"),
                &extra,
            );
            let case = format!("{program} {extra:?}: {}", run.stderr);
            assert_eq!(run.code, Some(0), "{case}");
            let sides = reach.sides("LOSAT_X_BPQBLOCK");
            assert_eq!(sides, (true, false), "{case}");
            assert_eq!(files.len(), count, "{case}");
            let written: usize = (files.iter().map(|(_, bytes)| bytes))
                .chain([&run.stdout])
                .map(|bytes| {
                    String::from_utf8_lossy(bytes)
                        .matches("Blast4-request")
                        .count()
                })
                .sum();
            assert_eq!(written, 3, "{case}: a request a batch");
        }
    }
}

/// A `<program> -db` run in batches of one query whose files end at `limit` bytes: its exit status,
/// standard error and standard output, and the files that it left in `directory`, which it has
/// for itself.
#[cfg(target_os = "linux")]
fn run_at_size_limit(
    directory: &Path,
    limit: u32,
    (program, query): (&str, &Path),
    databases: &str,
    vars: &[(&str, &str)],
    extra: &[&str],
) -> (Option<i32>, String, Vec<u8>, Files) {
    std::fs::create_dir(directory).unwrap();
    let mut command = Command::new("prlimit");
    crate::support::clean(&mut command);
    let output = command
        .arg(format!("--fsize={limit}"))
        .args(["sh", "-c", "trap '' XFSZ; exec \"$@\"", "sh"])
        .args([env!("CARGO_BIN_EXE_losat"), program, "-query"])
        .arg(query)
        .args(["-db", databases, "-evalue", "0.001"])
        .args(["-num_threads", "1"])
        .args(extra)
        .current_dir(crate_dir())
        .env("BATCH_SIZE", "1")
        .envs(vars.iter().copied())
        .output()
        .expect("run LOSAT");
    let mut files: Files = std::fs::read_dir(directory)
        .unwrap()
        .map(|entry| entry.unwrap())
        .map(|entry| {
            let name = entry.file_name().to_string_lossy().into_owned();
            (name, std::fs::read(entry.path()).unwrap())
        })
        .collect();
    files.sort();
    std::fs::remove_dir_all(directory).unwrap();
    // An instrumented build's profile is a file too, which the limit stops (`llvm_profile`).
    let posts = llvm_profile::without_profile_errors(&output.stderr);
    let posts = String::from_utf8(posts).unwrap();
    (output.status.code(), posts, output.stdout, files)
}

/// A failed write that the search goes on after (a file at its size limit) in a block: the run ends as
/// the failed write that the search of all queries ends with (review 14 of #2201, L1), "BLAST failed to
/// write output" and exit status 6. The strategy file's first request fails at its `Close` alone.
#[cfg(target_os = "linux")]
#[test]
fn blocks_after_a_failed_write_end_the_run_as_that_write() {
    let input = OtherRecords::new("handoverfull", "");
    let directory = input.dir.join("out");
    let (out, strategy) = (directory.join("report"), directory.join("strategy.asn"));
    let (out, strategy) = (out.to_str().unwrap(), strategy.to_str().unwrap());
    let m1 = (input.short.clone(), input.databases.as_str(), None);
    // Input M3: lookups that NCBI cuts at two sequences (`PRE_FETCH_SEQS_LIMIT`).
    let m3 = (
        test_file("db_search/ids/psort_qb.faa"),
        "tests/db_search/ids/psort_h2 tests/db_search/ids/psort_hr",
        Some(("PRE_FETCH_SEQS_LIMIT", "2")),
    );
    // 1,000 bytes: the limit is in the first query's report or request.
    let (limit, no_limit) = (1000, 1_000_000);
    let (to_file, export) = (["-out", out], ["-export_search_strategy", strategy]);
    for (program, outfmt, options, input, limit, code) in [
        ("psiblast", "5", to_file, &m3, limit, 6),
        // Without the limit both write the run, the blocks without a hand-over.
        ("psiblast", "5", to_file, &m3, no_limit, 0),
        ("psiblast", "5", to_file, &m1, limit, 6),
        ("psiblast", "0", export, &m1, limit, 6),
        ("psiblast", "1", export, &m1, limit, 6),
        ("psiblast", "1", export, &m1, no_limit, 0),
        ("blastp", "15", to_file, &m1, limit, 6),
        ("blastp", "16", to_file, &m1, limit, 6),
        ("blastp", "5", to_file, &m3, limit, 6),
        ("blastp", "5", to_file, &m3, no_limit, 0),
        ("blastp", "5", to_file, &m1, limit, 6),
        ("blastp", "13", to_file, &m1, limit, 6),
        ("blastp", "1", export, &m1, limit, 6),
    ] {
        let (query, databases, prefetch) = input;
        let reach = Reach::new("bpprelim-full");
        let run = |vars: &[(&str, &str)]| {
            let vars: Vec<_> = prefetch.iter().chain(vars).copied().collect();
            let mut extra = vec!["-parse_deflines", "-outfmt", outfmt];
            extra.extend(options);
            run_at_size_limit(
                &directory,
                limit,
                (program, query),
                databases,
                &vars,
                &extra,
            )
        };
        let reference = run(&[SWITCH_OFF]);
        let blocks = run(&[("LOSAT_X_BPQBLOCK", "1"), reach.var()]);
        let case = format!("{program} outfmt {outfmt} limit {limit}");
        assert_eq!(reference.0, Some(code), "{case}: {}", reference.1);
        let failed_write = reference.1.ends_with("BLAST failed to write output\n");
        assert_eq!(failed_write, code == 6, "{case}: {}", reference.1);
        if code == 0 {
            let sides = reach.sides("LOSAT_X_BPQBLOCK");
            assert_eq!(sides, (true, false), "{case}");
        }
        assert_eq!((blocks.0, &blocks.1), (reference.0, &reference.1), "{case}");
        assert!(blocks.3 == reference.3, "{case}: the files differ");
    }
}

/// A run that both searches refuse, after a failed write of its blocks: the search of all queries
/// refuses a title of punctuation before its first request; the blocks have written the request of
/// the query before by then. What they wrote stays before the error (decision X-98-1), here the
/// strategy file up to its limit and the posts of its failed `Close`, each once, or without the limit
/// the one request and no post; the error and the exit status are those of the search of all queries.
#[cfg(target_os = "linux")]
#[test]
fn a_run_that_both_searches_refuse_keeps_the_posts_of_its_failed_write() {
    let (first, second) = (random_letters(1, 200), random_letters(2, 200));
    let queries = format!(">q0\n{first}\n>q1\n{second}\n");
    let (query, dir) = queries_of("bothrefuse", &queries);
    let (input, database) = (dir.join("punct.faa"), dir.join("punct"));
    std::fs::write(&input, format!(">s0\n{first}\n>, ,\n{second}\n")).unwrap();
    makeblastdb(&input, "prot", &database, &[]);
    let directory = dir.join("out");
    let strategy = directory.join("strategy.asn");
    let extra = ["-export_search_strategy", strategy.to_str().unwrap()];
    for (program, outfmt, limit) in [
        ("blastp", "0", 100),
        ("blastp", "6", 100),
        ("blastp", "0", 1_000_000),
        ("psiblast", "0", 100),
        ("psiblast", "1", 100),
        ("psiblast", "0", 1_000_000),
    ] {
        let extra = [&["-outfmt", outfmt][..], &extra].concat();
        let run = |vars| {
            let database = database.to_str().unwrap();
            run_at_size_limit(
                &directory,
                limit,
                (program, &query),
                database,
                &[vars],
                &extra,
            )
        };
        let (reference, blocks) = (run(SWITCH_OFF), run(("LOSAT_X_BPQBLOCK", "1")));
        let case = format!("{program} outfmt {outfmt} limit {limit}: {}", blocks.1);
        assert_eq!((reference.0, blocks.0), (Some(1), Some(1)), "{case}");
        assert!(
            reference.1.contains("title of punctuation"),
            "{}",
            reference.1
        );
        assert_eq!(reference.1.lines().count(), 1, "{}", reference.1);
        let posts = blocks.1.strip_suffix(&reference.1).expect("the refusal");
        if limit == 100 {
            assert_eq!(posts.lines().count(), 4, "{case}");
            assert!(posts.contains("Cannot close serializing output stream"));
            assert_eq!(blocks.3[0].1.len(), 100, "{case}");
        } else {
            assert_eq!(posts, "", "{case}");
            // The request of each query's batch, once.
            let requests = String::from_utf8_lossy(&blocks.3[0].1);
            let titles: Vec<&str> = requests
                .split("Blast4-request ::= ")
                .skip(1)
                .map(|request| {
                    let title = request.split("title \"").nth(1).unwrap_or(request);
                    title.split('"').next().unwrap()
                })
                .collect();
            assert_eq!(titles, ["q0", "q1"], "{case}\n{requests}");
        }
    }
}
