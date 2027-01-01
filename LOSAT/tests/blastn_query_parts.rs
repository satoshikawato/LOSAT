//! LOSAT_X_BNQPARTS on whole searches: the store of LOSAT_X_BNQPACK held in parts
//! (`src/algorithm/blastn/blast_engine/x_query_drop.rs`, `Part`), read on the search's threads where
//! the query file can be cut at record starts (`x_query_scan_par.rs`, `store_parts`), else by the
//! search's reader in parts of about 1 MiB (`read_parts`), and the batch's records made again from
//! their parts when the loop takes them.
//!
//! The switch changes where the records wait, not the records, so the property under test is that
//! nothing a run writes depends on it or on the thread count (exit status, report and standard
//! error, against `LOSAT_X_BNQPARTS=0` at one thread: the store as before), and that the parts were
//! taken where they should be: the `[X_STATS] BNQPARTS records= parts= in_parts=` line (printed with
//! `LOSAT_X_STATS`) says `in_parts=1` at two threads or more (unix, `parallel` feature) and
//! `in_parts=0` at one thread and where the reader reads the file (a reader message after the first
//! part, `-parse_deflines`). `LOSAT_X_QSCANPARMIN=0` (tuning) lets the parts cut a small file;
//! `BATCH_SIZE` 20,000 makes batches that cross the parts. Cases: megablast of 900 pieces of two
//! genomes (lower case, `N` runs, a record without letters, one without an id; about 1.3 MB) against
//! a subject file and a database, outfmt 6
//! and 7, with `-lcase_masking`, with `-parse_deflines` (the ids the reader parsed are kept beside
//! the parts), and the same file with a hyphen in its last record (a reader message after the first
//! part). `LOSAT_X_QSTREAM=0` keeps the records read before the search (the file is longer than
//! twice its batch). That those bytes equal NCBI's is the business of the fixture suites.

use std::path::Path;

use crate::support::nucl::many_queries;
use crate::support::{fasta, losat, makeblastdb, scratch, LosatCommand, Run};

/// 900 pieces of LC738874 and Sakai of 200 to 2,600 letters in lines of 50 to 80, every fifth with
/// a run of `N` and lower case letters; a record without an id and one without letters; `tail`
/// appended.
fn query_text(tail: &[u8]) -> Vec<u8> {
    let mut text = many_queries(900, |i| match i {
        90 => b">without letters\n",
        _ => b"",
    });
    text.extend_from_slice(tail);
    text
}

/// One megablast search of `query` with `target` (`-subject FILE` or `-db NAME`) and `args`,
/// `BATCH_SIZE` 20,000, `LOSAT_X_QSCANPARMIN=0`, `LOSAT_X_QSTREAM=0` and the given variables.
fn search(
    query: &Path,
    target: [&str; 2],
    args: &[&str],
    threads: u32,
    vars: &[(&str, &str)],
) -> Run {
    losat()
        .arg("blastn")
        .args(["-task", "megablast"])
        .query(query)
        .args(target)
        .args(args)
        .threads(threads)
        .env("BATCH_SIZE", "20000")
        .env("LOSAT_X_QSCANPARMIN", "0")
        .env("LOSAT_X_QSTREAM", "0")
        .vars(vars)
        .run()
}

/// For `query` against `target` with `args`: the run at one thread with `LOSAT_X_BNQPARTS=0`, then
/// the runs with the switch at `threads` with `LOSAT_X_STATS`, the same exit status, report and
/// standard error (without the stats lines); the store held `records` records, in parts read on
/// the search's threads at two threads or more where `cut`, else read by the search's reader.
fn check(query: &Path, target: [&str; 2], args: &[&str], records: usize, cut: bool) {
    let expected = search(query, target, args, 1, &[("LOSAT_X_BNQPARTS", "0")]);
    assert_eq!(expected.code, Some(0), "{}", expected.stderr);
    assert!(!expected.stdout.is_empty(), "the reference report has hits");
    for n in [1, 2, 4] {
        let mut run = search(query, target, args, n, &[("LOSAT_X_STATS", "1")]);
        let what = format!("{args:?} {target:?} threads {n}");
        let stats = run.take_stats("BNQPARTS");
        let [held, parts, in_parts] = ["records", "parts", "in_parts"]
            .map(|name| stats[name].parse::<usize>().expect("a number"));
        assert_eq!(run.code, expected.code, "{what}: exit status");
        assert!(run.stdout == expected.stdout, "{what}: the report differs");
        assert_eq!(run.stderr, expected.stderr, "{what}: standard error");
        assert_eq!(held, records, "{what}: records");
        // The parts are read with `read_at` of `std::os::unix::fs::FileExt` and need the `parallel`
        // feature: elsewhere (Windows, WebAssembly) the search's reader reads them.
        let took = cut && n >= 2 && cfg!(all(unix, feature = "parallel"));
        assert_eq!(in_parts, usize::from(took), "{what}: in_parts");
        assert!(parts >= if took { 2 } else { 1 }, "{what}: {parts} parts");
    }
}

#[test]
fn the_parts_give_the_reports_of_the_store() {
    let dir = scratch("losat-qparts-subject");
    let query = dir.join("q.fa");
    std::fs::write(&query, query_text(b"")).expect("write the queries");
    let subject = fasta("LC738868.fasta");
    let target = ["-subject", subject.to_str().unwrap()];
    check(&query, target, &["-outfmt", "6"], 901, true);
    check(
        &query,
        target,
        &["-outfmt", "7", "-lcase_masking"],
        901,
        true,
    );
    // The ids the reader parsed wait beside the parts; the search's reader reads the file.
    check(
        &query,
        target,
        &["-outfmt", "6", "-parse_deflines"],
        901,
        false,
    );
}

#[test]
fn a_database_search_gives_the_same_bytes() {
    let dir = scratch("losat-qparts-db");
    let query = dir.join("q.fa");
    std::fs::write(&query, query_text(b"")).expect("write the queries");
    let mut set = Vec::new();
    for name in ["LC738868", "LC738869", "LC738874"] {
        set.extend(std::fs::read(fasta(&format!("{name}.fasta"))).unwrap());
    }
    std::fs::write(dir.join("set.fna"), set).unwrap();
    let db = makeblastdb(&dir.join("set.fna"), "nucl", &dir.join("set"), &[]);
    check(&query, ["-db", &db], &["-outfmt", "6"], 901, true);
}

#[test]
fn a_reader_message_after_the_first_part_leaves_the_file_to_the_reader() {
    let dir = scratch("losat-qparts-message");
    let query = dir.join("hyphen.fa");
    std::fs::write(&query, query_text(b">hyphen\nACGTACGT-ACGTACGTAC\n")).expect("write");
    let subject = fasta("LC738868.fasta");
    let target = ["-subject", subject.to_str().unwrap()];
    check(&query, target, &["-outfmt", "6"], 902, false);
    let run = search(&query, target, &["-outfmt", "6"], 4, &[]);
    assert!(
        run.stderr.contains("Hyphens are invalid"),
        "the reader's message: {}",
        run.stderr
    );
}
