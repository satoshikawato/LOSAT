//! TBLASTX's search of a database (`tblastx -db NAME`, stage DB-5 of the database search
//! campaign) on a whole run of the binary.
//!
//! The properties under test are LOSAT's own: the report of a database search is the same
//! at every thread count; for a subject set of A, C, G and T only, the tabular rows of `-db`
//! are those of `-subject` with the same records (NCBI scans a subject set as a database, and
//! TBLASTX has no Gumbel block, so the statistics are the same); `-dbsize` gives the same
//! statistics to both; and the database's errors come where NCBI raises them. That the bytes
//! equal NCBI BLAST+ `tblastx -db` is the business of the campaign's comparison runs.

use std::path::{Path, PathBuf};
use std::process::Command;

use crate::support::{
    crate_dir, db_search, fasta, letters, losat, makeblastdb, scratch, test_file, write_fasta,
    LosatCommand, Run, TempPath,
};

/// `count` letters of `ACGT` drawn from a linear congruential generator seeded with `seed`.
fn random_letters(seed: u64, count: usize) -> String {
    let mut state = seed;
    (0..count)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            char::from(b"ACGT"[(state >> 62) as usize])
        })
        .collect()
}

/// A FASTA record of `letters` in lines of 70.
fn record(defline: &str, letters: &str) -> String {
    let mut text = format!(">{defline}\n");
    for line in letters.as_bytes().chunks(70) {
        text.push_str(std::str::from_utf8(line).unwrap());
        text.push('\n');
    }
    text
}

/// The first 6 kb of MjeNMV, the MelaMJNV and PemoMJNVA genomes as a set of two records (bench5's
/// tblastx inputs, without ambiguity codes), and the database of that set, in a directory of their
/// own (the first value).
fn inputs(label: &str) -> (TempPath, PathBuf, PathBuf, String) {
    let dir = scratch(&format!("losat-tblastx-db-search-{label}"));
    let genome = |name: &str| letters(&fasta(name));
    let query = write_fasta(
        dir.join("q.fna"),
        &[(
            "mje6k first 6 kb of MjeNMV",
            &genome("MjeNMV.fasta")[..6000],
        )],
        70,
    );
    let set = write_fasta(
        dir.join("set.fna"),
        &[
            ("mela MelaMJNV", genome("MelaMJNV.fasta")),
            ("pemo PemoMJNVA", genome("PemoMJNVA.fasta")),
        ],
        70,
    );
    let db = makeblastdb(&set, "nucl", &dir.join("set"), &[]);
    (dir, query, set, db)
}

/// One search of `query` on standard output; returns the report.
fn tblastx(query: &Path, subjects: &[&str], outfmt: &str, threads: u32) -> Vec<u8> {
    losat()
        .arg("tblastx")
        .query(query)
        .args(subjects)
        .args(["-outfmt", outfmt])
        .threads(threads)
        .silent()
        .stdout
}

/// The run of `command` from `LOSAT/` with `variables`: why it did not stream its reports (the `off=`
/// of its `[X_STATS] TBXRPTSTREAM` line, empty without one), and the run without such lines.
fn off_and_run(command: &mut Command, variables: &[(&str, &str)]) -> (String, Run) {
    let mut run = command
        .env("LOSAT_X_STATS", "1")
        .current_dir(crate_dir())
        .vars(variables)
        .run();
    let off = run
        .stderr
        .lines()
        .find_map(|line| line.strip_prefix("[X_STATS] TBXRPTSTREAM off="))
        .and_then(|rest| rest.split(' ').next())
        .unwrap_or("")
        .to_string();
    run.stderr = run
        .stderr
        .split_inclusive('\n')
        .filter(|line| !line.starts_with("[X_STATS] TBXRPTSTREAM "))
        .collect();
    (off, run)
}

fn rows(report: &[u8]) -> usize {
    report.iter().filter(|&&byte| byte == b'\n').count()
}

#[test]
fn a_database_search_gives_the_same_report_at_every_thread_count() {
    let (_dir, query, set, db) = inputs("threads");
    for outfmt in ["6", "0", "7"] {
        let one = tblastx(&query, &["-db", &db], outfmt, 1);
        assert!(!one.is_empty(), "outfmt {outfmt}");
        for threads in [2, 4] {
            assert!(
                tblastx(&query, &["-db", &db], outfmt, threads) == one,
                "outfmt {outfmt}: {threads} threads differ from 1"
            );
        }
        if outfmt == "6" {
            assert!(rows(&one) > 100, "{}", rows(&one));
            let subject = tblastx(&query, &["-subject", set.to_str().unwrap()], outfmt, 1);
            assert!(subject == one, "-db and -subject rows differ");
        }
    }
    // The reports name the database: outfmt 7 by the `-db` value, outfmt 0 by its title
    // (makeblastdb's default title: the input file's name) and its numbers.
    let comments = String::from_utf8(tblastx(&query, &["-db", &db], "7", 1)).unwrap();
    assert!(
        comments.contains(&format!("\n# Database: {db}\n")),
        "{comments}"
    );
    let pairwise = String::from_utf8(tblastx(&query, &["-db", &db], "0", 1)).unwrap();
    assert!(
        pairwise.contains("Database: ") && pairwise.contains("2 sequences;"),
        "{pairwise}"
    );
    assert!(
        !pairwise.contains("User specified sequence set"),
        "{pairwise}"
    );
    // A database sequence's heading is `>` and its stored title.
    assert!(pairwise.contains("\n>mela MelaMJNV\n"), "{pairwise}");
}

// blast_setup.c:716-735: `-dbsize` replaces the database length of the effective lengths, with
// `-db` and with `-subject` alike (the hit-saving average and the link cutoffs keep the real
// total: blast_setup.c:974-976, blast_engine.c:1407). A database length whose search space
// overflows NCBI's Int8 is LOSAT's refusal.
#[test]
fn the_database_size_gives_both_paths_the_same_statistics() {
    let (_dir, query, set, db) = inputs("dbsize");
    let subject = set.to_str().unwrap();
    let given_size = tblastx(&query, &["-db", &db, "-dbsize", "100000000"], "6", 1);
    assert!(
        tblastx(
            &query,
            &["-subject", subject, "-dbsize", "100000000"],
            "6",
            1
        ) == given_size,
        "-db and -subject differ with -dbsize"
    );
    let default_size = tblastx(&query, &["-db", &db], "6", 1);
    assert!(given_size != default_size && rows(&given_size) <= rows(&default_size));
    for value in ["0", "-5"] {
        assert!(
            tblastx(&query, &["-db", &db, "-dbsize", value], "6", 1) == default_size,
            "-dbsize {value}"
        );
    }
    let output = losat()
        .arg("tblastx")
        .query(&query)
        .args(["-db", &db, "-dbsize", "9000000000000000000", "-outfmt", "6"])
        .run();
    assert_eq!(output.code, Some(1));
    let stderr = output.stderr;
    assert!(
        stderr.contains(
            "overflows NCBI BLAST+'s 64-bit effective search space, which is not supported by LOSAT's TBLASTX"
        ),
        "{stderr}"
    );
}

// local_blast.cpp:177-224 (`CheckInternalData`): NCBI does not search a query batch without a
// valid context, so the sequence file is read by the first batch with one. A database without
// its `.nsq` answers a query of N letters (no valid context) as NCBI BLAST+ 2.17.0 does: a
// report without hits, exit status 0; with a second query in a batch of its own
// (`BATCH_SIZE=1`), that batch fails after the report of the first one.
#[test]
fn the_sequence_file_is_read_by_the_first_batch_with_a_valid_context() {
    let (dir, query, _, db) = inputs("nsq");
    std::fs::remove_file(format!("{db}.nsq")).unwrap();
    let all_n = record("nn all N", &"N".repeat(60));
    let unsearched = dir.join("nn.fna");
    std::fs::write(&unsearched, &all_n).unwrap();
    let output = losat()
        .arg("tblastx")
        .query(&unsearched)
        .args(["-db", &db])
        .run();
    assert_eq!(output.code, Some(0));
    let report = output.text();
    assert!(
        report.contains("Query= nn all N") && report.contains("***** No hits found *****"),
        "{report}"
    );
    let two = dir.join("nn_q.fna");
    std::fs::write(&two, all_n + &std::fs::read_to_string(&query).unwrap()).unwrap();
    let output = losat()
        .arg("tblastx")
        .query(&two)
        .args(["-db", &db])
        .env("BATCH_SIZE", "1")
        .run();
    assert_eq!(output.code, Some(3));
    let report = output.text();
    assert!(
        report.contains("Query= nn all N") && report.matches("Query= ").count() == 1,
        "{report}"
    );
    let stderr = output.stderr;
    assert!(
        stderr.ends_with("LOSAT engine error: Database memory map file error\n"),
        "{stderr}"
    );
}

// tblastx_app.cpp:203-209: NCBI writes each query batch's report after its search, and reads
// the titles of the batch's reported sequences there. In batches of one query (`BATCH_SIZE=1`)
// two queries that report the same sequences give the rows of `-subject` (the reported
// sequences are named by rank over all batches); without the `.nhr`, the second batch, the first
// with hits, fails with NCBI's database error after the first batch's report.
#[test]
fn query_batches_read_the_titles_of_their_reported_sequences() {
    let (dir, query, set, db) = inputs("batches");
    let genome = letters(&fasta("MjeNMV.fasta"));
    let two = dir.join("two.fna");
    std::fs::write(
        &two,
        record("q1 MjeNMV 1-3000", &genome[..3000])
            + &record("q2 MjeNMV 3001-6000", &genome[3000..6000]),
    )
    .unwrap();
    let search = |subjects: &[&str], query: &Path| {
        losat()
            .arg("tblastx")
            .query(query)
            .args(subjects)
            .args(["-outfmt", "6"])
            .env("BATCH_SIZE", "1")
            .ok()
            .stdout
    };
    let rows = search(&["-db", &db], &two);
    let text = String::from_utf8_lossy(&rows);
    for (query_id, subject_id) in [
        ("q1", "mela"),
        ("q1", "pemo"),
        ("q2", "mela"),
        ("q2", "pemo"),
    ] {
        assert!(
            text.lines()
                .any(|row| row.starts_with(&format!("{query_id}\t{subject_id}\t"))),
            "{query_id} x {subject_id}: {text}"
        );
    }
    assert!(rows == search(&["-subject", set.to_str().unwrap()], &two));
    std::fs::remove_file(format!("{db}.nhr")).unwrap();
    let first_unsearched = dir.join("nn_q.fna");
    std::fs::write(
        &first_unsearched,
        record("nn all N", &"N".repeat(60)) + &std::fs::read_to_string(&query).unwrap(),
    )
    .unwrap();
    let output = losat()
        .arg("tblastx")
        .query(&first_unsearched)
        .args(["-db", &db])
        .env("BATCH_SIZE", "1")
        .run();
    assert_eq!(output.code, Some(2));
    let report = output.text();
    assert!(
        report.contains("Query= nn all N") && report.matches("Query= ").count() == 1,
        "{report}"
    );
    // The first batch's warning (no valid context), then the error.
    let stderr = output.stderr;
    assert!(
        stderr.starts_with("Warning: [tblastx] Query_1 nn all N: ")
            && stderr
                .lines()
                .last()
                .is_some_and(|line| line.starts_with("LOSAT database error: ")),
        "{stderr}"
    );
}

// A sequence file shorter than its index says is LOSAT's refusal where NCBI reads past its
// mapping: it is raised by the first batch with a valid context, as NCBI's read errors are, after
// the reports of the batches before and the batch's warnings (line RG series D, D-SO-5; before,
// the run stopped there without the reports of the batches before).
#[test]
fn a_truncated_sequence_file_stops_the_run() {
    let (dir, query, _, db) = inputs("cut");
    let nsq = format!("{db}.nsq");
    let bytes = std::fs::read(&nsq).unwrap();
    std::fs::write(&nsq, &bytes[..bytes.len() / 2]).unwrap();
    let two = dir.join("nn_q.fna");
    std::fs::write(
        &two,
        record("nn all N", &"N".repeat(60)) + &std::fs::read_to_string(&query).unwrap(),
    )
    .unwrap();
    let run = |debug: bool| {
        let mut command = losat();
        command
            .arg("tblastx")
            .query(&two)
            .args(["-db", &db])
            .env("BATCH_SIZE", "1");
        if debug {
            // The reports kept after the loop (`report_stream::Off::Debug`), one batch at a time.
            command.env("LOSAT_DEBUG_REPORT_STREAM_TEST", "1");
        }
        command.run()
    };
    let output = run(false);
    assert_eq!(output, run(true));
    assert_eq!(output.code, Some(1));
    let report = output.text();
    assert!(
        report.matches("Query= ").count() == 1 && report.contains("Query= nn all N\n"),
        "{report}"
    );
    let stderr = output.stderr;
    assert!(
        stderr.starts_with("Warning: [tblastx] Query_1 nn all N: ")
            && stderr.lines().count() == 2
            && stderr.contains("passes the end of the file"),
        "{stderr}"
    );
}

// blast_args.cpp:2364-2381: `-db` excludes `-subject` and `-subject_loc` (NCBI's argument
// reader reports it, exit status 1); blast_app_util.hpp:185-203: a database that is not found is NCBI's
// `LOSAT database error` (NCBI's `BLAST Database error`), exit status 2.
#[test]
fn database_arguments_are_checked_as_ncbi_checks_them() {
    let output = losat()
        .arg("tblastx")
        .query(fasta("MjeNMV.fasta"))
        .db("x")
        .subject(fasta("MelaMJNV.fasta"))
        .run();
    assert_eq!(output.code, Some(1));
    let dir = scratch("losat-tblastx-db-search-missing");
    let output = losat()
        .arg("tblastx")
        .query(fasta("MjeNMV.fasta"))
        .db(dir.join("no_such_db"))
        .run();
    assert_eq!(output.code, Some(2));
    let stderr = output.stderr;
    assert!(
        stderr.starts_with(
            "LOSAT database error: No alias or index file found for nucleotide database ["
        ),
        "{stderr}"
    );
}

// Line DBID, ID4t fix 2b (formats 1 to 4 too since line RG T3c fix 1; every refusal since line RG
// series D, D-SO-5): the loop writes each query batch's reports when it takes the batch
// (`report_stream::check`, shown by `[X_STATS] TBXRPTSTREAM off=`), and those reports are the bytes
// of the reports written after the loop (here: a `LOSAT_DEBUG*` variable, which no code reads,
// keeps them after the loop and writes them one batch at a time; the db_search rows
// db.id.tblastx.stream.* compare them with NCBI's). A refusal comes in the batch that meets it, after
// the reports of the batches before, in both paths.
#[test]
fn each_query_batch_is_reported_as_the_loop_takes_it() {
    let ids = |name: &str| db_search(&format!("ids/{name}"));
    // A database of `tests/db_search/ids` by name, or a list of paths as given.
    let db_list = |db: &str| {
        if db.contains(std::path::is_separator) {
            db.to_string()
        } else {
            ids(db)
        }
    };
    let qnucl = test_file("seqid/fasta/qnucl.fa");
    let queries = test_file("db_search/ids/nucl.fna");
    let run = |query: &Path, db: &str, outfmt: &str, extra: &[&str], env: &[(&str, &str)]| {
        let mut command = losat();
        command
            .arg("tblastx")
            .query(query)
            .args([
                "-db",
                &db_list(db),
                "-max_hsps",
                "1",
                "-max_target_seqs",
                "5",
            ])
            .args(["-outfmt", outfmt])
            .args(extra);
        off_and_run(&mut command, env)
    };
    // The streamed run and the run that keeps the reports after the loop: the same exit status,
    // stdout and stderr (but the X_STATS line).
    let both = |query: &Path, db: &str, outfmt: &str, extra: &[&str], env: &[(&str, &str)]| {
        let what = format!("{} {db} outfmt {outfmt} {extra:?} {env:?}", query.display());
        let (off, streamed) = run(query, db, outfmt, extra, env);
        assert_eq!(off, "none", "{what}");
        let debug = [env, &[("LOSAT_DEBUG_REPORT_STREAM_TEST", "1")][..]].concat();
        let (after_loop, kept) = run(query, db, outfmt, extra, &debug);
        assert_eq!(after_loop, "debug", "{what}");
        assert_eq!(streamed.code, kept.code, "{what}");
        assert_eq!(streamed.stdout, kept.stdout, "{what}");
        assert_eq!(streamed.stderr, kept.stderr, "{what}");
        streamed
    };
    let batches = [("BATCH_SIZE", "1500")];
    let taxdb = [
        ("BATCH_SIZE", "1500"),
        ("BLASTDB", "tests/seqdb/taxdb/good"),
    ];
    // NCBI's messages of a taxonomy database with a bad magic number, with each batch's prefetch;
    // a taxonomy record that LOSAT refuses (`btd_empty`), in the first batch's report.
    let messages = [
        ("BATCH_SIZE", "1500"),
        ("BLASTDB", "tests/seqdb/taxdb/bad_magic"),
    ];
    let refused = [
        ("BATCH_SIZE", "1500"),
        ("BLASTDB", "tests/seqdb/taxdb/btd_empty"),
    ];
    for (db, outfmt, env, expected, status) in [
        ("nucl_v5", "0", &batches[..], "none", 0),
        ("nucl_v5", "6", &batches[..], "none", 0),
        ("nucl_v5", "7", &batches[..], "none", 0),
        ("nucl_v4", "0", &batches[..], "none", 0),
        ("nucl_v5", "7", &taxdb[..], "none", 0),
        ("nucl_v5", "7", &messages[..], "none", 0),
        // Where the taxonomy database names its taxid, outfmt 0 writes the title NCBI makes from it
        // (`ParsedSubject::with_source`; line RG T5, the RefSeq `NC_000019.1` without a title among
        // them); one with a bad magic number names none (line DBID N1b L1).
        ("nucl_v5", "0", &taxdb[..], "none", 0),
        ("nucl_v5", "0", &messages[..], "none", 0),
        ("nucl_v5", "7", &refused[..], "none", 1),
        ("njoined", "6", &batches[..], "none", 0),
        // Two sequences with one Seq-id, and one whose first Seq-id NCBI's lookup does not find:
        // each hit is its own record (line RG-ID E1).
        ("njoined", "0", &batches[..], "none", 0),
        ("nrefuse_v5", "6", &batches[..], "none", 0),
        // Formats 1 to 4 are written per batch as outfmt 0 (line RG T3c fix 1).
        ("nucl_v5", "1", &batches[..], "none", 0),
        ("nucl_v4", "4", &batches[..], "none", 0),
        ("njoined", "2", &batches[..], "none", 0),
        ("nucl_v5", "5", &batches[..], "format", 0),
        (
            "nucl_v5",
            "6",
            &[("BATCH_SIZE", "1000000")][..],
            "one_batch",
            0,
        ),
    ] {
        let what = format!("{db} outfmt {outfmt} {env:?}");
        if expected != "none" {
            assert_eq!(run(&queries, db, outfmt, &[], env).0, expected, "{what}");
            continue;
        }
        let streamed = both(&queries, db, outfmt, &[], env);
        assert_eq!(streamed.code, Some(status), "{what}");
        if status == 0 {
            assert!(streamed.stdout.len() > 1000, "{what}");
        }
    }
    // The query without hits at -evalue 1 first: the taxonomy record that LOSAT refuses is read for
    // the second batch's subjects, and its refusal comes after the first batch's report.
    let dir = scratch("losat-tblastx-db-search-stream");
    let text = std::fs::read_to_string(&qnucl).unwrap();
    let second = text.find("\n>").unwrap() + 1;
    let reversed = dir.join("reversed.fa");
    std::fs::write(&reversed, format!("{}{}", &text[second..], &text[..second])).unwrap();
    let output = both(
        &reversed,
        "nucl_v5",
        "7",
        &["-evalue", "1"],
        &[
            ("BATCH_SIZE", "1"),
            ("BLASTDB", "tests/seqdb/taxdb/btd_empty"),
        ],
    );
    assert_eq!(output.code, Some(1));
    assert_eq!(
        output.text(),
        format!(
            "# TBLASTX (LOSAT {})\n# Query: qn2 unrelated nucleotide (no hits expected)\n# Database: {}\n# 0 hits found\n",
            env!("CARGO_PKG_VERSION"),
            ids("nucl_v5")
        )
    );
    let stderr = output.stderr;
    let refusal = "unsupported database: the taxonomy record of taxid";
    assert!(stderr.contains(refusal), "{stderr}");
    // The first batch two letters long (no valid context: NCBI's warning and a report without
    // hits), then a batch that LOSAT refuses: the window that only the second batch's concatenated
    // query takes past 2^30. The first batch's report, the batch's warning, then the refusal (a
    // database that LOSAT cannot read, met by the first batch with a valid context:
    // `a_truncated_sequence_file_stops_the_run`).
    let window = dir.join("window.fa");
    std::fs::write(
        &window,
        format!(">tiny two letters\nAC\n{}", &text[..second]),
    )
    .unwrap();
    let size = ((1 << 30) - 100).to_string();
    for outfmt in ["7", "0"] {
        let output = both(
            &window,
            "nucl_v5",
            outfmt,
            &["-window_size", &size],
            &[("BATCH_SIZE", "1")],
        );
        assert_eq!(output.code, Some(1), "outfmt {outfmt}");
        let stdout = output.text();
        assert!(stdout.contains("tiny two letters"), "{stdout}");
        assert!(!stdout.contains("qn1"), "{stdout}");
        let stderr: Vec<&str> = output.stderr.lines().collect();
        assert_eq!(stderr.len(), 2, "{stderr:?}");
        assert!(
            stderr[0].starts_with("Warning: [tblastx] Query_1 tiny two letters"),
            "{stderr:?}"
        );
        assert!(
            stderr[1].contains(&format!("a -window_size of {size} "))
                && stderr[1].ends_with("is not supported by LOSAT's TBLASTX"),
            "{stderr:?}"
        );
    }
    // Review of D-SO-5, H1 and M2: batches whose hits have ids that lead NCBI's lookup elsewhere.
    // Two databases with parsed Seq-ids whose second sequence also holds the first's `gi|7001`
    // (`pa`, `pb`).
    let a = random_letters(7, 600);
    let b = random_letters(11, 600);
    let parsed_db = |name: &str, defline: &str, letters: &str| {
        let fasta = dir.join(format!("{name}.fa"));
        std::fs::write(&fasta, record(defline, letters)).unwrap();
        let options = ["-parse_seqids", "-blastdb_version", "5"];
        makeblastdb(&fasta, "nucl", &dir.join(name), &options)
    };
    let pa = parsed_db("pa", "gi|7001|ref|XA_000001.1| seq A", &a);
    let pb = parsed_db(
        "pb",
        "gi|7002|ref|XB_000001.1| seq B\u{1}gi|7001|ref|XA_000001.1| seq B second line",
        &b,
    );
    let mix2 = std::fs::read_to_string(test_file("db_search/multidb/mix2_q.fna")).unwrap();
    let second = mix2.find("\n>").unwrap() + 1;
    // H1: the batches of `qa` and `qb` report `pa` and `pb`, then the batch of the record whose
    // subject's lookup stops NCBI's prefetch (a list of version 5 databases with and without the
    // accession table, `multidb`; NCBI: "DB contains no accession info.", exit status 2). LOSAT
    // looks no id up and writes the reports of all four batches, in both paths.
    let stop = dir.join("stop.fna");
    std::fs::write(
        &stop,
        format!(
            "{}{}{}{}",
            &mix2[..second],
            record("qa query of A", &a),
            record("qb query of B", &b),
            &mix2[second..]
        ),
    )
    .unwrap();
    let multidb = "tests/db_search/multidb";
    let stop_dbs = format!("{pa} {pb} {multidb}/lddn {multidb}/ldan {multidb}/ldpn {multidb}/ldrn");
    for outfmt in ["6", "0"] {
        let output = both(
            &stop,
            &stop_dbs,
            outfmt,
            &["-evalue", "1e-10"],
            &[
                ("BATCH_SIZE", "1"),
                ("BLASTDB", "tests/seqdb/taxdb/bad_magic"),
            ],
        );
        assert_eq!(output.code, Some(0), "outfmt {outfmt}");
        let stdout = output.text();
        // The first query has the letters of `lddn` and `ldan`, the last those of `ldrn` and of the
        // first record of `ldpn`.
        let shown = if outfmt == "6" {
            [
                "qa\tXA_000001.1\t100.000\t",
                "qb\tXB_000001.1\t100.000\t",
                "mix2_u\tNM_000002.1\t100.000\t",
                "mix2_u\tloadord\t100.000\t",
                "ENST00000320868.9\tNM_000001.1\t100.000\t",
                "ENST00000320868.9\tNM_000002.1\t100.000\t",
            ]
        } else {
            [
                "\n>XA_000001.1 seq A\n",
                "\n>XB_000001.1 seq B\n",
                "\n>NM_000002.1 loadord the accession of ldp",
                "\n>loadord the unparsed hit at OID 0\n",
                "\n>NM_000001.1 loadord an accession of packed number 1",
                "\n>NM_000002.1 loadord packed number 2\n",
            ]
        };
        for shown in shown {
            assert!(stdout.contains(shown), "{shown}: {stdout}");
        }
        let stderr = output.stderr;
        assert!(!stderr.contains("accession info"), "{stderr}");
    }
    // M2 and L6: the batch of `qab` reports both, then the batch of `qa` reports `pa`, whose
    // Seq-align id `gi|7001` the load of `pb` registered last in the batch before: NCBI writes
    // `pb`'s letters for it (7.538 % identity); LOSAT writes `pa`'s own, which are the query's.
    let rule3 = dir.join("rule3.fna");
    std::fs::write(
        &rule3,
        record("qab query of A and B", &format!("{a}{b}")) + &record("qa query of A", &a),
    )
    .unwrap();
    let output = both(
        &rule3,
        &format!("{pa} {pb}"),
        "6",
        &["-evalue", "1e-10"],
        &[("BATCH_SIZE", "1")],
    );
    assert_eq!(output.code, Some(0));
    assert_eq!(
        output.text(),
        "qab\tXB_000001.1\t100.000\t200\t0\t0\t601\t1200\t1\t600\t3.89e-141\t484\n\
         qab\tXA_000001.1\t100.000\t199\t0\t0\t599\t3\t599\t3\t5.36e-141\t484\n\
         qa\tXA_000001.1\t100.000\t199\t0\t0\t599\t3\t599\t3\t2.59e-141\t484\n"
    );
    let stderr: Vec<&str> = output.stderr.lines().collect();
    assert!(
        stderr.iter().all(|line| line.starts_with("[X_STATS] ")),
        "{stderr:?}"
    );
    // A search space overflow in a later batch (`aliaskeys/n_nseq1_l62p3` with `alln_q.fna`,
    // `BATCH_SIZE=1`) streams (`off=none`) and writes the exact bytes of the off path (reports of
    // earlier batches, then the overflow refusal).
    let overflow = |extra: &[(&str, &str)]| {
        let mut command = losat();
        command.args([
            "tblastx",
            "-query",
            "tests/fasta/rps/alln_q.fna",
            "-db",
            "tests/db_search/aliaskeys/n_nseq1_l62p3",
            "-outfmt",
            "7",
        ]);
        off_and_run(command.env("BATCH_SIZE", "1"), extra)
    };
    let (stream_off, streamed) = overflow(&[]);
    let (kept_off, kept) = overflow(&[("LOSAT_DEBUG_REPORT_STREAM_TEST", "1")]);
    assert_eq!(stream_off, "none");
    assert_eq!(kept_off, "debug");
    assert_eq!(streamed.code, Some(1));
    assert_eq!(streamed, kept);
    assert!(!streamed.stdout.is_empty());
}
