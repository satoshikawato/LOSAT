//! TBLASTX's `-db` search with each database sequence read where it is searched and reported
//! (`common::x_db_stream`, `tblastx::subjects::Subjects::Stream`) on a whole run of the binary.
//!
//! The stream replaced a copy of the whole database made before the first query batch; the unit
//! tests compare its frames and its errors with those of the copy, and the frozen NCBI `-db`
//! fixtures hold the reports. The properties under test are LOSAT's own: the reports at four
//! threads are those at one thread, in one query batch and in batches of one query (`BATCH_SIZE`:
//! each batch reads the sequences it reports), in every report form that reads the letters, with
//! each thread taking the next subject (`LOSAT_X_TBXNEXT`), with the board of the pairs
//! (`LOSAT_X_TBXBOARD`) and with the batches searched while the one before is reported
//! (`LOSAT_X_TBXPIPE`) and without; a custom tabular report that reads no letters gives the
//! columns of one that reads them; and a damaged database fails the same batch with the same error
//! at every thread count. The database has several volumes, a sequence with N blocks and single
//! ambiguity codes in a block of its own, and short ones in blocks of several.

use std::path::{Path, PathBuf};

use crate::support::{fasta, losat, makeblastdb, scratch, write_fasta, LosatCommand, Run};

fn letters(name: &str) -> Vec<u8> {
    crate::support::letters(&fasta(name)).into_bytes()
}

/// The MelaMJNV genome with an ambiguity code every 1000 bases (runs of one, the old format), and
/// the number of its runs.
fn mela_with_codes() -> (Vec<u8>, usize) {
    let mut mela = letters("MelaMJNV.fasta");
    let at: Vec<usize> = (500..mela.len()).step_by(1000).collect();
    for &at in &at {
        mela[at] = b"NRYKMSWBDHV"[at / 1000 % 11];
    }
    (mela, at.len())
}

/// The subjects, in volumes of at most 20,000 bytes: the PemoMJNVA genome with N blocks (a block of
/// its own), 40 pieces of 1,500 bases of both genomes (every fourth with one N; blocks of several),
/// and last, alone in its volume, MelaMJNV with its codes (`mela_with_codes`). The queries: 60 N
/// (no valid context), the first 6 kb of MjeNMV and 3 kb of each genome.
fn inputs(dir: &Path) -> (String, PathBuf) {
    let (mela, _) = mela_with_codes();
    let mut pemo = letters("PemoMJNVA.fasta");
    for (start, length) in [(20_000, 300), (60_000, 40)] {
        pemo[start..start + length].fill(b'N');
    }
    let mut set = vec![("pemo PemoMJNVA with N blocks".to_owned(), pemo.clone())];
    for piece in 0..40 {
        let source = if piece % 2 == 0 { &mela } else { &pemo };
        let start = (piece * 7_919) % (source.len() - 1_500);
        let mut letters = source[start..start + 1_500].to_vec();
        if piece % 4 == 1 {
            letters[700] = b'N';
        }
        set.push((format!("piece{piece}"), letters));
    }
    set.push((
        "mela_amb MelaMJNV with ambiguity codes".to_owned(),
        mela.clone(),
    ));
    let set_file = write_fasta(dir.join("set.fna"), &set, 70);
    let db = makeblastdb(
        &set_file,
        "nucl",
        &dir.join("set"),
        &["-max_file_sz", "20000"],
    );
    let queries = [
        ("nn all N", vec![b'N'; 60]),
        ("mje6k", letters("MjeNMV.fasta")[..6000].to_vec()),
        ("mela3k", mela[100_000..103_000].to_vec()),
        (
            "pemo3k",
            letters("PemoMJNVA.fasta")[30_000..33_000].to_vec(),
        ),
    ];
    let query = write_fasta(dir.join("q.fna"), &queries, 70);
    (db, query)
}

/// One search of `query` on `db` with `outfmt` at `threads` threads, whatever its exit status is.
fn tblastx(query: &Path, db: &str, outfmt: &str, threads: u32, env: &[(&str, &str)]) -> Run {
    losat()
        .vars(env)
        .arg("tblastx")
        .query(query)
        .args(["-db", db, "-outfmt", outfmt])
        .threads(threads)
        .run()
}

/// A custom tabular report of every field that reads the letters of the subjects.
const LETTERS: &str =
    "6 qseqid sseqid pident nident mismatch positive ppos qstart qend sstart send btop qseq sseq evalue bitscore";

// The query batches change the rows of TBLASTX (as they did with the copy of the database), so
// each search is compared with the search at one thread in the same batches.
#[test]
fn the_reports_do_not_depend_on_the_threads_or_the_switches() {
    let dir = scratch("losat-tblastx-db-stream-reports");
    let (db, query) = inputs(&dir);
    let batches = [("BATCH_SIZE", "1")];
    for outfmt in [LETTERS, "0", "7", "5"] {
        for env in [&[][..], &batches[..]] {
            let reference = tblastx(&query, &db, outfmt, 1, env);
            assert_eq!(reference.code, Some(0), "{outfmt}: {}", reference.stderr);
            assert!(reference.stdout.len() > 10_000, "{outfmt}: a short report");
            assert!(
                tblastx(&query, &db, outfmt, 4, env) == reference,
                "{outfmt}: 4 threads {env:?}"
            );
        }
    }
    let reference = tblastx(&query, &db, LETTERS, 1, &batches);
    for switch in ["LOSAT_X_TBXNEXT", "LOSAT_X_TBXBOARD", "LOSAT_X_TBXPIPE"] {
        let env = [("BATCH_SIZE", "1"), (switch, "0")];
        assert!(
            tblastx(&query, &db, LETTERS, 4, &env) == reference,
            "{switch}=0"
        );
    }
}

/// A custom tabular report without a field that reads the letters of the subjects does not read
/// the sequences for the report (`tabular::reads_letters`), with comments and as CSV too; its
/// columns are those of the report that reads them.
#[test]
fn a_report_without_letters_gives_the_columns_of_one_with_them() {
    let dir = scratch("losat-tblastx-db-stream-columns");
    let (db, query) = inputs(&dir);
    let env = [("BATCH_SIZE", "1")];
    let with = tblastx(&query, &db, LETTERS, 4, &env);
    assert_eq!(with.code, Some(0), "{}", with.stderr);
    let columns = |report: &[u8], delimiter: char, picked: &[usize]| -> Vec<String> {
        String::from_utf8_lossy(report)
            .lines()
            .filter(|row| !row.starts_with('#'))
            .map(|row| {
                let fields: Vec<&str> = row.split(delimiter).collect();
                picked
                    .iter()
                    .map(|&i| fields[i])
                    .collect::<Vec<_>>()
                    .join("\t")
            })
            .collect()
    };
    let rows = columns(&with.stdout, '\t', &[0, 1, 14, 15]);
    assert!(rows.len() > 100, "{} rows", rows.len());
    for (outfmt, delimiter) in [
        ("6 qseqid sseqid evalue bitscore score", '\t'),
        ("7 qseqid sseqid evalue bitscore", '\t'),
        ("10 qseqid sseqid evalue bitscore", ','),
    ] {
        let without = tblastx(&query, &db, outfmt, 4, &env);
        assert_eq!(without.code, Some(0), "{outfmt}: {}", without.stderr);
        assert_eq!(
            columns(&without.stdout, delimiter, &[0, 1, 2, 3]),
            rows,
            "{outfmt}"
        );
    }
}

// local_blast.cpp:177-224 (`CheckInternalData`): NCBI does not search a query batch without a
// valid context, so the sequence file is read by the first batch with one (as
// `tblastx_db_search.rs` `the_sequence_file_is_read_by_the_first_batch_with_a_valid_context`).
// The database is checked before the search from its index and the lengths of its files
// (`common::database::x_check_nucleotide_stores`, `SeqDb::check_nucleotide_search_block`), without
// a read of the sequences. The reports of the batches before the failed one are written
// with NCBI's errors (an engine error) and with LOSAT's refusals (since line RG series D, D-SO-5;
// before, a refusal stopped the run before them), whether the reports are written batch by batch
// (outfmt 7) or after the loop (outfmt 5).
#[test]
fn a_damaged_database_fails_the_same_batch_with_the_same_error() {
    let dir = scratch("losat-tblastx-db-stream-damaged");
    let (db, query) = inputs(&dir);
    let (mela, runs) = mela_with_codes();
    let last = std::fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.to_string_lossy().ends_with(".nsq"))
        .max()
        .unwrap();
    let original = std::fs::read(&last).unwrap();
    // The sentinel byte, the 2-bit data, then the ambiguity data: a count word and a word per run.
    let ambiguity = 1 + mela.len() / 4 + 1;
    assert_eq!(original.len(), ambiguity + 4 + 4 * runs, "one sequence");
    let count =
        |bytes: &[u8]| u32::from_be_bytes(bytes[ambiguity..ambiguity + 4].try_into().unwrap());
    let mut long_count = original.clone();
    long_count[ambiguity..ambiguity + 4].copy_from_slice(&(count(&original) + 100).to_be_bytes());
    let mut remainder = original.clone();
    remainder[ambiguity - 1] ^= 1;
    let env = [("BATCH_SIZE", "1")];
    for (what, bytes, error) in [
        (
            "count past the end",
            Some(long_count),
            Some("the ambiguity data of database sequence 41 cannot be read"),
        ),
        ("remainder", Some(remainder), None),
        (
            // Dropping ~12 bytes stays inside the last 4 KiB page, so NCBI reads zero-filled
            // trailing ambiguity words and completes without error.
            "cut in the ambiguity data",
            Some(original[..ambiguity + 8].to_vec()),
            None,
        ),
        (
            "cut in the 2-bit data",
            Some(original[..ambiguity / 2].to_vec()),
            Some("passes the end of the file"),
        ),
        ("missing", None, Some("Database memory map file error")),
    ] {
        match &bytes {
            Some(bytes) => std::fs::write(&last, bytes).unwrap(),
            None => std::fs::remove_file(&last).unwrap(),
        }
        for outfmt in ["7", "5"] {
            let what = format!("{what} outfmt {outfmt}");
            let one = tblastx(&query, &db, outfmt, 1, &env);
            match error {
                Some(error) => {
                    assert_ne!(one.code, Some(0), "{what}: {}", one.stderr);
                    assert!(one.stderr.contains(error), "{what}: {}", one.stderr);
                    // NCBI's error and LOSAT's refusal come after the first batch's report.
                    let engine = one.code == Some(3);
                    assert_eq!(engine, error == "Database memory map file error", "{what}");
                    let report = String::from_utf8_lossy(&one.stdout);
                    assert!(report.contains("nn all N"), "{what}: {report}");
                    assert!(!report.contains("mje6k"), "{what}: {report}");
                }
                None => {
                    assert_eq!(one.code, Some(0), "{what}: {}", one.stderr);
                    assert!(!one.stdout.is_empty(), "{what}");
                }
            }
            for (threads, switch) in [
                (2, None),
                (4, None),
                (4, Some("LOSAT_X_TBXPIPE")),
                (4, Some("LOSAT_X_TBXBOARD")),
            ] {
                let env: Vec<_> = env
                    .iter()
                    .copied()
                    .chain(switch.map(|s| (s, "0")))
                    .collect();
                assert!(
                    tblastx(&query, &db, outfmt, threads, &env) == one,
                    "{what}: {threads} threads {switch:?}"
                );
            }
        }
        std::fs::write(&last, &original).unwrap();
    }
}
