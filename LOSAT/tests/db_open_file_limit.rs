//! A `-db` of many names under the process's limit of open files (`ulimit -n`): a search holds the
//! index and the sequence file of every volume and, with parsed Seq-ids, its LMDB file, as NCBI
//! BLAST+ 2.17.0 does, but the header file of a volume with a hit alone. With 30 databases of one
//! sequence, one of them with a hit, NCBI's blastn needs a limit of 65 and its blastp (databases
//! made with `-parse_seqids`) one of 100; a LOSAT that kept every volume's header file open after
//! the check of the Seq-ids (`SeqDb::has_parsed_seqids`) needed 93 and 123. The limits here lie
//! between the two, so that a few files which the test's own process leaves to its children, and the
//! log that a build with the `blastx-worker-probe` feature holds open, do not matter. A header file
//! that does not open, past the limit or missing, ends a search with NCBI's error also where a
//! negative seqid list makes the search itself read the header. NCBI is not run here.
#![cfg(unix)]

use std::path::Path;
use std::process::{Command, Output};

mod temp_support;
use temp_support::{home_and_worker_log, unique_dir, Finished};

const DATABASES: usize = 30;

/// `losat words` in `dir` with at most `limit` open files (the process's own limit for `None`).
fn losat(dir: &Path, limit: Option<u32>, words: &[&str]) -> Finished<Output> {
    let limit = limit.map_or(String::new(), |limit| format!("ulimit -n {limit} && "));
    let mut command = Command::new("sh");
    command
        .args(["-c", &format!("{limit}exec \"$0\" \"$@\"")])
        .arg(env!("CARGO_BIN_EXE_losat"))
        .args(words)
        .current_dir(dir)
        .env_remove("BLASTDB");
    let files = home_and_worker_log(&mut command, "db_open_file_limit");
    Finished::new(command.output().unwrap(), files)
}

/// `count` letters of `alphabet`, in the order that `seed` gives.
fn letters(seed: u64, alphabet: &[u8], count: usize) -> String {
    let mut state = seed;
    (0..count)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            char::from(alphabet[(state >> 33) as usize % alphabet.len()])
        })
        .collect()
}

/// `DATABASES` databases of one sequence in folders of their own under `dir`: the last `hits` of
/// them hold the query's sequence (`hit.fa`, `>hit`), the others `>other`. Returns the words of
/// their `-db`.
fn databases(dir: &Path, dbtype: &str, alphabet: &[u8], options: &[&str], hits: usize) -> String {
    let make = |name: &str, seed: u64| {
        let fasta = format!("{name}.fa");
        let record = format!(">{name}\n{}\n", letters(seed, alphabet, 400));
        std::fs::write(dir.join(&fasta), record).unwrap();
        let words = [
            &[
                "makeblastdb",
                "-in",
                &fasta,
                "-dbtype",
                dbtype,
                "-out",
                name,
            ],
            options,
        ]
        .concat();
        let made = losat(dir, None, &words);
        assert!(made.status.success(), "{:?}", *made);
    };
    make("other", 11);
    make("hit", 22);
    let names: Vec<String> = (0..DATABASES)
        .map(|at| {
            let name = if at + hits >= DATABASES {
                "hit"
            } else {
                "other"
            };
            let folder = format!("d{at:02}");
            std::fs::create_dir(dir.join(&folder)).unwrap();
            for entry in std::fs::read_dir(dir).unwrap() {
                let path = entry.unwrap().path();
                if path.is_file() && path.file_stem().is_some_and(|stem| stem == name) {
                    let copy = dir.join(&folder).join(path.file_name().unwrap());
                    std::fs::copy(&path, copy).unwrap();
                }
            }
            format!("{folder}/{name}")
        })
        .collect();
    names.join(" ")
}

/// The search of `program` over the databases under `limit` open files reports the one hit.
fn assert_searched_under(limit: u32, program: &str, dbtype: &str, alphabet: &[u8], make: &[&str]) {
    let dir = unique_dir(&format!("db_open_file_limit_{program}"));
    let names = databases(&dir, dbtype, alphabet, make, 1);
    let words = [
        program,
        "-query",
        "hit.fa",
        "-db",
        &names,
        "-outfmt",
        "6 sseqid pident length",
    ];
    for threads in ["1", "4"] {
        let words = [&words[..], &["-num_threads", threads]].concat();
        let run = losat(&dir, Some(limit), &words);
        let shown = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(0), "{program}: {shown}");
        assert_eq!(
            String::from_utf8_lossy(&run.stdout),
            "hit\t100.000\t400\n",
            "{program}: {shown}"
        );
    }
    // A limit that the index files keep and the sequence files pass: NCBI's text and exit status.
    assert_fails(
        &dir,
        Some(45),
        &words,
        3,
        &format!("engine error: {TOO_MANY}"),
    );
}

const RESIDUES: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
const TOO_MANY: &str = "Too many open files, please raise the open file limit";

/// `losat words` in `dir` under `limit` open files ends with exit status `code` and `error` as the
/// last line of standard error, and writes no row.
fn assert_fails(dir: &Path, limit: Option<u32>, words: &[&str], code: i32, error: &str) {
    let run = losat(dir, limit, words);
    let shown = String::from_utf8_lossy(&run.stderr);
    assert_eq!(
        (run.status.code(), shown.lines().last()),
        (Some(code), Some(format!("LOSAT {error}").as_str())),
        "{words:?}: {shown}"
    );
    assert!(run.stdout.is_empty(), "{words:?}");
}

#[test]
fn a_blastn_search_of_many_databases_opens_the_header_files_of_its_hits_alone() {
    assert_searched_under(80, "blastn", "nucl", b"ACGT", &[]);
}

#[test]
fn a_blastp_search_of_many_databases_opens_the_header_files_of_its_hits_alone() {
    assert_searched_under(112, "blastp", "prot", RESIDUES, &["-parse_seqids"]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:240-251
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203
/// With a hit in 29 of 30 databases a limit of 75 lets every index and sequence file open, and not
/// every header file of the hits. Without a list a report reads the headers: NCBI BLAST+ 2.17.0
/// ends with its database error, exit status 2, under limits of 64 to 92, and LOSAT with the same.
/// Under a negative seqid list the search reads them: in the traceback (blastp) that is the same
/// error (NCBI, which holds the list's 30 LMDB files too, gives it under 93 to 121, and under 65 to
/// 92 the engine error of a sequence file); in the preliminary stage (tblastx) it is the engine
/// error, exit status 3, NCBI's under 65 to 121. Under 64 NCBI's blastp and tblastx with the list
/// end with exit status 255.
#[test]
fn a_header_file_past_the_limit_of_open_files_is_ncbis_error() {
    let database_error = format!("database error: {TOO_MANY}");
    let engine_error = format!("engine error: {TOO_MANY}");
    let list = ["-negative_seqidlist", "other.txt"];
    for (program, dbtype, alphabet, lists, code, error) in [
        ("blastn", "nucl", &b"ACGT"[..], &[][..], 2, &database_error),
        ("blastp", "prot", RESIDUES, &list, 2, &database_error),
        ("tblastx", "nucl", b"ACGT", &list, 3, &engine_error),
    ] {
        let dir = unique_dir(&format!("db_open_file_limit_headers_{program}"));
        let make: &[&str] = match lists {
            [] => &[],
            _ => &["-parse_seqids"],
        };
        let names = databases(&dir, dbtype, alphabet, make, DATABASES - 1);
        std::fs::write(dir.join("other.txt"), "other\n").unwrap();
        let words = [program, "-query", "hit.fa", "-db", &names, "-outfmt", "6"];
        let words = [&words[..], lists].concat();
        for threads in ["1", "4"] {
            let words = [&words[..], &["-num_threads", threads]].concat();
            assert_fails(&dir, Some(75), &words, code, error);
        }
    }
}

/// TBLASTN and TBLASTX start their pool of threads after their database files are open. A build
/// with the `blastx-worker-probe` feature (the `--all-features` tests) writes a line to its log
/// when the pool starts: under every limit of open files the search ends as one without the probe,
/// with exit status 0 or NCBI's text, never with a panic of the probe (exit status 101), because the
/// log opens before the run's files.
#[test]
fn a_search_with_threads_ends_with_ncbis_text_under_every_limit_of_open_files() {
    let dir = unique_dir("db_open_file_limit_pool");
    let names = databases(&dir, "nucl", b"ACGT", &[], 1);
    std::fs::write(
        dir.join("hit.faa"),
        format!(">protein\n{}\n", letters(33, RESIDUES, 130)),
    )
    .unwrap();
    let ends = [
        format!("LOSAT database error: {TOO_MANY}"),
        format!("LOSAT engine error: {TOO_MANY}"),
    ];
    let mut other = Vec::new();
    for (program, query) in [("tblastx", "hit.fa"), ("tblastn", "hit.faa")] {
        let words = [
            program,
            "-query",
            query,
            "-db",
            &names,
            "-outfmt",
            "6",
            "-num_threads",
            "4",
        ];
        for limit in 40..=80 {
            let run = losat(&dir, Some(limit), &words);
            let shown = String::from_utf8_lossy(&run.stderr);
            let last = shown.lines().last().unwrap_or_default();
            let ended = match run.status.code() {
                Some(0) => true,
                Some(2 | 3) => ends.iter().any(|end| end == last),
                _ => false,
            };
            if !ended {
                other.push(format!("{program} {limit}: {:?} {last}", run.status.code()));
            }
        }
    }
    assert!(other.is_empty(), "{other:#?}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:240-251
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203
/// A header file that is missing, read by a search under a negative seqid list: NCBI BLAST+
/// 2.17.0's database error in the traceback (its own text, exit status 2), its engine error in the
/// preliminary stage, the re-evaluation of an ungapped search (exit status 3).
#[test]
fn a_missing_header_file_under_a_negative_seqid_list_is_ncbis_error() {
    let engine_error = "engine error: Database memory map file error";
    for (dbtype, alphabet, extension, searches) in [
        (
            "prot",
            RESIDUES,
            "phr",
            &[("blastp", false), ("psiblast", false)][..],
        ),
        (
            "nucl",
            b"ACGT",
            "nhr",
            &[("blastn", false), ("blastn", true), ("tblastx", true)],
        ),
    ] {
        let dir = unique_dir(&format!("db_open_file_limit_missing_{dbtype}"));
        let names = databases(&dir, dbtype, alphabet, &["-parse_seqids"], 1);
        std::fs::write(dir.join("other.txt"), "other\n").unwrap();
        let header = format!("d{:02}/hit.{extension}", DATABASES - 1);
        std::fs::remove_file(dir.join(&header)).unwrap();
        // NCBI names the file by its whole path, from the working directory (`getcwd`).
        let header = dir.canonicalize().unwrap().join(header);
        for &(program, preliminary) in searches {
            let words = [program, "-query", "hit.fa", "-db", &names, "-outfmt", "6"];
            let mut words = [&words[..], &["-negative_seqidlist", "other.txt"]].concat();
            if program == "blastn" && preliminary {
                words.push("-ungapped");
            }
            if preliminary {
                assert_fails(&dir, None, &words, 3, engine_error);
            } else {
                let error = format!(
                    "database error: Error: File ({}) not found.",
                    header.display()
                );
                assert_fails(&dir, None, &words, 2, &error);
            }
        }
    }
}
