//! A `-db` of many names under the process's limit of open files (`ulimit -n`): a search holds the
//! index and the sequence file of every volume and, with parsed Seq-ids, its LMDB file, as NCBI
//! BLAST+ 2.17.0 does, but the header file of a volume with a hit alone. With 30 databases of one
//! sequence, one of them with a hit, NCBI's blastn needs a limit of 66 and its blastp (databases
//! made with `-parse_seqids`) one of 100; a LOSAT that kept every volume's header file open after
//! the check of the Seq-ids (`SeqDb::has_parsed_seqids`) needed 93 and 123. The limits here lie
//! between the two, so that a few files which the test's own process leaves to its children do not
//! matter. NCBI is not run here.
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

/// `DATABASES` databases of one sequence in folders of their own under `dir`: the last one holds
/// the query's sequence. Returns the words of their `-db`.
fn databases(dir: &Path, dbtype: &str, alphabet: &[u8], options: &[&str]) -> String {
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
            let name = if at + 1 == DATABASES { "hit" } else { "other" };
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
    let names = databases(&dir, dbtype, alphabet, make);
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
    let run = losat(&dir, Some(45), &words);
    assert_eq!(
        (
            run.status.code(),
            String::from_utf8_lossy(&run.stderr).trim_end()
        ),
        (
            Some(3),
            "LOSAT engine error: Too many open files, please raise the open file limit"
        ),
        "{program}"
    );
}

#[test]
fn a_blastn_search_of_many_databases_opens_the_header_files_of_its_hits_alone() {
    assert_searched_under(80, "blastn", "nucl", b"ACGT", &[]);
}

#[test]
fn a_blastp_search_of_many_databases_opens_the_header_files_of_its_hits_alone() {
    let residues = b"ACDEFGHIKLMNPQRSTVWY";
    assert_searched_under(112, "blastp", "prot", residues, &["-parse_seqids"]);
}
