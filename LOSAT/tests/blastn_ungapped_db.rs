//! `blastn -ungapped -db`: the HSPs of each database sequence are re-evaluated in the preliminary
//! stage on the letters of the sequence with its ambiguity codes (`Blast_HSPListReevaluateUngapped`,
//! blast_hits.c:2608-2737), which LOSAT takes from the block that the sequence was searched in
//! (`BlastnDatabase::with_blastna`), at its place in that block.
//!
//! The database is generated here with a fixed PRNG (`write_inputs`): 600 sequences of 500 to 799
//! letters in two volumes, so that nearly every sequence is inside a block, the second volume's
//! blocks do not start at ordinal id 0 and, at 4 threads, most blocks start inside a volume. Every
//! fourth sequence is a copy of one of four queries with one letter in 25 drawn again, most of them
//! with ambiguity codes inside the match (a run of N or single codes), a third with masks. The
//! expected rows are NCBI BLAST+ 2.17.0's
//! (`tests/fixtures/db_search_long/ungapped_db.<case>.6.out`): NCBI's makeblastdb and blastn
//! `-num_threads 1` on the same inputs (`UNGAPPED_DB_DIR=<dir>` keeps them there; README.md of
//! that fixture directory).
//!
//! NCBI's multithreaded scan of a database ends at a sequence of negative length, and LOSAT's
//! threads can have searched sequences after it by then: the second test damages those, and
//! nothing of them (an error of the re-evaluation, a warning) may reach the run.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

/// The binary with no `LOSAT_*` variable that chooses a code path (`LOSAT_BLASTX_WORKER_LOG`
/// stays, as in `blastn_db_search.rs`).
fn losat() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command
}

/// xorshift64*: the inputs' letters and mutations, the same on every host.
struct Prng(u64);

impl Prng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    fn below(&mut self, end: usize) -> usize {
        (self.next() >> 32) as usize % end
    }

    fn letter(&mut self) -> u8 {
        b"ACGT"[self.below(4)]
    }

    fn letters(&mut self, length: usize) -> Vec<u8> {
        (0..length).map(|_| self.letter()).collect()
    }
}

const SEQUENCES: usize = 600;
/// The volume size limit (`-max_file_sz`) that cuts the sequences into two volumes.
const MAX_FILE_SZ: &str = "64000";

/// Writes `ug.fna` (the sequences), `ug_masks.asnt` (their masks) and `ugq.fna` (the queries) into
/// `dir`.
fn write_inputs(dir: &Path) {
    let mut prng = Prng(20_261_227);
    let queries: Vec<Vec<u8>> = (0..4).map(|_| prng.letters(450)).collect();
    let mut fasta = String::new();
    let mut locations = Vec::new();
    for i in 0..SEQUENCES {
        let length = 500 + prng.below(300);
        let mut sequence = prng.letters(length);
        if i % 4 == 3 {
            let query = &queries[prng.below(4)];
            let at = prng.below(length - query.len());
            for (place, &letter) in sequence[at..].iter_mut().zip(query) {
                *place = if prng.below(25) == 0 {
                    prng.letter()
                } else {
                    letter
                };
            }
            match prng.below(3) {
                0 => {
                    let run = at + 50 + prng.below(300);
                    let end = run + 1 + prng.below(20);
                    sequence[run..end].fill(b'N');
                }
                1 => {
                    for _ in 0..4 {
                        sequence[at + prng.below(query.len())] = b"RYKMSWBDHVN"[prng.below(11)];
                    }
                }
                _ => {}
            }
            if prng.below(3) == 0 {
                let from = at + 60 + prng.below(250);
                let to = from + prng.below(40);
                locations.push(format!(
                    "      packed-int {{\n        {{\n          from {from},\n          to {to},\n          id local id {}\n        }}\n      }}",
                    i + 1
                ));
            }
        }
        writeln!(fasta, ">u{} ungapped database test", i + 1).unwrap();
        for line in sequence.chunks(80) {
            fasta.push_str(std::str::from_utf8(line).unwrap());
            fasta.push('\n');
        }
    }
    std::fs::write(dir.join("ug.fna"), fasta).unwrap();
    let mut masks = String::from(
        "Blast-db-mask-info ::= {\n  algo-id 2,\n  algo-program dust,\n  algo-options \
         \"ungapped\",\n  masks {\n    masks {\n",
    );
    masks.push_str(&locations.join(",\n"));
    masks.push_str("\n    },\n    more FALSE\n  }\n}\n");
    std::fs::write(dir.join("ug_masks.asnt"), masks).unwrap();
    let mut text = String::new();
    for (n, query) in queries.iter().enumerate() {
        writeln!(text, ">ugq{n}\n{}", std::str::from_utf8(query).unwrap()).unwrap();
    }
    std::fs::write(dir.join("ugq.fna"), text).unwrap();
}

/// The frozen cases: the name and the arguments besides the inputs, the format and the threads.
const CASES: [(&str, &[&str]); 3] = [
    ("w11", &["-task", "blastn"]),
    ("megablast", &["-task", "megablast"]),
    ("hard", &["-task", "blastn", "-db_hard_mask", "11"]),
];

/// The tabular columns: those that read the subject's letters among them.
const OUTFMT: &str = "6 qseqid sseqid length nident mismatch qstart qend sstart send evalue score";

/// The run's directory, removed when the test ends, also when an assert fails, unless
/// `UNGAPPED_DB_DIR` names it (kept).
struct RunDir {
    path: PathBuf,
    keep: bool,
}

impl Drop for RunDir {
    fn drop(&mut self) {
        if !self.keep {
            let _ = std::fs::remove_dir_all(&self.path);
        }
    }
}

#[test]
fn ungapped_hsps_of_a_database_are_reevaluated_on_their_own_sequence_as_ncbi() {
    let run_dir = match std::env::var_os("UNGAPPED_DB_DIR") {
        Some(dir) => RunDir {
            path: PathBuf::from(dir),
            keep: true,
        },
        None => RunDir {
            path: std::env::temp_dir()
                .join(format!("losat-blastn-ungapped-db-{}", std::process::id())),
            keep: false,
        },
    };
    let dir = run_dir.path.as_path();
    std::fs::create_dir_all(dir).unwrap();
    write_inputs(dir);
    let db = dir.join("ug").to_str().unwrap().to_string();
    let output = losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(dir.join("ug.fna"))
        .args([
            "-dbtype",
            "nucl",
            "-out",
            &db,
            "-max_file_sz",
            MAX_FILE_SZ,
            "-mask_data",
        ])
        .arg(dir.join("ug_masks.asnt"))
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(
        dir.join("ug.01.nsq").exists() && !dir.join("ug.02.nsq").exists(),
        "the database has two volumes"
    );
    let mut failed = Vec::new();
    for (name, args) in CASES {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/db_search_long")
            .join(format!("ungapped_db.{name}.6.out"));
        let expected =
            std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
        for threads in [1, 4] {
            let output = losat()
                .arg("blastn")
                .arg("-query")
                .arg(dir.join("ugq.fna"))
                .args(["-db", &db, "-ungapped", "-evalue", "1e-10"])
                .args(args)
                .args(["-outfmt", OUTFMT, "-num_threads", &threads.to_string()])
                .output()
                .expect("run losat blastn");
            assert!(
                output.status.success() && output.stderr.is_empty(),
                "{name} at {threads} threads: {}",
                String::from_utf8_lossy(&output.stderr)
            );
            if output.stdout != expected {
                failed.push(format!("{name} at {threads} threads"));
            }
        }
    }
    assert!(failed.is_empty(), "rows differ from NCBI's: {failed:?}");
}

/// The ordinal id whose index entry gets a negative length (its letters end where they start).
const STOP: usize = 5;
/// The first ordinal id with damage: a sequence with hits, blocks after `STOP`'s.
const FIRST_DAMAGED: usize = 63;

/// The big-endian number at `at` of an index file.
fn number(bytes: &[u8], at: usize) -> usize {
    u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap()) as usize
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
#[test]
fn nothing_of_the_sequences_after_a_negative_length_reaches_a_multithreaded_ungapped_search() {
    let run_dir = RunDir {
        path: std::env::temp_dir().join(format!(
            "losat-blastn-ungapped-db-stop-{}",
            std::process::id()
        )),
        keep: false,
    };
    let dir = run_dir.path.as_path();
    std::fs::create_dir_all(dir).unwrap();
    write_inputs(dir);
    std::fs::write(dir.join("neg.txt"), "u1\n").unwrap();
    let db = dir.join("ug");
    let output = losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(dir.join("ug.fna"))
        .args(["-dbtype", "nucl", "-parse_seqids", "-out"])
        .arg(&db)
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    // The offsets of a version 5 index, after its three texts, the number of sequences, their
    // total length and the longest one's: of the headers, the letters and the ambiguity data.
    let mut index = std::fs::read(dir.join("ug.nin")).unwrap();
    let mut at = 12;
    for _ in 0..3 {
        at += 4 + number(&index, at);
    }
    assert_eq!(number(&index, at), SEQUENCES);
    let headers = at + 16;
    let letters = headers + 4 * (SEQUENCES + 1);
    let ambiguities = letters + 4 * (SEQUENCES + 1);
    let stored_letters = std::fs::read(dir.join("ug.nsq")).unwrap();
    let stored_headers = std::fs::read(dir.join("ug.nhr")).unwrap();
    // The ambiguity data's count past their end, a header that is no ASN.1, and a title of the
    // type UTF8String (0x0c) where a VisibleString (0x1a) is expected.
    let mut bad_letters = stored_letters.clone();
    let mut bad_headers = stored_headers.clone();
    let mut utf8_headers = stored_headers.clone();
    for ordinal in (FIRST_DAMAGED..SEQUENCES).step_by(4) {
        let from = number(&index, ambiguities + 4 * ordinal);
        if number(&index, letters + 4 * (ordinal + 1)) - from >= 4 {
            bad_letters[from] |= 0x7f;
            bad_letters[from + 1..from + 4].fill(0xff);
        }
        let from = number(&index, headers + 4 * ordinal);
        let end = number(&index, headers + 4 * (ordinal + 1));
        bad_headers[from..from + 8].fill(0xff);
        let title = from
            + stored_headers[from..end]
                .windows(8)
                .position(|text| text == b"ungapped")
                .unwrap();
        assert_eq!(utf8_headers[title - 2], 0x1a);
        utf8_headers[title - 2] = 0x0c;
    }
    let start = index[letters + 4 * STOP..][..4].to_vec();
    index[ambiguities + 4 * STOP..][..4].copy_from_slice(&start);
    std::fs::write(dir.join("ug.nin"), &index).unwrap();

    // NCBI BLAST+ 2.17.0's rows at `-num_threads 4` for each damage: the hits before `STOP`. The
    // negative seqid list takes `u1`'s letters from the search space.
    let rows = |evalues: [&str; 2]| {
        format!(
            "ugq3\tu4\t343\t334\t9\t108\t450\t136\t478\t{}\t641\n\
             ugq3\tu4\t89\t87\t2\t1\t89\t29\t117\t{}\t168\n",
            evalues[0], evalues[1]
        )
    };
    let all = rows(["2.54e-169", "3.86e-39"]);
    let listed = rows(["2.53e-169", "3.85e-39"]);
    let run = |list: bool, threads: &str, rounds: bool| {
        let mut command = losat();
        if rounds {
            command.env("LOSAT_X_BNDBSTREAM", "0");
        }
        command
            .arg("blastn")
            .arg("-query")
            .arg(dir.join("ugq.fna"))
            .arg("-db")
            .arg(&db)
            .args(["-task", "blastn", "-ungapped", "-evalue", "1e-10"])
            .args(["-outfmt", OUTFMT, "-num_threads", threads]);
        if list {
            command.arg("-negative_seqidlist").arg(dir.join("neg.txt"));
        }
        let output = command.output().expect("run losat blastn");
        // Without the advice on a seqid list in text form.
        let messages: Vec<String> = String::from_utf8_lossy(&output.stderr)
            .lines()
            .filter(|line| !line.contains("To obtain better run time performance"))
            .map(str::to_string)
            .collect();
        (
            output.status.success(),
            String::from_utf8_lossy(&output.stdout).into_owned(),
            messages.join("\n"),
        )
    };
    let cases = [
        (
            "ambiguity data",
            "ug.nsq",
            &bad_letters,
            &stored_letters,
            false,
        ),
        ("header", "ug.nhr", &bad_headers, &stored_headers, true),
        ("UTF8String", "ug.nhr", &utf8_headers, &stored_headers, true),
    ];
    let mut failed = Vec::new();
    for (name, file, damaged, stored, list) in cases {
        std::fs::write(dir.join(file), damaged).unwrap();
        // One thread reads on past the negative length and meets the damage.
        let (success, _, messages) = run(list, "1", false);
        assert_eq!(success, name == "UTF8String", "{name}: {messages}");
        assert!(!messages.is_empty(), "{name}: one thread meets the damage");
        for rounds in [false, true] {
            let (success, stdout, messages) = run(list, "4", rounds);
            let expected = if list { &listed } else { &all };
            if !success || stdout != *expected || !messages.is_empty() {
                failed.push(format!(
                    "{name}, rounds {rounds}: success {success}\n{stdout}{messages}"
                ));
            }
        }
        std::fs::write(dir.join(file), stored).unwrap();
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
