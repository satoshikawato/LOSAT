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
//! nothing of them (an error of the re-evaluation or of a mask's read, a warning) may reach the run,
//! with and without `-ungapped`; the third test sees that their initial hits do not size the next
//! query batch, and the fourth that a MegaBLAST index that fails after it does not end the search.
//!
//! `an_ungapped_list_is_reaped_before_its_reevaluation_as_ncbi` is about the e-value reap before that
//! re-evaluation, with `-subject` too.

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

/// A search of `an_ungapped_list_is_reaped_before_its_reevaluation_as_ncbi`: the query, the subject,
/// its options, and NCBI's rows (`OUTFMT`).
type ReapCase = (
    &'static str,
    &'static str,
    &'static [&'static str],
    &'static str,
);

const REAP_CASES: [ReapCase; 4] = [
    (
        "TGTGACTCTGGTAAGGGGGGTCCCCATGGGTCCGCCGAGACGTGGCCGTGGCGGTGGCGCTGCGGATTAGGGTAACTTTG\
         TCGCGCTCCGCTGAATTAAAAGTGGGAATGAAGAATTGGGCGGCAACGCATAGCCGGCGGGGT",
        "TCAAGAGGTCGTATAGGAAAAGACGTTGGATGAGAGTGCAAGAGCGGACTGGGTGGGCGAGTGGAAGTGCGCATTTACGA\
         GGTGGGGGGGCACTTCATAAGAGTAGGGA",
        &[
            "-word_size",
            "4",
            "-window_size",
            "14",
            "-off_diagonal_range",
            "7",
            "-evalue",
            "10",
        ],
        "q1\ts1\t6\t6\t0\t38\t43\t21\t26\t2.8\t12\n\
         q1\ts1\t8\t7\t1\t61\t68\t68\t75\t5.3\t11\n\
         q1\ts1\t8\t7\t1\t118\t125\t85\t92\t5.3\t11\n",
    ),
    (
        "CTCGAGGAGTGTCCCTCCACGCGAGGCCTCCGCCTCGCTACACA",
        "TCCAGGGCGCATACGGAGGCGCAGATTGTCCACGGAACCCTACGCCAGAGGTCCACCTGGATCCCCGCCAGTGTTCGAGT\
         GCGTCACACCTCCCCCCCACCAGGGTCCCAGCGAGCACCGTTCGGAGGACTCCAGCTCCACGCCTTGCGGCACCCTCTGG\
         AGGCCCGTCCCCCCAGCTCCTCTCTGCGGTCCCGTTAATC",
        &[
            "-word_size",
            "4",
            "-window_size",
            "16",
            "-off_diagonal_range",
            "9",
            "-evalue",
            "10",
        ],
        "q1\ts1\t8\t8\t0\t15\t22\t136\t143\t0.12\t16\n\
         q1\ts1\t9\t8\t1\t23\t31\t125\t133\t0.80\t13\n\
         q1\ts1\t9\t8\t1\t11\t19\t167\t175\t0.80\t13\n\
         q1\ts1\t6\t6\t0\t16\t21\t29\t34\t1.5\t12\n\
         q1\ts1\t6\t6\t0\t23\t28\t160\t165\t1.5\t12\n\
         q1\ts1\t8\t7\t1\t7\t14\t24\t31\t2.8\t11\n\
         q1\ts1\t5\t5\t0\t23\t27\t16\t20\t5.3\t10\n\
         q1\ts1\t5\t5\t0\t16\t20\t52\t56\t5.3\t10\n\
         q1\ts1\t5\t5\t0\t14\t18\t89\t93\t5.3\t10\n\
         q1\ts1\t5\t5\t0\t21\t25\t111\t115\t5.3\t10\n\
         q1\ts1\t5\t5\t0\t15\t19\t130\t134\t5.3\t10\n",
    ),
    (
        "GGTTGTACTGTACAGGAACTTATAGAATAATTCTGGATGTTCCAAACGAGCCTCCCGATA",
        "TCCGCTCCGTGTAGAATRATTCTGGATGTYCCAAACGAATTGGGAAAGGTTGTACTGTACAGGAACTTATAGAATTCGCC\
         GAG",
        &["-word_size", "11", "-evalue", "1.2e-10"],
        "q1\ts1\t28\t28\t0\t1\t28\t48\t75\t6.56e-13\t56\n",
    ),
    (
        "TACAGGAACTTATAGAATAATTCTGGATGTTCCAAACGAGCCTCCCGATAGCATATCGAAATATTTCCGTAGTTATACGTCT",
        "AGCGCTGTCGGTCTTGTTGGCTTCTGGATGTTCCAAACGAGCCTCCCGAGCTACTATCGAACGATTCGGGATGGCGTGGAACG\
         AGGA",
        &["-word_size", "7", "-evalue", "1.2e-12"],
        "q1\ts1\t28\t28\t0\t21\t48\t22\t49\t9.72e-13\t56\n",
    ),
];

/// NCBI drops the HSPs over the e-value with the score of their ungapped extension before the
/// re-evaluation (`s_BlastSearchEngineCore`), and again after it. An HSP whose score the
/// re-evaluation raises can pass the second reap only:
/// - With `-off_diagonal_range` an extension below the word cutoff is saved too: in the first two
///   cases one runs past an HSP already found and scores less than it, and its best stretch is that
///   HSP, which LOSAT wrote twice without the first reap.
/// - The extension reads an ambiguity letter of the subject as one of its bases, the re-evaluation
///   as itself: in the third case an alignment of the letters R and Y has the e-value 1.04e-10
///   after it, under the threshold, and NCBI does not write it.
/// - An extension from a word past an HSP already found runs back over it, through mismatches: in
///   the fourth case 28 matches, 5 mismatches and 7 matches score 55, over the e-value, and the 28
///   matches 56, under it. Without the first reap LOSAT wrote them twice (NCBI does so too where
///   `-evalue` lets both pass).
///
/// Expected: NCBI BLAST+ 2.17.0's blastn, the same rows with `-subject` and, at 1 and 4 threads,
/// with `-db`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:885-900,1492-1535
#[test]
fn an_ungapped_list_is_reaped_before_its_reevaluation_as_ncbi() {
    let run_dir = RunDir {
        path: std::env::temp_dir()
            .join(format!("losat-blastn-ungapped-reap-{}", std::process::id())),
        keep: false,
    };
    let dir = run_dir.path.as_path();
    std::fs::create_dir_all(dir).unwrap();
    for (n, (query, subject, options, expected)) in REAP_CASES.into_iter().enumerate() {
        let path = |name: &str| dir.join(format!("{name}{n}")).to_str().unwrap().to_string();
        let (query_file, subject_file, db) = (path("q"), path("s"), path("db"));
        std::fs::write(&query_file, format!(">q1\n{query}\n")).unwrap();
        std::fs::write(&subject_file, format!(">s1\n{subject}\n")).unwrap();
        let made = losat()
            .args([
                "makeblastdb",
                "-dbtype",
                "nucl",
                "-in",
                &subject_file,
                "-out",
                &db,
            ])
            .output()
            .expect("run losat makeblastdb");
        assert!(
            made.status.success(),
            "makeblastdb: {}",
            String::from_utf8_lossy(&made.stderr)
        );
        let targets: [&[&str]; 3] = [
            &["-subject", &subject_file],
            &["-db", &db, "-num_threads", "1"],
            &["-db", &db, "-num_threads", "4"],
        ];
        for target in targets {
            let output = losat()
                .args(["blastn", "-task", "blastn", "-query", &query_file])
                .args(target)
                .args(options)
                .args(["-ungapped", "-strand", "plus", "-dust", "no"])
                .args(["-outfmt", OUTFMT])
                .output()
                .expect("run losat blastn");
            assert!(
                output.status.success() && output.stderr.is_empty(),
                "{target:?}"
            );
            assert_eq!(
                String::from_utf8_lossy(&output.stdout),
                expected,
                "{target:?}"
            );
        }
    }
}

/// The ordinal id whose index entry gets a negative length (its letters end where they start).
const STOP: usize = 5;
/// The first ordinal id that may be damaged: a sequence with hits, blocks after `STOP`'s.
const FIRST_DAMAGED: usize = 63;

/// The big-endian number at `at` of an index file.
fn number(bytes: &[u8], at: usize) -> usize {
    u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap()) as usize
}

/// Whether a search with four threads runs with more than one: NCBI's (and LOSAT's) scan of a
/// database ends at a negative length only then, and `-num_threads` is capped at the online CPUs.
fn runs_threads() -> bool {
    std::thread::available_parallelism().is_ok_and(|cpus| cpus.get() > 1)
}

/// The database `ug` of `write_inputs` with parsed ids and its masks in one volume, made in a new
/// directory, with a negative length at `STOP`.
struct StoppedDatabase {
    run_dir: RunDir,
    /// Its index, and where the offsets of the headers, the letters and the ambiguity data start
    /// there.
    index: Vec<u8>,
    headers: usize,
    letters: usize,
    ambiguities: usize,
}

impl StoppedDatabase {
    fn new(label: &str) -> Self {
        let run_dir = RunDir {
            path: std::env::temp_dir().join(format!(
                "losat-blastn-ungapped-db-{label}-{}",
                std::process::id()
            )),
            keep: false,
        };
        let dir = run_dir.path.as_path();
        std::fs::create_dir_all(dir).unwrap();
        write_inputs(dir);
        // The masks name the sequences by the ids that `-parse_seqids` stores.
        let mut masks = std::fs::read_to_string(dir.join("ug_masks.asnt")).unwrap();
        for i in (0..SEQUENCES).rev() {
            masks = masks.replace(
                &format!("local id {}\n", i + 1),
                &format!("local str \"u{}\"\n", i + 1),
            );
        }
        std::fs::write(dir.join("ug_masks.asnt"), masks).unwrap();
        let output = losat()
            .arg("makeblastdb")
            .arg("-in")
            .arg(dir.join("ug.fna"))
            .args(["-dbtype", "nucl", "-parse_seqids", "-mask_data"])
            .arg(dir.join("ug_masks.asnt"))
            .arg("-out")
            .arg(dir.join("ug"))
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
        let start = letters + 4 * STOP;
        index.copy_within(start..start + 4, ambiguities + 4 * STOP);
        std::fs::write(dir.join("ug.nin"), &index).unwrap();
        Self {
            run_dir,
            index,
            headers,
            letters,
            ambiguities,
        }
    }

    fn dir(&self) -> &Path {
        &self.run_dir.path
    }

    fn read(&self, file: &str) -> Vec<u8> {
        std::fs::read(self.dir().join(file)).unwrap()
    }

    /// The ambiguity data's count past their end, in the sequences that have some.
    fn bad_ambiguities(&self) -> Vec<(&'static str, Vec<u8>)> {
        let mut bytes = self.read("ug.nsq");
        for ordinal in (FIRST_DAMAGED..SEQUENCES).step_by(4) {
            let from = number(&self.index, self.ambiguities + 4 * ordinal);
            if number(&self.index, self.letters + 4 * (ordinal + 1)) - from >= 4 {
                bytes[from] |= 0x7f;
                bytes[from + 1..from + 4].fill(0xff);
            }
        }
        vec![("ug.nsq", bytes)]
    }

    /// Headers that are no ASN.1, or (`utf8`) whose title has the type UTF8String (0x0c) where a
    /// VisibleString (0x1a) is expected.
    fn bad_headers(&self, utf8: bool) -> Vec<(&'static str, Vec<u8>)> {
        let mut bytes = self.read("ug.nhr");
        for ordinal in (FIRST_DAMAGED..SEQUENCES).step_by(4) {
            let from = number(&self.index, self.headers + 4 * ordinal);
            let end = number(&self.index, self.headers + 4 * (ordinal + 1));
            if utf8 {
                let title = from
                    + bytes[from..end]
                        .windows(8)
                        .position(|text| text == b"ungapped")
                        .unwrap();
                assert_eq!(bytes[title - 2], 0x1a);
                bytes[title - 2] = 0x0c;
            } else {
                bytes[from..from + 8].fill(0xff);
            }
        }
        vec![("ug.nhr", bytes)]
    }

    /// Masks whose count of ranges passes the end of their data (the masks of both byte orders, and
    /// the third number of a sequence's data), in the sequences that have some.
    fn bad_masks(&self) -> Vec<(&'static str, Vec<u8>)> {
        let offsets = self.read("ug.naa");
        let offsets = &offsets[offsets.len() - 4 * (SEQUENCES + 1)..];
        let (mut big, mut little) = (self.read("ug.nab"), self.read("ug.nac"));
        for ordinal in (FIRST_DAMAGED..SEQUENCES).step_by(4) {
            let from = number(offsets, 4 * ordinal);
            if number(offsets, 4 * (ordinal + 1)) - from >= 12 {
                big[from + 8..from + 12].copy_from_slice(&0x3fff_ffffu32.to_be_bytes());
                little[from + 8..from + 12].copy_from_slice(&0x3fff_ffffu32.to_le_bytes());
            }
        }
        vec![("ug.nab", big), ("ug.nac", little)]
    }
}

/// A damage of the sequences from `FIRST_DAMAGED` on, and a search that meets it with one thread.
struct Damage {
    name: &'static str,
    files: Vec<(&'static str, Vec<u8>)>,
    args: &'static [&'static str],
    /// The one-thread search ends with an error (`false`: with a warning).
    fails: bool,
    /// NCBI BLAST+ 2.17.0's rows at `-num_threads 4`: the hits before `STOP`.
    rows: &'static str,
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
#[test]
fn nothing_of_the_sequences_after_a_negative_length_reaches_a_multithreaded_search() {
    let database = StoppedDatabase::new("stop");
    let dir = database.dir();
    std::fs::write(dir.join("neg.txt"), "u1\n").unwrap();
    let list = dir.join("neg.txt");
    let list = list.to_str().unwrap();
    // The negative seqid list takes `u1`'s letters from the search space.
    let damages = [
        Damage {
            name: "ambiguity data",
            files: database.bad_ambiguities(),
            args: &["-ungapped"],
            fails: true,
            rows: "ugq3\tu4\t343\t334\t9\t108\t450\t136\t478\t2.54e-169\t641\n\
                   ugq3\tu4\t89\t87\t2\t1\t89\t29\t117\t3.86e-39\t168\n",
        },
        Damage {
            name: "header",
            files: database.bad_headers(false),
            args: &["-ungapped", "-negative_seqidlist"],
            fails: true,
            rows: LISTED,
        },
        Damage {
            name: "UTF8String",
            files: database.bad_headers(true),
            args: &["-ungapped", "-negative_seqidlist"],
            fails: false,
            rows: LISTED,
        },
        Damage {
            name: "soft masks, ungapped",
            files: database.bad_masks(),
            args: &["-ungapped", "-db_soft_mask", "11"],
            fails: true,
            rows: "ugq3\tu4\t343\t334\t9\t108\t450\t136\t478\t2.54e-169\t641\n\
                   ugq3\tu4\t89\t87\t2\t1\t89\t29\t117\t3.86e-39\t168\n",
        },
        Damage {
            name: "soft masks",
            files: database.bad_masks(),
            args: &["-db_soft_mask", "11"],
            fails: true,
            rows: "ugq3\tu4\t450\t421\t29\t1\t450\t29\t478\t0.0\t773\n",
        },
        Damage {
            name: "hard masks",
            files: database.bad_masks(),
            args: &["-db_hard_mask", "11"],
            fails: true,
            rows: "ugq3\tu4\t450\t421\t29\t1\t450\t29\t478\t0.0\t773\n",
        },
    ];
    let run = |args: &[&str], threads: &str, rounds: bool| {
        let mut command = losat();
        if rounds {
            command.env("LOSAT_X_BNDBSTREAM", "0");
        }
        command
            .arg("blastn")
            .arg("-query")
            .arg(dir.join("ugq.fna"))
            .arg("-db")
            .arg(dir.join("ug"))
            .args(["-task", "blastn", "-evalue", "1e-10"])
            .args(["-outfmt", OUTFMT, "-num_threads", threads])
            .args(args);
        if args.last() == Some(&"-negative_seqidlist") {
            command.arg(list);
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
    let mut failed = Vec::new();
    for damage in damages {
        let name = damage.name;
        let stored: Vec<(&str, Vec<u8>)> = damage
            .files
            .iter()
            .map(|&(file, _)| (file, database.read(file)))
            .collect();
        for (file, bytes) in &damage.files {
            std::fs::write(dir.join(file), bytes).unwrap();
        }
        // One thread reads on past the negative length and meets the damage.
        let (success, _, messages) = run(damage.args, "1", false);
        assert_eq!(success, !damage.fails, "{name}: {messages}");
        assert!(!messages.is_empty(), "{name}: one thread meets the damage");
        for rounds in [false, true] {
            if !runs_threads() {
                break;
            }
            let (success, stdout, messages) = run(damage.args, "4", rounds);
            if !success || stdout != damage.rows || !messages.is_empty() {
                failed.push(format!(
                    "{name}, rounds {rounds}: success {success}\n{stdout}{messages}"
                ));
            }
        }
        for (file, bytes) in stored {
            std::fs::write(dir.join(file), bytes).unwrap();
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The rows of a search with the negative seqid list.
const LISTED: &str = "ugq3\tu4\t343\t334\t9\t108\t450\t136\t478\t2.53e-169\t641\n\
                      ugq3\tu4\t89\t87\t2\t1\t89\t29\t117\t3.85e-39\t168\n";

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
/// The initial hits of a query batch size the next one. The first three of these queries have hits
/// after the stop alone, and the last query is no FASTA, so the reports before its error show the
/// batches: 13 with NCBI BLAST+ 2.17.0 at `-num_threads 4`, 12 where the hits after the stop count.
#[test]
fn nothing_of_the_sequences_after_a_negative_length_sizes_the_next_query_batch() {
    if !runs_threads() {
        return;
    }
    let database = StoppedDatabase::new("batch");
    let dir = database.dir();
    let mut prng = Prng(20_261_229);
    let queries = std::fs::read_to_string(dir.join("ugq.fna")).unwrap();
    // Without the last query, whose copy is before the stop.
    let mut queries = queries[..queries.find(">ugq3").unwrap()].to_string();
    for n in 3..60 {
        let letters = String::from_utf8(prng.letters(450)).unwrap();
        writeln!(queries, ">r{n}\n{letters}").unwrap();
    }
    queries.push_str(">bad\n<<<%%%%$$$$!!!!&&&&****((((1234567890\n");
    std::fs::write(dir.join("ugq61.fna"), queries).unwrap();
    for ungapped in [false, true] {
        for rounds in [false, true] {
            let mut command = losat();
            if rounds {
                command.env("LOSAT_X_BNDBSTREAM", "0");
            }
            if ungapped {
                command.args(["blastn", "-ungapped"]);
            } else {
                command.arg("blastn");
            }
            let output = command
                .arg("-query")
                .arg(dir.join("ugq61.fna"))
                .arg("-db")
                .arg(dir.join("ug"))
                .args(["-evalue", "1e-10", "-outfmt", "7", "-num_threads", "4"])
                .output()
                .expect("run losat blastn");
            let reports = String::from_utf8_lossy(&output.stdout)
                .lines()
                .filter(|line| line.starts_with("# Query: "))
                .count();
            let case = format!(
                "ungapped {ungapped}, rounds {rounds}: {}",
                String::from_utf8_lossy(&output.stderr)
            );
            assert!(!output.status.success(), "{case}");
            assert_eq!(reports, 13, "{case}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:260-267,812-857
/// A MegaBLAST index that ends NCBI's search where the scan of the database reaches a place: the
/// second volume of a new-style index with another version, and the first sequence past an
/// old-style index in the searches after the first. One thread reaches it and fails; the scan of
/// four threads stops before it and gives the rows of the sequences before the stop.
#[test]
fn an_index_that_fails_after_a_negative_length_does_not_end_a_multithreaded_search() {
    let database = StoppedDatabase::new("index");
    let dir = database.dir();
    let tool = |program: &str, args: &[&str]| {
        let output = losat()
            .current_dir(dir)
            .arg(program)
            .args(args)
            .output()
            .expect("run losat");
        assert!(
            output.status.success(),
            "{program}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
    };
    // The queries as the second volume, after `ug`: a database has its volumes in the order of their
    // names.
    tool(
        "makeblastdb",
        &[
            "-in",
            "ugq.fna",
            "-dbtype",
            "nucl",
            "-parse_seqids",
            "-out",
            "z_later",
        ],
    );
    std::fs::write(dir.join("mv.nal"), "TITLE two volumes\nDBLIST ug z_later\n").unwrap();
    // The index of `ug` is made from its sequences without the negative length.
    let stopped = database.read("ug.nin");
    tool(
        "makeblastdb",
        &[
            "-in",
            "ug.fna",
            "-dbtype",
            "nucl",
            "-parse_seqids",
            "-out",
            "ug",
        ],
    );
    tool("makembindex", &["-input", "mv"]);
    let version_7 = dir.join("z_later.00.idx");
    let mut index = std::fs::read(&version_7).unwrap();
    index[..4].copy_from_slice(&7u32.to_le_bytes());
    std::fs::write(&version_7, index).unwrap();
    std::fs::write(dir.join("ug.nin"), stopped).unwrap();
    let records = std::fs::read_to_string(dir.join("ug.fna")).unwrap();
    let end = records.find(&format!(">u{} ", FIRST_DAMAGED + 1)).unwrap();
    std::fs::write(dir.join("short.fna"), &records[..end]).unwrap();
    tool(
        "makembindex",
        &[
            "-input",
            "short.fna",
            "-iformat",
            "fasta",
            "-old_style_index",
            "true",
            "-output",
            "short",
        ],
    );
    let run = |args: &[&str], threads: &str, rounds: bool| {
        let mut command = losat();
        // Each query is a search of its own.
        command.env("BATCH_SIZE", "1");
        if rounds {
            command.env("LOSAT_X_BNDBSTREAM", "0");
        }
        let output = command
            .current_dir(dir)
            .args(["blastn", "-query", "ugq.fna", "-use_index", "true"])
            .args(["-evalue", "1e-10", "-outfmt", "6", "-num_threads", threads])
            .args(args)
            .output()
            .expect("run losat blastn");
        (
            output.status.success(),
            String::from_utf8_lossy(&output.stdout).into_owned(),
            String::from_utf8_lossy(&output.stderr).into_owned(),
        )
    };
    let row = "ugq3\tu4\t93.556\t450\t29\t0\t1\t450\t29\t478\t0.0\t704\n";
    for args in [
        ["-db", "mv"].as_slice(),
        &["-db", "ug", "-index_name", "short"],
    ] {
        let (success, _, messages) = run(args, "1", false);
        assert!(!success && messages.contains("engine error"), "{messages}");
        for rounds in [false, true] {
            if !runs_threads() {
                break;
            }
            assert_eq!(
                run(args, "4", rounds),
                (true, row.to_string(), String::new()),
                "{args:?}, rounds {rounds}"
            );
        }
    }
}
