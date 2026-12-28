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
