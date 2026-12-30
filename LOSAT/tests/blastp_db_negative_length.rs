//! The protein searches of a database whose scan a sequence of negative length ends (a damaged
//! index entry). NCBI's multithreaded scan reads no sequence after it, and LOSAT's threads can have
//! searched some by then: nothing of those may reach the run. Here it is the read error of their
//! masks (`blastp -db_soft_mask`, `-db_hard_mask`) and the count of their pattern hits, which the
//! e-values of PHI-BLAST take (`psiblast -phi_pattern`).
//!
//! The database is generated here with a fixed PRNG (`write_inputs`): 600 sequences of 400
//! residues; every fourth one holds a copy of the query with one residue in eight drawn again, its
//! pattern and masks, and those from `FIRST_DAMAGED` on hold the pattern eight times more. The
//! expected rows are NCBI BLAST+ 2.17.0's at `-num_threads 4` on the same inputs: the hits before
//! the negative length.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::TempPath;

/// The binary with no `LOSAT_*` variable that chooses a code path (`LOSAT_BLASTX_WORKER_LOG`
/// stays, as in `psiblast_phi_long.rs`).
fn losat() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command
}

/// xorshift64*: the inputs' residues, the same on every host.
struct Prng(u64);

impl Prng {
    fn below(&mut self, end: usize) -> usize {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        (self.0.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 32) as usize % end
    }

    fn residues(&mut self, length: usize) -> Vec<u8> {
        (0..length)
            .map(|_| b"ACDEFGHIKLMNPQRSTVWY"[self.below(20)])
            .collect()
    }
}

const SEQUENCES: usize = 600;
/// The ordinal id whose index entry gets a negative length (the next sequence starts where it does).
const STOP: usize = 5;
/// The first ordinal id with damaged masks and with more pattern hits: blocks after `STOP`'s.
const FIRST_DAMAGED: usize = 63;

/// Writes `pn.faa` (the sequences), `pn_masks.asnt` (their masks), `pnq.faa` (the query) and
/// `pn.pat` (the pattern) into `dir`.
fn write_inputs(dir: &Path) {
    let mut prng = Prng(20_261_230);
    let mut query = prng.residues(300);
    query[150..154].copy_from_slice(b"CWWH");
    let mut fasta = String::new();
    let mut locations = Vec::new();
    for i in 0..SEQUENCES {
        let mut sequence = prng.residues(400);
        if i % 4 == 3 {
            for (place, &residue) in sequence[40..].iter_mut().zip(&query) {
                if prng.below(8) != 0 {
                    *place = residue;
                }
            }
            sequence[190..194].copy_from_slice(b"CWWH");
            let from = 60 + prng.below(20);
            let to = 90 + prng.below(20);
            locations.push(format!(
                "      packed-int {{\n        {{\n          from {from},\n          to {to},\n          id local str \"p{}\"\n        }}\n      }}",
                i + 1
            ));
            if i >= FIRST_DAMAGED {
                sequence[..32].copy_from_slice(&b"CAAH".repeat(8));
            }
        }
        let sequence = String::from_utf8(sequence).unwrap();
        writeln!(fasta, ">p{} negative length test\n{sequence}", i + 1).unwrap();
    }
    std::fs::write(dir.join("pn.faa"), fasta).unwrap();
    std::fs::write(
        dir.join("pn_masks.asnt"),
        format!(
            "Blast-db-mask-info ::= {{\n  algo-id 2,\n  algo-program dust,\n  algo-options \
             \"ungapped\",\n  masks {{\n    masks {{\n{}\n    }},\n    more FALSE\n  }}\n}}\n",
            locations.join(",\n")
        ),
    )
    .unwrap();
    let query = String::from_utf8(query).unwrap();
    std::fs::write(dir.join("pnq.faa"), format!(">pnq\n{query}\n")).unwrap();
    std::fs::write(dir.join("pn.pat"), "ID   test\nPA   C-x(2)-H.\n").unwrap();
}

/// The big-endian number at `at` of an index file.
fn number(bytes: &[u8], at: usize) -> usize {
    u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap()) as usize
}

/// The database of `write_inputs` in a new directory, with the negative length.
fn stopped_database(label: &str) -> (TempPath, PathBuf) {
    let dir = std::env::temp_dir().join(format!(
        "losat-blastp-db-negative-{label}-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let guard = TempPath::new(&dir);
    write_inputs(&dir);
    let output = losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(dir.join("pn.faa"))
        .args(["-dbtype", "prot", "-parse_seqids", "-mask_data"])
        .arg(dir.join("pn_masks.asnt"))
        .arg("-out")
        .arg(dir.join("pn"))
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    // The offsets of the sequences end the index of a protein volume.
    let pin = dir.join("pn.pin");
    let mut index = std::fs::read(&pin).unwrap();
    let start = index.len() - 4 * (SEQUENCES + 1) + 4 * STOP;
    index.copy_within(start..start + 4, start + 4);
    std::fs::write(&pin, &index).unwrap();
    (guard, dir)
}

/// The tabular columns.
const OUTFMT: &str = "6 qseqid sseqid length nident mismatch qstart qend sstart send evalue score";

/// `program` on the database of `dir` with `args`, and with LOSAT_X_BPDBKEEP off where `rounds`
/// (rounds of blocks in place of the window): whether it succeeded, its rows and its messages.
fn search(
    dir: &Path,
    program: &str,
    args: &[&str],
    threads: &str,
    rounds: bool,
) -> (bool, String, String) {
    let mut command = losat();
    if rounds {
        command.env("LOSAT_X_BPDBKEEP", "0");
    }
    let output = command
        .arg(program)
        .arg("-query")
        .arg(dir.join("pnq.faa"))
        .arg("-db")
        .arg(dir.join("pn"))
        .args(["-evalue", "1e-10", "-outfmt", OUTFMT])
        .args(["-num_threads", threads])
        .args(args)
        .output()
        .expect("run losat");
    (
        output.status.success(),
        String::from_utf8_lossy(&output.stdout).into_owned(),
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

/// Whether a search with four threads runs with more than one: the scan of a database ends at a
/// negative length only then, and `-num_threads` is capped at the online CPUs.
fn runs_threads() -> bool {
    std::thread::available_parallelism().is_ok_and(|cpus| cpus.get() > 1)
}

/// The searches of `program` with `args` at four threads, with the window and with the rounds,
/// give `rows` and no message.
fn assert_rows(dir: &Path, program: &str, args: &[&str], rows: &str) {
    if !runs_threads() {
        return;
    }
    for rounds in [false, true] {
        assert_eq!(
            search(dir, program, args, "4", rounds),
            (true, rows.to_string(), String::new()),
            "{program} {args:?}, rounds {rounds}"
        );
    }
}

#[test]
fn nothing_of_the_masks_after_a_negative_length_reaches_a_multithreaded_blastp() {
    let (_guard, dir) = stopped_database("masks");
    // Masks whose count of ranges passes the end of their data (the masks of both byte orders, and
    // the third number of a sequence's data).
    let offsets = std::fs::read(dir.join("pn.paa")).unwrap();
    let offsets = &offsets[offsets.len() - 4 * (SEQUENCES + 1)..];
    let mut big = std::fs::read(dir.join("pn.pab")).unwrap();
    let mut little = std::fs::read(dir.join("pn.pac")).unwrap();
    for ordinal in (FIRST_DAMAGED..SEQUENCES).step_by(4) {
        let from = number(offsets, 4 * ordinal);
        assert!(number(offsets, 4 * (ordinal + 1)) - from >= 12);
        big[from + 8..from + 12].copy_from_slice(&0x3fff_ffffu32.to_be_bytes());
        little[from + 8..from + 12].copy_from_slice(&0x3fff_ffffu32.to_le_bytes());
    }
    std::fs::write(dir.join("pn.pab"), big).unwrap();
    std::fs::write(dir.join("pn.pac"), little).unwrap();
    for (option, rows) in [
        (
            "-db_soft_mask",
            "pnq\tp4\t300\t258\t42\t1\t300\t41\t340\t0.0\t1340\n",
        ),
        (
            "-db_hard_mask",
            "pnq\tp4\t300\t258\t42\t1\t300\t41\t340\t1.10e-168\t1206\n",
        ),
    ] {
        // One thread reads on past the negative length and meets the damage.
        let (success, _, messages) = search(&dir, "blastp", &[option, "11"], "1", false);
        assert!(!success && !messages.is_empty(), "{option}: {messages}");
        assert_rows(&dir, "blastp", &[option, "11"], rows);
    }
}

#[test]
fn the_pattern_hits_after_a_negative_length_do_not_change_the_evalues_of_phi_blast() {
    let (_guard, dir) = stopped_database("pattern");
    let pattern = dir.join("pn.pat");
    let args = ["-phi_pattern", pattern.to_str().unwrap()];
    let rows = "pnq\tp4\t300\t258\t42\t1\t300\t41\t340\t2.19e-166\t1443\n\
                pnq\tp4\t300\t258\t42\t1\t300\t41\t340\t5.55e-165\t1431\n";
    assert_rows(&dir, "psiblast", &args, rows);
    // One thread reads on past the negative length: more pattern hits, other e-values.
    let (success, rows, messages) = search(&dir, "psiblast", &args, "1", false);
    assert!(success, "{messages}");
    assert!(rows.lines().count() > 100);
}
