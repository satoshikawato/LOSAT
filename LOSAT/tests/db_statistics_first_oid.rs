//! The setup's read of OID 0 (line RG items T8n and T8o): an alias file's `LENGTH 0` makes the
//! setup of a search read the length of OID 0 (`BLAST_GapAlignSetUp`, blast_setup.c:925-938), in
//! the first query batch with a valid context (`CLocalBlast::Run` skips the setup and the search
//! of a batch without one, local_blast.cpp:177-185). LOSAT's searches read it there too
//! (`SeqDb::first_oid_read_error`), not where they open their database. NCBI BLAST+ 2.17.0 (probe
//! `T/t8o` of the line, 2 runs of each row):
//! - A valid query over a nucleotide alias file whose `OIDLIST` is missing (`ol0`: the read builds
//!   no OID list, the search fails at its first read of a sequence) or whose volume has no
//!   sequence file (`nsq0`): exit status 3, `BLAST engine error: Database memory map file error`,
//!   after the outfmt 0 prolog, whose bytes LOSAT writes except the version line.
//! - A valid query where LOSAT refuses the read (a sequence file of no bytes, `e0`; an index file
//!   whose offset arrays pass its mapped page, `pp0`; NCBI BLAST+ 2.17.0 ends with a segmentation
//!   fault on both): LOSAT's refusal, at the first searched batch.
//! - No query with a valid context (all `N`, all `X`) over each of them, and over a volume whose
//!   offset arrays all lie past its page (`c`, the total as built): NCBI reads neither OID 0 nor a
//!   header and completes (exit status 0, its warning of the invalid query).
//! - An empty query: `Warning: [<program>] Query is Empty!`, exit status 0 (blastn_app.cpp:210,
//!   blastp_app.cpp:211-214), not the database's error.
//! - RPSTBLASTN on `pp0` (no RPS files): NCBI opens the RPS files before its setup reads OID 0, so
//!   it exits with status 3 after the prolog, `Cannot open RPS-BLAST auxiliary file`.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const BIN: &str = env!("CARGO_BIN_EXE_losat");

const NUCLEOTIDE_QUERY: &str =
    ">q\nGATGGCCAGCTTTTGACATTTAATTTCACCCATAAACCAGCGTAAAGCTGCAAGTGGCTCCATGAAC\
TTAGCTGCTAGTGTCAGACTCGCCTCGGATCCTTACTACACTAACTTGAACGCCTAGTGGTCAAAGAGTACTGGTAATCGTCG\n";

const PROTEIN_QUERY: &str = ">p\nMKVLAAGIVGLLLAACSSHKEEAPKPVEQKA\n";

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db")
}

/// `losat <words>` in `dir` without LOSAT, NCBI or BLAST variables.
fn losat(dir: &Path, words: &[&str]) -> Output {
    let mut command = Command::new(BIN);
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") || text.starts_with("NCBI_") || text.starts_with("BLAST") {
            command.env_remove(&name);
        }
    }
    command
        .env("NCBI_CONFIG_PATH", dir)
        .current_dir(dir)
        .args(words)
        .output()
        .unwrap()
}

/// The big-endian 32-bit word at `at` of `bytes`.
fn word(bytes: &[u8], at: usize) -> usize {
    u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap()) as usize
}

/// The version 4 index file `index` with its title padded with NULs so that `inside` bytes of its
/// offset arrays lie inside its first 4 KiB page, cut at 4096; its number of sequences.
fn cut_at_the_page_end(index: &Path, inside: impl Fn(usize) -> usize) -> usize {
    let bytes = fs::read(index).unwrap();
    // Version, type, title, date, count, total length (8 bytes), longest.
    let title_end = 12 + word(&bytes, 8);
    let count_at = title_end + 4 + word(&bytes, title_end);
    let count = word(&bytes, count_at);
    let pad = 4096 - inside(count) - (count_at + 16);
    let mut padded = bytes[..8].to_vec();
    padded.extend(((word(&bytes, 8) + pad) as u32).to_be_bytes());
    padded.extend(&bytes[12..title_end]);
    padded.extend(vec![0u8; pad]);
    padded.extend(&bytes[title_end..]);
    padded.truncate(4096);
    fs::write(index, padded).unwrap();
    count
}

/// A directory with the queries `q.fna` and `q.faa` (valid), `n.fna` (all `N`) and `x.faa` (all
/// `X`), `e.fna` and `e.faa` (empty), the volume `c` (`prot_v4` with every offset-array entry past
/// the index file's page, its total as built) and the alias files of `LENGTH 0`: `ol0` (a missing
/// `OIDLIST` over `v`, the volume `nucl_v4`), `nsq0` (over `w`, `nucl_v4` without a sequence
/// file), `e0` (over `e`, `nucl_v4` with a sequence file of no bytes) and `pp0` (over `pp`,
/// `prot_v4` with the end of OID 0 past the index file's page).
/// The directory is `test`'s own: the tests of this file run in parallel.
fn databases(test: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("statistics-first-oid-{test}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    for (from, to, exts) in [
        ("nucl_v4", "v", &["nin", "nhr", "nsq"][..]),
        ("nucl_v4", "w", &["nin", "nhr"][..]),
        ("nucl_v4", "e", &["nin", "nhr"][..]),
        ("prot_v4", "pp", &["pin", "phr", "psq"][..]),
        ("prot_v4", "c", &["pin", "phr", "psq"][..]),
    ] {
        for ext in exts {
            fs::copy(
                fixtures().join(format!("{from}.{ext}")),
                dir.join(format!("{to}.{ext}")),
            )
            .unwrap();
        }
    }
    fs::write(dir.join("e.nsq"), b"").unwrap();
    // The header array and the start of OID 0 inside the page, the end of OID 0 past it.
    let count = cut_at_the_page_end(&dir.join("pp.pin"), |count| 4 * (count + 1) + 4);
    assert!(count >= 2);
    // Every offset-array entry past the page: the first header's too.
    cut_at_the_page_end(&dir.join("c.pin"), |_| 0);
    // The title is the alias file's name without its extension: the "Database:" line prints it.
    let alias = |name: &str, extension: &str, body: &str| {
        fs::write(
            dir.join(format!("{name}.{extension}")),
            format!("TITLE {name}\n{body}NSEQ 3\nLENGTH 0\n"),
        )
        .unwrap()
    };
    alias("ol0", "nal", "DBLIST v\nOIDLIST missing.msk\n");
    alias("nsq0", "nal", "DBLIST w\n");
    alias("e0", "nal", "DBLIST e\n");
    alias("pp0", "pal", "DBLIST pp\n");
    for (name, text) in [
        ("q.fna", NUCLEOTIDE_QUERY.to_string()),
        ("q.faa", PROTEIN_QUERY.to_string()),
        ("n.fna", format!(">n\n{}\n", "N".repeat(45))),
        ("x.faa", format!(">x\n{}\n", "X".repeat(30))),
        ("e.fna", String::new()),
        ("e.faa", String::new()),
    ] {
        fs::write(dir.join(name), text).unwrap();
    }
    dir
}

/// The exit status, standard output and standard error of `losat <words>` in `dir`.
fn run(dir: &Path, words: &[&str]) -> (Option<i32>, String, String) {
    let output = losat(dir, words);
    (
        output.status.code(),
        String::from_utf8_lossy(&output.stdout).into_owned(),
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

#[test]
fn a_valid_query_reads_oid_0_in_the_setup_of_its_first_batch() {
    let dir = databases("valid");
    // The search fails at the read of OID 0 (`nsq0`) or at its first read of a sequence (`ol0`),
    // after the prolog.
    for db in ["ol0", "nsq0"] {
        for (program, query) in [
            ("blastn", "q.fna"),
            ("tblastn", "q.faa"),
            ("tblastx", "q.fna"),
        ] {
            let (code, stdout, stderr) =
                run(&dir, &[program, "-query", query, "-db", db, "-outfmt", "0"]);
            let case = format!("{program} {db}: {stdout}{stderr}");
            assert_eq!(code, Some(3), "{case}");
            assert_eq!(
                stderr, "LOSAT engine error: Database memory map file error\n",
                "{case}"
            );
            assert!(
                stdout.starts_with(&format!("{} ", program.to_uppercase()))
                    && stdout.ends_with(&format!(
                        "\nDatabase: {db}\n           3 sequences; 0 total letters\n\n"
                    )),
                "{case}"
            );
        }
    }
    // LOSAT refuses the read of OID 0's length (NCBI faults), in the setup of the first batch.
    let empty = "/e.nsq: unsupported database: the sequence file has no bytes";
    let past = "/pp.pin: unsupported database: the index file ends inside its offset arrays (8 \
                bytes wanted at offset 4092";
    for (program, query, db, reason) in [
        ("blastn", "q.fna", "e0", empty),
        ("tblastn", "q.faa", "e0", empty),
        ("tblastx", "q.fna", "e0", empty),
        ("blastp", "q.faa", "pp0", past),
        ("blastx", "q.fna", "pp0", past),
    ] {
        let (code, stdout, stderr) =
            run(&dir, &[program, "-query", query, "-db", db, "-outfmt", "6"]);
        let case = format!("{program} {db}: {stdout}{stderr}");
        assert_eq!(code, Some(1), "{case}");
        assert!(stdout.is_empty(), "{case}");
        assert!(
            stderr.contains(reason)
                && stderr.ends_with(&format!(
                    "this database is not supported by LOSAT's {}\n",
                    program.to_uppercase()
                )),
            "{case}"
        );
    }
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_run_without_a_valid_query_reads_neither_oid_0_nor_a_header() {
    let dir = databases("invalid");
    for (program, query, db) in [
        ("blastn", "n.fna", "ol0"),
        ("blastn", "n.fna", "nsq0"),
        ("blastn", "n.fna", "e0"),
        ("tblastn", "x.faa", "nsq0"),
        ("tblastn", "x.faa", "e0"),
        ("tblastx", "n.fna", "nsq0"),
        ("tblastx", "n.fna", "e0"),
        ("blastp", "x.faa", "pp0"),
        ("blastp", "x.faa", "c"),
        ("blastx", "n.fna", "pp0"),
        ("blastx", "n.fna", "c"),
    ] {
        let (code, stdout, stderr) =
            run(&dir, &[program, "-query", query, "-db", db, "-outfmt", "6"]);
        let case = format!("{program} {query} {db}: {stdout}{stderr}");
        assert_eq!(code, Some(0), "{case}");
        assert!(stdout.is_empty(), "{case}");
        assert_eq!(
            stderr,
            format!(
                "Warning: [{program}] Query_1 {}: Could not calculate ungapped Karlin-Altschul \
                 parameters due to an invalid query sequence or its translation. Please verify \
                 the query sequence(s) and/or filtering options \n",
                &query[..1]
            ),
            "{case}"
        );
    }
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn an_empty_query_is_reported_before_the_read_of_oid_0() {
    let dir = databases("empty");
    for (program, query, db) in [
        ("blastn", "e.fna", "nsq0"),
        ("blastn", "e.fna", "e0"),
        ("tblastn", "e.faa", "e0"),
        ("tblastx", "e.fna", "nsq0"),
        ("blastp", "e.faa", "pp0"),
        ("blastx", "e.fna", "pp0"),
        ("psiblast", "e.faa", "pp0"),
        ("rpstblastn", "e.fna", "pp0"),
    ] {
        let (code, stdout, stderr) =
            run(&dir, &[program, "-query", query, "-db", db, "-outfmt", "6"]);
        let case = format!("{program} {db}: {stdout}{stderr}");
        assert_eq!(code, Some(0), "{case}");
        assert!(stdout.is_empty(), "{case}");
        assert_eq!(stderr, format!("Warning: [{program}] Query is Empty!\n"), "{case}");
    }
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn rpstblastn_opens_its_rps_files_before_the_read_of_oid_0() {
    let dir = databases("rps");
    for query in ["q.fna", "n.fna"] {
        let (code, stdout, stderr) = run(
            &dir,
            &["rpstblastn", "-query", query, "-db", "pp0", "-outfmt", "0"],
        );
        let case = format!("rpstblastn {query}: {stdout}{stderr}");
        assert_eq!(code, Some(3), "{case}");
        assert_eq!(
            stderr,
            format!(
                "LOSAT engine error: Cannot open RPS-BLAST auxiliary file: {}/pp.aux\n",
                dir.display()
            ),
            "{case}"
        );
        assert!(
            stdout.starts_with("RPSTBLASTN ")
                && stdout.ends_with("\nDatabase: pp0\n           3 sequences; 0 total letters\n\n"),
            "{case}"
        );
    }
    fs::remove_dir_all(&dir).unwrap();
}
