//! The statistics' read of OID 0 where a search makes its formatter (line RG item T8n, review
//! B1 and N4 of its first review, 2026-12-01; line D35-E1): an alias file's `LENGTH 0` makes the
//! setup of a search read the length of OID 0 (`BLAST_GapAlignSetUp`, blast_setup.c:925-938),
//! which LOSAT's searches read where NCBI makes its formatter, after the check of the XInclude
//! formats and before the prolog (`SeqDb::statistics`, `FormatterReads`), not where they open
//! their database.
//! - A nucleotide alias file whose `OIDLIST` is missing: NCBI's read of that length
//!   (`GetSeqLength`) builds no OID list, so the setup completes and the search fails at its first
//!   read of a sequence. NCBI BLAST+ 2.17.0 (probe `T/t8n/fix1/reprobe` of the line): exit status
//!   3, `BLAST engine error: Database memory map file error`, after the outfmt 0 prolog, whose
//!   bytes LOSAT writes except the version line.
//! - A read that LOSAT refuses (a sequence file of no bytes, an index file whose offset arrays
//!   pass its mapped page; NCBI BLAST+ 2.17.0 ends with a segmentation fault on both): each
//!   program reports the refusal of that read as its database error, before the first byte
//!   (BLASTN, TBLASTN, TBLASTX, BLASTP, BLASTX). Not RPSBLAST and RPSTBLASTN: NCBI opens the RPS
//!   files before its setup reads OID 0, so on `pp0` (no RPS files) it exits with status 3 after
//!   the prolog, `Cannot open RPS-BLAST auxiliary file` (line RG item T8o), where LOSAT's two
//!   programs still report the refusal before the first byte.
//! - An empty query: `Query is Empty!` comes before that read in every program, RPSBLAST's search
//!   units included, which read the statistics at the formatter (line WQA-LOG item D35-RPSOID0;
//!   before it, where the database opened: the refusal of `pp0` in place of `Query is Empty!`).
//! - `-outfmt 13` or `14` without a file `-out`: NCBI's XInclude error comes before that read, so
//!   those databases end as one whose read succeeds (NCBI BLAST+ 2.17.0 opens no `.nsq` there:
//!   probe c7 of line D35-E1). Before line D35-E1, LOSAT's open made the read: its refusal.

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

/// A directory with the queries `q.fna` and `q.faa` and the alias files of `LENGTH 0`: `ol0` (a
/// missing `OIDLIST` over `v`, the volume `nucl_v4`), `v0` (over `v`), `e0` (over `e`, `nucl_v4`
/// with a sequence file of no bytes), `pp0` (over `pp`, `prot_v4` with the end of OID 0 past the
/// index file's page) and `p0` (over `p`, `prot_v4`); one per test `label`.
fn databases(label: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!(
        "statistics-first-oid-{label}-{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    for (from, to, exts) in [
        ("nucl_v4", "v", &["nin", "nhr", "nsq"][..]),
        ("nucl_v4", "e", &["nin", "nhr"][..]),
        ("prot_v4", "pp", &["pin", "phr", "psq"][..]),
        ("prot_v4", "p", &["pin", "phr", "psq"][..]),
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
    // The title is the alias file's name without its extension: the "Database:" line prints it.
    let alias = |name: &str, extension: &str, body: &str| {
        fs::write(
            dir.join(format!("{name}.{extension}")),
            format!("TITLE {name}\n{body}NSEQ 3\nLENGTH 0\n"),
        )
        .unwrap()
    };
    alias("ol0", "nal", "DBLIST v\nOIDLIST missing.msk\n");
    alias("e0", "nal", "DBLIST e\n");
    alias("pp0", "pal", "DBLIST pp\n");
    alias("v0", "nal", "DBLIST v\n");
    alias("p0", "pal", "DBLIST p\n");
    fs::write(dir.join("q.fna"), NUCLEOTIDE_QUERY).unwrap();
    fs::write(dir.join("q.faa"), PROTEIN_QUERY).unwrap();
    dir
}

#[test]
fn the_statistics_read_oid_0_where_the_searches_make_their_formatter() {
    let dir = databases("read");
    // The search fails at its first read of a sequence, after the prolog.
    for (program, query) in [
        ("blastn", "q.fna"),
        ("tblastn", "q.faa"),
        ("tblastx", "q.fna"),
    ] {
        let output = losat(
            &dir,
            &[program, "-query", query, "-db", "ol0", "-outfmt", "0"],
        );
        let stdout = String::from_utf8_lossy(&output.stdout);
        let stderr = String::from_utf8_lossy(&output.stderr);
        let case = format!("{program} ol0: {stdout}{stderr}");
        assert_eq!(output.status.code(), Some(3), "{case}");
        assert_eq!(
            stderr, "LOSAT engine error: Database memory map file error\n",
            "{case}"
        );
        assert!(
            stdout.starts_with(&format!("{} ", program.to_uppercase()))
                && stdout.ends_with("\nDatabase: ol0\n           3 sequences; 0 total letters\n\n"),
            "{case}"
        );
    }
    // The reads at the formatter refuse the read of OID 0's length: each program's database error,
    // which names the volume's file in the database's folder with the separator of the platform.
    let sep = std::path::MAIN_SEPARATOR;
    let empty = format!("{sep}e.nsq: unsupported database: the sequence file has no bytes");
    let past = format!(
        "{sep}pp.pin: unsupported database: the index file ends inside its offset arrays (8 \
         bytes wanted at offset 4092"
    );
    for (program, query, db, reason) in [
        ("blastn", "q.fna", "e0", &empty),
        ("tblastn", "q.faa", "e0", &empty),
        ("tblastx", "q.fna", "e0", &empty),
        ("blastp", "q.faa", "pp0", &past),
        ("blastx", "q.fna", "pp0", &past),
    ] {
        let output = losat(&dir, &[program, "-query", query, "-db", db, "-outfmt", "0"]);
        let stderr = String::from_utf8_lossy(&output.stderr);
        let case = format!("{program} {db}: {stderr}");
        assert_eq!(output.status.code(), Some(1), "{case}");
        assert!(output.stdout.is_empty(), "{case}");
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

/// `-outfmt 13` and `14` without `-out`: NCBI's XInclude error, before the read of OID 0's
/// length that the searches of `e0` and `pp0` refuse, as over `v0` and `p0`, whose read succeeds.
#[test]
fn the_xinclude_error_comes_before_the_read_of_oid_0() {
    let dir = databases("xinclude");
    for (program, query, refused, read) in [
        ("blastn", "q.fna", "e0", "v0"),
        ("tblastn", "q.faa", "e0", "v0"),
        ("tblastx", "q.fna", "e0", "v0"),
        ("blastp", "q.faa", "pp0", "p0"),
        ("blastx", "q.fna", "pp0", "p0"),
    ] {
        for outfmt in ["13", "14"] {
            let words = |db| [program, "-query", query, "-db", db, "-outfmt", outfmt];
            let output = losat(&dir, &words(refused));
            let other = losat(&dir, &words(read));
            let stderr = String::from_utf8_lossy(&output.stderr);
            let case = format!("{program} {refused} -outfmt {outfmt}: {stderr}");
            assert_eq!(
                (output.status.code(), stderr.as_ref()),
                (Some(1), String::from_utf8_lossy(&other.stderr).as_ref()),
                "{case}"
            );
            assert!(
                stderr.contains(&format!("Please provide a file name for outfmt {outfmt}.")),
                "{case}"
            );
            assert!(
                output.stdout.is_empty() && other.stdout.is_empty(),
                "{case}"
            );
        }
    }
    fs::remove_dir_all(&dir).unwrap();
}

/// RPSBLAST and RPSTBLASTN over `pp0`, whose read of OID 0's length LOSAT refuses, as over `p0`:
/// an empty query ends with `Query is Empty!` (exit status 0), a query at `-outfmt 13` or `14`
/// without a file `-out` with the XInclude error (exit status 1), after rpsblast's warning of the
/// missing `.freq` at its default composition-based statistics. NCBI BLAST+ 2.17.0 writes these
/// bytes on both databases (probe of line WQA-LOG item D35-RPSOID0, 2026-12-25), with
/// `BLAST query/options error:` and `Please refer to the BLAST+ user manual.` where LOSAT writes
/// its own words. Before that item, rpsblast's search units read OID 0 where its database opened:
/// each rpsblast run over `pp0` ended at the refusal of that read.
#[test]
fn the_rps_searches_read_oid_0_after_query_is_empty_and_the_xinclude_error() {
    let dir = databases("rps");
    fs::write(dir.join("empty.fa"), b"").unwrap();
    for (program, query) in [("rpsblast", "q.faa"), ("rpstblastn", "q.fna")] {
        for db in ["pp0", "p0"] {
            // rpsblast checks the database's frequency ratios before it opens the database.
            let freq = if program == "rpsblast" {
                format!(
                    "Warning: [rpsblast] {db} contain(s) no freq ratios needed for \
                     composition-based statistics.\nRPSBLAST will be run without \
                     composition-based statistics.\n"
                )
            } else {
                String::new()
            };
            let empty = format!("Warning: [{program}] Query is Empty!\n");
            let xinclude = |outfmt| {
                format!(
                    "{freq}LOSAT query/options error: Please provide a file name for outfmt \
                     {outfmt}.\nPlease refer to the LOSAT user manual.\n"
                )
            };
            for (words, status, stderr) in [
                (
                    &["empty.fa", "-outfmt", "0"][..],
                    0,
                    format!("{freq}{empty}"),
                ),
                (
                    &["empty.fa", "-outfmt", "0", "-comp_based_stats", "0"][..],
                    0,
                    empty.clone(),
                ),
                (
                    &["empty.fa", "-outfmt", "13"][..],
                    0,
                    format!("{freq}{empty}"),
                ),
                (
                    &["empty.fa", "-outfmt", "14"][..],
                    0,
                    format!("{freq}{empty}"),
                ),
                (&[query, "-outfmt", "13"][..], 1, xinclude(13)),
                (&[query, "-outfmt", "14"][..], 1, xinclude(14)),
            ] {
                let mut line = vec![program, "-db", db, "-query"];
                line.extend_from_slice(words);
                let output = losat(&dir, &line);
                let case = format!("{}: {output:?}", line.join(" "));
                assert_eq!(output.status.code(), Some(status), "{case}");
                assert_eq!(String::from_utf8_lossy(&output.stderr), stderr, "{case}");
                assert!(output.stdout.is_empty(), "{case}");
            }
        }
    }
    fs::remove_dir_all(&dir).unwrap();
}
