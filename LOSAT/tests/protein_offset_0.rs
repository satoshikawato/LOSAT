//! A protein whose sequence starts at offset 0 of the sequence file (line RG item T8p), in
//! `blastdbcmd`. NCBI BLAST+ 2.17.0 points at the file's first byte, the sentinel NUL, and copies
//! it as the first residue (NCBIstdaa 0, a gap) before the residues as built: `-entry` and
//! `-range` print `-` for it, `-outfmt %s` the byte 255, `%l` one residue more and `%h` the hash
//! of those letters. The other protein reads as built. The expected texts are NCBI's (3 identical
//! runs each, versions 4 and 5). The searches refuse such a database in LOSAT's words, naming
//! the program the user ran (`rpstblastn` here, whose search NCBI completes).

#![cfg(target_os = "linux")]

use std::path::Path;

use crate::support::rps::inflate_database;
use crate::support::{canonical, fasta, losat_in, scratch};

const P0: &str = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";
const P1: &str = "MKVLAAGIVGLLLAAQPAMAWSHPQFEKGGSGGSAWSHPQFEK";

fn zero_first_seq_offset(index: &Path, count: usize) {
    let mut bytes = std::fs::read(index).unwrap();
    // Sequence offsets (`count + 1` big-endian u32s) end the protein `.pin` file.
    let at = bytes.len() - 4 * (count + 1);
    assert_eq!(bytes[at..at + 4], 1u32.to_be_bytes());
    bytes[at..at + 4].copy_from_slice(&[0; 4]);
    std::fs::write(index, bytes).unwrap();
}

/// The database `db/db` (version `version`) of the two proteins in `dir`, with the first entry of
/// its sequence offsets (1 as built: after the sentinel byte that starts the file) set to 0.
fn offset_0_db(dir: &Path, version: &str) {
    let fasta = format!(">ref|NP_000001.1| a\n{P0}\n>ref|NP_000002.1| b\n{P1}\n");
    std::fs::write(dir.join("prot.fa"), fasta).unwrap();
    let built = losat_in(
        dir,
        &[
            "makeblastdb",
            "-in",
            "prot.fa",
            "-dbtype",
            "prot",
            "-out",
            "db/db",
            "-parse_seqids",
            "-blastdb_version",
            version,
        ],
    );
    assert_eq!(built.code, Some(0), "{}", built.stderr);
    zero_first_seq_offset(&dir.join("db/db.pin"), 2);
}

#[test]
fn a_protein_at_offset_0_is_read_with_the_first_byte_as_ncbi_reads_it() {
    for version in ["4", "5"] {
        let dir = scratch(&format!("protein-offset-0-{version}"));
        offset_0_db(&dir, version);
        let cmd = |more: &[&str]| {
            let mut args = vec!["blastdbcmd", "-db", "db/db", "-dbtype", "prot"];
            args.extend(more);
            losat_in(&dir, &args)
        };
        let mut fmt = b"NP_000001.1 0 67 0X178D2935 \xff".to_vec();
        fmt.extend(P0.as_bytes());
        fmt.push(b'\n');
        for (args, want) in [
            (
                vec!["-entry", "NP_000001.1"],
                format!(">NP_000001.1 a\n-{P0}\n").into_bytes(),
            ),
            (
                vec!["-entry", "NP_000001.1", "-range", "1-5"],
                b">NP_000001.1:1-5 a\n-MKTA\n".to_vec(),
            ),
            (
                vec!["-entry", "NP_000001.1", "-outfmt", "%a %o %l %h %s"],
                fmt,
            ),
            (
                vec!["-entry", "NP_000002.1"],
                format!(">NP_000002.1 b\n{P1}\n").into_bytes(),
            ),
        ] {
            let out = cmd(&args);
            let case = format!("v{version} {args:?}");
            assert_eq!(out.code, Some(0), "{case}: {}", out.stderr);
            assert_eq!(out.text(), String::from_utf8_lossy(&want), "{case}");
            assert_eq!(out.stdout, want, "{case}");
            assert!(out.stderr.is_empty(), "{case}: {}", out.stderr);
        }
    }
}

/// The profile database `rps_cdd` of `tests/db_search/rps/` (version 5, three profiles), inflated
/// in `dir`, with the first entry of its sequence offsets (1 as built) set to 0.
fn offset_0_rps_db(dir: &Path) {
    inflate_database("rps_cdd", dir);
    zero_first_seq_offset(&dir.join("rps_cdd.pin"), 3);
}

#[test]
fn rpstblastn_refuses_a_profile_at_offset_0_in_its_own_name() {
    let dir = scratch("protein-offset-0-rps");
    offset_0_rps_db(&dir);
    let query = fasta("rps/ps15n.fna");
    let out = losat_in(
        &dir,
        &[
            "rpstblastn",
            "-db",
            "rps_cdd",
            "-query",
            query.to_str().unwrap(),
            "-evalue",
            "1e-3",
            "-outfmt",
            "6",
        ],
    );
    let want = format!(
        "Error: {}/rps_cdd.psq: unsupported database: sequence 0: start offset 0 leaves no byte \
         before the sequence for the leading sentinel of LOSAT's search; this database is not \
         supported by LOSAT's RPSTBLASTN\n",
        canonical(&dir).display()
    );
    assert_eq!(out.stderr, want);
    assert_eq!(out.code, Some(1), "{}", out.stderr);
    assert!(out.stdout.is_empty(), "{}", out.text());
}
