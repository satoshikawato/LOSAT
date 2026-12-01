//! A protein whose sequence starts at offset 0 of the sequence file (line RG item T8p), in
//! `blastdbcmd`. NCBI BLAST+ 2.17.0 points at the file's first byte, the sentinel NUL, and copies
//! it as the first residue (NCBIstdaa 0, a gap) before the residues as built: `-entry` and
//! `-range` print `-` for it, `-outfmt %s` the byte 255, `%l` one residue more and `%h` the hash
//! of those letters. The other protein reads as built. The expected texts are NCBI's (3 identical
//! runs each, versions 4 and 5).

#![cfg(target_os = "linux")]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const P0: &str = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";
const P1: &str = "MKVLAAGIVGLLLAAQPAMAWSHPQFEKGGSGGSAWSHPQFEK";

fn scratch(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("protein-offset-0-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn losat(dir: &Path, args: &[&str]) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") || text.starts_with("NCBI_") || text.starts_with("BLAST") {
            command.env_remove(&name);
        }
    }
    command
        .env("NCBI_CONFIG_PATH", dir)
        .env("HOME", dir)
        .env("TZ", "UTC")
        .env("LC_ALL", "C")
        .env("BLAST_USAGE_REPORT", "false")
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

/// The database `db/db` (version `version`) of the two proteins in `dir`, with the first entry of
/// its sequence offsets (1 as built: after the sentinel byte that starts the file) set to 0.
fn offset_0_db(dir: &Path, version: &str) {
    let fasta = format!(">ref|NP_000001.1| a\n{P0}\n>ref|NP_000002.1| b\n{P1}\n");
    std::fs::write(dir.join("prot.fa"), fasta).unwrap();
    let built = losat(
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
    assert!(built.status.success(), "{}", text(&built.stderr));
    let index = dir.join("db/db.pin");
    let mut bytes = std::fs::read(&index).unwrap();
    // Two sequences: the header and the sequence offsets, 3 entries each, end the file.
    let at = bytes.len() - 12;
    assert_eq!(bytes[at..at + 4], 1u32.to_be_bytes());
    bytes[at..at + 4].copy_from_slice(&[0; 4]);
    std::fs::write(&index, bytes).unwrap();
}

#[test]
fn a_protein_at_offset_0_is_read_with_the_first_byte_as_ncbi_reads_it() {
    for version in ["4", "5"] {
        let dir = scratch(version);
        offset_0_db(&dir, version);
        let cmd = |more: &[&str]| {
            let mut args = vec!["blastdbcmd", "-db", "db/db", "-dbtype", "prot"];
            args.extend(more);
            losat(&dir, &args)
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
            assert_eq!(out.status.code(), Some(0), "{case}: {}", text(&out.stderr));
            assert_eq!(text(&out.stdout), text(&want), "{case}");
            assert_eq!(out.stdout, want, "{case}");
            assert!(out.stderr.is_empty(), "{case}: {}", text(&out.stderr));
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
