//! A protein whose sequence starts at offset 0 of the sequence file (line RG item T8p), in
//! `blastdbcmd`. NCBI BLAST+ 2.17.0 points at the file's first byte, the sentinel NUL, and copies
//! it as the first residue (NCBIstdaa 0, a gap) before the residues as built: `-entry` and
//! `-range` print `-` for it, `-outfmt %s` the byte 255, `%l` one residue more and `%h` the hash
//! of those letters. The other protein reads as built. The expected texts are NCBI's (3 identical
//! runs each, versions 4 and 5). The searches refuse such a database in LOSAT's words, naming
//! the program the user ran (`rpstblastn` here, whose search NCBI completes).

#![cfg(target_os = "linux")]

use std::io::Read;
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

/// The profile database `rps_cdd` of `tests/db_search/rps/` (version 5, three profiles), inflated
/// in `dir`, with the first entry of its sequence offsets (1 as built) set to 0.
fn offset_0_rps_db(dir: &Path) {
    let rps = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/rps");
    for entry in std::fs::read_dir(&rps).unwrap() {
        let name = entry.unwrap().file_name().into_string().unwrap();
        if let Some(plain) = name
            .strip_prefix("rps_cdd.")
            .and_then(|rest| rest.strip_suffix(".gz"))
        {
            let mut bytes = Vec::new();
            flate2::read::GzDecoder::new(std::fs::File::open(rps.join(&name)).unwrap())
                .read_to_end(&mut bytes)
                .unwrap();
            std::fs::write(dir.join(format!("rps_cdd.{plain}")), bytes).unwrap();
        }
    }
    let index = dir.join("rps_cdd.pin");
    let mut bytes = std::fs::read(&index).unwrap();
    // Three sequences: the sequence offsets, 4 entries, end the file.
    let at = bytes.len() - 16;
    assert_eq!(bytes[at..at + 4], 1u32.to_be_bytes());
    bytes[at..at + 4].copy_from_slice(&[0; 4]);
    std::fs::write(&index, bytes).unwrap();
}

#[test]
fn rpstblastn_refuses_a_profile_at_offset_0_in_its_own_name() {
    let dir = scratch("rps");
    offset_0_rps_db(&dir);
    let query = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/rps/ps15n.fna");
    let out = losat(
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
        dir.display()
    );
    assert_eq!(text(&out.stderr), want);
    assert_eq!(out.status.code(), Some(1), "{}", text(&out.stderr));
    assert!(out.stdout.is_empty(), "{}", text(&out.stdout));
    let _ = std::fs::remove_dir_all(&dir);
}
