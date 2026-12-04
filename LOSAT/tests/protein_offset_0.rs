//! A protein whose sequence starts at offset 0 of the sequence file (line RG item T8p), in
//! `blastdbcmd`. NCBI BLAST+ 2.17.0 points at the file's first byte, the sentinel NUL, and copies
//! it as the first residue (NCBIstdaa 0, a gap) before the residues as built: `-entry` and
//! `-range` print `-` for it, `-outfmt %s` the byte 255, `%l` one residue more and `%h` the hash
//! of those letters. The other protein reads as built. The expected texts are NCBI's (3 identical
//! runs each, versions 4 and 5). The searches read the same letters (line RG item T8r): NCBI's
//! complete where no left extension reaches the protein's first residue (`rpstblastn` always: its
//! database's profiles are not the sequences its extensions read), with the output here.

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
    zero_first_seq_offset(&dir.join("db/db.pin"), 2);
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
    zero_first_seq_offset(&dir.join("rps_cdd.pin"), 3);
}

#[test]
fn rpstblastn_searches_a_profile_at_offset_0_as_ncbi_does() {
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
    // The hit is the profile at offset 0 (OID 0, 191 letters with the leading NUL).
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    assert_eq!(
        text(&out.stdout),
        "lower\tCDD:177038\t11.170\t188\t166\t1\t1\t564\t2\t188\t8.78e-108\t295\n"
    );
    assert!(out.stderr.is_empty(), "{}", text(&out.stderr));
    let _ = std::fs::remove_dir_all(&dir);
}

/// blastp and psiblast of `P1` against the database of `offset_0_db`: no extension reaches the
/// first residue of the protein at offset 0, and NCBI completes with these lines (3 identical runs
/// each, versions 4 and 5, with the default composition-based statistics and with
/// `-comp_based_stats 0`).
#[test]
fn a_search_that_no_extension_takes_to_offset_0_gives_ncbi_output() {
    for version in ["4", "5"] {
        let dir = scratch(&format!("q1-{version}"));
        offset_0_db(&dir, version);
        std::fs::write(dir.join("q1.faa"), format!(">q1\n{P1}\n")).unwrap();
        for program in ["blastp", "psiblast"] {
            for (cbs, want) in [
                (
                    None,
                    "q1\tNP_000002.1\t100.000\t43\t0\t0\t1\t43\t1\t43\t1.42e-30\t87.0\n",
                ),
                (
                    Some("0"),
                    "q1\tNP_000002.1\t100.000\t43\t0\t0\t1\t43\t1\t43\t7.27e-33\t92.8\n",
                ),
            ] {
                let mut args = vec![program, "-db", "db/db", "-query", "q1.faa", "-outfmt", "6"];
                if let Some(cbs) = cbs {
                    args.extend(["-comp_based_stats", cbs]);
                }
                let out = losat(&dir, &args);
                let case = format!("v{version} {args:?}");
                assert_eq!(out.status.code(), Some(0), "{case}: {}", text(&out.stderr));
                assert_eq!(text(&out.stdout), want, "{case}");
                assert!(out.stderr.is_empty(), "{case}: {}", text(&out.stderr));
            }
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
