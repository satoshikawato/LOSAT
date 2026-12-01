//! A database of three version 4 volumes of two sequences each, one of whose index files has a
//! count of 2^32 - 1 (line RG item T8m-MIX). NCBI BLAST+ 2.17.0 reads the count as an `int`
//! (-1) and gives each volume the OIDs `[start, start + count)`, `start` the sum of the counts
//! before it, iterated `0..` the sum of every count (3): first, the volume holds no OID and the
//! next one starts at OID -1, so that its first sequence has none; last, it holds none and the
//! volume before it keeps its two OIDs; in the middle, the third volume starts at the second OID
//! of the first, which NCBI then reads from either volume (LOSAT refuses the database). An id
//! lookup gives the OID `start + local` of the volume whose files hold the id, whether the volume
//! holds that OID or not. The expected texts are NCBI's (3 identical runs each), with LOSAT's
//! prefix where NCBI's text is an error.

#![cfg(target_os = "linux")]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

/// The sequences of volume `v`, `2v` and `2v + 1` (their accessions `XP_100v00.1` and
/// `XP_100v01.1`): each a longer flank before one core, so that the length names the sequence.
const BODIES: [&str; 6] = [
    "QCPMFIFIHGDDIFMCRGYELGVYVMYVKPRYWWETNVRAKLGWMTHM",
    "QCPYMMFIFIHGDDIFMCRGYELGVYVMYVKPRYWWETNVRAKLGWMTHM",
    "QCPYMGLMFIFIHGDDIFMCRGYELGVYVMYVKPRYWWETNVRAKLGWMTHM",
    "QCPYMGLSEMFIFIHGDDIFMCRGYELGVYVMYVKPRYWWETNVRAKLGWMTHM",
    "QCPYMGLSEFTMFIFIHGDDIFMCRGYELGVYVMYVKPRYWWETNVRAKLGWMTHM",
    "QCPYMGLSEFTPMMFIFIHGDDIFMCRGYELGVYVMYVKPRYWWETNVRAKLGWMTHM",
];

/// blastdbcmd's `-outfmt` of the rows.
const FORMAT: &str = "%o %a %l %s";

/// The probe's protein queries: residues 0..30 and 10..40 of the core of every sequence.
const QUERIES: &str = ">q1\nMFIFIHGDDIFMCRGYELGVYVMYVKPRYW\n>q2\nFMCRGYELGVYVMYVKPRYWWETNVRAKLG\n";

/// NCBI's lines of the hits of each query of `QUERIES` in the database of -1 last (rows
/// `pul2_blastp_*`, the same at `-num_threads 1` and 4 and `-mt_mode 1`, 5 runs each).
const LAST_HITS: [&str; 2] = [
    "XP_100000.1 vol0 seq0                                                 65.5    1e-21\n\
     XP_100001.1 vol0 seq1                                                 65.5    1e-21\n\
     XP_100100.1 vol1 seq0                                                 65.5    1e-21\n",
    "XP_100000.1 vol0 seq0                                                 65.9    8e-22\n\
     XP_100001.1 vol0 seq1                                                 65.5    8e-22\n\
     XP_100100.1 vol1 seq0                                                 65.5    9e-22\n",
];

fn scratch(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!(
        "index-count-2p31-mixed-{name}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("db")).unwrap();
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

/// The alias `db/db` over the volumes `db/v0`, `db/v1` and `db/v2` (makeblastdb
/// `-parse_seqids -blastdb_version 4`, as NCBI's makeblastdb built the probe's), the count of
/// volume `rewritten` written over with 2^32 - 1.
fn mixed_db(dir: &Path, rewritten: usize) {
    for volume in 0..3 {
        let fasta: String = (0..2)
            .map(|i| {
                format!(
                    ">ref|XP_100{volume}{i:02}.1| vol{volume} seq{i}\n{}\n",
                    BODIES[2 * volume + i]
                )
            })
            .collect();
        let source = format!("v{volume}.fa");
        std::fs::write(dir.join(&source), fasta).unwrap();
        let out = format!("db/v{volume}");
        let built = losat(
            dir,
            &[
                "makeblastdb",
                "-in",
                &source,
                "-dbtype",
                "prot",
                "-out",
                &out,
                "-parse_seqids",
                "-blastdb_version",
                "4",
            ],
        );
        assert!(built.status.success(), "{}", text(&built.stderr));
    }
    std::fs::write(dir.join("db/db.pal"), "#\nTITLE mixdb\nDBLIST v0 v1 v2\n").unwrap();
    let index = dir.join(format!("db/v{rewritten}.pin"));
    let mut bytes = std::fs::read(&index).unwrap();
    let word = |at: usize| u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap()) as usize;
    let title = word(8);
    let date = word(12 + title);
    let at = 16 + title + date;
    assert_eq!(word(at), 2);
    bytes[at..at + 4].copy_from_slice(&u32::MAX.to_be_bytes());
    std::fs::write(&index, bytes).unwrap();
}

/// blastdbcmd `-entry entry` of `db/db` with `FORMAT`.
fn entry(dir: &Path, entry: &str) -> Output {
    losat(
        dir,
        &[
            "blastdbcmd",
            "-db",
            "db/db",
            "-dbtype",
            "prot",
            "-entry",
            entry,
            "-outfmt",
            FORMAT,
        ],
    )
}

/// The `FORMAT` line of OID `oid` holding sequence `sequence` (`2v + i` of volume `v`).
fn line(oid: u32, sequence: usize) -> String {
    let body = BODIES[sequence];
    let (volume, i) = (sequence / 2, sequence % 2);
    format!("{oid} XP_100{volume}{i:02}.1 {} {body}\n", body.len())
}

fn assert_output(output: &Output, code: i32, stdout: &str, stderr: &str, what: &str) {
    assert_eq!(
        (
            output.status.code(),
            text(&output.stdout),
            text(&output.stderr)
        ),
        (Some(code), stdout.to_string(), stderr.to_string()),
        "{what}"
    );
}

const MISSING: &str = "Error: [blastdbcmd] Entry not found: ";

/// -1 in the first volume (NCBI rows `puf2_*`): OIDs 0, 1 and 2 are the second sequence of the
/// second volume and the two of the third; the first volume's accessions give OIDs 0 and 1, the
/// second volume's first accession OID -1 (not found).
#[test]
fn a_count_of_2_32_minus_1_in_the_first_volume_starts_the_next_one_at_oid_minus_1() {
    let dir = scratch("first");
    mixed_db(&dir, 0);
    let all = format!("{}{}{}", line(0, 3), line(1, 4), line(2, 5));
    assert_output(&entry(&dir, "all"), 0, &all, "", "entry all");
    assert_output(
        &entry(&dir, "XP_100000.1,XP_100001.1"),
        0,
        &format!("{}{}", line(0, 3), line(1, 4)),
        "",
        "volume 0's accessions",
    );
    assert_output(
        &entry(&dir, "XP_100100.1,XP_100101.1"),
        1,
        &line(0, 3),
        &format!("{MISSING}XP_100100.1\n"),
        "volume 1's accessions",
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// -1 in the last volume (NCBI rows `pul2_*`): the two OIDs of the first volume and the first of
/// the second; `-info` counts 3 sequences and the stored residues of all six; the last volume's
/// accessions give OIDs 4 and 5, past the last OID (not found); blastp searches the three OIDs.
#[test]
fn a_count_of_2_32_minus_1_in_the_last_volume_ends_the_oids_one_short() {
    let dir = scratch("last");
    mixed_db(&dir, 2);
    let all = format!("{}{}{}", line(0, 0), line(1, 1), line(2, 2));
    assert_output(&entry(&dir, "all"), 0, &all, "", "entry all");
    let info = losat(
        &dir,
        &["blastdbcmd", "-db", "db/db", "-dbtype", "prot", "-info"],
    );
    assert_eq!(info.status.code(), Some(0), "{}", text(&info.stderr));
    let stdout = text(&info.stdout);
    assert!(
        stdout.contains("\n\t3 sequences; 318 total residues\n")
            && stdout.contains("\tLongest sequence: 58 residues\n"),
        "{stdout}"
    );
    assert_output(
        &entry(&dir, "XP_100200.1,XP_100201.1"),
        1,
        "",
        &format!(
            "{MISSING}XP_100200.1\n{MISSING}XP_100201.1\n\
             Error: [blastdbcmd] Entry or entries not found in BLAST database\n"
        ),
        "volume 2's accessions",
    );
    std::fs::write(dir.join("q.faa"), QUERIES).unwrap();
    let search = losat(&dir, &["blastp", "-db", "db/db", "-query", "q.faa"]);
    let stderr = text(&search.stderr);
    assert_eq!(
        (search.status.code(), stderr.as_str()),
        (Some(0), ""),
        "blastp"
    );
    let stdout = text(&search.stdout);
    assert!(
        stdout.contains("\nDatabase: mixdb\n           3 sequences; 318 total letters\n"),
        "{stdout}"
    );
    for hits in LAST_HITS {
        assert!(
            stdout.contains(&format!("(Bits)  Value\n\n{hits}\n")),
            "{stdout}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// -1 in the middle volume (NCBI rows `pum2_*`): the third volume starts at OID 1, which the
/// first volume holds too; LOSAT refuses the database, naming the third volume.
#[test]
fn a_count_of_2_32_minus_1_that_makes_two_volumes_share_oids_is_refused() {
    let dir = scratch("middle");
    mixed_db(&dir, 1);
    let output = entry(&dir, "all");
    let stderr = text(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{stderr}");
    assert!(output.stdout.is_empty(), "{}", text(&output.stdout));
    assert!(
        stderr.starts_with("Error: ")
            && stderr.ends_with(
                "/db/v2: unsupported database: a volume of 2^31 sequences or more before it \
                 makes its OIDs overlap those of an earlier volume; this database is not \
                 supported by LOSAT's BLASTDBCMD\n"
            ),
        "{stderr}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
