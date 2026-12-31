//! `LOSAT_X_TBXNEXT` (each thread of the pool takes the next subject when it is free,
//! `src/algorithm/tblastx/x_subject_next.rs`) on whole runs of the binary, on a set whose subjects
//! have their frames made in windows and freed after the seed stage, the frames of a subject's
//! letters made only when HSPs reach the re-evaluation (`Subjects::x_preliminary_frames` /
//! `x_letter_frames`; the former switch `LOSAT_X_TBXFRAMES` graduated on 2026-10-26). The switch
//! is on by default (`src/utils/xswitch.rs`); `LOSAT_X_TBXNEXT=0` turns it off.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1413
//! The switch may not change a report: the tests compare the reports by default (on) and with it
//! off, at one and several threads (at one thread both run the one loop on the calling thread),
//! against the one-thread search with it off, on a set laid out as a genome database is (two long records first, then many short ones), with ambiguity codes in the long records (N blocks, single IUPAC codes, one of them in a
//! run across a translation window), through `-subject` and through a database of the same records
//! (`losat makeblastdb`).

use std::path::{Path, PathBuf};

use crate::support::{fasta, letters, losat, makeblastdb, scratch, write_fasta, LosatCommand};

/// The first 6 kb of MjeNMV; the MelaMJNV and PemoMJNVA genomes with ambiguity codes, then 60
/// pieces of 1,500 bases of both (every fourth with one N).
fn inputs(dir: &Path) -> (PathBuf, PathBuf) {
    let sequence = |name: &str| letters(&fasta(name)).into_bytes();
    let query = write_fasta(
        dir.join("q.fna"),
        &[("mje6k", &sequence("MjeNMV.fasta")[..6000])],
        70,
    );
    let mut mela = sequence("MelaMJNV.fasta");
    let pemo = sequence("PemoMJNVA.fasta");
    let iupac = b"NRYKMSWBDHV";
    for (n, at) in (1_000..mela.len()).step_by(997).enumerate() {
        mela[at] = iupac[n % iupac.len()];
    }
    // N blocks, one across the border of the first translation window (196,608 bases).
    for (start, len) in [(20_000, 300), (196_500, 250), (120_000, 40)] {
        if start + len <= mela.len() {
            mela[start..start + len].fill(b'N');
        }
    }
    let mut set = vec![
        (
            "mela MelaMJNV with ambiguity codes".to_string(),
            mela.clone(),
        ),
        ("pemo PemoMJNVA".to_string(), pemo.clone()),
    ];
    for piece in 0..60 {
        let source = if piece % 2 == 0 { &mela } else { &pemo };
        let start = (piece * 7_919) % (source.len() - 1_500);
        let mut letters = source[start..start + 1_500].to_vec();
        if piece % 4 == 1 {
            letters[700] = b'N';
        }
        set.push((format!("piece{piece}"), letters));
    }
    let set_file = write_fasta(dir.join("set.fna"), &set, 70);
    (query, set_file)
}

fn tblastx(
    query: &Path,
    subjects: &[&str],
    outfmt: &str,
    threads: u32,
    switches: &[(&str, &str)],
) -> Vec<u8> {
    losat()
        .arg("tblastx")
        .query(query)
        .args(subjects)
        .args(["-outfmt", outfmt])
        .threads(threads)
        .vars(switches)
        .ok()
        .stdout
}

const NEXT_OFF: (&str, &str) = ("LOSAT_X_TBXNEXT", "0");

fn same_reports(subjects: &[&str], query: &Path) {
    for outfmt in ["6", "0"] {
        let reference = tblastx(query, subjects, outfmt, 1, &[NEXT_OFF]);
        assert!(
            reference.iter().filter(|&&b| b == b'\n').count() > 20,
            "the search finds hits"
        );
        let runs: &[(u32, &[(&str, &str)])] = if outfmt == "6" {
            &[
                (1, &[]),
                (2, &[]),
                (4, &[]),
                (8, &[]),
                (4, &[NEXT_OFF]),
                (2, &[NEXT_OFF]),
                (3, &[]),
            ]
        } else {
            &[(1, &[]), (4, &[])]
        };
        for &(threads, switches) in runs {
            let report = tblastx(query, subjects, outfmt, threads, switches);
            assert!(
                report == reference,
                "{switches:?} threads {threads} outfmt {outfmt} {subjects:?}: the report differs"
            );
        }
    }
}

#[test]
fn subject_records_give_the_same_reports_with_the_switches() {
    let dir = scratch("losat-tblastx-subject-next-subject");
    let (query, set) = inputs(&dir);
    same_reports(&["-subject", set.to_str().unwrap()], &query);
}

#[test]
fn a_database_gives_the_same_reports_with_the_switches() {
    let dir = scratch("losat-tblastx-subject-next-db");
    let (query, set) = inputs(&dir);
    let db = makeblastdb(&set, "nucl", &dir.join("set"), &[]);
    same_reports(&["-db", &db], &query);
}
