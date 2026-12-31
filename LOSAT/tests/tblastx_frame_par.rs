//! TBLASTX's six frames of a subject made in windows on the threads of the run's search pool
//! (`LOSAT_X_TBXFRAMEPAR`, `src/algorithm/tblastx/translation.rs` `x_frames_on_pool`) on whole
//! searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1299-1308
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:427-474
//! A residue of a frame is a function of its codon alone, and an ambiguous letter takes its draw in
//! letter order, so the thread that translates a window changes no byte. The switch (of the strict
//! set: on unless it is `0`) must change nothing a user sees: the tests compare the report and the
//! messages with those of a run with `LOSAT_X_TBXFRAMEPAR=0` at one and four threads, one case also
//! with the report NCBI BLAST+ 2.17.0 wrote (`tests/fixtures/outfmt0`), and read the
//! `[X_STATS] TBXFRAMEPAR` line to check where the frames were made. Every subject here is longer
//! than one window (196,608 codon starts).

use std::path::PathBuf;

use crate::support::temp::expected_losat_bytes;
use crate::support::{
    crate_dir, expect_counts, fasta, fixture, letters, losat, makeblastdb, scratch, write_fasta,
    LosatCommand,
};

const SERIAL: (&str, &str) = ("LOSAT_X_TBXFRAMEPAR", "0");
const NO_BOARD: (&str, &str) = ("LOSAT_X_TBXBOARD", "0");

/// One TBLASTX run from `LOSAT/`; returns the report, the standard error without the `[X_STATS]`
/// lines, and the counters of the `[X_STATS] TBXFRAMEPAR` line (`board_sets`, `pool_sets`,
/// `caller_sets`, `one_pass_sets`).
fn tblastx(
    args: &[&str],
    threads: usize,
    variables: &[(&str, &str)],
) -> (Vec<u8>, String, [u64; 4]) {
    let run = losat()
        .current_dir(crate_dir())
        .arg("tblastx")
        .args(args)
        .threads(threads)
        .vars(variables)
        .env("LOSAT_X_STATS", "1")
        .ok();
    let messages: Vec<&str> = run
        .stderr
        .lines()
        .filter(|line| !line.starts_with("[X_STATS]"))
        .collect();
    let sets = expect_counts(
        &run.stderr,
        "[X_STATS] TBXFRAMEPAR ",
        ["board_sets", "pool_sets", "caller_sets", "one_pass_sets"],
    );
    let messages = messages.join("\n");
    (run.stdout, messages, sets)
}

/// Runs the search with the switch on and off at one and four threads: one report and the same
/// messages; the frames made at four threads by the threads of the search, through its board (or
/// its pool's jobs when `variables` hold `LOSAT_X_TBXBOARD=0`), in windows on the caller at one,
/// and in the one pass with the switch off, as many sets each time. Returns the report.
fn same_report_wherever_the_frames_are_made(
    label: &str,
    args: &[&str],
    variables: &[(&str, &str)],
) -> Vec<u8> {
    let mut serial_variables = variables.to_vec();
    serial_variables.push(SERIAL);
    let mut first = None;
    for threads in [1, 4] {
        let (serial, serial_messages, serial_sets) = tblastx(args, threads, &serial_variables);
        let (report, messages, sets) = tblastx(args, threads, variables);
        let label = format!("{label}, {threads} threads");
        assert!(!report.is_empty(), "{label}: a report");
        assert!(report == serial, "{label}: report differs from =0's");
        assert_eq!(messages, serial_messages, "{label}: messages");
        let made = serial_sets[3];
        assert!(made > 0, "{label}: {serial_sets:?}");
        assert_eq!(serial_sets, [0, 0, 0, made], "{label}: =0");
        let want = if threads == 1 {
            [0, 0, made, 0]
        } else if variables.contains(&NO_BOARD) {
            [0, made, 0, 0]
        } else {
            [made, 0, 0, 0]
        };
        assert_eq!(sets, want, "{label}");
        let first = first.get_or_insert_with(|| report.clone());
        assert!(report == *first, "{label}: report differs from 1 thread's");
    }
    first.expect("two thread counts")
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1299-1308
/// The MelaMJNV genome against the MlPMNV genome (359,647 bases: two windows):
/// NCBI's report (row `tblastx.lc.7` of `tests/outfmt0_manifest.tsv`).
#[test]
fn a_subject_of_two_windows_gives_ncbi_report() {
    let report = same_report_wherever_the_frames_are_made(
        "tblastx.lc.7",
        &[
            "-query",
            "tests/fasta/LC738874.fasta",
            "-subject",
            "tests/fasta/LC738875.fasta",
            "-outfmt",
            "7",
        ],
        &[],
    );
    let frozen = std::fs::read(fixture("outfmt0/tblastx.lc.7.out")).unwrap();
    assert!(
        report == expected_losat_bytes(frozen),
        "report differs from NCBI's"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:427-474
/// A subject of two windows with N blocks (one across the border of the windows) and IUPAC codes,
/// in each form a search reads it: packed (`-subject`), from a database, and as letters
/// (`-lcase_masking`, `-outfmt 11`, and `LOSAT_X_TBXSTORE=0`, whose rows are those of the packed
/// form: the draws are the same). The query is a piece of a related genome.
#[test]
fn a_subject_with_ambiguous_letters_gives_the_same_report_in_every_form() {
    let dir = scratch("tblastx_frame_par");
    let file = |name: &str| -> PathBuf { dir.join(name) };
    let (query, subject, db) = (file("q.fna"), file("s.fna"), file("sdb"));
    let mje = letters(&fasta("MjeNMV.fasta"));
    write_fasta(query.clone(), &[("mje6k", &mje[..6000])], 70);
    let mut mela = letters(&fasta("MelaMJNV.fasta")).into_bytes();
    let codes = b"NRYKMSWBDHVnrykmswbdhv";
    for (n, at) in (1_000..mela.len()).step_by(997).enumerate() {
        mela[at] = codes[n % codes.len()];
    }
    for (start, length) in [(20_000, 300), (196_500, 250)] {
        mela[start..start + length].fill(b'N');
    }
    write_fasta(
        subject.clone(),
        &[("mela MelaMJNV with ambiguity codes", &mela)],
        70,
    );
    makeblastdb(&subject, "nucl", &db, &[]);
    let [query, subject, db] = [&query, &subject, &db].map(|path| path.to_str().unwrap());
    let run = |label: &str, args: &[&str], variables: &[(&str, &str)]| {
        let args = [&["-query", query], args].concat();
        same_report_wherever_the_frames_are_made(label, &args, variables)
    };
    let packed = run("-subject", &["-subject", subject, "-outfmt", "6"], &[]);
    let kept = run(
        "letters",
        &["-subject", subject, "-outfmt", "6"],
        &[("LOSAT_X_TBXSTORE", "0")],
    );
    assert!(
        kept == packed,
        "the letters' rows differ from the packed form's"
    );
    run("-db", &["-db", db, "-outfmt", "6"], &[]);
    run(
        "-lcase_masking",
        &["-subject", subject, "-lcase_masking", "-outfmt", "6"],
        &[],
    );
    run("-outfmt 11", &["-subject", subject, "-outfmt", "11"], &[]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1403-1413
/// Two subjects of two windows each: the search takes both at once, and the threads without a
/// subject help with the windows of either, through the search's board or, without it, as jobs of
/// the pool. One report, also with the letters of the subjects kept (`-lcase_masking`).
#[test]
fn two_subjects_give_the_same_report_with_and_without_the_board() {
    let dir = scratch("tblastx_frame_par_two");
    let (query, subjects) = (dir.join("q.fna"), dir.join("s.fna"));
    let mje = letters(&fasta("MjeNMV.fasta"));
    write_fasta(query.clone(), &[("mje6k", &mje[..6000])], 70);
    let one = letters(&fasta("LC738874.fasta"));
    let two = letters(&fasta("LC738875.fasta"));
    write_fasta(subjects.clone(), &[("one", one), ("two", two)], 70);
    let [query, subjects] = [&query, &subjects].map(|path| path.to_str().unwrap());
    let args = ["-query", query, "-subject", subjects, "-outfmt", "6"];
    let on_board = same_report_wherever_the_frames_are_made("two subjects", &args, &[]);
    let on_pool = same_report_wherever_the_frames_are_made("no board", &args, &[NO_BOARD]);
    assert!(on_pool == on_board, "report differs from the board's");
    let args = [&args[..], &["-lcase_masking"]].concat();
    same_report_wherever_the_frames_are_made("two subjects, letters kept", &args, &[]);
}
