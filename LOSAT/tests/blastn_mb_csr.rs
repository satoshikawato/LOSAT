//! Megablast's tables of 4^12 cells laid out as packed CSR (`LOSAT_X_MBCSR`,
//! `src/algorithm/blastn/x_bn_csr.rs`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on unless its variable is `0`.
//! It chooses between two LOSAT layouts of the same chains, so the property under test is that the
//! report does not depend on it, and that its size rule picks the side it says: `LOSAT_X_REACH`
//! shows the switch's sides. 200 kb of Sakai (both strands 400,000 positions, a 4^12-cell table)
//! against five copies of MG1655 (23 Mb) is above the rule of 8 letters per position and one per
//! cell (19.9 M); against one copy (4.6 Mb) it is below. Each against a subject file (`-subject`)
//! and a database (`-db`), at one, four, eight and sixteen threads.
//! That those bytes equal NCBI's is the business of the fixture suites.
//! `-task blastn` of 50 kb against 2 Mb has a packed table of 4^11 cells, whose scan tests each
//! word once (`LOSAT_X_BNPVONCE`); the report does not depend on that either.
//! The scan of a packed table takes each word's run from the rank its ring handed over (the CSR
//! scans' one form; `LOSAT_X_BNRANKONCE` before #2294), so the switch's `=0` (the chains) is
//! the other side of that form too.
//! The packed heads count their presence bits with x86-64's popcnt where the CPU has it
//! (`LOSAT_X_BNPOPCNT`); its `=0` (`count_ones`) gives the same report.
//! The serial scan of a packed head takes each word's bit into a mask with one branch per tile
//! (`LOSAT_X_BNSCANTILE`, its side on one thread where the table is packed CSR, the reference side
//! on chains); its `=0` gives the same report.
//! That scan tests the letters beside a hit before it reads the hit's run (`LOSAT_X_MBFLANK`, in
//! every packed table of words longer than its lookup words); its `=0` gives the same report, at
//! other word sizes, with two hits and with masked subjects too.

use std::path::{Path, PathBuf};
use std::process::Command;

mod reach_support;

const SWITCH: &str = "LOSAT_X_MBCSR";
const SWITCH_OFF: (&str, &str) = ("LOSAT_X_MBCSR", "0");
/// The query prefetch of the loop over the offset pairs (`LOSAT_X_MBHITPF`, strict set).
const HIT_PREFETCH_OFF: (&str, &str) = ("LOSAT_X_MBHITPF", "0");
/// The serial scan of a packed head with one branch per tile of words (`LOSAT_X_BNSCANTILE`, strict set).
const SCAN_TILE: &str = "LOSAT_X_BNSCANTILE";
const SCAN_TILE_OFF: (&str, &str) = ("LOSAT_X_BNSCANTILE", "0");
/// The test of the letters beside a hit (`LOSAT_X_MBFLANK`, strict set).
const FLANK: &str = "LOSAT_X_MBFLANK";
const FLANK_OFF: (&str, &str) = ("LOSAT_X_MBFLANK", "0");
/// The bit counts of the packed heads with x86-64's popcnt (`LOSAT_X_BNPOPCNT`, strict set).
const POPCNT_OFF: (&str, &str) = ("LOSAT_X_BNPOPCNT", "0");

fn fasta(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// A directory of its own per test and process (the tests of this binary run in parallel).
struct TestDir(PathBuf);

impl TestDir {
    fn new(test: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("losat-mbcsr-{test}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("make the test directory");
        TestDir(dir)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for TestDir {
    fn drop(&mut self) {
        if !std::thread::panicking() {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }
}

/// The letters of the first record of a FASTA file.
fn letters(path: &Path) -> String {
    let text = std::fs::read_to_string(path).expect("read the FASTA file");
    text.lines()
        .skip_while(|line| !line.starts_with('>'))
        .skip(1)
        .take_while(|line| !line.starts_with('>'))
        .map(str::trim)
        .collect()
}

fn database(dir: &TestDir, subject: &Path) -> PathBuf {
    let db = dir.path("subject_db");
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .arg("makeblastdb")
        .arg("-in")
        .arg(subject)
        .args(["-dbtype", "nucl", "-out"])
        .arg(&db)
        .output()
        .expect("run makeblastdb");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    db
}

fn search(
    query: &Path,
    subjects: (&str, &Path),
    threads: u32,
    vars: &[(&str, &str)],
) -> (Vec<u8>, String) {
    search_task("megablast", query, subjects, threads, vars)
}

fn search_task(
    task: &str,
    query: &Path,
    subjects: (&str, &Path),
    threads: u32,
    vars: &[(&str, &str)],
) -> (Vec<u8>, String) {
    search_with(&["-task", task], query, subjects, threads, vars)
}

fn search_with(
    options: &[&str],
    query: &Path,
    subjects: (&str, &Path),
    threads: u32,
    vars: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    let output = command
        .arg("blastn")
        .arg("-query")
        .arg(query)
        .arg(subjects.0)
        .arg(subjects.1)
        .args(options)
        .args(["-outfmt", "6"])
        .args(["-num_threads", &threads.to_string()])
        .envs(vars.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success(),
        "{} {options:?} {vars:?} threads {threads}: {stderr}",
        subjects.0
    );
    (output.stdout, stderr)
}

fn check(dir: &TestDir, copies: usize, taken: bool) {
    let query = dir.path("sakai_200k.fna");
    let sakai = letters(&fasta("Sakai.fna"));
    std::fs::write(
        &query,
        format!(">sakai_200k\n{}\n", &sakai[1_000_000..1_200_000]),
    )
    .expect("write the query");
    let query = query.as_path();
    let subject = dir.path("mg1655_copies.fna");
    let genome = letters(&fasta("MG1655.fna"));
    let records: String = (0..copies).map(|i| format!(">mg{i}\n{genome}\n")).collect();
    std::fs::write(&subject, records).expect("write the subjects");
    let db = database(dir, &subject);
    for subjects in [("-subject", subject.as_path()), ("-db", db.as_path())] {
        let what = format!("{} taken {taken}", subjects.0);
        let (expected, expected_stderr) = search(query, subjects, 1, &[SWITCH_OFF]);
        assert!(!expected.is_empty(), "{what}: no hits");
        for threads in [1, 4, 8, 16] {
            let reach = reach_support::Reach::new("mbcsr");
            let (report, stderr) = search(query, subjects, threads, &[reach.var()]);
            assert!(
                report == expected,
                "{what} threads {threads}: default differs"
            );
            assert_eq!(stderr, expected_stderr, "{what} threads {threads}");
            let (report, _) = search(query, subjects, threads, &[HIT_PREFETCH_OFF]);
            assert!(
                report == expected,
                "{what} threads {threads}: hit prefetch off differs"
            );
            assert_eq!(
                reach.sides(SWITCH),
                (taken, !taken),
                "{what} threads {threads}: the size rule's side"
            );
            let (report, _) = search(query, subjects, threads, &[POPCNT_OFF]);
            assert!(
                report == expected,
                "{what} threads {threads}: popcnt off differs"
            );
            let (report, _) = search(query, subjects, threads, &[SCAN_TILE_OFF]);
            assert!(
                report == expected,
                "{what} threads {threads}: the tile scan off differs"
            );
            let (report, _) = search(query, subjects, threads, &[FLANK_OFF]);
            assert!(
                report == expected,
                "{what} threads {threads}: the neighbours' test off differs"
            );
            if threads == 1 {
                // one thread scans serially: the tile scan where the table is packed CSR, the
                // scan of the chains where it is not
                assert_eq!(
                    reach.sides(SCAN_TILE),
                    (taken, !taken),
                    "{what} threads 1: the tile scan's side"
                );
                assert_eq!(
                    reach.sides(FLANK),
                    (taken, false),
                    "{what} threads 1: the neighbours' test's side"
                );
            }
        }
    }
}

#[test]
fn above_the_size_rule_is_csr() {
    check(&TestDir::new("above"), 5, true);
}

#[test]
fn below_the_size_rule_keeps_chains() {
    check(&TestDir::new("below"), 1, false);
}

#[test]
fn a_word_is_tested_once_on_a_packed_table_of_4_11_cells() {
    let dir = TestDir::new("pvonce");
    let query = dir.path("sakai_50k.fna");
    let sakai = letters(&fasta("Sakai.fna"));
    std::fs::write(
        &query,
        format!(">sakai_50k\n{}\n", &sakai[1_000_000..1_050_000]),
    )
    .expect("write the query");
    let subject = dir.path("mg1655_2m.fna");
    let genome = letters(&fasta("MG1655.fna"));
    std::fs::write(&subject, format!(">mg\n{}\n", &genome[..2_000_000]))
        .expect("write the subject");
    let subjects = ("-subject", subject.as_path());
    // the reference: on one thread with both switches off, the serial scan with the presence
    // vector in front of the head's bits
    let (expected, _) = search_task(
        "blastn",
        &query,
        subjects,
        1,
        &[("LOSAT_X_BNPVONCE", "0"), SCAN_TILE_OFF],
    );
    assert!(!expected.is_empty(), "no hits");
    for threads in [1, 4, 8, 16] {
        let reach = reach_support::Reach::new("pvonce");
        let (report, _) = search_task("blastn", &query, subjects, threads, &[reach.var()]);
        assert!(report == expected, "threads {threads}: default differs");
        // One thread scans serially, where the tile scan (LOSAT_X_BNSCANTILE) tests each word once
        // in the head's bits for every packed head, so this switch has nothing to choose there; the
        // strip scan of 2+ threads keeps its own test of each word.
        let side = if threads == 1 {
            (false, false)
        } else {
            (true, false)
        };
        assert_eq!(
            reach.sides("LOSAT_X_BNPVONCE"),
            side,
            "threads {threads}: the side"
        );
        if threads == 1 {
            assert_eq!(
                reach.sides("LOSAT_X_BNSCANTILE"),
                (true, false),
                "threads 1: the tile scan's side"
            );
            let reach = reach_support::Reach::new("pvonce-serial");
            let vars = [reach.var(), SCAN_TILE_OFF];
            let (report, _) = search_task("blastn", &query, subjects, threads, &vars);
            assert!(report == expected, "threads 1, tile scan off: differs");
            assert_eq!(
                reach.sides("LOSAT_X_BNPVONCE"),
                (true, false),
                "threads 1, tile scan off: the side"
            );
        }
    }
}

#[test]
fn the_test_of_a_hits_neighbours_changes_no_report() {
    let dir = TestDir::new("flank");
    let query = dir.path("sakai_50k.fna");
    let sakai = letters(&fasta("Sakai.fna"));
    // (an ambiguous letter and a masked range between hits)
    let mut piece = sakai[1_000_000..1_050_000].to_owned();
    piece.replace_range(20_000..20_001, "N");
    let masked = piece[30_000..31_000].to_lowercase();
    piece.replace_range(30_000..31_000, &masked);
    std::fs::write(&query, format!(">sakai_50k\n{piece}\n")).expect("write the query");
    let subject = dir.path("mg1655_pieces.fna");
    let genome = letters(&fasta("MG1655.fna"));
    // subjects of many lengths, the first ones no longer than a few words
    let mut records = String::new();
    let (mut at, mut n) = (0, 0);
    while at < 2_000_000 {
        let len = 20 + n * 37;
        // lower case, which `-lcase_masking` masks: every third 90 letters of every second subject
        // (scan ranges of 180 letters and shorter ones)
        let mut piece = genome[at..at + len].to_owned();
        for from in (n % 90..len).step_by(270).filter(|_| n % 2 == 1) {
            piece[from..(from + 90).min(len)].make_ascii_lowercase();
        }
        records += &format!(">mg{n}\n{piece}\n");
        at += len;
        n += 1;
    }
    std::fs::write(&subject, records).expect("write the subjects");
    let subjects = ("-subject", subject.as_path());
    for word in ["12", "13", "16", "20", "28", "64"] {
        for more in [&[][..], &["-window_size", "40"], &["-lcase_masking"]] {
            let options = [&["-task", "megablast", "-word_size", word], more].concat();
            let (expected, _) = search_with(&options, &query, subjects, 1, &[FLANK_OFF]);
            assert!(!expected.is_empty(), "{options:?}: no hits");
            for threads in [1, 4] {
                let reach = reach_support::Reach::new("flank");
                let (report, _) = search_with(&options, &query, subjects, threads, &[reach.var()]);
                assert!(report == expected, "{options:?} threads {threads}: differs");
                // (more threads may scan a subject in strips, which do not test)
                if threads == 1 {
                    assert!(reach.sides(FLANK).0, "{options:?}: the side");
                }
            }
        }
    }
    // with the debug output on, the lookup hits that the extension drops are counted too
    let seeds = |vars: &[(&str, &str)]| -> Vec<String> {
        let (_, stderr) = search_with(&["-task", "megablast"], &query, subjects, 1, vars);
        let tokens = stderr.split([' ', ',', '\n']);
        tokens
            .filter(|t| t.starts_with("seeds="))
            .map(str::to_owned)
            .collect()
    };
    const DEBUG: (&str, &str) = ("LOSAT_DEBUG_BLASTN", "1");
    let expected = seeds(&[DEBUG, FLANK_OFF]);
    assert!(expected.iter().any(|t| t != "seeds=0"), "no seed counts");
    assert_eq!(seeds(&[DEBUG]), expected, "the counts of the debug output");
}
