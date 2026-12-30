//! Damaged copies of the files of a profile database (`.aux`, `.loo`, `.rps`, `.freq`, `.wcounts`,
//! `.obsr`, `.pin`), read by `seqdb/rps/exercise_tests.rs` and searched by `exercise_tests.rs`; the
//! damage and the conditions of a case are those of `seqdb/seqid_taxid_damaged_tests.rs`.

use std::path::Path;

use super::exercise_tests::SmallSearch;
use crate::read_trace_tests::Trace;
use crate::seqdb::damaged_files_tests::copy_fixtures;
use crate::seqdb::rps::exercise_tests::{read_rps, Opened};
use crate::seqdb::seqid_taxid_damaged_tests::sweep_with;
use crate::seqdb::{SeqDb, SeqType};
use crate::utils::test_dir::TempDir;

fn delta() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/delta")
}

/// Sweeps the database `stem`, with composition-based statistics when it has a `.freq` file.
fn sweep_profiles(stem: &str, freq: bool, opens: usize) {
    let dir = TempDir::unique(&format!("damaged-rps-{stem}"));
    copy_fixtures(&dir, &delta(), &[stem]);
    let search = SmallSearch::new(&dir, stem, freq);
    let files = ["aux", "loo", "rps", "wcounts", "obsr", "pin"];
    let files = files.iter().chain(freq.then_some(&"freq"));
    let targets: Vec<String> = files.map(|ext| format!("{stem}.{ext}")).collect();
    let targets: Vec<&str> = targets.iter().map(String::as_str).collect();
    sweep_with((16, 80), stem, &dir, &targets, opens, |dir, trace| {
        if read_rps(dir, stem, trace) != Opened::HighScores {
            search.run(trace);
        }
    });
}

// `read_rps`: the header, the database, the lengths, the files without and with `.freq`, the files
// checked before, the domains' files; then the search.
#[test]
fn damaged_profile_database_files_never_panic() {
    sweep_profiles("deltatest", true, 8);
}

/// Without composition-based statistics, the other traceback; the two readings with `.freq` do not open.
#[test]
fn damaged_profile_database_files_without_ratios_never_panic() {
    sweep_profiles("deltatest_nocbs", false, 6);
}

/// Damage to a score, a letter and a K reaches what `read_rps`
/// gives without a `.freq` file: the fuzz target searches only where that differs.
#[test]
fn the_reading_without_ratios_meets_the_damage_that_a_search_reads() {
    let dir = TempDir::unique("damaged-rps-read");
    let stem = "deltatest_nocbs";
    copy_fixtures(&dir, &delta(), &[stem]);
    let read = || {
        let mut trace = Trace::default();
        assert_eq!(read_rps(&dir, stem, &mut trace), Opened::Yes);
        trace.finish()
    };
    let intact = read();
    // A score of row 60, a letter of the first consensus, a digit of the first profile's K.
    for (extension, at) in [("rps", 8 + 4 * 4 + 60 * 112 + 4), ("psq", 40), ("aux", 61)] {
        let path = dir.join(format!("{stem}.{extension}"));
        let bytes = std::fs::read(&path).unwrap();
        let mut damaged = bytes.clone();
        damaged[at] ^= 1;
        std::fs::write(&path, damaged).unwrap();
        assert_ne!(read(), intact, "{extension}");
        std::fs::write(&path, bytes).unwrap();
    }
    assert_eq!(read(), intact);
}

/// A gapped alignment can score more than half of `INT4_MAX` without an overflow, as long as neither of
/// its two extensions does (the overflow checks of this build stand by): it is reported. Where the
/// rows of an extension can score more, the search is refused. The sum of the profile's row maxima, at
/// most `INT4_MAX` in both, refuses neither.
#[test]
fn an_alignment_is_refused_where_one_extension_can_score_half_of_int4() {
    let dir = TempDir::unique("damaged-rps-half");
    copy_fixtures(&dir, &delta(), &["deltatest"]);
    let search = SmallSearch::new(&dir, "deltatest", true);
    let letters = SeqDb::open(dir.join("deltatest").to_str().unwrap(), SeqType::Protein)
        .and_then(|db| db.read_sequence(0))
        .unwrap();
    let letters = letters.protein(0);
    let mut rps = std::fs::read(dir.join("deltatest.rps")).unwrap();
    let mut score = |row: usize, letter: u8, score: i32| {
        let profiles = u32::from_le_bytes(rps[4..8].try_into().unwrap()) as usize;
        let at = 8 + 4 * (profiles + 1) + 4 * (28 * row + usize::from(letter));
        rps[at..at + 4].copy_from_slice(&score.to_le_bytes());
        std::fs::write(dir.join("deltatest.rps"), &rps).unwrap();
    };
    // The 30 letters of the query, each 40,000,000 against its own row.
    for (row, &letter) in letters.iter().enumerate().take(30) {
        score(row, letter, 40_000_000);
    }
    let report = String::from_utf8(search.report().unwrap()).unwrap();
    let own = "q\tCDD:29117\t100.000\t30\t0\t0\t1\t30\t1\t30\t";
    assert!(report.contains(own), "{report}");
    // Tryptophan, which none of the last letters is, scores more in one row of them.
    const W: u8 = 20;
    assert!(!letters[20..30].contains(&W));
    score(25, W, 400_000_000);
    let error = search.report().unwrap_err().to_string();
    assert_eq!(
        error,
        "a gapped alignment of a profile that scores 1200000000, where the 32-bit scores of NCBI BLAST+'s gapped extension can overflow (above 1073741823), is not supported by LOSAT's RPSBLAST"
    );
}

/// Scores of the `.rps` file that 32-bit scores of alignments cannot hold are refused when the volume is
/// opened: with a row of the lowest scores NCBI BLAST+ 2.17.0 and LOSAT wrapped around and
/// reported 8.272e+06 bits, and a checked build of LOSAT panicked in the gapped extension.
#[test]
fn a_profile_score_outside_the_extensions_range_is_refused() {
    let dir = TempDir::unique("damaged-rps-score");
    copy_fixtures(&dir, &delta(), &["deltatest"]);
    let search = SmallSearch::new(&dir, "deltatest", false);
    let intact = std::fs::read(dir.join("deltatest.rps")).unwrap();
    let profiles = u32::from_le_bytes(intact[4..8].try_into().unwrap()) as usize;
    // The scores of the row 60 (28 letters), after the header and the profiles' offsets.
    let row = 8 + 4 * (profiles + 1) + 60 * 28 * 4;
    let error = |score: i32| {
        let mut bytes = intact.clone();
        for cell in bytes[row..row + 28 * 4].chunks_exact_mut(4) {
            cell.copy_from_slice(&score.to_le_bytes());
        }
        std::fs::write(dir.join("deltatest.rps"), bytes).unwrap();
        search.report().map_err(|error| error.to_string())
    };
    assert!(error(-1).is_ok());
    assert!(error(i32::MIN / 11).is_ok());
    for (score, text) in [
        (i32::MIN / 11 - 1, "with a score of -195225787 (below"),
        (i32::MIN, "with a score of -2147483648 (below"),
        (i32::MAX, "whose profile 0 can score 2147663361 (above"),
    ] {
        let error = error(score).unwrap_err();
        assert!(error.contains(text), "{error}");
    }
}
