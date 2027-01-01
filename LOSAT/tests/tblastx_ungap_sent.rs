//! TBLASTX's two-hit ungapped extension with walks that the sentinels stop
//! (`LOSAT_X_TBXUNGAPSENT`, `src/algorithm/tblastx/extension/x_two_hit_fast.rs`, module header) on
//! whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1155
//! The switch is in the strict set (on unless it is `0`). The path gives the reference
//! extension's result (the module's argument), so the property under test is that the report does
//! not depend on it: in the unit path at 1 and 4 threads and in the reference frame loop
//! (`LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS=1`). With `LOSAT_TBLASTX_TEST_CHUNK_SIZE` (debug builds) every
//! subject frame is searched in chunks, which stay off the path. That reports equal NCBI's is the
//! business of the TBLASTX fixtures. `LOSAT_X_REACH` shows which side each run took.
//!
//! The query is the first 12,000 bases of AP027131, the subject the first 12,000 bases of the
//! related AP027133 (genetic code 4 for both), so there are long walks and HSPs.

use std::path::PathBuf;

use crate::support::temp::TempPath;
use crate::support::{fasta, losat, records, scratch, write_fasta, LosatCommand, Reach};

const SWITCH: &str = "LOSAT_X_TBXUNGAPSENT";
const OFF: (&str, &str) = ("LOSAT_X_TBXUNGAPSENT", "0");
const REFERENCE_LOOP: (&str, &str) = ("LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS", "1");

/// The first `n` bases of the one record of a FASTA file, as the file `path`: its title and one
/// line of bases.
fn bases(path: PathBuf, name: &str, n: usize) -> PathBuf {
    let (title, letters) = records(&fasta(name)).swap_remove(0);
    assert!(letters.len() >= n, "{name} is shorter than {n} bases");
    write_fasta(path, &[(title, &letters[..n])], n)
}

/// The query and subject files in a `scratch` directory.
struct Inputs {
    _dir: TempPath,
    query: PathBuf,
    subject: PathBuf,
}

impl Inputs {
    fn new() -> Self {
        let dir = scratch("losat_tblastx_ungap_sent_inputs");
        let query = bases(dir.join("query.fna"), "AP027131.fasta", 12_000);
        let subject = bases(dir.join("subject.fna"), "AP027133.fasta", 12_000);
        Inputs {
            _dir: dir,
            query,
            subject,
        }
    }
}

/// A run's report, the sides of `SWITCH` it recorded, and whether the units of the branch-free hit
/// loops ran.
type Search = (Vec<u8>, (bool, bool), bool);

/// `tblastx` of the inputs at `threads` with `env` and `LOSAT_X_REACH` set to a directory of its
/// own: the report, the sides of `SWITCH` recorded, and whether the units of the branch-free hit
/// loops ran (the new side of `LOSAT_X_TBXHITBF`, recorded only by the unit path).
fn tblastx(inputs: &Inputs, threads: u32, env: &[(&str, &str)]) -> Search {
    tblastx_args(inputs, threads, env, &[])
}

/// `tblastx` with the further options `args`.
fn tblastx_args(inputs: &Inputs, threads: u32, env: &[(&str, &str)], args: &[&str]) -> Search {
    let reach = Reach::new("tblastx_ungap_sent");
    let run = losat()
        .vars(env)
        .vars(&[reach.var()])
        .arg("tblastx")
        .query(&inputs.query)
        .subject(&inputs.subject)
        .args(["-query_gencode", "4", "-db_gencode", "4", "-outfmt", "6"])
        .threads(threads)
        .args(args)
        .ok();
    let sides = reach.sides(SWITCH);
    let unit_path = reach.sides("LOSAT_X_TBXHITBF").0;
    (run.stdout, sides, unit_path)
}

/// The default (the unit path at 1 and 4 threads, the reference frame loop) gives the report of
/// `=0` and records only the switch's own side; `=0` records nothing.
#[test]
fn reports_do_not_depend_on_the_sentinel_walks() {
    let inputs = Inputs::new();
    let (expected, sides, _) = tblastx(&inputs, 1, &[OFF]);
    assert!(!expected.is_empty(), "no hits");
    assert_eq!(sides, (false, false), "=0 records nothing");
    for (name, threads, env, unit) in [
        ("unit path, 1 thread", 1, &[][..], true),
        ("unit path, 4 threads", 4, &[][..], true),
        ("reference frame loop", 1, &[REFERENCE_LOOP][..], false),
    ] {
        let (report, sides, unit_path) = tblastx(&inputs, threads, env);
        assert_eq!(report, expected, "{name}");
        assert_eq!(sides, (true, false), "{name}: the sentinel walks ran");
        assert_eq!(unit_path, unit, "{name}: the path that ran");
    }
    let (report, _, _) = tblastx(&inputs, 1, &[OFF, REFERENCE_LOOP]);
    assert_eq!(report, expected, "reference frame loop, =0");
}

/// Another matrix's walks (its byte table, `two_hit_sent_in`): the same three paths give the report
/// of `=0` and record only the switch's own side, for each matrix that TBLASTX takes.
#[test]
fn another_matrix_takes_the_sentinel_walks_with_the_same_report() {
    let inputs = Inputs::new();
    for matrix in [
        "BLOSUM45", "BLOSUM50", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70", "PAM250", "IDENTITY",
    ] {
        let args = ["-matrix", matrix];
        let (expected, _, _) = tblastx_args(&inputs, 1, &[OFF], &args);
        assert!(!expected.is_empty(), "{matrix}: no hits");
        for (name, threads, env, unit) in [
            ("unit path, 1 thread", 1, &[][..], true),
            ("unit path, 4 threads", 4, &[][..], true),
            ("reference frame loop", 1, &[REFERENCE_LOOP][..], false),
        ] {
            let (report, sides, unit_path) = tblastx_args(&inputs, threads, env, &args);
            assert_eq!(report, expected, "{matrix}, {name}");
            assert_eq!(sides, (true, false), "{matrix}, {name}: the walks that ran");
            assert_eq!(unit_path, unit, "{matrix}, {name}: the path that ran");
        }
    }
}

/// Subject frames searched in chunks (`LOSAT_TBLASTX_TEST_CHUNK_SIZE`, read by debug builds): a
/// chunk is not the whole frame, so the extensions take the walks with a bound, in the unit path
/// and in the reference frame loop; the report is that of `=0` with the same chunks.
#[cfg(debug_assertions)]
#[test]
fn chunks_of_a_frame_stay_off_the_path() {
    let inputs = Inputs::new();
    let chunks = ("LOSAT_TBLASTX_TEST_CHUNK_SIZE", "1500");
    let (expected, _, _) = tblastx(&inputs, 1, &[chunks, OFF]);
    assert!(!expected.is_empty(), "no hits with chunks");
    for (name, threads, env, unit) in [
        ("unit path, 1 thread", 1, &[chunks][..], true),
        ("unit path, 4 threads", 4, &[chunks][..], true),
        (
            "reference frame loop",
            1,
            &[chunks, REFERENCE_LOOP][..],
            false,
        ),
    ] {
        let (report, sides, unit_path) = tblastx(&inputs, threads, env);
        assert_eq!(report, expected, "{name}");
        assert_eq!(unit_path, unit, "{name}: the path that ran");
        assert_eq!(
            sides,
            (false, true),
            "{name}: chunks take the bounded walks"
        );
    }
}

/// `-word_size 2` (SC10b PR-2: its searches take the unit path, with sentinel walks of 2-letter
/// words) with subject frames searched in chunks (`LOSAT_TBLASTX_TEST_CHUNK_SIZE`, debug builds):
/// at 1, 4 and 8 threads, with chunks of the smallest size the variable allows (the overlap plus
/// 3, so a chunk is barely longer than the overlap) and of two larger ones, the report equals the
/// reference frame loop's with the same chunks. A chunk cuts the extensions at its ends, so a
/// small chunk size changes the report itself (the reports of 103 and 700 differ from the
/// unchunked one); the size 1500 is longer than every HSP here and gives the unchunked report,
/// which the unchunked unit path and the unchunked reference frame loop share. The unchunked unit
/// path takes the sentinel walks and the chunked one the bounded walks, as at word size 3.
#[cfg(debug_assertions)]
#[test]
fn chunks_of_a_frame_at_word_size_2_give_the_report_of_the_reference_loop() {
    let inputs = Inputs::new();
    let args = ["-word_size", "2"];
    let (unchunked, sides, unit_path) = tblastx_args(&inputs, 1, &[], &args);
    assert!(!unchunked.is_empty(), "no hits at word size 2");
    assert!(unit_path, "unchunked: the unit path");
    assert_eq!(sides, (true, false), "unchunked: the sentinel walks ran");
    let (report, _, unit_path) = tblastx_args(&inputs, 1, &[REFERENCE_LOOP], &args);
    assert_eq!(report, unchunked, "reference frame loop, unchunked");
    assert!(!unit_path, "reference frame loop: not the unit path");
    let mut reports = Vec::new();
    for size in ["103", "700", "1500"] {
        let chunks = ("LOSAT_TBLASTX_TEST_CHUNK_SIZE", size);
        let (expected, _, unit_path) = tblastx_args(&inputs, 1, &[chunks, REFERENCE_LOOP], &args);
        assert!(!unit_path, "chunks of {size}: reference frame loop");
        assert!(!expected.is_empty(), "chunks of {size}: no hits");
        for threads in [1, 4, 8] {
            let (report, sides, unit_path) = tblastx_args(&inputs, threads, &[chunks], &args);
            assert_eq!(
                report, expected,
                "unit path, chunks of {size}, {threads} threads"
            );
            assert!(unit_path, "chunks of {size}, {threads} threads: unit path");
            assert_eq!(
                sides,
                (false, true),
                "chunks of {size}, {threads} threads: the bounded walks"
            );
        }
        reports.push(expected);
    }
    assert_eq!(
        reports[2], unchunked,
        "chunks of 1500 equal the unchunked report"
    );
    assert_ne!(
        reports[0], reports[1],
        "the chunk sizes of 103 and 700 are not the same search"
    );
}
