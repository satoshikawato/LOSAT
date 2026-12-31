//! The table walk of TBLASTX's preliminary bases of a `-subject` record with a letter other than
//! A, C, G and T (`LOSAT_X_TBXRESOLVE`, `src/algorithm/tblastx/subjects.rs`,
//! `x_record_frames`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): on unless it is `0`. It acts on each
//! such record; a record of A, C, G and T only copies its letters, and a `-db` sequence is read
//! from its stored codes.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:443-450
//! The walk gives the letter-by-letter walk's frames for every record (the unit test of
//! `subjects.rs` compares them in one process), so the property under test is that the report does
//! not depend on the switch. Since `LOSAT_X_TBXSTORE` the command line reads its records packed, so
//! these runs set `LOSAT_X_TBXSTORE=0` (the other way to this switch is `run_local`); the record path
//! gives the stored path's reports (`tests/tblastx_store.rs`, `tests/run_local_tblastx.rs`), and the
//! stored path gives NCBI's (`tblastx_regression_fixtures.py`'s `ambig.*` and `input.rna_*`, outfmt0's
//! `tblastx.ambig.*`).
//! The input (the first 6 kb of MjeNMV against the
//! MelaMJNV genome with IUPAC codes, lower-case letters and N blocks, one across a translation
//! window, and the PemoMJNVA genome as it is) gives HSPs in both records.

use std::path::PathBuf;

use crate::support::{fasta, letters, losat, scratch, write_fasta, LosatCommand, TempPath};

const OFF: (&str, &str) = ("LOSAT_X_TBXRESOLVE", "0");

/// The query and subject files, in a directory of the test's own.
struct Inputs {
    query: PathBuf,
    subjects: PathBuf,
    _dir: TempPath,
}

impl Inputs {
    fn new() -> Self {
        let dir = scratch("losat-tblastx-resolve");
        let query = write_fasta(
            dir.join("q.fna"),
            &[("mje6k", &letters(&fasta("MjeNMV.fasta"))[..6000])],
            70,
        );
        let mut mela = letters(&fasta("MelaMJNV.fasta")).into_bytes();
        let iupac = b"NRYKMSWBDHVnrykmswbdhv";
        for (n, at) in (1_000..mela.len()).step_by(997).enumerate() {
            mela[at] = iupac[n % iupac.len()];
        }
        // Lower-case letters where most HSPs are.
        mela[2_000..8_000].make_ascii_lowercase();
        // N blocks, one across the border of the first translation window (196,608 bases).
        for (start, len) in [(20_000, 300), (196_500, 250)] {
            mela[start..start + len].fill(b'N');
        }
        let pemo = letters(&fasta("PemoMJNVA.fasta")).into_bytes();
        let subjects = write_fasta(
            dir.join("s.fna"),
            &[
                ("mela MelaMJNV with ambiguity codes", &mela),
                ("pemo PemoMJNVA", &pemo),
            ],
            70,
        );
        Self {
            query,
            subjects,
            _dir: dir,
        }
    }

    /// One tblastx search on standard output (`-outfmt 6`); returns the report and the records
    /// resolved with the table and letter by letter (`[X_STATS] TBXRESOLVE table= letters=`).
    fn tblastx(&self, threads: u32, switches: &[(&str, &str)]) -> (Vec<u8>, [u64; 2]) {
        let mut variables = switches.to_vec();
        // The command line searches its records packed (`LOSAT_X_TBXSTORE`); `=0` keeps them, as
        // `run_local` does, and their frames are the ones this switch makes.
        variables.push(("LOSAT_X_TBXSTORE", "0"));
        variables.push(("LOSAT_X_STATS", "1"));
        let run = losat()
            .vars(&variables)
            .arg("tblastx")
            .query(&self.query)
            .subject(&self.subjects)
            .args(["-outfmt", "6"])
            .threads(threads)
            .ok();
        let resolved = ["table", "letters"].map(|name| run.number("[X_STATS] TBXRESOLVE ", name));
        (run.stdout, resolved)
    }
}

/// The record with ambiguous letters takes the table walk and the other one copies its letters (at
/// 1 and 2 threads); the default's report is `=0`'s, with hits in both records.
#[test]
fn the_table_walk_gives_the_same_report() {
    let inputs = Inputs::new();
    for threads in [1, 2] {
        let (off, off_resolved) = inputs.tblastx(threads, &[OFF]);
        let text = String::from_utf8_lossy(&off);
        for subject in ["mela", "pemo"] {
            assert!(
                text.lines()
                    .any(|line| line.split('\t').nth(1) == Some(subject)),
                "threads {threads}: no hit in {subject}"
            );
        }
        assert!(
            off_resolved[0] == 0 && off_resolved[1] > 0,
            "threads {threads}: =0's walk: {off_resolved:?}"
        );
        let (report, resolved) = inputs.tblastx(threads, &[]);
        assert!(
            resolved[0] > 0 && resolved[1] == 0,
            "threads {threads}: the default's walk: {resolved:?}"
        );
        assert_eq!(report, off, "threads {threads}: against =0");
    }
}
