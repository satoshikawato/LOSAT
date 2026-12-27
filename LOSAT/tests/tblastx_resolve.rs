//! The table walk of TBLASTX's preliminary bases of a `-subject` record with a letter other than
//! A, C, G and T (`LOSAT_X_TBXRESOLVE`, `src/algorithm/tblastx/subjects.rs`,
//! `x_resolved_record_frames`) on whole searches.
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

use std::path::{Path, PathBuf};
use std::process::Command;

const OFF: (&str, &str) = ("LOSAT_X_TBXRESOLVE", "0");

fn fasta(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// The binary with the given variables as its only `LOSAT_*` variables that choose a code path.
/// `LOSAT_BLASTX_WORKER_LOG` stays: a binary built with the `blastx-worker-probe` feature
/// (`cargo test --all-features`, as in CI) needs that file name as soon as a search has more than
/// one thread, and it selects nothing.
fn losat(switches: &[(&str, &str)]) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command.envs(switches.iter().copied());
    command
}

fn letters(name: &str) -> Vec<u8> {
    std::fs::read_to_string(fasta(name))
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.trim().bytes())
        .collect()
}

fn record(defline: &str, letters: &[u8]) -> String {
    let mut text = format!(">{defline}\n");
    for line in letters.chunks(70) {
        text.push_str(std::str::from_utf8(line).unwrap());
        text.push('\n');
    }
    text
}

/// The query and subject files, in a directory of the test's own.
struct Inputs {
    dir: PathBuf,
    query: PathBuf,
    subjects: PathBuf,
}

impl Inputs {
    fn new(test: &str) -> Self {
        let dir = std::env::temp_dir().join(format!(
            "losat-tblastx-resolve-{test}-{}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let query = dir.join("q.fna");
        std::fs::write(&query, record("mje6k", &letters("MjeNMV.fasta")[..6000])).unwrap();
        let mut mela = letters("MelaMJNV.fasta");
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
        let subjects = dir.join("s.fna");
        std::fs::write(
            &subjects,
            record("mela MelaMJNV with ambiguity codes", &mela)
                + &record("pemo PemoMJNVA", &letters("PemoMJNVA.fasta")),
        )
        .unwrap();
        Self {
            dir,
            query,
            subjects,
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
        let output = losat(&variables)
            .arg("tblastx")
            .arg("-query")
            .arg(&self.query)
            .arg("-subject")
            .arg(&self.subjects)
            .args(["-outfmt", "6"])
            .args(["-num_threads", &threads.to_string()])
            .output()
            .expect("run LOSAT");
        assert!(
            output.status.success(),
            "{switches:?} threads {threads}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let stderr = String::from_utf8_lossy(&output.stderr);
        let line = stderr
            .lines()
            .find_map(|line| line.strip_prefix("[X_STATS] TBXRESOLVE "))
            .unwrap_or_else(|| panic!("no record was resolved from its letters: {stderr}"));
        let resolved = ["table=", "letters="].map(|key| {
            line.split_whitespace()
                .find_map(|field| field.strip_prefix(key))
                .unwrap_or_else(|| panic!("no {key} in {line}"))
                .parse()
                .expect("a count")
        });
        (output.stdout, resolved)
    }
}

impl Drop for Inputs {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// The record with ambiguous letters takes the table walk and the other one copies its letters (at
/// 1 and 2 threads); the default's report is `=0`'s, with hits in both records.
#[test]
fn the_table_walk_gives_the_same_report() {
    let inputs = Inputs::new("same");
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
