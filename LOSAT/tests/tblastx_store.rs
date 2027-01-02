//! TBLASTX `-subject` records held packed (`LOSAT_X_TBXSTORE`, `src/algorithm/tblastx/blast_engine/
//! run_impl.rs` `read_subject_set`, `src/blastinput/x_packed_subjects.rs`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): on unless it is `0`. On the command
//! line each record's letters are packed as it is read and the search reads the stores as it reads
//! a database's sequences (`Subjects::Stored`), the reports by record. A set with a byte without an
//! ncbi4na code would keep every record's letters, but the reader gives none (it reads `U` as `T`);
//! `run_local`'s records are never packed.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:515-520
//! A store gives the frames of its record (the unit test of `subjects.rs` compares them in one
//! process), so the property under test is that the reports and messages do not depend on the
//! switch; that they equal NCBI's is the business of the fixture comparisons. `LOSAT_X_REACH`
//! shows the side each run took. The input (the first 6 kb of MjeNMV against the MelaMJNV genome
//! with IUPAC codes, lower-case letters and N blocks, one across a translation window, a record
//! without letters and the PemoMJNVA genome) gives HSPs in both genomes.

use std::path::{Path, PathBuf};

use crate::support::temp::TempPath;
use crate::support::{fasta, letters, losat, scratch, write_fasta, LosatCommand, Reach};

const SWITCH: &str = "LOSAT_X_TBXSTORE";
const OFF: (&str, &str) = ("LOSAT_X_TBXSTORE", "0");

/// The query and subject files, in a directory of the test's own: `subjects` (MelaMJNV with
/// ambiguity codes, a record without letters, PemoMJNVA), `genomes` (the two genomes only, for
/// `-subject_loc`, whose interval would start past the end of the empty record and stop the
/// reading there) and `rna` (PemoMJNVA's `T` written `U` and `u` in part).
struct Inputs {
    _dir: TempPath,
    query: PathBuf,
    subjects: PathBuf,
    genomes: PathBuf,
    rna: PathBuf,
}

impl Inputs {
    fn new(test: &str) -> Self {
        let dir = scratch(&format!("losat-tblastx-store-{test}"));
        let sequence = |name: &str| letters(&fasta(name)).into_bytes();
        let query = write_fasta(
            dir.join("q.fna"),
            &[("mje6k", &sequence("MjeNMV.fasta")[..6000])],
            70,
        );
        let mut mela = sequence("MelaMJNV.fasta");
        let iupac = b"NRYKMSWBDHVnrykmswbdhv-";
        for (n, at) in (1_000..mela.len()).step_by(997).enumerate() {
            mela[at] = iupac[n % iupac.len()];
        }
        // Lower-case letters where most HSPs are.
        mela[2_000..8_000].make_ascii_lowercase();
        // N blocks, one across the border of the first translation window (196,608 bases).
        for (start, len) in [(20_000, 300), (196_500, 250)] {
            mela[start..start + len].fill(b'N');
        }
        let mela = ("mela MelaMJNV with ambiguity codes", mela.as_slice());
        let pemo_letters = sequence("PemoMJNVA.fasta");
        let pemo = ("pemo PemoMJNVA", pemo_letters.as_slice());
        let subjects = write_fasta(
            dir.join("s.fna"),
            &[mela, ("empty no letters", &[]), pemo],
            70,
        );
        let genomes = write_fasta(dir.join("g.fna"), &[mela, pemo], 70);
        let mut rna_letters = pemo_letters.clone();
        for (at, base) in rna_letters[..50_000].iter_mut().enumerate() {
            if *base == b'T' {
                *base = if at < 40_000 { b'U' } else { b'u' };
            }
        }
        let rna = write_fasta(
            dir.join("r.fna"),
            &[mela, ("pemo PemoMJNVA as RNA", rna_letters.as_slice())],
            70,
        );
        Self {
            _dir: dir,
            query,
            subjects,
            genomes,
            rna,
        }
    }

    /// One tblastx search of `subjects` with `options`; returns its standard output and error and
    /// the sides of the switch the run took.
    fn tblastx(
        &self,
        subjects: &Path,
        options: &[&str],
        switches: &[(&str, &str)],
    ) -> (Vec<u8>, String, (bool, bool)) {
        let reach = Reach::new("tblastx_store");
        let mut variables = switches.to_vec();
        variables.push(reach.var());
        let run = losat()
            .arg("tblastx")
            .query(&self.query)
            .subject(subjects)
            .args(options)
            .vars(&variables)
            .ok();
        (run.stdout, run.stderr, reach.sides(SWITCH))
    }
}

/// The packed records give `=0`'s reports and messages: outfmt 0 (the subject set's numbers, the
/// empty record's warning, the alignments), outfmt 6 at 2 threads (the records packed on a second
/// thread) and outfmt 5 with `-subject_loc` (the records cut before they are packed, the subject
/// lengths); the default takes the new side only, `=0` records no side.
#[test]
fn packed_records_give_the_same_reports() {
    let inputs = Inputs::new("same");
    for (subjects, options) in [
        (&inputs.subjects, &["-outfmt", "0", "-num_threads", "1"][..]),
        (&inputs.subjects, &["-outfmt", "6", "-num_threads", "2"][..]),
        (
            &inputs.genomes,
            &["-outfmt", "5", "-subject_loc", "1500-150000"][..],
        ),
    ] {
        let (off, off_messages, off_side) = inputs.tblastx(subjects, options, &[OFF]);
        let text = String::from_utf8_lossy(&off);
        for subject in ["mela", "pemo"] {
            assert!(text.contains(subject), "{options:?}: no hit in {subject}");
        }
        assert_eq!(off_side, (false, false), "{options:?}: =0's side");
        let (report, messages, reached) = inputs.tblastx(subjects, options, &[]);
        assert_eq!(reached, (true, false), "{options:?}: default's side");
        assert_eq!(report, off, "{options:?}: report against =0");
        assert_eq!(messages, off_messages, "{options:?}: messages against =0");
    }
    let (_, messages, _) = inputs.tblastx(&inputs.subjects, &["-outfmt", "6"], &[]);
    assert!(
        messages.contains("Subject sequence contains no data"),
        "the empty record's warning"
    );
}

/// A record with `U` and `u` is packed too (the reader gives `T` and `t`, `fasta.cpp`'s
/// `CSeqportUtil::Pack`) and gives `=0`'s report.
#[test]
fn a_record_with_u_is_packed_as_t() {
    let inputs = Inputs::new("rna");
    let options = ["-outfmt", "6"];
    let (off, _, _) = inputs.tblastx(&inputs.rna, &options, &[OFF]);
    let (report, _, reached) = inputs.tblastx(&inputs.rna, &options, &[]);
    assert_eq!(reached, (true, false), "default's side");
    assert_eq!(report, off, "against =0");
}
