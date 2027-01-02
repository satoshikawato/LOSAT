//! `losat psiblast` with rounds where two sequences share one Seq-id: a round knows a subject by
//! its sequence, so a later search is NCBI's of the same sequences under ids that do not meet. In
//! each case of `tests/fixtures/psiblast_own_records/` the two are `gb|SAA00001.1|`; the files
//! `ncbi.6` and `ncbi.ascii_pssm` are NCBI BLAST+ 2.17.0's with the second one as `gb|SAA00009.1|`,
//! put back. With the shared id NCBI ends with signal 11, takes a new sequence for one that it has
//! used, or reads another sequence's letters for the PSSM (`PD-LOSAT-NCBI-DEFECTS`).

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:177-184,293-322,410-452
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:549-566

use crate::support::{crate_dir, losat, makeblastdb, scratch, LosatCommand};

/// The report in format 6 and the last round's ASCII PSSM of the case `name` with `options`, over
/// its databases `a` and `b` or its subjects `s.fa`, are NCBI's.
fn is_ncbis_of_other_ids(name: &str, options: &[&str]) {
    let case = crate_dir()
        .join("tests/fixtures/psiblast_own_records")
        .join(name);
    let dir = scratch(&format!("psiblast-own-{name}"));
    let mut command = losat();
    command.args(["psiblast", "-query"]).arg(case.join("q.fa"));
    let subjects = case.join("s.fa");
    if subjects.exists() {
        command.arg("-subject").arg(subjects);
    } else {
        let databases = ["a", "b"].map(|db| {
            let input = case.join(format!("{db}.fa"));
            makeblastdb(&input, "prot", &dir.join(db), &["-parse_seqids"])
        });
        command.args(["-db", &databases.join(" ")]);
    }
    let pssm = dir.join("last.ascii_pssm");
    let run = command
        .args(["-outfmt", "6", "-evalue", "10", "-num_threads", "1"])
        .args(["-save_pssm_after_last_round", "-out_ascii_pssm"])
        .arg(&pssm)
        .args(options)
        .ok();
    let ncbi = |file: &str| std::fs::read_to_string(case.join(file)).unwrap();
    assert_eq!(run.text(), ncbi("ncbi.6"), "{name}");
    assert_eq!(
        std::fs::read_to_string(&pssm).unwrap(),
        ncbi("ncbi.ascii_pssm"),
        "{name}"
    );
}

/// The subject `SAA00001.1` is not the query of that id: the PSSM reads the subject's own letters at
/// the alignment's place in the whole record, of which `-subject_loc` searches a part.
#[test]
fn the_pssm_reads_a_subject_of_the_querys_id_at_its_own_place() {
    let options = ["-parse_deflines", "-subject_loc", "31-170"];
    is_ncbis_of_other_ids("sloc", &[&options[..], &["-num_iterations", "2"]].concat());
}

/// Two sequences of one id are two of the three targets, and each has its row of the PSSM.
#[test]
fn each_sequence_of_an_id_is_a_target() {
    let options = ["-max_target_seqs", "3", "-num_iterations", "2"];
    is_ncbis_of_other_ids("twocut", &options);
}

/// Round 2 takes up a sequence whose id another one of round 1 has: the search goes on with it.
#[test]
fn a_new_sequence_of_a_known_id_does_not_end_the_rounds() {
    let options = ["-dbsize", "100000", "-num_iterations", "5"];
    is_ncbis_of_other_ids("late", &options);
}
