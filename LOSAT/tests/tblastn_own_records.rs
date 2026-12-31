//! TBLASTN writes every hit as the record that it is aligned to, whatever other record, query or
//! PSSM has an id that matches the hit's.
//!
//! NCBI BLAST+ 2.17.0 reads a hit back by its Seq-id, so where ids meet it shows another record,
//! leaves the hit out, or stops (exit status 255: every format of a `-subject` record with the
//! query's id). The frozen reports are NCBI's of the same search whose ids do not meet (the same from
//! two sets of such ids), with the ids of the inputs put back; LOSAT writes their bytes for the
//! inputs whose ids meet. Each case is a directory of `tests/fixtures/tblastn_own_records`: the
//! inputs, and `<outfmt>.out` (`Posted date:` without its date).

use std::path::Path;

use crate::support::temp::expected_losat_bytes;
use crate::support::{fixture, losat, makeblastdb, scratch, test_file, LosatCommand, TempPath};

/// The table of the runs with `-outfmt 6` and `7`: `6 <FIELDS>`.
const FIELDS: &str = "std qlen slen sallseqid stitle staxids";

/// The searches of `case` in the directory `dir` that holds the case's files, one for each format of
/// `outfmts` and each thread count: exit status 0, nothing on the standard error and the bytes of the
/// frozen report.
#[track_caller]
fn assert_reports(dir: &Path, case: &str, arguments: &[&str], outfmts: &[&str]) {
    for outfmt in outfmts {
        let frozen = fixture("tblastn_own_records")
            .join(case)
            .join(format!("{outfmt}.out"));
        let frozen = std::fs::read(&frozen).unwrap_or_else(|_| panic!("{}", frozen.display()));
        let expected = String::from_utf8(expected_losat_bytes(frozen)).unwrap();
        let written = match *outfmt {
            "6" => format!("6 {FIELDS}"),
            other => other.to_owned(),
        };
        for threads in [1, 4] {
            let mut command = losat();
            if case.starts_with("copies") || case.starts_with("parted") {
                command.env("BLASTDB", test_file("seqdb/taxdb/good"));
            }
            let run = command
                .current_dir(dir)
                .arg("tblastn")
                .args(arguments)
                .args(["-evalue", "1e-5", "-outfmt", &written])
                .threads(threads)
                .silent();
            assert_eq!(
                without_date(&run.text()),
                expected,
                "{case}: -outfmt {outfmt}, {threads} threads"
            );
        }
    }
}

/// `report` with the date of a database's `Posted date:` line as the frozen reports have it.
fn without_date(report: &str) -> String {
    let mut lines: Vec<&str> = report.split('\n').collect();
    for line in &mut lines {
        if line.trim_start().starts_with("Posted date:") {
            *line = "    Posted date:  (date)";
        }
    }
    lines.join("\n")
}

/// A new directory with the files of `case`, and its databases `databases`: the FASTA file `<name>.fa`
/// as `<name>`, each with its taxid.
fn case_dir(case: &str, databases: &[(&str, Option<&str>)]) -> TempPath {
    let dir = scratch(&format!("tblastn_own_records_{case}"));
    for file in std::fs::read_dir(fixture("tblastn_own_records").join(case)).unwrap() {
        let file = file.unwrap().path();
        if file.extension().is_some_and(|extension| extension == "fa") {
            std::fs::copy(&file, dir.join(file.file_name().unwrap())).unwrap();
        }
    }
    for (name, taxid) in databases {
        let mut options = vec!["-parse_seqids", "-title", name];
        options.extend(taxid.iter().flat_map(|taxid| ["-taxid", taxid]));
        let input = dir.join(format!("{name}.fa"));
        makeblastdb(&input, "nucl", &dir.join(name), &options);
    }
    dir
}

/// [`assert_reports`] of `case` in a new directory ([`case_dir`]).
#[track_caller]
fn check(case: &str, databases: &[(&str, Option<&str>)], arguments: &[&str], outfmts: &[&str]) {
    let dir = case_dir(case, databases);
    assert_reports(&dir, case, arguments, outfmts);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:908-909, 939-986
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1977-1981
// NCBI ends the tables ("NA size expected to be divisible by 3"), leaves the hit out of outfmt 0,
// writes no alignment in outfmt 1 to 4 and no report of the query in outfmt 5, 15 and 16.
#[test]
fn a_database_sequence_with_the_querys_id_is_its_own_record() {
    check(
        "qid.db",
        &[("s", None)],
        &["-query", "q.fa", "-db", "s", "-parse_deflines"],
        &["0", "1", "5", "6", "15", "18"],
    );
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:466-482
#[test]
fn a_subject_record_with_the_querys_id_is_its_own_record() {
    check(
        "qid.subj",
        &[],
        &["-query", "q.fa", "-subject", "s.fa", "-parse_deflines"],
        &["0", "1", "5", "6", "8", "11"],
    );
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_loc_mapper_base.cpp:2259-2280
// Every form of the query's id that names it: NCBI's mapper of `-subject_loc` takes the record for
// the query, and stops. The coordinates are those of the whole record.
#[test]
fn a_subject_record_under_subject_loc_is_itself_with_every_form_of_the_querys_id() {
    for form in [
        "noversion.name",
        "noversion",
        "noname",
        "nameonly",
        "same",
        "longer",
    ] {
        check(
            &format!("sloc.{form}"),
            &[],
            &[
                "-query",
                "q.fa",
                "-subject",
                "s.fa",
                "-parse_deflines",
                "-subject_loc",
                "25-420",
            ],
            &["0", "6"],
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-842
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1588
// Two records of one id with other letters: apart from each other in the hit list, and one after the
// other, where NCBI makes one hit of them.
#[test]
fn two_database_sequences_of_one_id_are_two_hits() {
    for case in ["two.db", "two.adj.db"] {
        check(
            case,
            &[("a", None), ("b", None)],
            &["-query", "q.fa", "-db", "a b"],
            &["0", "1", "5", "6", "15"],
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:101
// `gb|X.1|` and `gb|X|`: NCBI's archive lists the first record twice.
#[test]
fn an_archive_lists_each_subject_record_of_ids_that_match() {
    check(
        "two.asn.subj",
        &[],
        &["-query", "q.fa", "-subject", "s.fa", "-parse_deflines"],
        &["0", "11"],
    );
}

// Two copies of one record with other taxids: each row of the table has its own.
#[test]
fn a_row_of_a_copy_has_the_copys_own_taxid() {
    check(
        "copies.tt.apart",
        &[("a", Some("9606")), ("b", Some("99990"))],
        &["-query", "q.fa", "-db", "a b"],
        &["6"],
    );
}

// Two copies of one record, and between them in the hit list another record without a taxid: two hits
// of the record in the reports, and two organisms in outfmt 18.
#[test]
fn copies_that_another_hit_parts_are_two_hits_with_their_own_taxids() {
    check(
        "parted.t.n.t2",
        &[("a", Some("9606")), ("b", None), ("c", Some("99990"))],
        &["-query", "q.fa", "-db", "a b c"],
        &["0", "5", "15", "18"],
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2066-2087
// The query's lower case (residues 101 to 130) lies past its alignment (1 to 90 with 121 to 390 of the
// subject): no letter of the rows is masked, though the subject has the query's id.
#[test]
fn a_querys_masks_are_on_the_querys_row_alone() {
    let subjects = [("mask.subj", "-subject", "s.fa"), ("mask.db", "-db", "s")];
    for (case, option, subject) in subjects {
        let databases = [("s", None)];
        check(
            case,
            if option == "-db" { &databases } else { &[] },
            &[
                "-query",
                "q.fa",
                option,
                subject,
                "-parse_deflines",
                "-lcase_masking",
            ],
            &["0", "1"],
        );
    }
}

// A database sequence with the id of the PSSM's query, and with the same accession without the version.
// The PSSM is psiblast's, of `q.fa` and the two sequences of `p.fa`.
#[test]
fn a_database_sequence_with_the_id_of_the_pssms_query_is_its_own_record() {
    for case in ["pssm.db", "pssm.weak.db"] {
        let dir = case_dir(case, &[("s", None)]);
        makeblastdb(&dir.join("p.fa"), "prot", &dir.join("p"), &[]);
        losat()
            .current_dir(&dir)
            .args(["psiblast", "-query", "q.fa", "-db", "p"])
            .args(["-parse_deflines", "-num_iterations", "2"])
            .args(["-out_pssm", "p.asn", "-save_pssm_after_last_round"])
            .ok();
        let search = ["-in_pssm", "p.asn", "-db", "s"];
        assert_reports(&dir, case, &search, &["0", "1", "5", "6"]);
    }
}

// Records without a title are told apart by their places, not by comparing them with each other: 3,000
// of the same letters are 3,000 hits.
#[test]
fn thousands_of_untitled_subjects_are_each_a_hit() {
    const RECORDS: usize = 3_000;
    let dir = case_dir("untitled.subj", &[]);
    let records = std::fs::read_to_string(dir.join("s.fa")).unwrap();
    let first = records.split_inclusive('\n').skip(1);
    let first: String = first.take_while(|line| !line.starts_with('>')).collect();
    std::fs::write(dir.join("many.fa"), format!(">\n{first}").repeat(RECORDS)).unwrap();
    let search = ["-query", "q.fa", "-subject"];
    assert_reports(
        &dir,
        "untitled.subj",
        &[&search[..], &["s.fa"]].concat(),
        &["0", "5", "6", "11"],
    );
    let run = losat()
        .current_dir(&dir)
        .arg("tblastn")
        .args(search)
        .args(["many.fa", "-evalue", "1e-5", "-outfmt", "6 sseqid slen"])
        .args(["-max_target_seqs", "5000"])
        .silent();
    let length = first.lines().map(str::len).sum::<usize>();
    let mut expected: Vec<String> = (1..=RECORDS)
        .map(|record| format!("Subject_{record}\t{length}"))
        .collect();
    let text = run.text();
    let mut rows: Vec<&str> = text.lines().collect();
    expected.sort_unstable();
    rows.sort_unstable();
    assert_eq!(rows, expected);
}
