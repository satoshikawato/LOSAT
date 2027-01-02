//! The aligned rows of the library's HSP records (`HspRecord::query_aligned`, `subject_aligned`)
//! show the masks in lower case as the rows of `-outfmt 0` of the same call do, in every program;
//! the tables' `qseq` and `sseq` have none, and the records' counts are those of the letters.

use losat::api::{
    open_session, read_input_records, run_batches, run_collect, validate, HspRecord, Inputs,
    Outcome, Program,
};

use crate::library_rps::Databases;
use crate::support::{db_search, fasta};

/// A protein with a run of Q and one of G and S, which SEG masks.
const PROTEIN: &[u8] = b"TLEHWGDSELMQFSCSKAYNGTDCKPDYLCNVCFECNQHGQQQQQQQQQQQQQQQQQQQQ\
QQQQVRSFPLVTQVAMWRCEVEDNPRIMGNYMSQLDNKRCVQQLQGILCRNGACTQHIHK\
GYQASHIQPEDVMSELSEGAGGSGSGSYSGSGFGSGSVSGGRLRFQIWLMPVVTYFTFGG\
FHWESDSCGWRMQRDSYMDL";

/// A nucleotide sequence whose first frame reads `protein`, a codon in the case of its residue.
fn coding(protein: &[u8]) -> Vec<u8> {
    let codon = |residue: &u8| -> [u8; 3] {
        let codon = match residue.to_ascii_uppercase() {
            b'A' => *b"GCT",
            b'C' => *b"TGT",
            b'D' => *b"GAT",
            b'E' => *b"GAA",
            b'F' => *b"TTT",
            b'G' => *b"GGT",
            b'H' => *b"CAT",
            b'I' => *b"ATT",
            b'K' => *b"AAA",
            b'L' => *b"CTG",
            b'M' => *b"ATG",
            b'N' => *b"AAT",
            b'P' => *b"CCG",
            b'Q' => *b"CAG",
            b'R' => *b"CGT",
            b'S' => *b"AGC",
            b'T' => *b"ACC",
            b'V' => *b"GTG",
            b'W' => *b"TGG",
            _ => *b"TAT",
        };
        match residue.is_ascii_lowercase() {
            true => codon.map(|base| base.to_ascii_lowercase()),
            false => codon,
        }
    };
    protein.iter().flat_map(codon).collect()
}

/// The FASTA record `id` of `PROTEIN` without the residues `cut`, with the residues `lower` in
/// lower case; its nucleotides for a nucleotide sequence.
fn record(
    id: &str,
    lower: std::ops::Range<usize>,
    cut: std::ops::Range<usize>,
    na: bool,
) -> Vec<u8> {
    let mut letters = PROTEIN.to_vec();
    letters[lower].make_ascii_lowercase();
    letters.drain(cut);
    if na {
        letters = coding(&letters);
    }
    [b">", id.as_bytes(), b"\n", &letters, b"\n"].concat()
}

/// The rows of the HSP `hsp` in the report `report` of `-outfmt 0`.
fn shown(outcome: &Outcome, report: usize, hsp: &HspRecord) -> [String; 2] {
    let report = &outcome.reports[report];
    let span = report.spans[hsp.index]
        .clone()
        .expect("the report shows the HSP");
    let text = String::from_utf8_lossy(&report.bytes[span]);
    ["Query ", "Sbjct "].map(|name| {
        let lines = text.lines().filter(|line| line.starts_with(name));
        lines
            .filter_map(|line| line.split_whitespace().nth(2))
            .collect()
    })
}

/// The call of `program` with `options`: each record's rows are those of its `-outfmt 0`, some
/// letter of the query's rows and of the subjects' is in lower case as `masked` says, the table
/// has upper case, and the record counts on its letters.
fn check(program: Program, options: &[&str], inputs: Inputs<'_>, masked: [bool; 2]) {
    const TABLE: &str = "6 qseq sseq nident positive mismatch gaps gapopen length";
    let context = format!("{program} {options:?}");
    let search = validate(program, options).unwrap_or_else(|error| panic!("{context}: {error}"));
    let run = |formats: &[&str]| {
        run_collect(&search, inputs, formats).unwrap_or_else(|error| panic!("{context}: {error}"))
    };
    let outcome = run(&["6", "0", TABLE]);
    assert!(!outcome.hsps.is_empty(), "{context}: no HSP");
    let mut lower = [false; 2];
    for hsp in &outcome.hsps {
        let rows = [&hsp.query_aligned, &hsp.subject_aligned].map(|row| row.clone().unwrap());
        assert_eq!(
            rows,
            shown(&outcome, 1, hsp),
            "{context}, HSP {}",
            hsp.index
        );
        for (lower, row) in lower.iter_mut().zip(&rows) {
            *lower |= row.bytes().any(|letter| letter.is_ascii_lowercase());
        }
        let [query, subject] = rows.map(|row| row.to_ascii_uppercase());
        let pairs = || query.bytes().zip(subject.bytes());
        let same = pairs().filter(|(q, s)| q == s).count();
        let gaps = pairs().filter(|&(q, s)| q == b'-' || s == b'-').count();
        assert_eq!(
            (hsp.num_ident, hsp.gaps, hsp.mismatch),
            (same, gaps, (query.len() - same - gaps) as i64),
            "{context}, HSP {}",
            hsp.index
        );
        let table = &outcome.reports[2];
        let span = table.spans[hsp.index].clone();
        if let Some(span) = span {
            let row = String::from_utf8_lossy(&table.bytes[span]);
            let counts = format!(
                "{}\t{}\t{}\t{}\t{}\t{}",
                hsp.num_ident, hsp.num_positives, hsp.mismatch, hsp.gaps, hsp.gap_open, hsp.length
            );
            assert_eq!(
                row.trim_end(),
                format!("{query}\t{subject}\t{counts}"),
                "{context}"
            );
        }
    }
    assert_eq!(lower, masked, "{context}: rows with lower case");
    // The records do not depend on the formats that are written beside them.
    for formats in [&["6"][..], &["0"], &[TABLE], &["5"]] {
        assert_eq!(run(formats).hsps, outcome.hsps, "{context}, {formats:?}");
    }
    // Nor on the call that takes them: one batch of queries at a time.
    let batches = run_batches(&search, inputs).unwrap();
    let batched: Vec<_> = batches.flat_map(|batch| batch.unwrap().hsps).collect();
    assert_eq!(batched, outcome.hsps, "{context}, in batches");
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2495-2521
#[test]
fn a_subject_sets_records_show_the_masks_of_outfmt_0() {
    let (seg, lcase) = (["-seg", "yes"], ["-seg", "no", "-lcase_masking"]);
    let both = ["-seg", "yes", "-lcase_masking"];
    let located = ["-query_loc", "20-190", "-subject_loc", "10-180"];
    for (program, options, masked) in [
        (Program::Blastp, &["-seg", "no"][..], [false, false]),
        (Program::Blastp, &seg, [true, false]),
        (Program::Blastp, &lcase, [true, true]),
        (Program::Blastp, &both, [true, true]),
        (
            Program::Blastp,
            &[&both[..], &located].concat(),
            [true, true],
        ),
        // The results of psiblast's rounds carry no masks of the query.
        (Program::Psiblast, &seg, [false, false]),
        (Program::Psiblast, &both, [false, true]),
        (
            Program::Blastn,
            &["-dust", "no", "-lcase_masking"],
            [true, true],
        ),
        (Program::Blastx, &both, [true, true]),
        // Nor does NCBI show the subject's: the rows e2d.tblastn.lcase.0 and sml.tblastx.slc.0 of
        // tests/outfmt0_manifest.tsv align a lower-case run of the subject.
        (Program::Tblastn, &both, [true, false]),
        (Program::Tblastx, &both, [true, false]),
    ] {
        let [query_na, subject_na] = [
            matches!(
                program,
                Program::Blastn | Program::Blastx | Program::Tblastx
            ),
            matches!(
                program,
                Program::Blastn | Program::Tblastn | Program::Tblastx
            ),
        ];
        let query = record("q", 100..115, 0..0, query_na);
        let subjects = [
            record("s1", 120..135, 0..0, subject_na),
            record("s2", 70..80, 90..96, subject_na),
        ]
        .concat();
        let search = validate(program, options).unwrap();
        let records = read_input_records(&search, &query, &subjects).unwrap();
        check(program, options, records.inputs(), masked);
    }
}

// The results of PHI-BLAST carry the query's masks, and its report none of the subjects.
#[test]
fn a_phi_blast_records_show_the_masks_of_outfmt_0() {
    let options = ["-seg", "yes", "-lcase_masking"];
    let search = validate(Program::Psiblast, &options).unwrap();
    let query = record("q", 100..115, 0..0, false);
    let subject = record("s", 120..135, 90..96, false);
    let records = read_input_records(&search, &query, &subject).unwrap();
    let inputs = records.inputs().phi_pattern(b"ID  PHI\nPA  W-R-C-E-V-E.\n");
    check(Program::Psiblast, &options, inputs, [true, false]);
}

// The stored masks of a database's sequences, and a profile database's searches.
#[test]
fn a_databases_records_show_the_masks_of_outfmt_0() {
    let profiles = Databases::of(&["rps_mini"]);
    let profiles = profiles.name("rps_mini");
    let masked = db_search("dbmaskp/ps5");
    let queries = db_search("dbmaskp/qp.faa");
    // Two sequences of one Seq-id, each with masks of its own (rows db.dbmaskp.own.other.*).
    let one_id = [db_search("dbmaskp/own_a"), db_search("dbmaskp/own_b")].join(" ");
    let one_id_query = db_search("dbmaskp/own_q.faa");
    // Their FASTA files have the letters that the masks were made from, a mask in lower case, as
    // NCBI's rows of db.dbmaskp.own.other.0 show them.
    let own_letters = ["dbmaskp/own_a.faa", "dbmaskp/own_b.faa"].map(|file| {
        let text = std::fs::read_to_string(db_search(file)).unwrap();
        let first = text.split('>').nth(1).unwrap();
        first.lines().skip(1).collect::<String>()
    });
    let [mask, seg, lower] = ["rps/mask.faa", "rps/w25.faa", "rps/ps15n.fna"].map(fasta);
    for (program, query, database, options, shown) in [
        (
            Program::Blastp,
            queries.as_ref(),
            &masked,
            &["-db_soft_mask", "21"][..],
            [false, true],
        ),
        (
            Program::Blastp,
            queries.as_ref(),
            &masked,
            &["-db_hard_mask", "21", "-seg", "yes"],
            [true, true],
        ),
        (
            Program::Blastp,
            one_id_query.as_ref(),
            &one_id,
            &["-db_soft_mask", "40"],
            [false, true],
        ),
        (
            Program::Rpsblast,
            mask.as_path(),
            &profiles,
            &["-lcase_masking"],
            [true, false],
        ),
        (
            Program::Rpsblast,
            seg.as_path(),
            &profiles,
            &["-seg", "yes"],
            [true, false],
        ),
        (
            Program::Rpstblastn,
            lower.as_path(),
            &profiles,
            &["-evalue", "1e-3", "-lcase_masking"],
            [true, false],
        ),
    ] {
        let search = validate(program, options).unwrap();
        let query = std::fs::read(query).unwrap();
        let records = read_input_records(&search, &query, b"").unwrap();
        check(program, options, records.database(database), shown);
        let whole = run_collect(&search, records.database(database), &["6"]).unwrap();
        if *database == one_id {
            let rows = whole.hsps.iter().map(|hsp| hsp.subject_aligned.as_deref());
            let own = own_letters.iter().map(|letters| Some(letters.as_str()));
            assert!(
                rows.eq(own),
                "{program} {options:?}: each sequence's own masks"
            );
        }
        let mut session = open_session(&search, database, &mut std::io::sink()).unwrap();
        let again = session.run_collect(records.queries(), &["6"]).unwrap();
        assert_eq!(
            again.hsps, whole.hsps,
            "{program} {options:?}, in a session"
        );
    }
}
