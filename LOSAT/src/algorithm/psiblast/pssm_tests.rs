//! Tests of psiblast's PSSM options, input, ASCII PSSM and files (`pssm.rs`).

use super::*;
use crate::core::psi::{PsiDiagnostics, PsiPssm};

/// BLOSUM62 11/1's gapped block (`Blast_KarlinBlkGappedCalc`).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:268
const BLOSUM62_11_1: KarlinBlk = KarlinBlk {
    lambda: 0.267,
    k: 0.041,
    h: 0.14,
};

fn native(error: &anyhow::Error) -> (i32, String) {
    let native = error
        .downcast_ref::<crate::cli::NativeError>()
        .expect("a NativeError");
    (
        native.exit,
        String::from_utf8(native.message.clone()).unwrap(),
    )
}

fn options(save_last: bool, save_each: bool, ascii: Option<&str>) -> PsiblastPssmOptions {
    PsiblastPssmOptions {
        save_pssm_after_last_round: save_last,
        save_each_pssm: save_each,
        out_pssm: None,
        out_ascii_pssm: ascii.map(std::path::PathBuf::from),
        pseudocount: 0,
        in_pssm: None,
        in_msa: None,
        versions: Default::default(),
        check_scope: Default::default(),
        rounds: None,
        run_files: Default::default(),
        phi_pattern: None,
        phi_pattern_bytes: None,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1283-1303 (cited at
// `PsiblastPssmOptions::check`); NCBI 2.17.0 `tk.lastonly` and `tk.eachonly`.
#[test]
fn saving_a_pssm_needs_a_pssm_file() {
    let error = options(true, false, None).check().unwrap_err();
    assert_eq!(
        native(&error),
        (
            1,
            "LOSAT query/options error: save_pssm_after_last_round option requires out_pssm or out_ascii_pssm\nPlease refer to the LOSAT user manual.\n"
                .to_string()
        )
    );
    // The last round's check comes first.
    let error = options(true, true, None).check().unwrap_err();
    assert!(native(&error)
        .1
        .contains("save_pssm_after_last_round option"));
    let error = options(false, true, None).check().unwrap_err();
    assert_eq!(
        native(&error),
        (
            1,
            "LOSAT query/options error: save_each_pssm option requires out_pssm or out_ascii_pssm\nPlease refer to the LOSAT user manual.\n"
                .to_string()
        )
    );
    assert!(options(true, true, Some("a.txt")).check().is_ok());
    assert!(options(false, false, Some("a.txt")).check().is_ok());
    // `-out_pssm` satisfies both checks too.
    let asn_only = PsiblastPssmOptions {
        out_pssm: Some(std::path::PathBuf::from("p.asn")),
        ..options(true, true, None)
    };
    assert!(asn_only.check().is_ok());
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:304-321 (cited at
// `PsiblastPssmOptions::request`): without `-save_pssm_after_last_round` one round makes no PSSM.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_psi.c:591-608 (cited at
// `PsiDiagnosticsRequest`): the frequency ratios always, the rest with `-out_ascii_pssm`.
#[test]
fn only_the_last_rounds_pssm_with_a_pssm_file_is_a_request() {
    assert_eq!(options(false, false, Some("a.txt")).request(), None);
    assert_eq!(options(false, true, Some("a.txt")).request(), None);
    assert_eq!(options(true, false, None).request(), None);
    let request = options(true, true, Some("-")).request().unwrap();
    assert_eq!(
        request,
        PssmRequest {
            asn_path: None,
            ascii_path: Some(std::path::PathBuf::from("-")),
            save_each: true,
            pseudocount: 0,
            versions: Default::default(),
            run_files: Default::default(),
        }
    );
    assert_eq!(request.diagnostics(), PsiDiagnosticsRequest::new_ex(true));
    let with_asn = PsiblastPssmOptions {
        out_pssm: Some(std::path::PathBuf::from("p.asn")),
        ..options(true, false, None)
    };
    let request = with_asn.request().unwrap();
    assert_eq!(
        request.asn_path.as_deref(),
        Some(std::path::Path::new("p.asn"))
    );
    assert_eq!(request.ascii_path, None);
    let diagnostics = request.diagnostics();
    assert!(diagnostics.frequency_ratios);
    assert!(
        !diagnostics.information_content && !diagnostics.sigma && !diagnostics.num_matching_seqs
    );
    let no_asn_flag = PsiblastPssmOptions {
        out_pssm: Some(std::path::PathBuf::from("p.asn")),
        ..options(false, false, None)
    };
    assert_eq!(no_asn_flag.request(), None);
}

// NCBI unit test (598d8ae6): c++/src/algo/blast/unit_tests/api/pssmcreate_unit_test.cpp:1223-1227 testRejectUnsupportedMatrix
// The matrix without frequency ratios that LOSAT knows is IDENTITY (NCBI's case names a matrix
// "TEST", which LOSAT's parser does not accept).
#[test]
fn a_matrix_without_frequency_ratios_has_no_score_block() {
    assert!(score_block(ScoringMatrix::Identity, BLOSUM62_11_1).is_err());
}

// NCBI unit test (598d8ae6): c++/src/algo/blast/unit_tests/api/pssmcreate_unit_test.cpp:1239-1245 testPsiLowerCaseMatrix
#[test]
fn a_lower_case_matrix_name_has_frequency_ratios() {
    let matrix: ScoringMatrix = "blosum62".parse().unwrap();
    let sbp = score_block(matrix, BLOSUM62_11_1).unwrap();
    assert_eq!(sbp.bit_scale_factor, 2);
    assert_eq!(
        score_block(ScoringMatrix::Blosum45, BLOSUM62_11_1)
            .unwrap()
            .bit_scale_factor,
        3
    );
    // BLOSUM62's ideal Lambda (`kbp_ideal`), as blastp's engine computes it.
    let ideal = crate::stats::compute_blosum62_ideal_karlin_params().unwrap();
    assert_eq!(sbp.ideal_lambda, ideal.lambda);
}

fn alignment(
    subject: u32,
    e_value: f64,
    q_start: usize,
    s_start: usize,
    q_length: usize,
    ops: Option<&[GapEditOp]>,
) -> PssmAlignment<'_> {
    PssmAlignment {
        subject,
        e_value,
        q_start,
        s_start,
        q_length,
        ops,
    }
}

fn row_letters(row: &[PsiMsaCell]) -> Vec<Option<u8>> {
    row.iter()
        .map(|cell| cell.is_aligned.then_some(cell.letter))
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:283-323 and 363-408
// (cited at `input_msa` and `process_denseg`).
#[test]
fn the_msa_has_a_row_per_qualifying_subject_in_seq_align_order() {
    let query = [1, 2, 3, 4, 5, 6];
    let subjects: [&[u8]; 3] = [&[10, 11, 12, 13, 14, 15, 16], &[20, 21, 22], &[7, 8, 9, 10]];
    let subject = |s_idx: u32| Ok(Some(Cow::Owned(subjects[s_idx as usize].to_vec())));
    let gapped = [
        GapEditOp::Sub(2),
        GapEditOp::Ins(1),
        GapEditOp::Del(2),
        GapEditOp::Sub(1),
    ];
    let alignments = [
        // Subject 0: two HSPs, the second does not overwrite aligned cells.
        alignment(0, 1e-10, 0, 1, 0, Some(&gapped)),
        alignment(0, 1e-5, 1, 0, 3, None),
        // Subject 1 is not below the threshold, but moves `last_sid` on.
        alignment(1, 1.0, 0, 0, 3, None),
        alignment(2, 0.0, 3, 0, 3, None),
    ];
    let msa = input_msa(
        &query,
        &alignments,
        &subject,
        &|s_idx| s_idx,
        0.002,
        &mut Vec::new(),
        BlastpApp::Psiblast,
    )
    .unwrap();
    assert_eq!(msa.rows.len(), 3);
    assert_eq!(row_letters(&msa.rows[0]), query.map(Some).to_vec());
    // HSP 1 at query 0: 11 12, a gap in the subject at query 2, the subject's 13 14 skipped,
    // 15 at query 3; HSP 2 fills query 1..4 only where nothing is aligned (none left).
    assert_eq!(
        row_letters(&msa.rows[1]),
        vec![Some(11), Some(12), Some(0), Some(15), None, None]
    );
    // Subject 2's HSP comes after subject 1's: the next row, query 3..6 = 7 8 9.
    assert_eq!(
        row_letters(&msa.rows[2]),
        vec![None, None, None, Some(7), Some(8), Some(9)]
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:344-354 and 440-450
// (cited at `input_msa`): a Seq-align whose letters cannot be read (the load throws) makes its row the query's letters, also over the
// cells that an earlier Seq-align of the row filled, and its subject is named for the warning.
#[test]
fn an_unread_seq_align_makes_its_row_the_query() {
    let query = [1, 2, 3, 4, 5, 6];
    // Subject 1 is a copy of subject 0 (the same row); the loads of 1 and 2 throw.
    let letters = |s_idx: u32| {
        Ok(match s_idx {
            0 => Some(vec![10, 11, 12, 13]),
            1 | 2 => None,
            _ => Some(vec![30, 31, 32, 33, 34, 35, 36]),
        }
        .map(Cow::Owned))
    };
    let key = |s_idx: u32| if s_idx == 1 { 0 } else { s_idx };
    // Two query letters over three subject letters: the range is 0..3.
    let gapped = [GapEditOp::Sub(1), GapEditOp::Del(1), GapEditOp::Sub(1)];
    let alignments = [
        alignment(0, 1e-10, 0, 0, 3, None),
        alignment(1, 1e-9, 3, 0, 2, Some(&gapped)),
        alignment(2, 1e-8, 0, 0, 2, None),
        alignment(3, 1e-7, 2, 1, 3, None),
    ];
    let mut unread = Vec::new();
    let msa = input_msa(
        &query,
        &alignments,
        &letters,
        &key,
        0.002,
        &mut unread,
        BlastpApp::Psiblast,
    )
    .unwrap();
    assert_eq!(unread, vec![1, 2]);
    assert_eq!(msa.rows.len(), 4);
    let whole = query.map(Some).to_vec();
    assert_eq!(row_letters(&msa.rows[1]), whole);
    assert_eq!(row_letters(&msa.rows[2]), whole);
    assert_eq!(
        row_letters(&msa.rows[3]),
        vec![None, None, Some(31), Some(32), Some(33), None]
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:310-323 (cited at
// `input_msa`): `msa_index` moves on after a subject that is not counted, and an HSP whose index
// passes the rows NCBI allocates is written out of bounds (`_ASSERT` only). LOSAT refuses it.
#[test]
fn an_alignment_past_the_last_row_is_refused() {
    let query = [1, 2, 3];
    let subject = |_: u32| Ok(Some(Cow::Owned(vec![4, 5, 6])));
    // Subject 1 is not counted but comes first: subject 0's HSP takes index 2 of 2 rows.
    let alignments = [
        alignment(1, 1.0, 0, 0, 3, None),
        alignment(0, 1e-10, 0, 0, 3, None),
    ];
    let error = input_msa(
        &query,
        &alignments,
        &subject,
        &|s_idx| s_idx,
        0.002,
        &mut Vec::new(),
        BlastpApp::Psiblast,
    )
    .unwrap_err();
    assert!(error.downcast_ref::<crate::cli::NativeError>().is_none());
    assert_eq!(
        error.to_string(),
        "a subject included by -inclusion_ethresh after one that is not, before any other included one, where NCBI BLAST+'s psiblast writes past the last row of the PSSM's multiple alignment, is not supported by LOSAT's PSIBLAST"
    );
    // A counted subject first keeps every later counted subject in its row.
    let alignments = [
        alignment(0, 1e-10, 0, 0, 3, None),
        alignment(1, 1.0, 0, 0, 3, None),
        alignment(2, 1e-10, 0, 0, 3, None),
    ];
    let msa = input_msa(
        &query,
        &alignments,
        &subject,
        &|s_idx| s_idx,
        0.002,
        &mut Vec::new(),
        BlastpApp::Psiblast,
    )
    .unwrap();
    assert_eq!(msa.rows.len(), 3);
    assert_eq!(row_letters(&msa.rows[2]), vec![Some(4), Some(5), Some(6)]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:178-184 and 310-320
// (cited at `input_msa`): NCBI tells the rows by the Seq-align ids, LOSAT by the records: copies
// of one record that follow each other share a row, and every other subject has its own, whatever
// its id.
#[test]
fn each_record_has_a_row_of_the_pssm() {
    let query = [1, 2, 3, 4];
    let subjects: [&[u8]; 4] = [
        &[5, 6, 7, 8],
        &[5, 6, 7, 8],
        &[9, 10, 11, 12],
        &[13, 14, 15, 16],
    ];
    let subject = |s_idx: u32| Ok(Some(Cow::Owned(subjects[s_idx as usize].to_vec())));
    // Subject 1 is a copy of subject 0; 2 and 3 are two sequences (of one id, which is not asked).
    let rows = |alignments: &[PssmAlignment<'_>]| -> Vec<Vec<Option<u8>>> {
        let msa = input_msa(
            &query,
            alignments,
            &subject,
            &|s_idx| if s_idx == 1 { 0 } else { s_idx },
            0.002,
            &mut Vec::new(),
            BlastpApp::Psiblast,
        )
        .unwrap();
        msa.rows[1..].iter().map(|row| row_letters(row)).collect()
    };
    let whole = |s_idx: usize| {
        subjects[s_idx]
            .iter()
            .copied()
            .map(Some)
            .collect::<Vec<_>>()
    };
    // The copy fills only the cells that the first left unaligned.
    assert_eq!(
        rows(&[
            alignment(0, 1e-10, 0, 0, 2, None),
            alignment(1, 1e-9, 1, 1, 3, None),
            alignment(2, 1e-8, 0, 0, 4, None),
        ]),
        [whole(0), whole(2)]
    );
    // Two sequences of one id: NCBI gives both one row, which the first fills.
    assert_eq!(
        rows(&[
            alignment(2, 1e-10, 0, 0, 4, None),
            alignment(3, 1e-9, 0, 0, 4, None),
        ]),
        [whole(2), whole(3)]
    );
    // x, y, x: past NCBI's last row where the two x have one id. A copy apart has its own row.
    assert_eq!(
        rows(&[
            alignment(2, 1e-10, 0, 0, 4, None),
            alignment(0, 1e-9, 0, 0, 4, None),
            alignment(3, 1e-8, 0, 0, 4, None),
            alignment(1, 1e-7, 0, 0, 4, None),
        ]),
        [whole(2), whole(0), whole(3), whole(0)]
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:529-547
// (`GetLowestEvalue`, cited at `seqalign_pssm_evalue`): the e-value counts as at most
// BLAST_EXPECT_VALUE (10), and a NaN as 10.
#[test]
fn an_e_value_from_10_on_counts_as_10() {
    let query = [1, 2];
    let subject = |_: u32| Ok(Some(Cow::Owned(vec![3, 4])));
    for (e_value, threshold, rows) in [
        (9.0, 10.0, 2),
        (9.0, 9.0, 1),
        (10.0, 10.0, 1),
        (50.0, 20.0, 2),
        (f64::NAN, 20.0, 2),
        (f64::NAN, 10.0, 1),
        (0.0, 1e-300, 2),
    ] {
        let msa = input_msa(
            &query,
            &[alignment(0, e_value, 0, 0, 2, None)],
            &subject,
            &|s_idx| s_idx,
            threshold,
            &mut Vec::new(),
            BlastpApp::Psiblast,
        )
        .unwrap();
        assert_eq!(msa.rows.len(), rows, "{e_value} {threshold}");
    }
}

#[test]
fn fixed_formats_as_the_c_library() {
    for (value, precision, text) in [
        (0.125, 2, "0.12"),
        (0.375, 2, "0.38"),
        (-0.001, 2, "-0.00"),
        // The double nearest 0.13695 is below it (0.136949999...).
        (0.13695, 4, "0.1369"),
        (0.03125, 4, "0.0312"),
        (0.09375, 4, "0.0938"),
        (0.04100, 4, "0.0410"),
        (f64::NAN, 2, "nan"),
        (-f64::NAN, 2, "-nan"),
        (f64::INFINITY, 4, "inf"),
        (f64::NEG_INFINITY, 4, "-inf"),
    ] {
        let mut out = super::super::pssm_save::InsertedText::default();
        out.fixed(value, precision);
        assert_eq!(out.bytes, text.as_bytes(), "{value}");
    }
}

// Line PS item PS7c (review S2): a block of a Lambda below 0 or not a number is left out of the
// footer, gapped or ungapped (`stats::tables::ancillary_kept`, cited at its definition).
#[test]
fn a_block_of_a_lambda_below_zero_or_not_a_number_is_left_out_of_the_footer() {
    let block = |lambda| KarlinBlk {
        lambda,
        ..BLOSUM62_11_1
    };
    let labels = |ancillary: PssmAncillary| -> Vec<&'static str> {
        ancillary_blocks(&ancillary)
            .iter()
            .map(|(label, _)| label.trim_end())
            .collect()
    };
    let all = PssmAncillary {
        ungapped: BLOSUM62_11_1,
        gapped: BLOSUM62_11_1,
        psi_ungapped: Some(BLOSUM62_11_1),
        psi_gapped: Some(BLOSUM62_11_1),
    };
    assert_eq!(labels(all).len(), 4);
    // After PHI-BLAST's round 1 (item PS8b): no PSI blocks.
    let phi = PssmAncillary {
        psi_ungapped: None,
        psi_gapped: None,
        ..all
    };
    assert_eq!(labels(phi), ["Standard Ungapped", "Standard Gapped"]);
    for lambda in [f64::NEG_INFINITY, f64::NAN, -1.0] {
        let gapped_out = PssmAncillary {
            gapped: block(lambda),
            psi_gapped: Some(block(lambda)),
            ..all
        };
        assert_eq!(labels(gapped_out), ["Standard Ungapped", "PSI Ungapped"]);
        let ungapped_out = PssmAncillary {
            ungapped: block(lambda),
            psi_ungapped: Some(block(lambda)),
            ..all
        };
        assert_eq!(labels(ungapped_out), ["Standard Gapped", "PSI Gapped"]);
    }
    let infinite = PssmAncillary {
        psi_gapped: Some(block(f64::INFINITY)),
        ..all
    };
    assert_eq!(labels(infinite).len(), 4);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:191-327 (cited at
// `print_ascii_pssm`).
#[test]
fn the_ascii_pssm_has_ncbis_columns() {
    let mut scores = vec![[BLAST_SCORE_MIN; BLASTAA_SIZE]; 2];
    let mut freqs = vec![[0.0; BLASTAA_SIZE]; 2];
    for (c, &residue) in RESIDUE_ORDER.iter().enumerate() {
        scores[0][residue] = c as i32 - 3;
        scores[1][residue] = -(c as i32);
        freqs[0][residue] = if c == 0 { 0.995 } else { 0.0 };
        freqs[1][residue] = if c == 1 { 0.004 } else { 0.0 };
    }
    // A residue at BLAST_SCORE_MIN (`-I`, no percentage), and -12 makes the width 4.
    scores[1][RESIDUE_ORDER[19]] = BLAST_SCORE_MIN;
    scores[1][RESIDUE_ORDER[18]] = -12;
    let pssm = PsiPssm {
        scores,
        gapped: BLOSUM62_11_1,
        ungapped: BLOSUM62_11_1,
        diagnostics: PsiDiagnostics {
            information_content: Some(vec![0.5, -0.004]),
            weighted_residue_freqs: Some(freqs),
            gapless_column_weights: Some(vec![1.234, 9.0]),
            num_matching_seqs: Some(vec![2, 2]),
            ..PsiDiagnostics::default()
        },
    };
    let query = [ncbistdaa::A, ncbistdaa::X];
    let text = String::from_utf8(print_ascii_pssm(&pssm, &query, ANCILLARY).bytes).unwrap();
    let mut expected = String::from("\nLast position-specific scoring matrix computed, weighted observed percentages rounded down, information per position, and relative weight of gapless real matches to pseudocounts\n         ");
    for letter in "ARNDCQEGHILKMFPSTWYV".chars() {
        expected.push_str(&format!("{letter:>4}"));
    }
    for letter in "ARNDCQEGHILKMFPSTWYV".chars() {
        expected.push_str(&format!("   {letter}"));
    }
    expected.push_str("\n    1 A  ");
    for c in 0..20 {
        expected.push_str(&format!("{:>4}", c - 3));
    }
    expected.push(' ');
    expected.push_str(" 100");
    for _ in 1..20 {
        expected.push_str("   0");
    }
    expected.push_str("  0.50 1.23");
    expected.push_str("\n    2 X  ");
    for c in 0..18 {
        expected.push_str(&format!("{:>4}", -c));
    }
    expected.push_str(" -12-I  ");
    for _ in 0..19 {
        expected.push_str("   0");
    }
    expected.push_str("  -0.00     0.00");
    expected.push_str("\n\n                      K         Lambda\n");
    expected.push_str("Standard Ungapped    0.1370     0.3200\n");
    expected.push_str("Standard Gapped      0.0410     0.2670\n");
    expected.push_str("PSI Ungapped         0.1370     0.3200\n");
    expected.push_str("PSI Gapped           0.0410     0.2670\n");
    assert_eq!(text, expected);
}

const TK_1_40: &[u8] = b"MQLILSHHLTMAGRVELVTGPMFAGKSTYLKNIYQQENGG";

fn pssm_request(pseudocount: i32) -> PssmRequest {
    PssmRequest {
        asn_path: None,
        ascii_path: Some(std::path::PathBuf::from("-")),
        save_each: false,
        pseudocount,
        versions: Default::default(),
        run_files: Default::default(),
    }
}

const ANCILLARY: PssmAncillary = PssmAncillary {
    ungapped: KarlinBlk {
        lambda: 0.31998,
        k: 0.13697,
        h: 0.4,
    },
    gapped: BLOSUM62_11_1,
    psi_ungapped: Some(KarlinBlk {
        lambda: 0.31998,
        k: 0.13697,
        h: 0.4,
    }),
    psi_gapped: Some(BLOSUM62_11_1),
};

const SCORING: PssmScoring<'static> = PssmScoring {
    matrix: ScoringMatrix::Blosum62,
    matrix_name: "BLOSUM62",
    gap_open: 11,
    gap_extend: 1,
};

/// `query_pssm` of a query of `letters` named `Query_1`.
fn run_query_pssm(
    request: &PssmRequest,
    inclusion_ethresh: f64,
    letters: &[u8],
    alignments: &[PssmAlignment<'_>],
    subject: &dyn Fn(u32) -> Result<Option<Cow<'static, [u8]>>>,
) -> Result<QueryPssm> {
    let id = crate::seqid::ParsedSeqId::Local(crate::report::serial::pssm::ObjectId::Str(
        b"Query_1".to_vec(),
    ));
    run_query_pssm_of(
        request,
        inclusion_ethresh,
        letters,
        &id,
        alignments,
        subject,
    )
}

/// `query_pssm` of a query of `letters` whose Seq-id is `id`.
fn run_query_pssm_of(
    request: &PssmRequest,
    inclusion_ethresh: f64,
    letters: &[u8],
    id: &crate::seqid::ParsedSeqId,
    alignments: &[PssmAlignment<'_>],
    subject: &dyn Fn(u32) -> Result<Option<Cow<'static, [u8]>>>,
) -> Result<QueryPssm> {
    query_pssm(
        request,
        SCORING,
        BLOSUM62_11_1,
        inclusion_ethresh,
        PssmQueryRecord {
            letters,
            id,
            title: b"a title",
        },
        alignments,
        subject,
        &|s_idx| s_idx,
        ANCILLARY,
        &mut Vec::new(),
        false,
        BlastpApp::Psiblast,
    )
}

/// The first record of `fasta`, read as psiblast's query reader reads it with `-parse_deflines`.
fn believed_query(fasta: &str) -> crate::blastinput::fasta_reader::FastaRecord {
    use crate::blastinput::fasta_reader::{FastaInputSource, ReaderConfig};
    let config = ReaderConfig::query("PSIBLAST", true, false).with_parse_deflines(true);
    FastaInputSource::from_bytes(fasta.as_bytes(), config)
        .next_sequence(&mut |_| Ok(()))
        .expect("a record")
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:150-155 (cited at
// `fasta_query_id`). NCBI BLAST+ 2.17.0 `psiblast -parse_deflines -num_iterations 2 -out_pssm`
// (line RG Q1's probe `q.<form>.it2.pssm` on `tests/db_search/taxfilter/tfp`): the PSSM's query
// Bioseq has the record's Seq-align id alone (of `gi|123|gb|AAA1.1|` the gi), as these lines.
#[test]
fn a_pssm_query_read_with_parse_deflines_has_its_seq_align_id() {
    let plain = crate::blastinput::fasta_reader::FastaRecord::new("Query_3", b"t", TK_1_40);
    assert_eq!(
        fasta_query_id(&plain, 3),
        crate::seqid::ParsedSeqId::Local(crate::report::serial::pssm::ObjectId::Str(
            b"Query_3".to_vec()
        ))
    );
    let letters = std::str::from_utf8(TK_1_40).unwrap();
    let subject = |_: u32| Ok(Some(Cow::Owned(ncbistdaa_letters(TK_1_40))));
    let alignments = [alignment(0, 1e-20, 0, 0, 40, None)];
    let request = PssmRequest {
        asn_path: Some(std::path::PathBuf::from("p.asn")),
        ascii_path: None,
        save_each: false,
        pseudocount: 0,
        versions: Default::default(),
        run_files: Default::default(),
    };
    for (defline, id) in [
        ("gi|123|gb|AAA1.1| t", "        gi 123\n"),
        ("lcl|123 t", "        local id 123\n"),
        ("myquery t", "        local str \"myquery\"\n"),
        (
            "pdb|1A3N|A t",
            "        pdb {\n          mol \"1A3N\",\n          chain 65,\n          chain-id \"A\"\n        }\n",
        ),
        (
            "gnl|mydb|42 t",
            "        general {\n          db \"mydb\",\n          tag id 42\n        }\n",
        ),
        (
            "sp|P69905.2|HBA_HUMAN t",
            "        swissprot {\n          name \"HBA_HUMAN\",\n          accession \"P69905\",\n          release \"reviewed\",\n          version 2\n        }\n",
        ),
        (
            "ref|NP_000549.1| t",
            "        other {\n          accession \"NP_000549\",\n          version 1\n        }\n",
        ),
    ] {
        let record = believed_query(&format!(">{defline}\n{letters}\n"));
        let pssm_id = fasta_query_id(&record, 1);
        assert_eq!(&pssm_id, &record.believed().unwrap().best, "{defline}");
        let asn = run_query_pssm_of(&request, 0.002, TK_1_40, &pssm_id, &alignments, &subject)
            .unwrap()
            .asn
            .unwrap();
        let text = String::from_utf8(asn).unwrap();
        let expected = format!("    query seq {{\n      id {{\n{id}      }},\n");
        assert!(text.contains(&expected), "{defline}:\n{text:.400}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:894-903 and
// psi_pssm_input.cpp:166-171 (cited at `query_pssm`); NCBI 2.17.0 `db.ps.pssm.o.0`: an O of
// the query record is X in the search's buffer, which is the PSSM's query, so the ASCII PSSM
// prints X and the X branch of the gapless weight (`    0.00`) at that position.
#[test]
fn an_o_in_the_query_prints_as_x() {
    // TK 1-40 with O at 30 (as `tk_o.faa`); the subject is TK 1-40 with three substitutions
    // (92.5% identity: not purged as near-identical), so column 30 has two sequences.
    let mut record = TK_1_40.to_vec();
    record[29] = b'O';
    let mut subject_letters = TK_1_40.to_vec();
    for (position, letter) in [(4, b'A'), (14, b'I'), (24, b'S')] {
        subject_letters[position] = letter;
    }
    let subject = |_: u32| Ok(Some(Cow::Owned(ncbistdaa_letters(&subject_letters))));
    let alignments = [alignment(0, 1e-20, 0, 0, 40, None)];
    let query = crate::algorithm::blastp::encoding::encode_protein_sequence(&record);
    let query = &query.aa_seq[1..=query.aa_len];
    assert_eq!(query[29], ncbistdaa::X);
    let msa = input_msa(
        query,
        &alignments,
        &subject,
        &|s_idx| s_idx,
        0.002,
        &mut Vec::new(),
        BlastpApp::Psiblast,
    )
    .unwrap();
    let sbp = score_block(ScoringMatrix::Blosum62, BLOSUM62_11_1).unwrap();
    let pssm = psi::create_pssm_with_diagnostics(msa, 0, &sbp, PsiDiagnosticsRequest::new_ex(true))
        .unwrap();
    assert!(pssm.diagnostics.num_matching_seqs.as_ref().unwrap()[29] > 1);
    let text = String::from_utf8(
        run_query_pssm(&pssm_request(0), 0.002, &record, &alignments, &subject)
            .unwrap()
            .ascii
            .unwrap()
            .bytes,
    )
    .unwrap();
    assert_eq!(
        text.as_bytes(),
        print_ascii_pssm(&pssm, query, ANCILLARY).bytes
    );
    let line = text
        .lines()
        .find(|line| line.starts_with("   30 "))
        .unwrap();
    assert!(line.starts_with("   30 X  "), "{line}");
    // `"  " info " "` then the X branch's `"    0.00"` (the other branch has no padding).
    assert!(line.ends_with("     0.00"), "{line}");
    // A column with an O nowhere keeps its letter and its weight.
    let line = text
        .lines()
        .find(|line| line.starts_with("   31 "))
        .unwrap();
    assert!(line.starts_with("   31 K  "), "{line}");
    assert!(!line.ends_with("     0.00"), "{line}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_psi_priv.c:947-988
// (`_PSIPurgeBiasedSegments`): a row is purged where it is as an earlier one.
/// A copy of a record that another sequence separates from it (x, y, x') has a row of its own
/// (`input_msa`), which changes no PSSM: the engine purges it whole. NCBI counts one handle for the
/// two and writes the third row past its array.
#[test]
fn a_copy_apart_from_its_record_does_not_change_the_pssm() {
    let changed = |changes: &[(usize, u8)]| {
        let mut letters = TK_1_40.to_vec();
        for &(position, letter) in changes {
            letters[position] = letter;
        }
        ncbistdaa_letters(&letters)
    };
    let x = changed(&[(4, b'A'), (14, b'I'), (17, b'X'), (24, b'S'), (33, b'W')]);
    let y = changed(&[(3, b'W'), (9, b'D'), (21, b'G'), (28, b'P'), (36, b'N')]);
    // Subject 2 is a copy of subject 0, subject 3 another sequence.
    let subjects = [
        x.clone(),
        y,
        x,
        changed(&[(2, b'H'), (19, b'C'), (30, b'F')]),
    ];
    let subject = |s_idx: u32| Ok(Some(Cow::Owned(subjects[s_idx as usize].clone())));
    let of = |s_idx| match s_idx {
        // Two alignments with a gap in the row between them.
        0 | 2 => vec![
            alignment(s_idx, 1e-20, 0, 0, 20, None),
            alignment(s_idx, 1e-10, 23, 23, 17, None),
        ],
        _ => vec![alignment(s_idx, 1e-15, 2, 2, 36, None)],
    };
    let engine = |order: &[u32]| {
        let alignments: Vec<_> = order.iter().flat_map(|&s_idx| of(s_idx)).collect();
        run_query_pssm(&pssm_request(0), 0.002, TK_1_40, &alignments, &subject)
            .unwrap()
            .engine
    };
    for (apart, without) in [
        (&[0, 1, 2][..], &[0, 1][..]),
        (&[0, 1, 2, 3], &[0, 1, 3]),
        (&[1, 0, 3, 2], &[1, 0, 3]),
    ] {
        assert_eq!(engine(apart), engine(without), "{apart:?}");
    }
    assert_ne!(engine(&[0, 1]), engine(&[1]));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1577-1600 and
// c++/src/algo/blast/api/pssm_engine.cpp:131-148 (cited at `query_pssm`); NCBI 2.17.0
// `db.ps.pssm.pcneg.7` and `db.ps.pssm.inc0.6`: the PSSM engine's options checks, the pseudocount
// first, then the inclusion threshold.
#[test]
fn the_pssm_engine_checks_the_pseudocount_then_the_inclusion_threshold() {
    let subject = |_: u32| Ok(Some(Cow::Owned(ncbistdaa_letters(TK_1_40))));
    let alignments = [alignment(0, 1e-20, 0, 0, 40, None)];
    let run = |pseudocount: i32, inclusion_ethresh: f64| {
        run_query_pssm(
            &pssm_request(pseudocount),
            inclusion_ethresh,
            TK_1_40,
            &alignments,
            &subject,
        )
    };
    let pseudocount = (
        1,
        "LOSAT options error: IPssmInputData returns invalid PSIBlastOptions: Pseudo count must be greater than or equal to 0\n"
            .to_string(),
    );
    let inclusion = (
        1,
        "LOSAT options error: IPssmInputData returns invalid PSIBlastOptions: Inclusion threshold must be greater than 0\n"
            .to_string(),
    );
    assert_eq!(native(&run(-1, 0.002).unwrap_err()), pseudocount);
    assert_eq!(native(&run(-1, 0.0).unwrap_err()), pseudocount);
    assert_eq!(native(&run(0, 0.0).unwrap_err()), inclusion);
    assert_eq!(native(&run(5, -1e-5).unwrap_err()), inclusion);
    assert!(run(0, 1e-300).is_ok());
}

/// A directory of its own for a test's files.
fn scratch(name: &str) -> crate::utils::test_dir::TempDir {
    crate::utils::test_dir::TempDir::unique(&format!("pssm-{name}"))
}

fn request(path: &std::path::Path, save_each: bool) -> PssmRequest {
    PssmRequest {
        asn_path: None,
        ascii_path: Some(path.to_path_buf()),
        save_each,
        pseudocount: 0,
        versions: Default::default(),
        run_files: Default::default(),
    }
}

fn asn_request(path: &std::path::Path, save_each: bool) -> PssmRequest {
    PssmRequest {
        asn_path: Some(path.to_path_buf()),
        ascii_path: None,
        save_each,
        pseudocount: 0,
        versions: Default::default(),
        run_files: Default::default(),
    }
}

/// The PSSM files of `request` for the queries' PSSMs `asn` and `ascii` (one entry per query),
/// saved after the "reports", then the call's end (`PssmFiles::end`, as the search's end after
/// its posts: a failed ASCII save ends the call with the write failure). The last ASCII stream
/// writes when the request is dropped.
fn write_files(request: &PssmRequest, asn: &[&[u8]], ascii: &[&[u8]]) -> Result<()> {
    let mut files = PssmFiles::new(request, "psiblast");
    for query in 0..asn.len().max(ascii.len()) {
        files.add(
            query,
            asn.get(query).map(|pssm| pssm.to_vec()),
            None,
            ascii
                .get(query)
                .map(|pssm| super::super::pssm_save::InsertedText::whole(pssm.to_vec())),
        );
    }
    save_all(&mut files)?;
    files.end()
}

/// Writes the posts of `files` (`PssmFiles::take_read_warnings`), which make its saves. A failed
/// save comes as the posts' write error, which carries the save's (`diag_log::SaveEnd`: read by
/// `caught_text`, as the run's end reads it).
fn save_all(files: &mut PssmFiles) -> Result<()> {
    for (_, posts) in files.take_read_warnings() {
        posts.write(&mut Vec::new(), None)?;
    }
    Ok(())
}

/// The end of a run by `error` as the command line's end and the library's message read it
/// (`NativeError::caught`, also through a failed save among the posts): its exit status and the
/// text that leaves LOSAT (`NativeError::text`, NCBI's texts in LOSAT's words).
fn caught_text(error: &anyhow::Error) -> (i32, String) {
    let native = crate::cli::NativeError::caught(error).unwrap_or_else(|| panic!("{error}"));
    (
        native.exit,
        String::from_utf8_lossy(&native.text()).into_owned(),
    )
}

/// The names in `dir`, sorted.
fn names(dir: &std::path::Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .collect();
    names.sort();
    names
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:50-66 (cited at
// `OutputFileReset`); NCBI 2.17.0 `two.last`, `pre.nohit.keep`, `two.each.last`,
// `err.baddir`.
#[test]
fn each_pssm_replaces_the_file_or_gets_a_numbered_one() {
    let dir = scratch("files");
    let file = dir.join("a.txt");
    let pssms: [&[u8]; 2] = [b"first\n", b"second\n"];
    write_files(&request(&file, false), &[], &pssms).unwrap();
    assert_eq!(std::fs::read(&file).unwrap(), b"second\n");
    // No PSSM: the file stays.
    write_files(&request(&file, false), &[], &[]).unwrap();
    assert_eq!(std::fs::read(&file).unwrap(), b"second\n");
    // Versions: F.1, F.2, and F is not touched.
    write_files(&request(&file, true), &[], &pssms).unwrap();
    assert_eq!(std::fs::read(dir.join("a.txt.1")).unwrap(), b"first\n");
    assert_eq!(std::fs::read(dir.join("a.txt.2")).unwrap(), b"second\n");
    assert_eq!(std::fs::read(&file).unwrap(), b"second\n");
    // An ASCII file that cannot be opened ends the call with the write failure (exit 6; Owner
    // decision RGCUT-1, 2026-12-04), and no file is made.
    let missing = dir.join("nodir").join("a.txt");
    let error = write_files(&request(&missing, false), &[], &pssms).unwrap_err();
    assert_eq!(
        native(&error),
        (6, "BLAST failed to write output\n".to_string())
    );
    assert!(!missing.exists());
    // The same name for both files: each query's ASN.1 file, then its ASCII one.
    let both = PssmRequest {
        asn_path: Some(file.clone()),
        ..request(&file, false)
    };
    write_files(&both, &[b"asn 1\n", b"asn 2\n"], &pssms).unwrap();
    // The last ASCII save's buffer is written at the run's end (its argument object's deletion).
    drop(both);
    assert_eq!(std::fs::read(&file).unwrap(), b"second\n");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1304-1318 (cited at
// `PssmVersions`): the two streams are made once per run, so `-save_each_pssm` numbers the files
// over the run. Two calls whose requests share one `PssmVersions` (the library's query batches)
// number their files as one call; a request of its own starts again at 1. The check of the names
// before a call starts at the run's next number.
#[test]
fn the_runs_numbers_go_on_over_the_calls_that_share_them() {
    let dir = scratch("versions");
    let file = dir.join("p.asn");
    let first = asn_request(&file, true);
    let second = PssmRequest {
        versions: first.versions.clone(),
        ..asn_request(&file, true)
    };
    write_files(&first, &[b"pssm 1\n", b"pssm 2\n"], &[]).unwrap();
    assert_eq!(second.versions.next(), [3, 1]);
    assert_eq!(second, first);
    write_files(&second, &[b"pssm 3\n"], &[]).unwrap();
    assert_eq!(names(&dir), ["p.asn.1", "p.asn.2", "p.asn.3"]);
    assert_eq!(std::fs::read(dir.join("p.asn.3")).unwrap(), b"pssm 3\n");
    write_files(&asn_request(&file, true), &[b"again\n"], &[]).unwrap();
    assert_eq!(std::fs::read(dir.join("p.asn.1")).unwrap(), b"again\n");
    assert_ne!(asn_request(&file, true), first);
    // The check of the names before a call covers the next `queries` numbers of the run.
    #[cfg(unix)]
    {
        let link = dir.join("p.asn.4");
        std::os::unix::fs::symlink(dir.join("missing"), &link).unwrap();
        let refusal = format!(
            "an -out_pssm file that is a symbolic link to a missing file ({}) is not supported by LOSAT's PSIBLAST",
            link.display()
        );
        assert_eq!(first.versions.next(), [4, 1]);
        let checked = |request: &PssmRequest, queries| {
            check_pssm_files(request, queries, "psiblast").map_err(|error| error.to_string())
        };
        assert_eq!(checked(&first, 1), Err(refusal.clone()));
        let fresh = asn_request(&file, true);
        assert_eq!(checked(&fresh, 3), Ok(()));
        assert_eq!(checked(&fresh, 4), Err(refusal));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:50-66 (cited at
// `OutputFileReset`): version 0 removes the file and makes it again, a numbered file is
// truncated (`ofstream`), which keeps its inode and mode.
#[cfg(unix)]
#[test]
fn the_commit_makes_or_truncates_the_file_as_ncbi() {
    use std::os::unix::fs::{MetadataExt, PermissionsExt};
    let dir = scratch("modes");
    let fresh = dir.join("fresh");
    std::fs::write(&fresh, b"").unwrap();
    let fresh_mode = std::fs::metadata(&fresh).unwrap().mode();
    std::fs::remove_file(&fresh).unwrap();
    let file = dir.join("p.asn");
    for name in ["p.asn", "p.asn.1"] {
        std::fs::write(dir.join(name), b"previous file\n").unwrap();
        std::fs::set_permissions(dir.join(name), std::fs::Permissions::from_mode(0o600)).unwrap();
    }
    let numbered = std::fs::metadata(dir.join("p.asn.1")).unwrap();
    write_files(&asn_request(&file, false), &[b"pssm\n"], &[]).unwrap();
    assert_eq!(std::fs::metadata(&file).unwrap().mode(), fresh_mode);
    write_files(&asn_request(&file, true), &[b"pssm\n"], &[]).unwrap();
    let truncated = std::fs::metadata(dir.join("p.asn.1")).unwrap();
    assert_eq!(truncated.ino(), numbered.ino());
    assert_eq!(truncated.mode(), numbered.mode());
    assert_eq!(std::fs::read(dir.join("p.asn.1")).unwrap(), b"pssm\n");
}

// A file that cannot be opened for writing: version 0 removes it when its directory allows
// (`CDirEntry::RemoveEntry`), a numbered file is opened in place and fails: NCBI's post of the
// object stream's first write, then `BLAST failed to write output`, exit status 6 (Owner
// decision 「失敗時は exit 6 に直す」, 2026-12-05, Q-WQA3=A); the file is left as it was.
#[cfg(unix)]
#[test]
fn a_read_only_file_is_replaced_only_with_version_0() {
    use std::os::unix::fs::PermissionsExt;
    let dir = scratch("readonly");
    let file = dir.join("p.asn");
    for name in ["p.asn", "p.asn.1"] {
        std::fs::write(dir.join(name), b"previous file\n").unwrap();
        std::fs::set_permissions(dir.join(name), std::fs::Permissions::from_mode(0o444)).unwrap();
    }
    // Root opens any file for writing.
    if std::fs::OpenOptions::new().write(true).open(&file).is_err() {
        let error = write_files(&asn_request(&file, true), &[b"pssm\n"], &[]).unwrap_err();
        // NCBI's post in LOSAT's words (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12).
        assert_eq!(
            caught_text(&error),
            (
                6,
                "Error: (802.5) [psiblast] Output stream: error at byte 5: stack is empty: write fault\nBLAST failed to write output\n"
                    .to_string()
            )
        );
        assert_eq!(
            std::fs::read(dir.join("p.asn.1")).unwrap(),
            b"previous file\n"
        );
    }
    write_files(&asn_request(&file, false), &[b"pssm\n"], &[]).unwrap();
    assert_eq!(std::fs::read(&file).unwrap(), b"pssm\n");
    assert_eq!(names(&dir), ["p.asn", "p.asn.1"]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:302-321 and 440-450
// (cited at `input_msa`): each included Seq-align's subject is read in turn, the scope loading
// its sequence (and looking its taxids up) before the letters, whose failure warns.
#[test]
fn a_reads_taxonomy_texts_come_before_its_warnings_and_after_those_before_it() {
    let line = |text: &str| text.as_bytes().to_vec();
    let mut messages = PssmReadMessages::default();
    // Subject 3 fails (no sequence, so no load), subject 5 fails twice, subject 7 not at all.
    messages.push(3, line("warn 3\n"));
    messages.push(5, line("warn 5a\n"));
    messages.push(5, line("warn 5b\n"));
    messages.add_load_texts([
        (2, line("text 2\n")),
        (3, Vec::new()),
        (5, line("text 5\n")),
        (7, line("text 7\n")),
    ]);
    assert_eq!(
        String::from_utf8(messages.bytes()).unwrap(),
        "text 2\nwarn 3\ntext 5\nwarn 5a\nwarn 5b\ntext 7\n"
    );
    // Without warnings the texts are the messages.
    let mut texts = PssmReadMessages::default();
    texts.add_load_texts([(0, Vec::new()), (1, line("text 1\n"))]);
    assert_eq!(texts.bytes(), line("text 1\n"));
}

#[test]
fn a_querys_read_messages_keep_the_order_of_the_queries() {
    let dir = scratch("read-messages");
    let mut files = PssmFiles::new(&request(&dir.join("p.txt"), false), "psiblast");
    let mut warning = PssmReadMessages::default();
    warning.push(0, b"warn q1\n".to_vec());
    files.add_read_warnings(1, warning);
    files.add_read_warnings(2, PssmReadMessages::default());
    // Texts of query 0, which has no warning, and of query 1, before its warning.
    files
        .read_messages(0)
        .add_load_texts([(4, b"text q0\n".to_vec())]);
    files
        .read_messages(1)
        .add_load_texts([(0, b"text q1\n".to_vec())]);
    // An entry made for texts that are not there is not written.
    let _ = files.read_messages(3);
    // The posts of a file's write come after the query's read messages; a query with posts only
    // has them alone, in the order of the queries.
    let posts = |text: &str| {
        let mut posts = crate::report::diag_log::Posts::new();
        posts.post(crate::report::diag_log::ERROR, text.as_bytes().to_vec());
        posts
    };
    files.add_file_posts(1, posts("post q1\nline 2\n"));
    files.add_file_posts(2, crate::report::diag_log::Posts::new());
    files.add_file_posts(4, posts("post q4\n"));
    let mut q1 = crate::report::diag_log::Posts::of_lines(b"text q1\nwarn q1\n".to_vec());
    q1.append(&posts("post q1\nline 2\n"));
    assert_eq!(
        files.take_read_warnings(),
        vec![
            (
                0,
                crate::report::diag_log::Posts::of_lines(b"text q0\n".to_vec())
            ),
            (1, q1),
            (4, posts("post q4\n")),
        ]
    );
    assert!(files.take_read_warnings().is_empty());
    drop(files);
}

/// psiblast's PSSM file with a query title outside the visible ASCII range: NCBI's ASN.1 text
/// stream writes `#` for each such byte and posts error 803.7 with the member, the line and the
/// whole title (NCBI 2.17.0, `psiblast -query qps.faa -out_pssm o.asn
/// -save_pssm_after_last_round`, title `YP_009220551.1 t\xe9tle`: `Error: (803.7) [psiblast]
/// PssmWithParameters.pssm.query.seq.descr.E.title` / `Bad char [0xE9] in string at line 12`); a
/// title without one writes no post and the same bytes as `asn_text`.
#[test]
fn a_pssm_title_outside_the_visible_range_is_written_with_ncbis_posts() {
    use crate::report::serial::pssm::{asn_text, asn_text_posting, SeqEntry};
    let value = |title: &[u8]| PssmWithParameters {
        pssm: Pssm {
            is_protein: None,
            identifier: None,
            num_rows: 1,
            num_columns: 1,
            row_labels: None,
            by_row: None,
            query: Some(SeqEntry::Seq(Box::new(PssmQuery {
                ids: vec![crate::seqid::ParsedSeqId::Local(ObjectId::Str(
                    b"Query_1".to_vec(),
                ))],
                descr: Some(vec![Seqdesc::Title(title.to_vec())]),
                inst: SeqInst::new(("raw", 2), ("aa", 3), Some(1), None),
                annot: None,
            }))),
            intermediate_data: None,
            final_data: None,
        },
        params: None,
    };
    let (plain, none) = asn_text_posting(&value(b"t#tle")).unwrap();
    assert!(none.is_empty());
    assert_eq!(plain, asn_text(&value(b"t#tle")).unwrap());
    let (bytes, replaced) = asn_text_posting(&value(b"t\xe9tle")).unwrap();
    assert_eq!(bytes, plain);
    let at = plain
        .windows(5)
        .position(|window| window == b"t#tle")
        .unwrap();
    let line = 1 + plain[..at].iter().filter(|&&byte| byte == b'\n').count();
    let mut want = format!(
        "Error: (803.7) [psiblast] PssmWithParameters.pssm.query.seq.descr.E.title\nBad char [0xE9] in string at line {line}\n"
    )
    .into_bytes();
    want.extend_from_slice(b"t\xe9tle\n");
    assert_eq!(file_posts("psiblast", &replaced).text(), want);
}

/// A `-out_pssm` name that LOSAT Web cannot open ends the run as the command line's does
/// (`report::ostream::write_object_file`): NCBI's post of the object stream's first write of its
/// buffer (`error at byte N`; the command line's open error has no word of its own), then `BLAST
/// failed to write output`, exit status 6 (Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A, and
/// 「失敗時は exit 6 に直す」, 2026-12-05, Q-WQA3=A), in the save of a search's PSSM after its
/// report and in the rounds' files alike. `/dev/full` opens and fails at `Close`, as on the command
/// line: NCBI's chain of posts on the run's diagnostics, the run goes on, and its end after its
/// reports is the write failure (`PssmFiles::end`, `RoundFiles::end`). A deltablast run's posts
/// name deltablast.
#[test]
fn a_receivers_unopenable_pssm_file_ends_with_ncbis_post_and_the_write_failure() {
    use crate::algorithm::psiblast::rounds::RoundFiles;
    use crate::report::archive::RunDiagnostics;
    use crate::report::run_files::{FileReceiver, RunFiles};
    use std::sync::Arc;

    struct Nothing(Vec<Vec<u8>>);

    impl FileReceiver for Nothing {
        fn receive(&self, _name: &[u8], _bytes: &[u8]) -> std::io::Result<()> {
            Ok(())
        }

        fn registered_files(&self) -> &[Vec<u8>] {
            &self.0
        }
    }

    let run_files = RunFiles::receiver(Arc::new(Nothing(vec![b"in.fa".to_vec()])));
    let request = |name: &str| PssmRequest {
        asn_path: Some(std::path::PathBuf::from(name)),
        ascii_path: None,
        save_each: false,
        pseudocount: 0,
        versions: Default::default(),
        run_files: run_files.clone(),
    };
    // The text of three bytes is one write of the object stream's buffer. NCBI's posts leave
    // LOSAT in LOSAT's words (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12).
    let fault = |program: &str| {
        format!(
            "Error: (802.5) [{program}] Output stream: error at byte 3: stack is empty: write fault\nBLAST failed to write output\n"
        )
    };
    let chain = crate::report::ostream::close_failure_posts("psiblast", 3).concat();
    let write_failure = |error: anyhow::Error, want: &str, name: &str| {
        assert_eq!(caught_text(&error), (6, want.to_string()), "{name}");
    };
    let asn = || {
        Some(crate::algorithm::psiblast::pssm_save::AsnText::of(
            b"asn", None,
        ))
    };
    for name in [
        "sub/x.asn",
        "nodir/deeper/x.asn",
        "<b>bold</b>.asn",
        "in.fa/x.asn",
        "sub/",
        "..",
        "/root/../x.asn",
        "/dev/full",
        // Line WQA D34 review r1: L1, L2, L3.
        "/home/x.asn",
        "/root/x/",
        "/dev/fd/3",
        "/proc/x.asn",
    ] {
        let mut files = PssmFiles::new(&request(name), "psiblast");
        files.add(0, Some(b"asn".to_vec()), None, None);
        let mut rounds = RoundFiles::new(&request(name), "psiblast");
        if name == "/dev/full" {
            let mut diagnostics = Vec::new();
            for (_, posts) in files.take_read_warnings() {
                posts.write(&mut diagnostics, None).unwrap();
            }
            assert_eq!(diagnostics, chain, "{name}");
            write_failure(
                files.end().unwrap_err(),
                "BLAST failed to write output\n",
                name,
            );
            let mut diagnostics = Vec::new();
            rounds
                .write(
                    asn(),
                    None,
                    &mut RunDiagnostics::new(&mut diagnostics, None),
                )
                .unwrap();
            assert_eq!(diagnostics, chain, "{name}");
            write_failure(
                rounds.end().unwrap_err(),
                "BLAST failed to write output\n",
                name,
            );
            continue;
        }
        write_failure(save_all(&mut files).unwrap_err(), &fault("psiblast"), name);
        let mut diagnostics = Vec::new();
        let error = rounds
            .write(
                asn(),
                None,
                &mut RunDiagnostics::new(&mut diagnostics, None),
            )
            .unwrap_err();
        write_failure(error, &fault("psiblast"), name);
        assert!(diagnostics.is_empty(), "{name}");
    }
    let mut rounds = RoundFiles::new(&request("sub/x.asn"), "deltablast");
    let error = rounds
        .write(asn(), None, &mut RunDiagnostics::new(&mut Vec::new(), None))
        .unwrap_err();
    write_failure(error, &fault("deltablast"), "deltablast");
}

/// An `-out_ascii_pssm` name that LOSAT Web cannot write (`/dev/full`, or one that the command
/// line cannot open) gets nothing and the run goes on, as with NCBI's unchecked `ofstream`; the
/// run then ends with LOSAT's write failure (`pssm_save::AsciiStream::failure`, exit status 6;
/// Owner decision RGCUT-1, 2026-12-04), from the file of one round (`PssmFiles::end`) and from the
/// rounds' files (`RoundFiles::end`). The null device takes the bytes.
#[test]
fn a_receivers_ascii_pssm_file_that_fails_ends_with_the_write_failure() {
    use crate::algorithm::psiblast::pssm_save::InsertedText;
    use crate::algorithm::psiblast::rounds::RoundFiles;
    use crate::report::run_files::{FileReceiver, RunFiles};
    use std::sync::Arc;

    struct Nothing;

    impl FileReceiver for Nothing {
        fn receive(&self, _name: &[u8], _bytes: &[u8]) -> std::io::Result<()> {
            Ok(())
        }

        fn registered_files(&self) -> &[Vec<u8>] {
            &[]
        }
    }

    let run_files = RunFiles::receiver(Arc::new(Nothing));
    let request = |name: &str| PssmRequest {
        asn_path: None,
        ascii_path: Some(std::path::PathBuf::from(name)),
        save_each: false,
        pseudocount: 0,
        versions: Default::default(),
        run_files: run_files.clone(),
    };
    let write_failure = |result: Result<()>, name: &str| {
        let error = result.unwrap_err();
        let native = error
            .downcast_ref::<crate::cli::NativeError>()
            .unwrap_or_else(|| panic!("{name}: {error}"));
        assert_eq!(native.exit, 6, "{name}");
        assert_eq!(&*native.text(), b"BLAST failed to write output\n", "{name}");
    };
    for (name, fails) in [
        ("/dev/full", true),
        ("sub/x.txt", true),
        ("/dev/null", false),
        ("x.txt", false),
    ] {
        check_pssm_files(&request(name), 2, "PSIBLAST").unwrap();
        let mut files = PssmFiles::new(&request(name), "psiblast");
        files.add(
            0,
            None,
            None,
            Some(InsertedText::whole(b"ascii-1".to_vec())),
        );
        files.add(
            1,
            None,
            None,
            Some(InsertedText::whole(b"ascii-2".to_vec())),
        );
        save_all(&mut files).unwrap();
        let mut rounds = RoundFiles::new(&request(name), "psiblast");
        rounds
            .write(
                None,
                Some(&InsertedText::whole(b"r1".to_vec())),
                &mut crate::report::archive::RunDiagnostics::new(&mut Vec::new(), None),
            )
            .unwrap();
        rounds
            .write(
                None,
                Some(&InsertedText::whole(b"r2".to_vec())),
                &mut crate::report::archive::RunDiagnostics::new(&mut Vec::new(), None),
            )
            .unwrap();
        if fails {
            write_failure(files.end(), name);
            write_failure(rounds.end(), name);
        } else {
            files.end().unwrap();
            rounds.end().unwrap();
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:598-602
/// `CFastaReader` stores `NStr::PrintableString` of the raw defline in the `DefLine` user field,
/// so a non-ASCII byte such as `0xE9` is written as `\351` in the CDD PSSM ASN.1 text.
#[test]
fn cdd_fasta_defline_descriptor_escapes_with_printable_string() {
    use crate::report::serial::pssm::{asn_text_posting, SeqEntry};
    let value = PssmWithParameters {
        pssm: Pssm {
            is_protein: None,
            identifier: None,
            num_rows: 1,
            num_columns: 1,
            row_labels: None,
            by_row: None,
            query: Some(SeqEntry::Seq(Box::new(PssmQuery {
                ids: vec![crate::seqid::ParsedSeqId::Local(ObjectId::Str(
                    b"Query_1".to_vec(),
                ))],
                descr: Some(vec![
                    fasta_defline_descriptor(b">q1 caf\xe9 title"),
                    Seqdesc::Title(b"q1 caf\xe9 title".to_vec()),
                ]),
                inst: SeqInst::new(("raw", 2), ("aa", 3), Some(1), None),
                annot: None,
            }))),
            intermediate_data: None,
            final_data: None,
        },
        params: None,
    };
    let (bytes, replaced) = asn_text_posting(&value).unwrap();
    let text = String::from_utf8(bytes).expect("escaped DefLine and replaced title are ASCII");
    assert!(
        text.contains(r#"data str ">q1 caf\351 title""#),
        "expected NStr::PrintableString octal escape in DefLine:\n{text}"
    );
    assert!(text.contains(r#"title "q1 caf# title""#));
    assert_eq!(replaced.len(), 1);
    assert_eq!(replaced[0].byte, 0xe9);
}

#[test]
fn pssm_files_and_round_files_deliver_bytes_through_run_files_receiver() {
    use crate::algorithm::psiblast::rounds::RoundFiles;
    use crate::report::run_files::{FileReceiver, RunFiles};
    use std::sync::{Arc, Mutex};

    struct Collector {
        received: Mutex<Vec<(Vec<u8>, Vec<u8>)>>,
        registered: Vec<Vec<u8>>,
        queries: Vec<Vec<u8>>,
    }

    impl FileReceiver for Collector {
        fn receive(&self, name: &[u8], bytes: &[u8]) -> std::io::Result<()> {
            self.received
                .lock()
                .unwrap()
                .push((name.to_vec(), bytes.to_vec()));
            Ok(())
        }

        fn registered_files(&self) -> &[Vec<u8>] {
            &self.registered
        }

        fn query_files(&self) -> &[Vec<u8>] {
            &self.queries
        }
    }

    let collector = Arc::new(Collector {
        received: Mutex::new(Vec::new()),
        registered: vec![b"existing.pssm".to_vec(), b"queries.3".to_vec()],
        queries: vec![b"queries.3".to_vec()],
    });
    // Each case is a run of its own: the run's table gives each file once, whole, when the run's
    // files end (`RunFiles::end`; line RG item F1w-r3), in the order the run first closed each.
    let run_files = RunFiles::receiver(collector.clone());

    let drain = |run_files: &RunFiles| -> Vec<(String, Vec<u8>)> {
        run_files.end().unwrap();
        collector
            .received
            .lock()
            .unwrap()
            .drain(..)
            .map(|(n, b)| (String::from_utf8(n).unwrap(), b))
            .collect()
    };

    // Single-round / PssmFiles with -save_each_pssm = false replaces earlier query's ASN.1 (and
    // the ASCII file, one file of the path, holds the last query's).
    let req = PssmRequest {
        asn_path: Some(std::path::PathBuf::from("./out.pssm")),
        ascii_path: Some(std::path::PathBuf::from("out.ascii")),
        save_each: false,
        pseudocount: 0,
        versions: Default::default(),
        run_files: run_files.clone(),
    };
    check_pssm_files(&req, 2, "PSIBLAST").unwrap();
    let mut files = PssmFiles::new(&req, "psiblast");
    for (query, n) in [(0, "1"), (1, "2")] {
        files.add(
            query,
            Some(format!("asn-{n}").into_bytes()),
            None,
            Some(super::super::pssm_save::InsertedText::whole(
                format!("ascii-{n}").into_bytes(),
            )),
        );
    }
    save_all(&mut files).unwrap();
    // Each query's ASN.1 file, then its ASCII one: out.pssm is closed first.
    assert_eq!(
        drain(&run_files),
        vec![
            ("out.pssm".to_string(), b"asn-2".to_vec()),
            ("out.ascii".to_string(), b"ascii-2".to_vec()),
        ]
    );

    // RoundFiles with -save_each_pssm = true delivers numbered files.
    let run_files = RunFiles::receiver(collector.clone());
    let each_req = PssmRequest {
        asn_path: Some(std::path::PathBuf::from("iter.pssm")),
        ascii_path: Some(std::path::PathBuf::from("iter.ascii")),
        save_each: true,
        pseudocount: 0,
        versions: Default::default(),
        run_files: run_files.clone(),
    };
    let mut round_files = RoundFiles::new(&each_req, "PSIBLAST");
    for (asn, ascii) in [(b"r1-asn", b"r1-asc"), (b"r2-asn", b"r2-asc")] {
        let ascii = crate::algorithm::psiblast::pssm_save::InsertedText::whole(ascii.to_vec());
        round_files
            .write(
                Some(crate::algorithm::psiblast::pssm_save::AsnText::of(
                    asn, None,
                )),
                Some(&ascii),
                &mut crate::report::archive::RunDiagnostics::new(&mut Vec::new(), None),
            )
            .unwrap();
    }
    assert_eq!(
        drain(&run_files),
        vec![
            ("iter.pssm.1".to_string(), b"r1-asn".to_vec()),
            ("iter.ascii.1".to_string(), b"r1-asc".to_vec()),
            ("iter.pssm.2".to_string(), b"r2-asn".to_vec()),
            ("iter.ascii.2".to_string(), b"r2-asc".to_vec()),
        ]
    );

    // A `..` after a link steps back from the link's target: the receiver and the *start* name the
    // file that the command line makes (`/tmp/...`; `/var/run` is `/run`), line RG item F1w-r2.
    let run_files = RunFiles::receiver(collector.clone());
    let linked = PssmRequest {
        asn_path: Some(std::path::PathBuf::from("/var/run/../tmp/linked.pssm")),
        ascii_path: None,
        save_each: false,
        pseudocount: 0,
        versions: Default::default(),
        run_files: run_files.clone(),
    };
    check_pssm_files(&linked, 1, "PSIBLAST").unwrap();
    let mut files = PssmFiles::new(&linked, "psiblast");
    files.add(0, Some(b"asn-linked".to_vec()), None, None);
    save_all(&mut files).unwrap();
    assert_eq!(
        drain(&run_files),
        vec![("/tmp/linked.pssm".to_string(), b"asn-linked".to_vec())]
    );
    assert_eq!(
        RunFiles::output_host_name(std::ffi::OsStr::new("/var/run/../tmp/linked.pssm")),
        Some(b"/tmp/linked.pssm".to_vec())
    );

    // The name of a file that the run reads: the run's file of that name, as any other (the command
    // line replaces the file, as NCBI does). A numbered file of `-save_each_pssm` that is the
    // `-query` file is refused before the search, in any number and with any count of queries.
    let run_files = RunFiles::receiver(collector.clone());
    let request = |name: &str, save_each: bool| PssmRequest {
        asn_path: None,
        ascii_path: Some(std::path::PathBuf::from(name)),
        save_each,
        pseudocount: 0,
        versions: Default::default(),
        run_files: run_files.clone(),
    };
    let same_name = request("existing.pssm", false);
    check_pssm_files(&same_name, 1, "PSIBLAST").unwrap();
    let mut files = PssmFiles::new(&same_name, "psiblast");
    files.add(
        0,
        None,
        None,
        Some(super::super::pssm_save::InsertedText::whole(
            b"ascii-same".to_vec(),
        )),
    );
    save_all(&mut files).unwrap();
    assert_eq!(
        drain(&run_files),
        vec![("existing.pssm".to_string(), b"ascii-same".to_vec())]
    );
    check_pssm_files(&request("existing", true), 1, "PSIBLAST").unwrap();
    check_pssm_files(&request("queries", false), 1, "PSIBLAST").unwrap();
    assert_eq!(
        check_pssm_files(&request("queries", true), 1, "PSIBLAST")
            .unwrap_err()
            .to_string(),
        "an -out_ascii_pssm file 'queries' with -save_each_pssm, whose file 'queries.3' is the \
         -query file (the command line writes it while it still reads the queries from it); give \
         another -out_ascii_pssm name"
    );

    // Host name normalization helper matches RunFiles::log_host_name semantics.
    assert_eq!(
        RunFiles::output_host_name(std::ffi::OsStr::new("./sub/a.pssm")),
        Some(b"sub/a.pssm".to_vec())
    );
    assert_eq!(
        RunFiles::output_host_name(std::ffi::OsStr::new("/dev/null")),
        None
    );
}

// Review 1 of line DBID hr-3, M1: the PSSM keeps of a query's Seq-aligns what `input_msa` reads,
// each included one and of the others the last before an included one, by its subject (whether
// the included one opens a row); the multiple alignment is the one of all of them.
#[test]
fn the_kept_seq_aligns_make_the_msa_of_all_of_them() {
    let query = [1, 2, 3, 4, 5, 6];
    let subject = |s_idx: u32| Ok(Some(Cow::Owned(vec![10 + s_idx as u8; 8])));
    let gapped = [GapEditOp::Sub(1), GapEditOp::Del(1), GapEditOp::Sub(1)];
    let sets: [Vec<PssmAlignment<'_>>; 3] = [
        vec![
            alignment(0, 1e-10, 0, 0, 3, Some(&gapped)),
            alignment(1, 1.0, 0, 0, 3, Some(&gapped)),
            alignment(1, 1e-10, 3, 0, 3, None),
            alignment(2, 1.0, 0, 0, 3, None),
            alignment(3, 1.0, 0, 0, 3, Some(&gapped)),
            alignment(3, 1e-9, 2, 1, 3, Some(&gapped)),
            alignment(4, 1.0, 0, 0, 3, None),
            alignment(5, 1.0, 0, 0, 3, Some(&gapped)),
        ],
        // The row of the excluded subject's second Seq-align is its included first's.
        vec![
            alignment(0, 1e-10, 0, 0, 3, None),
            alignment(2, 1.0, 0, 0, 3, None),
            alignment(0, 1e-10, 1, 0, 3, Some(&gapped)),
        ],
        // None included: no row but the query's, and still a PSSM.
        vec![alignment(0, 1.0, 0, 0, 3, None)],
    ];
    for alignments in &sets {
        let kept = PssmSeqAligns::of(
            alignments.iter().map(|a| {
                alignment(
                    a.subject, a.e_value, a.q_start, a.s_start, a.q_length, a.ops,
                )
            }),
            0.002,
        );
        assert!(!kept.is_empty());
        let msa = |alignments: &[PssmAlignment<'_>]| {
            input_msa(
                &query,
                alignments,
                &subject,
                &|s_idx| s_idx,
                0.002,
                &mut Vec::new(),
                BlastpApp::Psiblast,
            )
            .map(|msa| {
                msa.rows
                    .iter()
                    .map(|row| row_letters(row.as_slice()))
                    .collect::<Vec<_>>()
            })
            .map_err(|error| error.to_string())
        };
        assert_eq!(msa(&kept.alignments()), msa(alignments));
    }
    // Of the first set: 0; 1 (excluded, before 1's included one), 1; 3 (excluded, the last of 2 and
    // 3 before 3's included one), 3; nothing of 4 and 5 after the last included one.
    let kept = PssmSeqAligns::of(
        sets[0].iter().map(|a| {
            alignment(
                a.subject, a.e_value, a.q_start, a.s_start, a.q_length, a.ops,
            )
        }),
        0.002,
    );
    assert_eq!(
        kept.alignments()
            .iter()
            .map(|a| a.subject)
            .collect::<Vec<_>>(),
        vec![0, 1, 1, 3, 3]
    );
    assert_eq!(kept.ops.len(), 6);
    assert_eq!(kept.ops.capacity(), 6);
    assert!(PssmSeqAligns::of(std::iter::empty(), 0.002).is_empty());
}

/// A pipe that a name of an open descriptor reaches is that descriptor's file
/// (`is_standard_stream`'s question of descriptors 1 and 2, asked here of a pipe of the test's
/// own): on Linux by the name's device and inode, on macOS, where a name under `/dev/fd` gives
/// neither (`descriptor_metadata`), by those of the descriptor it opens. The question leaves the
/// pipe as it was: its reader sees the end only once the descriptor itself is closed.
#[cfg(unix)]
#[test]
fn a_name_of_an_open_pipe_is_found_as_its_descriptor() {
    use std::io::{Read, Write};
    use std::os::fd::{AsFd, AsRawFd};
    use std::os::unix::fs::FileTypeExt;
    let (mut reader, mut writer) = std::io::pipe().expect("a pipe");
    let (_other_reader, other) = std::io::pipe().expect("another pipe");
    let name = format!("/dev/fd/{}", writer.as_raw_fd());
    let name = std::path::Path::new(&name);
    let metadata = std::fs::metadata(name).expect("the pipe's name");
    assert!(metadata.file_type().is_fifo());
    assert!(is_open_pipe(name, &metadata, [writer.as_fd()]));
    assert!(is_open_pipe(
        name,
        &metadata,
        [other.as_fd(), writer.as_fd()]
    ));
    assert!(!is_open_pipe(name, &metadata, [other.as_fd()]));
    writer.write_all(b"report").expect("the pipe is open");
    drop(writer);
    let mut read = String::new();
    reader.read_to_string(&mut read).expect("the pipe's bytes");
    assert_eq!(read, "report");
}

/// The PSSM file names that `PssmFile::open` does not remove while they are the system's symbolic
/// links to the run's descriptors 1 and 2 (PD-LOSAT-NCBI-DEFECTS #2262, Owner 2026-12-23
/// Q-ROOT-STDOUT=A): the entries `stdout` and `stderr` of `/dev` by any spelling of the directory
/// (`stream_entry_of`); not a user's own link to the stream, a file named `stdout` elsewhere or
/// `/dev/null`.
#[cfg(unix)]
#[test]
fn only_the_entries_stdout_and_stderr_of_dev_name_a_standard_stream() {
    use std::path::{Path, PathBuf};
    let dev = Path::new("/dev");
    let dir = crate::utils::test_dir::TempDir::unique("std-stream-names");
    let ups = std::env::current_dir().unwrap().components().count() - 1;
    let dev_link = dir.join("dev");
    std::os::unix::fs::symlink("/dev", &dev_link).unwrap();
    for kept in [
        PathBuf::from("/dev/stdout"),
        PathBuf::from("/dev/./stderr"),
        PathBuf::from("/dev/../dev/stdout"),
        PathBuf::from("../".repeat(ups) + "dev/stdout"),
        dev_link.join("stderr"),
    ] {
        assert!(stream_entry_of(&kept, dev), "{}", kept.display());
    }
    let (own, file) = (dir.join("own"), dir.join("file"));
    std::fs::create_dir(&own).unwrap();
    std::fs::create_dir(&file).unwrap();
    std::os::unix::fs::symlink("/proc/self/fd/1", own.join("stdout")).unwrap();
    std::os::unix::fs::symlink("/dev/fd/1", own.join("stderr")).unwrap();
    std::fs::write(file.join("stdout"), b"").unwrap();
    for removed in [
        own.join("stdout"),
        own.join("stderr"),
        file.join("stdout"),
        PathBuf::from("/dev/null"),
        PathBuf::from("/dev/fd/1"),
        PathBuf::from("stdout"),
    ] {
        assert!(!stream_entry_of(&removed, dev), "{}", removed.display());
    }
}

/// `/dev`'s entry `stdout` or `stderr` is kept only while it is the system's symbolic link to the
/// run's descriptor 1 or 2, by its text (PD-LOSAT-NCBI-DEFECTS #2262, 2026-12-24): `PssmFile::open`
/// removes a regular file `stdout` (NCBI's state after a run that removed the link) and makes it
/// again, as NCBI does, so a second name of the old file keeps the old bytes; it removes a link
/// `stderr` placed by hand that leads to another file and makes a regular file of the name, as
/// NCBI does, so the other file keeps its bytes. A directory of the test stands for `/dev`.
#[cfg(unix)]
#[test]
fn a_regular_file_or_a_link_elsewhere_in_place_of_dev_stdout_is_made_again() {
    use std::io::Write;
    use std::os::unix::fs::MetadataExt;
    let dir = crate::utils::test_dir::TempDir::unique("std-stream-link");
    let (dev, elsewhere, old) = (dir.join("dev"), dir.join("elsewhere"), dir.join("old"));
    std::fs::create_dir(&dev).unwrap();
    std::fs::write(dev.join("stdout"), b"old").unwrap();
    std::fs::hard_link(dev.join("stdout"), &old).unwrap();
    std::fs::write(&elsewhere, b"elsewhere").unwrap();
    std::os::unix::fs::symlink(&elsewhere, dev.join("stderr")).unwrap();
    let inode = |path: &std::path::Path| std::fs::metadata(path).unwrap().ino();
    let (old_inode, elsewhere_inode) = (inode(&old), inode(&elsewhere));
    assert!(!names_standard_stream(&dev.join("stdout"), &dev));
    assert!(!names_standard_stream(&dev.join("stderr"), &dev));
    for name in ["stdout", "stderr"] {
        let file = PssmFile {
            path: dev.join(name),
            replaced: true,
        };
        file.open_keeping(|path| names_standard_stream(path, &dev))
            .unwrap()
            .write_all(b"pssm")
            .unwrap();
    }
    assert_eq!(std::fs::read(dev.join("stdout")).unwrap(), b"pssm");
    assert_ne!(inode(&dev.join("stdout")), old_inode);
    assert_eq!(std::fs::read(&old).unwrap(), b"old");
    let made = std::fs::symlink_metadata(dev.join("stderr")).unwrap();
    assert!(made.file_type().is_file());
    assert_eq!(std::fs::read(dev.join("stderr")).unwrap(), b"pssm");
    assert_eq!(std::fs::read(&elsewhere).unwrap(), b"elsewhere");
    assert_eq!(inode(&elsewhere), elsewhere_inode);
}

/// The system's symbolic links of `/dev`'s entries to the run's descriptors 1 and 2, by their text
/// (`is_system_stream_link`): Linux's (Docker's, bubblewrap's) and macOS's devfs's.
const SYSTEMS_LINKS: [(&str, &str); 4] = [
    ("stdout", "/proc/self/fd/1"),
    ("stderr", "/proc/self/fd/2"),
    ("stdout", "fd/1"),
    ("stderr", "fd/2"),
];

/// Links at `/dev`'s entries that are not the system's, most of them leading to the run's own
/// streams: to descriptor 0 (the standard input is not in the exception), crossed, the stream
/// under another name, the system's text spelled otherwise, another file.
const OTHER_LINKS: [(&str, &str); 8] = [
    ("stdout", "/proc/self/fd/0"),
    ("stdout", "fd/0"),
    ("stdout", "/proc/self/fd/2"),
    ("stderr", "fd/1"),
    ("stdout", "/dev/fd/1"),
    ("stderr", "/dev/stderr"),
    ("stdout", "/proc/self/fd/./1"),
    ("stdout", "/tmp/elsewhere"),
];

/// `/dev`'s entries `stdout` and `stderr` are kept while they are the system's links to the run's
/// descriptors 1 and 2, by the link's text (`names_standard_stream`; PD-LOSAT-NCBI-DEFECTS #2262,
/// 2026-12-24), on every Unix job and whatever the streams are: Linux's `/proc/self/fd/1` and `2`
/// and macOS's `fd/1` and `fd/2`. A directory of the test stands for `/dev`. Then `PssmFile::open`
/// keeps the macOS form, whose `fd/1` is a regular file of the test standing for the file that
/// macOS's fdesc shows there when the standard output goes to a file (with devfs's device, not
/// the descriptor's), and the PSSM goes through the link into that file, which is emptied and
/// keeps its inode. The Linux links are not opened (that would write into the test's own output).
/// It fails if the file the link reaches is compared with the descriptors' (the first assert of
/// the macOS form; the open would remove the link and make a regular file) or if the guard of
/// `open` is dropped.
#[cfg(unix)]
#[test]
fn the_systems_links_of_dev_are_kept_by_their_text() {
    use std::io::Write;
    use std::os::unix::fs::MetadataExt;
    let dir = crate::utils::test_dir::TempDir::unique("std-stream-own");
    for (n, (name, text)) in SYSTEMS_LINKS.into_iter().enumerate() {
        let dev = dir.join(n.to_string());
        std::fs::create_dir(&dev).unwrap();
        std::os::unix::fs::symlink(text, dev.join(name)).unwrap();
        assert!(
            names_standard_stream(&dev.join(name), &dev),
            "{name} -> {text}"
        );
    }
    let macos = SYSTEMS_LINKS
        .iter()
        .position(|link| *link == ("stdout", "fd/1"));
    let dev = dir.join(macos.unwrap().to_string());
    let stream = dev.join("fd/1");
    std::fs::create_dir(dev.join("fd")).unwrap();
    std::fs::write(&stream, b"report").unwrap();
    let stream_inode = std::fs::metadata(&stream).unwrap().ino();
    let file = PssmFile {
        path: dev.join("stdout"),
        replaced: true,
    };
    file.open_keeping(|path| names_standard_stream(path, &dev))
        .unwrap()
        .write_all(b"pssm")
        .unwrap();
    let kept = std::fs::symlink_metadata(dev.join("stdout")).unwrap();
    assert!(kept.file_type().is_symlink());
    assert_eq!(std::fs::read(&stream).unwrap(), b"pssm");
    assert_eq!(std::fs::metadata(&stream).unwrap().ino(), stream_inode);
}

/// `/dev`'s entries are not kept while their links have any other text (`OTHER_LINKS`;
/// PD-LOSAT-NCBI-DEFECTS #2262, 2026-12-24), though most of them lead to the run's own streams: a
/// directory of the test per link stands for `/dev`, and the links are not opened. On Linux it
/// fails if the file the link reaches is compared with the descriptors' (the crossed link,
/// `/dev/fd/1`, `/dev/stderr` and `/proc/self/fd/./1` reach the run's streams and were kept so).
#[cfg(unix)]
#[test]
fn a_link_of_dev_of_another_text_is_not_kept() {
    let dir = crate::utils::test_dir::TempDir::unique("std-stream-other");
    for (n, (name, text)) in OTHER_LINKS.into_iter().enumerate() {
        let dev = dir.join(n.to_string());
        std::fs::create_dir(&dev).unwrap();
        std::os::unix::fs::symlink(text, dev.join(name)).unwrap();
        assert!(
            !names_standard_stream(&dev.join(name), &dev),
            "{name} -> {text}"
        );
    }
}

/// The text test of `/dev`'s links on every target (`is_system_stream_link`; PD-LOSAT-NCBI-DEFECTS
/// #2262): the system's texts of `stdout` and `stderr` and nothing else, also for `stdin`. WASI's
/// `read_link` (`path_readlink`) gives the host's link as written, so the same texts decide there;
/// the Windows lib job runs it as it is.
#[test]
fn only_the_systems_link_texts_name_a_standard_stream() {
    use std::path::Path;
    let kept = |name: &str, link: &str| {
        is_system_stream_link(&Path::new("/dev").join(name), Path::new(link))
    };
    for (name, link) in SYSTEMS_LINKS {
        assert!(kept(name, link), "{name} -> {link}");
    }
    for (name, link) in OTHER_LINKS.into_iter().chain([("stdin", "fd/0")]) {
        assert!(!kept(name, link), "{name} -> {link}");
    }
}

/// The entries of `/dev` outside Unix (`is_dev`'s other form; PD-LOSAT-NCBI-DEFECTS #2262): WASI
/// compares the directory as written, `.` left out, so it finds `/dev/stdout` and `/dev/./stderr`
/// but not a spelling through `..`; Windows has no `/dev`, so no name is one. The Windows lib job
/// runs it as it is; on WASI it runs with `cargo test --lib --target wasm32-wasip1
/// --no-default-features` under Node's WASI (the runner of web.yml's engine-web-api).
#[cfg(not(unix))]
#[test]
fn outside_unix_the_entries_of_dev_are_found_as_written() {
    let dev = std::path::Path::new("/dev");
    for kept in ["/dev/stdout", "/dev/./stderr"] {
        let path = std::path::Path::new(kept);
        assert_eq!(
            stream_entry_of(path, dev),
            cfg!(target_os = "wasi"),
            "{kept}"
        );
    }
    for removed in [
        "/dev/../dev/stdout",
        "../dev/stdout",
        "/tmp/stdout",
        "/dev/null",
        "/dev/fd/1",
    ] {
        assert!(
            !stream_entry_of(std::path::Path::new(removed), dev),
            "{removed}"
        );
    }
}
