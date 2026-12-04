use super::*;
use crate::report::archive::read::options::SeqRange;

fn options(program: EProgram, setters: Vec<Setter>) -> BuiltOptions {
    BuiltOptions {
        program,
        setters,
        entrez_query: None,
        first_db_seq: None,
        final_db_seq: None,
        gi_list: None,
        negative_gi_list: None,
        taxid_list: None,
        negative_taxid_list: None,
        db_filtering_algorithm_id: None,
        db_filtering_algorithm_key: None,
        subject_masking_type: None,
        query_masks: None,
        query_range: SeqRange::EMPTY,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_nucl_options.cpp:136-219
// The factory defaults of each program's handle, which the epilog prints where the archive
// sets nothing (set A: blastn 2 -3 5 2, megablast 1 -2 0 0, dc-megablast window 40, rpsblast
// without a word threshold, the protein handles' 11 1 11 40).
#[test]
fn the_values_are_the_handles_defaults() {
    let values = |program| {
        let v = FormatterOptions::of(&options(program, Vec::new()));
        (
            v.reward,
            v.penalty,
            v.gap_open,
            v.gap_extend,
            v.word_threshold,
            v.window_size,
        )
    };
    assert_eq!(values(EProgram::Blastn), (2, -3, 5, 2, 0, 0));
    assert_eq!(values(EProgram::Megablast), (1, -2, 0, 0, 0, 0));
    assert_eq!(values(EProgram::DiscMegablast), (2, -3, 5, 2, 0, 40));
    let (_, _, open, extend, threshold, window) = values(EProgram::RpsBlast);
    assert_eq!((open, extend, threshold, window), (11, 1, 0, 40));
    for program in [
        EProgram::Blastp,
        EProgram::PsiBlast,
        EProgram::DeltaBlast,
        EProgram::PhiBlastp,
    ] {
        let (_, _, open, extend, threshold, window) = values(program);
        assert_eq!(
            (open, extend, threshold, window),
            (11, 1, 11, 40),
            "{program:?}"
        );
    }
}

// The archive's calls on the factory options, in order, the last one of each kind kept
// (blastp-short's PAM30 9 1 16 15 of set A; an ungapped search; sum statistics).
#[test]
fn the_values_take_the_archives_calls() {
    let v = FormatterOptions::of(&options(
        EProgram::Blastp,
        vec![
            Setter::GapOpeningCost(10),
            Setter::GapOpeningCost(9),
            Setter::WordThreshold(16),
            Setter::WindowSize(15),
            Setter::GappedMode(false),
            Setter::SumStatisticsMode(true),
        ],
    ));
    assert_eq!(
        (
            v.gap_open,
            v.gap_extend,
            v.word_threshold,
            v.window_size,
            v.gapped,
            v.sum_statistics
        ),
        (9, 1, 16, 15, false, true)
    );
    let v = FormatterOptions::of(&options(
        EProgram::Blastn,
        vec![Setter::MatchReward(1), Setter::MismatchPenalty(-3)],
    ));
    assert_eq!((v.reward, v.penalty, v.gapped), (1, -3, true));
}

// The translated handles' sum statistics (TBLASTX's `N` column) and RPSTBLASTN's RPS handle,
// which sets no word threshold (no `Neighboring words threshold` line).
#[test]
fn translated_handles_sum_statistics_and_rpstblastn_threshold() {
    for program in [
        EProgram::Blastx,
        EProgram::Tblastn,
        EProgram::Tblastx,
        EProgram::PsiTblastn,
    ] {
        assert!(FormatterOptions::of(&options(program, Vec::new())).sum_statistics);
    }
    let v = FormatterOptions::of(&options(EProgram::Tblastx, Vec::new()));
    assert!(!v.gapped);
    let v = FormatterOptions::of(&options(
        EProgram::Tblastx,
        vec![Setter::SumStatisticsMode(false)],
    ));
    assert!(!v.sum_statistics);
    let v = FormatterOptions::of(&options(EProgram::RpsTblastn, Vec::new()));
    assert_eq!(
        (v.word_threshold, v.window_size, v.sum_statistics),
        (0, 40, false)
    );
    assert!(!FormatterOptions::of(&options(EProgram::Blastp, Vec::new())).sum_statistics);
}

// The matrix name: the last `MatrixName` call, else BLOSUM62 for the protein handles and none
// (NULL) for the nucleotide handles and RPS-BLAST's.
#[test]
fn the_matrix_name_is_the_last_call_or_the_handles() {
    let name = |program, setters| FormatterOptions::of(&options(program, setters)).matrix_name;
    assert_eq!(
        name(EProgram::Blastp, Vec::new()),
        Some(b"BLOSUM62".to_vec())
    );
    assert_eq!(
        name(EProgram::DeltaBlast, Vec::new()),
        Some(b"BLOSUM62".to_vec())
    );
    assert_eq!(name(EProgram::Blastn, Vec::new()), None);
    assert_eq!(name(EProgram::RpsBlast, Vec::new()), None);
    assert_eq!(
        name(
            EProgram::Blastp,
            vec![
                Setter::MatrixName("PAM30".into()),
                Setter::MatrixName("BLOSUM80".into())
            ]
        ),
        Some(b"BLOSUM80".to_vec())
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_local_priv.hpp:684-978
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:788-813
// Structured-report fields: protein/RPS reward and penalty stay 0 (not emitted as sc-match /
// sc-mismatch), expect defaults to 10, cbs matches each handle, PHI pattern and filter strings
// follow the setters in order.
#[test]
fn structured_report_defaults_and_setters() {
    let bn = FormatterOptions::of(&options(EProgram::Megablast, Vec::new()));
    assert_eq!((bn.expect, bn.cbs), (10.0, 0));
    assert_eq!(bn.filter_string, b"L;m;");
    assert_eq!(bn.phi_pattern, None);

    let bp = FormatterOptions::of(&options(EProgram::Blastp, Vec::new()));
    assert_eq!((bp.reward, bp.penalty, bp.cbs), (0, 0, 2));
    assert_eq!(bp.filter_string, b"F");

    let delta = FormatterOptions::of(&options(EProgram::DeltaBlast, Vec::new()));
    assert_eq!((delta.reward, delta.penalty, delta.cbs), (0, 0, 1));
    assert_eq!(delta.filter_string, b"F");

    let rps = FormatterOptions::of(&options(EProgram::RpsBlast, Vec::new()));
    assert_eq!((rps.reward, rps.penalty, rps.cbs), (0, 0, 1));
    assert_eq!(rps.filter_string, b"F");

    let phi = FormatterOptions::of(&options(
        EProgram::PhiBlastp,
        vec![Setter::PhiPattern {
            pattern: "C-x(2)-C".into(),
            is_na: false,
        }],
    ));
    assert_eq!((phi.reward, phi.penalty, phi.cbs), (0, 0, 0));
    assert_eq!(phi.filter_string, b"L;");
    assert_eq!(phi.phi_pattern.as_deref(), Some(b"C-x(2)-C".as_slice()));

    let custom = FormatterOptions::of(&options(
        EProgram::Blastn,
        vec![
            Setter::EvalueThreshold(1e-5),
            Setter::DustFilteringLevel(15),
            Setter::MaskAtHash(false),
            Setter::RepeatFilteringDb("repdb".into()),
            Setter::WindowMaskerTaxId(9606),
        ],
    ));
    assert_eq!(custom.expect, 1e-5);
    assert_eq!(custom.filter_string, b"D 15 64 1;R -d repdb;W -t 9606;");

    let raw = FormatterOptions::of(&options(
        EProgram::Blastn,
        vec![
            Setter::FilterString("F".into()),
            Setter::DustFiltering(true),
        ],
    ));
    assert_eq!(raw.filter_string, b"F");
}
