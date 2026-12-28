use super::*;

// A read that failed during the search fails its batch, as the check's error does: with NCBI's
// engine error (exit status 3) when the reader's error is NCBI's own, else with LOSAT's refusal
// as it is (`database::batch_read_error`, as TBLASTX's: after the reports of the batches before);
// any other error stops the run.
#[test]
fn a_read_failed_in_the_search_fails_as_the_check_s_error() {
    let engine = batch_failure(
        XReadError(PreliminaryReadError::from_static("Database memory map file error").into())
            .into(),
    )
    .expect("the engine error");
    let native = engine
        .downcast::<crate::cli::NativeError>()
        .expect("a NativeError");
    assert_eq!(native.exit, 3);
    assert_eq!(
        native.message,
        b"LOSAT engine error: Database memory map file error\n"
    );
    let refusal =
        batch_failure(XReadError(anyhow::anyhow!("refused")).into()).expect("the batch's failure");
    assert!(refusal.downcast_ref::<crate::cli::NativeError>().is_none());
    assert_eq!(refusal.to_string(), "refused");
    let other = batch_failure(anyhow::anyhow!("other")).unwrap_err();
    assert_eq!(other.to_string(), "other");
}

// A refusal of a step where NCBI's search of the batch crashes fails the batch with the refusal
// itself (exit status 1, its message unchanged), after the reports of the batches before
// (`tests/tblastn_batch_refusal.rs`).
#[test]
fn a_refusal_after_the_batches_reports_fails_the_batch() {
    let message = "TBLASTN: a refused step";
    let refusal = batch_failure(anyhow::Error::new(ErrorAfterBatchReports::new(
        anyhow::anyhow!("{message}"),
    )))
    .expect("the batch's failure");
    assert!(!refusal.is::<ErrorAfterBatchReports>());
    assert!(refusal.downcast_ref::<crate::cli::NativeError>().is_none());
    assert_eq!(refusal.to_string(), message);
}

// NCBI 2.17.0 tblastn with `-searchsp` or `OLD_FSC` and `-subject` of three empty records
// (env parity probe f_probe of 2026-11-12): the batch fails with NCBI's engine error.
#[test]
fn a_short_average_subject_length_fails_the_batch_with_the_engine_error() {
    let native = batch_failure(
        SetupEngineError(crate::stats::setup::SUBJECT_LENGTH_TOO_SHORT.into()).into(),
    )
    .expect("the engine error")
    .downcast::<crate::cli::NativeError>()
    .expect("a NativeError");
    assert_eq!(native.exit, 3);
    assert_eq!(
        native.message,
        b"LOSAT engine error: The average subject length is too short\n"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:969-980
// A statistics count of 0 without the Gumbel block (NCBI's division by 0, D1a-5 of line RG)
// fails the batch after the reports of the batches before, with LOSAT's refusal itself (not
// an engine error).
#[test]
fn a_setup_count_of_zero_fails_the_batch_with_the_refusal() {
    let refusal = crate::algorithm::common::database::check_setup_count(100, 0, false, "TBLASTN")
        .expect_err("the refusal");
    let failed =
        batch_failure(ErrorAfterBatchReports::new(refusal).into()).expect("the batch's failure");
    assert!(failed.downcast_ref::<crate::cli::NativeError>().is_none());
    assert!(failed
        .to_string()
        .starts_with(crate::algorithm::common::database::STATISTICS_COUNT_ZERO));
    assert!(crate::algorithm::common::database::check_setup_count(100, 0, true, "TBLASTN").is_ok());
    assert!(crate::algorithm::common::database::check_setup_count(0, 0, false, "TBLASTN").is_ok());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:946-951,975
// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:275-302
// A search space overflow in a batch's setup fails that batch after the reports of the batches
// before (`fails_one_batch`, `batch_failure`), with LOSAT's refusal itself (not an engine error).
#[test]
fn a_search_space_overflow_fails_the_batch_with_the_refusal() {
    let overflow = crate::stats::setup::SearchSpaceOverflow {
        db_length: 1_537_228_672_809_129_301,
        query_length: 649,
        program: "TBLASTN".to_string(),
    };
    let wrapped: anyhow::Error = ErrorAfterBatchReports::new(overflow.into()).into();
    assert!(fails_one_batch(&wrapped));
    let failed = batch_failure(wrapped).expect("the batch's failure");
    assert!(failed.downcast_ref::<crate::cli::NativeError>().is_none());
    assert!(failed
        .to_string()
        .contains("overflows NCBI BLAST+'s 64-bit effective search space"));
}

/// The hit list of one query with one alignment with each of the subjects `oids`.
fn hits_of(oids: &[i32]) -> super::super::stage_d_results::KappaResultHitList {
    use super::super::search_gapped::GappedHsp;
    use super::super::stage_d_linking::{LinkedHsp, LinkedHspList};
    use super::super::stage_d_results::{KappaResultHitList, KappaResultList};
    let mut hits = KappaResultHitList::new(500).unwrap();
    for &oid in oids {
        let hsp = LinkedHsp {
            context: 0,
            hsp: GappedHsp {
                frame: 1,
                score: 50,
                q_start: 0,
                q_end: 1,
                q_gapped_start: 0,
                s_start: 0,
                s_end: 1,
                s_gapped_start: 0,
            },
            num: 1,
            evalue: 1e-9,
            source_index: 0,
        };
        let list = KappaResultList {
            oid,
            hsps: LinkedHspList {
                hsps: vec![hsp],
                best_evalue: 1e-9,
            },
            payloads: Vec::new(),
        };
        assert!(hits.update(list).unwrap().is_none());
    }
    hits
}

// NCBI BLAST+ 2.17.0, probes c3t.tblastn.lop.0.* (line DBID item s7v): the record that a title of
// an earlier batch puts in another's place is shown with its whole letters, which the packed
// subjects hold where the reader's records keep none.
#[test]
fn a_record_found_by_a_made_title_has_the_letters_of_the_packed_subjects() {
    use crate::report::made_titles::{FormatFinds, Holder, ReadBy, RecordFind};
    use crate::sequence::packed_subject::PackedNucleotide;
    let config = crate::blastinput::fasta_reader::ReaderConfig::subject("TBLASTN", false, false)
        .with_parse_deflines(true);
    let mut source = crate::blastinput::fasta_reader::FastaInputSource::from_bytes(
        b">gb|AAA00001| part A\nACGTACGT\n>gb|AAA00001.1|\nTTGCANACGTT\n",
        config,
    );
    let mut subjects =
        crate::blastinput::fasta_reader::read_subjects(&mut source, None, &mut |_| Ok(())).unwrap();
    let packed: Vec<_> = subjects
        .iter_mut()
        .map(|record| {
            let letters = std::mem::take(&mut record.sequence);
            PackedNucleotide::from_subject_letters(&letters).unwrap()
        })
        .collect();
    let find = RecordFind {
        looked_up: Holder::Subject(0),
        found: Holder::Subject(1),
        read_by: ReadBy::Reports,
    };
    let finds = vec![FormatFinds {
        warnings: Vec::new(),
        finds: vec![(1..3, find)],
        refusal: Some(anyhow::anyhow!("a title was made")),
    }];
    // Query 0 is of an earlier batch; query 1 reports the record alone, query 2 neither.
    let results = [hits_of(&[0]), hits_of(&[0]), hits_of(&[])];
    let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
    let mut outputs = ReportOutputs::single("0", OutputSink::Writer(&mut report), &mut diagnostics);
    let mut shown = crate::report::query_bioseq::FoundShown::default();
    note_call_finds(
        finds,
        (&subjects, SubjectLetters::Packed(&packed)),
        &results,
        &mut outputs,
        &mut shown,
    )
    .unwrap();
    let found = shown.of(1, 0).expect("the record found");
    assert_eq!(found.letters(), b"TTGCANACGTT");
    assert_eq!(found.length(), 11);
    assert!(shown.of(0, 0).is_none() && shown.of(2, 0).is_none());
}
