use super::*;

fn id(text: &str) -> SetKey {
    use crate::seqid::accguide::parse_flags::{ANY_LOCAL, PARTIAL_OK, RAW_TEXT};
    let ids = crate::seqid::parse::parse_ids(
        text.as_bytes(),
        PARTIAL_OK | ANY_LOCAL | RAW_TEXT,
        &mut |_| {},
    )
    .unwrap();
    SetKey::Id(ids.into_iter().next().unwrap().unwrap())
}

// Review 1 of line DBID pssmrows, M1: only a shown subject that a previous key can be one
// handle with is refused (blast_format.cpp:541-553, cited at `refuse_unsure_shown`).
#[test]
fn only_a_shown_unsure_subject_is_refused() {
    let found = FoundBefore {
        found: vec![true, false, false],
        unsure: [(2, (id("gb|ABC12.1|"), id("emb|ABC12.1|")))]
            .into_iter()
            .collect(),
    };
    found
        .refuse_unsure_shown([0, 1], BlastpApp::Psiblast)
        .unwrap();
    let error = found
        .refuse_unsure_shown([0, 2], BlastpApp::Psiblast)
        .unwrap_err()
        .to_string();
    assert!(error.contains("gb|ABC12.1| and emb|ABC12.1|"), "{error}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:512-545 (cited at
// `seqalign_pssm_evalue`).
#[test]
fn the_pssm_reads_an_absent_evalue_as_10_and_any_negative_one_as_0() {
    // A NaN, which the lists carry for the E-value that the Seq-align lacks: 10.
    assert_eq!(seqalign_pssm_evalue(f64::NAN), 10.0);
    assert_eq!(seqalign_pssm_evalue(-1.0), 0.0);
    // A database of a negative size gives negative E-values, which are 0 in the Seq-align.
    assert_eq!(seqalign_pssm_evalue(-3.5), 0.0);
    assert_eq!(seqalign_pssm_evalue(-1.0e-200), 0.0);
    assert_eq!(seqalign_pssm_evalue(1.0e-200), 0.0);
    assert_eq!(seqalign_pssm_evalue(0.5), 0.5);
    assert_eq!(seqalign_pssm_evalue(1.0e9), 10.0);
    assert!(included(-3.5, 0.002));
    assert!(!included(f64::NAN, 0.002));
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:370-381 (cited at
// `BlastpReports::held_of`).
// A deltablast `-show_domain_hits` domain section's XML2 and JSON report is joined by its query's
// round 1, a later call's result: the section's call continues the documents that the run's
// calls continue, as a round's call does, and hands its kept `Search`es on to the call that makes
// the report (that call failed with LOSAT's internal error that its held report is never made);
// its `Hit`s are the domain database's, whose walk loads them.
#[test]
fn a_domain_section_holds_its_report_for_its_query_s_round_1() {
    let carries = crate::algorithm::blastp::held_report::HeldCarries::default();
    let record_hits = std::sync::Mutex::new(crate::report::db_subject::RecordHits::default());
    let section = DomainCall {
        query: 0,
        ordinal: 0,
        formatted: 0,
        query_input: seq_range::QueryInput::default(),
        subject_placements: seq_range::Placements::default(),
        lists: &[],
        gapped_k: None,
        xml2_carries: &carries,
        scope_next: None,
        record_hits: &record_hits,
        followed: false,
        before_prefetch: false,
    };
    let batches = QueryBatches {
        warnings: Vec::new(),
        input_done: 1,
        searched_done: 1,
        starts: vec![(0, 0)],
        stop: None,
        stop_batch: None,
        query_scopes: None,
        scope_refusal: false,
        xml_refusals: Vec::new(),
    };
    let scope_records = super::super::ScopeRecords {
        records: &[],
        start: 0,
        end: 1,
        skipped: &[],
        in_pssm: None,
        dropped: None,
        next: None,
    };
    let reports = section.reports(&batches, &[], scope_records, None);
    assert!(reports.psi_round.is_none());
    assert!(reports.xml2_carries.is_some());
    assert_eq!(
        reports.held_of(),
        crate::algorithm::blastp::held_report::HeldOf::Domain
    );
}

// Line PS, PS15b-7 (deltablast -show_domain_hits -num_iterations 0 with batches of several
// queries whose batch's last query has domain Hits, NCBI BLAST+ 2.17.0 rows
// `db.dl15b6.hm.it0.b2sw.15` and `.16`): the first query's round 1 follows the last section of its
// batch, another query's, and its arrival makes that section's report; the section's domain
// `Hit`s that the run's carry still holds are that report's, made first by the next walk of the
// domain database (`HeldCarry::made_first`), whose writer (the next batch's first section's) then
// reads none of them as its own report's (`blast_xml::own_made_at`). Taking them as its own failed
// that section's report after output ("keeps 0 Hits where NCBI makes 3"). A round that follows
// its own section joins its report, whose domain `Hit`s the next section's arrival makes.
#[test]
fn a_round_after_another_query_s_section_hands_its_domain_hits_on_as_made_first() {
    use crate::algorithm::blastp::held_report::{HeldCarries, HeldOf};
    use crate::report::db_subject::{HeldCarry, HeldHit};
    let noted = |before: Option<(usize, bool)>, query: usize| {
        let carries = HeldCarries::default();
        let hits = (0..3)
            .map(|ordinal| HeldHit {
                subject: None,
                ordinal,
                written: None,
            })
            .collect();
        carries.put_held_hits(
            HeldOf::Domain,
            HeldCarry {
                hits,
                ..HeldCarry::default()
            },
        );
        note_section_made(&carries, before, query);
        assert!(!carries.take_held_hits(HeldOf::Db).made_first);
        let domain = carries.take_held_hits(HeldOf::Domain);
        assert_eq!(domain.hits.len(), 3);
        domain.made_first
    };
    // The first query's round 1 after the batch's last section, of query 1.
    assert!(noted(Some((1, true)), 0));
    // A round after its own query's section (one round, or a batch of one query).
    assert!(!noted(Some((0, true)), 0));
    // A round after another query's round, or the run's first result.
    assert!(!noted(Some((1, false)), 0));
    assert!(!noted(None, 0));
}

// PS8a-5: the PSSM reads a database subject's stored residues (`ShownLetters::Stored`) where they
// are kept, lent and not copied; a record's ASCII letters are encoded into the PSSM's own copy.
#[test]
fn the_pssm_borrows_a_stored_subjects_residues() {
    use crate::algorithm::blastp::encoding::EncodedProtein;
    let reads = super::super::database::PssmReads::default();
    let keys = SubjectKeys {
        listed_ordinals: None,
        parsed: &[],
        reads: &reads,
    };
    let subjects = [EncodedProtein {
        aa_seq: vec![0, 1, 2, 3, 0],
        aa_len: 3,
    }];
    let titles: [Arc<[u8]>; 1] = [Arc::from(&b"stored"[..])];
    let listed = ShownSubjects::Listed {
        subjects: &subjects,
        titles: &titles,
    };
    let letters = keys.letters(listed, 0, 0).unwrap().unwrap();
    assert!(matches!(letters, Cow::Borrowed(_)));
    assert_eq!(&*letters, &[1, 2, 3]);
    assert_eq!(letters.as_ptr(), subjects[0].aa_seq[1..].as_ptr());
    let records = [FastaRecord::new("s1", b"record", b"ACD")];
    let letters = keys
        .letters(ShownSubjects::Records(&records), 0, 0)
        .unwrap()
        .unwrap();
    assert!(matches!(letters, Cow::Owned(_)));
    assert_eq!(&*letters, &ncbistdaa_letters(b"ACD")[..]);
}

// PS15b-5 (rows `k6.AB.q12.it0.*`, `k5.*.q12.it0.*.pd.*`): deltablast's batch [q1, q2] with rounds.
// q1's round-1 report is held to q2's round 1, which makes it in the batch's scope (NCBI writes
// q1's subject A there, whose id the batch's one prefetch also registered for q2's subject B on
// B's second line); only q1's later round, made after the batch's drop, writes B for A. Every
// round-1 call's prefetch walk (`CallReads::dropped`) and its report take one answer
// (`round_one_scope`): q1's call none at its prefetch, before its outcome (`None`), and none at its
// report; q2's call none where q1's round 1 has alignments (q1's later rounds end the batch),
// else the drop (q2's round 1 ends it).
#[test]
fn a_deltablast_batchs_first_round_one_is_made_in_the_batchs_scope() {
    use crate::blastinput::query_batch::{DroppedRun, QueryBatches};
    // Two queries of other Seq-ids in one batch (no scopes: no result joins another's report).
    let batches = QueryBatches {
        warnings: vec![Vec::new(); 2],
        input_done: 2,
        searched_done: 2,
        starts: vec![(0, 0)],
        stop: None,
        stop_batch: None,
        query_scopes: None,
        scope_refusal: false,
        xml_refusals: Vec::new(),
    };
    let scope = super::super::ScopeRecords {
        records: &[],
        start: 0,
        end: 2,
        skipped: &[],
        in_pssm: None,
        dropped: Some(DroppedRun::one(0)),
        next: None,
    };
    let dropped = |alone, first| round_one_scope(scope, (&batches, alone, 0..2), first).dropped;
    assert_eq!(dropped(false, None), None);
    assert_eq!(dropped(false, Some(true)), None);
    assert_eq!(dropped(false, Some(false)), Some(DroppedRun::one(1)));
    // One round or one query: the run's answer.
    assert_eq!(dropped(true, None), Some(DroppedRun::one(0)));
    assert_eq!(dropped(true, Some(false)), Some(DroppedRun::one(0)));
}
