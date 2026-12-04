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

// Line DBID item s7wk-pscut (probes `blastdb-ids-20261021/R/ad70/pscut/i1/probe/` pscut, psi2off,
// psi1off, psw2): NCBI 2.17.0's scope holds, after a query batch whose prefetch runs, every
// `-subject` record of its Seq-aligns before psiblast's `-max_target_seqs` cut; after one that
// reads one by one, the records that its reports show and those that its PSSM reads (a Seq-align
// below `-inclusion_ethresh`), each read a lookup that can find another record weakly.
#[test]
fn the_scope_holds_the_records_that_a_prefetch_or_a_pssm_reads_beyond_the_cut() {
    use super::super::report_prep::RecordReads;
    use crate::algorithm::blastp::hsp::{BlastpHitList, BlastpHsp, BlastpHspList};
    let list = |subject: u32, e_value: f64| {
        let mut hsp = BlastpHsp::from_hit(crate::common::Hit {
            identity: 0.0,
            length: 1,
            mismatch: 0,
            gapopen: 0,
            q_start: 1,
            q_end: 1,
            s_start: 1,
            s_end: 1,
            e_value,
            bit_score: 10.0,
            num_ident: 0,
            query_frame: 0,
            query_length: 0,
            q_idx: 0,
            s_idx: subject,
            raw_score: 10,
            sort_query_offset: 0,
            sort_query_end: 0,
            sort_subject_offset: 0,
            sort_subject_end: 0,
            has_sort_offsets: false,
            gap_info: None,
            num_positives: 0,
        });
        hsp.e_value = e_value;
        BlastpHspList {
            oid: subject,
            query_index: 0,
            hsps: vec![hsp],
            best_evalue: e_value,
        }
    };
    // Query 0's batch prefetches: subjects 2 and 0, cut to 2. Query 1's reads one by one: subjects
    // 1, 0 (both below the inclusion threshold) and 3 (above it), cut to 1.
    let uncut = || {
        let hit_list = |lists: Vec<BlastpHspList>| {
            let mut hit_list = BlastpHitList::new(100);
            hit_list.hsplist_count = lists.len();
            hit_list.hsplist_array = lists;
            Some(hit_list)
        };
        vec![
            hit_list(vec![list(2, 1e-30), list(0, 1e-20)]),
            hit_list(vec![list(1, 1e-50), list(0, 1e-40), list(3, 1.0)]),
        ]
    };
    let one_by_one = |query: usize| query == 1;
    let cut = |hit_lists: &mut Vec<Option<BlastpHitList>>| {
        for hit_list in hit_lists.iter_mut().flatten() {
            hit_list.prune_by_size(1);
        }
    };
    let reads_from = |pssm: bool, first_subject: usize| {
        let mut hit_lists = uncut();
        let mut reads = RecordReads::prefetched(&hit_lists, one_by_one, first_subject);
        if pssm {
            reads.add_pssm_reads(&hit_lists, one_by_one, 0.002);
        }
        cut(&mut hit_lists);
        reads.add_shown(&hit_lists);
        reads
    };
    let reads = |pssm: bool| reads_from(pssm, 0);
    // The prefetch loads the record beyond the cut (pscut); the PSSM reads the included one
    // beyond it, not the one above the threshold (psi2off, psw2).
    let with_pssm = reads(true);
    assert_eq!(with_pssm.of(0..1).collect::<Vec<_>>(), [0, 2]);
    assert_eq!(with_pssm.of(1..2).collect::<Vec<_>>(), [0, 1]);
    assert_eq!(with_pssm.of(0..2).collect::<Vec<_>>(), [0, 2, 0, 1]);
    // Without a PSSM, a batch that reads one by one holds what its reports show (psi1off).
    let without = reads(false);
    assert_eq!(without.of(0..1).collect::<Vec<_>>(), [0, 2]);
    assert_eq!(without.of(1..2).collect::<Vec<_>>(), [1]);
    // No `-subject` records with parsed ids: none.
    assert_eq!(RecordReads::default().of(0..2).count(), 0);
    // Line DBID item s7wk-dl (probes `blastdb-ids-20261021/R/ad71/s7dl/probe/` dlnc0, dlp1): a call
    // of deltablast's round 1 whose subject set is the run's subject 5 alone reads by the run's
    // indices.
    let later = reads_from(true, 5);
    assert_eq!(later.of(0..1).collect::<Vec<_>>(), [5, 7]);
    assert_eq!(later.of(1..2).collect::<Vec<_>>(), [5, 6]);
    // The refusal of the batches that read one by one takes these (`db_subject::
    // refuse_weak_batches`, tested in `report::db_subject`'s tests): pscut's `gb||LOCUSZ` finds the
    // prefetched `emb||LOCUSZ` (query 0's subject 0 above) weakly.
}
