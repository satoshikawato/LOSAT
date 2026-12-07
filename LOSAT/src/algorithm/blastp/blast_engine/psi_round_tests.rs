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
// psi1off, psw2; review 1, `R/ad71/pscutrv1/work/p/` p1, ge8, pw2f): NCBI 2.17.0's scope holds,
// after a query batch whose prefetch runs, every `-subject` record of its Seq-aligns before
// psiblast's `-max_target_seqs` cut; after one that reads one by one, the records that the rows of
// its reports read (none for outfmt 8 or a table of fields that read no subject) and then those
// that its PSSM reads (a Seq-align below `-inclusion_ethresh`), in their order, each read a lookup
// that can find another record weakly.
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
    use crate::report::tabular::SubjectFetch;
    let reads = |pssm: bool, rows: SubjectFetch| {
        let mut hit_lists = uncut();
        let mut reads = RecordReads::prefetched(&hit_lists, one_by_one);
        if pssm {
            reads.add_pssm_reads(&hit_lists, (0.002, true));
        }
        cut(&mut hit_lists);
        reads.add_report_reads(&hit_lists, one_by_one, [rows]);
        reads
    };
    let all = |reads: &RecordReads,
               part: fn(&RecordReads, std::ops::Range<usize>) -> Vec<usize>| {
        [part(reads, 0..1), part(reads, 1..2), part(reads, 0..2)]
    };
    let loads = |reads: &RecordReads, queries| reads.format_loads(queries, None).collect();
    let pssm = |reads: &RecordReads, queries| reads.pssm_reads(queries, false).collect();
    // What the first format's run holds after the queries (`FormatRecordHits`): its loads and
    // the PSSM's reads.
    let held = |reads: &RecordReads, queries: std::ops::Range<usize>| {
        reads
            .format_loads(queries.clone(), None)
            .chain(reads.pssm_reads(queries, false))
            .collect()
    };
    // The prefetch loads the record beyond the cut (pscut); the reports of the batch that reads
    // one by one read the one that they show, and then the PSSM reads the included ones in their
    // order, also beyond the cut, not the one above the threshold (psi2off, psw2, p1). The PSSM of
    // the batch that prefetches reads the records that its prefetch loaded: they add no record to
    // what the run holds, and the archive's check takes them (line DBID item VUB, z.ps.sp.VU.B.pm).
    let with_pssm = reads(true, SubjectFetch::Every);
    assert_eq!(all(&with_pssm, loads), [vec![2, 0], vec![1], vec![2, 0, 1]]);
    assert_eq!(
        all(&with_pssm, pssm),
        [vec![2, 0], vec![1, 0], vec![2, 0, 1, 0]]
    );
    // The archive's check takes the reads of a PSSM that reaches a file (`-out_pssm`, the next
    // round's with the rounds' files); one that reaches only the next round's search, whose
    // archive NCBI does not write (x.ps.i2.{B,C}: round 1's archive, then exit 3), it leaves out,
    // while the run holds its reads as before.
    let archive_pssm = |reads: &RecordReads, queries| reads.pssm_reads(queries, true).collect();
    assert_eq!(all(&with_pssm, archive_pssm), all(&with_pssm, pssm));
    let unfiled = {
        let hit_lists = uncut();
        let mut reads = RecordReads::prefetched(&hit_lists, one_by_one);
        reads.add_pssm_reads(&hit_lists, (0.002, false));
        reads
    };
    assert_eq!(all(&unfiled, archive_pssm), [vec![], vec![], vec![]]);
    assert_eq!(all(&unfiled, pssm), all(&with_pssm, pssm));
    assert_eq!(
        all(&with_pssm, held),
        [vec![2, 0, 2, 0], vec![1, 1, 0], vec![2, 0, 1, 2, 0, 1, 0]]
    );
    // Without a PSSM, a batch that reads one by one holds what its reports read (psi1off).
    let without = reads(false, SubjectFetch::Every);
    assert_eq!(all(&without, held), [vec![2, 0], vec![1], vec![2, 0, 1]]);
    // Reports that read no subject (outfmt 8, a table of fields that read none): the PSSM's reads
    // alone (ge8, pw2f); without a PSSM, nothing.
    let seq_annot = reads(true, SubjectFetch::Never);
    assert_eq!(all(&seq_annot, loads), [vec![2, 0], vec![], vec![2, 0]]);
    assert_eq!(
        all(&seq_annot, held),
        [vec![2, 0, 2, 0], vec![1, 0], vec![2, 0, 2, 0, 1, 0]]
    );
    assert_eq!(
        all(&reads(false, SubjectFetch::Never), held),
        [vec![2, 0], vec![], vec![2, 0]]
    );
    // A library call that writes several formats reads by each format's rows (review 2 of line
    // DBID item s7wk-pscut, S3: formats 8, then 6 with `sseqid`); the scope holds the first's.
    let mut hit_lists = uncut();
    let mut formats = RecordReads::prefetched(&hit_lists, one_by_one);
    cut(&mut hit_lists);
    formats.add_report_reads(
        &hit_lists,
        one_by_one,
        [
            SubjectFetch::Never,
            SubjectFetch::Every,
            SubjectFetch::Never,
        ],
    );
    let of = |rows| {
        [0..1, 1..2, 0..2].map(|queries| formats.format_loads(queries, rows).collect::<Vec<_>>())
    };
    assert_eq!(of(None), [vec![2, 0], vec![], vec![2, 0]]);
    assert_eq!(of(Some(SubjectFetch::Never)), of(None));
    assert_eq!(
        of(Some(SubjectFetch::Every)),
        [vec![2, 0], vec![1], vec![2, 0, 1]]
    );
    assert_eq!(all(&formats, held), [vec![2, 0], vec![], vec![2, 0]]);
    let later = formats.numbered_from(5);
    assert_eq!(
        later
            .format_loads(1..2, Some(SubjectFetch::Every))
            .collect::<Vec<_>>(),
        [6]
    );
    // No `-subject` records with parsed ids: none.
    assert_eq!(all(&RecordReads::default(), held), [vec![], vec![], vec![]]);
    // Line DBID item s7wk-dl (probes `blastdb-ids-20261021/R/ad71/s7dl/probe/` dlnc0, dlp1): a call
    // of deltablast's round 1 whose subject set is the run's subject 5 alone reads by the run's
    // indices, its loads and its PSSM's reads; from 0, the call's own.
    let later = reads(true, SubjectFetch::Every).numbered_from(5);
    assert_eq!(all(&later, loads), [vec![7, 5], vec![6], vec![7, 5, 6]]);
    assert_eq!(
        all(&later, pssm),
        [vec![7, 5], vec![6, 5], vec![7, 5, 6, 5]]
    );
    assert_eq!(
        all(&reads(true, SubjectFetch::Every).numbered_from(0), held),
        all(&with_pssm, held)
    );
    // The refusal of the batches that read one by one takes these (`db_subject::
    // refuse_weak_reads`, tested in `report::db_subject`'s tests): pscut's `gb||LOCUSZ` finds the
    // prefetched `emb||LOCUSZ` (query 0's subject 0 above) weakly.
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
        in_pssm: None,
        dropped: Some(DroppedRun::one(0)),
    };
    let dropped = |alone, first| round_one_scope(scope, (&batches, alone, 0..2), first).dropped;
    assert_eq!(dropped(false, None), None);
    assert_eq!(dropped(false, Some(true)), None);
    assert_eq!(dropped(false, Some(false)), Some(DroppedRun::one(1)));
    // One round or one query: the run's answer.
    assert_eq!(dropped(true, None), Some(DroppedRun::one(0)));
    assert_eq!(dropped(true, Some(false)), Some(DroppedRun::one(0)));
}
