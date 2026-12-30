use super::*;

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
    use crate::algorithm::blastp::seqalign::EngineCounts;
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
    use super::super::report_prep::ReportReading;
    use crate::report::tabular::SubjectFetch;
    // Another call's engine counts: the HSPs' own.
    let engine_counts = EngineCounts::of_call(false);
    let reads = |pssm: bool, rows: SubjectFetch| {
        let mut hit_lists = uncut();
        let mut reads = RecordReads::prefetched(&hit_lists, one_by_one);
        if pssm {
            reads.add_pssm_reads((&hit_lists, None), (0.002, true));
        }
        cut(&mut hit_lists);
        reads.add_report_reads(
            (&hit_lists, None, &engine_counts),
            (&[], None),
            one_by_one,
            [ReportReading::Rows(rows)],
        );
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
        reads.add_pssm_reads((&hit_lists, None), (0.002, false));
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
        (&hit_lists, None, &engine_counts),
        (&[], None),
        one_by_one,
        [
            SubjectFetch::Never,
            SubjectFetch::Every,
            SubjectFetch::Never,
        ]
        .map(ReportReading::Rows),
    );
    let of = |rows: Option<SubjectFetch>| {
        [0..1, 1..2, 0..2].map(|queries| {
            formats
                .format_loads(queries, rows.map(ReportReading::Rows))
                .collect::<Vec<_>>()
        })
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
            .format_loads(1..2, Some(ReportReading::Rows(SubjectFetch::Every)))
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
    let record_hits = super::super::RunRecords::default();
    let section = DomainCall {
        query: 0,
        ordinal: 0,
        formatted: 0,
        query_input: seq_range::QueryInput::default(),
        subject_placements: seq_range::Placements::default(),
        lists: &[],
        gapped_k: None,
        moved_lengths: None,
        xml2_carries: &carries,
        scope_next: None,
        record_hits: &record_hits,
        apart: &[],
        followed: false,
        before_prefetch: false,
        prefetch: super::super::DomainPrefetch::Batch(0),
        batch_others: super::super::BatchOthers::default(),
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
        stop_set_up: None,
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
    let reports = section.reports(&batches, &[], scope_records, (None, None));
    assert!(reports.psi_round.is_none());
    assert!(reports.xml2_carries.is_some());
    assert_eq!(
        reports.held_of(),
        crate::algorithm::blastp::held_report::HeldOf::Domain
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:404-417,489-491 (cited at
// `phase_error`).
// Line PS (deltablast -show_domain_hits -num_iterations 2 of two queries, the second's `-db`
// prefetch failing with `DB contains no accession info.`; NCBI BLAST+ 2.17.0 writes the second's
// domain section, whose arrival makes the first query's held XML2 and JSON report, before it
// fails): the walk of `-db` that the failed call made before it failed is the one that its query's
// section makes that report with (`failed_db_walk`, `section_db_walk`); a section of another
// query takes none, nor does a failure whose call made none or one of another kind.
#[test]
fn a_domain_section_takes_the_walk_of_its_query_s_failed_call() {
    use crate::algorithm::blastp::held_report::{HeldCarries, MadeFirstWalk};
    use crate::report::db_subject::HeldMade;
    let carries = HeldCarries::default();
    let record_hits = super::super::RunRecords::default();
    let section = |query: usize| DomainCall {
        query,
        ordinal: query,
        formatted: 0,
        query_input: seq_range::QueryInput::default(),
        subject_placements: seq_range::Placements::default(),
        lists: &[],
        gapped_k: None,
        moved_lengths: None,
        xml2_carries: &carries,
        scope_next: None,
        record_hits: &record_hits,
        apart: &[],
        followed: false,
        before_prefetch: true,
        prefetch: super::super::DomainPrefetch::Batch(0),
        batch_others: super::super::BatchOthers::default(),
    };
    let made = HeldMade {
        at: 0,
        hits: Vec::new(),
        answers: Vec::new(),
        thrown: None,
        exception: None,
        made_first: true,
    };
    let failed = |walk: Option<MadeFirstWalk>| {
        ErrorAfterBatchReports::with_made_first_walk(
            ErrorAfterBatchReports::of_batch(1, anyhow::anyhow!("stop")).into(),
            walk,
        )
    };
    let error = failed(Some(MadeFirstWalk {
        made: vec![made.clone()],
        records: Vec::new(),
    }));
    let walk = failed_db_walk(&error, 1);
    let (walk_made, walk_records) = section_db_walk(&section(1), walk).expect("its query's walk");
    assert_eq!(walk_made, std::slice::from_ref(&made));
    assert!(walk_records.is_empty());
    assert!(section_db_walk(&section(0), walk).is_none());
    assert!(failed_db_walk(&failed(None), 1).is_none());
    assert!(failed_db_walk(&anyhow::anyhow!("stop"), 1).is_none());
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:404-417 (cited at
// `reports_sections`).
// Line PS (deltablast -show_domain_hits with rounds and -outfmt 13 to 16, a failure that comes
// before any walk of `-db`): the first section's arrival would make the report that the run holds,
// whose `-db` `Hit`s no walk has checked, so the sections are left out. With a walk, or where the
// run holds no `-db` `Hit` (nothing, a report without `Hit`s, a domain section's `Hit`s alone),
// they are reported.
#[test]
fn a_failure_without_a_walk_leaves_a_held_report_s_unchecked_hits_unwritten() {
    use crate::algorithm::blastp::held_report::tests::search;
    use crate::algorithm::blastp::held_report::{HeldCarries, HeldOf, HeldSearch};
    let holds = |searches: Vec<HeldSearch>| {
        let carries = HeldCarries::default();
        carries.put_kept(1, searches);
        carries
    };
    let no_hits = || HeldSearch {
        hits: Vec::new(),
        ..search(false)
    };
    let domain = || HeldSearch {
        of: HeldOf::Domain,
        ..search(false)
    };
    let walk: Option<NextDbWalk<'_>> = Some((1, (&[], &[])));
    for carries in [
        HeldCarries::default(),
        holds(vec![no_hits()]),
        holds(vec![domain(), no_hits()]),
    ] {
        assert!(reports_sections(None, &carries));
        assert!(reports_sections(walk, &carries));
    }
    for carries in [
        holds(vec![search(false)]),
        holds(vec![domain(), no_hits(), search(true)]),
    ] {
        assert!(!reports_sections(None, &carries));
        assert!(reports_sections(walk, &carries));
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:404-417,490-504 (cited at
// `fails_after_sections`).
// Line PS (deltablast -show_domain_hits with rounds; NCBI BLAST+ 2.17.0 writes the batch's domain
// sections, then stops at round 1's prefetch with its own error: exit status 255 where
// `PRE_FETCH_SEQS_LIMIT=abc`, exit status 2 where a load fails, as in this test's
// `DB contains no accession info.`): NCBI's own error of a batch's round 1, alone or as a failure
// after the batch's reports, and LOSAT's refusal made after the batch's reports follow the
// batch's domain sections; LOSAT's other refusals are returned without the sections.
#[test]
fn ncbi_s_own_error_of_round_one_follows_the_domain_sections() {
    let native = || crate::cli::NativeError {
        exit: 2,
        message: b"BLAST Database error: DB contains no accession info.\n".to_vec(),
    };
    assert!(fails_after_sections(&native().into()));
    assert!(fails_after_sections(
        &ErrorAfterBatchReports::of_batch(1, native().into()).into()
    ));
    assert!(fails_after_sections(
        &ErrorAfterBatchReports::of_batch(1, anyhow::anyhow!("a refusal")).into()
    ));
    assert!(!fails_after_sections(&anyhow::anyhow!(
        "this is not supported by LOSAT's deltablast"
    )));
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
        records: &[],
        reads: &reads,
        held: None,
        found: FoundReads::Keys,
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

// Line RG-XT item X7-2d (probe cells `mdb3_6`, `msb3_6`, `gdb3_6` of h/lead99/x7-2d): the next or
// saved PSSM reads a subject that NCBI's scope finds as a query (`FoundReads::Letters`) from that
// query's Bioseq, its record's letters in upper case, not the subject's own; a subject that the
// scope does not find keeps its own letters; the keys alone (`FoundReads::Keys`) read nothing of
// the find; a find whose letters LOSAT does not hold as NCBI's Bioseq (`FoundReads::Refused`) is
// refused.
#[test]
fn the_pssm_reads_a_found_querys_letters_in_the_subjects_place() {
    let reads = super::super::database::PssmReads::default();
    let query = FastaRecord::new("q1", b"q found", b"acdefg");
    let mut seen = crate::report::query_bioseq::FoundShown::default();
    seen.note_generated(
        (0, 0),
        Some(crate::report::query_bioseq::QueryRecordRef::of(&query)),
        true,
    );
    let found = seen.numbered_from(0);
    let keys = |found| SubjectKeys {
        listed_ordinals: None,
        parsed: &[],
        records: &[],
        reads: &reads,
        held: None,
        found,
    };
    let records = [
        FastaRecord::new("s1", b"subject one", b"KLMNPQ"),
        FastaRecord::new("s2", b"subject two", b"RSTV"),
    ];
    let subjects = ShownSubjects::Records(&records);
    let read = |found, s_idx| {
        keys(found)
            .letters(subjects, 0, s_idx)
            .map(|letters| letters.map(Cow::into_owned))
    };
    assert_eq!(
        read(FoundReads::Letters(found), 0).unwrap(),
        Some(ncbistdaa_letters(b"ACDEFG"))
    );
    assert_eq!(
        read(FoundReads::Letters(found), 1).unwrap(),
        Some(ncbistdaa_letters(b"RSTV"))
    );
    assert_eq!(
        read(FoundReads::Keys, 0).unwrap(),
        Some(ncbistdaa_letters(b"KLMNPQ"))
    );
    assert!(read(FoundReads::Refused(found), 0)
        .unwrap_err()
        .to_string()
        .contains("is not supported by LOSAT's PSIBLAST"));
    assert_eq!(
        read(FoundReads::Refused(found), 1).unwrap(),
        Some(ncbistdaa_letters(b"RSTV"))
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:310-320 (cited at
// `pssm::input_msa`): a `-subject` record's key is the id of its Seq-loc, which `-parse_deflines`
// read, so records of one accession with and without its version share a PSSM row.
#[test]
fn a_subject_records_key_is_its_seq_align_id() {
    use crate::blastinput::fasta_reader::{FastaInputSource, ReaderConfig};
    let config = ReaderConfig::subject("PSIBLAST", true, false).with_parse_deflines(true);
    let fasta = b">sp|P00042| a\nKLMNPQ\n>sp|P00042.1| b\nKLMNPQ\n>no_bar c\nKLMNPQ\n";
    let mut source = FastaInputSource::from_bytes(fasta, config);
    let records: Vec<FastaRecord> = (0..3)
        .map(|_| source.next_sequence(&mut |_| Ok(())).expect("a record"))
        .collect();
    let reads = super::super::database::PssmReads::default();
    let keys = |records| SubjectKeys {
        listed_ordinals: None,
        parsed: &[],
        records,
        reads: &reads,
        held: None,
        found: FoundReads::Keys,
    };
    let by_id = keys(&records);
    assert_ne!(by_id.key(0), by_id.key(1));
    assert!(by_id.key(0).matches(&by_id.key(1)));
    assert!(!by_id.key(1).matches(&by_id.key(2)));
    let by_index = keys(&[]);
    assert_eq!(by_index.key(1), SetKey::Index(1));
    assert!(!by_index.key(0).matches(&by_index.key(1)));
}

// Line RG-XT item X7-2d (sweep cells `ps.msb.qs1.*`, `de.sb.two_b.sv.*`; rows `db.x7d.ps.sb.short.*`,
// `db.x7d.dl.sb.short.it3.f6`, `db.x7d.ps.sb.gen.short.it2.f6`): a `-subject` record that NCBI's
// scope finds as a query whose letters end before the Seq-align's range is not read, and NCBI
// warns with the record's Seq-align id, the best id that `-parse_deflines` read of it, else its
// generated `lcl|Subject_N` (psi_pssm_input.cpp:445-450, cited at `unread_warnings`).
#[test]
fn an_unread_subject_record_is_named_by_its_seq_align_id() {
    use crate::blastinput::fasta_reader::{FastaInputSource, ReaderConfig};
    let reads = super::super::database::PssmReads::default();
    let keys = SubjectKeys {
        listed_ordinals: None,
        parsed: &[],
        records: &[],
        reads: &reads,
        held: None,
        found: FoundReads::Keys,
    };
    let config = ReaderConfig::subject("PSIBLAST", true, false).with_parse_deflines(true);
    let mut source = FastaInputSource::from_bytes(b">lcl|kcs1 s shift\nKLMNPQ\n", config);
    let parsed = source.next_sequence(&mut |_| Ok(())).expect("a record");
    let records = [parsed, FastaRecord::new("Subject_2", b"", b"RSTV")];
    let mut out = crate::algorithm::psiblast::pssm::PssmReadMessages::default();
    keys.unread_warnings(
        "psiblast",
        &[0, 1, 2],
        ShownSubjects::Records(&records),
        &mut out,
    );
    assert_eq!(
        String::from_utf8(out.bytes()).unwrap(),
        "Warning: [psiblast] Failed to retrieve sequence lcl|kcs1\n\
         Warning: [psiblast] Failed to retrieve sequence lcl|Subject_2\n"
    );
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
        stop_set_up: None,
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

/// What `run_queries` does at the end of a query's line apart of the formats `line` of `outputs`
/// (`LineEnd`): the first line ended with the count of rounds `first` (`calls`, `formatted` and
/// `result_sets`, which every round adds one to), the line apart with `end`. Returns the count
/// that the run goes on with.
fn end_line_apart(
    outputs: &mut ReportOutputs<'_>,
    apart: &mut Vec<isize>,
    (first, line, end): (usize, &[usize], usize),
) -> usize {
    let carries = crate::algorithm::blastp::held_report::HeldCarries::default();
    let masked: Vec<usize> = (0..outputs.formats.len())
        .filter(|format| !line.contains(format))
        .collect();
    let first_end = LineEnd::of(&carries, [first; 3], Default::default());
    let counts = first_end
        .end(outputs, &carries, &masked, [end; 3], apart)
        .expect("no held report");
    assert_eq!(
        counts, [first; 3],
        "the run goes on with the first line's counts"
    );
    first
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2233-2238 (cited at
// `write_round_epilogs`: outfmt 7's count of the result sets formatted)
// Line RG item X7-2h PR 2, lead item b2p (option B1), ad-RG-XT-82: the formats of a library call
// whose runs read another next PSSM search the query's later rounds on a line of their own
// (`RoundLine`), which ends with more rounds than the first line or with fewer; each such format
// then counts its own line's rounds to the run's end (`LineEnd::end`, `apart_rounds`), as its run
// alone does: BLAST XML numbers its next `Iteration` after them
// (`BlastpReports::x_queries_before_of`) and outfmt 7 ends with `# BLAST processed R queries`
// (`write_round_epilogs`). No query of the multidb tests ends two lines with other counts (NCBI
// BLAST+ 2.17.0 probes of 6 queries, 2 to 8 rounds), so the rounds of each format's run alone are
// this test's own (`ALONE`). Without the shift, every format counted the first line's rounds.
#[test]
fn a_line_apart_keeps_its_formats_round_counts_to_the_runs_end() {
    use crate::api::local_blast::{FormatOutput, FormatRefusal, OutputSink};
    const OUTFMTS: [&str; 3] = ["8", "7", "7 qseqid sseqid evalue"];
    // The rounds of each format's run alone, by query: outfmt 8's are the first line's. Query 1:
    // after round 1 outfmt 7 and the table read another PSSM, one line apart, and go on one round
    // longer. Query 2: after round 2 each reads a PSSM of its own, a line apart each, one two
    // rounds shorter than the first line, the other one round longer.
    const ALONE: [[usize; 2]; 3] = [[2, 5], [3, 3], [3, 6]];
    let alone_before = |query: usize| ALONE.map(|rounds| rounds[..query].iter().sum::<usize>());
    let args = match crate::cli::try_parse_from(["losat", "psiblast", "-db", "d"])
        .expect("argv")
        .command
    {
        crate::cli::Commands::Psiblast(args) => args.into_blastp_args().unwrap().resolve().unwrap(),
        command => panic!("not psiblast: {command:?}"),
    };
    // The rounds that each format's reports count before a round of the run's count `calls`
    // (BLAST XML's `Iteration` numbers follow them).
    let before = |calls: usize, apart: &[isize]| {
        [0, 1, 2].map(|format| {
            BlastpReports {
                x_queries_before: calls,
                x_queries_apart: apart,
                ..BlastpReports::prelim_only(false)
            }
            .x_queries_before_of(format)
        })
    };
    let mut sinks: [Vec<u8>; 3] = Default::default();
    let mut diagnostics: Vec<u8> = Vec::new();
    {
        let [eight, seven, table] = &mut sinks;
        let formats = [eight, seven, table]
            .into_iter()
            .zip(OUTFMTS)
            .map(|(sink, outfmt)| FormatOutput {
                outfmt: outfmt.as_bytes(),
                sink: OutputSink::Writer(sink),
                refusal: FormatRefusal::FailsCall,
            })
            .collect();
        let mut outputs = ReportOutputs {
            formats,
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
            other_outfmts: &[],
            html_posts: None,
        };
        let mut apart: Vec<isize> = Vec::new();
        // Query 1: the first line ends after its 2 rounds, the line of outfmt 7 and the table
        // after 3.
        let first = ALONE[0][0];
        let count = end_line_apart(&mut outputs, &mut apart, (first, &[1, 2], ALONE[1][0]));
        assert_eq!(apart, [0, 1, 1]);
        assert_eq!(before(count, &apart), alone_before(1), "query 2's round 1");
        // Query 2's line of outfmt 7 starts from round 2 (the run's count 4), the round after
        // which its PSSM is its own.
        assert_eq!(
            before(count + 2, &apart)[1],
            ALONE[1][0] + 2,
            "query 2's round 3"
        );
        let first = count + ALONE[0][1];
        end_line_apart(&mut outputs, &mut apart, (first, &[1], count + ALONE[1][1]));
        assert_eq!(apart, [0, -1, 1], "the table's line has not ended");
        let count = end_line_apart(&mut outputs, &mut apart, (first, &[2], count + ALONE[2][1]));
        assert_eq!(apart, [0, -1, 2]);
        assert_eq!(before(count, &apart), alone_before(2), "the run's end");
        let held = crate::report::db_subject::HeldCarry::default();
        let ends = RoundEnds {
            rounds: count,
            result_sets: count,
            apart: &apart,
            xml2_carries: &crate::algorithm::blastp::held_report::HeldCarries::default(),
            held: &held,
            domain_held: &held,
            xml_fails_at_end: false,
        };
        write_round_epilogs(
            &args,
            BlastpSubjectSource::Fasta(SubjectSet::none().subjects()),
            "",
            &mut outputs,
            &ends,
        )
        .expect("the epilogs");
    }
    let [rounds_eight, rounds_seven, rounds_table] = alone_before(2);
    assert_eq!((rounds_eight, rounds_seven, rounds_table), (7, 6, 9));
    let processed = |rounds: usize| format!("# BLAST processed {rounds} queries\n").into_bytes();
    assert_eq!(
        sinks,
        [Vec::new(), processed(rounds_seven), processed(rounds_table)],
        "outfmt 8 writes no epilog; outfmt 7 and the table count their runs' rounds alone"
    );
    assert!(diagnostics.is_empty());
}

/// `LineEnd::end` of a line apart of outfmt 16 and 6 (the first line's format outfmt 8), which ends
/// one round after the first line, where the first line holds the held report `first_held` of the
/// XML2 and JSON documents and the line apart `line_held` (`LineEnd::of`); outfmt 16 fails alone
/// where `fails_alone`, else fails the call. Returns `end`'s result (as text), which formats are
/// refused after it, each format's rounds apart, and whether the run goes on with the first line's
/// held report.
fn end_xml2_line_apart(
    fails_alone: bool,
    first_held: bool,
    line_held: bool,
) -> (Result<[usize; 3], String>, Vec<bool>, Vec<isize>, bool) {
    use crate::algorithm::blastp::held_report::{HeldCarries, HeldOf};
    use crate::api::local_blast::{FormatOutput, FormatRefusal, OutputSink};
    use crate::report::db_subject::{HeldCarry, HeldHit};
    let held = |holds: bool| HeldCarry {
        hits: match holds {
            true => vec![HeldHit {
                subject: None,
                ordinal: 0,
                written: None,
            }],
            false => Vec::new(),
        },
        ..HeldCarry::default()
    };
    let carries = HeldCarries::default();
    carries.put_held_hits(HeldOf::Db, held(first_held));
    let mut diagnostics: Vec<u8> = Vec::new();
    let formats = ["8", "16", "6"]
        .into_iter()
        .map(|outfmt| FormatOutput {
            outfmt: outfmt.as_bytes(),
            sink: OutputSink::Stdout,
            refusal: match (outfmt, fails_alone) {
                ("16", true) => FormatRefusal::FailsAlone,
                _ => FormatRefusal::FailsCall,
            },
        })
        .collect();
    let mut outputs = ReportOutputs {
        formats,
        diagnostics: &mut diagnostics,
        later_warnings: None,
        hits: None,
        observer: None,
        other_outfmts: &[],
        html_posts: None,
    };
    let mut apart: Vec<isize> = Vec::new();
    let first_end = LineEnd::of(&carries, [2; 3], [held(line_held), held(false)]);
    let ended = first_end
        .end(&mut outputs, &carries, &[0], [3; 3], &mut apart)
        .map_err(|error| format!("{error:#}"));
    let refused = (outputs.formats.iter())
        .map(|output| output.refusal.refused())
        .collect();
    let goes_on_with_first =
        carries.take_held_hits(HeldOf::Db).hits.len() == usize::from(first_held);
    (ended, refused, apart, goes_on_with_first)
}

// The first line of a query's rounds goes on with format 2 (outfmt 0) after format 0 (outfmt 6)
// failed alone in a later round of it, while a line apart writes format 1 (outfmt 11): format 2's
// own lines, its reports' and its PSSM's, go to the diagnostics, and its receiver holds them noted
// as copies (`LaterPosts::copied`), as where no line apart stands before it; so a caller that takes
// the copies of every format off the diagnostics has the search's posts left (review of PR #2426:
// LOSAT Web's stream 3 had format 2's lines twice while the caller read the receivers up to the
// first written format's, format 1's, as copies).
#[test]
fn the_first_lines_format_after_one_of_a_line_apart_notes_what_the_diagnostics_hold() {
    use crate::api::local_blast::{FormatOutput, FormatRefusal, LaterPosts, OutputSink};
    use std::io::Write as _;
    // Whether the first line runs with format 1 on a line apart, whether the caller has
    // receivers; the diagnostics, format 2's receiver, what it notes as copies.
    let written = |apart: bool, receives: bool| {
        let mut diagnostics: Vec<u8> = Vec::new();
        let mut later = vec![LaterPosts::default(); 3];
        let failed = || FormatRefusal::Refused(anyhow::anyhow!("failed alone"));
        let refusals = match apart {
            true => [
                failed(),
                FormatRefusal::FailsAlone,
                FormatRefusal::FailsAlone,
            ],
            false => [failed(), failed(), FormatRefusal::FailsAlone],
        };
        let formats = [&b"6"[..], b"11", b"0"]
            .into_iter()
            .zip(refusals)
            .map(|(outfmt, refusal)| FormatOutput {
                outfmt,
                sink: OutputSink::Stdout,
                refusal,
            })
            .collect();
        let mut outputs = ReportOutputs {
            formats,
            diagnostics: &mut diagnostics,
            later_warnings: receives.then_some(&mut later[..]),
            hits: None,
            observer: None,
            other_outfmts: &[],
            html_posts: None,
        };
        let masked: &[usize] = if apart { &[1] } else { &[] };
        let mask = LineMask::apply(&mut outputs, masked, false);
        let first = outputs.lead();
        assert_eq!(first, Some(2));
        let later_search = outputs.later_search();
        assert!(!later_search);
        let shared_posts = std::cell::Cell::new(true);
        let (mut stderr, ..) = outputs.formats[2]
            .later_receivers(&mut outputs.later_warnings, 2, later_search, true)
            .stderr(
                &mut *outputs.diagnostics,
                (false, None),
                &shared_posts,
                None,
            );
        stderr.write_all(b"search\n").unwrap();
        shared_posts.set(false);
        stderr.write_all(b"report\n").unwrap();
        mask.restore(&mut outputs);
        assert!(!outputs.later_search());
        let messages = [&b"no\n"[..], b"no\n", b"pssm\n"].map(<[u8]>::to_vec);
        write_pssm_messages(&mut outputs, masked, true, &messages).unwrap();
        drop(outputs);
        assert!(later[..2].iter().all(|posts| posts.own.is_empty()));
        let text = |bytes: Vec<u8>| String::from_utf8(bytes).unwrap();
        let copies = later[2].copies().collect::<Vec<_>>().concat();
        (text(diagnostics), text(later.remove(2).own), text(copies))
    };
    let of = |own: &str| {
        let all = "search\nreport\npssm\n".to_string();
        (all, own.to_string(), own.to_string())
    };
    let own = "report\npssm\n";
    assert_eq!(written(true, true), of(own), "after a line apart");
    assert_eq!(written(false, true), of(own), "the first written format");
    assert_eq!(written(true, false), of(""), "no receivers");
}

// A line apart of a query's rounds writes its lead's lines to its receiver alone, as the call's
// diagnostics are the first line's: the receiver notes none of them as a copy
// (`LaterPosts::copied`), and keeps the notes of the lines written before the line and after it
// (review of PR #2426, L1).
#[test]
fn a_line_aparts_lines_are_no_copies_of_the_diagnostics() {
    use crate::api::local_blast::{FormatOutput, FormatRefusal, LaterPosts, OutputSink};
    use std::io::Write as _;
    let mut diagnostics: Vec<u8> = Vec::new();
    let mut later = vec![LaterPosts::default(); 2];
    let formats = [&b"8"[..], b"6"].map(|outfmt| FormatOutput {
        outfmt,
        sink: OutputSink::Stdout,
        refusal: FormatRefusal::FailsAlone,
    });
    let mut outputs = ReportOutputs {
        formats: formats.into(),
        diagnostics: &mut diagnostics,
        later_warnings: Some(&mut later[..]),
        hits: None,
        observer: None,
        other_outfmts: &[],
        html_posts: None,
    };
    let report = |outputs: &mut ReportOutputs<'_>, line: &[u8]| {
        let lead = outputs.lead().expect("a written format");
        let later_search = outputs.later_search();
        let shared_posts = std::cell::Cell::new(false);
        let (mut stderr, ..) = outputs.formats[lead]
            .later_receivers(&mut outputs.later_warnings, lead, later_search, true)
            .stderr(
                &mut *outputs.diagnostics,
                (false, None),
                &shared_posts,
                None,
            );
        stderr.write_all(line).unwrap();
    };
    report(&mut outputs, b"round 1\n");
    // Each format's line apart of the other's, then the first line again.
    for (masked, line) in [([1], &b"apart 8\n"[..]), ([0], b"apart 6\n")] {
        let mask = LineMask::apply(&mut outputs, &masked, true);
        report(&mut outputs, line);
        mask.restore(&mut outputs);
    }
    report(&mut outputs, b"end\n");
    drop(outputs);
    assert_eq!(diagnostics, b"round 1\nend\n");
    assert_eq!(later[0].own, b"round 1\napart 8\nend\n");
    assert_eq!(later[0].copies().collect::<Vec<_>>().concat(), diagnostics);
    assert_eq!(later[1].own, b"apart 6\n");
    assert!(later[1].copied.is_empty());
}

// Line RG item X7-2h PR 2, lead item b2p (option B1); lead ruling of 2026-12-17 04:54 (known
// difference K-6, for v0.2.1): the run hands one held report of the XML2 and JSON documents from
// call to call (`HeldCarries::take_held_hits`), which the next call's walk loads, so an XML2 or
// JSON format of a line apart where either line holds a report fails as LOSAT's refusal, alone or
// the call's; the line's other formats keep their own counts, and the run goes on with the first
// line's held report. No Web search reaches it (the Web searches psiblast's outfmt 13 to 16 apart,
// `api::run`); this test pins the refusal.
#[test]
fn an_xml2_format_of_a_line_apart_where_a_line_holds_a_report_fails_as_losats_refusal() {
    const REFUSAL: &str = "LOSAT's PSIBLAST: this format's run searches the query's later rounds with another PSSM than the call's first format";
    // No line holds a report: outfmt 16 writes on with its line's counts.
    assert_eq!(
        end_xml2_line_apart(true, false, false),
        (Ok([2; 3]), vec![false; 3], vec![0, 1, 1], true)
    );
    // Either line holds one: outfmt 16 fails alone, outfmt 6 keeps its line's counts.
    for (first_held, line_held) in [(true, false), (false, true), (true, true)] {
        assert_eq!(
            end_xml2_line_apart(true, first_held, line_held),
            (Ok([2; 3]), vec![false, true, false], vec![0, 1, 1], true),
            "first line holds {first_held}, the line apart {line_held}"
        );
        let (ended, ..) = end_xml2_line_apart(false, first_held, line_held);
        let error = ended.expect_err("outfmt 16 fails the call");
        assert!(error.starts_with(REFUSAL), "{error}");
    }
}

/// The reads of the next PSSM of two included subjects without parsed Seq-ids (ranks 0 and 1 of
/// `prot_v4`) as `PssmMaking::archive_reads` makes them (the producer of
/// `RoundOutcome::archive_keys`), whose reads another sequence holds as `held` says (`None`: none).
fn pssm_archive_keys(
    held: Option<&super::super::database::PssmHeld>,
) -> Vec<crate::algorithm::blastp::blast_engine::archive_reads::ReadKeys> {
    use crate::algorithm::psiblast::pssm::{PssmAlignment, PssmAncillary, PssmSeqAligns};
    let args = match crate::cli::try_parse_from(["losat", "psiblast", "-db", "d"])
        .expect("argv")
        .command
    {
        crate::cli::Commands::Psiblast(args) => args.into_blastp_args().unwrap().resolve().unwrap(),
        command => panic!("not psiblast: {command:?}"),
    };
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/ids/prot_v4");
    let database = super::super::database::BlastpDatabase::open(
        path.to_str().expect("UTF-8 path"),
        &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
        "BLASTP",
    )
    .unwrap();
    let karlin = KarlinBlk {
        lambda: 0.267,
        k: 0.041,
        h: 0.14,
    };
    let next = NextPssm {
        aligns: PssmSeqAligns::of(
            [0u32, 1].iter().map(|&subject| PssmAlignment {
                subject,
                e_value: 1e-10,
                q_start: 0,
                s_start: 0,
                q_length: 3,
                ops: None,
            }),
            args.inclusion_ethresh,
        ),
        ancillary: PssmAncillary {
            ungapped: karlin,
            gapped: karlin,
            psi_ungapped: None,
            psi_gapped: None,
        },
        last: None,
    };
    let making = PssmMaking {
        files: None,
        next: None,
        shown_subjects: ShownSubjects::Records(&[]),
        listed_ordinals: None,
        parsed: &[],
        made: false,
    };
    let reads = super::super::database::PssmReads::default();
    let ordinals = [0u32, 1];
    let parsed = [None, None];
    let keys = SubjectKeys {
        listed_ordinals: Some((&ordinals, crate::seqdb::OidMap::unrestricted())),
        parsed: &parsed,
        records: &[],
        reads: &reads,
        held,
        found: FoundReads::Keys,
    };
    making.archive_reads(&args, &next, Some(&database), keys)
}

/// The archives (outfmt 11, at positions 1 to 3 of `[6, 11, 11, 11]`, each failing alone) that one
/// boundary stops (`archives_at_boundary`) with the call's `reads`, the PSSM's `keys`, the formats
/// of a PSSM apart (`apart`, none where empty) and `used`.
fn archives_stopped(
    reads: &mut crate::algorithm::blastp::blast_engine::archive_reads::ArchiveReads,
    keys: &[crate::algorithm::blastp::blast_engine::archive_reads::ReadKeys],
    apart: &[usize],
    used: bool,
) -> Vec<usize> {
    use crate::api::local_blast::{FormatOutput, FormatRefusal, OutputSink};
    let aparts: Vec<crate::algorithm::psiblast::rounds::ApartPssm> = (!apart.is_empty())
        .then(|| crate::algorithm::psiblast::rounds::ApartPssm {
            formats: apart.to_vec(),
            next: Err(anyhow::anyhow!("not read here")),
            next_warnings: Default::default(),
            last: None,
        })
        .into_iter()
        .collect();
    let mut sinks: [Vec<u8>; 4] = Default::default();
    let mut diagnostics: Vec<u8> = Vec::new();
    let formats = (sinks.iter_mut().zip(["6", "11", "11", "11"]))
        .map(|(sink, outfmt)| FormatOutput {
            outfmt: outfmt.as_bytes(),
            sink: OutputSink::Writer(sink),
            refusal: FormatRefusal::FailsAlone,
        })
        .collect();
    let mut outputs = ReportOutputs {
        formats,
        diagnostics: &mut diagnostics,
        later_warnings: None,
        hits: None,
        observer: None,
        other_outfmts: &[],
        html_posts: None,
    };
    archives_at_boundary(reads, keys, &aparts, used, &mut outputs)
        .expect("the archives fail alone");
    (0..4)
        .filter(|&at| outputs.formats[at].refusal.refused())
        .collect()
}

// An archive that shares psiblast's rounds stops at the first boundary whose PSSM its own run may
// not make (`archives_at_boundary`): every archive where the lead walk's read gave another
// sequence's letters, and one whose own run reads other letters than the lead walk (a PSSM apart,
// `RoundOutcome::apart`), whatever the lead walk's reads say: the messages and the files that
// follow are the lead PSSM's.
#[test]
fn an_archive_stops_where_its_own_run_makes_another_pssm() {
    use crate::algorithm::blastp::blast_engine::archive_reads::ArchiveReads;
    let rank_1 = super::super::database::PssmHeld::from([((0, 1), None)]);
    let own = pssm_archive_keys(None);
    let held = pssm_archive_keys(Some(&rank_1));
    assert!(own.iter().all(|read| !read.held));
    assert!(held[1].held && !held[0].held);
    let none = Vec::<usize>::new();
    // Outfmt 11 at 2 leaves, and outfmt 6 with it, which goes on; the others stay, at the next
    // boundary too.
    let mut reads = ArchiveReads::new();
    assert_eq!(archives_stopped(&mut reads, &own, &[0, 2], true), [2]);
    assert_eq!(archives_stopped(&mut reads, &own, &[], true), none);
    // The lead walk's read is of another sequence: all of them, then and later.
    assert_eq!(archives_stopped(&mut reads, &held, &[], true), [1, 2, 3]);
    assert_eq!(archives_stopped(&mut reads, &own, &[], true), [1, 2, 3]);
    // The last round, whose PSSM is not saved: none, but the reads count at the next query's
    // boundaries.
    let mut reads = ArchiveReads::new();
    assert_eq!(archives_stopped(&mut reads, &held, &[2], false), none);
    assert_eq!(archives_stopped(&mut reads, &own, &[], true), [1, 2, 3]);
}

// Deltablast's round 1 of a `-subject` set holds one result for each query and subject from its
// prefetch to its report (`search_delta_batch`: `prefetched`; the search's one `held` entry is
// one for each query), so the size of a result is the run's memory by pairs (20 queries x 23,879
// records = 477,580 pairs; NCBI's whole run takes 412 MiB, under 900 bytes a pair): what is the
// query's is held once (`CallShared`, `DeltaQuery`, `PsiRoundShared`, `ReportLabels`), and what
// only a database's or a PHI-BLAST call has, or most results have none of, is boxed or held
// only where it is not empty (`Sparse`, `HitLists`). The three parts of a result together stay
// under 700 bytes.
#[test]
fn a_subject_result_holds_no_more_than_what_is_its_own() {
    use super::super::{CallPrefetch, SearchedCall};
    use std::mem::size_of;
    let (searched, io, call, done) = (
        size_of::<SearchedCall<'_>>(),
        size_of::<PsiRoundIo>(),
        size_of::<DeltaCall<'_>>(),
        size_of::<CallPrefetch<'_>>(),
    );
    assert!(searched <= 144, "SearchedCall {searched}");
    assert!(io <= 96, "PsiRoundIo {io}");
    assert!(call <= 120, "DeltaCall {call}");
    assert!(done <= 456, "CallPrefetch {done}");
    assert!(searched + call + done <= 700, "{}", searched + call + done);
}

// A result of a split `-subject` set with no HSP list holds the search's empty hit lists, not
// its own (`HitLists`); one with a list, or whose list is not `BlastpHitList::new`'s, holds its own.
#[test]
fn a_result_without_hits_shares_the_searchs_empty_lists() {
    use super::super::HitLists;
    let empty: Arc<[Option<BlastpHitList>]> = Arc::from(vec![Some(BlastpHitList::new(500)), None]);
    let same = || vec![Some(BlastpHitList::new(500)), None];
    let shared = HitLists::of(same(), Some(&empty));
    assert!(matches!(&shared, HitLists::Empty(lists) if Arc::ptr_eq(lists, &empty)));
    assert_eq!(shared.len(), 2);
    let mut other = same();
    other[0].as_mut().expect("a list").num_hits = 1;
    assert!(matches!(
        HitLists::of(other, Some(&empty)),
        HitLists::Own(_)
    ));
    let mut sized = same();
    sized[0] = Some(BlastpHitList::new(250));
    assert!(matches!(
        HitLists::of(sized, Some(&empty)),
        HitLists::Own(_)
    ));
    assert!(matches!(HitLists::of(same(), None), HitLists::Own(_)));
    assert!(matches!(
        HitLists::of(vec![Some(BlastpHitList::new(500))], Some(&empty)),
        HitLists::Own(_)
    ));
    let mut edited = HitLists::of(same(), Some(&empty));
    edited.make_mut()[1] = Some(BlastpHitList::new(1));
    assert!(matches!(edited, HitLists::Own(_)));
    assert!(empty[1].is_none(), "the shared set is not edited");
}
