use super::*;
use crate::report::shown_bioseq::ShownBioseq;

/// Two holders' records of `tests/db_search/ids/prot_v4` (oids 0 and 1), as the checks keep them
/// for a subject (`database::ShownRecords`).
fn two_holders() -> (ShownBioseq, ShownBioseq) {
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/ids/prot_v4");
    let db =
        crate::seqdb::SeqDb::open(base.to_str().unwrap(), crate::seqdb::SeqType::Protein).unwrap();
    let shown = |oid| ShownBioseq {
        record: Arc::new(
            crate::report::db_subject::ParsedSubject::new(db.defline_set(oid).unwrap()).unwrap(),
        ),
        source: crate::seqdb::DbSequence::of_unrestricted(oid),
    };
    let (a, b) = (shown(0), shown(1));
    assert_ne!(a, b);
    (a, b)
}

// Line RG item X7-2h, lead answer L14 (design 2.2 (d), 2.4): the throw answers of a call share a
// record set where their formats' records are equal and their walks give each scope of the scoped
// records the same reports, which the recount of the holders' letters reads; an answer none of
// whose formats is written takes the first set; a call of one answer has one set, its first
// answer's (today's single walk).
#[test]
fn throw_answers_share_a_record_set_where_their_records_and_scope_reports_agree() {
    let (a, b) = two_holders();
    let none: Vec<(usize, Vec<u32>, ShownBioseq)> = Vec::new();
    let call_a = vec![(3, a.clone())];
    let call_b = vec![(3, b)];
    let scoped_a = vec![(3, vec![2], a)];
    let reports = |scope: u32| scope as usize..scope as usize + 1;
    let fewer = |scope: u32| match scope {
        2 => 2..2,
        _ => scope as usize..scope as usize + 1,
    };
    let sets = |answers: &[(RecordsOf<'_>, &dyn Fn(u32) -> Range<usize>)],
                first: usize,
                stays: &dyn Fn(usize) -> bool| {
        record_sets_of((answers.len(), first), stays, |reader, answer| {
            same_record_set(answers[reader], answers[answer])
        })
    };
    let all = |_: usize| true;

    // xh [6,15]: outfmt 6 (WritesHit) loads the rest of a query's subjects after a throw and
    // writes holder `a` for subject 3 in every scope; outfmt 15 (EndsReport) skips them and
    // writes it in scope 2 only: two sets, each read by its own answer.
    let xh = [
        (
            (call_a.as_slice(), none.as_slice()),
            &reports as &dyn Fn(u32) -> Range<usize>,
        ),
        ((&[][..], scoped_a.as_slice()), &reports),
    ];
    assert_eq!(sets(&xh, 0, &all), (vec![0, 1], vec![0, 1]));
    // Another holder's record for the same subject: two sets.
    let other = [
        (
            (call_a.as_slice(), none.as_slice()),
            &reports as &dyn Fn(u32) -> Range<usize>,
        ),
        ((call_b.as_slice(), none.as_slice()), &reports),
    ];
    assert_eq!(sets(&other, 0, &all), (vec![0, 1], vec![0, 1]));
    // Equal records and equal reports of their scopes: one set.
    let equal = [
        (
            (&[][..], scoped_a.as_slice()),
            &reports as &dyn Fn(u32) -> Range<usize>,
        ),
        ((&[][..], scoped_a.as_slice()), &reports),
    ];
    assert_eq!(sets(&equal, 0, &all), (vec![0, 0], vec![0]));
    // Equal records whose scope 2 the walks report apart: two sets (the recounts differ).
    let apart = [
        (
            (&[][..], scoped_a.as_slice()),
            &reports as &dyn Fn(u32) -> Range<usize>,
        ),
        ((&[][..], scoped_a.as_slice()), &fewer),
    ];
    assert_eq!(sets(&apart, 0, &all), (vec![0, 1], vec![0, 1]));
    // Equal call records only: the walks' reports of scopes that no record names do not split.
    let unscoped = [
        (
            (call_a.as_slice(), none.as_slice()),
            &reports as &dyn Fn(u32) -> Range<usize>,
        ),
        ((call_a.as_slice(), none.as_slice()), &fewer),
    ];
    assert_eq!(sets(&unscoped, 0, &all), (vec![0, 0], vec![0]));
    // An answer none of whose formats is written (answer 1) writes nothing: set 0; the answers
    // after it number the sets on.
    let refused = [
        (
            (call_a.as_slice(), none.as_slice()),
            &reports as &dyn Fn(u32) -> Range<usize>,
        ),
        ((&[][..], &[][..]), &reports),
        ((&[][..], scoped_a.as_slice()), &reports),
    ];
    assert_eq!(
        sets(&refused, 0, &|answer| answer != 1),
        (vec![0, 0, 1], vec![0, 2])
    );
    // No format of answer 0 is written: the first set is the first written answer's.
    assert_eq!(sets(&xh, 1, &|answer| answer != 0), (vec![0, 0], vec![1]));
    // One answer: one set, read by it, whatever its records.
    assert_eq!(
        record_sets_of((1, 0), all, |_, _| false),
        (vec![0], vec![0])
    );
}

// Review rv2011b H1 (decision KB-65-PERFMT): outfmt 5 of a call that keeps the run's scope apart
// from one batch's reads a record set of its own, in the run's scope, made after the answers' sets
// for each answer's set reader that such a format reads (one set per pair); every other format,
// and a call that keeps one scope, reads its answer's set.
#[test]
fn outfmt_5_of_a_split_call_reads_a_record_set_of_the_runs_scope() {
    use crate::blastinput::query_batch::QueryScopeSpan::{Batch, Run};
    // One answer, one set: outfmt 5 between two batch formats gets set 1, read by answer 0.
    let mut readers = vec![0];
    assert_eq!(
        format_record_sets((&[0], &mut readers), [(0, Batch), (0, Run), (0, Batch)]),
        (vec![0, 1, 0], vec![Batch, Run])
    );
    assert_eq!(readers, [0, 0]);
    // Two answers' sets (answers 0 and 2 share set 0): two outfmt 5 of set 0 share one run set,
    // the one of set 1 gets its own, read by set 1's reader.
    let mut readers = vec![0, 1];
    assert_eq!(
        format_record_sets(
            (&[0, 1, 0], &mut readers),
            [(0, Run), (1, Batch), (2, Run), (1, Run)]
        ),
        (vec![2, 1, 2, 3], vec![Batch, Batch, Run, Run])
    );
    assert_eq!(readers, [0, 1, 0, 1]);
    // A call that keeps one scope: the answers' sets alone.
    let mut readers = vec![0, 1];
    assert_eq!(
        format_record_sets((&[0, 1], &mut readers), [(1, Batch), (0, Batch)]),
        (vec![1, 0], vec![Batch, Batch])
    );
    assert_eq!(readers, [0, 1]);
}

// Line RG item X7-2h PR 2, lead item b2p (option B1, lead ruling (1) of 2026-12-17): the lead walk
// of a round's call, whose next PSSM the call's first line searches (`make_pssms`; the run's PSSM
// files and posts follow it), is the walk of the call's lowest-position format that still stays.
// A format that failed alone leads nothing, nor does a format of another line of the query's rounds
// (`psi_round::LineMask` refuses it for the line's calls). The formats' bytes do not show which
// walk leads (a walk whose reads differ from the lead's searches its later rounds apart either
// way), so the choice is pinned here.
#[test]
fn the_lead_walk_is_the_first_staying_formats() {
    use crate::api::local_blast::{FormatOutput, FormatRefusal, OutputSink};
    use crate::report::db_subject::{FormatAnswer, FormatAnswers, FormatThrow};
    let answer = |by_other| FormatAnswer {
        throw: FormatThrow::Unread,
        by_other,
    };
    // Formats 0 and 2 answer alike (answer 0), format 1 by the other batches (answer 1).
    let answers = FormatAnswers::of_formats([answer(false), answer(true), answer(false)]);
    assert_eq!(answers.answers().len(), 2);
    let lead = |refused: [bool; 3]| {
        let formats: Vec<FormatOutput<'_>> = refused
            .iter()
            .map(|&refused| FormatOutput {
                outfmt: b"6",
                sink: OutputSink::Stdout,
                refusal: match refused {
                    true => FormatRefusal::Refused(anyhow::anyhow!("failed alone")),
                    false => FormatRefusal::FailsAlone,
                },
            })
            .collect();
        PssmApart::lead(
            &answers,
            &crate::report::query_bioseq::HeldRefusals::of(&formats),
        )
    };
    assert_eq!(lead([false; 3]), FormatAnswers::FIRST);
    assert_eq!(
        lead([true, false, false]),
        1,
        "the first format failed alone: format 1's walk leads"
    );
    assert_eq!(
        lead([true, true, false]),
        FormatAnswers::FIRST,
        "format 2 answers as format 0"
    );
    assert_eq!(
        lead([true; 3]),
        FormatAnswers::FIRST,
        "no format stays: the call's first format's"
    );
}

// Line RG item X7-2h, review RV2H-1 A3, kept at the merge of PR 1 into PR 2 (ad-RG-XT-88's ruling
// on row L1 report_prep.rs:115): a format that failed alone reads nothing in the call's rules of
// what its reports do where a subject's load throws, of whether psiblast's XML2 and JSON reports
// hold (`held`; the held reads follow the first format's walk, `run_held_reads`) and of the
// titles they read (`live_outfmts`), as its run alone ended with its refusal; the read outfmts
// keep their positions for the call's throw answers (`read_outfmts_of`, `call_answers`).
#[test]
fn a_format_that_failed_alone_reads_nothing_in_the_calls_rules() {
    use crate::api::local_blast::FormatRefusal;
    use crate::blastinput::app::Program;
    use crate::report::archive::options::RequestKind;
    use crate::report::db_subject::{unchanged_by_load_throws_outfmts, FormatThrow};
    let outfmts: Vec<std::borrow::Cow<'_, [u8]>> = ["0", "15", "6 qseqid evalue bitscore"]
        .iter()
        .map(|outfmt| std::borrow::Cow::Borrowed(outfmt.as_bytes()))
        .collect();
    let mut refusals = [
        FormatRefusal::Refused(anyhow::anyhow!("outfmt 0 alone")),
        FormatRefusal::Refused(anyhow::anyhow!("outfmt 15 alone")),
        FormatRefusal::FailsAlone,
    ];
    let refusals = &mut refusals[..];
    let live: Vec<&[u8]> = live_outfmts(&outfmts, &refusals)
        .map(|outfmt| &outfmt[..])
        .collect();
    assert_eq!(live, [&b"6 qseqid evalue bitscore"[..]]);
    let unchanged = |outfmts: Vec<&[u8]>| {
        unchanged_by_load_throws_outfmts(outfmts, Program::Blastp, RequestKind::Psiblast)
    };
    // The table that loads no subject writes the same where every load throws, as its run alone;
    // the failed outfmt 0 would not.
    assert!(unchanged(live.clone()));
    assert!(!unchanged(
        outfmts.iter().map(|outfmt| &outfmt[..]).collect()
    ));
    // The failed outfmt 15 holds no report.
    assert!(!live.iter().any(FormatThrow::is_xml2));
    assert!(outfmts.iter().any(FormatThrow::is_xml2));
    // A live XML2 or JSON format after a failed one holds the call's reports.
    refusals[1] = FormatRefusal::FailsAlone;
    assert!(live_outfmts(&outfmts, &refusals).any(FormatThrow::is_xml2));
}

// Review RV-P2D, finding 3: the held reads (`ReportedPrefetch::held_reads`) are those of the call's
// first format, whose walk the held arrivals and the run-wide reads take (`FormatAnswers::FIRST`),
// where a format that the call has not refused holds a report (`held`, of `live_outfmts`): one
// format decides both. A first XML2 or JSON format that failed alone beside a live one stands for
// it (their walks differ only where a lookup throws); a first format of another kind makes none,
// whatever a later format holds; a call that holds no report makes none.
#[test]
fn the_held_reads_are_those_of_the_first_formats_walk() {
    let outfmts = |list: &[&'static str]| -> Vec<std::borrow::Cow<'static, [u8]>> {
        (list.iter())
            .map(|outfmt| std::borrow::Cow::Borrowed(outfmt.as_bytes()))
            .collect()
    };
    assert!(run_held_reads(true, &outfmts(&["16", "6"])));
    assert!(run_held_reads(true, &outfmts(&["15", "16"])));
    assert!(!run_held_reads(true, &outfmts(&["5", "16"])));
    assert!(!run_held_reads(true, &outfmts(&["6", "14"])));
    assert!(!run_held_reads(false, &outfmts(&["16", "6"])));
    assert!(!run_held_reads(true, &[]));
}

// Review rvM70 M1 (line RG-KB item X7-3 PR-D, merge of line RG-XT item X7-6): with outfmt 1 to 4
// of a `-subject` search, the models of the query-anchored section asked before the reports
// (`refuse_unreportable`: `HeldLetters::found_section_records`) and the section's writer
// (`HeldLetters::recounted`: `found_pairs`) read the same found records, those of the call's
// `CallFinds`: two `-subject` records (`>gi|123 s1`, `>ref|NP_000001.1| s2`) that NCBI's scope
// finds as the one query `>gi|123|ref|NP_000001.1| q` are that query's record in both places, so
// both share its row (`pairwise::section_hsps_of` by `record_bioseq_ids`,
// `pairwise_tests::subjects_found_as_one_query_share_its_row`). Before, the check read the
// database search's finds only (none here) and built a row per subject.
#[test]
fn the_check_and_the_writer_read_one_producers_subject_finds() {
    use crate::algorithm::blastp::hsp::{BlastpHsp, BlastpHspList};
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::report::archive::bioseq::SeqLocStrand;
    use crate::report::query_bioseq::{FoundShown, QueryRecordRef};
    let believed = |text: &str| {
        BelievedIds::new(
            crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
                .unwrap()
                .into_iter()
                .flatten()
                .collect(),
            SeqLocStrand::Unknown,
        )
    };
    let keys = |text: &str| {
        let mut keys = Vec::new();
        for id in &believed(text).ids {
            crate::seqid::defline_set::scope_keys(id, &mut keys);
        }
        crate::seqid::relation::ReportedKeys {
            own: keys,
            ..Default::default()
        }
    };
    let query = believed("gi|123|ref|NP_000001.1|");
    let record = |h: usize| {
        (h == 0).then_some(QueryRecordRef {
            believed: Some(&query),
            local_id: "",
            title: b"q",
            length: 3,
            letters: b"MKV",
            source: None,
        })
    };
    let subjects = [believed("gi|123"), believed("ref|NP_000001.1|")];
    let mut seen = FoundShown::default();
    for (s_idx, text) in ["gi|123", "ref|NP_000001.1|"].into_iter().enumerate() {
        seen.note(
            0,
            s_idx as u32,
            (&keys(text), &subjects[s_idx].ids[0]),
            0..usize::MAX,
            0..usize::MAX,
            record,
            true,
        )
        .unwrap();
    }
    let parsed = crate::report::db_subject::parsed_records(
        subjects
            .iter()
            .zip([&b"s1"[..], &b"s2"[..]])
            .map(|(ids, title)| (Some(ids), title)),
        false,
    );
    let list = |s_idx: u32, e_value: f64| {
        let mut hsp = BlastpHsp::from_hit(crate::common::Hit {
            identity: 100.0,
            length: 3,
            mismatch: 0,
            gapopen: 0,
            q_start: 1,
            q_end: 3,
            s_start: 1,
            s_end: 3,
            e_value,
            bit_score: 10.0,
            num_ident: 3,
            query_frame: 0,
            query_length: 0,
            q_idx: 0,
            s_idx,
            raw_score: 20,
            sort_query_offset: 0,
            sort_query_end: 0,
            sort_subject_offset: 0,
            sort_subject_end: 0,
            has_sort_offsets: false,
            gap_info: None,
            num_positives: 3,
        });
        hsp.e_value = e_value;
        BlastpHspList {
            oid: s_idx,
            query_index: 0,
            hsps: vec![hsp],
            best_evalue: e_value,
        }
    };
    let mut hit_list = BlastpHitList::new(100);
    hit_list.hsplist_array = vec![list(0, 1e-10), list(1, 1e-9)];
    hit_list.hsplist_count = 2;
    let hit_lists = vec![Some(hit_list)];
    // A `-subject` search: no database titles; the scope finds some reported subject.
    let finds = CallFinds::of(None, (seen.numbered_from(0), &parsed), true);
    assert!(matches!(finds, Some(CallFinds::Subjects(..))));
    assert!(CallFinds::of(None, (seen.numbered_from(0), &parsed), false).is_none());
    let found_at = |query: usize, rank: usize| finds?.found_at(query, rank);
    let check = HeldLetters::found_section_records(
        0,
        hit_lists[0].as_ref(),
        Some(&found_at as &dyn Fn(_, _) -> _),
        false,
    );
    let (_, writer, _) = HeldLetters::found_pairs(&hit_lists, &found_at, false);
    assert_eq!(check, writer);
    let pairs: Vec<(u32, u32)> = check.iter().map(|&(pair, _)| pair).collect();
    assert_eq!(pairs, [(0, 0), (0, 1)]);
    let ids: Vec<_> = check
        .iter()
        .map(|(_, record)| record.record_bioseq_ids().map(<[_]>::to_vec))
        .collect();
    assert!(ids[0].is_some());
    assert_eq!(ids[0], ids[1]);
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3289-3299
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:534-562
// Line PS, PS-DLTX-N3c: a round of psiblast's `-in_pssm` hands its held report on to the rounds'
// epilog in the scope that keeps the PSSM's query (`CallReads::dropped` false; its one report
// joins the report, so the carried `Hit`s are still held there). Of the `Hit`s that the rounds
// before handed on, the one whose Seq-align id is the query's (`gb|AB600001.1|`, not a local id,
// which a generated-id lookup of the batch would miss) is found by the epilog's own lookup
// (`epilog_found`), the other is not, and the batch's scope is never made. `kept_finds` is what
// `later_finds` returns where it gives `Some`: a kept scope must give these finds (a `kept_finds`
// that gives nothing for a kept scope fails the first assert), a dropped one must leave them to the
// later batch's scope (`None`). `later_finds`' own guard and its call of `kept_finds` are not
// reached by a unit test (a `ReportPrep` cannot be built in one). Where the call hands nothing on,
// where an arrival of the call made the carried `Hit`s' report before, or where no `Hit` is
// carried, nothing is looked up (`no_batch` would panic).
#[test]
fn a_kept_pssm_scope_finds_the_carried_hits_of_the_querys_id() {
    use crate::report::db_subject::{CallReads, HeldHit, HeldKey, ParsedSubject};
    let gb = |accession: &str| {
        crate::seqid::ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            version: Some(1),
            ..Default::default()
        })
    };
    let carried = |accession: &str| HeldHit {
        subject: Some(Arc::new(
            ParsedSubject::new(crate::seqid::DeflineSet {
                deflines: vec![crate::seqid::BlastDefline {
                    title: Some(b"t".to_vec()),
                    ids: vec![gb(accession)],
                    ..Default::default()
                }],
                utf8: false,
            })
            .unwrap(),
        )),
        ordinal: 0,
        written: None,
    };
    let blk = crate::core::psi::KarlinBlk {
        lambda: 0.3,
        k: 0.1,
        h: 0.4,
    };
    let pssm = crate::core::psi::PsiPssm {
        scores: vec![[0; crate::core::blast_util::BLASTAA_SIZE]; 3],
        gapped: blk,
        ungapped: blk,
        diagnostics: crate::core::psi::PsiDiagnostics::default(),
    };
    let mut psi = crate::algorithm::pssm_search::PsiSearch::from_engine(
        &pssm,
        FastaRecord::new("Query_1", b"q", b"MKV"),
        Vec::new(),
    );
    psi.query_ids = vec![gb("AB600001")];
    let round = CallReads {
        held: true,
        later: true,
        held_in: vec![carried("XX000001"), carried("AB600001")],
        joins: vec![true],
        ..CallReads::default()
    };
    let no_batch = || -> MakingScope<'static> { unreachable!("no batch scope is asked") };
    let nothing: Option<std::collections::HashSet<HeldKey>> = Some(Default::default());
    assert_eq!(
        kept_finds(&round, 1, Some(&psi), no_batch),
        Some(std::collections::HashSet::from([HeldKey::Carried(1)]))
    );
    let dropped = CallReads {
        dropped: true,
        ..round.clone()
    };
    assert_eq!(kept_finds(&dropped, 1, Some(&psi), no_batch), None);
    for call in [
        CallReads {
            later: false,
            ..round.clone()
        },
        CallReads {
            held: false,
            ..dropped.clone()
        },
        CallReads {
            joins: vec![false],
            ..round.clone()
        },
        CallReads {
            held_made_first: true,
            ..round.clone()
        },
        CallReads {
            held_in: Vec::new(),
            ..round.clone()
        },
    ] {
        assert_eq!(kept_finds(&call, 1, None, no_batch), nothing, "{call:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1766
// Line DBID item s7sort, review 2 note a: BLASTP's model joins two `-subject` records whose
// Seq-align ids match (`db_subject::records_joined_in_hit`) in one hit, as NCBI and
// the writer do: the ids alone decide (`db_subject::read_joins`), whether copies or not.
#[test]
fn the_pairwise_reads_join_matching_subject_records_in_one_hit() {
    use crate::algorithm::blastp::hsp::{BlastpHsp, BlastpHspList};
    let list = |oid: u32, e_value: f64| BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![BlastpHsp::from_hit(crate::common::Hit {
            identity: 100.0,
            length: 10,
            mismatch: 0,
            gapopen: 0,
            q_start: 1,
            q_end: 10,
            s_start: 1,
            s_end: 10,
            e_value,
            bit_score: 30.0,
            num_ident: 10,
            query_frame: 0,
            query_length: 0,
            q_idx: 0,
            s_idx: oid,
            raw_score: 60,
            sort_query_offset: 0,
            sort_query_end: 0,
            sort_subject_offset: 0,
            sort_subject_end: 0,
            has_sort_offsets: false,
            gap_info: None,
            num_positives: 10,
        })],
        best_evalue: e_value,
    };
    let mut hit_list = BlastpHitList::new(10);
    hit_list.update(list(0, 1e-10));
    hit_list.update(list(1, 1e-9));
    let reading = crate::report::pairwise::PairwiseReading {
        sort: crate::report::hit_sort::ReportSort::default(),
        joining_sorts: [None; 2],
        shown: crate::report::db_subject::Shown {
            descriptions: 500,
            alignments: 250,
        },
    };
    let reads = pairwise_read_order(
        &crate::report::db_subject::records_joined_in_hit(),
        &[Some(hit_list)],
        0,
        &EngineCounts::of_call(false),
        reading,
        None,
    );
    assert_eq!(reads.hits, [vec![0, 1]]);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1025-1033
// Line DBID item s7v-mts: psiblast's cut to `-max_target_seqs` of the hit lists of `-subject`
// records read with `-parse_deflines` (`records_joined_cut`) counts a following record whose
// Seq-align id matches the one before it as the same subject, as NCBI BLAST+ 2.17.0 does (row
// `db.x7.s7.v.ps.u.mts1`: `emb||LOCUSZ` after `gb||LOCUSZ` at `-max_target_seqs 1`, both
// records' rows; line DBID item s7v, row `db.x7.s7.v.ps.mts1`: `gb|AAA00001.1|` after
// `gb|AAA00001|`); an unrelated record that follows is cut.
#[test]
fn psiblast_cut_counts_following_matching_subject_records_as_one() {
    use crate::algorithm::blastp::hsp::BlastpHspList;
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    // The records of `fasta` as `prefetch_call` gives them to `report_values` (`records_parsed`),
    // by subject index.
    let parsed_of = |fasta: &[u8]| {
        let config = ReaderConfig::subject("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        let records = read_all(&mut source, &mut |_| Ok(())).unwrap();
        crate::report::db_subject::parsed_records(
            records
                .iter()
                .map(|record| (record.believed(), record.title.as_slice())),
            false,
        )
    };
    // s_u.fa's two names (one name under two types), then an unrelated record.
    let parsed = parsed_of(b">gb||LOCUSZ X\nACDE\n>emb||LOCUSZ Y\nACDE\n>lcl|rnd Z\nACDE\n");
    assert_eq!(parsed.len(), 3);
    // A query's hit list of the subjects `oids`, in that order.
    let hit_list = |oids: &[u32]| {
        let mut list = BlastpHitList::new(oids.len().max(1));
        list.hsplist_array = (oids.iter())
            .map(|&oid| BlastpHspList {
                oid,
                query_index: 0,
                hsps: Vec::new(),
                best_evalue: 0.0,
            })
            .collect();
        list.hsplist_count = oids.len();
        Some(list)
    };
    // Both records of the name at -max_target_seqs 1, in either order; the unrelated record after
    // them is cut, and kept at -max_target_seqs 2.
    assert_eq!(records_joined_cut(&[hit_list(&[0, 1, 2])], &parsed, 1), [2]);
    assert_eq!(records_joined_cut(&[hit_list(&[1, 0, 2])], &parsed, 1), [2]);
    assert_eq!(records_joined_cut(&[hit_list(&[0, 1, 2])], &parsed, 2), [3]);
    // The records apart: the second subject is another sequence.
    assert_eq!(records_joined_cut(&[hit_list(&[0, 2, 1])], &parsed, 1), [1]);
    // A list within the cut, and a query without hits, keep the cut itself.
    assert_eq!(
        records_joined_cut(&[hit_list(&[2]), None], &parsed, 1),
        [1, 1]
    );
    // Records without parsed ids are never joined.
    assert_eq!(
        records_joined_cut(&[hit_list(&[0, 1])], &[None, None], 1),
        [1]
    );
    // One accession without and with a version (v_s1.fa's ids), then an unrelated record: one
    // subject too, whose two records NCBI keeps at -max_target_seqs 1.
    let parsed = parsed_of(b">gb|AAA00001| A\nACDE\n>gb|AAA00001.1| B\nACDE\n>lcl|rnd C\nACDE\n");
    assert_eq!(parsed.len(), 3);
    assert_eq!(records_joined_cut(&[hit_list(&[0, 1, 2])], &parsed, 1), [2]);
    assert_eq!(records_joined_cut(&[hit_list(&[0, 2, 1])], &parsed, 1), [1]);
}

// Line RG-XT item X7-2h-U12 (K-B): the end of a call's reports where LOSAT refused a read of a later
// batch's titles (`held_title_end`): the stop of a batch's prefetch before the refused batch comes
// first; one at that batch or after it is never reached (the refusal, or the run's end before it,
// comes first), and the reports end at the refused batch.
#[test]
fn the_reports_end_at_the_first_of_a_prefetch_stop_and_a_refused_batch() {
    // No refusal: the stop's batch, else every list.
    assert_eq!(held_title_end(None, Some(2..3), 5), (Some(2..3), 2));
    assert_eq!(held_title_end(None, None, 5), (None, 5));
    // A stop before the refused batch.
    assert_eq!(held_title_end(Some(3), Some(1..2), 5), (Some(1..2), 1));
    // A stop at the refused batch or after it: dropped.
    assert_eq!(held_title_end(Some(3), Some(3..4), 5), (None, 3));
    assert_eq!(held_title_end(Some(3), Some(4..5), 5), (None, 3));
    assert_eq!(held_title_end(Some(3), None, 5), (None, 3));
    // Never past the lists.
    assert_eq!(held_title_end(Some(7), None, 5), (None, 5));
}

// Line RG-XT item X7-2h-U12, review RVU12E N16: the throw answers' records and what the run reads
// of each rank share one vector (`AnswerRecords`), which a call of one answer whose check made no
// reads does not make (the default path, whose prefetch is then the size it is without the reads);
// with one answer the records stay the call's where its check made reads, and with several each
// answer has its own records and reads, an answer that gives the call no records keeping no reads.
#[test]
fn the_answers_records_and_reads_are_made_only_where_a_check_made_reads_or_answers_differ() {
    let (a, b) = two_holders();
    let records = |holder: &ShownBioseq| database::ShownRecords {
        call: vec![(3, holder.clone())],
        scoped: Vec::new(),
    };
    let made = [RankReads::Never, RankReads::Loaded];
    let call_of =
        |kept: &AnswerRecords, answer| kept.records_of(answer).map(|r| r.map(|r| r.call.clone()));
    // One answer whose check made no reads: nothing.
    let mut one = AnswerRecords::default();
    one.keep(0, None, 1);
    one.walked(|_| true);
    assert!(one.0.is_empty());
    assert_eq!((call_of(&one, 0), one.reads_of(0)), (None, None));
    // One answer whose check made reads: its reads alone; its records are the call's.
    one.keep(0, Some(made.to_vec()), 1);
    one.walked(|_| true);
    assert_eq!((call_of(&one, 0), one.reads_of(0)), (None, Some(&made[..])));
    assert_eq!(one.first_with_records(), None);
    // ... dropped where the answer gives the call no records.
    one.walked(|_| false);
    assert_eq!(one.reads_of(0), None);
    // Two answers: each its own records; the reads of one that gives the call no records dropped.
    let mut two = AnswerRecords::default();
    two.keep(0, Some(made.to_vec()), 2);
    two.keep(1, Some(made.to_vec()), 2);
    let first = two.with_records(2, vec![(1, records(&b))]);
    assert_eq!(first.call, records(&b).call);
    assert_eq!(call_of(&two, 0), Some(None));
    assert_eq!(call_of(&two, 1), Some(Some(records(&b).call)));
    assert_eq!(two.first_with_records(), Some(1));
    assert_eq!((two.reads_of(0), two.reads_of(1)), (None, Some(&made[..])));
    // Two answers whose checks made no reads: their records, no reads.
    let mut apart = AnswerRecords::default();
    let first = apart.with_records(2, vec![(0, records(&a)), (1, records(&b))]);
    assert_eq!(first.call, records(&a).call);
    assert_eq!(call_of(&apart, 1), Some(Some(records(&b).call)));
    assert_eq!(
        (apart.first_with_records(), apart.reads_of(0)),
        (Some(0), None)
    );
}

// A call whose walks are all empty holds none of them (`Walks::Resting`), and reads them as the
// empty walk, each answer's.
#[test]
fn resting_walks_hold_no_heap_piece() {
    let walks = Walks::of(vec![Default::default(), Default::default()]);
    assert!(matches!(walks, Walks::Resting(2)));
    assert_eq!(walks.iter().count(), 2);
    assert!(walks.of_answer(1).is_resting());
}

// Lists whose entries are all the resting value are held as their length (`Blanks`) and read back
// as they were; any other entry holds the list.
#[test]
fn blank_lists_hold_their_length_only() {
    let blank = Blanks::of(vec![Vec::<u8>::new(); 3]);
    assert!(matches!(blank, Blanks::Blank(3)));
    assert_eq!(blank.into_vec(), vec![Vec::<u8>::new(); 3]);
    let held = Blanks::of(vec![0usize, 2, 0]);
    assert!(matches!(held, Blanks::Held(_)));
    assert_eq!(held.into_vec(), vec![0, 2, 0]);
    assert!(matches!(Blanks::<usize>::of(Vec::new()), Blanks::Blank(0)));
}

// A call of one throw answer holds it in place (`FormatAnswers`), whichever it is.
#[test]
fn one_throw_answer_is_held_in_place() {
    use crate::report::db_subject::{FormatAnswer, FormatAnswers, FormatThrow};
    let one = FormatAnswers::one(FormatThrow::Unread);
    assert_eq!(one.answers().len(), 1);
    assert_eq!(one.answer_of(5), FormatAnswers::FIRST);
    assert_eq!(one.run_throw(), FormatThrow::Unread);
    assert_eq!(
        one,
        FormatAnswers::of_formats([FormatAnswer::from(FormatThrow::Unread)])
    );
}
