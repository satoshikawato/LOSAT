use super::*;
use crate::report::shown_bioseq::ShownBioseq;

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
            q_start: 1,
            q_end: 3,
            s_start: 1,
            s_end: 3,
            e_value,
            bit_score: 10.0,
            num_ident: 3,
            s_idx,
            raw_score: 20,
            num_positives: 3,
            ..crate::common::Hit::blank()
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
            q_start: 1,
            q_end: 10,
            s_start: 1,
            s_end: 10,
            e_value,
            bit_score: 30.0,
            num_ident: 10,
            s_idx: oid,
            raw_score: 60,
            num_positives: 10,
            ..crate::common::Hit::blank()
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
    // psiblast and deltablast show each record as its own sequence: each is a target.
    let own = crate::report::db_subject::own_records(parsed);
    for (cut, kept) in [(1, 1), (2, 2), (3, 3)] {
        let counted = records_joined_cut(&[hit_list(&[0, 1, 2])], &own, cut);
        assert_eq!(counted, [kept]);
    }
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
