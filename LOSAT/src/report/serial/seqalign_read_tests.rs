//! The reader of the Seq-aligns of the tabular formats (`seqalign_read`): the ungapped split,
//! the scores, the Dense-seg of a pair and its ranges.

use super::*;
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_types::table::named;
use crate::report::serial::asn_types::{read_document, Value};

fn value(text: &str) -> Value {
    let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    value.unwrap_or_else(|error| panic!("{text}: {error:?}"))
}

const DENSEG: &str = "Seq-align ::= { type partial, dim 2, score { { id str \"score\", value int 61 }, \
    { id str \"e_value\", value real { 15, 10, -20 } }, { id str \"bit_score\", value real { 1105, 10, -1 } }, \
    { id str \"num_ident\", value int 30 } }, segs denseg { dim 2, numseg 3, ids { local str \"q1\", \
    local str \"s1\" }, starts { 0, 15, 5, -1, 7, 10 }, lens { 5, 2, 3 }, strands { plus, minus, plus, minus, \
    plus, minus } } }";

const DENDIAG: &str = "Seq-align ::= { type diags, dim 2, segs dendiag { { dim 2, ids { local str \"q1\", \
    local str \"s1\" }, starts { 0, 4 }, len 3, scores { { id str \"score\", value int 9 } } }, { dim 2, ids { \
    local str \"q1\", local str \"s1\" }, starts { 10, 20 }, len 4, scores { { id str \"score\", value int 11 } } } } }";

#[test]
fn an_ungapped_search_splits_a_seq_align_of_several_diags() {
    let align = value(DENDIAG);
    let set = [V::new(named::SEQ_ALIGN, &align)];
    assert_eq!(read_set(&set, false).len(), 1);
    let split = read_set(&set, true);
    assert_eq!(split.len(), 2);
    assert_eq!(split[1].scores().unwrap().score, 11);
    let one = value(DENSEG);
    assert_eq!(read_set(&[V::new(named::SEQ_ALIGN, &one)], true).len(), 1);
}

#[test]
fn the_scores_and_the_dense_seg_are_read() {
    let align = value(DENSEG);
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let scores = read[0].scores().unwrap();
    assert_eq!((scores.score, scores.num_ident), (61, 30));
    assert_eq!(read[0].named_int("num_ident").unwrap(), Some(30));
    let ds = read[0].dense_seg(false).unwrap();
    assert_eq!(ds.lens, vec![5, 2, 3]);
    assert_eq!(ds.strands, [Strand::Plus, Strand::Minus]);
    assert!(!ds.first_minus);
    // Each row's extent, gaps skipped; the minus strand's from its last segment.
    assert_eq!(read[0].seq_range(&ds, 0), (0, 9));
    assert_eq!(read[0].seq_range(&ds, 1), (10, 19));
}

/// A Std-seg Seq-align of the segments `segs` (each `{ dim 2, loc { ... } }`).
fn std_align(segs: &str) -> Value {
    value(&format!(
        "Seq-align ::= {{ type partial, dim 2, segs std {{ {segs} }} }}"
    ))
}

#[test]
fn a_std_seg_becomes_a_dense_seg_with_the_widths_of_its_rows() {
    // BLASTX: the query's 9 letters on the subject's 3 residues, a gap of the subject, then 6
    // letters on 2 residues.
    let align = std_align(
        "{ dim 2, loc { int { from 0, to 8, strand plus, id local str \"q1\" }, int { from 0, \
         to 2, id local str \"s1\" } } }, { dim 2, loc { int { from 9, to 11, strand plus, id \
         local str \"q1\" }, empty local str \"s1\" } }, { dim 2, loc { int { from 12, to 17, \
         strand plus, id local str \"q1\" }, int { from 3, to 4, id local str \"s1\" } } }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let ds = read[0].dense_seg(false).unwrap();
    assert_eq!(ds.widths, [3, 1]);
    // The gap's segment takes its length from its query row, a row of width 3.
    assert_eq!(ds.lens, vec![3, 1, 2]);
    assert_eq!(ds.starts, vec![0, 0, 9, -1, 12, 3]);
    assert!(ds.translated && !ds.first_minus);
    // `GetSeqRange` of the Std-seg's own rows.
    assert_eq!(read[0].std_range(0).unwrap(), (0, 17));
    assert_eq!(read[0].std_range(1).unwrap(), (0, 4));
    assert_eq!(read[0].row_range(1).unwrap(), (0, 4));
}

/// The line of NCBI's exception that `stop` is, and its message.
fn thrown(stop: ReadStop) -> (u32, String) {
    match stop {
        ReadStop::Stop(Stop::Exception(exception)) => (
            exception.site().line,
            String::from_utf8_lossy(exception.get_msg()).into_owned(),
        ),
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_std_seg_that_ncbi_cannot_convert_throws_its_exception() {
    // Another Seq-id in a later segment's row.
    let ids = std_align(
        "{ dim 2, loc { int { from 0, to 8, id local str \"q1\" }, int { from 0, to 2, id local \
         str \"s1\" } } }, { dim 2, loc { int { from 9, to 11, id local str \"q2\" }, int { \
         from 3, to 3, id local str \"s1\" } } }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &ids)], false);
    let (line, message) = thrown(read[0].dense_seg(false).unwrap_err());
    assert_eq!(line, 861);
    assert!(message.starts_with("CreateDensegFromStdseg(): Seq-ids: lcl|q1 and lcl|q2 are not"));
    assert_eq!(
        thrown(read[0].std_range(0).unwrap_err()).1,
        "CSeq_align::GetSeqRange(): Row seqids not consistent. Cannot determine range."
    );
    // Rows whose lengths are neither equal nor in the ratio of a codon.
    let lengths = std_align(
        "{ dim 2, loc { int { from 0, to 8, id local str \"q1\" }, int { from 0, to 4, id local \
         str \"s1\" } } }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &lengths)], false);
    assert_eq!(thrown(read[0].dense_seg(false).unwrap_err()).0, 801);
    // Strands that change in a row.
    let strands = std_align(
        "{ dim 2, loc { int { from 0, to 8, strand plus, id local str \"q1\" }, int { from 0, \
         to 2, id local str \"s1\" } } }, { dim 2, loc { int { from 9, to 17, strand minus, id \
         local str \"q1\" }, int { from 3, to 5, id local str \"s1\" } } }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &strands)], false);
    assert_eq!(thrown(read[0].dense_seg(false).unwrap_err()).0, 827);
    // A row of no letters: `GetSeqRange` throws.
    let empty = std_align(
        "{ dim 2, loc { empty local str \"q1\", int { from 0, to 2, id local str \"s1\" } } }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &empty)], false);
    assert_eq!(
        thrown(read[0].std_range(0).unwrap_err()).1,
        "CSeq_align::GetSeqRange(): Row is empty"
    );
}

#[test]
fn a_gi_score_name_converts_as_ncbis_replace_and_int8() {
    assert_eq!(gi_of_name(b"gi:5"), Some(5));
    assert_eq!(gi_of_name(b"gi:+5"), Some(5));
    assert_eq!(gi_of_name(b"gi:-0012"), Some(-12));
    // Every `gi:` goes, also one that a removal makes.
    assert_eq!(gi_of_name(b"gi:1gi:2"), Some(12));
    assert_eq!(gi_of_name(b"gi:gi:7"), Some(7));
    assert_eq!(gi_of_name(b"gi:9223372036854775807"), Some(i64::MAX));
    assert_eq!(gi_of_name(b"gi:-9223372036854775808"), Some(i64::MIN));
    assert_eq!(gi_of_name(b"gi:9223372036854775808"), None);
    assert_eq!(gi_of_name(b"gi:"), None);
    assert_eq!(gi_of_name(b"gi: 5"), None);
    assert_eq!(gi_of_name(b"gi:-"), None);
    assert_eq!(gi_of_name(b"gi:+-5"), None);
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:644-681
// `CDense_seg::Reverse` flips each strand in place without reversing the strands vector, so the
// first segment's strands remain the pair flipped when `first_minus` is set.
#[test]
fn a_reversed_dense_seg_keeps_its_first_segments_strands_for_flipping() {
    let text =
        "Seq-align ::= { type partial, dim 2, segs denseg { dim 2, numseg 2, ids { local str \
        \"q1\", local str \"s1\" }, starts { 0, 100, 60, 160 }, lens { 60, 60 }, strands { minus, \
        plus, plus, minus } } }";
    let align = value(text);
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let ds = read[0].dense_seg(false).unwrap();
    assert!(ds.first_minus);
    assert_eq!(ds.strands, [Strand::Minus, Strand::Plus]);
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:294-314
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:882-912
#[test]
fn a_std_segs_strand_comes_from_its_first_segment() {
    let align = std_align(
        "{ dim 2, loc { int { from 0, to 8, strand minus, id local str \"q1\" }, int { from 0, \
         to 2, strand plus, id local str \"s1\" } } }, { dim 2, loc { int { from 9, to 11, \
         strand plus, id local str \"q1\" }, int { from 3, to 3, strand minus, id local str \
         \"s1\" } } }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    assert_eq!(read[0].std_strand(0).unwrap(), Strand::Minus);
    assert_eq!(read[0].std_strand(1).unwrap(), Strand::Plus);
    assert!(matches!(
        read[0].std_strand(2),
        Err(ReadStop::Unsupported(_))
    ));

    let empty = std_align(
        "{ dim 2, loc { empty local str \"q1\", pnt { point 0, id local str \"s1\" } } }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &empty)], false);
    assert_eq!(read[0].std_strand(0).unwrap(), Strand::Unknown);
    assert_eq!(read[0].std_strand(1).unwrap(), Strand::Unknown);

    let whole = std_align(
        "{ dim 2, loc { whole local str \"q1\", int { from 0, to 2, id local str \"s1\" } } }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &whole)], false);
    assert!(matches!(
        read[0].std_strand(0),
        Err(ReadStop::Unsupported(_))
    ));
}

/// Discontinuous segments of the Seq-aligns `aligns` (each `{ ... }`).
fn disc_align(aligns: &str) -> Value {
    value(&format!(
        "Seq-align ::= {{ type partial, dim 2, segs disc {{ {aligns} }} }}"
    ))
}

/// A Dense-seg Seq-align of one segment: query letters 30-33 on the minus strand over subject
/// letters 40-43.
const DENSEG_MINUS: &str =
    "{ type partial, dim 2, segs denseg { dim 2, numseg 1, ids { local str \"q1\", \
    local str \"s1\" }, starts { 30, 40 }, lens { 4 }, strands { minus, plus } } }";

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:233-240, 294-316
// Of discontinuous segments, `GetSeqRange` combines the sub-alignments' ranges (nested ones
// too; an empty set has the empty range), `GetSeqStrand` is the first sub-alignment's, and
// `GetDenseg()` throws NCBI's `CInvalidChoiceSelection`.
#[test]
fn discontinuous_segments_combine_their_ranges_and_take_the_first_strand() {
    let dense = &DENSEG["Seq-align ::= ".len()..];
    let nested = disc_align(&format!(
        "{dense}, {{ type partial, dim 2, segs disc {{ {DENSEG_MINUS} }} }}"
    ));
    let read = read_set(&[V::new(named::SEQ_ALIGN, &nested)], false);
    // DENSEG's query 0-9 and subject 10-19 with 30-33 and 40-43.
    assert_eq!(read[0].row_range(0).unwrap(), (0, 33));
    assert_eq!(read[0].row_range(1).unwrap(), (10, 43));
    assert_eq!(read[0].row_strand(0).unwrap(), Strand::Plus);
    assert_eq!(read[0].row_strand(1).unwrap(), Strand::Minus);
    assert!(matches!(
        read[0].dense_seg(false),
        Err(ReadStop::Stop(Stop::InvalidSelection {
            module: "NCBI-Seqalign",
            type_name: "Seq-align.segs",
            required: "denseg",
            current: "disc",
        }))
    ));
    // The first strand of a nested first sub-alignment.
    let first_nested = disc_align(&format!(
        "{{ type partial, dim 2, segs disc {{ {DENSEG_MINUS} }} }}, {dense}"
    ));
    let read = read_set(&[V::new(named::SEQ_ALIGN, &first_nested)], false);
    assert_eq!(read[0].row_strand(0).unwrap(), Strand::Minus);
    // An empty set: the empty range (from 4294967295 to 4294967294); its strand is `front()`
    // of an empty list, which NCBI does not decide. An empty nested set adds no letters.
    let empty = disc_align("");
    let read = read_set(&[V::new(named::SEQ_ALIGN, &empty)], false);
    assert_eq!(read[0].row_range(0).unwrap(), (u32::MAX, u32::MAX - 1));
    assert!(matches!(
        read[0].row_strand(0),
        Err(ReadStop::Stop(Stop::Undefined(_)))
    ));
    let empty_first = disc_align(&format!(
        "{{ type partial, dim 2, segs disc {{ }} }}, {DENSEG_MINUS}"
    ));
    let read = read_set(&[V::new(named::SEQ_ALIGN, &empty_first)], false);
    assert_eq!(read[0].row_range(1).unwrap(), (40, 43));
    assert!(matches!(
        read[0].row_strand(1),
        Err(ReadStop::Stop(Stop::Undefined(_)))
    ));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4361-4410
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4471-4500
// `hspNum` of `GetSeqAlignSetCalcParamsFromASN`: the last `seq_hspnum` of the Seq-align's own
// scores where one of them has a string id, else of its first segment's (the Dense-seg's, a
// Dense-diag's; none of discontinuous segments); a value of the other kind throws NCBI's
// `CInvalidChoiceSelection`, as each score that `s_GetBlastScore` reads does.
#[test]
fn the_description_table_s_hsp_number_reads_as_ncbis_scores_of_the_first_seq_align() {
    let hsp_num = |text: &str| {
        let align = value(text);
        read_set(&[V::new(named::SEQ_ALIGN, &align)], false)[0].table_hsp_num()
    };
    let with = |scores: &str| DENSEG.replacen("score { ", &format!("score {{ {scores}, "), 1);
    assert_eq!(hsp_num(DENSEG).unwrap(), 0);
    let two = "{ id str \"seq_hspnum\", value int 2 }, { id str \"seq_hspnum\", value int 3 }";
    assert_eq!(hsp_num(&with(two)).unwrap(), 3);
    let kind = |text: &str| match hsp_num(text) {
        Err(ReadStop::Stop(Stop::InvalidSelection {
            type_name: "Score.value",
            required,
            current,
            ..
        })) => (required, current),
        other => panic!("{other:?}"),
    };
    let real = "{ id str \"seq_hspnum\", value real { 1, 10, 0 } }";
    assert_eq!(kind(&with(real)), ("int", "real"));
    let evalue = "{ id str \"seq_evalue\", value int 1 }";
    assert_eq!(kind(&with(evalue)), ("real", "int"));
    // `seq_percent_identity` of either kind; a score without an id is NCBI's unset member.
    let identity = "{ id str \"seq_percent_identity\", value int 99 }";
    assert_eq!(hsp_num(&with(identity)).unwrap(), 0);
    assert!(matches!(
        hsp_num(&with("{ value int 1 }")),
        Err(ReadStop::Stop(Stop::Unassigned {
            type_name: "Score",
            member: "id"
        }))
    ));
    // Own scores without a string id: the Dense-seg's are read; with one, they are not.
    let segment = |own: &str| {
        format!(
            "Seq-align ::= {{ type partial, dim 2, score {{ {own} }}, segs denseg {{ dim 2, \
             numseg 1, ids {{ local str \"q1\", local str \"s1\" }}, starts {{ 0, 10 }}, \
             lens {{ 4 }}, scores {{ {{ id str \"seq_hspnum\", value int 4 }} }} }} }}"
        )
    };
    assert_eq!(hsp_num(&segment("{ id id 5, value int 1 }")).unwrap(), 4);
    assert_eq!(
        hsp_num(&segment("{ id str \"score\", value int 1 }")).unwrap(),
        0
    );
    // Discontinuous segments give theirs to no one.
    let inner = segment("{ id id 5, value int 1 }");
    let disc = disc_align(&inner["Seq-align ::= ".len()..]);
    assert_eq!(
        read_set(&[V::new(named::SEQ_ALIGN, &disc)], false)[0]
            .table_hsp_num()
            .unwrap(),
        0
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4471-4500
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:229-270
// The scores of a run's first Seq-align whose description table is checked later read the
// table's scores in the same pass (`table_checked_scores`): a `seq_` score of the other kind
// throws there as in `table_hsp_num`, in the own list and, where it has no score of a string id,
// in the first segment's; `scores` alone reads none of them.
#[test]
fn the_table_checked_scores_read_the_description_table_s_scores_too() {
    let read = |text: &str| {
        let align = value(text);
        let set = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
        let mut values = TableValues::default();
        let table = set[0]
            .table_checked_scores(&mut values)
            .map(|scores| (scores, values));
        (set[0].scores().is_ok(), table)
    };
    let with = |scores: &str| DENSEG.replacen("score { ", &format!("score {{ {scores}, "), 1);
    let kind = |(plain, table): (bool, Result<(AlnScores, TableValues), ReadStop>)| match table {
        Err(ReadStop::Stop(Stop::InvalidSelection {
            type_name: "Score.value",
            required,
            current,
            ..
        })) => (plain, required, current),
        other => panic!("{other:?}"),
    };
    assert!(matches!(read(DENSEG), (true, Ok(_))));
    for name in [
        "seq_evalue",
        "seq_bit_score",
        "seq_total_bit_score",
        "seq_align_totlen",
    ] {
        let text = with(&format!("{{ id str \"{name}\", value int 1 }}"));
        assert_eq!(kind(read(&text)), (true, "real", "int"), "{name}");
    }
    for name in ["seq_percent_coverage", "seq_hspnum"] {
        let text = with(&format!(
            "{{ id str \"{name}\", value real {{ 1, 10, 0 }} }}"
        ));
        assert_eq!(kind(read(&text)), (true, "int", "real"), "{name}");
    }
    let identity = "{ id str \"seq_percent_identity\", value int 99 }";
    assert!(matches!(read(&with(identity)), (true, Ok(_))));
    // The first segment's scores: read with the table's where the own list has no string id.
    let segment = |own: &str| {
        format!(
            "Seq-align ::= {{ type partial, dim 2, score {{ {own} }}, segs denseg {{ dim 2, \
             numseg 1, ids {{ local str \"q1\", local str \"s1\" }}, starts {{ 0, 10 }}, \
             lens {{ 4 }}, scores {{ {{ id str \"seq_hspnum\", value real {{ 4, 10, 0 }} }} }} }} }}"
        )
    };
    assert_eq!(
        kind(read(&segment("{ id id 5, value int 1 }"))),
        (true, "int", "real")
    );
    assert!(matches!(
        read(&segment("{ id str \"score\", value int 1 }")),
        (true, Ok(_))
    ));
    // The values the description table shows where `seq_hspnum` is not 0, each -1 where the list
    // has none (`GetSeqAlignSetCalcParamsFromASN`'s defaults).
    let given = |scores: &str| read(&with(scores)).1.unwrap().1;
    assert_eq!(
        given("{ id str \"score\", value int 1 }"),
        TableValues::default()
    );
    let values = given(
        "{ id str \"seq_hspnum\", value int 2 }, { id str \"seq_evalue\", value real { 25, 10, -2 } }, \
         { id str \"seq_bit_score\", value real { 125, 10, -1 } }, { id str \"sum_n\", value int 3 }, \
         { id str \"seq_total_bit_score\", value real { 20, 10, 0 } }, \
         { id str \"seq_percent_coverage\", value int 78 }, \
         { id str \"seq_percent_identity\", value int 99 }",
    );
    assert_eq!(
        values,
        TableValues {
            hsp_num: 2,
            evalue: 0.25,
            bit_score: 12.5,
            total_bit_score: 20.0,
            percent_coverage: 78,
            percent_identity: 99.0,
            sum_n: 3,
        }
    );
    let real = given("{ id str \"seq_hspnum\", value int 1 }, { id str \"seq_percent_identity\", value real { 875, 10, -1 } }");
    assert_eq!((real.hsp_num, real.percent_identity), (1, 87.5));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:558-566
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3160-3212
// `s_IsGlobalSeqAlign`: `type global`; the Dense-diag pieces of an ungapped search keep their
// Seq-align's type, the Std-seg pieces have none.
#[test]
fn a_seq_align_of_type_global_is_read_as_ncbis_and_its_pieces_as_ncbi_makes_them() {
    let global = |text: &str, ungapped: bool| -> Vec<bool> {
        let align = value(text);
        read_set(&[V::new(named::SEQ_ALIGN, &align)], ungapped)
            .iter()
            .map(ReadAlign::is_global)
            .collect()
    };
    assert_eq!(global(DENSEG, false), [false]);
    assert_eq!(
        global(&DENSEG.replacen("type partial", "type global", 1), false),
        [true]
    );
    let diags = DENDIAG.replacen("type diags", "type global", 1);
    assert_eq!(global(&diags, true), [true, true]);
    let std = "Seq-align ::= { type global, dim 2, segs std { { dim 2, loc { int { from 0, to 8, \
               strand plus, id local str \"q1\" }, int { from 0, to 2, id local str \"s1\" } } }, \
               { dim 2, loc { int { from 12, to 17, strand plus, id local str \"q1\" }, int { \
               from 3, to 4, id local str \"s1\" } } } } }";
    assert_eq!(global(std, false), [true]);
    assert_eq!(global(std, true), [false, false]);
}

#[test]
fn segs_variant_matches_schema_order_and_iter_set_matches_read_set() {
    let variants = crate::report::serial::asn_types::members(member::seq_align::SEGS.ty);
    assert_eq!(variants.len(), 7);
    for (idx, variant) in variants.iter().enumerate() {
        assert_eq!(SegsVariant::from_index(idx as u16).as_str(), variant.name());
    }

    let dendiag = value(DENDIAG);
    let denseg = value(DENSEG);
    let set = [
        V::new(named::SEQ_ALIGN, &dendiag),
        V::new(named::SEQ_ALIGN, &denseg),
    ];
    for align in set {
        let segs = align.field(member::seq_align::SEGS);
        let (name, by_name) = segs.choice();
        let (idx, by_idx) = segs.choice_index();
        assert_eq!(SegsVariant::from_index(idx).as_str(), name);
        assert_eq!(by_name.ty, by_idx.ty);
        assert!(std::ptr::eq(by_name.value, by_idx.value));
    }
    for ungapped in [false, true] {
        let mut iter = iter_set(&set, ungapped);
        assert_eq!(iter.size_hint(), (2, if ungapped { None } else { Some(2) }));
        let from_iter: Vec<_> = (&mut iter).collect();
        assert_eq!(iter.size_hint(), (0, if ungapped { None } else { Some(0) }));
        let from_read = read_set(&set, ungapped);
        assert_eq!(from_iter.len(), from_read.len());
        for (a, b) in from_iter.iter().zip(&from_read) {
            assert_eq!(a.variant(), b.variant());
            assert_eq!(a.scores().unwrap(), b.scores().unwrap());
        }
    }
}

// Fix round 7 of item L2Q of line RG-F3 (2026-12-06): `ReadAlign::seq_id` reads a Dense-seg's
// and Std-segs' Seq-align from the segments it holds; its ids and exceptions are those of
// `seq_align_id` (`CSeq_align::GetSeq_id`), for every row, a row past the last included.
#[test]
fn a_read_seq_aligns_ids_are_those_of_get_seq_id() {
    let outcome = |read: Result<&ParsedSeqId, Stop>| match read {
        Ok(id) => Ok(id as *const ParsedSeqId),
        Err(stop) => Err(thrown(ReadStop::Stop(stop))),
    };
    let aligns = [
        value(DENSEG),
        value(DENDIAG),
        std_align(
            "{ dim 2, ids { local str \"q1\", local str \"s1\" }, loc { int { from 0, to 8, id \
             local str \"q1\" }, int { from 0, to 2, id local str \"s1\" } } }",
        ),
        std_align(
            "{ dim 2, loc { int { from 0, to 8, id local str \"q1\" }, int { from 0, to 2, id \
             local str \"s1\" } } }, { dim 2, loc { int { from 9, to 11, id local str \"q2\" }, \
             int { from 3, to 3, id local str \"s2\" } } }",
        ),
    ];
    for (n, align) in aligns.iter().enumerate() {
        let set = [V::new(named::SEQ_ALIGN, align)];
        for read in read_set(&set, false) {
            for row in 0..3 {
                assert_eq!(
                    outcome(read.seq_id(row)),
                    outcome(seq_align_id(read.align_value(), row)),
                    "align {n} row {row}"
                );
            }
        }
        // A piece of the ungapped split reads its own segment's ids.
        for read in read_set(&set, true)
            .into_iter()
            .filter(|read| read.piece.is_some())
        {
            for row in 0..3 {
                let own = read.seq_id(row).map(|_| ());
                if row < 2 {
                    assert!(own.is_ok(), "align {n} row {row}");
                } else {
                    assert_eq!(thrown(ReadStop::Stop(own.unwrap_err())).0, 396);
                }
            }
        }
    }
}
