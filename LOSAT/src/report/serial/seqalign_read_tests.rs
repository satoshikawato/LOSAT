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
    assert_eq!(ds.lens(), [5, 2, 3]);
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
    assert_eq!(ds.lens(), [3, 1, 2]);
    assert_eq!(ds.starts().collect::<Vec<_>>(), [0, 0, 9, -1, 12, 3]);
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

/// The refusal that `stop` is (a form that LOSAT does not read as NCBI).
fn refusal(stop: ReadStop) -> &'static str {
    match stop {
        ReadStop::Unsupported(what) => what,
        other => panic!("{other:?}"),
    }
}

/// The query's row (0) keeps NCBI's `TSeqPos` and its guards where its INTEGERs are NCBI's
/// `Uint4` (a Std-seg's interval, a Dense-diag's start): a start past 2^31 - 1 is refused as
/// before, and an interval's `to` of 2^32 - 1 wraps NCBI's open end to 0, an empty piece. A
/// subject row's same positions are their true values (Owner 2026-11-30 Q-LS-OUT=A).
#[test]
fn the_query_row_keeps_ncbis_tseqpos_and_its_guards() {
    const PAST_INT4: i64 = 1 << 31;
    const LAST_UINT4: i64 = (1 << 32) - 1;
    let interval = |from: i64, to: i64, id: &str| {
        format!("int {{ from {from}, to {to}, id local str \"{id}\" }}")
    };
    let seg = |query: String, subject: String| format!("{{ dim 2, loc {{ {query}, {subject} }} }}");
    // A Std-seg's query interval from 2^31 (an NCBI `Uint4`): refused; the subject's is taken.
    let query = std_align(&seg(
        interval(PAST_INT4, PAST_INT4 + 8, "q1"),
        interval(0, 8, "s1"),
    ));
    let read = read_set(&[V::new(named::SEQ_ALIGN, &query)], false);
    assert_eq!(
        refusal(read[0].dense_seg(false).unwrap_err()),
        "a Std-seg interval that starts past 2^31 - 1"
    );
    let subject = std_align(&seg(
        interval(0, 8, "q1"),
        interval(PAST_INT4, PAST_INT4 + 8, "s1"),
    ));
    let read = read_set(&[V::new(named::SEQ_ALIGN, &subject)], false);
    assert_eq!(
        read[0]
            .dense_seg(false)
            .unwrap()
            .starts()
            .collect::<Vec<_>>(),
        [0, PAST_INT4]
    );
    assert_eq!(
        read[0].std_range(1).unwrap(),
        (PAST_INT4 as u64, PAST_INT4 as u64 + 8)
    );
    // A `to` of 2^32 - 1: the query's piece is empty (dropped beside another, else "Row is
    // empty"); the subject's ends at 2^32 - 1.
    let both = std_align(&format!(
        "{}, {}",
        seg(interval(0, 8, "q1"), interval(5, 13, "s1")),
        seg(
            interval(9, LAST_UINT4, "q1"),
            interval(LAST_UINT4 - 8, LAST_UINT4, "s1")
        )
    ));
    let read = read_set(&[V::new(named::SEQ_ALIGN, &both)], false);
    assert_eq!(read[0].std_range(0).unwrap(), (0, 8));
    assert_eq!(read[0].std_range(1).unwrap(), (5, LAST_UINT4 as u64));
    let alone = std_align(&seg(interval(5, LAST_UINT4, "q1"), interval(0, 8, "s1")));
    let read = read_set(&[V::new(named::SEQ_ALIGN, &alone)], false);
    assert_eq!(
        thrown(read[0].std_range(0).unwrap_err()).1,
        "CSeq_align::GetSeqRange(): Row is empty"
    );
    // An empty 0-length BLASTX subject row at position 0 (`from 0, to 4294967295`,
    // `of6_bx_empty_s0_seqs`): `std_range(1)` throws `Row is empty` as NCBI does.
    let empty_s0 = std_align(&seg(interval(3, 2, "q1"), interval(0, LAST_UINT4, "s1")));
    let read = read_set(&[V::new(named::SEQ_ALIGN, &empty_s0)], false);
    assert_eq!(
        thrown(read[0].std_range(1).unwrap_err()).1,
        "CSeq_align::GetSeqRange(): Row is empty"
    );
    // A Dense-diag's query start of 2^31 (an NCBI `Uint4`): refused; the subject's is taken.
    let diag = |query: i64, subject: i64| {
        value(&format!(
            "Seq-align ::= {{ type diags, dim 2, segs dendiag {{ {{ dim 2, ids {{ local str \
             \"q1\", local str \"s1\" }}, starts {{ {query}, {subject} }}, len 4 }} }} }}"
        ))
    };
    let query = diag(PAST_INT4, 0);
    let read = read_set(&[V::new(named::SEQ_ALIGN, &query)], false);
    assert_eq!(
        refusal(read[0].pair_dense_seg().unwrap_err()),
        "a segment start outside -1 to 2^31 - 1"
    );
    let subject = diag(i64::from(i32::MAX), PAST_INT4);
    let read = read_set(&[V::new(named::SEQ_ALIGN, &subject)], false);
    let ds = read[0].pair_dense_seg().unwrap();
    assert_eq!(
        ds.starts().collect::<Vec<_>>(),
        [i64::from(i32::MAX), PAST_INT4]
    );
    assert_eq!(
        read[0].seq_range(&ds, 1),
        (PAST_INT4 as u64, PAST_INT4 as u64 + 3)
    );
    // A Dense-seg's starts below -1: the first start out of its row's range names the refusal.
    let denseg = |starts: &str| {
        value(&format!(
            "Seq-align ::= {{ type partial, dim 2, segs denseg {{ dim 2, numseg 2, ids {{ local \
             str \"q1\", local str \"s1\" }}, starts {{ {starts} }}, lens {{ 4, 4 }} }} }}"
        ))
    };
    for (starts, refused) in [
        ("-2, -2, 4, 4", "a segment start outside -1 to 2^31 - 1"),
        (
            "0, -2, 4, 4",
            "a segment start below -1 or whose letters end past 2^63 - 1",
        ),
        (
            "0, 0, 4, -2",
            "a segment start below -1 or whose letters end past 2^63 - 1",
        ),
        ("0, 0, -2, -2", "a segment start outside -1 to 2^31 - 1"),
    ] {
        let align = denseg(starts);
        let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
        assert_eq!(
            refusal(read[0].pair_dense_seg().unwrap_err()),
            refused,
            "{starts}"
        );
    }
}

/// A Std-seg's segments and rows are checked as a Dense-seg's (`check_pair`, on the cells its
/// Dense-seg is made of): a segment length of 2^31 - 1 is refused also where only the lengths
/// are read (`std_alignment_length`); a row without letters converts as NCBI's
/// (`converted_dense_seg`, `PairDenseg::rows_with_letters`), refused only by `dense_seg`. (A
/// query start past 2^31 - 1 is refused before, in its interval; a subject start whose letters
/// end past 2^63 - 1 is a BLAST archive's: `archive/read/read_tests.rs`.)
#[test]
fn a_std_segs_lengths_and_letters_are_checked_as_a_dense_segs() {
    const LENGTH: &str = "a segment length outside 0 to 2^31 - 2";
    let length = std_align(
        "{ dim 2, loc { int { from 0, to 2147483646, id local str \"q1\" }, int { from 0, to \
         2147483646, id local str \"s1\" } } }",
    );
    let letters = std_align(
        "{ dim 2, loc { empty local str \"q1\", int { from 0, to 2, id local str \"s1\" } } }",
    );
    for (align, refused, alignment_length) in [
        (length, LENGTH, Err(LENGTH)),
        (letters, "an alignment row without letters", Ok(3)),
    ] {
        let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
        assert_eq!(refusal(read[0].dense_seg(false).unwrap_err()), refused);
        assert_eq!(
            read[0].std_alignment_length().map_err(refusal),
            alignment_length,
            "{refused}"
        );
        assert_eq!(
            read[0]
                .converted_dense_seg(false)
                .map(|ds| ds.rows_with_letters())
                .map_err(refusal),
            alignment_length.map(|_| [false, true]),
            "{refused}"
        );
    }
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
    assert_eq!(
        read[0].row_range(0).unwrap(),
        (u64::from(u32::MAX), u64::from(u32::MAX) - 1)
    );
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

// A pair Dense-seg keeps every start that its readers read: NCBI's -1 (a gap) and the starts at
// and past 32 bits (2^32 - 2 and more, held in its side list) come back as they went in, through
// its own readers, the tabular formats' Dense-seg (reversed where the first strand is minus,
// `tabular_seqalign::set_pair_denseg`) and the SAM report's segments (`Segments::set_dense_seg`).
#[test]
fn a_pair_dense_seg_reads_back_every_start_it_holds() {
    use crate::core::subject_pos::NARROW_ESCAPE;
    use crate::report::query_anchored::{Denseg, SeqKey};
    use crate::report::serial::seqalign::Segments;
    use crate::report::tabular_seqalign::set_pair_denseg;

    const STARTS: [SubjectPos; 6] = [0, -1, 1 << 31, (1 << 32) - 2, (1 << 32) - 1, (1 << 32) + 15];
    let strands = [Strand::Minus, Strand::Plus];
    let ds = PairDenseg {
        first_minus: true,
        ..PairDenseg::new(&STARTS, [10, 20, 30], strands, [1, 1])
    };
    assert_eq!(ds.numseg(), 3);
    assert_eq!(ds.lens(), [10, 20, 30]);
    assert_eq!(ds.starts().len(), STARTS.len());
    assert_eq!(ds.starts().collect::<Vec<_>>(), STARTS);
    assert_eq!(
        (0..6).map(|cell| ds.start(cell)).collect::<Vec<_>>(),
        STARTS
    );
    assert_eq!(
        (0..6).map(|cell| ds.has_letters(cell)).collect::<Vec<_>>(),
        [true, false, true, true, true, true]
    );
    // 2^32 - 1 is a start, not NCBI's -1: it is held, as 2^32 - 2 and 2^32 + 15 are.
    assert_eq!(
        ds.cells[..],
        [
            0,
            NARROW_NONE,
            1 << 31,
            NARROW_ESCAPE,
            NARROW_ESCAPE,
            NARROW_ESCAPE,
            10,
            20,
            30
        ]
    );
    assert_ne!(ds.wide, WidePositions::default());

    // Reversed: the segments in the other order, each row's start with its segment.
    let mut denseg = Denseg::new_pair([SeqKey::Query, SeqKey::Subject(0)]);
    set_pair_denseg(&mut denseg, &ds);
    assert_eq!(
        denseg.full_starts(),
        [(1 << 32) - 1, (1 << 32) + 15, 1 << 31, (1 << 32) - 2, 0, -1]
    );
    set_pair_denseg(
        &mut denseg,
        &PairDenseg {
            first_minus: false,
            ..ds.clone()
        },
    );
    assert_eq!(denseg.full_starts(), STARTS);

    let mut segments = Segments::default();
    segments.set_dense_seg(&ds);
    let starts = segments.stored_starts().pairs().flatten();
    assert_eq!(starts.collect::<Vec<_>>(), STARTS);
    assert_eq!(segments.lens(), [10, 20, 30]);
    assert_eq!(segments.strands(), [strands; 3].concat());
}

// A pair Dense-seg holds 4 bytes a start and a length, as dev's `i32` starts, in one block, and
// is no larger than dev's (two vectors and its fields: 64 bytes) where a SAM report holds a
// query's Dense-segs to sort them (`blast_formatter::sam_archive`).
#[test]
fn a_pair_dense_seg_holds_4_bytes_a_start_and_a_length() {
    // 56 bytes on a 64-bit target; a 32-bit target (Wasm) has 4-byte pointers and lengths.
    if cfg!(target_pointer_width = "64") {
        assert_eq!(std::mem::size_of::<PairDenseg>(), 56);
    }
    let ds = PairDenseg::new(
        &[4, 20, 14, -1, 17, 30, -1, 50],
        [10, 3, 20, 2],
        [Strand::Plus, Strand::Plus],
        [1, 1],
    );
    assert_eq!(std::mem::size_of_val(&*ds.cells), 12 * ds.numseg());
    assert_eq!(ds.wide, WidePositions::default());
}

/// The refusal or NCBI's stop that `stop` is, by its words.
fn stop_words(stop: ReadStop) -> &'static str {
    match stop {
        ReadStop::Unsupported(what) | ReadStop::Stop(Stop::Undefined(what)) => what,
        other => panic!("{other:?}"),
    }
}

/// The value of the member `index` of the SEQUENCE `value`, which the reader has set.
fn member_mut(value: &mut Value, index: usize) -> &mut Value {
    match value {
        Value::Sequence(members) => {
            &mut members
                .iter_mut()
                .find(|(position, _)| usize::from(*position) == index)
                .expect("a member set")
                .1
        }
        other => panic!("{other:?}"),
    }
}

/// The starts of the Dense-seg Seq-align `align`, as the reader keeps them.
fn dense_seg_starts(align: &mut Value) -> &mut Value {
    match member_mut(align, member::seq_align::SEGS.index()) {
        Value::Choice(_, ds) => member_mut(ds, member::dense_seg::STARTS.index()),
        other => panic!("{other:?}"),
    }
}

/// A Dense-seg Seq-align of two rows: `numseg`, its `starts` and `lens`, then `more` members.
fn denseg_align(numseg: usize, starts: &str, lens: &str, more: &str) -> Value {
    value(&format!(
        "Seq-align ::= {{ type partial, dim 2, segs denseg {{ dim 2, numseg {numseg}, ids {{ local \
         str \"q1\", local str \"s1\" }}, starts {{ {starts} }}, lens {{ {lens} }}{more} }} }}"
    ))
}

/// A Dense-diag of `dim` rows with `starts` and the `more` members after its length.
fn diag_text(dim: u32, starts: &str, more: &str) -> String {
    format!(
        "{{ dim {dim}, ids {{ local str \"q1\", local str \"s1\" }}, starts {{ {starts} }}, len \
         4{more} }}"
    )
}

/// A Dense-diag Seq-align of the Dense-diags `diags`.
fn dendiag_align(diags: &[String]) -> Value {
    value(&format!(
        "Seq-align ::= {{ type diags, dim 2, segs dendiag {{ {} }} }}",
        diags.join(", ")
    ))
}

// Each refusal of a pair Dense-seg read from a Dense-seg or from Dense-diags, in the order they
// are checked: the rows and ids, the number of segments against the lengths, the strands
// against the starts, no segment, the starts against the segments, the lengths, each segment's
// query start then its subject start, then the rows' letters; Dense-diags each in turn, those
// of which only some have strands after the last.
#[test]
fn a_pair_dense_seg_refuses_in_the_order_it_checks() {
    const ROWS: &str = "an alignment of other than two rows";
    const NUMSEG: &str = "a Dense-seg whose number of segments is not that of its lengths";
    const PER_ROW: &str = "a Dense-seg whose starts or strands are not one per row and segment";
    const NONE: &str = "the last segment of an alignment without one";
    const LENGTH: &str = "a segment length outside 0 to 2^31 - 2";
    const QUERY: &str = "a segment start outside -1 to 2^31 - 1";
    const SUBJECT: &str = "a segment start below -1 or whose letters end past 2^63 - 1";
    const LETTERS: &str = "an alignment row without letters";
    const DIAG_STARTS: &str = "a Dense-diag whose starts are not one per row";
    const DIAG_STRANDS: &str = "a Dense-diag whose strands are not one per row";
    const SOME: &str = "Dense-diags of which only some have strands";
    const STRANDS: &str = ", strands { plus, minus, plus, minus }";
    let three_rows = value(
        "Seq-align ::= { type partial, dim 2, segs denseg { dim 3, numseg 1, ids { local str \
         \"q1\", local str \"s1\" }, starts { 0, 0 }, lens { 4 } } }",
    );
    let std = std_align(
        "{ dim 2, loc { int { from 0, to 8, id local str \"q1\" }, int { from 0, to 8, id local \
         str \"s1\" } } }",
    );
    let cases = [
        (three_rows, ROWS),
        (denseg_align(2, "0, 0, 4, 4", "4", ""), NUMSEG),
        // The number of segments before the strands; the strands before no segment.
        (denseg_align(2, "0, 0, 4", "4", STRANDS), NUMSEG),
        (
            denseg_align(2, "0, 0, 4, 4", "4, 4", ", strands { plus, minus }"),
            PER_ROW,
        ),
        (
            denseg_align(0, "", "", ", strands { plus, minus }"),
            PER_ROW,
        ),
        (denseg_align(0, "0, 0", "", ""), NONE),
        (denseg_align(2, "0, 0, 4", "4, 4", ""), PER_ROW),
        // The lengths before every start and the letters.
        (
            denseg_align(2, "-2, -2, -1, -1", "4, 2147483647", ""),
            LENGTH,
        ),
        (denseg_align(1, "0, 0", "2147483647", ""), LENGTH),
        // Segment by segment, the query's start before the subject's.
        (denseg_align(2, "0, -2, -2, 4", "4, 4", ""), SUBJECT),
        (denseg_align(2, "-2, -2, 0, 4", "4, 4", ""), QUERY),
        (denseg_align(2, "-1, 0, -1, 4", "4, 4", STRANDS), LETTERS),
        (denseg_align(2, "0, -1, 4, -1", "4, 4", ""), LETTERS),
        (
            std,
            "segments other than a Dense-seg, Dense-diags or Std-segs",
        ),
        (dendiag_align(&[]), NONE),
        (dendiag_align(&[diag_text(3, "0, 0", "")]), ROWS),
        (dendiag_align(&[diag_text(2, "0", "")]), DIAG_STARTS),
        (
            dendiag_align(&[diag_text(2, "0, 0", ", strands { plus }")]),
            DIAG_STRANDS,
        ),
        // A Dense-diag without strands after one with them stops there; one with them after one
        // without, once every Dense-diag is checked.
        (
            dendiag_align(&[
                diag_text(2, "0, 0", ", strands { plus, plus }"),
                diag_text(2, "4, 4", ""),
                diag_text(3, "8, 8", ""),
            ]),
            SOME,
        ),
        (
            dendiag_align(&[
                diag_text(2, "0, 0", ""),
                diag_text(2, "4, 4", ", strands { plus, plus }"),
                diag_text(3, "8, 8", ""),
            ]),
            ROWS,
        ),
        (
            dendiag_align(&[
                diag_text(2, "0, 0", ""),
                diag_text(2, "4, 4", ", strands { plus, plus }"),
            ]),
            SOME,
        ),
    ];
    for (index, (align, refused)) in cases.into_iter().enumerate() {
        let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
        assert_eq!(
            stop_words(read[0].pair_dense_seg().unwrap_err()),
            refused,
            "case {index}"
        );
    }
    // A subject start whose letters end past 2^63 - 1 (a start the reader keeps past `Int4`):
    // refused after an earlier segment's query start, before a later one's; a start whose 4
    // letters end at 2^63 - 1 (start + length) is taken.
    let past = i64::MAX - 3;
    let with_starts = |starts: [i64; 4]| {
        let mut align = denseg_align(2, "0, 0, 0, 0", "4, 4", "");
        *dense_seg_starts(&mut align) = Value::Ints(starts.to_vec());
        align
    };
    for (starts, refused) in [([0, past, -2, 4], SUBJECT), ([-2, 4, 0, past], QUERY)] {
        let align = with_starts(starts);
        let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
        assert_eq!(
            stop_words(read[0].pair_dense_seg().unwrap_err()),
            refused,
            "{starts:?}"
        );
    }
    let align = with_starts([0, past - 1, 0, 4]);
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let ds = read[0].pair_dense_seg().unwrap();
    assert_eq!(ds.starts().collect::<Vec<_>>(), [0, past - 1, 0, 4]);
}

// A Dense-seg's starts read back from its pair Dense-seg, as the reader keeps them: `Int4`
// starts (-1, 0, 2^31 - 1) as their own bits, without a side list; starts past `Int4` (a BLAST
// archive's subject row: 2^31, 2^32 - 2, 2^32 - 1, 2^32 + 15, 5e9, 2^33 + 5) each at its value,
// those that 32 bits do not hold through the side list; a list of values (`Value::List`) as the
// numbers. The cells are made with their exact room (`PairDenseg::of_cells`) and the first
// segment's strands read in place.
#[test]
fn a_pair_dense_seg_reads_a_dense_segs_starts_as_the_reader_keeps_them() {
    use crate::core::subject_pos::NARROW_ESCAPE;
    const P32: i64 = 1 << 32;
    const FIVE_E9: i64 = 5_000_000_000;
    let max = i64::from(i32::MAX);
    let mut align = denseg_align(
        3,
        "-1, 0, 0, -1, 2147483647, 5",
        "4, 6, 8",
        ", strands { minus, plus, minus, plus, minus, plus }",
    );
    assert!(matches!(dense_seg_starts(&mut align), Value::Int4s(_)));
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let ds = read[0].pair_dense_seg().unwrap();
    assert_eq!(ds.numseg(), 3);
    assert_eq!(ds.starts().collect::<Vec<_>>(), [-1, 0, 0, -1, max, 5]);
    assert_eq!(ds.cells.len(), 9);
    assert_eq!(
        ds.cells[..],
        [NARROW_NONE, 0, 0, NARROW_NONE, i32::MAX as u32, 5, 4, 6, 8]
    );
    assert!(ds.wide.is_empty());
    assert_eq!(ds.lens(), [4, 6, 8]);
    assert_eq!(ds.strands, [Strand::Minus, Strand::Plus]);
    assert!(ds.first_minus);
    assert_eq!(
        (0..6).map(|cell| ds.has_letters(cell)).collect::<Vec<_>>(),
        [false, true, true, false, true, true]
    );

    // The same starts as a list of values: the same pair Dense-seg.
    *dense_seg_starts(&mut align) =
        Value::List([-1, 0, 0, -1, max, 5].map(Value::Int).into_iter().collect());
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    assert_eq!(read[0].pair_dense_seg().unwrap(), ds);

    let starts = [
        0,
        1 << 31,
        5,
        P32 - 2,
        10,
        P32 - 1,
        -1,
        P32 + 15,
        20,
        FIVE_E9,
        30,
        (1 << 33) + 5,
    ];
    let mut align = denseg_align(
        6,
        "0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0",
        "1, 2, 3, 4, 5, 6",
        "",
    );
    *dense_seg_starts(&mut align) = Value::Ints(starts.to_vec());
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let ds = read[0].pair_dense_seg().unwrap();
    assert_eq!(ds.numseg(), 6);
    assert_eq!(ds.starts().collect::<Vec<_>>(), starts);
    assert_eq!(
        (0..12).map(|cell| ds.start(cell)).collect::<Vec<_>>(),
        starts
    );
    assert_eq!(
        (0..12)
            .map(|cell| ds.stored_starts().get(cell))
            .collect::<Vec<_>>(),
        starts
    );
    assert_eq!(ds.cells.len(), 18);
    assert_eq!(
        ds.cells[..12],
        [
            0,
            1 << 31,
            5,
            NARROW_ESCAPE,
            10,
            NARROW_ESCAPE,
            NARROW_NONE,
            NARROW_ESCAPE,
            20,
            NARROW_ESCAPE,
            30,
            NARROW_ESCAPE
        ]
    );
    assert_eq!(ds.lens(), [1, 2, 3, 4, 5, 6]);
    assert_eq!(ds.strands, [Strand::Plus, Strand::Plus]);
    assert!(!ds.first_minus);
    assert_eq!(read[0].seq_range(&ds, 1), (1 << 31, (1 << 33) + 5 + 5));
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

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4445-4470
/// `ext_list` (`GetUseThisSequence`): the strings of each `SEQIDS` field holding strings
/// of the first `ext` object, where its type is the string `use_this_seqid`; none of a later
/// object, of another type or of a field otherwise labelled or holding other data.
#[test]
fn the_use_this_seqid_strings_are_read_from_the_first_ext_object() {
    let with_ext = |ext: &str| {
        value(&DENSEG.replace(
            "plus, minus } } }",
            &format!("plus, minus }} }}, ext {{ {ext} }} }}"),
        ))
    };
    let seqids = |align: &Value| -> Vec<Vec<u8>> {
        let read = read_set(&[V::new(named::SEQ_ALIGN, align)], false);
        read[0]
            .ext_list()
            .into_iter()
            .map(|string| string.into_owned())
            .collect()
    };
    let list = "{ type str \"use_this_seqid\", data { { label str \"SEQIDS\", data strs { \
        \"seqid:NP_000101.1\", \"gi:42\" } }, { label str \"OTHER\", data strs { \"seqid:X\" } }, \
        { label str \"SEQIDS\", data str \"seqid:Y\" }, { label str \"SEQIDS\", data strs { \
        \"seqid:Z\" } } } }";
    let read = seqids(&with_ext(list));
    assert_eq!(read, [&b"seqid:NP_000101.1"[..], b"gi:42", b"seqid:Z"]);
    let other =
        "{ type str \"other\", data { { label str \"SEQIDS\", data strs { \"seqid:A\" } } } }";
    assert!(seqids(&with_ext(&format!("{other}, {list}"))).is_empty());
    assert_eq!(seqids(&with_ext(&format!("{list}, {other}"))).len(), 3);
    assert!(seqids(&value(DENSEG)).is_empty());
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:862-905
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3170-3204
/// `use_this_seq`: the GIs of the scores named `use_this_gi` or `gi:N` take the place of the
/// `ext`'s strings (R-D74r8 M1); a piece of an ungapped Seq-align has no `ext` (M2).
#[test]
fn a_seq_aligns_list_is_its_gi_scores_else_its_ext() {
    let score = |name: &str, n: i64| format!("{{ id str \"{name}\", value int {n} }}");
    let ext = "ext { { type str \"use_this_seqid\", data { { label str \"SEQIDS\", data strs { \
        \"seqid:NP_000101.1\" } } } } }";
    let list = |scores: &str| -> Vec<Vec<u8>> {
        let text = format!(
            "Seq-align ::= {{ type partial, dim 2, score {{ {scores} }}, segs dendiag {{ {{ dim 2, \
             ids {{ local str \"q\", local str \"s\" }}, starts {{ 0, 0 }}, len 4 }}, {{ dim 2, \
             ids {{ local str \"q\", local str \"s\" }}, starts {{ 6, 6 }}, len 4 }} }}, {ext} }}"
        );
        let align = value(&text);
        let set = [V::new(named::SEQ_ALIGN, &align)];
        for piece in read_set(&set, true) {
            assert!(piece.use_this_seq(ListReads::Scores).unwrap().is_empty());
        }
        let read = read_set(&set, false);
        let list = read[0].use_this_seq(ListReads::Scores).unwrap();
        assert_eq!(read[0].use_this_seq(ListReads::Table).unwrap(), list);
        list.into_iter().map(|string| string.into_owned()).collect()
    };
    assert_eq!(list(&score("score", 9)), [b"seqid:NP_000101.1"]);
    let gis = [score("gi:gi:0042", 0), score("use_this_gi", 7)].join(", ");
    assert_eq!(list(&gis), [&b"gi:42"[..], b"gi:7"]);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:811-905
/// `display_scores` keeps an `ext` string that is no GI, `scores` and the table's reads convert it
/// (R-D74r10 M1; NCBI BLAST+ 2.17.0, rows d74_lbad_3d and d74_lbad_3ds1). A GI among the first
/// segment's scores is the scores' list; the table's own read ends before it, so it converts the
/// `ext`'s strings there too. `gives_hsp_num` converts what the table converts.
#[test]
fn only_the_displays_scores_keep_a_list_string_that_is_no_gi() {
    let read_with = |segment: &str, string: &str| {
        let align = value(&format!(
            "Seq-align ::= {{ type partial, dim 2, score {{ {{ id str \"score\", value int 9 }}, \
             {{ id str \"seq_hspnum\", value int 1 }} }}, \
             segs denseg {{ dim 2, numseg 1, ids {{ local str \"q\", local str \"s\" }}, \
             starts {{ 0, 0 }}, lens {{ 4 }}{segment} }}, ext {{ {{ type str \"use_this_seqid\", data {{ {{ \
             label str \"SEQIDS\", data strs {{ \"{string}\" }} }} }} }} }} }}"
        ));
        let set = [V::new(named::SEQ_ALIGN, &align)];
        let aligns = read_set(&set, false);
        let display = aligns[0].display_scores().unwrap();
        let listed = if segment.is_empty() {
            Listed::Ext
        } else {
            Listed::Scores
        };
        assert!(display.listed == listed && display.score == 9);
        let scores = aligns[0].scores();
        assert!(scores.as_ref().is_ok_and(|scores| *scores == display) || scores.is_err());
        let table = aligns[0].table_checked_scores(&mut TableValues::default());
        assert_eq!(aligns[0].gives_hsp_num(), table.is_ok());
        (scores.is_ok(), table.is_ok())
    };
    let read = |string: &str| read_with("", string);
    assert_eq!(read("gi:abc"), (false, false));
    // A number without a prefix, which only the table's read converts.
    assert_eq!(read("42"), (true, false));
    assert_eq!(read("gi:42"), (true, true));
    assert_eq!(read("seqid:A"), (true, true));
    let gi = ", scores { { id str \"use_this_gi\", value int 7 } }";
    assert_eq!(read_with(gi, "gi:abc"), (true, false));
    assert_eq!(read_with(gi, "seqid:A"), (true, true));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:862-905
/// Where a read of the scores says that a Seq-align has no list (`Listed::No`), no
/// read of its list gives a string: the reports ask for no list there. A list of the first
/// segment's scores (a Dense-seg's, a Dense-diag's or a Std-seg's) counts only where the own
/// scores do not end the read.
#[test]
fn scores_that_say_no_list_have_none() {
    let ids = "ids { local str \"q\", local str \"s\" }";
    let loc = "loc { int { from 0, to 3, id local str \"q\" }, \
        int { from 0, to 3, id local str \"s\" } }";
    let kinds = [
        (
            "denseg {",
            format!("dim 2, numseg 1, {ids}, starts {{ 0, 0 }}, lens {{ 4 }}"),
        ),
        (
            "dendiag { {",
            format!("dim 2, {ids}, starts {{ 0, 0 }}, len 4"),
        ),
        ("std { {", format!("dim 2, {loc}")),
    ];
    let read_kind = |(kind, segs): &(&str, String), own: &str, segment: &str, ext: &str| {
        let ends = &" } }"[..2 * kind.matches('{').count()];
        let align = value(&format!(
            "Seq-align ::= {{ type partial, dim 2, score {{ {own} }}, segs {kind} {segs}, \
             scores {{ {segment} }}{ends}{ext} }}"
        ));
        let set = [V::new(named::SEQ_ALIGN, &align)];
        let read = read_set(&set, false)[0];
        let listed = read.scores().unwrap().listed;
        assert_eq!(read.display_scores().unwrap().listed, listed);
        let table = read.table_checked_scores(&mut TableValues::default());
        assert_eq!(table.unwrap().listed, listed);
        let empty = [ListReads::Scores, ListReads::Table]
            .map(|reads| read.use_this_seq(reads).unwrap().is_empty());
        assert!(listed.may() || empty == [true, true]);
        // Without a GI among the scores, both reads' list is the `ext`'s.
        if listed != Listed::Scores {
            for reads in [ListReads::Scores, ListReads::Table] {
                assert_eq!(read.use_this_seq(reads).unwrap(), read.ext_list());
            }
        }
        let number = read.table_hsp_num();
        assert_eq!(read.gives_hsp_num(), number.is_ok_and(|number| number != 0));
        (listed.may(), empty[0])
    };
    let read = |own: &str, segment: &str, ext: &str| {
        let [denseg, dendiag, std] = kinds
            .each_ref()
            .map(|kind| read_kind(kind, own, segment, ext));
        assert_eq!((dendiag, std), (denseg, denseg));
        denseg
    };
    let score = "{ id str \"score\", value int 9 }";
    let evalue = "{ id str \"e_value\", value real { 1, 10, -9 } }";
    let gi = "{ id str \"use_this_gi\", value int 7 }";
    let ext = ", ext { { type str \"use_this_seqid\", data { { label str \"SEQIDS\", data strs { \
        \"seqid:A\" } } } } }";
    let other = ", ext { { type str \"other\", data { } } }";
    assert_eq!(read(score, evalue, ""), (false, true));
    assert_eq!(read(evalue, gi, ""), (false, true));
    assert_eq!(read(score, gi, ""), (true, false));
    assert_eq!(read(gi, evalue, ""), (true, false));
    let named = "{ id str \"gi:43\", value int 0 }";
    assert_eq!(read(evalue, named, ""), (false, true));
    assert_eq!(read(score, named, ""), (true, false));
    assert_eq!(read(named, evalue, ""), (true, false));
    assert_eq!(read(evalue, score, ext), (true, false));
    // GIs among the scores and an `ext`: the list is the scores'.
    assert_eq!(read(gi, evalue, ext), (true, false));
    assert_eq!(read(score, gi, ext), (true, false));
    assert_eq!(read(evalue, score, other), (true, true));
}
