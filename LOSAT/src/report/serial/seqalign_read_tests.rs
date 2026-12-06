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
    assert_eq!(segments.starts().collect::<Vec<_>>(), STARTS);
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
