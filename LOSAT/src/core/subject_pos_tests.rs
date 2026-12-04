use super::*;

const P31: u64 = 1 << 31;
const P32: u64 = 1 << 32;

// The origins at and past NCBI's `Int4` (2^31, 2^32 - 1, 2^32, 2^33 + 5) and the round trips
// of the chunk-local positions the engines hold (both ends of a chunk, an offset before it).
#[test]
fn chunk_origin_round_trips_at_and_past_int4() {
    let origins = [0, 4_999_900, P31 - 4, P31, P32 - 1, P32, (1 << 33) + 5];
    let locals = [
        0,
        1,
        -1,
        -100,
        4_999_999,
        crate::core::subject_split::MAX_DBSEQ_LEN as i32,
        i32::MIN + 1,
        i32::MAX,
    ];
    for &origin in &origins {
        let chunk = ChunkOrigin::new(origin);
        assert_eq!(chunk.pos(), origin as SubjectPos);
        assert_eq!(chunk, ChunkOrigin::from_index(origin as usize));
        for &local in &locals {
            let full = chunk.to_full(local);
            assert_eq!(i128::from(full), i128::from(origin) + i128::from(local));
            assert_eq!(chunk.to_local(full), local, "origin {origin} local {local}");
        }
    }
}

#[test]
fn chunk_origin_values_past_int4_are_exact() {
    assert_eq!(ChunkOrigin::new(P31).to_full(0), 2_147_483_648);
    assert_eq!(ChunkOrigin::new(P32 - 1).to_full(1), 4_294_967_296);
    assert_eq!(ChunkOrigin::new(P32).to_full(-1), 4_294_967_295);
    assert_eq!(ChunkOrigin::new((1 << 33) + 5).to_full(10), 8_589_934_607);
    assert_eq!(ChunkOrigin::default().to_full(-5), -5);
    assert_eq!(ChunkOrigin::default(), ChunkOrigin::new(0));
    assert!(ChunkOrigin::new(P31) < ChunkOrigin::new(P32));
}

#[test]
fn merged_bound_keeps_i32_values() {
    for value in [i32::MIN, -1, 0, 1, i32::MAX] {
        assert_eq!(merged_bound_i32(SubjectPos::from(value)), value);
    }
}

// The rows' positions (Owner 2026-11-30 Q-LS-OUT=A): row 0 holds NCBI's `TSeqPos` and
// `TSignedSeqPos` (`int`) and prints its `TSeqPos` plus 1 in an `int` (N5 2147484199 ->
// -2147483096, N6 2147483647 -> -2147483648); every other row keeps its value at and past 2^31
// and 2^32.
#[test]
fn align_rows_hold_the_query_in_ncbis_int_and_the_subject_at_its_value() {
    assert_eq!(AlignRow::of(0), AlignRow::Query);
    assert_eq!(AlignRow::of(1), AlignRow::Subject);
    assert_eq!(AlignRow::of(2), AlignRow::Subject);
    let (query, subject) = (AlignRow::Query, AlignRow::Subject);
    for pos in [
        0,
        1,
        599,
        P31 - 1,
        P31,
        P32 - 1,
        P32,
        P32 + 5,
        (1 << 33) + 5,
    ] {
        assert_eq!(query.seq_pos(pos), pos % P32, "{pos}");
        assert_eq!(subject.seq_pos(pos), pos, "{pos}");
        assert_eq!(subject.one_based(pos), pos as i64 + 1, "{pos}");
        assert_eq!(
            query.signed_pos(pos as i64),
            i64::from(pos as u32 as i32),
            "{pos}"
        );
        assert_eq!(subject.signed_pos(pos as i64), pos as i64, "{pos}");
    }
    // The stop of 0 less 1 (an HSP of length 0 at position 0): TSeqPos 2^32 - 1 and int -1.
    assert_eq!(query.seq_pos(u64::MAX), P32 - 1);
    assert_eq!(query.signed_pos(-1), -1);
    assert_eq!(subject.signed_pos(-1), -1);
    assert_eq!(subject.seq_pos(u64::MAX), u64::MAX);
    // A stop where an interval runs backwards (from 100 to 98: a length of 2^32 - 1): its `to` in
    // either row; else the row's own.
    for row in [query, subject] {
        assert_eq!(row.seq_stop(100 + (P32 - 1) - 1, true), 98);
    }
    assert_eq!(subject.seq_stop(P32 + 98, false), P32 + 98);
    assert_eq!(query.seq_stop(P32 + 98, false), 98);
    // Printed: 0 for both -1 sentinels.
    assert_eq!(query.one_based(P32 - 1), 0);
    assert_eq!(query.one_based(u64::MAX), 0);
    assert_eq!(subject.one_based(u64::MAX), 0);
    // The query's NCBI ints: to 2^31 - 1 its values, from 2^31 - 1 (printed 2^31) negative.
    let cases = [
        (0, 1),
        (2_147_483_600, 2_147_483_601),
        (P31 - 2, i32::MAX),
        (P31 - 1, i32::MIN),
        (2_147_484_199, -2_147_483_096),
        (2_147_484_239, -2_147_483_056),
        (P32 - 2, -1),
        (P32, 1),
    ];
    for (pos, printed) in cases {
        assert_eq!(query_one_based(pos), printed, "{pos}");
        assert_eq!(query.one_based(pos), i64::from(printed), "{pos}");
    }
    // NCBI's int of the screen arithmetic (N5's first right edge 2147483600 - 1 + 60).
    assert_eq!(query.signed_pos(2_147_483_600 - 1 + 60), -2_147_483_637);
    assert_eq!(query.seq_pos(-2_147_483_637i64 as u64), 2_147_483_659);
    assert_eq!(query.one_based(2_147_483_659), -2_147_483_636);
}

// The sizes of the types that hold a `SubjectPos` or another 64-bit position of a long subject,
// the first check of their memory (DESIGN_LS 4.5): each against dev b61b9b11c2 (2026-12-04,
// measured by `size_of` in a test build of it). HspRecord 96 -> 104, SubjectRecord 48 -> 56,
// XmlHsp 112 -> 120 (their position fields from `i32`), SamSequence 88 -> 96 (its `record`, a
// SamId that holds a SubjectRecord, and its `length` from `u32`; its `key`, a SamKey of 24
// bytes, is dev's); XmlHit 96 and Segments 72 unchanged (XmlHit's length fills a padding;
// Segments' starts grow from 4 to 8 bytes each in its `Vec`); SequenceBlock 136 -> 152
// (`checked_length`, once per block, not per sequence); XChecked 24 -> 32 (once per search).
// The query-anchored reports (outfmt 1-4): Segment stays 20 (subject offsets relative to the
// HSP's 64-bit `subject_origin`, wide jumps in `Hsps::wide_subjects`), Mask stays 12 (`(u32, u32,
// i8)` as in dev; query and database masks are 32-bit positions), `aln_mix::MixMatch` shrinks from
// 48 to 36 (query_anchored/tests.rs); per-line and per-insertion entries of a row (`scrn_lefts` /
// `scrn_rights` 4, inserts 12 bytes, with cold 64-bit overflow queues) and `Denseg::starts` (4
// bytes per cell plus one `u64` origin per row and cold `wide_starts`) keep dev sizes.
#[cfg(target_pointer_width = "64")]
#[test]
fn widened_types_have_the_measured_sizes() {
    use std::mem::size_of;
    assert_eq!(size_of::<ChunkOrigin>(), 8);
    assert_eq!(size_of::<crate::report::record::HspRecord<'_>>(), 104);
    assert_eq!(size_of::<crate::report::record::SubjectRecord<'_>>(), 56);
    assert_eq!(size_of::<crate::report::sam::SamSequence<'_>>(), 96);
    assert_eq!(
        size_of::<crate::report::blast_xml::records::XmlHit<'_>>(),
        96
    );
    assert_eq!(
        size_of::<crate::report::blast_xml::records::XmlHsp<'_>>(),
        120
    );
    assert_eq!(size_of::<crate::report::serial::seqalign::Segments>(), 72);
    assert_eq!(size_of::<crate::report::query_anchored::Segment>(), 20);
    assert_eq!(size_of::<crate::report::query_anchored::Mask>(), 12);
    assert_eq!(size_of::<crate::seqdb::volume::SequenceBlock>(), 152);
    assert_eq!(
        size_of::<crate::algorithm::common::database::XChecked>(),
        32
    );
}
