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

// The sizes of the types that hold a `SubjectPos` or another 64-bit position of a long subject,
// the first check of their memory (DESIGN_LS 4.5): each against dev 31bf4cd43e (2026-12-01).
// HspRecord 96 -> 104, SubjectRecord 48 -> 56, SamSequence 72 -> 80, XmlHsp 112 -> 120 (their
// position fields from `i32`); XmlHit 96 and Segments 72 unchanged (XmlHit's length fills a
// padding; Segments' starts grow from 4 to 8 bytes each in its `Vec`); SequenceBlock 136 -> 152
// (`checked_length`, once per block, not per sequence); XChecked 24 -> 32 (once per search).
// The query-anchored reports (outfmt 1-4): Segment 20 -> 32 (its subject `Option<u32>` ->
// `Option<u64>`, one per HSP segment), Mask 12 -> 24 (`(u32, u32, i8)` -> `(u64, u64, i8)`, one
// per mask of a section); `aln_mix::MixMatch` 48 -> 56 (query_anchored/tests.rs); per-line and
// per-insertion entries of a row (`scrn_lefts` / `scrn_rights` 4 -> 8, `HspRow` screens 8 -> 16,
// inserts 12 -> 16 bytes); `MixSegment` 32 and `HspRow` 40 unchanged.
#[cfg(target_pointer_width = "64")]
#[test]
fn widened_types_have_the_measured_sizes() {
    use std::mem::size_of;
    assert_eq!(size_of::<ChunkOrigin>(), 8);
    assert_eq!(size_of::<crate::report::record::HspRecord<'_>>(), 104);
    assert_eq!(size_of::<crate::report::record::SubjectRecord<'_>>(), 56);
    assert_eq!(size_of::<crate::report::sam::SamSequence<'_>>(), 80);
    assert_eq!(
        size_of::<crate::report::blast_xml::records::XmlHit<'_>>(),
        96
    );
    assert_eq!(
        size_of::<crate::report::blast_xml::records::XmlHsp<'_>>(),
        120
    );
    assert_eq!(size_of::<crate::report::serial::seqalign::Segments>(), 72);
    assert_eq!(size_of::<crate::report::query_anchored::Segment>(), 32);
    assert_eq!(size_of::<crate::report::query_anchored::Mask>(), 24);
    assert_eq!(size_of::<crate::seqdb::volume::SequenceBlock>(), 152);
    assert_eq!(
        size_of::<crate::algorithm::common::database::XChecked>(),
        32
    );
}
