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
