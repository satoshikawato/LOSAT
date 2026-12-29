use std::path::Path;

use super::*;
use crate::blastinput::db_mask::MaskKind;
use crate::seqdb::{MaskRanges, SeqDb, SeqType};

fn mask_prot_v4() -> SeqDb {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db/mask_prot_v4");
    SeqDb::open(path.to_str().unwrap(), SeqType::Protein).unwrap()
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1518-1539
// The mask letter covers each mask inside the sequence; a mask past the end is cut there, and
// the masks from the first that starts at or past the end on are not read.
#[test]
fn hard_masked_residues_are_x() {
    let mut residues = vec![1u8; 10];
    mask_protein_letters(&mut residues, &[(0, 0), (2, 4), (6, 20)]);
    assert_eq!(residues, [1, 1, 21, 21, 1, 1, 21, 21, 21, 21]);
    let mut residues = vec![1u8; 4];
    mask_protein_letters(&mut residues, &[(1, 2), (4, 6), (0, 1)]);
    assert_eq!(residues, [1, 21, 1, 1]);
    let mut residues = vec![1u8; 4];
    mask_protein_letters(&mut residues, &[]);
    assert_eq!(residues, [1; 4]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1586-1601
// The closed range `[offset, end]` of an HSP meets a mask that starts at its end (one past its
// last letter); an empty mask holds no letter.
#[test]
fn shown_masks_meet_the_closed_range_of_an_hsp() {
    let masks = [(10, 20), (21, 30), (5, 5), (0, 2), (40, 50)];
    assert_eq!(
        shown_subject_masks(&masks, &[(2, 10)]),
        [(10, 20)],
        "a mask starting at the HSP's end"
    );
    assert_eq!(
        shown_subject_masks(&masks, &[(1, 10)]),
        [(10, 20), (0, 2)],
        "in the order stored"
    );
    assert_eq!(
        shown_subject_masks(&masks, &[(30, 35)]),
        [(21, 30)].repeat(0)
    );
    assert_eq!(
        shown_subject_masks(&masks, &[(29, 35), (45, 46)]),
        [(21, 30), (40, 50)]
    );
    assert!(shown_subject_masks(&masks, &[]).is_empty());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-311
// A protein's hard chunks start at their range's left; the soft ranges are the complement in
// the order stored.
#[test]
fn plans_of_soft_and_hard_masks() {
    let mut plan = SubjectPlan::default();
    assert_eq!(
        plan.soft(&[(10, 20), (5, 8)], 30),
        [(0, 10), (20, 5), (8, 30)]
    );
    plan.start_hard(&[(0, 4), (10, 20)], 30);
    let mut chunks = Vec::new();
    while let Some(chunk) = plan.next_chunk() {
        chunks.push((chunk.offset, chunk.length, chunk.residual, chunk.full_range));
    }
    assert_eq!(
        chunks,
        [(0, 0, 0, false), (4, 6, 0, false), (20, 10, 0, false)]
    );
    plan.start_hard(&[(10, 30)], 30);
    let chunk = plan.next_chunk().unwrap();
    assert!(chunk.full_range && chunk.length == 10, "{chunk:?}");
    assert!(plan.next_chunk().is_none());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-276 (cited at
// `core::subject_split::HardSplitState::next_chunk`)
// Every chunk goes through the word finder, whatever its length (series NP, M4b-3b): the plan
// gives them all, in order, chunks of no letters and of a negative length (masks sorted by their
// start that overlap or nest) included.
#[test]
fn hard_chunks_are_every_chunk_in_order() {
    let mut plan = SubjectPlan::default();
    let mut chunks = |masks: &[(u32, u32)], length: usize| {
        let mut found = Vec::new();
        plan.start_hard(masks, length);
        plan.hard_chunks(&mut found);
        found
            .iter()
            .map(|chunk| (chunk.offset, chunk.length))
            .collect::<Vec<_>>()
    };
    // The hand masks of p5 (`dbmaskp/edge_tiny.asnt`): masks of one letter at 101 and 104 leave
    // the two letters 102 and 103.
    let tiny = [(101, 102), (104, 105), (200, 202)];
    assert_eq!(
        chunks(&tiny, 250),
        [(0, 101), (102, 2), (105, 95), (202, 48)]
    );
    // Touching masks leave a chunk of no letters, a mask at the start one at 0.
    assert_eq!(
        chunks(&[(30, 60), (60, 90)], 150),
        [(0, 30), (60, 0), (90, 60)]
    );
    assert_eq!(chunks(&[(0, 4), (10, 20)], 30), [(0, 0), (4, 6), (20, 10)]);
    // Overlapping and nested masks.
    assert_eq!(
        chunks(&[(40, 60), (55, 70)], 240),
        [(0, 40), (60, -5), (70, 170)]
    );
    assert_eq!(
        chunks(&[(40, 100), (50, 60)], 240),
        [(0, 40), (100, -50), (60, 180)]
    );
}

// The reader gives each sequence's stored masks as `SeqDb::mask_ranges_at` does, across the
// windows it reads, and its search's kind and algorithm come from the resolved option.
#[test]
fn the_reader_gives_the_stored_masks_of_each_sequence() {
    let db = mask_prot_v4();
    let ids = db.mask_algorithms().unwrap().ids();
    assert!(ids.contains(&21), "{ids:?}");
    for window in [1, 2, 4096] {
        let mut reader = SubjectMasks::with_window(window);
        let mut with_masks = 0;
        for ordinal in (0..db.num_seqs()).chain([1, 0]) {
            let expected = match db.mask_ranges_at(db.locate_oid(ordinal).unwrap(), 21) {
                Ok(MaskRanges::Ranges(ranges)) => ranges,
                other => panic!("{ordinal}: {other:?}"),
            };
            let found = reader
                .of(
                    &db,
                    ordinal,
                    21,
                    crate::algorithm::common::database::search_read_error_of,
                    "BLASTP",
                )
                .unwrap()
                .to_vec();
            assert_eq!(found, expected, "window {window}, sequence {ordinal}");
            with_masks += usize::from(!found.is_empty());
        }
        assert!(with_masks > 0);
    }
    let resolved = ResolvedMask {
        kind: MaskKind::Hard,
        id: 21,
        key: None,
        shown: Vec::new(),
        starts: Default::default(),
        before: Default::default(),
        out_of_order: Default::default(),
        unread: Default::default(),
    };
    let mask = SearchMask::of(Some(&resolved)).unwrap();
    assert_eq!(mask.algo_id, 21);
    assert!(mask.hard());
    assert_eq!(SearchMask::of(None), None);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1518-1539, 1672
// A nucleotide's copied fetch writes ncbi4na B over every masked base after its ambiguities, in
// the order of the protein letters' masks (masks of no letter at 0 skipped, one past the end cut,
// a later mask out of order applied, the masks from the first that starts at or past the end on
// not read); the packed bases stay those the preliminary stage reads.
#[test]
fn hard_masked_bases_are_b_over_the_ambiguities() {
    let store =
        crate::sequence::packed_subject::PackedNucleotide::from_subject_letters(b"ACGTNACGTRACGT")
            .unwrap();
    let letters = |store: &crate::sequence::packed_subject::PackedNucleotide| {
        let mut out = Vec::new();
        store.ascii_into(&mut out);
        String::from_utf8(out).unwrap()
    };
    assert_eq!(letters(&store), "ACGTNACGTRACGT");
    let masked = mask_nucleotide_store(&store, &[(0, 0), (1, 3), (4, 6), (12, 20), (0, 1)]);
    assert_eq!(letters(&masked), "BBBTBBCGTRACBB");
    assert_eq!(masked.packed(), store.packed());
    assert_eq!(masked.len(), store.len());
    // A mask that starts at the end stops the others; no masks change nothing.
    let masked = mask_nucleotide_store(&store, &[(14, 15), (0, 2)]);
    assert_eq!(letters(&masked), "ACGTNACGTRACGT");
    assert_eq!(
        letters(&mask_nucleotide_store(&store, &[])),
        "ACGTNACGTRACGT"
    );
    assert_eq!(HARD_MASK_NUCLEOTIDE_CODE, 14);
}

/// A pairwise row of query `q_idx` with subject rank `s_idx` over the subject's letters
/// `s_start..=s_end` (1-based).
fn row(
    q_idx: u32,
    s_idx: u32,
    s_start: usize,
    s_end: usize,
) -> crate::report::pairwise::PairwiseHit {
    crate::report::pairwise::PairwiseHit::from(crate::common::Hit {
        identity: 100.0,
        length: s_end + 1 - s_start,
        mismatch: 0,
        gapopen: 0,
        q_start: 1,
        q_end: s_end + 1 - s_start,
        s_start,
        s_end,
        e_value: 1e-10,
        bit_score: 50.0,
        num_ident: s_end + 1 - s_start,
        query_frame: 0,
        query_length: 400,
        q_idx,
        s_idx,
        raw_score: 100,
        sort_query_offset: 0,
        sort_query_end: s_end + 1 - s_start,
        sort_subject_offset: s_start - 1,
        sort_subject_end: s_end,
        has_sort_offsets: true,
        gap_info: None,
        num_positives: s_end + 1 - s_start,
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1046-1052 and 1247-1250
// (cited at `shown_db_subject_masks`)
// Two sequences of one Seq-id (ranks 0 and 1, from two databases with parsed Seq-ids): both rows
// of a query show the masks of the later in the rows' order that meet its own HSPs; a sequence
// whose masks meet none of its HSPs replaces nothing; another Seq-id keeps its own; each query
// keeps its own map.
#[test]
fn rows_show_the_masks_of_their_seq_id() {
    let stored: [Vec<(u32, u32)>; 3] = [vec![(150, 190)], vec![(0, 30), (300, 320)], vec![(5, 9)]];
    let keys = |rank: u32| match rank {
        0 | 1 => (None, b"p5".to_vec()),
        _ => (None, b"p6".to_vec()),
    };
    let hits = [
        row(0, 1, 21, 380),
        row(0, 0, 21, 380),
        row(0, 2, 1, 50),
        row(1, 0, 140, 200),
        row(1, 1, 100, 120),
    ];
    let shown = shown_db_subject_masks(
        row_subject_ranges(&hits),
        |rank| stored.get(rank as usize).map(Vec::as_slice),
        keys,
    );
    // Query 0: rank 1's [0, 30) meets its HSP (closed [20, 380]), [300, 320) too; rank 0's
    // [150, 190) comes later and replaces them for both rows.
    assert_eq!(shown.get(&(0, 0)), Some(&vec![(150, 189)]));
    assert_eq!(shown.get(&(0, 1)), Some(&vec![(150, 189)]));
    assert_eq!(shown.get(&(0, 2)), Some(&vec![(5, 8)]));
    // Query 1: rank 0's mask meets its HSP; rank 1's masks meet none of [99, 120], so rank 0's
    // stay for both rows.
    assert_eq!(shown.get(&(1, 0)), Some(&vec![(150, 189)]));
    assert_eq!(shown.get(&(1, 1)), Some(&vec![(150, 189)]));
    // Ranks without a shared Seq-id: each its own (the BL_ORD_ID key of each OID).
    let own = |rank: u32| (None, vec![rank as u8]);
    let shown = shown_db_subject_masks(
        row_subject_ranges(&hits[..2]),
        |rank| stored.get(rank as usize).map(Vec::as_slice),
        own,
    );
    assert_eq!(shown.get(&(0, 1)), Some(&vec![(0, 29), (300, 319)]));
    assert_eq!(shown.get(&(0, 0)), Some(&vec![(150, 189)]));
}

// Line DBID hr2dl, D-13 (cited at `DbRowMasks`): the rows read by rank the stored masks of a
// sequence that alone carries its Seq-align id as its first Seq-id, and the Seq-id map of
// `shown_db_subject_masks` for the others; every (query, rank) shows what the map of all the
// rows gives it, and only the others' are kept by (query, rank).
#[test]
fn row_masks_by_rank_are_those_of_the_seq_id_map() {
    // Ranks 0 and 1 share p5; rank 2's Seq-align id gi9 is rank 4's first Seq-id; rank 3's
    // Seq-align id gi8 is no sequence's first; ranks 4, 5 and 6 are alone with theirs (rank 6
    // without masks).
    let stored: Vec<Vec<(u32, u32)>> = vec![
        vec![(150, 190)],
        vec![(0, 30), (300, 320)],
        vec![(5, 9)],
        vec![(10, 20)],
        vec![(40, 60), (0, 0), (70, 80)],
        vec![(1, 400)],
        Vec::new(),
    ];
    let keys = |rank: u32| -> (Option<Vec<u8>>, Vec<u8>) {
        match rank {
            0 | 1 => (None, b"p5".to_vec()),
            2 => (Some(b"p6".to_vec()), b"gi9".to_vec()),
            3 => (Some(b"p7".to_vec()), b"gi8".to_vec()),
            4 => (None, b"gi9".to_vec()),
            5 => (Some(b"p10".to_vec()), b"p10".to_vec()),
            _ => (None, b"p11".to_vec()),
        }
    };
    let hits = [
        row(0, 1, 21, 380),
        row(0, 0, 21, 380),
        row(0, 2, 1, 50),
        row(0, 4, 50, 75),
        row(0, 3, 1, 50),
        row(0, 5, 100, 120),
        row(0, 6, 1, 50),
        row(1, 0, 140, 200),
        row(1, 1, 100, 120),
        row(1, 2, 1, 50),
        row(1, 4, 1, 30),
        row(1, 5, 1, 20),
        row(1, 4, 75, 90),
    ];
    let map = shown_db_subject_masks(
        row_subject_ranges(&hits),
        |rank| stored.get(rank as usize).map(Vec::as_slice),
        keys,
    );
    let masks = DbRowMasks::new(stored.clone(), row_subject_ranges(&hits), keys);
    for query in 0..2 {
        for rank in 0..8 {
            let ranges: Vec<(usize, usize)> = row_subject_ranges(&hits)
                .filter(|&(q, r, _)| (q, r) == (query, rank))
                .map(|(_, _, range)| range)
                .collect();
            let by_rank: Vec<(i32, i32)> = masks
                .shown(query, rank, ranges.iter().copied())
                .map(|(start, end)| (start as i32, end as i32 - 1))
                .collect();
            let expected = map.get(&(query, rank)).cloned().unwrap_or_default();
            assert_eq!(by_rank, expected, "query {query} rank {rank}");
        }
    }
    // Rank 2 shows rank 4's masks that meet rank 4's HSPs with the query: [40, 60) and
    // [70, 80) with query 0; [70, 80) with query 1 (the second list of rank 4, from 74 on).
    assert_eq!(map.get(&(0, 2)), Some(&vec![(40, 59), (70, 79)]));
    assert_eq!(map.get(&(1, 2)), Some(&vec![(70, 79)]));
    // Rank 4 alone shows its own; rank 5 alone its own; rank 3 and rank 6 none.
    assert_eq!(map.get(&(0, 4)), Some(&vec![(40, 59), (70, 79)]));
    assert_eq!(map.get(&(1, 5)), Some(&vec![(1, 399)]));
    assert_eq!(map.get(&(0, 3)), None);
    assert_eq!(map.get(&(0, 6)), None);
    // Kept by (query, rank): ranks 0, 1 and 2 of both queries (rank 3 shows none).
    assert_eq!(masks.kept_by_seq_id(), 6);
}

// Line RG-KB item 12e (cited at `DbRowMasks`): when every rank is alone with its own Seq-align id
// as its first Seq-id, `DbRowMasks::new` keeps no Seq-id map and skips scanning the HSP iterator;
// `shown` still returns the same masks as `shown_db_subject_masks`.
#[test]
fn all_own_ranks_skip_the_hsp_scan_and_match_the_seq_id_map() {
    let stored = vec![vec![(10, 40), (60, 70)], vec![(100, 130)]];
    let keys = |rank: u32| -> (Option<Vec<u8>>, Vec<u8>) {
        match rank {
            0 => (None, b"p0".to_vec()),
            // `Some` with equal bytes (e.g., ASCII case difference): still alone with its own id.
            _ => (Some(b"p1".to_vec()), b"p1".to_vec()),
        }
    };
    let hits = [row(0, 0, 1, 20), row(0, 1, 91, 140), row(1, 0, 61, 80)];
    let mut hsp_reads = 0usize;
    let masks = DbRowMasks::new(
        stored.clone(),
        row_subject_ranges(&hits).inspect(|_| hsp_reads += 1),
        keys,
    );
    assert_eq!(hsp_reads, 0);
    assert_eq!(masks.kept_by_seq_id(), 0);
    let map = shown_db_subject_masks(
        row_subject_ranges(&hits),
        |rank| stored.get(rank as usize).map(Vec::as_slice),
        keys,
    );
    for query in 0..2 {
        for rank in 0..2 {
            let ranges: Vec<(usize, usize)> = row_subject_ranges(&hits)
                .filter(|&(q, r, _)| (q, r) == (query, rank))
                .map(|(_, _, range)| range)
                .collect();
            let got: Vec<(i32, i32)> = masks
                .shown(query, rank, ranges.iter().copied())
                .map(|(start, end)| (start as i32, end as i32 - 1))
                .collect();
            let expected = map.get(&(query, rank)).cloned().unwrap_or_default();
            assert_eq!(got, expected, "query {query} rank {rank}");
        }
    }
}
