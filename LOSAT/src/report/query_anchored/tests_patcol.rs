//! PHI-BLAST's `pattern` row in the query-anchored formats (line DBID-HLB item hlb-phiout,
//! `prepare_rows`, `display_row_data_set`): the ids' column is at least `pattern` wide where the
//! pattern meets a row (`maxIdLen` over the feature ids, showalign.cpp:1369-1378), so rows of
//! ids shorter than 7 letters (`qxy`, `ABCD` under `-parse_deflines`) start where NCBI's do; and
//! a subject's row whose Seq-id matches the query's (the query's record read as a subject too)
//! has the pattern row below it (`x_GetQueryFeatureList` over every row, showalign.cpp:4349-4389;
//! `x_PrintFeatures` after a subject's row, showalign.cpp:1535-1537), but not a row that the
//! pattern's positions do not reach (`GetAlnPosFromSeqPos` -1). The expected bytes are
//! NCBI BLAST+ 2.17.0's `psiblast -parse_deflines -phi_pattern nglst.pat -num_iterations 1
//! -outfmt 2`: of the query `qxy` against the subjects `ABCD`, and against its own record; on a
//! subject's row that ends before the pattern, where NCBI writes one byte before its feature's
//! string, they are LOSAT's (PD-LOSAT-NCBI-DEFECTS exception #2276).

use super::aln_vec::{AlnMap, MapBuffers};
use super::{display_rows, prepare_rows, Denseg, Mask, SeqKey, Sequences, View, DENSEG_GAP};
use crate::core::subject_pos::WidePositions;
use crate::report::pairwise::psiblast_round::phi_round::PatternRow;

/// The query `qxy`'s first 65 residues, which hold the pattern N-G-L-S-T at 30..=34.
const QUERY: &[u8] = b"SANDHGETVHNGVMANDWNGPWARTVPHAWNGLSTLKGSCWHDAKWWHPHYVIFADCRIISKYSG";

/// The query and one subject of the query's letters, labelled `subject_label`, whose Seq-id
/// matches the query's where `same_id`.
struct Rows {
    subject_label: &'static [u8],
    same_id: bool,
}

impl Sequences for Rows {
    fn letters(&self, _seq: SeqKey, from: u64, to: u64, out: &mut Vec<u8>) {
        // A record of the query's letters twice from position 65 on.
        out.extend((from..=to).map(|pos| QUERY[pos as usize % QUERY.len()]));
    }

    fn is_protein(&self, _seq: SeqKey) -> bool {
        true
    }

    fn label(&self, seq: SeqKey, out: &mut Vec<u8>) {
        out.extend_from_slice(match seq {
            SeqKey::Query => b"qxy",
            _ => self.subject_label,
        });
    }

    fn masks(&self, _seq: SeqKey, _out: &mut Vec<Mask>) {}

    fn rows_match(&self, a: SeqKey, b: SeqKey) -> bool {
        a == b || self.same_id
    }
}

/// The outfmt 2 rows (query-anchored, letters) of the whole-length HSP of the query with the
/// subject of `rows`, with the pattern occurrence at 30..=34.
fn outfmt_2_rows(rows: &Rows) -> String {
    outfmt_2_section(rows, &[0])
}

/// The outfmt 2 rows of the HSPs of the query's 65 residues with the subject of `rows` at each of
/// `subject_starts`, one row each, with the pattern occurrence at 30..=34.
fn outfmt_2_section(rows: &Rows, subject_starts: &[u32]) -> String {
    outfmt_2_hsps(rows, 0, subject_starts, (30, 34))
}

/// The outfmt 2 rows of the HSPs of the query's record from `query_start` on, 65 residues, with
/// the subject of `rows` at each of `subject_starts`, one row each, with the pattern occurrence
/// at `from..=to`.
fn outfmt_2_hsps(
    rows: &Rows,
    query_start: u32,
    subject_starts: &[u32],
    (from, to): (u32, u32),
) -> String {
    let ds = Denseg {
        ids: [SeqKey::Query]
            .into_iter()
            .chain(subject_starts.iter().map(|_| SeqKey::Subject(0)))
            .collect(),
        lens: vec![QUERY.len() as u32],
        starts: [query_start]
            .iter()
            .chain(subject_starts)
            .copied()
            .collect(),
        wide: WidePositions::default(),
        plus: vec![true; 1 + subject_starts.len()],
        widths: vec![],
    };
    let mut buffers = MapBuffers::default();
    let mut map = AlnMap::new_in(&ds, &mut buffers).unwrap();
    map.set_anchor(0).unwrap();
    let pattern = PatternRow {
        from,
        to,
        subject_matches: &|_| false,
    };
    let query_length = query_start as usize + QUERY.len();
    let data = prepare_rows(&map, 60, query_length, rows, &pattern).expect("the rows");
    let view = View {
        identity: false,
        anchored: true,
        html: false,
    };
    let mut out = Vec::new();
    display_rows(&mut out, &map, (view, 60), data, rows, &pattern, None).expect("the lines");
    String::from_utf8(out).unwrap()
}

#[test]
fn the_pattern_row_widens_the_ids_column_of_short_ids() {
    // NCBI's post_p5_yx_2_pfu (line DBID-HLB-14 b3), occurrence 1: the ids' column is 7 wide
    // (`pattern`), not 4 (`ABCD`).
    let rows = Rows {
        subject_label: b"ABCD",
        same_id: false,
    };
    let expected = concat!(
        "pattern                                    *****                         \n",
        "qxy      1   SANDHGETVHNGVMANDWNGPWARTVPHAWNGLSTLKGSCWHDAKWWHPHYVIFADCRII  60\n",
        "ABCD     1   SANDHGETVHNGVMANDWNGPWARTVPHAWNGLSTLKGSCWHDAKWWHPHYVIFADCRII  60\n",
        "\n",
        "qxy      61  SKYSG  65\n",
        "ABCD     61  SKYSG  65\n",
        "\n",
    );
    assert_eq!(outfmt_2_rows(&rows), expected);
}

#[test]
fn a_subject_row_of_the_querys_seq_id_has_the_pattern_row_below_it() {
    // The query's record as its own subject under -parse_deflines: NCBI's feature list holds
    // the pattern for both rows; the subject's is written after its row.
    let rows = Rows {
        subject_label: b"qxy",
        same_id: true,
    };
    let expected = concat!(
        "pattern                                    *****                         \n",
        "qxy      1   SANDHGETVHNGVMANDWNGPWARTVPHAWNGLSTLKGSCWHDAKWWHPHYVIFADCRII  60\n",
        "qxy      1   SANDHGETVHNGVMANDWNGPWARTVPHAWNGLSTLKGSCWHDAKWWHPHYVIFADCRII  60\n",
        "pattern                                    *****                         \n",
        "\n",
        "qxy      61  SKYSG  65\n",
        "qxy      61  SKYSG  65\n",
        "\n",
    );
    assert_eq!(outfmt_2_rows(&rows), expected);
}

#[test]
fn a_subject_row_of_the_querys_seq_id_right_of_the_pattern_has_no_pattern_row() {
    // NCBI's psiblast of the query's record of the 65 residues twice, `-query_loc 1-65`, against
    // that record: the second HSP's subject row (66..130) lies right of the pattern's positions
    // (30..=34), whose last has no column on it (`GetAlnPosFromSeqPos` is -1): no pattern row
    // below it.
    let rows = Rows {
        subject_label: b"qxy",
        same_id: true,
    };
    let expected = concat!(
        "pattern                                     *****                         \n",
        "qxy      1    SANDHGETVHNGVMANDWNGPWARTVPHAWNGLSTLKGSCWHDAKWWHPHYVIFADCRII  60\n",
        "qxy      1    SANDHGETVHNGVMANDWNGPWARTVPHAWNGLSTLKGSCWHDAKWWHPHYVIFADCRII  60\n",
        "pattern                                     *****                         \n",
        "qxy      66   SANDHGETVHNGVMANDWNGPWARTVPHAWNGLSTLKGSCWHDAKWWHPHYVIFADCRII  125\n",
        "\n",
        "qxy      61   SKYSG  65\n",
        "qxy      61   SKYSG  65\n",
        "qxy      126  SKYSG  130\n",
        "\n",
    );
    assert_eq!(outfmt_2_section(&rows, &[0, 65]), expected);
}

#[test]
fn a_subject_row_of_the_querys_seq_id_left_of_the_pattern_has_no_pattern_row() {
    // PD-LOSAT-NCBI-DEFECTS exception #2276. The query's record of the 65 residues twice against
    // that record (`-parse_deflines`), pattern occurrence 2 at 95..=99: the HSP of the query's
    // 66..130 with the subject's 1..65, whose subject row ends before the pattern's first
    // position, has no pattern row below that row. The first column there is -1
    // (`GetAlnPosFromSeqPos`), and NCBI's `x_SetFeatureInfo` writes one byte before its string
    // (showalign.cpp:4383-4391, 2962-2964; undefined behaviour, NCBI BLAST+ 2.17.0 aborted in our
    // runs of outfmt 1 and 3); LOSAT writes what NCBI writes where the row lies right of the
    // pattern (`a_subject_row_of_the_querys_seq_id_right_of_the_pattern_has_no_pattern_row`).
    let rows = Rows {
        subject_label: b"qxy",
        same_id: true,
    };
    let expected = concat!(
        "pattern                                     *****                         \n",
        "qxy      66   SANDHGETVHNGVMANDWNGPWARTVPHAWNGLSTLKGSCWHDAKWWHPHYVIFADCRII  125\n",
        "qxy      1    SANDHGETVHNGVMANDWNGPWARTVPHAWNGLSTLKGSCWHDAKWWHPHYVIFADCRII  60\n",
        "\n",
        "qxy      126  SKYSG  130\n",
        "qxy      61   SKYSG  65\n",
        "\n",
    );
    assert_eq!(outfmt_2_hsps(&rows, 65, &[0], (95, 99)), expected);
}

#[test]
fn rows_without_a_feature_keep_the_width_of_their_ids() {
    // `pairwise::PlainRows` (every report but PHI-BLAST's): no feature, no wider column.
    let rows = Rows {
        subject_label: b"ABCD",
        same_id: true,
    };
    let ds = Denseg {
        ids: vec![SeqKey::Query, SeqKey::Subject(0)],
        lens: vec![QUERY.len() as u32],
        starts: vec![0, 0],
        wide: WidePositions::default(),
        plus: vec![true, true],
        widths: vec![],
    };
    let mut buffers = MapBuffers::default();
    let map = AlnMap::new_in(&ds, &mut buffers).unwrap();
    let data = prepare_rows(
        &map,
        60,
        QUERY.len(),
        &rows,
        &crate::report::pairwise::PlainRows,
    )
    .expect("the rows");
    assert_eq!((data.max_id_len, data.features.len()), (4, 0));
}

#[test]
fn a_letter_in_an_insertion_of_the_anchored_map_has_no_alignment_position() {
    // `GetAlnPosFromSeqPos` with its default `eNone`: -1 for a letter within an insert, a
    // segment of the map anchored on the query where the query's row has no letters (the
    // letter's segment has an offset, alnmap.cpp:541-545), so LOSAT gives a pattern whose first
    // letter lies there no feature on that row (`query_feature_columns`); NCBI's
    // `x_GetQueryFeatureList` passes the -1 on to `x_SetFeatureInfo` (showalign.cpp:4383-4393),
    // which writes one byte before its string (undefined behaviour). The query 0..=2, gap,
    // 3..=5; the subject 0..=2, 3..=4 (the insert), 5..=7.
    let ds = Denseg {
        ids: vec![SeqKey::Query, SeqKey::Subject(0)],
        lens: vec![3, 2, 3],
        starts: vec![0, 0, DENSEG_GAP, 3, 3, 5],
        wide: WidePositions::default(),
        plus: vec![true, true],
        widths: vec![],
    };
    let positions = |map: &AlnMap<'_>| -> Vec<i32> {
        (0..8)
            .map(|pos| map.aln_pos_from_seq_pos_none(1, pos))
            .chain([map.aln_pos_from_seq_pos_none(0, 3)])
            .collect()
    };
    let mut buffers = MapBuffers::default();
    let mut map = AlnMap::new_in(&ds, &mut buffers).unwrap();
    // Without an anchor the insert is an alignment segment of its own (columns 3..=4).
    assert_eq!(positions(&map), [0, 1, 2, 3, 4, 5, 6, 7, 5]);
    map.set_anchor(0).unwrap();
    assert_eq!(positions(&map), [0, 1, 2, -1, -1, 3, 4, 5, 3]);
}
