//! The query-anchored section of BLASTX's ungapped HSPs of length 0 (line RG T3c after dev's X2g). Four
//! tests each compare a recorded section of NCBI BLAST+ 2.17.0, the case of its name in
//! `LOSAT/tests/unit/query_anchored_cases/x2g.tsv`, where a comment says what it shows; the others
//! ask the merge and the writer of such HSPs.

use super::tests_recorded::{case, check, code, Case, Probe};
use super::*;
use crate::algorithm::tblastx::report::DisplayCode;

#[test]
fn blastx_hsp_of_length_0_joins_the_frame_plus_one_group() {
    check(
        "x2g",
        "blastx_hsp_of_length_0_joins_the_frame_plus_one_group",
    );
}

#[test]
fn blastx_hsp_of_length_0_on_a_query_row_after_row_0_ends_the_flat_group() {
    check(
        "x2g",
        "blastx_hsp_of_length_0_on_a_query_row_after_row_0_ends_the_flat_group",
    );
}

#[test]
fn blastx_hsp_of_length_0_alone_writes_no_line() {
    check("x2g", "blastx_hsp_of_length_0_alone_writes_no_line");
}

#[test]
fn blastx_hsp_of_length_0_alone_writes_no_line_flat() {
    check("x2g", "blastx_hsp_of_length_0_alone_writes_no_line_flat");
}

/// The probe f0616 and its HSPs (of format 1).
fn f0616() -> Case {
    case(
        "x2g",
        "blastx_hsp_of_length_0_joins_the_frame_plus_one_group",
    )
}

/// An HSP of BLASTX: the subject's OID, qstart, qend, sstart, send, the query's frame in its record
/// and the BTOP (empty for an HSP of length 0).
type BlastxRow = (u32, u32, u32, u32, u32, i8, &'static str);

/// The section's HSPs `rows` of a query of `query_len` nucleotides.
fn subject_hsps(query_len: usize, rows: &[BlastxRow]) -> Hsps {
    subject_hsps_at(query_len, rows, 0)
}

/// `subject_hsps` with each subject start moved by `subject_offset` (`Probe::hsps_at`).
fn subject_hsps_at(query_len: usize, rows: &[BlastxRow], subject_offset: u64) -> Hsps {
    let probe = Probe {
        program: "blastx".to_string(),
        query: (vec![b'N'; query_len], "Query_1".to_string()),
        subjects: Vec::new(),
        masks: Vec::new(),
        query_code: Some(code(1)),
        subject_code: None,
        own: None,
    };
    let rows: Vec<_> = rows
        .iter()
        .map(|&(subject, qs, qe, ss, se, qframe, btop)| (subject, qs, qe, ss, se, qframe, 0, btop))
        .collect();
    probe.hsps_at(&rows, subject_offset)
}

/// `Probe` whose merged groups of `ends` (their indexes in `K_FRAME_CONVERSION`) end at a read of
/// their rows' letters that throws, with where (`Sequences::group_end`, blast_formatter's
/// `LetterCache::display_end`).
struct Unread<'p> {
    probe: &'p Probe,
    ends: &'static [(usize, GroupEnd)],
}

impl Sequences for Unread<'_> {
    fn rows_match(&self, a: SeqKey, b: SeqKey) -> bool {
        self.probe.rows_match(a, b)
    }

    fn letters(&self, seq: SeqKey, from: u64, to: u64, out: &mut Vec<u8>) {
        self.probe.letters(seq, from, to, out);
    }

    fn label(&self, seq: SeqKey, out: &mut Vec<u8>) {
        self.probe.label(seq, out);
    }

    fn masks(&self, seq: SeqKey, out: &mut Vec<Mask>) {
        self.probe.masks(seq, out);
    }

    fn genetic_code(&self, master: bool) -> Option<DisplayCode> {
        self.probe.genetic_code(master)
    }

    fn group_end(&self, group: usize) -> Option<GroupEnd> {
        self.ends
            .iter()
            .find(|&&(at, _)| at == group)
            .map(|&(_, end)| end)
    }
}

// Review r3 M1 of D64-x5 (line WQA, agent I-D64x5w2, 2026-12-23; NCBI BLAST+ 2.17.0's bytes: rows
// tx_ord_q1r_1 and bp_ord_q1r_1 of tests/blast_formatter/cases.d/d64-x5.tsv): a merged group whose display
// throws at a read of its rows' letters writes its heading alone (the group's `catch`), the other
// groups as without it (f0616.d.nd0.f1 with the groups of frames +3 and -1 unread; -1's at the
// read of an insertion of its first line, `GroupEnd::Block(0)`, D64-insreads).
#[test]
fn a_group_whose_read_throws_writes_its_heading_alone() {
    let f0616 = f0616();
    let hsps = f0616.probe.hsps(&f0616.rows);
    let view = View {
        identity: true,
        anchored: true,
        html: false,
    };
    let sequences = Unread {
        probe: &f0616.probe,
        ends: &[(2, GroupEnd::Prepare(1)), (3, GroupEnd::Block(0))],
    };
    let mut out = Vec::new();
    write_section(&mut out, view, 60, &hsps, &sequences).expect("the section");
    assert_eq!(
        String::from_utf8(out).expect("ASCII"),
        r#"
For reading frame +1 of query sequence:

Query_1  13  QFTARHRC  36
0        3   R.        4
0        7   EY        8
0        9          .  9
0        10       .    10
0        3         .   3

For reading frame +3 of query sequence:

For reading frame -1 of query sequence:

For reading frame -2 of query sequence:

Query_1  49  KLLLCTGALQ  20
0        3   RFMM        6
0        6           ME  7
0        9       .       9

For reading frame -3 of query sequence:

Query_1  45  CYYAPVPCSELFC  7
0        9          .H.     11
0        9   .H             10
0        8              Y.  9
0        8    .             8

"#
    );
}

// D64-insreads (line WQA, agent I-D64ins2, 2026-12-24; NCBI BLAST+ 2.17.0's bytes: row
// bp_ins1900_d10_1 of tests/blast_formatter/cases.d/d64-insreads.tsv): a merged group whose display
// throws at the read of an insertion of its line of index k (`GroupEnd::Block(k)`) writes its
// heading and its lines before that one (NCBI builds each line in a string of its own before it
// writes it; the group's `catch` takes the throw), the other groups as without it
// (f0616.d.nd0.f1 at 4 columns a line, frame -2's 10 columns in 3 lines, its lines from the second
// on left out).
#[test]
fn a_group_whose_insertion_read_throws_writes_its_lines_before_it() {
    let f0616 = f0616();
    let hsps = f0616.probe.hsps(&f0616.rows);
    let view = View {
        identity: true,
        anchored: true,
        html: false,
    };
    let write = |ends: &'static [(usize, GroupEnd)]| {
        let sequences = Unread {
            probe: &f0616.probe,
            ends,
        };
        let mut out = Vec::new();
        write_section(&mut out, view, 4, &hsps, &sequences).expect("the section");
        String::from_utf8(out).expect("ASCII")
    };
    let whole = write(&[]);
    let heading = "For reading frame -2 of query sequence:\n\n";
    let from = whole.find(heading).expect("frame -2") + heading.len();
    let next = from + whole[from..].find("For reading frame").expect("frame -3");
    let first_line = from + whole[from..].find("\n\n").expect("its first line") + 2;
    assert!(first_line < next, "frame -2 has more than one line");
    let expected = format!("{}{}", &whole[..first_line], &whole[next..]);
    assert_eq!(write(&[(4, GroupEnd::Block(1))]), expected);
    // `Block(0)`: the heading alone.
    let expected = format!("{}{}", &whole[..from], &whole[next..]);
    assert_eq!(write(&[(4, GroupEnd::Block(0))]), expected);
}

// Review r3 M1 of D64-x5 (line WQA, agent I-D64x5w2, 2026-12-23): `group_ends` (was
// `unread_groups`) asks each merged group's map once, in the merge's order, and lists the groups
// whose display ends at a read that throws, with where; an error of the question is the result; a
// section without HSPs (no alignment shown) asks nothing.
#[test]
fn group_ends_lists_the_groups_whose_read_throws() {
    let f0616 = f0616();
    let hsps = f0616.probe.hsps(&f0616.rows);
    let mut asked = 0;
    let ends = group_ends(&hsps, false, |_| {
        asked += 1;
        Ok::<_, ()>(match asked {
            2 => Some(GroupEnd::Prepare(1)),
            3 => Some(GroupEnd::Block(1)),
            _ => None,
        })
    });
    assert_eq!(
        ends,
        Ok(vec![(2, GroupEnd::Prepare(1)), (3, GroupEnd::Block(1))])
    );
    assert_eq!(asked, 5);
    assert_eq!(
        group_ends(&hsps, false, |_| Err::<Option<GroupEnd>, _>("refused")),
        Err("refused")
    );
    let none = group_ends(
        &Hsps::of_translated_query(0),
        false,
        |_| -> Result<Option<GroupEnd>, ()> { panic!("a section without HSPs reads nothing") },
    );
    assert_eq!(none, Ok(Vec::new()));
}

// Review r4 N1 of D64-x5 (line WQA, agent I-D64x5x, 2026-12-23): the anchored views' map
// (outfmt 1 and 2, anchored on the query's row by `SetAnchor`, showalign.cpp:1206-1208) reads no
// letter of a row where the query's row has a gap: `GetWholeAlnSeqString` records that insertion
// (alnvec.cpp:252-275), whose letters the display reads later, block by block; the flat views' map
// reads every segment. The segments of the Dense-seg of
// tests/blast_formatter/in/bp_ins1900_c3050.asn: q2 0..99 = q1 0..99, q1 100..1999 against a
// query gap, q2 100..199 = q1 2000..2099.
#[test]
fn the_anchored_views_read_no_insertion_before_the_group_s_lines() {
    let ds = Denseg {
        ids: vec![SeqKey::Query, SeqKey::Subject(0)],
        lens: vec![100, 1900, 100],
        starts: vec![0, 0, DENSEG_GAP, 100, 100, 2000],
        wide: WidePositions::default(),
        plus: vec![true; 2],
        widths: Vec::new(),
    };
    let reads = |anchored: bool| -> Vec<Vec<(u64, u64)>> {
        let mut buffers = aln_vec::MapBuffers::default();
        let map = group_map(&ds, &mut buffers, anchored).expect("a map");
        (0..2)
            .map(|row| {
                let mut reads = Vec::new();
                map.seq_string_reads(row, |from, to| {
                    reads.push((from, to));
                    Ok::<_, ()>(())
                })
                .expect("no read fails");
                reads
            })
            .collect()
    };
    let query = vec![(0, 99), (100, 199)];
    assert_eq!(
        reads(false),
        [query.clone(), vec![(0, 99), (100, 1999), (2000, 2099)]]
    );
    assert_eq!(reads(true), [query, vec![(0, 99), (2000, 2099)]]);
}

// Probes `p0006.d.nd0` (all four views; 98 of the grid's 277 searches): an HSP of length 0 whose query row starts at
// a codon of an HSP of the query's frame +1 splits that HSP's segment at a length of 0, where NCBI BLAST+ frees
// the segment it still walks and crashed (SIGSEGV) in every such probe; one in a frame +1 gap or past the HSP, or
// at a nucleotide of another frame (a query row of its own), does not.
#[test]
fn blastx_hsp_of_length_0_at_a_codon_of_frame_plus_one_frees_the_segment() {
    // The query ATGGCTAAACGTCTGGAATTCTCTGCAGGTACCGGATCC, the subject MAKRLEFSAGTG.
    let hsps = |rows: &[BlastxRow]| subject_hsps(39, rows);
    let frees = |zero: BlastxRow| {
        super::section_frees(&hsps(&[(0, 1, 30, 1, 10, 1, "10"), zero])).expect("a merge")
    };
    // Frame +1 at nucleotide 7 (a codon start inside 1-30), frame -1 from nucleotide 13 (its row (12, 11)).
    assert!(frees((0, 7, 6, 4, 3, 1, "")));
    assert!(frees((0, 12, 13, 4, 3, -1, "")));
    // Frame +2 at 8 (a query row of frame 2), frame +1 at 31 (past the HSP).
    assert!(!frees((0, 8, 7, 4, 3, 2, "")));
    assert!(!frees((0, 31, 30, 4, 3, 1, "")));
    // Without an HSP of length 0 nothing is merged.
    assert!(!super::section_frees(&hsps(&[(0, 1, 30, 1, 10, 1, "10")])).expect("no merge"));
}

// Review 3 of T3c, D1 (the 8 differences of its seed-11 fuzz: cases r11_001 and r11_019, `-strand minus -num_descriptions 0`,
// formats 1 to 4): the first frame group holds the HSPs of length 0 alone (in f3147 below the frame +1 HSPs too), each a
// segment of length 0 of the query's row of its own frame (`x_SetSeqFrame`). `FillUnalignedRegions`
// fills a row from the end of its previous segment, the own start of a segment of length 0, so `seg` stored in `row->SetStarts()`
// at `new_start` (alnsegments.cpp:323) replaces the row's `CRef` of it. Official NCBI BLAST+ 2.17.0 exits 139 (SIGSEGV) where that
// was the last `CRef` and `m_Segments` still lists the segment (valgrind: invalid reads in `x_CreateDenseg` of a block
// "free'd by `FillUnalignedRegions`"): in r11_001 the segment of the HSP at qstart 86, the second of its frame 2 row (the
// first, of the HSP at 59, is `x_Merge`'s last), in r11_019 that of the HSP at 136. NCBI exits 0 where the replaced
// segment is `x_Merge`'s last (`seg`, alnmerger.cpp:161, alive until `x_CreateDenseg` has returned: r21_173, r21_322,
// r21_381, and f3147's at query offset 0) or no fill follows a segment of length 0 (r21_470: `x_MinimizeGaps` makes one
// segment of the frame 0 row's two, which both their starts hold). r41_079 (review 4 of T3c) adds the default strand: the
// one replacement of its run, in the first group of its query q1, is of `x_Merge`'s last segment (official NCBI BLAST+
// 2.17.0 under gdb: 18 calls of `FillUnalignedRegions`, one write over an existing start, no free).
#[test]
fn blastx_fill_after_a_segment_of_length_0_frees_its_last_reference() {
    let frees = |query_len: usize, rows: &[BlastxRow]| {
        super::section_frees(&subject_hsps(query_len, rows)).expect("a merge")
    };
    // r11_001 (NCBI exit 139, 20 invalid reads)
    assert!(
        frees(
            229,
            &[
                (0, 86, 87, 88, 87, -3, ""),
                (2, 113, 114, 13, 12, -3, ""),
                (3, 185, 186, 6, 5, -3, ""),
                (3, 99, 100, 7, 6, -2, ""),
                (3, 59, 60, 53, 52, -3, "")
            ]
        ),
        "r11_001"
    );
    // r11_019, its second query (NCBI exit 139, 10 invalid reads)
    assert!(
        frees(
            232,
            &[
                (3, 136, 137, 92, 91, -1, ""),
                (3, 136, 137, 92, 91, -1, ""),
                (3, 184, 185, 90, 89, -1, ""),
                (2, 139, 140, 63, 62, -1, "")
            ]
        ),
        "r11_019"
    );
    // r21_470 (NCBI exit 0, valgrind clean)
    assert!(
        !frees(
            123,
            &[
                (0, 31, 32, 14, 13, -3, ""),
                (0, 60, 61, 8, 7, -1, ""),
                (1, 78, 79, 8, 7, -1, "")
            ]
        ),
        "r21_470"
    );
    // r21_173 (NCBI exit 0)
    assert!(
        !frees(
            49,
            &[
                (1, 49, 50, 13, 12, -1, ""),
                (2, 25, 26, 20, 19, -1, ""),
                (2, 25, 26, 20, 19, -1, "")
            ]
        ),
        "r21_173"
    );
    // r21_322 (NCBI exit 0)
    assert!(
        !frees(
            100,
            &[(1, 74, 75, 58, 57, -3, ""), (1, 23, 24, 35, 34, -3, "")]
        ),
        "r21_322"
    );
    // r21_381 (NCBI exit 0)
    assert!(
        !frees(
            128,
            &[(0, 79, 80, 22, 21, -2, ""), (2, 37, 38, 4, 3, -2, "")]
        ),
        "r21_381"
    );
    // x2g f3147, the frame +1 HSPs and one of length 0 at query offset 0 (NCBI exit 0, valgrind clean)
    assert!(
        !frees(
            51,
            &[
                (0, 37, 42, 1, 2, 1, "VL1"),
                (0, 22, 27, 13, 14, 1, "1RK"),
                (0, 28, 30, 2, 2, 1, "1"),
                (0, 37, 39, 13, 13, 1, "1"),
                (0, 1, 0, 11, 10, 1, "")
            ]
        ),
        "f3147"
    );
    // r41_079 q1 (default strand; NCBI exit 0, valgrind clean): the fill replaces `x_Merge`'s last segment
    assert!(
        !frees(
            74,
            &[
                (1, 31, 45, 31, 35, 1, "1HTLMLW1"),
                (1, 31, 36, 23, 24, 1, "1HN"),
                (1, 40, 48, 6, 8, 1, "LI1EK"),
                (1, 34, 45, 16, 19, 1, "1LNLR1"),
                (1, 31, 33, 34, 34, 1, "1"),
                (1, 34, 36, 3, 3, 1, "1"),
                (1, 31, 51, 9, 15, 1, "WYHYLVLKCMEQIL"),
                (1, 64, 72, 12, 14, 1, "RKKM1"),
                (1, 40, 48, 20, 22, 1, "LMCAED"),
                (1, 55, 60, 14, 15, 1, "EQVL"),
                (0, 28, 39, 6, 9, 1, "2HKLI"),
                (0, 31, 36, 10, 11, 1, "2"),
                (0, 31, 33, 17, 17, 1, "1"),
                (0, 31, 33, 23, 23, 1, "1"),
                (0, 52, 60, 1, 3, 1, "ST1VI"),
                (0, 46, 51, 2, 3, 1, "2"),
                (0, 24, 25, 3, 2, -3, ""),
                (0, 52, 54, 25, 25, 1, "1"),
                (0, 49, 51, 26, 26, 1, "1")
            ]
        ),
        "r41_079"
    );
}

// A fill that writes at a start where its row's map still holds the replaced segment at another start frees nothing
// (`Mix::held` scans every row's map, not only `x_Merge`'s `seg`): where a run of `x_MinimizeGaps` ends at a segment
// that shares a row with an earlier one, each new segment is bound at the starts of both on that row
// (alnsegments.cpp:478-480, :526), and `FillUnalignedRegions` can write at the earlier one (:317, :323). Here one frame +1
// HSP whose subject has inserted letters on either side of a query letter that it lacks (BTOP "-KA--K", an insertion
// next to a deletion): the subject row's two one-letter segments, in one run, become one segment bound at subject
// offsets 29 and 30, and the fill of the subject row writes at 29. A synthetic HSP: about 26,000 searches of the
// probe sets of reviews 3 and 4 and the outfmt 1 to 4 fixture rows met no such replacement.
#[test]
fn blastx_fill_at_a_start_that_its_row_still_holds_elsewhere_frees_nothing() {
    let hsps = subject_hsps(53, &[(0, 7, 48, 27, 42, 1, "3-KA--K5A--K-K4")]);
    assert!(matches!(super::aln_mix::merge(&hsps, &[0]), Ok(Some(_))));
}

// The merge drops a row that holds no start (`x_CreateDenseg`'s removal of empty rows,
// `aln_mix::Mix::create_denseg`) while the rows it keeps hold subject starts that 32 bits do not
// hold, which move with their cells to the kept rows (review R3-3 L2, line RG-D2 item ls). The
// frame +1 group of f0616.d.nd0 (`blastx_hsp_of_length_0_joins_the_frame_plus_one_group`: its 5
// HSPs of frame +1 and the HSP of length 0, merged as 8 rows, one without a start) with the
// subject moved by 2^32 - 8 (starts below and at or past `NARROW_ESCAPE`) and by 2^33 (every
// subject start escaped) merges as the unmoved subject does, each subject start moved by as much.
#[test]
fn a_merge_that_drops_an_empty_row_keeps_the_escaped_subject_starts() {
    let merged = |offset: u64| {
        let rows = [
            (0, 49, 50, 3, 2, -2, ""),
            (0, 34, 36, 9, 9, 1, "1"),
            (0, 13, 18, 3, 4, 1, "QR1"),
            (0, 28, 30, 10, 10, 1, "1"),
            (0, 13, 18, 7, 8, 1, "QEFY"),
            (0, 31, 33, 3, 3, 1, "1"),
        ];
        let (mut groups, frames) =
            merge_groups(&subject_hsps_at(56, &rows, offset)).expect("the merge");
        assert_eq!((groups.len(), frames), (1, 1), "offset {offset}");
        groups.pop().expect("the frame +1 group").1
    };
    let near = merged(0);
    for offset in [(1 << 32) - 8, 1 << 33] {
        let far = merged(offset);
        let context = format!("offset {offset}");
        assert_eq!(
            (&far.ids, &far.lens, &far.plus, &far.widths),
            (&near.ids, &near.lens, &near.plus, &near.widths),
            "{context}"
        );
        let rows = near.ids.len();
        let expected: Vec<SubjectPos> = near
            .full_starts()
            .iter()
            .enumerate()
            .map(|(cell, &start)| match near.ids[cell % rows] {
                SeqKey::Subject(_) if start >= 0 => start + offset as SubjectPos,
                _ => start,
            })
            .collect();
        assert_eq!(far.full_starts(), expected, "{context}");
        assert!(
            far.starts
                .contains(&crate::core::subject_pos::NARROW_ESCAPE),
            "{context}"
        );
    }
}
