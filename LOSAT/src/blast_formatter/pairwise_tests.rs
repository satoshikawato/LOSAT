use super::*;
use crate::blast_formatter::tabular::LoaderRun;
use crate::core::subject_pos::SubjectPos;

/// `stored_gap_columns` of the row `letters` of `row` on the map that `hsp_core` makes of `ds`
/// (reversed where its first strand is minus).
fn stored_gaps_on_map(ds: &PairDenseg, letters: &[u8], row: usize) -> Vec<u32> {
    let mut scratch = HspScratch::new();
    scratch.denseg.set_pair(
        ds.stored_starts(),
        ds.lens().iter().copied(),
        ds.strands,
        ds.widths,
        ds.first_minus,
    );
    let aln = AlnMap::new_in(&scratch.denseg, &mut scratch.map).expect("a map");
    stored_gap_columns(&aln, letters, row).columns().collect()
}

/// What `validate_object_hits` runs on the HSP of `align` (its Dense-seg `ds`) before the
/// object's first byte, in its order: `hsp_core`, then the roundtrip of its edit script
/// (`HspCore::check_edit_script`), with the rows and lengths that `pairwise_hit` reads of
/// `context`.
fn validate_hsp(
    align: &ReadAlign<'_>,
    ds: &PairDenseg,
    context: &HitContext<'_>,
    scratch: &mut HspScratch,
) -> std::result::Result<(), ReadStop> {
    let rows = (context.rows_nucleotide, context.translated);
    let lengths = [context.query_length, context.subject_length];
    hsp_core(align, ds, rows, lengths, context.table, None, scratch)?
        .check_edit_script(ds, rows, lengths)
}

/// The HSP that the writers read of `align` (`pairwise_hit`) once `validate_object_hits` has
/// checked it (`validate_hsp`): `pairwise_hit` does not check its edit script itself.
fn checked_pairwise_hit(
    align: &ReadAlign<'_>,
    ds: &PairDenseg,
    context: &HitContext<'_>,
    letters: Option<&RowLetters<'_>>,
    scratch: &mut HspScratch,
) -> std::result::Result<PairwiseHit, ReadStop> {
    validate_hsp(align, ds, context, scratch)?;
    pairwise_hit(align, ds, 0, 0, context, letters, scratch)
}

/// `ds` with the starts `starts` (two a segment) and the lengths `lens`, its strands, widths,
/// kind and order kept.
fn with_segments(ds: &PairDenseg, starts: &[SubjectPos], lens: &[u32]) -> PairDenseg {
    let mut other = PairDenseg::new(starts, lens.iter().copied(), ds.strands, ds.widths);
    other.translated = ds.translated;
    other.first_minus = ds.first_minus;
    other.wrapped = ds.wrapped;
    other
}

/// Asserts that `validate_object_hits` refuses the HSP of `align` read with the Dense-seg `ds` by
/// the roundtrip of its edit script alone (`HspCore::check_edit_script`; `hsp_core` reads it):
/// the segments that the writers would make of it are not `ds`'s.
fn assert_edit_script_refused(
    align: &ReadAlign<'_>,
    ds: &PairDenseg,
    context: &HitContext<'_>,
    case: &str,
) {
    let rows = (context.rows_nucleotide, context.translated);
    let lengths = [context.query_length, context.subject_length];
    let mut scratch = HspScratch::new();
    let mut core = hsp_core(align, ds, rows, lengths, context.table, None, &mut scratch)
        .unwrap_or_else(|stop| panic!("{case}: {stop:?}"));
    let checked = core.check_edit_script(ds, rows, lengths);
    assert!(
        matches!(
            checked,
            Err(ReadStop::Unsupported(text)) if text.contains("not those of an edit script")
        ),
        "{case}: {checked:?}"
    );
}

// A stored gap residue is a `-` at a column where the row has letters; a gap column's `-` is
// not one. The columns are the map's: a Dense-seg whose first strand is minus (a minus-strand
// BLASTN HSP) shows its segments in the other order.
#[test]
fn stored_gap_columns_are_letters_shown_as_gaps() {
    let ds = PairDenseg::new(
        &[0, 0, -1, 3, 3, 5],
        [3, 2, 2],
        [Strand::Unknown, Strand::Unknown],
        [1, 1],
    );
    // Query row: letters, then a gap of 2, then letters; its `-` at column 1 is a residue.
    assert_eq!(stored_gaps_on_map(&ds, b"A-C--DE", 0), vec![1]);
    // Subject row: letters everywhere; its `-` at columns 3 and 6 are residues.
    assert_eq!(stored_gaps_on_map(&ds, b"ACD-EF-", 1), vec![3, 6]);
    assert!(stored_gaps_on_map(&ds, b"ACDEFGH", 1).is_empty());

    // Segments of 3, 2 (a gap of the query) and 5 columns, shown as 5, 2 and 3: the query row's
    // `-` at columns 5 and 6 is the gap, at column 9 a residue (in the Dense-seg's order the
    // segment of 5 would hold columns 5..=9, all three).
    let mut ds = PairDenseg::new(
        &[5, 0, -1, 3, 0, 5],
        [3, 2, 5],
        [Strand::Minus, Strand::Plus],
        [1, 1],
    );
    ds.first_minus = true;
    assert_eq!(stored_gaps_on_map(&ds, b"ACGTA--CG-", 0), vec![9]);
    assert!(stored_gaps_on_map(&ds, b"TTTTTTTTTT", 1).is_empty());
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:278-299
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4299-4326
// A BLASTN query row that runs past the end of the record that the formatter reads for its
// Seq-id (8 positions aligned, 7 held: a found database record shorter than the searched query)
// shows `-` at its last column, a residue of the row's Dense-seg. A mask of that position goes to
// that column (`x_FillLocList` by the map), not to the row's last letter: on the plus strand and
// on the minus strand (the Dense-seg reversed for the display). Before the fix, `pairwise_hit`
// gave a nucleotide row no stored gaps, so `set_row_masks` counted 7 residues and put the mask of
// position 7 on the last one (column 8, `g`); a walk in the Dense-seg's order would also take the
// minus HSP's gap columns 5 and 6 for residues. The HSP passes the roundtrip of its edit script
// (`validate_object_hits`), which refuses the same rows with the last subject start one on.
#[test]
fn a_blastn_row_past_its_record_keeps_the_mask_on_its_dense_seg_column() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::read_document;
    use crate::report::serial::asn_types::table::named;
    use crate::report::serial::asn_types::view::V;
    use crate::report::serial::seqalign_read::read_set;
    use crate::report::tabular_seqalign::{RowSequence, RowSource};
    const QUERY: &[u8] = b"ACGTACG";
    const SUBJECT: &[u8] = b"ACGTAAACGT";
    let codes = GeneticCodes::new(1, 1);
    // Plus: segments of 5, 2 (a gap of the query) and 3. Minus: BLAST's order of the same HSP on
    // the query's minus strand (`nucleotide_row_segments`), shown reversed. Each with the starts
    // of the same Dense-seg whose last subject start is one on (not those of an edit script).
    let cases = [
        (
            "plus",
            "{ 0, 0, -1, 5, 5, 7 }",
            "{ 5, 2, 3 }",
            "plus, plus",
            [0, 0, -1, 5, 5, 8],
        ),
        (
            "minus",
            "{ 5, 0, -1, 3, 0, 5 }",
            "{ 3, 2, 5 }",
            "minus, plus",
            [5, 0, -1, 3, 0, 6],
        ),
    ];
    for (case, starts, lens, strands, moved) in cases {
        let text = format!(
            "Seq-align ::= {{ type partial, dim 2, score {{ {{ id str \"score\", value int 7 }}, \
             {{ id str \"e_value\", value real {{ 15, 10, -20 }} }}, {{ id str \"bit_score\", \
             value real {{ 1105, 10, -1 }} }}, {{ id str \"num_ident\", value int 5 }} }}, segs \
             denseg {{ dim 2, numseg 3, ids {{ local str \"q1\", local str \"s1\" }}, starts \
             {starts}, lens {lens}, strands {{ {strands}, {strands}, {strands} }} }} }}"
        );
        let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
        assert!(posts.is_empty(), "{case}: {posts:?}");
        let value = value.expect("a Seq-align");
        let read = read_set(&[V::new(named::SEQ_ALIGN, &value)], false);
        let ds = read[0].dense_seg(false).expect("a Dense-seg");
        assert_eq!(ds.first_minus, case == "minus", "{case}");
        let context = HitContext {
            nucleotide: true,
            rows_nucleotide: true,
            matrix: ScoringMatrix::Blosum62,
            query_length: QUERY.len(),
            subject_length: SUBJECT.len(),
            title: b"",
            translated: None,
            global: false,
            table: None,
        };
        let letters = RowLetters {
            query: RowSequence {
                letters: RowSource::Held(QUERY, 0),
                size: QUERY.len() as u64,
                protein: false,
                gap_letters: false,
            },
            subject: RowSequence {
                letters: RowSource::Held(SUBJECT, 0),
                size: SUBJECT.len() as u64,
                protein: false,
                gap_letters: false,
            },
            codes: codes.display_for_widths(ds.widths),
        };
        let moved = with_segments(&ds, &moved, ds.lens());
        assert_edit_script_refused(&read[0], &moved, &context, case);
        let mut scratch = HspScratch::new();
        let hit = checked_pairwise_hit(&read[0], &ds, &context, Some(&letters), &mut scratch)
            .unwrap_or_else(|stop| panic!("{case}: {stop:?}"));
        assert_eq!((hit.hit.q_start, hit.hit.q_end), (1, 8), "{case}");
        assert_eq!(hit.query_seq.as_deref(), Some("ACGTA--CG-"), "{case}");
        assert_eq!(
            hit.query_stored_gaps.columns().collect::<Vec<_>>(),
            [9],
            "{case}"
        );
        assert!(hit.subject_stored_gaps.is_empty(), "{case}");

        let mut hits = vec![hit];
        let no_subject_masks = HashMap::new();
        let mut html = Vec::new();
        crate::algorithm::blastp::blast_engine::set_row_masks(
            &mut hits,
            Some(&[vec![(7, 7)]][..]),
            [&no_subject_masks, &no_subject_masks],
            &crate::seqid::relation::RowPairs::default(),
            Some(&mut html),
        );
        // The `-` stays `-` in lower case; under `-html` the mask's span is its column.
        assert_eq!(hits[0].query_seq.as_deref(), Some("ACGTA--CG-"), "{case}");
        let columns = html[0].row(0).map(|(list, _)| {
            list.iter()
                .map(|&(from, to, _)| (from, to))
                .collect::<Vec<_>>()
        });
        assert_eq!(columns, Some(vec![(9, 9)]), "{case}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:278-299
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4299-4326
// A BLASTN subject row past the end of the record read for it (8 positions aligned, 7 held)
// shows `-` at its last column, a residue of the row's Dense-seg: a subject mask of that position
// goes to that column (`x_FillLocList` by the map), not to the row's last letter. The row's
// residue `-` columns come from the fills of its map alone (one run, `AlnMap::whole_aln_row`):
// its record's letters cannot hold `-` (`RowSequence::gap_letters` unset). A record whose
// letters can hold `-` (a database nucleotide with an ambiguity run of NCBI4na 0) has its letters
// read for them too: its `-` at position 2 is a residue. The HSP passes the roundtrip of its edit
// script (`validate_object_hits`), which refuses the same rows with the last subject start one on.
#[test]
fn a_blastn_subject_row_past_its_record_keeps_the_mask_on_its_dense_seg_column() {
    use crate::report::row_letters::ColumnRuns;
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::read_document;
    use crate::report::serial::asn_types::table::named;
    use crate::report::serial::asn_types::view::V;
    use crate::report::serial::seqalign_read::read_set;
    use crate::report::tabular_seqalign::{RowSequence, RowSource};
    const QUERY: &[u8] = b"ACGTAAACGT";
    let codes = GeneticCodes::new(1, 1);
    // Segments of 5, 2 (a gap of the subject) and 3: the subject's positions 0..=7, of which its
    // record holds 0..=6.
    let text = "Seq-align ::= { type partial, dim 2, score { { id str \"score\", value int 7 }, \
                { id str \"e_value\", value real { 15, 10, -20 } }, { id str \"bit_score\", \
                value real { 1105, 10, -1 } }, { id str \"num_ident\", value int 5 } }, segs \
                denseg { dim 2, numseg 3, ids { local str \"q1\", local str \"s1\" }, starts \
                { 0, 0, 5, -1, 7, 5 }, lens { 5, 2, 3 }, strands { plus, plus, plus, plus, \
                plus, plus } } }";
    let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.expect("a Seq-align");
    let read = read_set(&[V::new(named::SEQ_ALIGN, &value)], false);
    let ds = read[0].dense_seg(false).expect("a Dense-seg");
    let context = HitContext {
        nucleotide: true,
        rows_nucleotide: true,
        matrix: ScoringMatrix::Blosum62,
        query_length: QUERY.len(),
        subject_length: 7,
        title: b"",
        translated: None,
        global: false,
        table: None,
    };
    let moved = with_segments(&ds, &[0, 0, 5, -1, 7, 6], ds.lens());
    assert_edit_script_refused(&read[0], &moved, &context, "subject start one on");
    let cases: [(&[u8], bool, &str, &[u32]); 2] = [
        (b"ACGTACG", false, "ACGTA--CG-", &[9]),
        (b"AC-TACG", true, "AC-TA--CG-", &[2, 9]),
    ];
    for (subject, gap_letters, row, stored) in cases {
        let letters = RowLetters {
            query: RowSequence {
                letters: RowSource::Held(QUERY, 0),
                size: QUERY.len() as u64,
                protein: false,
                gap_letters: false,
            },
            subject: RowSequence {
                letters: RowSource::Held(subject, 0),
                size: subject.len() as u64,
                protein: false,
                gap_letters,
            },
            codes: codes.display_for_widths(ds.widths),
        };
        let mut scratch = HspScratch::new();
        let hit = checked_pairwise_hit(&read[0], &ds, &context, Some(&letters), &mut scratch)
            .unwrap_or_else(|stop| panic!("{row}: {stop:?}"));
        assert_eq!((hit.hit.s_start, hit.hit.s_end), (1, 8), "{row}");
        assert_eq!(hit.subject_seq.as_deref(), Some(row));
        assert_eq!(
            hit.subject_stored_gaps,
            stored.iter().copied().collect::<ColumnRuns>(),
            "{row}"
        );
        assert!(hit.query_stored_gaps.is_empty(), "{row}");

        let mut hits = vec![hit];
        let subject_masks = HashMap::from([((0, 0), vec![(7, 7)])]);
        let no_masks = HashMap::new();
        let mut html = Vec::new();
        crate::algorithm::blastp::blast_engine::set_row_masks(
            &mut hits,
            None,
            [&subject_masks, &no_masks],
            &crate::seqid::relation::RowPairs::default(),
            Some(&mut html),
        );
        // The `-` stays `-` in lower case; under `-html` the mask's span is its column (dev:
        // column 8, the row's last letter, `g`).
        assert_eq!(hits[0].subject_seq.as_deref(), Some(row));
        let columns = html[0].row(1).map(|(list, _)| {
            list.iter()
                .map(|&(from, to, _)| (from, to))
                .collect::<Vec<_>>()
        });
        assert_eq!(columns, Some(vec![(9, 9)]), "{row}");
    }
}

// The columns of one segment of length 0 (`alignment_length`): its `GetAlnStop` is 0 + 0 - 1,
// which wraps in NCBI's `TSeqPos`, and that stop plus 1 wraps back to 0 (not 2^32 on 64 bits,
// nor an overflow on 32).
#[test]
fn alignment_length_of_a_segment_of_length_0_wraps_to_0() {
    let ds = PairDenseg::new(&[0, 0], [0], [Strand::Unknown, Strand::Unknown], [1, 1]);
    let columns = HspScratch::new().columns(&ds).unwrap();
    assert_eq!(columns, 0);
}

// `CheckedExtents` holds each subject source's checked letters in 4 bytes a position, 12 bytes a
// source as dev's `Option<(u32, u32)>`, and gives each position back whole: 0, 2^31, 2^32 - 3,
// 2^32 - 2, 2^32 - 1, 2^32 + 15 and 2^33 (a range of letters holds no NCBI -1). A range that
// grows down from a wide start reads its new start.
#[test]
fn checked_extents_round_trip_in_four_bytes_a_position() {
    let ranges: [(u64, u64); 4] = [
        (0, 1 << 31),
        ((1 << 32) - 3, (1 << 32) - 2),
        ((1 << 32) - 1, (1 << 32) + 15),
        (1 << 33, (1 << 33) + 7),
    ];
    let mut checked = CheckedExtents::new(ranges.len() + 1);
    for (source, &range) in ranges.iter().enumerate() {
        assert_eq!(checked.get(source), None);
        checked.set(source, range);
    }
    for (source, &range) in ranges.iter().enumerate() {
        assert_eq!(checked.get(source), Some(range), "source {source}");
    }
    assert_eq!(checked.get(ranges.len()), None);
    checked.set(3, (5, (1 << 33) + 7));
    assert_eq!(checked.get(3), Some((5, (1 << 33) + 7)));
    checked.set(0, (0, 9));
    assert_eq!(checked.get(0), Some((0, 9)));
    assert_eq!(
        std::mem::size_of_val(&*checked.stored),
        12 * (ranges.len() + 1),
        "12 bytes a subject source"
    );
}

// The subject letters that the rows read (`row_extent` of row 1): from the first to the last
// letter of row 1.
#[test]
fn row_extent_spans_row_one() {
    let ds = PairDenseg::new(
        &[10, 20, 13, -1, 15, 23],
        [3, 2, 4],
        [Strand::Plus, Strand::Plus],
        [1, 1],
    );
    assert_eq!(row_extent(&ds, 1), Some((20, 26)));
}

/// A sink whose writes fail from the `fail_at`th on, recording the regions (`Site`) and flushes
/// that `StreamOut` declares before the failure.
struct FailingSink {
    writes: usize,
    fail_at: usize,
    events: Vec<&'static str>,
}

impl ReportSink for FailingSink {
    fn write(&mut self, _bytes: &[u8]) -> Result<()> {
        self.writes += 1;
        self.events.push("write");
        if self.writes >= self.fail_at {
            return Err(anyhow::anyhow!("write failed"));
        }
        Ok(())
    }

    fn lookup(&mut self, _pending: &mut Vec<u8>) -> Result<()> {
        Ok(())
    }

    fn flush(&mut self) -> Result<()> {
        self.writes += 1;
        self.events.push("flush");
        if self.writes >= self.fail_at {
            return Err(anyhow::anyhow!("flush failed"));
        }
        Ok(())
    }

    fn site(&mut self, site: Site) -> Result<()> {
        self.events.push(match site {
            Site::Alignments => "site:alignments",
            Site::Report => "site:report",
            _ => "site:other",
        });
        Ok(())
    }

    fn post(&mut self, _lines: &[u8]) {}

    fn badbit(&mut self) -> Result<()> {
        self.events.push("badbit");
        Err(anyhow::anyhow!("badbit"))
    }

    fn sam_records(&mut self, _document: crate::report::sam::SamDocument) {
        unreachable!("a pairwise report has no SAM records")
    }
}

#[test]
fn stream_out_forwards_regions_flushes_and_badbit_to_the_sink() {
    use crate::report::ostream::DisplaySeqalign;
    // Entering and leaving `DisplaySeqalign` declares `Site::Alignments` around the alignment
    // writes and flush, then returns to `Site::Report`; a failure stops in that region.
    let mut sink = FailingSink {
        writes: 0,
        fail_at: 3,
        events: Vec::new(),
    };
    {
        let cell = SinkCell {
            sink: RefCell::new(&mut sink),
            failed: RefCell::new(None),
        };
        let mut out = StreamOut(&cell);
        let mut display = DisplaySeqalign::default();
        out.write_all(b"heading\n").unwrap();
        display.enter(&mut out).unwrap();
        let written = out
            .write_all(b"alignment\n")
            .and_then(|()| display.leave(&mut out));
        assert!(written.is_err());
        assert!(cell.failed.borrow().is_some());
    }
    assert_eq!(
        sink.events,
        vec!["write", "site:alignments", "write", "flush"]
    );

    // A full pass leaves the alignments region and forwards `badbit`.
    let mut sink = FailingSink {
        writes: 0,
        fail_at: usize::MAX,
        events: Vec::new(),
    };
    {
        let cell = SinkCell {
            sink: RefCell::new(&mut sink),
            failed: RefCell::new(None),
        };
        let mut out = StreamOut(&cell);
        let mut display = DisplaySeqalign::default();
        display.enter(&mut out).unwrap();
        out.write_all(b"alignment\n").unwrap();
        display.leave(&mut out).unwrap();
        assert!(out.badbit().is_err());
        assert!(cell.failed.borrow().is_some());
    }
    assert_eq!(
        sink.events,
        vec!["site:alignments", "write", "flush", "site:report", "badbit"]
    );
}

fn translated_query_hit(row: &str, ends: (usize, usize), frame: i8) -> PairwiseHit {
    PairwiseHit {
        hit: crate::common::Hit {
            identity: 100.0,
            length: row.len(),
            mismatch: 0,
            gapopen: 0,
            q_start: ends.0,
            q_end: ends.1,
            s_start: 1,
            s_end: row.len(),
            e_value: 1e-5,
            bit_score: 30.0,
            num_ident: row.len(),
            query_frame: i32::from(frame),
            query_length: 30,
            q_idx: 0,
            s_idx: 0,
            raw_score: 60,
            sort_query_offset: 0,
            sort_query_end: 0,
            sort_subject_offset: 0,
            sort_subject_end: 0,
            has_sort_offsets: false,
            gap_info: None,
            num_positives: row.len(),
        },
        query_seq: Some(row.to_string()),
        subject_seq: Some(row.to_string()),
        query_frame: Some(frame),
        subject_frame: None,
        positives: Some(row.len()),
        gaps: Some(0),
        subject_length: Some(row.len()),
        subject_title: None,
        comp_adjust_method: None,
        sum_n: None,
        subject_stored_gaps: crate::report::row_letters::ColumnRuns::new(),
        query_stored_gaps: crate::report::row_letters::ColumnRuns::new(),
        query_case: Default::default(),
        seqalign_num_ident: 0,
        edge: crate::report::pairwise::PairwiseEdge::Normal,
    }
}

// A translated query's row shows the masks of its own frame (record nucleotides, three a
// residue), as the searches' rows do; a mask of another frame never shows. Under `-html` every
// row's masks are kept, in the rows' order.
#[test]
fn translated_rows_show_the_masks_of_their_frame() {
    // Nucleotides 3..=8 (0-based) of frame 1 are residues 1 and 2 of the row of 1..=30.
    let masks = [(3, 8, 1), (0, 29, 2)];
    let mut hits = vec![
        translated_query_hit("ACDEFGHIKL", (1, 30), 1),
        translated_query_hit("ACDEFGHIK", (2, 28), 2),
    ];
    let mut html = Vec::new();
    blastx_row_masks(
        &mut hits,
        &masks,
        &crate::seqid::relation::RowPairs::default(),
        Some(&mut html),
    );
    assert_eq!(hits[0].query_seq.as_deref(), Some("AcdEFGHIKL"));
    assert_eq!(hits[1].query_seq.as_deref(), Some("acdefghik"));
    assert_eq!(html.len(), 2);

    let mut hits = vec![
        translated_query_hit("ACDEFGHIKL", (1, 30), 1),
        translated_query_hit("ACDEFGHIKL", (1, 30), 3),
    ];
    tblastx_row_masks(
        &mut hits,
        &masks,
        &crate::seqid::relation::RowPairs::default(),
        None,
    );
    assert_eq!(hits[0].query_seq.as_deref(), Some("AcdEFGHIKL"));
    assert_eq!(hits[1].query_seq.as_deref(), Some("ACDEFGHIKL"));
}

// The subject row of a minus-strand BLASTN HSP runs down from its high end (`query_rows`'s
// `set_row_masks`, `LocRow::of_ends`): a query mask that misses its own row goes through the
// subject row of the same Seq-id at the columns of its positions counted down from that end,
// past the row's gap columns; a mask past the row's high end starts at its first column, one past
// its low end stops at its last (`x_FillLocList`; NCBI BLAST+ 2.17.0's rows bfml_* of
// tests/blast_formatter). Until RG-KB item bf-minus-loc the row was a plus-strand row of the range
// high..low, which no mask meets, and the query row stayed in upper case.
#[test]
fn blastn_minus_subject_row_takes_the_query_masks_of_its_record() {
    // The query row holds positions 11..=31, the subject row (a gap at column 5) positions 70 down
    // to 51 of the same record; the masks (0-based) miss the query row's 10..=30.
    let (query, subject) = ("ACGTACGTACGTACGTACGTA", "TACGT-ACGTACGTACGTACG");
    let mut hit = translated_query_hit(query, (11, 31), 1);
    hit.hit.query_frame = -1;
    (hit.hit.s_start, hit.hit.s_end) = (70, 51);
    (hit.query_frame, hit.subject_frame) = (None, None);
    hit.subject_seq = Some(subject.to_string());
    let masks = vec![vec![(45, 52), (55, 59), (66, 75)]];
    let pairs = crate::seqid::relation::RowPairs::of(
        [(0, 0)],
        |_| crate::report::seqid::SeqId::Local("Query_1"),
        |_| crate::report::seqid::SeqId::Local("Query_1"),
    );
    let no_masks = HashMap::new();
    let mut hits = vec![hit];
    let mut html = Vec::new();
    crate::algorithm::blastp::blast_engine::set_row_masks(
        &mut hits,
        Some(&masks),
        [&no_masks, &no_masks],
        &pairs,
        Some(&mut html),
    );
    // 75..=66: columns 0..=3; 59..=55: residues 10..=14, columns 11..=15; 52..=45: residues 17
    // and the last two, columns 18..=20.
    assert_eq!(hits[0].query_seq.as_deref(), Some("acgtACGTACGtacgtACgta"));
    assert_eq!(hits[0].subject_seq.as_deref(), Some(subject));
    assert_eq!(html.len(), 1);
}

/// The query row of a BLASTN hit of the rows `query` (positions `q_ends`) and `subject`
/// (positions `s_ends`, high to low on the minus strand, where `minus`) of the same Seq-id after
/// `set_row_masks` with the query's masks `masks` (0-based), as `query_rows` sets it.
fn blastn_query_row_with_masks(
    (query, q_ends): (&str, (usize, usize)),
    (subject, s_ends): (&str, (usize, usize)),
    minus: bool,
    masks: &[(i32, i32)],
) -> String {
    let mut hit = translated_query_hit(query, q_ends, 1);
    hit.hit.query_frame = if minus { -1 } else { 1 };
    (hit.hit.s_start, hit.hit.s_end) = s_ends;
    (hit.query_frame, hit.subject_frame) = (None, None);
    hit.subject_seq = Some(subject.to_string());
    let masks = vec![masks.to_vec()];
    let pairs = crate::seqid::relation::RowPairs::of(
        [(0, 0)],
        |_| crate::report::seqid::SeqId::Local("Query_1"),
        |_| crate::report::seqid::SeqId::Local("Query_1"),
    );
    let no_masks = HashMap::new();
    let mut hits = vec![hit];
    crate::algorithm::blastp::blast_engine::set_row_masks(
        &mut hits,
        Some(&masks),
        [&no_masks, &no_masks],
        &pairs,
        None,
    );
    assert_eq!(hits[0].subject_seq.as_deref(), Some(subject));
    hits.swap_remove(0).query_seq.expect("query row")
}

// A row built from its ends (`LocRow::of_ends`) meets a mask that ends exactly at its low end or
// starts exactly at its high end (`IntersectingWith` is inclusive) and no mask one past either
// end. On the minus strand the high end is the row's first column and the low end its last; on
// the plus strand the other way round. A row of one residue (`s_start` equal to `s_end`, which
// `of_ends` calls plus) holds every position that meets it in its one column; the minus strand of
// such a row, which its ends cannot say, is pinned on `HspMasks::set_row`
// (`query_anchored::tests::a_one_residue_row_holds_the_same_masks_on_either_strand`; line RG-KB
// item bf-minus-loc, review rounds 1 LOW-3 and 2 LOW-B).
#[test]
fn masks_at_a_subject_rows_ends_meet_it_on_either_strand() {
    // The query row holds positions 11..=31 (0-based 10..=30), the subject row of the same Seq-id
    // 51..=71 (0-based 50..=70), down from 71 on the minus strand. The masks miss the query row:
    // 45..=50 ends at the subject row's low end, 70..=80 starts at its high end, 60..=61 lies
    // inside it, and 40..=49 and 71..=80 lie one past its ends.
    let query = ("ACGTACGTACGTACGTACGTA", (11, 31));
    let subject = "TACGTAACGTACGTACGTACG";
    let masks = [(45, 50), (70, 80), (60, 61), (40, 49), (71, 80)];
    // Minus: 80..=70 column 0, 61..=60 columns 9 and 10, 50..=45 column 20.
    assert_eq!(
        blastn_query_row_with_masks(query, (subject, (71, 51)), true, &masks),
        "aCGTACGTAcgTACGTACGTa"
    );
    // Plus: 45..=50 column 0, 60..=61 columns 10 and 11, 70..=80 column 20.
    assert_eq!(
        blastn_query_row_with_masks(query, (subject, (51, 71)), false, &masks),
        "aCGTACGTACgtACGTACGTa"
    );
    // One residue at position 60 (0-based 59), the query's at 11: only a mask that holds 59 meets
    // the subject row.
    let one = |masks: &[(i32, i32)]| {
        blastn_query_row_with_masks(("A", (11, 11)), ("T", (60, 60)), false, masks)
    };
    assert_eq!(one(&[(59, 59)]), "a");
    assert_eq!(one(&[(55, 70)]), "a");
    assert_eq!(one(&[(58, 58), (60, 60)]), "A");
}

// A BLASTX query row of a minus frame, whose ends blast_formatter writes down from the high end
// (`hsp_core`), counts a mask's positions down from that end, three a residue
// (`blastx::report::query_row_masks`, `LocRow::of_ends`; the same columns as from the frame's
// sign). A row that the archive gives no strand (frame 0, ends ascending, which NCBI's programs
// do not write) counts them up from its low end: NCBI's `IsPositiveStrand` is true for any strand
// but minus (alnmap.hpp:600-603; it was a minus-strand row before line RG-KB item bf-minus-loc).
#[test]
fn a_minus_frame_query_row_counts_its_masks_from_its_high_end() {
    let masks = [(3, 8, -1), (27, 29, -1), (3, 8, 0)];
    let mut hits = vec![
        translated_query_hit("ACDEFGHIKL", (30, 1), -1),
        translated_query_hit("ACDEFGHIKL", (1, 30), 0),
    ];
    blastx_row_masks(
        &mut hits,
        &masks,
        &crate::seqid::relation::RowPairs::default(),
        None,
    );
    // Frame -1, 0-based 0..=29 from 29 down: 8..=3 are nucleotides 21..=26 of the row, residues 7
    // and 8; 29..=27 residue 0.
    assert_eq!(hits[0].query_seq.as_deref(), Some("aCDEFGHikL"));
    // Frame 0, from 0 up: 3..=8, residues 1 and 2.
    assert_eq!(hits[1].query_seq.as_deref(), Some("AcdEFGHIKL"));
}

/// A plan of one query whose Seq-aligns are in the runs `align_s_idx`, the sources of `runs` (the
/// first `hits` the runs'), and the `joined_aligns`; each run's first Seq-align id is `RUN_ID`
/// (the run's source's parsed subject, `run_parsed`).
fn plan_of(
    align_s_idx: Vec<u32>,
    runs: Vec<u32>,
    hits: usize,
    joined_aligns: Vec<(usize, usize)>,
) -> PlannedQuery<'static> {
    static RUN_ID: ParsedSeqId = ParsedSeqId::Gi(1);
    let run_ids = vec![&RUN_ID; runs.len()];
    let hits_by_runs =
        !joined_aligns.is_empty() || bioseq_in_hits(runs[..hits].iter().copied().enumerate());
    PlannedQuery {
        aligns: Vec::new(),
        align_s_idx,
        runs,
        rows: Vec::new(),
        q: 0,
        block: 0,
        self_runs: Vec::new(),
        hsp_queries: Vec::new(),
        hits,
        hits_by_runs,
        sorted_into: Vec::new(),
        joined_aligns,
        end: None,
        unread_from: usize::MAX,
        placeholders: Vec::new(),
        query_id: None,
        run_ids,
        id_matches: IdMatches::default(),
        table_unchecked: false,
        sort_unchecked: false,
        table_rows: 0,
        sorted_table: false,
        global: false,
        seq_scores: Vec::new(),
        sort_failures: None,
        sources_before: 0,
        row_ids: std::collections::HashMap::new(),
        mask_mismatch: false,
        described_hits: Vec::new(),
        hit_lists: OnceLock::new(),
        may_list: AtomicBool::new(true),
        lists_in_scores: AtomicBool::new(true),
    }
}

/// Whether two Seq-aligns' ids `Match`, for `shown_runs`: where their letters in `letters`
/// (one for each Seq-align) are the same.
fn letters_match(letters: &str) -> impl Fn(usize, usize) -> bool + '_ {
    move |a, b| letters.as_bytes()[a] == letters.as_bytes()[b]
}

/// What `shown_runs` is given of the display (the Seq-aligns it skips, whether two Seq-aligns'
/// ids `Match`, the headings each subject starts) where it skips no Seq-align and every heading is
/// made at its first try.
fn shown_plainly(
    letters: &str,
) -> (
    &'static [usize],
    impl Fn(usize, usize) -> bool + '_,
    fn(u32) -> crate::report::x_pairwise_par::HeadingStarts,
) {
    (&[], letters_match(letters), |_| {
        crate::report::x_pairwise_par::HeadingStarts::Once
    })
}

/// `shown_lines`: the parts of an outfmt 0 to 4 report that read a shown subject's definition
/// lines (`HitReads`, the model that `note_shown_subjects_read` notes): a description line and
/// outfmt 0's heading, each on its own; the merged view of outfmt 1 to 4 without `-html` reads
/// none; a joined `-subject` Bioseq may head its hit, and only a sort can put it in a description
/// line; in a PSI-BLAST report every hit counts as read by each part that the report prints.
#[test]
fn a_shown_subject_s_lines_are_read_by_the_parts_that_show_it() {
    let merged = ReportFormat::from_number(3)
        .and_then(PairwiseView::of)
        .expect("outfmt 3's view");
    let lines = |pq: PlannedQuery<'static>, (descriptions, alignments), view, every_hit| {
        shown_lines(
            &[pq],
            8,
            (
                (ReportSort::default(), false, descriptions),
                (alignments, view, false),
            ),
            every_hit,
        )
        .0
    };
    let not = LinesRead::default();
    let described_read = LinesRead {
        described: true,
        ..LinesRead::default()
    };
    let heading_read = LinesRead {
        heading: true,
        ..LinesRead::default()
    };
    let both_read = LinesRead {
        heading: true,
        ..described_read
    };
    // Two hits (sources 4 and 5); the alignments show the first.
    let plan = |table_rows: usize| PlannedQuery {
        table_rows,
        ..plan_of(vec![0, 1], vec![4, 5], 2, Vec::new())
    };
    let pairwise = lines(plan(0), (0, 1), PairwiseView::Pairwise, false);
    assert_eq!(
        (&pairwise[4], &pairwise[5], &pairwise[0]),
        (&heading_read, &not, &not)
    );
    let both = lines(plan(2), (2, 1), PairwiseView::Pairwise, false);
    assert_eq!((&both[4], &both[5]), (&both_read, &described_read));
    let described = lines(plan(2), (2, 1), merged, false);
    assert_eq!(
        (&described[4], &described[5]),
        (&described_read, &described_read)
    );
    let display_only = lines(plan(0), (0, 2), merged, false);
    assert_eq!((&display_only[4], &display_only[5]), (&not, &not));
    // A PSI-BLAST report: every hit, of the parts that the counts leave.
    let psi = |descriptions, alignments, view| {
        let psi = lines(plan(descriptions), (descriptions, alignments), view, true);
        assert_eq!(psi[4], psi[5]);
        psi[4]
    };
    assert_eq!(psi(1, 1, merged), described_read);
    assert_eq!(psi(1, 1, PairwiseView::Pairwise), both_read);
    assert_eq!(psi(1, 0, PairwiseView::Pairwise), described_read);
    assert_eq!(psi(0, 1, PairwiseView::Pairwise), heading_read);
    // The run 0 shows a second `-subject` Bioseq (source 7) at its Seq-align 1.
    let joined = |table_rows, alignments, view| {
        let plan = plan_of(vec![0, 0, 1], vec![4, 5, 7], 2, vec![(1, 0)]);
        let plan = PlannedQuery { table_rows, ..plan };
        lines(plan, (table_rows, alignments), view, false)[7]
    };
    assert_eq!(joined(2, 2, merged), not);
    assert_eq!(joined(2, 2, PairwiseView::Pairwise), heading_read);
    assert_eq!(joined(2, 0, PairwiseView::Pairwise), not);
    assert_eq!(joined(0, 2, PairwiseView::Pairwise), heading_read);
}

#[test]
fn subject_of_gives_joined_bioseqs_their_own_subject() {
    // Two runs; the run 0 shows a second `-subject` Bioseq (source 7) at its Seq-aligns 1 and 2.
    let pq = plan_of(vec![0, 0, 0, 1], vec![4, 5, 7], 2, vec![(1, 0), (2, 0)]);
    let subjects: Vec<u32> = (0..4).map(|i| pq.subject_of(i)).collect();
    assert_eq!(subjects, vec![0, 2, 2, 1]);
}

// NCBI's alignment display reads the Bioseq of each shown Seq-align's own subject id, and the
// definition lines of a heading at each hit's first Seq-align only; its description table makes
// one line of each hit, of its first Seq-align's subject (`shown_runs`, `described_runs`, in
// the one order of the report, `HitOrder`). The join of the runs 0, 1, 2 of ids A, B, A, which
// `-sorthits 1` sorts to the hits [0, 2] and [1] (`QueryGroup::sorted_reads`,
// report/x_pairwise_par_tests.rs): run 2 is read in run 0's hit, at no heading, and has no line.
#[test]
fn shown_hits_read_each_seq_align_by_its_own_subject_and_head_at_its_hits_first() {
    let mut pq = plan_of(vec![0, 1, 2], vec![10, 11, 12], 3, Vec::new());
    pq.sorted_table = true;
    let sorted = HitOrder::Sorted(vec![vec![0, 2], vec![1]], Vec::new());
    assert_eq!(
        shown_runs(&pq, &sorted, 3, shown_plainly("ABA")),
        vec![(0, true), (2, false), (1, true)]
    );
    assert_eq!(
        shown_runs(&pq, &sorted, 1, shown_plainly("ABA")),
        vec![(0, true), (2, false)]
    );
    assert_eq!(described_runs(&pq, &sorted, 3), vec![0, 1]);
    assert_eq!(described_runs(&pq, &sorted, 1), vec![0]);
    assert_eq!(shown_aligns(&pq, &sorted, 1), vec![0, 2]);
    // Run 0 shows at its Seq-align 1 a second `-subject` Bioseq (subject 2, source 12) whose id
    // matches, which the sort puts first in its hit: the hit's heading and line are that Bioseq's.
    let mut joined = plan_of(vec![0, 0, 1], vec![10, 11, 12], 2, vec![(1, 0)]);
    joined.sorted_table = true;
    let sorted = HitOrder::Sorted(vec![vec![1, 0], vec![2]], Vec::new());
    assert_eq!(
        shown_runs(&joined, &sorted, 2, shown_plainly("AAB")),
        vec![(2, true), (0, false), (1, true)]
    );
    assert_eq!(described_runs(&joined, &sorted, 2), vec![2, 1]);
    // Unsorted, a run's first Seq-align is its own subject's and heads its hit; the joined Bioseq
    // is read at its own Seq-align.
    assert_eq!(
        shown_runs(&joined, &HitOrder::Runs, 2, shown_plainly("AAB")),
        vec![(0, true), (2, false), (1, true)]
    );
    assert_eq!(
        shown_runs(&joined, &HitOrder::Runs, 1, shown_plainly("AAB")),
        vec![(0, true), (2, false)]
    );
    assert_eq!(shown_aligns(&joined, &HitOrder::Runs, 1), vec![0, 1]);
    // The Seq-aligns of one subject that follow each other in a hit give it once; where the sort
    // does not reach its end, every run is read whatever the count.
    let many = plan_of(vec![0, 0, 0, 1], vec![10, 11], 2, Vec::new());
    assert_eq!(
        shown_runs(&many, &HitOrder::Runs, 2, shown_plainly("AAAB")),
        vec![(0, true), (1, true)]
    );
    assert_eq!(
        shown_runs(&many, &HitOrder::Every, 0, shown_plainly("AAAB")),
        vec![(0, true), (1, true)]
    );
    assert_eq!(shown_aligns(&many, &HitOrder::Every, 0), vec![0, 1, 2, 3]);
}

// Review m5r o1 of #2271: NCBI's display extracts a heading's definition lines only at a Seq-align
// whose per-Seq-align `try` reaches `x_PrintDefLine` (showalign.cpp:1950-1981, 3956-3966) and whose
// id does not `Match` `previousId`, which a skipped Seq-align does not set: the writer's rule
// (`x_pairwise_par::AlignmentDisplay`), which `shown_runs` takes.
#[test]
fn shown_hits_head_at_the_first_seq_align_the_display_shows_that_continues_nothing() {
    use crate::report::x_pairwise_par::HeadingStarts;
    let once = |_: u32| HeadingStarts::Once;
    // (a) A hit whose every shown Seq-align is skipped: its Bioseq is loaded, at no heading; with a
    // second Seq-align, the heading is there.
    let one = plan_of(vec![0], vec![10], 1, Vec::new());
    assert_eq!(
        shown_runs(&one, &HitOrder::Runs, 1, (&[0], letters_match("A"), once)),
        vec![(0, false)]
    );
    let two = plan_of(vec![0, 0, 1], vec![10, 11], 2, Vec::new());
    assert_eq!(
        shown_runs(&two, &HitOrder::Runs, 2, (&[0], letters_match("AAB"), once)),
        vec![(0, false), (0, true), (1, true)]
    );
    // (b) Run 0 shows at its Seq-align 1 a second `-subject` Bioseq (subject 2) whose id matches;
    // its first Seq-align skipped, the heading is that Bioseq's, unsorted and sorted.
    let joined = plan_of(vec![0, 0, 1], vec![10, 11, 12], 2, vec![(1, 0)]);
    assert_eq!(
        shown_runs(
            &joined,
            &HitOrder::Runs,
            2,
            (&[0], letters_match("AAB"), once)
        ),
        vec![(0, false), (2, true), (1, true)]
    );
    let sorted = HitOrder::Sorted(vec![vec![0, 1], vec![2]], Vec::new());
    assert_eq!(
        shown_runs(&joined, &sorted, 1, (&[0], letters_match("AAB"), once)),
        vec![(0, false), (2, true)]
    );
    // (c) The runs A, B, A' (ids of A and A' `Match`), B's one Seq-align skipped: A' continues A's
    // alignments (no heading), unsorted and sorted; where B is shown, A' heads its own hit.
    let aba = plan_of(vec![0, 1, 2], vec![10, 11, 12], 3, Vec::new());
    let a_ids = |a: usize, b: usize| matches!((a, b), (0, 2) | (2, 0));
    assert_eq!(
        shown_runs(&aba, &HitOrder::Runs, 3, (&[1], a_ids, once)),
        vec![(0, true), (1, false), (2, false)]
    );
    let sorted = HitOrder::Sorted(vec![vec![2], vec![1], vec![0]], Vec::new());
    assert_eq!(
        shown_runs(&aba, &sorted, 3, (&[1], a_ids, once)),
        vec![(2, true), (1, false), (0, false)]
    );
    assert_eq!(
        shown_runs(&aba, &HitOrder::Runs, 3, (&[], a_ids, once)),
        vec![(0, true), (1, true), (2, true)]
    );
    // A heading that throws at each try (the `-html` registry's read, `EachAlignment`) sets no
    // `previousId`: each shown Seq-align tries its own subject's, the joined Bioseq's too, and A'
    // continues nothing. A subject that no Bioseq holds (`Never`) tries none and sets none.
    let each = |_: u32| HeadingStarts::EachAlignment;
    assert_eq!(
        shown_runs(
            &joined,
            &HitOrder::Runs,
            2,
            (&[], letters_match("AAB"), each)
        ),
        vec![(0, true), (2, true), (1, true)]
    );
    assert_eq!(
        shown_runs(&aba, &HitOrder::Runs, 3, (&[1], a_ids, each)),
        vec![(0, true), (1, false), (2, true)]
    );
    let no_bioseq = |subject: u32| {
        if subject == 1 {
            HeadingStarts::Never
        } else {
            HeadingStarts::Once
        }
    };
    assert_eq!(
        shown_runs(&aba, &HitOrder::Runs, 3, (&[], a_ids, no_bioseq)),
        vec![(0, true), (1, false), (2, false)]
    );
}

// #2271 (I-2271r6fix3f): NCBI's `previousId` (showalign.cpp:1941-1984) is the id of the Seq-align
// shown last, which a skipped one does not set. Seq-aligns 0, 1, 2 have the ids `X.1`, `X`, `X.2`:
// `X` matches both, which do not match each other. Frozen: rows `sh1_ids_cut_far*`.
#[test]
fn a_hit_has_a_second_heading_where_the_align_between_ids_that_differ_is_skipped() {
    use crate::report::x_pairwise_par::HeadingStarts;
    let of = |hits: &[Vec<usize>], skipped: &[usize], starts: fn(u32) -> HeadingStarts| {
        let ids = |a: usize, b: usize| a % 3 == 1 || b % 3 == 1 || a % 3 == b % 3;
        // The Seq-aligns 3 to 5 have the ids and the subjects of 0 to 2 again.
        let plan = plan_of(vec![0, 1, 2, 0, 1, 2], vec![10, 11, 12], 3, Vec::new());
        let order = HitOrder::Sorted(hits.to_vec(), Vec::new());
        shown_runs(&plan, &order, hits.len(), (skipped, ids, starts))
    };
    let once = |_: u32| HeadingStarts::Once;
    let one_hit = [vec![0, 1, 2]];
    let two = vec![(0, true), (1, false), (2, true)];
    let one = vec![(0, true), (1, false), (2, false)];
    assert_eq!(of(&one_hit, &[1], once), two);
    // `X` shown, or no second one shown after it: no second heading inside the hit.
    assert_eq!(of(&one_hit, &[], once), one);
    assert_eq!(
        of(&one_hit, &[0], once),
        vec![(0, false), (1, true), (2, false)]
    );
    assert_eq!(of(&one_hit, &[1, 2], once), one);
    // `X.2` first of a hit of its own: the hits do not matter.
    assert_eq!(of(&[vec![0, 1], vec![2]], &[1], once), two);
    assert_eq!(of(&[vec![0, 1], vec![2]], &[], once), one);
    // The first shown after `X` is `X.1` again (Seq-align 3): it has no heading.
    assert_eq!(
        of(&[vec![0, 1, 3]], &[1], once),
        vec![(0, true), (1, false), (0, false)]
    );
    // A hit that continues the one before (`X.1`, then `X.1`, `X`, `X.2`) needs `X.2`'s only.
    assert_eq!(of(&[vec![0], vec![3, 4, 5]], &[4], once), two);
    // Headings that throw set no `previousId`: each Seq-align tries its own.
    assert_eq!(of(&one_hit, &[1], |_| HeadingStarts::EachAlignment), two);
    // A subject that no Bioseq holds is not shown: as a skipped Seq-align.
    let without_x = |subject: u32| {
        if subject == 1 {
            HeadingStarts::Never
        } else {
            HeadingStarts::Once
        }
    };
    assert_eq!(of(&one_hit, &[], without_x), two);
}

// I-2271o1b of #2271 (review m5r o1): NCBI's `x_PrintDefLine` extracts the definition lines
// (`CSeqDB::ExtractBlastDefline`, showalign.cpp:2299-2302) before the title, whose throw the
// per-Seq-align `try` takes (1950-1981) without setting `previousId`: the next Seq-align of the
// hit tries a heading again. The plan asks the writer's heading of a query or `-subject` Bioseq
// (`report::pairwise::parsed_heading_starts`) whether its title can be made (`display_starts`).
#[test]
fn display_starts_tries_again_where_a_bioseq_s_title_cannot_be_made() {
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::report::archive::bioseq::SeqLocStrand;
    use crate::report::defline::{BioseqTitles, Defline, UnknownEncoding};
    use crate::report::x_pairwise_par::HeadingStarts;
    use crate::seqid::model::ObjectId;
    let ids = BelievedIds::new(
        vec![ParsedSeqId::Local(ObjectId::Str(b"s1".to_vec()))],
        SeqLocStrand::Unknown,
    );
    let shown_of = |titles: BioseqTitles| SourceShown {
        title: Arc::from(&b"t"[..]),
        parsed: Some(Arc::new(
            ParsedSubject::of_record(&ids, b"t").with_bioseq_titles(titles),
        )),
        source: SourceTaxname::default(),
        length: 0,
        oid: None,
    };
    let made = || {
        Ok(Defline {
            text: b"t".to_vec(),
            reads_past_end: false,
        })
    };
    let titled = shown_of(BioseqTitles::new(made(), made()));
    let untitled = shown_of(BioseqTitles::new(
        Err(UnknownEncoding),
        Err(UnknownEncoding),
    ));
    let (bioseq, query) = (SubjectSource::Bioseq(0), SubjectSource::Query(0));
    let one = plan_of(vec![0], vec![0], 1, Vec::new());
    let display_starts = |source: &SubjectSource, shown: &SourceShown, protein, html_throws| {
        let of = (std::slice::from_ref(source), std::slice::from_ref(shown));
        display_starts(&one, 0, of, protein, html_throws)
    };
    assert_eq!(
        display_starts(&bioseq, &titled, false, false),
        HeadingStarts::Once
    );
    assert_eq!(
        display_starts(&bioseq, &untitled, false, false),
        HeadingStarts::EachAlignment
    );
    assert_eq!(
        display_starts(&query, &untitled, true, false),
        HeadingStarts::EachAlignment
    );
    assert_eq!(
        display_starts(&bioseq, &titled, false, true),
        HeadingStarts::EachAlignment
    );
    // Run 0 shows at its Seq-align 1 a joined `-subject` Bioseq (subject 2): where run 0's title
    // cannot be made, the joined Bioseq's Seq-align tries (and extracts) its own heading.
    let joined = plan_of(vec![0, 0, 1], vec![10, 11, 12], 2, vec![(1, 0)]);
    let first_untitled = |subject: u32| {
        if subject == 0 {
            HeadingStarts::EachAlignment
        } else {
            HeadingStarts::Once
        }
    };
    assert_eq!(
        shown_runs(
            &joined,
            &HitOrder::Runs,
            2,
            (&[], letters_match("AAB"), first_untitled)
        ),
        vec![(0, true), (2, true), (1, true)]
    );
}

#[test]
fn joined_bioseqs_note_each_bioseq_once_per_run_with_its_first_id() {
    // Run 0 shows the Bioseq of source 7 at its Seq-aligns 1 and 2 (ids 11, then 12, which
    // match), run 1 the same Bioseq at its Seq-align 4: two joined subjects.
    let ids = [
        ParsedSeqId::Gi(11),
        ParsedSeqId::Gi(12),
        ParsedSeqId::Gi(13),
    ];
    let mut joined = JoinedBioseqs::default();
    assert_eq!(joined.note(0, 7, &ids[0], 1), &ids[0]);
    assert_eq!(joined.note(0, 7, &ids[1], 2), &ids[0]);
    assert_eq!(joined.note(1, 7, &ids[2], 4), &ids[2]);
    assert_eq!(
        [0, 1, 2, 3, 4, 5].map(|align| joined.source_of(align)),
        [None, Some((0, 7)), Some((0, 7)), None, Some((1, 7)), None]
    );
    let (mut runs, mut run_ids) = (vec![4, 5], vec![&ids[2], &ids[2]]);
    let aligns = joined.append_to(&mut runs, &mut run_ids);
    assert_eq!(aligns, vec![(1, 0), (2, 0), (4, 1)]);
    assert_eq!(runs, vec![4, 5, 7, 7]);
    assert_eq!(run_ids, vec![&ids[2], &ids[2], &ids[0], &ids[2]]);
}

#[test]
fn matching_runs_tell_a_query_whose_ids_can_match_an_earlier_one() {
    // CSeq_id::Match of text ids: `X` (no version) matches `X.1` and `X.2`, which do not match
    // each other but share their key; a gi matches no text id. The plan notes each run's first
    // id and each later id of a run that is not equal to the one before it.
    let text = |name: Option<&[u8]>, accession: Option<&[u8]>, version: Option<i32>| {
        ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            name: name.map(<[u8]>::to_vec),
            accession: accession.map(<[u8]>::to_vec),
            release: None,
            version,
        })
    };
    let (x, x1, x2) = (
        text(None, Some(b"X"), None),
        text(None, Some(b"X"), Some(1)),
        text(None, Some(b"X"), Some(2)),
    );
    let (g5, g6) = (ParsedSeqId::Gi(5), ParsedSeqId::Gi(6));
    let mut matching = MatchingRuns::default();
    // Runs of distinct ids: nothing shared.
    for id in [&x1, &g5, &g6] {
        matching.note(id);
    }
    assert!(!matching.take().shared);
    // A later run of `X.2` after one of `X.1`: shared (the writer compares them).
    for id in [&x1, &g5, &x2] {
        matching.note(id);
    }
    assert!(matching.take().shared);
    // The next query starts without the ids of this one's runs.
    matching.note(&x1);
    assert!(!matching.take().shared);
    // Two ids: one run (`X`, then `X.1`: no run before it to continue), or two runs of one id
    // each, which do not `Match` (`X.1`, then `X.2`; the plan makes one run of ids that do).
    matching.note(&x);
    matching.note(&x1);
    assert!(!matching.take().shared);
    matching.note(&x1);
    matching.note(&x2);
    assert!(!matching.take().shared);
    // A run `gb||NAME`, `gb|X.1|NAME`, `gb||NAME` and a later run `gb|X.1`: only the run's inner
    // id `Match`es the later one (by accession; its neighbours by name), which the display
    // compares where the run's last alignment is skipped or `-sorthsps` or `-sorthits 1` shows the
    // inner one last.
    let (name, x1_name) = (
        text(Some(b"NAME"), None, None),
        text(Some(b"NAME"), Some(b"X"), Some(1)),
    );
    for id in [&name, &x1_name, &name, &g5, &x1] {
        matching.note(id);
    }
    assert!(matching.take().shared);
    for id in [&name, &g5, &x1] {
        matching.note(id);
    }
    assert!(
        !matching.take().shared,
        "without the inner id no key is shared"
    );
}

/// The runs of the Seq-align ids `ids` of one query as the plan forms them: each Seq-align's run
/// and how the runs' ids `Match`.
fn runs_of(ids: &[ParsedSeqId]) -> (Vec<u32>, IdMatches) {
    let mut matching = MatchingRuns::default();
    let mut s_idxs: Vec<u32> = Vec::new();
    for (at, id) in ids.iter().enumerate() {
        let s_idx = match at.checked_sub(1) {
            Some(last) if compare(&ids[last], id) == Sic::Yes => {
                matching.note_in_run(&ids[last], id);
                s_idxs[last]
            }
            Some(last) => {
                matching.note(id);
                s_idxs[last] + 1
            }
            None => {
                matching.note(id);
                0
            }
        };
        s_idxs.push(s_idx);
    }
    (s_idxs, matching.take())
}

/// Every order of `0..n`.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let shorter = orders(n - 1);
    (0..n)
        .flat_map(|at| {
            shorter.iter().map(move |order| {
                let mut order = order.clone();
                order.insert(at, n - 1);
                order
            })
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1768-1781
// NCBI reads the sorted Seq-aligns again as hits by each one's id and the one before it. Where the
// plan says that this can join and part none (`IdMatches::regroup`), the sort's hits stand
// (`SortReread::Stands`): the same hits as the comparison of the ids gives, for every order that a
// sort can give the Seq-aligns. A query with an id that a later run shares, or that differs in its
// run, is read again.
#[test]
fn a_sort_s_hits_stand_only_where_reading_them_again_changes_none() {
    use crate::report::hit_sort::{HspScores, ReportSort};
    use crate::report::x_pairwise_par::QueryGroup;
    let id = |accession: &str, version: Option<i32>| {
        ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            name: None,
            accession: Some(accession.as_bytes().to_vec()),
            release: None,
            version,
        })
    };
    let (a, b, c) = (id("A", Some(1)), id("B", Some(1)), id("C", None));
    let (a2, a_any) = (id("A", Some(2)), id("A", None));
    let sorts = [(Some(1), None), (None, Some(1)), (Some(1), Some(1))]
        .map(|(hits, hsps)| ReportSort { hits, hsps });
    // Whether some order of the ids is read again as other hits than the sort's.
    let regroups = |ids: &[ParsedSeqId]| {
        let (s_idxs, matches) = runs_of(ids);
        let read_ids: Vec<(u32, ParsedSeqId)> = (0u32..).zip(ids.iter().cloned()).collect();
        let mut changed = false;
        for order in orders(ids.len()) {
            let scores: Vec<HspScores> = order
                .iter()
                .map(|&at| HspScores {
                    bits: at as f64,
                    evalue: 1.0,
                    num_ident: 1,
                    length: 1,
                    query_from: 0,
                    query_to_open: 1,
                    query_sort_start: 0,
                    subject_sort_start: 0,
                    unconverted: false,
                    untranslated: false,
                    unread_rows: [false; 2],
                    unread_table: false,
                    unread_scores: false,
                    seq_evalue: -1.0,
                    seq_percent_identity: -1.0,
                })
                .collect();
            for sort in sorts {
                let hits = |reread| {
                    let sorted = QueryGroup::sorted_reads(&s_idxs, &scores, reread, sort, false);
                    sorted.expect("a sort").0
                };
                let read = hits(SortReread::Read(&read_ids));
                changed |= read != hits(SortReread::Stands);
                assert_eq!(read, hits(matches.reread(&read_ids)), "{ids:?} {sort:?}");
            }
        }
        assert_eq!(matches.regroup(), changed, "{ids:?}");
        changed
    };
    for stands in [
        vec![a.clone()],
        vec![a.clone(), a.clone(), a.clone()],
        vec![a.clone(), b.clone()],
        vec![a.clone(), a.clone(), b.clone(), c.clone(), c.clone()],
        // Two runs of one accession whose versions do not `Match`.
        vec![a.clone(), a.clone(), a2.clone()],
    ] {
        assert!(!regroups(&stands));
    }
    for read_again in [
        vec![a.clone(), b.clone(), a.clone()],
        vec![a.clone(), b.clone(), a_any.clone()],
        vec![a.clone(), a_any.clone(), a2.clone()],
    ] {
        assert!(regroups(&read_again));
    }
}

#[test]
fn seq_align_ids_match_compares_each_hsp_s_own_id() {
    // NCBI's display compares each alignment's id with that of the alignment it showed last:
    // stretches of HSPs by their first index (`PairwiseConfig::seq_align_ids`).
    let text = |version: Option<i32>| {
        ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            name: None,
            accession: Some(b"X".to_vec()),
            release: None,
            version,
        })
    };
    let config = crate::report::pairwise::PairwiseConfig {
        seq_align_ids: vec![(0, text(Some(1))), (2, text(None)), (3, text(Some(2)))],
        ..Default::default()
    };
    let matching = |config: &crate::report::pairwise::PairwiseConfig, a, b| {
        crate::report::pairwise::seq_align_ids_match(&config.seq_align_ids, a, b)
    };
    // HSPs 0 and 1 are `X.1`, 2 `X`, 3 and on `X.2`.
    assert!(matching(&config, 0, 1));
    assert!(matching(&config, 1, 2));
    assert!(matching(&config, 2, 5));
    assert!(!matching(&config, 1, 3));
    assert!(!matching(&config, 5, 0));
    // No ids (every search, and a query whose ids cannot match): no HSP continues another.
    assert!(!matching(&Default::default(), 0, 0));
}

#[test]
fn refuse_writer_groups_refuses_runs_the_writer_joins() {
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    let make = |acc: &[u8]| {
        let id = ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            name: None,
            accession: Some(acc.to_vec()),
            release: None,
            version: Some(1),
        });
        let defline = BlastDefline {
            ids: vec![id],
            ..BlastDefline::default()
        };
        Arc::new(
            ParsedSubject::new(DeflineSet {
                deflines: vec![defline],
                utf8: false,
            })
            .unwrap(),
        )
    };
    let shown_of = |parsed: Arc<ParsedSubject>| SourceShown {
        title: Arc::from(&b""[..]),
        parsed: Some(parsed),
        source: SourceTaxname::default(),
        length: 0,
        oid: None,
    };
    let copy = make(b"AB000011");
    let other = make(b"AB000012");
    // Sources 0 and 1 are copies of one database record, which the writer shows in one hit.
    let shown = vec![shown_of(Arc::clone(&copy)), shown_of(copy), shown_of(other)];
    // Runs of the sources 0 and 2: two hits, as NCBI's.
    let apart = plan_of(vec![0, 0, 1], vec![0, 2], 2, Vec::new());
    assert!(refuse_writer_groups(&apart, &shown).is_ok());
    // Runs of the copies 0 and 1 follow each other: the writer joins them, NCBI does not.
    let copies = plan_of(vec![0, 1], vec![0, 1], 2, Vec::new());
    assert!(refuse_writer_groups(&copies, &shown).is_err());
    // Two runs of the source 0 (ids of one Bioseq that do not match) follow each other: two hits,
    // as NCBI's, which the writer keeps apart by their hits (`hits_by_runs`).
    let one_bioseq = plan_of(vec![0, 1], vec![0, 0], 2, Vec::new());
    assert!(one_bioseq.hits_by_runs);
    assert!(refuse_writer_groups(&one_bioseq, &shown).is_ok());
}

#[test]
fn one_bioseq_in_two_hits_is_refused_where_ncbi_joins_its_rows() {
    let of_runs = |runs: &[u32]| bioseq_in_hits(runs.iter().copied().enumerate());
    assert!(of_runs(&[0, 2, 0]));
    assert!(of_runs(&[1, 1]));
    assert!(!of_runs(&[0, 1, 2]));
    // A `-subject` Bioseq (source 7) shown in the hit 0 of another whose ids match (source 8) is
    // in two hits where it is the first of the hit 2 too (NCBI's `CAlnMix` makes one sequence of
    // it), and in one where the hits that show it are one (noted twice, or its own).
    let ids = [ParsedSeqId::Gi(11), ParsedSeqId::Gi(12)];
    let mut joined = JoinedBioseqs::default();
    joined.note(0, 7, &ids[0], 1);
    joined.note(0, 7, &ids[1], 2);
    let runs = [8u32, 9, 7];
    assert!(!of_runs(&runs));
    let with_joined =
        |runs: &[u32]| bioseq_in_hits(runs.iter().copied().enumerate().chain(joined.hit_sources()));
    assert!(with_joined(&runs));
    assert!(!with_joined(&[8, 9]));
    assert!(!bioseq_in_hits([(1, 7), (1, 7), (0, 8)]));
<<<<<<< ours
    // `hits_of_one_subject` finds the joined Bioseq's two hits. A subject that no sequence holds
    // (source 0) in two hits is not counted; under a sort the sort's join (asked only then) decides.
    let sorted = ReportSort {
        hits: Some(4),
        ..ReportSort::default()
    };
    let unsorted = ReportSort::default();
    let of = |runs: &[u32], joined: &JoinedBioseqs<'_>, sources: &[SubjectSource], sort, join| {
        let (held, refusal) = hits_of_one_subject((runs, joined), sources, sort, || join);
        (held, refusal.is_err())
    };
    assert_eq!(of(&runs, &joined, &[], unsorted, true), (true, false));
    assert_eq!(of(&runs, &joined, &[], sorted, true), (true, false));
||||||| base
    assert!(refuse_bioseq_in_hits(true, ReportSort::default()).is_err());
    assert!(refuse_bioseq_in_hits(false, ReportSort::default()).is_ok());
    let sorted = ReportSort {
        hits: Some(4),
        ..ReportSort::default()
    };
    assert!(sorted.sorts());
    assert!(refuse_bioseq_in_hits(false, sorted).is_err());
    // `hits_of_one_subject`: the joined Bioseq's two hits refuse the query-anchored formats and the
    // sorts, not the pairwise format unsorted. A subject that no sequence holds (source 0) in two
    // hits is not counted; under a sort the sort's join (asked only then) decides.
    let anchored = PairwiseView::QueryAnchored {
        identity: true,
        anchored: true,
    };
    let unsorted = ReportSort::default();
    let of = |runs: &[u32], joined: &JoinedBioseqs<'_>, sources: &[SubjectSource], shown, join| {
        hits_of_one_subject((runs, joined), sources, shown, || join)
    };
    let (held, refusal) = of(&runs, &joined, &[], (anchored, unsorted), false);
    assert!(held && refusal.is_err());
    let (held, refusal) = of(
        &runs,
        &joined,
        &[],
        (PairwiseView::Pairwise, unsorted),
        false,
    );
    assert!(held && refusal.is_ok());
    let (held, refusal) = of(&runs, &joined, &[], (PairwiseView::Pairwise, sorted), false);
    assert!(held && refusal.is_err());
=======
    assert!(refuse_bioseq_in_hits(true).is_err());
    assert!(refuse_bioseq_in_hits(false).is_ok());
    // `hits_of_one_subject`: the joined Bioseq's two hits refuse the query-anchored formats, not
    // the pairwise format, sorted or not (the writer joins the hits of matching Seq-align ids that
    // a sort puts next to each other). A subject that no sequence holds (source 0) in two hits is
    // not counted.
    let anchored = PairwiseView::QueryAnchored {
        identity: true,
        anchored: true,
    };
    let of = |runs: &[u32], joined: &JoinedBioseqs<'_>, sources: &[SubjectSource], view| {
        hits_of_one_subject((runs, joined), sources, view, || vec![true; runs.len()])
    };
    let (held, refusal) = of(&runs, &joined, &[], anchored);
    assert!(held && refusal.is_err());
    let (held, refusal) = of(&runs, &joined, &[], PairwiseView::Pairwise);
    assert!(held && refusal.is_ok());
>>>>>>> theirs
    let none = JoinedBioseqs::default();
    let nowhere = [SubjectSource::NoBioseq(kcd8_gi_subject())];
<<<<<<< ours
    let of = |runs, sort, join| of(runs, &none, &nowhere, sort, join);
    assert_eq!(of(&[0, 1, 0], unsorted, true), (false, false));
    assert_eq!(of(&[0, 1, 0], sorted, true), (false, true));
    assert_eq!(of(&[0, 1, 0], sorted, false), (false, false));
    assert_eq!(of(&[0, 1, 0, 1], sorted, true), (true, true));
}

/// `refuse_bioseq_in_rows`: one Bioseq in two of the hits that the query-anchored formats show, by
/// their count after the sort; a hit past it, or a subject that no sequence holds, is not asked.
#[test]
fn one_bioseq_in_two_shown_hits_is_refused_in_query_anchored_rows() {
    let hit = |id: &'static str, bits| vec![align_of((id, bits), "", "")];
    const FIRST: &str = "genbank { name \"LOCN\" }";
    const LATER: &str = "genbank { accession \"XY000002\", version 1 }";
    const OTHER: &str = "local str \"other\"";
    let hits = [hit(FIRST, 90), hit(OTHER, 50), hit(LATER, 10)];
    let sort = ReportSort {
        hits: Some(1),
        hsps: None,
    };
    let mut pq = plan_of_hits(&hits, sort, 500);
    pq.runs[2] = 0;
    pq.hits_by_runs = true;
    let refused = |sort, count| refuse_bioseq_in_rows(&pq, &[], (sort, false, count)).is_err();
    assert!(refused(sort, 500) && refused(sort, 3) && !refused(sort, 2));
    assert!(refused(ReportSort::default(), 3) && !refused(ReportSort::default(), 2));
    let nowhere = [SubjectSource::NoBioseq(kcd8_gi_subject())];
    assert!(refuse_bioseq_in_rows(&pq, &nowhere, (sort, false, 500)).is_ok());
||||||| base
    let (held, refusal) = of(&[0, 1, 0], &none, &nowhere, (anchored, unsorted), true);
    assert!(!held && refusal.is_ok());
    let (held, refusal) = of(
        &[0, 1, 0],
        &none,
        &nowhere,
        (PairwiseView::Pairwise, sorted),
        true,
    );
    assert!(!held && refusal.is_err());
    let (held, refusal) = of(
        &[0, 1, 0],
        &none,
        &nowhere,
        (PairwiseView::Pairwise, sorted),
        false,
    );
    assert!(!held && refusal.is_ok());
=======
    let (held, refusal) = of(&[0, 1, 0], &none, &nowhere, anchored);
    assert!(!held && refusal.is_ok());
    let (held, refusal) = of(&[0, 1, 0], &none, &nowhere, PairwiseView::Pairwise);
    assert!(!held && refusal.is_ok());
    // Only the hits that the alignments show count (`PruneSeqalign`), also a joined Bioseq's.
    let of_shown = |runs: &[u32], joined: &JoinedBioseqs<'_>, shown: &[bool]| {
        hits_of_one_subject((runs, joined), &[], anchored, || shown.to_vec())
    };
    for (shown, refused) in [([true, true, false], false), ([true, false, true], true)] {
        let (held, refusal) = of_shown(&[0, 1, 0], &none, &shown);
        assert!(held && refusal.is_err() == refused);
        let (held, refusal) = of_shown(&runs, &joined, &shown);
        assert!(held && refusal.is_err() == refused);
    }
>>>>>>> theirs
}

// Line RG-KB item 12i-d2 (rows kb12id2_al3_0, 0h, np0): the hits `pir|AB12|` and `lcl|AB12` of one
// database sequence share the subject of the first id; NCBI BLAST+ 2.17.0 describes the second by
// its own id (`AB12 other loc`): the record of its subject (`PlannedQuery::described`) has that id
// and title, and no other subject's record changes.
#[test]
fn a_hit_is_described_by_its_own_id_on_its_subjects_record() {
    use crate::seqid::{BlastDefline, DeflineSet};
    let of_another_line =
        |runs: &[u32], ids: &[&ParsedSeqId], sources: &[SubjectSource], gi_shown| {
            let hits = runs.iter().copied().zip(ids.iter().copied());
            refuse_hit_of_another_line(hits, sources, gi_shown)
        };
    let id = |text: &str| {
        crate::seqid::parse::seq_id_from_text(
            text.as_bytes(),
            crate::seqid::accguide::parse_flags::ANY_RAW,
            &mut |_| {},
        )
        .expect("a Seq-id")
    };
    let line = |title: &[u8], ids: Vec<ParsedSeqId>| BlastDefline {
        title: Some(title.to_vec()),
        ids,
        ..BlastDefline::default()
    };
    let set = DeflineSet {
        deflines: vec![
            line(b"other loc", vec![id("lcl|AB12"), id("gb||AB12")]),
            line(b"other acc", vec![id("pir|AB12|")]),
        ],
        utf8: false,
    };
<<<<<<< ours
    let (pir, local, name) = (id("pir|AB12|"), id("lcl|AB12"), id("gb||AB12"));
    let subject = ParsedSubject::of_seq_align_id(set, Some(&pir)).unwrap();
    let sources = [
        SubjectSource::Database {
            oid: 0,
            ordinal: 0,
            header: ReportedHeader::Parsed(Arc::new(subject)),
        },
        SubjectSource::NoBioseq(kcd8_gi_subject()),
    ];
    assert!(of_another_line(&[0, 0], &[&pir, &local], &sources, false).is_err());
    assert!(of_another_line(&[0], &[&local], &sources, false).is_err());
    assert!(of_another_line(&[0, 1], &[&pir, &local], &sources, false).is_ok());
    assert!(of_another_line(&[1, 0], &[&local, &pir], &sources, false).is_ok());
    let by_local = ParsedSubject::of_seq_align_id(
        DeflineSet {
            deflines: vec![
                line(b"other loc", vec![id("lcl|AB12"), id("gb||AB12")]),
                line(b"other acc", vec![id("pir|AB12|")]),
            ],
||||||| base
    let (pir, local, name) = (id("pir|AB12|"), id("lcl|AB12"), id("gb||AB12"));
    let subject = ParsedSubject::of_seq_align_id(set, Some(&pir)).unwrap();
    let sources = [
        SubjectSource::Database {
            oid: 0,
            ordinal: 0,
            header: ReportedHeader::Parsed(Arc::new(subject)),
        },
        SubjectSource::NoBioseq(kcd8_gi_subject()),
    ];
    assert!(refuse_hit_of_another_line(&[0, 0], &[&pir, &local], &sources, false).is_err());
    assert!(refuse_hit_of_another_line(&[0], &[&local], &sources, false).is_err());
    assert!(refuse_hit_of_another_line(&[0, 1], &[&pir, &local], &sources, false).is_ok());
    assert!(refuse_hit_of_another_line(&[1, 0], &[&local, &pir], &sources, false).is_ok());
    let by_local = ParsedSubject::of_seq_align_id(
        DeflineSet {
            deflines: vec![
                line(b"other loc", vec![id("lcl|AB12"), id("gb||AB12")]),
                line(b"other acc", vec![id("pir|AB12|")]),
            ],
=======
    let subject = Arc::new(ParsedSubject::of_seq_align_id(set, Some(&id("pir|AB12|"))).unwrap());
    let titled = Arc::new(
        ParsedSubject::new(DeflineSet {
            deflines: vec![line(b"a held one", vec![id("gb|AAA00001.1|")])],
>>>>>>> theirs
            utf8: false,
        })
        .unwrap(),
    );
    let shown = [&subject, &titled].map(|parsed| SourceShown {
        title: Arc::from(&b""[..]),
        parsed: Some(Arc::clone(parsed)),
        source: SourceTaxname::default(),
        length: 1,
        oid: None,
    });
    let mut pq = plan_of(vec![0, 1, 2], vec![0, 0, 0], 3, Vec::new());
    pq.described_hits = vec![
        DescribedHit {
            subject: 1,
            id: id("lcl|AB12"),
            title: HitDescription::Title(DescribedTitle::Line(0)),
        },
<<<<<<< ours
        Some(&local),
    )
    .unwrap();
    let of_local = [SubjectSource::Database {
        oid: 0,
        ordinal: 0,
        header: ReportedHeader::Parsed(Arc::new(by_local)),
    }];
    assert!(of_another_line(&[0, 0], &[&local, &name], &of_local, false).is_ok());
    assert!(of_another_line(&[0, 0], &[&local, &pir], &of_local, false).is_err());
    // Rows kb12id2_al10_np0: one line, which does not hold the second id `pir|ABCDE12|`: NCBI's
    // `GetDisplayIds` takes that last line for it too, with the GI 0, so both hits show the line
    // `ABCDE12 other loc`; a GI of the line, which `-show_gis` and `-html` show, is the first
    // hit's alone.
    let (local, other) = (id("lcl|ABCDE12"), id("pir|ABCDE12|"));
    let of_one_line = |ids: Vec<ParsedSeqId>| {
        let set = DeflineSet {
            deflines: vec![line(b"other loc", ids)],
            utf8: false,
||||||| base
        Some(&local),
    )
    .unwrap();
    let of_local = [SubjectSource::Database {
        oid: 0,
        ordinal: 0,
        header: ReportedHeader::Parsed(Arc::new(by_local)),
    }];
    assert!(refuse_hit_of_another_line(&[0, 0], &[&local, &name], &of_local, false).is_ok());
    assert!(refuse_hit_of_another_line(&[0, 0], &[&local, &pir], &of_local, false).is_err());
    // Rows kb12id2_al10_np0: one line, which does not hold the second id `pir|ABCDE12|`: NCBI's
    // `GetDisplayIds` takes that last line for it too, with the GI 0, so both hits show the line
    // `ABCDE12 other loc`; a GI of the line, which `-show_gis` and `-html` show, is the first
    // hit's alone.
    let (local, other) = (id("lcl|ABCDE12"), id("pir|ABCDE12|"));
    let of_one_line = |ids: Vec<ParsedSeqId>| {
        let set = DeflineSet {
            deflines: vec![line(b"other loc", ids)],
            utf8: false,
=======
        DescribedHit {
            subject: 2,
            id: id("pir|AB12|"),
            title: HitDescription::Source(1, true),
        },
    ];
    let lines: Vec<_> = pq
        .subjects_parsed(&shown)
        .map(|parsed| {
            let (start, title) = parsed.unwrap().description(true);
            (start, title.text)
        })
        .collect();
    let own = subject.description(true);
    assert_eq!(lines[0], (own.0.clone(), own.1.text));
    assert_eq!(lines[1].1, b"other loc");
    assert_ne!(lines[1].0, own.0);
    assert_eq!(lines[2], (own.0, b"a held one".to_vec()));
}

// Without the prefetch NCBI's report looks up the first Seq-align of each hit of its table, then
// every Seq-align of the display's hits, both in the sorted order (rows i_far .0hs2npnd1 and
// .0sh1hs2npnd2): `-sorthsps 3` puts `X` before `X.1`. A sort gives the order also where
// no two ids differ and `Match`: `gi|11|`, the GI of `X.1`'s line, loads the sequence that `X` then
// finds, so `-sorthits 3`, which puts `X` first, decides which `X` finds (row
// `sh1_ids_order_npsh1`). Without a sort it is then that of the Seq-aligns (none).
#[test]
fn the_lookups_without_the_prefetch_follow_the_sorted_hits() {
    use crate::report::serial::asn_types::{table::named, view::V};
    let genbank = |accession: &str, version: &str| {
        format!("genbank {{ accession \"{accession}\"{version} }}")
    };
    let (x1, x) = (genbank("X", ", version 1"), genbank("X", ""));
    let y = genbank("Y", ", version 1");
    let gi = "gi 11".to_string();
    let sort_of = |hits, hsps| Some(crate::report::hit_sort::ReportSort { hits, hsps });
    let hsps = sort_of(None, Some(3));
    for (ids, sort, table, display) in [
        ([&x1, &x, &y], hsps, vec![1, 2], vec![1, 0]),
        ([&x1, &x, &y], None, vec![0, 2], vec![0, 1]),
        ([&x1, &x1, &y], hsps, vec![1, 2], vec![1, 0]),
        ([&x1, &x1, &y], None, vec![], vec![]),
        ([&gi, &x, &y], sort_of(Some(3), None), vec![1, 2], vec![1]),
        ([&gi, &x, &y], None, vec![], vec![]),
    ] {
        let values: Vec<_> = ids
            .iter()
            .zip([2, 10, 9])
            .map(|(id, num_ident)| identity_align_of(id, num_ident, (None, false)))
            .collect();
        let set: Vec<_> = values
            .iter()
            .map(|value| V::new(named::SEQ_ALIGN, value))
            .collect();
        let aligns = crate::report::serial::seqalign_read::read_set(&set, false);
        let id = |i: usize| aligns[i].seq_id(1).ok().unwrap();
        // The table of two hits, the alignments of one.
        let set = aligns.iter().copied();
        let order = match sort {
            Some(sort) => sorted_read_hits(set, sort, false, (2, 1)),
            None => LookupOrder::unsorted(set, (2, 1)),
>>>>>>> theirs
        };
<<<<<<< ours
        [SubjectSource::Database {
            oid: 0,
            ordinal: 0,
            header: ReportedHeader::Parsed(Arc::new(
                ParsedSubject::of_seq_align_id(set, Some(&local)).unwrap(),
            )),
        }]
    };
    let without_gi = of_one_line(vec![local.clone(), id("gb||ABCDE12")]);
    for gi_shown in [false, true] {
        assert!(of_another_line(&[0, 0], &[&local, &other], &without_gi, gi_shown).is_ok());
||||||| base
        [SubjectSource::Database {
            oid: 0,
            ordinal: 0,
            header: ReportedHeader::Parsed(Arc::new(
                ParsedSubject::of_seq_align_id(set, Some(&local)).unwrap(),
            )),
        }]
    };
    let without_gi = of_one_line(vec![local.clone(), id("gb||ABCDE12")]);
    for gi_shown in [false, true] {
        assert!(
            refuse_hit_of_another_line(&[0, 0], &[&local, &other], &without_gi, gi_shown).is_ok()
        );
=======
        let expected = (!table.is_empty()).then(|| LookupOrder {
            table: table.iter().map(|&i| (i, id(i))).collect(),
            display: display.iter().map(|&i| (i, id(i))).collect(),
        });
        assert_eq!(order, expected, "{ids:?} {sort:?}");
>>>>>>> theirs
    }
<<<<<<< ours
    let with_gi = of_one_line(vec![id("gi|7"), local.clone(), id("gb||ABCDE12")]);
    assert!(of_another_line(&[0, 0], &[&local, &other], &with_gi, false).is_ok());
    assert!(of_another_line(&[0, 0], &[&local, &other], &with_gi, true).is_err());
||||||| base
    let with_gi = of_one_line(vec![id("gi|7"), local.clone(), id("gb||ABCDE12")]);
    assert!(refuse_hit_of_another_line(&[0, 0], &[&local, &other], &with_gi, false).is_ok());
    assert!(refuse_hit_of_another_line(&[0, 0], &[&local, &other], &with_gi, true).is_err());
=======
>>>>>>> theirs
}

fn kcd8_gi_subject() -> Arc<ParsedSubject> {
    use crate::seqid::{model::ObjectId, BlastDefline, DeflineSet};
    let set = DeflineSet {
        deflines: vec![BlastDefline {
            title: Some(b"db own title".to_vec()),
            ids: vec![
                ParsedSeqId::Gi(91008),
                ParsedSeqId::Local(ObjectId::Str(b"kcd8".to_vec())),
            ],
            ..BlastDefline::default()
        }],
        utf8: false,
    };
    Arc::new(ParsedSubject::of_seq_align_id(set, None).unwrap())
}

fn query_seq(id: &str, title: &str, protein: bool) -> String {
    let inst = if protein {
        "repr raw, mol aa, length 4, seq-data iupacaa \"ACDE\""
    } else {
        "repr raw, mol na, length 4, seq-data iupacna \"ACGT\""
    };
    format!(
        "seq {{ id {{ local str \"{id}\" }}, descr {{ title \"{title}\" }}, inst {{ {inst} }} }}"
    )
}

fn parse_query_bioseqs(seqs: &[String]) -> (crate::report::serial::asn_types::Value, usize) {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    (value.unwrap(), seqs.len())
}

fn query_entries_of<'a>(
    value: &'a crate::report::serial::asn_types::Value,
    count: usize,
) -> Vec<QueryEntry<'a>> {
    use crate::report::archive::read::request::Bioseq;
    use crate::report::serial::asn_types::table::{member, named};
    use crate::report::serial::asn_types::view::V;
    let set = V::new(named::BIOSEQ_SET, value);
    (0..count)
        .map(|n| {
            let bioseq = Bioseq::of(
                set.field(member::bioseq_set::SEQ_SET)
                    .item(n)
                    .unwrap()
                    .choice()
                    .1,
            );
            QueryEntry::new(bioseq, true)
        })
        .collect()
}

/// `subject` with the title that its display id's query gives its description line, if any.
fn described_by_query(
    subject: &mut Arc<ParsedSubject>,
    scope: &ScopeBioseqs<'_, '_>,
    looked_at: Option<u32>,
) -> Result<()> {
    if let Some(record) = describing_query(subject, scope, looked_at)? {
        Arc::make_mut(subject).set_described_as(record);
    }
    Ok(())
}

// In a blastn archive, a database sequence whose display id names a nucleotide query with a
// punctuation-only title `, ,` is not refused and stops at the end of the title (`, `,
// PD-LOSAT-NCBI-DEFECTS exception 2); the same punctuation title on a protein query is refused.
#[test]
fn blastn_described_punctuation_query_title_stops_at_end_without_refusal() {
    let oid = || crate::seqdb::Oid::of_unrestricted(0);
    let (nucl_value, nucl_count) = parse_query_bioseqs(&[query_seq("kcd8", ", ,", false)]);
    let nucl_queries = query_entries_of(&nucl_value, nucl_count);
    let nucl_scope = ScopeBioseqs::new(&nucl_queries, &[], &LoaderRun::default(), false);
    let mut nucl_subject = kcd8_gi_subject();
    described_by_query(&mut nucl_subject, &nucl_scope, None).unwrap();
    assert!(nucl_subject.described_by_other());
    assert!(!nucl_subject.description_protein(false));
    check_pairwise_parsed(&nucl_subject, HitLoad::Loaded, false, false, oid, PROGRAM).unwrap();
    let (_, title, caught) = nucl_subject.description_line(false);
    assert!(!caught);
    assert_eq!(title.text, b", ");

    let (prot_value, prot_count) = parse_query_bioseqs(&[query_seq("kcd8", ", ,", true)]);
    let prot_queries = query_entries_of(&prot_value, prot_count);
    let prot_scope = ScopeBioseqs::new(&prot_queries, &[], &LoaderRun::default(), false);
    let mut prot_subject = kcd8_gi_subject();
    described_by_query(&mut prot_subject, &prot_scope, None).unwrap();
    let err = check_pairwise_parsed(&prot_subject, HitLoad::Loaded, true, false, oid, PROGRAM)
        .unwrap_err();
    let message = format!("{err:#}");
    assert!(
        message.contains("definition line generator reads past the end of"),
        "{message}"
    );
}

// Where two query Bioseqs of the request share the handle of a database sequence's display id
// (for example `lcl|kcd8` and `lcl|KCD8`), the scope finds the first added (`x_FindBestTSE`
// keeps the static TSE of the lowest blob order; item L2Q of line RG-F3, 2026-12-05: NCBI BLAST+
// 2.17.0 shows query 1 for two query Bioseqs of one id), whose title describes the subject. NCBI's
// bytes: the rows `l2q_disp_b_pd_0` and `l2q_disp_b_0` of tests/blast_formatter/cases.tsv
// (`lcl|KCD8` added first describes the subject `kcd8`).
#[test]
fn described_by_query_takes_the_first_query_bioseq_of_a_display_id() {
    let (value, count) = parse_query_bioseqs(&[
        query_seq("kcd8", "first", true),
        query_seq("KCD8", "second", true),
    ]);
    let queries = query_entries_of(&value, count);
    let scope = ScopeBioseqs::new(&queries, &[], &LoaderRun::default(), false);
    let mut subject = kcd8_gi_subject();
    described_by_query(&mut subject, &scope, None).unwrap();
    assert!(subject.described_by_other());
    let (_, title, _) = subject.description_line(true);
    assert_eq!(title.text, b"first");
}

// The writer reads the other rows that the pre-pass kept (`OtherRows`, by query index, in the
// queries' order; `of_query`, which also reads `DisplayEnds`): a query that has some reads its
// own, every other query none.
#[test]
fn the_writer_reads_the_other_rows_kept_for_its_query() {
    let other_rows: OtherRows = vec![
        (1, vec![(SeqKey::Query, true)]),
        (4, vec![(SeqKey::Row(2), false), (SeqKey::Row(7), true)]),
    ];
    for q in [0, 2, 3, 5, 9] {
        assert!(of_query(&other_rows, q).is_none(), "query {q}");
    }
    assert_eq!(of_query(&other_rows, 1), Some(&vec![(SeqKey::Query, true)]));
    assert_eq!(
        of_query(&other_rows, 4),
        Some(&vec![(SeqKey::Row(2), false), (SeqKey::Row(7), true)])
    );
    assert!(of_query::<Vec<(SeqKey, bool)>>(&[], 0).is_none());
}

/// The query rows of the other molecule than the subjects' or the section's rows' that the
/// pre-pass keeps for a query (`validate_object_hits`) reach its section's writer
/// (`of_query`): the query-anchored report of a BLASTP archive whose Seq-align's query id
/// names a nucleotide query sequence, and of a BLASTN archive whose names a protein one, gives
/// NCBI's bytes (the rows `l2q_bpng2_1` and `l2q_bnpg1_1` of tests/blast_formatter/cases.tsv, with
/// LOSAT's version statement; NCBI BLAST+ 2.17.0).
#[test]
fn the_rows_of_the_other_molecule_kept_for_a_query_reach_its_section() {
    let rows = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/blast_formatter");
    for (archive, row) in [("l2q_bpng2", "l2q_bpng2_1"), ("l2q_bnpg1", "l2q_bnpg1_1")] {
        let bytes = std::fs::read(format!("{rows}/in/{archive}.asn")).unwrap();
        let line: Vec<std::ffi::OsString> = ["-archive", "-", "-outfmt", "1"]
            .iter()
            .map(Into::into)
            .collect();
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let status = super::super::run_with(&line, &mut &bytes[..], &mut out, &mut err);
        assert_eq!((status, err.as_slice()), (0, &b""[..]), "{row}");
        // NCBI's bytes with LOSAT's version statement (`crate::wording`).
        let ncbi = std::fs::read(format!("{rows}/ncbi/{row}.out")).unwrap();
        let ncbi = crate::wording::losat_output_bytes(&ncbi);
        assert!(out == *ncbi, "{row}:\n{}", String::from_utf8_lossy(&out));
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:497-498
// The title that a database sequence's line takes from the query Bioseq its display id names is
// `GenerateDefline` of the whole query Bioseq (`fLeavePrefixSuffix`): an untitled query with a
// BioSource gives the organism's title, as a record subject's
// (`a_request_bioseq_s_titles_are_generated_of_the_whole_bioseq`), not an empty title.
#[test]
fn described_by_query_takes_the_title_of_the_whole_query_bioseq() {
    const SOURCE: &str =
        "source { org { taxname \"Homo sapiens\", db { { db \"taxon\", tag id 9606 } } } }";
    for (protein, inst, expected) in [
        (
            false,
            "repr raw, mol na, length 4, seq-data iupacna \"ACGT\"",
            &b"Homo sapiens"[..],
        ),
        (
            true,
            "repr raw, mol aa, length 4, seq-data iupacaa \"ACDE\"",
            &b"unnamed protein product [Homo sapiens]"[..],
        ),
    ] {
        let seq = format!(
            "seq {{ id {{ local str \"kcd8\" }}, descr {{ {SOURCE} }}, inst {{ {inst} }} }}"
        );
        let (value, count) = parse_query_bioseqs(&[seq]);
        let queries = query_entries_of(&value, count);
        let scope = ScopeBioseqs::new(&queries, &[], &LoaderRun::default(), false);
        let mut subject = kcd8_gi_subject();
        described_by_query(&mut subject, &scope, None).unwrap();
        assert_eq!(subject.description_protein(!protein), protein);
        let (_, title, caught) = subject.description_line(protein);
        assert!(!caught, "{protein}");
        assert_eq!(title.text, expected, "{protein}");
    }
}

/// The text of a protein Bioseq of the GenBank ids of the accessions `accs` (version 1) titled
/// `title`.
fn genbank_seq(accs: &[&str], title: &str) -> String {
    let ids: Vec<String> = accs
        .iter()
        .map(|acc| format!("genbank {{ accession \"{acc}\", version 1 }}"))
        .collect();
    format!(
        "seq {{ id {{ {} }}, descr {{ title \"{title}\" }}, inst {{ repr raw, mol aa, length 4, \
         seq-data iupacaa \"ACDE\" }} }}",
        ids.join(", ")
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
// The description line of a hit on a `-subject` Bioseq shows the title of the Bioseq that the
// hit's display id finds (`ScopeBioseqs::line_shows`, `lines_of_others`, `describe_by_other`),
// the id staying the hit's: an earlier `-subject` Bioseq's (cell `f_l83_32_min` of review 9 M-10
// of line RG-F3 item WKF-L3) or a query Bioseq's (cell `m10b`), NCBI BLAST+ 2.17.0 rc 0, each
// twice.
#[test]
fn a_subject_s_description_line_shows_the_title_that_its_display_id_finds() {
    let (value, count) = parse_query_bioseqs(&[
        genbank_seq(&["AB000051"], "S0"),
        genbank_seq(&["AB000051", "AB000021"], "S1"),
        genbank_seq(&["AB000051"], "own A"),
        genbank_seq(&["AB000051"], ", ,"),
    ]);
    let entries = query_entries_of(&value, count);
    let bioseqs: Vec<_> = (entries.iter())
        .map(|entry| entry.bioseq().unwrap())
        .collect();
    let subjects = &bioseqs[..2];
    let ids: Vec<&ParsedSeqId> = bioseqs[1].ids().collect();
    let (best, other) = (ids[0], ids[1]);
    let sources = [SubjectSource::Bioseq(0), SubjectSource::Bioseq(1)];
    let places = |line: Option<LineBioseq<'_>>| line.map(|(found, at)| (found.place(), at));
    let subject = || {
        let ids = crate::blastinput::fasta_reader::believed::BelievedIds::new(
            bioseqs[1].ids().cloned().collect(),
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        );
        Arc::new(ParsedSubject::of_record(&ids, b"S1"))
    };
    let own_id = subject().description_line(true).0;

    let scope = ScopeBioseqs::new(&[], subjects, &LoaderRun::default(), false);
    let first = (bioseqs[0].place(), Some(0));
    let shows = |source: usize, id| places(scope.line_shows(&sources[source], id, None).unwrap());
    assert_eq!(shows(1, other), Some(first));
    // The Bioseq that its display id finds, by another id and by that id.
    assert_eq!(shows(0, other), None);
    assert_eq!(shows(0, best), None);

    // The lines that the table prints, each subject asked once.
    let sort = (ReportSort::default(), false, 500);
    let lines = |rows: usize| -> Vec<(usize, usize, Option<usize>)> {
        let mut plan = plan_of(Vec::new(), vec![0, 1], 2, Vec::new());
        plan.table_rows = rows;
        let plans = [plan];
        let others = lines_of_others(&plans, &sources, &scope, sort).unwrap();
        let places = |(at, (found, subject)): (usize, LineBioseq<'_>)| (at, found.place(), subject);
        assert!(others.by_hit.is_empty());
        others.by_source.into_iter().map(places).collect()
    };
    assert_eq!(lines(2), [(1_usize, first.0, first.1)]);
    assert!(lines(1).is_empty());

    let mut described = subject();
    let line = scope.line_shows(&sources[1], other, None).unwrap().unwrap();
    describe_by_other(&mut described, &scope, line, true).unwrap();
    let (id, title, caught) = described.description_line(true);
    assert_eq!(
        (id, title.text.as_slice(), caught),
        (own_id.clone(), &b"S0"[..], false)
    );

    // A query Bioseq answers first; its title is judged by its own molecule's rules, also on the
    // line of a nucleotide subject (tblastn).
    for (query, expected) in [(2, Some(&b"own A"[..])), (3, None)] {
        let queries = &entries[query..=query];
        let scope = ScopeBioseqs::new(queries, subjects, &LoaderRun::default(), false);
        let line = scope.line_shows(&sources[1], other, None).unwrap();
        assert_eq!(places(line), Some((bioseqs[query].place(), None)));
        for protein_subjects in [true, false] {
            let mut described = subject();
            let made = describe_by_other(&mut described, &scope, line.unwrap(), protein_subjects);
            let Some(expected) = expected else {
                let message = format!("{:#}", made.unwrap_err());
                assert!(
                    message.contains("definition line generator reads past the end of"),
                    "{message}"
                );
                continue;
            };
            made.unwrap();
            let (id, title, _) = described.description_line(protein_subjects);
            assert_eq!((id, title.text.as_slice()), (own_id.clone(), expected));
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:498,1084,1126
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2254,2273
// The subjects whose titles the pairwise report may read (`shown_subjects`): of each query, its
// hits up to the first that no part of the report reads (every hit under a sort or in a
// PSI-BLAST report, `every_hit`) and the `-subject` Bioseqs joined to a hit (the runs past
// `hits`); no other subject's title is made.
#[test]
fn the_titles_made_are_those_of_the_shown_hits_and_the_joined_bioseqs() {
    let plans = || {
        let mut first = plan_of(Vec::new(), vec![0, 1, 2, 3], 3, Vec::new());
        first.unread_from = 1;
        let mut second = plan_of(Vec::new(), vec![4, 1], 2, Vec::new());
        second.unread_from = 1;
        [first, second]
    };
    assert_eq!(
        shown_subjects(&plans(), 6, false),
        [true, false, false, true, true, false]
    );
    assert_eq!(
        shown_subjects(&plans(), 6, true),
        [true, true, true, true, true, false]
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:498,1084
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2273
// A protein subject Bioseq whose title NCBI's `x_CleanAndCompress` reads past the end of is
// refused where the report shows it (`source_shown` judges the titles made of it), and not where
// the report does not show it: NCBI makes no title of that subject and LOSAT makes none
// (`BioseqRecords::of`'s `read`), so the stand-in of its title descriptor, which also reads past
// the end, is not judged in their place (review r3 L1 of line WQA-AR item D59).
#[test]
fn a_subject_title_is_judged_only_where_the_report_shows_the_subject() {
    use crate::report::archive::read::request::Bioseq;
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named, view::V};
    let text = "Bioseq ::= { id { local str \"s1\" }, descr { title \", ,\" }, inst { repr raw, \
                mol aa, length 4, seq-data iupacaa \"ACDE\" } }";
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.expect("a Bioseq");
    let subjects = [Bioseq::of(V::new(named::BIOSEQ, &value))];
    let scope = ScopeBioseqs::new(&[], &subjects, &LoaderRun::default(), false);
    let mut sources = [SubjectSource::Bioseq(0)];
    let lines = LinesRead {
        heading: true,
        ..LinesRead::default()
    };
    let mut shown = |titled: bool| {
        let mut records = BioseqRecords::of(
            &sources,
            &scope,
            false,
            false,
            false,
            PAIRWISE_FORMATS,
            TitlesRead::Shown {
                shown: &[titled],
                reads_lines: true,
                lines: &|_| lines,
                ids: ShownIds {
                    links: None,
                    show_gis: false,
                },
            },
        )
        .expect("records");
        source_shown(
            &mut sources[0],
            0,
            None,
            &mut records,
            &scope,
            None,
            true,
            false,
            false,
        )
    };
    let Err(err) = shown(true) else {
        panic!("a shown subject whose title reads past the end is refused");
    };
    assert!(
        format!("{err:#}").contains(crate::report::defline::punctuation_title!(
            "NCBI BLAST+ 2.17.0 crashes in outfmt 0"
        )),
        "{err:#}"
    );
    let unshown = shown(false).expect("an unshown subject's title is not made");
    let subject = unshown.parsed.expect("a record subject");
    assert!(!subject.shown_as_record());
    assert!(subject.description(true).1.reads_past_end);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2299-2310, 2417-2422
// NCBI BLAST+ 2.17.0 blast_formatter `-outfmt 0 -num_descriptions 0` (row
// `bl2_0d_o1a_ok_def_line`, finding N1 of #2271): the heading of a `-subject` Bioseq
// `lcl|Subject_1` that holds binary definition lines (a user object ASN1_BlastDefLine, its line
// of `lcl|Subject_1` and `s1 subject one`) is `>Subject_1 s1 subject one`, by the branch of the
// Blast-def-lines; one without them keeps `> s1 subject one`, by the branch of a Bioseq.
#[test]
fn a_subject_bioseq_that_holds_binary_definition_lines_shows_its_subject_id() {
    use crate::report::archive::read::request::Bioseq;
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named, view::V};
    let user = "user { type str \"ASN1_BlastDefLine\", data { { label str \"ASN1_BlastDefLine\", \
                num 1, data oss { '30803080A0801A0E7331207375626A656374206F6E650000A1803080A080A18\
                01A095375626A6563745F310000000000000000A280020100000000000000'H } } } }, ";
    let bioseq = |n: u32, user: &str| {
        let text = format!(
            "Bioseq ::= {{ id {{ local str \"Subject_{n}\" }}, descr {{ {user}title \"s{n} \
             subject one\" }}, inst {{ repr raw, mol na, length 4, seq-data iupacna \"ACGT\" }} }}"
        );
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.expect("a Bioseq")
    };
    let values = [bioseq(1, user), bioseq(2, "")];
    let subjects = values
        .iter()
        .map(|value| Bioseq::of(V::new(named::BIOSEQ, value)))
        .collect::<Vec<_>>();
    let scope = ScopeBioseqs::new(&[], &subjects, &LoaderRun::default(), false);
    let mut sources = [SubjectSource::Bioseq(0), SubjectSource::Bioseq(1)];
    // The report of `-num_descriptions 0` reads the lines for the heading alone.
    let lines = LinesRead {
        heading: true,
        ..LinesRead::default()
    };
    let mut records = BioseqRecords::of(
        &sources,
        &scope,
        false,
        false,
        false,
        PAIRWISE_FORMATS,
        TitlesRead::Shown {
            shown: &[true, true],
            reads_lines: true,
            lines: &|_| lines,
            ids: ShownIds {
                links: None,
                show_gis: false,
            },
        },
    )
    .expect("records");
    let mut heading = |at: usize| {
        let shown = source_shown(
            &mut sources[at],
            at,
            None,
            &mut records,
            &scope,
            None,
            false,
            false,
            false,
        )
        .expect("a shown subject");
        let subject = shown.parsed.expect("a record subject");
        assert!(subject.shown_as_record(), "{at}");
        let lines = subject.heading(false, false, None).unwrap().unwrap();
        (
            subject.heading_of_bioseq(),
            String::from_utf8(lines).unwrap(),
        )
    };
    assert_eq!(
        heading(0),
        (false, ">Subject_1 s1 subject one\n".to_owned())
    );
    assert_eq!(heading(1), (true, "> s2 subject one\n".to_owned()));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2192-2273,2368-2463
/// The heading that LOSAT writes of a `-subject` Bioseq `lcl|Subject_1` with one definition line of
/// its own (`source_shown`) is the one that NCBI writes of the line wherever `OwnLines::heading`
/// lets the report write it: the id in the lines' branch and the line's title, which is the
/// Bioseq's title descriptor as it is, or the title that NCBI generates (two spaces are one there)
/// for a line without a title and for one that has just that title. A line of another title is
/// refused, and a set without a line leaves the branch of a Bioseq without lines.
#[test]
fn the_heading_of_own_lines_is_that_of_the_line_where_it_is_written() {
    use crate::report::archive::read::request::Bioseq;
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named, view::V};
    const DESCRIPTOR: &str = "s1  subject one";
    // A Blast-def-line-set with the line of `lcl|Subject_1` titled `title` (indefinite lengths).
    let octets = |line: Option<Option<&str>>| {
        let mut ber = vec![0x30, 0x80];
        if let Some(title) = line {
            ber.extend([0x30, 0x80]);
            if let Some(title) = title {
                ber.extend([0xA0, 0x80, 0x1A, u8::try_from(title.len()).unwrap()]);
                ber.extend(title.as_bytes());
                ber.extend([0, 0]);
            }
            ber.extend([0xA1, 0x80, 0x30, 0x80, 0xA0, 0x80, 0xA1, 0x80, 0x1A, 9]);
            ber.extend(b"Subject_1");
            ber.extend([0; 8]);
            ber.extend([0xA2, 0x80, 2, 1, 0, 0, 0, 0, 0]);
        }
        ber.extend([0, 0]);
        ber.iter()
            .map(|byte| format!("{byte:02X}"))
            .collect::<String>()
    };
    // The heading with the branch it takes, and whether the report may write it (`None`: no line).
    let heading = |line: Option<Option<&str>>| {
        let text = format!(
            "Bioseq ::= {{ id {{ local str \"Subject_1\" }}, descr {{ user {{ type str \
             \"ASN1_BlastDefLine\", data {{ {{ label str \"ASN1_BlastDefLine\", num 1, data oss \
             {{ '{}'H }} }} }} }}, title \"{DESCRIPTOR}\" }}, inst {{ repr raw, mol na, length 4, \
             seq-data iupacna \"ACGT\" }} }}",
            octets(line)
        );
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        let value = value.expect("a Bioseq");
        let subjects = [Bioseq::of(V::new(named::BIOSEQ, &value))];
        let scope = ScopeBioseqs::new(&[], &subjects, &LoaderRun::default(), false);
        let mut sources = [SubjectSource::Bioseq(0)];
        let lines = LinesRead {
            heading: true,
            ..LinesRead::default()
        };
        let read = TitlesRead::Shown {
            shown: &[true],
            reads_lines: true,
            lines: &|_| lines,
            ids: ShownIds {
                links: None,
                show_gis: false,
            },
        };
        let mut records = BioseqRecords::of(
            &sources,
            &scope,
            false,
            false,
            false,
            PAIRWISE_FORMATS,
            read,
        )
        .expect("records");
        let no_list: [&[u8]; 0] = [];
        let written = records.own_lines.first().map(|own| {
            let bytes = own.heading(&no_list).expect("no string throws");
            bytes.unlisted
        });
        let shown = source_shown(
            &mut sources[0],
            0,
            None,
            &mut records,
            &scope,
            None,
            false,
            false,
            false,
        )
        .expect("a shown subject");
        let subject = shown.parsed.expect("a record subject");
        let lines = subject.heading(false, false, None).unwrap().unwrap();
        let bioseq = subject.heading_of_bioseq();
        (String::from_utf8(lines).unwrap(), bioseq, written)
    };
    let generated = ">Subject_1 s1 subject one\n".to_owned();
    for (title, expected) in [
        (Some(DESCRIPTOR), format!(">Subject_1 {DESCRIPTOR}\n")),
        (None, generated.clone()),
        (Some(""), generated.clone()),
        (Some("s1 subject one"), generated),
    ] {
        let of_line = heading(Some(title));
        assert_eq!(of_line, (expected, false, Some(true)), "{title:?}");
    }
    assert_eq!(heading(Some(Some("s1 subject two"))).2, Some(false));
    assert_eq!(heading(None), ("> s1 subject one\n".to_owned(), true, None));
}

/// The pre-pass (`other_query_rows`) keeps a query row of the other molecule than the section's
/// rows even where no subject is of the other molecule than that row: in a BLASTP section
/// (`rows_protein`) whose only subject is a nucleotide query's record (`SubjectSource::Query`), the
/// block's protein query is kept as a protein (the subject is a nucleotide) and its nucleotide row
/// as a nucleotide, though no subject is a protein (blast_formatter rows `l2q_bnn_*`: NCBI shows
/// that row at width 3). A rule by the subjects only would leave the row unmarked, and the section
/// would give it the rows' molecule (a protein, width 1).
#[test]
fn a_query_row_of_the_other_molecule_than_the_rows_is_kept_whatever_the_subjects() {
    let (value, count) = parse_query_bioseqs(&[
        query_seq("q1", "protein query", true),
        query_seq("q2", "nucleotide row", false),
        query_seq("q3", "nucleotide subject", false),
    ]);
    let queries = query_entries_of(&value, count);
    let lookups = QueryLookups::new();
    let sources = [SubjectSource::Query(2)];
    let rows = other_query_rows(
        &queries[0],
        &[SeqKey::Query, SeqKey::Row(1), SeqKey::Row(1)],
        (&queries, &lookups),
        (&[], &sources, &[0]),
        None,
        (None, true),
    );
    assert_eq!(rows, [(SeqKey::Query, true), (SeqKey::Row(1), false)]);
}

/// A BLASTX section's query row is marked as a protein's (`other_query_rows`) where the query's
/// Bioseq is a protein (`mol aa`), not where its molecule is `other`, which `IsProtein` denies:
/// its rows are the translation of its letters (blast_formatter rows `6i_bxoth_*`).
#[test]
fn a_blastx_query_of_the_molecule_other_is_no_protein_row() {
    let (value, count) = parse_query_bioseqs(&[
        query_seq("q1", "protein", true),
        query_seq("q2", "nucleotide", false),
        query_seq("q3", "other", false).replace("mol na", "mol other"),
    ]);
    let queries = query_entries_of(&value, count);
    assert!(!queries[2].nucleotide);
    let rows = [0, 1, 2].map(|at: usize| {
        other_query_rows(
            &queries[at],
            &[SeqKey::Query],
            (&queries, &QueryLookups::new()),
            (&[], &[], &[]),
            None,
            (Some(Translated::Blastx), true),
        )
    });
    assert_eq!(rows, [vec![(SeqKey::Query, true)], vec![], vec![]]);
}

/// The query row of a TBLASTN section is marked where the query's Bioseq is no protein, and
/// TBLASTX's where it is one, each by the same question as BLASTX's.
#[test]
fn a_tblastn_or_tblastx_query_of_the_other_molecule_is_marked() {
    let (value, count) = parse_query_bioseqs(&[
        query_seq("q1", "protein", true),
        query_seq("q2", "nucleotide", false),
        query_seq("q3", "other", false).replace("mol na", "mol other"),
    ]);
    let queries = query_entries_of(&value, count);
    let rows = |program: Translated| {
        [0, 1, 2].map(|at: usize| {
            other_query_rows(
                &queries[at],
                &[SeqKey::Query],
                (&queries, &QueryLookups::new()),
                (&[], &[], &[]),
                None,
                (Some(program), true),
            )
        })
    };
    let other = |protein: bool| vec![(SeqKey::Query, protein)];
    assert_eq!(
        rows(Translated::Tblastn),
        [vec![], other(false), other(false)]
    );
    assert_eq!(rows(Translated::Tblastx), [other(true), vec![], vec![]]);
}

/// A BLASTN report's untranslated rows are nucleotide rows whatever the query's Bioseq
/// (`nucleotide_rows`), so its minus-strand HSPs of one of the molecule `other` or `aa` are
/// written; another report's are where the Bioseq is no protein. In a protein report one of `other` with protein letters keeps the protein rows, whose
/// writer shows its alignments without the letters.
#[test]
fn rows_are_nucleotide_rows_by_the_report_and_the_query() {
    let (value, count) = parse_query_bioseqs(&[
        query_seq("q1", "nucleotide", false),
        query_seq("q2", "other", false).replace("mol na", "mol other"),
        query_seq("q3", "protein", true),
        query_seq("q4", "protein letters", true).replace("mol aa", "mol other"),
    ]);
    let queries = query_entries_of(&value, count);
    let rows =
        |nucleotide: bool| [0, 1, 2, 3].map(|at: usize| nucleotide_rows(&queries[at], nucleotide));
    assert_eq!(rows(true), [true; 4]);
    assert_eq!(rows(false), [true, true, false, false]);
}

/// An untranslated section's rows take their molecules from `IsProtein` too: a query Bioseq of the
/// molecule `other` is no protein, so BLASTN's (`rows_protein` false) is not marked and BLASTP's is
/// marked as no protein, as one of the molecule `na` (blast_formatter rows `6i_bnoth_*`,
/// `6i_bpnoth_*`). A subject of the molecule `other` is no protein either, so it marks no row of
/// BLASTN's as the protein subject does (the last case).
#[test]
fn an_untranslated_row_of_the_molecule_other_is_no_protein_row() {
    let (value, count) = parse_query_bioseqs(&[
        query_seq("q1", "nucleotide", false),
        query_seq("q2", "other", false).replace("mol na", "mol other"),
        query_seq("q3", "protein", true),
    ]);
    let queries = query_entries_of(&value, count);
    let sources = [0, 1, 2].map(SubjectSource::Query);
    let rows = |query: usize, subject: u32, rows_protein: bool| {
        other_query_rows(
            &queries[query],
            &[SeqKey::Query],
            (&queries, &QueryLookups::new()),
            (&[], &sources, &[subject]),
            None,
            (None, rows_protein),
        )
    };
    for query in [0, 1] {
        assert!(rows(query, 0, false).is_empty());
        assert_eq!(rows(query, 2, true), [(SeqKey::Query, false)]);
        assert_eq!(rows(query, 2, false), [(SeqKey::Query, false)]);
    }
    assert!(rows(0, 1, false).is_empty());
}

/// A query row's molecule in the pre-pass (`other_query_rows`) is its Bioseq's `IsProtein`
/// (`QueryEntry::found_protein`, NCBI's `m_IsAA`, alnseq.cpp:251-258), as the section's HSPs read
/// it: a query Bioseq of `Seq-inst.mol` other (255) is no protein, so in a BLASTP section
/// (`rows_protein`) of protein subjects its row is of the other molecule and kept (a nucleotide
/// row). A rule by `QueryEntry::nucleotide` (`bioseq_protein`: not dna, rna or na) took it for a
/// protein and left the row unmarked, so the section's merge read it as a protein row (line RG-KB
/// item X7-3 PR-D review D6b LOW-1).
#[test]
fn a_query_row_of_molecule_other_is_no_protein_row() {
    let other = "seq { id { local str \"q2\" }, descr { title \"other row\" }, \
                 inst { repr raw, mol other, length 4, seq-data iupacaa \"ACDE\" } }";
    let (value, count) = parse_query_bioseqs(&[
        query_seq("q1", "protein query", true),
        other.to_string(),
        query_seq("q3", "protein subject", true),
    ]);
    let queries = query_entries_of(&value, count);
    assert!(!queries[1].nucleotide && !queries[1].found_protein());
    let lookups = QueryLookups::new();
    let sources = [SubjectSource::Query(2)];
    let rows = other_query_rows(
        &queries[0],
        &[SeqKey::Query, SeqKey::Row(1)],
        (&queries, &lookups),
        (&[], &sources, &[0]),
        None,
        (None, true),
    );
    assert_eq!(rows, [(SeqKey::Row(1), false)]);
}

#[test]
fn mask_check_refuses_only_masks_whose_rows_differ_from_the_query_ids() {
    use crate::seqid::model::{ObjectId, TextseqId};
    let local = |s: &[u8]| ParsedSeqId::Local(ObjectId::Str(s.to_vec()));
    let genbank = |version: Option<i32>| {
        ParsedSeqId::Genbank(TextseqId {
            name: None,
            accession: Some(b"AB000011".to_vec()),
            release: None,
            version,
        })
    };
    fn mismatch(mask: &ParsedSeqId, rows: &[(&ParsedSeqId, &ParsedSeqId)]) -> bool {
        let list = [MaskRange {
            id: mask,
            from: 200,
            to: 280,
            frame: 0,
        }];
        let mut check = MaskIdCheck::new(Some(&list), true);
        for &(query, subject) in rows {
            check.visit(rows[0].0, (query, subject), subject);
        }
        check.mismatch
    }
    let (q1, q2) = (local(b"q1"), local(b"q2"));
    // Query 2's masks on query 1's block (a two-query search of which only query 2 is masked,
    // line RG-KB item 12f): no row shows them, whichever subject row is query 2's.
    assert!(!mismatch(&q2, &[(&q1, &q1), (&q1, &q2)]));
    // The query's own masks, also through its own subject row (line RG-KB item 12d).
    assert!(!mismatch(&q1, &[(&q1, &q1), (&q1, &q2)]));
    // Still refused: query rows of other Seq-ids that the mask matches unevenly, and a mask that
    // matches the query's id but not the same subject rows (a version on one id only).
    assert!(mismatch(&q2, &[(&q1, &q1), (&q2, &q1)]));
    let (bare, v1, v2) = (genbank(None), genbank(Some(1)), genbank(Some(2)));
    assert!(mismatch(&v2, &[(&bare, &v1)]));
    assert!(!mismatch(&v1, &[(&bare, &v1)]));
}

// No NCBI counterpart (Owner 2026-11-30 Q-LS-OUT=A, PD-LOSAT-NCBI-DEFECTS exception 40): NCBI
// BLAST+ 2.17.0 writes a subject position of 2^31 or more of an archive as a negative `int`.
/// The HSP of a translated archive's Std-seg (`pairwise_hit`: the pairwise report's, with the
/// rows' letters, and the query-anchored reports', without) whose subject row starts at 2^31 or
/// ends at 2^32 - 2: its subject's ends are their true 1-based positions (from the high end on the
/// minus strand), its frame is that of its first nucleotide in the subject's true length, and the
/// subject's codons past 2^31 are read; the query's row keeps its positions. A TBLASTN Std-seg (a
/// protein query) and a TBLASTX one (a nucleotide query of frame +1). Each passes the roundtrip of
/// its edit script that `validate_object_hits` makes first (`HspCore::check_edit_script`: the
/// segments rebuilt in the frame of the row's true length are its Dense-seg's), which refuses the
/// same HSP in two segments whose subject rows leave a codon between them.
#[test]
fn translated_archive_hits_keep_subject_positions_past_int4() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::read_document;
    use crate::report::serial::asn_types::table::named;
    use crate::report::serial::asn_types::view::V;
    use crate::report::serial::seqalign_read::read_set;
    use crate::report::tabular_seqalign::{RowSequence, RowSource};
    // ATG CGT AAA GTT CTG: MRKVL; its reverse complement, held on the plus strand.
    const CODONS: &[u8] = b"ATGCGTAAAGTTCTG";
    const MINUS: &[u8] = b"CAGAACTTTACGCAT";
    let codes = GeneticCodes::new(1, 1);
    for translated in [Translated::Tblastn, Translated::Tblastx] {
        let tblastx = translated == Translated::Tblastx;
        let (query_letters, query_to, query_strand): (&[u8], u64, &str) = if tblastx {
            (CODONS, 14, "plus")
        } else {
            (b"MRKVL", 4, "unknown")
        };
        for s0 in [1u64 << 31, (1u64 << 32) - 16] {
            for minus in [false, true] {
                let text = format!(
                    "Seq-align ::= {{ type partial, dim 2, score {{ {{ id str \"score\", value int \
                     61 }}, {{ id str \"e_value\", value real {{ 15, 10, -20 }} }}, {{ id str \
                     \"bit_score\", value real {{ 1105, 10, -1 }} }}, {{ id str \"num_ident\", \
                     value int 5 }} }}, segs std {{ {{ dim 2, ids {{ local str \"q1\", local str \
                     \"s1\" }}, loc {{ int {{ from 0, to {query_to}, strand {query_strand}, id \
                     local str \"q1\" }}, int {{ from {s0}, to {}, strand {}, id local str \"s1\" \
                     }} }} }} }} }}",
                    s0 + 14,
                    if minus { "minus" } else { "plus" }
                );
                let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
                assert!(posts.is_empty(), "{posts:?}");
                let value = value.expect("a Seq-align");
                let read = read_set(&[V::new(named::SEQ_ALIGN, &value)], false);
                let ds = read[0].dense_seg(tblastx).expect("a Dense-seg");
                assert_eq!(ds.widths, translated.widths(), "{translated:?}");
                assert!(ds.starts().eq([0, s0 as SubjectPos]), "{translated:?}");
                let subject_length = usize::try_from(s0 + 15).expect("a 64-bit usize");
                let context = HitContext {
                    nucleotide: false,
                    rows_nucleotide: false,
                    matrix: ScoringMatrix::Blosum62,
                    query_length: query_letters.len(),
                    subject_length,
                    title: b"",
                    translated: Some(translated),
                    global: false,
                    table: None,
                };
                let letters = RowLetters {
                    query: RowSequence {
                        letters: RowSource::Held(query_letters, 0),
                        size: query_letters.len() as u64,
                        protein: !tblastx,
                        gap_letters: !tblastx,
                    },
                    subject: RowSequence {
                        letters: RowSource::Held(if minus { MINUS } else { CODONS }, s0),
                        size: s0 + 15,
                        protein: false,
                        gap_letters: false,
                    },
                    codes: codes.display_for_widths(ds.widths),
                };
                let (first, last) = (s0 as usize + 1, s0 as usize + 15);
                let subject_ends = if minus { (last, first) } else { (first, last) };
                let case = format!("{translated:?} {s0} minus {minus}");
                // Segments of 2 and 3 residues, the subject's of the first a codon above its own
                // (minus) or the second's a codon past its own (plus).
                let (s, width) = (s0 as SubjectPos, SubjectPos::from(ds.widths[0]));
                let split = if minus {
                    [0, s + 12, 2 * width, s]
                } else {
                    [0, s, 2 * width, s + 9]
                };
                let split = with_segments(&ds, &split, &[2, 3]);
                assert_edit_script_refused(&read[0], &split, &context, &case);
                for letters in [Some(&letters), None] {
                    let mut scratch = HspScratch::new();
                    let hit = checked_pairwise_hit(&read[0], &ds, &context, letters, &mut scratch)
                        .unwrap_or_else(|stop| panic!("{case}: {stop:?}"));
                    assert_eq!((hit.hit.s_start, hit.hit.s_end), subject_ends, "{case}");
                    assert_eq!(
                        (hit.hit.q_start, hit.hit.q_end),
                        (1, query_letters.len()),
                        "{case}"
                    );
                    assert_eq!(hit.query_frame, tblastx.then_some(1), "{case}");
                    // The frame of the first nucleotide's position (`GetFrame`): on the minus
                    // strand from the subject's true length, of which the row ends at the last
                    // letter (NCBI's `int` length would give 0 or -2 here).
                    let subject_frame = if minus { -1 } else { (s0 % 3 + 1) as i8 };
                    assert_eq!(hit.subject_frame, Some(subject_frame), "{case}");
                    let rows = letters.map(|_| "MRKVL".to_string());
                    assert_eq!((&hit.query_seq, &hit.subject_seq), (&rows, &rows), "{case}");
                }
            }
        }
    }
}

/// A protein Seq-align of one Dense-seg of 10 columns against the subject `subject`, with
/// `num_ident` identities and, where given, the `seq_percent_identity` `seq`; its `bit_score` is
/// 100 (`real`), or with `int_bits` the `int` 162, a value of the other kind that does not read
/// (`ReadAlign::scores` stops).
fn identity_align(
    subject: &str,
    num_ident: u32,
    values: (Option<u32>, bool),
) -> crate::report::serial::asn_types::Value {
    identity_align_of(&format!("local str \"{subject}\""), num_ident, values)
}

/// `identity_align` against the subject of the Seq-id `subject_id` (in ASN.1 text).
fn identity_align_of(
    subject_id: &str,
    num_ident: u32,
    values: (Option<u32>, bool),
) -> crate::report::serial::asn_types::Value {
    identity_align_typed("partial", subject_id, num_ident, values)
}

/// `identity_align_of` of the Seq-align type `kind`.
fn identity_align_typed(
    kind: &str,
    subject_id: &str,
    num_ident: u32,
    (seq, int_bits): (Option<u32>, bool),
) -> crate::report::serial::asn_types::Value {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let seq = seq.map_or(String::new(), |seq| {
        format!(", {{ id str \"seq_percent_identity\", value real {{ {seq}, 10, 0 }} }}")
    });
    let bits = if int_bits {
        "int 162"
    } else {
        "real { 100, 10, 0 }"
    };
    let text = format!(
        "Seq-align ::= {{ type {kind}, dim 2, score {{ {{ id str \"score\", value int 61 }}, \
         {{ id str \"e_value\", value real {{ 15, 10, -20 }} }}, \
         {{ id str \"bit_score\", value {bits} }}, \
         {{ id str \"num_ident\", value int {num_ident} }}{seq} }}, segs denseg {{ dim 2, \
         numseg 1, ids {{ local str \"q1\", {subject_id} }}, starts {{ 0, 0 }}, \
         lens {{ 10 }}, strands {{ plus, plus }} }} }}"
    );
    let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    value.unwrap()
}

// Without the prefetch, the Seq-aligns that NCBI's report looks up (`LookupOrder::reads`; none
// past the last): of a hit that only the description table shows its first alone, every one of a
// hit that the alignments show. No table runs where the first Seq-align is `type global`. Under a
// sort that parts a run (`X.1`, `X`, `X.2` becomes the hits `X.1` and `X.2`, `X`), of the run's
// Seq-aligns those of the hits shown.
#[test]
fn a_hit_that_only_the_table_shows_is_read_at_its_first_seq_align() {
    use crate::report::serial::asn_types::{table::named, view::V};
    let genbank = |version: &str| format!("genbank {{ accession \"X\"{version} }}");
    let (x1, x, x2) = (genbank(", version 1"), genbank(""), genbank(", version 2"));
    let y = "genbank { accession \"Y\", version 1 }".to_string();
    let hsps = Some(crate::report::hit_sort::ReportSort {
        hits: None,
        hsps: Some(3),
    });
    for (sort, counts, kind, read) in [
        (None, (5, 0), "partial", vec![true, false, false, true]),
        (None, (5, 1), "partial", vec![true, true, true, true]),
        (None, (1, 0), "partial", vec![true]),
        (None, (5, 0), "global", vec![]),
        (None, (5, 1), "global", vec![true, true, true]),
        (hsps, (1, 0), "partial", vec![true]),
        (hsps, (2, 0), "partial", vec![true, false, true]),
        (hsps, (2, 1), "partial", vec![true, false, true]),
        (hsps, (3, 0), "partial", vec![true, false, true, true]),
        (hsps, (0, 2), "partial", vec![true, true, true]),
    ] {
        let values: Vec<_> = [&x1, &x, &x2, &y]
            .iter()
            .zip([10, 2, 5, 9])
            .map(|(id, num_ident)| identity_align_typed(kind, id, num_ident, (None, false)))
            .collect();
        let set: Vec<_> = values
            .iter()
            .map(|value| V::new(named::SEQ_ALIGN, value))
            .collect();
        let aligns = crate::report::serial::seqalign_read::read_set(&set, false).into_iter();
        let order = match sort {
            Some(sort) => sorted_read_hits(aligns, sort, false, counts),
            None => LookupOrder::unsorted(aligns, counts),
        };
        assert_eq!(
            order.map(|order| order.reads()),
            Some(read),
            "{sort:?} {counts:?} {kind}"
        );
    }
    // Where the order is the Seq-aligns', the hits past those read are no table's either.
    for (kind, unread_from) in [("partial", 5), ("global", 1)] {
        let value = identity_align_typed(kind, &x1, 10, (None, false));
        let set = [V::new(named::SEQ_ALIGN, &value)];
        let sort = crate::report::hit_sort::ReportSort {
            hits: None,
            hsps: None,
        };
        let hits = ReadHits::of_query(&set, (false, false), (sort, false), false, (5, 1));
        assert!(hits.order.is_none());
        assert_eq!(hits.unread_from, unread_from, "{kind}");
    }
}

// Under `-sorthits 3` without the prefetch, the hits that NCBI's report reads (`ReadHits`) follow
// the sort that the report makes: the `seq_percent_identity` of each hit's first Seq-align where
// it has one (s2's 95 above s1's 50, though s1's identities are more), the computed identity where
// neither has one (s1's 9 of 10 above s2's 5 of 10).
#[test]
fn sorted_read_hits_compare_the_seq_scores_that_the_sort_compares() {
    use crate::report::serial::asn_types::{table::named, view::V};
    let sort = crate::report::hit_sort::ReportSort {
        hits: Some(3),
        hsps: None,
    };
    for (seq, read) in [
        ([Some(50), Some(95)], vec![false, true]),
        ([None, None], vec![true]),
    ] {
        let values = [
            identity_align("s1", 9, (seq[0], false)),
            identity_align("s2", 5, (seq[1], false)),
        ];
        let set: Vec<_> = values
            .iter()
            .map(|value| V::new(named::SEQ_ALIGN, value))
            .collect();
        let aligns = crate::report::serial::seqalign_read::read_set(&set, false);
        assert_eq!(
<<<<<<< ours
            sorted_read_hits(aligns.into_iter(), sort, false, 1).map(|(read, _)| read),
||||||| base
            sorted_read_hits(aligns.into_iter(), sort, false, 1),
=======
            sorted_read_hits(aligns.into_iter(), sort, false, (1, 1)).map(|order| order.reads()),
>>>>>>> theirs
            Some(read),
            "seq_percent_identity {seq:?}"
        );
    }
}

// Where the query has no more hits than the report reads, each is read whatever the sort's order,
// unless the sort can part one: the run `X.1`, `X`, `X.2`, which `-sorthsps 3` (percent identity)
// orders `X.1`, `X.2`, `X`, is two hits (`X.2` does not `Match` `X.1`), and the report of two hits
// then never reads the second run's.
#[test]
fn sorted_read_hits_reads_every_hit_where_no_more_than_shown_stand() {
    use crate::report::serial::asn_types::{table::named, view::V};
    let sort = crate::report::hit_sort::ReportSort {
        hits: None,
        hsps: Some(3),
    };
    let genbank = |accession: &str, version: &str| {
        format!("genbank {{ accession \"{accession}\"{version} }}")
    };
    let (x1, x, x2) = (
        genbank("X", ", version 1"),
        genbank("X", ""),
        genbank("X", ", version 2"),
    );
    let y = genbank("Y", ", version 1");
    for (ids, shown, read) in [
        ([&x1, &x1, &x1, &y], 2, 4),
        ([&x1, &x1, &x1, &y], 1, 3),
        ([&x1, &x, &x2, &y], 2, 3),
        ([&x1, &x, &x2, &y], 3, 4),
    ] {
        let values: Vec<_> = ids
            .iter()
            .zip([10, 2, 5, 9])
            .map(|(id, num_ident)| identity_align_of(id, num_ident, (None, false)))
            .collect();
        let set: Vec<_> = values
            .iter()
            .map(|value| V::new(named::SEQ_ALIGN, value))
            .collect();
        let aligns = crate::report::serial::seqalign_read::read_set(&set, false);
        assert_eq!(
            sorted_read_hits(aligns.into_iter(), sort, false, (shown, shown))
                .map(|order| order.reads()),
            Some(vec![true; read]),
            "{ids:?} {shown}"
        );
    }
}

// Without the prefetch, a hit that NCBI's report never reads is not looked up, whatever its
// Seq-aligns hold (review r9m H1): s2's scores do not read, but under `-sorthsps 1` the sort
// compares none of its one HSP's values and the report reads s1 alone (`shown` 1). Where the sort
// compares them (`-sorthits 1`, by bit score), NCBI's report ends at the sort: every hit is taken
// as read (`None`), as the plan decides that stop.
#[test]
fn sorted_read_hits_skip_a_hit_whose_values_only_unread_parts_hold() {
    use crate::report::hit_sort::ReportSort;
    use crate::report::serial::asn_types::{table::named, view::V};
    let values = [
        identity_align("s1", 9, (None, false)),
        identity_align("s2", 5, (None, true)),
    ];
    let set: Vec<_> = values
        .iter()
        .map(|value| V::new(named::SEQ_ALIGN, value))
        .collect();
    let aligns = crate::report::serial::seqalign_read::read_set(&set, false);
    assert!(aligns[1].scores().is_err());
    for (sort, read) in [
        (
            ReportSort {
                hits: None,
                hsps: Some(1),
            },
            Some(vec![true]),
        ),
        (
            ReportSort {
                hits: Some(1),
                hsps: None,
            },
            None,
        ),
    ] {
        assert_eq!(
<<<<<<< ours
            sorted_read_hits(aligns.iter().copied(), sort, false, 1).map(|(read, _)| read),
||||||| base
            sorted_read_hits(aligns.iter().copied(), sort, false, 1),
=======
            sorted_read_hits(aligns.iter().copied(), sort, false, (1, 1))
                .map(|order| order.reads()),
>>>>>>> theirs
            read,
            "{sort:?}"
        );
    }
}

// The order in which NCBI's pairwise report reads one query's Seq-aligns (`ReportOrder::of_set`,
// the one order of the report's reads and of the scope's replay of its lookups; line RG-F3 item
// WKF-L3, review 7 L-1): `-sorthits 3` puts s2 (`seq_percent_identity` 95) before s1 (50), no
// sort keeps the set's order, and `-sorthits 1` where s2's bit score does not read ends the
// report at the sort (`None`, before any lookup).
#[test]
fn the_report_order_of_a_query_s_seq_aligns_follows_its_sort() {
    use crate::report::hit_sort::ReportSort;
    use crate::report::serial::asn_types::{table::named, view::V};
    use crate::seqid::model::{ObjectId, ParsedSeqId};
    let local = |name: &str| ParsedSeqId::Local(ObjectId::Str(name.as_bytes().to_vec()));
    let subjects = |hits: Option<u8>, int_bits: bool| {
        let values = [
            identity_align("s1", 9, (Some(50), false)),
            identity_align("s2", 5, (Some(95), int_bits)),
        ];
        let set: Vec<_> = values
            .iter()
            .map(|value| V::new(named::SEQ_ALIGN, value))
            .collect();
        let order = ReportOrder {
            ungapped: false,
            sort: ReportSort { hits, hsps: None },
            tblastx: false,
        };
        let ids: Option<Vec<ParsedSeqId>> = order.of_set(&set).map(|aligns| {
            (aligns.iter())
                .map(|align| align.seq_id(1).expect("a subject id").clone())
                .collect()
        });
        ids
    };
    assert_eq!(
        subjects(Some(3), false),
        Some(vec![local("s2"), local("s1")])
    );
    assert_eq!(subjects(None, false), Some(vec![local("s1"), local("s2")]));
    assert_eq!(subjects(None, true), Some(vec![local("s1"), local("s2")]));
    assert_eq!(subjects(Some(1), true), None);
}

/// A read error of a TBLASTN `-db` HSP whose database sequence's Seq-id names a query's record
/// (`SubjectSource::Query`: the database sequence p1 in query p3's block of
/// `tests/blast_formatter/in/kb12g_tn_d7_db.asn`) is refused with the alignment reader's own
/// words, as the same read error of another database sequence's HSP (z1 in the same block), in
/// the pairwise and query-anchored reports: exit status 1. Each HSP's Std-seg is split in two,
/// the second with a subject interval that runs backwards past 2^32 - 1, so that the subject row
/// still has letters (where every interval of the row runs backwards, NCBI's `GetSeqRange`
/// throws `Row is empty` before the reader).
#[test]
fn a_read_error_of_a_query_named_database_subject_keeps_the_reader_s_refusal() {
    use std::ffi::OsString;
    const P32: u64 = 1 << 32;
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/blast_formatter");
    let archive =
        std::fs::read_to_string(format!("{dir}/in/kb12g_tn_d7_db.asn")).expect("the fixture");
    // The lib tests run in the crate's directory: the database's name is made absolute.
    let named = "subject database \"in/db/kb12g_tn7\",";
    assert_eq!(archive.matches(named).count(), 1);
    let database = format!("{dir}/in/db/kb12g_tn7").replace('"', "\"\"");
    let archive = archive.replacen(named, &format!("subject database \"{database}\","), 1);
    // One Std-seg of query p3's block: the query's interval, then the subject's.
    let (i10, i12, i14, i16) = (
        " ".repeat(10),
        " ".repeat(12),
        " ".repeat(14),
        " ".repeat(16),
    );
    let int = |from: u64, to: u64, strand: &str, id: &str| {
        format!(
            "int {{\n{i16}from {from},\n{i16}to {to},\n{i16}strand {strand},\n{i16}id local str \
             \"{id}\"\n{i14}}}"
        )
    };
    let segment = |subject: &str, [q_from, q_to, s_from, s_to]: [u64; 4]| {
        format!(
            "{{\n{i12}dim 2,\n{i12}ids {{\n{i14}local str \"p3\",\n{i14}local str \"{subject}\"\n\
             {i12}}},\n{i12}loc {{\n{i14}{},\n{i14}{}\n{i12}}}\n{i10}}}",
            int(q_from, q_to, "unknown", "p3"),
            int(s_from, s_to, "plus", subject),
        )
    };
    let run = |subject: &str, whole: [u64; 4], split: [[u64; 4]; 2]| {
        let original = segment(subject, whole);
        assert_eq!(archive.matches(&original).count(), 1, "{subject}");
        let halves = format!(
            "{},\n{i10}{}",
            segment(subject, split[0]),
            segment(subject, split[1])
        );
        let edited = archive.replacen(&original, &halves, 1);
        ["0", "1"].map(|outfmt| {
            let words: Vec<OsString> = ["-archive", "-", "-outfmt", outfmt]
                .iter()
                .map(OsString::from)
                .collect();
            let (mut out, mut err) = (Vec::new(), Vec::new());
            let status = super::super::run_with(&words, &mut edited.as_bytes(), &mut out, &mut err);
            (status, out.len(), String::from_utf8(err).expect("UTF-8"))
        })
    };
    // p1 names query p1's record; z1 names none.
    let query_named = run(
        "p1",
        [8, 34, 134, 214],
        [[8, 20, 134, 172], [21, 34, P32 + 500, P32 + 459]],
    );
    let other = run(
        "z1",
        [8, 63, 134, 301],
        [[8, 20, 134, 172], [21, 63, P32 + 500, P32 + 372]],
    );
    for (outfmt, (got, other)) in ["0", "1"].into_iter().zip(query_named.iter().zip(&other)) {
        let (status, out, err) = got;
        assert_eq!((*status, *out), (1, 0), "outfmt {outfmt}: {err}");
        assert!(
            err.contains(
                "a Std-seg row with an interval that runs backwards and a position past 2^32 - 1"
            ),
            "outfmt {outfmt}: {err}"
        );
        assert_eq!(got, other, "outfmt {outfmt}");
    }
}

// Line RG-KB item X7-3 PR-D review D7 MEDIUM-D and NIT-B: whether a translated section has a
// subject whose Bioseq NCBI's scope finds of the other molecule than the program's subjects
// (`finds_other_molecule`), which `validate_object_hits` asks before it skips a section without a
// self-hit, so that `refuse_anchored_aborts` checks its merge before the object's first byte (the
// blast_formatter row kbd7_bx_fo_1: NCBI crashes; before, LOSAT's writer refused it after the
// report's description table). A subject without a Bioseq (`SubjectSource::NoBioseq`, left out of
// the sections) is of no molecule, whatever `found_protein` gives it.
#[test]
fn a_translated_section_finds_a_subject_of_the_other_molecule() {
    let sources = [
        SubjectSource::Query(1),
        SubjectSource::Bioseq(0),
        SubjectSource::NoBioseq(kcd8_gi_subject()),
    ];
    let runs = [0, 1, 2];
    // (The runs are the sources' indices, so `found` is by run and by source.)
    let finds = |translated, found: &[bool]| {
        finds_other_molecule(translated, &runs, &sources, |at| found[at as usize])
    };
    // BLASTX's (and RPSTBLASTN's) protein subjects: a nucleotide one found.
    assert!(finds(Some(Translated::Blastx), &[false, true, true]));
    assert!(!finds(Some(Translated::Blastx), &[true, true, false]));
    // TBLASTN's and TBLASTX's nucleotide subjects: a protein one found.
    for translated in [Translated::Tblastn, Translated::Tblastx] {
        assert!(finds(Some(translated), &[false, true, false]));
        assert!(!finds(Some(translated), &[false, false, true]));
    }
    // An untranslated section's rows of the other molecule are `other_query_rows`'.
    assert!(!finds(None, &[false, true, false]));
}

// Item bf-nobioseq-shape of line RG-KB (agents nbs2-nbs3 of ad-RG-KB-80, 2026-12-23): NCBI's HSP
// sorts and its query coverage read the ranges of a Seq-align as stored (`row_ranges`,
// `GetSeqRange`); of a Std-seg, the least and greatest position of its intervals, not the ends
// of the Dense-seg that it converts to, whose columns alone they read (`HspScratch::columns`).
// The shapes of tests/blast_formatter/in/nbs_bx1.asn to nbs_bx4.asn, whose subject no Bioseq
// holds, so that no rebuild of the row's segments refuses them.
#[test]
fn sorts_read_the_ranges_of_a_seq_align_as_stored() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::read_document;
    use crate::report::serial::asn_types::table::named;
    use crate::report::serial::asn_types::view::V;
    use crate::report::serial::seqalign_read::read_set;
    type Segs = [(Option<(u32, u32)>, Option<(u32, u32)>)];
    let value = |text: &str| {
        let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.expect("a Seq-align")
    };
    let std_align = |strand: &str, segs: &Segs| {
        let loc = |range: Option<(u32, u32)>, strand: &str, id: &str| match range {
            Some((from, to)) => {
                format!("int {{ from {from}, to {to}, {strand}id local str \"{id}\" }}")
            }
            None => format!("empty local str \"{id}\""),
        };
        let segs: Vec<String> = segs
            .iter()
            .map(|&(q, s)| {
                format!(
                    "{{ dim 2, loc {{ {}, {} }} }}",
                    loc(q, strand, "q1"),
                    loc(s, "", "s1")
                )
            })
            .collect();
        value(&format!(
            "Seq-align ::= {{ type partial, dim 2, segs std {{ {} }} }}",
            segs.join(", ")
        ))
    };
    let jump: &Segs = &[
        (Some((41, 91)), Some((758, 774))),
        (None, Some((775, 776))),
        (Some((2, 10)), Some((777, 779))),
    ];
    // (strand, segments, the rows' ranges, the Dense-seg's columns, whether the Dense-seg does
    // not cover a row's intervals: `PairDenseg::truncated`)
    let cases: [(&str, &Segs, [(usize, usize); 2], usize, bool); 6] = [
        // A row of strand unknown (nbs_bx1) or plus (nbs_bx1p) whose segments descend with a
        // jump: the ends of its Dense-seg's `AlnMap` (42 and 11) gave (33, 92) before.
        ("strand unknown, ", jump, [(3, 92), (759, 780)], 22, false),
        ("strand plus, ", jump, [(3, 92), (759, 780)], 22, false),
        // A minus row whose segments ascend (nbs_bx2): (11, 42) before.
        (
            "strand minus, ",
            &[
                (Some((2, 10)), Some((758, 760))),
                (None, Some((761, 762))),
                (Some((41, 91)), Some((763, 779))),
            ],
            [(3, 92), (759, 780)],
            22,
            false,
        ),
        // A last segment with letters that faces a gap and whose 17 letters are not whole codons
        // (nbs_bx3): its Dense-seg keeps 5 codons of them, (1, 96) before.
        (
            "strand plus, ",
            &[(Some((0, 80)), Some((758, 784))), (Some((81, 97)), None)],
            [(1, 98), (759, 785)],
            32,
            true,
        ),
        // The same of 15 letters, whole codons: the Dense-seg covers them.
        (
            "strand plus, ",
            &[(Some((0, 80)), Some((758, 784))), (Some((81, 95)), None)],
            [(1, 96), (759, 785)],
            32,
            false,
        ),
        // A protein row that descends with a jump (nbs_bx4): (1372, 1401) before.
        (
            "strand plus, ",
            &[
                (Some((2, 61)), Some((1400, 1419))),
                (Some((62, 91)), Some((1362, 1371))),
            ],
            [(3, 92), (1363, 1420)],
            30,
            false,
        ),
    ];
    let mut scratch = HspScratch::new();
    for (strand, segs, ranges, columns, truncated) in cases {
        let align = std_align(strand, segs);
        let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
        assert_eq!(row_ranges(&read[0], None), ranges, "{strand}{segs:?}");
        let ds = read[0].dense_seg(false).expect("a Dense-seg");
        // (The Dense-seg that a Std-seg converts to is not read for its ranges.)
        assert_eq!(row_ranges(&read[0], Some(&ds)), ranges, "{strand}{segs:?}");
        assert_eq!(scratch.columns(&ds), Ok(columns), "{strand}{segs:?}");
        assert_eq!(ds.truncated, truncated, "{strand}{segs:?}");
    }
    // A Dense-seg's rows: from its first segment with letters to its last (a minus row from its
    // last segment's start), as its `AlnMap`'s ends.
    let align = value(
        "Seq-align ::= { type partial, dim 2, segs denseg { dim 2, numseg 3, ids { local str \
         \"q1\", local str \"s1\" }, starts { 0, 15, 5, -1, 7, 10 }, lens { 5, 2, 3 }, strands { \
         plus, minus, plus, minus, plus, minus } } }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    assert_eq!(row_ranges(&read[0], None), [(1, 10), (11, 20)]);
    let ds = read[0].dense_seg(false).expect("a Dense-seg");
    assert_eq!(row_ranges(&read[0], Some(&ds)), [(1, 10), (11, 20)]);
    assert!(!ds.truncated);
}

// Merge of origin/dev into item nbs of line RG-KB (agent nbs6 of ad-RG-KB-94, 2026-12-25), and
// the query cover of review rvnbs4 F1 (agent fxnbs8): the rows of a Dense-seg of one segment of
// length 0 at 0 stop at start + 0 - 1, the subject's at 2^64 - 1 (`seqalign_read::denseg_range`),
// whose end plus 1 (`one_based`) wraps to 0 instead of overflowing, the query's at its `TSeqPos`
// 2^32 - 1, plus 1 in `usize` (2^32 on 64-bit targets, 0 on wasm32). `HspScores::of_values` takes
// the 1 off each end again, wrapping: the sorts read the lesser end of each row, 0, as NCBI's
// sorts read the lesser of `GetSeqStart` and `GetSeqStop`, and the query cover NCBI's
// `CRange<TSeqPos>(0, 2^32 - 1)`, whose `ToOpen` wraps to 0: empty, 0 letters (NCBI's Query
// cover 0 %). Its columns wrap back to 0 (`alignment_length`), NCBI's `GetAlignmentLength`.
#[test]
fn a_dense_seg_row_of_length_0_at_0_reads_without_an_overflow() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::read_document;
    use crate::report::serial::asn_types::table::named;
    use crate::report::serial::asn_types::view::V;
    use crate::report::serial::seqalign_read::read_set;
    let text =
        "Seq-align ::= { type partial, dim 2, segs denseg { dim 2, numseg 1, ids { local str \
         \"q1\", local str \"s1\" }, starts { 0, 0 }, lens { 0 } } }";
    let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    let align = value.expect("a Seq-align");
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let ds = read[0].dense_seg(false).expect("a Dense-seg");
    assert_eq!(read[0].row_range_of(1, Some(&ds)).ok(), Some((0, u64::MAX)));
    assert_eq!(one_based((0, u64::MAX)), (1, 0));
    for ds in [None, Some(&ds)] {
        let [query, subject] = row_ranges(&read[0], ds);
        assert_eq!(subject, (1, 0));
        // (The query row's end is its `TSeqPos` 2^32 - 1, plus 1 in `usize`.)
        assert_eq!(query, (1, (u32::MAX as usize).wrapping_add(1)));
    }
    let values = sort_values(
        &read,
        &SortFailures::default(),
        (crate::report::hit_sort::ReportSort::default(), false),
    )
    .expect("the sorts' values");
    assert_eq!(values[0].length, 0);
    let scores = values[0].scores();
    assert_eq!(
        (
            scores.query_from,
            scores.query_to_open,
            scores.query_sort_start
        ),
        (0, 0, 0)
    );
    assert_eq!(scores.subject_sort_start, 0);
    assert_eq!(crate::report::hit_sort::query_coverage(&[scores]), 0);
}

#[test]
fn run_parsed_gives_another_text_of_a_no_bioseq_id_its_own_subject() {
    // A source that no Bioseq holds (`lcl|nowhere`) whose run's first Seq-align id is another
    // text of it (`lcl|NOWHERE`): the run's subject is that id's alone; the source's own text
    // keeps the source's subject.
    use crate::seqid::model::ObjectId;
    let local = |text: &[u8]| ParsedSeqId::Local(ObjectId::Str(text.to_vec()));
    let source = Arc::new(ParsedSubject::no_bioseq(local(b"nowhere")));
    let shown = SourceShown {
        title: Arc::from(&b""[..]),
        parsed: Some(Arc::clone(&source)),
        source: SourceTaxname::default(),
        length: 0,
        oid: None,
    };
    let own = run_parsed(&shown, &local(b"NOWHERE")).unwrap();
    assert!(!Arc::ptr_eq(&own, &source));
    assert!(own.scope_finds_none());
    assert_eq!(own.alignment_id(), &local(b"NOWHERE"));
    assert_eq!(own.skipped_id(), b"NOWHERE");
    let same = run_parsed(&shown, &local(b"nowhere")).unwrap();
    assert!(Arc::ptr_eq(&same, &source));
    // A source without a parsed subject stays without one.
    let unparsed = SourceShown {
        parsed: None,
        ..shown
    };
    assert!(run_parsed(&unparsed, &local(b"NOWHERE")).is_none());
    // Another text of an id whose lookup throws (`gnl|PIG|ABC` of `gnl|PIG|abc`) throws too.
    let pig = |text: &[u8]| {
        ParsedSeqId::General(crate::seqid::model::Dbtag {
            db: b"PIG".to_vec(),
            tag: ObjectId::Str(text.to_vec()),
        })
    };
    let exception = crate::ncbi_exception::NcbiException::new(
        crate::ncbi_exception::ThrowSite::generated("CInvalidChoiceSelection::eFail"),
        "thrown",
    );
    let throwing = SourceShown {
        parsed: Some(Arc::new(crate::blast_formatter::tabular::thrown_subject(
            &pig(b"abc"),
            exception,
        ))),
        ..unparsed
    };
    let own = run_parsed(&throwing, &pig(b"ABC")).unwrap();
    assert_eq!(own.alignment_id(), &pig(b"ABC"));
    assert!(own.throws_on_id().is_some());
}

#[test]
fn runs_differ_finds_a_run_whose_first_id_is_another_than_its_subject_s() {
    // A Bioseq (a `-subject` record or a query) with the ids `ref|NM_000001.1|` and
    // `gb|AB000001.1|` is parsed as its best id, `gb|AB000001.1|`; a run whose first Seq-align id
    // is `ref|NM_000001.1|` has NCBI's line in place of each alignment name `NM_000001`
    // (showalign.cpp:1976-1981): the report holds the Seq-align ids. Row 6hd_la_b_0h.
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::report::archive::bioseq::SeqLocStrand;
    use std::sync::LazyLock;
    fn text(accession: &[u8]) -> crate::seqid::model::TextseqId {
        crate::seqid::model::TextseqId {
            accession: Some(accession.to_vec()),
            version: Some(1),
            ..Default::default()
        }
    }
    static NM: LazyLock<ParsedSeqId> = LazyLock::new(|| ParsedSeqId::Other(text(b"NM_000001")));
    static AB: LazyLock<ParsedSeqId> = LazyLock::new(|| ParsedSeqId::Genbank(text(b"AB000001")));
    let ids = BelievedIds::new(vec![NM.clone(), AB.clone()], SeqLocStrand::Unknown);
    let record = Some(Arc::new(ParsedSubject::of_record(&ids, b"t")));
    assert_eq!(
        record.as_deref().map(ParsedSubject::alignment_id),
        Some(&*AB)
    );
    let gi = Some(Arc::new(ParsedSubject::no_bioseq(ParsedSeqId::Gi(1))));
    let mut plan = plan_of(vec![0, 1], vec![0, 1], 2, Vec::new());
    // Each run's first id (`RUN_ID`, gi 1) is its subject's, or the subject has no parsed id.
    assert!(!plan.runs_differ(&[gi.clone(), gi.clone()]));
    assert!(!plan.runs_differ(&[gi.clone(), None]));
    // The run 1 of the record found by its best id: the same text.
    plan.run_ids[1] = &AB;
    assert!(!plan.runs_differ(&[gi.clone(), record.clone()]));
    // Found by its other id.
    plan.run_ids[1] = &NM;
    assert!(plan.runs_differ(&[gi, record]));
}

#[test]
fn records_whose_own_ids_match_do_not_join_hits_found_by_other_ids() {
    // Two `-subject` Bioseqs whose best ids match, `gb|AB000001.1|` alone and with
    // `lcl|7`, which ranks after it: the hits of `gb|AB000001.1|` and `lcl|7` are two of
    // NCBI's (align_format_util.cpp:1750-1757), which the records' ids would join. Rows wkfl3_Vm_0,
    // wkfl3_Vg_1 (under a sort) and review 17 H-5.
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::report::archive::bioseq::SeqLocStrand;
    use crate::seqid::model::ObjectId;
    use std::sync::LazyLock;
    static AB: LazyLock<ParsedSeqId> = LazyLock::new(|| {
        ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            accession: Some(b"AB000001".to_vec()),
            version: Some(1),
            ..Default::default()
        })
    });
    static OTHER: ParsedSeqId = ParsedSeqId::Local(ObjectId::Id(7));
    static THIRD: ParsedSeqId = ParsedSeqId::Gi(8);
    let shown_of = |ids: &[&ParsedSeqId]| {
        let ids = ids.iter().map(|&id| id.clone()).collect();
        let ids = BelievedIds::new(ids, SeqLocStrand::Unknown);
        let parsed = ParsedSubject::of_record(&ids, b"title");
        SourceShown {
            title: Arc::from(&b""[..]),
            parsed: Some(Arc::new(parsed)),
            source: SourceTaxname::default(),
            length: 0,
            oid: None,
        }
    };
    let shown = [
        shown_of(&[&AB]),
        shown_of(&[&OTHER, &AB]),
        shown_of(&[&THIRD]),
    ];
    let own = |at: usize| shown[at].parsed.as_deref().unwrap().alignment_id();
    assert_eq!([own(0), own(1)], [&*AB, &*AB]);
    let of = |runs: Vec<u32>, ids: Vec<&'static ParsedSeqId>| {
        let align_s_idx = (0u32..).take(runs.len()).collect();
        let hits = runs.len();
        let mut pq = plan_of(align_s_idx, runs, hits, Vec::new());
        pq.run_ids = ids;
        pq
    };
    let mut two = of(vec![0, 1], vec![&AB, &OTHER]);
    assert!(two.records_give_other_hits(&shown));
    assert!(refuse_writer_groups(&two, &shown).is_err());
    two.hits_by_runs = true;
    assert!(refuse_writer_groups(&two, &shown).is_ok());
    // Not where every id is its record's own, nor where no two records' ids match.
    assert!(!of(vec![0, 2], vec![&AB, &THIRD]).records_give_other_hits(&shown));
    let mut other = of(vec![2, 1], vec![&THIRD, &OTHER]);
    assert!(!other.records_give_other_hits(&shown));
    // Two hits whose ids match, one of them not its record's own, which a sort may join.
    other.ids_shared = true;
    assert!(other.records_give_other_hits(&shown));
}

// Review r3 L3 of D64-x5 (line WQA, agent I-D64x5w2, 2026-12-23): `LetterCache::display_end` (was
// `rows_unread`) ends the display before it writes anything (`GroupEnd::Prepare`, with the row)
// where a row's read throws (a Bioseq whose data holds 400 of its 1,500 letters, read at 100..219:
// the exception of NCBI's sequence vector, which the display's `catch` takes) and gives `None`
// where every row reads, whose letters the writer then reads (`SeqMap::letters`); a row of no
// Bioseq of the request is not read.
#[test]
fn display_end_is_none_where_every_row_reads() {
    use crate::report::serial::seqalign::Strand;
    let nucleotide = |id: &str, length: usize, held: usize| {
        format!(
            "seq {{ id {{ local str \"{id}\" }}, inst {{ repr raw, mol na, length {length}, \
             seq-data iupacna \"{}\" }} }}",
            "ACGT".repeat(held / 4)
        )
    };
    let (value, count) =
        parse_query_bioseqs(&[nucleotide("whole", 240, 240), nucleotide("cut", 1500, 400)]);
    let queries = query_entries_of(&value, count);
    let scope = ScopeBioseqs::new(&queries, &[], &LoaderRun::default(), false);
    let letters = LetterCache::new(PAIRWISE_FORMATS);
    let pair = PairDenseg::new(&[100, 100], [120], [Strand::Plus, Strand::Plus], [1, 1]);
    let denseg = Denseg::pair(
        [SeqKey::Query, SeqKey::Subject(0)],
        pair.stored_starts(),
        pair.lens(),
        pair.strands,
        pair.widths,
        pair.first_minus,
    );
    let mut buffers = MapBuffers::default();
    let aln = AlnMap::new_in(&denseg, &mut buffers).expect("a two-row Dense-seg");
    let codes = GeneticCodes::new(1, 1);
    let database_rows = std::cell::RefCell::new(Vec::new());
    let end = |keys: [Option<usize>; 2]| {
        letters
            .display_end(
                &aln,
                &scope,
                |row| keys[row].map(BioseqKey::Query),
                |row, _| {
                    database_rows.borrow_mut().push(row);
                    Ok(())
                },
                None,
                &codes,
            )
            .expect("no refusal")
    };
    assert_eq!(end([Some(0), Some(0)]), None);
    assert_eq!(end([Some(0), Some(1)]), Some(GroupEnd::Prepare(1)));
    assert_eq!(end([Some(1), Some(1)]), Some(GroupEnd::Prepare(0)));
    // The throw of row 0 ends the display before the database's row is read.
    assert_eq!(end([Some(1), None]), Some(GroupEnd::Prepare(0)));
    assert!(database_rows.borrow().is_empty());
    assert_eq!(end([Some(0), None]), None);
    assert!(database_rows.borrow().contains(&1));
}

// D64-insreads round 1 (line WQA, agent I-D64ins1c, 2026-12-23; web-qa-20261119/fix-d64xn/
// insreads/DESIGN.md): `LetterCache::display_end` on the group of the NCBI probes d10, c3050 and
// c2300 (row 0: a query of 200 residues, 0..99 and 100..199; row 1: 0..99, 100..1999 against
// row 0's gap, 2000..2099). d10's row 1 is a delta Bioseq of 3,200 residues whose second literal
// (1000..1099) holds 10 of its 100 letters: the anchored views read the insertion 100..1999 only
// in `x_DoFills`, whose throw ends the group at the block of the insertion (`Block(k)`: line 60
// the second block, 50 the third, 101 the first); with no line length the reads stop after
// `x_PrepareRowData`, and the flat map reads 100..1999 there (`Prepare`). c3050 and c2300: a raw
// Bioseq of 3,200 residues holding 3,050 or 2,300 letters, read through the vector's cache of
// 1,024 letters from each read's start: the anchored read of 2000..2099 fills to 3024 (c2300
// throws there, c3050 reads every letter, the insertion too).
#[test]
fn display_end_is_the_block_of_an_insertion_whose_read_throws() {
    use crate::report::serial::seqalign::Strand;
    let residues = |n: usize| {
        "ACDEFGHIKLMNPQRSTVWY"
            .bytes()
            .cycle()
            .take(n)
            .map(char::from)
            .collect::<String>()
    };
    let literal = |length: usize, held: usize| {
        format!(
            "literal {{ length {length}, seq-data ncbieaa \"{}\" }}",
            residues(held)
        )
    };
    let delta = format!(
        "seq {{ id {{ local str \"d10\" }}, inst {{ repr delta, mol aa, length 3200, ext delta \
         {{ {}, {}, {} }} }} }}",
        literal(1000, 1000),
        literal(100, 10),
        literal(2100, 2100)
    );
    let raw = |id: &str, length: usize, held: usize| {
        format!(
            "seq {{ id {{ local str \"{id}\" }}, inst {{ repr raw, mol aa, length {length}, \
             seq-data ncbieaa \"{}\" }} }}",
            residues(held)
        )
    };
    let (value, count) = parse_query_bioseqs(&[
        raw("q2", 200, 200),
        delta,
        raw("c3050", 3200, 3050),
        raw("c2300", 3200, 2300),
    ]);
    let queries = query_entries_of(&value, count);
    let scope = ScopeBioseqs::new(&queries, &[], &LoaderRun::default(), false);
    let letters = LetterCache::new(PAIRWISE_FORMATS);
    let pair = PairDenseg::new(
        &[0, 0, -1, 100, 100, 2000],
        [100, 1900, 100],
        [Strand::Plus, Strand::Plus],
        [1, 1],
    );
    let denseg = Denseg::pair(
        [SeqKey::Query, SeqKey::Subject(0)],
        pair.stored_starts(),
        pair.lens(),
        pair.strands,
        pair.widths,
        pair.first_minus,
    );
    let codes = GeneticCodes::new(1, 1);
    // Row 1 is the request's Bioseq `subject` (1: d10, 2: c3050, 3: c2300).
    let end = |subject: usize, anchored: bool, line: Option<usize>| {
        let mut buffers = MapBuffers::default();
        let mut aln = AlnMap::new_in(&denseg, &mut buffers).expect("a two-row Dense-seg");
        if anchored {
            aln.set_anchor(0).expect("row 0 is anchored");
        }
        letters
            .display_end(
                &aln,
                &scope,
                |row| Some(BioseqKey::Query([0, subject][row])),
                |_, _| Ok(()),
                line,
                &codes,
            )
            .expect("no refusal")
    };
    assert_eq!(end(1, true, Some(60)), Some(GroupEnd::Block(1)));
    assert_eq!(end(1, true, Some(50)), Some(GroupEnd::Block(2)));
    assert_eq!(end(1, true, Some(101)), Some(GroupEnd::Block(0)));
    assert_eq!(end(1, true, None), None);
    assert_eq!(end(1, false, None), Some(GroupEnd::Prepare(1)));
    assert_eq!(end(2, true, Some(60)), None);
    assert_eq!(end(3, true, Some(60)), Some(GroupEnd::Prepare(1)));
}

// D64-insreads review r1 M1 (line WQA, agent I-D64ins7 of ad-WQA-95, 2026-12-24; web-qa-20261119/
// fix-d64xn/insreads/review-r1.md): a Bioseq whose packed Seq-data ends inside its last byte
// (`cut`: 1,498 letters, 374 bytes of NCBI2na that hold 1,496) does not read whole
// (`bioseq_reads_whole`: the whole read's last fill, which reads the byte past the data, is left to
// the display's reads; `read_bioseq_map`, the SAM report's whole read, refuses it), and
// `LetterCache::display_end` refuses only a read whose fill reaches that byte. Row 1 (`cut`, width
// 3) reads 100..219, whose fill (NCBI's cache of 1,024 letters from the read's start) is
// 100..1123: it reads. Its next read, 220..1419, fills 1124..1497 and is refused, unless the
// translation of the read before it (`TranslateNAToAA`) throws first: with no genetic code for the
// row the display ends there (`GroupEnd::Prepare`, which NCBI's `catch` takes) and the read past
// the data is not made.
#[test]
fn a_read_past_a_packed_seq_data_is_refused_where_the_display_makes_it() {
    use crate::report::serial::seqalign::Strand;
    let (value, count) = parse_query_bioseqs(&[
        format!(
            "seq {{ id {{ local str \"whole\" }}, inst {{ repr raw, mol na, length 1500, \
             seq-data iupacna \"{}\" }} }}",
            "ACGT".repeat(375)
        ),
        format!(
            "seq {{ id {{ local str \"cut\" }}, inst {{ repr raw, mol na, length 1498, \
             seq-data ncbi2na '{}'H }} }}",
            "1B".repeat(374)
        ),
    ]);
    let queries = query_entries_of(&value, count);
    let bioseq = |at: usize| match queries[at].letters(None) {
        Some(Ok(QueryLetters::Bioseq(bioseq))) => bioseq,
        _ => unreachable!("a query Bioseq"),
    };
    assert!(bioseq_reads_whole(bioseq(0), "a query Bioseq").expect("reads whole"));
    assert!(!bioseq_reads_whole(bioseq(1), "a query Bioseq").expect("left to the display"));
    assert!(matches!(
        crate::blast_formatter::tabular::read_bioseq_map(bioseq(1), "a query Bioseq"),
        Err(LetterEnd::Refusal(_))
    ));
    let scope = ScopeBioseqs::new(&queries, &[], &LoaderRun::default(), false);
    let letters = LetterCache::new(PAIRWISE_FORMATS);
    let end = |starts: &[i64], lens: &[u32], codes: GeneticCodes| {
        let pair = PairDenseg::new(
            starts,
            lens.iter().copied(),
            [Strand::Plus, Strand::Plus],
            [1, 3],
        );
        let denseg = Denseg::pair(
            [SeqKey::Query, SeqKey::Subject(0)],
            pair.stored_starts(),
            pair.lens(),
            pair.strands,
            pair.widths,
            pair.first_minus,
        );
        let mut buffers = MapBuffers::default();
        let aln = AlnMap::new_in(&denseg, &mut buffers).expect("a two-row Dense-seg");
        letters.display_end(
            &aln,
            &scope,
            |row| Some(BioseqKey::Query(row)),
            |_, _| Ok(()),
            None,
            &codes,
        )
    };
    assert_eq!(
        end(&[0, 100], &[40], GeneticCodes::new(1, 1)).expect("no refusal"),
        None
    );
    let past = end(&[0, 100, 40, 220], &[40, 400], GeneticCodes::new(1, 1))
        .expect_err("a read past the data");
    assert!(
        past.to_string().contains("(NCBI reads past the data)"),
        "{past}"
    );
    assert_eq!(
        end(&[0, 100, 40, 220], &[40, 400], GeneticCodes::new(1, 0)).expect("no refusal"),
        Some(GroupEnd::Prepare(1))
    );
}

// D64-insreads step 7 (line WQA, agent I-D64ins2b, 2026-12-24; NCBI's `PruneSeqalign` keeps the
// first `-num_alignments` hits, blast_format.cpp:1551; one list since I-2331bf, 2026-12-25):
// outfmt 0 decodes the letters of the HSPs of the hits that `-num_alignments` shows, by rank
// without a sort; under a sort that leaves hits out, of the subjects that the pre-pass gives as
// shown (`QueryEnds::shown`, `align_letters`; a `-subject` Bioseq joined in a hit is its own
// subject), else of every hit; the query-anchored views none; an HSP listed with an end is
// skipped.
#[test]
fn written_hits_decode_the_alignments_that_the_display_shows() {
    use AlignLetters::{Decoded as D, Skipped as S, Unread as U};
    let counts = crate::blastinput::report_counts::ReportCounts {
        hitlist_size: 500,
        num_descriptions: 3,
        num_alignments: 2,
    };
    // Each HSP's index, subject and hit rank: the HSP 2 is of the `-subject` Bioseq 5 joined in
    // the hit of rank 1, whose run's subject is 1.
    let reads = |ends: Option<&QueryEnds>, align: usize| -> Vec<AlignLetters> {
        [(0, 0, 0), (1, 0, 0), (2, 5, 1), (3, 2, 2), (4, 4, 4)]
            .iter()
            .map(|&(i, subject, rank)| align_letters(ends, i, (subject, rank), align))
            .collect()
    };
    let sorted = |ends: Vec<(usize, GroupEnd)>, shown: &[usize]| QueryEnds {
        ends,
        shown: Some(SubjectBits::of(6, shown.iter().copied())),
    };
    let (keep, align) = written_hits(&counts, false, PairwiseView::Pairwise, 5);
    assert_eq!((keep, align), (3, 2));
    assert_eq!(reads(None, align), [D, D, D, U, U]);
    let (keep, align) = written_hits(&counts, true, PairwiseView::Pairwise, 5);
    assert_eq!((keep, align), (usize::MAX, usize::MAX));
    assert_eq!(
        reads(Some(&sorted(Vec::new(), &[5, 2])), align),
        [U, U, D, D, U]
    );
    assert_eq!(reads(None, align), [D; 5]);
    assert_eq!(
        reads(
            Some(&sorted(vec![(2, GroupEnd::Prepare(1))], &[0, 4, 5])),
            align
        ),
        [D, D, S, U, D]
    );
    let skipped = QueryEnds {
        ends: vec![(3, GroupEnd::Prepare(1))],
        shown: None,
    };
    assert_eq!(reads(Some(&skipped), align), [D, D, D, S, D]);
    let anchored = PairwiseView::QueryAnchored {
        anchored: true,
        identity: true,
    };
    let (_, align) = written_hits(&counts, false, anchored, 5);
    assert_eq!(reads(None, align), [U; 5]);
}

// Review r3 M1 of #2331 (line WQA, agent I-2331r3f, 2026-12-25): under a sort that leaves hits
// out of outfmt 0's alignments, the pre-pass keeps for the writer the subjects that these show,
// one bit each (`QueryEnds::shown`, `displayed_subjects`), not an entry for each HSP that it leaves
// out (at 29fc6db9a1 a `(usize, Option<GroupEnd>)` of 24 bytes, in a list grown by push): with
// `-num_alignments 0`, where no hit is shown, a query of 1,000 one-HSP hits keeps 16 words and no
// HSP, and the writer reads the letters of none of its HSPs.
#[test]
fn a_sort_keeps_the_subjects_shown_one_bit_each() {
    use crate::report::db_subject::PairwiseReads;
    let hits: Vec<Vec<usize>> = (0..1000).map(|s| vec![s]).collect();
    let none = PairwiseReads {
        hits: hits.clone(),
        described: Vec::new(),
        aligned: 0,
    };
    let ends = QueryEnds {
        ends: Vec::new(),
        shown: Some(displayed_subjects(1000, &none)),
    };
    let shown = ends.shown.as_ref().expect("a sort's subjects");
    assert_eq!(std::mem::size_of_val(&*shown.0), 128);
    assert!((0..1000u32).all(|s| {
        align_letters(Some(&ends), s as usize, (s, s), usize::MAX) == AlignLetters::Unread
    }));
    // The first two hits in the sort's order, the second with a `-subject` Bioseq joined (999).
    let mut sorted = hits;
    sorted.swap(0, 700);
    sorted[1].push(999);
    let two = PairwiseReads {
        hits: sorted,
        described: Vec::new(),
        aligned: 2,
    };
    let shown = displayed_subjects(1000, &two);
    let members: Vec<usize> = (0..1100).filter(|&s| shown.contains(s)).collect();
    assert_eq!(members, [1, 700, 999]);
    assert_eq!(std::mem::size_of_val(&*shown.0), 128);
    // A subject past the query's is in no set.
    assert_eq!(&*SubjectBits::of(3, [2, 5, 64]).0, &[0b100]);
}

// `read_aln_rows` gives the row whose translation throws `TranslateNAToAA`, the query's first
// (`DisplaySkips::before_subject`); `translation_error` finds the query row's by the lengths alone.
#[test]
fn read_aln_rows_gives_the_first_row_that_does_not_translate() {
    use crate::report::serial::seqalign::Strand;
    use crate::report::tabular_seqalign::{pair_denseg, RowSequence, RowSource};
    let pair = PairDenseg::new(&[0, 0], [10], [Strand::Plus, Strand::Plus], [3, 3]);
    let denseg = pair_denseg(&pair);
    let mut buffers = MapBuffers::default();
    let aln = AlnMap::new_in(&denseg, &mut buffers).expect("a two-row Dense-seg");
    let codes = GeneticCodes::new(1, 1).display_for_widths(pair.widths);
    let held = [b'A'; 30];
    // Ten codons of each row; 29 letters clip the last one.
    for (sizes, throws) in [
        ([30, 30], None),
        ([30, 29], Some(1)),
        ([29, 30], Some(0)),
        ([29, 29], Some(0)),
    ] {
        let [query, subject] = sizes.map(|size| RowSequence {
            letters: RowSource::Held(&held[..size], 0),
            size: size as u64,
            protein: false,
            gap_letters: false,
        });
        let letters = RowLetters {
            query,
            subject,
            codes,
        };
        let Ok(rows) = read_aln_rows(&aln, &letters) else {
            panic!("{sizes:?}: refused");
        };
        assert_eq!(rows.err(), throws, "{sizes:?}");
        let query_throws = translation_error(&aln, 0, sizes.map(|size| size as u64), codes);
        assert_eq!(query_throws.is_some(), throws == Some(0), "{sizes:?}");
    }
}

// Under `-html`, outfmt 0's display asks the taxid of a subject row of a local id before it reads
// the row (showalign.cpp:1262-1268), which extracts its Bioseq's definition lines: also at a
// Seq-align that it then skips for a throw of that row (`DisplaySkips::skipped`), but not where the
// throw comes first (`DisplaySkips::before_subject`), nor without `-html` or for another id.
#[test]
fn a_skipped_seq_align_reads_its_local_subject_s_definition_lines_only_from_its_own_row() {
    use crate::report::serial::asn_types::{table::named, view::V};
    let (value, count) = parse_query_bioseqs(&["seq { id { local str \"s1\" }, descr { user { \
         type str \"ASN1_BlastDefLine\", data { { label str \"ASN1_BlastDefLine\", num 1, \
         data oss { '30'H } } } } }, inst { repr raw, mol aa, length 4, \
         seq-data iupacaa \"ACDE\" } }"
        .to_string()]);
    let queries = query_entries_of(&value, count);
    let scope = ScopeBioseqs::new(&queries, &[], &LoaderRun::default(), false);
    let sources = [SubjectSource::Query(0)];
    let shown = [SourceShown {
        title: Arc::from(&b""[..]),
        parsed: None,
        source: SourceTaxname::default(),
        length: 4,
        oid: None,
    }];
    let sort = ReportSort {
        hits: None,
        hsps: None,
    };
    let config = crate::report::pairwise::PairwiseConfig::default();
    let local = identity_align("s1", 9, (None, false));
    let gi = {
        use crate::report::serial::asn_input::Names;
        use crate::report::serial::asn_types::read_document;
        let text = "Seq-align ::= { type partial, dim 2, segs denseg { dim 2, numseg 1, \
                    ids { local str \"q1\", gi 7 }, starts { 0, 0 }, lens { 10 } } }";
        let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.unwrap()
    };
    let reads = |align, html: bool, skips: &DisplaySkips| {
        let set = [V::new(named::SEQ_ALIGN, align)];
        let mut pq: PlannedQuery<'_> = plan_of(vec![0], vec![0], 1, Vec::new());
        pq.aligns = crate::report::serial::seqalign_read::read_set(&set, false);
        let run = LoaderRun::default();
        note_shown_subjects_read(
            (&[pq], Vec::new()),
            (sort, false, 0),
            (1, PairwiseView::Pairwise, html),
            (skips, &config, true),
            (&sources, &shown, &scope, &run),
        );
        run.subjects_read()
    };
    let at_subject = DisplaySkips {
        skipped: vec![(0, vec![0])],
        before_subject: Vec::new(),
    };
    let before_subject = DisplaySkips {
        skipped: vec![(0, vec![0])],
        before_subject: vec![(0, vec![0])],
    };
    assert!(reads(&local, true, &at_subject));
    assert!(!reads(&local, false, &at_subject));
    assert!(!reads(&gi, true, &at_subject));
    assert!(!reads(&local, true, &before_subject));
    // One that the display does not skip reads them for its heading.
    assert!(reads(&gi, false, &DisplaySkips::default()));
}

/// A Seq-align with the scores `scores` after its `e_value` and `bit_score` and, where `seqid` is
/// not empty, a `use_this_seqid` list of that id.
fn listed_align(scores: &str, seqid: &str) -> crate::report::serial::asn_types::Value {
    align_of(("local str \"s\"", 20), scores, seqid)
}

/// `listed_align` with the subject id `subject` (its text) and the bit score `bits`.
fn align_of(
    (subject, bits): (&str, u32),
    scores: &str,
    seqid: &str,
) -> crate::report::serial::asn_types::Value {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::read_document;
    use crate::report::serial::asn_types::table::named;
    let ext = match seqid {
        "" => String::new(),
        _ => format!(
            ", ext {{ {{ type str \"use_this_seqid\", data {{ {{ label str \"SEQIDS\", data strs {{ \
             \"seqid:{seqid}\" }} }} }} }} }}"
        ),
    };
    let text = format!(
        "Seq-align ::= {{ type partial, dim 2, score {{ {{ id str \"score\", value int 10 }}, \
         {{ id str \"e_value\", value real {{ 15, 10, -20 }} }}, \
         {{ id str \"bit_score\", value real {{ {bits}, 10, 0 }} }}{scores} }}, segs denseg {{ dim 2, \
         numseg 1, ids {{ local str \"q1\", {subject} }}, starts {{ 0, 0 }}, \
         lens {{ 10 }}, strands {{ plus, plus }} }}{ext} }}"
    );
    let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    value.unwrap()
}

/// The query of the hits `hits` (each the Seq-aligns of one subject, of a source of its own) under
/// the sort `sort` and `-num_descriptions`.
fn plan_of_hits<'a>(
    hits: &'a [Vec<crate::report::serial::asn_types::Value>],
    sort: ReportSort,
    descriptions: usize,
) -> PlannedQuery<'a> {
    use crate::report::serial::asn_types::table::named;
    use crate::report::serial::asn_types::view::V;
    use crate::report::serial::seqalign_read::read_set;
    let set: Vec<V<'a>> = (hits.iter().flatten())
        .map(|align| V::new(named::SEQ_ALIGN, align))
        .collect();
    let runs = 0..u32::try_from(hits.len()).unwrap();
    let align_s_idx: Vec<u32> = (runs.clone().zip(hits))
        .flat_map(|(run, aligns)| aligns.iter().map(move |_| run))
        .collect();
    PlannedQuery {
        aligns: read_set(&set, false),
        table_rows: if sort.sorts() { 0 } else { descriptions },
        sorted_table: sort.sorts() && descriptions > 0,
        ..plan_of(align_s_idx, runs.collect(), hits.len(), Vec::new())
    }
}

/// `-sorthits` by the total score.
const BY_TOTAL_SCORE: ReportSort = ReportSort {
    hits: Some(2),
    hsps: None,
};

/// `refuse_unnamed_hits`: two Seq-aligns of a hit that a sort puts next to each other whose ids do
/// not match, or two hits whose ids do and that the writer does not join, and a hit whose first
/// Seq-align outfmt 0 skips. The same hits are served without a sort, where the order keeps them,
/// where the writer joins them, and where the part of the report that shows them otherwise is not
/// written; so is a hit that a sort begins with another Bioseq, whose name the writer shows.
#[test]
fn a_hit_that_ncbi_names_or_bounds_by_another_seq_align_is_refused() {
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    const BY_BITS: ReportSort = ReportSort {
        hits: Some(1),
        hsps: Some(1),
    };
    const NAME: &str = "genbank { name \"LOCN\" }";
    const ACCESSION: &str = "genbank { accession \"XY000002\", version 1 }";
    const BOTH: &str = "genbank { name \"LOCN\", accession \"XY000002\", version 1 }";
    const OTHER: &str = "local str \"other\"";
    const ALL: usize = 500;
    let unsorted = ReportSort::default();
    let merged = ReportFormat::from_number(3)
        .and_then(PairwiseView::of)
        .expect("outfmt 3's view");
    let hit = |aligns: &[(&str, u32)]| -> Vec<_> {
        aligns.iter().map(|&at| align_of(at, "", "")).collect()
    };
    let shown_of = |parsed: Option<Arc<ParsedSubject>>| SourceShown {
        title: Arc::from(&b""[..]),
        parsed,
        source: SourceTaxname::default(),
        length: 0,
        oid: None,
    };
    let record = |name: Option<&[u8]>| {
        let id = ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            name: name.map(<[u8]>::to_vec),
            accession: Some(b"XY000002".to_vec()),
            release: None,
            version: Some(1),
        });
        let strand = crate::report::archive::bioseq::SeqLocStrand::Unknown;
        let ids = BelievedIds::new(vec![id], strand);
        shown_of(Some(Arc::new(ParsedSubject::of_record(&ids, b"title"))))
    };
    // Three sources without parsed ids, of which the writer joins no two.
    let unjoined = [None, None, None].map(shown_of);
    type Limits = (usize, usize, PairwiseView);
    let why = |pq: PlannedQuery<'_>,
               shown: &[SourceShown],
               sort: ReportSort,
               (descriptions, alignments, view): Limits,
               skipped: &[usize]| {
        // The scores of every Seq-align read.
        pq.lists_in_scores.store(false, Ordering::Relaxed);
        let refusal = refuse_unnamed_hits(
            (&[pq], shown),
            (sort, false, descriptions),
            (alignments, view, false),
            false,
            &[(0, skipped_aligns(skipped))],
        );
        refusal.err().map(|refusal| format!("{refusal:#}"))
    };
    let refused_as = |why: Option<String>, words: &str| {
        assert!(
            why.as_ref().is_some_and(|why| why.contains(words)),
            "{why:?}"
        );
    };
    let all = (ALL, ALL, PairwiseView::Pairwise);
    let no_table = (0, ALL, PairwiseView::Pairwise);

    // The hits `other` and that of two Bioseqs, whose second Seq-align is the other Bioseq's.
    let two_bioseqs = |bits: [u32; 2], sort, skipped: &[usize]| {
        let hits = [hit(&[(OTHER, 95)]), hit(&bits.map(|bits| (BOTH, bits)))];
        let mut pq = plan_of_hits(&hits, sort, ALL);
        pq.runs.push(2);
        pq.run_ids.push(pq.run_ids[0]);
        pq.joined_aligns.push((2, 0));
        pq.hits_by_runs = true;
        why(pq, &unjoined, sort, all, skipped)
    };
    assert_eq!(two_bioseqs([10, 90], BY_BITS, &[]), None);
    assert_eq!(two_bioseqs([10, 90], BY_BITS, &[1]), None);
    refused_as(two_bioseqs([10, 90], BY_BITS, &[2]), SKIP_RENAMES);
    refused_as(two_bioseqs([90, 10], unsorted, &[1]), SKIP_RENAMES);
    assert_eq!(two_bioseqs([90, 10], unsorted, &[2]), None);
    assert_eq!(two_bioseqs([90, 10], unsorted, &[1, 2]), None);

    // One hit of three ids of one Bioseq: name, both, accession in the archive.
    let one_bioseq = |bits: [u32; 3], sort, limits: Limits| {
        let ids = [NAME, BOTH, ACCESSION];
        let hits = [hit(&[0, 1, 2].map(|at| (ids[at], bits[at])))];
        let pq = PlannedQuery {
            ids_differ: true,
            ..plan_of_hits(&hits, sort, limits.0)
        };
        why(pq, &unjoined, sort, limits, &[])
    };
    refused_as(one_bioseq([90, 10, 50], BY_BITS, all), SORT_SPLITS);
    refused_as(one_bioseq([90, 10, 50], BY_BITS, no_table), SORT_SPLITS);
    refused_as(
        one_bioseq([90, 10, 50], BY_BITS, (0, 1, merged)),
        SORT_SPLITS,
    );
    refused_as(
        one_bioseq([90, 10, 50], BY_BITS, (1, 2, merged)),
        SORT_SPLITS,
    );
    assert_eq!(one_bioseq([90, 10, 50], BY_BITS, (0, 2, merged)), None);
    assert_eq!(one_bioseq([90, 50, 10], BY_BITS, all), None);
    assert_eq!(one_bioseq([90, 10, 50], unsorted, all), None);

    // Two hits of matching ids with another between them, of two subjects that the writer does
    // not join and of two records.
    let records = [record(Some(b"LOCN")), shown_of(None), record(None)];
    let apart = |bits: [u32; 3], shown: &[SourceShown], sort, limits: Limits| {
        let ids = [BOTH, OTHER, ACCESSION];
        let hits = [0, 1, 2].map(|at| hit(&[(ids[at], bits[at])]));
        let pq = PlannedQuery {
            ids_shared: true,
            ..plan_of_hits(&hits, sort, limits.0)
        };
        why(pq, shown, sort, limits, &[])
    };
    refused_as(apart([90, 10, 50], &unjoined, BY_BITS, all), SORT_JOINS);
    let one_line = (1, 0, PairwiseView::Pairwise);
    refused_as(
        apart([90, 10, 50], &unjoined, BY_BITS, one_line),
        SORT_JOINS,
    );
    let two_shown = (0, 2, PairwiseView::Pairwise);
    refused_as(
        apart([90, 10, 50], &unjoined, BY_BITS, two_shown),
        SORT_JOINS,
    );
    assert_eq!(apart([90, 10, 50], &unjoined, BY_BITS, no_table), None);
    assert_eq!(apart([90, 95, 50], &unjoined, BY_BITS, one_line), None);
    assert_eq!(apart([90, 10, 50], &records, BY_BITS, all), None);
    assert_eq!(apart([90, 50, 10], &unjoined, BY_BITS, all), None);
    assert_eq!(apart([90, 10, 50], &unjoined, unsorted, all), None);

    // The same of one Bioseq, whose hits the plan joins (`hits_after_sort`); not two that follow
    // each other before the sort too, which the writer would join before it sorts.
    let of_one_bioseq = |ids: [&'static str; 3], bits: [u32; 3], sort| {
        let hits = [0, 1, 2].map(|at| hit(&[(ids[at], bits[at])]));
        let mut pq = PlannedQuery {
            ids_shared: true,
            hits_by_runs: true,
            ..plan_of_hits(&hits, sort, ALL)
        };
        pq.sorted_into = hits_after_sort(&pq, (sort, false));
        let into = pq.sorted_into.clone();
        (into, why(pq, &records, sort, all, &[]))
    };
    let ids = [BOTH, OTHER, ACCESSION];
    let joined = (vec![0, 1, 0], None);
    assert_eq!(of_one_bioseq(ids, [90, 10, 50], BY_BITS), joined);
    assert_eq!(of_one_bioseq(ids, [90, 60, 50], BY_BITS), (vec![], None));
    assert_eq!(of_one_bioseq(ids, [90, 10, 50], unsorted), (vec![], None));
    let (into, refusal) = of_one_bioseq([BOTH, ACCESSION, OTHER], [90, 50, 10], BY_BITS);
    assert_eq!(into, Vec::<u32>::new());
    refused_as(refusal, SORT_JOINS);
}

/// `first_runs`, `HitReads` and `sorted_read_hits` under a sort: a hit has the name of the Bioseq
/// of its first Seq-align after the sort, and two hits whose ids match there count as one.
#[test]
fn sorted_hits_are_named_and_counted_as_the_report_shows_them() {
    let one = |id: &'static str, bits| align_of((id, bits), "", "");
    const BOTH: &str = "genbank { name \"LOCN\", accession \"XY000002\", version 1 }";
    const ACCESSION: &str = "genbank { accession \"XY000002\", version 1 }";
    const OTHER: &str = "local str \"other\"";
    let sort = ReportSort {
        hits: Some(1),
        hsps: Some(1),
    };
    let display = |count| (count, PairwiseView::Pairwise, false);

    // A hit of two Bioseqs, the second one's Seq-align the better.
    let hits = [
        vec![one(OTHER, 50)],
        vec![one(BOTH, 10), one(ACCESSION, 90)],
    ];
    let mut pq = plan_of_hits(&hits, sort, 500);
    pq.runs.push(2);
    pq.run_ids.push(pq.run_ids[0]);
    pq.joined_aligns.push((2, 0));
    assert_eq!(first_runs(&pq, (sort, false, 500)), [2, 0]);
    assert_eq!(first_runs(&pq, (sort, false, 1)), [2]);
    let unsorted = (ReportSort::default(), false, 500);
    assert_eq!(first_runs(&pq, unsorted), [0, 1]);
    let reads = HitReads::of(&pq, (sort, false, 1), display(1));
    assert_eq!((reads.shown, reads.loaded), (vec![2], vec![1]));
    let reads = HitReads::of(&pq, unsorted, display(2));
    assert_eq!((reads.shown, reads.loaded), (vec![0, 1], vec![2]));

    // Two hits of matching ids that the sort puts before the one between them.
    let hits = [
        vec![one(BOTH, 90)],
        vec![one(OTHER, 10)],
        vec![one(ACCESSION, 50)],
    ];
    let pq = PlannedQuery {
        ids_shared: true,
        ..plan_of_hits(&hits, sort, 500)
    };
    assert_eq!(first_runs(&pq, (sort, false, 2)), [0, 1]);
    assert_eq!(shown_aligns(&pq, (sort, false, 1)), [0, 2]);
    let reads = HitReads::of(&pq, (sort, false, 1), display(1));
    assert_eq!((reads.shown, reads.loaded), (vec![0], vec![2]));
    let read = |count| {
        sorted_read_hits(pq.aligns.iter().copied(), sort, false, count).map(|(read, _)| read)
    };
    assert_eq!(read(1), Some(vec![true, false, true]));
    assert_eq!(read(2), Some(vec![true; 3]));
}

/// `shown_lines` under a sort: the shown hits are those after it, and the merged view under
/// `-html` reads the lines of a shown hit whose row has a local id.
#[test]
fn a_shown_subject_s_lines_are_read_after_the_sort_and_by_the_rows_of_the_merged_view() {
    const S: &str = "local str \"s\"";
    const T: &str = "local str \"t\"";
    let not = LinesRead::default();
    let described = LinesRead {
        described: true,
        ..not
    };
    let (row, heading) = (
        LinesRead {
            merged: true,
            ..not
        },
        LinesRead {
            heading: true,
            ..not
        },
    );
    let merged = ReportFormat::from_number(3)
        .and_then(PairwiseView::of)
        .expect("outfmt 3's view");
    let unsorted = ReportSort::default();
    let plain = |subject: &str, bits: u32| vec![align_of((subject, bits), "", "")];
    // A local id, a GI, a local id with the best score.
    let hits = [plain(S, 10), plain("gi 5", 20), plain(T, 90)];
    let lines = |sort: ReportSort, (descriptions, alignments), (view, html)| {
        shown_lines(
            &[plan_of_hits(&hits, sort, descriptions)],
            hits.len(),
            ((sort, false, descriptions), (alignments, view, html)),
            false,
        )
        .0
    };
    let table = |sort| lines(sort, (1, 0), (merged, false));
    assert_eq!(table(unsorted), [described, not, not]);
    assert_eq!(table(BY_TOTAL_SCORE), [not, not, described]);
    let rows = |sort, view| lines(sort, (0, 2), view);
    assert_eq!(rows(unsorted, (merged, true)), [row, not, not]);
    assert_eq!(rows(BY_TOTAL_SCORE, (merged, true)), [not, not, row]);
    assert_eq!(rows(unsorted, (merged, false)), [not, not, not]);
    assert_eq!(
        rows(unsorted, (PairwiseView::Pairwise, true)),
        [heading, heading, not]
    );
}

/// `reads_lines` is true for each report of which `shown_lines` gives a read of some source, and
/// false for the merged view whose description table does not run, without `-html` or where no row
/// has a local id, with a sort and without one. It asks for the lines only where they decide: not
/// where a subject is a database sequence.
#[test]
fn a_report_reads_lines_where_a_part_of_it_reads_a_subject_s() {
    const GENBANK: &str = "genbank { accession \"A00001\", version 1 }";
    let merged = ReportFormat::from_number(3)
        .and_then(PairwiseView::of)
        .expect("outfmt 3's view");
    let hits_of = |[first, second]: [&str; 2]| {
        [
            vec![align_of((first, 10), "", "")],
            vec![align_of((second, 90), "", "")],
        ]
    };
    let local = hits_of(["local str \"s\"", "local str \"t\""]);
    let genbank = hits_of([GENBANK, "genbank { accession \"A00002\", version 1 }"]);
    let mixed = hits_of([GENBANK, "local str \"t\""]);
    let bioseqs = [SubjectSource::Bioseq(0), SubjectSource::Bioseq(1)];
    let database = [
        SubjectSource::Bioseq(0),
        SubjectSource::Database {
            oid: 0,
            ordinal: 0,
            header: ReportedHeader::Parsed(kcd8_gi_subject()),
        },
    ];
    for sort in [ReportSort::default(), BY_TOTAL_SCORE] {
        // `asks`: whether the lines of request Bioseqs decide.
        for (hits, descriptions, view, html, asks, expected) in [
            (&local, 0, PairwiseView::Pairwise, false, false, true),
            (&local, 0, PairwiseView::Pairwise, true, false, true),
            (&local, 0, merged, true, true, true),
            (&local, 1, merged, false, false, true),
            (&local, 0, merged, false, false, false),
            (&genbank, 0, merged, true, true, false),
            (&genbank, 1, merged, true, false, true),
            (&mixed, 0, merged, true, true, true),
        ] {
            // Only the second query has a table, where `descriptions` is not 0.
            let planned = [
                plan_of_hits(hits, sort, 0),
                plan_of_hits(hits, sort, descriptions),
            ];
            let display = (2, view, html);
            let row = format!("{descriptions} {html} {} {asks} {expected}", sort.sorts());
            let loaded = reads_lines(&planned, &database, display, || unreachable!("{row}"));
            assert_eq!(loaded, asks || expected, "{row}");
            for every_hit in [false, true] {
                let table = (sort, false, descriptions);
                let (lines, _) = shown_lines(&planned, hits.len(), (table, display), every_hit);
                let reads = reads_lines(&planned, &bioseqs, display, || {
                    assert!(asks, "{row}");
                    &lines
                });
                assert_eq!(reads, expected, "{row}");
                let read = lines.iter().any(|read| *read != LinesRead::default());
                assert_eq!(read, expected, "{row} {every_hit}");
            }
        }
    }
}

/// The models that `shown_lines` gives with the lines, which `note_shown_subjects_read` takes by
/// query: a query without a hit has none and leaves the next query its own.
#[test]
fn the_models_of_the_shown_lines_are_by_query() {
    let (table, display) = (
        (ReportSort::default(), false, 1),
        (1, PairwiseView::Pairwise, false),
    );
    let hit = |subject: &str| vec![align_of((subject, 10), "", "")];
    let one = [hit("local str \"s\"")];
    let two = [hit("local str \"s\""), hit("local str \"t\"")];
    let planned = [
        plan_of_hits(&[], ReportSort::default(), 1),
        plan_of_hits(&one, ReportSort::default(), 0),
        plan_of_hits(&two, ReportSort::default(), 2),
    ];
    let (_, made) = shown_lines(&planned, 2, (table, display), false);
    // The runs of the description table and the Seq-aligns of the shown hits, one of each hit here.
    let parts: Vec<Option<(Vec<usize>, Vec<usize>)>> = made
        .into_iter()
        .map(|reads| reads.map(|reads| (reads.described, reads.aligned)))
        .collect();
    assert_eq!(
        parts,
        [None, Some((vec![], vec![0])), Some((vec![0, 1], vec![0]))]
    );
}

/// The own definition lines `A00001.1` and `A00002.1` of the Bioseq `A00001.1` of subject index
/// `at`, as outfmt 0 without `-html` shows them.
fn own_lines_of_two(at: usize) -> OwnLines {
    use crate::report::defline::{generate_defline, BioseqTitles};
    let line = |id: &str| crate::seqid::BlastDefline {
        ids: vec![accession_id(id)],
        ..Default::default()
    };
    let set = crate::seqid::DeflineSet::from(vec![line("A00001"), line("A00002")]);
    let titles = BioseqTitles::new(
        generate_defline(b"a", false, false),
        generate_defline(b"a", false, true),
    );
    let shown = ShownIds {
        links: None,
        show_gis: false,
    };
    OwnLines::new(at, set, line("A00001"), (b"a", &titles), true, shown)
}

/// `plan_hit_lists` of a Bioseq with definition lines of its own (`A00001.1` and `A00002.1`; the
/// Bioseq is `A00001.1`): each heading and description line that the report prints is asked, by
/// the list or the id of the Seq-align that it reads, and no other.
#[test]
fn a_bioseq_s_own_lines_are_asked_of_the_parts_that_print_them() {
    const FIRST: &str = "genbank { accession \"A00001\", version 1 }";
    const SECOND: &str = "genbank { accession \"A00002\", version 1 }";
    const NUMBERED: &str = ", { id str \"seq_hspnum\", value int 1 }";
    let sources: Vec<SubjectSource> = (0..2).map(SubjectSource::Bioseq).collect();
    let shown = [two_line_source().1, two_line_source().1];
    let own = [own_lines_of_two(0), own_lines_of_two(1)];
    let refused = |pq: PlannedQuery<'_>,
                   sort: ReportSort,
                   alignments: usize,
                   view: PairwiseView,
                   every_hit: bool,
                   unread: &[usize]| {
        let descriptions = if pq.sorted_table { 1 } else { pq.table_rows };
        let planned = [pq];
        let plan = || {
            let planned = plan_hit_lists(
                &planned,
                (&sources, &shown, &own),
                ((sort, false, descriptions), (alignments, view, false), &[]),
                every_hit,
                &[(0, unread.to_vec())],
                &|_, _| Ok(()),
            );
            planned.err().map(|error| format!("{error:#}"))
        };
        let error = plan();
        // Seq-aligns whose scores say that none has a list are asked for none, with the same end.
        let unlisted =
            |align: &ReadAlign<'_>| align.scores().is_ok_and(|scores| !scores.listed.may());
        let ext_alone = |align: &ReadAlign<'_>| {
            let scores = align.scores();
            scores.is_ok_and(|scores| scores.listed != Listed::Scores)
        };
        // Where every score reads and none names a GI, the lists of the `ext`s give the same end.
        if planned[0].aligns.iter().all(ext_alone) {
            planned[0].lists_in_scores.store(false, Ordering::Relaxed);
            assert_eq!(plan(), error);
        }
        if planned[0].aligns.iter().all(unlisted) {
            planned[0].may_list.store(false, Ordering::Relaxed);
            assert_eq!(plan(), error);
        }
        if let Some(text) = &error {
            assert!(text.contains(UNREAD_DEFLINES), "{text}");
        }
        error.is_some()
    };
    let pairwise = PairwiseView::Pairwise;
    let merged = ReportFormat::from_number(3)
        .and_then(PairwiseView::of)
        .expect("outfmt 3's view");
    let unsorted = ReportSort::default();
    let align = |subject: &str, bits, list: &str| align_of((subject, bits), NUMBERED, list);

    // The heading of both lines, unless its list keeps the Bioseq's alone; the description line
    // of the Seq-align id or of the list.
    let headed = |aligns: Vec<_>, unread: &[usize]| {
        let hits = [aligns];
        refused(
            plan_of_hits(&hits, unsorted, 0),
            unsorted,
            1,
            pairwise,
            false,
            unread,
        )
    };
    let described = |aligns: Vec<_>, sort| {
        let hits = [aligns];
        refused(plan_of_hits(&hits, sort, 1), sort, 0, pairwise, false, &[])
    };
    assert!(headed(vec![align(FIRST, 10, "")], &[]));
    assert!(!headed(vec![align(FIRST, 10, "A00001.1")], &[]));
    assert!(headed(vec![align(FIRST, 10, "A00002.1")], &[]));
    // A later Seq-align heads only where the display of the first ends.
    let later = || vec![align(FIRST, 10, "A00001.1"), align(FIRST, 10, "")];
    assert!(!headed(later(), &[]) && headed(later(), &[0]));
    // A query that skips each of its alignments heads no hit.
    assert!(!headed(later(), &[0, 1]));
    assert!(!described(vec![align(FIRST, 10, "")], unsorted));
    assert!(described(vec![align(SECOND, 10, "")], unsorted));
    assert!(!described(vec![align(SECOND, 10, "A00001.1")], unsorted));
    assert!(described(vec![align(FIRST, 10, "A00002.1")], unsorted));
    // A list that the table does not read (no `hspNum`).
    let unnumbered = align_of((FIRST, 10), "", "A00002.1");
    assert!(!described(vec![unnumbered], unsorted));

    // Only the hits that are shown: of two, the second has another line, and the best score.
    let hits = [vec![align(FIRST, 10, "")], vec![align(SECOND, 90, "")]];
    let table = |sort, every_hit| {
        let pq = plan_of_hits(&hits, sort, 1);
        refused(pq, sort, 0, merged, every_hit, &[])
    };
    assert!(!table(unsorted, false) && table(BY_TOTAL_SCORE, false) && table(unsorted, true));
    // A PSI-BLAST report without alignments has no heading.
    let psi = |alignments| {
        let hits = [vec![align(FIRST, 10, "")]];
        refused(
            plan_of_hits(&hits, unsorted, 1),
            unsorted,
            alignments,
            pairwise,
            true,
            &[],
        )
    };
    assert!(!psi(0) && psi(1));

    // A hit of two joined Bioseqs: the first one's description line is asked where the second one's
    // Seq-align heads the hit.
    let joined = |described_by: &str| {
        let hits = [vec![
            align(described_by, 10, ""),
            align(FIRST, 10, "A00001.1"),
        ]];
        let pq = plan_of_hits(&hits, unsorted, 1);
        let pq = PlannedQuery {
            runs: vec![0, 1],
            joined_aligns: vec![(1, 0)],
            ..pq
        };
        refused(pq, unsorted, 1, pairwise, false, &[0])
    };
    assert!(joined(SECOND) && !joined(FIRST));
}

/// A database sequence of the lines `A00001.1 a` and `A00002.1 b`, as a source and as shown.
fn two_line_source() -> (SubjectSource, SourceShown) {
    let line = |id: &str, title: &str| crate::seqid::BlastDefline {
        title: Some(title.as_bytes().to_vec()),
        ids: vec![accession_id(id)],
        ..Default::default()
    };
    let subject = Arc::new(
        ParsedSubject::new(crate::seqid::DeflineSet {
            deflines: vec![line("A00001", "a"), line("A00002", "b")],
            utf8: false,
        })
        .unwrap(),
    );
    let shown = SourceShown {
        title: Arc::from(&b""[..]),
        parsed: Some(Arc::clone(&subject)),
        source: SourceTaxname::default(),
        length: 10,
        oid: None,
    };
    let source = SubjectSource::Database {
        oid: 0,
        ordinal: 0,
        header: ReportedHeader::Parsed(subject),
    };
    (source, shown)
}

/// `refuse_ordinal_lists`: a list of a database sequence without parsed Seq-ids is refused where
/// outfmt 0's heading reads it and it does not name the one line, by its ordinal id or by the GI
/// 0 that the line has, and where a string of either list throws.
#[test]
fn a_list_of_an_ordinal_sequence_is_refused_only_where_it_changes_the_report() {
    use std::borrow::Cow;
    let oid = crate::seqdb::Oid::of_unrestricted(0);
    let list = |text: &'static str| vec![Cow::Borrowed(text.as_bytes())];
    let why = |heading: &[Cow<'_, [u8]>], description: &[Cow<'_, [u8]>]| {
        refuse_ordinal_lists(oid, heading, description)
            .err()
            .map(|error| error.to_string())
    };
    let other = list("seqid:AB000002.1");
    for named in ["seqid:0", "gi:0"].map(list) {
        assert_eq!(why(&named, &named), None);
        assert_eq!(why(&named, &other), None);
    }
    assert_eq!(why(&[], &other), None);
    assert!(why(&other, &[]).is_some_and(|text| text.contains(LISTED_ORDINAL)));
    let throws = list("gi:abc");
    assert!(why(&throws, &[]).is_some_and(|text| text.contains(LIST_THROWS)));
    assert!(why(&[], &throws).is_some_and(|text| text.contains(LIST_THROWS)));
}

fn accession_id(accession: &str) -> ParsedSeqId {
    ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
        accession: Some(accession.as_bytes().to_vec()),
        version: Some(1),
        ..Default::default()
    })
}

/// The heading and the description line's id of each hit of the queries `queries` (one hit of
/// the one database sequence each, by its Seq-aligns) in `view`, with the HSPs `unread` of the
/// first query whose display ends before the heading.
fn listed_headings(
    queries: &[Vec<crate::report::serial::asn_types::Value>],
    view: PairwiseView,
    unread: &[usize],
) -> Result<Vec<(String, String)>> {
    use crate::report::serial::asn_types::table::named;
    use crate::report::serial::asn_types::view::V;
    use crate::report::serial::seqalign_read::read_set;
    let (source, shown) = two_line_source();
    let shown = [shown];
    let planned: Vec<PlannedQuery<'_>> = queries
        .iter()
        .map(|aligns| {
            let set: Vec<V<'_>> = aligns
                .iter()
                .map(|align| V::new(named::SEQ_ALIGN, align))
                .collect();
            PlannedQuery {
                aligns: read_set(&set, false),
                table_rows: 500,
                ..plan_of(vec![0; aligns.len()], vec![0], 1, Vec::new())
            }
        })
        .collect();
    plan_hit_lists(
        &planned,
        (&[source], &shown, &Vec::new()),
        ((ReportSort::default(), false, 500), (250, view, false), &[]),
        false,
        &[(0, unread.to_vec())],
        &|_, _| Ok(()),
    )?;
    Ok(planned
        .iter()
        .map(|pq| {
            let subject = pq.subjects_parsed(&shown).next().unwrap().unwrap();
            let heading = subject.heading(true, false, None).unwrap().unwrap();
            let mut id = Vec::new();
            let (display, _) = subject.description_ids().unwrap();
            crate::seqid::label::content(display, true, &mut id);
            // The title is that of the same line (`a` of A00001, `b` of A00002).
            let title = subject.description(false).1.text;
            assert_eq!(title, if id == b"A00001.1" { b"a" } else { b"b" });
            (
                String::from_utf8(heading).unwrap(),
                String::from_utf8(id).unwrap(),
            )
        })
        .collect())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1961-1974
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1003-1012
/// `plan_hit_lists` (R-D74r8 O1, M2): a hit's heading takes the list of the Seq-align that it
/// heads, so one database sequence shows other lines in two queries; a later HSP's list counts
/// only where the first one's display ends before the heading; the description line takes a list
/// only where the scores give an `hspNum` other than 0; the merged view reads no heading.
#[test]
fn a_hits_lines_are_those_of_its_seq_aligns_list() {
    const BOTH: &str = ">A00001.1 a\n A00002.1 b\n";
    const SECOND: &str = ">A00002.1 b\n";
    let hsp_num = |n: i64| format!(", {{ id str \"seq_hspnum\", value int {n} }}");
    let pairwise = |queries: &[Vec<_>], unread: &[usize]| {
        listed_headings(queries, PairwiseView::Pairwise, unread).unwrap()
    };
    let view = PairwiseView::QueryAnchored {
        identity: true,
        anchored: true,
    };
    let row = |heading: &str, id: &str| (heading.to_owned(), id.to_owned());
    // Without a list the description line shows the Seq-align id's line.
    let first = "A00001.1";
    let two = [
        vec![listed_align("", "")],
        vec![listed_align("", "A00002.1"), listed_align("", "")],
    ];
    assert_eq!(pairwise(&two, &[]), [row(BOTH, first), row(SECOND, first)]);
    let later = [vec![listed_align("", ""), listed_align("", "A00002.1")]];
    assert_eq!(pairwise(&later, &[]), [row(BOTH, first)]);
    assert_eq!(pairwise(&later, &[0]), [row(SECOND, first)]);
    for (n, id) in [(0, first), (1, "A00002.1")] {
        let hit = [vec![listed_align(&hsp_num(n), "A00002.1")]];
        assert_eq!(pairwise(&hit, &[]), [row(SECOND, id)], "{n}");
        let merged = listed_headings(&hit, view, &[]).unwrap();
        assert_eq!(merged[0].1, id, "{n}");
    }
    // A list that names no line: no heading, the last line described.
    let none = [vec![listed_align(&hsp_num(1), "A00009.1")]];
    assert_eq!(pairwise(&none, &[]), [row("", "A00002.1")]);
    let differ = [vec![
        listed_align(&hsp_num(1), "A00002.1"),
        listed_align("", "A00001.1"),
    ]];
    let refusal = listed_headings(&differ, PairwiseView::Pairwise, &[0]).unwrap_err();
    assert!(format!("{refusal:#}").contains("different use_this_seqid lists"));
}
