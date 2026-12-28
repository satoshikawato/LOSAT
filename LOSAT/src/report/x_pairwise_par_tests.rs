use super::*;
use crate::common::Hit;
use std::io::Write;

fn hit(q_idx: u32, s_idx: u32, length: usize) -> PairwiseHit {
    PairwiseHit::from(Hit {
        identity: 100.0,
        length,
        mismatch: 0,
        gapopen: 0,
        q_start: 1,
        q_end: length,
        s_start: 1,
        s_end: length,
        e_value: 1e-10,
        bit_score: 50.0,
        num_ident: length,
        query_frame: 1,
        query_length: 0,
        q_idx,
        s_idx,
        raw_score: 25,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: None,
        num_positives: length,
    })
}

/// Marks every part: a query's head and footer, each subject's heading once (with its first
/// HSP) and each HSP; fails at the HSP of length `fail_at` after writing part of it.
struct Marks {
    num_alignments: usize,
    fail_at: Option<usize>,
    /// The subjects `(previous, s_idx)` whose hits are shown as one (`joins`).
    joined: Option<(u32, u32)>,
    /// The alignments are one section (`merges_alignments`, the query-anchored reports).
    merged: bool,
    /// NCBI flushes the stream after each query's footer (`endl`).
    flushes: bool,
}

impl QuerySections for Marks {
    fn num_alignments(&self) -> usize {
        self.num_alignments
    }

    fn line_length(&self) -> usize {
        crate::report::pairwise::DEFAULT_LINE_LENGTH
    }

    fn joins(&self, previous: u32, s_idx: u32) -> bool {
        self.joined == Some((previous, s_idx))
    }

    fn sort(&self) -> (crate::report::hit_sort::ReportSort, bool) {
        (crate::report::hit_sort::ReportSort::default(), false)
    }

    fn head<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: Option<&QueryGroup<'_>>,
        place: ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let subjects = group.map_or(0, |group| group.subject_order.len());
        writeln!(writer, "head {q_idx} subjects {subjects}")?;
        // One line per subject, each loaded and its title read twice before it (as a
        // description line).
        for &s_idx in group.map_or(&[][..], |group| group.subject_order.as_slice()) {
            place.load(s_idx, writer)?;
            if place.takes_titles() {
                place.at(ReportPlace::Titles(s_idx, 2), writer)?;
            }
            writeln!(writer, "line {s_idx}")?;
        }
        Ok(())
    }

    fn subject<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        _probe: Option<&mut FormatProbe<'_>>,
        group: &QueryGroup<'_>,
        s_idx: u32,
        part: std::ops::Range<usize>,
        place: ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        // The heading reads the title once (as `x_PrintDefLine`).
        if part.start == 0 {
            if place.takes_titles() {
                place.at(ReportPlace::Titles(s_idx, 1), writer)?;
            }
            writeln!(writer, "subject {s_idx}")?;
        }
        for hsp in part {
            let length = group.subject_hits[&s_idx][hsp].hit.length;
            write!(writer, "  hsp {s_idx}.{hsp} length {length}")?;
            if self.fail_at == Some(length) {
                return Err(io::Error::new(io::ErrorKind::InvalidData, "marked"));
            }
            writeln!(writer)?;
        }
        Ok(())
    }

    fn view(&self) -> crate::report::pairwise::PairwiseView {
        if self.merged {
            crate::report::pairwise::PairwiseView::QueryAnchored {
                identity: true,
                anchored: true,
            }
        } else {
            crate::report::pairwise::PairwiseView::Pairwise
        }
    }

    fn alignments<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: &QueryGroup<'_>,
    ) -> io::Result<()> {
        writeln!(writer, "section {q_idx}")?;
        for &s_idx in group.aligned(self.num_alignments) {
            for hit in &group.subject_hits[&s_idx] {
                writeln!(writer, "  row {s_idx} length {}", hit.hit.length)?;
            }
        }
        Ok(())
    }

    fn foot<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
    ) -> io::Result<()> {
        writeln!(writer, "foot {q_idx}")?;
        if self.flushes {
            writer.ncbi_flush()?;
        }
        Ok(())
    }
}

/// Query 0: subjects 5 (3 HSPs), 2 (1), 7 (4); query 1: no hits; query 2: subject 1 (6 HSPs),
/// subject 5 (2). Lengths 10-410 (estimates 440-2040 bytes).
fn report_hits() -> Vec<PairwiseHit> {
    let mut hits = Vec::new();
    let mut length = 10;
    for (q_idx, s_idx, count) in [(0, 5, 3), (0, 2, 1), (0, 7, 4), (2, 1, 6), (2, 5, 2)] {
        for _ in 0..count {
            hits.push(hit(q_idx, s_idx, length));
            length += 25;
        }
    }
    hits
}

fn by_query(hits: &[PairwiseHit]) -> Vec<Vec<(HspIndex, &PairwiseHit)>> {
    let mut by_query = vec![Vec::new(); 3];
    for (index, hit) in hits.iter().enumerate() {
        by_query[hit.hit.q_idx as usize].push((index, hit));
    }
    by_query
}

fn titles() -> Vec<Arc<[u8]>> {
    (0..8)
        .map(|s| Arc::from(format!("s{s}").as_bytes()))
        .collect()
}

// A piece marked for its texts or its `-html` posts alone (`marks` without `titles`) marks no read
// of a definition line, so that a report whose reads post nothing makes no call for them
// (`ReportHooks`; review 5 of line RG-KB item 9b-2, R5b-N1); with `titles` it marks them.
#[test]
fn a_piece_marks_the_title_reads_only_where_they_post() {
    let hits = report_hits();
    let by_query = by_query(&hits);
    let titles = titles();
    let marks = Marks {
        num_alignments: 10,
        fail_at: None,
        joined: None,
        merged: false,
        flushes: false,
    };
    let groups: Vec<_> = by_query
        .iter()
        .map(|query_hits| QueryGroup::new(query_hits, &titles, |_, _| false))
        .collect();
    let title_places = |titled: bool| {
        pieces(&marks, 0, &groups, usize::MAX)
            .into_iter()
            .map(|piece| format_piece(&marks, groups[piece.query].as_ref(), piece, (true, titled)))
            .flat_map(|formatted| formatted.places)
            .filter(|(_, place)| matches!(place, ReportPlace::Titles(..)))
            .count()
    };
    assert_eq!(title_places(false), 0);
    assert!(title_places(true) > 0);
}

#[test]
fn pieces_of_any_size_concatenate_to_the_serial_report() {
    let hits = report_hits();
    let by_query = by_query(&hits);
    let titles = titles();
    for num_alignments in [0, 1, 2, 10] {
        let marks = Marks {
            num_alignments,
            fail_at: None,
            joined: None,
            merged: false,
            flushes: false,
        };
        let mut serial = Vec::new();
        write_serial(&mut serial, &marks, 0, &by_query, &titles, None, None).unwrap();
        let groups: Vec<_> = by_query
            .iter()
            .map(|query_hits| QueryGroup::new(query_hits, &titles, |_, _| false))
            .collect();
        for piece_bytes in [1, 500, 900, 2_000, 5_000, usize::MAX] {
            let planned = pieces(&marks, 0, &groups, piece_bytes);
            let mut joined = Vec::new();
            for &piece in &planned {
                let formatted =
                    format_piece(&marks, groups[piece.query].as_ref(), piece, (false, false));
                formatted.result.unwrap();
                assert!(formatted.places.is_empty());
                joined.extend_from_slice(&formatted.buffer.bytes);
            }
            assert_eq!(
                String::from_utf8(joined).unwrap(),
                String::from_utf8(serial.clone()).unwrap(),
                "num_alignments {num_alignments}, piece_bytes {piece_bytes}"
            );
            let aligned_hsps: usize = groups
                .iter()
                .flatten()
                .map(|group| {
                    group
                        .aligned(num_alignments)
                        .iter()
                        .map(|s_idx| group.subject_hits[s_idx].len())
                        .sum::<usize>()
                })
                .sum();
            let alignment_pieces = planned
                .iter()
                .filter(|piece| matches!(piece.part, Part::Alignments(..)))
                .count();
            if piece_bytes == 1 {
                // Every HSP its own piece, a subject's HSPs in several.
                assert_eq!(alignment_pieces, aligned_hsps);
            }
            if piece_bytes == usize::MAX {
                // One piece per query with aligned subjects.
                assert!(alignment_pieces <= 2);
            }
            // Three heads, two footers.
            assert_eq!(planned.len() - alignment_pieces, 5);
        }
    }
}

#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn the_parallel_writer_writes_the_serial_report_in_any_chunks() {
    let hits = report_hits();
    let by_query = by_query(&hits);
    let titles = titles();
    // Also with subject 2 shown in the hit of subject 5 before it (line DBID N3).
    for joined in [None, Some((5, 2))] {
        let marks = Marks {
            num_alignments: 10,
            fail_at: None,
            joined,
            merged: false,
            flushes: false,
        };
        let mut serial = Vec::new();
        write_serial(&mut serial, &marks, 0, &by_query, &titles, None, None).unwrap();
        let heads = String::from_utf8(serial.clone()).unwrap();
        let expected_head = if joined.is_some() {
            "head 0 subjects 2"
        } else {
            "head 0 subjects 3"
        };
        assert!(heads.contains(expected_head), "{heads}");
        parallel_reports_equal(&marks, &by_query, &titles, &serial);
    }
}

/// The parallel writer's reports of `marks` in several chunks and pieces are `serial`.
/// One log of the report and the warnings' texts in the order written.
#[derive(Clone, Default)]
struct Log(Arc<std::sync::Mutex<Vec<u8>>>);

impl ReportWrite for Log {}

impl Write for Log {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0.lock().unwrap().extend_from_slice(bytes);
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn the_texts_of_the_reads_come_where_the_serial_writer_reads_the_subjects() {
    let hits = report_hits();
    let by_query = by_query(&hits);
    let titles = titles();
    let marks = Marks {
        num_alignments: 10,
        fail_at: None,
        joined: None,
        merged: false,
        flushes: false,
    };
    // Query 0 shows subjects 5, 2 and 7, query 2 subjects 1 and 5; subject 6's text is not
    // placed (no line reads it) and comes after query 2's report.
    let reads: Vec<crate::report::query_warnings::QueryReads> = vec![
        vec![
            crate::report::query_warnings::SubjectRead::of_text(2, b"T2\n"),
            crate::report::query_warnings::SubjectRead::of_text(7, b"T7\n"),
        ],
        Vec::new(),
        vec![
            crate::report::query_warnings::SubjectRead::of_text(5, b"T5\n"),
            crate::report::query_warnings::SubjectRead::of_text(6, b"T6\n"),
        ],
    ];
    let before: Vec<crate::report::diag_log::Posts> = [b"W0\n", b"W1\n", b"W2\n"]
        .map(|lines| crate::report::diag_log::Posts::of_lines(lines.to_vec()))
        .into();
    let run = |parallel: Option<(usize, usize)>| -> String {
        let log = Log::default();
        let (mut report, mut sink) = (log.clone(), log.clone());
        let mut warnings =
            QueryWarnings::of_posts(&before, None, &mut sink).with_subject_reads(&reads);
        match parallel {
            None => write_serial(
                &mut report,
                &marks,
                0,
                &by_query,
                &titles,
                None,
                Some(&mut warnings),
            )
            .unwrap(),
            Some((budget, piece_bytes)) => {
                // The warnings' sink need not be `Send` (BLASTX's diagnostics are not).
                crate::utils::threading::x_with_search_pool_local(4, "test", |pool| {
                    write_parallel_with(
                        &mut report,
                        &marks,
                        0,
                        &by_query,
                        &titles,
                        Some(&mut warnings),
                        pool,
                        budget,
                        piece_bytes,
                    )?;
                    Ok(())
                })
                .unwrap();
            }
        }
        warnings.after_last_query(3, &mut report).unwrap();
        drop(warnings);
        let text = log.0.lock().unwrap().clone();
        String::from_utf8(text).unwrap()
    };
    let serial = run(None);
    assert!(
        serial.starts_with("W0\nhead 0 subjects 3\nline 5\nT2\nline 2\nT7\nline 7\n"),
        "{serial}"
    );
    assert!(
        serial.contains("W2\nhead 2 subjects 2\nline 1\nT5\nline 5\n"),
        "{serial}"
    );
    assert!(serial.ends_with("T6\n"), "{serial}");
    for chunks in [(1, 1), (1_000, 500), (usize::MAX, 2_000)] {
        assert_eq!(run(Some(chunks)), serial, "{chunks:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:396-397
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2296-2303
// The posts of the formatter's reads of a title come where the serial writer reads it (each
// description line twice, each heading once), in pieces of any size.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn the_posts_of_the_title_reads_come_where_the_serial_writer_reads_the_titles() {
    let hits = report_hits();
    let by_query = by_query(&hits);
    let titles = titles();
    let marks = Marks {
        num_alignments: 10,
        fail_at: None,
        joined: None,
        merged: false,
        flushes: false,
    };
    let mut decodes = crate::report::query_warnings::TitleDecodes::default();
    let ((p5, d5), (p7, d7)) = (title_posts(&["D5"]), title_posts(&["D7a", "D7b"]));
    decodes.insert(5, p5);
    decodes.insert(7, p7);
    let before: Vec<crate::report::diag_log::Posts> = [b"W0\n", b"W1\n", b"W2\n"]
        .map(|lines| crate::report::diag_log::Posts::of_lines(lines.to_vec()))
        .into();
    let run = |parallel: Option<(usize, usize)>| -> String {
        let log = Log::default();
        let (mut report, mut sink) = (log.clone(), log.clone());
        let mut warnings =
            QueryWarnings::of_posts(&before, None, &mut sink).with_title_decodes(Some(&decodes));
        match parallel {
            None => write_serial(
                &mut report,
                &marks,
                0,
                &by_query,
                &titles,
                None,
                Some(&mut warnings),
            )
            .unwrap(),
            Some((budget, piece_bytes)) => {
                crate::utils::threading::x_with_search_pool_local(4, "test", |pool| {
                    write_parallel_with(
                        &mut report,
                        &marks,
                        0,
                        &by_query,
                        &titles,
                        Some(&mut warnings),
                        pool,
                        budget,
                        piece_bytes,
                    )?;
                    Ok(())
                })
                .unwrap();
            }
        }
        warnings.after_last_query(3, &mut report).unwrap();
        drop(warnings);
        let text = log.0.lock().unwrap().clone();
        String::from_utf8(text).unwrap()
    };
    let serial = run(None);
    assert!(
        serial.starts_with(&format!(
            "W0\nhead 0 subjects 3\n{d5}{d5}line 5\nline 2\n{d7}{d7}line 7\n"
        )),
        "{serial}"
    );
    assert!(serial.contains(&format!("{d5}subject 5\n")), "{serial}");
    assert!(serial.contains(&format!("{d7}subject 7\n")), "{serial}");
    assert!(
        !serial.contains("D2") && serial.contains("\nsubject 2\n"),
        "{serial}"
    );
    for chunks in [(1, 1), (1_000, 500), (usize::MAX, 2_000)] {
        assert_eq!(run(Some(chunks)), serial, "{chunks:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1998-2003 (cited at
// `write_serial`): the query-anchored reports load every aligned subject before the section.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn a_merged_section_is_one_piece_after_the_reads_of_its_subjects() {
    let hits = report_hits();
    let by_query = by_query(&hits);
    let titles = titles();
    for num_alignments in [0, 2, 10] {
        let marks = Marks {
            num_alignments,
            fail_at: None,
            joined: None,
            merged: true,
            flushes: false,
        };
        let mut serial = Vec::new();
        write_serial(&mut serial, &marks, 0, &by_query, &titles, None, None).unwrap();
        let text = String::from_utf8(serial.clone()).unwrap();
        assert!(!text.contains("subject "), "{text}");
        assert_eq!(text.contains("section 0"), num_alignments > 0, "{text}");
        assert!(text.contains("foot 0") && text.contains("foot 2"), "{text}");
        parallel_reports_equal(&marks, &by_query, &titles, &serial);
    }
}

fn parallel_reports_equal(
    marks: &Marks,
    by_query: &[Vec<(HspIndex, &PairwiseHit)>],
    titles: &[Arc<[u8]>],
    serial: &[u8],
) {
    crate::utils::threading::with_search_pool(4, "test", |pool| {
        for (budget, piece_bytes) in [(1, 1), (1_000, 500), (3_000, 900), (usize::MAX, 2_000)] {
            let mut parallel = Vec::new();
            let (chunks, pieces) = write_parallel_with(
                &mut parallel,
                marks,
                0,
                by_query,
                titles,
                None,
                pool,
                budget,
                piece_bytes,
            )
            .unwrap();
            assert_eq!(
                parallel, serial,
                "budget {budget}, piece_bytes {piece_bytes}"
            );
            if budget == 1 {
                assert_eq!(chunks, pieces);
            }
        }
        Ok(())
    })
    .unwrap();
}

// Line DBID N3: the hits of a subject whose first hit follows a hit of another subject that
// shows them (a copy of one record, `QuerySections::joins`) are the other's, after its own;
// the counts of descriptions and alignments count the two as one, and the subject's own HSPs
// are still told apart (`own_hsps`, the heading).
#[test]
fn a_joined_subject_s_hits_are_those_of_the_subject_before_it() {
    let hits = report_hits();
    let by_query = by_query(&hits);
    let titles = titles();
    let group = QueryGroup::new(&by_query[0], &titles, |previous, s_idx| {
        (previous, s_idx) == (5, 2)
    })
    .unwrap();
    assert_eq!(group.subject_order, [5, 7]);
    assert_eq!(group.subject_hit_indices[&5], [0, 1, 2, 3]);
    assert_eq!((group.subject_hits[&5].len(), group.own_hsps(5)), (4, 3));
    assert_eq!(group.aligned(1), [5]);
    assert_eq!(group.described(2), [5, 7]);
    // Only a subject that follows is asked: 7 follows 2, not 5.
    let group = QueryGroup::new(&by_query[0], &titles, |previous, s_idx| {
        (previous, s_idx) == (5, 7)
    })
    .unwrap();
    assert_eq!(group.subject_order, [5, 2, 7]);
    // A chain of three.
    let group = QueryGroup::new(&by_query[0], &titles, |previous, s_idx| {
        matches!((previous, s_idx), (5, 2) | (2, 7))
    })
    .unwrap();
    assert_eq!(group.subject_order, [5]);
    assert_eq!((group.subject_hits[&5].len(), group.own_hsps(5)), (8, 3));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3102-3118
// Line WPUB SORT1: NCBI sorts its hits and flattens them into one Seq-align set, whose table,
// cuts and alignments take a Seq-align whose id `Match`es that of the one before it as the same
// subject's: copies of one record that only `-sorthits` puts next to each other are one hit, with
// one description line and one heading (`sort_group`). The group of the writer, the order of the
// reads (`sorted_reads`) and the model of the reads (`read_order`) join them alike.
#[test]
fn copies_that_the_sort_puts_next_to_each_other_are_one_hit() {
    use super::super::hit_sort::{GivenScores, HspScores, ReportSort};
    // In the order of the rows: subject 3, subject 9 (two HSPs) and 4, a copy of 3.
    let rows: Vec<PairwiseHit> = [(3, 50.0), (9, 90.0), (9, 60.0), (4, 50.0)]
        .iter()
        .map(|&(s_idx, bits)| {
            let mut row = hit(0, s_idx, 100);
            row.hit.bit_score = bits;
            row
        })
        .collect();
    let query_hits: Vec<(HspIndex, &PairwiseHit)> = rows.iter().enumerate().collect();
    let joins = |previous: u32, s_idx: u32| matches!((previous, s_idx), (3, 4) | (4, 3));
    let sorted = |hits: Option<u8>| {
        let sort = ReportSort { hits, hsps: None };
        QueryGroup::sorted(&query_hits, &[], joins, sort, (false, GivenScores::NONE)).unwrap()
    };
    // Without a sort, and where the sort keeps 9 between them (by identity: all are 100%), the
    // copies are two hits.
    for hits in [None, Some(0), Some(3)] {
        assert_eq!(sorted(hits).subject_order, [3, 9, 4], "{hits:?}");
    }
    // By the highest score and by the total score, 9 comes first and the copies right after
    // each other, one hit: by the highest score 3, then 4; by the total score 4, then 3 (NCBI
    // compares totals with `>=`, so its list sort puts the later of two equal hits first). The
    // first shows the other's HSP after its own.
    for (hits, shown, shown_rows) in [(Some(1), 3, [0, 3]), (Some(2), 4, [3, 0])] {
        let group = sorted(hits);
        assert_eq!(group.subject_order, [9, shown], "{hits:?}");
        assert_eq!(group.subject_hit_indices[&shown], shown_rows, "{hits:?}");
        assert_eq!(
            (group.subject_hits[&shown].len(), group.own_hsps(shown)),
            (2, 1)
        );
        assert_eq!(
            (group.described(2), group.aligned(1)),
            (&[9, shown][..], &[9][..])
        );
        let sort = ReportSort { hits, hsps: None };
        let s_idxs: Vec<u32> = rows.iter().map(|row| row.hit.s_idx).collect();
        let scores: Vec<HspScores> = rows.iter().map(HspScores::of).collect();
        let (reads, _) = QueryGroup::sorted_reads(&s_idxs, &scores, joins, sort, false).unwrap();
        assert_eq!(reads, [vec![1, 2], shown_rows.to_vec()], "{hits:?}");
        let reading = crate::report::pairwise::PairwiseReading {
            sort,
            joining_sorts: [None; 2],
            shown: crate::report::db_subject::Shown {
                descriptions: 500,
                alignments: 500,
            },
        };
        let model = QueryGroup::read_order(
            rows.iter().map(|row| (row.hit.s_idx, row)),
            |row| HspScores::of(row),
            |previous, s_idx| shared(joins(previous, s_idx)),
            reading,
            false,
            None,
        );
        let copies = if shown == 3 { [3, 4] } else { [4, 3] };
        assert_eq!(model.hits, [vec![9], copies.to_vec()], "{hits:?}");
        assert_eq!(model, writer_reads(&rows, joins, reading, false, None));
    }
    // The `seq_` scores that an archive gives of the rows (`GivenScores`, by row) are what the
    // sort by identity compares: 9 comes first by them, so the copies are one hit there too.
    let given = GivenScores {
        seq_scores: &[(0, [1e-5, 80.0]), (1, [1e-5, 90.0]), (3, [1e-5, 80.0])],
        row_ranges: &[],
    };
    let sort = ReportSort {
        hits: Some(3),
        hsps: None,
    };
    let group = QueryGroup::sorted(&query_hits, &[], joins, sort, (false, given)).unwrap();
    assert_eq!(group.subject_order.len(), 2);
    assert_eq!(group.subject_order[0], 9);
    assert_eq!(group.subject_hits[&group.subject_order[1]].len(), 2);
}

// Line WPUB SORT (gap (a) of the sort's joins): two subjects whose Seq-align ids match but that
// are not copies of one record, which only `-sorthits` puts next to each other, are one hit in
// NCBI's pairwise reports; LOSAT refuses them (`common::database::refuse_sorted_joined_hits`).
// The check asks `apart` of the own subjects of each two hits that the writer's sort
// (`sort_group`) puts next to each other and does not join, and of no others, and stops at its
// first refusal; it reads nothing where nothing is sorted. Of the pairs, it asks those whose
// first hit is within the hits that show what is joined in them (`JoiningSort::hits`).
// `-sorthsps` (outfmt 0 only) orders the HSPs of each hit, so outfmt 0 and outfmt 1 to 4 of one
// run can ask of other subjects: each sort is checked (`PairwiseReading::sorts`).
#[test]
fn the_check_of_the_sort_asks_each_two_hits_that_it_puts_next_to_each_other() {
    use super::super::hit_sort::{HspScores, ReportSort};
    use super::super::pairwise::JoiningSort;
    // In the order of the rows: subject 3, subject 9 (two HSPs) and 4, whose Seq-align id
    // matches that of 3.
    let rows: Vec<PairwiseHit> = [(3, 50.0), (9, 90.0), (9, 60.0), (4, 50.0)]
        .iter()
        .map(|&(s_idx, bits)| {
            let mut row = hit(0, s_idx, 100);
            row.hit.bit_score = bits;
            row
        })
        .collect();
    let matching = |a: u32, b: u32| matches!((a, b), (3, 4) | (4, 3));
    let check_of = |hits: Option<u8>, hsps: Option<u8>, copies: bool, shown: usize| {
        let mut asked = Vec::new();
        let refused = QueryGroup::sorted_neighbours(
            rows.iter().map(|row| (row.hit.s_idx, row)),
            |row| HspScores::of(row),
            |previous, s_idx| copies && matching(previous, s_idx),
            (
                JoiningSort {
                    sort: ReportSort { hits, hsps },
                    hits: shown,
                },
                false,
            ),
            |before, first| {
                asked.push((before, first));
                if matching(before, first) {
                    Err((before, first))
                } else {
                    Ok(())
                }
            },
            |owns| {
                // The hits that show two subjects: 3 and 4 alone match.
                let mut owns = owns.to_vec();
                owns.sort_unstable();
                assert_eq!((copies, owns), (true, vec![3, 4]));
                Ok(())
            },
        );
        (asked, refused)
    };
    let check = |hits, hsps, copies| check_of(hits, hsps, copies, usize::MAX);
    // No sort: nothing is asked.
    for (hits, hsps) in [(None, None), (Some(0), None), (Some(0), Some(0))] {
        assert_eq!(
            check(hits, hsps, false),
            (vec![], Ok(())),
            "{hits:?} {hsps:?}"
        );
    }
    // `-sorthsps` alone keeps the order of the hits, but may change which HSPs meet: asked.
    for (hits, hsps) in [(None, Some(1)), (Some(0), Some(2))] {
        assert_eq!(
            check(hits, hsps, false),
            (vec![(3, 9), (9, 4)], Ok(())),
            "{hits:?} {hsps:?}"
        );
    }
    // A sort that keeps 9 between them (by identity: all are 100 %): asked, kept.
    assert_eq!(check(Some(3), None, false), (vec![(3, 9), (9, 4)], Ok(())));
    // By the highest score 9, then 3 and 4; by the total score 9, then 4 and 3 (NCBI's list sort
    // puts the later of two equal totals first): refused, whatever -sorthsps orders in a hit.
    for hsps in [None, Some(1), Some(2), Some(3), Some(4)] {
        assert_eq!(
            check(Some(1), hsps, false),
            (vec![(9, 3), (3, 4)], Err((3, 4))),
            "{hsps:?}"
        );
        assert_eq!(
            check(Some(2), hsps, false),
            (vec![(9, 4), (4, 3)], Err((4, 3))),
            "{hsps:?}"
        );
    }
    // Copies of one record are one hit: the two are not asked.
    assert_eq!(check(Some(1), None, true), (vec![(9, 3)], Ok(())));
    assert_eq!(check(Some(2), None, true), (vec![(9, 4)], Ok(())));
    // Only the pairs whose first hit is within the hits shown are asked.
    for (shown, asked) in [
        (0, (vec![], Ok(()))),
        (1, (vec![(9, 3)], Ok(()))),
        (2, (vec![(9, 3), (3, 4)], Err((3, 4)))),
    ] {
        assert_eq!(check_of(Some(1), None, false, shown), asked, "{shown}");
    }
}

// Review 3 of line RG T3a, D1; review 2 of line DBID pfoff-3, M1, and review 1's H1: the
// subjects whose description lines a report shows, which NCBI looks up (by their display ids,
// and where the batch's prefetch is off by their Seq-align ids): the first
// `-num_descriptions` subjects of the group, or in psiblast's later round the subjects of the
// lines of its two-part table, made of its first `-num_descriptions` HSPs (at least one) put
// in the part of the subjects found before and the part of the new ones, that order
// (`two_part_lines`, blast_format.cpp:541-554); a subject shown in another's hit is that
// one's.
#[test]
fn the_described_subjects_are_the_first_subjects_or_those_of_the_first_hsps() {
    let hits = report_hits();
    let described = |q_idx, found_before: Option<&[bool]>, count, joins: fn(u32, u32) -> bool| {
        crate::report::pairwise::blastp_described_subjects(
            Default::default(),
            found_before,
            count,
            q_idx,
            &hits,
            joins,
        )
    };
    let none: fn(u32, u32) -> bool = |_, _| false;
    // Query 0 shows subject 5 with 3 HSPs, 2 with 1 and 7 with 4.
    assert!(described(0, None, 0, none).is_empty());
    assert_eq!(described(0, None, 2, none), [5, 2]);
    assert_eq!(described(0, None, 500, none), [5, 2, 7]);
    // The two-part table counts HSPs: 2 HSPs are both subject 5's, where 2 hits are 5 and 2.
    let new = [false; 8];
    assert_eq!(described(0, Some(&new), 0, none), [5]);
    assert_eq!(described(0, Some(&new), 2, none), [5]);
    assert_eq!(described(0, Some(&new), 3, none), [5]);
    assert_eq!(described(0, Some(&new), 4, none), [5, 2]);
    assert_eq!(described(0, Some(&new), 5, none), [5, 2, 7]);
    // A subject found before comes first, its part before that of the new ones.
    let mut found = new;
    found[2] = true;
    assert_eq!(described(0, Some(&found), 4, none), [2, 5]);
    assert_eq!(described(0, Some(&found), 3, none), [5]);
    found[7] = true;
    assert_eq!(described(0, Some(&found), 500, none), [2, 7, 5]);
    assert_eq!(
        described(0, None, 2, |previous, s_idx| (previous, s_idx) == (5, 2)),
        [5, 7]
    );
    // The hit of 5 and 2 in both parts of the table: each line shows its first HSP's subject.
    let mut found = new;
    found[5] = true;
    let joined = |previous, s_idx| (previous, s_idx) == (5, 2);
    assert_eq!(described(0, Some(&found), 500, joined), [5, 2, 7]);
    assert_eq!(described(0, Some(&new), 500, joined), [5, 7]);
    assert!(described(1, None, 500, none).is_empty());
    assert_eq!(described(2, Some(&new), 6, none), [1]);
    assert_eq!(described(2, Some(&new), 7, none), [1, 5]);
}

/// The model's join of subjects that the writer shows in one hit (`joined`).
fn shared(joined: bool) -> crate::report::db_subject::ReadJoin {
    use crate::report::db_subject::ReadJoin;
    if joined {
        ReadJoin::Shared
    } else {
        ReadJoin::Apart
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1095-1124
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1975
// Line WPUB (review 12 of #2167, B2): two sequences whose ids match but that are no copies are
// one hit of NCBI's, loaded by its first Seq-align after the sort, then alignment by alignment.
// Subject 0 is `gb|X|`, 1 `gb|X.1|`, 2 `gb|X.2|` (1 and 2 do not match).
#[test]
fn matching_subjects_are_read_in_the_order_of_the_sorted_hit() {
    use super::super::hit_sort::{HspScores, ReportSort};
    use crate::report::db_subject::{PairwiseReads, ReadJoin, Shown};
    // The reads of the HSPs `values` (subject, bit score, query start, query end) in that order.
    let reads_of = |values: &[(u32, f64, usize, usize)],
                    hits,
                    hsps,
                    (descriptions, alignments),
                    matching: ReadJoin| {
        let rows: Vec<PairwiseHit> = values
            .iter()
            .map(|&(s_idx, bits, from, to)| {
                let mut row = hit(0, s_idx, 100);
                row.hit.bit_score = bits;
                (row.hit.q_start, row.hit.q_end) = (from, to);
                row
            })
            .collect();
        QueryGroup::read_order(
            rows.iter().map(|row| (row.hit.s_idx, row)),
            |row| HspScores::of(row),
            |previous, s_idx| match (previous, s_idx) {
                (0, 1 | 2) | (1 | 2, 0) => matching,
                _ => ReadJoin::Apart,
            },
            crate::report::pairwise::PairwiseReading {
                sort: ReportSort { hits, hsps },
                joining_sorts: [None; 2],
                shown: Shown {
                    descriptions,
                    alignments,
                },
            },
            false,
            None,
        )
    };
    let reads = |values: &[(u32, f64, usize, usize)], hits, hsps, shown| {
        reads_of(values, hits, hsps, shown, ReadJoin::Matching)
    };
    let of = |hits: &[usize], described: &[usize], aligned| PairwiseReads {
        hits: hits.iter().map(|&s_idx| vec![s_idx]).collect(),
        described: described.to_vec(),
        aligned,
    };
    // The search finds `.1` first; by query start (`-sorthsps 2`) the bare id's HSP is first.
    let by_start = [(1, 128.0, 46, 105), (0, 98.2, 1, 45)];
    assert_eq!(
        reads(&by_start, None, None, (500, 250)),
        of(&[1, 0], &[0], 2)
    );
    assert_eq!(
        reads(&by_start, None, Some(2), (500, 250)),
        of(&[0, 1], &[0], 2)
    );
    // The two are one hit before `-sorthits` too: `.1`, the higher total of its own, stays second.
    let by_total = [(0, 171.0, 1, 80), (1, 121.0, 79, 145), (1, 116.0, 201, 255)];
    for hits in [None, Some(1), Some(2), Some(3), Some(4)] {
        assert_eq!(
            reads(&by_total, hits, None, (500, 250)),
            of(&[0, 1], &[0], 2),
            "{hits:?}"
        );
    }
    // Without alignments the line's hit reads its other sequence last; without a line, nothing.
    assert_eq!(
        reads(&by_total, None, None, (500, 0)),
        of(&[0, 1], &[0, 1], 0)
    );
    // Joined by the ids alone, whatever it is: it is not read, as in NCBI's run.
    for (alignments, aligned) in [(0, 0), (250, 2)] {
        assert_eq!(
            reads_of(
                &by_total,
                None,
                None,
                (500, alignments),
                ReadJoin::ByIdAlone
            ),
            of(&[0, 1], &[0], aligned)
        );
    }
    assert_eq!(reads(&by_total, None, None, (0, 250)), of(&[0, 1], &[], 2));
    // The sort can part a hit of three: `.1` and `.2` follow each other and do not match.
    let three = [(1, 90.0, 1, 40), (0, 80.0, 90, 120), (2, 70.0, 50, 80)];
    assert_eq!(
        reads(&three, None, None, (500, 250)),
        of(&[1, 0, 2], &[0], 3)
    );
    assert_eq!(
        reads(&three, None, Some(2), (500, 1)),
        of(&[1, 2, 0], &[0, 1, 2], 1)
    );
}

// Review 10 of #2201, M1a and M1b: an entry of a line that no alignment reads is read only after
// one that is read, by the order of the line: a line of the two-part table joins two hits with a hit
// of the other part between them, and a sequence joined by the ids alone ends the reads of its line.
// Subject 0 is the query's own `gb|X|`, 1 and 2 are `gb|X.1|` of two volumes, 3 another id.
#[test]
fn a_line_reads_no_sequence_after_one_joined_by_the_ids_alone() {
    use crate::report::db_subject::{ReadJoin, Shown};
    let reads = |order: &[u32], alignments, found_before: Option<&[bool]>, first: ReadJoin| {
        let rows: Vec<PairwiseHit> = order.iter().map(|&s_idx| hit(0, s_idx, 100)).collect();
        QueryGroup::read_order(
            rows.iter().map(|row| (row.hit.s_idx, row)),
            |row| super::super::hit_sort::HspScores::of(row),
            |previous, s_idx| match (previous, s_idx) {
                (0, 1 | 2) | (1 | 2, 0) => first,
                (1, 2) | (2, 1) => ReadJoin::Matching,
                _ => ReadJoin::Apart,
            },
            crate::report::pairwise::PairwiseReading {
                sort: Default::default(),
                joining_sorts: [None; 2],
                shown: Shown {
                    descriptions: 500,
                    alignments,
                },
            },
            false,
            found_before,
        )
        .described
    };
    let (alone, matching) = (ReadJoin::ByIdAlone, ReadJoin::Matching);
    assert_eq!(reads(&[0, 1, 2], 0, None, matching), [0, 1, 2]);
    assert_eq!(reads(&[0, 1, 2], 0, None, alone), [0]);
    assert_eq!(reads(&[1, 2, 0], 0, None, alone), [0, 1]);
    // The two-part table: 3 was found before, 0 and 1 are one line of the new part.
    let found = [false, false, false, true];
    assert_eq!(reads(&[0, 3, 1], 0, Some(&found), matching), [1, 0, 2]);
    assert_eq!(reads(&[0, 3, 1], 0, Some(&found), alone), [1, 0]);
    assert_eq!(reads(&[0, 3, 1, 2], 0, Some(&found), alone), [1, 0]);
    // The first hit's alignment reads 0, so what matches it is read; 3 and 1 have none.
    assert_eq!(reads(&[0, 3, 1], 1, Some(&found), matching), [1, 0, 2]);
    assert_eq!(reads(&[0, 3, 1], 1, Some(&found), alone), [1, 0]);
}

// Review 2 of line DBID pfoff-3, L5: the model of what a pairwise report reads, made before
// the rows exist (`QueryGroup::read_order`, which each program's `pairwise_read_order` feeds
// with its HSPs), is the writer's own answer on its rows (`writer_reads`: the group, each hit's
// subjects, the description lines, the alignments), whatever the sorts, the counts, the
// copies joined in a hit and psiblast's previous set; then a description line or an alignment
// that the writer reads is never one that the loads leave unread, nor the reverse.
#[test]
fn the_model_of_the_reads_is_the_writers_group() {
    // Subjects 5 (3 HSPs), 2, 7 (2), 3 and its copy 4 (joined after 3), 6: values that each sort
    // orders differently from the rows.
    let values = [
        (5, 40.0, 1e-8, 30, 9),
        (5, 70.0, 1e-12, 10, 1),
        (5, 30.0, 1e-6, 50, 30),
        (2, 90.0, 1e-20, 12, 40),
        (7, 20.0, 1e-3, 80, 3),
        (7, 60.0, 1e-10, 5, 22),
        (3, 50.0, 1e-9, 25, 15),
        (4, 55.0, 1e-9, 25, 2),
        (6, 88.0, 1e-19, 11, 33),
    ];
    let rows: Vec<PairwiseHit> = values
        .iter()
        .map(|&(s_idx, bits, e_value, ident, from)| {
            let mut row = hit(0, s_idx, 100);
            row.hit.bit_score = bits;
            row.hit.e_value = e_value;
            row.seqalign_num_ident = ident;
            (row.hit.q_start, row.hit.s_start) = (from, from + 3);
            row
        })
        .collect();
    // 6 is a copy of 2 after the rows of others, which the sorts by score put next to 2.
    let joins =
        |previous: u32, s_idx: u32| matches!((previous, s_idx), (3, 4) | (4, 3) | (2, 6) | (6, 2));
    let mut found = [false; 8];
    found[7] = true;
    found[4] = true;
    for hits in [None, Some(0), Some(1), Some(2), Some(3), Some(4)] {
        for hsps in [None, Some(0), Some(1), Some(2), Some(3), Some(4)] {
            for (descriptions, alignments) in [(0, 0), (1, 0), (2, 1), (3, 5), (500, 2)] {
                for found_before in [None, Some(&found[..])] {
                    for tblastx in [false, true] {
                        let reading = crate::report::pairwise::PairwiseReading {
                            sort: super::super::hit_sort::ReportSort { hits, hsps },
                            joining_sorts: [None; 2],
                            shown: crate::report::db_subject::Shown {
                                descriptions,
                                alignments,
                            },
                        };
                        let model = QueryGroup::read_order(
                            rows.iter().map(|row| (row.hit.s_idx, row)),
                            |row| super::super::hit_sort::HspScores::of(row),
                            |previous, s_idx| shared(joins(previous, s_idx)),
                            reading,
                            tblastx,
                            found_before,
                        );
                        let writer = writer_reads(&rows, joins, reading, tblastx, found_before);
                        assert_eq!(model, writer, "{reading:?} {found_before:?} {tblastx}");
                        // The subjects that the reads load are those the writer shows.
                        let mut shown: Vec<usize> = writer
                            .described
                            .iter()
                            .copied()
                            .chain(0..writer.aligned)
                            .flat_map(|hit| writer.hits[hit].clone())
                            .collect();
                        shown.sort_unstable();
                        shown.dedup();
                        let mut read = model.subjects();
                        read.sort_unstable();
                        assert_eq!(read, shown);
                    }
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:541-554
// Each HSP goes to the part of its subject (found before or new) until `-num_descriptions` HSPs
// (at least one) are put; an HSP of the subject of the part's last line joins that line, and so
// does one whose id matches the part's last HSP's.
#[test]
fn the_two_part_lines_split_the_first_hsps_by_their_subjects() {
    let hsps = [(5, 5), (5, 6), (2, 2), (5, 5), (7, 7)];
    let found = |own: &u32| *own == 6 || *own == 7;
    let apart = |_: &u32, _: &u32| false;
    let [repeated, new] = two_part_lines(hsps, 4, found, apart);
    assert_eq!(repeated, [(5, vec![6])]);
    assert_eq!(new, [(5, vec![5]), (2, vec![2]), (5, vec![5])]);
    let [repeated, new] = two_part_lines(hsps, 0, found, apart);
    assert!(repeated.is_empty());
    assert_eq!(new, [(5, vec![5])]);
    let [repeated, _] = two_part_lines(hsps, 500, found, apart);
    assert_eq!(repeated, [(5, vec![6]), (7, vec![7])]);
    // The HSPs of 6 and 7, whose ids match, follow each other in their part alone: one line.
    let [repeated, new] = two_part_lines(hsps, 500, found, |a, b| (*a, *b) == (6, 7));
    assert_eq!(repeated, [(5, vec![6, 7])]);
    assert_eq!(new, [(5, vec![5]), (2, vec![2]), (5, vec![5])]);
}

#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn windows_of_queries_written_in_turn_write_the_whole_report() {
    let hits = report_hits();
    let by_query = by_query(&hits);
    let titles = titles();
    let marks = Marks {
        num_alignments: 10,
        fail_at: None,
        joined: None,
        merged: false,
        flushes: false,
    };
    let mut serial = Vec::new();
    write_serial(&mut serial, &marks, 0, &by_query, &titles, None, None).unwrap();
    let estimates: Vec<usize> = by_query
        .iter()
        .map(|query_hits| query_estimate(query_hits, marks.line_length()))
        .collect();
    assert_eq!(
        estimates,
        [0, 1, 2].map(|q_idx| query_estimate_of(
            hits.iter()
                .filter(|hit| hit.hit.q_idx == q_idx)
                .map(|hit| hit.hit.length),
            60
        ))
    );
    crate::utils::threading::with_search_pool(4, "test", |pool| {
        for budget in [1, 3_000, 10_000, usize::MAX] {
            let windows = query_windows(&estimates, budget);
            assert_eq!(windows.first().map(|window| window.start), Some(0));
            assert_eq!(
                windows.last().map(|window| window.end),
                Some(by_query.len())
            );
            assert!(windows.iter().all(|window| !window.is_empty()));
            assert!(windows.windows(2).all(|pair| pair[0].end == pair[1].start));
            if budget == 1 {
                assert_eq!(windows.len(), by_query.len());
            }
            if budget == usize::MAX {
                assert_eq!(windows.len(), 1);
            }
            let (mut serial_windows, mut parallel_windows) = (Vec::new(), Vec::new());
            for window in windows {
                // Only the window's hits, numbered from 0 (a caller that makes the rows of
                // one window at a time).
                let window_hits: Vec<PairwiseHit> = hits
                    .iter()
                    .filter(|hit| window.contains(&(hit.hit.q_idx as usize)))
                    .cloned()
                    .collect();
                let mut window_by_query = vec![Vec::new(); window.len()];
                for (index, hit) in window_hits.iter().enumerate() {
                    window_by_query[hit.hit.q_idx as usize - window.start].push((index, hit));
                }
                write_serial(
                    &mut serial_windows,
                    &marks,
                    window.start,
                    &window_by_query,
                    &titles,
                    None,
                    None,
                )
                .unwrap();
                write_parallel_with(
                    &mut parallel_windows,
                    &marks,
                    window.start,
                    &window_by_query,
                    &titles,
                    None,
                    pool,
                    budget,
                    900,
                )
                .unwrap();
            }
            assert_eq!(serial_windows, serial, "budget {budget}");
            assert_eq!(parallel_windows, serial, "budget {budget}");
        }
        Ok(())
    })
    .unwrap();
}

#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn a_failed_part_writes_its_bytes_before_the_error_as_the_serial_writer() {
    let hits = report_hits();
    let by_query = by_query(&hits);
    let titles = titles();
    // The HSP of length 185 is subject 7's second (query 0).
    let marks = Marks {
        num_alignments: 10,
        fail_at: Some(185),
        joined: None,
        merged: false,
        flushes: false,
    };
    let mut serial = Vec::new();
    assert!(write_serial(&mut serial, &marks, 0, &by_query, &titles, None, None).is_err());
    crate::utils::threading::with_search_pool(4, "test", |pool| {
        for piece_bytes in [1, 900, usize::MAX] {
            let mut parallel = Vec::new();
            let result = write_parallel_with(
                &mut parallel,
                &marks,
                0,
                &by_query,
                &titles,
                None,
                pool,
                usize::MAX,
                piece_bytes,
            );
            assert_eq!(
                result.unwrap_err().kind(),
                io::ErrorKind::InvalidData,
                "piece_bytes {piece_bytes}"
            );
            assert_eq!(parallel, serial, "piece_bytes {piece_bytes}");
        }
        Ok(())
    })
    .unwrap();
}

// NCBI's default line length (`kDfltLineLength`, 60): the estimate is the one before the line
// length was counted, `400 + 4 * length`, so the default reports' windows, chunks and pieces
// do not move; other line lengths count their lines.
#[test]
fn the_estimate_at_the_default_line_length_is_400_plus_4_per_column() {
    let default = crate::report::pairwise::DEFAULT_LINE_LENGTH;
    for length in (0..20_000).chain([1 << 20, (1 << 28) + 7]) {
        assert_eq!(
            hit_estimate(length, default),
            400 + 4 * length,
            "length {length}"
        );
    }
    // One line of 3 rows per column at `-line_length 1`; the letters alone (and the 400) at
    // the largest line length.
    assert_eq!(hit_estimate(1000, 1), 400 + 63 * 1000);
    assert_eq!(hit_estimate(1000, 7), 400 + 3000 + 60_000 / 7);
    assert_eq!(hit_estimate(1000, 2147483647), 400 + 3000);
    assert_eq!(hit_estimate(1000, 0), hit_estimate(1000, 1));
    assert_eq!(
        query_estimate_of([10, 20], 1),
        QUERY_BYTES + 2 * DESCRIPTION_BYTES + hit_estimate(10, 1) + hit_estimate(20, 1)
    );
    // A query's estimate at 60 is its header's and each hit's, as before.
    let lengths = [7, 59, 60, 61, 1000, 12_345];
    assert_eq!(
        query_estimate_of(lengths, default),
        lengths.iter().fold(QUERY_BYTES, |bytes, &length| bytes
            + DESCRIPTION_BYTES
            + 400
            + 4 * length)
    );
    // Elsewhere the lines are counted over the query's columns in all.
    assert_eq!(
        query_estimate_of([10, 11], 7),
        QUERY_BYTES + 2 * DESCRIPTION_BYTES + 800 + 3 * 21 + 60 * 21 / 7
    );
}

// DBID pfoff-3 (DECISIONS 62 (13)): the writers end the run before the load of the aligned
// subject whose lookup throws where the report's writer ends there (`aligned_end`): outfmt 0
// at its first alignment only, outfmt 1 to 4 at any; the error carries NCBI's exception
// (`NativeError::of_writer`: the application's report of the database error, exit status 2).
#[test]
fn the_writers_end_the_run_at_an_aligned_subject_whose_load_throws() {
    use crate::report::db_subject::AfterThrow;
    let exception =
        crate::report::db_subject::LookupFailure::ncbi(crate::seqdb::tax_files::NO_ACCESSION_INFO)
            .exception()
            .unwrap();
    // 7 throws; 9 throws with a local Seq-align id.
    let thrown = |s_idx: u32| match s_idx {
        7 => Some((&exception, false)),
        9 => Some((&exception, true)),
        _ => None,
    };
    let end = |after, aligned: &[u32]| aligned_end(after, aligned, thrown).map(|(at, _)| at);
    assert_eq!(
        end(AfterThrow::SkipsAlignment { html: false }, &[7, 1]),
        Some(0)
    );
    assert_eq!(
        end(AfterThrow::SkipsAlignment { html: false }, &[1, 7]),
        None
    );
    assert_eq!(
        end(AfterThrow::SkipsAlignment { html: false }, &[9, 7]),
        None
    );
    assert_eq!(
        end(AfterThrow::EndsAtAlignment { html: false }, &[1, 9, 7]),
        Some(1)
    );
    let at = aligned_end(AfterThrow::EndsAtAlignment { html: false }, &[1, 7], thrown);
    assert!(end_here(at, 0).is_ok());
    let error = end_here(at, 1).unwrap_err();
    let carried = crate::ncbi_exception::NcbiException::of_io_error(&error).unwrap();
    assert_eq!(
        carried.get_msg(),
        crate::seqdb::tax_files::NO_ACCESSION_INFO.as_bytes()
    );
}

/// What LOSAT's buffer before the stream (`ReportChunks`) passes to the stream: each insertion
/// (`'i'` and its bytes), NCBI's flushes (`'f'`) and regions (`'s'`).
#[derive(Default)]
struct Insertions(Vec<(char, Vec<u8>)>);

impl ReportWrite for Insertions {
    fn site(&mut self, _site: crate::report::ostream::Site) -> io::Result<()> {
        self.0.push(('s', Vec::new()));
        Ok(())
    }

    fn ncbi_flush(&mut self) -> io::Result<()> {
        self.0.push(('f', Vec::new()));
        Ok(())
    }
}

impl Write for Insertions {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0.push(('i', bytes.to_vec()));
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl Insertions {
    /// Each event's kind and size.
    fn sizes(&self) -> Vec<(char, usize)> {
        self.0
            .iter()
            .map(|(kind, bytes)| (*kind, bytes.len()))
            .collect()
    }
}

/// Queries 0 and 2: 8 subjects of 120 HSPs each (each query's alignments more than 16 KiB).
fn many_hits() -> Vec<PairwiseHit> {
    let mut hits = Vec::new();
    for q_idx in [0, 2] {
        for s_idx in 0..8 {
            for k in 0..120 {
                hits.push(hit(q_idx, s_idx, 10 + 25 * (k % 40)));
            }
        }
    }
    hits
}

/// The serial and the parallel writer's reports reach the stream through LOSAT's buffer before
/// it (`ReportChunks`) in the same insertions, at every number of threads and in chunks and
/// pieces of any size: insertions of 8,192 bytes, and at each flush of NCBI's (a query's footer)
/// what the buffer holds, then the flush.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn the_parallel_writer_inserts_into_the_stream_what_the_serial_writer_inserts() {
    let hits = many_hits();
    let by_query = by_query(&hits);
    let titles = titles();
    for merged in [false, true] {
        let marks = Marks {
            num_alignments: 10,
            fail_at: None,
            joined: None,
            merged,
            flushes: true,
        };
        let mut serial = Insertions::default();
        {
            let mut chunks = crate::report::ostream::ReportChunks::new(&mut serial);
            write_serial(&mut chunks, &marks, 0, &by_query, &titles, None, None).unwrap();
        }
        let sizes = serial.sizes();
        // Between flushes and regions every insertion but the last is a whole chunk.
        for run in sizes.split(|&(kind, _)| kind != 'i') {
            if let Some((last, whole)) = run.split_last() {
                assert!(whole.iter().all(|&(_, size)| size == 8192), "{sizes:?}");
                assert!(last.1 <= 8192, "{sizes:?}");
            }
        }
        assert!(
            sizes.iter().filter(|&&event| event == ('i', 8192)).count() >= 2,
            "{sizes:?}"
        );
        // NCBI's flushes (each query's footer) pass after what the buffer held.
        assert!(sizes.iter().any(|&(kind, _)| kind == 'f'), "{sizes:?}");
        for threads in [1, 2, 4] {
            crate::utils::threading::with_search_pool(threads, "test", |pool| {
                for (budget, piece_bytes) in
                    [(1, 1), (1_000, 500), (3_000, 900), (10_000, 5_000), (usize::MAX, 2_000)]
                {
                    let mut parallel = Insertions::default();
                    {
                        let mut chunks = crate::report::ostream::ReportChunks::new(&mut parallel);
                        write_parallel_with(
                            &mut chunks,
                            &marks,
                            0,
                            &by_query,
                            &titles,
                            None,
                            pool,
                            budget,
                            piece_bytes,
                        )
                        .unwrap();
                    }
                    let at = format!("merged {merged}, {threads} threads, budget {budget}, piece_bytes {piece_bytes}");
                    assert_eq!(parallel.sizes(), sizes, "{at}");
                    assert!(parallel.0 == serial.0, "{at}");
                }
                Ok(())
            })
            .unwrap();
        }
    }
}

/// Whether each subject `s` (one HSP each, `skips`: every HSP skipped before the heading) of a
/// group continues the alignment the display showed last (`QueryGroup::heading`), where its
/// Seq-align id is `ids[s]` (`None`: its load throws, `HeadingStarts::Never`) and its heading
/// starts `starts[s]`; two ids match where `compare` finds them the same, as
/// `PairwiseConfig::seq_align_ids_match` asks.
fn continued(ids: &[Option<&str>], starts: &[HeadingStarts], skips: &[bool]) -> Vec<bool> {
    use crate::seqid::defline_set::{compare, Sic};
    let hits: Vec<PairwiseHit> = (0..ids.len())
        .map(|s| {
            let mut hit = hit(0, s as u32, 10 + s);
            if skips[s] {
                hit.edge = crate::report::pairwise::PairwiseEdge::QueryLeftOfRecord;
            }
            hit
        })
        .collect();
    let query_hits: Vec<(HspIndex, &PairwiseHit)> = hits.iter().enumerate().collect();
    let parsed: Vec<Option<crate::seqid::ParsedSeqId>> = ids
        .iter()
        .map(|id| {
            id.map(|text| {
                crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {}).unwrap()[0]
                    .clone()
                    .unwrap()
            })
        })
        .collect();
    let same_ids = |a: HspIndex, b: HspIndex| matches!((&parsed[a], &parsed[b]), (Some(a), Some(b)) if compare(a, b) == Sic::Yes);
    let starts_of = |s: u32| match ids[s as usize] {
        None => HeadingStarts::Never,
        Some(_) => starts[s as usize],
    };
    let group = QueryGroup::new(&query_hits, &titles(), |_, _| false).unwrap();
    (0..ids.len() as u32)
        .map(|s| group.heading(s, same_ids, starts_of).continued)
        .collect()
}

// Review 1 of item 6h-D, H-1 (showalign.cpp:1971-1972): NCBI compares each Seq-align's own id
// with the last shown one's (`CSeq_id::Match`): `blast_formatter`'s two runs of one sequence
// under `gb|AB000011.1|` and `gi|900011`, around a Seq-align that no Bioseq holds or next to
// each other after `-sorthits`, are two headings; under one id the second follows the first
// (`QueryGroup::heading`, the one walk of NCBI's `previousId`).
#[test]
fn a_subject_follows_a_shown_alignment_of_a_matching_own_id() {
    use HeadingStarts::Once;
    let skips = [false; 3];
    assert_eq!(
        continued(
            &[Some("gb|AB000011.1|"), None, Some("gi|900011")],
            &[Once; 3],
            &skips
        ),
        [false, false, false]
    );
    assert_eq!(
        continued(
            &[Some("gb|AB000011.1|"), Some("gi|900011")],
            &[Once; 2],
            &skips
        ),
        [false, false]
    );
    assert_eq!(
        continued(
            &[Some("gb|AB000011.1|"), None, Some("gb|AB000011")],
            &[Once; 3],
            &skips
        ),
        [false, false, true]
    );
    // Each HSP of the first is skipped before the heading: no alignment was shown.
    assert_eq!(
        continued(
            &[Some("gb|AB000011.1|"), Some("gb|AB000011")],
            &[Once; 2],
            &[true, false]
        ),
        [false, false]
    );
}

// Review 1 of item 6h-D, H-2 (showalign.cpp:1975-1982): the `catch` of an alignment whose
// heading cannot be made (`HeadingStarts::EachAlignment`), or that is skipped before the
// heading, `continue`s before `previousId` is set: such a subject leaves the id of the last
// shown alignment as it was. A subject that follows one is shown without its heading.
#[test]
fn a_subject_not_shown_leaves_the_last_shown_id() {
    use HeadingStarts::{EachAlignment, Once};
    let (no_skip, a, b) = ([false; 3], Some("lcl|a"), Some("lcl|b"));
    // Every alignment of the first `a` throws: the second `a` does not follow it.
    assert_eq!(
        continued(
            &[a, None, a],
            &[EachAlignment, Once, EachAlignment],
            &no_skip
        ),
        [false, false, false]
    );
    // `b` throws: the second `a` follows the first.
    assert_eq!(
        continued(&[a, b, a], &[Once, EachAlignment, Once], &no_skip),
        [false, false, true]
    );
    // A heading that throws is not tried after a shown alignment of its id.
    assert_eq!(
        continued(&[a, None, a], &[Once, Once, EachAlignment], &no_skip),
        [false, false, true]
    );
    // Each HSP of the first `a` is skipped before the heading (`skips_pairwise_hsp`).
    assert_eq!(
        continued(&[a, None, a], &[Once; 3], &[true, false, false]),
        [false, false, false]
    );
    assert_eq!(
        continued(&[a, b, a], &[Once; 3], &[false, true, false]),
        [false, false, true]
    );
}

/// The posts of one read of a title (`TitleDecodes` holds posts, whose texts are made where they
/// are written), one for each of `names`, which each text names, and those texts.
fn title_posts(names: &[&str]) -> (crate::report::serial::encoder::ReplacedPosts, String) {
    use crate::report::serial::encoder::{ReplacedChar, ReplacedPosts, StreamPosition};
    let posts = ReplacedPosts::new(
        "blastp",
        names
            .iter()
            .map(|name| ReplacedChar {
                trace: name.to_string(),
                byte: 1,
                position: StreamPosition::Byte(0),
                string: std::sync::Arc::from(&[][..]),
                fixed: 0,
            })
            .collect(),
    );
    let text = String::from_utf8(posts.text()).unwrap();
    (posts, text)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3102-3118
// Line WPUB, review 11 B3 (row `db.sortjoin.blastx.found.sp2.0`): NCBI names a hit by its first
// Seq-align once `-sorthsps` has sorted it. The hit of subjects 3 and 4, where the HSP of 4 sorts
// first, is 4's, with the title of 4; where 3's stays first it is still 3's.
#[test]
fn a_hit_is_the_subject_s_whose_hsp_the_sort_puts_first() {
    use super::super::hit_sort::{GivenScores, ReportSort};
    let titles: Vec<Arc<[u8]>> = (0..5u8).map(|s_idx| Arc::from([b'a' + s_idx])).collect();
    for (bits, named) in [([50.0, 90.0, 60.0], 4u32), ([90.0, 50.0, 60.0], 3)] {
        let rows: Vec<PairwiseHit> = [3, 4, 4]
            .iter()
            .zip(bits)
            .map(|(&s_idx, bit_score)| {
                PairwiseHit::from(Hit {
                    s_idx,
                    bit_score,
                    ..report_hits()[0].hit.clone()
                })
            })
            .collect();
        let query_hits: Vec<_> = rows.iter().enumerate().collect();
        let group = QueryGroup::sorted(
            &query_hits,
            &titles,
            |previous, s_idx| (previous, s_idx) == (3, 4),
            ReportSort {
                hits: None,
                hsps: Some(1),
            },
            (false, GivenScores::NONE),
        )
        .unwrap();
        assert_eq!(group.subject_order, [named]);
        assert_eq!(group.subject_hits[&named].len(), 3);
        assert_eq!(group.subject_hits[&named][0].hit.s_idx, named);
        assert_eq!(group.subject_hit_indices.len(), 1);
        assert_eq!(group.subject_titles.len(), 1);
        assert_eq!(
            group.subject_titles[&named],
            titles[named as usize].to_vec()
        );
    }
}
