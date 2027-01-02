use super::*;
use crate::common::Hit;
use crate::report::pairwise::SeqAlignIds;
use std::collections::HashMap;
use std::io::Write;
use std::sync::Arc;

/// An HSP of `length` identical letters.
pub(crate) fn hit(q_idx: u32, s_idx: u32, length: usize) -> PairwiseHit {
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
        for &key in group.map_or(&[][..], |group| group.subject_order.as_slice()) {
            let s_idx = group.map_or(0, |group| group.subject(key));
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
        key: HitKey,
        part: std::ops::Range<usize>,
        _display: &mut DisplayAt,
        place: ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let s_idx = group.subject(key);
        // The heading reads the title once (as `x_PrintDefLine`).
        if part.start == 0 {
            if place.takes_titles() {
                place.at(ReportPlace::Titles(s_idx, 1), writer)?;
            }
            writeln!(writer, "subject {s_idx}")?;
        }
        for hsp in part {
            let length = group.subject_hits[&key][hsp].hit.length;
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
        for &key in group.aligned(self.num_alignments) {
            let s_idx = group.subject(key);
            for hit in &group.subject_hits[&key] {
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
        .map(|query_hits| {
            QueryGroup::new(
                query_hits,
                SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
                |_, _| false,
            )
        })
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
        write_serial(
            &mut serial,
            &marks,
            0,
            &by_query,
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            None,
            None,
        )
        .unwrap();
        let groups: Vec<_> = by_query
            .iter()
            .map(|query_hits| {
                QueryGroup::new(
                    query_hits,
                    SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(
                        &titles,
                    )),
                    |_, _| false,
                )
            })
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
        write_serial(
            &mut serial,
            &marks,
            0,
            &by_query,
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            None,
            None,
        )
        .unwrap();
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
                SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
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
                        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(
                            &titles,
                        )),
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
                SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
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
                        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(
                            &titles,
                        )),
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
        write_serial(
            &mut serial,
            &marks,
            0,
            &by_query,
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            None,
            None,
        )
        .unwrap();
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
                SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(titles)),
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
// are still told apart (`shows_several`).
#[test]
fn a_joined_subject_s_hits_are_those_of_the_subject_before_it() {
    let hits = report_hits();
    let by_query = by_query(&hits);
    let titles = titles();
    let group = QueryGroup::new(
        &by_query[0],
        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
        |previous, s_idx| (previous, s_idx) == (5, 2),
    )
    .unwrap();
    assert_eq!(group.subject_order, [5, 7]);
    assert_eq!(group.subject_hit_indices[&5], [0, 1, 2, 3]);
    assert_eq!(
        (
            group.subject_hits[&5].len(),
            group.shows_several(HitKey::of_subject(5), 5)
        ),
        (4, true)
    );
    // The hit's one HSP of the subject shown in it.
    assert!(!group.shows_several(HitKey::of_subject(5), 2));
    assert_eq!(group.aligned(1), [5]);
    assert_eq!(group.described(2), [5, 7]);
    // Only a subject that follows is asked: 7 follows 2, not 5.
    let group = QueryGroup::new(
        &by_query[0],
        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
        |previous, s_idx| (previous, s_idx) == (5, 7),
    )
    .unwrap();
    assert_eq!(group.subject_order, [5, 2, 7]);
    // A chain of three.
    let group = QueryGroup::new(
        &by_query[0],
        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
        |previous, s_idx| matches!((previous, s_idx), (5, 2) | (2, 7)),
    )
    .unwrap();
    assert_eq!(group.subject_order, [5]);
    assert_eq!(
        (
            group.subject_hits[&5].len(),
            group.shows_several(HitKey::of_subject(5), 5)
        ),
        (8, true)
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3102-3118
// Line WPUB SORT1: NCBI sorts its hits and flattens them into one Seq-align set, whose table,
// cuts and alignments take a Seq-align whose id `Match`es that of the one before it as the same
// subject's: copies of one record that only `-sorthits` puts next to each other are one hit, with
// one description line and one heading (`read_sorted_hits`). The group of the writer and the model
// of the reads (`read_order`) join them alike.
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
        let how = (false, GivenScores::NONE, SortReread::BY_SUBJECTS);
        QueryGroup::sorted(&query_hits, SubjectTitles::NONE, (joins, joins), sort, how).unwrap()
    };
    // Without a sort, and where the sort keeps 9 between them (by identity: all are 100%), the
    // copies are two hits.
    for hits in [None, Some(0), Some(3)] {
        assert_eq!(sorted(hits).subject_order, [3, 9, 4], "{hits:?}");
    }
    // By the highest score and by the total score, 9 comes first and the copies right after
    // each other, one hit: by the highest score 3, then 4; by the total score 4, then 3 (NCBI
    // compares totals with `>=`, so its list sort puts the later of two equal hits first). The
    // first shows the other's HSP after its own, and titles the line and the heading.
    for (hits, shown, shown_rows) in [(Some(1), 3, [0, 3]), (Some(2), 4, [3, 0])] {
        let group = sorted(hits);
        let key = HitKey::of_subject(shown);
        assert_eq!(group.subject_order, [9, shown], "{hits:?}");
        assert_eq!(group.subject_hit_indices[&key], shown_rows, "{hits:?}");
        assert_eq!(
            (
                group.subject_hits[&key].len(),
                group.shows_several(key, shown)
            ),
            (2, false)
        );
        assert_eq!(group.description_subject(key), shown);
        assert_eq!(group.described(2), [9, shown]);
        assert_eq!(group.aligned(1), [9]);
        let sort = ReportSort { hits, hsps: None };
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
            (joins, joins),
            SortReread::BY_SUBJECTS,
            reading,
            false,
            None,
        );
        let copies = if shown == 3 { [3, 4] } else { [4, 3] };
        assert_eq!(model.hits, [vec![9], copies.to_vec()], "{hits:?}");
        assert_eq!(
            model,
            writer_reads(&rows, (joins, joins), reading, false, None)
        );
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
    let how = (false, given, SortReread::BY_SUBJECTS);
    let group =
        QueryGroup::sorted(&query_hits, SubjectTitles::NONE, (joins, joins), sort, how).unwrap();
    assert_eq!(group.subject_order.len(), 2);
    assert_eq!(group.subject_order[0], 9);
    assert_eq!(group.subject_hits[&group.subject_order[1]].len(), 2);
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
            (Default::default(), false),
            found_before,
            count,
            q_idx,
            &hits,
            (joins, joins),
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
    // A hit that shows subjects of both parts has a line in each, named by that part's first HSP
    // (blast_format.cpp:541-554 asks each Seq-align's own id).
    let after_5: fn(u32, u32) -> bool = |previous, s_idx| (previous, s_idx) == (5, 2);
    assert_eq!(described(0, Some(&found), 500, after_5), [2, 7, 5]);
    assert_eq!(described(0, Some(&new), 500, after_5), [5, 7]);
    assert_eq!(
        described(0, None, 2, |previous, s_idx| (previous, s_idx) == (5, 2)),
        [5, 7]
    );
    assert!(described(1, None, 500, none).is_empty());
    assert_eq!(described(2, Some(&new), 6, none), [1]);
    assert_eq!(described(2, Some(&new), 7, none), [1, 5]);
}

// Review r4 of line WQA D63-sh1, L2: under a sort, a description line is titled by the subject of
// its hit's first HSP (`QueryGroup::description_subject`; showdefline.cpp:1096-1127), which may be
// another subject that the hit shows (one whose ids match, `QuerySections::joins` and `rejoins`),
// not the hit's subject. The refusals decided before a report ask that one model for every
// program, TBLASTX's with its own sort (`tblastx::anchored::refuse_pairwise_reports`).
#[test]
fn a_sorted_hit_s_described_subject_is_that_of_its_first_hsp_for_every_program() {
    // Subject 0's HSP (bits 90, query 51-150) is first in the report's order; subject 1's (bits
    // 10, query 1-100) is shown in its hit.
    let rows: Vec<PairwiseHit> = [(0, 90.0, 51), (1, 10.0, 1)]
        .iter()
        .map(|&(s_idx, bits, q_start)| {
            let mut row = hit(0, s_idx, 100);
            row.hit.bit_score = bits;
            row.hit.q_start = q_start;
            row.hit.q_end = q_start + 99;
            row
        })
        .collect();
    let joined: fn(u32, u32) -> bool = |_, _| true;
    let by_query_start = super::super::hit_sort::ReportSort {
        hits: None,
        hsps: Some(2),
    };
    for tblastx in [false, true] {
        let described = |sort: super::super::hit_sort::ReportSort| {
            crate::report::pairwise::blastp_described_subjects(
                (sort, tblastx),
                None,
                500,
                0,
                &rows,
                (joined, joined),
            )
        };
        // Unsorted, the hit's first HSP is its own subject's.
        assert_eq!(described(Default::default()), [0], "tblastx {tblastx}");
        // `-sorthsps 2` puts subject 1's HSP first: the line is subject 1's.
        assert_eq!(described(by_query_start), [1], "tblastx {tblastx}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1095-1124
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1975
// Line WPUB (review 12 of #2167, B2): two sequences whose ids match but that are no copies are
// one hit of NCBI's, whose line loads its first Seq-align after the sort and whose alignments load
// each of theirs. Subject 0 is `gb|X|`, 1 `gb|X.1|`, 2 `gb|X.2|` (1 and 2 do not match).
#[test]
fn matching_subjects_are_read_in_the_order_of_the_sorted_hit() {
    use super::super::hit_sort::{HspScores, ReportSort};
    use crate::report::db_subject::{PairwiseReads, Shown};
    // The reads of the HSPs `values` (subject, bit score, query start, query end) in that order.
    let reads = |values: &[(u32, f64, usize, usize)], hits, hsps, (descriptions, alignments)| {
        let rows: Vec<PairwiseHit> = values
            .iter()
            .map(|&(s_idx, bits, from, to)| {
                let mut row = hit(0, s_idx, 100);
                row.hit.bit_score = bits;
                (row.hit.q_start, row.hit.q_end) = (from, to);
                row
            })
            .collect();
        let matching = |a: u32, b: u32| matches!((a, b), (0, 1 | 2) | (1 | 2, 0));
        let reading = crate::report::pairwise::PairwiseReading {
            sort: ReportSort { hits, hsps },
            joining_sorts: [None; 2],
            shown: Shown {
                descriptions,
                alignments,
            },
        };
        let model = QueryGroup::read_order(
            rows.iter().map(|row| (row.hit.s_idx, row)),
            |row| HspScores::of(row),
            (matching, matching),
            SortReread::BY_SUBJECTS,
            reading,
            false,
            None,
        );
        let writer = writer_reads(&rows, (matching, matching), reading, false, None);
        assert_eq!(model, writer, "{reading:?}");
        model
    };
    // The hits, the hits with a line (which loads the hit's first subject) and the aligned ones.
    let of = |hits: &[&[usize]], described: &[usize], aligned| PairwiseReads {
        hits: hits.iter().map(|hit| hit.to_vec()).collect(),
        described: described.iter().map(|&hit| (hit, 0)).collect(),
        aligned,
    };
    // The search finds `.1` first; by query start (`-sorthsps 2`) the bare id's HSP is first.
    let by_start = [(1, 128.0, 46, 105), (0, 98.2, 1, 45)];
    assert_eq!(
        reads(&by_start, None, None, (500, 250)),
        of(&[&[1, 0]], &[0], 1)
    );
    assert_eq!(
        reads(&by_start, None, Some(2), (500, 250)),
        of(&[&[0, 1]], &[0], 1)
    );
    // The two are one hit before `-sorthits` too: `.1`, the higher total of its own, stays second.
    let by_total = [(0, 171.0, 1, 80), (1, 121.0, 79, 145), (1, 116.0, 201, 255)];
    for hits in [None, Some(1), Some(2), Some(3), Some(4)] {
        assert_eq!(
            reads(&by_total, hits, None, (500, 250)),
            of(&[&[0, 1]], &[0], 1),
            "{hits:?}"
        );
    }
    // Without alignments the line reads its first sequence alone; without a line, the alignments
    // read both.
    let line_alone = reads(&by_total, None, None, (500, 0));
    assert_eq!(line_alone, of(&[&[0, 1]], &[0], 0));
    assert_eq!(line_alone.subjects(), [0]);
    let aligned_alone = reads(&by_total, None, None, (0, 250));
    assert_eq!(aligned_alone, of(&[&[0, 1]], &[], 1));
    assert_eq!(aligned_alone.subjects(), [0, 1]);
    // The sort can part a hit of three: `.1` and `.2` follow each other and do not match, so `.2`
    // starts a hit, with a line of its own, that the bare id's HSP continues (`hit_continues`).
    let three = [(1, 90.0, 1, 40), (0, 80.0, 90, 120), (2, 70.0, 50, 80)];
    assert_eq!(
        reads(&three, None, None, (500, 250)),
        of(&[&[1, 0, 2]], &[0], 1)
    );
    let parted = reads(&three, None, Some(2), (500, 1));
    assert_eq!(parted, of(&[&[1], &[2, 0]], &[0, 1], 1));
    assert_eq!(parted.subjects(), [1, 2]);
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
                            (joins, joins),
                            SortReread::BY_SUBJECTS,
                            reading,
                            tblastx,
                            found_before,
                        );
                        let writer =
                            writer_reads(&rows, (joins, joins), reading, tblastx, found_before);
                        assert_eq!(model, writer, "{reading:?} {found_before:?} {tblastx}");
                        // The subjects that the reads load are those the writer shows: a line that
                        // of its first HSP alone (NCBI's line loads the id of its first Seq-align,
                        // showdefline.cpp:1096-1127), the alignments each of the hit's.
                        let lines = writer
                            .described
                            .iter()
                            .map(|&(hit, at)| writer.hits[hit][at]);
                        let alignments = writer.hits[..writer.aligned].iter().flatten();
                        let mut shown: Vec<usize> = lines.chain(alignments.copied()).collect();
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
// (at least one) are put; an HSP of the subject of the part's last HSP joins that HSP's line.
#[test]
fn the_two_part_lines_split_the_first_hsps_by_their_subjects() {
    let hsps = [(5, 5), (5, 6), (2, 2), (5, 5), (7, 7)];
    let found = [false, false, false, false, false, false, true, true];
    let lines = |count| two_part_lines(hsps, |&own| own, count, &found, |_, _| false);
    let [repeated, new] = lines(4);
    assert_eq!(repeated, [(5, vec![6])]);
    assert_eq!(new, [(5, vec![5]), (2, vec![2]), (5, vec![5])]);
    let [repeated, new] = lines(0);
    assert!(repeated.is_empty());
    assert_eq!(new, [(5, vec![5])]);
    let [repeated, _] = lines(500);
    assert_eq!(repeated, [(5, vec![6]), (7, vec![7])]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:541-554
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1096-1131
// Line WQA I-B7q, cause A: a part's table compares each Seq-align's id with the one before it in
// the part, not with the hits of the report. Subject 0 is `gb|X|`, 1 `gb|X.1|`, 2 `gb|X.2|` (1 and
// 2 do not match), 3 another sequence.
#[test]
fn the_two_part_lines_join_the_neighbours_of_a_part_whose_ids_match() {
    let matching = |a: u32, b: u32| matches!((a, b), (0, 1 | 2) | (1 | 2, 0));
    let lines = |hsps: &[(u32, u32)], found: &[bool]| {
        two_part_lines(hsps.iter().copied(), |&own| own, 500, found, matching)
    };
    let third = [false, false, false, true];
    // Two hits (each shows its own subject) that only the other part's subject stands between: one
    // line, of the first.
    let [repeated, new] = lines(&[(0, 0), (3, 3), (1, 1), (1, 1)], &third);
    assert_eq!(repeated, [(3, vec![3])]);
    assert_eq!(new, [(0, vec![0, 1, 1])]);
    let [repeated, new] = lines(&[(0, 0), (3, 3), (1, 1)], &[true, true]);
    assert_eq!(repeated, [(0, vec![0, 1])]);
    assert_eq!(new, [(3, vec![3])]);
    // One hit of the report, whose middle subject alone is in the other part: the two others are
    // neighbours that do not match, a line each.
    let chain = [(1, 1), (1, 0), (1, 2)];
    let [repeated, new] = lines(&chain, &[true]);
    assert_eq!(repeated, [(1, vec![0])]);
    assert_eq!(new, [(1, vec![1]), (1, vec![2])]);
    // In one part, each matches the one before it: one line (`Match` is asked of the line's last
    // HSP, not of its first).
    let [repeated, new] = lines(&chain, &[]);
    assert!(repeated.is_empty());
    assert_eq!(new, [(1, vec![1, 0, 2])]);
}

// As `the_two_part_lines_join_the_neighbours_of_a_part_whose_ids_match`, of the answers made from
// the rows: the refusals' described subjects, the model of the loads and the writer's group agree,
// so a subject that only continues a line is not loaded by it, and two lines of one hit load two.
#[test]
fn the_lines_of_a_part_load_the_subjects_of_their_first_hsps() {
    use super::super::hit_sort::{HspScores, ReportSort};
    let matching = |a: u32, b: u32| matches!((a, b), (0, 1 | 2) | (1 | 2, 0));
    let read = |subjects: &[u32], found: &[bool]| {
        let rows: Vec<PairwiseHit> = subjects.iter().map(|&own| hit(0, own, 100)).collect();
        let reading = crate::report::pairwise::PairwiseReading {
            sort: ReportSort::default(),
            joining_sorts: [None; 2],
            shown: crate::report::db_subject::Shown {
                descriptions: 500,
                alignments: 0,
            },
        };
        let model = QueryGroup::read_order(
            rows.iter().map(|row| (row.hit.s_idx, row)),
            |row| HspScores::of(row),
            (matching, matching),
            SortReread::BY_SUBJECTS,
            reading,
            false,
            Some(found),
        );
        let joins = (matching, matching);
        let writer = writer_reads(&rows, joins, reading, false, Some(found));
        assert_eq!(model, writer);
        let none = |_: u32, _: u32| false;
        // The writer joins no two sequences before a sort that are not copies of one record, and
        // its lines are the same.
        for joins in [
            &matching as &dyn Fn(u32, u32) -> bool,
            &none as &dyn Fn(u32, u32) -> bool,
        ] {
            let described = crate::report::pairwise::blastp_described_subjects(
                (reading.sort, false),
                Some(found),
                500,
                0,
                &rows,
                (joins, matching),
            );
            let lines = model.described.iter();
            let lines: Vec<u32> = lines.map(|&(h, at)| model.hits[h][at] as u32).collect();
            assert_eq!(described, lines);
        }
        (model.described.clone(), model.subjects())
    };
    // `gb|X|`, another sequence, `gb|X.1|`: the second and the third are hits 1 and 2.
    let third = [false, false, false, true];
    assert_eq!(read(&[0, 3, 1], &third), (vec![(1, 0), (0, 0)], vec![3, 0]));
    // `gb|X.1|`, `gb|X|` (found before), `gb|X.2|`, one hit: a line of `gb|X|`, then two of the new
    // part.
    assert_eq!(
        read(&[1, 0, 2], &[true]),
        (vec![(0, 1), (0, 0), (0, 2)], vec![0, 1, 2])
    );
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
    write_serial(
        &mut serial,
        &marks,
        0,
        &by_query,
        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
        None,
        None,
    )
    .unwrap();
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
                    SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(
                        &titles,
                    )),
                    None,
                    None,
                )
                .unwrap();
                write_parallel_with(
                    &mut parallel_windows,
                    &marks,
                    window.start,
                    &window_by_query,
                    SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(
                        &titles,
                    )),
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
    assert!(write_serial(
        &mut serial,
        &marks,
        0,
        &by_query,
        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
        None,
        None
    )
    .is_err());
    crate::utils::threading::with_search_pool(4, "test", |pool| {
        for piece_bytes in [1, 900, usize::MAX] {
            let mut parallel = Vec::new();
            let result = write_parallel_with(
                &mut parallel,
                &marks,
                0,
                &by_query,
                SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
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
            write_serial(
                &mut chunks,
                &marks,
                0,
                &by_query,
                SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
                None,
                None,
            )
            .unwrap();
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
                            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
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

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1096-1131
// After a sort the description table and `PruneSeqalign` read the hits again from the flat
// Seq-align set, each Seq-align against the one before: a group joins the hit before it where
// its first HSP continues that one's last, chains of such groups are one hit, and an HSP inside a
// group that does not continue the one before it starts a new hit.
#[test]
fn read_sorted_hits_joins_and_splits_by_each_hsp_against_the_one_before() {
    let hsps: HashMap<u32, Vec<usize>> = [
        (1, vec![10]),
        (2, vec![20, 21]),
        (3, vec![30]),
        (4, vec![40]),
        (5, vec![50]),
    ]
    .into_iter()
    .collect();
    let read = |order: &[u32], continues: &dyn Fn(usize, usize) -> bool| {
        read_sorted_hits(
            order,
            |group| hsps[&group].len(),
            |(before, b), (group, k)| continues(hsps[&before][b], hsps[&group][k]),
        )
    };
    // Inside a group every HSP continues; 21 -> 30 and 30 -> 40 too: groups 2, 3, 4 are one hit.
    let joined =
        |last: usize, first: usize| matches!((last, first), (20, 21) | (21, 30) | (30, 40));
    assert_eq!(
        read(&[1, 2, 3, 4, 5], &joined),
        Some(vec![
            vec![(1, 0..1)],
            vec![(2, 0..2), (3, 0..1), (4, 0..1)],
            vec![(5, 0..1)],
        ])
    );
    // 21 does not continue 20: group 2 is two hits, the second joined by group 3.
    let split = |last: usize, first: usize| matches!((last, first), (21, 30));
    assert_eq!(
        read(&[1, 2, 3], &split),
        Some(vec![
            vec![(1, 0..1)],
            vec![(2, 0..1)],
            vec![(2, 1..2), (3, 0..1)]
        ])
    );
    // Each hit one whole group: the groups stand (`None`).
    assert_eq!(
        read(&[1, 2, 3], &|last, first| last / 10 == first / 10),
        None
    );
}

// The hits are written down only from the first HSP that regroups (review r2 L2 of WQA D63-sh1):
// the groups before it stand as whole hits, the group's HSPs before a split stay one hit, and
// the result is the one of a list kept from the first HSP on, wherever that HSP is.
#[test]
fn read_sorted_hits_gives_the_same_hits_wherever_the_first_regroup_falls() {
    let hsps: HashMap<u32, Vec<usize>> = [
        (1, vec![10, 11]),
        (2, vec![20, 21]),
        (3, vec![30, 31]),
        (9, vec![]),
    ]
    .into_iter()
    .collect();
    let read = |order: &[u32], continues: &dyn Fn(usize, usize) -> bool| {
        read_sorted_hits(
            order,
            |group| hsps[&group].len(),
            |(before, b), (group, k)| continues(hsps[&before][b], hsps[&group][k]),
        )
    };
    let in_group = |last: usize, first: usize| last / 10 == first / 10;
    // No HSP regroups: nothing is written down (`None`).
    assert_eq!(read(&[1, 2, 3], &in_group), None);
    // The first group splits: no group stands before it.
    assert_eq!(
        read(&[1, 2, 3], &|last, first| in_group(last, first)
            && (last, first) != (10, 11)),
        Some(vec![
            vec![(1, 0..1)],
            vec![(1, 1..2)],
            vec![(2, 0..2)],
            vec![(3, 0..2)],
        ])
    );
    // A middle group joins the one before it, or splits.
    assert_eq!(
        read(&[1, 2, 3], &|last, first| in_group(last, first)
            || (last, first) == (11, 20)),
        Some(vec![vec![(1, 0..2), (2, 0..2)], vec![(3, 0..2)]])
    );
    assert_eq!(
        read(&[1, 2, 3], &|last, first| in_group(last, first)
            && (last, first) != (20, 21)),
        Some(vec![
            vec![(1, 0..2)],
            vec![(2, 0..1)],
            vec![(2, 1..2)],
            vec![(3, 0..2)],
        ])
    );
    // The last group joins the one before it, or splits.
    assert_eq!(
        read(&[1, 2, 3], &|last, first| in_group(last, first)
            || (last, first) == (21, 30)),
        Some(vec![vec![(1, 0..2)], vec![(2, 0..2), (3, 0..2)]])
    );
    assert_eq!(
        read(&[1, 2, 3], &|last, first| in_group(last, first)
            && (last, first) != (30, 31)),
        Some(vec![
            vec![(1, 0..2)],
            vec![(2, 0..2)],
            vec![(3, 0..1)],
            vec![(3, 1..2)],
        ])
    );
    // A group without HSPs before the first regroup makes no hit, as it makes none after it.
    assert_eq!(
        read(&[9, 1, 2, 9, 3], &|last, first| in_group(last, first)
            || (last, first) == (11, 20)),
        Some(vec![vec![(1, 0..2), (2, 0..2)], vec![(3, 0..2)]])
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3064-3099
// `blast_formatter`'s runs 0 and 2 of one subject id, which `-sorthits 1` (bit score) puts next
// to each other, are one hit: its line and its count for `-num_alignments`, in the writer's group
// and in each model of its reads (`sorted_reads`, `read_order`); ids that `Match` without being
// equal (`A.1` and `A`, no version) join too, runs of ids that do not `Match` (`A.1` and `A.2`),
// or a report without ids whose subjects do not join, stay two.
#[test]
fn a_sort_that_puts_two_runs_of_one_id_together_makes_them_one_hit() {
    let versioned = |accession: &[u8], version: Option<i32>| {
        crate::seqid::ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            name: None,
            accession: Some(accession.to_vec()),
            release: None,
            version,
        })
    };
    let id = |accession: &[u8]| versioned(accession, None);
    let rows: Vec<PairwiseHit> = [(0, 90.0), (1, 10.0), (2, 50.0)]
        .iter()
        .map(|&(s_idx, bits)| {
            let mut row = hit(0, s_idx, 100);
            row.hit.bit_score = bits;
            row
        })
        .collect();
    let query_hits: Vec<(HspIndex, &PairwiseHit)> = rows.iter().enumerate().collect();
    let sort = super::super::hit_sort::ReportSort {
        hits: Some(1),
        hsps: None,
    };
    let group_of = |ids: &[SeqAlignIds], joins: fn(u32, u32) -> bool| {
        QueryGroup::sorted(
            &query_hits,
            SubjectTitles::NONE,
            (joins, joins),
            sort,
            (
                false,
                crate::report::hit_sort::GivenScores::NONE,
                SortReread::Read(ids),
            ),
        )
        .unwrap()
    };
    let same = [(0, id(b"A")), (1, id(b"B")), (2, id(b"A"))].map(SeqAlignIds::from);
    let group = group_of(&same, |_, _| false);
    assert_eq!(group.subject_order, vec![0, 1]);
    assert_eq!(group.subject_hit_indices[&0], vec![0, 2]);
    assert!(!group.shows_several(HitKey::of_subject(0), 0));
    assert_eq!(group.aligned(1), &[0]);
    // The model of the reads reads the same hits.
    let scores: Vec<_> = rows
        .iter()
        .map(super::super::hit_sort::HspScores::of)
        .collect();
    let (groups, _) =
        QueryGroup::sorted_reads(&[0, 1, 2], &scores, SortReread::Read(&same), sort, false)
            .unwrap();
    assert_eq!(groups, vec![vec![0, 2], vec![1]]);
    let reads_of = |ids: &[SeqAlignIds], alignments: usize| {
        let reading = crate::report::pairwise::PairwiseReading {
            sort,
            joining_sorts: [None; 2],
            shown: crate::report::db_subject::Shown {
                descriptions: 500,
                alignments,
            },
        };
        let rows = rows.iter().map(|row| (row.hit.s_idx, row));
        let scores = |row: &&PairwiseHit| super::super::hit_sort::HspScores::of(row);
        let none = |_: u32, _: u32| false;
        QueryGroup::read_order(
            rows,
            scores,
            (none, none),
            SortReread::Read(ids),
            reading,
            false,
            None,
        )
    };
    let reads = reads_of(&same, 1);
    assert_eq!(reads.hits, vec![vec![0, 2], vec![1]]);
    assert_eq!((reads.described, reads.aligned), (vec![(0, 0), (1, 0)], 1));
    // `A.1` `Match`es `A` (no version): one hit; `A.1` and `A.2` do not: two.
    let (a1, a2) = (versioned(b"A", Some(1)), versioned(b"A", Some(2)));
    let unversioned = [(0, a1.clone()), (1, id(b"B")), (2, id(b"A"))].map(SeqAlignIds::from);
    assert_eq!(
        group_of(&unversioned, |_, _| false).subject_order,
        vec![0, 1]
    );
    assert_eq!(reads_of(&unversioned, 1).hits, vec![vec![0, 2], vec![1]]);
    let two_versions = [(0, a1), (1, id(b"B")), (2, a2)].map(SeqAlignIds::from);
    assert_eq!(
        group_of(&two_versions, |_, _| false).subject_order,
        vec![0, 2, 1]
    );
    assert_eq!(
        reads_of(&two_versions, 1).hits,
        vec![vec![0], vec![2], vec![1]]
    );
    // Ids that do not `Match`: two hits, even where the subjects would join.
    let other = [(0, id(b"A")), (1, id(b"B")), (2, id(b"C"))].map(SeqAlignIds::from);
    let joins_0_2: fn(u32, u32) -> bool = |before, s_idx| (before, s_idx) == (0, 2);
    assert_eq!(group_of(&other, joins_0_2).subject_order, vec![0, 2, 1]);
    // No ids (a search): the subjects' `rejoins` decide.
    assert_eq!(group_of(&[], |_, _| false).subject_order, vec![0, 2, 1]);
    assert_eq!(group_of(&[], joins_0_2).subject_order, vec![0, 1]);
    // Subjects that the grouping before the sort does not join (two database sequences that are
    // not copies of one record, whose Seq-align ids match: line WQA D63-sh1, DBID pv6) join in
    // the reread after it.
    let rejoined = QueryGroup::sorted(
        &query_hits,
        SubjectTitles::NONE,
        (|_, _| false, joins_0_2),
        sort,
        (
            false,
            crate::report::hit_sort::GivenScores::NONE,
            SortReread::BY_SUBJECTS,
        ),
    );
    assert_eq!(rejoined.unwrap().subject_hit_indices[&0], vec![0, 2]);
    // Without a sort nothing is read again.
    let unsorted = QueryGroup::sorted(
        &query_hits,
        SubjectTitles::NONE,
        (joins_0_2, joins_0_2),
        Default::default(),
        (
            false,
            crate::report::hit_sort::GivenScores::NONE,
            SortReread::Read(&same),
        ),
    );
    assert_eq!(unsorted.unwrap().subject_order, vec![0, 1, 2]);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1096-1131
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1014-1040
// One subject's run `[X.1, X, X.2]` (`X` without a version `Match`es both, `X.1` and `X.2` do not
// `Match`), which `-sorthsps 1` (bit score) orders `X.1, X.2, X`: NCBI's readers compare each
// Seq-align with the one before it, inside the sort's hit too, so the subject is two hits (two
// description lines, two headings, `-num_alignments 1` shows `X.1`'s HSP alone). The writer's
// group and both models of its reads (`sorted_reads`, `read_order`) split it alike; a search
// (no ids) keeps it one hit (review r1 of line WQA D63-sh1, M1; rows `pw0_rv_split_sp1*`).
#[test]
fn a_sort_that_puts_an_hsp_after_one_whose_id_it_does_not_match_splits_the_hit() {
    let versioned = |version: Option<i32>| {
        crate::seqid::ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            name: None,
            accession: Some(b"X".to_vec()),
            release: None,
            version,
        })
    };
    let rows: Vec<PairwiseHit> = [90.0, 10.0, 50.0]
        .iter()
        .map(|&bits| {
            let mut row = hit(0, 0, 100);
            row.hit.bit_score = bits;
            row
        })
        .collect();
    let query_hits: Vec<(HspIndex, &PairwiseHit)> = rows.iter().enumerate().collect();
    let sort = super::super::hit_sort::ReportSort {
        hits: None,
        hsps: Some(1),
    };
    let ids = [
        (0, versioned(Some(1))),
        (1, versioned(None)),
        (2, versioned(Some(2))),
    ]
    .map(SeqAlignIds::from);
    let none = |_: u32, _: u32| false;
    let group = QueryGroup::sorted(
        &query_hits,
        SubjectTitles::NONE,
        (none, none),
        sort,
        (
            false,
            crate::report::hit_sort::GivenScores::NONE,
            SortReread::Read(&ids),
        ),
    )
    .unwrap();
    let order = group.subject_order.clone();
    assert_eq!(order.len(), 2);
    assert_eq!(order[0], 0);
    assert_ne!(order[1], order[0]);
    assert_eq!((group.subject(order[0]), group.subject(order[1])), (0, 0));
    assert_eq!(group.subject_hit_indices[&order[0]], vec![0]);
    assert_eq!(group.subject_hit_indices[&order[1]], vec![2, 1]);
    assert!(group.shows_several(order[1], 0));
    assert_eq!(group.aligned(1), &order[..1]);
    assert_eq!(group.described(500), &order[..]);
    // The model of the reads reads the same hits.
    let scores: Vec<_> = rows
        .iter()
        .map(super::super::hit_sort::HspScores::of)
        .collect();
    let (groups, _) =
        QueryGroup::sorted_reads(&[0, 0, 0], &scores, SortReread::Read(&ids), sort, false).unwrap();
    assert_eq!(groups, vec![vec![0], vec![2, 1]]);
    let reading = crate::report::pairwise::PairwiseReading {
        sort,
        joining_sorts: [None; 2],
        shown: crate::report::db_subject::Shown {
            descriptions: 500,
            alignments: 1,
        },
    };
    let reads_of = |ids: &[SeqAlignIds]| {
        let rows = rows.iter().map(|row| (row.hit.s_idx, row));
        let scores = |row: &&PairwiseHit| super::super::hit_sort::HspScores::of(row);
        let none = |_: u32, _: u32| false;
        QueryGroup::read_order(
            rows,
            scores,
            (none, none),
            SortReread::Read(ids),
            reading,
            false,
            None,
        )
    };
    // Each hit shows the subject: a split hit repeats it.
    let reads = reads_of(&ids);
    assert_eq!(reads.hits, vec![vec![0], vec![0]]);
    assert_eq!((reads.described, reads.aligned), (vec![(0, 0), (1, 0)], 1));
    // No ids (a search): one hit.
    let search = QueryGroup::sorted(
        &query_hits,
        SubjectTitles::NONE,
        (none, none),
        sort,
        (
            false,
            crate::report::hit_sort::GivenScores::NONE,
            SortReread::BY_SUBJECTS,
        ),
    );
    assert_eq!(search.unwrap().subject_order, vec![0]);
    assert_eq!(reads_of(&[]).hits, vec![vec![0]]);
}

/// Whether each subject `s` (one HSP each, `skips`: every HSP skipped before the heading) of a
/// group continues the alignment the display showed last (`QueryGroup::display_before`, counting
/// the headings and not, which agree), where its
/// Seq-align id is `ids[s]` (`None`: its load throws, `HeadingStarts::Never`) and its heading
/// starts `starts[s]`; two ids match where `compare` finds them the same, as
/// `pairwise::seq_align_ids_match` asks.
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
    let group = QueryGroup::new(
        &query_hits,
        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(
            &titles(),
        )),
        |_, _| false,
    )
    .unwrap();
    let starts_of = |_: HitKey, s: u32| {
        let s = s as usize;
        match ids[s] {
            None => HeadingStarts::Never,
            Some(_) => starts[s],
        }
    };
    let same_ids = |(_, a): HspOfSubject, (_, b): HspOfSubject| same_ids(a, b);
    (0..ids.len())
        .map(|s| {
            let before = |ranked| group.display_before((s, 0), ranked, same_ids, starts_of);
            assert_eq!(before(false).shown_last, before(true).shown_last);
            before(false).continues((s as u32, s), same_ids)
        })
        .collect()
}

// Review 1 of item 6h-D, H-1 (showalign.cpp:1971-1972): NCBI compares each Seq-align's own id
// with the last shown one's (`CSeq_id::Match`): `blast_formatter`'s two runs of one sequence
// under `gb|AB000011.1|` and `gi|900011`, around a Seq-align that no Bioseq holds or next to
// each other after `-sorthits`, are two headings; under one id the second follows the first
// (`AlignmentDisplay`, the one owner of NCBI's `previousId`).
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

/// The HSPs of hits of one HSP or more, each HSP its subject and whether it is skipped before the
/// display (`PairwiseHit::skips_pairwise_hsp`).
fn hits_of(hits: &[&[(u32, bool)]]) -> Vec<Vec<PairwiseHit>> {
    hits.iter()
        .map(|hsps| {
            hsps.iter()
                .map(|&(s_idx, skipped)| {
                    let mut hit = hit(0, s_idx, 10);
                    if skipped {
                        hit.edge = crate::report::pairwise::PairwiseEdge::QueryLeftOfRecord;
                    }
                    hit
                })
                .collect()
        })
        .collect()
}

/// The group of the hits `owned` as a sort's reread leaves them: each its own key, the HSPs of any
/// subjects, in one order of the query's HSPs.
fn group_of(owned: &[Vec<PairwiseHit>]) -> QueryGroup<'_> {
    let firsts: Vec<(HspIndex, &PairwiseHit)> =
        owned.iter().map(|hsps| &hsps[0]).enumerate().collect();
    let mut group = QueryGroup::new(&firsts, SubjectTitles::NONE, |_, _| false).unwrap();
    group.retitled = true;
    let mut index = 0;
    group.subject_order = (0..owned.len() as u32).map(HitKey).collect();
    group.subject_hits.clear();
    group.subject_hit_indices.clear();
    for (&key, hsps) in group.subject_order.iter().zip(owned) {
        group.subject_hits.insert(key, hsps.iter().collect());
        let indices = (index..index + hsps.len()).collect();
        group.subject_hit_indices.insert(key, indices);
        index += hsps.len();
    }
    group
}

/// The displays over hits of one HSP or more, each HSP (its subject, whether it is skipped before
/// the display), whose subjects' ids match where `same` says (one subject's always do) and whose
/// headings start `starts[subject]`: the HSPs that have a heading and its rank. Each HSP's display
/// is asked as a part of the report that starts there asks it (`QueryGroup::display_before`,
/// counting the headings and not), and must be the one that the HSPs before it leave.
fn headings(
    hits: &[&[(u32, bool)]],
    same: impl Fn(u32, u32) -> bool,
    starts: &[HeadingStarts],
) -> Vec<Option<usize>> {
    let same_ids = |(a, _): HspOfSubject, (b, _): HspOfSubject| a == b || same(a, b);
    let starts_of = |_: HitKey, s_idx: u32| starts[s_idx as usize];
    let owned = hits_of(hits);
    let group = group_of(&owned);
    let mut serial = AlignmentDisplay::new();
    let (mut made, mut index) = (Vec::new(), 0);
    for (position, hsps) in hits.iter().enumerate() {
        for (at, &(s_idx, skipped)) in hsps.iter().enumerate() {
            let before = |ranked| group.display_before((position, at), ranked, same_ids, starts_of);
            assert_eq!(before(true), serial, "hit {position}, HSP {at}");
            assert_eq!(before(false).shown_last, serial.shown_last);
            let rank = serial.rank();
            let hsp = (s_idx, index);
            let heading = !skipped && serial.next(hsp, same_ids, starts[s_idx as usize]);
            made.push(heading.then_some(rank));
            index += 1;
        }
    }
    made
}

/// The sections of a report whose alignments ask the display as the reports do
/// (`pairwise::write_subject_part`) and write a line for each heading, with its rank where the
/// report is `ranked` (`-html`), and for each HSP.
struct Displayed<'a, F> {
    same: F,
    starts: &'a [HeadingStarts],
    ranked: bool,
}

impl<F: Fn(u32, u32) -> bool + Sync> QuerySections for Displayed<'_, F> {
    fn num_alignments(&self) -> usize {
        usize::MAX
    }

    fn line_length(&self) -> usize {
        crate::report::pairwise::DEFAULT_LINE_LENGTH
    }

    fn sort(&self) -> (crate::report::hit_sort::ReportSort, bool) {
        (crate::report::hit_sort::ReportSort::default(), false)
    }

    fn head<W: crate::report::ostream::ReportWrite>(
        &self,
        _writer: &mut W,
        _q_idx: usize,
        _group: Option<&QueryGroup<'_>>,
        _place: ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        Ok(())
    }

    fn subject<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        _probe: Option<&mut FormatProbe<'_>>,
        group: &QueryGroup<'_>,
        key: HitKey,
        part: std::ops::Range<usize>,
        display: &mut DisplayAt,
        _place: ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let same_ids = |(a, _): HspOfSubject, (b, _): HspOfSubject| a == b || (self.same)(a, b);
        let starts = |s_idx: u32| self.starts[s_idx as usize];
        let display = display.known(|position| {
            let place = (position, part.start);
            group.display_before(place, self.ranked, same_ids, |_, s_idx| starts(s_idx))
        });
        for at in part {
            let hit = group.subject_hits[&key][at];
            let own = (hit.hit.s_idx, group.subject_hit_indices[&key][at]);
            let rank = if self.ranked { display.rank() } else { 0 };
            if !hit.skips_pairwise_hsp() && display.next(own, same_ids, starts(own.0)) {
                writeln!(writer, "heading {} rank {rank}", own.0)?;
            }
            writeln!(writer, "hsp {}", own.1)?;
        }
        Ok(())
    }

    fn view(&self) -> crate::report::pairwise::PairwiseView {
        crate::report::pairwise::PairwiseView::Pairwise
    }

    fn foot<W: crate::report::ostream::ReportWrite>(
        &self,
        _writer: &mut W,
        _q_idx: usize,
    ) -> io::Result<()> {
        Ok(())
    }
}

/// The headings that `format_piece` writes of `hits` (as `headings` takes them), without and with
/// their ranks: the alignments in one piece, which must be what they are in the pieces of every
/// set of cuts, each after an HSP as `pieces` cuts, the end of a hit too.
fn piece_headings(
    hits: &[&[(u32, bool)]],
    same: impl Fn(u32, u32) -> bool + Sync,
    starts: &[HeadingStarts],
) -> [String; 2] {
    let owned = hits_of(hits);
    let group = group_of(&owned);
    // The places after each HSP.
    let ends: Vec<(usize, usize)> = (0..hits.len())
        .flat_map(|position| (1..=hits[position].len()).map(move |end| (position, end)))
        .collect();
    let inner = ends.len() - 1;
    [false, true].map(|ranked| {
        let sections = Displayed {
            same: &same,
            starts,
            ranked,
        };
        let report = |cuts: u32| {
            let mut bytes = Vec::new();
            let mut start = (0, 0);
            for (at, &end) in ends.iter().enumerate() {
                if at < inner && cuts & (1 << at) == 0 {
                    continue;
                }
                let piece = Piece {
                    query: 0,
                    part: Part::Alignments(start, end),
                    estimate: 0,
                };
                let formatted = format_piece(&sections, Some(&group), piece, (false, false));
                formatted.result.unwrap();
                bytes.extend_from_slice(&formatted.buffer.bytes);
                start = end;
            }
            String::from_utf8(bytes).unwrap()
        };
        let whole = report(0);
        for cuts in 1..1 << inner {
            assert_eq!(report(cuts), whole, "ranked {ranked}, cuts {cuts:#b}");
        }
        whole
            .lines()
            .filter(|line| line.starts_with("heading"))
            .collect::<Vec<_>>()
            .join("; ")
    })
}

// Review R-2271g, L3: the display before each HSP of a hit longer than what is read again for a
// part that starts inside it (`HitDisplays::STEP`), also just before, at and past each kept place.
#[test]
fn a_long_hit_has_the_display_before_each_of_its_hsps() {
    use HeadingStarts::{EachAlignment, Once};
    let step = super::HitDisplays::STEP;
    // Every fourth HSP is skipped; the others are two subjects' in turn, which do not match.
    let long = |len: usize| -> Vec<(u32, bool)> {
        (0..len)
            .map(|at| ((at / 3 % 2) as u32, at % 4 == 1))
            .collect()
    };
    for len in [step - 1, step, step + 1, 2 * step, 2 * step + 7] {
        let hits = [&long(3)[..], &long(len)[..], &[(1, false), (2, false)][..]];
        for starts in [[Once; 3], [Once, EachAlignment, Once]] {
            let made = headings(&hits, |_, _| false, &starts);
            let ranks: Vec<usize> = made.iter().filter_map(|&rank| rank).collect();
            assert_eq!(ranks, (1..=ranks.len()).collect::<Vec<_>>());
            assert!(ranks.len() > len / 4, "{len}");
        }
    }
}

// Review R-2271g, H1: a piece that starts at the end of a hit writes the next hit first, so the
// display it starts with counts the headings of the hit before, and the HSP shown last can be that
// hit's: of `X.1`, another sequence and `X` the third has its heading, of rank 3, wherever the
// report is cut.
#[test]
fn a_piece_of_any_cut_starts_with_the_display_before_its_first_hsp() {
    use HeadingStarts::{EachAlignment, Never, Once};
    // The subjects 0 `X.1` and 2 `X` match, and 3 with 0 only; 1 is another sequence.
    let same = |a: u32, b: u32| matches!((a.min(b), a.max(b)), (0, 2 | 3));
    let of =
        |hits: &[&[(u32, bool)]], other| piece_headings(hits, same, &[Once, other, Once, Once]);
    let hits: [&[(u32, bool)]; 4] = [&[(0, false)], &[(1, false)], &[(2, false)], &[(1, false)]];
    assert_eq!(
        of(&hits, Once),
        [
            "heading 0 rank 0; heading 1 rank 0; heading 2 rank 0; heading 1 rank 0",
            "heading 0 rank 1; heading 1 rank 2; heading 2 rank 3; heading 1 rank 4"
        ]
    );
    // The hit between is skipped; the last one is shown, or its load throws.
    let hits: [&[(u32, bool)]; 4] = [&[(0, false)], &[(1, true)], &[(2, false)], &[(1, false)]];
    assert_eq!(of(&hits, Once)[1], "heading 0 rank 1; heading 1 rank 2");
    assert_eq!(of(&hits, Never)[1], "heading 0 rank 1");
    // Hits of several HSPs, some skipped, cut at their ends and inside them; the last hit's second
    // HSP is of an id that matches the first's and not the one shown last.
    let hits: [&[(u32, bool)]; 5] = [
        &[(0, true), (0, false), (0, false)],
        &[(1, true), (1, false), (1, true)],
        &[(1, true)],
        &[(2, false), (0, true), (0, false)],
        &[(3, false), (2, false)],
    ];
    assert_eq!(
        of(&hits, Once)[1],
        "heading 0 rank 1; heading 1 rank 2; heading 2 rank 3; heading 2 rank 4"
    );
    assert_eq!(of(&hits, Never)[1], "heading 0 rank 1; heading 2 rank 2");
    // Each heading that throws counts, in the hit that a piece ends with too.
    assert_eq!(
        of(&hits, EachAlignment)[1],
        "heading 0 rank 1; heading 1 rank 2; heading 2 rank 3"
    );
}

// Line WQA item D63-sh1-retry (showalign.cpp:1941-1984): before each HSP of a hit the display
// stands where the HSPs before it leave it. A heading that throws (`EachAlignment`) is one more
// start (NCBI's `m_cur_align`), a load that throws (`Never`) none; both leave the next HSP to try
// its own subject's heading. After one that is made, the HSPs whose ids match have none, and an
// HSP skipped before the display (`skips_pairwise_hsp`) tries none.
#[test]
fn each_hsp_tries_its_own_subject_s_heading_until_one_is_made() {
    use HeadingStarts::{EachAlignment, Never, Once};
    let starts = [Never, EachAlignment, Once, EachAlignment];
    let hit = [
        (0, false),
        (1, false),
        (1, true),
        (1, false),
        (2, false),
        (3, false),
    ];
    assert_eq!(
        headings(&[&hit], |_, _| true, &starts),
        [None, Some(1), None, Some(2), Some(3), None]
    );
}

// Review R-2271f, H1 (showalign.cpp:1941-1984): NCBI compares an HSP's id with that of the HSP it
// showed last, not with that of the hit's heading. The ids `X.1`, `X` and `X.2` `Match` in a chain
// only: where a sort makes one hit of them, the display that shows `X` writes one heading, and the
// one that skips `X`, or whose heading or load of `X` throws, a second at `X.2`, one rank on.
#[test]
fn an_hsp_whose_id_does_not_match_the_last_shown_one_s_has_a_second_heading_in_the_hit() {
    use HeadingStarts::{EachAlignment, Never, Once};
    // The subjects 0 `X.1`, 1 `X`, 2 `X.2`.
    let chain = |a: u32, b: u32| a.abs_diff(b) == 1;
    let hit = |skipped| [(0, false), (1, skipped), (2, false), (2, false)];
    let of = |skipped, x| headings(&[&hit(skipped)], chain, &[Once, x, Once]);
    assert_eq!(of(false, Once), [Some(1), None, None, None]);
    assert_eq!(of(true, Once), [Some(1), None, Some(2), None]);
    // A load that throws leaves the id shown last as it was. A heading is not tried at an HSP
    // whose id matches, so one that would throw is not: `X` is shown.
    assert_eq!(of(false, Never), [Some(1), None, Some(2), None]);
    assert_eq!(of(false, EachAlignment), [Some(1), None, None, None]);
    // The first heading throws: `X` has its own, and `X.2` follows it.
    assert_eq!(
        headings(&[&hit(false)], chain, &[EachAlignment, Once, Once]),
        [Some(1), Some(2), None, None]
    );
}

// Review R-2271f, M1 (showalign.cpp:1941-1984): the id shown last holds across hits. A hit of
// which the display shows nothing, between two whose ids match, leaves the later one without a
// heading; one it shows, or a heading that it starts, does not.
#[test]
fn a_hit_after_one_not_shown_continues_the_hit_before_it() {
    use HeadingStarts::{EachAlignment, Never, Once};
    // The subjects 0 `X.1` and 2 `X` match; 1 is another sequence.
    let same = |a: u32, b: u32| a.abs_diff(b) == 2;
    let of = |skipped, other| {
        let hits: [&[(u32, bool)]; 3] = [
            &[(0, false), (0, false)],
            &[(1, skipped), (1, skipped)],
            &[(2, false), (0, false)],
        ];
        headings(&hits, same, &[Once, other, Once])
    };
    let (one, none) = (Some(1), None);
    assert_eq!(of(false, Once), [one, none, Some(2), none, Some(3), none]);
    assert_eq!(of(true, Once), [one, none, none, none, none, none]);
    assert_eq!(of(false, Never), [one, none, none, none, none, none]);
    // Each heading that throws is a start, so the rank goes on.
    assert_eq!(
        of(false, EachAlignment),
        [one, none, Some(2), Some(3), none, none]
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

// Line DBID item s7v: a search's hits are read again after the sort by the subjects of the HSPs
// next to each other, also inside a hit that the grouping before the sort made (NCBI's
// `previous_id`, showdefline.cpp:1096-1131): the chain `gb|X.1|` (0), `gb|X|` (1), `gb|X.2|` (2)
// is one hit before it (0 matches 1, 1 matches 2), and two where the sort puts 2's HSP right
// after 0's. Each hit is named by its first HSP's subject.
#[test]
fn a_sort_splits_a_search_s_chain_of_records_where_two_do_not_match() {
    let read = |subjects: &[(u32, f64)], hits, hsps| -> Vec<(u32, Vec<HspIndex>)> {
        let rows: Vec<PairwiseHit> = subjects
            .iter()
            .map(|&(s_idx, bits)| {
                let mut row = hit(0, s_idx, 10);
                row.hit.bit_score = bits;
                row
            })
            .collect();
        let indexed: Vec<(HspIndex, &PairwiseHit)> = rows.iter().enumerate().collect();
        let chain: fn(u32, u32) -> bool = |a, b| a.abs_diff(b) == 1;
        let sort = crate::report::hit_sort::ReportSort { hits, hsps };
        let group = QueryGroup::sorted(
            &indexed,
            SubjectTitles::NONE,
            (chain, chain),
            sort,
            (
                false,
                crate::report::hit_sort::GivenScores::NONE,
                SortReread::BY_SUBJECTS,
            ),
        )
        .unwrap();
        let reading = crate::report::pairwise::PairwiseReading {
            sort,
            shown: crate::report::db_subject::Shown {
                descriptions: 500,
                alignments: 500,
            },
            joining_sorts: [None; 2],
        };
        let model = QueryGroup::read_order(
            rows.iter().map(|row| (row.hit.s_idx, row)),
            |row| crate::report::hit_sort::HspScores::of(row),
            (chain, chain),
            SortReread::BY_SUBJECTS,
            reading,
            false,
            None,
        );
        assert_eq!(
            model,
            writer_reads(&rows, (chain, chain), reading, false, None)
        );
        group
            .subject_order
            .iter()
            .map(|&key| {
                (
                    group.description_subject(key),
                    group.subject_hit_indices[&key].clone(),
                )
            })
            .collect()
    };
    let chain = [(0, 60.0), (1, 40.0), (2, 50.0)];
    assert_eq!(read(&chain, None, None), [(0, vec![0, 1, 2])]);
    // Split: 2 after 0 starts a hit, which 1 continues.
    assert_eq!(read(&chain, None, Some(1)), [(0, vec![0]), (2, vec![2, 1])]);
    // Lead: the sort puts another record's HSP first in the hit, which it names.
    assert_eq!(
        read(&[(0, 50.0), (1, 60.0)], None, Some(1)),
        [(1, vec![1, 0])]
    );
    // Join: 3 kept the records apart; after the sort they follow each other.
    assert_eq!(
        read(&[(0, 50.0), (3, 40.0), (1, 60.0)], Some(1), None),
        [(1, vec![2, 0]), (3, vec![1])]
    );
}

// Line DBID item s7v (fix round 1, row db.x7.s7.v.dl.t1.it2.f0): deltablast
// `-num_iterations 2` on `gb|X.1| A, gb|X.2| B, gb|X| M` (each Matches `gb|X|`, not each other):
// round 2's Seq-aligns A (found before) then M (new) make the line A in the first part and the
// line M in the new part, M's own (NCBI BLAST+ 2.17.0: `AAA00001 M`), though M joins A's hit in
// the alignments; and two subjects found before around a new one that Matches both stay two
// lines where they do not Match each other.
#[test]
fn a_part_groups_its_lines_by_its_own_hsps() {
    let (a, b, m) = (0, 1, 2);
    let joins = |previous: u32, s_idx: u32| previous == m || s_idx == m;
    let found = [true, true, false];
    let [repeated, new] = two_part_lines([(a, a), (a, m)], |&own| own, 500, &found, joins);
    assert_eq!(repeated, [(a, vec![a])]);
    assert_eq!(new, [(a, vec![m])]);
    let [repeated, new] = two_part_lines([(a, a), (a, m), (a, b)], |&own| own, 500, &found, joins);
    assert_eq!(repeated, [(a, vec![a]), (a, vec![b])]);
    assert_eq!(new, [(a, vec![m])]);
    let [repeated, _] = two_part_lines([(m, m), (m, a)], |&own| own, 500, &[true; 3], joins);
    assert_eq!(repeated, [(m, vec![m, a])]);
}
