use super::super::hsp::{BlastnHsp, BlastnHspList};
use super::*;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::report::tabular::TabularKind;
use std::io::Write;
use std::sync::Arc;

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:125-148
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n.max(1)
    }
}

fn hsp(rng: &mut Rng, q_idx: u32, s_idx: u32) -> BlastnHsp {
    let length = 1 + rng.below(3000) as usize;
    let num_ident = rng.below(length as u64 + 1) as usize;
    let e_value = match rng.below(5) {
        0 => 0.0,
        1 => 1e-180 * (1 + rng.below(9)) as f64,
        2 => (rng.below(1000) as f64) * 1e-5,
        3 => 1.0 + rng.below(9) as f64 / 7.0,
        _ => 10f64.powi(-(rng.below(300) as i32)),
    };
    let q_start = 1 + rng.below(5000) as usize;
    let s_start = 1 + rng.below(3_000_000) as usize;
    let minus = rng.below(2) == 1;
    BlastnHsp {
        identity: 100.0 * num_ident as f64 / length as f64,
        length,
        mismatch: length - num_ident,
        gapopen: rng.below(9) as usize,
        q_start,
        q_end: q_start + length - 1,
        s_start,
        s_end: if minus {
            s_start.saturating_sub(length - 1).max(1)
        } else {
            s_start + length - 1
        },
        e_value,
        bit_score: rng.below(6000) as f64 / 3.0 + 0.5,
        num_ident,
        query_frame: if minus { -1 } else { 1 },
        query_length: q_start + length,
        q_idx,
        s_idx,
        raw_score: rng.below(3000) as i32,
        internal_q_offset_0: (q_start - 1) as i32,
        internal_q_end_0: (q_start + length - 1) as i32,
        internal_s_offset_0: s_start - 1,
        internal_s_end_0: s_start + length - 1,
        internal_query_context_offset: 0,
        gap_info: None,
        num_positives: num_ident,
    }
}

/// Hit lists of `queries` queries: some without a list, some with empty HSP lists, the others
/// with up to `max_rows` rows over up to three subjects.
fn hit_lists(rng: &mut Rng, queries: usize, max_rows: u64) -> Vec<Option<BlastnHitList>> {
    (0..queries as u32)
        .map(|q_idx| {
            if rng.below(4) == 0 {
                return None;
            }
            let subjects = rng.below(4) as u32;
            let mut list = BlastnHitList::new(subjects.max(1) as usize);
            for s_idx in 0..subjects {
                let rows = rng.below(max_rows + 1);
                let hsps = (0..rows).map(|_| hsp(rng, q_idx, s_idx)).collect();
                list.hsplist_array.push(BlastnHspList {
                    oid: s_idx,
                    query_index: q_idx,
                    hsps,
                    best_evalue: 0.0,
                });
            }
            list.hsplist_count = list.hsplist_array.len();
            Some(list)
        })
        .collect()
}

fn ids(prefix: &str, n: usize) -> Vec<Arc<[u8]>> {
    (0..n)
        .map(|i| Arc::<[u8]>::from(format!("{prefix}{i}").into_bytes()))
        .collect()
}

/// `ids` as the reports take the queries' ids, borrowed (of a few names, kept to the process's end).
fn query_ids(prefix: &str, n: usize) -> Vec<&'static [u8]> {
    let leaked = |i| &*Box::leak(format!("{prefix}{i}").into_bytes().into_boxed_slice());
    (0..n).map(leaked).collect()
}

/// `ids` as the reports take the queries' titles.
fn query_titles(prefix: &str, n: usize) -> Vec<Cow<'static, [u8]>> {
    (0..n)
        .map(|i| Cow::Owned(format!("{prefix}{i}").into_bytes()))
        .collect()
}

struct Case {
    hit_lists: Vec<Option<BlastnHitList>>,
    query_ids: Vec<&'static [u8]>,
    subject_ids: Vec<crate::algorithm::common::tabular::SubjectId>,
    query_titles: Vec<Cow<'static, [u8]>>,
    unsearched: Vec<bool>,
    warnings: Vec<crate::report::diag_log::Posts>,
    /// The reads of subjects that write texts, by query (`QueryWarnings::with_subject_reads`).
    reads: Vec<crate::report::query_warnings::QueryReads>,
}

/// A report of the default fields with the warnings of some queries and no text at a read.
fn case(rng: &mut Rng, queries: usize, max_rows: u64) -> Case {
    Case {
        hit_lists: hit_lists(rng, queries, max_rows),
        query_ids: query_ids("query_", queries),
        subject_ids: ids("lcl|subject_", 3).into_iter().map(Some).collect(),
        query_titles: query_titles("query title ", queries),
        unsearched: (0..queries).map(|_| rng.below(9) == 0).collect(),
        warnings: (0..queries)
            .map(|q| {
                if rng.below(5) == 0 {
                    crate::report::diag_log::Posts::of_lines(
                        format!("Warning: [blastn] Query_{q} warning\n").into_bytes(),
                    )
                } else {
                    crate::report::diag_log::Posts::new()
                }
            })
            .collect(),
        reads: Vec::new(),
    }
}

/// The reads of `queries` queries, each of about half of three subjects: the read of subject `s`
/// for query `q` writes `T{q}.{s}`.
fn subject_reads(rng: &mut Rng, queries: usize) -> Vec<crate::report::query_warnings::QueryReads> {
    (0..queries)
        .map(|q| {
            (0..3u32)
                .filter(|_| rng.below(2) == 0)
                .map(|s| {
                    crate::report::query_warnings::SubjectRead::of_text(
                        s,
                        format!("T{q}.{s}\n").as_bytes(),
                    )
                })
                .collect()
        })
        .collect()
}

/// What the report's writer and the warnings' sink saw, in order: each write of the report (one
/// insertion of NCBI's, `ReportWrite::insert_cut_run`), the report's flushes (`Write::flush`) and
/// NCBI's flushes of it (`ReportWrite::ncbi_flush`), and the sink's bytes (writes one after
/// another joined).
#[derive(Debug, PartialEq)]
enum Event {
    Report(Vec<u8>),
    Flush,
    NcbiFlush,
    Sink(Vec<u8>),
}

/// The report's writer (`sink` false) or the warnings' sink, both adding to one log.
struct Side {
    log: Arc<std::sync::Mutex<Vec<Event>>>,
    sink: bool,
}

impl crate::report::ostream::ReportWrite for Side {
    fn ncbi_flush(&mut self) -> io::Result<()> {
        if !self.sink {
            self.log.lock().unwrap().push(Event::NcbiFlush);
        }
        Ok(())
    }
}

impl Write for Side {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let mut events = self.log.lock().unwrap();
        match (self.sink, events.last_mut()) {
            (true, Some(Event::Sink(bytes))) => bytes.extend_from_slice(buf),
            (false, _) => events.push(Event::Report(buf.to_vec())),
            (true, _) => events.push(Event::Sink(buf.to_vec())),
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        if !self.sink {
            self.log.lock().unwrap().push(Event::Flush);
        }
        Ok(())
    }
}

/// Outfmt 7's `# Database:` text of a report of the default fields (`run`).
const SUBJECT_TITLE: &[u8] = b"User specified sequence set (Input: subject.fa)";

/// The log of the serial writer (`pool` `None`) or of the pool's pieces of `cut`: the report, its
/// flushes and the warnings in the order they were written.
fn run(
    case: &Case,
    format: BlastnOutputFormat,
    epilog: Option<usize>,
    pool: Option<&SearchPool<'_>>,
    cut: Cut,
) -> Vec<Event> {
    let log = Arc::new(std::sync::Mutex::new(Vec::new()));
    let mut report = Side {
        log: log.clone(),
        sink: false,
    };
    let mut sink = Side {
        log: log.clone(),
        sink: true,
    };
    let mut warnings =
        QueryWarnings::of_posts(&case.warnings, None, &mut sink).with_subject_reads(&case.reads);
    let args = (
        &case.hit_lists[..],
        &case.query_ids[..],
        &case.subject_ids[..],
        &case.query_titles[..],
        &case.unsearched[..],
    );
    match pool {
        Some(pool) => write_on_pool(
            pool,
            cut,
            args.0,
            &mut report,
            args.1,
            args.2,
            format,
            args.3,
            SUBJECT_TITLE,
            args.4,
            epilog,
            Some(&mut warnings),
        ),
        None => write_output_blastn_hitlists_to_writer(
            args.0,
            &mut report,
            args.1,
            args.2,
            &crate::report::db_subject::HitLoads::default(),
            format,
            args.3,
            SUBJECT_TITLE,
            args.4,
            epilog,
            None,
            Some(&mut warnings),
            None,
        )
        .map(|stop| assert_eq!(stop, None)),
    }
    .unwrap();
    // The warnings end (`QueryWarnings`'s drop writes any read's text not placed) before the
    // sink is read.
    drop(warnings);
    drop((report, sink));
    Arc::try_unwrap(log).unwrap().into_inner().unwrap()
}

/// The report's bytes of a log.
fn report_bytes(events: &[Event]) -> Vec<u8> {
    events
        .iter()
        .filter_map(|event| match event {
            Event::Report(bytes) => Some(&bytes[..]),
            _ => None,
        })
        .flatten()
        .copied()
        .collect()
}

#[test]
fn rows_on_the_pool_are_the_serial_writers_bytes() {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let cases: Vec<Case> = [
        (0usize, 0u64),
        (1, 0),
        (1, 5),
        (7, 3),
        (60, 40),
        (400, 9),
        (25, 3000),
    ]
    .into_iter()
    .map(|(queries, max_rows)| case(&mut rng, queries, max_rows))
    .collect();
    // Warnings between the queries' rows (the order of report, flush and sink is compared), in
    // the report's pieces and windows and in pieces of one row and of a few (windows of a few
    // pieces per thread).
    let cuts = [
        CUT,
        Cut {
            piece: 1,
            window: 200 + 2 * PIECE_COST,
        },
        Cut {
            piece: 300,
            window: 1000 + 3 * PIECE_COST,
        },
    ];
    let mut sinks = 0;
    for threads in [2usize, 3, 8] {
        crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
            for case in &cases {
                let queries = case.hit_lists.len();
                for format in [
                    BlastnOutputFormat::Tabular,
                    BlastnOutputFormat::TabularWithComments,
                ] {
                    for epilog in [None, Some(queries + 3)] {
                        let serial = run(case, format, epilog, None, CUT);
                        for cut in cuts {
                            let pooled = run(case, format, epilog, Some(pool), cut);
                            assert_eq!(
                                serial, pooled,
                                "threads {threads} queries {queries} {format:?} {epilog:?} {cut:?}"
                            );
                        }
                        sinks += serial
                            .iter()
                            .filter(|event| matches!(event, Event::Sink(_)))
                            .count();
                    }
                }
            }
            Ok(())
        })
        .unwrap();
    }
    assert!(sinks > 100, "{sinks} warnings");
}

// The reads of subjects that write texts (`Post::SubjectRead`) in the queries of a piece after its
// first: the calling thread writes each for the query it replays, which each `Post::Query` sets
// (`write_on_pool`), so that the text comes right before the subject's first row of that query, as
// the serial writer writes it, and not after the query's rows. The premise is checked on each cut
// that runs: a piece's later query holds the first row of a subject whose read writes a text.
#[test]
fn a_subject_read_in_a_pieces_later_query_is_the_serial_writers() {
    let mut rng = Rng(0x5_1a7e);
    let case = Case {
        reads: subject_reads(&mut rng, 60),
        ..case(&mut rng, 60, 4)
    };
    // The report's own pieces (one holds most of the 60 queries), and pieces of a few queries.
    let cuts = [
        CUT,
        Cut {
            piece: 2000,
            window: 4000 + 2 * PIECE_COST,
        },
    ];
    for (format, header_bytes) in [
        (BlastnOutputFormat::Tabular, 0),
        (
            BlastnOutputFormat::TabularWithComments,
            HEADER_BYTES + SUBJECT_TITLE.len(),
        ),
    ] {
        let serial = run(&case, format, None, None, CUT);
        let log: Vec<u8> = serial
            .iter()
            .flat_map(|event| match event {
                Event::Report(bytes) | Event::Sink(bytes) => &bytes[..],
                Event::Flush | Event::NcbiFlush => &[][..],
            })
            .copied()
            .collect();
        let log = String::from_utf8(log).unwrap();
        for cut in cuts {
            // The query and the subject of each read of a piece's later query.
            let later: Vec<(usize, u32)> =
                pieces(&case, header_bytes, RowBytes::STD, cut.piece, true)
                    .flat_map(|piece| piece.parts().skip(1).collect::<Vec<_>>())
                    .flat_map(|(q_idx, part, _)| {
                        let lists = lists_of(&case.hit_lists, q_idx);
                        part_rows(lists, part)
                            .into_iter()
                            .filter(|&(_, hsp)| hsp == 0)
                            .map(move |(list, _)| (q_idx, lists[list].oid))
                    })
                    .filter(|&(q_idx, oid)| case.reads[q_idx].iter().any(|r| r.subject == oid))
                    .collect();
            assert!(later.len() > 5, "{format:?} {cut:?}: {later:?}");
            for (q_idx, oid) in later {
                let text = format!("T{q_idx}.{oid}\nquery_{q_idx}\t");
                assert_eq!(log.matches(&text).count(), 1, "{text:?} in\n{log}");
            }
        }
        for threads in [2usize, 3, 8] {
            crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
                for cut in cuts {
                    let pooled = run(&case, format, None, Some(pool), cut);
                    assert_eq!(serial, pooled, "threads {threads} {format:?} {cut:?}");
                }
                Ok(())
            })
            .unwrap();
        }
    }
}

#[test]
fn a_query_larger_than_a_window_and_many_small_ones() {
    // The first query has more rows than a window of two threads, the others a few each.
    let mut rng = Rng(7);
    let mut case = case(&mut rng, 50, 4);
    let mut big = BlastnHitList::new(1);
    big.hsplist_array.push(BlastnHspList {
        oid: 1,
        query_index: 0,
        hsps: (0..(ROWS_PER_THREAD * 2 + 17))
            .map(|_| hsp(&mut rng, 0, 1))
            .collect(),
        best_evalue: 0.0,
    });
    big.hsplist_count = 1;
    case.hit_lists[0] = Some(big);
    for format in [
        BlastnOutputFormat::Tabular,
        BlastnOutputFormat::TabularWithComments,
    ] {
        let serial = run(&case, format, None, None, CUT);
        crate::utils::threading::with_search_pool(2, "blastn", |pool| {
            assert_eq!(
                serial,
                run(&case, format, None, Some(pool), CUT),
                "{format:?}"
            );
            Ok(())
        })
        .unwrap();
        assert!(report_bytes(&serial).len() > ROWS_PER_THREAD * 2 * 40);
    }
    // The big query's rows are estimated alike (its ids and `ROW_BYTES`): each piece but its last
    // takes the rows that reach `PIECE_BYTES`, and the query is more than a window of two threads.
    let row = case.query_ids[0].len() + ROW_BYTES + case.subject_ids[1].as_deref().unwrap().len();
    assert!((ROWS_PER_THREAD * 2 + 17) * row > WINDOW_BYTES * 2);
    let first = pieces(&case, 0, RowBytes::STD, PIECE_BYTES, false)
        .take_while(|piece| piece.q_idx == 0)
        .count();
    assert_eq!(
        first,
        (ROWS_PER_THREAD * 2 + 17).div_ceil(PIECE_BYTES.div_ceil(row))
    );
}

fn pieces(
    case: &Case,
    header_bytes: usize,
    row: RowBytes,
    piece_bytes: usize,
    warns: bool,
) -> Pieces<'_, RowIds<'_>> {
    Pieces::new(
        &case.hit_lists,
        RowIds {
            query_ids: &case.query_ids,
            subject_ids: &case.subject_ids,
        },
        header_bytes,
        &case.query_titles,
        row,
        piece_bytes,
        warns,
    )
}

#[test]
fn pieces_take_every_row_once_in_order() {
    let mut rng = Rng(0x5eed);
    let letters = RowBytes {
        fixed: 30,
        letters: 2,
    };
    let btop = row_bytes("qseqid sseqid evalue btop");
    for (queries, max_rows) in [(0usize, 0u64), (30, 0), (40, 7), (12, 1500), (3, 5000)] {
        let case = case(&mut rng, queries, max_rows);
        let all = |q_idx: usize| -> usize {
            lists_of(&case.hit_lists, q_idx)
                .iter()
                .map(|list| list.hsps.len())
                .sum()
        };
        for (row, header_bytes, piece_bytes, warns) in [
            (RowBytes::STD, 0, PIECE_BYTES, false),
            (RowBytes::STD, 0, 300, true),
            (RowBytes::STD, 400, 1, false),
            (RowBytes::STD, 400, 2000, true),
            (letters, 0, PIECE_BYTES, false),
            (letters, 400, 5000, true),
            (btop, 400, 3000, false),
        ] {
            let what = format!("{queries} {max_rows} {row:?} {header_bytes} {piece_bytes} {warns}");
            let mut seen = vec![0usize; queries];
            // The query of the last part, and whether that part ended it.
            let (mut last, mut ended) = (None, true);
            let mut pieces = pieces(&case, header_bytes, row, piece_bytes, warns).peekable();
            while let Some(piece) = pieces.next() {
                let parts: Vec<(usize, QueryPart, bool)> = piece.parts().collect();
                assert_eq!(parts.len(), piece.end_q - piece.q_idx + 1, "{what}");
                // The piece's estimate so far (rows, header lines with titles, posts).
                let (mut bytes, mut posts, mut rows) = (0usize, 0usize, 0usize);
                for (at, &(q_idx, part, ends)) in parts.iter().enumerate() {
                    // A query begins with its header after the end of the query before; the
                    // queries come in order, none skipped, and each part but the piece's first
                    // begins its query.
                    assert_eq!(part.header, ended, "{what}");
                    assert_eq!(
                        q_idx,
                        if ended {
                            last.map_or(0, |q| q + 1)
                        } else {
                            last.unwrap()
                        },
                        "{what}"
                    );
                    assert!(at == 0 || part.header, "{what}");
                    if part.header {
                        assert_eq!((part.list, part.hsp), (0, 0), "{what}");
                    }
                    // Each part but the piece's last goes to its query's end.
                    assert_eq!(ends, at + 1 < parts.len() || piece.last, "{what}");
                    if at > 0 {
                        assert!(bytes + posts * POST_BYTES < piece_bytes, "{what}");
                    }
                    // The part starts where the query's rows written so far end.
                    let lists = lists_of(&case.hit_lists, q_idx);
                    let before: usize = lists[..part.list]
                        .iter()
                        .map(|list| list.hsps.len())
                        .sum::<usize>()
                        + part.hsp;
                    assert_eq!(before, seen[q_idx], "{what}");
                    let take = part.rows.min(all(q_idx) - before);
                    if at + 1 < parts.len() {
                        assert_eq!(part.rows, usize::MAX, "{what}");
                    } else {
                        assert_eq!(part.rows, take, "{what}");
                    }
                    if part.header && header_bytes > 0 {
                        bytes += header_bytes + case.query_titles[q_idx].len();
                    }
                    posts += usize::from(part.header && warns);
                    // Its rows' estimates: those before its last stay below `piece_bytes`.
                    let estimates = lists
                        .iter()
                        .flat_map(|list| &list.hsps)
                        .skip(before)
                        .take(take)
                        .map(|hsp| {
                            case.query_ids[q_idx].len()
                                + row.fixed
                                + case.subject_ids[hsp.s_idx as usize]
                                    .as_deref()
                                    .map_or(0, <[u8]>::len)
                                + row.letters * hsp.length
                        });
                    for (k, estimate) in estimates.enumerate() {
                        assert!(k == 0 || bytes + posts * POST_BYTES < piece_bytes, "{what}");
                        bytes += estimate;
                    }
                    // One row at least where the query has one left.
                    assert!(take > 0 || all(q_idx) == 0, "{what}");
                    assert_eq!(ends, before + take == all(q_idx), "{what}");
                    posts += usize::from(ends);
                    rows += take;
                    seen[q_idx] += take;
                    (last, ended) = (Some(q_idx), ends);
                }
                assert_eq!(piece.bytes, bytes, "{what}");
                assert_eq!(piece.rows, rows, "{what}");
                assert_eq!(piece.end_rows, parts.last().unwrap().1.rows, "{what}");
                assert_eq!(piece.posts(warns), posts, "{what}");
                // Every piece but the report's last reaches `piece_bytes`.
                assert!(
                    pieces.peek().is_none() || bytes + posts * POST_BYTES >= piece_bytes,
                    "{what}"
                );
            }
            assert!(ended, "{what}");
            assert_eq!(last.map_or(0, |q| q + 1), queries, "{what}");
            for (q_idx, rows) in seen.into_iter().enumerate() {
                assert_eq!(rows, all(q_idx), "query {q_idx} {what}");
            }
        }
    }
}

/// The row estimate of the field list `fields` (`RowBytes::of_spec`).
fn row_bytes(fields: &str) -> RowBytes {
    RowBytes::of_spec(&TabularSpec {
        kind: TabularKind::Tabular,
        fields: crate::report::tabular::parse_fields(fields),
        delimiter: b"\t".to_vec(),
        scores: crate::report::tabular::InsertedScores::of_text(fields.as_bytes()),
    })
}

// `btop` grows with the alignment as `qseq` and `sseq` do (`write_btop`: at most two bytes a
// column), so a row estimates it at the HSP's length like either of them: a `btop` field list
// cuts the same pieces as the same list with `qseq`. The fields of the subject (`staxids`,
// `salltitles`, `sallseqid`, `stitle`) are counted at their bytes (`RowFields`), not in `fixed`;
// a delimiter longer than one byte is.
#[test]
fn a_btop_row_is_estimated_like_a_qseq_row() {
    let qseq = row_bytes("qseqid sseqid evalue qseq");
    assert_eq!(qseq.letters, 1);
    assert_eq!(row_bytes("qseqid sseqid evalue btop"), qseq);
    assert_eq!(row_bytes("qseqid sseqid evalue sseq"), qseq);
    assert_eq!(row_bytes("qseqid qseq sseq btop").letters, 3);
    assert_eq!(
        row_bytes("qseqid staxids sallseqid salltitles stitle evalue"),
        RowBytes {
            fixed: ROW_BYTES * 6 / 12,
            letters: 0,
        }
    );
    let mut spec = TabularSpec {
        kind: TabularKind::Tabular,
        fields: crate::report::tabular::parse_fields("qseqid sseqid evalue"),
        delimiter: b"<|>".to_vec(),
        scores: crate::report::tabular::InsertedScores::of_text("qseqid sseqid evalue".as_bytes()),
    };
    assert_eq!(RowBytes::of_spec(&spec).fixed, ROW_BYTES * 3 / 12 + 2 * 2);
    spec.delimiter = b",".to_vec();
    assert_eq!(RowBytes::of_spec(&spec).fixed, ROW_BYTES * 3 / 12);
    let case = case(&mut Rng(0xb7_0b), 30, 300);
    let cut = |row: RowBytes| {
        pieces(&case, 0, row, 3000, false)
            .map(|p| {
                let Piece {
                    q_idx,
                    header,
                    last,
                    list,
                    hsp,
                    end_q,
                    end_rows,
                    rows,
                    bytes,
                } = p;
                (q_idx, header, last, list, hsp, end_q, end_rows, rows, bytes)
            })
            .collect::<Vec<_>>()
    };
    let by_btop = cut(row_bytes("qseqid sseqid evalue btop"));
    assert_eq!(by_btop, cut(qseq));
    // The HSPs' lengths cut the pieces: more of them than the same rows without the letters.
    assert!(by_btop.len() > cut(row_bytes("qseqid sseqid evalue")).len());
}

/// Counts the rows a format observer is told of.
struct Rows(usize);

impl crate::api::local_blast::FormatObserver for Rows {
    fn hsp_begin(&mut self, _format: usize, _hsp: crate::api::local_blast::HspIndex) {
        self.0 += 1;
    }
    fn hsp_end(&mut self, _format: usize, _hsp: crate::api::local_blast::HspIndex) {}
}

#[test]
fn a_format_observer_keeps_the_serial_writer() {
    let mut rng = Rng(11);
    let case = case(&mut rng, 30, 20);
    let rows: usize = case
        .hit_lists
        .iter()
        .flatten()
        .flat_map(|list| &list.hsplist_array)
        .map(|hsps| hsps.hsps.len())
        .sum();
    assert!(rows > 0);
    let report = |pool: Option<&SearchPool<'_>>, observer: Option<&mut Rows>| {
        let mut report = Vec::new();
        let mut probe = observer.map(|rows| FormatProbe::new(rows, 0));
        write_output(
            pool,
            &case.hit_lists,
            &mut report,
            &case.query_ids,
            &case.subject_ids,
            &crate::report::db_subject::HitLoads::default(),
            BlastnOutputFormat::Tabular,
            &case.query_titles,
            b"subject",
            &case.unsearched,
            None,
            probe.as_mut(),
            None,
            None,
        )
        .unwrap();
        report
    };
    let serial = report(None, None);
    crate::utils::threading::with_search_pool(4, "blastn", |pool| {
        let mut observer = Rows(0);
        assert_eq!(serial, report(Some(pool), Some(&mut observer)));
        // The observer saw every row: the serial writer wrote them, not the pool's path.
        assert_eq!(observer.0, rows);
        Ok(())
    })
    .unwrap();
}

/// `n` random letters.
fn bases(rng: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[rng.below(4) as usize]).collect()
}

/// An ungapped plus-strand HSP of query `q_idx` of `q_len` letters and subject `s_idx` of
/// `s_len`, inside both (the rows of `qseq`, `sseq` and `btop` read their letters).
fn inside_hsp(
    rng: &mut Rng,
    (q_idx, q_len): (u32, usize),
    (s_idx, s_len): (u32, usize),
) -> BlastnHsp {
    let length = 1 + rng.below(q_len.min(s_len).min(300) as u64) as usize;
    let q_start = 1 + rng.below((q_len - length + 1) as u64) as usize;
    let s_start = 1 + rng.below((s_len - length + 1) as u64) as usize;
    let num_ident = rng.below(length as u64 + 1) as usize;
    let base = hsp(rng, q_idx, s_idx);
    BlastnHsp {
        identity: 100.0 * num_ident as f64 / length as f64,
        length,
        mismatch: length - num_ident,
        gapopen: 0,
        q_start,
        q_end: q_start + length - 1,
        s_start,
        s_end: s_start + length - 1,
        num_ident,
        query_frame: 1,
        query_length: q_len,
        internal_q_offset_0: (q_start - 1) as i32,
        internal_q_end_0: (q_start + length - 1) as i32,
        internal_s_offset_0: s_start - 1,
        internal_s_end_0: s_start + length - 1,
        internal_query_context_offset: 0,
        gap_info: None,
        num_positives: num_ident,
        ..base
    }
}

/// The records, hit lists and warnings of a field-list report (`field_run`).
struct FieldCase {
    queries: Vec<FastaRecord>,
    query_ids: Vec<&'static [u8]>,
    query_titles: Vec<Cow<'static, [u8]>>,
    query_lengths: Vec<usize>,
    subjects: Vec<FastaRecord>,
    subject_ids: Vec<SubjectId>,
    subject_lengths: Vec<usize>,
    unsearched: Vec<bool>,
    hit_lists: Vec<Option<BlastnHitList>>,
    warnings: Vec<crate::report::diag_log::Posts>,
    reads: Vec<crate::report::query_warnings::QueryReads>,
    decodes: TitleDecodes,
    /// By subject, the taxonomy of the sequences of a database (`TabularSubjects::Database`);
    /// empty for the records of a subject set (`TabularSubjects::Records`).
    taxonomies: Vec<TabularTaxonomy>,
    /// The names that the rows look up (`BlastnTabular::names`), made afresh for each run of a
    /// report (`field_run_with`): the first lookup of each writes the texts of opening.
    names: Option<fn() -> TabularNames>,
    /// The loads of the subjects (`TabularSubjects::Database`), made afresh for each run.
    loads: fn() -> crate::report::db_subject::HitLoads,
}

/// `queries` queries of 200-999 letters and three subjects of 500-1999: hit lists as
/// `hit_lists` makes them (HSPs inside the records), the warnings of some queries, the reads of
/// some subjects with texts in each query, and posts at each read of the titles of subjects 1
/// and 2.
fn field_case(rng: &mut Rng, queries: usize, max_rows: u64) -> FieldCase {
    let mut query_records = Vec::new();
    for q in 0..queries {
        let length = 200 + rng.below(800) as usize;
        let letters = bases(rng, length);
        query_records.push(FastaRecord::new(
            format!("Query_{}", q + 1),
            format!("query {q}").as_bytes(),
            &letters,
        ));
    }
    let mut subjects = Vec::new();
    for s in 0..3 {
        let length = 500 + rng.below(1500) as usize;
        let letters = bases(rng, length);
        subjects.push(FastaRecord::new(
            format!("Subject_{}", s + 1),
            format!("subject title {s}").as_bytes(),
            &letters,
        ));
    }
    let query_lengths: Vec<usize> = query_records.iter().map(|r| r.seq().len()).collect();
    let subject_lengths: Vec<usize> = subjects.iter().map(|r| r.seq().len()).collect();
    let hit_lists: Vec<Option<BlastnHitList>> = (0..queries)
        .map(|q| {
            if rng.below(5) == 0 {
                return None;
            }
            let hit = rng.below(4) as u32;
            let mut list = BlastnHitList::new(hit.max(1) as usize);
            for s_idx in 0..hit {
                let rows = rng.below(max_rows + 1);
                let hsps = (0..rows)
                    .map(|_| {
                        inside_hsp(
                            rng,
                            (q as u32, query_lengths[q]),
                            (s_idx, subject_lengths[s_idx as usize]),
                        )
                    })
                    .collect();
                list.hsplist_array.push(BlastnHspList {
                    oid: s_idx,
                    query_index: q as u32,
                    hsps,
                    best_evalue: 0.0,
                });
            }
            list.hsplist_count = list.hsplist_array.len();
            Some(list)
        })
        .collect();
    let warnings: Vec<crate::report::diag_log::Posts> = (0..queries)
        .map(|q| {
            if rng.below(4) == 0 {
                crate::report::diag_log::Posts::of_lines(
                    format!("Warning: [blastn] Query_{q} warning\n").into_bytes(),
                )
            } else {
                crate::report::diag_log::Posts::new()
            }
        })
        .collect();
    let reads = subject_reads(rng, queries);
    let mut decodes = TitleDecodes::default();
    decodes.insert(1, title_posts("D1"));
    decodes.insert(2, title_posts("D2"));
    FieldCase {
        query_ids: query_ids("Query_", queries),
        query_titles: query_titles("Query_ query ", queries),
        query_lengths,
        queries: query_records,
        subject_ids: ids("s", 3).into_iter().map(Some).collect(),
        subject_lengths,
        subjects,
        unsearched: (0..queries).map(|_| rng.below(9) == 0).collect(),
        hit_lists,
        warnings,
        reads,
        decodes,
        taxonomies: Vec::new(),
        loads: Default::default,
        names: None,
    }
}

/// `field_case` of the sequences of a database whose rows look their taxids up: subject 0 of
/// two taxids, 1 of one, 2 of one that the lookup does not find (`case_names`).
fn named_case(rng: &mut Rng, queries: usize, max_rows: u64) -> FieldCase {
    let taxonomy = |taxid: i32, taxids: &[i32]| TabularTaxonomy {
        taxid,
        taxids: taxids.to_vec(),
    };
    FieldCase {
        taxonomies: vec![
            taxonomy(9606, &[9606, 10090]),
            taxonomy(10090, &[10090]),
            taxonomy(99990, &[99990]),
        ],
        names: Some(case_names),
        ..field_case(rng, queries, max_rows)
    }
}

/// The names of `named_case`'s taxids, each lookup with a text of its own, and the texts of
/// opening the database.
fn case_names() -> TabularNames {
    let names = |taxid: i32, scientific: &str, common: &str| crate::seqdb::taxdb::TaxNames {
        taxid,
        scientific_name: scientific.into(),
        common_name: common.into(),
        blast_name: b"mammals".to_vec(),
        super_kingdom: Ok(b"Eukaryota".to_vec()),
    };
    let answer = |taxid: i32, found: Option<crate::seqdb::taxdb::TaxNames>| {
        (taxid, (found, vec![format!("lookup of {taxid}")]))
    };
    TabularNames::of_answers(
        Some("blastn"),
        vec!["open".to_string()],
        [
            answer(9606, Some(names(9606, "Homo sapiens", "human"))),
            answer(10090, Some(names(10090, "Mus musculus", "house mouse"))),
            answer(99990, None),
        ]
        .into_iter()
        .collect(),
    )
}

/// The posts of one read of a title, which name `name` (`TitleDecodes`; as
/// `report::query_warnings`' tests make them).
fn title_posts(name: &str) -> crate::report::serial::encoder::ReplacedPosts {
    use crate::report::serial::encoder::{ReplacedChar, ReplacedPosts, StreamPosition};
    ReplacedPosts::new(
        "blastn",
        vec![ReplacedChar {
            trace: name.to_string(),
            byte: 1,
            position: StreamPosition::Byte(0),
            string: std::sync::Arc::from(&[][..]),
            fixed: 0,
        }],
    )
}

/// A writer of a field list's report (`field_run`): the serial writer or the pool's.
type FieldWriter<'w> = dyn Fn(
        &BlastnTabular<'_>,
        &mut dyn ReportWrite,
        Option<&mut QueryWarnings<'_>>,
    ) -> anyhow::Result<()>
    + 'w;

/// Outfmt 7's `# Database:` text of a field list's report (`field_run_with`).
const FIELD_DATABASE: &[u8] = b"User specified sequence set (Input: subjects.fa)";

/// What `write` did with the report of `spec` over `case` (`BlastnTabular`; `ungapped`, outfmt
/// 7's last line where `epilog`; the subjects a database's sequences where the case has their
/// taxonomy, with names of the run's own): the log of its writer and of its warnings, and the
/// text of its error (`None` where it ended well).
fn field_run(
    case: &FieldCase,
    spec: &TabularSpec,
    ungapped: bool,
    epilog: Option<usize>,
    write: &FieldWriter<'_>,
) -> (Vec<Event>, Option<String>) {
    field_run_with(case, spec, ungapped, epilog, None, write)
}

/// The warnings' sink (`Side`) that fails its first write holding the bytes `fail`.
struct FailingSink {
    side: Side,
    fail: Option<Vec<u8>>,
}

impl Write for FailingSink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if let Some(fail) = &self.fail {
            if buf
                .windows(fail.len())
                .any(|bytes| fail.as_slice() == bytes)
            {
                self.fail = None;
                return Err(io::Error::other("the sink of the warnings failed"));
            }
        }
        self.side.write(buf)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.side.flush()
    }
}

/// `field_run` with a sink of the warnings that fails its first write holding the bytes `fail`
/// (`FailingSink`; never with `None`).
fn field_run_with(
    case: &FieldCase,
    spec: &TabularSpec,
    ungapped: bool,
    epilog: Option<usize>,
    fail: Option<&[u8]>,
    write: &FieldWriter<'_>,
) -> (Vec<Event>, Option<String>) {
    let query_input = crate::blastinput::seq_range::QueryInput::default();
    let lengths = &case.subject_lengths;
    let length = move |s_idx: usize| lengths.get(s_idx).copied().unwrap_or_default();
    // The sequences of a database where the case has their taxonomy, by their ordinal ids.
    let ordinals: Vec<u32> = (0..case.subjects.len() as u32).collect();
    let loads = (case.loads)();
    let subjects = if case.taxonomies.is_empty() {
        crate::algorithm::common::tabular::TabularSubjects::Records {
            ids: &case.subject_ids,
            length: &length,
            parsed: &[],
            records: &case.subjects,
            seen: Default::default(),
        }
    } else {
        crate::algorithm::common::tabular::TabularSubjects::Database {
            ids: &case.subject_ids,
            ordinals: &ordinals,
            oids: crate::seqdb::OidMap::unrestricted(),
            records: &case.subjects,
            parsed: &[],
            sources: &[],
            lengths: &case.subject_lengths,
            taxonomy: &case.taxonomies,
            loads: &loads,
            seen: Default::default(),
        }
    };
    // This run's own names (`FieldCase::names`).
    let names = case.names.map(|names| names());
    let tab = BlastnTabular {
        spec,
        queries: &case.queries,
        query_records: super::super::pairwise::QueryRecords::new(
            &case.queries,
            &query_input,
            &case.queries,
            0,
        ),
        query_ids: &case.query_ids,
        query_titles: &case.query_titles,
        searched_lengths: &case.query_lengths,
        range_length: None,
        shown_lengths: &case.query_lengths,
        ungapped,
        database: FIELD_DATABASE,
        subjects,
        letters: super::super::x_subject_store::SubjectLetters::new(&case.subjects, None),
        unsearched: &case.unsearched,
        epilog,
        taxdb_found: names.is_some(),
        app: crate::blastinput::app::Program::Blastn,
        names: names.as_ref(),
    };
    let log = Arc::new(std::sync::Mutex::new(Vec::new()));
    let mut report = Side {
        log: log.clone(),
        sink: false,
    };
    let mut sink = FailingSink {
        side: Side {
            log: log.clone(),
            sink: true,
        },
        fail: fail.map(<[u8]>::to_vec),
    };
    let mut warnings = QueryWarnings::of_posts(&case.warnings, None, &mut sink)
        .with_subject_reads(&case.reads)
        .with_title_decodes(Some(&case.decodes));
    let error = write(&tab, &mut report, Some(&mut warnings))
        .err()
        .map(|error| format!("{error:#}"));
    // The warnings end (`QueryWarnings`'s drop writes any read's text not placed) before the
    // sink is read.
    drop(warnings);
    drop((report, sink));
    (Arc::try_unwrap(log).unwrap().into_inner().unwrap(), error)
}

/// A piece of the field-list report of `lines` over `hit_lists` formatted as
/// `write_lines_on_pool` formats it (`PieceSink`): the parts of its queries in order, each
/// query's start posted where the report has `warnings` (`Post::Query`), the coverages made in
/// each part, `header_ends` reserved for each query's header lines (`Piece::field_ends`).
fn field_piece<'t>(
    lines: &mut TabularLines<'_, '_>,
    hit_lists: &[Option<BlastnHitList>],
    piece: &Piece,
    header_ends: usize,
    warnings: Option<&'t QueryWarnings<'_>>,
) -> anyhow::Result<PieceSink<'t>> {
    let warns = warnings.is_some();
    let mut sink = PieceSink {
        out: PieceLines::new(
            piece.bytes,
            piece.field_ends(header_ends),
            piece.posts(warns),
        ),
        reads: false,
        titles: warnings.and_then(QueryWarnings::title_decodes),
        warns,
    };
    for (q_idx, part, _) in piece.parts() {
        if part.header && warns {
            sink.out.post(Post::Query(q_idx));
        }
        sink.reads = warnings.is_some_and(|warnings| warnings.reads_with_texts(q_idx));
        lines.write_query_lines(q_idx, hit_lists[q_idx].as_ref(), part, None, &mut sink)?;
    }
    Ok(sink)
}

/// The windows of the report of `spec` over `case` (`ungapped`) as `write_lines_on_pool` takes
/// them on `pool` with `cut` (`field_pieces`, `Pieces::window`).
fn field_windows(
    pool: &SearchPool<'_>,
    cut: Cut,
    case: &FieldCase,
    spec: &TabularSpec,
    ungapped: bool,
) -> Vec<Vec<Piece>> {
    let windows = std::cell::RefCell::new(Vec::new());
    let (_, error) = field_run(case, spec, ungapped, None, &|tab, _, warnings| {
        let version = report_version();
        let lines = TabularLines::new(tab, &version);
        let subjects = SubjectRows::of(pool, tab, &case.hit_lists, warnings.is_some())
            .expect("every lookup finds what it asks");
        let mut pieces = field_pieces(
            tab,
            &lines,
            &subjects,
            &case.hit_lists,
            cut.piece,
            warnings.is_some(),
        );
        let budget = cut.window.saturating_mul(pool.threads().max(1));
        loop {
            let window = pieces.window(budget);
            if window.is_empty() {
                return Ok(());
            }
            windows.borrow_mut().push(window);
        }
    });
    assert_eq!(error, None);
    windows.into_inner()
}

/// The posts of the pieces of the report of `spec` over `case` (`ungapped`) as
/// `write_lines_on_pool` formats them on `pool` with `cut` (`field_pieces`, `PieceSink`): by kind
/// (`Post::SubjectRead`, `Post::TitleRead`, `Post::Lookups`), how many come at a piece's first row,
/// at a row in its middle and at its last row (a piece's one row is its first and its last). A
/// post comes before its row's bytes, and a row ends with the piece's only newlines: `spec` is
/// outfmt 6, without header lines.
fn post_rows(
    pool: &SearchPool<'_>,
    cut: Cut,
    case: &FieldCase,
    spec: &TabularSpec,
    ungapped: bool,
) -> [[usize; 3]; 3] {
    assert_eq!(spec.kind, TabularKind::Tabular);
    let counts = std::cell::RefCell::new([[0usize; 3]; 3]);
    let (_, error) = field_run(case, spec, ungapped, None, &|tab, _, warnings| {
        let warnings = warnings.expect("the report's warnings");
        let version = report_version();
        let lines = TabularLines::new(tab, &version);
        let subjects = SubjectRows::of(pool, tab, &case.hit_lists, true)
            .expect("every lookup finds what it asks");
        for piece in field_pieces(tab, &lines, &subjects, &case.hit_lists, cut.piece, true) {
            let sink = field_piece(
                &mut TabularLines::new(tab, &version),
                &case.hit_lists,
                &piece,
                0,
                Some(&*warnings),
            )?;
            let mut seen = counts.borrow_mut();
            for (mark, post) in &sink.out.posts {
                let row = sink.out.buffer.bytes[..mark.bytes()]
                    .iter()
                    .filter(|&&b| b == b'\n')
                    .count();
                let kind = match post {
                    Post::SubjectRead(_) => 0,
                    Post::TitleRead(_) => 1,
                    Post::Lookups(_) => 2,
                    // The posts of the queries' starts and ends.
                    Post::Query(_) | Post::Flush => continue,
                };
                assert!(row < piece.rows, "a post after the rows of {piece:?}");
                if row == 0 {
                    seen[kind][0] += 1;
                }
                if row > 0 && row + 1 < piece.rows {
                    seen[kind][1] += 1;
                }
                if row + 1 == piece.rows {
                    seen[kind][2] += 1;
                }
            }
        }
        Ok(())
    });
    assert_eq!(error, None);
    counts.into_inner()
}

// A field list's report written in pieces on the pool makes the serial writer's writes, flushes
// and posts in the same order (the reads of subjects, the reads of titles that post, the
// queries' warnings): pieces of one row (parts that start within a list and at each list's
// first row), of a few rows and of whole queries, `qcovs` and `qcovus` of queries in many
// pieces and windows, rows with alignment letters (whose estimate is their length), the
// delimiters of outfmt 10 and 20, and outfmt 7's header and last line.
#[test]
fn field_lists_on_the_pool_are_the_serial_writers_bytes() {
    let mut rng = Rng(0x00f1_e1d5);
    let cases: Vec<FieldCase> = [(1usize, 0u64), (1, 6), (9, 4), (40, 12), (3, 300)]
        .into_iter()
        .map(|(queries, max_rows)| field_case(&mut rng, queries, max_rows))
        .collect();
    let specs = [
        (
            TabularKind::Tabular,
            "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore",
            "\t",
        ),
        (
            TabularKind::Commented,
            "qseqid sseqid qcovs qcovus qcovhsp stitle evalue bitscore",
            "\t",
        ),
        (
            TabularKind::Tabular,
            "qseqid sacc qstart qend qseq sseq btop",
            "\t",
        ),
        (
            TabularKind::Csv,
            "qseqid sseqid qcovs stitle score nident",
            ",",
        ),
        (
            TabularKind::CsvWithHeader,
            "qaccver saccver qcovus qlen slen length sseq",
            ",",
        ),
        (TabularKind::Commented, "qseqid stitle qcovs qcovus", "\t"),
    ];
    let cuts = [
        Cut {
            piece: 1,
            window: 100 + PIECE_COST,
        },
        Cut {
            piece: 150,
            window: 400 + 2 * PIECE_COST,
        },
        Cut {
            piece: 3000,
            window: 9000 + 3 * PIECE_COST,
        },
        CUT,
    ];
    let (mut sinks, mut flushes) = (0, 0);
    for threads in [2usize, 3] {
        crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
            for case in &cases {
                let queries = case.hit_lists.len();
                for (n, &(kind, fields, delimiter)) in specs.iter().enumerate() {
                    let spec = TabularSpec {
                        kind,
                        fields: crate::report::tabular::parse_fields(fields),
                        delimiter: delimiter.as_bytes().to_vec(),
                        scores: crate::report::tabular::InsertedScores::of_text(fields.as_bytes()),
                    };
                    let ungapped = n % 2 == 0;
                    for epilog in [None, Some(queries + 2)] {
                        let serial = field_run(case, &spec, ungapped, epilog, &|tab, out, warn| {
                            write_blastn_tabular(tab, &case.hit_lists, out, warn, None)
                        });
                        let what = format!(
                            "threads {threads} queries {queries} {fields} {kind:?} {epilog:?}"
                        );
                        assert_eq!(serial.1, None, "{what}");
                        for cut in cuts {
                            let pooled =
                                field_run(case, &spec, ungapped, epilog, &|tab, out, warn| {
                                    let subjects =
                                        SubjectRows::of(pool, tab, &case.hit_lists, warn.is_some())
                                            .expect("every lookup finds what it asks");
                                    write_lines_on_pool(
                                        pool,
                                        cut,
                                        tab,
                                        &subjects,
                                        &case.hit_lists,
                                        out,
                                        warn,
                                    )
                                });
                            assert_eq!(serial, pooled, "{what} {cut:?}");
                        }
                        sinks += serial
                            .0
                            .iter()
                            .filter(|event| matches!(event, Event::Sink(_)))
                            .count();
                        flushes += serial
                            .0
                            .iter()
                            .filter(|event| matches!(event, Event::NcbiFlush))
                            .count();
                    }
                }
            }
            Ok(())
        })
        .unwrap();
    }
    assert!(sinks > 100, "{sinks} posts");
    assert!(flushes > 100, "{flushes} flushes");
}

// The texts of the rows' lookups of the taxonomy database (`Post::Lookups`), of the reads of
// subjects (`Post::SubjectRead`) and of the reads of titles that post (`Post::TitleRead`) at a
// piece's first row, at rows in its middle and at its last: a report of the sequences of a
// database whose rows look their taxids up (`named_case`), written on the pool in pieces of one
// row and of about three, makes the serial writer's writes, flushes and posts in the same order,
// with the texts of opening the database once, at the report's first lookup (each run has names
// of its own). The premise is checked on each cut that runs (`post_rows`): each kind comes at
// least once at a piece's first row and at its last, and in pieces of about three rows also at
// a row in a piece's middle; a piece of one row has no middle row.
#[test]
fn lookups_at_each_row_of_a_piece_are_the_serial_writers_posts() {
    let case = named_case(&mut Rng(0x7a_c5), 60, 4);
    let spec = TabularSpec {
        kind: TabularKind::Tabular,
        fields: crate::report::tabular::parse_fields(
            "qseqid sseqid staxids ssciname sscinames sskingdoms stitle evalue",
        ),
        delimiter: b"\t".to_vec(),
        scores: crate::report::tabular::InsertedScores::of_text(
            "qseqid sseqid staxids ssciname sscinames sskingdoms stitle evalue".as_bytes(),
        ),
    };
    let serial = field_run(&case, &spec, true, None, &|tab, out, warn| {
        write_blastn_tabular(tab, &case.hit_lists, out, warn, None)
    });
    assert_eq!(serial.1, None);
    let texts: Vec<u8> = serial
        .0
        .iter()
        .filter_map(|event| match event {
            Event::Sink(bytes) => Some(&bytes[..]),
            _ => None,
        })
        .flatten()
        .copied()
        .collect();
    let texts = String::from_utf8(texts).unwrap();
    assert_eq!(
        texts.matches("Error: [blastn] open\n").count(),
        1,
        "{texts}"
    );
    for taxid in [9606, 10090, 99990] {
        let lookup = format!("Error: [blastn] lookup of {taxid}\n");
        assert!(texts.matches(&lookup).count() > 1, "{lookup}{texts}");
    }
    let report = String::from_utf8(report_bytes(&serial.0)).unwrap();
    // Premise: a row of subject s0 shows its taxids and the names that its lookups find.
    assert!(
        report.contains("\t9606;10090\tHomo sapiens\tHomo sapiens;Mus musculus\t"),
        "no row of s0 with its names in the serial report:\n{report}"
    );
    let kinds = ["SubjectRead", "TitleRead", "Lookups"];
    for threads in [2usize, 3] {
        crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
            let one = Cut {
                piece: 1,
                window: 100 + PIECE_COST,
            };
            // About three rows a piece: three times the most bytes of a piece of one row.
            let row = field_windows(pool, one, &case, &spec, true)
                .iter()
                .flatten()
                .filter(|piece| piece.rows == 1)
                .map(|piece| piece.bytes)
                .max()
                .expect("rows");
            let three = Cut {
                piece: 3 * row,
                window: 6 * row + 2 * PIECE_COST,
            };
            for cut in [one, three] {
                let pooled = field_run(&case, &spec, true, None, &|tab, out, warn| {
                    let subjects = SubjectRows::of(pool, tab, &case.hit_lists, warn.is_some())
                        .expect("every lookup finds what it asks");
                    write_lines_on_pool(pool, cut, tab, &subjects, &case.hit_lists, out, warn)
                });
                assert_eq!(serial, pooled, "threads {threads} {cut:?}");
                let counts = post_rows(pool, cut, &case, &spec, true);
                for (kind, &[first, middle, last]) in kinds.iter().zip(&counts) {
                    let what = format!(
                        "threads {threads} {cut:?}: {kind} at a piece's first row {first}, \
                         middle {middle}, last {last} (all kinds {kinds:?}: {counts:?})"
                    );
                    assert!(first > 0 && last > 0, "{what}");
                    assert!(cut.piece == 1 || middle > 0, "{what}");
                }
            }
            Ok(())
        })
        .unwrap();
    }
}

// The field-list writer's dispatcher (`write_tabular`) writes the serial writer's bytes: on the
// pool where every lookup of the subjects finds what it asks, by the serial writer where a
// subject's id fails (whose rows carry the subject before them, `TabularRows`), where some
// subject's load throws (`TabularSubjects::any_throws`) and with a format observer (which counts
// every row).
#[test]
fn the_field_list_writer_keeps_the_serial_writer_where_it_must() {
    let found = field_case(&mut Rng(0xd15c), 12, 30);
    let mut failing = field_case(&mut Rng(0xd15c), 12, 30);
    failing.subject_ids[2] = None;
    let mut rng = Rng(5);
    let hsps: Vec<BlastnHsp> = (0..4)
        .map(|_| {
            inside_hsp(
                &mut rng,
                (0, failing.query_lengths[0]),
                (2, failing.subject_lengths[2]),
            )
        })
        .collect();
    let mut list = BlastnHitList::new(1);
    list.hsplist_array.push(BlastnHspList {
        oid: 2,
        query_index: 0,
        hsps,
        best_evalue: 0.0,
    });
    list.hsplist_count = 1;
    failing.hit_lists[0] = Some(list);
    let named = named_case(&mut Rng(0xd15c), 12, 30);
    let mut throwing = named_case(&mut Rng(0xd15c), 12, 30);
    throwing.loads = || {
        let site = crate::ncbi_exception::ThrowSite {
            file: "",
            line: 0,
            kind: "CSeqDBException::eArgErr",
            function: None,
        };
        let exception = crate::ncbi_exception::NcbiException::new(site, "a load that throws");
        crate::report::db_subject::HitLoads::throwing(2, exception)
    };
    let spec = TabularSpec {
        kind: TabularKind::Commented,
        fields: crate::report::tabular::parse_fields("qseqid sseqid qcovs stitle evalue"),
        delimiter: b"\t".to_vec(),
        scores: crate::report::tabular::InsertedScores::of_text(
            "qseqid sseqid qcovs stitle evalue".as_bytes(),
        ),
    };
    crate::utils::threading::with_search_pool(3, "blastn", |pool| {
        for (case, finds) in [
            (&found, true),
            (&failing, false),
            (&named, true),
            (&throwing, false),
        ] {
            let serial = field_run(case, &spec, true, Some(12), &|tab, out, warn| {
                write_blastn_tabular(tab, &case.hit_lists, out, warn, None)
            });
            let dispatched = field_run(case, &spec, true, Some(12), &|tab, out, warn| {
                assert_eq!(
                    SubjectRows::of(pool, tab, &case.hit_lists, warn.is_some()).is_some(),
                    finds
                );
                write_tabular(Some(pool), tab, &case.hit_lists, out, warn, None)
            });
            assert_eq!(serial, dispatched, "{finds}");
        }
        // With a format observer the serial writer marks every row.
        let rows: usize = found
            .hit_lists
            .iter()
            .flatten()
            .flat_map(|list| &list.hsplist_array)
            .map(|list| list.hsps.len())
            .sum();
        assert!(rows > 0);
        let observed = |pool: Option<&SearchPool<'_>>| {
            field_run(&found, &spec, true, None, &|tab, out, warn| {
                let mut seen = Rows(0);
                let result = write_tabular(
                    pool,
                    tab,
                    &found.hit_lists,
                    out,
                    warn,
                    Some(&mut FormatProbe::new(&mut seen, 0)),
                );
                assert_eq!(seen.0, rows);
                result
            })
        };
        assert_eq!(observed(None), observed(Some(pool)));
        Ok(())
    })
    .unwrap();
}

// Before a field list's report its subjects are looked at once each (`SubjectRows::of`: the
// distinct subjects of its lists, in order), and a subject's estimate is the bytes that its
// fields write in its rows: a row of only the subject's fields is those bytes, the delimiters
// between them and the newline; a subject of no list counts none.
#[test]
fn a_subjects_rows_are_estimated_at_the_bytes_of_its_fields() {
    let case = field_case(&mut Rng(0x5b_7e), 12, 30);
    let spec = TabularSpec {
        kind: TabularKind::Tabular,
        fields: crate::report::tabular::parse_fields(
            "sseqid sacc saccver sallseqid sallacc slen stitle salltitles",
        ),
        delimiter: b"\t".to_vec(),
        scores: crate::report::tabular::InsertedScores::of_text(
            "sseqid sacc saccver sallseqid sallacc slen stitle salltitles".as_bytes(),
        ),
    };
    // The subject of each row, in order.
    let row_subjects: Vec<u32> = case
        .hit_lists
        .iter()
        .flatten()
        .flat_map(|hit_list| &hit_list.hsplist_array)
        .flat_map(|list| list.hsps.iter().map(|_| list.hsps[0].s_idx))
        .collect();
    let mut distinct = row_subjects.clone();
    distinct.sort_unstable();
    distinct.dedup();
    assert!(distinct.len() > 1);
    crate::utils::threading::with_search_pool(3, "blastn", |pool| {
        let estimates = std::cell::RefCell::new(Vec::new());
        let serial = field_run(&case, &spec, true, None, &|tab, out, warn| {
            let rows = SubjectRows::of(pool, tab, &case.hit_lists, warn.is_some()).expect("found");
            assert_eq!(rows.subjects, distinct);
            assert_eq!(rows.bytes(u32::MAX), 0);
            estimates
                .borrow_mut()
                .extend(row_subjects.iter().map(|&s_idx| rows.bytes(s_idx)));
            write_blastn_tabular(tab, &case.hit_lists, out, warn, None)
        });
        assert_eq!(serial.1, None);
        let report = report_bytes(&serial.0);
        let rows: Vec<usize> = report
            .split_inclusive(|&b| b == b'\n')
            .map(|row| row.len() - spec.fields.len())
            .collect();
        assert_eq!(rows, estimates.into_inner());
        Ok(())
    })
    .unwrap();
}

// With warnings, each row of a report whose rows look taxids up posts its lookups
// (`PieceSink::lookups`: a `(WriteMark, Post)` and an `i32` for each taxid), and its estimate
// counts them (`SubjectRows::of`, `PieceLines::lookup_bytes`): a subject's estimate grows with its
// taxids where a deduplicated list of names writes the same bytes for all of them (`sskingdoms`,
// every taxid of `Eukaryota`), and a piece of rows whose fields are counted at their bytes writes
// and posts at most its estimate, whatever its subjects' taxids (1, 20 and 100). Without
// warnings the rows post nothing, and the estimate counts no post.
#[test]
fn a_rows_lookups_are_in_its_estimate_whatever_its_taxids() {
    const KINGDOM: &[u8] = b"Eukaryota";
    let counts = [1usize, 20, 100];
    let case = FieldCase {
        taxonomies: counts
            .iter()
            .map(|&n| TabularTaxonomy {
                taxid: 1,
                taxids: (1..=n as i32).collect(),
            })
            .collect(),
        names: Some(kingdom_names),
        ..field_case(&mut Rng(0x7a_c6), 40, 4)
    };
    let spec = TabularSpec {
        kind: TabularKind::Tabular,
        fields: crate::report::tabular::parse_fields("sskingdoms"),
        delimiter: b"\t".to_vec(),
        scores: crate::report::tabular::InsertedScores::of_text("sskingdoms".as_bytes()),
    };
    let post = POST_BYTES;
    assert_eq!(post, 32, "the docs' post");
    let taxid = std::mem::size_of::<i32>();
    crate::utils::threading::with_search_pool(2, "blastn", |pool| {
        let (_, error) = field_run(&case, &spec, true, None, &|tab, _, warnings| {
            let warnings = warnings.expect("the report's warnings");
            let rows = SubjectRows::of(pool, tab, &case.hit_lists, true).expect("found");
            assert_eq!(rows.subjects, [0, 1, 2]);
            for (s_idx, &n) in counts.iter().enumerate() {
                assert_eq!(
                    rows.bytes(s_idx as u32),
                    KINGDOM.len() + post + n * taxid,
                    "subject {s_idx} of {n} taxids"
                );
            }
            let quiet = SubjectRows::of(pool, tab, &case.hit_lists, false).expect("found");
            assert_eq!(quiet.bytes, [KINGDOM.len(); 3]);
            let version = report_version();
            let lines = TabularLines::new(tab, &version);
            let mut posted_rows = 0;
            for piece in field_pieces(tab, &lines, &rows, &case.hit_lists, CUT.piece, true) {
                let sink = field_piece(
                    &mut TabularLines::new(tab, &version),
                    &case.hit_lists,
                    &piece,
                    0,
                    Some(&*warnings),
                )?;
                let lookups = sink
                    .out
                    .posts
                    .iter()
                    .filter(|(_, each)| matches!(each, Post::Lookups(_)))
                    .count();
                let posted = lookups * post + sink.out.lookups.len() * taxid;
                // Each row posts its lookups once, and the piece's estimate is its rows' fields
                // (six bytes for the one field, and the name) and their posts.
                assert_eq!(lookups, piece.rows, "{piece:?}");
                assert_eq!(
                    piece.bytes,
                    piece.rows * (ROW_BYTES / 12 + KINGDOM.len()) + posted,
                    "{piece:?}"
                );
                assert!(
                    sink.out.buffer.bytes.len() + posted <= piece.bytes,
                    "{piece:?}"
                );
                posted_rows += lookups;
            }
            assert!(posted_rows > 0);
            Ok(())
        });
        assert_eq!(error, None);
        Ok(())
    })
    .unwrap();
}

// A window counts each of its pieces at its estimate, its posts at its queries' starts and ends
// and `PIECE_COST` (`Piece::cost`), so that it holds about what its budget allows also where its
// queries are of one row or none, whose posts outweigh their bytes: for a field list of three
// fields (`6 qseqid sseqid evalue`, ids of 7 to 10 bytes, one HSP a query: rows estimated at 34 to
// 37 B) and for queries without hit lists, in a report with warnings (each query posts its start
// and its end), each window, counted at its pieces' costs and held at the capacities of their
// buffers as the pool's writer formats them (`PieceSink`, with the posts of the reads), holds
// less than twice its budget. Each window but the last reaches its budget at its last piece,
// many queries share a piece (a `Post::Query` in the middle of a piece; for the queries without
// rows at the mark of the flush of the query before), every query is whole in one piece, in
// order, and the pieces' bytes and the pool's log are the serial writer's, at 2 and 3 threads.
#[test]
fn a_window_of_pieces_of_small_queries_holds_less_than_twice_its_budget() {
    // The numbers of the docs (the module doc, `docs/agents/diagnostics.md`).
    #[cfg(target_pointer_width = "64")]
    {
        assert_eq!(std::mem::size_of::<Piece>(), 64, "the docs' Piece");
        assert_eq!(PIECE_COST, 544, "the docs' PIECE_COST");
    }
    const QUERIES: usize = 12_000;
    let mut rng = Rng(0x0e_c0_57);
    let mut one_row = field_case(&mut rng, QUERIES, 1);
    one_row.subject_ids = ids("Subject_", 3).into_iter().map(Some).collect();
    for (q, hit_list) in one_row.hit_lists.iter_mut().enumerate() {
        let s_idx = (q % 3) as u32;
        let mut list = BlastnHitList::new(1);
        list.hsplist_array.push(BlastnHspList {
            oid: s_idx,
            query_index: q as u32,
            hsps: vec![inside_hsp(
                &mut rng,
                (q as u32, one_row.query_lengths[q]),
                (s_idx, one_row.subject_lengths[s_idx as usize]),
            )],
            best_evalue: 0.0,
        });
        list.hsplist_count = 1;
        *hit_list = Some(list);
    }
    let rowless = FieldCase {
        hit_lists: (0..QUERIES).map(|_| None).collect(),
        ..field_case(&mut rng, QUERIES, 1)
    };
    let spec = TabularSpec {
        kind: TabularKind::Tabular,
        fields: crate::report::tabular::parse_fields("qseqid sseqid evalue"),
        delimiter: b"\t".to_vec(),
        scores: crate::report::tabular::InsertedScores::of_text("qseqid sseqid evalue".as_bytes()),
    };
    for (rows, case) in [(1usize, &one_row), (0, &rowless)] {
        let serial = field_run(case, &spec, true, None, &|tab, out, warn| {
            write_blastn_tabular(tab, &case.hit_lists, out, warn, None)
        });
        assert_eq!(serial.1, None);
        for threads in [2usize, 3] {
            crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
                let what =
                    |at: usize| format!("{rows} row(s) a query, threads {threads}, window {at}");
                let budget = CUT.window * pool.threads();
                let windows = field_windows(pool, CUT, case, &spec, true);
                assert!(windows.len() > 1, "{}", what(0));
                for (at, window) in windows.iter().enumerate() {
                    let cost: usize = window.iter().map(|piece| piece.cost(true)).sum();
                    let last = window.last().expect("a piece").cost(true);
                    assert!(cost - last < budget, "{}", what(at));
                    assert!(at + 1 == windows.len() || cost >= budget, "{}", what(at));
                }
                let pieces: Vec<&Piece> = windows.iter().flatten().collect();
                assert!(
                    pieces.len() * 100 < QUERIES,
                    "{}: {}",
                    what(0),
                    pieces.len()
                );
                let parts: Vec<(usize, QueryPart, bool)> =
                    pieces.iter().flat_map(|piece| piece.parts()).collect();
                assert_eq!(parts.len(), QUERIES, "{}", what(0));
                for (q_idx, &(q, part, ends)) in parts.iter().enumerate() {
                    assert!(q == q_idx && part.header && ends, "{q_idx} {part:?}");
                    assert!(part.rows >= rows, "{q_idx} {part:?}");
                }
                // What each window holds as the pool's writer formats its pieces, and their bytes.
                let held = std::cell::RefCell::new(Vec::new());
                let formatted = std::cell::RefCell::new(Vec::new());
                let (_, error) = field_run(case, &spec, true, None, &|tab, _, warnings| {
                    let warnings = warnings.expect("the report's warnings");
                    let version = report_version();
                    for window in &windows {
                        let mut window_held = 0;
                        for piece in window {
                            let sink = field_piece(
                                &mut TabularLines::new(tab, &version),
                                &case.hit_lists,
                                piece,
                                0,
                                Some(&*warnings),
                            )?;
                            let out = &sink.out;
                            let starts = out
                                .posts
                                .iter()
                                .filter(|(_, post)| matches!(post, Post::Query(_)))
                                .count();
                            assert_eq!(starts, piece.end_q - piece.q_idx + 1, "{piece:?}");
                            window_held += PIECE_COST
                                + out.buffer.capacity_bytes()
                                + out.posts.capacity() * POST_BYTES
                                + out.lookups.capacity() * std::mem::size_of::<i32>();
                            formatted.borrow_mut().extend_from_slice(&out.buffer.bytes);
                        }
                        held.borrow_mut().push(window_held);
                    }
                    Ok(())
                });
                assert_eq!(error, None);
                for (at, &window_held) in held.borrow().iter().enumerate() {
                    assert!(window_held < 2 * budget, "{}: {window_held} B", what(at));
                }
                assert_eq!(
                    formatted.into_inner(),
                    report_bytes(&serial.0),
                    "{}",
                    what(0)
                );
                let pooled = field_run(case, &spec, true, None, &|tab, out, warn| {
                    let subjects = SubjectRows::of(pool, tab, &case.hit_lists, warn.is_some())
                        .expect("every lookup finds what it asks");
                    write_lines_on_pool(pool, CUT, tab, &subjects, &case.hit_lists, out, warn)
                });
                assert_eq!(serial, pooled, "{}", what(0));
                Ok(())
            })
            .unwrap();
        }
    }
}

/// The names of the taxids 1 to 100, each of the super kingdom `Eukaryota`, without texts.
fn kingdom_names() -> TabularNames {
    TabularNames::of_answers(
        Some("blastn"),
        Vec::new(),
        (1..=100)
            .map(|taxid| {
                let names = crate::seqdb::taxdb::TaxNames {
                    taxid,
                    scientific_name: b"Homo sapiens".to_vec(),
                    common_name: b"human".to_vec(),
                    blast_name: b"primates".to_vec(),
                    super_kingdom: Ok(b"Eukaryota".to_vec()),
                };
                (taxid, (Some(names), Vec::new()))
            })
            .collect(),
    )
}

// A piece of rows of the default fields reserves the ends of its writes by rows
// (`Piece::default_ends`), and its writes take no more: a row in its longest forms (an E-value in
// a base form of three writes, a bit score of four, ten-digit coordinates) makes
// `DEFAULT_ROW_WRITES` writes and the others fewer, and a query's header lines of outfmt 7 take
// `HEADER_ENDS` bytes; at outfmt 6 and 7 and two cuts. A piece whose rows are all in their longest
// forms takes all it reserves.
#[test]
fn a_default_rows_writes_are_in_its_reservation() {
    // `{:.3}` (0.052, 0.001), `{:.2}` that rounds to 1.00, `{:.1}` (1.5, 10.0).
    let long_evalues = [0.0523, 0.0009, 0.996, 1.5, 9.96];
    // ` 9.5`, ` 1.0`, ` 5.2`, `-5.5`, `-12.2`.
    let long_bits = [9.5, 1.0, 5.25, -5.5, -12.25];
    let short_evalues = [0.0, 1e-50, 0.5, 0.0999, 15.0, 1e300, f64::INFINITY];
    let short_bits = [0.0, 0.5, 50.0, 99.95, 2000.0, 1e6, f64::INFINITY];
    let mut rng = Rng(0x2079);
    let with = |rng: &mut Rng, q_idx: u32, s_idx: u32, e_value: f64, bit_score: f64| BlastnHsp {
        q_start: 1_000_000_000,
        q_end: 1_999_999_999,
        s_start: 4_000_000_000,
        s_end: 3_000_000_001,
        e_value,
        bit_score,
        ..hsp(rng, q_idx, s_idx)
    };
    let config = OutputConfig::ncbi_compat();
    let query_ids = query_ids("query_", 2);
    let subject_ids: Vec<SubjectId> = ids("lcl|subject_", 2).into_iter().map(Some).collect();
    let mut hsp_index = 0;
    let mut row_ends = |hsp: &BlastnHsp| {
        let mut buffer = CutBuffer::of_writes(0, 0);
        write_hsp_rows(
            &mut buffer,
            std::slice::from_ref(hsp),
            &query_ids,
            &subject_ids,
            &config,
            &mut hsp_index,
            None,
            None,
        )
        .unwrap();
        write_ends(buffer)
    };
    for &e_value in &long_evalues {
        for &bit_score in &long_bits {
            let hsp = with(&mut rng, 0, 0, e_value, bit_score);
            assert_eq!(
                row_ends(&hsp),
                (DEFAULT_ROW_WRITES, DEFAULT_ROW_WRITES),
                "{e_value} {bit_score}"
            );
        }
    }
    for &e_value in long_evalues.iter().chain(&short_evalues) {
        for &bit_score in long_bits.iter().chain(&short_bits) {
            let hsp = with(&mut rng, 1, 1, e_value, bit_score);
            let (writes, bytes) = row_ends(&hsp);
            assert!(
                writes <= DEFAULT_ROW_WRITES,
                "{e_value} {bit_score}: {writes}"
            );
            // `{:.0}` of 1e300 is one write of 301 bytes, whose end takes two.
            let long_number = usize::from(e_value == 1e300);
            assert_eq!(bytes, writes + long_number, "{e_value} {bit_score}");
        }
    }

    // Two queries of two subjects: the first's rows all in their longest forms, the second's
    // one in three.
    let hit_lists: Vec<Option<BlastnHitList>> = (0..2u32)
        .map(|q_idx| {
            let mut list = BlastnHitList::new(2);
            for s_idx in 0..2u32 {
                let hsps = (0..300usize)
                    .map(|k| {
                        let (e_value, bit_score) = if q_idx == 0 || k % 3 == 0 {
                            (long_evalues[k % 5], long_bits[k / 5 % 5])
                        } else {
                            (short_evalues[k % 7], short_bits[k / 7 % 7])
                        };
                        with(&mut rng, q_idx, s_idx, e_value, bit_score)
                    })
                    .collect();
                list.hsplist_array.push(BlastnHspList {
                    oid: s_idx,
                    query_index: q_idx,
                    hsps,
                    best_evalue: 0.0,
                });
            }
            list.hsplist_count = list.hsplist_array.len();
            Some(list)
        })
        .collect();
    let case = Case {
        hit_lists,
        query_ids: query_ids("query_", 2),
        subject_ids: ids("lcl|subject_", 2).into_iter().map(Some).collect(),
        query_titles: query_titles("query title ", 2),
        unsearched: vec![false; 2],
        warnings: (0..2)
            .map(|_| crate::report::diag_log::Posts::new())
            .collect(),
        reads: Vec::new(),
    };
    let subject_title = b"lcl|subjects";
    for (format, header_bytes, header_ends) in [
        (BlastnOutputFormat::Tabular, 0, 0),
        (
            BlastnOutputFormat::TabularWithComments,
            HEADER_BYTES + subject_title.len(),
            HEADER_ENDS,
        ),
    ] {
        for piece_bytes in [2000, PIECE_BYTES] {
            let (mut rows, mut alone) = (0, 0);
            for piece in pieces(&case, header_bytes, RowBytes::STD, piece_bytes, false) {
                let what = format!("{format:?} {piece_bytes} {piece:?}");
                let ends = piece.default_ends(header_ends);
                let mut out = PieceLines::new(piece.bytes, ends, piece.posts(false));
                // Each query's part as the pool formats it (`write_on_pool`): its header lines
                // where it begins in the piece, then its rows.
                for (q_idx, part, _) in piece.parts() {
                    if part.header {
                        write_query_header(
                            &mut out.buffer,
                            q_idx,
                            case.hit_lists[q_idx].as_ref(),
                            format,
                            &case.query_titles,
                            subject_title,
                            &case.unsearched,
                        )
                        .unwrap();
                    }
                    let lists = lists_of(&case.hit_lists, q_idx);
                    for (list, hsp) in part_rows(lists, part) {
                        write_hsp_rows(
                            &mut out.buffer,
                            std::slice::from_ref(&lists[list].hsps[hsp]),
                            &case.query_ids,
                            &case.subject_ids,
                            &config,
                            &mut hsp_index,
                            None,
                            None,
                        )
                        .unwrap();
                    }
                }
                let (_, bytes) = write_ends(out.buffer);
                // A piece of the first query's rows alone, all in their longest forms, takes all
                // it reserves.
                if piece.end_q == 0 {
                    assert_eq!(bytes, ends, "{what}");
                    alone += 1;
                } else {
                    assert!(bytes <= ends, "{what}: {bytes} > {ends}");
                }
                rows += piece.rows;
            }
            assert_eq!(rows, 1200, "{format:?} {piece_bytes}");
            assert!(alone > 0, "{format:?} {piece_bytes}");
        }
    }
}

/// The writes of `buffer` (`CutBuffer::of_writes`) and the bytes of their ends: one LEB128 byte
/// for each 7 bits, or part of them, of a write's length (`WriteEnds`).
fn write_ends(buffer: CutBuffer) -> (usize, usize) {
    let (_, cuts) = buffer.into_parts();
    let (mut writes, mut bytes, mut last) = (0, 0, 0);
    for (at, cut) in cuts.cut_list() {
        if matches!(cut, crate::report::ostream::Cut::Insertion) {
            let bits = (usize::BITS - (at - last).leading_zeros()) as usize;
            writes += 1;
            bytes += bits.div_ceil(7);
            last = *at;
        }
    }
    (writes, bytes)
}

/// The rows of `part` of a query whose HSP lists are `lists` (`Piece::parts`), in order: the list
/// and the HSP of each.
fn part_rows(lists: &[BlastnHspList], part: QueryPart) -> Vec<(usize, usize)> {
    lists
        .iter()
        .enumerate()
        .flat_map(|(list, of_list)| (0..of_list.hsps.len()).map(move |hsp| (list, hsp)))
        .skip_while(|&at| at < (part.list, part.hsp))
        .take(part.rows)
        .collect()
}

/// The rows of `piece` of the report of `hit_lists`, in order (`part_rows` of each of its
/// queries' parts): the query, the list and the HSP of each.
fn piece_rows(hit_lists: &[Option<BlastnHitList>], piece: &Piece) -> Vec<(usize, usize, usize)> {
    piece
        .parts()
        .flat_map(|(q_idx, part, _)| {
            part_rows(lists_of(hit_lists, q_idx), part)
                .into_iter()
                .map(move |(list, hsp)| (q_idx, list, hsp))
        })
        .collect()
}

/// The rows of the report of `hit_lists` that `piece` holds (`rows_before` of its first): a
/// piece holds consecutive rows of the report, across its queries.
fn piece_span(hit_lists: &[Option<BlastnHitList>], piece: &Piece) -> std::ops::Range<usize> {
    let start = rows_before(hit_lists, piece.q_idx, piece.list, piece.hsp);
    start..start + piece.rows
}

/// The rows of the report of `hit_lists` before row `hsp` of HSP list `list` of query `q_idx`.
fn rows_before(
    hit_lists: &[Option<BlastnHitList>],
    q_idx: usize,
    list: usize,
    hsp: usize,
) -> usize {
    let rows = |lists: &[BlastnHspList]| lists.iter().map(|list| list.hsps.len()).sum::<usize>();
    (0..q_idx)
        .map(|q| rows(lists_of(hit_lists, q)))
        .sum::<usize>()
        + rows(&lists_of(hit_lists, q_idx)[..list])
        + hsp
}

// An end of the run in a piece in the middle of a window: on the pool, a row whose subject's
// letters cannot be read (an HSP of a subject not in the set, `xml_rows_into`) ends its piece
// (`PieceEnd::Error`) while the window's later pieces are formatted; on the calling thread, the
// read of a subject (`Post::SubjectRead`) whose text the warnings' sink fails to write. The
// pool's log is the serial writer's: its rows up to the error and none after it, its flushes and
// warnings, and its error's text; at 2 and 3 threads and two cuts.
#[test]
fn an_error_in_the_middle_of_a_window_ends_the_report_there() {
    const SEED: u64 = 0xe7_7e;
    let spec = TabularSpec {
        kind: TabularKind::Tabular,
        fields: crate::report::tabular::parse_fields(
            "qseqid sseqid qstart qend sstart send sseq btop evalue",
        ),
        delimiter: b"\t".to_vec(),
        scores: crate::report::tabular::InsertedScores::of_text(
            "qseqid sseqid qstart qend sstart send sseq btop evalue".as_bytes(),
        ),
    };
    let cuts = [
        Cut {
            piece: 700,
            window: 1200 + 2 * PIECE_COST,
        },
        Cut {
            piece: 1500,
            window: 3000 + 2 * PIECE_COST,
        },
    ];
    let lines = |events: &[Event]| report_bytes(events).iter().filter(|&&b| b == b'\n').count();
    let (mut ends, mut posts) = (0, 0);
    for threads in [2usize, 3] {
        crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
            for cut in cuts {
                let good = field_case(&mut Rng(SEED), 20, 12);
                // The windows of a case as `write_lines_on_pool` takes them.
                let windows = |case: &FieldCase| field_windows(pool, cut, case, &spec, true);
                // Whether the piece of `case` with the report's row `row` (`rows_before`) is
                // neither its window's first nor its last.
                let inside_at = |case: &FieldCase, row: usize| {
                    windows(case).iter().any(|window| {
                        window.iter().enumerate().any(|(at, piece)| {
                            piece_span(&case.hit_lists, piece).contains(&row)
                                && at > 0
                                && at + 1 < window.len()
                        })
                    })
                };
                // The pieces of `good` with rows that are neither their window's first nor its
                // last.
                let inside: Vec<Piece> = windows(&good)
                    .into_iter()
                    .flat_map(|window| {
                        let n = window.len();
                        window
                            .into_iter()
                            .enumerate()
                            .filter(move |(at, piece)| *at > 0 && *at + 1 < n && piece.rows > 0)
                            .map(|(_, piece)| piece)
                    })
                    .collect();
                assert!(!inside.is_empty(), "threads {threads} {cut:?}");
                let serial = |case: &FieldCase, fail: Option<&[u8]>| {
                    field_run_with(case, &spec, true, None, fail, &|tab, out, warn| {
                        write_blastn_tabular(tab, &case.hit_lists, out, warn, None)
                    })
                };
                let pooled = |case: &FieldCase, fail: Option<&[u8]>| {
                    field_run_with(case, &spec, true, None, fail, &|tab, out, warn| {
                        let subjects = SubjectRows::of(pool, tab, &case.hit_lists, warn.is_some())
                            .expect("every lookup finds what it asks");
                        write_lines_on_pool(pool, cut, tab, &subjects, &case.hit_lists, out, warn)
                    })
                };
                let whole = serial(&good, None);
                assert_eq!(whole.1, None);
                // The run ends on the pool: a row in the piece (not its list's first, whose
                // subject the list's values read) asks for the letters of subject 7.
                for piece in inside.iter().step_by(3) {
                    let rows: Vec<(usize, usize, usize)> = piece_rows(&good.hit_lists, piece)
                        .into_iter()
                        .filter(|&(_, _, hsp)| hsp > 0)
                        .collect();
                    let Some(&(q_idx, list, hsp)) = rows.get(rows.len() / 2) else {
                        continue;
                    };
                    let mut broken = field_case(&mut Rng(SEED), 20, 12);
                    broken.hit_lists[q_idx].as_mut().unwrap().hsplist_array[list].hsps[hsp].s_idx =
                        7;
                    // The premise on the input that runs: the cut of `broken` (whose row of
                    // subject 7 has another estimate) keeps the row in the middle of a window.
                    let row = rows_before(&broken.hit_lists, q_idx, list, hsp);
                    if !inside_at(&broken, row) {
                        continue;
                    }
                    let what =
                        format!("threads {threads} {cut:?} query {q_idx} list {list} hsp {hsp}");
                    let expected = serial(&broken, None);
                    let error = expected.1.clone().unwrap_or_default();
                    assert!(
                        error.contains("BLASTN HSP of an unknown subject"),
                        "{what}: {error}"
                    );
                    assert_eq!(lines(&expected.0), row, "{what}");
                    assert!(row < lines(&whole.0), "{what}");
                    assert_eq!(pooled(&broken, None), expected, "{what}");
                    ends += 1;
                }
                // A post fails on the calling thread: the read of the subject of a list that
                // starts in the piece, whose text (`field_case`'s `T<query>.<subject>`) the sink
                // fails to write; a subject without a read in its query writes none.
                for piece in &inside {
                    for (q_idx, list, hsp) in piece_rows(&good.hit_lists, piece) {
                        if hsp > 0 {
                            continue;
                        }
                        let text =
                            format!("T{q_idx}.{}\n", lists_of(&good.hit_lists, q_idx)[list].oid);
                        let expected = serial(&good, Some(text.as_bytes()));
                        let Some(error) = &expected.1 else {
                            continue;
                        };
                        let what = format!("threads {threads} {cut:?} read {text:?}");
                        assert!(error.contains("the sink of the warnings failed"), "{what}");
                        assert!(lines(&expected.0) < lines(&whole.0), "{what}");
                        assert_eq!(pooled(&good, Some(text.as_bytes())), expected, "{what}");
                        posts += 1;
                    }
                }
            }
            Ok(())
        })
        .unwrap();
    }
    assert!(ends >= 4, "{ends} ends of the run");
    assert!(posts >= 4, "{posts} failed posts");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:632-658
// A query whose `InsertSubjectScores` throws (`qcovus` of a gapped search's list headed by an
// HSP outside its query context, left of its record: `CDense_seg::GetSeqStop(): Row is empty`)
// ends the run after its header and before any of its rows, whatever its pieces: the query's
// coverages, made once for the query (`list_coverages`), are `uniq_seq_coverage`'s exception,
// with which each of its pieces on the pool ends before any row, and the calling thread writes
// only the first piece's end. The pool's log is the serial writer's (the queries before it, the
// header, the exception's text), with the throwing list after the query's first: in pieces of
// one row and small windows that hold the query's first piece and the piece of that list's
// first row, and in pieces of a few queries in which the query begins after the piece's first
// query (the run ends in a piece's second query or a later one, whose report is whole in the
// piece or goes on in the next); outfmt 6 and 7, at 2 and 3 threads.
#[test]
fn a_query_whose_coverage_throws_ends_the_run_in_each_of_its_pieces() {
    const SEED: u64 = 0xc0_5e;
    for (kind, window, spans) in [
        (TabularKind::Tabular, 100 + 4 * PIECE_COST, [200, 400, 800]),
        (
            TabularKind::Commented,
            600 + 10 * PIECE_COST,
            [800, 1600, 3200],
        ),
    ] {
        let spec = TabularSpec {
            kind,
            fields: crate::report::tabular::parse_fields("qseqid sseqid qcovus evalue"),
            delimiter: b"\t".to_vec(),
            scores: crate::report::tabular::InsertedScores::of_text(
                "qseqid sseqid qcovus evalue".as_bytes(),
            ),
        };
        // Pieces of one row, and pieces of a few queries in windows of a few pieces.
        let cuts: Vec<Cut> = std::iter::once(Cut { piece: 1, window })
            .chain(spans.map(|piece| Cut {
                piece,
                window: 2 * piece + 4 * PIECE_COST,
            }))
            .collect();
        for threads in [2usize, 3] {
            // The runs that end in a piece's first query (pieces of one row) and in a later one.
            let (mut ends, mut later) = (0, 0);
            crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
                for &cut in &cuts {
                    // The windows of a case as `write_lines_on_pool` takes them.
                    let windows = |case: &FieldCase| field_windows(pool, cut, case, &spec, false);
                    let run = |case: &FieldCase, pooled: bool| {
                        field_run(case, &spec, false, None, &|tab, out, warn| {
                            if pooled {
                                let subjects =
                                    SubjectRows::of(pool, tab, &case.hit_lists, warn.is_some())
                                        .expect("every lookup finds what it asks");
                                write_lines_on_pool(
                                    pool,
                                    cut,
                                    tab,
                                    &subjects,
                                    &case.hit_lists,
                                    out,
                                    warn,
                                )
                            } else {
                                write_blastn_tabular(tab, &case.hit_lists, out, warn, None)
                            }
                        })
                    };
                    let good = field_case(&mut Rng(SEED), 20, 4);
                    for q_idx in 0..good.hit_lists.len() {
                        // The query's second list with rows, whose first HSP becomes one outside
                        // the query context.
                        let Some(list) = lists_of(&good.hit_lists, q_idx)
                            .iter()
                            .enumerate()
                            .filter(|(_, list)| !list.hsps.is_empty())
                            .map(|(at, _)| at)
                            .nth(1)
                        else {
                            continue;
                        };
                        let mut broken = field_case(&mut Rng(SEED), 20, 4);
                        let hsp = &mut broken.hit_lists[q_idx].as_mut().unwrap().hsplist_array
                            [list]
                            .hsps[0];
                        (hsp.internal_q_offset_0, hsp.internal_q_end_0) = (-500, -400);
                        assert!(hsp.starts_left_of_record(0, false));
                        let row = rows_before(&broken.hit_lists, q_idx, list, 0);
                        // Whether the query begins in `piece` (its header lines' part).
                        let begins = |piece: &Piece| {
                            piece.parts().any(|(q, part, _)| q == q_idx && part.header)
                        };
                        let cut_windows = windows(&broken);
                        // The premise: in pieces of one row, one window holds the query's first
                        // piece and the piece of the list's first row; in pieces of a few
                        // queries, the query begins in a piece after the piece's first query.
                        let premise = if cut.piece == 1 {
                            cut_windows.iter().any(|window| {
                                window.iter().any(&begins)
                                    && window.iter().any(|piece| {
                                        !begins(piece)
                                            && piece_span(&broken.hit_lists, piece).contains(&row)
                                    })
                            })
                        } else {
                            cut_windows
                                .iter()
                                .flatten()
                                .any(|piece| piece.q_idx < q_idx && q_idx <= piece.end_q)
                        };
                        if !premise {
                            continue;
                        }
                        let what =
                            format!("{kind:?} threads {threads} {cut:?} query {q_idx} list {list}");
                        let expected = run(&broken, false);
                        let error = expected.1.clone().unwrap_or_default();
                        assert!(error.contains("Row is empty"), "{what}: {error}");
                        let report = String::from_utf8(report_bytes(&expected.0)).unwrap();
                        assert!(
                            !format!("\n{report}").contains(&format!("\nQuery_{q_idx}\t")),
                            "{what}: {report}"
                        );
                        assert_eq!(run(&broken, true), expected, "{what}");
                        if cut.piece == 1 {
                            ends += 1;
                        } else {
                            later += 1;
                        }
                    }
                }
                Ok(())
            })
            .unwrap();
            assert!(
                ends >= 1 && later >= 1,
                "{kind:?} threads {threads}: {ends} ends of the run in a piece's first query, \
                 {later} in a later one"
            );
        }
    }
}
