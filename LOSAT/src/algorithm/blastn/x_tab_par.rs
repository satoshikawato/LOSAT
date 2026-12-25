//! EXPERIMENT (LOSAT_X_BNTABPAR): the rows of BLASTN's tabular reports (outfmt 6, 7, 10 and 20,
//! with the default fields or any field list) formatted on the search's pool.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:828-832
//! NCBI prints the rows of a query's alignments one after another, and the queries of a batch one
//! after another, on the thread of the application's loop. LOSAT's serial writers do the same on
//! the thread of `run_in_pool`'s batch loop, while the other threads of the search's pool wait:
//! 31,168 cDNAs against 3 Mb with `-task blastn` (1.02 M rows, 90 query batches written one at a
//! time by LOSAT_X_RPTSTREAM, no query-batch slots) spent 0.88 s in the report calls at 8, 16 and
//! 32 threads alike (ws, 2026-10-24), 87 % of it in the rows (`write_hit_fields_bytes`, local
//! perf).
//!
//! One writer, two entry points. `write_output` takes the default fields
//! (`write_output_blastn_hitlists_to_writer`, `hsp.rs`), `write_tabular` a field list, a
//! delimiter, outfmt 10 and 20 (`write_blastn_tabular`, `tabular.rs`). Both cut the report into
//! pieces by one rule (below) and format the pieces of a window on the pool; they differ in the
//! function that formats a piece: the default fields' `write_query_header` and `write_hsp_rows`
//! (the two parts of the serial function of one query, `write_query_rows`), and for a field list
//! the serial writer's own function of a query's lines (`TabularLines::write_query_lines`), called
//! for a part of the query (`QueryPart`) into a sink of the piece (`PieceSink`).
//!
//! The choices of line PAUD-D1B (Owner-delegated 2026-12-13, rows of
//! `docs/decisions/OWNER_DECISIONS.d/2079.md`): the one switch `LOSAT_X_BNTABPAR` covers every
//! BLASTN tabular report, the default fields or any field list; one cut by estimated bytes serves
//! both; the serial writer runs only where the pool's bytes could differ (the correctness
//! fallbacks below), with no rule on sizes, threads or options.
//!
//! What the switch changes (read once per process, `mode`), when the caller gives a pool of two
//! threads or more (`pool`: the search's pool; the existing path condition), and no correctness
//! fallback below holds: the report's rows are cut into pieces (`Piece`) of one query (the first
//! piece of each query with its outfmt 7 header, `# ` lines, where the report has them; a query
//! without rows is one piece of no row), each of about `PIECE_BYTES` estimated bytes (`Pieces`:
//! a piece ends with the row that reaches them, and has one row at least). A row is estimated at
//! the bytes of its query's and its subject's fields (`RowParts`: the two ids of the default
//! fields, `RowIds`; for a field list the query's ids and every field of the subject, its ids
//! and their lists, its length, titles and taxonomy, at their bytes in its rows, with the posts
//! of its lookups where it posts them, `RowFields`),
//! `RowBytes::fixed` (`ROW_BYTES` for 12 fields, scaled by the number of fields, and each byte
//! of a delimiter longer than one) and `RowBytes::letters` times the HSP's length for each of
//! `qseq`, `sseq` and `btop`; a query's first piece in a report with header lines counts them
//! (`HEADER_BYTES` and the subject title for the default fields, `TabularLines::header_bytes`
//! for a field list) and the query's title. The pieces are taken in windows
//! (`Pieces::window`) that count at least `WINDOW_BYTES` per thread of the pool, each piece at its
//! estimated bytes and `PIECE_COST`, what it holds besides them (`Piece::cost`), and the pool
//! formats each piece of a window into a buffer of its own (`PieceLines`). The calling thread then
//! replays the window's pieces in order, before the next window is formatted: at the first piece of
//! a query the flush of the query before it (`~CBlastTabularInfo`, `ncbi_flush`) and the query's
//! warnings (`QueryWarnings::before_query`, which flush the report written so far and write to
//! their own sink), then the piece's bytes, each write of the formatting function one insertion
//! into the stream (`CutBuffer::of_writes`, `write_posted`), as where the serial writer writes into
//! the stream, and last the report's last line (`write_tabular_epilog`,
//! `TabularLines::write_epilog`).
//!
//! What a piece posts instead of doing. A row of the serial writer can act on the report besides
//! writing bytes; a piece records each such act at its place among its bytes (`Post`), and the
//! calling thread makes it there, with the serial writer's sink (`SerialLines`) and the query's
//! warnings: the read of a subject that writes texts (`Post::SubjectRead`, at the first row of the
//! subject, for the queries whose reads write texts, `QueryWarnings::reads_with_texts`), the read
//! of a definition line (`Post::TitleRead`) and the taxonomy lookups of a row whose texts the
//! warnings write (`Post::Lookups`, the taxids in `PieceLines::lookups`). A piece that reaches an end of
//! the run (`PieceEnd`: a NCBI exception, a row that stops the query, or an error of its writer)
//! keeps it with its bytes and posts before it; the calling thread ends the run there, with the
//! serial writer's functions (`LineSink::run_end`, `LineSink::row_stop_end`), and the pieces
//! formatted after it are not written.
//!
//! Field lists: the fields `qcovs` and `qcovus` of a row read the coverage of its query's subjects
//! (`query_coverage`); before each window the coverages of the queries whose rows are in more than
//! one piece are made on the pool, once for each query, and kept for the pieces of the query in
//! the next window (`coverages`). Where `InsertSubjectScores` throws, the query's coverage is the
//! exception, with which each of its pieces ends before any row (the calling thread writes only
//! the first piece's end: the run ends there). Before the report, `SubjectRows::of` reads on the
//! pool the values of each distinct subject of the report's lists once (and once for each query
//! whose report shows a query Bioseq for it, `seen_at`): whether every lookup of their rows finds
//! what it asks (`SubjectValues::finds_every_lookup`), and the bytes of the subject's fields in a
//! row with the posts of the row's lookups (the pieces' estimates, `RowFields`).
//!
//! Why the bytes are those of the serial writer: the pieces of a query, in order, are the parts
//! of the one part `WHOLE` that the serial writer writes for it (the header and then its HSP
//! lists' rows in order), formatted by the same function into buffers instead of the writer; a row
//! reads only its HSP, the subject's values, the ids and the fixed configuration, the header only
//! its query's title, hit list and the subject title, and the pieces do not carry a value from one
//! to the next except the ones above (the coverages, made once for the query; the running HSP
//! index is read only by the format observer, which keeps the serial writer). The serial writer
//! is the same function for each query in order, with the query's warnings before it. Writing to
//! a buffer cannot fail, so a failed write is one of the writer, which ends the run as before.
//!
//! Off (the serial writer): the switch off (`LOSAT_X_BNTABPAR=0`, every tabular report); no pool
//! or one of one thread (`-num_threads 1`, builds without the `parallel` feature, Wasm without
//! threads). Where the pool is there and the report still goes the serial way, a correctness
//! fallback holds, not a rule on sizes, threads or options. For both writers: a format observer
//! (`FormatProbe`, which marks every row as it is written; the Web adapter). For the default
//! fields: the BLASTN trace (`tracing::enabled`; it logs rows in the serial order); a subject
//! whose load throws or whose id fails, and a `-db` HSP starting left of its query's record (the
//! serial writer writes such rows as the failed lookup leaves them, or stops, `write_query_rows`,
//! which carries the result set's rows from one to the next). For a field list: a subject whose
//! lookups do not all find what they ask (`SubjectRows::of` gives `None`): its rows show the
//! values of the last subject found before it, or stop (`report::tabular::TabularRows`), which a
//! piece that starts after its query's first row does not have. The sizes `ROWS_PER_THREAD`,
//! `ROW_BYTES`, `PIECE_BYTES`, `WINDOW_BYTES`, `PIECE_COST` and `HEADER_BYTES` and the estimates
//! of `RowParts` only size pieces and windows.
//!
//! Memory: the formatted bytes of one window (`WINDOW_BYTES` x threads, less `PIECE_COST` for each
//! of its pieces, plus one piece: about 3.8 MiB at 32 threads with the ~100-byte rows of the cDNA
//! input, whose estimate is near the real bytes, in queries of about 33 rows, a piece each), also
//! for one query of many rows or many queries without rows, and the ends of their writes
//! (`CutBuffer::of_writes`), reserved by rows: `DEFAULT_ROW_WRITES` (29) bytes a row of the default
//! fields, the most writes such a row makes (24 to 29, a byte each but for a write of 128 bytes or
//! more), and `HEADER_ENDS` (14) for a query's header lines of outfmt 7, so that the buffer of the
//! ends does not grow (`Piece::default_ends`), and two bytes a row of a field list, whose rows are
//! each one write (`Piece::field_ends`). With `qseq`, `sseq` or `btop` the window is cut by the
//! HSPs' lengths, so it holds about as many bytes, in fewer rows. At worst a window writes 3.5
//! times its estimate, for any field list and any subject: every field is counted at its bytes (the
//! ids, the subject's fields with their lists, titles and taxonomy names, the header lines with the
//! query's title, the letters of `qseq` and `sseq`) but the numbers and the strand, counted at six
//! bytes with their delimiter, which write at most 20 characters and the delimiter (21 / 6), and
//! `btop`, at most twice its letters. A piece's buffer starts at its estimate and doubles as it
//! grows, so it holds at most 4 times it, and the piece's other blocks, but for the ends reserved
//! by rows and the posts, at most `PIECE_COST` (its `Piece`, its `PieceLines` and the least blocks
//! of its ends and of its flush's cuts), which the window counts for it (a window of fewer than
//! four pieces holds room for four in each of its two `Vec`s, at most ~1.6 KB, still within 4 times
//! what it counts) (Owner-delegated 2026-12-25, a row of
//! `docs/decisions/OWNER_DECISIONS.d/2079.md`): whatever its pieces, a window holds at most 4 times
//! what it counts, ~0.56 MiB per thread (4 x `WINDOW_BYTES`), ~18 MiB at 32 threads, and 4 times
//! the window's last piece. Pieces of one row or none hold about what they count: for `-outfmt "6
//! qseqid sseqid evalue"` with ids of about 10 bytes and one HSP a query, a piece estimated at 38 B
//! counts 614 and holds 544 to 592 B (its `Piece`, 48 to 96, its `PieceLines`, 336, and the blocks
//! of its bytes, 48, of the end of its write, 32, and of its flush's cuts, 80), 144 more with a
//! post: 241 pieces a thread, about 0.13 to 0.17 MiB per thread (4.0 to 5.4 MiB at 32 threads); a
//! query without rows counts 576 and holds 496 to 544 B (384 to 432 for the default fields in
//! outfmt 6, whose flushes are made on the calling thread): 256 pieces a thread, about 0.12 to 0.13
//! MiB per thread (3.9 to 4.3 MiB at 32 threads). Besides, the posts. With warnings, a row of a
//! report with taxonomy names (`checks_taxdb`, `has_singular_names`) whose rows look taxids up
//! posts its lookups: one `(usize, Post)` in `PieceLines::posts` and an `i32` for each taxid in
//! `PieceLines::lookups` (32 B and 4 B a taxid on a 64-bit target), which the row's estimate counts
//! (`SubjectRows::of`, `PieceLines::lookup_bytes`; Owner-delegated 2026-12-25, a row of
//! `docs/decisions/OWNER_DECISIONS.d/2079.md`), so that a window holds fewer such rows as its
//! subjects' taxids grow; each `Vec` doubles as it grows, so that in a piece of two such rows or
//! more it holds at most twice its part of the estimate (a piece of one row starts each at four
//! elements, below). For `-outfmt "6 sskingdoms"`, a row of `Bacteria` of a subject of one taxid is
//! estimated at 50 B (6 for the field, 8 for the name, 32 for the post and 4 for the taxid), which
//! its piece's buffer reserves, and holds 88 to 124 B with the 2 B reserved for the end of its
//! write and its posts (1.8 to 2.5 times), about 0.25 to 0.35 MiB per thread; one of a subject of
//! 20 taxids is estimated at 126 B and holds 240 to 352 B (1.9 to 2.8 times), about 0.27 to 0.39
//! MiB per thread; whatever the taxids, such a row of a piece of two rows or more holds less than 3
//! times its estimate, at most ~0.42 MiB per thread (3 x `WINDOW_BYTES`). A piece of one row (a
//! query of one row) starts each `Vec` at four elements, beyond its estimate and its `PIECE_COST`:
//! for one taxid it counts 626 B and holds 736 to 784 B (1.2 to 1.25 times; the blocks above, with
//! its bytes' block of 64, the posts' of 144 and the lookups' of 32), 236 pieces a thread, about
//! 0.17 to 0.18 MiB per thread, and whatever the taxids less than twice what it counts. The other
//! posts add 32 B each to `posts`, which the estimate does not count (Owner-delegated 2026-12-24, a
//! row of the same file): `SubjectRead`, once for each subject of a query whose reads write texts,
//! and `TitleRead`, for a row whose read of a definition line posts. All of this is memory only:
//! the cut chooses where a piece ends, and the replay writes the same bytes in the same order
//! whatever the pieces are. The coverages of `qcovs` and `qcovus` of the queries in the window, and
//! for a field list `SubjectRows`, 12 bytes for each distinct subject of the report (made with 4
//! bytes for each HSP list and about 40 for each distinct subject, freed before the first window).
//!
//! With LOSAT_X_REACH the decision is recorded once per report call of at least one query
//! (`x_reach!`, in `write_output` and in `write_tabular`; the call of the epilog alone formats no
//! row).
//!
//! No NCBI counterpart for the pieces, windows and buffers: they choose where the same bytes are
//! made and change no value NCBI computes.

use std::io;
use std::sync::{Arc, OnceLock};

use crate::algorithm::common::tabular::SubjectId;
use crate::api::local_blast::FormatProbe;
use crate::report::ostream::{CutBuffer, ReportWrite};
use crate::report::outfmt6::DEFAULT_ROW_WRITES;
use crate::report::query_warnings::{QueryWarnings, TitleDecodes};
use crate::report::tabular::{
    RowStop, StoppedSubject, TabularField, TabularNames, TabularSpec, TabularTaxonomy,
};
use crate::report::OutputConfig;
use crate::utils::threading::SearchPool;

use super::hsp::{
    write_hsp_rows, write_output_blastn_hitlists_to_writer, write_query_header,
    write_tabular_epilog, BlastnHitList, BlastnHspList, BlastnOutputFormat,
};
use super::tabular::{
    query_coverage, report_version, write_blastn_tabular, BlastnTabular, LineSink, QueryCoverage,
    QueryPart, SerialLines, TabularLines,
};

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use rayon::prelude::*;

/// Rows of `ROW_BYTES` per thread of the pool in one window of pieces (`WINDOW_BYTES`).
const ROWS_PER_THREAD: usize = 2048;

/// Bytes of a row of the default fields besides its two ids (eleven tabs, the newline and ten
/// numbers; a tabular row of the cDNA input is ~100 bytes), and of a row of any 12 fields
/// (`RowBytes::of_spec`).
const ROW_BYTES: usize = 72;

/// The most bytes of the ends of the writes of outfmt 7's header lines of a query
/// (`write_query_header`, `write_blastn_outfmt7_header` in `blastn/hsp.rs`) with titles of fewer
/// than 128 bytes: `# BLASTN `, the version and the newline; `# Query: `, the title and the
/// newline; `# Database: `, the subject's title and the newline; the fields line of a query with
/// hits, one write of 149 bytes in two; `# `, the count and ` hits found`: 13 writes in 14 bytes.
/// A title of 128 bytes or more takes more, as an id in a row (`DEFAULT_ROW_WRITES`,
/// `report/outfmt6.rs`).
const HEADER_ENDS: usize = 14;

/// Estimated bytes of the pieces of one window per thread of the pool.
const WINDOW_BYTES: usize = ROWS_PER_THREAD * ROW_BYTES;

/// Estimated bytes of one piece (four pieces per thread in a window of one large query): a piece
/// ends with the row that reaches them.
const PIECE_BYTES: usize = WINDOW_BYTES / 4;

/// The bytes that each piece of a window holds besides those of its estimate, which the window
/// counts for it (`Piece::cost`), so that what a window holds follows its budget whatever its
/// pieces, also pieces of one row or none. Glibc's malloc on a 64-bit target gives a request of
/// `n` bytes a chunk of `n + 8` rounded up to 16, of 32 at least. In the order of the sum: the
/// `Piece`, twice (the window's `Vec` doubles as it grows; a window of fewer than four pieces holds
/// room for four in each of its two `Vec`s, at most ~1.6 KB, still within 4 times what it counts);
/// its `PieceLines` (in a `Vec` of `io::Result<PieceLines>` for the default fields, as large as one
/// of `PieceLines` for a field list); 32 for the chunk of its bytes beyond their estimate (31 at
/// most); 32, the least chunk of the ends of its writes (`CutBuffer::of_writes`: a few bytes for a
/// piece of one row or none); and the cuts of the flush at its query's end for a field list
/// (`TabularLines::write_query_lines`: a `Vec` of four `(usize, Cut)`, 64 bytes in a chunk of 80).
/// 576 bytes on a 64-bit target: 2 x 48 + 336 + 32 + 32 + 80. It only sizes windows.
const PIECE_COST: usize = 2 * std::mem::size_of::<Piece>()
    + std::mem::size_of::<io::Result<PieceLines>>()
    + 32
    + 32
    + 4 * std::mem::size_of::<(usize, crate::report::ostream::Cut)>()
    + 16;

/// Bytes of outfmt 7's header lines besides the two titles.
const HEADER_BYTES: usize = 320;

/// The estimated bytes of a piece and of a window per thread (`PIECE_BYTES`, `WINDOW_BYTES`;
/// the tests cut smaller ones).
#[derive(Clone, Copy, Debug)]
struct Cut {
    piece: usize,
    window: usize,
}

const CUT: Cut = Cut {
    piece: PIECE_BYTES,
    window: WINDOW_BYTES,
};

// No NCBI counterpart: reads the switch once (LOSAT_X_BNTABPAR is a strict-set switch: on unless
// it is `0`). It chooses between two LOSAT code paths with the same result.
fn mode() -> bool {
    static MODE: OnceLock<bool> = OnceLock::new();
    *MODE.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNTABPAR"))
}

/// The pool the tabular rows are formatted on (`Some` with the switch on and a pool of two
/// threads or more), or `None` for the serial writers.
pub(crate) fn pool<'p, 'q>(pool: &'p SearchPool<'q>) -> Option<&'p SearchPool<'q>> {
    const PARALLEL: bool = cfg!(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ));
    (PARALLEL && mode() && pool.enabled() && pool.threads() > 1).then_some(pool)
}

/// `write_output_blastn_hitlists_to_writer`'s report (the default fields): its rows formatted
/// on `pool` (from `pool`) where the rows carry nothing from one to the next, else by the serial
/// writer.
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_output<W: ReportWrite>(
    pool: Option<&SearchPool<'_>>,
    hit_lists: &[Option<BlastnHitList>],
    writer: &mut W,
    query_ids: &[Arc<[u8]>],
    subject_ids: &[SubjectId],
    loads: &crate::report::db_subject::HitLoads,
    output_format: BlastnOutputFormat,
    query_titles: &[Arc<[u8]>],
    subject_title: &[u8],
    unsearched: &[bool],
    epilog: Option<usize>,
    probe: Option<&mut FormatProbe<'_>>,
    warnings: Option<&mut QueryWarnings<'_>>,
    left_of_record: Option<(&crate::blastinput::seq_range::Placements, bool)>,
) -> io::Result<Option<crate::report::tabular::RowStop>> {
    match pool {
        // The serial writer writes the rows of subjects whose load throws or whose id fails, the
        // rows that stop (`write_output_blastn_hitlists_to_writer`), and reports with a `-db` HSP
        // starting left of its query record.
        Some(pool)
            if probe.is_none()
                && !super::tracing::enabled()
                && !loads.any_throws()
                && !subject_ids.iter().any(Option::is_none)
                && left_of_record.is_none() =>
        {
            if !hit_lists.is_empty() {
                crate::utils::xreach::x_reach!("LOSAT_X_BNTABPAR", true);
            }
            write_on_pool(
                pool,
                CUT,
                hit_lists,
                writer,
                query_ids,
                subject_ids,
                output_format,
                query_titles,
                subject_title,
                unsearched,
                epilog,
                warnings,
            )
            .map(|()| None)
        }
        _ => {
            if mode() && !hit_lists.is_empty() {
                crate::utils::xreach::x_reach!("LOSAT_X_BNTABPAR", false);
            }
            write_output_blastn_hitlists_to_writer(
                hit_lists,
                writer,
                query_ids,
                subject_ids,
                loads,
                output_format,
                query_titles,
                subject_title,
                unsearched,
                epilog,
                probe,
                warnings,
                left_of_record,
            )
        }
    }
}

/// `write_blastn_tabular`'s report (a field list, a delimiter, outfmt 10 and 20): its rows
/// formatted on `pool` (from `pool`) where every lookup of its subjects finds what it asks
/// (`SubjectRows::of`), else by the serial writer.
pub(crate) fn write_tabular(
    pool: Option<&SearchPool<'_>>,
    tab: &BlastnTabular<'_>,
    hit_lists: &[Option<BlastnHitList>],
    writer: &mut dyn ReportWrite,
    warnings: Option<&mut QueryWarnings<'_>>,
    probe: Option<&mut FormatProbe<'_>>,
) -> anyhow::Result<()> {
    // The serial writer writes the reports that a format observer marks row by row, and those
    // with a subject whose lookups do not all find what they ask: such a subject's rows show the
    // values of the last subject found before it, or stop (`report::tabular::TabularRows`), which
    // a piece that starts after its query's first row does not have.
    let warns = warnings.is_some();
    let pooled = pool
        .filter(|_| probe.is_none())
        .and_then(|pool| Some((pool, SubjectRows::of(pool, tab, hit_lists, warns)?)));
    match pooled {
        Some((pool, subjects)) => {
            if !hit_lists.is_empty() {
                crate::utils::xreach::x_reach!("LOSAT_X_BNTABPAR", true);
            }
            write_lines_on_pool(pool, CUT, tab, &subjects, hit_lists, writer, warnings)
        }
        None => {
            if mode() && !hit_lists.is_empty() {
                crate::utils::xreach::x_reach!("LOSAT_X_BNTABPAR", false);
            }
            write_blastn_tabular(tab, hit_lists, writer, warnings, probe)
        }
    }
}

/// What a field list's report reads of its subjects before its rows (`SubjectRows::of`): the
/// bytes of each subject's fields in its rows and of the posts of their lookups, the estimate of
/// the rows' bytes besides their query's and their HSP's (`Pieces`, `RowFields`).
struct SubjectRows {
    /// The subjects of the report's HSP lists, by index, each once.
    subjects: Vec<u32>,
    /// The bytes of the fields of each of `subjects` in a row (`TabularLines::subject_bytes`)
    /// and of the post of the row's lookups where it posts them (`PieceLines::lookup_bytes`);
    /// the most of its values', where some query's report shows a query's Bioseq for it.
    bytes: Vec<usize>,
}

impl SubjectRows {
    /// The subjects of `hit_lists`' HSP lists, looked at on `pool`: once for their own values
    /// (`TabularSubjects::values`, where a query's report shows them), and once for each query
    /// whose report shows instead the query Bioseq that NCBI's scope finds for the subject
    /// (`TabularSubjects::seen_at`, `values_for`); `None` where a lookup of the rows of one of
    /// them does not find what it asks (`SubjectValues::finds_every_lookup`; a subject whose
    /// values are refused does not). These are the values that each list's rows show
    /// (`values_for` of the list's query and subject, `TabularLines::write_query_lines`), each
    /// the same for every query whose report shows a subject's own values, so the answer is
    /// that of every list's. Where `warns` (the report has warnings, `PieceSink::warns`) and the
    /// rows look taxids up (`BlastnTabular::names`), each row of a subject posts its lookups
    /// (`PieceSink::lookups`; every row of a subject found sets it, `sets_subject`), and the
    /// subject's bytes count them (`PieceLines::lookup_bytes`), so that the estimate grows with
    /// the subject's taxids as the posts do.
    fn of(
        pool: &SearchPool<'_>,
        tab: &BlastnTabular<'_>,
        hit_lists: &[Option<BlastnHitList>],
        warns: bool,
    ) -> Option<SubjectRows> {
        // The subjects whose rows show their own values, and the (subject, query) pairs whose
        // rows show a query's Bioseq (none where no scope finds one, `seen_at`).
        let (mut own, mut seen) = (Vec::new(), Vec::new());
        for q_idx in 0..hit_lists.len() {
            for first in lists_of(hit_lists, q_idx)
                .iter()
                .filter_map(|list| list.hsps.first())
            {
                match tab.subjects.seen_at(q_idx, first.s_idx as usize) {
                    Some(_) => seen.push((first.s_idx, Some(q_idx))),
                    None => own.push(first.s_idx),
                }
            }
        }
        own.sort_unstable();
        own.dedup();
        let mut asks: Vec<(u32, Option<usize>)> =
            own.into_iter().map(|s_idx| (s_idx, None)).collect();
        if !seen.is_empty() {
            asks.append(&mut seen);
            asks.sort_unstable();
            asks.dedup();
        }
        let version = report_version();
        let lines = TabularLines::new(tab, &version);
        let (spec, program) = (tab.spec, tab.app.name());
        let posts = warns && tab.names.is_some();
        let made = map(pool, &asks, &|&(s_idx, seen): &(u32, Option<usize>)| {
            let values = match seen {
                Some(q_idx) => tab
                    .subjects
                    .values_for(q_idx, s_idx as usize, spec, program),
                None => tab.subjects.values(s_idx as usize, spec, program),
            };
            values
                .ok()
                .filter(|values| values.finds_every_lookup())
                .map(|values| {
                    let lookups = if posts {
                        PieceLines::lookup_bytes(spec, values.taxonomy())
                    } else {
                        0
                    };
                    lines.subject_bytes(&values) + lookups
                })
        });
        let mut rows = SubjectRows {
            subjects: Vec::new(),
            bytes: Vec::new(),
        };
        for (&(s_idx, _), bytes) in asks.iter().zip(made) {
            let bytes = bytes?;
            match (rows.subjects.last(), rows.bytes.last_mut()) {
                (Some(&last), Some(most)) if last == s_idx => *most = (*most).max(bytes),
                _ => {
                    rows.subjects.push(s_idx);
                    rows.bytes.push(bytes);
                }
            }
        }
        Some(rows)
    }

    /// The bytes of the fields of subject `s_idx` in a row, with the post of the row's lookups
    /// where it posts them (0 for one of no list).
    fn bytes(&self, s_idx: u32) -> usize {
        self.subjects
            .binary_search(&s_idx)
            .map_or(0, |at| self.bytes[at])
    }
}

/// The HSP lists of query `q_idx`'s final hit list (none without one).
fn lists_of(hit_lists: &[Option<BlastnHitList>], q_idx: usize) -> &[BlastnHspList] {
    hit_lists[q_idx]
        .as_ref()
        .map_or(&[][..], |list| &list.hsplist_array[..])
}

/// Rows of one query, from HSP `hsp` of HSP list `list` of its hit list on: the first piece of the
/// query (`header`) begins with its header lines, the last (`last`) ends with its last row.
#[derive(Debug)]
struct Piece {
    q_idx: usize,
    header: bool,
    last: bool,
    list: usize,
    hsp: usize,
    rows: usize,
    /// The estimated bytes of the piece (the capacity of its buffer).
    bytes: usize,
}

impl Piece {
    /// The part of its query's report that the piece is (`TabularLines::write_query_lines`).
    fn part(&self) -> QueryPart {
        QueryPart {
            header: self.header,
            list: self.list,
            hsp: self.hsp,
            rows: self.rows,
        }
    }

    /// The bytes that a piece of rows of the default fields reserves for the ends of its writes
    /// (`CutBuffer::of_writes`): `DEFAULT_ROW_WRITES` a row and, for its query's first piece,
    /// `header_ends` for its header lines (`HEADER_ENDS` in outfmt 7, none in outfmt 6), the
    /// most that its writes take where each is shorter than 128 bytes (ids, titles, numbers), so
    /// that the buffer of the ends does not grow. It only reserves memory.
    fn default_ends(&self, header_ends: usize) -> usize {
        self.rows * DEFAULT_ROW_WRITES + if self.header { header_ends } else { 0 }
    }

    /// The bytes that a piece of rows of a field list reserves for the ends of its writes
    /// (`CutBuffer::of_writes`): a row is one write (`LineSink::row`; two where the read of its
    /// title posts), the header lines one, each end at most two bytes for a write of less than
    /// 16 KiB (the buffer grows past them). It only reserves memory.
    fn field_ends(&self) -> usize {
        2 * self.rows + 2
    }

    /// What the piece counts in its window (`Pieces::window`): its estimated bytes and
    /// `PIECE_COST`, the bytes it holds besides them.
    fn cost(&self) -> usize {
        self.bytes.saturating_add(PIECE_COST)
    }
}

/// The estimated bytes of a report's rows (`Pieces`): `fixed`, those of the row's query and of
/// its subject (`RowParts`), and the HSP's length for each of the `letters` fields that grow with
/// the alignment (`qseq`, `sseq`, `btop`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct RowBytes {
    fixed: usize,
    letters: usize,
}

impl RowBytes {
    /// The rows of the default fields.
    const STD: RowBytes = RowBytes {
        fixed: ROW_BYTES,
        letters: 0,
    };

    /// The rows of the fields of `spec`: `ROW_BYTES` for 12 fields (six bytes a field, with its
    /// delimiter of one byte; the default fields' rows are `STD`) and each byte of a longer
    /// delimiter (`delim=`), and the HSP's length for each of `qseq`, `sseq` and `btop`. `qseq`
    /// and `sseq` write one letter for each column of the alignment; `btop`
    /// (`report::tabular::write_btop`) writes the number of each run of identities and two
    /// letters for each other column, so at most two bytes a column (every column a mismatch or
    /// a gap) and less than one where the columns that differ are two identities or more apart,
    /// as in the HSPs of a BLASTN score. The fields of the query's ids and of the subject (its
    /// ids and their lists, its titles and its taxonomy) are counted at their real bytes besides,
    /// with the posts of the row's lookups (`RowFields`). An estimate below a row's bytes only
    /// makes its piece and its window hold more bytes than estimated (memory); the cut chooses
    /// where a piece ends, never a byte of the report.
    fn of_spec(spec: &TabularSpec) -> RowBytes {
        let fields = spec.fields.len();
        let delimiters = fields.saturating_sub(1) * spec.delimiter.len().saturating_sub(1);
        RowBytes {
            fixed: (ROW_BYTES * fields / 12 + delimiters).max(1),
            letters: spec
                .fields
                .iter()
                .filter(|field| {
                    matches!(
                        field,
                        TabularField::QuerySeq | TabularField::SubjectSeq | TabularField::Btop
                    )
                })
                .count(),
        }
    }
}

/// The bytes of a row that its query and its subject decide (`Pieces`), besides `RowBytes`.
trait RowParts {
    /// The bytes of the fields of query `q_idx` in a row.
    fn query(&self, q_idx: usize) -> usize;
    /// The bytes of the fields of subject `s_idx` in a row (for a field list with the posts of
    /// the row's lookups, `SubjectRows::bytes`).
    fn subject(&self, s_idx: u32) -> usize;
}

/// The default fields' rows (`write_on_pool`): the query's and the subject's tabular ids.
struct RowIds<'a> {
    query_ids: &'a [Arc<[u8]>],
    subject_ids: &'a [SubjectId],
}

impl RowParts for RowIds<'_> {
    fn query(&self, q_idx: usize) -> usize {
        self.query_ids.get(q_idx).map_or(7, |id| id.len())
    }

    fn subject(&self, s_idx: u32) -> usize {
        self.subject_ids
            .get(s_idx as usize)
            .map_or(7, |id| id.as_deref().map_or(0, <[u8]>::len))
    }
}

/// A field list's rows (`write_lines_on_pool`): the query's ids (`TabularLines::query_bytes`)
/// and the subject's fields with the posts of their lookups (`SubjectRows::bytes`).
struct RowFields<'p, 't, 'a> {
    lines: &'p TabularLines<'t, 'a>,
    subjects: &'p SubjectRows,
}

impl RowParts for RowFields<'_, '_, '_> {
    fn query(&self, q_idx: usize) -> usize {
        self.lines.query_bytes(q_idx)
    }

    fn subject(&self, s_idx: u32) -> usize {
        self.subjects.bytes(s_idx)
    }
}

/// The pieces of a report's queries in order (`Piece`), from query 0 on, each of about
/// `piece_bytes` estimated bytes (one row at least).
struct Pieces<'a, P> {
    hit_lists: &'a [Option<BlastnHitList>],
    parts: P,
    /// The bytes of a query's header lines besides its title (0 for a report without them),
    /// which its first piece counts with the title, of `titles`.
    header_bytes: usize,
    titles: &'a [Arc<[u8]>],
    row: RowBytes,
    piece_bytes: usize,
    q_idx: usize,
    list: usize,
    hsp: usize,
    header: bool,
}

impl<'a, P: RowParts> Pieces<'a, P> {
    fn new(
        hit_lists: &'a [Option<BlastnHitList>],
        parts: P,
        header_bytes: usize,
        titles: &'a [Arc<[u8]>],
        row: RowBytes,
        piece_bytes: usize,
    ) -> Self {
        Pieces {
            hit_lists,
            parts,
            header_bytes,
            titles,
            row,
            piece_bytes,
            q_idx: 0,
            list: 0,
            hsp: 0,
            header: true,
        }
    }

    /// The next window: the next pieces in order until their costs (`Piece::cost`: the
    /// estimated bytes of each and `PIECE_COST`) reach `budget`; none after the last piece.
    fn window(&mut self, budget: usize) -> Vec<Piece> {
        let mut window = Vec::new();
        let mut cost = 0usize;
        while cost < budget {
            let Some(piece) = self.next() else {
                break;
            };
            cost = cost.saturating_add(piece.cost());
            window.push(piece);
        }
        window
    }
}

impl<P: RowParts> Iterator for Pieces<'_, P> {
    type Item = Piece;

    fn next(&mut self) -> Option<Piece> {
        let q_idx = self.q_idx;
        let lists = match self.hit_lists.get(q_idx)? {
            Some(hit_list) => &hit_list.hsplist_array[..],
            None => &[][..],
        };
        let query_bytes = self.parts.query(q_idx) + self.row.fixed;
        let (list, hsp, header) = (self.list, self.hsp, self.header);
        let mut rows = 0;
        let mut bytes = match self.header_bytes {
            0 => 0,
            _ if !header => 0,
            // A query without a title shows `unknown` (`write_query_header`,
            // `TabularLines::write_query_lines`).
            fixed => fixed + self.titles.get(q_idx).map_or(7, |title| title.len()),
        };
        while self.list < lists.len() && (rows == 0 || bytes < self.piece_bytes) {
            let hsps = &lists[self.list].hsps;
            if self.hsp < hsps.len() {
                let row_bytes = query_bytes + self.parts.subject(hsps[self.hsp].s_idx);
                if self.row.letters == 0 {
                    // The rows of a list are estimated alike: as many as reach the piece's bytes.
                    let room = self
                        .piece_bytes
                        .saturating_sub(bytes)
                        .div_ceil(row_bytes)
                        .max(1);
                    let take = (hsps.len() - self.hsp).min(room);
                    bytes += take * row_bytes;
                    rows += take;
                    self.hsp += take;
                } else {
                    while self.hsp < hsps.len() && (rows == 0 || bytes < self.piece_bytes) {
                        bytes += row_bytes + self.row.letters * hsps[self.hsp].length;
                        rows += 1;
                        self.hsp += 1;
                    }
                }
            }
            if self.hsp == hsps.len() {
                self.list += 1;
                self.hsp = 0;
            }
        }
        while self.list < lists.len() && lists[self.list].hsps.is_empty() {
            self.list += 1;
        }
        let last = self.list == lists.len();
        if last {
            (self.q_idx, self.list, self.hsp, self.header) = (q_idx + 1, 0, 0, true);
        } else {
            self.header = false;
        }
        Some(Piece {
            q_idx,
            header,
            last,
            list,
            hsp,
            rows,
            bytes,
        })
    }
}

/// A piece formatted on the pool: its bytes in the writes its writer made
/// (`CutBuffer::of_writes`), the posts between them, each after the bytes before it, and the
/// end of the run where the serial writer ends there (`PieceEnd`).
struct PieceLines {
    buffer: CutBuffer,
    posts: Vec<(usize, Post)>,
    /// The taxids of the pieces' lookups (`Post::Lookups`).
    lookups: Vec<i32>,
    end: Option<PieceEnd>,
}

impl PieceLines {
    /// A piece of `capacity` estimated bytes in about `ends` bytes of the ends of its writes
    /// (`CutBuffer::of_writes`; both only reserve memory).
    fn new(capacity: usize, ends: usize) -> Self {
        PieceLines {
            buffer: CutBuffer::of_writes(capacity, ends),
            posts: Vec::new(),
            lookups: Vec::new(),
            end: None,
        }
    }

    /// `post` after the bytes written so far.
    fn post(&mut self, post: Post) {
        self.posts.push((self.buffer.bytes.len(), post));
    }

    /// The bytes that a row of a subject of `taxonomy` posts for the lookups of the fields of
    /// `spec` (`PieceSink::lookups`, where the report has warnings): one `(usize, Post)` in
    /// `posts` and an `i32` in `lookups` for each taxid it looks up
    /// (`TabularNames::row_lookups`), 32 bytes and 4 for each taxid on a 64-bit target; none for
    /// a row that looks nothing up, which posts nothing.
    fn lookup_bytes(spec: &TabularSpec, taxonomy: &TabularTaxonomy) -> usize {
        match TabularNames::row_lookups(spec, taxonomy).len() {
            0 => 0,
            taxids => std::mem::size_of::<(usize, Post)>() + taxids * std::mem::size_of::<i32>(),
        }
    }
}

/// A post of a piece (`LineSink`), which the calling thread makes where it comes
/// (`write_posted`).
#[derive(Clone, Debug, PartialEq, Eq)]
enum Post {
    /// The read of the subject `oid` (`LineSink::subject_read`, `QueryWarnings::subject_read`).
    SubjectRead(u32),
    /// A read of the definition line of the subject `oid` that posts (`LineSink::title_read`).
    TitleRead(u32),
    /// The lookups of a row, the taxids `PieceLines::lookups[range]` (`LineSink::lookups`).
    Lookups(std::ops::Range<usize>),
}

/// Where a piece ends the run (`LineSink::run_end`, `LineSink::row_stop_end`), or the error of
/// its writer: the calling thread ends it there, after the piece's bytes and posts before it.
enum PieceEnd {
    Error(anyhow::Error),
    Run(crate::ncbi_exception::NcbiException),
    Row {
        written: Vec<u8>,
        stop: RowStop,
        subject: StoppedSubject,
    },
}

/// The text of the error by which a piece's sink stops its writer at an end that it keeps
/// (`PieceEnd`); never shown.
const PIECE_ENDED: &str = "LOSAT internal error: a piece of a tabular report ended";

/// The sink of a piece's lines on the pool (`TabularLines::write_query_lines`): its bytes, with
/// each post and end kept in place (`PieceLines`) where the serial writer's sink
/// (`SerialLines`) makes it.
struct PieceSink<'t> {
    out: PieceLines,
    /// Whether the query's reads of subjects write texts (`QueryWarnings::reads_with_texts`).
    reads: bool,
    titles: Option<&'t TitleDecodes>,
    /// Whether the report has warnings, which write the lookups' texts.
    warns: bool,
}

impl LineSink for PieceSink<'_> {
    fn lines(&mut self) -> &mut dyn ReportWrite {
        &mut self.out.buffer
    }

    fn row(&mut self, row: &[u8]) -> anyhow::Result<()> {
        io::Write::write_all(&mut self.out.buffer, row)?;
        Ok(())
    }

    fn subject_read(&mut self, _q_idx: usize, oid: u32) -> anyhow::Result<()> {
        if self.reads {
            self.out.post(Post::SubjectRead(oid));
        }
        Ok(())
    }

    fn title_decodes(&self) -> Option<&TitleDecodes> {
        self.titles
    }

    fn title_read(&mut self, oid: u32) -> anyhow::Result<()> {
        self.out.post(Post::TitleRead(oid));
        Ok(())
    }

    fn lookups(
        &mut self,
        _names: &TabularNames,
        spec: &TabularSpec,
        taxonomy: &TabularTaxonomy,
    ) -> anyhow::Result<()> {
        if self.warns {
            let lookups = TabularNames::row_lookups(spec, taxonomy);
            if !lookups.is_empty() {
                let from = self.out.lookups.len();
                self.out.lookups.extend_from_slice(&lookups);
                let range = from..self.out.lookups.len();
                self.out.post(Post::Lookups(range));
            }
        }
        Ok(())
    }

    fn run_end(&mut self, exception: &crate::ncbi_exception::NcbiException) -> anyhow::Error {
        self.out.end = Some(PieceEnd::Run(exception.clone()));
        anyhow::anyhow!(PIECE_ENDED)
    }

    fn row_stop_end(
        &mut self,
        written: &[u8],
        stop: RowStop,
        subject: StoppedSubject,
        _program: &str,
    ) -> anyhow::Error {
        self.out.end = Some(PieceEnd::Row {
            written: written.to_vec(),
            stop,
            subject,
        });
        anyhow::anyhow!(PIECE_ENDED)
    }
}

/// Writes `buffer`, a piece's bytes, to `writer` in the writes that formatted it, and makes each
/// of `posts` (`post`) after the bytes before it.
fn write_posted<E: From<io::Error>>(
    mut buffer: CutBuffer,
    posts: &[(usize, Post)],
    writer: &mut dyn ReportWrite,
    mut post: impl FnMut(&Post, &mut dyn ReportWrite) -> Result<(), E>,
) -> Result<(), E> {
    if posts.is_empty() {
        buffer.write_to(&mut *writer)?;
        return Ok(());
    }
    let (bytes, cuts) = buffer.into_parts();
    let mut cursor = cuts.cursor();
    let mut at = 0;
    for (offset, each) in posts {
        cursor.write(&mut *writer, &bytes, at, *offset)?;
        at = *offset;
        post(each, &mut *writer)?;
    }
    cursor.write(&mut *writer, &bytes, at, bytes.len())?;
    Ok(())
}

/// The serial writer's bytes (`write_output_blastn_hitlists_to_writer`), with each window's
/// pieces formatted on `pool` (module docs).
#[allow(clippy::too_many_arguments)]
fn write_on_pool<W: ReportWrite>(
    pool: &SearchPool<'_>,
    cut: Cut,
    hit_lists: &[Option<BlastnHitList>],
    writer: &mut W,
    query_ids: &[Arc<[u8]>],
    subject_ids: &[SubjectId],
    output_format: BlastnOutputFormat,
    query_titles: &[Arc<[u8]>],
    subject_title: &[u8],
    unsearched: &[bool],
    epilog: Option<usize>,
    mut warnings: Option<&mut QueryWarnings<'_>>,
) -> io::Result<()> {
    let config = OutputConfig::ncbi_compat();
    let budget = cut.window.saturating_mul(pool.threads().max(1));
    let (header_bytes, header_ends) = match output_format {
        BlastnOutputFormat::TabularWithComments => {
            (HEADER_BYTES + subject_title.len(), HEADER_ENDS)
        }
        _ => (0, 0),
    };
    let mut pieces = Pieces::new(
        hit_lists,
        RowIds {
            query_ids,
            subject_ids,
        },
        header_bytes,
        query_titles,
        RowBytes::STD,
        cut.piece,
    );
    // The queries whose reports read subjects that write texts: their pieces mark where the
    // serial writer reads each subject (its first row), and the texts are written there
    // (`QueryWarnings::subject_read`).
    let marked: Vec<bool> = (0..hit_lists.len())
        .map(|q_idx| {
            warnings
                .as_deref()
                .is_some_and(|warnings| warnings.reads_with_texts(q_idx))
        })
        .collect();
    let format = |piece: &Piece| -> io::Result<PieceLines> {
        let hit_list = hit_lists[piece.q_idx].as_ref();
        // A row's fields and delimiters are written one by one (`write_hsp_rows`): the ends of
        // its writes are reserved by rows, as many as its writes can take.
        let mut out = PieceLines::new(piece.bytes, piece.default_ends(header_ends));
        if piece.header {
            write_query_header(
                &mut out.buffer,
                piece.q_idx,
                hit_list,
                output_format,
                query_titles,
                subject_title,
                unsearched,
            )?;
        }
        // The running HSP index is the format observer's, which this path never has.
        let mut hsp_index = 0;
        let lists = lists_of(hit_lists, piece.q_idx);
        let (mut list, mut hsp, mut rows) = (piece.list, piece.hsp, piece.rows);
        while rows > 0 {
            let hsps = &lists[list].hsps;
            let take = (hsps.len() - hsp).min(rows);
            if hsp == 0 && take > 0 && marked[piece.q_idx] {
                out.post(Post::SubjectRead(lists[list].oid));
            }
            write_hsp_rows(
                &mut out.buffer,
                &hsps[hsp..hsp + take],
                query_ids,
                subject_ids,
                &config,
                &mut hsp_index,
                None,
                None,
            )?;
            rows -= take;
            list += 1;
            hsp = 0;
        }
        Ok(out)
    };
    // Whether a query's report was written (its `CBlastTabularInfo` lives).
    let mut started = false;
    loop {
        let window = pieces.window(budget);
        if window.is_empty() {
            break;
        }
        let outs = map(pool, &window, &format);
        for (piece, out) in window.iter().zip(outs) {
            if piece.header {
                // `~CBlastTabularInfo` of the query before flushes the stream.
                if std::mem::replace(&mut started, true) {
                    writer.ncbi_flush()?;
                }
                if let Some(warnings) = warnings.as_deref_mut() {
                    warnings.before_query(piece.q_idx, &mut *writer)?;
                }
            }
            let out = out?;
            let q_idx = piece.q_idx;
            write_posted(
                out.buffer,
                &out.posts,
                &mut *writer,
                |post: &Post, writer: &mut dyn ReportWrite| -> io::Result<()> {
                    match (post, warnings.as_deref_mut()) {
                        (Post::SubjectRead(oid), Some(warnings)) => {
                            warnings.subject_read(q_idx, *oid, writer)
                        }
                        _ => Ok(()),
                    }
                },
            )?;
        }
    }
    if started {
        writer.ncbi_flush()?;
    }
    write_tabular_epilog(writer, output_format, epilog)
}

/// The pieces of the report `tab` of `hit_lists` (`write_lines_on_pool`), each of about
/// `piece_bytes` estimated bytes: a row at its query's ids (`TabularLines::query_bytes` of
/// `lines`), its subject's fields and the posts of their lookups (`SubjectRows::bytes` of
/// `subjects`) and its other fields (`RowBytes::of_spec`), a query's first piece with outfmt 7's
/// header lines (`TabularLines::header_bytes`) and the query's title.
fn field_pieces<'p, 't, 'a>(
    tab: &'p BlastnTabular<'_>,
    lines: &'p TabularLines<'t, 'a>,
    subjects: &'p SubjectRows,
    hit_lists: &'p [Option<BlastnHitList>],
    piece_bytes: usize,
) -> Pieces<'p, RowFields<'p, 't, 'a>> {
    Pieces::new(
        hit_lists,
        RowFields { lines, subjects },
        lines.header_bytes(),
        tab.query_titles,
        RowBytes::of_spec(tab.spec),
        piece_bytes,
    )
}

/// The serial writer's bytes (`write_blastn_tabular`), with each window's pieces formatted on
/// `pool` by the serial writer's function of a query's lines (`TabularLines::write_query_lines`)
/// into a sink of their own (`PieceSink`), whose bytes, posts and end the calling thread writes
/// and makes in order with the serial writer's sink (`SerialLines`). `subjects` is
/// `SubjectRows::of` of `hit_lists`, which found the values of every list's subject
/// (`values_for` of its query, without an error): the serial writer's refusal of a subject
/// before the report (`check_refusals`, those `values_for`) ends nothing here.
fn write_lines_on_pool(
    pool: &SearchPool<'_>,
    cut: Cut,
    tab: &BlastnTabular<'_>,
    subjects: &SubjectRows,
    hit_lists: &[Option<BlastnHitList>],
    writer: &mut dyn ReportWrite,
    mut warnings: Option<&mut QueryWarnings<'_>>,
) -> anyhow::Result<()> {
    let version = report_version();
    let mut lines = TabularLines::new(tab, &version);
    let needs = tab.spec.needs();
    let budget = cut.window.saturating_mul(pool.threads().max(1));
    let mut pieces = field_pieces(tab, &lines, subjects, hit_lists, cut.piece);
    let marked: Vec<bool> = (0..hit_lists.len())
        .map(|q_idx| {
            warnings
                .as_deref()
                .is_some_and(|warnings| warnings.reads_with_texts(q_idx))
        })
        .collect();
    let titles = warnings.as_deref().and_then(QueryWarnings::title_decodes);
    let warns = warnings.is_some();
    // The coverages of the queries whose rows are in more than one piece (`query_coverage`),
    // made once for each query, before its first piece.
    let mut coverages: Vec<(usize, QueryCoverage)> = Vec::new();
    loop {
        let window = pieces.window(budget);
        let Some(first) = window.first() else {
            break;
        };
        if needs.joins_subjects() {
            // A query whose pieces began in the window before keeps its coverages.
            let carried = coverages
                .pop()
                .filter(|&(q_idx, _)| !first.header && q_idx == first.q_idx);
            let mut spanning: Vec<usize> = window
                .iter()
                .filter(|piece| !(piece.header && piece.last))
                .map(|piece| piece.q_idx)
                .filter(|&q_idx| !matches!(&carried, Some((kept, _)) if *kept == q_idx))
                .collect();
            spanning.dedup();
            let made = map(pool, &spanning, &|&q_idx: &usize| match &hit_lists[q_idx] {
                Some(hit_list) => query_coverage(tab, needs, q_idx, hit_list),
                // No hit list: the query's one piece makes no coverage.
                None => Ok(Vec::new()),
            });
            coverages = carried
                .into_iter()
                .chain(spanning.into_iter().zip(made))
                .collect();
        }
        let format = |lines: &mut TabularLines<'_, '_>, piece: &Piece| -> PieceLines {
            let mut sink = PieceSink {
                out: PieceLines::new(piece.bytes, piece.field_ends()),
                reads: marked[piece.q_idx],
                titles,
                warns,
            };
            let coverage = coverages
                .iter()
                .find(|(q_idx, _)| *q_idx == piece.q_idx)
                .map(|(_, coverage)| coverage);
            if let Err(error) = lines.write_query_lines(
                piece.q_idx,
                hit_lists[piece.q_idx].as_ref(),
                piece.part(),
                coverage,
                &mut sink,
            ) {
                if sink.out.end.is_none() {
                    sink.out.end = Some(PieceEnd::Error(error));
                }
            }
            sink.out
        };
        // The pieces of one job of the pool share a writer (`map_with`), whose buffers they reuse:
        // cleared, not dropped, between pieces (`TabularLines`).
        let outs = map_with(pool, &window, &|| TabularLines::new(tab, &version), &format);
        for (piece, out) in window.iter().zip(outs) {
            if piece.header {
                SerialLines {
                    writer: &mut *writer,
                    warnings: warnings.as_deref_mut(),
                    probe: None,
                    hsp_index: 0,
                }
                .before_query(&lines, piece.q_idx)?;
            }
            let PieceLines {
                buffer,
                posts,
                lookups,
                end,
            } = out;
            let q_idx = piece.q_idx;
            write_posted(
                buffer,
                &posts,
                &mut *writer,
                |post: &Post, writer: &mut dyn ReportWrite| -> anyhow::Result<()> {
                    let mut serial = SerialLines {
                        writer,
                        warnings: warnings.as_deref_mut(),
                        probe: None,
                        hsp_index: 0,
                    };
                    match post {
                        Post::SubjectRead(oid) => serial.subject_read(q_idx, *oid),
                        Post::TitleRead(oid) => serial.title_read(*oid),
                        Post::Lookups(range) => match tab.names {
                            Some(names) => serial.lookup_texts(names, &lookups[range.clone()]),
                            None => Ok(()),
                        },
                    }
                },
            )?;
            if let Some(end) = end {
                let mut serial = SerialLines {
                    writer: &mut *writer,
                    warnings: warnings.as_deref_mut(),
                    probe: None,
                    hsp_index: 0,
                };
                return Err(match end {
                    PieceEnd::Error(error) => error,
                    PieceEnd::Run(exception) => serial.run_end(&exception),
                    PieceEnd::Row {
                        written,
                        stop,
                        subject,
                    } => serial.row_stop_end(&written, stop, subject, tab.app.name()),
                });
            }
        }
    }
    lines.write_epilog(writer, warnings)
}

/// `f` of every item of `items` (pieces, queries, subjects), in order, on `pool`.
fn map<T: Sync, R: Send>(
    pool: &SearchPool<'_>,
    items: &[T],
    f: &(impl Fn(&T) -> R + Sync),
) -> Vec<R> {
    map_with(pool, items, &|| (), &|_: &mut (), item: &T| f(item))
}

/// `f` of every item of `items`, in order, on `pool`, with a state that `init` makes for each
/// job of the pool (rayon's `map_init`: a few for each thread), which the job's items share in
/// order: the buffers of the writer of a window's pieces (`write_lines_on_pool`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn map_with<T: Sync, S, R: Send>(
    pool: &SearchPool<'_>,
    items: &[T],
    init: &(impl Fn() -> S + Sync),
    f: &(impl Fn(&mut S, &T) -> R + Sync),
) -> Vec<R> {
    pool.install(|| items.par_iter().map_init(init, f).collect())
}

/// `f` of every item of `items`, in order, with one state of `init` (builds without threads,
/// where `pool` gives `None` and this is never called).
#[cfg(not(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
)))]
fn map_with<T: Sync, S, R: Send>(
    _pool: &SearchPool<'_>,
    items: &[T],
    init: &(impl Fn() -> S + Sync),
    f: &(impl Fn(&mut S, &T) -> R + Sync),
) -> Vec<R> {
    let mut state = init();
    items.iter().map(|item| f(&mut state, item)).collect()
}

#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[path = "x_tab_par_tests.rs"]
mod tests;
