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
//! fallback below holds: the report's rows are cut into pieces (`Piece`) of consecutive rows of
//! the report, each of about `PIECE_BYTES` estimated bytes (`Pieces`: a piece ends with the row
//! that reaches them, or at the end of the query that does, and below them runs on from one
//! query to the next, so that its first query may have begun in the piece before, its last may
//! go on in the next, and the queries between are whole; it takes one row at least of each query
//! part where the query has one left, and a query without rows is a part of no row). A row is
//! estimated at the bytes of its query's and its subject's fields (`RowParts`: the two ids of the
//! default fields, `RowIds`; for a field list the query's ids and every field of the subject, its
//! ids and their lists, its length, titles and taxonomy, at their bytes in its rows, with the
//! posts of its lookups where it posts them, `RowFields`),
//! `RowBytes::fixed` (`ROW_BYTES` for 12 fields, scaled by the number of fields, and each byte
//! of a delimiter longer than one) and `RowBytes::letters` times the HSP's length for each of
//! `qseq`, `sseq` and `btop`; a query that begins in a piece counts its header lines where the
//! report has them (`HEADER_BYTES` and the subject title for the default fields,
//! `TabularLines::header_bytes` for a field list) and the query's title, and each of the piece's
//! posts at its queries' starts and ends, `POST_BYTES` (`Piece::posts`: a query's last flush,
//! and its warnings where the report has them). The pieces are taken in windows
//! (`Pieces::window`) that count at least `WINDOW_BYTES` per thread of the pool, each piece at its
//! estimated bytes, those posts and `PIECE_COST`, what it holds besides them (`Piece::cost`), and
//! the pool formats each piece of a window into a buffer of its own (`PieceLines`), the parts of
//! its queries in order (`Piece::parts`). The calling thread then replays the window's pieces in
//! order, before the next window is formatted: the bytes of a piece between two of its posts,
//! each write of the formatting function one insertion into the stream
//! (`CutBuffer::of_writes`, `CutBuffer::write_between`, `write_posted`), as where the serial
//! writer writes into the stream, and at each post what the serial writer makes there: at a
//! query's start its warnings (`Post::Query`: `QueryWarnings::before_query`, which flush the
//! report written so far and write to their own sink; only where the report has warnings), at a
//! query's end the flush of its report (`Post::Flush`: `~CBlastTabularInfo`, `ncbi_flush`); and
//! last the report's last line (`write_tabular_epilog`, `TabularLines::write_epilog`). A piece's
//! buffer holds bytes and the ends of their writes only, never a cut, so that every piece is
//! replayed by the one insertion of runs of writes (`ReportWrite::insert_write_ends`).
//!
//! What a piece posts instead of doing. A row of the serial writer can act on the report besides
//! writing bytes; a piece records each such act at its place among its bytes (`Post`), and the
//! calling thread makes it there, with the serial writer's sink (`SerialLines`) and the query's
//! warnings: the read of a subject that writes texts (`Post::SubjectRead`, at the first row of the
//! subject, for the queries whose reads write texts, `QueryWarnings::reads_with_texts`), the read
//! of a definition line (`Post::TitleRead`) and the taxonomy lookups of a row whose texts the
//! warnings write (`Post::Lookups`, the taxids in `PieceLines::lookups`). A piece that reaches an
//! end of the run (`PieceEnd`: a NCBI exception, a row that stops the query, or an error of its
//! writer) keeps it with its bytes and posts before it and formats no query part after it; the
//! calling thread ends the run there, with the serial writer's functions (`LineSink::run_end`,
//! `LineSink::row_stop_end`), and the pieces formatted after it are not written.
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
//! Why the bytes are those of the serial writer: the parts of a query in the pieces, in order,
//! are the parts of the one part `WHOLE` that the serial writer writes for it (the header and
//! then its HSP lists' rows in order), formatted by the same function into buffers instead of the
//! writer, and a piece holds its queries' parts in the report's order, each act of the serial
//! writer between their writes a post in the order made (the query's warnings before its part,
//! its flush after it); a row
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
//! piece that starts after its query's first row does not have; and a run in which some subject's
//! load throws (`TabularSubjects::any_throws`), whose values are of the query that shows it. The
//! sizes `ROWS_PER_THREAD`, `ROW_BYTES`, `PIECE_BYTES`, `WINDOW_BYTES`, `PIECE_COST` and
//! `HEADER_BYTES` and the estimates of `RowParts` only size pieces and windows.
//!
//! Memory: the formatted bytes of one window (`WINDOW_BYTES` x threads, less `PIECE_COST` and the
//! posts at its queries' starts and ends for each of its pieces, plus one piece: about 4.4 MiB at
//! 32 threads with the ~100-byte rows of the cDNA input, whose estimate is near the real bytes),
//! also for one query of many rows or many queries of few rows or none, and the ends of their
//! writes (`CutBuffer::of_writes`), reserved by rows: `DEFAULT_ROW_WRITES` (29) bytes a row of the
//! default fields, the most writes such a row makes (24 to 29, a byte each but for a write of 128
//! bytes or more), and `HEADER_ENDS` (14) for the header lines of outfmt 7 of each query that
//! begins in the piece, so that the buffer of the ends does not grow (`Piece::default_ends`), and
//! two bytes a row of a field list, whose rows are each one write, and two for each query's
//! header lines (`Piece::field_ends`). With `qseq`, `sseq` or `btop` the window is cut by the
//! HSPs' lengths, so it holds about as many bytes, in fewer rows. At worst a window writes 3.5
//! times its estimate, for any field list and any subject: every field is counted at its bytes (the
//! ids, the subject's fields with their lists, titles and taxonomy names, the header lines with the
//! query's title, the letters of `qseq` and `sseq`) but the numbers and the strand, counted at six
//! bytes with their delimiter, which write at most 20 characters and the delimiter (21 / 6), and
//! `btop`, at most twice its letters. A piece's buffer starts at its estimate and doubles as it
//! grows, so it holds at most 4 times it, and the piece's other blocks, but for the ends reserved
//! by rows and the posts, at most `PIECE_COST` (its `Piece`, its `PieceLines` and the least blocks
//! of its ends and of its posts), which the window counts for it (a window of fewer than four
//! pieces holds room for four in each of its two `Vec`s, at most ~1.6 KB, still within 4 times
//! what it counts) (Owner-delegated 2026-12-25, a row of
//! `docs/decisions/OWNER_DECISIONS.d/2079.md`): whatever its pieces, a window holds at most 4 times
//! what it counts, ~0.56 MiB per thread (4 x `WINDOW_BYTES`), ~18 MiB at 32 threads, and 4 times
//! the window's last piece. Every piece but the report's last reaches `PIECE_BYTES` with its posts
//! at its queries' starts and ends (a piece runs on from one query to the next; Owner-delegated
//! 2026-12-25, a row of the same file), so that a window holds at most four pieces a thread and
//! one more, and `PIECE_COST` (544 B on a 64-bit target) is less than 1.5 % of what each counts:
//! queries of few rows share their pieces, and what such a query holds besides its rows' bytes
//! are its posts, 32 B at its end (its flush, `POST_BYTES`) and, where the report has warnings,
//! 32 at its start, which its piece's estimate counts and `PieceLines::new` reserves exactly (in
//! outfmt 6 a run of queries without rows makes a piece of 1,152 of them, 576 with warnings).
//! Besides, the
//! posts of rows. With warnings, a row of a report with taxonomy names (`checks_taxdb`,
//! `has_singular_names`) whose rows look taxids up posts its lookups: one post in
//! `PieceLines::posts` and an `i32` for each taxid in `PieceLines::lookups` (32 B and 4 B a taxid
//! on a 64-bit target), which the row's estimate counts (`SubjectRows::of`,
//! `PieceLines::lookup_bytes`; Owner-delegated 2026-12-25, a row of
//! `docs/decisions/OWNER_DECISIONS.d/2079.md`), so that a window holds fewer such rows as its
//! subjects' taxids grow; each `Vec` doubles as it grows (`posts` from the posts reserved,
//! `lookups` from four elements), so that in a piece of two such rows or more it holds at most
//! twice its part of the estimate. For `-outfmt "6 sskingdoms"`, a row of `Bacteria` of a subject
//! of one taxid is estimated at 50 B (6 for the field, 8 for the name, 32 for the post and 4 for
//! the taxid), which its piece's buffer reserves, and holds 88 to 124 B with the 2 B reserved for
//! the end of its write and its posts (1.8 to 2.5 times), about 0.25 to 0.35 MiB per thread; one
//! of a subject of 20 taxids is estimated at 126 B and holds 240 to 352 B (1.9 to 2.8 times),
//! about 0.27 to 0.39 MiB per thread; whatever the taxids, such a row of a piece of two rows or
//! more holds less than 3 times its estimate, at most ~0.42 MiB per thread (3 x `WINDOW_BYTES`).
//! A piece that holds one such row (for example the report's last) holds besides at most the
//! least blocks of its `Vec`s (four elements each, 144 and
//! 32 B). The other posts of rows add 32 B each to `posts`, which the estimate does not count
//! (Owner-delegated 2026-12-24, a row of the same file): `SubjectRead`, once for each subject of a
//! query whose reads write texts, and `TitleRead`, for a row whose read of a definition line posts.
//! All of this is memory only: the cut chooses where a piece ends, and the replay writes the same
//! bytes in the same order whatever the pieces are. The coverages of `qcovs` and `qcovus` of the
//! queries in the window, and for a field list `SubjectRows`, 12 bytes for each distinct subject of
//! the report (made with 4 bytes for each HSP list and about 40 for each distinct subject, freed
//! before the first window).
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
use crate::report::ostream::{CutBuffer, ReportWrite, WriteMark};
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

/// The bytes that each piece of a window holds besides those of its estimate and its posts at
/// its queries' starts and ends (`POST_BYTES` each), which the window counts for it
/// (`Piece::cost`), so that what a window holds follows its budget whatever its pieces, also the
/// report's last, which may hold one row or none. Glibc's malloc on a 64-bit target gives a
/// request of `n` bytes a chunk of `n + 8` rounded up to 16, of 32 at least. In the order of the
/// sum: the `Piece`, twice (the window's `Vec` doubles as it grows; a window of fewer than four
/// pieces holds room for four in each of its two `Vec`s, at most ~1.6 KB, still within 4 times
/// what it counts); its `PieceLines` (in a `Vec` of `io::Result<PieceLines>` for the default
/// fields, as large as one of `PieceLines` for a field list); 32 for the chunk of its bytes
/// beyond their estimate (31 at most); 32, the least chunk of the ends of its writes
/// (`CutBuffer::of_writes`: a few bytes for a piece of one row or none); and 16, the chunk of its
/// posts beyond their bytes (`PieceLines::new` reserves those of its queries' starts and ends
/// exactly). 544 bytes on a 64-bit target: 2 x 64 + 336 + 32 + 32 + 16. It only sizes windows.
const PIECE_COST: usize =
    2 * std::mem::size_of::<Piece>() + std::mem::size_of::<io::Result<PieceLines>>() + 32 + 32 + 16;

/// The bytes of one post of a piece (`PieceLines::posts`: its place and what it makes; 32 on a
/// 64-bit target), which the piece's estimate counts for each of its queries' starts and ends
/// (`Pieces`, `Piece::cost`) and for each row's lookups (`PieceLines::lookup_bytes`).
const POST_BYTES: usize = std::mem::size_of::<(WriteMark, Post)>();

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
    // a piece that starts after its query's first row does not have. So it writes those of a run in
    // which some subject's load throws, whose values are of the query that shows it.
    let warns = warnings.is_some();
    let msr_t = std::time::Instant::now();
    let pooled = pool
        .filter(|_| probe.is_none())
        .and_then(|pool| Some((pool, SubjectRows::of(pool, tab, hit_lists, warns)?)));
    crate::utils::xtiming::msr(1, msr_t);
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
    /// values are refused does not), or where some subject's load throws
    /// (`TabularSubjects::any_throws`). These are the values that each list's rows show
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
        if tab.subjects.any_throws() {
            return None;
        }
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
                // No load throws (above), so these are the same for every query.
                None => tab.subjects.values(0, s_idx as usize, spec, program),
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

/// The report's consecutive rows from HSP `hsp` of HSP list `list` of query `q_idx`'s hit list
/// on, through the queries after it up to query `end_q` (`Pieces`): the first query begins in
/// the piece with its header lines where `header` (else in a piece before), the queries between
/// are whole, and the last, `end_q`, has `end_rows` rows in the piece (all the piece's `rows`
/// where it is the first) and ends in it where `last` (else it goes on in the next piece).
#[derive(Debug)]
struct Piece {
    q_idx: usize,
    header: bool,
    last: bool,
    list: usize,
    hsp: usize,
    end_q: usize,
    end_rows: usize,
    /// The rows of the piece, of all its queries.
    rows: usize,
    /// The estimated bytes of the piece's header lines and rows (the capacity of its buffer).
    bytes: usize,
}

impl Piece {
    /// The part of each query's report that the piece holds, in order
    /// (`TabularLines::write_query_lines`): the query, its part and whether the part reaches the
    /// query's end (where its last flush is). The first query's part starts where the piece
    /// does; every other part starts at its query's header, and every part but the last's goes
    /// to its query's end.
    fn parts(&self) -> impl Iterator<Item = (usize, QueryPart, bool)> + '_ {
        (self.q_idx..=self.end_q).map(move |q_idx| {
            let first = q_idx == self.q_idx;
            let part = QueryPart {
                header: self.header || !first,
                list: if first { self.list } else { 0 },
                hsp: if first { self.hsp } else { 0 },
                rows: if q_idx == self.end_q {
                    self.end_rows
                } else {
                    usize::MAX
                },
            };
            (q_idx, part, q_idx != self.end_q || self.last)
        })
    }

    /// The queries that begin in the piece (with their header lines where the report has them).
    fn starts(&self) -> usize {
        self.end_q - self.q_idx + usize::from(self.header)
    }

    /// The queries that end in the piece, each with its last flush (`Post::Flush`).
    fn flushes(&self) -> usize {
        self.end_q - self.q_idx + usize::from(self.last)
    }

    /// The posts that the piece makes at its queries' starts and ends: the flush at each end
    /// (`Post::Flush`) and, where the report has warnings (`warns`), the warnings at each start
    /// (`Post::Query`). Its other posts come with its rows (`PieceLines::posts`).
    fn posts(&self, warns: bool) -> usize {
        self.flushes() + if warns { self.starts() } else { 0 }
    }

    /// The bytes that a piece of rows of the default fields reserves for the ends of its writes
    /// (`CutBuffer::of_writes`): `DEFAULT_ROW_WRITES` a row and `header_ends` for the header
    /// lines of each query that begins in it (`HEADER_ENDS` in outfmt 7, none in outfmt 6), the
    /// most that its writes take where each is shorter than 128 bytes (ids, titles, numbers), so
    /// that the buffer of the ends does not grow. It only reserves memory.
    fn default_ends(&self, header_ends: usize) -> usize {
        self.rows * DEFAULT_ROW_WRITES + self.starts() * header_ends
    }

    /// The bytes that a piece of rows of a field list reserves for the ends of its writes
    /// (`CutBuffer::of_writes`): a row is one write (`LineSink::row`; two where the read of its
    /// title posts), the header lines of a query one (`header_ends`, 2 in outfmt 7, none in
    /// outfmt 6, for each query that begins in the piece), each end at most two bytes for a
    /// write of less than 16 KiB (the buffer grows past them). It only reserves memory.
    fn field_ends(&self, header_ends: usize) -> usize {
        2 * self.rows + self.starts() * header_ends
    }

    /// What the piece counts in its window (`Pieces::window`): its estimated bytes, its posts at
    /// its queries' starts and ends (`posts`, `POST_BYTES` each) and `PIECE_COST`, the bytes it
    /// holds besides them.
    fn cost(&self, warns: bool) -> usize {
        self.bytes
            .saturating_add(POST_BYTES * self.posts(warns))
            .saturating_add(PIECE_COST)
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
/// `piece_bytes` estimated bytes, its rows and header lines and the posts at its queries' starts
/// and ends (one row at least of each query part where the query has one left).
struct Pieces<'a, P> {
    hit_lists: &'a [Option<BlastnHitList>],
    parts: P,
    /// The bytes of a query's header lines besides its title (0 for a report without them),
    /// which the piece in which the query begins counts with the title, of `titles`.
    header_bytes: usize,
    titles: &'a [Arc<[u8]>],
    row: RowBytes,
    piece_bytes: usize,
    /// Whether the report has warnings, which each query's start posts (`Post::Query`).
    warns: bool,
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
        warns: bool,
    ) -> Self {
        Pieces {
            hit_lists,
            parts,
            header_bytes,
            titles,
            row,
            piece_bytes,
            warns,
            q_idx: 0,
            list: 0,
            hsp: 0,
            header: true,
        }
    }

    /// The next window: the next pieces in order until their costs (`Piece::cost`: the
    /// estimated bytes of each, its posts at its queries' starts and ends and `PIECE_COST`)
    /// reach `budget`; none after the last piece.
    fn window(&mut self, budget: usize) -> Vec<Piece> {
        let mut window = Vec::new();
        let mut cost = 0usize;
        while cost < budget {
            let Some(piece) = self.next() else {
                break;
            };
            cost = cost.saturating_add(piece.cost(self.warns));
            window.push(piece);
        }
        window
    }
}

impl<P: RowParts> Iterator for Pieces<'_, P> {
    type Item = Piece;

    /// The report's rows from where the last piece ended, query after query, until the piece's
    /// estimate (its rows, the header lines and title of each query that begins in it, and
    /// `POST_BYTES` for each of its queries' starts and ends that posts, `Piece::posts`) reaches
    /// `piece_bytes`: a piece ends with the row that reaches it, or at the end of the query
    /// that does, and takes one row at least of each query part where the query has one left.
    fn next(&mut self) -> Option<Piece> {
        let hit_lists = self.hit_lists;
        hit_lists.get(self.q_idx)?;
        let (q_idx, list, hsp, header) = (self.q_idx, self.list, self.hsp, self.header);
        let (mut bytes, mut posts, mut rows) = (0usize, 0usize, 0usize);
        loop {
            let end_q = self.q_idx;
            let lists = lists_of(hit_lists, end_q);
            if self.header {
                if self.header_bytes > 0 {
                    // A query without a title shows `unknown` (`write_query_header`,
                    // `TabularLines::write_query_lines`).
                    bytes +=
                        self.header_bytes + self.titles.get(end_q).map_or(7, |title| title.len());
                }
                posts += usize::from(self.warns);
            }
            let query_bytes = self.parts.query(end_q) + self.row.fixed;
            // The rows of the query's part.
            let mut part = 0;
            while self.list < lists.len()
                && (part == 0 || bytes + posts * POST_BYTES < self.piece_bytes)
            {
                let hsps = &lists[self.list].hsps;
                if self.hsp < hsps.len() {
                    let row_bytes = query_bytes + self.parts.subject(hsps[self.hsp].s_idx);
                    if self.row.letters == 0 {
                        // The rows of a list are estimated alike: as many as reach the piece's
                        // bytes.
                        let room = self
                            .piece_bytes
                            .saturating_sub(bytes + posts * POST_BYTES)
                            .div_ceil(row_bytes)
                            .max(1);
                        let take = (hsps.len() - self.hsp).min(room);
                        bytes += take * row_bytes;
                        part += take;
                        self.hsp += take;
                    } else {
                        while self.hsp < hsps.len()
                            && (part == 0 || bytes + posts * POST_BYTES < self.piece_bytes)
                        {
                            bytes += row_bytes + self.row.letters * hsps[self.hsp].length;
                            part += 1;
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
            rows += part;
            let last = self.list == lists.len();
            if last {
                // The query's last flush (`Post::Flush`).
                posts += 1;
                (self.q_idx, self.list, self.hsp, self.header) = (end_q + 1, 0, 0, true);
            } else {
                self.header = false;
            }
            if !last
                || bytes + posts * POST_BYTES >= self.piece_bytes
                || self.q_idx == hit_lists.len()
            {
                return Some(Piece {
                    q_idx,
                    header,
                    last,
                    list,
                    hsp,
                    end_q,
                    end_rows: part,
                    rows,
                    bytes,
                });
            }
        }
    }
}

/// A piece formatted on the pool: its bytes in the writes its writer made
/// (`CutBuffer::of_writes`, never a cut), every act between them a post at its place (`posts`,
/// in the order made: the flushes, the queries' warnings and the reads and lookups of its rows),
/// and the end of the run where the serial writer ends there (`PieceEnd`).
struct PieceLines {
    buffer: CutBuffer,
    /// Each post after the writes before it (`CutBuffer::mark`), in order.
    posts: Vec<(WriteMark, Post)>,
    /// The taxids of the pieces' lookups (`Post::Lookups`).
    lookups: Vec<i32>,
    end: Option<PieceEnd>,
}

impl PieceLines {
    /// A piece of `capacity` estimated bytes in about `ends` bytes of the ends of its writes
    /// (`CutBuffer::of_writes`) and room for `posts` posts, those of its queries' starts and ends
    /// (`Piece::posts`; all three only reserve memory).
    fn new(capacity: usize, ends: usize, posts: usize) -> Self {
        PieceLines {
            buffer: CutBuffer::of_writes(capacity, ends),
            posts: Vec::with_capacity(posts),
            lookups: Vec::new(),
            end: None,
        }
    }

    /// `post` after the writes made so far.
    fn post(&mut self, post: Post) {
        self.posts.push((self.buffer.mark(), post));
    }

    /// The bytes that a row of a subject of `taxonomy` posts for the lookups of the fields of
    /// `spec` (`PieceSink::lookups`, where the report has warnings): one post in `posts`
    /// (`POST_BYTES`) and an `i32` in `lookups` for each taxid it looks up
    /// (`TabularNames::row_lookups`), 32 bytes and 4 for each taxid on a 64-bit target; none for
    /// a row that looks nothing up, which posts nothing.
    fn lookup_bytes(spec: &TabularSpec, taxonomy: &TabularTaxonomy) -> usize {
        match TabularNames::row_lookups(spec, taxonomy).len() {
            0 => 0,
            taxids => POST_BYTES + taxids * std::mem::size_of::<i32>(),
        }
    }
}

/// A post of a piece (`LineSink`), which the calling thread makes where it comes
/// (`write_posted`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Post {
    /// The last flush of a query's report (`~CBlastTabularInfo`, `ReportWrite::ncbi_flush`), at
    /// the query's end.
    Flush,
    /// What comes before the lines of query `q_idx` (`SerialLines::before_query`,
    /// `QueryWarnings::before_query`: its warnings), at the query's start, only where the report
    /// has warnings (without them it makes nothing).
    Query(usize),
    /// The read of the subject `oid` (`LineSink::subject_read`, `QueryWarnings::subject_read`)
    /// in the report of the query that the piece is at: its first, or that of the last
    /// `Post::Query` before (a piece posts reads only where the report has warnings, which post
    /// every query's start).
    SubjectRead(u32),
    /// A read of the definition line of the subject `oid` that posts (`LineSink::title_read`).
    TitleRead(u32),
    /// The lookups of a row (`LineSink::lookups`): the taxids of `PieceLines::lookups` after
    /// those of the piece's `Lookups` before (from its first), up to `end`.
    Lookups(usize),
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
/// (`SerialLines`) makes it. It is itself the stream of its lines (`LineSink::lines`): their
/// writes go to its buffer, and a flush of NCBI's is a post (`Post::Flush`), so that the buffer
/// holds no cut. An inserter into it (`with_stream_inserter`) is the one of any writer
/// (`ReportWrite::try_with_inserter`'s default), whose insertions are writes and whose flushes
/// are this sink's; a site, which no line of a tabular report makes, would be a cut, which
/// `CutBuffer::mark` refuses in a debug build.
struct PieceSink<'t> {
    out: PieceLines,
    /// Whether the query's reads of subjects write texts (`QueryWarnings::reads_with_texts`).
    reads: bool,
    titles: Option<&'t TitleDecodes>,
    /// Whether the report has warnings, which write the lookups' texts.
    warns: bool,
}

impl io::Write for PieceSink<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        io::Write::write(&mut self.out.buffer, buf)
    }

    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        io::Write::write_all(&mut self.out.buffer, buf)
    }

    fn flush(&mut self) -> io::Result<()> {
        io::Write::flush(&mut self.out.buffer)
    }
}

impl ReportWrite for PieceSink<'_> {
    fn site(&mut self, site: crate::report::ostream::Site) -> io::Result<()> {
        self.out.buffer.site(site)
    }

    fn ncbi_flush(&mut self) -> io::Result<()> {
        self.out.post(Post::Flush);
        Ok(())
    }
}

impl LineSink for PieceSink<'_> {
    fn lines(&mut self) -> &mut dyn ReportWrite {
        self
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
                self.out.lookups.extend_from_slice(&lookups);
                self.out.post(Post::Lookups(self.out.lookups.len()));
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
/// of `posts` in order after the writes before it (`CutBuffer::write_between` of the bytes
/// between two posts): a flush of NCBI's (`Post::Flush`) on `writer`, every other with `post`.
fn write_posted<E: From<io::Error>>(
    buffer: &CutBuffer,
    posts: &[(WriteMark, Post)],
    writer: &mut dyn ReportWrite,
    mut post: impl FnMut(Post, &mut dyn ReportWrite) -> Result<(), E>,
) -> Result<(), E> {
    let mut at = WriteMark::default();
    for &(mark, each) in posts {
        buffer.write_between(&mut *writer, at, mark)?;
        at = mark;
        match each {
            Post::Flush => writer.ncbi_flush()?,
            each => post(each, &mut *writer)?,
        }
    }
    buffer.write_between(&mut *writer, at, buffer.mark())?;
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
    let warns = warnings.is_some();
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
        warns,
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
        // A row's fields and delimiters are written one by one (`write_hsp_rows`): the ends of
        // its writes are reserved by rows, as many as its writes can take.
        let mut out = PieceLines::new(
            piece.bytes,
            piece.default_ends(header_ends),
            piece.posts(warns),
        );
        // The running HSP index is the format observer's, which this path never has.
        let mut hsp_index = 0;
        // Each query's part as the serial writer writes it
        // (`write_output_blastn_hitlists_to_writer`): its warnings, its header, the read of each
        // subject before its rows, and its last flush.
        for (q_idx, part, ends) in piece.parts() {
            let hit_list = hit_lists[q_idx].as_ref();
            if part.header {
                if warns {
                    out.post(Post::Query(q_idx));
                }
                write_query_header(
                    &mut out.buffer,
                    q_idx,
                    hit_list,
                    output_format,
                    query_titles,
                    subject_title,
                    unsearched,
                )?;
            }
            let lists = lists_of(hit_lists, q_idx);
            let (mut list, mut hsp, mut rows) = (part.list, part.hsp, part.rows);
            while rows > 0 && list < lists.len() {
                let hsps = &lists[list].hsps;
                let take = (hsps.len() - hsp).min(rows);
                if hsp == 0 && take > 0 && marked[q_idx] {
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
            // `~CBlastTabularInfo` of the query's report flushes the stream.
            if ends {
                out.post(Post::Flush);
            }
        }
        Ok(out)
    };
    loop {
        let window = pieces.window(budget);
        if window.is_empty() {
            break;
        }
        let outs = map(pool, &window, &format);
        for (piece, out) in window.iter().zip(outs) {
            let out = out?;
            // The query of the piece's rows: its first, then that of each `Post::Query`.
            let mut q_idx = piece.q_idx;
            write_posted(
                &out.buffer,
                &out.posts,
                &mut *writer,
                |post: Post, writer: &mut dyn ReportWrite| -> io::Result<()> {
                    match (post, warnings.as_deref_mut()) {
                        (Post::Query(query), Some(warnings)) => {
                            q_idx = query;
                            warnings.before_query(query, writer)
                        }
                        (Post::SubjectRead(oid), Some(warnings)) => {
                            warnings.subject_read(q_idx, oid, writer)
                        }
                        _ => Ok(()),
                    }
                },
            )?;
        }
    }
    write_tabular_epilog(writer, output_format, epilog)
}

/// The pieces of the report `tab` of `hit_lists` (`write_lines_on_pool`), each of about
/// `piece_bytes` estimated bytes: a row at its query's ids (`TabularLines::query_bytes` of
/// `lines`), its subject's fields and the posts of their lookups (`SubjectRows::bytes` of
/// `subjects`) and its other fields (`RowBytes::of_spec`), the piece in which a query begins
/// with outfmt 7's header lines (`TabularLines::header_bytes`) and the query's title, and the
/// posts at its queries' starts (where `warns`, the report has warnings) and ends.
fn field_pieces<'p, 't, 'a>(
    tab: &'p BlastnTabular<'_>,
    lines: &'p TabularLines<'t, 'a>,
    subjects: &'p SubjectRows,
    hit_lists: &'p [Option<BlastnHitList>],
    piece_bytes: usize,
    warns: bool,
) -> Pieces<'p, RowFields<'p, 't, 'a>> {
    Pieces::new(
        hit_lists,
        RowFields { lines, subjects },
        lines.header_bytes(),
        tab.query_titles,
        RowBytes::of_spec(tab.spec),
        piece_bytes,
        warns,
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
    static WIN: OnceLock<usize> = OnceLock::new();
    let factor = *WIN.get_or_init(|| {
        std::env::var("LOSAT_MSR_WIN")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(1)
    });
    let msr_all = std::time::Instant::now();
    let budget = cut
        .window
        .saturating_mul(factor)
        .saturating_mul(pool.threads().max(1));
    let warns = warnings.is_some();
    let mut pieces = field_pieces(tab, &lines, subjects, hit_lists, cut.piece, warns);
    // A query's header lines are one write (`TabularLines::write_query_lines`).
    let header_ends = if pieces.header_bytes > 0 { 2 } else { 0 };
    let marked: Vec<bool> = (0..hit_lists.len())
        .map(|q_idx| {
            warnings
                .as_deref()
                .is_some_and(|warnings| warnings.reads_with_texts(q_idx))
        })
        .collect();
    let titles = warnings.as_deref().and_then(QueryWarnings::title_decodes);
    // The coverages of the queries whose rows are in more than one piece (`query_coverage`):
    // the first query of a piece that it began before and the last of a piece that goes on
    // after it; made once for each query, before its first piece.
    let mut coverages: Vec<(usize, QueryCoverage)> = Vec::new();
    loop {
        let msr_t = std::time::Instant::now();
        let window = pieces.window(budget);
        crate::utils::xtiming::msr(2, msr_t);
        let Some(first) = window.first() else {
            break;
        };
        if tab.spec.scores.any() {
            // A query whose pieces began in the window before keeps its coverages.
            let carried = coverages
                .pop()
                .filter(|&(q_idx, _)| !first.header && q_idx == first.q_idx);
            let mut spanning: Vec<usize> = window
                .iter()
                .flat_map(|piece| {
                    [
                        (!piece.header).then_some(piece.q_idx),
                        (!piece.last).then_some(piece.end_q),
                    ]
                })
                .flatten()
                .filter(|&q_idx| !matches!(&carried, Some((kept, _)) if *kept == q_idx))
                .collect();
            spanning.dedup();
            let made = map(pool, &spanning, &|&q_idx: &usize| match &hit_lists[q_idx] {
                Some(hit_list) => query_coverage(tab, q_idx, hit_list, &mut Vec::new()),
                // No hit list: the query's one piece makes no coverage.
                None => Ok(Vec::new()),
            });
            coverages = carried
                .into_iter()
                .chain(spanning.into_iter().zip(made))
                .collect();
        }
        let format = |lines: &mut TabularLines<'_, '_>, piece: &Piece| -> PieceLines {
            let msr_t = std::time::Instant::now();
            let mut sink = PieceSink {
                out: PieceLines::new(
                    piece.bytes,
                    piece.field_ends(header_ends),
                    piece.posts(warns),
                ),
                reads: false,
                titles,
                warns,
            };
            // Each query's part as the serial writer writes it (`write_blastn_tabular`): what
            // comes before its lines, then its lines; a part that ends the run ends the piece.
            for (q_idx, part, ends) in piece.parts() {
                if part.header && warns {
                    sink.out.post(Post::Query(q_idx));
                }
                sink.reads = marked[q_idx];
                // A query whose report is whole in the piece makes its coverages itself.
                let coverage = if part.header && ends {
                    None
                } else {
                    coverages
                        .iter()
                        .find(|(query, _)| *query == q_idx)
                        .map(|(_, coverage)| coverage)
                };
                if let Err(error) = lines.write_query_lines(
                    q_idx,
                    hit_lists[q_idx].as_ref(),
                    part,
                    coverage,
                    &mut sink,
                ) {
                    if sink.out.end.is_none() {
                        sink.out.end = Some(PieceEnd::Error(error));
                    }
                    break;
                }
            }
            crate::utils::xtiming::msr(4, msr_t);
            sink.out
        };
        // The pieces of one job of the pool share a writer (`map_with`), whose buffers they reuse:
        // cleared, not dropped, between pieces (`TabularLines`).
        let msr_t = std::time::Instant::now();
        let outs = map_with(pool, &window, &|| TabularLines::new(tab, &version), &format);
        crate::utils::xtiming::msr(3, msr_t);
        let msr_loop = std::time::Instant::now();
        for (piece, out) in window.iter().zip(outs) {
            let PieceLines {
                buffer,
                posts,
                lookups,
                end,
            } = out;
            // The query of the piece's rows (its first, then that of each `Post::Query`), and
            // where the taxids of the next `Post::Lookups` start.
            let (mut q_idx, mut taxids) = (piece.q_idx, 0);
            let msr_t = std::time::Instant::now();
            write_posted(
                &buffer,
                &posts,
                &mut *writer,
                |post: Post, writer: &mut dyn ReportWrite| -> anyhow::Result<()> {
                    let mut serial = SerialLines {
                        writer,
                        warnings: warnings.as_deref_mut(),
                        probe: None,
                        hsp_index: 0,
                    };
                    match post {
                        Post::Query(query) => {
                            q_idx = query;
                            serial.before_query(&lines, query)
                        }
                        Post::SubjectRead(oid) => serial.subject_read(q_idx, oid),
                        Post::TitleRead(oid) => serial.title_read(oid),
                        Post::Lookups(to) => {
                            let from = std::mem::replace(&mut taxids, to);
                            match tab.names {
                                Some(names) => serial.lookup_texts(names, &lookups[from..to]),
                                None => Ok(()),
                            }
                        }
                        // Made by `write_posted`.
                        Post::Flush => Ok(()),
                    }
                },
            )?;
            crate::utils::xtiming::msr(5, msr_t);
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
        crate::utils::xtiming::msr(6, msr_loop);
    }
    crate::utils::xtiming::msr(7, msr_all);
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
