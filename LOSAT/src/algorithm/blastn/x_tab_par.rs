//! EXPERIMENT (LOSAT_X_BNTABPAR): BLASTN's outfmt 6 / 7 rows of a report formatted on the search's
//! pool.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:828-832
//! NCBI prints the rows of a query's alignments one after another, and the queries of a batch one
//! after another, on the thread of the application's loop. `write_output_blastn_hitlists_to_writer`
//! (`hsp.rs`) does the same on the thread of `run_in_pool`'s batch loop, while the other threads of
//! the search's pool wait: 31,168 cDNAs against 3 Mb with `-task blastn` (1.02 M rows, 90 query
//! batches written one at a time by LOSAT_X_RPTSTREAM, no query-batch slots) spent 0.88 s in the
//! report calls at 8, 16 and 32 threads alike (ws, 2026-10-24), 87 % of it in the rows
//! (`write_hit_fields_bytes`, local perf).
//!
//! What the switch changes (read once per process, `mode`), when the caller gives a pool of two
//! threads or more (`pool`: the search's pool), there is no format observer (`FormatProbe`, which
//! flushes around every row; the Web adapter), the BLASTN trace is off (`tracing::enabled`; it logs rows in the serial order) and no subject's
//! rows are written as a failed lookup leaves them or stop (a load that throws, an id that fails:
//! `write_query_rows`, which carries the result set's rows from one to the next): the rows are cut
//! into pieces (`Piece`) of at most `PIECE_ROWS` rows of one query, the first piece of each query
//! with its outfmt 7 header (a query without rows is one piece of no row); the pieces are taken in
//! windows of at least `ROWS_PER_THREAD` rows per thread of the pool (a piece of no row counts as
//! one), and the pool formats each piece of a window into a buffer of its own with
//! `write_query_header` and `write_hsp_rows`, the two parts of the serial function of one query
//! (`write_query_rows`); the calling thread then writes the window's buffers in order, each
//! query's warnings (`QueryWarnings`) before its first piece, before the next window is formatted,
//! each write of the two functions into a buffer one insertion into the stream, as where the
//! serial writer writes into the stream (`CutBuffer::of_writes`, `query_warnings::write_marked`).
//! The last line (`write_tabular_epilog`) stays on the calling thread.
//!
//! Why the bytes are those of the serial writer: the pieces of a query, in order, are its header
//! and then its HSP lists' rows in order, which is what `write_query_rows` writes for it, into
//! buffers instead of the writer; the serial writer is that call for each query in order with the
//! query's warnings before it (`QueryWarnings::before_query`, which flushes the report written so
//! far and then writes to its own sink, as it does here). A row reads only its HSP, the ids and
//! the fixed configuration, and the header only its query's title, hit list and the subject
//! title; no value is carried from one row or query to the next (the running HSP index is read
//! only by the format observer, which keeps the serial writer). The stream receives the serial
//! writer's insertions (NCBI's: the fields and delimiters of a row, `write_hit_fields_bytes`), so
//! its buffer writes where the serial writer's does. Writing to a buffer cannot fail, so a failed
//! write is one of the writer's, which stops the report as before.
//!
//! Off (the serial writer): the switch off (`LOSAT_X_BNTABPAR=0`); no pool or one of one thread
//! (`-num_threads 1`, builds without the `parallel` feature, Wasm without threads); a format
//! observer; the BLASTN trace; a subject whose load throws or whose id fails.
//!
//! Memory: the formatted rows of one window (`ROWS_PER_THREAD` x threads rows plus one piece,
//! about 6 MiB at 32 threads with the ~100-byte rows of the cDNA input), also for one query of
//! many rows or many queries without rows, and the ends of their writes, one byte for each of the
//! ~25 writes of a row (`CutBuffer::of_writes`), about a quarter more.
//!
//! With LOSAT_X_REACH the decision is recorded once per report call of at least one query
//! (`x_reach!`; the call of the epilog alone formats no row).
//!
//! No NCBI counterpart for the windows and buffers: they choose where the same bytes are made and
//! change no value NCBI computes.

use std::io;
use std::sync::{Arc, OnceLock};

use crate::algorithm::common::tabular::SubjectId;
use crate::api::local_blast::FormatProbe;
use crate::report::ostream::{CutBuffer, ReportWrite};
use crate::report::query_warnings::{QueryWarnings, TitleDecodes};
use crate::report::tabular::{
    RowStop, StoppedSubject, SubjectCoverage, TabularField, TabularKind, TabularNames, TabularSpec,
    TabularTaxonomy,
};
use crate::report::OutputConfig;
use crate::utils::threading::SearchPool;

use super::hsp::{
    write_hsp_rows, write_output_blastn_hitlists_to_writer, write_query_header,
    write_tabular_epilog, BlastnHitList, BlastnHspList, BlastnOutputFormat,
};
use super::tabular::{
    check_refusals, query_coverage, report_version, write_blastn_tabular, BlastnTabular, LineSink,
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

/// Estimated bytes of the pieces of one window per thread of the pool.
const WINDOW_BYTES: usize = ROWS_PER_THREAD * ROW_BYTES;

/// Estimated bytes of one piece (four pieces per thread in a window of one large query): a piece
/// ends with the row that reaches them.
const PIECE_BYTES: usize = WINDOW_BYTES / 4;

/// Bytes of outfmt 7's header lines besides the two titles.
const HEADER_BYTES: usize = 320;

/// Estimated bytes of a field that shows a definition line (`stitle`, `salltitles`).
const TITLE_BYTES: usize = 80;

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
/// formatted on `pool` (from `pool`) where every lookup of its subjects finds what it asks, else
/// by the serial writer. `subject_ids` are the subjects' tabular ids (the pieces' estimates).
pub(crate) fn write_tabular(
    pool: Option<&SearchPool<'_>>,
    tab: &BlastnTabular<'_>,
    hit_lists: &[Option<BlastnHitList>],
    subject_ids: &[SubjectId],
    writer: &mut dyn ReportWrite,
    warnings: Option<&mut QueryWarnings<'_>>,
    probe: Option<&mut FormatProbe<'_>>,
) -> anyhow::Result<()> {
    match pool {
        // The serial writer writes the reports that a format observer marks row by row, and
        // those with a subject whose lookups do not all find what they ask: such a subject's
        // rows show the values of the last subject found before it, or stop
        // (`report::tabular::TabularRows`), which a piece that starts after its query's first
        // row does not have.
        Some(pool) if probe.is_none() && finds_every_lookup(pool, tab, hit_lists) => {
            if !hit_lists.is_empty() {
                crate::utils::xreach::x_reach!("LOSAT_X_BNTABPAR", true);
            }
            write_lines_on_pool(pool, CUT, tab, hit_lists, subject_ids, writer, warnings)
        }
        _ => {
            if mode() && !hit_lists.is_empty() {
                crate::utils::xreach::x_reach!("LOSAT_X_BNTABPAR", false);
            }
            write_blastn_tabular(tab, hit_lists, writer, warnings, probe)
        }
    }
}

/// Whether every lookup of the rows of every subject of `hit_lists` finds what it asks
/// (`SubjectValues::finds_every_lookup`; a subject whose values are refused does not), each
/// query's subjects looked at on `pool`.
fn finds_every_lookup(
    pool: &SearchPool<'_>,
    tab: &BlastnTabular<'_>,
    hit_lists: &[Option<BlastnHitList>],
) -> bool {
    let queries: Vec<usize> = (0..hit_lists.len()).collect();
    map(pool, &queries, &|&q_idx: &usize| {
        lists_of(hit_lists, q_idx)
            .iter()
            .filter_map(|list| list.hsps.first())
            .all(|first| {
                tab.subjects
                    .values_for(q_idx, first.s_idx as usize, tab.spec, tab.app.name())
                    .is_ok_and(|values| values.finds_every_lookup())
            })
    })
    .into_iter()
    .all(|found| found)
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
}

/// The estimated bytes of a report's rows (`Pieces`): `fixed` and the two ids, and about the
/// HSP's length for each of the `letters` fields that show an alignment row (`qseq`, `sseq`).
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

    /// The rows of the fields of `spec`: `ROW_BYTES` for 12 fields, and `TITLE_BYTES` more for
    /// each field that shows a definition line (the default fields' rows are `STD`).
    fn of_spec(spec: &TabularSpec) -> RowBytes {
        let count = |wanted: &[TabularField]| {
            spec.fields
                .iter()
                .filter(|field| wanted.contains(field))
                .count()
        };
        RowBytes {
            fixed: (ROW_BYTES * spec.fields.len() / 12
                + TITLE_BYTES
                    * count(&[TabularField::SubjectTitle, TabularField::SubjectAllTitles]))
            .max(1),
            letters: count(&[TabularField::QuerySeq, TabularField::SubjectSeq]),
        }
    }
}

/// The pieces of a report's queries in order (`Piece`), from query 0 on, each of about
/// `piece_bytes` estimated bytes (one row at least).
struct Pieces<'a> {
    hit_lists: &'a [Option<BlastnHitList>],
    query_ids: &'a [Arc<[u8]>],
    subject_ids: &'a [SubjectId],
    /// Header bytes of a query's first piece (0 for a report without them).
    header_bytes: usize,
    row: RowBytes,
    piece_bytes: usize,
    q_idx: usize,
    list: usize,
    hsp: usize,
    header: bool,
}

impl<'a> Pieces<'a> {
    fn new(
        hit_lists: &'a [Option<BlastnHitList>],
        query_ids: &'a [Arc<[u8]>],
        subject_ids: &'a [SubjectId],
        header_bytes: usize,
        row: RowBytes,
        piece_bytes: usize,
    ) -> Self {
        Pieces {
            hit_lists,
            query_ids,
            subject_ids,
            header_bytes,
            row,
            piece_bytes,
            q_idx: 0,
            list: 0,
            hsp: 0,
            header: true,
        }
    }

    /// The next window: the next pieces in order until their estimated bytes reach `budget` (a
    /// piece of fewer bytes than a row counts a row's); none after the last piece.
    fn window(&mut self, budget: usize) -> Vec<Piece> {
        let mut window = Vec::new();
        let mut bytes = 0usize;
        while bytes < budget {
            let Some(piece) = self.next() else {
                break;
            };
            bytes = bytes.saturating_add(piece.bytes.max(ROW_BYTES));
            window.push(piece);
        }
        window
    }
}

impl Iterator for Pieces<'_> {
    type Item = Piece;

    fn next(&mut self) -> Option<Piece> {
        let q_idx = self.q_idx;
        let lists = match self.hit_lists.get(q_idx)? {
            Some(hit_list) => &hit_list.hsplist_array[..],
            None => &[][..],
        };
        let id_bytes = |s_idx: u32| {
            self.subject_ids
                .get(s_idx as usize)
                .map_or(7, |id| id.as_deref().map_or(0, <[u8]>::len))
        };
        let query_bytes = self.query_ids.get(q_idx).map_or(7, |id| id.len()) + self.row.fixed;
        let (list, hsp, header) = (self.list, self.hsp, self.header);
        let mut rows = 0;
        let mut bytes = if header { self.header_bytes } else { 0 };
        while self.list < lists.len() && (rows == 0 || bytes < self.piece_bytes) {
            let hsps = &lists[self.list].hsps;
            if self.hsp < hsps.len() {
                let row_bytes = query_bytes + id_bytes(hsps[self.hsp].s_idx);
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
    fn new(capacity: usize) -> Self {
        PieceLines {
            buffer: CutBuffer::of_writes(capacity),
            posts: Vec::new(),
            lookups: Vec::new(),
            end: None,
        }
    }

    /// `post` after the bytes written so far.
    fn post(&mut self, post: Post) {
        self.posts.push((self.buffer.bytes.len(), post));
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
    let header_bytes = match output_format {
        BlastnOutputFormat::TabularWithComments => HEADER_BYTES + subject_title.len(),
        _ => 0,
    };
    let mut pieces = Pieces::new(
        hit_lists,
        query_ids,
        subject_ids,
        header_bytes,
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
        let title = query_titles.get(piece.q_idx).map_or(0, |title| title.len());
        let mut out = PieceLines::new(piece.bytes + if piece.header { title } else { 0 });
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

/// The serial writer's bytes (`write_blastn_tabular`), with each window's pieces formatted on
/// `pool` by the serial writer's function of a query's lines (`TabularLines::write_query_lines`)
/// into a sink of their own (`PieceSink`), whose bytes, posts and end the calling thread writes
/// and makes in order with the serial writer's sink (`SerialLines`).
fn write_lines_on_pool(
    pool: &SearchPool<'_>,
    cut: Cut,
    tab: &BlastnTabular<'_>,
    hit_lists: &[Option<BlastnHitList>],
    subject_ids: &[SubjectId],
    writer: &mut dyn ReportWrite,
    mut warnings: Option<&mut QueryWarnings<'_>>,
) -> anyhow::Result<()> {
    check_refusals(tab, hit_lists)?;
    let version = report_version();
    let mut lines = TabularLines::new(tab, &version);
    let needs = tab.spec.needs();
    let budget = cut.window.saturating_mul(pool.threads().max(1));
    let header_bytes = match tab.spec.kind {
        TabularKind::Commented => HEADER_BYTES + tab.database.len(),
        _ => 0,
    };
    let mut pieces = Pieces::new(
        hit_lists,
        tab.query_ids,
        subject_ids,
        header_bytes,
        RowBytes::of_spec(tab.spec),
        cut.piece,
    );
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
    let mut coverages: Vec<(usize, Vec<SubjectCoverage>)> = Vec::new();
    loop {
        let window = pieces.window(budget);
        let Some(first) = window.first() else {
            break;
        };
        if needs.qcovs || needs.qcovus {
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
            let made = map(pool, &spanning, &|&q_idx: &usize| {
                query_coverage(tab, lists_of(hit_lists, q_idx))
            });
            coverages = carried
                .into_iter()
                .chain(spanning.into_iter().zip(made))
                .collect();
        }
        let format = |piece: &Piece| -> PieceLines {
            let mut lines = TabularLines::new(tab, &version);
            let title = tab
                .query_titles
                .get(piece.q_idx)
                .map_or(0, |title| title.len());
            let mut sink = PieceSink {
                out: PieceLines::new(piece.bytes + if piece.header { title } else { 0 }),
                reads: marked[piece.q_idx],
                titles,
                warns,
            };
            let coverage = coverages
                .iter()
                .find(|(q_idx, _)| *q_idx == piece.q_idx)
                .map(|(_, coverage)| &coverage[..]);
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
        let outs = map(pool, &window, &format);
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

/// `f` of every item of `items` (pieces, queries), in order, on `pool`.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn map<T: Sync, R: Send>(
    pool: &SearchPool<'_>,
    items: &[T],
    f: &(impl Fn(&T) -> R + Sync),
) -> Vec<R> {
    pool.install(|| items.par_iter().map(f).collect())
}

/// `f` of every item of `items`, in order (builds without threads, where `pool` gives `None`
/// and this is never called).
#[cfg(not(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
)))]
fn map<T: Sync, R: Send>(
    _pool: &SearchPool<'_>,
    items: &[T],
    f: &(impl Fn(&T) -> R + Sync),
) -> Vec<R> {
    items.iter().map(f).collect()
}

#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[path = "x_tab_par_tests.rs"]
mod tests;
