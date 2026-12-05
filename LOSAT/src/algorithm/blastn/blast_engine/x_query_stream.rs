//! EXPERIMENT (LOSAT_X_QSTREAM, in the strict set since 2026-10-18: on unless it is `0`): blastn
//! reads the records of each query batch from the query file when the batch loop of
//! `run_in_pool` takes the batch, as NCBI reads its query batches one at a time, instead of
//! holding the records of the whole query file for the whole search. It saves memory (the records
//! of the batches not in flight); where it wins and where it loses on the workstation is in its
//! entry of `docs/agents/diagnostics.md`.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-279
//! NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-170
//!
//! Without the switch `search_cli` reads every record of the query file before the search
//! (`read_queries`) and the loop cuts its batches from them. With the switch acting (where
//! `LOSAT_X_RPTSTREAM` is not refused before the reading and `-parse_deflines` is off, on a regular
//! file of the rule's size: below), the records are read in one of two ways (`Mode`):
//! - in one pass (`Mode::Live`), wherever `x_query_scan_par` does not read the file in parts (one
//!   thread, a file of fewer than `LOSAT_X_QSCANPARMIN` bytes, a target without unix and the
//!   `parallel` feature, a file with a `\r` or a reader error): the reader that `search_cli` made of
//!   the file reads each batch's records when the loop takes the batch (`LiveState::next_batch`),
//!   as NCBI's loop reads them (`End()`, then `GetNextSequence`, while the batch is below its size:
//!   `seq_range::read_counted_batch`, the loop of `next_ranged_batch`), each record cut to its
//!   `-query_loc` interval as it is read (`seq_range::searched_letters`, that of `cut_queries`),
//!   and an `eEOF` or a reader error comes in the batch that meets it. Nothing is read before the
//!   first batch: what the loop needs of the batches it learns from each batch as it is read (the
//!   one-batch check of LOSAT_X_RPTSTREAM, `x_rpt_stream::Stream::note_first_batch`);
//! - in parts (`Mode::Parts`, a file of `LOSAT_X_QSCANPARMIN` bytes or more on two threads or more):
//!   a first reading in parts on the search's threads (`x_query_scan_par::lengths`) keeps each
//!   record's length, and the loop cuts its batches from those lengths (`next_ranged_batch`); when
//!   it takes a batch, the parts up to the one that holds the batch's last record, and at least one
//!   per thread, are read again, each by a reader of its own on the search's threads
//!   (`State::read_parts`, `x_query_scan_par::read_again`); the records of those parts after the
//!   batch wait in a window of chunks for the next batches.
//!
//! Why the records are the same: in one pass they are the records of `read_queries`' reader (the
//! same source, `ReaderConfig` and calls per record), read in the same order; only when they are
//! read changes. In parts, each part's reader starts at a record start with the line number and
//! the local-ID counter that the one reader has there (`FastaInputSource::x_from_reader_at`), the
//! only state a reader carries from record to record in a file without `\r` (`x_query_scan_par.rs`,
//! "Why the lengths are the first reading's"), so it reads the same records, the line numbers of
//! their messages included. Each record's length is compared with the first reading's: a record
//! whose length changed, a file that ends early or a reader error (the file changed between the two
//! readings) ends the search with LOSAT's error, and every later reading of the search returns it
//! (`State::failed`); the change must also keep where each part starts and ends and its lines, or
//! the reading of that part is the error; the parts are read whole, so an error found ahead of the
//! loop's batch waits for the batch that needs its record (`State::pending`), as the one reader
//! finds it only there. Either way the batches have the same boundaries, the same records in the
//! same order, the same cut letters (`FastaRecord::cut` at the interval of `searched_letters`), the
//! same lower case letters (the `-lcase_masking` masks), the same local ids and titles (every
//! outfmt's ids and titles are made from them), and the same reader warnings per record (written
//! per batch, as before). DUST and the rest of the search read only the batch's records.
//!
//! Where the switch does not act (`Off`; the records are read before the search as without it):
//! where the reports are written after the loop (LOSAT_X_RPTSTREAM off, or one of its reasons that
//! the search shows before the reading: several formats or a file sink, verbose or debug output,
//! `x_rpt_stream::refused_before_reading`; every record is
//! then read by a writer after the search, so the records would all be held anyway and the second
//! reading would only cost time), standard input (`-query -`, also with `-subject -`), a query
//! that is not a regular file (a named pipe, a character device such as `/dev/stdin`, a socket:
//! `metadata().is_file()`, which follows symbolic links), and a file whose position or second
//! handle cannot be had (`Io`, for example `try_clone` on WASI). LOSAT reads no compressed query
//! file. `run_local` (the Web adapter and ABI v1) gets its records from its caller.
//!
//! The rule (`Rule::off`): the switch does not act on a regular file shorter than twice the largest
//! query batch (`Batch`, `Rule::batch_letters`: `BATCH_SIZE`, or the `CBatchSizeMixer` maximum,
//! 999,000 letters for blastn and 4,999,000 for megablast and dc-megablast): the batch in flight
//! holds most of the file anyway. The file's bytes are compared with the batch's letters (titles
//! and line ends make the file a little longer than its letters).
//!
//! Until 2026-10-28 the rule had a third reason, `slots`, for the query-batch slots of
//! LOSAT_X_QBATCHPAR, which were removed then. Until 2026-11-03 it had `megablast`: megablast
//! searches are fast for their query bytes, so a reading on one thread while the search's threads
//! wait is several % of their time (v4-D sessions 4 and 5: 31,168 cDNAs against 3 Mb at 4 and 16
//! threads 1.052 and 1.037 of the time); it went when the second reading was read in parts.
//!
//! Elsewhere the second reading saved 3-77 MiB at 0.994-1.006 of the time (blastn and
//! dc-megablast). Since 2026-11-29 (line RG series D, item xml-stream) a file that is not read in
//! parts is read once (`Mode::Live`), not first in full for its lengths and then again batch by
//! batch: one reading of the file fewer, and nothing kept for the queries before the first batch.
//!
//! What is kept for every query in parts (`query_input_of`): the length of each input record,
//! whether it is skipped, the input position and placement of each searched query and its searched
//! length (about 33 bytes per record without `-query_loc`); in one pass, the batch's alone. The
//! records of a batch leave the store with the batch: LOSAT_X_RPTSTREAM acts wherever the switch
//! acts, and writes each batch's reports when the loop has searched it.
//!
//! With `LOSAT_X_STATS` and the switch, `[X_STATS] QSTREAM records= read= batches= kept= scan_s=
//! scan_par= read_s= peak_window= off=` (records: the input records; read: the records read by the
//! batches; off: why the switch did not act, `none` when it did; kept: the searched records the
//! loop kept for a writer after their batch, 0 where LOSAT_X_RPTSTREAM writes each batch's reports;
//! scan_s: the first reading in parts, 0 in one pass; scan_par: 1 where the file was read in parts
//! on the search's threads, `x_query_scan_par.rs`, else 0; read_s: the batches' readings, on the
//! loop's clock; peak_window: the most records read ahead of the loop at once, in one pass the
//! largest batch). The line is printed for searches of the command line only.

#[cfg(all(unix, feature = "parallel"))]
use std::collections::VecDeque;
use std::fs::File;
use std::io::{Seek, Write};
use std::ops::Range;
use std::path::Path;
#[cfg(all(unix, feature = "parallel"))]
use std::sync::Arc;
use std::sync::{Mutex, MutexGuard, OnceLock, PoisonError};
use std::time::{Duration, Instant};

use anyhow::Result;

use crate::blastinput::fasta_reader::{
    FastaInputSource, FastaRecord, ParseErrorCode, QueryEnd, ReadError, ReaderConfig,
};
use crate::blastinput::input_files::InputFile;
use crate::blastinput::seq_range::{
    read_counted_batch, searched_letters, Placements, QueryInput, RecordPlacement, SequenceRange,
};

// No NCBI counterpart: reads the switch once (LOSAT_X_QSTREAM is in the strict set). It chooses
// when LOSAT reads the same records.
/// Whether LOSAT_X_QSTREAM is on.
fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_QSTREAM"))
}

/// Why the records of a search are read before the search (`Opening::new`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Off {
    /// The switch is off (`LOSAT_X_QSTREAM=0`).
    NotSet,
    /// The reports are written after the loop (LOSAT_X_RPTSTREAM off, or refusing the search before
    /// the reading: `x_rpt_stream::refused_before_reading`), which reads every record.
    Reports,
    /// `-query -` (standard input), which cannot be read twice.
    StandardInput,
    /// A query that is not a regular file (a named pipe, a device, a socket).
    NotAFile,
    /// The file's position or a second handle on it could not be had.
    Io,
    /// The file is shorter than twice the largest query batch (`Rule::off`).
    Batch,
}

impl Off {
    fn name(self) -> &'static str {
        match self {
            Off::NotSet => "not_set",
            Off::Reports => "reports",
            Off::StandardInput => "standard_input",
            Off::NotAFile => "not_a_file",
            Off::Io => "io",
            Off::Batch => "batch",
        }
    }
}

/// Whether the query file of a search can be read a second time: a second handle on the open
/// file and the position its reading starts at.
pub(super) struct Opening {
    on: bool,
    off: Option<Off>,
    again: Option<(File, u64)>,
    /// Where the switch does not act on a regular file: a second handle on it and the position its
    /// reading starts at, for LOSAT_X_BNQPARTS's reading in parts (`store_parts`).
    before: Option<(File, u64)>,
}

impl Opening {
    /// `path` is `-query` and `file` the file `run` opened for it, before its reader is made;
    /// `shared_standard_input` is `-query -` with `-subject -`; `reports_streamed` is whether
    /// LOSAT_X_RPTSTREAM may write the reports batch by batch (on, and no reason of
    /// `x_rpt_stream::refused_before_reading`); `rule` is what the rule reads of the search
    /// (`Rule::off`).
    pub(super) fn new(
        path: &Path,
        file: &File,
        shared_standard_input: bool,
        reports_streamed: bool,
        rule: Rule,
    ) -> Opening {
        Opening::with_mode(
            on(),
            path,
            file,
            shared_standard_input,
            reports_streamed,
            rule,
        )
    }

    /// `new` with the switch's value `on` (`on()`; the unit tests set it).
    fn with_mode(
        on: bool,
        path: &Path,
        file: &File,
        shared_standard_input: bool,
        reports_streamed: bool,
        rule: Rule,
    ) -> Opening {
        let off_with = |off, before| {
            if on {
                crate::utils::xreach::x_reach!("LOSAT_X_QSTREAM", false);
            }
            Opening {
                on,
                off: Some(off),
                again: None,
                before,
            }
        };
        let off = |off| off_with(off, None);
        let standard_input = path.as_os_str() == "-" || shared_standard_input;
        let regular = || match file.metadata() {
            Ok(metadata)
                if metadata.is_file()
                    && crate::blastinput::input_files::has_stream_position(file) =>
            {
                Ok(metadata.len())
            }
            Ok(_) => Err(Off::NotAFile),
            Err(_) => Err(Off::Io),
        };
        // A second handle on the file and the position its reading starts at.
        let again = || {
            let mut handle = file;
            let start = handle.stream_position().ok()?;
            Some((file.try_clone().ok()?, start))
        };
        if !on || !reports_streamed {
            let before = (!standard_input && regular().is_ok()).then(again).flatten();
            return off_with(if on { Off::Reports } else { Off::NotSet }, before);
        }
        if standard_input {
            return off(Off::StandardInput);
        }
        let bytes = match regular() {
            Ok(bytes) => bytes,
            Err(why) => return off(why),
        };
        if let Some(why) = rule.off(bytes) {
            return off_with(why, again());
        }
        match again() {
            Some(again) => {
                crate::utils::xreach::x_reach!("LOSAT_X_QSTREAM", true);
                Opening {
                    on,
                    off: None,
                    again: Some(again),
                    before: None,
                }
            }
            None => off(Off::Io),
        }
    }

    /// EXPERIMENT (LOSAT_X_BNQPARTS): the parts of the store of a search whose records are read
    /// before it (the switch does not act on its regular file), read on the search's `threads`
    /// threads (`x_query_scan_par::store_parts`), or `None` where the search's reader reads them
    /// (one thread, standard input or a file that is not regular, the BLAST archive,
    /// `-parse_deflines`, whose reader numbers the records without ids across the file and adds
    /// every record to the search's scope of ids, and the cases of that module).
    pub(super) fn store_parts(
        &mut self,
        config: ReaderConfig,
        threads: usize,
    ) -> Option<Vec<super::x_query_drop::Part>> {
        if config.keep_defline || config.parse_deflines {
            return None;
        }
        let (file, start) = self.before.take()?;
        super::x_query_scan_par::store_parts(&file, start, config, threads)
    }

    /// Whether the records are read batch by batch (`Store::read`).
    pub(super) fn acts(&self) -> bool {
        self.again.is_some()
    }
}

/// No NCBI counterpart (when LOSAT reads the records only): what the rule of LOSAT_X_QSTREAM
/// reads of a search (`Rule::off`).
#[derive(Clone, Copy, Debug)]
pub(super) struct Rule {
    /// The letters of the largest query batch of the search: `BATCH_SIZE` when it is set, else
    /// the `CBatchSizeMixer` maximum of the task (`run.rs`, `x_query_batch_letters`).
    pub(super) batch_letters: u64,
}

impl Rule {
    /// Why the switch does not act on a regular query file of `file_bytes` bytes (the module's
    /// rule), or `None` where it acts: a file shorter than twice the largest query batch.
    fn off(self, file_bytes: u64) -> Option<Off> {
        if file_bytes < self.batch_letters.saturating_mul(2) {
            return Some(Off::Batch);
        }
        None
    }
}

/// The records of a search's queries read batch by batch, or why they are not (its drop prints
/// the summary lines).
pub(super) struct Store {
    on: bool,
    off: Option<Off>,
    mode: Option<Mode>,
}

enum Mode {
    /// Parallel parts reading (`x_query_scan_par.rs`) on `threads >= 2` for files of `MIN_BYTES`
    /// or more: the first reading scanned the parts' lengths, and the second reads the same parts
    /// on the search's threads.
    #[cfg(all(unix, feature = "parallel"))]
    Parts(Box<Acting>),
    /// One-pass serial reading directly from the open `FastaInputSource`, batch by batch, as
    /// NCBI's loop reads its batches (`blastn_app.cpp:277-279`, `blast_input.cpp:138-170`): no
    /// upfront scan pass, no second handle, and no second parse.
    Live(Box<Live>),
}

struct Live {
    /// Carries `range_length` alone; each batch builds its own `LiveBatch` slice.
    query_input: QueryInput,
    state: Mutex<LiveState>,
}

struct LiveState {
    source: FastaInputSource<InputFile>,
    range: Option<SequenceRange>,
    read_input: usize,
    read_searched: usize,
    ended: bool,
    stats: Stats,
}

/// One batch read in a single pass from the query file (`Mode::Live`).
pub(super) struct LiveBatch {
    pub(super) input_end: usize,
    pub(super) searched_start: usize,
    pub(super) searched_end: usize,
    pub(super) input: Vec<FastaRecord>,
    pub(super) cut: Option<Vec<FastaRecord>>,
    pub(super) input_lengths: Vec<usize>,
    /// Whether the `-query_loc` range skips each input record of the batch
    /// (`QueryInput::skipped`, as `query_input_of` sets it for a store read in parts).
    pub(super) skipped: Vec<bool>,
    pub(super) searched_lengths: Vec<usize>,
    pub(super) placements: Placements,
    pub(super) ordinals: Vec<usize>,
    pub(super) error: Option<(ReadError, Vec<u8>)>,
    pub(super) last: bool,
}

impl Live {
    fn new(source: FastaInputSource<InputFile>, range: Option<&SequenceRange>) -> Self {
        Self {
            query_input: QueryInput {
                range_length: range.map(SequenceRange::length),
                ..QueryInput::default()
            },
            state: Mutex::new(LiveState {
                source,
                range: range.cloned(),
                read_input: 0,
                read_searched: 0,
                ended: false,
                stats: Stats::default(),
            }),
        }
    }

    fn lock(&self) -> MutexGuard<'_, LiveState> {
        self.state.lock().unwrap_or_else(PoisonError::into_inner)
    }
}

impl LiveState {
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:138-170
    // Reads records while `!End()` and `size_read < batch_size`. A record skipped by `-query_loc`
    // (`PastEnd`) adds 0 to `size_read`; every other adds its whole length (wrapping in `TSeqPos`
    // u32). An `eEOF` or reader error ends this batch and the run.
    fn next_batch(&mut self, batch_size: u32) -> LiveBatch {
        let started = Instant::now();
        let searched_start = self.read_searched;
        let mut input = Vec::new();
        let mut cut = self.range.is_some().then(Vec::new);
        let mut input_lengths = Vec::new();
        let mut skipped = Vec::new();
        let mut searched_lengths = Vec::new();
        let mut placements = Vec::new();
        let mut ordinals = Vec::new();
        let mut error = None;
        read_counted_batch(batch_size, &mut || {
            if self.source.end() {
                self.ended = true;
                return None;
            }
            let mut warnings = Vec::new();
            let record = match self.source.next_sequence(&mut |message: &[u8]| {
                warnings.extend_from_slice(message);
                Ok(())
            }) {
                Ok(record) => record,
                Err(ReadError::Parse {
                    code: ParseErrorCode::Eof,
                    ..
                }) => {
                    self.ended = true;
                    return None;
                }
                Err(read_error) => {
                    self.ended = true;
                    error = Some((read_error, warnings));
                    return None;
                }
            };
            let ordinal = self.read_input;
            self.read_input += 1;
            let length = record.sequence.len();
            input_lengths.push(length);
            // A record that `-query_loc` skips counts nothing (`cut_queries`).
            let searched = match &self.range {
                Some(range) => match searched_letters(range, length) {
                    Some((from, to_exclusive)) => {
                        cut.as_mut()
                            .expect("ranged")
                            .push(record.cut(from, to_exclusive));
                        placements.push(RecordPlacement {
                            offset: from,
                            length,
                        });
                        Some(to_exclusive - from)
                    }
                    None => None,
                },
                None => Some(length),
            };
            input.push(record);
            skipped.push(searched.is_none());
            let Some(searched) = searched else {
                return Some(0);
            };
            searched_lengths.push(searched);
            ordinals.push(ordinal);
            self.read_searched += 1;
            Some(length)
        });
        if !self.ended && self.source.end() {
            self.ended = true;
        }
        self.stats.read += started.elapsed();
        if !input.is_empty() || error.is_some() {
            self.stats.batches += 1;
        }
        self.stats.peak_window = self.stats.peak_window.max(input.len());
        LiveBatch {
            input_end: self.read_input,
            searched_start,
            searched_end: self.read_searched,
            input,
            cut,
            input_lengths,
            skipped,
            searched_lengths,
            placements: Placements(placements),
            ordinals,
            error,
            last: self.ended,
        }
    }

    /// Writes the reader's warnings of every remaining input record, in input order (a search
    /// with 0 subjects that reads the input and searches none).
    fn write_warnings(&mut self, out: &mut (dyn Write + Send)) -> Result<()> {
        while !self.source.end() {
            match self.source.next_sequence(&mut |_| Ok(())) {
                Ok(record) => {
                    self.read_input += 1;
                    out.write_all(&record.warnings)?;
                }
                Err(_) => break,
            }
        }
        self.ended = true;
        Ok(())
    }
}

#[cfg(all(unix, feature = "parallel"))]
struct Acting {
    query_input: QueryInput,
    /// The searched length of each searched query.
    lengths: Vec<usize>,
    ranged: bool,
    scan: Duration,
    /// The first reading took the parts' lengths (`x_query_scan_par.rs`).
    scan_par: bool,
    state: Mutex<State>,
}

/// The second reading in parts.
#[cfg(all(unix, feature = "parallel"))]
struct State {
    file: File,
    spans: Vec<super::x_query_scan_par::Span>,
    next_part: usize,
    config: ReaderConfig,
    /// The input records read again.
    next: usize,
    /// The input records `base..next`, read and not taken by the loop, in chunks of consecutive
    /// records (first input record, records).
    base: usize,
    chunks: VecDeque<(usize, Arc<Vec<FastaRecord>>)>,
    /// The loop's batch: its first input record and its input records (up to `base`).
    current: Option<(usize, Arc<Vec<FastaRecord>>)>,
    /// The error of a failed reading: every later reading of the search returns it (the records
    /// of the failed reading are lost, and the reader is past the record that failed).
    failed: Option<String>,
    /// A change of the file that the reading in parts found ahead of the loop's batch (it reads
    /// whole parts): the first input record it cannot give and the error, which the reading of a
    /// batch that needs that record returns (then `failed`).
    pending: Option<(usize, String)>,
    stats: Stats,
}

#[derive(Default)]
struct Stats {
    batches: u64,
    /// The searched records the loop kept for a writer after their batch (`Queries::note_kept`).
    kept: u64,
    read: Duration,
    peak_window: usize,
}

impl Store {
    /// The store of a search whose records are read before it (`opening` does not act).
    pub(super) fn off(opening: Opening) -> Store {
        debug_assert!(!opening.acts());
        Store {
            on: opening.on,
            off: opening.off,
            mode: None,
        }
    }

    /// Prepares the query stream from `source` (the reader `search_cli` made of the file, after
    /// its `IsIStreamEmpty`). Where `x_query_scan_par` reads the file in parts (`threads >= 2`,
    /// regular file >= `MIN_BYTES`), scans the parts' lengths up front and reads the same parts on
    /// demand; everywhere else keeps `source` for one-pass batch-by-batch reading (`Mode::Live`),
    /// with no upfront scan pass.
    pub(super) fn read(
        opening: Opening,
        source: FastaInputSource<InputFile>,
        config: ReaderConfig,
        range: Option<&SequenceRange>,
        threads: usize,
    ) -> Result<(Store, QueryEnd)> {
        Store::read_with(opening, source, config, range, |file, start| {
            super::x_query_scan_par::lengths(file, start, config, threads)
        })
    }

    /// `read` with the first reading in parts `in_parts` (from the second handle and the position
    /// the source starts from; the tests cut small parts).
    fn read_with(
        opening: Opening,
        source: FastaInputSource<InputFile>,
        config: ReaderConfig,
        range: Option<&SequenceRange>,
        in_parts: impl FnOnce(&File, u64) -> Option<super::x_query_scan_par::Scan>,
    ) -> Result<(Store, QueryEnd)> {
        let (again, start) = opening
            .again
            .expect("LOSAT_X_QSTREAM reads a file it can read again");
        #[cfg(all(unix, feature = "parallel"))]
        {
            let started = Instant::now();
            // The lengths read in parts on the search's threads, from the second handle at the
            // position the source starts from; where the parts are not taken, `source` reads
            // directly batch by batch in one pass (its position is where it was: the parts read
            // with `read_at`).
            let parts = if !config.keep_defline && !config.parse_deflines {
                in_parts(&again, start)
            } else {
                None
            };
            if let Some(parts) = parts {
                let scan = started.elapsed();
                let (query_input, lengths) = query_input_of(parts.lengths, range);
                let store = Store {
                    on: opening.on,
                    off: None,
                    mode: Some(Mode::Parts(Box::new(Acting {
                        ranged: range.is_some(),
                        query_input,
                        lengths,
                        scan,
                        scan_par: true,
                        state: Mutex::new(State {
                            file: again,
                            spans: parts.spans,
                            next_part: 0,
                            config,
                            next: 0,
                            base: 0,
                            chunks: VecDeque::new(),
                            current: None,
                            failed: None,
                            pending: None,
                            stats: Stats::default(),
                        }),
                    }))),
                };
                return Ok((store, QueryEnd::Input));
            }
        }
        #[cfg(not(all(unix, feature = "parallel")))]
        let _ = (again, start, config, in_parts);
        let store = Store {
            on: opening.on,
            off: None,
            mode: Some(Mode::Live(Box::new(Live::new(source, range)))),
        };
        Ok((store, QueryEnd::Input))
    }

    /// Whether the records are read batch by batch.
    pub(super) fn acts(&self) -> bool {
        self.mode.is_some()
    }

    /// Whether the store reads records in a single pass on demand (`Mode::Live`).
    pub(super) fn is_live(&self) -> bool {
        matches!(self.mode, Some(Mode::Live(_)))
    }

    fn mode(&self) -> &Mode {
        self.mode
            .as_ref()
            .expect("LOSAT_X_QSTREAM reads the records of this search batch by batch")
    }

    #[cfg(all(test, unix, feature = "parallel"))]
    fn acting(&self) -> &Acting {
        match self.mode() {
            Mode::Parts(acting) => acting,
            Mode::Live(_) => unreachable!("LOSAT_X_QSTREAM live store has no pre-scanned state"),
        }
    }

    fn live(&self) -> &Live {
        match self.mode() {
            Mode::Live(live) => live,
            #[cfg(all(unix, feature = "parallel"))]
            Mode::Parts(_) => unreachable!("LOSAT_X_QSTREAM parts store is not live"),
        }
    }

    /// The query input of the search (`query_input_of`, or the range-length holder for `Live`).
    pub(super) fn query_input(&self) -> &QueryInput {
        match self.mode() {
            #[cfg(all(unix, feature = "parallel"))]
            Mode::Parts(acting) => &acting.query_input,
            Mode::Live(live) => &live.query_input,
        }
    }
}

// No NCBI counterpart: the summary line of the switch (with LOSAT_X_STATS); it prints counters and
// changes no value NCBI computes.
impl Drop for Store {
    fn drop(&mut self) {
        // After a panic the line would claim what the run did not finish.
        if !self.on || std::thread::panicking() {
            return;
        }
        let off = self.off.map_or("none", Off::name);
        let (records, read, scan, scan_par, stats) = match &self.mode {
            #[cfg(all(unix, feature = "parallel"))]
            Some(Mode::Parts(acting)) => {
                let mut state = acting.lock();
                (
                    acting.query_input.input_lengths.len(),
                    state.next,
                    acting.scan,
                    acting.scan_par,
                    std::mem::take(&mut state.stats),
                )
            }
            Some(Mode::Live(live)) => {
                let mut state = live.lock();
                (
                    state.read_input,
                    state.read_input,
                    Duration::ZERO,
                    false,
                    std::mem::take(&mut state.stats),
                )
            }
            None => (0, 0, Duration::ZERO, false, Stats::default()),
        };
        if std::env::var_os("LOSAT_X_STATS").is_some() {
            crate::report::ostream::diag_line!(
                "[X_STATS] QSTREAM records={records} read={read} batches={} kept={} scan_s={:.4} scan_par={} read_s={:.4} peak_window={} off={off}",
                stats.batches,
                stats.kept,
                scan.as_secs_f64(),
                u8::from(scan_par),
                stats.read.as_secs_f64(),
                stats.peak_window,
            );
        }
    }
}

#[cfg(all(unix, feature = "parallel"))]
impl Acting {
    fn lock(&self) -> MutexGuard<'_, State> {
        self.state.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Searched query `index` as the search reads it, from its input record: cut to its
    /// placement with `-query_loc` (as `cut_queries` cuts it), else the record itself.
    fn searched(&self, record: &FastaRecord, index: usize) -> FastaRecord {
        if self.ranged {
            let from = self.query_input.placements.offset(index);
            record.cut(from, from + self.lengths[index])
        } else {
            record.clone()
        }
    }
}

/// The error of a reading that found the file changed at input record `index`.
#[cfg(all(unix, feature = "parallel"))]
fn changed(index: usize, what: &str) -> String {
    format!(
        "LOSAT_X_QSTREAM: the query file changed while LOSAT read it (record {}: {what})",
        index + 1
    )
}

#[cfg(all(unix, feature = "parallel"))]
impl State {
    /// Reads the input records up to `end` at least (`input_lengths`: the first reading's lengths)
    /// in parts, the parts up to the one that holds input record `end - 1`, one chunk each, on
    /// `pool`'s threads.
    fn read_to(
        &mut self,
        end: usize,
        input_lengths: &[usize],
        pool: &crate::utils::threading::SearchPool<'_>,
    ) -> Result<()> {
        if let Some(failed) = &self.failed {
            return Err(anyhow::anyhow!("{failed}"));
        }
        if let Some((index, message)) = &self.pending {
            if end > *index {
                self.failed = Some(message.clone());
                return Err(anyhow::anyhow!("{message}"));
            }
        }
        if self.next >= end {
            return Ok(());
        }
        let started = Instant::now();
        self.read_parts(end, input_lengths, pool);
        self.stats.read += started.elapsed();
        self.stats.peak_window = self.stats.peak_window.max(self.next - self.base);
        if let Some((index, message)) = &self.pending {
            if end > *index {
                self.failed = Some(message.clone());
                return Err(anyhow::anyhow!("{message}"));
            }
        }
        Ok(())
    }

    /// `read_to` in parts: the parts from the first not read up to the one that holds input record
    /// `end - 1`, and with a pool at least one part per thread, each read by a reader of its own
    /// (`x_query_scan_par::read_again`) on `pool`'s threads, their records moved into the chunks in
    /// order up to the first record a part cannot give (the file changed), which is kept `pending`.
    /// No NCBI counterpart: NCBI reads its query batches with one reader (blast_input.cpp:134-171,
    /// the module doc); the parts give the same records (scheduling only).
    fn read_parts(
        &mut self,
        end: usize,
        input_lengths: &[usize],
        pool: &crate::utils::threading::SearchPool<'_>,
    ) {
        let from = self.next_part;
        let mut to = from;
        while to < self.spans.len() && self.spans[to].first < end {
            to += 1;
        }
        // A batch smaller than a part per thread (the size mixer's first batches, a search with
        // many hits per letter) would leave threads idle, or read one part at a time on this
        // thread: the parts read ahead wait in the window, at most a part per thread.
        let parallel = pool.enabled() && pool.threads() > 1;
        if parallel {
            to = to.max(from + pool.threads()).min(self.spans.len());
        }
        self.next_part = to;
        let (file, spans, config) = (&self.file, &self.spans[..], self.config);
        let read = |index: usize| {
            super::x_query_scan_par::read_again(
                file,
                &spans[index],
                index + 1 == spans.len(),
                config,
                input_lengths,
            )
        };
        let parts: Vec<_> = if parallel && to - from > 1 {
            use rayon::prelude::*;
            pool.install(|| {
                (from..to)
                    .into_par_iter()
                    .with_max_len(1)
                    .map(read)
                    .collect()
            })
        } else {
            (from..to).map(read).collect()
        };
        for (records, failure) in parts {
            if !records.is_empty() {
                let first = self.next;
                self.next += records.len();
                self.chunks.push_back((first, Arc::new(records)));
            }
            if let Some((index, what)) = failure {
                debug_assert_eq!(index, self.next);
                self.pending = Some((index, changed(index, &what)));
                return;
            }
        }
    }

    /// A chunk boundary at input record `at` (`base <= at <= next`): the chunk across it is cut in
    /// two, its records moved (copied while shared).
    fn split(&mut self, at: usize) {
        let Some(position) = self
            .chunks
            .iter()
            .position(|(start, records)| *start < at && at < start + records.len())
        else {
            return;
        };
        let (start, records) = self.chunks.remove(position).expect("the chunk");
        let (front, back) = match Arc::try_unwrap(records) {
            Ok(mut owned) => {
                let back = owned.split_off(at - start);
                (owned, back)
            }
            Err(shared) => (shared[..at - start].to_vec(), shared[at - start..].to_vec()),
        };
        self.chunks.insert(position, (at, Arc::new(back)));
        self.chunks.insert(position, (start, Arc::new(front)));
    }

    /// The loop's batch of the input records `input` (`base == input.start`), taken out of the
    /// chunks: one chunk as it is, or the records of several (moved, copied while shared).
    fn take(
        &mut self,
        input: Range<usize>,
        input_lengths: &[usize],
        pool: &crate::utils::threading::SearchPool<'_>,
    ) -> Result<Arc<Vec<FastaRecord>>> {
        self.read_to(input.end, input_lengths, pool)?;
        self.split(input.end);
        let mut taken = Vec::new();
        while self
            .chunks
            .front()
            .is_some_and(|(start, _)| *start < input.end)
        {
            taken.push(self.chunks.pop_front().expect("a chunk").1);
        }
        self.base = input.end;
        let records = if taken.len() == 1 {
            taken.pop().expect("a chunk")
        } else {
            let mut records = Vec::with_capacity(input.len());
            for chunk in taken {
                match Arc::try_unwrap(chunk) {
                    Ok(owned) => records.extend(owned),
                    Err(shared) => records.extend_from_slice(&shared),
                }
            }
            Arc::new(records)
        };
        anyhow::ensure!(
            records.len() == input.len(),
            "LOSAT_X_QSTREAM: the batch of the input records {input:?} holds {} records",
            records.len()
        );
        Ok(records)
    }

    /// Writes the reader's warnings of every input record not read yet, in input order (no batch
    /// taken), part after part on this thread.
    fn write_warnings(
        &mut self,
        input_lengths: &[usize],
        out: &mut (dyn Write + Send),
    ) -> Result<()> {
        debug_assert!(self.chunks.is_empty() && self.current.is_none());
        let serial = crate::utils::threading::SearchPool::x_serial();
        while self.next < input_lengths.len() {
            let before = self.next;
            self.read_to(self.next + 1, input_lengths, &serial)?;
            debug_assert!(self.next > before, "the parts cover every record");
            for (_, records) in self.chunks.drain(..) {
                for record in records.iter() {
                    out.write_all(&record.warnings)?;
                }
            }
            self.base = self.next;
        }
        Ok(())
    }
}

/// The query records of a search: read before it (the off path), or read batch by batch from
/// the query file (`Store`).
#[derive(Clone, Copy)]
pub(super) enum Queries<'a> {
    /// The input records and the searched ones (cut with `-query_loc`, else the input records).
    Records {
        input: &'a [FastaRecord],
        searched: &'a [FastaRecord],
    },
    Streamed(&'a Store),
    /// EXPERIMENT (LOSAT_X_BNQPACK): the records read before the search, which the loop takes out
    /// batch by batch (`x_query_drop.rs`).
    Taken(&'a super::x_query_drop::Store),
}

/// The records of one batch of the loop: its input records (skipped ones included) and its
/// searched records.
pub(super) enum BatchRecords<'a> {
    Borrowed {
        input: &'a [FastaRecord],
        searched: &'a [FastaRecord],
    },
    #[cfg(all(unix, feature = "parallel"))]
    Read {
        input: Arc<Vec<FastaRecord>>,
        /// The searched records cut with `-query_loc` (`None`: the input records).
        cut: Option<Vec<FastaRecord>>,
    },
    /// One-pass streamed batch (`Mode::Live`): owned input records (and cut records with
    /// `-query_loc`).
    Live {
        input: Vec<FastaRecord>,
        cut: Option<Vec<FastaRecord>>,
    },
    /// EXPERIMENT (LOSAT_X_BNQPACK): the records taken out of the `Store`, held by the loop alone
    /// (the input and the searched records: no `-query_loc`).
    Taken(Vec<FastaRecord>),
}

impl BatchRecords<'_> {
    pub(super) fn input(&self) -> &[FastaRecord] {
        match self {
            BatchRecords::Borrowed { input, .. } => input,
            #[cfg(all(unix, feature = "parallel"))]
            BatchRecords::Read { input, .. } => input,
            BatchRecords::Live { input, .. } => input,
            BatchRecords::Taken(records) => records,
        }
    }

    pub(super) fn searched(&self) -> &[FastaRecord] {
        match self {
            BatchRecords::Borrowed { searched, .. } => searched,
            #[cfg(all(unix, feature = "parallel"))]
            BatchRecords::Read { input, cut } => cut.as_deref().unwrap_or(input),
            BatchRecords::Live { input, cut } => cut.as_deref().unwrap_or(input),
            BatchRecords::Taken(records) => records,
        }
    }

    /// The searched records for the batch's search: EXPERIMENT (LOSAT_X_BNQPACK) held by the loop
    /// alone when taken out of the `Store`, else shared.
    pub(super) fn batch_queries(&mut self) -> super::x_query_drop::BatchQueries<'_> {
        match self {
            BatchRecords::Taken(records) => super::x_query_drop::BatchQueries::Held(records),
            other => super::x_query_drop::BatchQueries::Shared(other.searched()),
        }
    }

    /// The records of the batch for its reports (`ReportQueries`): the searched ones, and the
    /// input records, the first of which is input record `first`.
    pub(super) fn report_queries(&self, first: usize) -> ReportQueries<'_> {
        ReportQueries {
            searched: self.searched(),
            input: self.input(),
            first,
        }
    }

    /// The searched records for a writer after the batch: those taken out of the `Store` or read
    /// live, else a copy.
    pub(super) fn into_searched(self) -> Vec<FastaRecord> {
        match self {
            BatchRecords::Taken(records) => records,
            BatchRecords::Live { input, cut } => cut.unwrap_or(input),
            other => other.searched().to_vec(),
        }
    }
}

impl<'a> Queries<'a> {
    /// Whether this query source reads one batch at a time directly from the file without an
    /// upfront scan pass (`Mode::Live`).
    pub(super) fn is_live(&self) -> bool {
        matches!(self, Queries::Streamed(store) if store.is_live())
    }

    /// Whether the input has 0 records and ends at normal EOF (the empty-report path before the
    /// batch loop).
    pub(super) fn is_empty_input(&self, reading_is_end: bool) -> bool {
        match self {
            Queries::Streamed(store) if store.is_live() => store.live().lock().source.end(),
            _ => self.input_count() == 0 && reading_is_end,
        }
    }

    /// Whether a live one-pass stream still has unread input (another batch follows).
    pub(super) fn live_has_more(&self) -> bool {
        match self {
            Queries::Streamed(store) if store.is_live() => !store.live().lock().ended,
            _ => unreachable!("live_has_more called on non-live Queries"),
        }
    }

    /// Reads the next batch of up to `batch_size` letters directly from a live one-pass stream.
    pub(super) fn next_live_batch(&self, batch_size: u32) -> LiveBatch {
        match self {
            Queries::Streamed(store) if store.is_live() => {
                store.live().lock().next_batch(batch_size)
            }
            _ => unreachable!("next_live_batch called on non-live Queries"),
        }
    }

    /// Total number of input records when known up front (`None` for a one-pass live stream).
    pub(super) fn total_input_records(&self) -> Option<usize> {
        match self {
            Queries::Streamed(store) if store.is_live() => None,
            _ => Some(self.input_count()),
        }
    }

    /// Whether a batch's records leave the search with the batch (read batch by batch, or taken
    /// out of a LOSAT_X_BNQPACK `Store`): a writer after the batch reads the loop's kept records.
    pub(super) fn per_batch(&self) -> bool {
        matches!(self, Queries::Streamed(_) | Queries::Taken(_))
    }

    /// The Seq-ids that `-parse_deflines` read of the input record `ordinal`, not yet taken by the
    /// loop (`query_batch::BatchCount`). A streamed reading has none: `-parse_deflines` reads the
    /// records before the search.
    pub(super) fn believed(
        &self,
        ordinal: usize,
    ) -> Option<std::sync::Arc<crate::blastinput::fasta_reader::believed::BelievedIds>> {
        match self {
            Queries::Records { input, .. } => input.get(ordinal)?.believed_shared(),
            Queries::Taken(store) => store.believed(ordinal),
            Queries::Streamed(_) => None,
        }
    }

    /// The input records before `end` when held in memory (`Queries::Records`), so `QueryScopes`
    /// can compare cross-batch repeats directly without keeping a per-record mark table.
    pub(super) fn input_before(&self, end: usize) -> Option<&[FastaRecord]> {
        match self {
            Queries::Records { input, .. } => input.get(..end),
            Queries::Taken(_) | Queries::Streamed(_) => None,
        }
    }

    /// The number of input records (when known up front; 0 for `Mode::Live`).
    pub(super) fn input_count(&self) -> usize {
        match self {
            Queries::Records { input, .. } => input.len(),
            Queries::Streamed(store) => match store.mode() {
                #[cfg(all(unix, feature = "parallel"))]
                Mode::Parts(acting) => acting.query_input.input_lengths.len(),
                Mode::Live(_) => 0,
            },
            Queries::Taken(store) => store.lengths().len(),
        }
    }

    /// The searched length of each searched query (empty for `Mode::Live`, which supplies lengths
    /// per batch).
    pub(super) fn searched_lengths(&self) -> Vec<usize> {
        match self {
            Queries::Records { searched, .. } => {
                searched.iter().map(|record| record.seq().len()).collect()
            }
            Queries::Streamed(store) => match store.mode() {
                #[cfg(all(unix, feature = "parallel"))]
                Mode::Parts(acting) => acting.lengths.clone(),
                Mode::Live(_) => Vec::new(),
            },
            Queries::Taken(store) => store.lengths().to_vec(),
        }
    }

    /// Writes the reader's warnings of every input record, in input order (a search that reads
    /// every batch and searches none).
    pub(super) fn write_input_warnings(&self, out: &mut (dyn Write + Send)) -> Result<()> {
        match self {
            Queries::Records { input, .. } => {
                for record in *input {
                    out.write_all(&record.warnings)?;
                }
            }
            Queries::Taken(store) => store.write_warnings(out)?,
            Queries::Streamed(store) => match store.mode() {
                #[cfg(all(unix, feature = "parallel"))]
                Mode::Parts(acting) => acting
                    .lock()
                    .write_warnings(&acting.query_input.input_lengths, out)?,
                Mode::Live(live) => live.lock().write_warnings(out)?,
            },
        }
        Ok(())
    }

    /// `batch`, the packed letters of a batch taken out of a LOSAT_X_BNQPACK `Store` made again by
    /// `pool`.
    pub(super) fn batch_in(
        &self,
        input: Range<usize>,
        searched: Range<usize>,
        pool: &crate::utils::threading::SearchPool<'_>,
    ) -> Result<BatchRecords<'a>> {
        match *self {
            Queries::Records {
                input: input_records,
                searched: searched_records,
            } => Ok(BatchRecords::Borrowed {
                input: &input_records[input],
                searched: &searched_records[searched],
            }),
            Queries::Taken(store) => {
                debug_assert_eq!(input, searched, "no -query_loc");
                Ok(BatchRecords::Taken(store.take(input, pool)?))
            }
            Queries::Streamed(store) => match store.mode() {
                #[cfg(all(unix, feature = "parallel"))]
                Mode::Parts(acting) => {
                    let mut state = acting.lock();
                    anyhow::ensure!(
                        input.start == state.base,
                        "LOSAT_X_QSTREAM: the batch of the input records {input:?} after those up to {}",
                        state.base
                    );
                    let records =
                        state.take(input.clone(), &acting.query_input.input_lengths, pool)?;
                    state.current = Some((input.start, Arc::clone(&records)));
                    state.stats.batches += 1;
                    let cut = acting.ranged.then(|| {
                        searched
                            .clone()
                            .map(|index| {
                                let ordinal = acting.query_input.ordinal(index);
                                acting.searched(&records[ordinal - input.start], index)
                            })
                            .collect::<Vec<_>>()
                    });
                    Ok(BatchRecords::Read {
                        input: records,
                        cut,
                    })
                }
                Mode::Live(_) => {
                    unreachable!("LOSAT_X_QSTREAM live store reads through next_live_batch")
                }
            },
        }
    }

    /// The loop keeps `count` searched records of its batch for a writer after the batch (the
    /// `kept=` count of the `[X_STATS]` line).
    pub(super) fn note_kept(&self, count: usize) {
        if let Queries::Streamed(store) = self {
            match store.mode() {
                #[cfg(all(unix, feature = "parallel"))]
                Mode::Parts(acting) => acting.lock().stats.kept += count as u64,
                Mode::Live(live) => live.lock().stats.kept += count as u64,
            }
        }
    }

    /// The loop is done with its batch that ends at input record `input_end` (its reports are
    /// written, or kept): its records are dropped.
    pub(super) fn done(&self, input_end: usize) {
        #[cfg(all(unix, feature = "parallel"))]
        if let Queries::Streamed(store) = self {
            if let Mode::Parts(acting) = store.mode() {
                let mut state = acting.lock();
                if state
                    .current
                    .as_ref()
                    .is_some_and(|(start, records)| start + records.len() == input_end)
                {
                    state.current = None;
                }
            }
        }
        #[cfg(not(all(unix, feature = "parallel")))]
        let _ = input_end;
    }

    /// The records of the batches before searched query `start`, for a writer that writes their
    /// reports (`ReportQueries`, from input record 0): the records read before the search, or
    /// `kept` (the records of the batches taken, which the loop keeps where such a writer runs:
    /// `run_in_pool`).
    pub(super) fn before<'s>(&'s self, kept: &'s Kept, start: usize) -> ReportQueries<'s> {
        match self {
            Queries::Records { input, searched } => ReportQueries {
                searched: &searched[..start],
                input,
                first: 0,
            },
            Queries::Streamed(_) | Queries::Taken(_) => {
                assert!(
                    start <= kept.searched.len(),
                    "LOSAT_X_QSTREAM or LOSAT_X_BNQPACK: a writer reads the records of earlier batches, which were not kept"
                );
                ReportQueries {
                    searched: &kept.searched[..start],
                    input: &kept.input,
                    first: 0,
                }
            }
        }
    }

    /// Every record, for the reports after the loop (`before` with every query).
    pub(super) fn all<'s>(&'s self, kept: &'s Kept) -> ReportQueries<'s> {
        match self {
            Queries::Records { input, searched } => ReportQueries {
                searched,
                input,
                first: 0,
            },
            Queries::Streamed(_) | Queries::Taken(_) => ReportQueries {
                searched: &kept.searched,
                input: &kept.input,
                first: 0,
            },
        }
    }
}

/// The query records of a report call (`run::write_reports`): the searched records, and the input
/// records from input record `first` on, whose whole letters NCBI's reports read where an HSP's
/// query row passes a `-query_loc` interval (`pairwise::QueryRecords`; without `-query_loc` the
/// searched records are the input records and are read themselves).
#[derive(Clone, Copy, Default)]
pub(super) struct ReportQueries<'a> {
    pub(super) searched: &'a [FastaRecord],
    pub(super) input: &'a [FastaRecord],
    pub(super) first: usize,
}

/// EXPERIMENT (LOSAT_X_QSTREAM, LOSAT_X_BNQPACK): the records of the batches taken that the loop
/// keeps for a writer after their batch (`Queries::before`, `Queries::all`): their searched
/// records, and with `-query_loc` their input records (every input record from the first, those
/// that the interval leaves out included), whose letters past the intervals the reports read.
#[derive(Default)]
pub(super) struct Kept {
    pub(super) searched: Vec<FastaRecord>,
    pub(super) input: Vec<FastaRecord>,
}

impl Kept {
    /// Keeps the records of a batch (its input records only where `ranged`, a `-query_loc`
    /// search): the number of its searched records.
    pub(super) fn keep(&mut self, batch: BatchRecords<'_>, ranged: bool) -> usize {
        if ranged {
            self.input.extend_from_slice(batch.input());
        }
        let searched = batch.into_searched();
        let count = searched.len();
        self.searched.extend(searched);
        count
    }
}

/// The query input and the searched lengths of a search from its input records' lengths: what
/// `cut_queries` makes of the records with `-query_loc` (`range`), else `QueryInput::whole`,
/// without their letters (the tests below compare them).
#[cfg(any(test, all(unix, feature = "parallel")))]
fn query_input_of(
    input_lengths: Vec<usize>,
    range: Option<&SequenceRange>,
) -> (QueryInput, Vec<usize>) {
    let count = input_lengths.len();
    let Some(range) = range else {
        let lengths = input_lengths.clone();
        return (
            QueryInput {
                placements: Placements::default(),
                ordinals: (0..count).collect(),
                input_lengths,
                skipped: vec![false; count],
                range_length: None,
            },
            lengths,
        );
    };
    let mut input = QueryInput {
        placements: Placements(Vec::with_capacity(count)),
        ordinals: Vec::with_capacity(count),
        input_lengths: Vec::with_capacity(count),
        skipped: Vec::with_capacity(count),
        range_length: Some(range.length()),
    };
    let mut lengths = Vec::with_capacity(count);
    for (ordinal, length) in input_lengths.into_iter().enumerate() {
        input.input_lengths.push(length);
        let Some((from, to_exclusive)) = searched_letters(range, length) else {
            input.skipped.push(true);
            continue;
        };
        input.skipped.push(false);
        lengths.push(to_exclusive - from);
        input.placements.0.push(RecordPlacement {
            offset: from,
            length,
        });
        input.ordinals.push(ordinal);
    }
    (input, lengths)
}

/// The first field in which two query inputs differ.
#[cfg(test)]
fn same_query_input(got: &QueryInput, old: &QueryInput) -> std::result::Result<(), String> {
    let field = if got.placements.0 != old.placements.0 {
        "placements"
    } else if got.ordinals != old.ordinals {
        "ordinals"
    } else if got.input_lengths != old.input_lengths {
        "input lengths"
    } else if got.skipped != old.skipped {
        "skipped records"
    } else if got.range_length != old.range_length {
        "range length"
    } else {
        return Ok(());
    };
    Err(format!(
        "the query input differs from the old one in its {field}"
    ))
}

/// How a reading ended, as text: its kind, and for an error its kind, text, line and the
/// warnings written before it. Only `check_batches` (a test of the reading in parts) asks it.
#[cfg(all(test, unix, feature = "parallel"))]
fn end_text(end: &QueryEnd) -> String {
    match end {
        QueryEnd::Input => "the end of the input".to_string(),
        QueryEnd::EofError => "an eEOF".to_string(),
        QueryEnd::Error { error, warnings } => {
            let kind = match error {
                ReadError::Parse { code, line, .. } => format!("parse {code:?} line {line}"),
                ReadError::Unsupported(_) => "unsupported".to_string(),
                ReadError::Write(_) => "write".to_string(),
            };
            format!(
                "the error ({kind}) {error} after the warnings {:?}",
                String::from_utf8_lossy(warnings)
            )
        }
    }
}

#[cfg(test)]
#[path = "x_query_stream_tests.rs"]
mod tests;
