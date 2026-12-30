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
//! Without the switch the command line reads every record of the query file before the search,
//! after the prolog (`CliQueries::read`, `read_queries`), and the loop cuts its batches from them.
//! With the switch acting (where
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
//!   one-batch check of LOSAT_X_RPTSTREAM, `x_rpt_stream::Stream::note_first_batch`). Records that
//!   a pass over the database reads ahead of the loop (`db_pass.rs`) are held as they were read,
//!   and the loop takes them, with their messages, an `eEOF` or an error, when it comes to them
//!   (`LiveState::held`);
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

use std::collections::VecDeque;
use std::fs::File;
use std::io::{Seek, SeekFrom, Write};
use std::ops::Range;
use std::path::Path;
use std::sync::{Arc, Mutex, MutexGuard, OnceLock, PoisonError};
use std::time::{Duration, Instant};

use anyhow::{Context, Result};

use crate::blastinput::fasta_reader::{
    FastaInputSource, FastaRecord, ParseErrorCode, QueryEnd, ReadError, ReaderConfig,
};
use crate::blastinput::input_files::InputFile;
use crate::blastinput::query_batch::RepeatQuery;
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

    /// Line RG-KB item 7d: where the switch does not act on a regular file of a search under
    /// `-parse_deflines` (`config`, the reader's configuration; `id_scope`, the search's scope of
    /// ids), the file to read again from where its reading starts, for the earlier records of
    /// repeated ids that the batch loop no longer holds (`QueryFileAgain`); `None` for standard
    /// input and a file that is not regular (whose store keeps the records that a later record
    /// repeats instead: `run`, `query_batch::repeated_earlier`), and a search without
    /// `-parse_deflines` (no query repeats another's ids there). `-parse_deflines` never reads in
    /// parts (`store_parts`), so nothing else takes the handle.
    pub(super) fn again_for_repeats(
        &mut self,
        config: ReaderConfig,
        id_scope: Option<&Arc<crate::seqid::id_scope::IdScope>>,
    ) -> Option<QueryFileAgain> {
        if !config.parse_deflines {
            return None;
        }
        let (file, start) = self.before.take()?;
        Some(QueryFileAgain {
            file,
            start,
            config,
            id_scope: id_scope.cloned(),
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:629-652
/// Line RG-KB item 7d: the query file of a search whose batch loop takes its records out of a
/// LOSAT_X_BNQPACK store (`x_query_drop::Store`), BLASTN's reader of the one owner of the earlier
/// records (`earlier_records::EarlierRecords::read_again`), to read again the earlier record of a query of
/// a later batch whose ids repeat it (`query_batch::RepeatQuery`): NCBI's scope holds that
/// record's Bioseq and its set-up reads the query there, while the loop dropped the record's
/// letters after its batch's encoding (and, writing each batch's reports as it searches it with
/// LOSAT_X_RPTSTREAM, keeps none of the record). The file is read from where its reading started,
/// by a reader of the same configuration, so the records are the first reading's (as LOSAT_X_QSTREAM
/// reads them again: the module's "Why the records are the same"), with a copy of the search's
/// scope of ids: the reader adds each record to the scope, and a query's check meets only the
/// subjects there (read before the queries), so the copy gives each record the first reading's
/// result and leaves the search's scope as it is (`IdScope::copy`).
pub(super) struct QueryFileAgain {
    file: File,
    start: u64,
    config: ReaderConfig,
    id_scope: Option<Arc<crate::seqid::id_scope::IdScope>>,
}

impl QueryFileAgain {
    /// The input records `wanted` (ascending and distinct), read again, by input record: each
    /// the record of that input record number from the first (`EarlierRecords::read_again`'s
    /// reader, `ReadAgain`). Where the file ends early or its reader fails (the file changed after
    /// the first reading) the records not read are left out: the caller's error
    /// (`x_query_drop::Store::earlier_records`, which also checks each record's length).
    pub(super) fn records(&self, wanted: &[usize]) -> Result<Vec<(usize, FastaRecord)>> {
        debug_assert!(wanted.windows(2).all(|pair| pair[0] < pair[1]));
        let handle = self
            .file
            .try_clone()
            .and_then(|mut file| {
                file.seek(SeekFrom::Start(self.start))?;
                Ok(file)
            })
            .context("LOSAT's BLASTN cannot read the query file again")?;
        let mut source = FastaInputSource::from_file(handle, self.config);
        source.set_id_scope(self.id_scope.as_ref().map(|scope| Arc::new(scope.copy())));
        let mut records = Vec::with_capacity(wanted.len());
        let mut input = 0;
        'wanted: for &next in wanted {
            // The reader's messages were written when the records were first read.
            let record = loop {
                if source.end() {
                    break 'wanted;
                }
                let Ok(record) = source.next_sequence(&mut |_: &[u8]| Ok(())) else {
                    break 'wanted;
                };
                input += 1;
                if input > next {
                    break record;
                }
            };
            records.push((next, record));
        }
        Ok(records)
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
    /// What was read ahead of the loop's batches (`look`), which takes it from here in order.
    held: VecDeque<LiveRead>,
    range: Option<SequenceRange>,
    read_input: usize,
    read_searched: usize,
    ended: bool,
    stats: Stats,
}

/// What one reading of the query file gives.
enum LiveRead {
    Record(FastaRecord),
    /// The end of the input, or an `eEOF`, which ends the batch being read.
    End,
    /// A reader error and the reader's messages before it.
    Error(ReadError, Vec<u8>),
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
                held: VecDeque::new(),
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
    /// The next record of the file, or what ends its reading.
    fn read(&mut self) -> LiveRead {
        if self.source.end() {
            return LiveRead::End;
        }
        let mut warnings = Vec::new();
        match self.source.next_sequence(&mut |message: &[u8]| {
            warnings.extend_from_slice(message);
            Ok(())
        }) {
            Ok(record) => LiveRead::Record(record),
            Err(ReadError::Parse {
                code: ParseErrorCode::Eof,
                ..
            }) => LiveRead::End,
            Err(error) => LiveRead::Error(error, warnings),
        }
    }

    /// Whether NCBI's reader is at its end (`End()`) before the loop's next reading.
    fn at_end(&mut self) -> bool {
        self.held.is_empty() && self.source.end()
    }

    /// `Queries::look_live`. A record is held as it was read, with its messages, which the loop
    /// writes when it takes the record's batch.
    fn look(&mut self, after: usize, batch_size: u32) -> Option<(usize, Vec<FastaRecord>)> {
        let started = Instant::now();
        let mut at = after;
        let mut searched = Vec::new();
        let mut failed = false;
        read_counted_batch(batch_size, &mut || {
            if at == self.held.len() {
                // (The end of the input is not held: `at_end` finds it again.)
                if self.source.end() {
                    return None;
                }
                let read = self.read();
                self.held.push_back(read);
            }
            let record = match &self.held[at] {
                LiveRead::Record(record) => record,
                LiveRead::End => return None,
                LiveRead::Error(..) => {
                    failed = true;
                    return None;
                }
            };
            at += 1;
            let length = record.sequence.len();
            let Some(range) = &self.range else {
                searched.push(record.clone());
                return Some(length);
            };
            let Some((from, to_exclusive)) = searched_letters(range, length) else {
                return Some(0);
            };
            searched.push(record.cut(from, to_exclusive));
            Some(length)
        });
        self.stats.read += started.elapsed();
        (at > after && !failed).then(|| (at - after, searched))
    }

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
            let read = match self.held.pop_front() {
                Some(held) => held,
                None => self.read(),
            };
            let record = match read {
                LiveRead::Record(record) => record,
                LiveRead::End => {
                    self.ended = true;
                    return None;
                }
                LiveRead::Error(read_error, warnings) => {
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
        if !self.ended && self.at_end() {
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

    /// The input records `input`, not taken by the loop, read ahead of it; `None` where the file
    /// changed before their last one, which the loop finds when it takes the batch (`read_to`).
    fn look(
        &mut self,
        input: Range<usize>,
        input_lengths: &[usize],
        pool: &crate::utils::threading::SearchPool<'_>,
    ) -> Option<impl Iterator<Item = (usize, &FastaRecord)>> {
        if self.failed.is_none() && self.pending.is_none() && self.next < input.end {
            let started = Instant::now();
            self.read_parts(input.end, input_lengths, pool);
            self.stats.read += started.elapsed();
            self.stats.peak_window = self.stats.peak_window.max(self.next - self.base);
        }
        if self.failed.is_some() || self.next < input.end {
            return None;
        }
        Some(
            self.chunks
                .iter()
                .flat_map(|(first, records)| (*first..).zip(records.iter()))
                .skip_while(move |(ordinal, _)| *ordinal < input.start)
                .take_while(move |(ordinal, _)| *ordinal < input.end),
        )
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
    Taken(&'a super::x_query_drop::Store<'a>),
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
    /// `-query_loc`). Also a batch taken out of the `Store` of a library caller's packed records
    /// whose letters a report reads (`x_query_drop::Store::keeps_letters`).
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
    /// alone when taken out of the `Store` (the letters of the records at the positions `keep`
    /// kept, `x_query_drop::BatchQueries::Held`), else shared.
    pub(super) fn batch_queries<'s>(
        &'s mut self,
        keep: &'s [usize],
    ) -> super::x_query_drop::BatchQueries<'s> {
        match self {
            BatchRecords::Taken(records) => super::x_query_drop::BatchQueries::Held(records, keep),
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

    /// The `-query_loc` flag of every record of the run (`QueryInput::skipped`) for the found
    /// queries' check, held unless a live stream reads the records batch by batch (`Mode::Live`).
    pub(super) fn run_skipped<'q>(&self, input: &'q QueryInput) -> Option<&'q [bool]> {
        (!self.is_live()).then_some(input.skipped.as_slice())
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
                let records = store.take(input, pool)?;
                Ok(if store.keeps_letters() {
                    BatchRecords::Live {
                        input: records,
                        cut: None,
                    }
                } else {
                    BatchRecords::Taken(records)
                })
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

    /// Copies of the searched records `searched` of the input records `input`, which the loop has
    /// not taken: it takes them later as if nothing had read them. `None` where they cannot be
    /// read (the loop meets the error when it takes them).
    pub(super) fn look(
        &self,
        input: Range<usize>,
        searched: Range<usize>,
        pool: &crate::utils::threading::SearchPool<'_>,
    ) -> Option<Vec<FastaRecord>> {
        match *self {
            Queries::Records {
                searched: records, ..
            } => Some(records[searched].to_vec()),
            Queries::Taken(store) => store.look(input, pool).ok(),
            Queries::Streamed(store) => match store.mode() {
                #[cfg(all(unix, feature = "parallel"))]
                Mode::Parts(acting) => {
                    let mut state = acting.lock();
                    let mut records = state.look(input, &acting.query_input.input_lengths, pool)?;
                    searched
                        .map(|index| {
                            let ordinal = acting.query_input.ordinal(index);
                            let (_, record) = records.find(|(at, _)| *at == ordinal)?;
                            Some(acting.searched(record, index))
                        })
                        .collect()
                }
                Mode::Live(_) => {
                    unreachable!("LOSAT_X_QSTREAM live store looks ahead through look_live")
                }
            },
        }
    }

    /// The batch of up to `batch_size` letters that a live one-pass stream has `after` input
    /// records past those the loop took: how many input records it reads, and copies of its
    /// searched ones. The records stay for the loop, which takes them later as if it read them
    /// then. `None` at the end of the input and where a reader error comes in the batch.
    pub(super) fn look_live(
        &self,
        after: usize,
        batch_size: u32,
    ) -> Option<(usize, Vec<FastaRecord>)> {
        match self {
            Queries::Streamed(store) if store.is_live() => {
                store.live().lock().look(after, batch_size)
            }
            _ => unreachable!("look_live called on non-live Queries"),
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
            Queries::Records { .. } if kept.repeats.is_some() => {
                let all = self.all(kept);
                ReportQueries {
                    searched: &all.searched[..start],
                    ..all
                }
            }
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

    /// Every record, for the reports after the loop (`before` with every query). Of records read
    /// before the search, NCBI's view of them where a batch held a query that its set-up reads past
    /// its earlier record (`Kept::repeats`).
    pub(super) fn all<'s>(&'s self, kept: &'s Kept) -> ReportQueries<'s> {
        match (self, &kept.repeats) {
            (Queries::Records { .. }, Some(views)) => ReportQueries {
                searched: views.searched.as_deref().unwrap_or(&views.input),
                input: &views.input,
                first: 0,
            },
            (Queries::Records { input, searched }, None) => ReportQueries {
                searched,
                input,
                first: 0,
            },
            (Queries::Streamed(_) | Queries::Taken(_), _) => ReportQueries {
                searched: &kept.searched,
                input: &kept.input,
                first: 0,
            },
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:629-652
    /// Line RG-KB item 7d: the loop's batch `batch` (its first input record `input_start`, its
    /// first searched query `start`) as NCBI's set-up holds it where queries of the batch repeat
    /// the ids of earlier records in a batch that it searches (`repeats`, by query of the
    /// batch, `query_batch::RepeatQuery`; empty where no query does: nothing is done). Each such
    /// query's input record takes its earlier record's title and the letters NCBI reads there
    /// (`RepeatQuery::set_up_view`: the earlier record's within its letters, else `N`), and with
    /// `-query_loc` its searched record is cut from that again, so the search and every report
    /// read NCBI's view. The reports after the batch read it through `kept`: records read before
    /// the search get a copy made at the first such batch (`Kept::repeats`), and the loop keeps
    /// the records of a batch taken (`Kept::keep`). The earlier record is in the batch or, where
    /// the scope spans the run (`-subject`, outfmt 5), in a batch before (`earlier_records`).
    pub(super) fn repeat_views(
        &self,
        batch: &mut BatchRecords<'a>,
        repeats: &[Option<RepeatQuery>],
        kept: &mut Kept,
        query_input: &QueryInput,
        input_start: usize,
        start: usize,
    ) -> Result<()> {
        if repeats.is_empty() {
            return Ok(());
        }
        let ranged = query_input.placements.ranged();
        // The earlier records, all found before any record changes.
        let titles =
            self.earlier_records(batch.input(), repeats, query_input, input_start, start)?;
        match self {
            Queries::Records { input, searched } => {
                let views = kept.repeats.get_or_insert_with(|| RepeatRecords {
                    input: input.to_vec(),
                    searched: ranged.then(|| searched.to_vec()),
                });
                let RepeatRecords {
                    input: view_input,
                    searched: view_searched,
                } = views;
                set_up_views(
                    (repeats, titles.as_slice()),
                    query_input,
                    start,
                    (view_input.as_mut_slice(), 0),
                    view_searched.as_deref_mut().map(|cut| (cut, 0)),
                );
                let input_end = input_start + batch.input().len();
                let end = start + batch.searched().len();
                *batch = BatchRecords::Live {
                    input: view_input[input_start..input_end].to_vec(),
                    cut: view_searched.as_ref().map(|cut| cut[start..end].to_vec()),
                };
            }
            Queries::Streamed(_) | Queries::Taken(_) => {
                let (batch_records, batch_cut) = match batch {
                    BatchRecords::Taken(records) => (records.as_mut_slice(), None),
                    #[cfg(all(unix, feature = "parallel"))]
                    BatchRecords::Read { input, cut } => {
                        (Arc::make_mut(input).as_mut_slice(), cut.as_deref_mut())
                    }
                    BatchRecords::Live { input, cut } => (input.as_mut_slice(), cut.as_deref_mut()),
                    BatchRecords::Borrowed { .. } => {
                        unreachable!(
                            "only records read before the search are borrowed (`batch_in`)"
                        )
                    }
                };
                set_up_views(
                    (repeats, titles.as_slice()),
                    query_input,
                    start,
                    (batch_records, input_start),
                    batch_cut.map(|cut| (cut, start)),
                );
            }
        }
        Ok(())
    }

    /// Line RG-KB item 7d: the earlier record of each query `repeats` of the loop's batch (its
    /// input records `batch_input`, its first input record `input_start`, its first searched
    /// query `start`), whole: in the batch; else, of a batch before, among the records read
    /// before the search, or read again from the query file where the loop took that batch's
    /// records out of a LOSAT_X_BNQPACK store, its earlier records (`Store::earlier_records`: the
    /// loop dropped their letters after their batch's encoding, and keeps none of them with
    /// LOSAT_X_RPTSTREAM), read again from a regular query file (`QueryFileAgain`) or kept as the
    /// loop took them where the input cannot be read again (standard input, a pipe: those that
    /// `query_batch::repeated_earlier` lists). An error where the file read again no longer holds
    /// the record.
    /// A search read batch by batch (LOSAT_X_QSTREAM) has no such queries: it does not act under
    /// `-parse_deflines`.
    fn earlier_records(
        &self,
        batch_input: &[FastaRecord],
        repeats: &[Option<RepeatQuery>],
        query_input: &QueryInput,
        input_start: usize,
        start: usize,
    ) -> Result<Vec<Option<FastaRecord>>> {
        let before = |past: &RepeatQuery| past.first_input < input_start;
        let mut wanted: Vec<usize> = repeats
            .iter()
            .flatten()
            .filter(|past| before(past))
            .map(|past| past.first_input)
            .collect();
        wanted.sort_unstable();
        wanted.dedup();
        let again = match self {
            Queries::Taken(store) if !wanted.is_empty() => {
                store.earlier_records(&wanted).transpose()?
            }
            _ => None,
        };
        let earlier = |past: &RepeatQuery| {
            let first = past.first_input;
            match (self, &again) {
                _ if !before(past) => batch_input.get(first - input_start),
                (Queries::Records { input, .. }, _) => input.get(first),
                (_, Some(again)) => wanted
                    .binary_search(&first)
                    .ok()
                    .and_then(|at| again[at].as_ref()),
                _ => None,
            }
        };
        let mut titles = Vec::with_capacity(repeats.len());
        for (index, past) in repeats.iter().enumerate() {
            let Some(past) = past else {
                titles.push(None);
                continue;
            };
            let record = earlier(past).with_context(|| {
                format!(
                    "query record {} has the Seq-ids of query record {}, of an earlier query batch, under -parse_deflines, where NCBI BLAST+ shows it as that record and reads its letters there; LOSAT's BLASTN read that record again from the query file, which no longer holds it (the file changed during the search)",
                    query_input.ordinal(start + index) + 1,
                    past.first_input + 1
                )
            })?;
            titles.push(Some(record.clone()));
        }
        Ok(titles)
    }
}

/// Line RG-KB item 7d: `RepeatQuery::set_up_view` of the input records of the queries
/// `repeats` (by searched query from `start`, with the titles of their earlier records:
/// `titles`) in `input` (whose first is input record `input_first`), and with `-query_loc` their
/// searched records in `cut` (whose first is searched query `cut_first`) cut from those again, as
/// `cut_queries` cuts them.
fn set_up_views(
    (repeats, titles): (&[Option<RepeatQuery>], &[Option<FastaRecord>]),
    query_input: &QueryInput,
    start: usize,
    (input, input_first): (&mut [FastaRecord], usize),
    mut cut: Option<(&mut [FastaRecord], usize)>,
) {
    for (index, (past, title)) in repeats.iter().zip(titles).enumerate() {
        let (Some(past), Some(title)) = (past, title) else {
            continue;
        };
        let query = start + index;
        let record = &mut input[query_input.ordinal(query) - input_first];
        past.set_up_view(record, title, true);
        if let Some((cut, cut_first)) = cut.as_mut() {
            let from = query_input.placements.offset(query);
            let searched = &mut cut[query - *cut_first];
            *searched = record.cut(from, from + searched.seq().len());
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
    /// Line RG-KB item 7d: of records read before the search (`Queries::Records`), NCBI's view of
    /// them where a batch held a query that its set-up reads past its earlier record
    /// (`Queries::repeat_views`); `None` in every other run.
    repeats: Option<RepeatRecords>,
}

/// Line RG-KB item 7d: the records read before the search as NCBI's set-up of their batches holds
/// them (`Queries::repeat_views`): the input records, and with `-query_loc` the searched
/// records cut from them (`None`: the input records are searched).
struct RepeatRecords {
    input: Vec<FastaRecord>,
    searched: Option<Vec<FastaRecord>>,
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
