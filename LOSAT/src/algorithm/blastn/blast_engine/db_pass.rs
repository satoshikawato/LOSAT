//! LOSAT_X_BNDBPASS (in the strict set: on unless it is `0`): one reading of the database for several
//! NCBI query batches of a `-db` search.
//!
//! NCBI reads the whole database once per query batch, and the size of a batch comes from the
//! extensions that the batch before it made over the whole database (`CBatchSizeMixer`,
//! blast_app_util.cpp:65-81). A pass therefore holds the batch about to be searched and guesses of the
//! batches after it, each cut at the mixer's largest size by the loop's own cut, and keeps each batch's
//! search apart (`query_batches.rs`). The batch loop (`run_in_pool`) stays as it is and is the
//! acceptance: where a split batch gets its preliminary lists from its query chunks, a batch gets them
//! from the pass (`BatchPass::lists`), and when the loop then cuts the same input records as the next
//! guess, that batch gets the lists and the extension count found for the guess, and runs its own
//! set-up, checks, traceback, reports and archive like any other batch (`Ahead::take`). When it cuts
//! other records, every guess is dropped, and the batch makes a pass of its own.
//!
//! Why a batch's lists and count are those of its own search:
//! - its records, letters and masks are those the loop hands to the search: they are read by the loop's
//!   readers (`x_query_stream::Queries::look`, `look_live`), and the masks are made by the functions
//!   that make them for the loop (`Look::masks`). A batch with a record whose ids meet an earlier
//!   record's, which can read as that record, is not guessed (`BatchCount::next_batch_ahead`) nor
//!   taken (`Ahead::take`'s `repeats`);
//! - the scan (E1): every batch of the pass has one shape (`held_batches`): the table's kind and width
//!   and the scan step, the hash for its diagonals, no query chunks, and one pair of gapped X-drops. A
//!   scan step reads the same subject words for every table of one width, the presence bits only skip
//!   words that no query has, and a cell lists the offsets of the queries in one direction, so a
//!   batch's pairs come in the order of its own table, with other batches' pairs between them. Where the
//!   offset array is full the scan goes on from there (blast_nascan.c:1447-1454): that cuts the
//!   sequence of pairs and changes none;
//! - the table (E2) is built in the shape of the batches (`BatchStage::Pass`'s `shape`) however many
//!   entries they have together: NCBI's rule reads the entries of one batch;
//! - the diagonals and the ungapped extensions: a hash and the letters of each batch
//!   (`query_batches::BatchHashes`, `BatchQuery`; that module's doc);
//! - the values of a whole batch (E3): the smallest cutoff and the largest X-drop
//!   (blast_parameters.c:401-417) reach no HSP; the cutoffs, X-drops and search spaces that do are
//!   those of a context, computed from its own letters and the database
//!   (`context_statistics`, `batch_setup::batch_cutoff_set`);
//! - the gapped stage and the hit lists are per query (`x_qgroup_par.rs`, `PrelimHitCollector`), and
//!   `own_places` moves the HSPs' contexts and queries back to the batch's;
//! - the count (E4): the initial hits saved are counted for the batch of their context
//!   (`query_batches::BatchExtensions`); a split batch, whose count NCBI gives as 0, has another shape.
//!
//! A pass that ends in an error (a read error of the database, a full list of initial hits) gives
//! nothing: the batch is then searched alone, and meets what is its own.
//!
//! Where no batch is looked ahead of: a `-subject` search, whose subjects are held already; a search
//! with a MegaBLAST database index, which has no lookup table; `-filtering_db`, whose masks come from a
//! search of their own; and a database of one sequence on several threads, whose chunks are scanned in
//! strips over one batch's hash (`x_pair_seed.rs`). After a guess that the loop cut otherwise, the next
//! guess is made after a batch of the largest size only (`Ahead::looks`).

use super::batch_shape::ShapeInputs;
use super::query_batches::TableBatches;
use super::x_query_stream::Queries;
use super::{
    build_unmasked_ranges, check_batch_window, compute_lookup_query_stats,
    diag_container_query_length, query_masks, search_query_batch_inner, x_mb_lut_keep,
    x_query_drop, BatchShape, BatchStage, BlastnArgs, ContextKarlin, MaskedInterval, Posts,
    PrelimHitLists, QueryBatching, QueryContext, QueryStrand, SubjectMetadata, SubjectSource,
};
use crate::algorithm::blastn::coordination::{LookupShape, LookupTableKind, TaskConfig};
use crate::algorithm::blastn::query_split::splits;
use crate::algorithm::common::database::PASS_BATCHES;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::query_batch::{BatchCount, QueryReading};
use crate::blastinput::seq_range::QueryInput;
use std::collections::VecDeque;
use std::ops::Range;
use std::sync::Arc;

fn on() -> bool {
    #[cfg(test)]
    if let Some(on) = tests::ON.with(std::cell::Cell::get) {
        return on;
    }
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNDBPASS"))
}

/// What passes did (`[X_STATS] BNDBPASS`; the tests read it).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct Counts {
    /// The passes of two or more batches, and their guesses.
    passes: u64,
    guesses: u64,
    /// The guesses whose lists a batch of the loop took, and those dropped because the loop cut
    /// other records.
    taken: u64,
    refused: u64,
}

/// The guess of a batch after the one searched.
struct Guess {
    /// Its input records.
    input: Range<usize>,
    /// Its searched records, cut with `-query_loc`, and their masks.
    records: Vec<FastaRecord>,
    masks: Vec<Vec<MaskedInterval>>,
}

/// What was made ahead for a guessed batch.
pub(super) struct Found {
    input: Range<usize>,
    /// The masks of its queries.
    pub(super) masks: Vec<Vec<MaskedInterval>>,
    /// Its preliminary hit lists and count; `None` for a guess that the pass did not hold.
    searched: Option<Passed>,
}

/// A batch's part of a pass.
pub(super) struct Passed {
    pub(super) lists: PrelimHitLists,
    /// The initial hits that the batch's search saved (`QueryBatch::good_init_extends`).
    pub(super) extensions: u64,
    /// The LOSAT_TIMING block of the pass, for the batch that made it.
    pub(super) timing: String,
}

/// What the batch loop keeps of its passes: the guesses not taken yet, in the order of their records.
pub(super) struct Ahead {
    found: VecDeque<Found>,
    /// Whether the search can look ahead at all (module doc).
    able: bool,
    /// Whether the loop cut other records than a guess's.
    refused: bool,
    counts: Counts,
}

impl Ahead {
    pub(super) fn new(args: &BlastnArgs, subjects: SubjectSource<'_>, threads: usize) -> Self {
        let able = on()
            && matches!(subjects, SubjectSource::Database(_))
            && args.megablast_index_loaded.is_none()
            && args.repeat_filter.is_none()
            && (threads <= 1 || subjects.num_subjects() > 1);
        Self {
            found: VecDeque::new(),
            able,
            refused: false,
            counts: Counts::default(),
        }
    }

    /// What was made ahead for the loop's batch of the input records `input`; every guess is dropped
    /// when the next one has other records. `repeats`: a query of the batch reads as an earlier record.
    pub(super) fn take(&mut self, input: &Range<usize>, repeats: bool) -> Option<Found> {
        let next = self.found.pop_front()?;
        if next.input == *input && !repeats {
            self.counts.taken += u64::from(next.searched.is_some());
            return Some(next);
        }
        let dropped = std::iter::once(&next).chain(&self.found);
        self.counts.refused += dropped.filter(|found| found.searched.is_some()).count() as u64;
        self.found.clear();
        self.refused = true;
        None
    }

    /// Whether the batch just cut, `clamped` at the largest size, is searched with guesses: the size
    /// of a batch after one below it follows the extensions, so that a guess there is likely wrong.
    fn looks(&self, clamped: bool) -> bool {
        self.able && (clamped || !self.refused)
    }
}

impl Drop for Ahead {
    fn drop(&mut self) {
        #[cfg(test)]
        tests::SEEN.with(|seen| seen.borrow_mut().push(self.counts));
        if self.counts.passes == 0 || std::env::var_os("LOSAT_X_STATS").is_none() {
            return;
        }
        let Counts {
            passes,
            guesses,
            taken,
            refused,
        } = self.counts;
        crate::report::ostream::diag_line!(
            "[X_STATS] BNDBPASS passes={passes} guesses={guesses} taken={taken} refused={refused}"
        );
    }
}

/// The input after the loop's batch, for the guesses.
#[derive(Clone, Copy)]
pub(super) struct Look<'a> {
    pub(super) queries: Queries<'a>,
    pub(super) query_input: &'a QueryInput,
    /// The loop's count of the records into batches, which has counted the batch.
    pub(super) count: &'a Option<BatchCount>,
    pub(super) reading: &'a QueryReading,
    /// The end of the batch's input records.
    pub(super) input_end: usize,
    /// No batch follows.
    pub(super) last: bool,
    /// The largest size of a batch (`LoopBatchSizes::largest`).
    pub(super) largest: u32,
}

impl Look<'_> {
    /// The searched records of the batch that the loop cuts at input record `at` when its size is the
    /// largest, and its input records; `None` where there is none, or where something of it is not
    /// known before the loop comes to it: a reader error, a repeated id.
    fn next(
        &self,
        at: usize,
        count: &mut Option<BatchCount>,
        pool: &crate::utils::threading::SearchPool<'_>,
    ) -> Option<(Range<usize>, Vec<FastaRecord>)> {
        if self.queries.is_live() {
            let (read, records) = self.queries.look_live(at - self.input_end, self.largest)?;
            return Some((at..at + read, records));
        }
        let input = self.query_input;
        let records = input.input_lengths.len();
        if at >= records {
            return None;
        }
        let (end, reached_size) = BatchCount::next_batch_ahead(
            count.as_mut(),
            &|record| self.queries.believed(record),
            &input.input_lengths,
            &input.skipped,
            at,
            self.largest,
        )?;
        if end == records && !reached_size && matches!(self.reading, QueryReading::Error { .. }) {
            return None;
        }
        let searched = self
            .queries
            .look(at..end, input.searched_in(at..end), pool)?;
        Some((at..end, searched))
    }

    /// The masks of the queries of `records`, as the loop (`-window_masker_db`) or the batch's search
    /// makes them; `None` where that fails, which the batch then reports.
    fn masks(
        args: &BlastnArgs,
        records: &[FastaRecord],
        pool: &crate::utils::threading::SearchPool<'_>,
    ) -> Option<Vec<Vec<MaskedInterval>>> {
        let Some(window_masker) = &args.window_masker else {
            let queries = x_query_drop::BatchQueries::Shared(records);
            return query_masks(args, &queries.letters(), &mut [], pool)
                .ok()
                .map(|(masks, _)| masks);
        };
        if window_masker.build_error().is_some() {
            return None;
        }
        window_masker
            .batch_masks(
                records.iter().map(|record| record.seq()),
                QueryStrand::from_option(&args.strand) == QueryStrand::Minus,
            )
            .ok()
    }
}

/// The batch searched now, as its search has set it up.
pub(super) struct PassBatch<'a> {
    pub(super) args: &'a BlastnArgs,
    pub(super) config: &'a TaskConfig,
    pub(super) shape: BatchShape,
    pub(super) letters: x_query_drop::Letters<'a>,
    pub(super) masks: &'a [Vec<MaskedInterval>],
    pub(super) subjects: SubjectSource<'a>,
    pub(super) subject_metadata: &'a SubjectMetadata,
    pub(super) pool: &'a crate::utils::threading::SearchPool<'a>,
    pub(super) batching: QueryBatching,
    pub(super) x_keep: Option<&'a Arc<x_mb_lut_keep::Keep>>,
}

/// What a batch of the loop takes its preliminary hit lists from, instead of a search of its own: what
/// an earlier pass found for it, or a pass that it makes with the batches after it.
pub(super) struct BatchPass<'a> {
    pub(super) ahead: &'a mut Ahead,
    pub(super) found: Option<Passed>,
    pub(super) look: Look<'a>,
}

impl Found {
    /// The masks and the search (`BatchPass::found`).
    pub(super) fn parts(found: Option<Self>) -> (Option<Vec<Vec<MaskedInterval>>>, Option<Passed>) {
        match found {
            Some(found) => (Some(found.masks), found.searched),
            None => (None, None),
        }
    }
}

impl BatchPass<'_> {
    /// The lists of the batch `batch`; `None` when it is searched alone.
    pub(super) fn lists<const UNGAPPED: bool>(&mut self, batch: &PassBatch<'_>) -> Option<Passed> {
        if let Some(found) = self.found.take() {
            return Some(found);
        }
        let clamped = batch.batching.batch_size == self.look.largest;
        if self.look.last || !batch.shape.shares_table() || !self.ahead.looks(clamped) {
            return None;
        }
        // (Any left are guesses that the pass before did not hold.)
        self.ahead.found.clear();
        let (guesses, rest) = self.guesses::<UNGAPPED>(batch);
        let searched = self.search::<UNGAPPED>(batch, guesses, rest);
        crate::utils::xreach::x_reach!("LOSAT_X_BNDBPASS", searched.is_some());
        searched
    }

    /// The batches after `batch` that a table of its shape can hold with it, as far as that shows
    /// before their set-up (`held_batches`), and the one after them whose masks were made too.
    fn guesses<const UNGAPPED: bool>(&self, batch: &PassBatch<'_>) -> (Vec<Guess>, Option<Guess>) {
        use crate::algorithm::blastn::coordination::QueryLetters;
        let args = batch.args;
        let mut letters: usize = (0..batch.letters.count())
            .map(|query| batch.letters.length(query))
            .sum();
        let room = table_letters(batch.shape.lookup.width, self.look.largest);
        // (Copied for the look-ahead only: with `-parse_deflines` it holds the ids of the scope.)
        let mut count = self.look.count.clone();
        let mut at = self.look.input_end;
        let mut guesses = Vec::new();
        while guesses.len() + 1 < PASS_BATCHES {
            let Some((input, records)) = self.look.next(at, &mut count, batch.pool) else {
                break;
            };
            at = input.end;
            let own: usize = records.iter().map(|record| record.sequence.len()).sum();
            letters += own;
            if own == 0
                || letters > room
                || (!UNGAPPED && splits(batch.batching.split, own))
                || check_batch_window(args, &records).is_err()
            {
                break;
            }
            let Some(masks) = Look::masks(args, &records, batch.pool) else {
                break;
            };
            let guess = Guess {
                input,
                records,
                masks,
            };
            if guess.lookup(args, batch.config) != batch.shape.lookup {
                return (guesses, Some(guess));
            }
            guesses.push(guess);
        }
        (guesses, None)
    }

    /// The pass over the database with `batch` and `guesses`: the lists of `batch`, and those of the
    /// guesses for the loop (`Ahead::found`), with the masks of those not held and of `rest`. `None`
    /// when nothing is held with `batch`, or when the pass ends in an error.
    fn search<const UNGAPPED: bool>(
        &mut self,
        batch: &PassBatch<'_>,
        mut guesses: Vec<Guess>,
        rest: Option<Guess>,
    ) -> Option<Passed> {
        use crate::algorithm::blastn::coordination::QueryLetters;
        let own = batch.letters.count();
        let mut rest: Vec<Guess> = rest.into_iter().collect();
        let searched = loop {
            if guesses.is_empty() {
                let rest = rest.into_iter().rev().map(|guess| guess.found(None));
                self.ahead.found.extend(rest);
                return None;
            }
            let mut records: Vec<FastaRecord> = (0..own)
                .map(|query| batch.letters.cut(query, 0, batch.letters.length(query)))
                .collect();
            let mut masks = batch.masks.to_vec();
            let mut query_ends = vec![own];
            for guess in &guesses {
                records.extend_from_slice(&guess.records);
                masks.extend_from_slice(&guess.masks);
                query_ends.push(records.len());
            }
            if check_batch_window(batch.args, &records).is_err() {
                rest.extend(guesses.pop());
                continue;
            }
            let found = search_query_batch_inner::<UNGAPPED>(
                batch.args,
                x_query_drop::BatchQueries::Held(&mut records, &[]),
                batch.subjects,
                batch.subject_metadata,
                None,
                batch.pool,
                batch.batching,
                false,
                BatchStage::Pass {
                    query_masks: &masks,
                    query_ends: &query_ends,
                    shape: &batch.shape,
                },
                &mut Posts::new(),
                batch.x_keep,
                &mut Vec::new(),
                None,
                None,
            );
            match found {
                Ok(found) => break found,
                Err(error) => match error.downcast_ref::<Holds>() {
                    Some(&Holds(batches)) => {
                        while guesses.len() + 1 > batches {
                            rest.extend(guesses.pop());
                        }
                    }
                    None => return None,
                },
            }
        };
        self.ahead.counts.passes += 1;
        self.ahead.counts.guesses += guesses.len() as u64;
        let mut lists = searched.chunk_prelim_lists;
        let mut counts = searched.good_init_extends.into_iter();
        let mut next = |queries: usize, timing: String| {
            let rest = lists.split_off(queries);
            Passed {
                lists: std::mem::replace(&mut lists, rest),
                extensions: counts.next().expect("a count for each batch"),
                timing,
            }
        };
        let own = next(own, searched.timing);
        for guess in guesses {
            let searched = next(guess.records.len(), String::new());
            self.ahead.found.push_back(guess.found(Some(searched)));
        }
        let rest = rest.into_iter().rev().map(|guess| guess.found(None));
        self.ahead.found.extend(rest);
        Some(own)
    }
}

impl Guess {
    /// What the loop takes when it cuts the guess's records.
    fn found(self, searched: Option<Passed>) -> Found {
        Found {
            input: self.input,
            masks: self.masks,
            searched,
        }
    }

    /// The lookup table that NCBI makes for the guess alone, from its masks. (The last offset of the
    /// queries counts for the small-query table only, which no pass has; `held_batches` compares the
    /// whole shape.)
    fn lookup(&self, args: &BlastnArgs, config: &TaskConfig) -> LookupShape {
        let (plus, minus) = QueryStrand::from_option(&args.strand).searched();
        let strands = i64::from(plus) + i64::from(minus);
        let entries: i64 = self
            .records
            .iter()
            .zip(&self.masks)
            .filter(|(record, _)| !record.sequence.is_empty())
            .map(|(record, masks)| {
                let ranges = build_unmasked_ranges(record.sequence.len(), masks);
                let entries = ranges.iter().map(|(start, end)| (end - start) as i64 - 1);
                if ranges.is_empty() {
                    -1
                } else {
                    entries.sum()
                }
            })
            .sum();
        LookupShape::of(
            config.effective_word_size,
            (strands * entries).max(0) as usize,
            usize::MAX,
            config.mb_template_length > 0,
        )
    }
}

/// The most query letters of a pass whose table has words of `width`, for batches of at most `largest`
/// letters: LOSAT's table of a pass (a bit per cell and strand of the presence bitmaps, at most
/// `4^width / 4` bytes, and 8 bytes per letter for the positions of both strands) stays within NCBI's
/// for its largest batch (`4 * 4^width` bytes of heads and 4 bytes for each of the `2 * largest`
/// positions, blast_nalookup.c:1257-1273). It sizes the pass and chooses no way to search.
fn table_letters(width: usize, largest: u32) -> usize {
    largest as usize + ((15usize << (2 * width)) >> 5)
}

impl BatchShape {
    /// Whether a lookup table of this shape can hold several batches (`query_batches.rs`): their
    /// diagonals go to hashes, and their offsets do not fit the small-query table.
    fn shares_table(&self) -> bool {
        !self.diag_array && !self.split && self.lookup.kind != LookupTableKind::Small
    }
}

/// The end of the set-up of a pass whose first `0` batches only can share a table.
#[derive(Debug)]
struct Holds(usize);

impl std::fmt::Display for Holds {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "a pass of {} query batches", self.0)
    }
}

impl std::error::Error for Holds {}

/// The end of each batch's contexts, for batches that end before the queries `query_ends`.
fn context_ends(contexts: &[QueryContext], query_ends: &[usize]) -> Vec<usize> {
    query_ends
        .iter()
        .map(|&end| contexts.partition_point(|context| (context.query_idx as usize) < end))
        .collect()
}

/// Checks that every batch of a pass has the shape `shape` in a search of its own, from its part of the
/// pass's contexts, of their masks and of their blocks; `Holds` where one has another. A batch without a
/// valid context, which is not searched, is not held. (No batch is split: `BatchPass::guesses`.)
fn held_batches(
    contexts: &[QueryContext],
    (masks, karlin): (&[Vec<MaskedInterval>], &[Option<ContextKarlin>]),
    query_ends: &[usize],
    shape: &BatchShape,
    config: &TaskConfig,
) -> anyhow::Result<()> {
    let mut start = 0;
    for (batch, end) in context_ends(contexts, query_ends).into_iter().enumerate() {
        let range = std::mem::replace(&mut start, end)..end;
        let (entries, last) =
            compute_lookup_query_stats(&contexts[range.clone()], &masks[range.clone()]);
        let first = contexts[range.start].query_offset.max(0) as usize;
        let alone = BatchShape::of(&ShapeInputs {
            config,
            table_stats: (entries, last.saturating_sub(first)),
            diag_container_query_length: diag_container_query_length(&contexts[range.clone()])
                - first,
            split: false,
            context_karlin: &karlin[range.clone()],
        });
        if alone != *shape || karlin[range].iter().all(Option::is_none) {
            debug_assert!(batch > 0, "{alone:?} {shape:?}");
            return Err(Holds(batch).into());
        }
    }
    Ok(())
}

/// The shape of the search of `stage` with the contexts `contexts` and their masks: NCBI's for the batch
/// that `inputs` describe, or for a pass that of its batches (`held_batches`).
pub(super) fn shape_of(
    stage: BatchStage<'_>,
    contexts: &[QueryContext],
    masks: &[Vec<MaskedInterval>],
    inputs: &ShapeInputs<'_>,
) -> anyhow::Result<BatchShape> {
    let BatchStage::Pass {
        query_ends, shape, ..
    } = stage
    else {
        return Ok(BatchShape::of(inputs));
    };
    held_batches(
        contexts,
        (masks, inputs.context_karlin),
        query_ends,
        shape,
        inputs.config,
    )?;
    Ok(*shape)
}

/// The NCBI batches of the lookup table of `stage`'s search: its own batch, or those of a pass.
pub(super) fn table_batches(
    stage: BatchStage<'_>,
    contexts: &[QueryContext],
    query_concat_length: usize,
) -> TableBatches {
    match stage {
        BatchStage::Pass { query_ends, .. } => TableBatches::new(
            contexts,
            &context_ends(contexts, query_ends),
            query_concat_length,
        ),
        _ => TableBatches::of_search(contexts, query_concat_length),
    }
}

/// Moves the HSPs of `lists`, a pass's hit lists by query, to the contexts and queries of their own
/// batch: `query_ends` as in `context_ends`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.h:125-151 (an HSP's `context` and
/// offsets are those of its search's query)
pub(super) fn own_places(
    lists: &mut PrelimHitLists,
    contexts: &[QueryContext],
    query_ends: &[usize],
) {
    let mut query = 0;
    let mut first_context = 0;
    for (&query_end, context_end) in query_ends.iter().zip(context_ends(contexts, query_ends)) {
        let first_offset = contexts[first_context].query_offset;
        let hsps = lists[query..query_end]
            .iter_mut()
            .flatten()
            .flat_map(|list| &mut list.hsplist_array)
            .flat_map(|list| &mut list.hsps);
        for hsp in hsps {
            hsp.context_idx -= first_context as u32;
            hsp.query_idx -= query as u32;
            hsp.query_context_offset -= first_offset;
        }
        (query, first_context) = (query_end, context_end);
    }
}

#[cfg(test)]
#[path = "db_pass_tests.rs"]
mod tests;
