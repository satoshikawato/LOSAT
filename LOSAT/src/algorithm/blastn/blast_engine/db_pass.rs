//! LOSAT_X_BNDBPASS (in the strict set: on unless it is `0`): one reading of the database for several
//! NCBI query batches of a `-db` search.
//!
//! NCBI reads the whole database once per query batch, and the size of a batch comes from the
//! extensions that the batch before it made over the whole database (`CBatchSizeMixer`,
//! blast_app_util.cpp:65-81). A pass therefore holds the batch about to be searched and guesses of the
//! batches after it, each cut at the mixer's largest size by the loop's own cut, and keeps each batch's
//! search apart (`query_batches.rs`). The batch loop (`run_in_pool`) stays as it is and is the
//! acceptance: where a split batch gets its preliminary lists from its query chunks, a batch gets them
//! from the pass (`Ready::lists`), and when the loop then cuts the same input records as the next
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
//! What the guesses can cost: the search of a guess is lost when the loop then cuts other records, or
//! when the pass gives the guess up before its end (`LiveBatches`). That it does
//! - when the initial hits saved so far give the mixer a size that ends before the guess's last record.
//!   More hits in the batch before the guess make the size smaller still;
//! - when the guesses up to it have saved more than `MOST_GUESSED` times the hits that the mixer aims
//!   at for one batch, likely or not.
//!
//! The guesses after one given up go with it: the loop takes them in order. Those before it stay, whose
//! lists the loop can take still.
//!
//! So a guess saves at most `MOST_GUESSED` targets of hits, and what the blocks searched at one time (one
//! a thread) add. A block searches the guess only when the counts read at its start allow it: their sum
//! up to the guess, and so the guess's own count, is at most `MOST_GUESSED` targets. Take of all these
//! reads the one with the largest count of the guess. Of the blocks that it does not hold, none was
//! counted before another one of them began, or that one would have read more: they were all searched at
//! one time. For the guesses of a pass together that is `PASS_BATCHES - 1` times as much, six targets,
//! not two: a guess given up leaves its share to those before it (the last one saves two targets, then
//! the one before it, then the first). A batch that NCBI sizes by the mixer saves about one target. A
//! block is a part of the database of at most 1 MiB, or one longer sequence, and no guess is given up
//! within it. A pass saves the hits of a sequence once more where its hand-over searches the sequence
//! again (`diag_spec.rs`), as the search of one batch does. With a fixed size there is no target, and
//! the loop cuts the guesses.
//!
//! A thread asks at the start of each block. From there on the pairs of a batch given up are passed over,
//! which changes nothing for the others: each has its own hash, letters, counts and lists, as for a batch
//! that is searched again alone (`query_batches::BatchSet`). Its lists, which lack some blocks, are
//! dropped, and the loop searches the batch when it comes to it. So these two rules decide the work of a
//! search, never a report: also where the counts, which can hold hits that a hand-over takes back, give
//! up a guess that would have come true.
//!
//! A pass that ends in an error (a read error of the database, a full list of initial hits) gives
//! nothing: the batch is then searched alone, and meets what is its own.
//!
//! What a pass holds beyond the search of its first batch alone is what is of the guesses: their letters
//! until the encoding, then their encoding, their part of the table, a diagonal hash for each batch and
//! thread, and their hit lists. The first batch waits set up while the pass runs, and nothing of its
//! letters is held twice: its records' letters move to the pass (`Held::take_letters`), which drops them
//! before its table is built, as the batch does before its own, and the pass's query block, which starts
//! with the batch's, is made in the batch's buffers (`Ready::lists`).
//!
//! Where no batch is looked ahead of: a `-subject` search, whose subjects are held already; a search
//! with a MegaBLAST database index, which has no lookup table; and `-filtering_db`, whose masks come from
//! a search of their own. After a guess that the loop cut otherwise or a pass gave up, the next guess is
//! made after a batch of the largest size only (`Ahead::looks`).

use super::batch_setup::QueryBuffers;
use super::batch_shape::ShapeInputs;
use super::query_batches::{BatchExtensions, BatchSet, TableBatches};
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
use crate::blastinput::query_batch::{BatchCount, LoopBatchSizes, QueryReading};
use crate::blastinput::seq_range::QueryInput;
use std::collections::VecDeque;
use std::ops::Range;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

fn on() -> bool {
    #[cfg(test)]
    if let Some(on) = tests::ON.get() {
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
    /// The guesses that a pass gave up before its end.
    dropped: u64,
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
    /// Whether the loop cut other records than a guess's, or a pass gave a guess up.
    refused: bool,
    counts: Counts,
}

impl Ahead {
    pub(super) fn new(args: &BlastnArgs, subjects: SubjectSource<'_>) -> Self {
        let able = on()
            && matches!(subjects, SubjectSource::Database(_))
            && args.megablast_index_loaded.is_none()
            && args.repeat_filter.is_none();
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
            dropped,
        } = self.counts;
        crate::report::ostream::diag_line!(
            "[X_STATS] BNDBPASS passes={passes} guesses={guesses} taken={taken} refused={refused} \
             dropped={dropped}"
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
    /// The loop's sizes, whose current one cut the batch.
    pub(super) sizes: &'a LoopBatchSizes,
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
        let largest = self.sizes.largest();
        if self.queries.is_live() {
            let (read, records) = self.queries.look_live(at - self.input_end, largest)?;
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
            largest,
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

/// The batch searched now, as its search has set it up, without its letters.
pub(super) struct PassBatch<'a> {
    pub(super) args: &'a BlastnArgs,
    pub(super) config: &'a TaskConfig,
    pub(super) shape: BatchShape,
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

/// Where the preliminary hit lists of a batch come from, chosen while the batch still has its letters.
pub(super) enum Ready<'p> {
    Found(Passed),
    Pass(Held<'p>),
}

/// The batches of a pass to be made, the batch searched now and the guesses after it. What the pass
/// reads of them is here alone: the batch's letters move here (`take_letters`), and the pass drops
/// these after its encoding, so no letter is held through the scan.
pub(super) struct Held<'p> {
    ahead: &'p mut Ahead,
    sizes: &'p LoopBatchSizes,
    /// The searched records of all batches, cut with `-query_loc` (the first batch's come last to be
    /// here, `take_letters`), and their masks.
    records: Vec<FastaRecord>,
    masks: Vec<Vec<MaskedInterval>>,
    /// The end of each batch's records.
    query_ends: Vec<usize>,
    /// What the loop takes for each guess, without its search.
    guesses: Vec<Found>,
    /// The same for the batches after them that are not held, the last one first.
    rest: Vec<Found>,
}

impl BatchPass<'_> {
    /// What gives the lists of the batch `batch`, whose queries have the letters `letters` and the masks
    /// `masks`; `None` when it is searched alone.
    pub(super) fn ready<const UNGAPPED: bool>(
        &mut self,
        batch: &PassBatch<'_>,
        letters: &x_query_drop::Letters<'_>,
        masks: &[Vec<MaskedInterval>],
    ) -> Option<Ready<'_>> {
        if let Some(found) = self.found.take() {
            return Some(Ready::Found(found));
        }
        let clamped = batch.batching.batch_size == self.look.sizes.largest();
        if self.look.last || !batch.shape.shares_table() || !self.ahead.looks(clamped) {
            return None;
        }
        // (Any left are guesses that the pass before did not hold or gave up.)
        self.ahead.found.clear();
        Some(Ready::Pass(self.held::<UNGAPPED>(batch, letters, masks)))
    }

    /// `batch` with the batches after it that a table of its shape can hold with it, as far as that
    /// shows before their set-up (`held_batches`), and the one after them whose masks were made too.
    fn held<const UNGAPPED: bool>(
        &mut self,
        batch: &PassBatch<'_>,
        own: &x_query_drop::Letters<'_>,
        own_masks: &[Vec<MaskedInterval>],
    ) -> Held<'_> {
        use crate::algorithm::blastn::coordination::QueryLetters;
        let args = batch.args;
        let mut letters: usize = (0..own.count()).map(|query| own.length(query)).sum();
        let room = table_letters(batch.shape.lookup.width, self.look.sizes.largest());
        // (Copied for the look-ahead only: with `-parse_deflines` it holds the ids of the scope.)
        let mut count = self.look.count.clone();
        let mut at = self.look.input_end;
        let mut held = Held {
            ahead: &mut *self.ahead,
            sizes: self.look.sizes,
            records: Vec::new(),
            masks: Vec::new(),
            query_ends: vec![own.count()],
            guesses: Vec::new(),
            rest: Vec::new(),
        };
        while held.guesses.len() + 1 < PASS_BATCHES {
            let Some((input, mut records)) = self.look.next(at, &mut count, batch.pool) else {
                break;
            };
            at = input.end;
            let guessed: usize = records.iter().map(|record| record.sequence.len()).sum();
            letters += guessed;
            if guessed == 0
                || letters > room
                || (!UNGAPPED && splits(batch.batching.split, guessed))
                || check_batch_window(args, &records).is_err()
            {
                break;
            }
            let Some(masks) = Look::masks(args, &records, batch.pool) else {
                break;
            };
            let lookup = guess_lookup(&records, &masks, args, batch.config);
            let guess = Found {
                input,
                masks,
                searched: None,
            };
            if lookup != batch.shape.lookup {
                held.rest.push(guess);
                break;
            }
            if held.guesses.is_empty() {
                held.masks.extend_from_slice(own_masks);
            }
            held.records.append(&mut records);
            held.masks.extend_from_slice(&guess.masks);
            held.query_ends.push(held.masks.len());
            held.guesses.push(guess);
        }
        held
    }
}

impl Ready<'_> {
    /// The lists of the batch `batch`; `None` when it is searched alone. `buffers` are the batch's
    /// (`encode_query_block`): a pass makes its block in them in place of the batch's, so that the
    /// batch's letters are held once, and leaves the batch's.
    pub(super) fn lists<const UNGAPPED: bool>(
        self,
        batch: &PassBatch<'_>,
        buffers: &mut QueryBuffers,
    ) -> Option<Passed> {
        let held = match self {
            Self::Found(found) => return Some(found),
            Self::Pass(held) => held,
        };
        let (own, masked) = (buffers.searched.len(), buffers.nomask.is_some());
        #[cfg(debug_assertions)]
        let block = sum(buffers);
        let searched = held.search::<UNGAPPED>(batch, buffers);
        // The batch is the first one of the pass, whose block starts with the batch's: the same
        // contexts at the same offsets (`query_block`), with the same masks written into them, and a
        // sentinel after each; so does the copy before the masks, which a batch without masks has not.
        // That holds for every end of the pass, since its encoding is whole.
        buffers.searched.truncate(own);
        buffers.nomask = buffers.nomask.take().filter(|_| masked);
        if let Some(nomask) = &mut buffers.nomask {
            nomask.truncate(own);
        }
        #[cfg(debug_assertions)]
        assert_eq!(sum(buffers), block, "a pass's block starts otherwise");
        crate::utils::xreach::x_reach!("LOSAT_X_BNDBPASS", searched.is_some());
        searched
    }
}

/// A sum of the letters of a query block (`Ready::lists` checks them in debug builds).
#[cfg(debug_assertions)]
fn sum(buffers: &QueryBuffers) -> u64 {
    use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher};
    BuildHasherDefault::<DefaultHasher>::default().hash_one((&buffers.searched, &buffers.nomask))
}

impl Held<'_> {
    /// Takes the letters of the first batch, whose encoding is made, out of its records `own`; a pass
    /// without a guess, which is not made (`search`), reads none.
    pub(super) fn take_letters(&mut self, own: &mut x_query_drop::BatchQueries<'_>) {
        if !self.guesses.is_empty() {
            self.records.splice(0..0, own.letters_for_pass());
        }
    }

    /// Leaves the last guess out of the pass.
    fn drop_last(&mut self) {
        self.rest.extend(self.guesses.pop());
        self.query_ends.pop();
        let queries = self.query_ends.last().copied().unwrap_or(0);
        self.records.truncate(queries);
        self.masks.truncate(queries);
    }

    /// The pass over the database: the lists of its first batch, and those of the guesses for the loop
    /// (`Ahead::found`), with the masks alone of those given up and of those not held. `None` when
    /// nothing is held with the batch, or when the pass ends in an error. Its query block is made in
    /// `buffers`.
    fn search<const UNGAPPED: bool>(
        mut self,
        batch: &PassBatch<'_>,
        buffers: &mut QueryBuffers,
    ) -> Option<Passed> {
        let (searched, live) = loop {
            if self.guesses.is_empty() {
                self.ahead.found.extend(self.rest.into_iter().rev());
                return None;
            }
            if check_batch_window(batch.args, &self.records).is_err() {
                self.drop_last();
                continue;
            }
            let live = Arc::new(LiveBatches::new(
                self.sizes,
                &self.records,
                self.query_ends.clone(),
            ));
            let found = search_query_batch_inner::<UNGAPPED>(
                batch.args,
                x_query_drop::BatchQueries::Held(&mut self.records, &[]),
                batch.subjects,
                batch.subject_metadata,
                None,
                batch.pool,
                batch.batching,
                false,
                BatchStage::Pass {
                    query_masks: &self.masks,
                    query_ends: &self.query_ends,
                    shape: &batch.shape,
                    live: &live,
                },
                &mut Posts::new(),
                batch.x_keep,
                buffers,
                None,
                None,
            );
            match found {
                Ok(found) => break (found, live.count()),
                Err(error) => match error.downcast_ref::<Holds>() {
                    // (The set-up ended before it dropped the records' letters: `shape_of` comes
                    // before `BatchQueries::after_encoding`.)
                    Some(&Holds(batches)) => {
                        while self.query_ends.len() > batches {
                            self.drop_last();
                        }
                    }
                    None => return None,
                },
            }
        };
        let ahead = self.ahead;
        ahead.counts.passes += 1;
        ahead.counts.guesses += self.guesses.len() as u64;
        ahead.counts.dropped += (self.guesses.len() + 1 - live) as u64;
        ahead.refused |= live < self.guesses.len() + 1;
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
        let own = next(self.query_ends[0], searched.timing);
        let queries = self.query_ends.windows(2).map(|ends| ends[1] - ends[0]);
        for (batch, (guess, queries)) in (1..).zip(self.guesses.into_iter().zip(queries)) {
            let searched = next(queries, String::new());
            ahead.found.push_back(Found {
                searched: (batch < live).then_some(searched),
                ..guess
            });
        }
        ahead.found.extend(self.rest.into_iter().rev());
        Some(own)
    }
}

/// The initial hits that the guesses of a pass save at most before one is given up (module doc), in those
/// that the mixer aims at for one batch. It bounds the work that is lost and chooses no way to search.
const MOST_GUESSED: u64 = 2;

/// Which batches of a pass are searched still: the one that the loop has cut and the first guesses after
/// it, fewer and fewer (module doc).
pub(super) struct LiveBatches {
    /// How many.
    count: AtomicUsize,
    /// The initial hits saved in the blocks searched so far, for each batch.
    extensions: BatchExtensions,
    /// The loop's sizes, whose current one cut the pass's first batch.
    sizes: LoopBatchSizes,
    /// For each guess the letters before its last record: the loop cuts the same batch only when its size
    /// is above them. (The searched letters: with `-query_loc` fewer than those that the loop counts, so
    /// that the guess is given up later.)
    before_last: Vec<u64>,
    /// The most initial hits that the guesses save (`MOST_GUESSED`).
    most_guessed: u64,
    /// The end of each batch's queries.
    query_ends: Vec<usize>,
}

impl LiveBatches {
    /// Of a pass over the records `records`, each batch's up to its end of `query_ends`.
    fn new(sizes: &LoopBatchSizes, records: &[FastaRecord], query_ends: Vec<usize>) -> Self {
        let letters = |record: &FastaRecord| record.sequence.len() as u64;
        let before_last = query_ends
            .windows(2)
            .map(|ends| records[ends[0]..ends[1] - 1].iter().map(letters).sum())
            .collect();
        let most_guessed = sizes
            .target_extensions()
            .map_or(u64::MAX, |target| target.saturating_mul(MOST_GUESSED));
        #[cfg(test)]
        let most_guessed = tests::MOST.get().unwrap_or(most_guessed);
        Self {
            count: AtomicUsize::new(query_ends.len()),
            extensions: BatchExtensions::new(),
            sizes: sizes.clone(),
            before_last,
            most_guessed,
            query_ends,
        }
    }

    fn count(&self) -> usize {
        self.count.load(Ordering::Relaxed)
    }

    /// The batches that are searched still.
    pub(super) fn searched(&self) -> BatchSet {
        BatchSet::first_of(self.count())
    }

    /// The queries of those batches: the first ones of the pass.
    pub(super) fn queries(&self) -> usize {
        self.query_ends[self.count() - 1]
    }

    /// The batches that the search of a block now begun searches. Only here is a guess given up, so one
    /// that every block was searched for keeps its lists. Which blocks a guess given up was searched for
    /// depends on the threads' timing; nothing reads what they found.
    pub(super) fn begin_block(&self) -> BatchSet {
        let likely = self.likely(&self.extensions.counts());
        self.count.fetch_min(likely, Ordering::Relaxed);
        self.searched()
    }

    /// A block was searched, in which each batch saved the initial hits `counted`.
    pub(super) fn block_searched(&self, counted: &[u64; PASS_BATCHES]) {
        self.extensions.add(counted);
    }

    /// The batches before the first guess that `extensions`, each batch's so far, give up (module doc).
    fn likely(&self, extensions: &[u64; PASS_BATCHES]) -> usize {
        let mut sizes = self.sizes.clone();
        let mut guessed = 0u64;
        for (batch, &before_last) in self.before_last.iter().enumerate() {
            let size = sizes.searched_so_far(extensions[batch] as u32 as i32);
            guessed = guessed.saturating_add(extensions[batch + 1]);
            if u64::from(size) <= before_last || guessed > self.most_guessed {
                return batch + 1;
            }
        }
        self.before_last.len() + 1
    }
}

/// The lookup table that NCBI makes for a guess alone, from its searched records and their masks. (The
/// last offset of the queries counts for the small-query table only, which no pass has; `held_batches`
/// compares the whole shape.)
fn guess_lookup(
    records: &[FastaRecord],
    masks: &[Vec<MaskedInterval>],
    args: &BlastnArgs,
    config: &TaskConfig,
) -> LookupShape {
    let (plus, minus) = QueryStrand::from_option(&args.strand).searched();
    let strands = i64::from(plus) + i64::from(minus);
    let entries: i64 = records
        .iter()
        .zip(masks)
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
/// valid context, which is not searched, is not held. (No batch is split: `BatchPass::held`.)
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
        BatchStage::Pass {
            query_ends, live, ..
        } => {
            let ends = context_ends(contexts, query_ends);
            let mut batches = TableBatches::new(contexts, &ends, query_concat_length);
            batches.live = Some(Arc::clone(live));
            batches
        }
        _ => TableBatches::of_search(contexts, query_concat_length),
    }
}

/// Moves the HSPs of `lists`, a pass's hit lists by query, to the contexts and queries of their own
/// batch: `query_ends` as in `context_ends`.
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:125-151 (an HSP's `context` and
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
pub(super) mod tests;
