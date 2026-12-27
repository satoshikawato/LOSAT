//! The reader batches of BLASTX and RPSTBLASTN as their loops search and report them
//! (`BatchTake::deliver_views`): under `-parse_deflines`, a query whose ids repeat those of an
//! earlier record of its scope in a batch that NCBI searches (`query_batch::RepeatQuery`; line
//! RG-KB item 7d) is NCBI's view of it: the earlier record's title, Seq-ids and defline, and the
//! letters that NCBI's set-up reads for it in that record.
//!
//! This module is a child of `native` for the parts of `BatchTake` and `add_batch_scope` that the
//! delivery shares with the loop's take of a batch.

use super::{add_batch_scope, BatchTake, SetUpStop};
use crate::algorithm::blastx::args::BlastxArgs;
use crate::algorithm::blastx::held_record::HeldRecord;
use crate::algorithm::blastx::input::{scope_records, FastaRecord, LettersAround, ScopePlace};
use crate::algorithm::blastx::input_source::QueryStreamSettings;
use crate::blastinput::earlier_records::{EarlierRecords, Keep};
use crate::blastinput::query_batch::{QueryScopes, RepeatQuery};
use anyhow::Result;
use std::collections::BTreeMap;

/// What `BatchTake::deliver_views` keeps from one reader batch to the next.
#[derive(Default)]
pub(super) struct Delivered<'a> {
    /// The run's searched queries and its input records (every record read, those that
    /// `-query_loc` skips among them: `input::scope_records`) of the batches delivered so far.
    pub(super) counts: std::cell::Cell<(usize, usize)>,
    /// NCBI's error of a delivered batch (by the run's searched query of its first query), which
    /// the loop's take of the batch raises after its search strategy request (`BatchTake::take`):
    /// the set-up of a batch whose score block cannot load the `-matrix` of an ungapped search,
    /// where a query of the batch reads past its earlier record (`BatchTake::views`), and that of
    /// a batch with `-export_search_strategy` whose set-up fails (`SetUpStop`).
    /// Each batch's error is kept apart: RPSTBLASTN's window delivers the batches read behind a
    /// batch before its take (finding B-F2 of review rv1 of line RG-KB item 7d).
    pub(super) setup_error: std::cell::RefCell<BTreeMap<usize, anyhow::Error>>,
    /// Fast guard so `BatchTake::take` skips `setup_error.borrow_mut().remove(...)` when no
    /// batch delivery stored an error.
    pub(super) has_setup_error: std::cell::Cell<bool>,
    /// The input records of delivered batches that a later batch's repeat reads
    /// (`BatchTake::with_earlier_records`, the one owner of them: `EarlierRecords`): those that the
    /// scopes knew such a query of when the record was delivered (read ahead,
    /// `QueryScopes::read_ahead`), and where the input cannot be read again (standard input, a
    /// pipe, an imported search strategy's queries) every record of a scope that spans the run
    /// (`QueryScopes::repeats_unknown_ahead`: NCBI's scope holds them all there too); else read
    /// again; each as its repeats read it, in the fewest bytes (`HeldRecord`). And the letters on
    /// each side of a `-query_loc` interval that the reader keeps (`QueryStream::around`).
    pub(super) earlier: Option<EarlierRecords<'a, HeldRecord>>,
    pub(super) around: usize,
}

impl BatchTake<'_> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:629-652 (cited at
    // `query_batch::RepeatQuery`)
    /// Delivers the reader batch `queries` (after the queries of the batches delivered before it)
    /// to the loop (`deliver`) as the loop searches and reports it. Under `-parse_deflines` the
    /// batch joins the scopes of the queries first (`add_batch_scope`, which the loop's `take` of
    /// the batch then finds done): BLASTX's loop takes each batch at its delivery, and
    /// RPSTBLASTN's window takes it after the batches read behind it, so LOSAT's refusal of a
    /// batch comes there, after the reports of the batches before it, as it did. A searched query
    /// whose ids repeat an earlier record's (`RepeatQuery`) is delivered as NCBI's set-up holds it
    /// (`views`). Every other batch is delivered as it was read, without a copy. `counted`: what
    /// the reader's count read of the records (`query_batch::CountedBatch`), which the scopes take
    /// instead of reading them again; it goes before the batch's search.
    pub(in crate::algorithm::blastx) fn deliver_views(
        &self,
        queries: &[FastaRecord],
        counted: Option<crate::blastinput::query_batch::CountedBatch>,
        deliver: &mut dyn FnMut(&[FastaRecord]) -> Result<()>,
    ) -> Result<()> {
        // An empty batch is NCBI's `Empty CBlastQueryVector`, before it is taken.
        if queries.is_empty() || self.query_scopes.borrow().is_none() {
            return deliver(queries);
        }
        let (queries_before, input_before) = self.delivered.counts.get();
        let stop = add_batch_scope(
            self.query_scopes,
            &self.scope_taken,
            queries,
            (queries_before, input_before),
            self.strategy.is_some(),
            self.options,
            self.subjects,
            self.search_error,
            (self.subject_finds.as_ref(), self.delivered.earlier.as_ref()),
            counted,
        )?;
        let inputs = queries.len() + queries[0].skipped.as_deref().map_or(0, <[_]>::len);
        self.delivered
            .counts
            .set((queries_before + queries.len(), input_before + inputs));
        let views = match stop {
            None => self.views(queries, queries_before, input_before)?,
            // The batch's request (with `-export_search_strategy`) holds its repeats' views; its
            // take writes the request / RPSTBLASTN batch DB-open posts and then raises the error.
            Some(SetUpStop { error, repeats }) => {
                let views = if self.strategy.is_some() {
                    Some(self.repeat_views(queries, queries_before, input_before, &repeats)?)
                } else {
                    None
                };
                self.delivered
                    .setup_error
                    .borrow_mut()
                    .insert(queries_before, error);
                self.delivered.has_setup_error.set(true);
                views
            }
        };
        deliver(views.as_deref().unwrap_or(queries))
    }

    /// NCBI's view of the batch `queries` (the run's searched queries from `queries_before`, its
    /// input records from `input_before`): `None` where no query of the batch repeats an earlier
    /// record's ids. Each repeat is set up from its earlier record (`set_up_repeat`); the records
    /// of the batch that later repeats read are kept first (`Delivered::keep`).
    fn views(
        &self,
        queries: &[FastaRecord],
        queries_before: usize,
        input_before: usize,
    ) -> Result<Option<Vec<FastaRecord>>> {
        let scopes = self.query_scopes.borrow();
        let end = queries_before + queries.len();
        self.delivered.keep(
            queries,
            input_before,
            QueryScopes::repeats_in(scopes.as_ref(), end..usize::MAX),
        );
        let repeats = QueryScopes::repeats_in(scopes.as_ref(), queries_before..end);
        if repeats.is_empty() {
            return Ok(None);
        }
        let views = if scopes.as_ref().is_some_and(QueryScopes::views_applied) {
            let mut views = queries.to_vec();
            for &(query, repeat) in repeats {
                views[query - queries_before]
                    .around
                    .get_or_insert_with(Default::default)
                    .repeat = Some(repeat);
            }
            views
        } else {
            self.repeat_views(queries, queries_before, input_before, repeats)?
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:154-156
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:170-184
        // NCBI's error of a batch whose score block cannot load the `-matrix` of an ungapped
        // search holds each query's set-up message, that of a query read past its earlier
        // record's end too, which the program's set-up of the records searched cannot know: the
        // take of the batch raises it (`BatchTake::take`).
        if self.options.unknown_matrix
            && self.options.matrix_file.is_none()
            && repeats.iter().any(|(_, repeat)| repeat.past_end.is_some())
        {
            let message = crate::algorithm::blastx::query_setup::unknown_matrix_message(&views);
            let error = (self.search_error)(anyhow::anyhow!(message));
            self.delivered
                .setup_error
                .borrow_mut()
                .insert(queries_before, error);
            self.delivered.has_setup_error.set(true);
        }
        Ok(Some(views))
    }

    /// The batch `queries` (the run's searched queries from `queries_before`, its input records
    /// from `input_before`) with each of its repeats `repeats` set up from its earlier record
    /// (`set_up_repeat`), which the delivery finds first (`Delivered::earlier_records`).
    #[cold]
    #[inline(never)]
    fn repeat_views(
        &self,
        queries: &[FastaRecord],
        queries_before: usize,
        input_before: usize,
        repeats: &[(usize, RepeatQuery)],
    ) -> Result<Vec<FastaRecord>> {
        let program = self.options.program().upper;
        let ordered = scope_records(queries);
        let kept =
            self.delivered
                .earlier_records(queries, &ordered, input_before, repeats, program)?;
        let mut views = queries.to_vec();
        for &(query, repeat) in repeats {
            // The batch's own record is read as a held one is: one form for the repeat's reads.
            let in_batch;
            let first = match earlier_in_batch(queries, &ordered, input_before, repeat.first_input)
            {
                Some(EarlierInBatch::Kept(record)) => {
                    in_batch = HeldRecord::of(record, self.delivered.around > 0);
                    &in_batch
                }
                Some(EarlierInBatch::Held(held)) => held,
                None => kept
                    .get(&repeat.first_input)
                    .expect("earlier_records finds every earlier record"),
            };
            set_up_repeat(
                &mut views[query - queries_before],
                first,
                repeat,
                self.delivered.around,
            );
        }
        Ok(views)
    }
}

/// The searched record `view` of a query whose ids repeat those of the earlier record `first`
/// (`repeat`) as NCBI's set-up and reports meet it (`RepeatQuery::set_up_parts`, nucleotide:
/// BLASTX's and RPSTBLASTN's queries are): the earlier record's title, and the letters of its
/// interval in the earlier record (from where the `-query_loc` interval starts) in the case of its
/// own, or a filler where the read passes that record's end; the defline, the Seq-ids and the
/// whole letters of `first`, whose Bioseq NCBI's scope finds for the id and the archive and the
/// search strategy hold (`RepeatQuery::set_up_source`, of the letters with the reader's case,
/// `whole_letters`); and the letters around the interval that the Seq-loc mapper reads of that
/// Bioseq (`set_up_around`). The lower-case runs stay the query's own (`RecordSource::own_runs`:
/// the archive's `LCaseMask`, and the search's masks of a query read within the earlier record; one
/// read past its end has none, `LettersAround::repeat`).
#[cold]
#[inline(never)]
fn set_up_repeat(view: &mut FastaRecord, first: &HeldRecord, repeat: RepeatQuery, around: usize) {
    let from = view.placement().offset;
    let runs = view.whole_record_runs();
    // A read past the earlier record's end reads none of its letters.
    let letters = if repeat.past_end.is_none() {
        first.letters_from(from, view.sequence.len())
    } else {
        Vec::new()
    };
    // As `RepeatQuery::set_up_view` tells it.
    let like = crate::blastinput::fasta_reader::RecordParts::common(
        (&view.title, view.archive_letters()),
        (first.title(), &first.whole_letters()),
    );
    repeat.set_up_parts(
        &mut view.title,
        &mut view.sequence,
        (first.title(), &letters),
        true,
    );
    let first_source = first.source();
    RepeatQuery::set_up_source_of(
        view.source.as_deref_mut(),
        first_source
            .as_ref()
            .map(|(defline, believed)| (*defline, believed.as_ref())),
        || std::borrow::Cow::Owned(first.whole_letters()),
        runs,
    );
    if let Some(source) = view.source.as_deref_mut() {
        source.note_own_like(like);
    }
    if repeat.past_end.is_none() {
        set_up_around(view, first, around);
    } else {
        view.lowercase_masks.clear();
    }
    view.around.get_or_insert_with(Default::default).repeat = Some(repeat);
}

/// The letters of the earlier record `first` within `around` of the interval of `view` on each side
/// (`FastaRecord::keep_around`, `empty_rows::query_letters_around`): the Bioseq that NCBI's
/// Seq-loc mapper reads for the query's id is `first`'s. `first` holds them: read whole, or cut to
/// an interval of the same start that ends at or after the view's, with its own letters around it.
#[cold]
#[inline(never)]
fn set_up_around(view: &mut FastaRecord, first: &HeldRecord, around: usize) {
    if around == 0 {
        return;
    }
    let from = view.placement().offset;
    let to = from + view.sequence.len();
    let before: Vec<u8> = (from.saturating_sub(around)..from)
        .filter_map(|at| first.record_letter(at))
        .collect();
    let after: Vec<u8> = (to..to + around)
        .map_while(|at| first.record_letter(at))
        .collect();
    view.around = (!before.is_empty() || !after.is_empty()).then(|| {
        Box::new(LettersAround {
            before,
            after,
            repeat: None,
        })
    });
}

impl Delivered<'_> {
    /// Keeps the input records of the batch `queries` (from `input_before`) that the repeats
    /// `later` of later batches read (`RepeatQuery::first_input`), and those that the run's
    /// `EarlierRecords` keeps of its own (`Keep::Every`); nothing where there is none.
    fn keep(&self, queries: &[FastaRecord], input_before: usize, later: &[(usize, RepeatQuery)]) {
        let Some(earlier) = &self.earlier else {
            return;
        };
        if later.is_empty() && earlier.keeps_named_only() {
            return;
        }
        let around = self.around > 0;
        let ordered = scope_records(queries);
        let record = |input: usize| {
            earlier_in_batch(queries, &ordered, input_before, input).map(|found| match found {
                EarlierInBatch::Kept(record) => HeldRecord::of(record, around),
                EarlierInBatch::Held(held) => held.clone(),
            })
        };
        for (_, repeat) in later {
            earlier.keep(repeat.first_input, true, || record(repeat.first_input));
        }
        if !earlier.keeps_named_only() {
            // Every input record of the batch, in one pass over its records (`earlier_in_batch`).
            for (at, &(_, _, place)) in ordered.iter().enumerate() {
                earlier.keep(input_before + at, false, || match place {
                    ScopePlace::Kept(place) => Some(HeldRecord::of(&queries[place], around)),
                    ScopePlace::Skipped(skipped) => skipped.held.as_deref().cloned(),
                });
            }
        }
    }

    /// The earlier record of each repeat `repeats` of the batch `queries` (whose input records
    /// start at `input_before`, ordered as `ordered`) that the batch does not hold, by input
    /// record: kept, or read again (`EarlierRecords::records`); else LOSAT's error where the file
    /// read again no longer holds it.
    #[cold]
    #[inline(never)]
    fn earlier_records(
        &self,
        queries: &[FastaRecord],
        ordered: &[(
            Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
            usize,
            ScopePlace<'_>,
        )],
        input_before: usize,
        repeats: &[(usize, RepeatQuery)],
        program: &str,
    ) -> Result<BTreeMap<usize, HeldRecord>> {
        let mut missing: Vec<usize> = repeats
            .iter()
            .map(|(_, repeat)| repeat.first_input)
            .filter(|&input| earlier_in_batch(queries, ordered, input_before, input).is_none())
            .collect();
        if missing.is_empty() {
            return Ok(BTreeMap::new());
        }
        missing.sort_unstable();
        missing.dedup();
        let found = match &self.earlier {
            Some(earlier) => earlier.records(&missing)?,
            None => Vec::new(),
        };
        if found.len() < missing.len() || found.iter().any(Option::is_none) {
            anyhow::bail!(
                "a query record under -parse_deflines repeats the Seq-id of an earlier record, \
                 whose title and letters NCBI BLAST+ reads for it; LOSAT's {program} read the \
                 query file again for that record, which no longer holds it (the file changed \
                 during the search)"
            );
        }
        Ok(missing
            .into_iter()
            .zip(found.into_iter().flatten())
            .collect())
    }
}

/// An earlier record of the current batch (`earlier_in_batch`): either one kept by the range, or
/// one that `-query_loc` skipped whose whole record the reader kept (`SkippedRecord::held`).
enum EarlierInBatch<'a> {
    Kept(&'a FastaRecord),
    Held(&'a HeldRecord),
}

/// The batch's input record `input` (`ordered` from `input::scope_records`, the batch's from
/// `input_before`), where the batch holds it: a kept record, or a skipped record that the reader
/// kept whole (`QueryStream::hold_skipped`, where the query input cannot be read again).
fn earlier_in_batch<'a>(
    queries: &'a [FastaRecord],
    ordered: &[(
        Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
        usize,
        ScopePlace<'a>,
    )],
    input_before: usize,
    input: usize,
) -> Option<EarlierInBatch<'a>> {
    let at = input.checked_sub(input_before)?;
    match ordered.get(at)?.2 {
        ScopePlace::Kept(place) => Some(EarlierInBatch::Kept(&queries[place])),
        ScopePlace::Skipped(skipped) => skipped.held.as_deref().map(EarlierInBatch::Held),
    }
}

/// Whether LOSAT reads the query input again for the earlier records of repeated ids
/// (`reread_query_records`): a regular file named by `-query`; not the standard input, a pipe or
/// an imported search strategy's queries (whose handle the reading of the batches holds), whose
/// delivery keeps the records instead (`Delivered::keep`).
pub(super) fn query_read_again(args: &BlastxArgs) -> bool {
    let imported = args
        .import
        .as_ref()
        .is_some_and(|run| run.queries.is_some());
    !imported
        && args.query.as_os_str() != "-"
        && std::fs::metadata(&args.query).is_ok_and(|metadata| metadata.is_file())
}

// No NCBI counterpart: NCBI's scope holds every query record of the run, LOSAT's reader one
// batch at a time.
/// The earlier records of the run that its repeats read (`BatchTake::with_earlier_records`): a
/// query read past an earlier record that the batches no longer hold is read again
/// (`reread_query_records`, in batches of `batch_size` letters with `around` letters on each side
/// of a `-query_loc` interval, keeping each defline line where the search keeps them,
/// `files`) from a query file that can be read again (`query_read_again`); else the
/// delivery keeps the records: every one where a later batch's repeat cannot be known ahead
/// (`QueryScopes::repeats_unknown_ahead` of the run's scopes `scopes`), else those listed. A run
/// without scopes (`None` without `-parse_deflines`) has no repeat: it lists none, and makes no
/// reader for them.
pub(super) fn run_earlier_records<'a>(
    args: &'a BlastxArgs,
    settings: &'a QueryStreamSettings,
    (batch_size, around): (usize, usize),
    files: crate::api::input::RecordFiles,
    scopes: Option<&QueryScopes>,
) -> EarlierRecords<'a, HeldRecord> {
    if scopes.is_some() && query_read_again(args) {
        EarlierRecords::read_again(Box::new(move |inputs: &[usize]| {
            reread_query_records(args, settings, batch_size, files, inputs, around)
        }))
    } else if scopes.is_some_and(QueryScopes::repeats_unknown_ahead) {
        EarlierRecords::held(Keep::Every)
    } else {
        EarlierRecords::held(Keep::Listed(Vec::new()))
    }
}

// No NCBI counterpart: NCBI's scope holds every query record of the run, LOSAT's reader one
// batch at a time.
/// The input records `inputs` (ascending; `RepeatQuery::first_input`: the records of the query
/// input in the order read, those that `-query_loc` skips among them) of the command line's query
/// file `args.query`, read again from its start, whole, as the read before the search reads it
/// (`QueryStreamSettings::stream_before_search` of `settings`, in batches of `batch_size`
/// letters, keeping each defline line where the search keeps them, `files`): earlier
/// records that the batches no longer hold, which a repeat reads (`BatchTake::deliver_views`),
/// where the input can be read again (`query_read_again`), as a repeat reads them (`HeldRecord`;
/// `around`: the letters on each side of a `-query_loc` interval that the reader keeps).
#[cold]
#[inline(never)]
pub(super) fn reread_query_records(
    args: &BlastxArgs,
    settings: &QueryStreamSettings,
    batch_size: usize,
    files: crate::api::input::RecordFiles,
    inputs: &[usize],
    around: usize,
) -> Result<Vec<(usize, HeldRecord)>> {
    let Ok(file) =
        crate::blastinput::input_files::open_input(&args.query, "query", settings.program.upper)
    else {
        return Ok(Vec::new());
    };
    let mut stream = settings.stream_before_search(file, files);
    let (mut read, mut records) = (0usize, Vec::with_capacity(inputs.len()));
    // No range: every record is read whole. The read ends at the last record asked, with an error
    // of its own that is dropped.
    let _ = stream.read_batches(
        args.lcase_masking,
        batch_size.max(1),
        None,
        // No scopes take the batches: the count keeps the run's records itself.
        None,
        &mut |batch, _| {
            for (at, record) in batch.iter().enumerate() {
                if inputs.binary_search(&(read + at)).is_ok() {
                    records.push((read + at, HeldRecord::of(record, around > 0)));
                }
            }
            read += batch.len();
            if records.len() == inputs.len() {
                anyhow::bail!("the records are read");
            }
            Ok(())
        },
        &mut |_| Ok(()),
        // The file is read again by its path, after the read of the search: nothing waits.
        &mut crate::algorithm::blastx::input_source::no_wait,
    );
    Ok(records)
}

#[cfg(test)]
#[path = "batch_views_tests.rs"]
mod tests;
