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
use crate::algorithm::blastx::input::{scope_records, FastaRecord, LettersAround};
use crate::algorithm::blastx::input_source::QueryStreamSettings;
use crate::blastinput::query_batch::{QueryScopes, RepeatQuery};
use anyhow::Result;
use std::borrow::Cow;

/// The earlier input records that LOSAT reads again where the batches no longer hold them
/// (`BatchTake::with_earlier_records`): of the input records asked (ascending), those it could
/// read, by input record.
pub(super) type EarlierRecords<'a> = &'a dyn Fn(&[usize]) -> Result<Vec<(usize, FastaRecord)>>;

/// What `BatchTake::deliver_views` keeps from one reader batch to the next.
#[derive(Default)]
pub(super) struct Delivered<'a> {
    /// The run's searched queries and its input records (every record read, those that
    /// `-query_loc` skips among them: `input::scope_records`) of the batches delivered so far.
    counts: std::cell::Cell<(usize, usize)>,
    /// The input records of delivered batches that a later batch's repeat reads, by input record:
    /// those that the scopes knew such a query of when the record was delivered (read ahead,
    /// `QueryScopes::read_ahead`), every record of a scope that spans the run where the input
    /// cannot be read again (`earlier` is `None`, `QueryScopes::repeats_unknown_ahead`: NCBI's
    /// scope holds them all there too), and those read again (`earlier`).
    records: std::cell::RefCell<std::collections::BTreeMap<usize, FastaRecord>>,
    /// NCBI's error of a delivered batch (by the run's searched query of its first query), which
    /// the loop's take of the batch raises after its search strategy request (`BatchTake::take`):
    /// the set-up of a batch whose score block cannot load the `-matrix` of an ungapped search,
    /// where a query of the batch reads past its earlier record (`BatchTake::views`), and that of
    /// a batch with `-export_search_strategy` whose set-up fails (`SetUpStop`).
    /// Each batch's error is kept apart: RPSTBLASTN's window delivers the batches read behind a
    /// batch before its take (finding B-F2 of review rv1 of line RG-KB item 7d).
    pub(super) setup_error: std::cell::RefCell<std::collections::BTreeMap<usize, anyhow::Error>>,
    /// Any other earlier input record, read again (`BatchTake::with_earlier_records`; `None` where
    /// the input cannot be read again: standard input, a pipe, an imported search strategy's
    /// queries), and the letters on each side of a `-query_loc` interval that the reader keeps
    /// (`QueryStream::around`).
    pub(super) earlier: Option<EarlierRecords<'a>>,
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
    /// (`views`). Every other batch is delivered as it was read, without a copy.
    pub(in crate::algorithm::blastx) fn deliver_views(
        &self,
        queries: &[FastaRecord],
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
            queries_before,
            self.strategy.is_some(),
            self.options,
            self.subjects,
            self.search_error,
        )?;
        let inputs = queries.len() + queries[0].skipped.as_deref().map_or(0, <[_]>::len);
        self.delivered
            .counts
            .set((queries_before + queries.len(), input_before + inputs));
        let views = match stop {
            None => self.views(queries, queries_before, input_before)?,
            // The batch's request holds its repeats' views; its take then raises the error.
            Some(SetUpStop { error, repeats }) => {
                let views = self.repeat_views(queries, queries_before, input_before, &repeats)?;
                self.delivered
                    .setup_error
                    .borrow_mut()
                    .insert(queries_before, error);
                Some(views)
            }
        };
        deliver(views.as_deref().unwrap_or(queries))
    }

    /// NCBI's view of the batch `queries` (the run's searched queries from `queries_before`, its
    /// input records from `input_before`): `None` where no query of the batch repeats an earlier
    /// record's ids. Each repeat is set up from its earlier record (`set_up_repeat`); the records
    /// of the batch that the scopes' later repeats read are kept first (`Delivered::keep`).
    fn views(
        &self,
        queries: &[FastaRecord],
        queries_before: usize,
        input_before: usize,
    ) -> Result<Option<Vec<FastaRecord>>> {
        let scopes = self.query_scopes.borrow();
        let end = queries_before + queries.len();
        let every = self.delivered.earlier.is_none()
            && scopes
                .as_ref()
                .is_some_and(QueryScopes::repeats_unknown_ahead);
        self.delivered.keep(
            queries,
            input_before,
            QueryScopes::repeats_in(scopes.as_ref(), end..usize::MAX),
            every,
        );
        let repeats = QueryScopes::repeats_in(scopes.as_ref(), queries_before..end);
        if repeats.is_empty() {
            return Ok(None);
        }
        let views = self.repeat_views(queries, queries_before, input_before, repeats)?;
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
        }
        Ok(Some(views))
    }

    /// The batch `queries` (the run's searched queries from `queries_before`, its input records
    /// from `input_before`) with each of its repeats `repeats` set up from its earlier record
    /// (`set_up_repeat`), which the delivery holds first (`Delivered::hold_earlier`).
    fn repeat_views(
        &self,
        queries: &[FastaRecord],
        queries_before: usize,
        input_before: usize,
        repeats: &[(usize, RepeatQuery)],
    ) -> Result<Vec<FastaRecord>> {
        let program = self.options.program().upper;
        self.delivered
            .hold_earlier(queries, input_before, repeats, program)?;
        let kept = self.delivered.records.borrow();
        let mut views = queries.to_vec();
        for &(query, repeat) in repeats {
            let first = earlier_in_batch(queries, input_before, repeat.first_input)
                .or_else(|| kept.get(&repeat.first_input))
                .expect("hold_earlier holds every earlier record");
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
fn set_up_repeat(view: &mut FastaRecord, first: &FastaRecord, repeat: RepeatQuery, around: usize) {
    let from = view.placement().offset;
    let runs = view.whole_record_runs();
    repeat.set_up_parts(
        &mut view.title,
        &mut view.sequence,
        (&first.title, letters_from(first, from)),
        true,
    );
    RepeatQuery::set_up_source(
        view.source.as_deref_mut(),
        first.source.as_deref(),
        &whole_letters(first),
        runs,
    );
    if repeat.past_end.is_none() {
        set_up_around(view, first, around);
    } else {
        view.lowercase_masks.clear();
    }
    view.around.get_or_insert_with(Default::default).repeat = Some(repeat);
}

/// The letters of the record `record` from its letter `from` on (none where it holds none there):
/// of its whole letters where it keeps them (`FastaRecord::archive_letters`), else of the letters
/// it was cut to (`FastaRecord::placement`).
fn letters_from(record: &FastaRecord, from: usize) -> &[u8] {
    if let Some(uncut) = record
        .source
        .as_deref()
        .and_then(|source| source.uncut.as_deref())
    {
        return uncut.get(from..).unwrap_or_default();
    }
    from.checked_sub(record.placement().offset)
        .and_then(|at| record.sequence.get(at..))
        .unwrap_or_default()
}

/// The whole letters of the record `record` as the shared reader holds them, lower case where the
/// reader's masks lie (`FastaRecord::archive_letters`, which a record cut to its interval keeps
/// so; BLASTX's reader keeps every other record's letters in upper case, its masks apart).
fn whole_letters(record: &FastaRecord) -> Cow<'_, [u8]> {
    let kept_whole = record
        .source
        .as_deref()
        .is_some_and(|source| source.uncut.is_some());
    if kept_whole || record.lowercase_masks.is_empty() {
        return Cow::Borrowed(record.archive_letters());
    }
    let mut letters = record.sequence.clone();
    for &(left, right) in &record.lowercase_masks {
        letters[left as usize..=right as usize].make_ascii_lowercase();
    }
    Cow::Owned(letters)
}

/// The letters of the earlier record `first` within `around` of the interval of `view` on each side
/// (`FastaRecord::keep_around`, `empty_rows::query_letters_around`): the Bioseq that NCBI's
/// Seq-loc mapper reads for the query's id is `first`'s. `first` holds them: read whole, or cut to
/// an interval of the same start that ends at or after the view's, with its own letters around it.
fn set_up_around(view: &mut FastaRecord, first: &FastaRecord, around: usize) {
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
    /// `later` of later batches read (`RepeatQuery::first_input`), or each of them (`every`);
    /// nothing where there is none.
    fn keep(
        &self,
        queries: &[FastaRecord],
        input_before: usize,
        later: &[(usize, RepeatQuery)],
        every: bool,
    ) {
        if later.is_empty() && !every {
            return;
        }
        let mut records = self.records.borrow_mut();
        let mut keep = |input: usize| {
            if let (std::collections::btree_map::Entry::Vacant(entry), Some(record)) = (
                records.entry(input),
                earlier_in_batch(queries, input_before, input),
            ) {
                let mut record = record.clone();
                record.skipped = None;
                entry.insert(record);
            }
        };
        if every {
            (input_before..input_before + scope_records(queries).len()).for_each(&mut keep);
        } else {
            later
                .iter()
                .for_each(|(_, repeat)| keep(repeat.first_input));
        }
    }

    /// Holds the earlier record of each repeat `repeats` of the batch `queries` (whose input
    /// records start at `input_before`): a record of the batch, a kept one (`keep`), or one read
    /// again (`earlier`, then kept); else LOSAT's error where the file read again no longer holds
    /// it.
    fn hold_earlier(
        &self,
        queries: &[FastaRecord],
        input_before: usize,
        repeats: &[(usize, RepeatQuery)],
        program: &str,
    ) -> Result<()> {
        let mut missing: Vec<usize> = {
            let records = self.records.borrow();
            repeats
                .iter()
                .map(|(_, repeat)| repeat.first_input)
                .filter(|&input| {
                    earlier_in_batch(queries, input_before, input).is_none()
                        && !records.contains_key(&input)
                })
                .collect()
        };
        if missing.is_empty() {
            return Ok(());
        }
        missing.sort_unstable();
        missing.dedup();
        let read = match self.earlier {
            Some(earlier) => earlier(&missing)?,
            None => Vec::new(),
        };
        if read.len() < missing.len() {
            anyhow::bail!(
                "a query record under -parse_deflines repeats the Seq-id of an earlier record, \
                 whose title and letters NCBI BLAST+ reads for it; LOSAT's {program} read the \
                 query file again for that record, which no longer holds it (the file changed \
                 during the search)"
            );
        }
        self.records.borrow_mut().extend(read);
        Ok(())
    }
}

/// The batch's input record `input` (`input::scope_records`, the batch's from `input_before`),
/// where the batch holds it: a record that `-query_loc` skips keeps no letters
/// (`input::SkippedRecord`).
fn earlier_in_batch(
    queries: &[FastaRecord],
    input_before: usize,
    input: usize,
) -> Option<&FastaRecord> {
    let at = input.checked_sub(input_before)?;
    let place = scope_records(queries).get(at)?.2?;
    Some(&queries[place])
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
/// The input records `inputs` (ascending; `RepeatQuery::first_input`: the records of the query
/// input in the order read, those that `-query_loc` skips among them) of the command line's query
/// file `args.query`, read again from its start, whole, as the read before the search reads it
/// (`QueryStreamSettings::stream_before_search` of `settings`, in batches of `batch_size`
/// letters, keeping each defline line where the search keeps them, `keep_defline`): earlier
/// records that the batches no longer hold, which a repeat reads (`BatchTake::deliver_views`),
/// where the input can be read again (`query_read_again`).
pub(super) fn reread_query_records(
    args: &BlastxArgs,
    settings: &QueryStreamSettings,
    batch_size: usize,
    keep_defline: bool,
    inputs: &[usize],
) -> Result<Vec<(usize, FastaRecord)>> {
    let Ok(file) =
        crate::blastinput::input_files::open_input(&args.query, "query", settings.program.upper)
    else {
        return Ok(Vec::new());
    };
    let mut stream = settings.stream_before_search(file, keep_defline);
    let (mut read, mut records) = (0usize, Vec::with_capacity(inputs.len()));
    // No range: every record is read whole. The read ends at the last record asked, with an error
    // of its own that is dropped.
    let _ = stream.read_batches(
        args.lcase_masking,
        batch_size.max(1),
        None,
        &mut |batch| {
            for (at, record) in batch.iter().enumerate() {
                if inputs.binary_search(&(read + at)).is_ok() {
                    records.push((read + at, record.clone()));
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
