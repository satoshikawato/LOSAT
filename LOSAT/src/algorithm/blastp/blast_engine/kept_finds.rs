//! The search of a run whose reports may tell how NCBI reads a later batch's query
//! (`query_batch::KeptFind`: outfmt 5 of a database search under `-parse_deflines`), before any
//! report is written: which finds they tell, and the run's hits as its batches are then read
//! ([`Settling::settle`], [`SettledRun`]).
//!
//! NCBI searches and reports one batch after the other, so such a batch is searched once, as the
//! reports before it have it. LOSAT searches all batches together: here those that the run reads
//! without a find, and with them every batch that the finds which the reports may tell
//! (`QueryScopes::finds_to_expect`) give other letters. The checks of the reports
//! (`resolve_seen_queries`) then walk the batches as read, each with the hits of the searched batch
//! of its letters, until they tell the finds that the batches were read with. A walk reads one more
//! batch as NCBI does than the walk before it at least, unless LOSAT refuses the run: the finds that
//! the reports tell before a refusal may be those of a walk before it, whose reading then leads to
//! the refusal again. Such a run ends in it ([`Walks`]). A batch is the unit, as the redo and the
//! query split read all of a batch's queries.
//!
//! So a run is searched once, whatever its number of such queries, but where a batch is read in a
//! way that nothing told before the walk (some of its queries by a find, others not; one of three
//! or more records of one accession), or where a batch's search fails: then the batches that were
//! not searched as read are searched together with the others, once more.
//!
//! No NCBI counterpart.

use rustc_hash::FxHashMap;

use super::{
    call_setup, database, looks_record_up, resolve_seen_queries, search_call, seq_range,
    set_call_searched, x_lookup_ahead, BlastpHitList, BlastpRanges, BlastpReport, BlastpReports,
    BlastpSubjectSource, FastaRecord, ReportOutputs, ResolvedBlastpArgs, Result, RunQueries,
    RunReader, RunRecords, SearchedCall, SubjectSet,
};
use crate::api::local_blast::{FormatOutput, FormatRefusal, OutputSink};
use crate::blastinput::query_batch::{KeptFind, RecordFind};
use crate::utils::threading::SearchPool;

/// What [`Settling::settle`] found of a run.
pub(super) struct SettledRun {
    /// The finds by which NCBI reads the run's batches; where a batch's search fails, those of the
    /// batches before it, whose failure the run's own search meets again.
    pub(super) finds: Vec<KeptFind>,
    /// The search of the run read by them, for its report call (`BlastpReports::searched`);
    /// `None`: the call searches the run itself.
    pub(super) searched: Option<SearchedCall<'static>>,
}

/// What each reading and search of the run takes.
pub(super) struct Settling<'r> {
    pub(super) args: &'r ResolvedBlastpArgs,
    pub(super) subjects: &'r SubjectSet<'r>,
    pub(super) database: &'r database::BlastpDatabase,
    pub(super) subject_label: &'r str,
}

/// The batches searched together ([`Settling::search`]).
struct Together {
    records: Vec<FastaRecord>,
    /// The letters that each record counts, so that the call's batches are these.
    lengths: Vec<usize>,
    /// Of each batch, its first record and the searched query of the run that its batch starts at.
    starts: Vec<(usize, usize)>,
    /// The first record of the batch of these letters (`batch_letters`).
    by_batch: FxHashMap<Vec<u8>, usize>,
    /// The first record of these letters.
    by_query: FxHashMap<Vec<u8>, usize>,
}

/// The walks of a run's reports so far: the finds that each read the batches with, and the last
/// refusal that ended one.
#[derive(Default)]
struct Walks {
    read_with: Vec<Vec<KeptFind>>,
    refusal: Option<anyhow::Error>,
}

impl Walks {
    /// The finds to read the batches with after a walk of them as read with `finds`, which told the
    /// others `told` up to LOSAT's refusal `refused`, if any: `told`. Where a walk before it read
    /// them so, the walks would go on for ever, as only a refusal keeps one from reading more of the
    /// batches as NCBI does than those before it: `Err`, that refusal.
    fn next(
        &mut self,
        finds: Vec<KeptFind>,
        (told, refused): (Vec<KeptFind>, Option<anyhow::Error>),
    ) -> Result<Vec<KeptFind>> {
        self.read_with.push(finds);
        self.refusal = refused.or(self.refusal.take());
        if self.read_with.contains(&told) {
            return Err((self.refusal.take()).unwrap_or_else(|| {
                anyhow::anyhow!("LOSAT internal error: the reports of a run tell no reading of it")
            }));
        }
        Ok(told)
    }
}

/// `refusal` as the error of every format of `outputs` that has not failed alone, as in its run
/// alone: `Err` where it fails the call or no format is left.
#[cold]
fn refuse_formats(outputs: &mut ReportOutputs<'_>, refusal: anyhow::Error) -> Result<()> {
    let mut refusal = crate::report::query_bioseq::SharedRefusal::of(refusal);
    for format in &mut outputs.formats {
        if !format.refusal.refused() {
            format.refusal.check(Err(refusal.own()))?;
        }
    }
    outputs.end_if_all_failed()
}

/// The letters of the queries of a batch, in order.
fn batch_letters(queries: &[FastaRecord]) -> Vec<u8> {
    let mut letters = Vec::with_capacity(queries.iter().map(|query| query.seq().len() + 1).sum());
    for query in queries {
        letters.extend_from_slice(query.seq());
        letters.push(0);
    }
    letters
}

impl Together {
    /// The batches of `base` that start before `limit`, and those of `ahead` that start after
    /// `sure` (up to which `base` is read as NCBI reads it) with other letters; `batch_size`: the
    /// call's.
    fn of(
        (base, ahead): (&RunQueries<'_>, &RunQueries<'_>),
        (sure, limit): (usize, usize),
        batch_size: u32,
    ) -> Self {
        let mut together = Self {
            records: Vec::new(),
            lengths: Vec::new(),
            starts: Vec::new(),
            by_batch: FxHashMap::default(),
            by_query: FxHashMap::default(),
        };
        for span in base
            .batches
            .searched_spans()
            .filter(|span| span.start < limit)
        {
            together.add(base, span, batch_size);
        }
        for span in ahead.batches.searched_spans() {
            let letters = batch_letters(&ahead.searched()[span.clone()]);
            if (sure + 1..limit).contains(&span.start) && !together.by_batch.contains_key(&letters)
            {
                together.add(ahead, span, batch_size);
            }
        }
        together
    }

    fn add(&mut self, run: &RunQueries<'_>, span: std::ops::Range<usize>, batch_size: u32) {
        let first = self.records.len();
        self.starts.push((first, span.start));
        let queries = &run.searched()[span];
        (self.by_batch.entry(batch_letters(queries))).or_insert(first);
        for (place, query) in queries.iter().enumerate() {
            if !self.by_query.contains_key(query.seq()) {
                self.by_query.insert(query.seq().to_vec(), first + place);
            }
            let ends = place + 1 == queries.len();
            self.lengths
                .push(if ends { batch_size as usize } else { 0 });
            self.records.push(query.clone());
        }
    }

    /// The run's batch of the record `record`, by its first searched query.
    fn run_start(&self, record: usize) -> usize {
        let after = self.starts.partition_point(|&(first, _)| first <= record);
        self.starts[after.saturating_sub(1)].1
    }

    /// Of each searched query of `run` before `limit`, the record searched for it: that of its
    /// place in the batch of its batch's letters, else (`None` where there is none) one of its own
    /// letters, whose hits tell as well as any before the batch is searched. And the first query
    /// of the first batch that was not searched, or the end.
    fn homes(&self, run: &RunQueries<'_>, limit: usize) -> (Vec<Option<usize>>, usize) {
        let mut homes = Vec::new();
        let mut unsearched = None;
        for span in run
            .batches
            .searched_spans()
            .filter(|span| span.start < limit)
        {
            let start = span.start;
            let queries = &run.searched()[span];
            match self.by_batch.get(&batch_letters(queries)) {
                Some(&first) => homes.extend((first..first + queries.len()).map(Some)),
                None => {
                    unsearched.get_or_insert(start);
                    homes.extend(
                        (queries.iter()).map(|query| self.by_query.get(query.seq()).copied()),
                    );
                }
            }
        }
        let end = unsearched.unwrap_or(homes.len());
        (homes, end)
    }
}

/// The hit lists of the queries whose records are `homes`, of the records' lists `lists`: the first
/// query of a record takes its list, a later one a copy. And by record, the query that took it.
fn lent_lists(
    lists: &mut [Option<BlastpHitList>],
    homes: &[Option<usize>],
) -> (Vec<Option<BlastpHitList>>, Vec<Option<usize>>) {
    let mut takers = vec![None; lists.len()];
    let mut lent: Vec<Option<BlastpHitList>> = Vec::with_capacity(homes.len());
    for (query, home) in homes.iter().enumerate() {
        let list = home.and_then(|home| match takers[home] {
            Some(taker) => {
                let taken: &Option<BlastpHitList> = &lent[taker];
                taken.clone()
            }
            None => {
                takers[home] = Some(query);
                lists[home].take()
            }
        });
        lent.push(list);
    }
    (lent, takers)
}

impl Settling<'_> {
    /// Settles the run read without a find as `base` (`reader`), whose reports may tell the finds
    /// `expected`, for the formats of `outputs`, to which nothing is written.
    pub(super) fn settle<'q>(
        &self,
        reader: &mut RunReader<'q>,
        base: RunQueries<'q>,
        expected: &[KeptFind],
        outputs: &mut ReportOutputs<'_>,
        pool: &SearchPool<'_>,
    ) -> Result<SettledRun> {
        reader.finds_ahead = true;
        let settled = self.settle_read(reader, base, expected, outputs, pool);
        reader.finds_ahead = false;
        // The run's own reads write the texts of its reads.
        self.database.restart_taxonomy();
        settled
    }

    fn settle_read<'q>(
        &self,
        reader: &mut RunReader<'q>,
        mut base: RunQueries<'q>,
        expected: &[KeptFind],
        outputs: &mut ReportOutputs<'_>,
        pool: &SearchPool<'_>,
    ) -> Result<SettledRun> {
        let batch_size = self.args.query_batch_size()?;
        let ahead = self.read(reader, expected, outputs);
        // The finds that `base` is read with. The batches up to that of the searched query `sure`
        // are read in it as NCBI reads them; those from `limit` on wait, as one of them fails.
        let mut finds: Vec<KeptFind> = Vec::new();
        let mut sure = 0;
        let mut limit = usize::MAX;
        let mut walks = Walks::default();
        loop {
            let together = Together::of((&base, &ahead), (sure, limit), batch_size);
            let mut call = match self.search(&together, outputs, pool) {
                Ok(call) => call,
                Err(error) => {
                    let failed = error
                        .downcast_ref::<crate::blastinput::app::ErrorAfterBatchReports>()
                        .and_then(|failure| failure.query)
                        .map(|query| together.run_start(query));
                    match failed {
                        Some(start) if start > sure => {
                            limit = start;
                            continue;
                        }
                        // The run's own search fails so.
                        _ => {
                            return Ok(SettledRun {
                                finds,
                                searched: None,
                            })
                        }
                    }
                }
            };
            let (homes, end) = loop {
                let (homes, end) = together.homes(&base, limit);
                let (told, refused) = self.told(&mut call, &homes, &base, outputs);
                let scopes = base.batches.query_scopes.as_ref();
                if scopes.is_none_or(|scopes| scopes.reads_by(&told)) {
                    break (homes, end);
                }
                finds = match walks.next(std::mem::take(&mut finds), (told, refused)) {
                    Ok(told) => told,
                    Err(refusal) => {
                        refuse_formats(outputs, refusal)?;
                        // No format is left to report.
                        return Ok(SettledRun {
                            finds: Vec::new(),
                            searched: None,
                        });
                    }
                };
                base = self.read(reader, &finds, outputs);
            };
            if end == base.batches.searched_done {
                // PHI-BLAST's and RPS-BLAST's calls hold more of each query, and the warning of a
                // header's UTF8String is of the query that read it first: those runs are searched
                // once more.
                let held = call.phi_call.is_none()
                    && self.args.rps_search.is_none()
                    && call.utf8.read().is_none()
                    && !self.database.utf8_seen();
                let searched = held.then(|| call.of_queries(&homes, base.searched()));
                return Ok(SettledRun { finds, searched });
            }
            // The batch at `end` is read as NCBI reads it now: searched so, or with the batches
            // from the failed one on.
            sure = end;
            limit = usize::MAX;
        }
    }

    /// The run read with the finds `finds`.
    fn read<'q>(
        &self,
        reader: &mut RunReader<'q>,
        finds: &[KeptFind],
        outputs: &mut ReportOutputs<'_>,
    ) -> RunQueries<'q> {
        let mut args = self.args.clone();
        reader.read(
            &mut args,
            (self.subjects, Some(self.database)),
            outputs,
            finds,
        )
    }

    /// The search of `together` for the formats of `outputs`, without a report.
    fn search(
        &self,
        together: &Together,
        outputs: &ReportOutputs<'_>,
        pool: &SearchPool<'_>,
    ) -> Result<SearchedCall<'static>> {
        let source = BlastpSubjectSource::Database(self.database);
        let search = (self.args, self.subjects, source, self.subject_label);
        search_together(search, together, &CallFormats::of(outputs), pool)
    }

    /// The finds that the reports of `run` tell of the batches of the queries `homes`, whose hits
    /// are those of their records in `call`, up to the first that LOSAT refuses, and that refusal.
    fn told(
        &self,
        call: &mut SearchedCall<'_>,
        homes: &[Option<usize>],
        run: &RunQueries<'_>,
        outputs: &ReportOutputs<'_>,
    ) -> (Vec<KeptFind>, Option<anyhow::Error>) {
        let (Some(listed), Some(held)) = (call.listed_subjects.as_ref(), call.titles.take()) else {
            return (Vec::new(), None);
        };
        let queries = &run.searched()[..homes.len()];
        let input = run.input.first_queries(queries.len(), queries.len());
        let query_batches: Vec<seq_range::RangedBatch> = (run.batches.searched_spans())
            .filter(|span| span.start < queries.len())
            .map(|span| seq_range::RangedBatch {
                input: span.clone(),
                searched: span,
            })
            .collect();
        let ranges = BlastpRanges::searched(queries, &input, &self.subjects.placements, 0);
        let archive_queries = RunRecords::archive_queries(self.args.app, queries, &run.batches);
        let records = RunRecords::of_run(&[], archive_queries, outputs);
        let reports = BlastpReports {
            last_call: true,
            query_scopes: (run.batches.query_scopes.as_ref()).map(|scopes| scopes.numbered_from(0)),
            run_batches: Some(&run.batches),
            record_hits: Some(&records),
            ..BlastpReports::prelim_only(true)
        };
        let batch_scopes = super::report_prep::BatchScopes {
            args: self.args,
            reports: &reports,
            ranges: &ranges,
            query_batches: &query_batches,
            xml: true,
        };
        let limit =
            reports.prefetch_limit(crate::algorithm::common::database::prefetch_seqs_limit());
        let mut titles = held.listed(listed, self.database);
        let seen = titles.seen_state();
        let (mut hit_lists, takers) = lent_lists(&mut call.hit_lists, homes);
        // A refusal is the run's own check's, which meets it again where the batches as they are
        // then read still have it, or ends the walks (`Walks`): none of a walk marks the call
        // (`FormatRefusal::of_walk`).
        let mut refusals: Vec<FormatRefusal> = (outputs.formats.iter())
            .map(|format| format.refusal.of_walk())
            .collect();
        let checked = resolve_seen_queries(
            (Some(&mut titles), Some(self.database)),
            &hit_lists,
            queries,
            self.args,
            (&call.requested_formats, &mut refusals[..]),
            (batch_scopes, limit),
            self.database.loads_write_texts(),
        );
        titles.restore_seen(seen);
        call.titles = Some(titles.held());
        for (home, taker) in takers.into_iter().enumerate() {
            if let Some(taker) = taker {
                call.hit_lists[home] = hit_lists[taker].take();
            }
        }
        (records.take_finds_kept(), checked.err())
    }
}

/// What a search of a run's batches without a report takes: the call's arguments, its subjects with
/// their source and label.
type SearchOf<'r> = (
    &'r ResolvedBlastpArgs,
    &'r SubjectSet<'r>,
    BlastpSubjectSource<'r>,
    &'r str,
);

/// The `-outfmt` values of a call, which a search of its batches without a report takes, apart from
/// the call's outputs, which the threads of a pool do not share.
pub(super) struct CallFormats<'f> {
    outfmts: Vec<&'f [u8]>,
    other_outfmts: &'f [&'f str],
}

impl<'f> CallFormats<'f> {
    pub(super) fn of(outputs: &ReportOutputs<'f>) -> Self {
        Self {
            outfmts: outputs.formats.iter().map(|format| format.outfmt).collect(),
            other_outfmts: outputs.other_outfmts,
        }
    }
}

/// The search `search` of the batches `together` for the formats `formats`, without a report.
fn search_together(
    (args, subjects, source, subject_label): SearchOf<'_>,
    together: &Together,
    formats: &CallFormats<'_>,
    pool: &SearchPool<'_>,
) -> Result<SearchedCall<'static>> {
    let records = together.records.as_slice();
    let input = seq_range::QueryInput {
        input_lengths: together.lengths.clone(),
        ..seq_range::QueryInput::whole(records)
    };
    let ranges = BlastpRanges::searched(records, &input, &subjects.placements, 0);
    let reports = BlastpReports {
        x_plan_blocks: true,
        ..BlastpReports::prelim_only(true)
    };
    let mut unread: Vec<std::io::Sink> = Vec::new();
    unread.resize_with(formats.outfmts.len(), std::io::sink);
    let mut unread_posts = std::io::sink();
    let mut silent = ReportOutputs {
        formats: (formats.outfmts.iter().zip(&mut unread))
            .map(|(&outfmt, sink)| FormatOutput {
                outfmt,
                sink: OutputSink::Writer(sink),
                refusal: FormatRefusal::default(),
            })
            .collect(),
        diagnostics: &mut unread_posts,
        later_warnings: None,
        hits: None,
        observer: None,
        other_outfmts: formats.other_outfmts,
        html_posts: None,
    };
    let call = search_call(
        args.clone(),
        records,
        source,
        subject_label,
        &mut silent,
        pool,
        None,
        &ranges,
        &reports,
        x_lookup_ahead::XAheadBlock::none(),
    )?;
    call.map(SearchedCall::detached)
        .ok_or_else(|| anyhow::anyhow!("LOSAT internal error: a search gave no hit lists"))
}

/// Of the finds `expected` of `-subject` records by which NCBI may read a later batch's query
/// (`QueryScopes::record_finds_to_expect`), those that a report before that query's batch tells: the
/// first that shows the record (in outfmt 8, 9 and 12 the first PSSM that takes it,
/// `looks_record_up`), where the scope holds the query found by then (that query's batch is not after
/// it). The BLAST archive looks every record up at the run's first batch: a query of a later one is
/// found for none. The run `run`, read without a find, is searched for it once, without a report
/// (the queries before the later query's batch are the same in either reading). NCBI reads the later
/// query of another as itself.
pub(super) fn told_record_finds(
    (args, subjects, source, subject_label): SearchOf<'_>,
    run: &RunQueries<'_>,
    expected: &[RecordFind],
    formats: &CallFormats<'_>,
    pool: &SearchPool<'_>,
) -> Result<SettledRun> {
    let spans = || run.batches.searched_spans();
    // The searched queries of the batches from that of the query found to the later query's: none
    // where one batch holds both, and in a run that searches no batch of the query found.
    let between = |find: &RecordFind| {
        let start_of = |query: usize| {
            spans()
                .find(|span| span.contains(&query))
                .map(|span| span.start)
        };
        let end = start_of(find.later).unwrap_or(usize::MAX);
        start_of(find.find.query).unwrap_or(end)..end
    };
    let settled = |tells: &dyn Fn(std::ops::Range<usize>, u32) -> bool| SettledRun {
        finds: (expected.iter())
            .filter(|find| {
                let between = between(find);
                !between.is_empty() && tells(between, find.record)
            })
            .map(|find| find.find.clone())
            .collect(),
        searched: None,
    };
    let together = Together::of((run, run), (0, usize::MAX), args.query_batch_size()?);
    let search = (args, subjects, source, subject_label);
    let Ok(call) = search_together(search, &together, formats, pool) else {
        // The run's own search fails so, or its check refuses a find that no report tells.
        return Ok(settled(&|_, _| true));
    };
    let writers = BlastpReport::found_writers_of(args, &call.requested_formats, None, true);
    // The first query whose report shows the record.
    let first_shown = |record: u32| {
        call.hit_lists.iter().position(|list| {
            list.as_ref().is_some_and(|list| {
                let count = list.hsplist_count.min(list.hsplist_array.len());
                (list.hsplist_array[..count].iter()).any(|hits| {
                    hits.oid == record && looks_record_up(&writers, args.inclusion_ethresh, hits)
                })
            })
        })
    };
    let archive = (writers.writers.iter()).any(|writer| {
        matches!(
            writer,
            crate::report::query_bioseq::FoundWriter::SubjectArchive
        )
    });
    let first = spans().next().map(|span| span.start);
    Ok(settled(&|between, record| {
        (!archive || Some(between.start) == first)
            && first_shown(record).is_some_and(|query| between.contains(&query))
    }))
}

impl SearchedCall<'_> {
    /// The call without its borrows (no RPS-BLAST units).
    fn detached(self) -> SearchedCall<'static> {
        SearchedCall {
            args: self.args,
            requested_formats: self.requested_formats,
            query_ids: self.query_ids,
            query_titles: self.query_titles,
            query_lengths: self.query_lengths,
            query_frames: std::borrow::Cow::Owned(self.query_frames.into_owned()),
            subject_set: std::borrow::Cow::Owned(self.subject_set.into_owned()),
            x_meta: None,
            subject_titles: std::borrow::Cow::Owned(self.subject_titles.into_owned()),
            gapped_params: self.gapped_params,
            gapped_gumbel: self.gapped_gumbel,
            contexts: self.contexts,
            query_batches: self.query_batches,
            query_valid: self.query_valid,
            query_batch_skipped: self.query_batch_skipped,
            total_db_len: self.total_db_len,
            rps_units: None,
            search_spaces: self.search_spaces,
            exact_search_spaces: self.exact_search_spaces,
            rps_gapped_k: self.rps_gapped_k,
            rps_multi_volume: self.rps_multi_volume,
            rps_unlisted: self.rps_unlisted,
            phi_call: self.phi_call,
            hit_lists: self.hit_lists,
            listed_subjects: self.listed_subjects,
            titles: self.titles,
            utf8: self.utf8,
            timing: self.timing,
            timing_enabled: self.timing_enabled,
            kappa_range_counters_enabled: self.kappa_range_counters_enabled,
            t_total: self.t_total,
            t_search: self.t_search,
            final_traceback_start: self.final_traceback_start,
        }
    }
}

impl SearchedCall<'static> {
    /// The call of the queries `queries`, each with what the search made of its record in `homes`
    /// (every query has one; no PHI-BLAST or RPS-BLAST search).
    fn of_queries(mut self, homes: &[Option<usize>], queries: &[FastaRecord]) -> Self {
        let homes_of = |query: usize| homes[query].expect("each batch was searched");
        let (mut hit_lists, _) = lent_lists(&mut self.hit_lists, homes);
        for (query, list) in hit_lists.iter_mut().enumerate() {
            if let Some(list) = list {
                let length = queries[query].seq().len();
                super::super::query_split::rebase_hit_list(list, query as u32, 0, length);
            }
        }
        self.hit_lists = hit_lists;
        let picked = 0..homes.len();
        // A protein query has one context, its index; its place in the concatenated queries is the
        // letters and the sentinels before it.
        let mut base = 0;
        let contexts = (picked.clone()).map(|query| {
            let mut context = self.contexts[homes_of(query)].clone();
            context.q_idx = query as u32;
            context.frame_base = base;
            base += context.aa_len as i32 + 1;
            context
        });
        self.contexts = contexts.collect();
        let frames = (picked.clone()).map(|query| self.query_frames[homes_of(query)].clone());
        self.query_frames = std::borrow::Cow::Owned(frames.collect());
        self.query_valid = (picked.clone())
            .map(|query| self.query_valid[homes_of(query)])
            .collect();
        self.search_spaces = (picked.clone())
            .map(|query| self.search_spaces[homes_of(query)])
            .collect();
        self.exact_search_spaces = picked
            .map(|query| self.exact_search_spaces[homes_of(query)])
            .collect();
        self
    }

    /// The search of a report call ([`SettledRun::searched`]) as `search_call` gives it: with the
    /// call's `args`, the names of its queries `query_records`, its batches (`ranges`), the space
    /// of its search strategy requests (`reports`) and its reads of the definition lines.
    #[cold]
    #[inline(never)]
    pub(super) fn of_call(
        mut self,
        args: ResolvedBlastpArgs,
        query_records: &[FastaRecord],
        database: Option<&database::BlastpDatabase>,
        ranges: &BlastpRanges<'_>,
        reports: &BlastpReports<'_>,
    ) -> Result<Self> {
        let call_setup::BlastpQueryMeta {
            query_ids,
            query_titles,
            query_lengths,
        } = call_setup::query_meta(query_records);
        self.query_ids = query_ids;
        self.query_titles = query_titles;
        self.query_lengths = query_lengths;
        self.query_batches = call_setup::call_batches(ranges, args.query_batch_size()?);
        self.query_batch_skipped =
            call_setup::batches_skipped(&self.query_batches, &self.query_valid);
        if let Some(call) = reports.call_requests {
            set_call_searched(
                call,
                &args,
                (None, None),
                &self.contexts,
                &self.gapped_params,
                (&self.query_valid, &self.query_batch_skipped),
                (&self.exact_search_spaces, &self.search_spaces),
            )?;
        }
        let reads = database::CallTitles::new(database, &self.query_batches);
        let titles = reads
            .titles(
                self.listed_subjects.as_ref(),
                &self.hit_lists,
                database::x_bp_listed_lean(),
            )?
            .map(database::ListedTitles::held);
        let utf8 = reads.into_held();
        self.titles = titles;
        self.utf8 = utf8;
        self.args = args;
        Ok(self)
    }
}

#[cfg(test)]
#[path = "kept_finds_tests.rs"]
mod tests;
