//! The texts of the reads that a later format of a call makes in its run alone, a process of its
//! own in NCBI, where it reads the subjects otherwise than the call's first format.

use super::*;
use crate::algorithm::common::database::{RowLookups, XmlCuts};
use crate::algorithm::common::format_runs::AloneReads;
use crate::report::db_subject::{FormatAnswers, HitLoads};
use crate::report::diag_log::Posts;
use crate::report::query_bioseq::HeldRefusals;
use crate::report::tabular::SubjectFetch;

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753 (cited at
// `shared::FormatBatches`)
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:773-785
/// What decides which texts the reads of a format write in its run alone: two formats with the
/// same values write the same.
#[derive(Clone, Copy, PartialEq, Eq)]
struct FormatReads {
    alone: AloneReads,
    /// The rows that read their subject where the batch's prefetch is off.
    rows: SubjectFetch,
    /// Whether the report is outfmt 0 to 4, which then reads only the subjects that it shows.
    pairwise: bool,
}

/// Whether a format has a run of its own in the call.
enum OwnReads {
    /// Its batches prefetch by the other answer of `s_PreFetchSeqs`.
    Batches,
    /// Its batches are the first format's, its texts its own: without a text to make, it has none.
    Texts,
}

impl ReportPrep<'_, '_> {
    /// Which rows of the format of position `format` look their subject's taxid up themselves.
    pub(super) fn row_lookups(&self, format: usize) -> RowLookups {
        RowLookups::of_first_format(
            self.report_at(format),
            matches!(
                self.format_plans.get(format),
                Some(BlastpReport::CustomTabular(spec)) if spec.looks_up_every_taxid()
            ),
        )
    }

    fn format_reads(&self, format: usize, rows: SubjectFetch) -> FormatReads {
        let after_prefetch = self.args.archive_after_prefetch();
        FormatReads {
            alone: AloneReads {
                batches: (self.format_plans.get(format)).map_or(self.prefetch_format, |plan| {
                    plan.prefetch_format(after_prefetch)
                }),
                copies: self.copy_reads(format),
            },
            rows,
            pairwise: self.pairwise_reading_of(self.report_at(format)).is_some(),
        }
    }

    /// Whether the later format of position `format` has a run of its own: where its batches
    /// prefetch by the other answer (`by_other`), and in blastp and rpsblast, which write every
    /// hit with its own record, where its run alone reads otherwise than the first format's or
    /// the rows of one of the two open the taxonomy database themselves, before or without a load.
    fn own_reads(
        &self,
        format: usize,
        by_other: bool,
        rows_at: &dyn Fn(usize) -> SubjectFetch,
    ) -> Option<OwnReads> {
        if format == 0 {
            return None;
        }
        if by_other {
            return Some(OwnReads::Batches);
        }
        if !self.args.shows_own_records() {
            return None;
        }
        let (first, own) = (
            self.format_reads(0, rows_at(0)),
            self.format_reads(format, rows_at(format)),
        );
        let alike = own.alone.alike(first.alone, self.batch_prefetch.limit())
            && (own.rows, own.pairwise) == (first.rows, first.pairwise);
        let opens = [0, format].map(|format| self.row_lookups(format) != RowLookups::None);
        (!alike || opens.contains(&true)).then_some(OwnReads::Texts)
    }

    /// Whether a load of the call's batches can write a text: the taxonomy database's, NCBI's
    /// warning of a UTF8String header or of a failed prefetch, or rpsblast's lines of the alias
    /// files' id lists.
    fn loads_write_texts(&self) -> bool {
        self.database.is_some_and(|database| {
            database.taxdb_writes()
                || database.seqdb().scope_utf8_seen()
                || self.batch_prefetch.fails_somewhere()
                || (self.scope_is_rps() && database.scope_writes())
        })
    }

    /// Whether the run is rpsblast's, whose scope builds the OID list at its first read
    /// (`batch_scope_posts`).
    fn scope_is_rps(&self) -> bool {
        self.args.domain_formatter.is_none()
            && (self.database).is_some_and(|database| database.rps_units().is_some())
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:727-753
    /// Whether the scope of an RPS search reads a subject of the batch of the queries `span` for
    /// a format (its prefetch `format`, rows `rows` and cut reports `cuts`): its prefetch, or
    /// where that is off a row of the reports NCBI writes (none of an outfmt 5 report that NCBI's
    /// XML stream cut before its hits).
    pub(super) fn rps_scope_reads(
        &self,
        (format, rows, cuts): (
            crate::algorithm::common::database::PrefetchFormat,
            SubjectFetch,
            XmlCuts<'_>,
        ),
        span: Range<usize>,
        seq_aligns: usize,
    ) -> bool {
        use crate::algorithm::common::database as shared;
        let loads = shared::batch_loads_at(self.batch_prefetch.limit(), format, seq_aligns, rows);
        shared::rps_scope_reads(seq_aligns, loads, |rows| {
            loads.report_spans(cuts, span).any(|span| {
                self.hit_lists.get(span.clone()).is_some_and(|hits| {
                    database::ListedTitles::fetched_ranks(
                        (hits, span.start),
                        rows,
                        self.engine_counts,
                    )
                    .next()
                    .is_some()
                })
            })
        })
    }

    /// The open of the taxonomy database by the rows of the reports of the batch `span`, after
    /// its prefetch (`ListedTitles::open_for_rows`). A row whose subject's load throws looks
    /// nothing up, nor one of a subject that the batch's scope finds as a query
    /// (`HitLoads::loaded_in`); of the copies of one record that make a hit, the one that the
    /// prefetch loads does (`copies`, `ReportPrep::prefetched_copies`).
    pub(super) fn open_for_batch_rows(
        &self,
        lookups: RowLookups,
        (span, copies): (Range<usize>, Option<&BTreeSet<usize>>),
        walk: &HitLoads,
        domain: &[(usize, crate::report::shown_bioseq::ShownBioseq)],
    ) -> Result<()> {
        let (Some(titles), Some(database)) = (self.listed_titles.as_ref(), self.database) else {
            return Ok(());
        };
        titles.open_for_rows(
            database,
            lookups,
            database::ListedTitles::reported_ranks(&self.hit_lists[span.clone()])
                .filter(|&rank| walk.loaded_in(span.clone(), rank))
                .filter(|rank| copies.is_none_or(|copies| copies.contains(rank))),
            domain,
        )
    }
}

/// How the call's models read for a format, as `prefetch_reported_subjects` makes them.
pub(super) struct ReadModels<'r> {
    pub(super) report_reads: &'r ReportReads<'r>,
    /// The rows of a format that read the subjects one by one.
    pub(super) rows_at: &'r dyn Fn(usize) -> SubjectFetch,
    pub(super) cuts_at: &'r dyn Fn(usize) -> XmlCuts<'r>,
    /// The Seq-aligns of a batch.
    pub(super) batch_seq_aligns: &'r dyn Fn(Range<usize>) -> usize,
    /// `db_subject::unchanged_by_load_throws_outfmts` of the call's formats.
    pub(super) unchanged: bool,
    /// Whether the call's held reports make the loads (`ReportedPrefetch::held_reads`).
    pub(super) held_reads: bool,
}

/// A later format that reads the subjects in a run of its own.
struct OwnRun<'r> {
    /// Its position, rows and throw answer's answer to a load that throws.
    reads_as: ReadsAs,
    /// Whether its batches prefetch by the other answer.
    by_other: bool,
    /// The walk of its throw answer.
    walk: &'r HitLoads,
    /// The first query of its batch whose prefetch stops, where its formats fail alone
    /// (`other_stop_error`).
    end: usize,
    /// The PSSM's reads that another sequence holds in that run (`ListedTitles::pssm_held`).
    held: Option<&'r database::PssmHeld>,
    domain: &'r [(usize, crate::report::shown_bioseq::ShownBioseq)],
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:773-785
/// The posts of the run alone of the format of `run`, by query, in that run's state
/// (`TaxdbRun::as_answer_run`): of each batch its prefetch's, or where that is off or fails at a
/// subject whose lookup throws on the id, those of each query's loads one by one, which go
/// before the query's report after its result warnings (`Posts::reads_after_results`); up to the
/// batch whose prefetch stops. The reads are the call's own models' (`prefetch_reported_subjects`).
/// Second, the texts of the loads of psiblast's PSSMs in that run, of the queries whose batch
/// reads one by one there, each after its query's report.
fn own_run_posts(
    prep: &ReportPrep<'_, '_>,
    run: &OwnRun<'_>,
    models: &ReadModels<'_>,
) -> Result<(BatchPosts, PssmLoadTexts)> {
    let mut posts = Vec::new();
    let mut pssm_texts = Vec::new();
    let (Some(titles), Some(database)) = (prep.listed_titles.as_ref(), prep.database) else {
        return Ok((posts, pssm_texts));
    };
    let (walk, (format, rows, _)) = (run.walk, run.reads_as);
    let own = prep.answer_batches(run.by_other);
    let limit = own.batches.limit();
    let db = database.seqdb();
    let taxids = database.taxdb_found();
    let scope_writes = prep.scope_is_rps() && database.scope_writes();
    // Where none of the prefetch's texts can be made (as `reports_model` of the call's).
    let prefetch_posts = own.format.reads_at(limit)
        && (taxids
            || scope_writes
            || own.psiblast_prefetched.is_some()
            || db.scope_utf8_seen()
            || own.batches.fails_somewhere());
    // The PSSM's loads read the subjects whatever the format (as `pssm_loads` of the call's).
    let pssm_loads = prep.pssm_making.made && (taxids || db.scope_utf8_seen());
    if !(prefetch_posts || pssm_loads) {
        return Ok((posts, pssm_texts));
    }
    // Where the reports' loads one by one can write a text, as the call's (`report_loads`).
    let report_loads =
        !models.held_reads && (taxids || db.scope_utf8_seen()) && rows != SubjectFetch::Never;
    let lookups = match models.held_reads || !taxids {
        true => RowLookups::None,
        false => prep.row_lookups(format),
    };
    let cuts = (models.cuts_at)(format);
    let copies = prep.joined_copies(format).map(|copies| (format, copies));
    for batch in prep.query_batches {
        // The batch before ended with NCBI's reset of its scope (psiblast's after a query's
        // rounds, `psi_round::run_queries`), which the first batch's does not change.
        if prep.reports.psi_round.is_none() {
            database.reset_scope();
        }
        let span = batch.searched.clone();
        if span.start >= run.end || !walk.prefetches(span.start) {
            break;
        }
        crate::algorithm::common::database::Utf8Read::reach(titles.utf8.as_ref(), &span, db);
        let seq_aligns = (models.batch_seq_aligns)(span.clone());
        let one_by_one = own.batches.loads_one_by_one(span.start);
        if scope_writes {
            let reads = prep.rps_scope_reads((own.format, rows, cuts), span.clone(), seq_aligns);
            let lines = database.own_scope_posts(reads);
            posts.extend((!lines.is_empty()).then_some((span.start, lines)));
        }
        if own.format.runs_at(limit, seq_aligns) {
            let copies = copies.and_then(|copies| {
                prep.prefetched_copies(copies, own.psiblast_prefetched, span.clone())
            });
            let messages = own_batch_prefetch_posts(
                prep,
                (titles, database),
                (&span, walk),
                (own, copies.as_ref()),
                models.unchanged,
            )?;
            posts.extend((!messages.is_empty()).then_some((span.start, messages)));
            if !one_by_one {
                let rows = (span.clone(), copies.as_ref());
                prep.open_for_batch_rows(lookups, rows, walk, run.domain)?;
            }
        }
        if !one_by_one {
            continue;
        }
        for query in span {
            if !walk.reaches(query) {
                break;
            }
            // A report that NCBI's XML stream cut before its hits loads nothing.
            if report_loads && !cuts.cut(query) {
                let (rows_read, read) = (models.report_reads)(query, run.reads_as, walk);
                if rows == SubjectFetch::Every || !rows_read.is_empty() {
                    // A subject that the scope finds as a query loads nothing (`HitLoads::found`).
                    let texts = titles.prefetch_messages(
                        database,
                        (read.into_iter())
                            .map(|(_, rank)| rank)
                            .filter(|&rank| !walk.found(query, rank)),
                    )?;
                    if !texts.is_empty() {
                        let mut reads = Posts::new();
                        reads.reads_after_results(&Posts::of_lines(texts));
                        posts.push((query, reads));
                    }
                    let loaded = |rank: &usize| walk.loaded_in(query..query + 1, *rank);
                    let ranks = rows_read.into_iter().filter(loaded);
                    titles.open_for_rows(database, lookups, ranks, run.domain)?;
                }
            }
            // The query's PSSM reads after its report, as the call's.
            let texts = query_pssm_texts(prep, (walk, run.held), query)?;
            pssm_texts.extend((!texts.is_empty()).then_some((query, texts)));
        }
    }
    Ok((posts, pssm_texts))
}

/// The posts of the prefetch of the batch `span` that a run alone makes whose batches are `own`
/// and whose walk is `walk` (`own_run_posts`), as `prefetch_reported_subjects` makes the call's.
/// `copies`: the subjects that it loads, where those are not all.
fn own_batch_prefetch_posts(
    prep: &ReportPrep<'_, '_>,
    (titles, database): (&database::ListedTitles<'_>, &database::BlastpDatabase),
    (span, walk): (&Range<usize>, &HitLoads),
    (own, copies): (AnswerBatches<'_>, Option<&BTreeSet<usize>>),
    unchanged: bool,
) -> Result<Posts> {
    let scope = || prep.batch_scope(span, false);
    let number = own
        .batches
        .report_read(span.start, prep.ranges.batch_base())
        .batch;
    let queries = batch_prefetch_queries((span, number), &scope, None, unchanged, titles.seen());
    let traceback = own
        .psiblast_prefetched
        .map(|ranks| ranks[span.clone()].concat());
    // No batch before the stop stops: no load before it is read (`LoadedBefore`).
    titles.batch_prefetch_posts(
        database,
        std::iter::empty::<(usize, usize)>(),
        (prep.hit_lists, span.clone()),
        traceback
            .as_deref()
            .map(|ranks| (ranks, prep.traceback_titles)),
        copies,
        (database.taxdb_found(), walk),
        &queries,
    )
}

/// What the formats with a run of their own write and read (`own_run_texts`).
pub(super) struct OwnRunTexts {
    /// The positions of those formats (`ReportedPrefetch::own_run`), ascending.
    pub(super) formats: Vec<usize>,
    /// Their runs' posts by query, by format (`ReportedPrefetch::own_posts`).
    pub(super) posts: Vec<(usize, BatchPosts)>,
    /// The texts of the PSSMs' loads by throw answer, for the round's next PSSM
    /// (`give_round_texts`) and `-out_pssm`'s (`file_read_messages`).
    pub(super) pssm_texts: Vec<(usize, PssmLoadTexts)>,
}

/// The texts of each later format that reads the subjects otherwise than the call's first
/// (`ReportPrep::own_reads`), as its run alone makes them (`own_run_posts`), in that run's own
/// state of the lookups and posts (`TaxdbRun::as_answer_run`, by the format's position); none of
/// a format that has failed alone or that a line apart of a psiblast query's rounds writes, whose
/// own rounds make these loads in that state. A run that stops, or that LOSAT refuses, fails its
/// format alone (`posts_or_refusals`). The PSSMs' texts are the same for the formats of one throw
/// answer: its first's, `first_texts` of the answers that share the call's batches.
///
/// Where no text can be made, the formats of one throw answer whose batches prefetch by the other
/// answer read alike in every respect, and the first of them is modelled for all.
pub(super) fn own_run_texts(
    prep: &ReportPrep<'_, '_>,
    (other, answers, walks, domain): (
        Option<&OtherCallReads<'_>>,
        &FormatAnswers,
        &[HitLoads],
        Option<&DomainRecords>,
    ),
    models: &ReadModels<'_>,
    first_texts: PssmLoadTexts,
    refusals: &mut HeldRefusals<'_, '_>,
) -> Result<OwnRunTexts> {
    let mut own = OwnRunTexts {
        formats: Vec::new(),
        posts: Vec::new(),
        pssm_texts: Vec::new(),
    };
    if !first_texts.is_empty() {
        // The answers that share the first's batches read as it does (`by_other` is false).
        for (answer, _) in (answers.answers().iter().enumerate()).filter(|(_, of)| !of.by_other) {
            own.pssm_texts.push((answer, first_texts.clone()));
        }
    }
    let formats = prep.format_plans.len();
    if formats < 2 {
        return Ok(own);
    }
    // Asked where a format reads otherwise alone: a call whose formats read nothing opens no
    // taxonomy database.
    let texts = std::cell::LazyCell::new(|| prep.loads_write_texts());
    for format in 1..formats {
        let answer = answers.answer_of(format);
        let of = answers.answers()[answer];
        let Some(reads) = prep.own_reads(format, of.by_other, models.rows_at) else {
            continue;
        };
        let members: Vec<usize> = match (*texts, reads) {
            (false, OwnReads::Texts) => continue,
            (false, OwnReads::Batches) => answer_formats(answers, formats, answer).collect(),
            (true, _) => vec![format],
        };
        own.formats.push(format);
        let Some(database) = prep.database.filter(|_| members[0] == format) else {
            continue;
        };
        if none_stays(refusals, members.iter().copied()) {
            continue;
        }
        let end = (other.filter(|_| of.by_other))
            .and_then(|other| other.stop.as_ref())
            .map_or(usize::MAX, |span| span.start);
        let held = match of.by_other {
            true => answer_pssm_held(prep, (answers, walks, domain), answer)?,
            false => None,
        };
        let run = OwnRun {
            reads_as: (format, (models.rows_at)(format), of.throw),
            by_other: of.by_other,
            walk: &walks[answer],
            end,
            held: held.as_ref().map(|(held, _)| held),
            domain: domain.map_or(&[][..], |domain| domain.records.as_slice()),
        };
        let posts = database.as_answer_run(format, || own_run_posts(prep, &run, models));
        let Some((posts, texts)) = posts_or_refusals(refusals, members.iter().copied(), posts)?
        else {
            continue;
        };
        if of.by_other && !own.pssm_texts.iter().any(|(given, _)| *given == answer) {
            own.pssm_texts.push((answer, texts));
        }
        if !posts.is_empty() {
            own.posts
                .extend(members.iter().map(|&member| (member, posts.clone())));
        }
    }
    Ok(own)
}
