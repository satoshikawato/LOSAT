//! The reports of a BLASTP call's final hits (`run_call`'s loop over the requested formats), one
//! function per arm of the loop's `match` over the format: the Seq-annots of outfmt 8, 9 and 12
//! (`write_seqalign`); the BLAST archive of outfmt 11 (`write_archive`); the structured reports,
//! BLAST XML (outfmt 5) and the XML2 and JSON documents (outfmt 13 to 16, `write_xml`); the
//! pairwise report of outfmt 0, the query-anchored reports of outfmt 1 to 4 and psiblast's round
//! reports (`write_pairwise`); the tabular reports with a field list or a delimiter, outfmt 10 and
//! 20 and the organism report of outfmt 18 (`write_custom_tabular`); and the default outfmt 6 and
//! 7 (`write_text`). Each function is the statements of one arm, and `run_call` calls it in that
//! arm: its error ends the loop as the arm's did.
//!
//! The NCBI references are at the functions: the Seq-annot branches of
//! `CBlastFormat::x_PrintStructuredReport` at `write_seqalign` and its BLAST XML, XML2 and JSON
//! branches at `write_xml`, `CBlastFormat::WriteArchive` at `write_archive`, the descriptions and
//! alignments of `CBlastFormat::PrintOneResultSet` at `write_pairwise`, the tabular writer of
//! `CBlastFormat::x_PrintTabularReport` at `write_custom_tabular`, and NCBI's default tabular
//! fields at `write_text`.
//!
//! This module is a child of `blast_engine` for the private items of that file it reads
//! (`BlastpReports`, `BlastpRanges`, `BlastpReport`, `ShownSubjects`, `ShownQueries`,
//! `result_query_masks`, `set_row_masks`,
//! `write_blastp_tabular_hit_lists`) and its sibling modules `anchored`, `database`, `psi_round`,
//! `pssm_hooks`, `query_rows` and `x_soft_subject`.

use std::collections::BTreeSet;
use std::io::Write;
use std::ops::Range;
use std::sync::Arc;

use anyhow::Result;

use super::{
    anchored, database, psi_round, pssm_hooks, query_record_masks, query_rows, result_query_masks,
    set_row_masks, write_blastp_tabular_hit_lists, x_soft_subject, BlastpRanges, BlastpReport,
    BlastpReports, ShownQueries, ShownSubjects,
};
use crate::algorithm::blastp::args::{BlastpApp, BlastpCompositionMode, ResolvedBlastpArgs};
use crate::algorithm::blastp::encoding::EncodedProtein;
use crate::algorithm::blastp::hsp::BlastpHitList;
use crate::algorithm::blastp::seqalign::EngineCounts;
use crate::algorithm::blastp::{archive, blast_xml, seqalign, tabular};
use crate::algorithm::tblastx::lookup::QueryContext;
use crate::algorithm::tblastx::translation::QueryFrame;
use crate::api::local_blast::{FormatOutput, FormatProbe};
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::query_batch::XmlFailingQuery;
use crate::report::blast_xml::XmlStats;
use crate::report::blast_xml2::SideFileSink;
use crate::report::db_subject::ParsedSubject;
use crate::report::defline::SourceTaxname;
use crate::report::pairwise::{PairwiseDatabase, PairwiseView};
use crate::report::query_warnings::QueryWarnings;
use crate::report::serial::SerialFormat;
use crate::report::subject_titles::{SubjectTitle, SubjectTitles};
use crate::report::tabular::TabularSpec;
use crate::report::{
    write_blastp_pairwise_window, BlastpPairwiseQuery, BlastpPairwiseReport, OutputFormat,
    PairwiseConfig, PairwiseHit, ReportContext,
};
use crate::stats::search_space::SearchSpace;
use crate::stats::{BlastGumbelBlk, KarlinParams};
use crate::utils::threading::SearchPool;

/// What the functions of this module read of `run_call`, made once before its loop over the
/// formats: each field is `run_call`'s value of the same name, by reference where it is not `Copy`
/// (`subject_records`, `subject_titles` and `shown_subjects` are the records, the titles and the
/// letters of the subjects that the reports show, a database's listed subjects' or the subject
/// set's, `report_prep::shown_of`; `subjects` are the encoded subjects). The format's output, its
/// warnings, its observer, the receiver of its side files and the subjects that the pairwise
/// report shows are the loop's own values, and `run_call`'s closures that an arm calls
/// (`first_context`, `batch_spans`, `rows_of`, `query_stats`) stay closures there: the functions
/// take each of them as a parameter.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:120-128
/// NCBI's formatter keeps the database's name, or the sequences of a subject set (bl2seq), from
/// its construction; the results of the search reach the formatter with each call
/// (blastp_app.cpp:281 and :287).
pub(super) struct ReportView<'a> {
    pub(super) args: &'a ResolvedBlastpArgs,
    pub(super) reports: &'a BlastpReports<'a>,
    pub(super) ranges: &'a BlastpRanges<'a>,
    pub(super) query_records: &'a [FastaRecord],
    pub(super) query_frames: &'a [Vec<QueryFrame>],
    pub(super) query_ids: &'a [Arc<[u8]>],
    pub(super) query_titles: &'a [Arc<[u8]>],
    pub(super) query_lengths: &'a [usize],
    pub(super) query_valid: &'a [bool],
    pub(super) query_batch_skipped: &'a [bool],
    pub(super) contexts: &'a [QueryContext],
    pub(super) report_contexts: &'a [QueryContext],
    pub(super) gapped_params: KarlinParams,
    pub(super) gapped_gumbel: Option<BlastGumbelBlk>,
    pub(super) search_spaces: &'a [SearchSpace],
    pub(super) exact_search_spaces: &'a [Option<i64>],
    pub(super) database: Option<&'a database::BlastpDatabase>,
    pub(super) listed_subjects: &'a Option<database::ListedSubjects>,
    pub(super) listed_titles: &'a Option<database::ListedTitles<'a>>,
    /// The queries whose Bioseqs NCBI's scope finds for the `-subject` records, by the call's
    /// query and the subject index as the ordinal (`blast_engine::check_subject_finds`, line
    /// RG-XT item X7-6); the default (no find) otherwise.
    pub(super) subject_seen: crate::report::query_bioseq::FoundFrom<'a>,
    pub(super) listed_parsed: &'a [Option<Arc<ParsedSubject>>],
    pub(super) listed_sources: &'a [SourceTaxname],
    pub(super) pairwise_database: &'a Option<PairwiseDatabase>,
    pub(super) shown_database: &'a Option<PairwiseDatabase>,
    pub(super) subject_input_label: &'a [u8],
    /// NCBI's `Int8` (`report_prep::ReportLabels`).
    pub(super) shown_num_sequences: i64,
    pub(super) shown_total_letters: i64,
    pub(super) subjects: &'a [EncodedProtein],
    pub(super) subject_records: &'a [FastaRecord],
    pub(super) subject_titles: SubjectTitles<'a>,
    pub(super) shown_subjects: ShownSubjects<'a>,
    pub(super) subject_ids: &'a [crate::algorithm::common::tabular::SubjectId],
    pub(super) subject_accessions: &'a [Option<[Arc<[u8]>; 2]>],
    pub(super) subject_stitles: &'a [SubjectTitle],
    pub(super) hit_lists: &'a [Option<BlastpHitList>],
    /// What the XML2 and JSON reports do at each subject's `Hit`, by rank
    /// (`ListedTitles::hit_loads`, from `report_prep::prefetch_reported_subjects`).
    pub(super) hit_loads: &'a crate::report::db_subject::HitLoads,
    /// What NCBI's run reads of each reported subject of the format's throw answer, by rank
    /// (`report_prep::AnswerRecords::reads_of`, of the walk `hit_loads`): the pairwise
    /// reports check the titles of the subjects that a report the run makes shows
    /// (`check_pairwise_shown_titles`); `None` where every subject is loaded.
    pub(super) rank_reads: Option<&'a [crate::algorithm::common::database::RankReads]>,
    /// The records that the call's walk gives the `Hit`s that the calls before handed on where it
    /// makes their report (`ReportedPrefetch::made_records`), the held reports' forms
    /// (`held_report::KeptRecords`).
    pub(super) made_records: &'a [crate::algorithm::blastp::held_report::MadeRecord],
    /// Whether the first format's held database reports make their lookups where NCBI makes each
    /// report (`ReportedPrefetch::held_reads`), not where the call writes it.
    pub(super) held_reads: bool,
    pub(super) engine_counts: &'a EngineCounts,
    /// The lists before the formatters' cut, with their engine counts, where the search's other
    /// formats cut them (`report_prep::UncutLists`, LOSAT_X_PSIARCH): the archive's.
    pub(super) uncut: Option<&'a super::report_prep::UncutLists>,
    /// The letters and lengths of the holders whose records the reports write for subjects
    /// (`report_prep::HeldLetters`, line DBID hr-2).
    pub(super) held: &'a super::report_prep::HeldLetters,
    /// The records that the reports of some query batches only write for subjects
    /// (`ReportedPrefetch::scoped_records`, line DBID hlb), whose letters `held` holds by pair:
    /// the tables' taxonomy of those subjects' own records (`ListedTitles::tabular_taxonomy`).
    pub(super) scoped_records: &'a [(usize, Vec<u32>, crate::report::shown_bioseq::ShownBioseq)],
    pub(super) pairwise_hits: &'a Option<Arc<Vec<PairwiseHit>>>,
    pub(super) psiblast_hits_found: &'a Option<Vec<usize>>,
    pub(super) psi_found_before: &'a Option<psi_round::FoundBefore>,
    pub(super) rps_gapped_k: &'a Option<Vec<f64>>,
    /// Whether NCBI's result of each query has no alignment set: a query of a batch that NCBI did
    /// not search, but for rpsblast's search of several volumes, whose merge makes a set for every
    /// query (`blast_engine::no_alignment_sets`). Outfmt 7's hit count, the XML2 and JSON `hits`
    /// and message, and the organism report read it.
    pub(super) no_alignment_set: &'a [bool],
    pub(super) context: &'a ReportContext,
    pub(super) call_batches: &'a archive::CallBatches<'a>,
    pub(super) filtered_empty: bool,
    /// rpsblast over several volumes (`prelim_run::PrelimRun::rps_multi_volume`).
    pub(super) rps_multi_volume: bool,
    pub(super) xml_matrix_failure: Option<XmlFailingQuery>,
    pub(super) xml_only_xml2: bool,
    pub(super) x_rows_pool: Option<&'a SearchPool<'a>>,
    pub(super) blastp_parallel_pool: &'a SearchPool<'a>,
    /// The call ends with an exception before any query's report: the pairwise report writes its
    /// prolog alone (`empty_alignments::write_exception_prolog`).
    pub(super) prolog_only: bool,
}

impl<'a> ReportView<'a> {
    /// The names of the reported subjects (`subject_names`).
    fn subject_names(&self) -> crate::report::record::SubjectNames<'a> {
        let title = self
            .pairwise_database
            .as_ref()
            .map(|shown| &shown.definition[..]);
        subject_names(
            (
                self.listed_subjects.as_ref(),
                self.database,
                self.listed_parsed,
            ),
            title.unwrap_or_default(),
            (self.shown_subjects, self.subject_records),
        )
    }

    /// The masks of the outfmt 0 rows (`RowMasks`).
    fn row_masks(&self) -> RowMasks<'a> {
        RowMasks {
            args: self.args,
            ranges: self.ranges,
            query_records: self.query_records,
            query_frames: self.query_frames,
            database: self.database,
            names: self.subject_names(),
            shown_subjects: self.shown_subjects,
        }
    }
}

/// The names of the reported subjects as the Seq-align and archive writers take them: a
/// database's ordinals with its OID map, its definition `title` and its parsed ids, else the
/// subject records.
pub(super) fn subject_names<'a>(
    (listed, database, parsed): (
        Option<&'a database::ListedSubjects>,
        Option<&'a database::BlastpDatabase>,
        &'a [Option<Arc<ParsedSubject>>],
    ),
    title: &'a [u8],
    (shown, records): (ShownSubjects<'a>, &'a [FastaRecord]),
) -> crate::report::record::SubjectNames<'a> {
    use crate::report::record::SubjectNames;
    match (listed, database, shown) {
        (Some(listed), Some(database), _) => SubjectNames::Database {
            ordinals: &listed.ordinals,
            oids: database.oid_map(),
            title,
            parsed,
        },
        (_, _, ShownSubjects::Set(subjects)) => SubjectNames::Coded(subjects),
        _ => SubjectNames::Records(records),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1547-1548
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1581-1584
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1247-1250
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2495-2521
/// What the lower case of the outfmt 0 rows is read from: the reports' (`write_pairwise`,
/// `write_phi_window`) and that of the library's records (`library_rows`).
pub(super) struct RowMasks<'a> {
    pub(super) args: &'a ResolvedBlastpArgs,
    pub(super) ranges: &'a BlastpRanges<'a>,
    pub(super) query_records: &'a [FastaRecord],
    pub(super) query_frames: &'a [Vec<QueryFrame>],
    pub(super) database: Option<&'a database::BlastpDatabase>,
    pub(super) names: crate::report::record::SubjectNames<'a>,
    pub(super) shown_subjects: ShownSubjects<'a>,
}

/// The masks of the subjects' rows by (query, subject), record coordinates, inclusive.
type SubjectRowMasks = std::collections::HashMap<(u32, u32), Vec<(i32, i32)>>;

impl RowMasks<'_> {
    /// The results' query masks (`result_query_masks`: none for psiblast's rounds), or PHI-BLAST's
    /// (`phi`), which carry them; `None` where no query has one.
    fn of_queries(&self, phi: bool) -> Option<Vec<Vec<(i32, i32)>>> {
        let placements = &self.ranges.query_input.placements;
        let masks = match phi {
            true => query_record_masks(self.query_frames, placements),
            false => result_query_masks(self.args.app, self.query_frames, placements),
        };
        (!masks.iter().all(Vec::is_empty)).then_some(masks)
    }

    /// `-db_soft_mask` and `-db_hard_mask`: the subjects' stored masks that meet the query's HSPs
    /// with them (`rows`), by NCBI's Seq-id (and by the sequence, where every hit is its own), shown
    /// in lower case as `-lcase_masking` shows a FASTA subject's
    /// (`db_mask_search::shown_db_subject_masks`).
    fn of_database(&self, rows: &[PairwiseHit]) -> Result<Option<SubjectRowMasks>> {
        use crate::algorithm::common::db_mask_search as db_mask;
        use crate::report::record::SubjectNames;
        let (
            Some(mask),
            Some(database),
            SubjectNames::Database {
                ordinals, parsed, ..
            },
        ) = (
            self.args.db_mask_resolved.as_ref(),
            self.database,
            self.names,
        )
        else {
            return Ok(None);
        };
        let stored = db_mask::read_shown_stored(
            rows,
            database.seqdb(),
            mask.id,
            self.args.formatter_app().name(),
            |rank| ordinals.get(rank as usize).copied(),
        )?;
        Ok(Some(db_mask::shown_db_subject_masks(
            db_mask::row_subject_ranges(rows),
            |rank| stored.get(&rank).map(Vec::as_slice),
            |rank| {
                let keys = db_mask::subject_id_keys(
                    parsed.get(rank as usize).and_then(Option::as_deref),
                    database.oid_map().oid(ordinals[rank as usize]),
                );
                match self.args.shows_own_records() {
                    true => db_mask::own_mask_keys(rank, keys),
                    false => keys,
                }
            },
        )))
    }

    /// `-lcase_masking`: the lower case of the subjects' records (`x_soft_subject`).
    fn of_records(&self, rows: &[PairwiseHit]) -> SubjectRowMasks {
        match self.args.lcase_masking {
            true => x_soft_subject::x_subject_masks(
                rows,
                self.shown_subjects,
                (self.ranges.subject_placements, self.ranges.subject_kept),
            ),
            false => Default::default(),
        }
    }

    /// Lowers the masks `queries` and `subjects` of `rows` (`set_row_masks`), through the other row
    /// of a pair whose rows' Seq-ids match (the query's record and the subject's Seq-align id,
    /// `seqid::relation::RowPairs`). No pair where every hit is shown as its own sequence: a query's
    /// masks lie on its own rows alone (`PD-LOSAT-NCBI-DEFECTS`). `Stopped` once the caller of a
    /// library call asked to stop.
    fn lower(
        &self,
        rows: &mut [PairwiseHit],
        queries: Option<&[Vec<(i32, i32)>]>,
        subjects: [&SubjectRowMasks; 2],
        html_masks: Option<&mut Vec<crate::report::query_anchored::HspMasks>>,
    ) -> Result<()> {
        let pairs = match self.args.shows_own_records() {
            true => Default::default(),
            false => crate::seqid::relation::RowPairs::of(
                rows.iter().map(|row| (row.hit.q_idx, row.hit.s_idx)),
                |q_idx| self.query_records[q_idx as usize].seq_id(),
                |s_idx| self.names.seq_id(s_idx as usize),
            ),
        };
        set_row_masks(rows, queries, subjects, &pairs, html_masks);
        crate::utils::stop::check()
    }

    /// The rows `rows` of the call as the library's records take them: with the lower case of
    /// outfmt 0's, PHI-BLAST's (`phi`) without the subjects' masks (`write_phi_window`). The
    /// call's reports go on with `rows`, whose letters their fields and counts read as they are.
    #[cold]
    #[inline(never)]
    pub(super) fn library_rows(
        &self,
        rows: &Arc<Vec<PairwiseHit>>,
        phi: bool,
    ) -> Result<Arc<Vec<PairwiseHit>>> {
        let queries = self.of_queries(phi);
        let (records, database) = match phi {
            true => Default::default(),
            false => (
                self.of_records(rows),
                self.of_database(rows)?.unwrap_or_default(),
            ),
        };
        if queries.is_none() && records.is_empty() && database.is_empty() {
            return Ok(Arc::clone(rows));
        }
        let signal = crate::utils::stop::current();
        let mut lowered = crate::utils::stop::Stop::of(&signal).parts(
            rows,
            crate::utils::stop::LOOK_ROWS,
            |_, rows| rows.to_vec(),
        );
        self.lower(
            &mut lowered,
            queries.as_deref(),
            [&records, &database],
            None,
        )?;
        Ok(Arc::new(lowered))
    }
}

/// Outfmt 8, 9 and 12: the Seq-annot of each query with alignments
/// (`seqalign::write_blastp_seqalign`), as ASN.1 text, ASN.1 binary or JSON, flushed when written.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:700-706
/// The ASN.1 binary branch of `CBlastFormat::x_PrintStructuredReport`; the body quotes its ASN.1
/// text and JSON branch.
pub(super) fn write_seqalign(
    view: &ReportView<'_>,
    serial: SerialFormat,
    format: &mut FormatOutput<'_>,
    warnings: &mut Option<QueryWarnings<'_>>,
) -> Result<()> {
    let ReportView {
        args,
        ranges,
        query_records,
        query_lengths,
        hit_lists,
        engine_counts,
        ..
    } = *view;
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:690-698
    // The Seq-annot of each query with alignments (`seqalign`).
    let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
    let mut subjects = view.subject_names();
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:680-687
    // For `-show_domain_hits`, `m_DbInfo` is deltablast's `-db`, not `-rpsdb`.
    if let (Some(formatter_db), crate::report::record::SubjectNames::Database { title, .. }) = (
        args.domain_formatter
            .as_deref()
            .and_then(|formatter| formatter.database.as_ref()),
        &mut subjects,
    ) {
        *title = formatter_db.definition.as_slice();
    }
    seqalign::write_blastp_seqalign(
        serial,
        // psiblast's own "Blast Type" in every round, deltablast's (including domain sections of
        // `-show_domain_hits`, `formatter_app`), and rpsblast's.
        args.formatter_app().program_type(),
        args.formatter_app().post_name(),
        !args.ungapped,
        hit_lists,
        &crate::report::record::QueryNames {
            records: query_records,
            searched_lengths: query_lengths,
            placements: &ranges.query_input.placements,
        },
        subjects,
        (ranges.subject_placements, ranges.subject_kept),
        engine_counts,
        &mut writer,
        warnings
            .as_mut()
            .expect("a Seq-annot writes its posts to the diagnostics"),
    )?;
    // Flushed when written, as the other reports are (a later batch's stop
    // messages follow it).
    writer.flush()?;
    Ok(())
}

/// Outfmt 11: one BLAST archive per query batch of the call (`archive::write_blastp_archives`),
/// with the batch's queries, their masks and the warnings of its queries, flushed when written.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1067-1071
pub(super) fn write_archive(
    view: &ReportView<'_>,
    format: &mut FormatOutput<'_>,
    warnings: &mut Option<QueryWarnings<'_>>,
    first_context: &impl Fn(usize) -> archive::FirstContext,
    batch_spans: &impl Fn() -> Vec<Range<usize>>,
) -> Result<()> {
    let ReportView {
        args,
        reports,
        ranges,
        query_frames,
        query_lengths,
        contexts,
        gapped_params,
        database,
        hit_lists,
        engine_counts,
        uncut,
        call_batches,
        ..
    } = *view;
    // The search's lists as it made them: the uncut ones where its other formats cut them
    // (`WriteArchive` reads the results that the formatters cut a copy of, `PruneSeqalign`).
    let (hit_lists, engine_counts) = uncut.map_or((hit_lists, engine_counts), |uncut| {
        (uncut.hit_lists.as_slice(), &uncut.engine_counts)
    });
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:280-282
    // One BLAST archive per query batch of the call (`archive`).
    let handle = args
        .archive
        .as_ref()
        .expect("a BLAST archive request has its handle");
    // psiblast's archive of the call's round (`archive::PsiArchive`).
    let psi_karlin = args
        .psi_search
        .as_deref()
        .map(|psi| pssm_hooks::psi_karlin(psi, contexts, &gapped_params));
    let psi = match args.app {
        BlastpApp::Psiblast | BlastpApp::Deltablast => {
            Some(psi_archive(args, reports, database.is_some(), psi_karlin)?)
        }
        _ => None,
    };
    // A PSSM search's blocks are its PSI blocks (`GetPsiUngappedKarlinBlk`,
    // `GetPsiGappedKarlinBlk`, build_archive.cpp:113-125), which a FASTA query's first round has as
    // its standard ones (`PsiSearch::ungapped_karlin`).
    let first_context = |first: usize| {
        let mut context = first_context(first);
        if let (Some(karlin), Some((ungapped, gapped))) = (psi_karlin, context.karlin.as_mut()) {
            *ungapped = karlin.ungapped;
            if let Some(gapped) = gapped.as_mut() {
                *gapped = karlin.gapped;
            }
        }
        context
    };
    let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
    let subject_names = view.subject_names();
    let masks = result_query_masks(args.app, query_frames, &ranges.query_input.placements);
    let spans = batch_spans();
    let call = archive::ArchiveCall {
        handle,
        psi: psi.as_ref(),
        gapped: !args.ungapped,
        program_type: args.app.program_type(),
        batches: archive::CallBatches {
            masks: &masks,
            spans: &spans,
            ..*call_batches
        },
        query_lengths,
        subjects: subject_names,
        subject_placements: ranges.subject_placements,
        subject_kept: ranges.subject_kept,
        hit_lists,
        engine_counts,
    };
    archive::write_blastp_archives(
        &call,
        warnings
            .as_mut()
            .expect("the BLAST archive writes its posts to the diagnostics"),
        &first_context,
        &mut writer,
    )?;
    // Flushed when written, as the other reports are.
    writer.flush()?;
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1458
/// The round that the tabular reports name (`# Iteration:`): psiblast's and deltablast's round, 1
/// outside the round driver, none for deltablast's one round (`PsiRoundIo::silent`).
fn report_iteration(args: &ResolvedBlastpArgs, reports: &BlastpReports<'_>) -> Option<u32> {
    if !args.app.is_psi() {
        return None;
    }
    match reports.psi_round {
        Some(io) if io.silent => None,
        Some(io) => Some(io.state.number()),
        None => Some(1),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:360-362
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:490-497
/// Whether the call's archive (outfmt 11) is its query batch's: deltablast's round 1, whose one
/// archive `psi_round::write_delta_batch_archive` writes for the batch after the prefetch of all
/// of its results (with one round, in place of their reports), so the call writes none
/// (`report_call`). Its request is the batch's queries (`CObjMgr_QueryFactory`), not the CDD
/// PSSM that round 1's arguments carry (`ResolvedBlastpArgs::psi_search`).
pub(super) fn delta_batch_archive(args: &ResolvedBlastpArgs, reports: &BlastpReports<'_>) -> bool {
    args.app == BlastpApp::Deltablast && reports.psi_round.is_some_and(|io| io.state.number() == 1)
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:264-288
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:538-543
// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:408-414
/// Whether psiblast's or deltablast's archive of the call (outfmt 11) is NCBI's engine error
/// (`psi_archive`): a PSSM search (`-in_pssm`, `-in_msa`, a later round) with `-subject`
/// (`database` false), whose `CExportStrategy` throws `Empty reference for CSearchDatabase`. That
/// archive lists no record and ends the run (exit 3) before any later read, so the refusals of
/// the archive's lookups do not check its call (`prefetch_call`; line DBID s7dl fix 7, probes
/// x.ps.i2.B and x.ps.i2.C of `blastdb-ids-20261021/R/ad77/s7dl/p/`). deltablast's round 1 is not
/// one (`delta_batch_archive`): its batch's archive lists the records (line DBID s7dl review 5,
/// B1).
pub(super) fn psi_archive_fails(
    args: &ResolvedBlastpArgs,
    reports: &BlastpReports<'_>,
    database: bool,
) -> bool {
    matches!(args.app, BlastpApp::Psiblast | BlastpApp::Deltablast)
        && args.psi_search.is_some()
        && !database
        && !delta_batch_archive(args, reports)
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:259-271
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1066-1133
// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:525-561
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_impl.cpp:150-168
/// psiblast's archive of the call's round (`WriteArchive` after the round's search, with its
/// number; `reports.psi_round`, 1 outside the round driver): the request of a PSSM search
/// (`-in_pssm`, `-in_msa`, a later round) holds the PSSM it searched (`PsiSearch::archive_pssm`)
/// with the round's `kbp_gap_psi[0]` and `kbp_psi[0]` written back (`karlin`), and the options
/// the composition-based mode of its set-up (`ArchiveRound::comp_based_stats`). The archive of a
/// PSSM search builds its request with the PSSM and the run's database, so with `-subject`
/// (`database` false) NCBI's `CExportStrategy` stops there with its engine error, after the
/// archives of the rounds before (the bl2seq archive of a FASTA query's first round is another
/// path, `x_Process_SearchDb` is not reached). With `-phi_pattern` (item PS8b) the archives of the
/// rounds after round 1 are written with PHI-BLAST's options handle (`opts_hndl`): round 1's
/// `EffectiveSearchSpace` and no composition-based mode (`RoundOutcome::phi_handle`).
/// That engine error is the archive's own, of its options alone, with which its run alone ends
/// alike at the same round (`api::local_blast::AloneExact`): in a call of several formats it fails
/// the call at the archive's place, or the archive alone, at once, and the archive is not searched
/// again.
fn psi_archive(
    args: &ResolvedBlastpArgs,
    reports: &BlastpReports<'_>,
    database: bool,
    karlin: Option<pssm_hooks::PsiKarlin>,
) -> Result<archive::PsiArchive> {
    let number = reports.psi_round.map_or(1, |io| io.state.number() as i32);
    let pssm = match (args.psi_search.as_deref(), karlin) {
        (Some(psi), Some(karlin)) => {
            if psi_archive_fails(args, reports, database) {
                return Err(crate::api::local_blast::AloneExact::error(
                    crate::blastinput::app::engine_native_error(
                        b"Empty reference for CSearchDatabase.",
                    ),
                ));
            }
            let object = psi
                .archive_pssm
                .as_ref()
                .expect("a PSSM search of a run that writes the archive keeps its PSSM");
            Some(Arc::new(object.with_final_karlin(
                crate::report::serial::pssm::FinalKarlin {
                    lambda: karlin.gapped.lambda,
                    kappa: karlin.gapped.k,
                    h: karlin.gapped.h,
                    lambda_ungapped: karlin.ungapped.lambda,
                    kappa_ungapped: karlin.ungapped.k,
                    h_ungapped: karlin.ungapped.h,
                },
            )))
        }
        _ => None,
    };
    // psiblast `-phi_pattern`'s later rounds: the handle is PHI-BLAST's of round 1, which their
    // set-up does not reach (`RoundOutcome::phi_handle`).
    let handle_space = reports.psi_round.and_then(|io| io.phi_handle);
    let comp_based_stats = pssm.as_ref().filter(|_| handle_space.is_none()).map(|_| {
        match args.comp_based_stats.mode {
            BlastpCompositionMode::NoCompositionBasedStats => 0,
            BlastpCompositionMode::CompositionBasedStats => 1,
            BlastpCompositionMode::CompositionMatrixAdjust => 2,
            BlastpCompositionMode::ForceFullMatrixAdjust => 3,
        }
    });
    Ok(archive::PsiArchive {
        round: crate::report::archive::ArchiveRound {
            number,
            comp_based_stats,
            // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:270-276,358-364
            // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:540-544
            // deltablast's archives here are its later rounds' (round 1's is its batch's,
            // `psi_round::write_delta_batch_archive`), which NCBI writes without the messages
            // and without `ResetMessages()`.
            takes_messages: args.app != BlastpApp::Deltablast,
        },
        pssm,
        handle_space,
    })
}

/// Outfmt 5 (BLAST XML) and 13 to 16 (the XML2 and JSON documents): the structured report of the
/// queries (`blast_xml::write_blastp_xml`), the side files of outfmt 13 and 14 into the caller's
/// receiver where it gives one (`side_sink`). A matrix name that NCBI's XML does not know writes no
/// report data and fails where NCBI's run fails (`xml_matrix_failure`). Flushed when written.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:708-710
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:745-749
/// The BLAST XML, XML2 and JSON branches of `CBlastFormat::x_PrintStructuredReport`.
#[inline(always)]
pub(super) fn write_xml(
    view: &ReportView<'_>,
    outfmt: (BlastpReport, usize),
    format: &mut FormatOutput<'_>,
    warnings: &mut Option<QueryWarnings<'_>>,
    side_sink: &Option<SideFileSink>,
    query_stats: &impl Fn() -> Vec<XmlStats>,
    rows_of: &impl Fn(Range<usize>) -> Result<Vec<PairwiseHit>>,
) -> Result<()> {
    write_xml_of::<false>(
        view,
        outfmt,
        format,
        warnings,
        side_sink,
        query_stats,
        rows_of,
        None,
    )
}

/// `write_xml`; `PHI`: psiblast `-phi_pattern`'s round, whose results are its query's occurrences
/// (`write_phi_xml` of `phi`).
#[allow(clippy::too_many_arguments)]
fn write_xml_of<const PHI: bool>(
    view: &ReportView<'_>,
    (outfmt, format_index): (BlastpReport, usize),
    format: &mut FormatOutput<'_>,
    warnings: &mut Option<QueryWarnings<'_>>,
    side_sink: &Option<SideFileSink>,
    query_stats: &impl Fn() -> Vec<XmlStats>,
    rows_of: &impl Fn(Range<usize>) -> Result<Vec<PairwiseHit>>,
    phi: Option<PhiPairwise<'_>>,
) -> Result<()> {
    let ReportView {
        args,
        reports,
        ranges,
        query_records,
        query_frames,
        query_lengths,
        query_valid,
        query_batch_skipped,
        no_alignment_set,
        database,
        listed_subjects,
        listed_titles,
        listed_parsed,
        shown_database,
        subjects,
        subject_records,
        subject_titles,
        hit_lists,
        hit_loads,
        pairwise_hits,
        filtered_empty,
        rps_multi_volume,
        xml_matrix_failure,
        xml_only_xml2,
        held_reads,
        made_records,
        ..
    } = *view;
    // The XML2 and JSON documents of outfmt 15 and 16 (`blast_xml2`) take the path
    // of outfmt 5: the same per-query records, written by another writer.
    let xml2_kind = match outfmt {
        BlastpReport::Xml2(kind) => Some(kind),
        _ => None,
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1444
    // The CBlastOutput document of the queries (`blast_xml`). NCBI makes its score
    // matrix table from the matrix name as typed, and fails for a name that is not
    // spelled as one of its own.
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xmlformat.cpp:213-218
    let positives =
        match crate::report::blast_xml::matrix::FormattingMatrix::new(args.shown_matrix_name()) {
            Some(matrix) => matrix,
            None if query_records.is_empty() => {
                let mut writer = format.sink.open()?;
                if let Some(kind) = xml2_kind {
                    // No report data is made without a query: the prolog and
                    // the epilog alone.
                    let mut bytes = Vec::new();
                    crate::report::blast_xml2::Xml2Document::for_run(
                        kind,
                        false,
                        args.out.as_deref(),
                        side_sink.as_ref(),
                    )
                    .epilog(&mut bytes)?;
                    writer.write_all(&bytes)?;
                }
                writer.flush()?;
                return Ok(());
            }
            None => {
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2389
                // (cited at `blast_xml::matrix::XmlMatrixFailure`: the XML2 and JSON
                // report of a `-subject` or psiblast run is made when the next query's
                // results arrive, or in `PrintEpilog`)
                // The report data's constructor throws for the run's first searched query,
                // or where the report is held for its first of another Seq-id
                // (`blastp_xml_matrix_failure`, `QueryScopes::xml_failing_query`):
                // in the call of that query, after the reader's messages of the batches up
                // to its own and NCBI's posts of the bytes replaced in their search strategy
                // requests (`query_posts`); a call of the queries before it writes those
                // and no report. A run whose held report has no such query fails at
                // its end (the last call, with the epilog), unless the run's stop
                // (`QueryBatches::stop`, written by `search_after_formatter`) ends it first. The
                // XML2 and JSON prolog is written before the search (`PrintProlog`), once: with the
                // run's first call.
                let failure = xml_matrix_failure
                    .expect("an XML format of a matrix name that NCBI's XML does not know");
                if let (Some(kind), true) = (xml2_kind, reports.x_prolog) {
                    let mut writer = format.sink.open()?;
                    writer.write_all(&crate::report::blast_xml2::framing::prolog_bytes(kind))?;
                    writer.flush()?;
                }
                let first = ranges.searched_base;
                let failing = failure
                    .query()
                    .and_then(|query| query.checked_sub(first))
                    .filter(|&query| query < query_records.len());
                if let Some(warnings) = warnings.as_mut() {
                    for query in 0..failing.map_or(query_records.len(), |query| query + 1) {
                        warnings.before_query(query, &mut std::io::sink())?;
                    }
                    // No query fails: the warnings after the last query's report too, before the
                    // epilog, as the reports' writer writes them (`blast_xml::write_blastp_xml`).
                    if failing.is_none() {
                        warnings.after_last_query(query_records.len(), &mut std::io::sink())?;
                    }
                }
                if failing.is_some()
                    || (reports.last_call
                        && reports.epilog
                        && failure.fails_at_end(first + query_records.len()))
                {
                    return Err(crate::report::blast_xml::matrix::unsupported_score_matrix());
                }
                return Ok(());
            }
        };
    let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
    // The messages of each query's result: the same ones the warnings of the other
    // formats write (`query_warning_lines`).
    let warned = reports.identity_warned_in_call();
    let identity = crate::report::query_warnings::IdentityReset::of_call(
        warned,
        query_valid,
        query_batch_skipped.first() == Some(&true),
        reports.query_scopes,
        |query| query_records[query].seq().is_empty(),
    );
    let xml_messages: Vec<Vec<String>> = query_records
        .iter()
        .enumerate()
        .map(|(q_idx, record)| {
            // rpsblast over several volumes keeps no warning in the merged results, nor does a
            // later subject's result of deltablast's round 1 of a subject set
            // (`query_warning_lines`).
            if rps_multi_volume || reports.psi_round.is_some_and(|io| io.later_subject) {
                return Vec::new();
            }
            // A deltablast round searched the query of its PSSM's Bioseq (`searched_letters`).
            let seq = crate::algorithm::psiblast::rounds::searched_letters(
                reports.psi_round,
                record.seq(),
            );
            let identity = identity.filter(|_| q_idx < warned);
            let empty_database = filtered_empty && !query_batch_skipped[q_idx];
            let mut messages = match reports.query_scopes {
                None => crate::report::query_warnings::query_messages(
                    seq,
                    query_valid[q_idx],
                    identity.is_some(),
                    empty_database,
                ),
                Some(scopes) => {
                    scopes.query_messages(seq, q_idx, query_valid[q_idx], identity, empty_database)
                }
            };
            // A PSSM search's (psiblast `-in_pssm`, a later round): those of
            // `PsiBlastSetupScoreBlock` too, as its warning line (`pssm_query_warning`).
            if let Some(psi) = args.psi_search.as_deref() {
                messages.extend(psi.setup_messages.iter().cloned());
            }
            messages
        })
        .collect();
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:293-294
    // PHI-BLAST's results (`CLocalBlast`'s) carry the query's masks (`query_record_masks`),
    // unlike psiblast's other rounds (`result_query_masks`), as in its pairwise report.
    let result_masks = if phi.is_some() {
        query_record_masks(query_frames, &ranges.query_input.placements)
    } else {
        result_query_masks(args.app, query_frames, &ranges.query_input.placements)
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:176-224
    // The result of a batch that NCBI did not search has no masks (rpsblast's merge of several
    // volumes takes volume 0's, rpsblast_local.cpp:174-175): XML2 and JSON list none for its
    // queries, which have an alignment set there (`no_alignment_set`).
    let xml_masks: Vec<Vec<crate::report::blast_xml::QueryMask>> = result_masks
        .into_iter()
        .zip(query_batch_skipped)
        .map(|(masks, &skipped)| {
            if skipped {
                return Vec::new();
            }
            masks
                .into_iter()
                .map(|(from, to)| crate::report::blast_xml::QueryMask { from, to, frame: 0 })
                .collect()
        })
        .collect();
    // psiblast `-phi_pattern`: the XML2 and JSON documents write PHI-BLAST's results, one per
    // pattern occurrence (`phi_xml_results`), in place of the queries' own (BLAST XML's are
    // `write_phi_xml`'s).
    let phi = if PHI { phi } else { None };
    let mut phi_results = phi
        .filter(|_| xml2_kind.is_some())
        .map(|phi| phi_xml_results(&phi, query_records, query_lengths, &xml_masks));
    let (xml_stats, xml_messages, xml_masks, xml_searched) = match phi_results.as_mut() {
        Some(results) => (
            std::mem::take(&mut results.stats),
            std::mem::take(&mut results.messages),
            std::mem::take(&mut results.masks),
            std::mem::take(&mut results.searched),
        ),
        // A query without NCBI's alignment set (`no_alignment_set`: of a batch that the search
        // skipped, every query in it invalid, but for the merge of several volumes): XML2 and
        // JSON write no `hits` and add to its message.
        None => (
            query_stats(),
            xml_messages,
            xml_masks,
            no_alignment_set.iter().map(|&none| !none).collect(),
        ),
    };
    let database_length = |rank: usize| view.held.length(rank, subjects[rank].aa_len);
    // The length of each record itself (`-subject_loc` searches part of it).
    let record_length = |s_idx: usize| {
        ranges
            .subject_placements
            .length(s_idx, subjects[s_idx].aa_len)
    };
    // The taxids of the reported subjects, read for the XML2 and JSON formats only.
    let (xml_taxids, xml_taxonomy, xml_parsed_taxonomy, xml_taxdb_notes): (
        Vec<i32>,
        Vec<crate::report::blast_xml::HitTaxonomy>,
        Vec<Vec<crate::report::blast_xml::HitTaxonomy>>,
        crate::algorithm::common::database::TaxdbNotes,
    ) = match (xml2_kind, listed_titles.as_ref(), database) {
        (Some(_), Some(titles), Some(database)) => {
            // A held report's lookups are made at its arrival (`held_reads`).
            titles.read_taxids(database, hit_lists, hit_loads, !held_reads)?
        }
        _ => (Vec::new(), Vec::new(), Vec::new(), Default::default()),
    };
    let xml_subjects = match (listed_subjects.as_ref(), listed_titles.as_ref(), database) {
        // The stored titles by rank, of the records or of LOSAT_X_BPLISTEDLEAN
        // (`subject_titles`, from `report_prep::shown_of`).
        (Some(listed), Some(_), Some(database)) => {
            crate::report::blast_xml::XmlSubjects::Database {
                ordinals: &listed.ordinals,
                oids: database.oid_map(),
                titles: subject_titles,
                // Only XML2 shows the taxid.
                taxids: &xml_taxids,
                taxonomy: &xml_taxonomy,
                length: &database_length,
                parsed: listed_parsed,
                parsed_taxonomy: &xml_parsed_taxonomy,
                loads: hit_loads,
                // outfmt 5 reads the run's scope's finds, XML2 and JSON one batch's
                // (`QueryScopeSpan::of`, `FoundFrom::in_scope`; decision KB-65-PERFMT).
                found: crate::report::blast_xml::FoundHits {
                    query_bioseqs: listed_titles
                        .as_ref()
                        .map_or_else(Default::default, database::ListedTitles::seen)
                        .in_scope(crate::blastinput::query_batch::QueryScopeSpan::of(
                            false,
                            xml2_kind.is_none(),
                        )),
                    protein: true,
                },
            }
        }
        _ => crate::report::blast_xml::XmlSubjects::Records {
            protein: true,
            joins_ids: !args.shows_own_records(),
            records: subject_records,
            length: &record_length,
            found: crate::report::blast_xml::FoundHits {
                query_bioseqs: view.subject_seen,
                protein: true,
            },
        },
    };
    let query_names = crate::report::record::QueryNames {
        records: phi_results
            .as_ref()
            .map_or(query_records, |results| &results.records),
        searched_lengths: phi_results
            .as_ref()
            .map_or(query_lengths, |results| &results.lengths),
        placements: &ranges.query_input.placements,
    };
    let domain_fmt = args.domain_formatter.as_deref();
    let db_name = match domain_fmt {
        Some(formatter) => Some(formatter.database_name.as_slice()),
        None => database.map(|database| database.name()),
    };
    let xml_database = domain_fmt
        .and_then(|formatter| formatter.database.as_ref())
        .or(shown_database.as_ref());
    let formatter_app = args.formatter_app();
    // `BlastOutput_program` and `_version` name the application: `blastp`, `rpsblast`,
    // `deltablast` (`Blast_ProgramNameFromType` of its search's program, `RPSBLAST 2.17.0+`).
    let version = format!(
        "{} {}",
        args.report_program().to_ascii_uppercase(),
        crate::wording::REPORT_VERSION
    );
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:414-417
    // `-soft_masking true` (`mask_at_hash`) ends the filter string with `m;`.
    let filter_owned;
    let filter: &[u8] = match domain_fmt {
        Some(formatter) => &formatter.filter,
        None => {
            filter_owned = crate::report::blast_xml::filter::filter_string(
                None,
                args.seg.filter_options(),
                None,
                None,
                args.soft_masking,
            );
            &filter_owned
        }
    };
    // deltablast's `-show_domain_hits` domain database of the main calls (`args.delta`; the calls
    // of the domain reports have none), as the prefetch's `refuse_dropped_hits` asks it.
    let scope_domain = args
        .delta
        .as_deref()
        .and_then(super::DeltaRun::scope_domain);
    let xml = blast_xml::BlastpXml {
        run: crate::report::blast_xml::XmlRun {
            program: args.report_program(),
            app: formatter_app.ncbi_name(),
            version: &version,
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:638-656
            reference: match formatter_app {
                _ if args.phi_report.is_some() => crate::report::blast_xml::REFERENCE_PHI_BLAST,
                BlastpApp::Psiblast => crate::report::blast_xml::REFERENCE_COMP_BASED_STATS,
                BlastpApp::Deltablast => crate::report::blast_xml::REFERENCE_DELTA_BLAST,
                _ => crate::report::blast_xml::REFERENCE_GAPPED_BLAST,
            },
            db_name: db_name.unwrap_or(b""),
            matrix: Some(args.shown_matrix_name()),
            expect: domain_fmt.map_or(args.evalue, |formatter| formatter.evalue),
            gap_open: args.shown_gap_costs().0,
            gap_extend: args.shown_gap_costs().1,
            reward_penalty: None,
            filter,
            pattern: args.report_pattern(),
            db_num: xml_database.map_or(0, |shown| shown.num_sequences),
            db_len: xml_database.map_or(0, |shown| shown.total_letters),
            db_len_overflow: xml_database.is_some_and(|shown| shown.total_letters_overflow),
            db_lines: xml_database.map_or(&[], |shown| shown.reopen_cerr.as_slice()),
            positives: Some(&positives),
        },
        queries: &query_names,
        stats: xml_stats,
        messages: xml_messages,
        message_records: phi_results
            .as_ref()
            .map(|results| &results.message_records[..]),
        subjects: xml_subjects,
        taxdb_notes: xml_taxdb_notes,
        masks: xml_masks,
        searched: xml_searched,
        program: formatter_app.name(),
        // PHI-BLAST's call's is none: its HSPs' `num_ident` of 0 is written as 0.
        program_type: args.seqalign_program_type(),
        // psiblast's XML2 and JSON with `-db` (`report_prep::prefetch_reported_subjects`'s `held`).
        held_hits: xml2_kind.is_some()
            && database.is_some()
            && crate::report::blast_xml2::reports_held(
                false,
                args.xml2_program_type()
                    .is_some_and(crate::report::record::ProgramType::is_iterative),
            ),
        // Every call makes its held reports where NCBI makes them, with its walk's answers.
        made: hit_loads.made(),
        held_of: reports.held_of(),
        made_records,
        // A domain section's report of the `-db` `Hit`s held before it is loaded by the walk of
        // the `-db` call of its query that joins it (`DomainResults::db_walk`).
        db_walk: reports.domain_results.and_then(|results| results.db_walk),
        epilog: reports.epilog,
        stops: !reports.epilog && reports.last_call,
        only_xml2: xml_only_xml2,
        query_other_coding: args
            .psi_search
            .as_ref()
            .and_then(|search| search.query_other_coding),
        warning_title: args
            .psi_search
            .as_deref()
            .and_then(|search| search.warning_title.as_deref()),
        query_titles: args.psi_search.as_deref().and_then(|search| {
            crate::report::query_bioseq::QuerySource::titles_of(search.query_source.as_deref())
        }),
        query_scopes: reports.query_scopes,
        run_queries: reports.all_searched_queries,
        follows_query: reports.psi_round.is_some_and(|io| io.follows_query),
        results: phi_results.as_ref().map(|results| &results.results[..]),
        dropped_queries: &args.dropped_queries,
        // Read where the `catch` of a `Hit`'s load reads its length: XML2 and JSON alone.
        caught_domain: scope_domain
            .as_deref()
            .filter(|_| xml2_kind.is_some())
            .map(|side| side.database().seqdb()),
        searched_base: ranges.searched_base,
    };
    if PHI && xml2_kind.is_none() {
        if let Some(phi) = phi {
            write_phi_xml(
                view,
                &xml,
                (phi, reports.x_queries_before_of(format_index)),
                &mut writer,
                warnings,
            )?;
            writer.flush()?;
            return Ok(());
        }
    }
    // The rows of the queries' HSPs (`query_rows`), one query at a time: the document
    // reads their letters query by query and formats them serially, so a window of
    // several queries would hold more rows for no gain (300 proteins x Swiss-Prot,
    // 8 threads: 46.0 MB with windows, 39.6 MB a query at a time, the same time).
    // PHI-BLAST's: a result's rows are made from its batch's searched query, then carry the
    // result's index (as in `write_custom_tabular`).
    let phi_rows = |window: Range<usize>| -> Result<Vec<PairwiseHit>> {
        let (Some(phi), Some(results)) = (phi.as_ref(), phi_results.as_ref()) else {
            return Ok(Vec::new());
        };
        let mut all = Vec::new();
        for index in window {
            let mut rows = (phi.rows_of_lists)(
                std::slice::from_ref(&results.lists[index]),
                results.searched_queries[index],
            )?;
            for row in &mut rows {
                row.hit.q_idx = index as u32;
            }
            all.extend(rows);
        }
        Ok(all)
    };
    let hit_lists = phi_results
        .as_ref()
        .map_or(hit_lists, |results| &results.lists[..]);
    let mut xml_rows = match phi_results.as_ref() {
        Some(_) => query_rows::QueryRows::new(
            (0..hit_lists.len()).map(|index| index..index + 1).collect(),
            None,
            &phi_rows,
        ),
        None => query_rows::QueryRows::new(
            (0..hit_lists.len()).map(|q_idx| q_idx..q_idx + 1).collect(),
            pairwise_hits.as_deref().map(Vec::as_slice),
            rows_of,
        ),
    };
    match xml2_kind {
        None => blast_xml::write_blastp_xml(
            &xml,
            &mut crate::report::blast_xml::BlastXmlWriter::new(
                reports.x_queries_before_of(format_index),
            ),
            hit_lists,
            &mut xml_rows,
            &mut writer,
            warnings.as_mut(),
            None,
        )?,
        Some(kind) => {
            let mut document = crate::report::blast_xml2::Xml2Writer::for_run(
                kind,
                blastp_xml2_run(
                    args,
                    database.is_some(),
                    subject_records,
                    xml2_call_queries(args, reports, ranges),
                ),
                args.out.as_deref(),
                side_sink.as_ref(),
            );
            // A psiblast round, and a block of EXPERIMENT (LOSAT_X_BPQBLOCK), continues the
            // document of the calls before it and hands its state on (`Xml2Carries`).
            if let Some(carries) = reports.xml2_carries {
                document
                    .document_mut()
                    .resume(carries.xml2.take(format_index));
            }
            // The `Search`es of the held report that the calls before kept, which the call
            // makes or hands on with its own (`held_report::HeldCarries`).
            let mut kept = reports
                .xml2_carries
                .map(|carries| carries.take_kept(format_index));
            // The report loads the database sequence that the scope gives a dropped query
            // (`DroppedFind`): of its texts, LOSAT writes the warning of a short `taxdb.btd`.
            if let (Some(database), Some(warnings)) = (database, warnings.as_mut()) {
                let first = ranges.searched_base;
                for query in first..first + xml.queries.records.len() {
                    if let Some(find) = args.dropped_queries.find(query) {
                        let line = database.short_btd_line(&find.taxids)?;
                        warnings.reads_and_sink().1.write_all(line.as_bytes())?;
                    }
                }
            }
            blast_xml::write_blastp_xml(
                &xml,
                &mut document,
                hit_lists,
                &mut xml_rows,
                &mut writer,
                warnings.as_mut(),
                kept.as_mut(),
            )?;
            if let Some(carries) = reports.xml2_carries {
                carries
                    .xml2
                    .put(format_index, document.document_mut().take_carry());
                carries.put_kept(format_index, kept.unwrap_or_default());
            }
        }
    }
    // Flushed when written, as the other reports are.
    writer.flush()?;
    Ok(())
}

/// psiblast `-phi_pattern`: outfmt 5 of PHI-BLAST's round (`x_PrintStructuredReport` of each
/// occurrence's result, `PrintPhiResult`): each batch's results, one `Iteration` for each
/// occurrence of its query with letters (one without a Seq-align set where nothing is searched),
/// numbered on from the document's results before (`queries_before`, the format's), under the id,
/// title and length of the batch's first query. The document's head is `xml`'s (`write_xml_of`: PHI-BLAST's
/// 1998 reference and `Parameters_pattern`). A searched result's statistics are
/// the pattern's (`Statistics_hsp-len` its minimum length, the search space, the table's Lambda,
/// K and H); its query masks are the query record's (`GetMaskedQueryRegions` of each
/// occurrence). The warnings of a batch's queries come before its results.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2024-2036
#[cold]
fn write_phi_xml(
    view: &ReportView<'_>,
    xml: &blast_xml::BlastpXml<'_>,
    (phi, queries_before): (PhiPairwise<'_>, usize),
    writer: &mut dyn crate::report::ostream::ReportWrite,
    warnings: &mut Option<QueryWarnings<'_>>,
) -> Result<()> {
    use crate::report::pairwise::psiblast_round::phi_round::PhiFooter;
    let ReportView {
        ranges,
        query_records,
        query_frames,
        query_lengths,
        ..
    } = *view;
    let record_masks = query_record_masks(query_frames, &ranges.query_input.placements);
    let mut document = crate::report::blast_xml::BlastXmlWriter::new(queries_before);
    for (batch_index, batch) in phi.call.batches.iter().enumerate() {
        // The batch's posts here; its results read the subjects of its query with letters.
        let mut batch_warnings = QueryWarnings::phi_batch(
            warnings.as_mut(),
            batch.queries.clone(),
            batch.searched,
            &mut *writer,
        )?;
        let search = phi.call.search_of(batch);
        let occ_lists = match search {
            Some(_) => phi.call.occurrence_lists(batch.searched),
            None => &[][..],
        };
        let result_queries = phi.call.result_queries(batch);
        // The HSPs of a result carry its index, which its rows and its `Iteration` read.
        let lists: Vec<Option<BlastpHitList>> = result_queries
            .iter()
            .enumerate()
            .map(|(index, _)| {
                occ_lists.get(index).cloned().flatten().map(|mut list| {
                    for hsp_list in &mut list.hsplist_array {
                        for hsp in &mut hsp_list.hsps {
                            hsp.q_idx = index as u32;
                        }
                    }
                    list
                })
            })
            .collect();
        let records: Vec<FastaRecord> = result_queries
            .iter()
            .map(|&q_idx| query_records[q_idx].clone())
            .collect();
        let lengths: Vec<usize> = result_queries
            .iter()
            .map(|&q_idx| query_lengths[q_idx])
            .collect();
        let placements = crate::blastinput::seq_range::Placements(
            result_queries
                .iter()
                .filter_map(|&q_idx| ranges.query_input.placements.get(q_idx))
                .collect(),
        );
        let names = crate::report::record::QueryNames {
            records: &records,
            searched_lengths: &lengths,
            placements: &placements,
        };
        // The statistics of the batch's first query's context, as its footer
        // (`PhiCall::footer`): none without NCBI's Karlin block or letters in that context.
        let footer = phi.call.footer(batch);
        let stats = result_queries
            .iter()
            .map(|_| match (search, footer) {
                (Some(search), PhiFooter::Searched) => XmlStats {
                    hsp_len: search.pattern.min_match_length as i32,
                    eff_space: search.search_space,
                    kappa: search.karlin.k,
                    lambda: search.karlin.lambda,
                    entropy: search.karlin.h,
                },
                _ => XmlStats::NONE,
            })
            .collect();
        // Each result's messages are those of its batch's query of the same index
        // (`PhiCall::message_queries`), under that query's id.
        let message_queries = phi.call.message_queries(batch);
        let message_records: Vec<FastaRecord> = message_queries
            .iter()
            .map(|&q_idx| query_records[q_idx.unwrap_or(batch.first())].clone())
            .collect();
        let masks = result_queries
            .iter()
            .map(|&q_idx| {
                record_masks
                    .get(q_idx)
                    .into_iter()
                    .flatten()
                    .map(|&(from, to)| crate::report::blast_xml::QueryMask { from, to, frame: 0 })
                    .collect()
            })
            .collect();
        let last = batch_index + 1 == phi.call.batches.len();
        let batch_xml = blast_xml::BlastpXml {
            queries: &names,
            stats,
            messages: message_queries
                .iter()
                .map(|&q_idx| q_idx.map_or_else(Vec::new, |q_idx| phi.messages[q_idx].clone()))
                .collect(),
            message_records: Some(&message_records),
            taxdb_notes: Default::default(),
            masks,
            searched: result_queries
                .iter()
                .map(|&q_idx| search.is_some() && xml.searched[q_idx])
                .collect(),
            epilog: xml.epilog && last,
            stops: xml.stops && last,
            query_scopes: None,
            results: None,
            ..*xml
        };
        let searched = batch.searched;
        let entry_rows = |window: Range<usize>| -> Result<Vec<PairwiseHit>> {
            let mut all = Vec::new();
            for index in window {
                let mut rows = (phi.rows_of_lists)(
                    std::slice::from_ref(&occ_lists.get(index).cloned().flatten()),
                    searched,
                )?;
                for row in &mut rows {
                    row.hit.q_idx = index as u32;
                }
                all.extend(rows);
            }
            Ok(all)
        };
        let mut rows = query_rows::QueryRows::new(
            (0..lists.len()).map(|index| index..index + 1).collect(),
            None,
            &entry_rows,
        );
        blast_xml::write_blastp_xml(
            &batch_xml,
            &mut document,
            &lists,
            &mut rows,
            writer,
            batch_warnings.as_deref_mut(),
            None,
        )?;
    }
    Ok(())
}

/// What the XML2 and JSON documents of blastp's, psiblast's and rpsblast's run need beyond outfmt
/// 5's (`blast_xml2::Xml2Run`): the search's target (a `database`, else the `-subject` records
/// `subject_records`), the gap costs of a gapped search, `cbs` when the composition-based
/// statistics are on (blastxml2_format.cpp:531-546), psiblast's iterative search
/// (`ResolvedBlastpArgs::xml2_program_type`: not PHI-BLAST's), and whether NCBI's formatter dropped
/// its queries (`blast_xml2::queries_dropped`; `fasta_queries`: not the PSSM's query of `-in_pssm`
/// or `-in_msa`; `last_of_batch`: the call's report is made after NCBI drops its batch, a query of
/// the batch's trailing joined run, `BlastpReports::made_after_drop`).
pub(super) fn blastp_xml2_run(
    args: &ResolvedBlastpArgs,
    database: bool,
    subject_records: &[FastaRecord],
    queries: (bool, bool),
) -> crate::report::blast_xml2::Xml2Run {
    let program_type = args.xml2_program_type();
    crate::report::blast_xml2::Xml2Run {
        target: if database {
            crate::report::blast_xml2::Xml2Target::Database
        } else {
            crate::report::blast_xml2::Xml2Target::Subjects(subject_records.len())
        },
        subject_names: if database {
            None
        } else {
            crate::report::blast_xml2::subject_names(
                subject_records.iter().map(FastaRecord::believed),
            )
        },
        gapped: !args.ungapped,
        cbs: match (args.domain_formatter.as_deref(), args.comp_based_stats.mode) {
            // A domain section of `-show_domain_hits` is written by deltablast's formatter.
            (Some(formatter), _) => formatter.cbs,
            // NCBI's formatter has the first options handle's mode: PHI-BLAST's round 1, without
            // composition-based statistics, also in the rounds after it (`phi_report`).
            _ if args.phi_report.is_some() => 0,
            (None, BlastpCompositionMode::NoCompositionBasedStats) => 0,
            (None, BlastpCompositionMode::CompositionBasedStats) => 1,
            (None, BlastpCompositionMode::CompositionMatrixAdjust) => 2,
            (None, BlastpCompositionMode::ForceFullMatrixAdjust) => 3,
        },
        query_gencode: None,
        db_gencode: None,
        program_type,
        query_dropped: xml2_query_dropped(args, database, queries),
    }
}

/// `Xml2Run::query_dropped` of `blastp_xml2_run`'s inputs (`blast_xml2::queries_dropped`): the
/// one rule of the call's XML2 and JSON reports, of the rows that they read (`prefetch_call`: no
/// query found for a subject there) and of the epilog's scope (`epilog_scope_kept`).
pub(super) fn xml2_query_dropped(
    args: &ResolvedBlastpArgs,
    database: bool,
    (fasta_queries, last_of_batch): (bool, bool),
) -> bool {
    crate::report::blast_xml2::queries_dropped(
        !database,
        args.xml2_program_type()
            .is_some_and(crate::report::record::ProgramType::is_iterative),
        fasta_queries,
        last_of_batch,
    )
}

/// The call's queries as `blastp_xml2_run` reads them: whether they are FASTA queries (a psiblast
/// round's query is its run's: a FASTA query, or the PSSM's of `-in_pssm` and `-in_msa`; a later
/// round searches a PSSM of either, `BlastpReports::fasta_queries`), and whether the call's report
/// is made after NCBI drops its batch, where it is in the batch's last report
/// (`BlastpReports::made_after_drop`).
pub(super) fn xml2_call_queries(
    args: &ResolvedBlastpArgs,
    reports: &BlastpReports<'_>,
    ranges: &BlastpRanges<'_>,
) -> (bool, bool) {
    (reports.fasta_queries(args), reports.made_after_drop(ranges))
}

/// The query of the run's epilog, as `blastp_xml2_run` reads it: the run's query (a FASTA query,
/// not psiblast's PSSM query of `-in_pssm` or `-in_msa`), the last of its batch.
pub(super) fn epilog_query(args: &ResolvedBlastpArgs) -> (bool, bool) {
    (args.psi_search.is_none(), true)
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:509-562
/// Whether the epilog makes the run's held report in the scope of its last query batch
/// (`CallReads::epilog_in_scope`): where NCBI's formatter did not drop the queries there
/// (`xml2_query_dropped` of `epilog_query`), as for psiblast's PSSM query, which is added to
/// the scope outside the loop of queries that resets it. The one rule of the epilog's walks (a
/// call's, `report_prep`, and the rounds', `psi_round::write_round_epilogs`); the reset itself
/// follows the loop (`scope_reset_after_batch`).
pub(super) fn epilog_scope_kept(args: &ResolvedBlastpArgs, database: bool) -> bool {
    !xml2_query_dropped(args, database, epilog_query(args))
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:513,533-559
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
/// Whether the scope is reset after each batch of the run's queries (`ResetScopeHistory`,
/// `psi_round::run_queries`): where they are FASTA queries (`epilog_query`), read by the loop of
/// queries whose step resets it whatever the search, `-phi_pattern`'s too; psiblast's PSSM query
/// of `-in_pssm` or `-in_msa` is added to the scope outside that loop and never reset, so the
/// rounds' epilog makes its held report in the last round's scope (`epilog_scope_kept`).
pub(super) fn scope_reset_after_batch(args: &ResolvedBlastpArgs) -> bool {
    epilog_query(args).0
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:562
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2203-2230
/// The end of psiblast's XML2 or JSON document of kind `kind` after the last round of its last
/// query (`PrintEpilog`): the held report of that query's rounds (the state that the rounds'
/// calls handed on, `carry`, `Xml2Carries`, and the `Search`es that they kept, `kept`,
/// `HeldCarries::take_kept`, made with the epilog's answers `made` of `-db`'s walk and the
/// records `made_records` of the queries that the epilog's scope finds for `Hit`s,
/// `held_report::KeptRecords`: the domain sections' `Hit`s write their kept records, which the
/// domain database's walk checked, and none of the `-db` `Hit`s loads where a domain section's
/// `Hit` threw, `made` `None` with `failure`),
/// which fails with `failure` where a `Hit` of it threw there (`HitLoads::held_failure`), then the
/// document's end, with the
/// posts of the held report on the run's diagnostics (`write_document_end`,
/// `held_report::kept_hit_text`). `params` is the run's (`blastp_xml2_run`).
pub(super) fn write_xml2_round_end(
    args: &ResolvedBlastpArgs,
    (kind, params): (
        crate::report::blast_xml2::Xml2Kind,
        crate::report::blast_xml2::Xml2Run,
    ),
    (carry, kept, made, made_records): (
        crate::report::blast_xml2::Xml2Carry,
        Vec<crate::algorithm::blastp::held_report::HeldSearch>,
        Option<&crate::report::db_subject::HeldMade>,
        &[crate::algorithm::blastp::held_report::MadeRecord],
    ),
    (failure, arrival): (
        Option<&crate::ncbi_exception::NcbiException>,
        Option<&crate::report::blast_xml2::HeldArrival>,
    ),
    format: &mut FormatOutput<'_>,
    diagnostics: &mut dyn std::io::Write,
) -> Result<()> {
    use crate::algorithm::blastp::held_report;
    let side_sink = format.sink.side_files().cloned();
    let mut document = crate::report::blast_xml2::Xml2Writer::for_run(
        kind,
        params,
        args.out.as_deref(),
        side_sink.as_ref(),
    );
    document.document_mut().resume(carry);
    let mut buf = Vec::new();
    // NCBI makes the held report at the epilog: its kept `Search`es, with the head of the first
    // one's call and the texts of the lookups that the keeping calls made.
    if let Some(head) = kept.first().map(|search| &*search.run) {
        let none = crate::report::db_subject::HeldMade {
            at: 0,
            hits: Vec::new(),
            answers: Vec::new(),
            thrown: None,
            exception: None,
            made_first: false,
        };
        let run = head.xml_run();
        let mut texts = Vec::new();
        // The made forms here are those of the queries that the epilog's scope finds
        // (`MadeRecord::of_found`), whose names ask the taxonomy database nothing: each posts an
        // empty text on its place.
        let notes = crate::algorithm::common::database::TaxdbNotes::default();
        let mut printer = notes.printer();
        // `-db`'s walk; none where a domain section's `Hit` threw (`failure` without `made`).
        let walks = match made {
            Some(made) => Some([(held_report::HeldOf::Db, made)]),
            None if failure.is_some() => None,
            None => Some([(held_report::HeldOf::Db, &none)]),
        };
        held_report::with_head_params(&mut document, Some(head), |document| {
            held_report::write_held_report(
                (document, &run),
                (
                    &held_report::KeptRecords::of(held_report::HeldOf::Db, made_records),
                    &kept,
                ),
                walks.as_ref().map_or(&[][..], |walks| &walks[..]),
                head.flags,
                &mut buf,
                |hit, written, made| {
                    texts.extend(held_report::kept_hit_text(
                        hit.text.as_ref(),
                        (written, made),
                        (&mut printer, true),
                    )?);
                    Ok(())
                },
            )
        })?;
        document.document_mut().hold_hits(texts);
    }
    if let Some(exception) = failure {
        document.document_mut().fail_held(exception.clone());
    }
    // NCBI makes the held report at the epilog (`Xml2Document::arrive`).
    document.document_mut().arrive(arrival);
    let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
    let written = crate::report::blast_xml::StructuredXml::finish(&mut document, &mut buf);
    let mut warnings = QueryWarnings::of_posts(&[], args.archive.as_ref(), diagnostics);
    crate::report::query_warnings::write_document_end(
        written,
        &buf,
        &mut document,
        args.app.ncbi_name(),
        &mut writer,
        Some(&mut warnings),
    )?;
    writer.flush()?;
    Ok(())
}

/// PHI-BLAST's results as the XML2 and JSON documents write them (`phi_xml_results`), by result.
#[derive(Default)]
struct PhiXmlResults {
    results: Vec<blast_xml::XmlResult>,
    /// The record, length and masks of the query each result shows (its batch's first).
    records: Vec<FastaRecord>,
    lengths: Vec<usize>,
    masks: Vec<Vec<crate::report::blast_xml::QueryMask>>,
    /// The result's hit list (`PhiCall::occurrence_lists`; none for a result without a Seq-align
    /// set) and the batch's searched query, whose values make its rows (`PhiBatch::searched`).
    lists: Vec<Option<BlastpHitList>>,
    searched_queries: Vec<usize>,
    stats: Vec<XmlStats>,
    messages: Vec<Vec<String>>,
    /// The record of the query whose messages the result carries, under whose id they are
    /// (`PhiCall::message_queries`, `BlastpXml::message_records`, as `write_phi_xml`'s).
    message_records: Vec<FastaRecord>,
    /// Whether the result has a Seq-align set (`BlastpXml::searched`).
    searched: Vec<bool>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:263-281
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:303-360
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:72-115
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:546-549
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:1112-1115
/// psiblast `-phi_pattern` with outfmt 13 to 16 (item PS15b-4): the results of PHI-BLAST's call
/// `phi` as the formatter takes them, a batch after another (`PhiCall::result_queries`): one per
/// pattern occurrence of the batch's searched query, each shown as the batch's first query (its
/// record `query_records`, length `query_lengths` and masks `masks`: NCBI gives every result the
/// masks of the batch's first), or, where nothing is searched (`PhiCall::no_statistics`), one per
/// query without a Seq-align set. Result `i` carries the messages of the batch's query `i`
/// (`PhiCall::message_queries`, `PhiPairwise::messages`). Every result's statistics are those of
/// the batch's context 0: the pattern's least match length (NCBI keeps it as the context's length adjustment, `hsp-len`), the
/// pattern's search space and the table's Karlin block (`kappa`, `lambda`, `entropy`); the -1
/// blocks and zeros where that context is not valid (a first query without letters,
/// `PhiBatch::shows_gaps`) or nothing is searched.
#[cold]
#[inline(never)]
fn phi_xml_results(
    phi: &PhiPairwise<'_>,
    query_records: &[FastaRecord],
    query_lengths: &[usize],
    masks: &[Vec<crate::report::blast_xml::QueryMask>],
) -> PhiXmlResults {
    let call = phi.call;
    let mut out = PhiXmlResults::default();
    for batch in &call.batches {
        let search = call.search_of(batch);
        let lists = match search {
            Some(_) => call.occurrence_lists(batch.searched),
            None => &[][..],
        };
        let stats = match search {
            Some(search) if !batch.shows_gaps() => XmlStats {
                // A searched query holds the pattern, so its least match length is below the
                // query's letters (`phi_search::engine`): an `Int4`.
                hsp_len: i32::try_from(search.pattern.min_match_length).unwrap_or(i32::MAX),
                eff_space: search.search_space,
                kappa: search.karlin.k,
                lambda: search.karlin.lambda,
                entropy: search.karlin.h,
            },
            _ => XmlStats::NONE,
        };
        let first = batch.first();
        let message_queries = call.message_queries(batch);
        for (index, query) in call.result_queries(batch).into_iter().enumerate() {
            out.results.push(blast_xml::XmlResult {
                query,
                warned: batch.queries.end,
                searched: batch.searched,
            });
            out.records.push(query_records[query].clone());
            out.lengths.push(query_lengths[query]);
            out.masks.push(masks[first].clone());
            out.lists.push(lists.get(index).cloned().flatten());
            out.searched_queries.push(batch.searched);
            out.stats.push(stats);
            out.messages.push(
                message_queries[index]
                    .and_then(|message_query| phi.messages.get(message_query))
                    .cloned()
                    .unwrap_or_default(),
            );
            out.message_records
                .push(query_records[message_queries[index].unwrap_or(first)].clone());
            out.searched.push(search.is_some());
        }
    }
    out
}

/// PHI-BLAST's outfmt 0 (`write_pairwise`): the call's searches and the rows of a query's hit
/// lists (`rows_of_lists` of `run_call`), which it makes for each occurrence.
#[derive(Clone, Copy)]
pub(super) struct PhiPairwise<'a> {
    pub(super) call: &'a super::phi_hooks::PhiCall,
    #[allow(clippy::type_complexity)]
    pub(super) rows_of_lists:
        &'a dyn Fn(&[Option<BlastpHitList>], usize) -> Result<Vec<PairwiseHit>>,
    /// Each query's messages as PHI-BLAST's report writes them before the query's report
    /// (`report_prep::phi_result_warnings`).
    pub(super) result_warnings: &'a [Vec<u8>],
    /// Each query's messages (`report_prep::phi_query_messages`), which the structured documents
    /// write in the message of each result that carries them (`PhiCall::message_queries`): BLAST
    /// XML's `Iteration_message` (`write_phi_xml`), the XML2 and JSON `message`
    /// (`phi_xml_results`).
    pub(super) messages: &'a [Vec<String>],
}

impl<'a> PhiPairwise<'a> {
    /// The reports of PHI-BLAST's call `call` (`None` without a pattern) with its queries'
    /// messages `messages` and their warnings `result_warnings` (`None` likewise).
    #[allow(clippy::type_complexity)]
    pub(super) fn of(
        call: Option<&'a super::phi_hooks::PhiCall>,
        rows_of_lists: &'a dyn Fn(&[Option<BlastpHitList>], usize) -> Result<Vec<PairwiseHit>>,
        (messages, result_warnings): (Option<&'a [Vec<String>]>, Option<&'a [Vec<u8>]>),
    ) -> Option<Self> {
        call.zip(messages.zip(result_warnings))
            .map(|(call, (messages, result_warnings))| Self {
                call,
                rows_of_lists,
                result_warnings,
                messages,
            })
    }
}

/// psiblast `-phi_pattern` (items PS8a, PS8b, PS15b-4): the report of format `outfmt` of
/// PHI-BLAST's call `phi`: outfmt 0 to 4 (`write_pairwise`), 5 (`write_phi_xml`), the XML2 and
/// JSON documents of outfmt 13 to 16 (`write_xml_of` of the call's results, `phi_xml_results`),
/// the custom tabular reports and 18 (`write_custom_tabular`), outfmt 6 and 7 (`write_phi_text`),
/// 11 (`write_phi_archive_round`), and NCBI's engine error of outfmt 8, 9 and 12, whose Seq-annot
/// writer does not take the program (`ProgramNameToEnum`), at the first result with an alignment;
/// a call without one (no hit, or without NCBI's Karlin block, `PhiCall::no_statistics`) writes
/// nothing, and no error.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1658-1664
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:690-706
#[allow(clippy::too_many_arguments)]
pub(super) fn write_phi_report(
    view: &ReportView<'_>,
    (outfmt, format_index): (BlastpReport, usize),
    phi: PhiPairwise<'_>,
    format: &mut FormatOutput<'_>,
    (warnings, probe, side_sink): (
        &mut Option<QueryWarnings<'_>>,
        &mut Option<FormatProbe<'_>>,
        &Option<SideFileSink>,
    ),
    query_stats: &impl Fn() -> Vec<XmlStats>,
    rows_of: &impl Fn(Range<usize>) -> Result<Vec<PairwiseHit>>,
) -> Result<()> {
    match outfmt {
        BlastpReport::Xml | BlastpReport::Xml2(_) => write_xml_of::<true>(
            view,
            (outfmt, format_index),
            format,
            warnings,
            side_sink,
            query_stats,
            rows_of,
            Some(phi),
        ),
        BlastpReport::Pairwise(pairwise) => {
            write_pairwise(view, pairwise, format, warnings, probe, rows_of, Some(phi))
        }
        BlastpReport::CustomTabular(spec) => {
            write_custom_tabular(view, spec, format, warnings, probe, rows_of, Some(phi))
        }
        BlastpReport::Text(text) => write_phi_text(
            view,
            phi.call,
            phi.result_warnings,
            text,
            format,
            warnings,
            probe,
        ),
        BlastpReport::Seqalign(_) => {
            let aligned = view.hit_lists.iter().flatten().any(|list| {
                list.hsplist_array
                    .iter()
                    .take(list.hsplist_count)
                    .any(|hsp_list| !hsp_list.hsps.is_empty())
            });
            match aligned {
                false => Ok(()),
                true => Err(crate::blastinput::app::engine_error(
                    "Program type 'phiblastp' not supported",
                )),
            }
        }
        BlastpReport::Archive => {
            write_phi_archive_round(view, phi, format, warnings, probe, rows_of)
        }
    }
}

/// psiblast `-phi_pattern` with outfmt 11 (item PS8b): PHI-BLAST's round is not written as an
/// archive (`PrintPhiResult` writes the structured formats only, and the archive is none of them),
/// but as its outfmt 0 report (`write_pairwise`) without the prolog and the epilog, which NCBI's
/// formatter writes for no archive. The subjects that it shows are those of the final lists,
/// whose titles are checked first, as the loop over the formats checks a pairwise format's
/// (`check_pairwise_shown_titles`). The rounds after it write their archives (`write_archive`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2024-2037
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:360-361
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2237-2238
#[cold]
#[inline(never)]
fn write_phi_archive_round(
    view: &ReportView<'_>,
    phi: PhiPairwise<'_>,
    format: &mut FormatOutput<'_>,
    warnings: &mut Option<QueryWarnings<'_>>,
    probe: &mut Option<FormatProbe<'_>>,
    rows_of: &impl Fn(Range<usize>) -> Result<Vec<PairwiseHit>>,
) -> Result<()> {
    let pairwise = crate::report::pairwise::PairwiseView::Pairwise;
    let shown: BTreeSet<usize> = view
        .hit_lists
        .iter()
        .flatten()
        .flat_map(|hit_list| hit_list.hsplist_array.iter().take(hit_list.hsplist_count))
        .flat_map(|hsp_list| &hsp_list.hsps)
        .map(|hsp| hsp.s_idx as usize)
        .collect();
    super::check_pairwise_shown_titles(view, pairwise, rows_of, &shown)?;
    let reports = super::BlastpReports {
        x_prolog: false,
        epilog: false,
        ..*view.reports
    };
    let view = ReportView {
        reports: &reports,
        ..*view
    };
    write_pairwise(&view, pairwise, format, warnings, probe, rows_of, Some(phi))
}

/// Outfmt 0 to 4: the pairwise report of the queries (`write_blastp_pairwise_window`), or psiblast's
/// round report (`psiblast_round::write_psiblast_round_report`), a window of queries at a time
/// (`query_rows::row_windows`); outfmt 1 to 4 read the sequences and their masks
/// (`anchored::AnchoredSequences`). The loop over the formats has checked the titles of the
/// subjects that it shows (`check_pairwise_shown_titles`). `view` is the report's layout (`BlastpReport::Pairwise`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1539-1541
/// `CBlastFormat::PrintOneResultSet`'s descriptions, then its alignments
/// (`CDisplaySeqalign::DisplaySeqalign`, :1585) and the query's footer (`x_PrintOneQueryFooter`,
/// :1589).
pub(super) fn write_pairwise(
    report_view: &ReportView<'_>,
    view: PairwiseView,
    format: &mut FormatOutput<'_>,
    warnings: &mut Option<QueryWarnings<'_>>,
    probe: &mut Option<FormatProbe<'_>>,
    rows_of: &impl Fn(Range<usize>) -> Result<Vec<PairwiseHit>>,
    phi: Option<PhiPairwise<'_>>,
) -> Result<()> {
    let ReportView {
        args,
        reports,
        ranges,
        query_records,
        query_titles,
        query_lengths,
        query_valid,
        query_batch_skipped,
        contexts,
        report_contexts,
        gapped_params,
        gapped_gumbel,
        search_spaces,
        exact_search_spaces,
        database,
        listed_subjects,
        listed_parsed,
        listed_sources,
        pairwise_database,
        subject_input_label,
        shown_num_sequences,
        shown_total_letters,
        subjects,
        subject_records,
        subject_titles,
        shown_subjects,
        hit_lists,
        pairwise_hits,
        psi_found_before,
        rps_gapped_k,
        blastp_parallel_pool,
        hit_loads,
        prolog_only,
        ..
    } = *report_view;
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:68,71,90-92
    let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
    // NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:187
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:246-248
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2938-2958
    // (`line_length`: `-line_length`, else 60; 60 too where the report is in a BLAST archive,
    // whose number is above 4: PHI-BLAST's round and deltablast's domain section. `args.sort`:
    // blastp's `-sorthits` and `-sorthsps`, none for psiblast and rpsblast.)
    // Outfmt 1 to 4 sort by `-sorthits` as outfmt 0 and read no `-sorthsps`
    // (`PairwiseView::report_sort`).
    let pairwise_config = PairwiseConfig {
        line_length: args
            .formatting
            .of_format(crate::blastinput::app::parse_formatting_string(format.outfmt)?.number)
            .line_length(),
        show_frame: false,
        program: args.report_program().to_string(),
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:261-283
        // The formatter's matrix (deltablast's `-matrix` in a domain section of
        // `-show_domain_hits`, `ResolvedBlastpArgs::shown_matrix`).
        protein_matrix: args.shown_matrix(),
        sort: view.report_sort(args.sort),
        view,
        html: args.html.as_ref().map(|links| {
            let report = crate::report::html_ids::HtmlReport::new(
                links,
                listed_subjects.as_ref().zip(database).into_iter().flat_map(
                    |(listed, database)| {
                        listed
                            .ordinals
                            .iter()
                            .map(move |&o| database.oid_map().oid(o))
                    },
                ),
            );
            if database.is_none() {
                report.with_subject_ids(
                    subject_records
                        .iter()
                        .map(|record| record.local_id.as_bytes().to_vec()),
                )
            } else {
                report
            }
        }),
        // psiblast's PSSM query of the molecule `other` (`PsiSearch::query_other_coding`).
        unreadable_query: args
            .psi_search
            .as_ref()
            .and_then(|search| search.query_other_coding)
            .map(|_| crate::report::pairwise::UnreadableQuery {
                oids: listed_subjects
                    .as_ref()
                    .zip(database)
                    .map(|(listed, database)| {
                        let oids = database.oid_map();
                        listed
                            .ordinals
                            .iter()
                            .map(|&ordinal| oids.oid(ordinal).get())
                            .collect()
                    }),
                program: args.report_program().to_ascii_uppercase().into(),
            }),
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:369-373
        // deltablast's report of a query's domain search (`-show_domain_hits`).
        section: args
            .domain_formatter
            .as_ref()
            .map(|_| crate::report::pairwise::SectionHeading::DomainSearch),
        unconverted: None,
        global: false,
        table_values: Vec::new(),
        seq_scores: Vec::new(),
        row_ranges: Vec::new(),
        strandless_query_rows: Vec::new(),
        unlettered_segments: Vec::new(),
        seq_align_ids: Vec::new(),
        sorted_hits_stand: false,
        rows_nucleotide: None,
    };
    // psiblast `-in_pssm`: the footer prints the PSSM's `kbp_psi` and `kbp_gap_psi`
    // (the file's values).
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:451-467
    let psi_report_karlin = args
        .psi_search
        .as_deref()
        .map(|psi| pssm_hooks::report_karlin(args, psi, contexts, &gapped_params));
    // The titles are written as bytes by query index (`query_titles`);
    // `query_name` stays empty (`BlastpPairwiseQuery` is BLASTX's too).
    let mut pairwise_queries: Vec<BlastpPairwiseQuery> = query_lengths
        .iter()
        .enumerate()
        .map(|(q_idx, &query_length)| BlastpPairwiseQuery {
            query_name: Vec::new(),
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:742-744
            // The query record's length, also with `-query_loc`.
            query_length: ranges.query_input.placements.length(q_idx, query_length),
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:87,100
            ungapped_karlin: psi_report_karlin
                .map_or(contexts[q_idx].karlin_params, |karlin| karlin.ungapped),
            // NCBI's `Int8` (`exact_search_spaces`; `None` only where the
            // subjects have no letters, a space of 0).
            effective_search_space: exact_search_spaces[q_idx]
                .unwrap_or(search_spaces[q_idx].effective_space.round() as i64),
            valid: query_valid[q_idx],
            batch_skipped: query_batch_skipped[q_idx],
        })
        .collect();
    // A query whose ids repeat an earlier record's shows the length of that record, whose Bioseq
    // the scope finds (`RepeatQuery`).
    let call_queries = pairwise_queries.len();
    crate::blastinput::query_batch::fix_call_repeats(
        reports.query_scopes,
        call_queries,
        |q_idx, repeat| pairwise_queries[q_idx].query_length = repeat.first_length,
    );
    let mut pairwise_report = BlastpPairwiseReport {
        version: crate::wording::REPORT_VERSION.to_string(),
        database_name: crate::report::pairwise::scan_mode_definition_bytes(subject_input_label),
        database_num_sequences: shown_num_sequences,
        database_total_letters: shown_total_letters,
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2267
        // Matrix name from `GetMatrixName`, as typed.
        matrix_name: Some(args.shown_matrix_bytes().to_vec()),
        gap_open: args.shown_gap_costs().0,
        gap_extend: args.shown_gap_costs().1,
        word_threshold: args.threshold,
        window_size: args.window_size,
        gapped_karlin: psi_report_karlin.map_or(gapped_params, |karlin| karlin.gapped),
        gumbel: gapped_gumbel,
        gapped: !args.ungapped,
        show_linked_set_size: false,
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2910-2927: 500 descriptions and 250 alignments,
        // or the -num_descriptions / -num_alignments / -max_target_seqs values
        // (`ReportCounts`).
        num_descriptions: args.num_descriptions,
        num_alignments: args.num_alignments,
        ancillary: None,
    };
    // PHI-BLAST: the footers' Karlin blocks and search spaces are the pattern's.
    if let Some(phi) = phi.as_ref() {
        super::phi_hooks::phi_footers(phi.call, &mut pairwise_queries, &mut pairwise_report);
    }
    // The query masks that the rows show in lower case.
    let row_masks = report_view.row_masks();
    let query_masks = row_masks.of_queries(false);
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411
    // The windows of queries whose rows are made and written together
    // (`query_rows::row_windows`); one window of every query when the rows were
    // made up front (`rows_up_front`). Without a query, the prolog and the epilog.
    // EXPERIMENT (LOSAT_X_PAIRWISEPAR): the queries' parts formatted on the
    // search's pool after the search (`report::x_pairwise_par`); with
    // LOSAT_X_BPLKPAHEAD the next block's lookup build may still run on it.
    let x_pool = crate::report::x_pairwise_par::pool(blastp_parallel_pool);
    let mut windows = match pairwise_hits {
        _ if prolog_only => Vec::new(),
        Some(_) => vec![0..pairwise_queries.len()],
        None => query_rows::row_windows(
            hit_lists,
            pairwise_queries.len(),
            x_pool,
            pairwise_config.line_length,
        ),
    };
    if windows.is_empty() {
        windows.push(0..0);
    }
    for window in windows {
        // PHI-BLAST: each batch's report of its occurrences' rows (`write_phi_window`); the
        // epilog after the loop.
        if let Some(phi) = phi.as_ref() {
            write_phi_window(
                report_view,
                phi,
                window,
                &mut writer,
                (&pairwise_config, &pairwise_queries, &pairwise_report),
                probe,
                warnings,
            )?;
            continue;
        }
        let mut rows: std::borrow::Cow<'_, [PairwiseHit]> = match pairwise_hits.as_deref() {
            Some(hits) => std::borrow::Cow::Borrowed(hits.as_slice()),
            None => std::borrow::Cow::Owned(rows_of(window.clone())?),
        };
        let db_subject_masks = row_masks.of_database(&rows)?;
        // Outfmt 1 to 4: the sections read the sequences and their masks
        // (`anchored`), not the rows' letters.
        let anchored_sequences =
            (view != crate::report::pairwise::PairwiseView::Pairwise).then(|| {
                anchored::AnchoredSequences {
                    own_records: args.shows_own_records(),
                    contexts: report_contexts,
                    queries: ShownQueries::of(query_records, args, None),
                    query_placements: &ranges.query_input.placements,
                    subjects,
                    shown_subjects,
                    held: report_view.held,
                    subject_placements: ranges.subject_placements,
                    names: report_view.subject_names(),
                    subject_seen: report_view.subject_seen,
                    show_gis: args.show_gis,
                    query_masks: query_masks.as_deref(),
                    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1581-1584
                    // A masked database search's masks, with `-lcase_masking` too (rows
                    // `db.dbmaskp.own.lcase.*`); else the subject records' lower case.
                    subject_masks: db_subject_masks
                        .clone()
                        .unwrap_or_else(|| row_masks.of_records(&rows)),
                }
            });
        // Under `-html` the rows' masks of each HSP (`HtmlRowMasks`, the spans of outfmt 0).
        let mut html_masks = None;
        if anchored_sequences.is_none()
            && (query_masks.is_some() || args.lcase_masking || db_subject_masks.is_some())
        {
            // `-lcase_masking`: the subject rows show their records' lower case too; a masked
            // database search, its masks.
            let lcase_masks = row_masks.of_records(&rows);
            let no_masks = Default::default();
            html_masks = args.html.is_some().then(Vec::new);
            row_masks.lower(
                rows.to_mut(),
                query_masks.as_deref(),
                [&lcase_masks, db_subject_masks.as_ref().unwrap_or(&no_masks)],
                html_masks.as_mut(),
            )?;
        }
        // psiblast's rounds: the round's report (`psiblast_round`), without the
        // epilog.
        if let Some(io) = reports.psi_round.filter(|io| !io.silent) {
            crate::report::pairwise::psiblast_round::write_psiblast_round_report(
                &rows,
                window,
                &mut writer,
                &pairwise_config,
                &pairwise_queries,
                query_titles,
                subject_titles,
                listed_parsed,
                listed_sources,
                // A search's HSPs skip none (`BlastpSections::subject_oids`).
                None,
                hit_loads,
                &pairwise_report,
                pairwise_database.as_ref(),
                probe.as_mut(),
                warnings.as_mut(),
                crate::report::pairwise::psiblast_round::ReportRound {
                    number: io.state.number(),
                    found_before: psi_found_before
                        .as_ref()
                        .map(|found| found.found.as_slice()),
                },
                anchored_sequences.as_ref().map(|sequences| {
                    sequences as &dyn crate::report::query_anchored::ReportSequences
                }),
                report_view.held.found_records(),
            )
            .map_err(crate::cli::NativeError::of_writer)?;
            continue;
        }
        write_blastp_pairwise_window(
            &rows,
            window,
            &mut writer,
            &pairwise_config,
            &pairwise_queries,
            query_titles,
            subject_titles,
            listed_parsed,
            listed_sources,
            // A search's HSPs skip none (`BlastpSections::subject_oids`).
            None,
            &pairwise_report,
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:115-120
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:462-470
            // rpsblast: the gapped K of the RPS traceback (`rps_hooks::rps_search`). A deltablast
            // `-show_domain_hits` section prints `kbp_gap_psi` in its outfmt 0 footer (the table's
            // block, copied by `BlastSetup_ScoreBlkInit`), not the RPS traceback's `kbp_gap_std`.
            args.domain_formatter
                .is_none()
                .then_some(rps_gapped_k.as_deref())
                .flatten(),
            pairwise_database.as_ref(),
            probe.as_mut(),
            warnings.as_mut(),
            reports.epilog && !prolog_only,
            x_pool,
            anchored_sequences
                .as_ref()
                .map(|sequences| sequences as &dyn crate::report::query_anchored::ReportSequences),
            html_masks.as_deref(),
            hit_loads,
            // The found queries' records in their subjects' places (line RG item X7-3).
            report_view.held.found_records(),
        )
        // A subject whose load throws may end the run there (`x_pairwise_par::alignment_end`).
        .map_err(crate::cli::NativeError::of_writer)?;
    }
    // PHI-BLAST: psiblast's epilog after the last query (`PrintEpilog`).
    if phi.is_some() && reports.epilog && !prolog_only {
        crate::report::pairwise::psiblast_round::write_psiblast_epilog(
            &mut writer,
            &pairwise_report,
            pairwise_database.as_ref(),
            args.html.is_some(),
        )
        .map_err(crate::cli::NativeError::of_writer)?;
    }
    Ok(())
}

/// psiblast `-phi_pattern`: the outfmt 0 to 4 reports of the window `window` of queries
/// (`write_pairwise`'s; the prolog is the run's, before the search: `write_pairwise_prologs`):
/// each batch's report of its occurrences' rows (`phi_round`). Its results carry the query's masks (each occurrence's
/// `GetMaskedQueryRegions`, shown in lower case: `query_record_masks`), unlike psiblast's other
/// rounds (`result_query_masks`), and no subject's masks: NCBI's PHI-BLAST report sets none (no
/// `SetSubjectMasks`, so `-lcase_masking` shows a subject's letters in upper case). Outfmt 1 to 4
/// read the sequences and those masks (`anchored::AnchoredSequences`).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2155-2187
#[cold]
#[allow(clippy::too_many_arguments)]
fn write_phi_window(
    report_view: &ReportView<'_>,
    phi: &PhiPairwise<'_>,
    window: Range<usize>,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    (pairwise_config, pairwise_queries, pairwise_report): (
        &crate::report::pairwise::PairwiseConfig,
        &[BlastpPairwiseQuery],
        &BlastpPairwiseReport,
    ),
    probe: &mut Option<FormatProbe<'_>>,
    warnings: &mut Option<QueryWarnings<'_>>,
) -> Result<()> {
    let ReportView {
        args,
        ranges,
        query_records,
        query_titles,
        report_contexts,
        listed_parsed,
        listed_sources,
        pairwise_database,
        subjects,
        subject_titles,
        shown_subjects,
        hit_loads,
        ..
    } = *report_view;
    let row_masks = report_view.row_masks();
    let phi_query_masks = row_masks.of_queries(true);
    // The report's sequences: the query-anchored sections' (outfmt 1 to 4), and outfmt 0's test
    // of a subject's Seq-id against the query's (`phi_round::PatternRow::subject_matches`).
    let report_sequences = anchored::AnchoredSequences {
        own_records: args.shows_own_records(),
        contexts: report_contexts,
        queries: ShownQueries::of(query_records, args, None),
        query_placements: &ranges.query_input.placements,
        subjects,
        shown_subjects,
        held: report_view.held,
        subject_placements: ranges.subject_placements,
        names: report_view.subject_names(),
        subject_seen: report_view.subject_seen,
        show_gis: args.show_gis,
        query_masks: phi_query_masks.as_deref(),
        subject_masks: Default::default(),
    };
    use crate::report::pairwise::psiblast_round::phi_round;
    for q_idx in window {
        // A batch's report is headed by its first query (`PhiBatch`).
        let Some(batch) = phi.call.batch_at(q_idx) else {
            continue;
        };
        // Without NCBI's Karlin block no query is searched (`PhiCall::no_statistics`): the
        // report has no pattern block and no hits.
        let search = phi.call.search_of(batch);
        let occurrences = search.map_or(&[][..], |search| &search.occurrences[..]);
        let occ_lists = phi.call.occurrence_lists(batch.searched);
        let mut occurrence_hits = Vec::with_capacity(occurrences.len());
        for occurrence in 0..occurrences.len() {
            let mut rows = match occ_lists.get(occurrence) {
                Some(slot @ Some(_)) => {
                    (phi.rows_of_lists)(std::slice::from_ref(slot), batch.searched)?
                }
                _ => Vec::new(),
            };
            // The rows' query masks as the other reports' (`set_row_masks`); as psiblast's
            // rounds, no spans are kept.
            if let Some(query_masks) = phi_query_masks.as_deref() {
                if !rows.is_empty() {
                    let no_masks = Default::default();
                    row_masks.lower(&mut rows, Some(query_masks), [&no_masks, &no_masks], None)?;
                }
            }
            occurrence_hits.push(rows);
        }
        let info = search.map(|search| phi_round::PhiQueryInfo {
            text: &search.pattern.text,
            probability: search.pattern.probability,
            occurrences: occurrences
                .iter()
                .map(|occurrence| (occurrence.offset as u32, occurrence.length as u32))
                .collect(),
        });
        // The batch's posts here; its results read the subjects of its query with letters.
        let mut batch_warnings = QueryWarnings::phi_batch(
            warnings.as_mut(),
            batch.queries.clone(),
            batch.searched,
            &mut *writer,
        )?;
        // The report numbers the batch's HSPs from 0; the call's hit list has the batches before
        // first (`PhiCall::first_hsp`).
        FormatProbe::from_hsp(probe.as_mut(), phi.call.first_hsp(batch, 0), |probe| {
            phi_round::write_phi_round_report(
                &occurrence_hits,
                batch.first(),
                &phi.call.result_warnings(batch, phi.result_warnings),
                info.as_ref(),
                phi.call.footer(batch),
                writer,
                pairwise_config,
                pairwise_queries,
                query_titles,
                subject_titles,
                listed_parsed,
                listed_sources,
                hit_loads,
                pairwise_report,
                pairwise_database.as_ref(),
                probe,
                batch_warnings.as_deref_mut(),
                &report_sequences,
                report_view.held.found_records(),
            )
        })
        .map_err(crate::cli::NativeError::of_writer)?;
    }
    Ok(())
}

/// The tabular reports with a field list or a delimiter and outfmt 10 and 20
/// (`tabular::write_blastp_tabular`), and the organism report of outfmt 18
/// (`tabular::write_blastp_tax_report`), into the format's stream: the taxonomy and the names that
/// their fields show are read before the report's first byte, and the rows of the HSPs a window of
/// queries at a time where a field shows them (`rows_of`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:782-785
///
/// The organism report of outfmt 18 is NCBI's `CBlastFormat::x_PrintTaxReport`:
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:873-874
pub(super) fn write_custom_tabular(
    view: &ReportView<'_>,
    spec: &'static TabularSpec,
    format: &mut FormatOutput<'_>,
    warnings: &mut Option<QueryWarnings<'_>>,
    probe: &mut Option<FormatProbe<'_>>,
    rows_of: &impl Fn(Range<usize>) -> Result<Vec<PairwiseHit>>,
    phi: Option<PhiPairwise<'_>>,
) -> Result<()> {
    let ReportView {
        args,
        reports,
        ranges,
        query_records,
        query_ids,
        query_titles,
        query_lengths,
        database,
        listed_subjects,
        listed_titles,
        listed_parsed,
        listed_sources,
        subjects,
        subject_records,
        subject_ids,
        subject_accessions,
        subject_stitles,
        hit_lists,
        engine_counts,
        pairwise_hits,
        psiblast_hits_found,
        no_alignment_set,
        context,
        x_rows_pool,
        ..
    } = *view;
    // The tabular reports with a field list or a delimiter, and outfmt 10 and 20
    // (`tabular`); never the default 6 and 7 below. The format's stream as the sink
    // opens it (`cli::NcbiOstream::sink`): the organism report's.
    let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
    let needs = spec.needs();
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-842
    // `slen` is the length of the subject's Bioseq: the whole record with
    // `-subject_loc`, as the outfmt 0 `Length=` line.
    let subject_length = |s_idx: usize| {
        ranges.subject_placements.length(
            s_idx,
            view.held.length(
                s_idx,
                subjects.get(s_idx).map_or(0, |subject| subject.aa_len),
            ),
        )
    };
    // The taxids of the reported database sequences where a field shows them, and
    // the taxonomy database's names that the rows look up (read before the report's
    // first byte, so that their refusals come before it).
    let taxonomy = match (listed_titles.as_ref(), database) {
        (Some(titles), Some(database)) if needs.taxonomy => {
            titles.tabular_taxonomy(database, hit_lists, (view.hit_loads, view.scoped_records))?
        }
        _ => Vec::new(),
    };
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:601-635
    // The rows of a query Bioseq that the scope finds for a reported sequence look up the
    // taxids of its descriptors (a PSSM query's BioSource or Org-ref,
    // `FoundBioseq::taxonomy`) as those of a database sequence: asked with them.
    let found_taxonomy: Vec<_> = match listed_titles.as_ref() {
        Some(titles) if needs.taxonomy && database.is_some() => titles
            .seen()
            .taxonomies()
            .filter(|found| found.taxid != 0 || !found.taxids.is_empty())
            .cloned()
            .collect(),
        _ => Vec::new(),
    };
    // The taxids of the holders that the reports of some query batches only write for a subject
    // (line DBID hlb 2c-tax): their rows look the holder's names up
    // (`TabularSubjects::values_for`).
    // None (no heap) in a call without such a holder, and for the organism report (outfmt 18),
    // which looks each taxid up itself (`database::tabular_names` does not read them).
    let held_taxonomy: Vec<crate::report::tabular::TabularTaxonomy> = if needs.taxonomy_names
        && spec.kind != crate::report::tabular::TabularKind::TaxReport
        && !view.scoped_records.is_empty()
    {
        view.scoped_records
            .iter()
            .map(|(_, _, bioseq)| {
                crate::report::tabular::TabularTaxonomy::of_deflines(bioseq.record.deflines())
            })
            .collect()
    } else {
        Vec::new()
    };
    // A `-subject` search's organism report (outfmt 18) looks names up in the run's
    // database.
    let names = match database {
        Some(database) => database.tabular_names(
            spec,
            taxonomy.iter().chain(&found_taxonomy).chain(&held_taxonomy),
            args.formatter_app().name(),
        )?,
        None => args
            .subject_taxdb
            .as_ref()
            .map(|taxdb| taxdb.report_names(Some(args.formatter_app().name()))),
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
    // deltablast's `-show_domain_hits` domain database, whose loader NCBI's scope asks before
    // `-db`'s for the length of a subject by its Seq-align id where the scope holds no Bioseq for
    // it, in every row that prints that length alone (`TabularSpec::light_length`), whether the
    // subject's load throws or not: the main calls' (`args.delta`); and a domain
    // section's own database, which NCBI formats with the main search's scope, with `-db` as its
    // next loader (`DomainResults::scope_next`; none where `-rpsdb` names `-db`). Its lookups open
    // at the first such subject, once for the call.
    let scope_domain = args
        .delta
        .as_deref()
        .filter(|_| spec.light_length())
        .and_then(super::DeltaRun::scope_domain);
    let section_next = reports
        .domain_results
        .and_then(|results| results.scope_next)
        .filter(|_| spec.light_length());
    let caught = crate::report::query_bioseq::CaughtLength::of(
        match (scope_domain.as_deref(), section_next) {
            (Some(side), _) => Some(side.database().seqdb()),
            (None, Some(_)) => database.map(|database| database.seqdb()),
            (None, None) => None,
        },
    );
    // The prefetch of `-db` that runs in the batch's scope before a domain section with one
    // round (`DomainResults::db_read`; unknown where no `-db` call of the section's query follows
    // it); none before a section with rounds, formatted before its batch's `-db` prefetch
    // (`DomainResults::before_prefetch`), or a `-db` report, whose prefetch of `-db` is its own.
    // Before a `-db` report with one round and domain sections, the prefetch of the batch's
    // domain results runs (`PsiRoundIo::domain_loads`), which its rows take by the Seq-id.
    let before = match reports.domain_results {
        Some(domain) if !domain.before_prefetch => domain.db_read.map_or(
            crate::report::query_bioseq::PrefetchBefore::Unknown,
            crate::report::query_bioseq::PrefetchBefore::Db,
        ),
        _ => crate::report::query_bioseq::PrefetchBefore::None,
    };
    let domain_loads = reports
        .psi_round
        .filter(|_| reports.domain_results.is_none())
        .and_then(|io| io.domain_loads.as_deref());
    // The holders that the reports of some query batches only write for a subject, by the pair
    // of a query of those batches and the subject (line DBID hlb).
    let batch_length = |q_idx: usize, s_idx: usize| Some(view.held.batch_holder(q_idx, s_idx)?.1);
    let tabular_subjects = match (listed_subjects.as_ref(), database) {
        (Some(listed), Some(database)) => tabular::TabularSubjects::Database {
            ids: subject_ids,
            accessions: subject_accessions,
            ordinals: &listed.ordinals,
            oids: database.oid_map(),
            titles: subject_stitles,
            parsed: listed_parsed,
            sources: listed_sources,
            length: &subject_length,
            taxonomy: &taxonomy,
            loads: view.hit_loads,
            caught: &caught,
            // The union of the earlier rounds' sets, in a round after one with a set
            // (`psi_found_before`), which a row looks its subject up in where that decides.
            pssm_read: view
                .psi_found_before
                .as_ref()
                .and(reports.psi_round)
                .map(|io| io.state.ever_found()),
            before,
            domain_loads,
            seen: listed_titles
                .as_ref()
                .map_or_else(Default::default, database::ListedTitles::seen),
            held: view.held.reads_pairs().then_some((
                view.held.found_records(),
                &batch_length as &dyn Fn(_, _) -> _,
            )),
            rows_query: None,
        },
        _ => tabular::TabularSubjects::Records {
            records: subject_records,
            ids: subject_ids,
            accessions: subject_accessions,
            parsed: listed_parsed,
            length: &subject_length,
            seen: view.subject_seen,
        },
    };
    let program_version = format!(
        "{} {}",
        args.report_program().to_uppercase(),
        crate::wording::REPORT_VERSION
    );
    // Without `-query_loc`, the lengths that the rows show in a call with a query whose ids
    // repeat an earlier record of another length (`query_batch::shown_lengths`); `None` in a call
    // without one.
    let repeat_lengths = match ranges.query_input.range_length {
        Some(_) => None,
        None => {
            match crate::blastinput::query_batch::shown_lengths(reports.query_scopes, query_lengths)
            {
                std::borrow::Cow::Borrowed(_) => None,
                std::borrow::Cow::Owned(shown) => Some(shown),
            }
        }
    };
    let tab = tabular::BlastpTabular {
        spec,
        app: args.app,
        program: args.program_name(),
        formatter_app: args.formatter_app(),
        program_version: &program_version,
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1458
        // psiblast's round (`psi_round`), 1 outside the rounds.
        iteration: report_iteration(args, reports),
        matrix: args.shown_matrix(),
        query_ids,
        query_records,
        query_titles,
        searched_lengths: query_lengths,
        range_length: ranges.query_input.range_length,
        repeat_lengths: repeat_lengths.as_deref(),
        ungapped: args.ungapped,
        database: context
            .database_name
            .as_deref()
            .or(context.subject_name.as_deref())
            .unwrap_or_default(),
        subjects: tabular_subjects,
        unsearched: no_alignment_set,
        hits_found: psiblast_hits_found.as_deref(),
        epilog: reports
            .epilog
            .then_some(reports.x_queries_before + query_titles.len()),
        taxdb_found: match database {
            Some(database) => database.taxdb_found(),
            None => args.subject_taxdb_found,
        },
        names: names.as_ref(),
        engine_counts,
        occurrences_of: None,
        query_other_coding: args
            .psi_search
            .as_ref()
            .and_then(|search| search.query_other_coding),
    };
    // Outfmt 18, the organism report: the `Query=` block shows the query record's
    // length, also with `-query_loc` (as outfmt 0's, `pairwise_queries`).
    if spec.kind == crate::report::tabular::TabularKind::TaxReport {
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:874-888
        let mut record_lengths: Vec<usize> = query_lengths
            .iter()
            .enumerate()
            .map(|(q_idx, &length)| ranges.query_input.placements.length(q_idx, length))
            .collect();
        // A query whose ids repeat an earlier record's shows that record's length (`RepeatQuery`).
        let call_queries = record_lengths.len();
        crate::blastinput::query_batch::fix_call_repeats(
            reports.query_scopes,
            call_queries,
            |q_idx, repeat| record_lengths[q_idx] = repeat.first_length,
        );
        // PHI-BLAST: each batch's caption, then the report of each occurrence.
        if let Some(phi) = phi.as_ref() {
            let batches = phi_tax_batches(phi);
            tabular::write_phi_tax_report(
                &tab,
                &record_lengths,
                &batches,
                &mut writer,
                warnings.as_mut(),
                args.is_html,
                phi.call.no_statistics.as_deref(),
            )?;
            writer.flush()?;
            return Ok(());
        }
        tabular::write_blastp_tax_report(
            &tab,
            &record_lengths,
            hit_lists,
            &mut writer,
            warnings.as_mut(),
            args.is_html,
        )?;
        writer.flush()?;
        return Ok(());
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2039-2057
    // PHI-BLAST (`-phi_pattern`): each batch's messages (`PhiCall::result_warnings`), then the
    // tabular report of each of its occurrences in turn (`write_phi_text`), each as a report of
    // its own (the values of the batch's first query repeated for each of its occurrences, the
    // rows its query with letters', `PhiBatch`; without NCBI's Karlin block one result without a
    // Seq-align set); outfmt 7's last line counts 0 queries (outfmt 20's line of the field names
    // came before the search, `write_pairwise_prologs`). The formatter of each occurrence writes
    // its taxonomy warning and its rows' texts.
    if let Some(phi) = phi.as_ref() {
        for (batch_index, batch) in phi.call.batches.iter().enumerate() {
            // The batch's posts here; its results read the subjects of its query with letters.
            let mut batch_warnings = QueryWarnings::phi_batch(
                warnings.as_mut(),
                batch.queries.clone(),
                batch.searched,
                &mut writer,
            )?;
            writer.write_all(&phi.call.result_warnings(batch, phi.result_warnings))?;
            let searched = batch.searched;
            let result_queries = phi.call.result_queries(batch);
            let unsearched = phi.call.search_of(batch).is_none();
            let occ_lists = if unsearched {
                &[][..]
            } else {
                phi.call.occurrence_lists(searched)
            };
            let lists: Vec<Option<BlastpHitList>> = (0..result_queries.len())
                .map(|occurrence| occ_lists.get(occurrence).cloned().flatten())
                .collect();
            let results = lists.len();
            // The rows of a result are made from its query's values, then carry the result's
            // index.
            let entry_rows = |window: Range<usize>| -> Result<Vec<PairwiseHit>> {
                let mut all = Vec::new();
                for index in window {
                    let mut rows =
                        (phi.rows_of_lists)(std::slice::from_ref(&lists[index]), searched)?;
                    for row in &mut rows {
                        row.hit.q_idx = index as u32;
                    }
                    all.extend(rows);
                }
                Ok(all)
            };
            let mut rows = tabular::needs_rows(needs.rows, spec, args.app).then(|| {
                query_rows::QueryRows::new(
                    (0..results).map(|index| index..index + 1).collect(),
                    None,
                    &entry_rows,
                )
            });
            // The HSPs of a result carry its index too, which the rows' lookup compares
            // (`tabular::hsp_rows`).
            let shown: Vec<Option<BlastpHitList>> = lists
                .iter()
                .enumerate()
                .map(|(index, list)| {
                    list.clone().map(|mut list| {
                        for hsp_list in &mut list.hsplist_array {
                            for hsp in &mut hsp_list.hsps {
                                hsp.q_idx = index as u32;
                            }
                        }
                        list
                    })
                })
                .collect();
            let ids: Vec<_> = result_queries
                .iter()
                .map(|&q_idx| query_ids[q_idx].clone())
                .collect();
            let records: Vec<_> = result_queries
                .iter()
                .map(|&q_idx| query_records[q_idx].clone())
                .collect();
            let titles: Vec<_> = result_queries
                .iter()
                .map(|&q_idx| query_titles[q_idx].clone())
                .collect();
            let lengths: Vec<_> = result_queries
                .iter()
                .map(|&q_idx| query_lengths[q_idx])
                .collect();
            let occurrence_repeat_lengths: Option<Vec<_>> = repeat_lengths
                .as_deref()
                .map(|shown| result_queries.iter().map(|&q_idx| shown[q_idx]).collect());
            let unsearched = vec![unsearched; results];
            let last = batch_index + 1 == phi.call.batches.len();
            // A reported sequence that the scope finds as the query shows the query in the
            // report of each occurrence (`report::query_bioseq`).
            let mut occurrences = Default::default();
            let subjects = tab
                .subjects
                .of_occurrences(searched, results, &mut occurrences);
            let phi_tab = tabular::BlastpTabular {
                subjects,
                query_ids: &ids,
                query_records: &records,
                query_titles: &titles,
                searched_lengths: &lengths,
                repeat_lengths: occurrence_repeat_lengths.as_deref(),
                unsearched: &unsearched,
                hits_found: None,
                epilog: (reports.epilog && last).then_some(0),
                occurrences_of: Some(searched as u32),
                ..tab
            };
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2049-2054
            // Each occurrence's report is made by a formatter of its own, which writes the
            // taxonomy database's warning when it is made and the texts of its rows' lookups
            // (the batch's, `QueryWarnings::phi_batch`).
            // The batch's HSPs from their place in the call's hit list (`PhiCall::first_hsp`).
            FormatProbe::from_hsp(probe.as_mut(), phi.call.first_hsp(batch, 0), |probe| {
                tabular::write_blastp_tabular(
                    &phi_tab,
                    &shown,
                    &mut writer,
                    batch_warnings.as_deref_mut(),
                    probe,
                    rows.as_mut(),
                )
            })?;
        }
        writer.flush()?;
        return Ok(());
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2955-2958
    // The rows of the queries' HSPs when a field shows them (and rpsblast's
    // identities, `tabular::needs_rows`), a window at a time (`query_rows`). A tabular
    // report has no lines: NCBI reads `-line_length` only for outfmt 0 to 4
    // (blast_args.cpp:2939-2941) and keeps its default otherwise (`kDfltLineLength`,
    // blast_args.hpp:1094), the line length that the windows' estimate takes here.
    let mut rows = tabular::needs_rows(needs.rows, spec, args.app).then(|| {
        query_rows::QueryRows::new(
            query_rows::row_windows(
                hit_lists,
                hit_lists.len(),
                x_rows_pool,
                crate::report::pairwise::DEFAULT_LINE_LENGTH,
            ),
            pairwise_hits.as_deref().map(Vec::as_slice),
            rows_of,
        )
    });
    tabular::write_blastp_tabular(
        &tab,
        hit_lists,
        &mut writer,
        warnings.as_mut(),
        probe.as_mut(),
        rows.as_mut(),
    )?;
    // Flushed when written, as the default tabular report is (below).
    writer.flush()?;
    Ok(())
}

/// psiblast `-phi_pattern`: the batches of PHI-BLAST's organism report
/// (`tabular::write_phi_tax_report`), each with its queries' messages and its results, as the
/// tables' (`write_custom_tabular`): one for each occurrence of its query with letters, or one
/// result without a Seq-align set where nothing is searched.
#[cold]
fn phi_tax_batches(phi: &PhiPairwise<'_>) -> Vec<tabular::PhiTaxBatch> {
    phi.call
        .batches
        .iter()
        .map(|batch| {
            let unsearched = phi.call.search_of(batch).is_none();
            let occ_lists = if unsearched {
                &[][..]
            } else {
                phi.call.occurrence_lists(batch.searched)
            };
            tabular::PhiTaxBatch {
                queries: batch.queries.clone(),
                searched: batch.searched,
                messages: phi.call.result_warnings(batch, phi.result_warnings),
                results: phi
                    .call
                    .result_queries(batch)
                    .into_iter()
                    .enumerate()
                    .map(|(occurrence, q_idx)| {
                        (q_idx, occ_lists.get(occurrence).cloned().flatten())
                    })
                    .collect(),
                unsearched,
            }
        })
        .collect()
}

/// How the end of the run at a row of the call's query `q_idx` where NCBI has no result names
/// its subject `s_idx` (`report::tabular::row_stop_end`, `report::tabular::StoppedSubject`), with
/// its throw in that query's report (`HitLoads::thrown_in`).
fn stopped_subject(
    view: &ReportView<'_>,
    q_idx: usize,
    s_idx: usize,
) -> crate::report::tabular::StoppedSubject {
    match view.listed_titles {
        Some(titles) => crate::report::tabular::StoppedSubject::database(
            titles.oid(s_idx),
            view.hit_loads.thrown_in(q_idx, s_idx),
            view.listed_parsed.get(s_idx).and_then(Option::as_deref),
            false,
        ),
        None => crate::report::tabular::StoppedSubject::record(
            s_idx,
            view.subject_records[s_idx].shown_id(),
        ),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2034-2067
/// psiblast `-phi_pattern` (item PS8a): outfmt 6 and 7 of the `std` fields, the tabular report
/// of each query occurrence of each batch in turn (`write_blastp_tabular_hit_lists` of the
/// occurrence's part of the list of the batch's query with letters, `PhiCall::occurrence_lists`,
/// under the id and title of the batch's first query, `PhiBatch`; outfmt 7 with its whole header
/// each time), then outfmt 7's last line, whose count of the formatted queries PHI-BLAST's report
/// leaves at 0. Each batch's messages come first (`PhiCall::result_warnings`). Without NCBI's
/// Karlin block nothing is searched (`PhiCall::no_statistics`): each batch has one result without
/// a Seq-align set, whose outfmt 7 header has no line of hits found.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2039-2057
pub(super) fn write_phi_text(
    view: &ReportView<'_>,
    phi: &super::phi_hooks::PhiCall,
    result_warnings: &[Vec<u8>],
    outfmt: OutputFormat,
    format: &mut FormatOutput<'_>,
    warnings: &mut Option<QueryWarnings<'_>>,
    probe: &mut Option<FormatProbe<'_>>,
) -> Result<()> {
    let ReportView {
        reports,
        query_ids,
        query_titles,
        subject_ids,
        subject_accessions,
        context,
        ..
    } = *view;
    let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
    for batch in &phi.batches {
        // The batch's posts here; its results read the subjects of its query with letters.
        let mut batch_warnings = QueryWarnings::phi_batch(
            warnings.as_mut(),
            batch.queries.clone(),
            batch.searched,
            &mut writer,
        )?;
        writer.write_all(&phi.result_warnings(batch, result_warnings))?;
        let no_set = phi.search_of(batch).is_none();
        let occ_lists = if no_set {
            &[][..]
        } else {
            phi.occurrence_lists(batch.searched)
        };
        for (occurrence, q_idx) in phi.result_queries(batch).into_iter().enumerate() {
            let rewritten;
            let part: &[Option<BlastpHitList>] = match occ_lists.get(occurrence) {
                Some(Some(list)) if batch.shows_gaps() => {
                    // The rows' query is the batch's first (its id), whose letters they show.
                    let mut copy = list.clone();
                    for hsp_list in &mut copy.hsplist_array {
                        for hsp in &mut hsp_list.hsps {
                            hsp.q_idx = q_idx as u32;
                        }
                    }
                    rewritten = [Some(copy)];
                    &rewritten
                }
                Some(slot) => std::slice::from_ref(slot),
                None => &[None],
            };
            let stopped = |query: usize, s_idx: usize| stopped_subject(view, query, s_idx);
            // The occurrence's HSPs from their place in the call's hit list
            // (`PhiCall::first_hsp`).
            let first = phi.first_hsp(batch, occurrence);
            let written = FormatProbe::from_hsp(probe.as_mut(), first, |probe| {
                write_blastp_tabular_hit_lists(
                    part,
                    outfmt,
                    &mut writer,
                    query_ids,
                    &query_titles[q_idx..=q_idx],
                    subject_ids,
                    subject_accessions,
                    (view.listed_titles.as_ref(), view.subject_seen),
                    // The holders of the pairs of the batch's query with letters, whose
                    // lists the pairs read (`HeldLetters::batch_pairs`), though the rows' query
                    // is the batch's first (line DBID hlb 2c, review rv2c S1).
                    (view.hit_loads, view.held, Some(batch.searched)),
                    &[no_set],
                    None,
                    context,
                    probe,
                    batch_warnings.as_deref_mut(),
                    false,
                    0,
                    Some(1),
                    None,
                    (&stopped, view.args.program_name()),
                )
            });
            if let Err(err) = written {
                if err.is::<crate::report::tabular::FailedLookupRefusal>() {
                    if let Some(warnings) = batch_warnings.as_deref_mut() {
                        warnings.end_run();
                    }
                }
                return Err(err);
            }
        }
    }
    if reports.epilog && outfmt == OutputFormat::TabularWithComments {
        writeln!(writer, "# BLAST processed 0 queries")?;
    }
    writer.flush()?;
    Ok(())
}

/// The default outfmt 6 and 7 (`write_blastp_tabular_hit_lists`): NCBI's default fields, with the
/// comment lines of outfmt 7, flushed when written.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/format_flags.cpp:38-40
pub(super) fn write_text(
    view: &ReportView<'_>,
    outfmt: OutputFormat,
    format: &mut FormatOutput<'_>,
    warnings: &mut Option<QueryWarnings<'_>>,
    probe: &mut Option<FormatProbe<'_>>,
) -> Result<()> {
    let ReportView {
        args,
        reports,
        query_ids,
        query_titles,
        subject_ids,
        subject_accessions,
        hit_lists,
        psiblast_hits_found,
        no_alignment_set,
        context,
        ..
    } = *view;
    let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
    let stopped = |query: usize, s_idx: usize| stopped_subject(view, query, s_idx);
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1102-1107
    write_blastp_tabular_hit_lists(
        hit_lists,
        outfmt,
        &mut writer,
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1306-1308
        query_ids,
        query_titles,
        subject_ids,
        subject_accessions,
        (view.listed_titles.as_ref(), view.subject_seen),
        (view.hit_loads, view.held, None),
        no_alignment_set,
        psiblast_hits_found.as_deref(),
        context,
        probe.as_mut(),
        warnings.as_mut(),
        reports.epilog,
        reports.x_queries_before,
        // psiblast's round (`psi_round`), 1 outside the rounds.
        report_iteration(args, reports),
        args.psi_search
            .as_ref()
            .and_then(|search| search.query_other_coding),
        (&stopped, args.formatter_app().name()),
    )?;
    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:4086
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-146
    // NCBI reads the next query batch (c++/src/app/blast/blastp_app.cpp:257-259) after this
    // batch's report, and the reader's messages and error go to `cerr`, which
    // the C++ library ties to `cout`: the rows written so far reach standard
    // output before them. The report is flushed when it is written, as the
    // pairwise report is and as TBLASTN's and TBLASTX's are, so a later
    // batch's stop messages (`search_after_formatter`, `batches.stop`) follow the rows of the
    // batches before it (audit findings A-3 and C-1 of session SFc).
    writer.flush()?;
    Ok(())
}
