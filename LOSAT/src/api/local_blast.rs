//! Local BLAST Search
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp
//!
//! This module provides the main entry point for running local BLAST searches, and the
//! output routing shared by every entry that runs through it (the CLI, web ABI v1 and
//! web ABI v2). A program routed through the shared entry exposes `run_local`, which
//! searches once and hands the result to every requested output.

use std::io::Write;
use std::path::Path;

// The posts of the split of the scope spans, which the tests of the split read here.
#[cfg(test)]
use super::alone::{new_posts, Posted};
use crate::report::PairwiseHit;
// The outputs of a search, which moved to the base layer (`report::outputs`); the programs and the
// library name them here.
pub(crate) use crate::report::outputs::{
    later_receivers, open_out, FormatObserver, FormatOutput, FormatProbe, FormatRefusal,
    FormatsAllFailed, FoundSubject, HspIndex, KeptFile, KeptWriteFailure, LaterReceivers, OutFile,
    OutputSink, PostsFirst, ReportedSubject,
};

/// What every program's `run_local` returns when its arguments name `-db` (no NCBI counterpart:
/// the caller contract of LOSAT's entries). `run_local` searches the caller's subject records; a
/// `-db` search runs through the program's `run_local_database` (or the command line's `run`).
pub(crate) const RUN_LOCAL_DB_REFUSAL: &str =
    "-db (a database search) is run by run_local_database, not run_local";

// NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:106-111
pub use crate::algorithm::tblastx::blast_engine::run_local as run_local_tblastx;
// NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:113-119
pub use crate::algorithm::tblastx::blast_engine::run_local_database as run_local_database_tblastx;

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:128-133
pub use crate::algorithm::blastn::blast_engine::run_local as run_local_blastn;
// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:191-197
pub use crate::algorithm::blastn::blast_engine::run_local_database as run_local_database_blastn;

// Re-export the pool of a run of several searches (`run_local` calls of one argv), which they
// share instead of building one each (no NCBI counterpart: NCBI's CLI searches once per run).
pub use crate::utils::threading::with_run_pool;

// Re-export BLASTP run function
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:167-299
pub use crate::algorithm::blastp::blast_engine::run_local as run_local_blastp;
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:194-199
pub use crate::algorithm::blastp::blast_engine::run_local_database as run_local_database_blastp;

// Re-export the TBLASTN entry
// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:289-301
pub use crate::algorithm::tblastn::run_local as run_local_tblastn;
// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:189-193
pub use crate::algorithm::tblastn::run_local_database as run_local_database_tblastn;

// Re-export BLASTX's shared entry (web ABI v2).
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:277-279
pub use crate::algorithm::blastx::run_local as run_local_blastx;
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:195-200
pub use crate::algorithm::blastx::run_local_database as run_local_database_blastx;

/// Whether every format of a call (`outputs`) has failed alone (`FormatRefusal::all_failed`):
/// the call writes no report and does not prefetch (BLASTP's `prefetch_call`).
pub(crate) fn formats_all_failed(outputs: &[FormatOutput<'_>]) -> bool {
    FormatRefusal::all_failed(outputs.iter().map(|output| &output.refusal))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/format_flags.cpp:38-40
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-842
/// A reported sequence as a caller of the library reads it (`FormatObserver::database_subjects`):
/// the id of the default tabular report (`algorithm::common::tabular::tabular_subject_ids`) of the
/// sequence `ordinal` with the stored title `title` and the source `source` of its Bioseq (with
/// parsed Seq-ids: `parsed`), and the length of the sequence whose record that is (`slen`): the
/// holder's where the reports write another sequence's record for the subject
/// (`ParsedSubject::database_sequence` of a record of `ParsedSubject::shown_by`), whose id and
/// length the tables write. The OID stays the subject's. A sequence whose tabular id LOSAT refuses
/// shows the first word of its title: only a tabular report refuses that id, not the search.
pub(crate) fn library_subject(
    db: &crate::seqdb::SeqDb,
    title: &[u8],
    source: &crate::report::defline::SourceTaxname,
    ordinal: u32,
    parsed: Option<&crate::report::db_subject::ParsedSubject>,
    protein: bool,
    program: &str,
) -> anyhow::Result<crate::api::local_blast::ReportedSubject> {
    let read = parsed
        .and_then(crate::report::db_subject::ParsedSubject::database_sequence)
        .map_or(ordinal, crate::seqdb::DbSequence::ordinal);
    let length = if protein {
        db.protein_length(read).map(|length| length as usize)
    } else {
        db.nucleotide_length(read)
    }
    .map_err(|error| crate::blastinput::database::database_error(error, program))?;
    let id = match parsed {
        // No `saccver`: the lookup throws; the library names it as one without parsed ids.
        Some(subject) => subject
            .tabular_saccver(protein)
            .ok()
            .flatten()
            .map(|id| id.to_vec()),
        None => crate::blastinput::database::tabular_subject_id(
            title,
            source,
            db.oid(ordinal),
            protein,
            program,
        )
        .ok()
        .filter(|id| {
            !matches!(
                id,
                crate::blastinput::database::TabularSubjectId::Unknown(_)
            )
        })
        .map(|id| id.accession().into_owned()),
    }
    .unwrap_or_else(|| {
        title
            .split(|&byte| byte == b' ')
            .next()
            .unwrap_or_default()
            .to_vec()
    });
    Ok(crate::api::local_blast::ReportedSubject {
        oid: db.oid(ordinal).get(),
        id: crate::api::Id::new(&id),
        length,
    })
}

/// `library_subject` of each reported sequence of a nucleotide database, by rank: `records` hold
/// the stored titles, `ordinals`, `parsed` and `sources` as in
/// `algorithm::common::tabular::tabular_subject_ids`.
pub(crate) fn library_subjects(
    db: &crate::seqdb::SeqDb,
    records: &[crate::blastinput::fasta_reader::FastaRecord],
    ordinals: &[u32],
    parsed: &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
    sources: &[crate::report::defline::SourceTaxname],
    program: &str,
) -> anyhow::Result<Vec<crate::api::local_blast::ReportedSubject>> {
    records
        .iter()
        .zip(ordinals)
        .enumerate()
        .map(|(rank, (record, &ordinal))| {
            let subject = parsed.get(rank).and_then(Option::as_deref);
            library_subject(
                db,
                &record.title,
                sources
                    .get(rank)
                    .unwrap_or(&crate::report::defline::UNNAMED_SOURCE),
                ordinal,
                subject,
                false,
                program,
            )
        })
        .collect()
}

/// Whether a call hands `FormatObserver::subject_scores` over: `hits`: whether it hands the final
/// hit list over (`ReportOutputs::hits`).
pub(crate) fn wants_subject_scores(
    hits: bool,
    observer: Option<&(dyn FormatObserver + Send + '_)>,
) -> bool {
    hits && observer.is_some_and(FormatObserver::wants_subject_scores)
}

/// The receiver of the final hit list (`ReportOutputs::hits`).
pub type HitsSink<'a> = dyn FnMut(std::sync::Arc<Vec<PairwiseHit>>) + Send + 'a;

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:429-467
// NCBI formats one CSearchResultSet without searching again; several requested formats
// are several CBlastFormat printers over the same result set.
/// The outputs of one search. Every part is `Send`, because the search runs the
/// formatters inside its thread pool.
pub struct ReportOutputs<'a> {
    /// Every requested output format. The CLI requests exactly one.
    pub formats: Vec<FormatOutput<'a>>,
    /// Receives the warnings that the CLI writes to standard error, each once.
    pub diagnostics: &'a mut (dyn Write + Send),
    /// By format, as `formats`: receives what the command line's run of a format after the first
    /// writes to its standard error with its queries' reports and the first format's run does
    /// not. A structured first format (outfmt 5, 8, 9, 11 to 17) writes none of the queries'
    /// result warnings (`ReportFormat::writes_query_warnings`), and the run of a later format
    /// that writes them posts each when the query's report starts: such a format's writer writes
    /// them to `later_warnings[i]` there, `i` being its place in `formats`, so a format whose
    /// report stops (it failed alone, `FormatRefusal`) has given those of the queries that it
    /// reached, and one refused before its report none. BLASTX gives each such format's whole
    /// standard error of the reports, which may repeat lines of the diagnostics. The texts of
    /// several formats repeat each other: the caller keeps each line once (LOSAT Web writes
    /// outfmt 0, 6 and 7 besides the argv's `-outfmt`, and adds what their standard error adds;
    /// line WQA's sweep, D3 review r3, 2026-11-19). Nothing is written where the first format
    /// writes the warnings itself, nor to a place beyond the slice. `None` drops them, as the
    /// command line, whose one format is the first. In BLASTN, BLASTP, TBLASTN and TBLASTX, a
    /// later format that gets a receiver also writes its writer's own lines (the taxonomy
    /// lookups of a tabular field list, outfmt 20's prolog warning), and they go to the
    /// diagnostics, not to its receiver, so receivers can add lines to the diagnostics there;
    /// BLASTX gives them to the receiver. LOSAT Web's later formats are the plain outfmt 0, 6
    /// and 7, which write none (reviews r2 L1 and r3 L2 of 2026-11-20). The BLAST archive (outfmt
    /// 11) after the first format writes its writer's posts (the bytes that its stream replaces)
    /// to its receiver, also where the first format writes the queries' warnings
    /// (`later_receivers`; line WUX D-42-2, 2026-12-15).
    /// In the later search of a call whose formats of the two scope spans are searched apart
    /// (`search_spans_apart`), every format is a later format of the call, its first too
    /// (`later_search`), the archive among them.
    pub later_warnings: Option<&'a mut [Vec<u8>]>,
    /// Receives the final, sorted hit list with rendered alignments, once per call. It may come
    /// before or after the reports are written (blastp's query blocks hand it over after the
    /// last block, `LOSAT_X_BPQBLOCK`). The list is shared, not copied: it holds an alignment's
    /// rows for every HSP, which the reports read while the caller keeps it for its records.
    /// Where a call searches the formats of outfmt 5's scope apart from those of one batch's
    /// (`search_spans_apart`), it is the list of the search of the formats of one batch's scope,
    /// whose rows the observer marks.
    pub hits: Option<&'a mut HitsSink<'a>>,
    /// Receives the row and section boundaries of each HSP in each format. The events of one
    /// format come in that format's write order; those of different formats may interleave in
    /// any order (blastp's query blocks write every format block by block). Where a call
    /// searches the formats of outfmt 5's scope apart from those of one batch's
    /// (`search_spans_apart`), its events are the latter search's, each query's statistics among
    /// them (`FormatObserver::query_stats`; outfmt 5 marks no row and may show other statistics).
    pub observer: Option<&'a mut (dyn FormatObserver + Send)>,
    /// The `-outfmt` values of the call's other searches (`api::run`'s searches, one for each
    /// hit list size, `search_groups`), which this search does not write: in the programs whose
    /// formats of one search take one answer to a subject whose lookup throws where its batch's
    /// prefetch is off (BLASTN, BLASTX, TBLASTN and TBLASTX), the refusal of such a subject is the
    /// call's, decided over all of its formats (`report::db_subject::FormatThrow::of_search`;
    /// review 3 of line DBID pfoff-3, N2). BLASTP's programs take none: each format of a search
    /// answers as its run alone (`blastp::report_prep::run_answers`). Empty where the call is one
    /// search (the command line, every other caller), and in the rerun of a joined archive, the
    /// archive's call alone (`api::alone`).
    pub other_outfmts: &'a [&'a str],
    /// Receives the posts of the `-html` reports' reads of NCBI's formatter registries
    /// (`report::html_ids::HtmlPost`: `./.ncbirc` and `InitConfig`'s file) where `diagnostics`
    /// takes the repeats of an earlier search of the same call (`api::run`'s searches after the
    /// first, `search_groups`): such a report posts what a run of its format alone posts, and
    /// only its search writes it (line RG T4a2 fix round 2, review c C3 = review d D5); so does
    /// the later search of a call whose formats of the two scope spans are searched apart
    /// (`search_spans_apart`). `None` writes them to `diagnostics` (the command line, every other
    /// caller). Given exactly to a later search of its call (`later_search`), none of whose
    /// formats is the call's first.
    pub html_posts: Option<&'a mut (dyn Write + Send)>,
}

impl<'a> ReportOutputs<'a> {
    /// Whether a format of the outputs is the BLAST archive (outfmt 11).
    pub(crate) fn writes_archive(&self) -> bool {
        self.formats.iter().any(FormatOutput::is_archive)
    }

    /// `FormatsAllFailed` where every format of the outputs has failed alone
    /// (`FormatRefusal::end_if_all_failed`), else `Ok`: called by each program after a report of
    /// its formats and before what follows it, so a call whose formats all failed alone ends
    /// where each one's run alone ended.
    pub(crate) fn end_if_all_failed(&self) -> anyhow::Result<()> {
        FormatRefusal::end_if_all_failed(self.formats.iter().map(|format| &format.refusal))
    }

    /// [`Self::end_if_all_failed`] on the way to the messages and the error `ends` of the batch
    /// that ends the run (`None`: the run's end without one): `Ok` where `ends` is itself the end
    /// of a call whose formats have all failed alone (`FormatsAllFailed`), raised where the last
    /// of them failed alone at that batch's own check, after which each format's run alone wrote
    /// the batch's messages before its refusal (line RG item X7-2h PR 1, audit of the `-subject`
    /// finds checks).
    pub(crate) fn end_if_all_failed_before(
        &self,
        ends: Option<&anyhow::Error>,
    ) -> anyhow::Result<()> {
        match ends {
            Some(error) if error.is::<FormatsAllFailed>() => Ok(()),
            _ => self.end_if_all_failed(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452 (cited at
    // `FormatOutput::writes_query_warnings`): a structured report returns before the warnings.
    /// Whether the first format writes the queries' result warnings with its reports (a call
    /// without formats too): a structured format does not (`ReportFormat::writes_query_warnings`),
    /// nor does a later search of its call (`later_search`), none of whose formats is the call's
    /// first.
    pub(crate) fn first_writes_query_warnings(&self) -> bool {
        !self.later_search()
            && self
                .formats
                .first()
                .is_none_or(FormatOutput::writes_query_warnings)
    }

    /// Whether these outputs are a later search of their call (`html_posts` is given: `api::run`'s
    /// searches after the first, and the later search of `search_spans_apart`): the call's first
    /// format is an earlier search's, so every format here is a later format of the call, which
    /// writes the queries' warnings to its receiver (`later_warnings`) or nowhere, as the
    /// command line's run of a format after the first does, and none to the diagnostics, which
    /// repeat the earlier search's.
    pub(crate) fn later_search(&self) -> bool {
        self.html_posts.is_some()
    }

    /// Whether the queries' result warnings are kept for the formats after the first
    /// (`Posts::later`), each of which writes them to its own receiver
    /// (`FormatOutput::later_receivers`): the first format writes none and the caller takes the
    /// later formats' (`later_warnings`).
    ///
    /// NCBI reference (598d8ae6): blast_format.cpp:1450-1452 (at `QueryWarnings::with_later`).
    pub(crate) fn keeps_later_query_warnings(&self) -> bool {
        self.later_warnings.is_some() && !self.first_writes_query_warnings()
    }

    /// Makes the `-out` file of `run_to_file` (`OutputSink::Out`) where the command line opens its
    /// `-out`: each program's entry calls it after reading the subjects (or the taxid or seqid list
    /// of `-db`) and before processing the options; with an imported strategy, before the database
    /// arguments, after `-query_loc` and before the `-outfmt` value and the subjects
    /// (`import::before_database_of_records`). The other sinks are not opened here.
    pub(crate) fn open_out(&mut self) -> anyhow::Result<()> {
        open_out(&mut self.formats)
    }

    /// The end of a run whose result is `result`: the `-out` file of `run_to_file`
    /// (`OutputSink::Out`) ends as the command line's `-out` stream ends (`OutFile::finish`); the
    /// other sinks are the caller's.
    pub(crate) fn finish_out(&mut self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        self.formats
            .iter_mut()
            .fold(result, |result, format| match &mut format.sink {
                OutputSink::Out(out) => out.finish(result),
                _ => result,
            })
    }

    /// The end of the call's run after its error archive (`finish_archive`), whose result is
    /// `result`: the `-out` file of `run_to_file` ends as the command line's `-out` stream ends
    /// (`OutFile::end`: a failed write of the file ends a run that ended well with exit status 6);
    /// the other sinks are the caller's.
    pub(crate) fn end_out(&mut self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        self.formats
            .iter_mut()
            .fold(result, |result, format| match &mut format.sink {
                OutputSink::Out(out) => out.end(result),
                _ => result,
            })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3624-3627 (cited at
    // `app::early_format_choice`)
    /// Each requested format as the command line's early reading of its `-outfmt` reads it before
    /// the option handlers (`app::early_format_choice`), with LOSAT's refusal of a format that
    /// `program` does not write (`EarlyFormat::report_format`, with the format's `-out`,
    /// `FormatOutput::side_out` of the run's `out`). `strategy`: the argv names a search strategy
    /// file (`-export_search_strategy`), with which a value that does not parse is left to the
    /// program's formatting handler, after the arguments' own errors, as on the command line (line
    /// RG F1w review 2, S-a: LOSAT Web gives such a value as the run's one format and as the
    /// arguments' `-outfmt`, which the handlers read again).
    pub(crate) fn early_choices(
        &self,
        program: crate::blastinput::app::Program,
        out: Option<&Path>,
        strategy: bool,
    ) -> anyhow::Result<Vec<crate::blastinput::app::EarlyFormat>> {
        self.formats
            .iter()
            .map(|format| {
                let choice = crate::blastinput::app::early_format_choice(format.outfmt, strategy)?;
                choice.report_format(program, format.side_out(out))?;
                Ok(choice)
            })
            .collect()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:887-899
    /// The first requested format that is an XInclude format (13, 14) whose side files have no
    /// file name to go by (`FormatOutput::side_out` of the run's `-out` `out`: no
    /// `api::run_to_file` file and no receiver of them), for which NCBI's `UseXInclude` fails
    /// (`blastinput::app::xinclude_check_for`, the one check of the command line and the library).
    pub(crate) fn xinclude_choice(
        &self,
        out: Option<&std::path::Path>,
    ) -> anyhow::Result<Option<crate::blastinput::app::FormatChoice>> {
        for format in &self.formats {
            let choice = crate::blastinput::app::parse_formatting_string(format.outfmt)?;
            if crate::blastinput::app::xinclude_check_for(&choice, format.side_out(out)).is_err() {
                return Ok(Some(choice));
            }
        }
        Ok(None)
    }

    /// NCBI's error of the first XInclude format without a file name (`xinclude_choice`). Each
    /// program's entry calls it where its command line makes the formatter: after `Query is
    /// Empty!` and the subjects' warnings.
    pub(crate) fn xinclude_check(&self, out: Option<&std::path::Path>) -> anyhow::Result<()> {
        match self.xinclude_choice(out)? {
            Some(choice) => crate::blastinput::app::xinclude_check_for(&choice, None),
            None => Ok(()),
        }
    }

    /// Whether every requested format is the BLAST archive (outfmt 11), which NCBI's apps but
    /// psiblast write without fetching the report's sequences ahead
    /// (`blastinput::app::check_search_environment`); a call without formats (hit records
    /// only) is not.
    pub(crate) fn only_archive(&self) -> bool {
        !self.formats.is_empty() && self.formats.iter().all(FormatOutput::is_archive)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:913-916
    /// `handle` with the `-outfmt` text of the requested archive format: an error archive
    /// follows that text (`ArchiveHandle::with_outfmt_text`). Each archive format of the call
    /// takes the messages of a run of it alone (`ArchiveHandle::with_archives`).
    pub(crate) fn with_archive_outfmt(
        &self,
        handle: crate::report::archive::ArchiveHandle,
    ) -> crate::report::archive::ArchiveHandle {
        let archives = self
            .formats
            .iter()
            .enumerate()
            .filter(|(_, format)| format.is_archive())
            .map(|(index, _)| index);
        match self.formats.iter().find(|format| format.is_archive()) {
            Some(format) => handle
                .with_outfmt_text(format.outfmt)
                .with_archives(archives),
            None => handle,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:327-332
    /// The end of a run with a BLAST archive (outfmt 11) that `result` closes: NCBI writes an
    /// error archive after the archives of the batches before when the application stops with one
    /// of its own errors, and when the run ends with messages that no archive carried. `no_query`:
    /// the run ended at `Query is Empty!`, where NCBI returns before its `PrintErrorArchive`.
    ///
    /// The `-out` file of `run_to_file` ends first, as the command line's report stream ends
    /// (`~CBlastFormat`, `CATCH_ALL`) before `PrintErrorArchive`, and the archive is written on
    /// its stream (`OutFile`): what that stream posted before is the call's diagnostics, and its
    /// posts while it writes the archive come after the error's text on the command line's
    /// standard error (`archive::write_error_archive_after_post`), so they end the error's
    /// message.
    pub(crate) fn finish_archive(
        &mut self,
        handle: &crate::report::archive::ArchiveHandle,
        no_query: bool,
        result: anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        let mut result = self.finish_out(result);
        let _ = self.diagnostics.flush();
        // Each archive format ends as a run of it alone (`ArchiveHandle::with_archives`), in the
        // order of the formats; a failed write of an error archive is the call's error where the
        // call ended whole, the first in that order.
        let archives: Vec<usize> = self
            .formats
            .iter()
            .enumerate()
            .filter(|(_, format)| format.is_archive())
            .map(|(index, _)| index)
            .collect();
        let mut write_error = None;
        for index in archives {
            handle.set_format(index, true);
            let format = &mut self.formats[index];
            // `PrintErrorArchive` reads this archive's `-outfmt` text.
            let handle = &handle.clone().with_outfmt_text(format.outfmt);
            // The error that failed the archive alone (`FormatRefusal::FailsAlone`: the joined
            // archive of psiblast's rounds, `api::alone`) ended the archive's own run
            // there: the error archive is that run's, whatever `result` is (another format's, or a
            // later query's). An archive that the round driver stopped writes none
            // (`ArchiveDiverged` is no error of a run, so it has no lines): its own run does.
            let refused = format.refusal.refused_error();
            let failed_alone = refused.is_some();
            let lines = match (refused, &result) {
                // The errors of `Run`, the files' among them (`run_local_database` opens no file
                // that the argument handling opens).
                (Some(error), _) | (None, Err(error)) => {
                    crate::report::archive::error_lines(error, true)
                        .or_else(|| crate::report::archive::silent_end_lines(handle, error))
                }
                (None, Ok(())) if no_query => None,
                (None, Ok(())) => handle.has_messages().then(Vec::new),
            };
            let Some(lines) = lines else {
                continue;
            };
            // `PrintErrorArchive` opens `-out` before the archive's encoding is read
            // (`ARCHIVE_FORMAT`, which can write nothing), and ignores a file it cannot open: the
            // file of `run_to_file` is made here when the search ended before making it.
            if let (OutputSink::Out(out), true) = (&mut format.sink, handle.error_archive_enabled())
            {
                let _ = out.make();
            }
            let written = {
                let mut writer = crate::report::ostream::NcbiOstream::sink(&mut format.sink)?;
                crate::report::archive::write_error_archive(handle, &lines, &mut writer)
                    .and_then(|()| writer.flush().map_err(anyhow::Error::from))
            };
            if let (Err(error), OutputSink::Out(out)) = (&mut result, &format.sink) {
                let after = out.posts().take();
                if let Some(native) = error.downcast_mut::<crate::cli::NativeError>() {
                    native.message.extend_from_slice(&after);
                }
            }
            // The archive that failed alone ends with its own error (the caller takes it from the
            // refusal), not with a failed write after it.
            if result.is_ok() && !failed_alone {
                if let Err(error) = written {
                    write_error.get_or_insert(error);
                }
            }
        }
        if let Some(error) = write_error {
            return Err(error);
        }
        result
    }

    /// Runs `f` with the same outputs and a diagnostics stream that also saves what it
    /// writes as the messages of the BLAST archive (outfmt 11) of `handle`.
    pub(crate) fn with_archive_diagnostics<R>(
        &mut self,
        handle: crate::report::archive::ArchiveHandle,
        f: impl FnOnce(&mut ReportOutputs<'_>) -> R,
    ) -> R {
        let (formats, diagnostics, mut parts) = self.split();
        let mut tee = crate::report::archive::DiagTee::new(diagnostics, handle);
        let mut view = parts.view(
            formats
                .iter_mut()
                .map(|format| FormatOutput {
                    outfmt: format.outfmt,
                    sink: format.sink.reborrow(),
                    // Moved into the view and back after `f` (a format that fails alone).
                    refusal: std::mem::take(&mut format.refusal),
                })
                .collect(),
            &mut tee,
        );
        let result = f(&mut view);
        let refusals = view.into_refusals();
        FormatOutput::take_back(formats, refusals);
        result
    }

    /// The outputs as their formats, their diagnostics stream and the rest (`ViewParts`), for a
    /// view of them that sees the formats through other sinks or the diagnostics through another
    /// stream (`ViewParts::view`).
    fn split(
        &mut self,
    ) -> (
        &mut Vec<FormatOutput<'a>>,
        &mut (dyn Write + Send),
        ViewParts<'_, 'a>,
    ) {
        let ReportOutputs {
            other_outfmts,
            formats,
            diagnostics,
            later_warnings,
            hits,
            observer,
            html_posts,
        } = self;
        (
            formats,
            &mut **diagnostics,
            ViewParts {
                other_outfmts,
                later_warnings,
                hits,
                observer,
                html_posts,
            },
        )
    }

    /// The refusal of each format of a view (`ViewParts::view`), which `FormatOutput::take_back`
    /// gives back to the formats it was lent from.
    pub(super) fn into_refusals(self) -> Vec<FormatRefusal> {
        self.formats
            .into_iter()
            .map(|format| format.refusal)
            .collect()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:250-262 (cited at
    // `strategy::check_report_stream`): the report stream before NCBI's first request.
    /// A run of records (each program's `run_local` and `run_local_database`) as the command
    /// line's run of the argv starts and ends: `run` searches and reports, with the BLAST archive
    /// (outfmt 11) of `archive`, whose diagnostics stream saves the messages
    /// (`with_archive_diagnostics`). The run of an imported search strategy (the import of `args`)
    /// first takes the arguments that NCBI takes before the database arguments
    /// (`import::before_database_of_records`), and its archive holds the import's warnings too,
    /// which the entry posted (`ImportRun::post_warnings`). The run ends with the search strategy file of
    /// the arguments (`strategy`, `strategy::end_run`, LOSAT Web's:
    /// `strategy::open_strategy_file_in`), and then the archive's error archive (`finish_archive`;
    /// `no_query`: the run has no query, NCBI's `Query is Empty!`). Each format's writer takes the
    /// run's bytes as the command line's report stream takes them: where LOSAT refuses the strategy
    /// file at NCBI's first request (`strategy::check_report_stream`), what a format was written
    /// before that point (NCBI's prolog) stays before the refusal, and a run that NCBI ends before
    /// it keeps what each format was written. The run sees each `File` sink as its file, kept from
    /// the run's first write to its end (`with_kept_files`).
    pub(crate) fn run_records<A: crate::report::archive::read::import::StrategyArgs>(
        &mut self,
        args: A,
        strategy: Option<&crate::report::archive::strategy::StrategyExport>,
        archive: Option<&crate::report::archive::ArchiveHandle>,
        no_query: bool,
        run: impl FnOnce(A, &mut ReportOutputs<'_>) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        let run = |outputs: &mut ReportOutputs<'_>| {
            crate::report::archive::read::import::before_database_of_records(
                &args,
                &mut outputs.formats,
                &mut *outputs.diagnostics,
                archive,
            )?;
            run(args, outputs)
        };
        self.with_kept_files(|outputs| {
            let result = match archive {
                Some(handle) => outputs.with_archive_diagnostics(handle.clone(), run),
                None => run(outputs),
            };
            // A call whose formats have all failed alone has ended (`FormatsAllFailed`): its run
            // ends as one that searched every batch to the end, each format holding its refusal.
            let result = match result {
                Err(error) if error.is::<FormatsAllFailed>() => Ok(()),
                result => result,
            };
            let result = crate::report::archive::strategy::end_run(
                strategy,
                &mut *outputs.diagnostics,
                archive,
                result,
            );
            match archive {
                Some(handle) => outputs.finish_archive(handle, no_query, result),
                None => result,
            }
        })
    }

    /// Runs `f` with the same outputs, each `File` sink seen as its file kept for the run
    /// (`OutputSink::Kept`): created where the run first writes it, so a run writes the outfmt 0
    /// to 4 prolog of a file before the search as of every other sink (each program's prologs
    /// before the search, `PrintProlog`) and its reports after it into the same file. Sinks that
    /// name one file share its handle (`KeptFile::of`). The files end with `f`, whose result is
    /// the run's: each file's last flush is checked before the file is dropped (`KeptFile::end`),
    /// and a run that ended well (or with `NativeError::silent_end`) but one of whose writes of a
    /// file failed ends with "BLAST failed to write output", exit status 6
    /// (`NativeError::write_failure`), as the `-out` file of `run_to_file` ends (`OutFile::end`;
    /// Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A), also where the run stopped at the failed
    /// write (`KeptWriteFailure`). A run that failed otherwise keeps its error.
    pub(super) fn with_kept_files(
        &mut self,
        f: impl FnOnce(&mut ReportOutputs<'_>) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        if !self
            .formats
            .iter()
            .any(|format| matches!(format.sink, OutputSink::File(_)))
        {
            return f(self);
        }
        let (formats, diagnostics, mut parts) = self.split();
        let mut kept: Vec<Option<KeptFile>> = Vec::with_capacity(formats.len());
        for format in formats.iter() {
            let file = match format.sink {
                OutputSink::File(path) => Some(KeptFile::of(path, &kept)),
                _ => None,
            };
            kept.push(file);
        }
        let (result, refusals) = {
            let mut view = parts.view(
                formats
                    .iter_mut()
                    .zip(kept.iter_mut())
                    .map(|(format, kept)| FormatOutput {
                        outfmt: format.outfmt,
                        sink: match kept {
                            Some(kept) => OutputSink::Kept(kept),
                            None => format.sink.reborrow(),
                        },
                        // Moved into the view and back after `f` (a format that fails alone).
                        refusal: std::mem::take(&mut format.refusal),
                    })
                    .collect(),
                diagnostics,
            );
            let result = f(&mut view);
            (result, view.into_refusals())
        };
        FormatOutput::take_back(formats, refusals);
        // The files end here (what a write left in a buffer reaches its file), each checked before
        // its drop, whose flush cannot report an error.
        let written = kept
            .iter()
            .flatten()
            .fold(true, |written, kept| kept.end() && written);
        drop(kept);
        match result {
            Err(error)
                if !crate::cli::is_silent_end(&error) && !KeptWriteFailure::is_in(&error) =>
            {
                Err(error)
            }
            result if written => result,
            _ => Err(crate::cli::NativeError::write_failure().into()),
        }
    }
}

/// The fields of a `ReportOutputs` other than its formats and its diagnostics stream
/// (`ReportOutputs::split`), which a view of the outputs borrows as they are.
struct ViewParts<'s, 'a> {
    other_outfmts: &'a [&'a str],
    later_warnings: &'s mut Option<&'a mut [Vec<u8>]>,
    hits: &'s mut Option<&'a mut HitsSink<'a>>,
    observer: &'s mut Option<&'a mut (dyn FormatObserver + Send)>,
    html_posts: &'s mut Option<&'a mut (dyn Write + Send)>,
}

impl ViewParts<'_, '_> {
    /// The outputs seen through `formats` (each format's `-outfmt` text, the sink that the step
    /// writes it through, and its refusal, moved into the view and back after it) and the
    /// diagnostics stream `diagnostics`, with the other fields as they are: the one rebuild of the
    /// outputs for a step that sees them through other sinks or another diagnostics stream (the
    /// BLAST archive's saved messages, `ReportOutputs::with_archive_diagnostics`). The view's
    /// refusals go back with `ReportOutputs::into_refusals` and `FormatOutput::take_back`.
    fn view<'v>(
        &'v mut self,
        formats: Vec<FormatOutput<'v>>,
        diagnostics: &'v mut (dyn Write + Send),
    ) -> ReportOutputs<'v> {
        ReportOutputs {
            other_outfmts: self.other_outfmts,
            formats,
            diagnostics,
            later_warnings: self.later_warnings.as_deref_mut(),
            // A later search's `-html` posts go where they went (`ReportOutputs::html_posts`).
            html_posts: self
                .html_posts
                .as_deref_mut()
                .map(|posts| posts as &mut (dyn Write + Send)),
            hits: self
                .hits
                .as_mut()
                .map(|hits| &mut **hits as &mut HitsSink<'_>),
            observer: self
                .observer
                .as_mut()
                .map(|observer| &mut **observer as &mut (dyn FormatObserver + Send)),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:225-226
// One command-line invocation constructs one formatter for its single `-outfmt`.
impl<'a> ReportOutputs<'a> {
    /// The command-line shape: one output format and warnings, no records or observer.
    pub fn single(
        outfmt: &'a (impl AsRef<[u8]> + ?Sized),
        sink: OutputSink<'a>,
        diagnostics: &'a mut (dyn Write + Send),
    ) -> Self {
        Self {
            other_outfmts: &[],
            html_posts: None,
            formats: vec![FormatOutput {
                outfmt: outfmt.as_ref(),
                sink,
                refusal: FormatRefusal::FailsCall,
            }],
            diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        }
    }
}

#[cfg(test)]
#[path = "local_blast_tests/mod.rs"]
mod local_blast_tests;
