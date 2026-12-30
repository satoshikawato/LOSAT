//! BLASTN's tabular reports with a field list or a delimiter (outfmt 6 and 7 other than the
//! default `std` fields with a tab) and outfmt 10 and 20: the adapter of the shared writer
//! (`report::tabular`, NCBI's `CBlastTabularInfo`). For each query in order it writes the query's
//! warnings, outfmt 7's comment lines and one row per HSP of the query's final hit list, in the
//! list's order; outfmt 7's count of queries comes after the last (outfmt 20's header line is the
//! run's, before the search, `report::tabular::write_field_names`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:811-834
//! What `SetFields` reads of an HSP is its Seq-align (`algorithm::blastn::blast_xml` has the
//! coordinates): the query on its plus strand, the subject descending for a minus-strand HSP
//! (frames `1/-1`), the score, e-value and bit score, the alignment's lengths and gaps, and for
//! `qseq`, `sseq`, `btop`, `positive` and `ppos` the two rows, from which it counts the
//! identities again (`report::tabular::TabularWriter::row`). BLASTN's formatter reads no other
//! sequence data (`SetNoFetch` of true) and has no scoring matrix: positives are identities.

use std::io::Write;
use std::sync::Arc;

use anyhow::{Context, Result};

use super::hsp::{blastn_hsp_count, BlastnHitList, BlastnHsp, BlastnHspList};
use super::pairwise::{found_rows_into, xml_rows_into};
use super::x_subject_store::SubjectLetters;
use crate::algorithm::common::tabular::TabularSubjects;
use crate::api::local_blast::{FormatProbe, HspIndex};
use crate::blastinput::fasta_reader::FastaRecord;
use crate::common::GapEditOp;
use crate::report::query_warnings::QueryWarnings;
use crate::report::tabular::{
    coverage_percent, subject_covered_length, InsertedScores, QueryCoveragePerHsp, RowStop,
    StoppedSubject, SubjectCoverage, TabularHsp, TabularKind, TabularNames, TabularNeeds,
    TabularQuery, TabularRows, TabularSpec, TabularTaxonomy, TabularWriter,
};
use crate::utils::lower_bound::lower_bound_by;

/// What the report needs besides the final hit lists.
pub(crate) struct BlastnTabular<'a> {
    pub spec: &'a TabularSpec,
    /// The queries of this call.
    pub queries: &'a [FastaRecord],
    /// The records whose letters the rows read (`pairwise::QueryRecords`).
    pub query_records: super::pairwise::QueryRecords<'a>,
    /// By query: the shown id (the default outfmt 6 query id), the title (outfmt 7's
    /// `# Query:` line) and the searched length.
    pub query_ids: &'a [Arc<[u8]>],
    pub query_titles: &'a [Arc<[u8]>],
    pub searched_lengths: &'a [usize],
    /// The length of the `-query_loc` range as given (NCBI's `m_QueryRange`), `None` without it.
    pub range_length: Option<usize>,
    /// By query: the length that the rows show without `-query_loc`, the searched length or of a
    /// query whose ids repeat an earlier record's that record's (`query_batch::shown_lengths`).
    pub shown_lengths: &'a [usize],
    /// An ungapped search (`-ungapped`), whose Seq-aligns are Dense-diags (`qcovhsp`,
    /// `report::tabular::QueryCoveragePerHsp`).
    pub ungapped: bool,
    /// Outfmt 7's `# Database:` text.
    pub database: &'a [u8],
    pub subjects: TabularSubjects<'a>,
    /// The letters of the subjects, which the rows read.
    pub letters: SubjectLetters<'a>,
    /// By query: whether NCBI did not search its batch (outfmt 7's lines without a count).
    pub unsearched: &'a [bool],
    /// The number of queries formatted (outfmt 7's last line), `None` without the epilog.
    pub epilog: Option<usize>,
    /// Whether `taxdb.bti` is on NCBI's search path (`SeqDB_ResolveDbPath`).
    pub taxdb_found: bool,
    /// The running application (`BlastnArgs::app`): the prefix of the taxonomy warning and the
    /// name in LOSAT's refusals.
    pub app: crate::blastinput::app::Program,
    /// The names of the taxonomy database that the rows look up (`None`: every lookup fails).
    pub names: Option<&'a TabularNames>,
}

impl BlastnTabular<'_> {
    /// The length of the query `q_idx` that its rows and coverages read: the `-query_loc`
    /// range's, else the shown length.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:787-790,880-887
    fn query_length(&self, q_idx: usize) -> usize {
        self.range_length
            .unwrap_or(self.shown_lengths.get(q_idx).copied().unwrap_or_default())
    }

    /// Where the record of the query `q_idx` starts in the searched letters (0 without one).
    fn query_offset(&self, q_idx: usize) -> usize {
        self.query_records.record(q_idx).map_or(0, |r| r.offset)
    }

    /// The query `q_idx` as its rows show it: its ids and length.
    fn query(&self, q_idx: usize) -> TabularQuery<'_> {
        TabularQuery::of_ids(
            self.queries.get(q_idx).and_then(FastaRecord::believed),
            self.query_ids
                .get(q_idx)
                .map_or(&b"unknown"[..], |id| id.as_ref()),
            self.query_length(q_idx),
        )
    }
}

/// Writes the warning of the formatter that NCBI makes for outfmt 20's header line, which it
/// writes before it reads the first query batch (`PrintProlog`, blastn_app.cpp:258): the
/// taxonomy database's warning when the field list checks it and `taxdb.bti` is not found
/// (`x_CheckTaxDB`, `TabularSpec::checks_taxdb`). The line itself follows it
/// (`report::tabular::write_field_names`, in `blast_engine::write_pairwise_prologs`).
pub(crate) fn write_tabular_prolog_warning(
    spec: &TabularSpec,
    taxdb_found: bool,
    app: crate::blastinput::app::Program,
    diagnostics: &mut dyn Write,
) -> Result<()> {
    if let Some(line) = spec
        .formatter_warning(taxdb_found, app.ncbi_name())
        .filter(|_| spec.kind == TabularKind::CsvWithHeader)
    {
        diagnostics.write_all(line.as_bytes())?;
        diagnostics.flush()?;
    }
    Ok(())
}

/// Writes the report of every query of `hit_lists` (indexed by query) to `writer`, each query's
/// warnings (and the taxonomy database's warning of its formatter) before its lines, and outfmt
/// 7's last line after the last query when `tab.epilog` (outfmt 20's header line came before the
/// search, `report::tabular::write_field_names`). `probe` marks each row (the format observer).
pub(crate) fn write_blastn_tabular(
    tab: &BlastnTabular<'_>,
    hit_lists: &[Option<BlastnHitList>],
    writer: &mut dyn crate::report::ostream::ReportWrite,
    warnings: Option<&mut QueryWarnings<'_>>,
    probe: Option<&mut FormatProbe<'_>>,
) -> Result<()> {
    check_refusals(tab, hit_lists)?;
    let version = report_version();
    let mut lines = TabularLines::new(tab, &version);
    let mut sink = SerialLines {
        writer,
        warnings,
        probe,
        hsp_index: 0,
    };
    for (q_idx, hit_list) in hit_lists.iter().enumerate() {
        sink.before_query(&lines, q_idx)?;
        lines.write_query_lines(q_idx, hit_list.as_ref(), QueryPart::WHOLE, None, &mut sink)?;
    }
    let SerialLines {
        writer, warnings, ..
    } = sink;
    lines.write_epilog(writer, warnings)
}

/// The `# BLASTN 2.17.0+` line's program and version (`TabularLines::new`).
pub(crate) fn report_version() -> String {
    format!("BLASTN {}", crate::wording::REPORT_VERSION)
}

/// The refusals of `sall*` (`ParsedSubject::all_tabular_ids`) of the subjects of `hit_lists`,
/// which come before the first byte of the report; those of the other ids are the reader's
/// (`ShownSubjects`). None where no field shows them (`TabularNeeds::all_deflines`, read once).
pub(crate) fn check_refusals(
    tab: &BlastnTabular<'_>,
    hit_lists: &[Option<BlastnHitList>],
) -> Result<()> {
    let spec = tab.spec;
    if !spec.needs().all_deflines {
        return Ok(());
    }
    for (q_idx, hit_list) in hit_lists.iter().enumerate() {
        for hsp_list in hit_list.iter().flat_map(|hit_list| &hit_list.hsplist_array) {
            if let Some(first) = hsp_list.hsps.first() {
                tab.subjects
                    .values_for(q_idx, first.s_idx as usize, spec, tab.app.name())?;
            }
        }
    }
    Ok(())
}

/// A query's `query_coverage`: what the rows of each list of its hit list show for `qcovs` and
/// `qcovus`, or the exception that ends the run before its first row.
pub(crate) type QueryCoverage =
    std::result::Result<Vec<ListCoverage>, crate::ncbi_exception::NcbiException>;

/// What the rows of one list of a query's hit list show for `qcovs` and `qcovus`
/// (`list_coverages`): the coverages in percent of the list's group, -1 (`N/A`) for a score
/// that NCBI does not compute for the report (`InsertedScores`), a group that covers no letter,
/// or a list whose rows forget the group's coverages (`SubjectCoverage::Unset`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct ListCoverage {
    pub qcovs: i32,
    pub qcovus: i32,
}

impl ListCoverage {
    /// `N/A` in both fields.
    pub(crate) const UNSET: ListCoverage = ListCoverage {
        qcovs: -1,
        qcovus: -1,
    };
}

/// What the rows of each list of the query `q_idx`'s hit list `hit_list` show for `qcovs` and
/// `qcovus` (`list_coverages` of the groups of `report::tabular::subject_coverage`) in a report
/// for whose field list NCBI computes a score (`TabularSpec::scores`, shown or not: its callers
/// make none for the other reports), made once per query before its first row; the exception
/// where `InsertSubjectScores` throws, which ends the run before the query's first row (every
/// part of the query's report ends there). `query_ranges` is a buffer.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:613-629
/// The HSPs of one subject are one group of `InsertSubjectScores` (a hit list holds a subject
/// once), with those of the subjects that follow it in its hit
/// (`report::tabular::subject_coverage`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:811-825
/// `InsertSubjectScores` computes `qcovs` / `qcovus` over the query's pruned hits after the
/// query header and before any row is formatted.
pub(crate) fn query_coverage(
    tab: &BlastnTabular<'_>,
    q_idx: usize,
    hit_list: &BlastnHitList,
    query_ranges: &mut Vec<(u64, u64)>,
) -> QueryCoverage {
    debug_assert!(tab.spec.scores.any());
    let lists = &hit_list.hsplist_array[..];
    let groups = crate::report::tabular::subject_coverage(
        lists,
        |list| list.hsps.first().map(|hsp| hsp.s_idx as usize),
        tab.subjects.parsed(),
    );
    list_coverages(
        lists,
        &groups,
        tab.spec.scores,
        tab.query_offset(q_idx),
        tab.query_length(q_idx),
        tab.ungapped,
        query_ranges,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:595-658
/// What the rows of each list of `lists` show for `qcovs` and `qcovus` (`ListCoverage`) in a
/// report of the scores `scores`, of the groups `groups` (`report::tabular::subject_coverage` of
/// `lists`) of a query of `query_length` letters whose record starts at `q_offset` in the
/// searched letters, in an ungapped search where `ungapped`; or the exception of
/// `InsertSubjectScores`. One pass over the groups in their order, each group's `qcovs`
/// (`GetMasterCoverage`) before its `qcovus` (`GetUniqSeqCoverage`), as NCBI's loop makes them:
/// the first that throws ends the pass (`group_coverage`). A group's first list's rows show its
/// coverages, as do those of its lists that keep them (`SubjectCoverage::Kept`). A query of no
/// letters has neither coverage and throws nothing (`query_len <= 0` returns before the groups).
/// `query_ranges` is a buffer.
fn list_coverages(
    lists: &[BlastnHspList],
    groups: &[SubjectCoverage],
    scores: InsertedScores,
    q_offset: usize,
    query_length: usize,
    ungapped: bool,
    query_ranges: &mut Vec<(u64, u64)>,
) -> QueryCoverage {
    let mut shown = vec![ListCoverage::UNSET; lists.len()];
    if query_length == 0 {
        return Ok(shown);
    }
    let mut group = ListCoverage::UNSET;
    for (list_coverage, coverage) in shown.iter_mut().zip(groups) {
        match coverage {
            SubjectCoverage::Group(range) => {
                group = group_coverage(
                    &lists[range.clone()],
                    scores,
                    q_offset,
                    query_length,
                    ungapped,
                    query_ranges,
                )?;
                *list_coverage = group;
            }
            SubjectCoverage::Kept => *list_coverage = group,
            SubjectCoverage::Unset => {}
        }
    }
    Ok(shown)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2969-2992
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:235-237
/// `qcovs` and `qcovus` of the HSPs of the lists `group`, in order, of a query of `query_length`
/// letters (more than 0), -1 for one that is not among `scores`; or
/// `CDense_seg::GetSeqStop(): Row is empty` where NCBI reads row 0 of a gapped (`!ungapped`)
/// Dense-seg whose query starts are all negative (class N, `starts_left_of_record`) as one range:
/// `GetMasterCoverage` reads every HSP's, so any class N HSP of the group throws for `qcovs`;
/// `GetUniqSeqCoverage` the group's first HSP's and those of the HSPs whose subject letters no
/// HSP before them in the group covers (`uniq_seq_coverage`), so a class N HSP of a later list
/// whose subject letters an earlier list of its group covers, in whole or in part, does not
/// throw for `qcovus`. `query_ranges` is the buffer of `qcovs`.
fn group_coverage(
    group: &[BlastnHspList],
    scores: InsertedScores,
    q_offset: usize,
    query_length: usize,
    ungapped: bool,
    query_ranges: &mut Vec<(u64, u64)>,
) -> std::result::Result<ListCoverage, crate::ncbi_exception::NcbiException> {
    let hsps = || group.iter().flat_map(|list| &list.hsps);
    let mut coverage = ListCoverage::UNSET;
    if scores.qcovs {
        query_ranges.clear();
        for hsp in hsps() {
            if hsp.starts_left_of_record(q_offset, ungapped) {
                if !ungapped {
                    return Err(super::left_of_query::dense_seg_empty_row_stop());
                }
                query_ranges.extend(super::left_of_query::non_empty_record_query_range(
                    hsp, q_offset, ungapped,
                ));
            } else {
                let from = hsp.q_start.min(hsp.q_end).saturating_sub(1) as u64;
                let to = hsp.q_start.max(hsp.q_end).saturating_sub(1) as u64;
                query_ranges.push((from, to));
            }
        }
        coverage.qcovs = coverage_percent(subject_covered_length(query_ranges), query_length);
    }
    if scores.qcovus {
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:646-657
        // `uniq_coverage`, an `int`, of the `TSeqPos` length, in percent as `qcovs`
        // (`coverage_percent`). The covered length is at most the query's: a query gap's wrapped
        // `TSeqPos` range is empty (range.hpp:158-166), so its `int` is the length.
        let covered = uniq_seq_coverage(hsps(), q_offset, ungapped)?;
        coverage.qcovus = coverage_percent(covered as usize, query_length);
    }
    Ok(coverage)
}

/// The rows of one query that a call of `TabularLines::write_query_lines` writes: from the HSP
/// `hsp` of the list `list` of the query's hit list, `rows` of them at most, after the query's
/// header where `header` (a part that writes the query's first lines). The serial writer writes
/// each query in one part (`WHOLE`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct QueryPart {
    pub header: bool,
    pub list: usize,
    pub hsp: usize,
    pub rows: usize,
}

impl QueryPart {
    /// The whole query: its header and every row.
    pub(crate) const WHOLE: QueryPart = QueryPart {
        header: true,
        list: 0,
        hsp: 0,
        rows: usize::MAX,
    };
}

/// Where the lines of a query go (`TabularLines::write_query_lines`) with the posts between
/// them: the report's stream, the query warnings' standard error and the format observer. The
/// serial writer's sink (`SerialLines`) makes each call where it comes.
pub(crate) trait LineSink {
    /// The stream of the query's lines: its header, and the bytes before a post.
    fn lines(&mut self) -> &mut dyn crate::report::ostream::ReportWrite;

    /// One printed row (one HSP), `row`.
    fn row(&mut self, row: &[u8]) -> Result<()>;

    /// The read of the subject `oid` at the first row of its list in the report of the query
    /// `q_idx`, in a table whose rows read the subject (`QueryWarnings::subject_read`).
    fn subject_read(&mut self, q_idx: usize, oid: u32) -> Result<()>;

    /// The titles whose reads post (`QueryWarnings::title_decodes`): `None` where none does.
    fn title_decodes(&self) -> Option<&crate::report::query_warnings::TitleDecodes>;

    /// A row's read of the definition line of the subject `oid` that posts
    /// (`TabularWriter::title_posts`, `QueryWarnings::title_read`).
    fn title_read(&mut self, oid: u32) -> Result<()>;

    /// The lookups of a row that sets its subject, of taxonomy `taxonomy`, for the fields of
    /// `spec` in `names` (`TabularNames::row_lookups`), whose texts follow the rows before it.
    fn lookups(
        &mut self,
        names: &TabularNames,
        spec: &TabularSpec,
        taxonomy: &TabularTaxonomy,
    ) -> Result<()>;

    /// The end of the run at `exception` (`report::tabular::run_end`).
    fn run_end(&mut self, exception: &crate::ncbi_exception::NcbiException) -> anyhow::Error;

    /// The end of the run at a row where NCBI has no result, after `written`, the bytes of the
    /// row before its stop (`report::tabular::row_stop_end`).
    fn row_stop_end(
        &mut self,
        written: &[u8],
        stop: RowStop,
        subject: StoppedSubject,
        program: &str,
    ) -> anyhow::Error;
}

/// The serial writer's sink (`write_blastn_tabular`): each write, flush and post on `writer`
/// and `warnings` where it comes, each printed row marked by `probe`.
pub(crate) struct SerialLines<'s, 'w, 'p> {
    pub writer: &'s mut dyn crate::report::ostream::ReportWrite,
    pub warnings: Option<&'s mut QueryWarnings<'w>>,
    pub probe: Option<&'s mut FormatProbe<'p>>,
    /// The index of the next printed row (`probe`).
    pub hsp_index: HspIndex,
}

impl SerialLines<'_, '_, '_> {
    /// What comes before the lines of the query `q_idx`: its warnings (`QueryWarnings`), then the
    /// warning of its formatter (`TabularLines::warn`).
    pub(crate) fn before_query(
        &mut self,
        lines: &TabularLines<'_, '_>,
        q_idx: usize,
    ) -> Result<()> {
        if let Some(warnings) = self.warnings.as_deref_mut() {
            warnings.before_query(q_idx, &mut *self.writer)?;
        }
        lines.warn(&mut *self.writer, self.warnings.as_deref_mut())
    }

    /// The texts of a row's lookups `lookups` (`TabularNames::row_lookups`) in `names`, after
    /// the report written before them (`LineSink::lookups`; a pool's piece replays them here).
    pub(crate) fn lookup_texts(&mut self, names: &TabularNames, lookups: &[i32]) -> Result<()> {
        if let Some(warnings) = self.warnings.as_deref_mut() {
            let text = names.lookup_messages(lookups);
            if !text.is_empty() {
                self.writer.flush()?;
                warnings.sink.write_all(&text)?;
                warnings.sink.flush()?;
            }
        }
        Ok(())
    }
}

impl LineSink for SerialLines<'_, '_, '_> {
    fn lines(&mut self) -> &mut dyn crate::report::ostream::ReportWrite {
        &mut *self.writer
    }

    fn row(&mut self, row: &[u8]) -> Result<()> {
        // One printed row is one HSP; the probe marks it without changing it.
        if let Some(probe) = self.probe.as_deref_mut() {
            self.writer.flush()?;
            probe.begin(self.hsp_index);
        }
        self.writer.write_all(row)?;
        if let Some(probe) = self.probe.as_deref_mut() {
            self.writer.flush()?;
            probe.end(self.hsp_index);
        }
        self.hsp_index += 1;
        Ok(())
    }

    fn subject_read(&mut self, q_idx: usize, oid: u32) -> Result<()> {
        if let Some(warnings) = self.warnings.as_deref_mut() {
            if warnings.reads_with_texts(q_idx) {
                warnings.subject_read(q_idx, oid, &mut *self.writer)?;
            }
        }
        Ok(())
    }

    fn title_decodes(&self) -> Option<&crate::report::query_warnings::TitleDecodes> {
        self.warnings
            .as_deref()
            .and_then(QueryWarnings::title_decodes)
    }

    fn title_read(&mut self, oid: u32) -> Result<()> {
        if let Some(warnings) = self.warnings.as_deref_mut() {
            warnings.title_read(oid, &mut *self.writer)?;
        }
        Ok(())
    }

    fn lookups(
        &mut self,
        names: &TabularNames,
        spec: &TabularSpec,
        taxonomy: &TabularTaxonomy,
    ) -> Result<()> {
        if self.warnings.is_some() {
            self.lookup_texts(names, &TabularNames::row_lookups(spec, taxonomy))?;
        }
        Ok(())
    }

    fn run_end(&mut self, exception: &crate::ncbi_exception::NcbiException) -> anyhow::Error {
        let warnings = &mut self.warnings;
        crate::report::tabular::run_end(&mut *self.writer, &[], exception, || {
            if let Some(warnings) = warnings.as_deref_mut() {
                warnings.end_run();
            }
        })
    }

    fn row_stop_end(
        &mut self,
        written: &[u8],
        stop: RowStop,
        subject: StoppedSubject,
        program: &str,
    ) -> anyhow::Error {
        let warnings = &mut self.warnings;
        crate::report::tabular::row_stop_end(
            &mut *self.writer,
            written,
            stop,
            subject,
            program,
            || {
                if let Some(warnings) = warnings.as_deref_mut() {
                    warnings.end_run();
                }
            },
        )
    }
}

/// The writer of the lines of the queries of one report (`write_query_lines`): its table
/// (`TabularWriter`) and the buffers that its rows reuse, from query to query (and from piece
/// to piece of the pieces of one job of a pool, `x_tab_par::write_lines_on_pool`).
pub(crate) struct TabularLines<'t, 'a> {
    tab: &'t BlastnTabular<'a>,
    table: TabularWriter<'t>,
    needs: TabularNeeds,
    /// Whether the rows read their subject (`TabularSpec::subject_fetch`).
    fetches: bool,
    /// NCBI makes a formatter for each query's report and for outfmt 7's epilog, and each warns
    /// when the field list asks for a name of the taxonomy database that it cannot find.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:139-158
    taxdb_warning: Option<String>,
    buf: Vec<u8>,
    query_row: Vec<u8>,
    subject_row: Vec<u8>,
    /// The buffer of `query_coverage`.
    query_ranges: Vec<(u64, u64)>,
}

impl<'t, 'a> TabularLines<'t, 'a> {
    /// The writer of the report `tab`, whose `# BLASTN 2.17.0+` line names `version`.
    pub(crate) fn new(tab: &'t BlastnTabular<'a>, version: &'t str) -> Self {
        let spec = tab.spec;
        TabularLines {
            tab,
            table: TabularWriter::new(spec, crate::blastinput::app::Program::Blastn, version, None),
            needs: spec.needs(),
            fetches: spec.subject_fetch(crate::blastinput::app::Program::Blastn)
                != crate::report::tabular::SubjectFetch::Never,
            taxdb_warning: spec.formatter_warning(tab.taxdb_found, tab.app.ncbi_name()),
            buf: Vec::new(),
            query_row: Vec::new(),
            subject_row: Vec::new(),
            query_ranges: Vec::new(),
        }
    }

    /// The bytes of the ids of the query `q_idx` in a row (`TabularWriter::query_bytes`; an
    /// estimate for the cut of a parallel writer).
    pub(crate) fn query_bytes(&self, q_idx: usize) -> usize {
        self.table.query_bytes(&self.tab.query(q_idx))
    }

    /// The bytes of a query's header lines of outfmt 7 besides its title, at most: those of a
    /// header of no title and the largest count (`TabularWriter::query_header`; an estimate for
    /// the cut of a parallel writer).
    pub(crate) fn header_bytes(&self) -> usize {
        let mut out = Vec::new();
        self.table
            .query_header(&mut out, b"", self.tab.database, Some(usize::MAX))
            .expect("a Vec takes every byte");
        out.len()
    }

    /// The bytes of the fields of the subject of `values` in a row of a subject whose lookups
    /// find what they ask (`TabularWriter::subject_bytes`; an estimate for the cut of a parallel
    /// writer).
    pub(crate) fn subject_bytes(
        &self,
        values: &crate::algorithm::common::tabular::SubjectValues<'_>,
    ) -> usize {
        self.table
            .subject_bytes(&values.nucleotide_subject(self.tab.names, -1, -1))
    }

    /// Writes the taxonomy database's warning of a formatter (`taxdb_warning`) to the standard
    /// error of `warnings`, after what `writer` holds.
    pub(crate) fn warn(
        &self,
        writer: &mut dyn Write,
        warnings: Option<&mut QueryWarnings<'_>>,
    ) -> Result<()> {
        if let (Some(line), Some(warnings)) = (self.taxdb_warning.as_deref(), warnings) {
            writer.flush()?;
            warnings.sink.write_all(line.as_bytes())?;
            warnings.sink.flush()?;
        }
        Ok(())
    }

    /// Writes outfmt 7's last line after the last query's lines where the report has it
    /// (`BlastnTabular::epilog`), after the warning of its formatter (`warn`).
    pub(crate) fn write_epilog(
        &mut self,
        writer: &mut dyn crate::report::ostream::ReportWrite,
        warnings: Option<&mut QueryWarnings<'_>>,
    ) -> Result<()> {
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2233-2236
        if let (TabularKind::Commented, Some(num_queries)) = (self.tab.spec.kind, self.tab.epilog) {
            self.warn(&mut *writer, warnings)?;
            self.table.epilog(&mut *writer, num_queries)?;
            writer.ncbi_flush()?;
        }
        Ok(())
    }

    /// Writes to `sink` the part `part` of the report of the query `q_idx`, whose final hit list
    /// is `hit_list`: its header where `part.header`, then the end of the run where
    /// `InsertSubjectScores` throws (in every part), else its rows from `part.list` and
    /// `part.hsp`, `part.rows` at most, and the query's last flush where the part reaches its end
    /// (where no row is left). `coverage` is the query's `query_coverage` (`None`: made here,
    /// after the header and before the first row), whose coverages of each list its rows show,
    /// in whichever part they are. Each posts where the whole query's writer would: the read of
    /// a subject at its list's first row (none for a part that starts after it), the read of a
    /// title and the lookups at each row. A part that starts after the query's first row starts the
    /// query's formatter afresh (`TabularRows`), which only the rows of a subject whose lookups
    /// fail read (`TabularRows::last_found`): the report of a query with such a subject is one
    /// part.
    pub(crate) fn write_query_lines<S: LineSink>(
        &mut self,
        q_idx: usize,
        hit_list: Option<&BlastnHitList>,
        part: QueryPart,
        coverage: Option<&QueryCoverage>,
        sink: &mut S,
    ) -> Result<()> {
        let (tab, needs) = (self.tab, self.needs);
        let spec = tab.spec;
        let query = tab.query(q_idx);
        let query_length = query.length;
        // A part after one that ended the run (with its row's bytes, `LineSink::row_stop_end`)
        // starts empty: a pool's writer formats the pieces after it, which no one writes.
        self.buf.clear();
        if part.header {
            // A query of a batch that NCBI did not search has no count (`write_query_header`).
            self.table.query_header(
                &mut self.buf,
                tab.query_titles
                    .get(q_idx)
                    .map_or(&b"unknown"[..], |title| title.as_ref()),
                tab.database,
                (!tab.unsearched.get(q_idx).copied().unwrap_or(false))
                    .then(|| blastn_hsp_count(hit_list)),
            )?;
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
            // NCBI's formatter inserts the header and each row's fields into the stream as it
            // prints them: inserted here as they are made, standard output's writes are NCBI's
            // (`report::ostream`; a query's rows inserted at once would be one write of their
            // whole blocks where NCBI writes each block as it fills).
            sink.lines().write_all(&self.buf)?;
            self.buf.clear();
        }
        let Some(hit_list) = hit_list else {
            // `~CBlastTabularInfo` of the query's report flushes the stream.
            sink.lines().ncbi_flush()?;
            return Ok(());
        };
        let searched_length = tab.searched_lengths.get(q_idx).copied().unwrap_or_default();
        // The query's formatter (`TabularRows`).
        let mut rows = TabularRows::default();
        let q_offset = tab.query_offset(q_idx);
        // The query's coverages, made after its header and before its first row as
        // `InsertSubjectScores` makes them; where it throws, every part of the query's report
        // ends the run here, before any row of the part is made (only the first part's end is
        // written: the run ends there). A field list whose text names neither score
        // (`TabularSpec::scores`) makes none.
        let made;
        let coverage = match coverage {
            Some(coverage) => Some(coverage),
            None if tab.spec.scores.any() => {
                made = query_coverage(tab, q_idx, hit_list, &mut self.query_ranges);
                Some(&made)
            }
            None => None,
        };
        let coverage = match coverage {
            Some(Ok(coverage)) => &coverage[..],
            Some(Err(exception)) => return Err(sink.run_end(exception)),
            None => &[],
        };
        let lists = &hit_list.hsplist_array[..];
        // The rows left to write.
        let mut left = part.rows;
        for (list_index, hsp_list) in lists.iter().enumerate().skip(part.list) {
            let Some(first) = hsp_list.hsps.first() else {
                continue;
            };
            if left == 0 {
                return Ok(());
            }
            // The part's first row of the list: a part that starts after the list's first row
            // made none of the list's first row's posts and checks.
            let from = if list_index == part.list { part.hsp } else { 0 };
            let s_idx = first.s_idx as usize;
            // The query Bioseq that the scope finds for the subject (`TabularSubjects::seen_at`),
            // looked up once for its values and its rows' letters.
            let seen = tab.subjects.seen_at(q_idx, s_idx);
            let values = tab
                .subjects
                .values_seen(seen, q_idx, s_idx, spec, tab.app.name())?;
            // The coverages that the list's rows show, made with the query's (`list_coverages`).
            let shown = coverage
                .get(list_index)
                .copied()
                .unwrap_or(ListCoverage::UNSET);
            let subject = values.nucleotide_subject(tab.names, shown.qcovs, shown.qcovus);
            // A subject whose lookups fail shows what the last found subject set
            // (`TabularRows::last_found`), made again from its index.
            let kept_values = match rows.last_found() {
                Some(kept) if self.table.fails(&subject) => {
                    Some(tab.subjects.values_for(q_idx, kept, spec, tab.app.name())?)
                }
                _ => None,
            };
            let kept = kept_values
                .as_ref()
                .map(|values| values.nucleotide_subject(tab.names, -1, -1));
            if from == 0 {
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-838
                // A table whose rows read the subject (every row or none in BLASTN,
                // `TabularSpec::subject_fetch`) loads it at its first row where the query's batch
                // did not prefetch it: the texts of its taxonomy lookups follow the rows before
                // it (`QueryWarnings::subject_read`), before those of the row's own lookups. A
                // table that reads a subject whose load throws outside the subject block ends
                // the run at its first row (`TabularWriter::ends_run`).
                if self.fetches {
                    sink.subject_read(q_idx, hsp_list.oid)?;
                }
                if let Some(end) = self.table.ends_run(
                    &subject,
                    crate::blastinput::app::Program::Blastn,
                    first.num_ident,
                ) {
                    return Err(sink.run_end(end));
                }
            }
            // The subject's `qcovhsp` rule: its rows only divide.
            let qcovhsp = QueryCoveragePerHsp::of_subject(
                tab.ungapped,
                hsp_list.hsps.len(),
                searched_length as i32,
                query_length as i32,
            );
            for hsp in hsp_list.hsps.iter().skip(from) {
                if left == 0 {
                    return Ok(());
                }
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:839-842
                // The row's read of the subject's definition line posts for the bytes of its
                // title that NCBI replaces (`QueryWarnings::title_read`), before the texts of the
                // row's lookups.
                if self
                    .table
                    .title_posts(&subject, sink.title_decodes(), hsp_list.oid)
                {
                    sink.lines().write_all(&self.buf)?;
                    self.buf.clear();
                    sink.title_read(hsp_list.oid)?;
                }
                // The texts of the row's lookups of the taxonomy database (`x_SetTaxInfoAll`,
                // `x_SetTaxInfo`) follow the rows before it.
                if let (Some(names), true) = (tab.names, self.table.sets_subject(&subject)) {
                    sink.lookups(names, spec, subject.taxonomy)?;
                }
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:877-1095
                // After the subject block (when subject lookup fails, NCBI returns early,
                // :877), an HSP whose query row starts below 0 in record coordinates throws
                // `eInvalidDenseg` whenever the field list inspects row 0 through `CAlnVec`.
                if !self.table.fails(&subject) && hsp.starts_left_of_record(q_offset, tab.ungapped)
                {
                    if let Some(exception) =
                        super::left_of_query::tabular_exception(spec, hsp.num_ident)
                    {
                        return Err(sink.run_end(&exception));
                    }
                }
                // A row whose subject's load throws prints none of its letters. The row of a
                // sequence whose Bioseq the scope finds as a query shows that query's letters
                // (line RG item X7-2b, `seen`).
                if needs.rows && !subject.throws() {
                    match seen {
                        Some(found) => found_rows_into(
                            hsp,
                            tab.query_records,
                            found.letters(),
                            &mut self.query_row,
                            &mut self.subject_row,
                        ),
                        None => xml_rows_into(
                            hsp,
                            tab.query_records,
                            tab.letters,
                            &mut self.query_row,
                            &mut self.subject_row,
                        ),
                    }
                    .context("BLASTN tabular rows of a final HSP")?;
                }
                let span = hsp.internal_q_end_0 - hsp.internal_q_offset_0;
                let row = tabular_hsp(
                    hsp,
                    qcovhsp.of_hsp(span, span),
                    needs
                        .rows
                        .then_some((self.query_row.as_slice(), self.subject_row.as_slice())),
                );
                // A row where NCBI has no result ends the run after the bytes before its stop.
                if let Some(stop) = self.table.row(
                    &mut self.buf,
                    &mut rows,
                    &query,
                    &subject,
                    kept.as_ref(),
                    &row,
                ) {
                    let stopped = tab
                        .subjects
                        .stopped_subject((q_idx, stop.subject), stop.lineless);
                    return Err(sink.row_stop_end(&self.buf, stop, stopped, tab.app.name()));
                }
                sink.row(&self.buf)?;
                self.buf.clear();
                left -= 1;
            }
        }
        sink.lines().ncbi_flush()?;
        Ok(())
    }
}

/// The values of one HSP's row: its Seq-align's coordinates, scores and lengths (`SetFields`),
/// its `qcovhsp` (`report::tabular::QueryCoveragePerHsp`), `rows` when a field shows them.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1061-1091
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1100-1121
/// The gaps are the letters of the edit script's gap operations; the gap openings and the
/// identities are the default row's (`write_hsp_rows`).
fn tabular_hsp<'r>(
    hsp: &BlastnHsp,
    qcovhsp: i32,
    rows: Option<(&'r [u8], &'r [u8])>,
) -> TabularHsp<'r> {
    let gaps = hsp.gap_info.as_deref().map_or(0, |ops| {
        ops.iter()
            .filter(|op| !matches!(op, GapEditOp::Sub(_)))
            .map(|op| op.num() as usize)
            .sum()
    });
    TabularHsp {
        q_start: hsp.q_start as i64,
        q_end: hsp.q_end as i64,
        s_start: hsp.s_start as i64,
        s_end: hsp.s_end as i64,
        evalue: crate::report::serial::seqalign::seqalign_evalue_read(hsp.e_value),
        bit_score: hsp.bit_score,
        score: hsp.raw_score,
        length: hsp.length,
        gap_opens: hsp.gapopen,
        gaps,
        num_ident: hsp.num_ident,
        q_frame: 1,
        s_frame: if hsp.s_start > hsp.s_end { -1 } else { 1 },
        rows,
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:288-297
        // A BLASTN alignment (X-drop or greedy) starts and ends with a substitution, so its rows
        // have no end gaps: a `-` at a row's end fills a segment past the query's end (an HSP that
        // NCBI keeps outside its query context, `pairwise::context_letters`), the gap character
        // (`TabularHsp::ops`: no script).
        ops: &[],
        qcovhsp,
    }
}

/// A position of a [`SeqRange`]: `TSeqPos` (`u32`, wrapping as NCBI's) for the query, `u64` for
/// the subject, whose positions reach past 2^32 (line RG-D2 item ls, Owner Q-D2T-LONGSEQ=A,
/// 2026-11-30); a subject range is never empty or wrapped (its HSP's letters), so below 2^32 both
/// widths give the same ranges.
pub(crate) trait RangePos: Copy + Ord + Default {
    const ONE: Self;
    fn wrapping_add(self, other: Self) -> Self;
    fn wrapping_sub(self, other: Self) -> Self;
    fn saturating_sub(self, other: Self) -> Self;
}

macro_rules! range_pos {
    ($($t:ty),*) => {$(
        impl RangePos for $t {
            const ONE: Self = 1;
            #[inline(always)]
            fn wrapping_add(self, other: Self) -> Self {
                <$t>::wrapping_add(self, other)
            }
            #[inline(always)]
            fn wrapping_sub(self, other: Self) -> Self {
                <$t>::wrapping_sub(self, other)
            }
            #[inline(always)]
            fn saturating_sub(self, other: Self) -> Self {
                <$t>::saturating_sub(self, other)
            }
        }
    )*};
}
range_pos!(u32, u64);

/// NCBI's `CRange<TSeqPos>`: `from` and `to_open` as `TSeqPos` (unsigned 32-bit, wrapping), or
/// as `u64` for a subject's range ([`RangePos`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct SeqRange<P = u32> {
    pub(crate) from: P,
    pub(crate) to_open: P,
}

impl<P: RangePos> SeqRange<P> {
    /// `CRange` from `from` to `to` (`Set` calls `SetFrom` with `from` and `SetTo` with `to`,
    /// which is `SetToOpen` with `to` plus 1).
    pub(crate) fn new(from: P, to: P) -> Self {
        SeqRange {
            from,
            to_open: to.wrapping_add(P::ONE),
        }
    }

    pub(crate) fn to(self) -> P {
        self.to_open.wrapping_sub(P::ONE)
    }

    fn is_empty(self) -> bool {
        self.to_open <= self.from
    }

    fn length(self) -> P {
        self.to_open.saturating_sub(self.from)
    }

    /// `CombineWith`.
    pub(crate) fn combine_with(&mut self, r: Self) {
        if !r.is_empty() {
            if !self.is_empty() {
                self.from = self.from.min(r.from);
                self.to_open = self.to_open.max(r.to_open);
            } else {
                *self = r;
            }
        }
    }

    /// `s_FixMinusStrandRange`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4829-4836
    pub(crate) fn fix_minus_strand(self) -> Self {
        if self.from > self.to() {
            SeqRange::new(self.to(), self.from)
        } else {
            self
        }
    }
}

/// NCBI's `CRangeCollection<TSeqPos>`: sorted ranges that do not overlap or touch (the parts of
/// `x_CombineWith`, `x_Subtract` and `GetCoveredLength` that `GetUniqSeqCoverage` calls, with
/// their `TSeqPos` arithmetic).
#[derive(Clone, Debug, Default)]
pub(crate) struct RangeCollection<P = u32>(pub(crate) Vec<SeqRange<P>>);

impl<P: RangePos> RangeCollection<P> {
    /// `lower_bound(begin, end, pos, p)` of `x_CombineWith` and `x_Subtract` (cited below) from
    /// position `start`: the first position of `start..len` whose range is not less than `pos` by
    /// `p` (less: `to_open <= pos`), or `len` when there is none.
    ///
    /// NCBI reference (598d8ae6): c++/include/util/range_coll.hpp:44-51
    /// The ranges are not always in the order of `to_open`: a query gap at the first or last subject
    /// letter of a part gives a query range whose `TSeqPos` arithmetic wrapped (`uniq_seq_coverage`).
    /// The position found then depends on which ranges are compared, so they are compared in the
    /// order NCBI's `lower_bound` compares them (`utils::lower_bound`).
    fn lower_bound(&self, start: usize, pos: P) -> usize {
        lower_bound_by(start, self.0.len(), |i| self.0[i].to_open <= pos)
    }

    /// `x_CombineWith` of a `TRange`.
    ///
    /// NCBI reference (598d8ae6): c++/include/util/range_coll.hpp:321-346
    pub(crate) fn combine_with(&mut self, r: SeqRange<P>) {
        let mut pos_from = r.from;
        let pos_to_open = r.to_open;
        if pos_from == P::default() {
            pos_from = P::ONE;
        }
        let begin = self.lower_bound(0, pos_from.wrapping_sub(P::ONE));
        if begin < self.0.len() && self.0[begin].from <= pos_to_open {
            let mut end = self.lower_bound(begin, pos_to_open);
            self.0[begin].combine_with(r);
            if end < self.0.len() && self.0[end].from <= pos_to_open {
                self.0[begin].to_open = self.0[end].to_open;
                end += 1;
            }
            self.0.drain(begin + 1..end);
        } else {
            self.0.insert(begin, r);
        }
    }

    /// `x_Subtract` of a `TRange`.
    ///
    /// NCBI reference (598d8ae6): c++/include/util/range_coll.hpp:348-376
    pub(crate) fn subtract(&mut self, r: SeqRange<P>) {
        let pos_from = r.from;
        let pos_to_open = r.to_open;
        let mut begin = self.lower_bound(0, pos_from);
        if begin == self.0.len() {
            return;
        }
        if self.0[begin].from < pos_from && self.0[begin].to_open > pos_to_open {
            let range = self.0[begin];
            self.0.insert(begin, range);
            self.0[begin].to_open = pos_from;
            self.0[begin + 1].from = pos_to_open;
        } else {
            if self.0[begin].from < pos_from {
                self.0[begin].to_open = pos_from;
                begin += 1;
            }
            let end = self.lower_bound(begin, pos_to_open);
            if end < self.0.len() && self.0[end].from < pos_to_open {
                self.0[end].from = pos_to_open;
            }
            self.0.drain(begin..end);
        }
    }
}

impl RangeCollection<u32> {
    /// `GetCoveredLength`: the sum of the lengths, in `TSeqPos`.
    pub(crate) fn covered_length(&self) -> u32 {
        self.0
            .iter()
            .fold(0u32, |total, range| total.wrapping_add(range.length()))
    }
}

/// The subject range of an HSP's Seq-align (`GetSeqRange` of row 1, record coordinates, 0-based).
fn subject_range(hsp: &BlastnHsp) -> SeqRange<u64> {
    let (low, high) = (hsp.s_start.min(hsp.s_end), hsp.s_start.max(hsp.s_end));
    SeqRange::new(low as u64 - 1, high as u64 - 1)
}

/// The query range of an HSP's Seq-align (`GetSeqRange` of row 0: the query always ascending).
///
/// NCBI reference (598d8ae6): c++/include/objects/seqalign/Dense_diag.hpp:98-121
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:162-169
fn query_range(hsp: &BlastnHsp, q_offset: usize, ungapped: bool) -> SeqRange {
    if !hsp.starts_left_of_record(q_offset, ungapped) {
        let from = hsp.q_start.min(hsp.q_end).saturating_sub(1) as u32;
        let to = hsp.q_start.max(hsp.q_end).saturating_sub(1) as u32;
        return SeqRange::new(from, to);
    }
    let (from, to) = super::left_of_query::record_query_u32_range(hsp, q_offset, ungapped);
    let range = SeqRange::new(from, to);
    if range.is_empty() {
        SeqRange {
            from: u32::MAX,
            to_open: u32::MAX,
        }
    } else {
        range
    }
}

/// The query position (record coordinates, 0-based) in the column of the HSP's alignment that
/// holds subject position `subject_pos`, -1 where the query has a gap there: `CAlnMap`'s
/// `GetSeqPosFromAlnPos` in row 0 of the column that `GetAlnPosFromSeqPos` gives for
/// `subject_pos` in row 1, on the HSP's Dense-seg, whose subject row ascends and whose query row
/// descends for a minus-strand HSP
/// (`s_CollectSeqAlignData`; the columns are the edit script's).
///
/// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:663-686
fn query_position(hsp: &BlastnHsp, subject_pos: u64, q_offset: usize, ungapped: bool) -> i64 {
    if hsp.starts_left_of_record(q_offset, ungapped) {
        return -1;
    }
    let subject_first = hsp.s_start.min(hsp.s_end) as i64 - 1;
    let target = subject_pos as i64 - subject_first;
    let ungapped = [GapEditOp::Sub(
        (hsp.internal_q_end_0 - hsp.internal_q_offset_0) as u32,
    )];
    let ops = hsp.gap_info.as_deref().unwrap_or(&ungapped);
    // The query letters and subject letters before the current operation.
    let (mut query, mut subject) = (0i64, 0i64);
    for op in ops {
        let n = i64::from(op.num());
        match op {
            GapEditOp::Sub(_) => {
                if target < subject + n {
                    let offset = query + (target - subject);
                    return if hsp.query_frame < 0 {
                        hsp.q_end as i64 - 1 - offset
                    } else {
                        hsp.q_start as i64 - 1 + offset
                    };
                }
                query += n;
                subject += n;
            }
            GapEditOp::Del(_) => {
                if target < subject + n {
                    return -1;
                }
                subject += n;
            }
            GapEditOp::Ins(_) => query += n,
        }
    }
    -1
}

/// `GetUniqSeqCoverage` of one group's HSPs `hsps` in the Seq-align order (`group_coverage`: the
/// HSPs of its lists, in order): the query letters that the HSPs cover, where a part of an HSP
/// whose subject letters an HSP before it covered does not count (its query positions mapped
/// through the alignment's columns). Returns
/// `Err(dense_seg_empty_row_stop())` when a gapped (`!ungapped`) class N HSP enters a whole-range
/// `GetSeqRange` branch on row 0 (`first` or an HSP with no subject overlap against earlier HSPs).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4838-4896
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:235-237
/// A query gap in the column of a part's first or last subject letter gives NCBI the position
/// -1, which the `TSeqPos` range keeps as 2^32 - 1 (the same arithmetic here).
pub(super) fn uniq_seq_coverage<'h>(
    hsps: impl IntoIterator<Item = &'h BlastnHsp>,
    q_offset: usize,
    ungapped: bool,
) -> std::result::Result<u32, crate::ncbi_exception::NcbiException> {
    let mut hsps = hsps.into_iter();
    let Some(first) = hsps.next() else {
        return Ok(0);
    };
    if !ungapped && first.starts_left_of_record(q_offset, false) {
        return Err(super::left_of_query::dense_seg_empty_row_stop());
    }
    let mut subject_ranges = RangeCollection(vec![subject_range(first)]);
    let mut query_ranges = RangeCollection(vec![
        query_range(first, q_offset, ungapped).fix_minus_strand()
    ]);
    for hsp in hsps {
        let align_subject = subject_range(hsp);
        let mut parts = RangeCollection(vec![align_subject]);
        for &covered in &subject_ranges.0 {
            parts.subtract(covered);
        }
        if parts.0.is_empty() {
            continue;
        }
        if parts.0[0] == align_subject {
            if !ungapped && hsp.starts_left_of_record(q_offset, false) {
                return Err(super::left_of_query::dense_seg_empty_row_stop());
            }
            query_ranges.combine_with(query_range(hsp, q_offset, ungapped).fix_minus_strand());
            subject_ranges.combine_with(align_subject);
        } else {
            for part in parts.0 {
                // `SetFrom` and `SetTo` of a `TSignedSeqPos` into the `TSeqPos` range.
                let from = query_position(hsp, part.from, q_offset, ungapped) as u32;
                let to = query_position(hsp, part.to(), q_offset, ungapped) as u32;
                let query_part = SeqRange {
                    from,
                    to_open: to.wrapping_add(1),
                };
                query_ranges.combine_with(query_part.fix_minus_strand());
                subject_ranges.combine_with(part);
            }
        }
    }
    Ok(query_ranges.covered_length())
}

#[cfg(test)]
#[path = "tabular_tests.rs"]
mod tests;
