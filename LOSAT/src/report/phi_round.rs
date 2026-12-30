//! psiblast's outfmt 0 report of PHI-BLAST's round (`-phi_pattern`, series PS, item PS8a):
//! `CBlastFormat::PrintPhiResult` of one query. The head is a round's (`Results from round 1`, the
//! query's header), then the pattern's line block (`PrintPhiInfo`), a description table for each
//! occurrence of the pattern in the query, and for each occurrence its alignments under
//! `Significant alignments for pattern occurrence i at position p`, whose rows show the
//! occurrence's query columns in a `pattern` row (`PatternRow`, `pairwise::RowDecoration`); then
//! the query's footer. When the first occurrence has no alignment the report says `No hits found`,
//! whatever the other occurrences found.
//!
//! The writer is a child of `psiblast_round` and writes through its writer type and its sections
//! (`RoundSections`), so that no default report's instance is shared.

use super::super::{
    cpp_default_double, write_description_table, write_no_hits_found, write_query_preamble,
    write_spaces, write_tblastn_unsearched_query_footer_spacing, BlastpPairwiseQuery,
    BlastpPairwiseReport, PairwiseConfig, PairwiseDatabase, PairwiseHit, RowDecoration,
    SectionHeading,
};
use super::{ReportRound, RoundSections, RoundWriter};
use crate::api::local_blast::{FormatProbe, HspIndex};
use crate::report::ostream::{DisplaySeqalign, ReportWrite};
use crate::report::query_anchored::{SeqKey, Sequences as _};
use crate::report::query_warnings::ReportPlace;
use crate::report::subject_titles::SubjectTitles;
use crate::report::x_pairwise_par::{QueryGroup, QuerySections};
use std::io::{self, Write};
use std::sync::Arc;

/// The pattern of a query's report (`SPHIQueryInfo`): the pattern's text as NCBI keeps it (upper
/// case), its probability and the query's occurrences (0-based offset and length, in the searched
/// range of the query).
pub(crate) struct PhiQueryInfo<'a> {
    pub(crate) text: &'a [u8],
    pub(crate) probability: f64,
    pub(crate) occurrences: Vec<(u32, u32)>,
}

/// The footer of a PHI-BLAST report (`x_PrintOneQueryFooter` of its query's context).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:445-478
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PhiFooter {
    /// The query is searched: the pattern's Karlin blocks and search space, which the caller has
    /// put in the query's footer values (`phi_hooks::phi_footers`).
    Searched,
    /// The report's query has no letters (its batch's query with letters is searched): no Karlin
    /// block, a search space of 0.
    NoLetters,
    /// NCBI's table has no Karlin block for the matrix and gap costs: -1 in both blocks, no Gumbel
    /// columns and a search space of 0, also with `-searchsp`, as for a query that is not
    /// searched.
    NoStatistics,
}

/// The `pattern` row of an occurrence's alignments: `*` over the alignment columns of the query's
/// positions `from..=to` (the occurrence's offsets, which NCBI's feature takes as positions of the
/// query's record also under `-query_loc`), on the query's row and, in outfmt 0, on an HSP's
/// subject row where the HSP's subject's Seq-id matches the query's (`subject_matches`;
/// `x_GetQueryFeatureList` takes the feature to every row of the query's Seq-id; the
/// query-anchored sections test each row themselves, `query_anchored::prepare_rows`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2142-2150
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4349-4352
#[derive(Clone, Copy)]
pub(crate) struct PatternRow<'a> {
    pub(crate) from: u32,
    pub(crate) to: u32,
    /// Whether subject `s_idx`'s Seq-id matches the query's
    /// (`query_anchored::Sequences::rows_match` of the query and the subject), which each HSP's
    /// outfmt 0 rows ask for the HSP's own subject (`RowDecoration::subject_feature`).
    pub(crate) subject_matches: &'a dyn Fn(u32) -> bool,
}

impl RowDecoration for PatternRow<'_> {
    const FEATURE_ID: &'static str = "pattern";
    const FEATURE_CHAR: u8 = b'*';

    fn feature(&self, rows: &crate::report::query_anchored::HspAlnVec) -> Option<(usize, usize)> {
        rows.feature_columns(0, self.from, self.to)
    }

    fn subject_feature(
        &self,
        rows: &crate::report::query_anchored::HspAlnVec,
        subject: u32,
    ) -> Option<(usize, usize)> {
        if !(self.subject_matches)(subject) {
            return None;
        }
        rows.feature_columns(1, self.from, self.to)
    }

    fn query_positions(&self) -> Option<(u32, u32)> {
        Some((self.from, self.to))
    }
}

/// The outfmt 0 to 4 report of query `q_idx` of PHI-BLAST's round: `occurrence_hits[i]` are the
/// rows of the HSPs of occurrence `i` (its result set), in its result's order, after the messages
/// `result_warning` of the results (`query_warnings::phi_result_warning`), and the footer
/// `footer`; the caller wrote the posts of the batch's queries (`warnings` are the batch's,
/// `QueryWarnings::phi_batch`). No prolog, no epilog. `info` is `None` where NCBI's table had no
/// Karlin block and nothing was searched: no pattern block, no hits. `sequences`: the report's
/// sequences, which give outfmt 1 to 4 (`config.view`) the occurrences' alignments, each one
/// query-anchored section with the pattern's row, and outfmt 0 whether a subject's Seq-id
/// matches the query's (`PatternRow::subject_matches`). With `-html` the tables' and alignments'
/// links are the psiblast round's.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2039-2047
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2068-2199
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_phi_round_report(
    occurrence_hits: &[Vec<PairwiseHit>],
    q_idx: usize,
    result_warning: &[u8],
    info: Option<&PhiQueryInfo<'_>>,
    footer: PhiFooter,
    writer: &mut dyn ReportWrite,
    config: &PairwiseConfig,
    queries: &[BlastpPairwiseQuery],
    query_titles: &[Arc<[u8]>],
    subject_titles: SubjectTitles<'_>,
    parsed_subjects: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    subject_sources: &[crate::report::defline::SourceTaxname],
    loads: &crate::report::db_subject::HitLoads,
    report: &BlastpPairwiseReport,
    database: Option<&PairwiseDatabase>,
    mut probe: Option<&mut FormatProbe<'_>>,
    mut warnings: Option<&mut crate::report::query_warnings::QueryWarnings<'_>>,
    sequences: &dyn crate::report::query_anchored::ReportSequences,
    // The found queries' records in their subjects' places (`pairwise::FoundRecords`), as
    // psiblast's other rounds (`psiblast_round::write_psiblast_round_report`).
    found: super::super::FoundRecords<'_>,
) -> io::Result<()> {
    let mut buffered = crate::report::ostream::ReportChunks::new(RoundWriter(writer));
    let writer = &mut buffered;
    writer.write_all(result_warning)?;
    let sections = RoundSections {
        config,
        queries,
        query_titles,
        report,
        database,
        parsed_subjects,
        subject_sources,
        // PHI-BLAST's search, whose HSPs skip none (`BlastpSections::subject_oids`).
        subject_oids: None,
        loads,
        found,
        round: ReportRound {
            number: 1,
            found_before: None,
        },
        anchored: (config.view != super::super::PairwiseView::Pairwise).then_some(sequences),
    };
    // Each occurrence's group, its HSPs numbered over the query's report.
    let mut first_index: HspIndex = 0;
    let indexed: Vec<Vec<(HspIndex, &PairwiseHit)>> = occurrence_hits
        .iter()
        .map(|hits| {
            let start = first_index;
            first_index += hits.len();
            hits.iter()
                .enumerate()
                .map(|(offset, hit)| (start + offset, hit))
                .collect()
        })
        .collect();
    let groups: Vec<Option<QueryGroup<'_>>> = indexed
        .iter()
        .map(|hits| {
            QueryGroup::new(hits, subject_titles, |previous, s_idx| {
                sections.joins(previous, s_idx)
            })
        })
        .collect();
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2068-2080
    let query_title = query_titles
        .get(q_idx)
        .map_or(&b""[..], |title| title.as_ref());
    write_query_preamble(
        writer,
        Some(SectionHeading::Round(sections.round.number)),
        query_title,
        queries[q_idx].query_length,
        config.html.is_some(),
    )?;
    if let Some(info) = info {
        write_phi_info(writer, info)?;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2108-2115
    if groups.first().is_none_or(Option::is_none) {
        write_no_hits_found(writer)?;
        return write_phi_footer(writer, &sections, q_idx, footer).and_then(|()| writer.flush());
    }
    // NCBI loads each subject that the query's batch did not prefetch at its description line,
    // or one the tables do not show at its alignment's heading (`QueryWarnings::subject_read`);
    // with `-html` its formatter reads its registries (`ReportPlace::Html`).
    let loads = warnings
        .as_deref()
        .is_some_and(|warnings| warnings.reads_loads(q_idx));
    let titles = warnings
        .as_deref()
        .is_some_and(crate::report::query_warnings::QueryWarnings::reads_titles);
    let links = sections.html_links();
    let mut at =
        |place: ReportPlace, writer: &mut crate::report::ostream::ReportChunks<RoundWriter<'_>>| {
            crate::report::x_pairwise_par::at_place(
                warnings.as_deref_mut(),
                links,
                q_idx,
                place,
                writer,
            )
        };
    let mut place =
        crate::report::query_warnings::ReportHooks::new(&mut at, titles).with_loads(loads);
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2118-2128
    for group in &groups {
        match group {
            Some(group) => write_description_table(
                writer,
                (group.described(report.num_descriptions), &|key| {
                    group.description_subject(key)
                }),
                group.subject_order.len() <= report.num_descriptions,
                &group.subject_hits,
                crate::report::pairwise::GivenRows::none(),
                false,
                // psiblast does not hand `-sorthits` to the formatter (psiblast_app.cpp:502).
                None,
                |key| sections.label(group, key, group.description_subject(key)),
                &mut place,
                sections.html_rows(&sections.parsed_of(group)),
                None,
            )?,
            None => write_empty_table(writer, report.num_descriptions)?,
        }
    }
    writeln!(writer)?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2136-2196
    let occurrences = info.map_or(&[][..], |info| &info.occurrences[..]);
    // An HSP's subject row shows the pattern too where the Seq-id of the HSP's own subject matches
    // the query's, by the query-anchored rows' test (`query_anchored::prepare_rows`): NCBI makes
    // each Seq-align's `CAlnVec` and tests its rows, so an HSP of another subject that a hit shows
    // (`QuerySections::joins`: a `-subject` record whose Seq-align id matches that of the one
    // before; copies of one database record have one Seq-id) tests that subject's Seq-id, not
    // the hit's.
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1942-1973
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3961-3965
    let of_query = crate::report::query_anchored::OfQuery::new(sequences, q_idx);
    let subject_matches = |s_idx| of_query.rows_match(SeqKey::Query, SeqKey::Subject(s_idx));
    for (index, (group, &(offset, length))) in groups.iter().zip(occurrences).enumerate() {
        write!(
            writer,
            "\nSignificant alignments for pattern occurrence {} at position {}\n\n",
            index + 1,
            1 + i64::from(offset)
        )?;
        if let Some(group) = group {
            let pattern = PatternRow {
                from: offset,
                to: (offset + length).saturating_sub(1),
                subject_matches: &subject_matches,
            };
            let aligned = group.aligned(report.num_alignments);
            let end = crate::report::x_pairwise_par::alignment_end(&sections, group);
            // Each occurrence's alignments are one `CDisplaySeqalign` (its region and its flush):
            // outfmt 0's of each subject in turn, or outfmt 1 to 4's one section, which loads
            // every aligned subject before its first byte (none without one, `-num_alignments
            // 0`).
            let mut display = DisplaySeqalign::default();
            let mut shown_so_far = crate::report::x_pairwise_par::DisplayAt::start();
            let merges = sections.merges_alignments();
            for (position, &key) in aligned.iter().enumerate() {
                let started = crate::report::x_pairwise_par::alignment_start(
                    &sections,
                    group,
                    end,
                    position,
                    key,
                    &mut *writer,
                    &mut place,
                );
                if let Err(error) = started {
                    // The load that throws ends the run there (`alignment_end`).
                    if end.is_some_and(|(at, _)| at == position) {
                        if let Some(warnings) = warnings.as_deref_mut() {
                            warnings.end_run();
                        }
                        writer.flush()?;
                    }
                    return Err(error);
                }
                if !merges {
                    display.enter(writer)?;
                    sections.phi_subject(
                        writer,
                        probe.as_deref_mut(),
                        group,
                        key,
                        &mut shown_so_far,
                        &mut place,
                        &pattern,
                    )?;
                }
            }
            if merges && !aligned.is_empty() {
                display.enter(writer)?;
                sections.phi_alignments(writer, q_idx, group, &pattern)?;
            }
            display.leave(writer)?;
        }
        writeln!(writer)?;
    }
    write_phi_footer(writer, &sections, q_idx, footer)?;
    writer.flush()
}

/// The footer `footer` of query `q_idx`'s report (`PhiFooter`).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:445-478
fn write_phi_footer<W: ReportWrite>(
    writer: &mut W,
    sections: &RoundSections<'_>,
    q_idx: usize,
    footer: PhiFooter,
) -> io::Result<()> {
    match footer {
        PhiFooter::Searched => sections.foot(writer, q_idx),
        PhiFooter::NoLetters => RoundSections::invalid_foot(writer),
        PhiFooter::NoStatistics => write_tblastn_unsearched_query_footer_spacing(writer, false),
    }
}

/// `PrintPhiInfo`: the number of occurrences, the pattern, their 1-based positions and the
/// pattern's probability (a `double` on a C++ stream, `cpp_default_double`). The pattern is read
/// as a C string (the info's `pattern` member made a `std::string`): it ends at a NUL byte.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:757-779
fn write_phi_info<W: Write>(writer: &mut W, info: &PhiQueryInfo<'_>) -> io::Result<()> {
    writeln!(
        writer,
        "{} occurrence(s) of pattern: ",
        info.occurrences.len()
    )?;
    let text = info
        .text
        .split(|&byte| byte == 0)
        .next()
        .unwrap_or_default();
    writer.write_all(text)?;
    writer.write_all(b" at position(s) ")?;
    for (index, &(offset, _)) in info.occurrences.iter().enumerate() {
        if index > 0 {
            writer.write_all(b", ")?;
        }
        write!(writer, "{}", 1 + i64::from(offset))?;
    }
    writeln!(writer, " of query sequence")?;
    writeln!(
        writer,
        "pattern probability={}",
        cpp_default_double(info.probability)
    )
}

/// The description table of an occurrence without alignments (`CShowBlastDefline` of an empty
/// set): the header's two lines of the widths of `(Bits)` and `Value` and the blank line after
/// them (none with `-num_descriptions 0`, `eNoShowHeader`), then `x_DisplayDeflines`'s line feed.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:756-848
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:605-613
fn write_empty_table<W: Write>(writer: &mut W, num_descriptions: usize) -> io::Result<()> {
    if num_descriptions > 0 {
        let bits = super::super::ncbi_k_bits();
        let width = bits.len();
        write_spaces(writer, 70)?;
        writeln!(writer, "{:<width$}    E", "Score")?;
        write!(
            writer,
            "{:<69}",
            "Sequences producing significant alignments:"
        )?;
        writeln!(writer, "{bits:<width$}  Value")?;
        writeln!(writer)?;
    }
    writeln!(writer)
}

#[cfg(test)]
#[path = "phi_round_tests.rs"]
mod tests;
