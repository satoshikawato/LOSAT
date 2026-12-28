//! psiblast's outfmt 0 report of one round of a FASTA query (series PS, item PS5a): the report of
//! `write_blastp_pairwise_report` with the round's number in its head and, after the first round,
//! the description table in two parts, the subjects used in the PSSM's model and found again and
//! those found for the first time (`CBlastFormat::x_DisplayDeflines` with the previous round's
//! inclusion set). The query-anchored reports of outfmt 1 to 4 are the same report with the one
//! section of their view in place of each subject's alignments (item PS15b-2). The round driver
//! (`blastp::blast_engine::psi_round`) writes the epilog after the last round; this writer never
//! does.
//!
//! The writer is a child of `pairwise` and uses its parts. It writes through a type of its own
//! (`RoundWriter`), so that every generic part it calls is an instance of its own and the default
//! report's instances are not shared (the copy rule of DESIGN_ps4 §4.3), and formats the one query
//! of a round serially (no `LOSAT_X_PAIRWISEPAR` pieces).

use super::{
    alignment_id_local, shown_hsp, table_scores, write_blastp_subject_part,
    write_description_row_start, write_description_table, write_no_hits_found, write_query_footer,
    write_query_preamble, write_spaces, write_tblastn_unsearched_query_footer_spacing,
    BlastpPairwiseQuery, BlastpPairwiseReport, HtmlRowMasks, HtmlRows, PairwiseConfig,
    PairwiseDatabase, PairwiseHit, PairwiseView, RowDecoration,
};
use crate::api::local_blast::{FormatProbe, HspIndex};
use crate::report::ostream::ReportWrite;
use crate::report::outfmt6::{format_bitscore_ncbi, format_evalue_ncbi};
use crate::report::query_warnings::{ReportHook, ReportPlace};
use crate::report::x_pairwise_par::{DisplayAt, HitKey, QueryGroup, QuerySections};
use std::io::{self, Write};
use std::sync::Arc;

// PHI-BLAST's round (`-phi_pattern`): its report through this module's writer and sections.
#[path = "phi_round.rs"]
pub(crate) mod phi_round;

/// The report's writer: the caller's stream behind a type that no default report writes through.
struct RoundWriter<'w>(&'w mut dyn ReportWrite);

impl ReportWrite for RoundWriter<'_> {
    fn site(&mut self, site: crate::report::ostream::Site) -> io::Result<()> {
        self.0.site(site)
    }

    fn ncbi_flush(&mut self) -> io::Result<()> {
        self.0.ncbi_flush()
    }
}

impl Write for RoundWriter<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.0.write(buf)
    }

    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        self.0.write_all(buf)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.0.flush()
    }
}

/// The round of a report: its number (`itr.GetIterationNumber()`) and, when the previous round's
/// inclusion set (`itr.GetPreviouslyFoundSeqIds()`) is not empty, whether each subject (by subject
/// index, a database's by rank) is one of it.
#[derive(Clone, Copy)]
pub(crate) struct ReportRound<'a> {
    pub(crate) number: u32,
    pub(crate) found_before: Option<&'a [bool]>,
}

/// The outfmt 0 report of the queries `query_range` of one round of `queries` (the one query of a
/// round), whose `hits` are those queries' (the rows of a window of queries,
/// `pairwise::write_blastp_pairwise_window`): each query's warnings, then its section. No prolog
/// (the search writes it before the first query batch, `pairwise::write_blastp_pairwise_prolog`)
/// and no epilog. `anchored`: the sequences of the query-anchored section of outfmt 1 to 4
/// (`config.view`; `None` for outfmt 0).
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:278-286
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_psiblast_round_report(
    hits: &[PairwiseHit],
    query_range: std::ops::Range<usize>,
    writer: &mut dyn ReportWrite,
    config: &PairwiseConfig,
    queries: &[BlastpPairwiseQuery],
    query_titles: &[Arc<[u8]>],
    subject_titles: &[Arc<[u8]>],
    parsed_subjects: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    subject_sources: &[crate::report::defline::SourceTaxname],
    // The OIDs of a database's subjects by subject index (`BlastpSections::subject_oids`).
    subject_oids: Option<&[u32]>,
    loads: &crate::report::db_subject::HitLoads,
    report: &BlastpPairwiseReport,
    database: Option<&PairwiseDatabase>,
    probe: Option<&mut FormatProbe<'_>>,
    warnings: Option<&mut super::super::query_warnings::QueryWarnings<'_>>,
    round: ReportRound<'_>,
    anchored: Option<&dyn crate::report::query_anchored::ReportSequences>,
    // The found queries' records in their subjects' places (`pairwise::FoundRecords`).
    found: super::FoundRecords<'_>,
) -> io::Result<()> {
    let mut buffered = crate::report::ostream::ReportChunks::new(RoundWriter(writer));
    let writer = &mut buffered;
    let mut hits_by_query: Vec<Vec<(HspIndex, &PairwiseHit)>> = vec![Vec::new(); query_range.len()];
    for (hsp_index, hit) in hits.iter().enumerate() {
        if let Some(bucket) = (hit.hit.q_idx as usize)
            .checked_sub(query_range.start)
            .and_then(|offset| hits_by_query.get_mut(offset))
        {
            bucket.push((hsp_index, hit));
        }
    }
    let sections = RoundSections {
        config,
        queries,
        query_titles,
        report,
        database,
        parsed_subjects,
        subject_sources,
        subject_oids,
        loads,
        found,
        round,
        anchored,
    };
    let written = crate::report::x_pairwise_par::write(
        writer,
        &sections,
        query_range.start,
        &hits_by_query,
        subject_titles,
        probe,
        warnings,
        None,
    );
    if let Err(error) = written {
        let _ = writer.flush();
        return Err(error);
    }
    writer.flush()
}

/// The call's query of a group and the parsed subjects as its report reads them
/// (`RoundSections::parsed_of`).
type ParsedOf<'a> = (
    usize,
    std::borrow::Cow<'a, [Option<Arc<crate::report::db_subject::ParsedSubject>>]>,
);

/// The parts of one round's query report (`BlastpSections` with the round).
struct RoundSections<'a> {
    config: &'a PairwiseConfig,
    queries: &'a [BlastpPairwiseQuery],
    query_titles: &'a [Arc<[u8]>],
    report: &'a BlastpPairwiseReport,
    database: Option<&'a PairwiseDatabase>,
    parsed_subjects: &'a [Option<Arc<crate::report::db_subject::ParsedSubject>>],
    /// The sources of the others' Bioseqs (`pairwise::stored_source`).
    subject_sources: &'a [crate::report::defline::SourceTaxname],
    /// The OIDs of a database's subjects by subject index (`BlastpSections::subject_oids`).
    subject_oids: Option<&'a [u32]>,
    /// The loads of the report's subjects, by subject index (`BlastpSections::loads`).
    loads: &'a crate::report::db_subject::HitLoads,
    /// The found queries' records in their subjects' places (`pairwise::FoundRecords`).
    found: super::FoundRecords<'a>,
    round: ReportRound<'a>,
    /// The sequences of the query-anchored section (outfmt 1 to 4); `None` for outfmt 0.
    anchored: Option<&'a dyn crate::report::query_anchored::ReportSequences>,
}

impl<'a> RoundSections<'a> {
    /// The `-html` inputs of the round's description tables (`PairwiseConfig::html_rows`) of the
    /// call's query `query`, of the subjects `parsed` as the query's report reads them
    /// (`parsed_of`, which gives both), with the loads of its report (`HitLoads::in_report`, as
    /// `thrown`).
    fn html_rows<'p>(&self, (query, parsed): &'p ParsedOf<'a>) -> Option<HtmlRows<'p>>
    where
        'a: 'p,
    {
        self.config.html_rows().map(|(report, after)| HtmlRows {
            report,
            after,
            parsed,
            loads: self.loads.in_report(*query),
        })
    }

    /// The call's query of `group` (`pairwise::group_query`, read once for the table's records and
    /// its `-html` loads, `html_rows`) and the parsed subjects as its report reads them, a found
    /// query's record in its subject's place (line RG item X7-3,
    /// `pairwise::FoundRecords::parsed_of`).
    fn parsed_of(&self, group: &QueryGroup<'_>) -> ParsedOf<'a> {
        let query = super::group_query(group);
        (query, self.found.parsed_of(self.parsed_subjects, query))
    }

    /// The description-table label of a line of hit `key` of `group` (`BlastpSections::head`), that
    /// of the line's subject `s_idx` (`QueryGroup::description_subject`; in the two-part table the
    /// subject of the line's own first HSP): a found query's record in its place
    /// (`pairwise::FoundRecords::parsed_in_hit`).
    fn label(&self, group: &QueryGroup<'_>, key: HitKey, s_idx: u32) -> super::DescriptionLabel {
        let title = group.subject_title(key, s_idx);
        let parsed = self.found.parsed_in_hit(self.parsed_subjects, group, key);
        super::subject_description_label(
            title,
            super::stored_source(self.subject_sources, s_idx),
            &parsed,
            s_idx,
            true,
            // In the scope of the query's batch (line DBID hlb).
            self.loads
                .describes_thrown_in(super::group_query(group), s_idx as usize),
        )
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:529-557
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:578-602
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:613
    /// The two-part table: the Seq-aligns (HSPs) in the report's order, each in the part of its
    /// subject, counted after it is put there, up to `-num_descriptions` (so the bound counts
    /// HSPs, and `-num_descriptions 0` keeps the first: `x_pairwise_par::two_part_lines`, which
    /// also gives the subjects whose description lines the table shows to the refusals and the
    /// loads decided before it, `x_pairwise_par::described_subjects`); each part is a table of its
    /// own over its HSPs (its own column widths), whose rows are its subjects, those that follow
    /// each other in the part and whose ids match in one row; then the blank line
    /// of `x_DisplayDeflines`. `x_ConfigCShowBlastDefline` is called without the number of
    /// descriptions, so neither part leaves its header out.
    fn write_two_part_table<W: Write>(
        &self,
        writer: &mut W,
        group: &QueryGroup<'_>,
        found_before: &[bool],
        place: ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let [repeated, new] = crate::report::x_pairwise_par::two_part_lines(
            group.hsps(),
            |hit| hit.hit.s_idx,
            self.report.num_descriptions,
            found_before,
            |previous, s_idx| self.rejoins(previous, s_idx),
        );
        self.write_part(writer, group, &repeated, true, &mut *place)?;
        writeln!(writer)?;
        self.write_part(writer, group, &new, false, place)?;
        writeln!(writer)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:586-611
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:678-681
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:697-720
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:756-848
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1004-1011,1101,1134
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4261-4309
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:86-87
    /// One part: for an `-html` report, its own read of `./.ncbirc` (even when the part has no
    /// rows), then for the repeat pass the two lines of the Score/E header, then the part's line
    /// and a blank line, then its rows (`write_description_table`'s rows and widths, every row of
    /// the part counted: its `m_NumToShow` is the number of its Seq-aligns, and its `-html`
    /// `blast_rank` counts its rows from 1). A part without rows keeps the header's widths of
    /// "(Bits)" and "Value" (`x_InitDeflineTable`).
    fn write_part<W: Write>(
        &self,
        writer: &mut W,
        group: &QueryGroup<'_>,
        part: &[(HitKey, Vec<&PairwiseHit>)],
        repeat_pass: bool,
        place: ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let parsed = self.parsed_of(group);
        let html = self.html_rows(&parsed);
        if html.is_some() {
            place.at(
                ReportPlace::Html(crate::report::html_ids::HtmlPost::Ncbirc),
                writer,
            )?;
        }
        let rows: Vec<(HitKey, Option<&PairwiseHit>, f64)> = part
            .iter()
            .map(|(key, hits)| {
                (
                    *key,
                    shown_hsp(hits),
                    hits.iter().map(|hit| hit.hit.bit_score).sum(),
                )
            })
            .collect();
        // `write_description_table`'s widths (showdefline.cpp:1059-1142, cited there).
        let mut max_score = super::ncbi_k_bits().len();
        let mut max_evalue = "Value".len();
        let mut max_total = "Total".len();
        for (index, (_, best, total)) in rows.iter().enumerate() {
            let (bits, e_value) = table_scores(*best);
            max_score = max_score.max(format_bitscore_ncbi(bits).len());
            max_evalue = max_evalue.max(format_evalue_ncbi(e_value).len());
            let total_len = format_bitscore_ncbi(*total).len();
            if index + 1 == rows.len() {
                if max_total < total_len {
                    max_score = total_len;
                }
            } else {
                max_total = max_total.max(total_len);
            }
        }
        if repeat_pass {
            write_spaces(writer, 70)?;
            writeln!(writer, "{:<max_score$}    E", "Score")?;
            write!(
                writer,
                "{:<69}",
                "Sequences producing significant alignments:"
            )?;
            writeln!(writer, "{:<max_score$}  Value", super::ncbi_k_bits())?;
            writeln!(writer, "Sequences used in model and found again:")?;
        } else {
            writeln!(
                writer,
                "Sequences not found previously or not previously below threshold:"
            )?;
        }
        writeln!(writer)?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:525-548
        // `x_SplitSeqAlign` puts each Seq-align in a part by its own id, so a line loads, and is
        // named by, the subject of its own first HSP (`x_pairwise_par::described_subjects`).
        let subjects: Vec<u32> = part
            .iter()
            .map(|(key, hits)| {
                hits.first()
                    .map_or_else(|| group.description_subject(*key), |hit| hit.hit.s_idx)
            })
            .collect();
        let end = html.and_then(|html| html.end(&subjects));
        for (index, ((key, best, _), &s_idx)) in rows.iter().zip(&subjects).enumerate() {
            // Each line loads its subject (`write_description_table`).
            place.load(s_idx, writer)?;
            crate::report::x_pairwise_par::end_here(end, index)?;
            let (bits, e_value) = table_scores(*best);
            let bits = format_bitscore_ncbi(bits);
            write_description_row_start(
                writer,
                &self.label(group, *key, s_idx),
                (s_idx, index + 1),
                &bits,
                max_score,
                html,
                &mut *place,
            )?;
            writeln!(writer, "  {:<max_evalue$}", format_evalue_ncbi(e_value))?;
        }
        Ok(())
    }
    /// The alignments of hit `key` in a PHI-BLAST round (`phi_round`): all its HSPs, their rows
    /// with the query feature of `decoration` (`phi_round::PatternRow`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2142-2189
    #[allow(clippy::too_many_arguments)]
    fn phi_subject<W: crate::report::ostream::ReportWrite, D: RowDecoration>(
        &self,
        writer: &mut W,
        probe: Option<&mut FormatProbe<'_>>,
        group: &QueryGroup<'_>,
        key: HitKey,
        display: &mut DisplayAt,
        place: ReportHook<'_, '_, W>,
        decoration: &D,
    ) -> io::Result<()> {
        // As the round's (`subject`): no mask spans; `phi_round` places the subject's load posts
        // itself (`x_pairwise_par::alignment_start`).
        let parsed = self.found.parsed_in_hit(self.parsed_subjects, group, key);
        write_blastp_subject_part(
            writer,
            probe,
            self.config,
            self.database.is_some(),
            (&parsed, self.found),
            self.subject_oids,
            self.subject_sources,
            self.loads,
            group,
            key,
            0..group.subject_hits[&key].len(),
            HtmlRowMasks::new(None, 0),
            (display, |previous, s_idx| self.rejoins(previous, s_idx)),
            place,
            decoration,
        )
    }

    /// The query-anchored section of the aligned subjects of a PHI-BLAST occurrence (`group`,
    /// outfmt 1 to 4, `phi_round`): `alignments`' section with the occurrence's `pattern` row
    /// (`query_anchored::write_decorated_section`). PHI-BLAST's query is a FASTA record, which the
    /// display reads.
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2161-2186
    #[cold]
    fn phi_alignments<W: crate::report::ostream::ReportWrite, D: RowDecoration>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: &QueryGroup<'_>,
        decoration: &D,
    ) -> io::Result<()> {
        let (PairwiseView::QueryAnchored { identity, anchored }, Some(sequences)) =
            (self.config.view, self.anchored)
        else {
            return Err(io::Error::other(
                "LOSAT internal error: a query-anchored report without its sequences",
            ));
        };
        let hsps = super::blastp_section_hsps(
            self.report.num_alignments,
            group,
            (self.parsed_subjects, self.found, Some(self.loads)),
            |s_idx| sequences.subject_is_query(q_idx, s_idx),
            |hsp| sequences.hsp_query(q_idx, hsp),
            false,
        );
        crate::report::query_anchored::write_decorated_section(
            writer,
            crate::report::query_anchored::View {
                identity,
                anchored,
                html: self.config.html.is_some(),
            },
            self.config.line_length,
            &hsps,
            &crate::report::query_anchored::OfQuery::new(sequences, q_idx),
            decoration,
        )
    }

    /// The footer of a query whose context is not valid (no letters): no Karlin block and a search
    /// space of 0.
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:445-478
    fn invalid_foot<W: crate::report::ostream::ReportWrite>(writer: &mut W) -> io::Result<()> {
        // `x_PrintOneQueryFooter`'s first `NcbiEndl` flushes the stream.
        crate::report::ostream::ncbi_endl(writer)?;
        writeln!(writer)?;
        writeln!(writer)?;
        writeln!(writer, "Effective search space used: 0")
    }
}

impl QuerySections for RoundSections<'_> {
    fn num_alignments(&self) -> usize {
        self.report.num_alignments
    }

    fn line_length(&self) -> usize {
        self.config.line_length
    }

    fn sort(&self) -> (crate::report::hit_sort::ReportSort, bool) {
        (self.config.sort, false)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:458-461
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1523-1530
    /// `BlastpSections::given_scores`: blast_formatter sorts an archive's psiblast round as any
    /// other report (`CBlastFormat::PrintOneResultSet`), `-sorthits 3` by the `seq_` scores of
    /// its Seq-aligns; a search's rounds carry none.
    fn given_scores(&self) -> crate::report::hit_sort::GivenScores<'_> {
        self.config.given_scores()
    }

    fn reread(&self) -> crate::report::x_pairwise_par::SortReread<'_> {
        self.config.reread()
    }

    /// `BlastpSections::joins` (`db_subject::rank_search_joins`).
    fn joins(&self, previous: u32, s_idx: u32) -> bool {
        let (joins, _) = crate::report::db_subject::rank_search_joins(self.parsed_subjects);
        joins(previous, s_idx)
    }

    /// `BlastpSections::rejoins`: the lines of the two-part table ask it (`write_two_part_table`;
    /// a search's rounds are not sorted).
    fn rejoins(&self, previous: u32, s_idx: u32) -> bool {
        let (_, rejoins) = crate::report::db_subject::rank_search_joins(self.parsed_subjects);
        rejoins(previous, s_idx)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1474-1476
    /// `Results from round N`, `\n\n`, the query's header, then "No hits found" and the footer,
    /// or the description table (in two parts after a round whose inclusion set is not empty)
    /// and the blank line after it.
    fn head<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: Option<&QueryGroup<'_>>,
        place: ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let (query, report) = (&self.queries[q_idx], self.report);
        let query_title = self
            .query_titles
            .get(q_idx)
            .map_or(&b""[..], |title| title.as_ref());
        write_query_preamble(
            writer,
            Some(super::SectionHeading::Round(self.round.number)),
            query_title,
            query.query_length,
            self.config.html.is_some(),
        )?;
        let Some(group) = group else {
            write_no_hits_found(writer)?;
            if query.batch_skipped {
                write_tblastn_unsearched_query_footer_spacing(writer, false)?;
            } else if !query.valid {
                Self::invalid_foot(writer)?;
            } else {
                write_query_footer(
                    writer,
                    &query.footer(
                        report.ancillary.as_deref(),
                        report.gapped_karlin,
                        report.gumbel,
                        report.gapped,
                    ),
                    false,
                )?;
            }
            return Ok(());
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1532-1545
        // No description table for a query whose first Seq-align is `type global`
        // (`PairwiseConfig::global`); the line feed before the alignments stays.
        if self.config.global {
            return writeln!(writer);
        }
        match self.round.found_before {
            Some(found_before) => self.write_two_part_table(writer, group, found_before, place)?,
            None => write_description_table(
                writer,
                (group.described(report.num_descriptions), &|key| {
                    group.description_subject(key)
                }),
                group.subject_order.len() <= report.num_descriptions,
                &group.subject_hits,
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
                // `blast_formatter` takes a row from its subject's first Seq-align's scores in a
                // round as in any other report (`x_GetScoreInfoForTable`); a search's rounds
                // carry none (`table_values` empty).
                crate::report::pairwise::GivenRows::of(self.config, &group.subject_hit_indices),
                false,
                // psiblast does not hand `-sorthits` to the formatter (psiblast_app.cpp:502):
                // its `config.sort` sorts nothing; blast_formatter hands its own
                // (blast_formatter.cpp:423-424).
                self.config.sort_columns(query.query_length),
                |key| self.label(group, key, group.description_subject(key)),
                place,
                self.html_rows(&self.parsed_of(group)),
                None,
            )?,
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1540-1545
        writeln!(writer)
    }

    /// The alignments of hit `key` (`BlastpSections::subject`, without mask spans: NCBI's
    /// psiblast shows no `<font>` mask spans in any round).
    fn subject<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        probe: Option<&mut FormatProbe<'_>>,
        group: &QueryGroup<'_>,
        key: HitKey,
        part: std::ops::Range<usize>,
        display: &mut DisplayAt,
        place: ReportHook<'_, '_, W>,
    ) -> io::Result<()> {
        let parsed = self.found.parsed_in_hit(self.parsed_subjects, group, key);
        write_blastp_subject_part(
            writer,
            probe,
            self.config,
            self.database.is_some(),
            (&parsed, self.found),
            self.subject_oids,
            self.subject_sources,
            self.loads,
            group,
            key,
            part,
            HtmlRowMasks::new(None, 0),
            (display, |previous, s_idx| self.rejoins(previous, s_idx)),
            place,
            &super::PlainRows,
        )
    }

    fn html_links(&self) -> Option<&crate::report::html_ids::HtmlLinks> {
        self.config.html_links()
    }

    fn alignment_id_is_local(&self, s_idx: u32) -> bool {
        alignment_id_local(self.parsed_subjects, s_idx)
    }

    fn view(&self) -> PairwiseView {
        self.config.view
    }

    /// `BlastpSections::thrown`.
    // In the scope of the query's batch (`HitLoads::thrown_in`).
    fn thrown(
        &self,
        group: &QueryGroup<'_>,
        s_idx: u32,
    ) -> Option<(&crate::ncbi_exception::NcbiException, bool)> {
        super::group_thrown_load(self.loads, group, self.parsed_subjects, s_idx)
    }

    fn unconverted(&self) -> Option<&crate::ncbi_exception::NcbiException> {
        self.config.unconverted.as_deref()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4590-4610
    /// `BlastpSections::alignment_id_texts`.
    fn alignment_id_texts(&self, s_idx: u32) -> Option<[Vec<u8>; 2]> {
        self.config.unconverted.is_some().then(|| {
            super::subject_alignment_id_texts(self.parsed_subjects, self.subject_oids, s_idx)
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1552
    /// The query-anchored section of the query's aligned subjects (`BlastpSections::alignments`);
    /// nothing for outfmt 0, whose subjects' alignments `subject` writes.
    fn alignments<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: &QueryGroup<'_>,
    ) -> io::Result<()> {
        if self.anchored.is_none() {
            return Ok(());
        }
        super::write_anchored_section(writer, self.config, self.anchored, q_idx, |sequences| {
            super::blastp_section_hsps(
                self.report.num_alignments,
                group,
                (self.parsed_subjects, self.found, Some(self.loads)),
                |s_idx| sequences.subject_is_query(q_idx, s_idx),
                |hsp| sequences.hsp_query(q_idx, hsp),
                false,
            )
        })
    }

    /// The footer of a query with hits (`BlastpSections::foot`).
    fn foot<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
    ) -> io::Result<()> {
        let query = &self.queries[q_idx];
        write_query_footer(
            writer,
            &query.footer(
                self.report.ancillary.as_deref(),
                self.report.gapped_karlin,
                self.report.gumbel,
                self.report.gapped,
            ),
            false,
        )
    }
}

/// psiblast's outfmt 0 epilog after the last round (`PrintEpilog`): the blank lines and the
/// footer of `write_blastp_pairwise_report`'s epilog, with `</PRE>\n</BODY>\n</HTML>\n` when
/// `html` (`-html`) is set.
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:561-562
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2281-2292
pub(crate) fn write_psiblast_epilog(
    writer: &mut dyn ReportWrite,
    report: &BlastpPairwiseReport,
    database: Option<&PairwiseDatabase>,
    html: bool,
) -> io::Result<()> {
    let mut buffered = crate::report::ostream::ReportChunks::new(RoundWriter(writer));
    let writer = &mut buffered;
    // The blank lines before the epilog (blast_format.cpp:2249), each a flush.
    crate::report::ostream::ncbi_endl(writer)?;
    crate::report::ostream::ncbi_endl(writer)?;
    super::write_blastp_final_footer(writer, report, database, html)?;
    writer.flush()
}

#[cfg(test)]
#[path = "psiblast_round_tests.rs"]
mod tests;
