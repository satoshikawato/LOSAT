//! NCBI TBLASTN local-subject result formatting.

use std::io::Write;
use std::path::Path;
use std::sync::Arc;

use anyhow::{bail, ensure, Context, Result};

use super::search_gapped::TargetTranslation;
use super::stage_d_pipeline::{LocalStageDScoring, SubjectSetNumbers};
use super::stage_d_results::KappaResultHitList;
use super::stage_d_stats::LocalSubjectParameters;
use super::x_subject_store::SubjectLetters;
use crate::api::local_blast::{FormatProbe, HspIndex, ReportOutputs};
use crate::blastinput::fasta_reader::FastaRecord;
use crate::common::{GapEditOp, Hit};
use crate::config::ProteinScoringSpec;
use crate::core::composition_adjustment::redo_alignment::EMatrixAdjustRule;
use crate::core::subject_pos::SubjectPos;
use crate::report::outfmt6::{
    format_bitscore_ncbi, format_evalue_ncbi_tabular, format_percent_identity_ncbi,
};
use crate::report::pairwise::{
    write_tblastn_pairwise_report, BlastpPairwiseQuery, BlastpPairwiseReport, PairwiseConfig,
    PairwiseDatabase, PairwiseHit, SumN,
};
use crate::report::row_letters::QueryLetters;
use crate::report::subject_titles::SubjectTitles;
use crate::sequence::packed_subject::SubjectNt;
use crate::stats::tables::lookup_protein_params;
use crate::utils::genetic_code::GeneticCode;
use crate::utils::seg::SegParams;

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:385-391
/// The subject set as the reports name it.
pub(super) enum ShownSubjects<'a> {
    /// `-subject`: `User specified sequence set (Input: PATH)`; the records are the whole set,
    /// and `parsed` the ones whose ids `-parse_deflines` read (empty without the option).
    Fasta {
        path: &'a Path,
        parsed: &'a [Option<Arc<crate::report::db_subject::ParsedSubject>>],
        /// The query Bioseqs that NCBI's scope finds for the reported records
        /// (`SubjectFound::check`, line RG-XT item X7-6), by the run's searched query and the
        /// record's subject index; the default asks nothing.
        seen: crate::report::query_bioseq::FoundFrom<'a>,
        /// The archive's listing of the records (`db_subject::archive_listed`), made once by the
        /// run before its search.
        listing: &'a crate::report::db_subject::ArchiveListing,
        /// `ImportRun::rows_match_by_id` of the run.
        rows_match_by_id: bool,
    },
    /// `-db`: the `-db` value (outfmt 7's `# Database:` line), the database's `Database:`
    /// lines (outfmt 0) and the reported sequences by rank (their tabular ids).
    Database {
        name: &'a [u8],
        pairwise: &'a PairwiseDatabase,
        reported: &'a super::database::ReportedSubjects,
        /// The OID of each ordinal id, which names a sequence without parsed Seq-ids.
        oids: crate::seqdb::OidMap<'a>,
        /// `-db_hard_mask` (series NP, M4b PR 2): the search read `B` over the masked bases
        /// (`XDbStream::read_stage`), and the reports count the stored letters
        /// (`recounts_shown_counts`).
        hard_masked: bool,
        /// The query Bioseqs that NCBI's scope finds for the reported sequences
        /// (`report::query_bioseq`), by the run's searched query and the ordinal id.
        seen: crate::report::query_bioseq::FoundFrom<'a>,
    },
}

impl ShownSubjects<'_> {
    /// Whether a mask of a query goes to the rows of a subject of a matching Seq-id too.
    pub(super) fn rows_match_by_id(&self) -> bool {
        match self {
            Self::Fasta {
                rows_match_by_id, ..
            } => *rows_match_by_id,
            Self::Database { .. } => true,
        }
    }

    /// The name in the pairwise report (`report::pairwise::subject_set_definition`: an imported
    /// strategy's subjects, an empty tag, name no input).
    pub(super) fn pairwise_name(&self) -> Vec<u8> {
        match self {
            Self::Fasta { path, .. } => crate::report::pairwise::subject_set_definition(path),
            Self::Database { name, .. } => name.to_vec(),
        }
    }

    /// The name after `# Database: ` (outfmt 7) of a subject set or a database.
    pub(super) fn name(&self) -> Vec<u8> {
        match self {
            Self::Fasta { path, .. } => {
                let mut out = b"User specified sequence set (Input: ".to_vec();
                out.extend_from_slice(&crate::utils::os_bytes::os_str_bytes(path.as_os_str()));
                out.push(b')');
                out
            }
            Self::Database { name, .. } => name.to_vec(),
        }
    }

    /// The ranks of the subjects whose identities the reports count again on their holders'
    /// letters (`database::ReportedSubjects::recounted`; none for `-subject`).
    fn recounted(&self) -> &[usize] {
        match self {
            Self::Fasta { .. } => &[],
            Self::Database { reported, .. } => &reported.recounted,
        }
    }

    /// Whether the report counts (`KappaHspPayload::report_num_ident`) of the hits of the call's
    /// query `q_idx` on the subject of rank `rank` are of a holder's letters, other than the
    /// subject's own (`recount_shown_counts`).
    pub(super) fn counts_holder(&self, q_idx: usize, rank: usize) -> bool {
        self.scoped_at(q_idx, rank).map_or_else(
            || self.recounted().binary_search(&rank).is_ok(),
            |(_, held)| held.recount,
        )
    }

    /// Whether some subject has a record of some query batches only
    /// (`database::ReportedSubjects::scoped`; none for `-subject`).
    fn has_scoped(&self) -> bool {
        matches!(self, Self::Database { reported, .. } if !reported.scoped.is_empty())
    }

    /// The letters that the recount of the ranks `recounted` reads where no report reads the
    /// subjects' letters (`database::ReportedSubjects::recounted_letters`).
    fn recounted_letters(&self) -> Option<SubjectLetters<'_>> {
        match self {
            Self::Fasta { .. } => None,
            Self::Database { reported, .. } => reported.recounted_letters(),
        }
    }

    /// Whether the search read other letters of the database sequences than the reports show
    /// (`-db_hard_mask`: `ShownSubjects::Database::hard_masked`).
    fn hard_masked(&self) -> bool {
        matches!(
            self,
            Self::Database {
                hard_masked: true,
                ..
            }
        )
    }

    /// The `Database:` lines of a database search's pairwise report.
    fn pairwise_database(&self) -> Option<&PairwiseDatabase> {
        match self {
            Self::Fasta { .. } => None,
            Self::Database { pairwise, .. } => Some(pairwise),
        }
    }

    /// The database title of the Seq-annots (`RunRecord::db_title`; NCBI's
    /// `m_DbInfo.front().definition`, the `Database:` line's title), `None` for `-subject`.
    pub(super) fn db_title(&self) -> Option<&[u8]> {
        self.pairwise_database()
            .map(|pairwise| pairwise.definition.as_slice())
    }

    /// The OID of the reported database sequence of rank `rank`, `None` for `-subject`.
    pub(super) fn oid(&self, rank: usize) -> Option<crate::seqdb::Oid> {
        match self {
            Self::Fasta { .. } => None,
            Self::Database { reported, oids, .. } => Some(oids.oid(reported.ordinals[rank])),
        }
    }

    /// The subject whose letters the query-anchored rows read for subject `rank`: a `-db`
    /// sequence's rank that holds the most of its Bioseq's letters
    /// (`database::ReportedSubjects::bioseq_rank`), else `rank`.
    pub(super) fn bioseq_rank(&self, rank: usize) -> usize {
        match self {
            Self::Fasta { .. } => rank,
            Self::Database { reported, .. } => reported.bioseq_rank(rank),
        }
    }

    /// The OIDs of the reported database sequences by rank (none for `-subject`).
    fn report_oids(&self) -> Vec<crate::seqdb::Oid> {
        match self {
            Self::Fasta { .. } => Vec::new(),
            Self::Database { reported, oids, .. } => {
                reported.ordinals.iter().map(|&o| oids.oid(o)).collect()
            }
        }
    }

    /// The reported database sequences with parsed Seq-ids by rank, or the records whose ids
    /// `-parse_deflines` read by index (empty without them).
    pub(super) fn parsed_subjects(
        &self,
    ) -> &[Option<Arc<crate::report::db_subject::ParsedSubject>>] {
        match self {
            Self::Fasta { parsed, .. } => parsed,
            Self::Database { reported, .. } => &reported.parsed,
        }
    }

    /// The sources from which NCBI makes the empty stored titles of the reported database
    /// sequences, by rank (empty for the records of a subject set, and where none has one).
    pub(super) fn subject_sources(&self) -> &[crate::report::defline::SourceTaxname] {
        match self {
            Self::Fasta { .. } => &[],
            Self::Database { reported, .. } => &reported.sources,
        }
    }
}

/// The letters that a query's report reads of subject `rank`: those of the holder whose record
/// that query's batch alone writes for it (`held`, `ShownSubjects::scoped_at` of the pair), else
/// the subject's as `letters` gives them. A caller asks `scoped_at` once per pair and reuses it.
pub(super) fn held_letters<'a>(
    held: Option<(usize, &'a super::database::ScopedSubject)>,
    letters: SubjectLetters<'a>,
    rank: usize,
) -> SubjectNt<'a> {
    match held {
        Some((_, held)) => SubjectNt::Packed(&held.store),
        None => letters.nt(rank),
    }
}

impl<'a> ShownSubjects<'a> {
    /// The record that the report of the call's query `q_idx` writes for the database sequence of
    /// rank `rank` where it is one of some query batches only, with its place among them
    /// (`database::ReportedSubjects::scoped_at`); `None` for `-subject`.
    pub(super) fn scoped_at(
        &self,
        q_idx: usize,
        rank: usize,
    ) -> Option<(usize, &'a super::database::ScopedSubject)> {
        match *self {
            Self::Fasta { .. } => None,
            Self::Database { reported, .. } => reported.scoped_at(q_idx, rank),
        }
    }

    /// The index in the tabular ids (`tabular_subject_ids`) of the id that the report of the
    /// call's query `q_idx` writes for subject `rank`: a record's of some query batches only
    /// after the ranks (`scoped_at`), else the rank's.
    pub(super) fn id_index(&self, q_idx: usize, rank: usize) -> usize {
        match *self {
            Self::Database { reported, .. } => reported
                .scoped_at(q_idx, rank)
                .map_or(rank, |(place, _)| reported.ordinals.len() + place),
            Self::Fasta { .. } => rank,
        }
    }

    /// The records that the reports of the call's queries write for the subjects of `hits` (the
    /// pairwise report's HSPs) where they are of some query batches only (`scoped_at`), by (query,
    /// rank) ascending, as the pairwise report reads them in the subjects' places
    /// (`pairwise::FoundRecords`). Not where the scope finds a query for the subject (`finds`),
    /// which it writes first (`pairwise_hits`). Empty where no subject has one (no heap is taken).
    pub(super) fn scoped_records(
        &self,
        hits: &[PairwiseHit],
        finds: crate::report::pairwise::ReportedFinds<'_>,
    ) -> Vec<crate::report::pairwise::FoundRecord> {
        let Self::Database { reported, .. } = *self else {
            return Vec::new();
        };
        if reported.scoped.is_empty() {
            return Vec::new();
        }
        let mut records = Vec::new();
        for hit in hits {
            let pair = (hit.hit.q_idx, hit.hit.s_idx);
            let (q_idx, rank) = (pair.0 as usize, pair.1 as usize);
            if let Some((_, held)) = reported.scoped_at(q_idx, rank) {
                if finds.of(q_idx, rank).is_none() {
                    records.push((pair, Arc::clone(&held.bioseq.record)));
                }
            }
        }
        records.sort_by_key(|&(pair, _)| pair);
        records.dedup_by_key(|&mut (pair, _)| pair);
        records
    }

    /// The library's records of the pairs of `hits` whose query's batch alone writes a holder's
    /// record for the subject (`scoped_at`): the holder's id and length, as the tables write them
    /// (`tabular::values_at`; the id as `common::database::library_subject` names a sequence),
    /// one per pair of adjacent HSPs. Empty where no subject has one (no heap is taken).
    pub(super) fn scoped_subjects(
        &self,
        hits: &[PairwiseHit],
    ) -> Vec<crate::api::local_blast::FoundSubject> {
        let Self::Database { reported, .. } = *self else {
            return Vec::new();
        };
        if reported.scoped.is_empty() {
            return Vec::new();
        }
        let mut subjects: Vec<crate::api::local_blast::FoundSubject> = Vec::new();
        for hit in hits {
            let pair = (hit.hit.q_idx, hit.hit.s_idx);
            if subjects.last().is_some_and(|last| last.pair == pair) {
                continue;
            }
            if let Some((_, held)) = reported.scoped_at(pair.0 as usize, pair.1 as usize) {
                let record = &held.bioseq.record;
                subjects.push(crate::api::local_blast::FoundSubject {
                    pair,
                    id: crate::api::Id::new(
                        &crate::algorithm::common::database::library_parsed_id(
                            record,
                            record.first_title(),
                            false,
                        ),
                    ),
                    length: held.length,
                });
            }
        }
        subjects
    }

    /// The archive's listing of the run's `-subject` records; each its own for a database.
    pub(super) fn archive_listing(&self) -> &'a crate::report::db_subject::ArchiveListing {
        match *self {
            Self::Fasta { listing, .. } => listing,
            Self::Database { .. } => crate::report::db_subject::ArchiveListing::own(),
        }
    }

    /// The reported database sequence of rank `rank` when it has parsed Seq-ids, or the record
    /// of index `rank` whose ids `-parse_deflines` read.
    pub(super) fn parsed_subject(
        &self,
        rank: usize,
    ) -> Option<&'a crate::report::db_subject::ParsedSubject> {
        match *self {
            Self::Fasta { parsed, .. } => parsed.get(rank).and_then(Option::as_deref),
            Self::Database { reported, .. } => reported.parsed_subject(rank),
        }
    }

    /// The Seq-align id of the subject of rank `rank` (`records`, the subject set's records): its
    /// parsed Seq-align id (`parsed_subject`), else the OID's `gnl|BL_ORD_ID|n` or the record's
    /// local id.
    pub(super) fn seq_id(
        &self,
        rank: usize,
        records: &'a [FastaRecord],
    ) -> crate::report::seqid::SeqId<'a> {
        match (self.parsed_subject(rank), self.oid(rank)) {
            (Some(parsed), _) => crate::report::seqid::SeqId::Db(parsed.alignment_id()),
            (None, Some(oid)) => crate::report::seqid::SeqId::BlOrdId(oid),
            (None, None) => crate::report::seqid::SeqId::Local(&records[rank].local_id),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:759-835,1411-1458
    /// `-db`: the lengths of the records the reports show where a holder of another length gives
    /// one (`database::ReportedSubjects::placements`), else `fasta`.
    pub(super) fn placements<'b>(
        &self,
        fasta: &'b crate::blastinput::seq_range::Placements,
    ) -> &'b crate::blastinput::seq_range::Placements
    where
        'a: 'b,
    {
        match *self {
            Self::Database { reported, .. } => &reported.placements,
            Self::Fasta { .. } => fasta,
        }
    }

    /// `-db`: the finds `seen` of the reported sequences (`reported`'s ordinal ids and records, by
    /// rank), the one owner of what the reports write for a sequence that the scope finds or
    /// describes as a query (`report::pairwise::ReportedFinds`, line RG item X7-3); `-subject`:
    /// none.
    pub(super) fn reported_finds(&self) -> crate::report::pairwise::ReportedFinds<'a> {
        match *self {
            Self::Database { reported, seen, .. } => crate::report::pairwise::ReportedFinds::new(
                seen,
                Some(&reported.ordinals),
                &reported.parsed,
            ),
            Self::Fasta { .. } => crate::report::pairwise::ReportedFinds::default(),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:759-835,1411-1458:
// The formatter receives already sorted query hitlists from Stage D.
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:429-467:
// Each requested format prints the same final result without searching again.
/// The number of the BLAST archive among the formats (outfmt 11).
pub(super) const ARCHIVE_FORMAT: i32 = 11;

/// The format number of a checked `-outfmt` value, as NCBI's `ParseFormattingString` reads
/// it (a custom specification of outfmt 0 is ignored); -1 for a value it does not read.
pub(super) fn format_number(outfmt: impl AsRef<[u8]>) -> i32 {
    crate::blastinput::app::parse_formatting_string(outfmt).map_or(-1, |choice| choice.number)
}

/// The XML2 / JSON document of a checked `-outfmt` value (16, 15, 14 or 13; `None` for the
/// others). Outfmt 13 and 14 write side files next to `-out`, or to the caller's receiver of them
/// (`OutputSink::Files`); a `run_local` call with neither stops at NCBI's XInclude check.
pub(super) fn xml2_kind(outfmt: impl AsRef<[u8]>) -> Option<crate::report::blast_xml2::Xml2Kind> {
    use crate::blastinput::app::ReportFormat;
    crate::report::blast_xml2::Xml2Kind::of(ReportFormat::from_number(format_number(outfmt))?)
}

/// The number and the table (`tabular::tabular_spec`) of each checked `-outfmt` value `outfmts`,
/// for `found_writers`.
pub(super) fn found_formats<O: AsRef<[u8]>>(
    outfmts: impl IntoIterator<Item = O>,
) -> Vec<(i32, Option<crate::report::tabular::TabularSpec>)> {
    outfmts
        .into_iter()
        .map(|outfmt| {
            let outfmt = outfmt.as_ref();
            (format_number(outfmt), super::tabular::tabular_spec(outfmt))
        })
        .collect()
}

/// The reports `formats` (`found_formats`) as line RG item X7 sorts them
/// (`report::query_bioseq::FoundWriters`).
pub(super) fn found_writers(
    formats: &[(i32, Option<crate::report::tabular::TabularSpec>)],
) -> crate::report::query_bioseq::FoundWriters<'_> {
    use crate::report::query_bioseq::FoundWriter;
    crate::report::query_bioseq::FoundWriters {
        program: crate::blastinput::app::Program::Tblastn,
        writers: formats
            .iter()
            .map(|(number, spec)| match number {
                0 => FoundWriter::Pairwise,
                1..=4 => FoundWriter::Anchored,
                8 | 9 | 11 | 12 => FoundWriter::Annots,
                18 if spec.is_none() => FoundWriter::TaxReport,
                6 | 7 | 10 | 18 | 20 => FoundWriter::Table(spec.as_ref()),
                17 => FoundWriter::Sam {
                    target_letters: false,
                },
                5 => FoundWriter::Xml,
                _ => FoundWriter::Structured,
            })
            .collect(),
        search_reads: crate::report::query_bioseq::SearchReads::None,
        finds: crate::report::query_bioseq::WrittenFinds::All,
        alone: false,
        split: false,
    }
}

/// `found_writers` of a `-subject` run: its archive (outfmt 11) writes every subject record's
/// Bioseq (`FoundWriter::SubjectArchive`, line RG-XT item X7-6).
pub(super) fn subject_found_writers(
    formats: &[(i32, Option<crate::report::tabular::TabularSpec>)],
) -> crate::report::query_bioseq::FoundWriters<'_> {
    let mut writers = found_writers(formats);
    for (writer, (number, _)) in writers.writers.iter_mut().zip(formats) {
        if *number == 11 {
            *writer = crate::report::query_bioseq::FoundWriter::SubjectArchive;
        }
    }
    writers
}

/// Whether a checked `-outfmt` value is a format of the structured XML family that takes the
/// path of outfmt 5: BLAST XML (5) and the XML2 and JSON documents (16, 15, 14, 13).
pub(super) fn is_structured_xml(outfmt: impl AsRef<[u8]>) -> bool {
    let outfmt = outfmt.as_ref();
    format_number(outfmt) == 5 || xml2_kind(outfmt).is_some()
}

/// Whether the reports of `outputs` read the letters of the subjects
/// (`formats_read_subject_letters`), for the PSSM query `pssm` (`-in_pssm`) when there is one
/// and in a search with `-db_hard_mask` (`hard_masked`) (`recounts_shown_counts`). The one
/// decision of whether the reported database sequences keep their letters
/// (`database::reported_subjects`) and whether `render` counts again.
pub(super) fn reads_subject_letters(
    outputs: &ReportOutputs<'_>,
    pssm: Option<&crate::algorithm::pssm_search::PsiSearch>,
    hard_masked: bool,
    has_nullb: bool,
) -> bool {
    formats_read_subject_letters(
        outputs.hits.is_some(),
        recounts_shown_counts(pssm, hard_masked) || has_nullb,
        outputs.formats.iter().map(|format| format.outfmt),
    )
}

/// Whether the reports `outfmts` (with `hits`, the caller's hit records) read the letters of the
/// subjects: outfmt 0 and the hit records (`pairwise_hits`), the XML family
/// (`blast_xml::XmlReport::write`) and the tabular rows (`tabular::reads_rows`), and with
/// `recounted` (a query whose reports count its HSPs again from their rows,
/// `recounts_shown_counts`) every tabular report, whose identities, positives and mismatches are
/// then the rows'. The Seq-aligns and the archive (8, 9, 11, 12) and the other tabular reports
/// (`write_tabular`, the default rows of 6 and 7, has no spec) read the lengths alone: their
/// counts are the search's. A value that this does not know reads them.
fn formats_read_subject_letters<O: AsRef<[u8]>>(
    hits: bool,
    recounted: bool,
    mut outfmts: impl Iterator<Item = O>,
) -> bool {
    hits || outfmts.any(|outfmt| {
        let outfmt = outfmt.as_ref();
        match format_number(outfmt) {
            8 | 9 | 11 | 12 => false,
            6 | 7 | 10 | 20 => {
                recounted
                    || super::tabular::tabular_spec(outfmt)
                        .is_some_and(|spec| super::tabular::reads_rows(&spec))
            }
            // The organism report (`report::tax_report`) shows scores and definition lines.
            18 => false,
            _ => true,
        }
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:121, :196 (cited at
// `blast_xml2::reports_held`)
/// Where TBLASTN's run of the formats `formats` stops for a matrix name `matrix_name` that NCBI's
/// BLAST XML report data does not know (`blast_xml::matrix::xml_formatting_failure`), with the
/// facts of the search: no database (`-subject`, `m_IsBl2Seq`) and `-in_pssm` (PSI-TBLASTN,
/// `m_IsIterative`). The one decision behind the search strategy's last request
/// (`tblastn_app::search`) and the error of `render`.
pub(super) fn xml_matrix_failure(
    formats: &[crate::api::local_blast::FormatOutput<'_>],
    matrix_name: &str,
    database: bool,
    pssm: bool,
) -> Option<crate::report::blast_xml::matrix::XmlMatrixFailure> {
    crate::report::blast_xml::matrix::xml_formatting_failure(
        formats.iter().map(|format| format.outfmt),
        matrix_name,
        !database,
        super::in_pssm::program_type(pssm)
            .is_some_and(crate::report::record::ProgramType::is_iterative),
    )
}

/// The ranges of a search as the reports use them: where the searched letters of each
/// query and subject lie in its record (`-query_loc`, `-subject_loc`), whether the
/// reports end with the epilog (a search that stops at a query batch writes none), and under
/// `-parse_deflines` the scopes of the queries, whose Seq-ids place the XML failure of a held
/// report (`query_batch::QueryScopes::xml_failing_query`).
pub(super) struct ReportRanges<'a> {
    pub queries: &'a crate::blastinput::seq_range::Placements,
    pub subjects: &'a crate::blastinput::seq_range::Placements,
    pub epilog: bool,
    pub query_scopes: Option<&'a crate::blastinput::query_batch::QueryScopes>,
}

#[allow(clippy::too_many_arguments)]
pub(super) fn render(
    outputs: &mut ReportOutputs<'_>,
    query_records: &[FastaRecord],
    subject_records: &[FastaRecord],
    subject_letters: SubjectLetters<'_>,
    shown: &ShownSubjects<'_>,
    subject_set: SubjectSetNumbers,
    hitlists: &mut [KappaResultHitList],
    parameters: &LocalSubjectParameters,
    ungapped_karlin: &[crate::stats::tables::KarlinParams],
    query_validity: &[bool],
    query_batch_skipped: &[bool],
    scoring: LocalStageDScoring,
    matrix_name: &str,
    report_counts: crate::blastinput::report_counts::ReportCounts,
    formatting: crate::blastinput::report_counts::FormattingArgs,
    genetic_code: u8,
    seg: Option<&SegParams>,
    // The `-seg` options as NCBI's filter string prints them (`SegSpec::filter_options`), not the
    // SEG parameters `seg` (a value not above 0 or NaN there is SEG's default, a hicut below the
    // locut the locut): BLAST XML's `Parameters_filter`.
    seg_filter: Option<(i32, f64, f64)>,
    mask_lowercase: bool,
    query_posts: &[crate::report::diag_log::Posts],
    // The texts of the subjects that each query's report reads one by one (its batch's prefetch
    // off), by query, which the first format's writer places where it reads them
    // (`QueryWarnings::subject_read`).
    query_reads: &[crate::report::query_warnings::QueryReads],
    ranges: &ReportRanges<'_>,
    xml_values: super::blast_xml::XmlValues<'_>,
    xml_taxa: super::database::XmlTaxa,
    out: Option<&std::path::Path>,
    archive: Option<&super::archive::ArchiveRender<'_>>,
    tabular: &super::tabular::TabularInputs,
    // `-in_pssm` (PSI-TBLASTN): the query's PSSM, whose reports (outfmt 0, 6, 7 and 10) name the
    // program PSITBLASTN, show no query masks and print the PSSM's gapped Karlin-Altschul values.
    pssm: Option<&crate::algorithm::pssm_search::PsiSearch>,
    // `-show_gis`: the labels of the query-anchored sections (outfmt 1 to 4) and the found
    // queries' records (`found_list`, which every report view reads).
    show_gis: bool,
    // The first searched query of each query batch (NCBI's scope of the batch's queries, which
    // the query-anchored formats' refusals read); empty: one batch.
    batch_starts: &[usize],
) -> Result<()> {
    ensure!(
        query_records.len() == hitlists.len(),
        "TBLASTN report query count mismatch"
    );
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:94
    let program = if pssm.is_some() {
        super::in_pssm::PROGRAM
    } else {
        "TBLASTN"
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1572-1577:
    // Sorts each HSP list by E-value (`Blast_HSPListSortByEvalue`) during Seq-align conversion.
    // `-subject`'s Seq-loc mapper maps the HSPs then, once, before any format reads them.
    let remaps = matches!(shown, ShownSubjects::Fasta { .. });
    for hitlist in hitlists.iter_mut() {
        hitlist.put_in_report_order(remaps, |oid| subject_letters.length(oid));
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:270,327
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:2901-2905
    // When `-subject` remapping leaves a NULLB-start alignment with no aligned segments,
    // `CSeq_align_Mapper_Base::GetDstAlign` throws `CAnnotMapperException::eBadAlignment` inside
    // `CPsiBlast::Run` — after `CBlastFormat::PrintProlog` and before any query's report.
    if super::nullb_report::has_mapped_empty(hitlists) {
        write_mapped_empty_prologs(
            outputs,
            subject_records,
            subject_letters,
            shown,
            subject_set,
            parameters,
            scoring,
            matrix_name,
            report_counts,
            formatting,
            ranges,
            tabular,
            pssm,
            archive,
        )?;
        let exc = super::nullb_report::mapped_empty_alignment_exception();
        return Err(crate::cli::NativeError::exception(&exc).into());
    }
    // A PSSM query's Bioseq letters where they are not its record's, which the reports read; its
    // counts are the rows' where its reports read other letters than its search and a report
    // reads the subjects' letters (`reads_subject_letters`; the Seq-aligns keep the search's).
    let query_bioseq = pssm.and_then(|psi| psi.bioseq_letters.as_deref());
    let hard_masked = shown.hard_masked();
    let has_nullb = pssm.is_some() && super::nullb_report::hitlists_have_nullb(hitlists);
    // A held subject's counts are counted again wherever a report prints them (its stores are
    // kept, `database::ReportedSubjects::recounted`); the other subjects' where a report reads
    // the subjects' letters (`reads`).
    let held = shown.recounted();
    let reads = reads_subject_letters(outputs, pssm, hard_masked, has_nullb);
    if !held.is_empty()
        || shown.has_scoped()
        || (recounts_shown_counts(pssm, hard_masked) || has_nullb) && reads
    {
        recount_shown_counts(
            query_records,
            query_bioseq,
            shown.recounted_letters().unwrap_or(subject_letters),
            hitlists,
            genetic_code,
            (hard_masked, has_nullb, held),
            (reads, shown),
        )?;
    }
    // BLAST XML (outfmt 5, and the XML2 and JSON documents of 15 and 16): its texts are made,
    // and a title that NCBI crashes on (`names::Refusal`) is refused, before any format writes
    // (`-out` is already created, empty, as NCBI's).
    //
    // NCBI writes the XML2 and JSON documents' start before the search (`PrintProlog`) and
    // fails for a matrix of its formatting table's that it does not know when it makes a report's
    // data (`xml_matrix_failure`): that of the run's first query, or where the report is held
    // (`XmlMatrixFailure::SecondQueryOrEnd`) of NCBI's next query of another Seq-id
    // (`QueryScopes::xml_failing_query` of the scopes, `ranges.query_scopes`), in the batch of that
    // query, or for a run whose held report has no such query
    // in `PrintEpilog` (blast_format.cpp:2204-2212, cited at
    // `blast_xml::matrix::XmlMatrixFailure`) unless the run stops before (`ranges.epilog`; the
    // caller writes that stop). The start alone is written then (probe `tblastn_sub_lcmatrix`),
    // and the posts of the queries up to the failing one: the reader's messages of their batches
    // and NCBI's posts of the bytes replaced in the batches' search strategy requests.
    // (The search strategy's file holds the requests up to the failing batch's: `search` stops
    // the requests after it with the same decision, `StrategyExport::stop_after`.)
    if let Some(failure) = xml_matrix_failure(
        &outputs.formats,
        matrix_name,
        matches!(shown, ShownSubjects::Database { .. }),
        pssm.is_some(),
    )
    .map(|failure| {
        crate::blastinput::query_batch::QueryScopes::xml_failing_query(ranges.query_scopes, failure)
    })
    .filter(|_| !query_records.is_empty())
    {
        for format in outputs.formats.iter_mut() {
            if format.refusal.refused() {
                continue;
            }
            if let Some(kind) = xml2_kind(format.outfmt) {
                let mut writer = format.sink.open()?;
                writer.write_all(&crate::report::blast_xml2::framing::prolog_bytes(kind))?;
                writer.flush()?;
            }
        }
        let failing = failure.query().filter(|&query| query < query_records.len());
        for posts in query_posts
            .iter()
            .take(failing.map_or(query_records.len(), |query| query + 1))
        {
            posts.write(
                &mut *outputs.diagnostics,
                archive.map(|render| render.handle),
            )?;
        }
        if failing.is_some() || (ranges.epilog && failure.fails_at_end(query_records.len())) {
            return Err(crate::report::blast_xml::matrix::unsupported_score_matrix());
        }
        return Ok(());
    }
    // The tabular subject IDs, made before any format is written: a subject that NCBI
    // writes part of a row for and then stops at (RP-20) is rejected first
    // (`tabular_subject_ids`). The tabular formats 6, 7, 10 and 20 show them, not the organism
    // report (`report::tabular::writes_rows`).
    let shows_ids = |format: &crate::api::local_blast::FormatOutput<'_>| {
        matches!(format_number(format.outfmt), 6 | 7 | 10 | 18 | 20)
            && crate::report::tabular::writes_rows(
                super::tabular::tabular_spec(format.outfmt).as_ref(),
            )
    };
    let subject_ids = if outputs.formats.iter().any(shows_ids) {
        match shown {
            ShownSubjects::Fasta { .. } => tabular_subject_ids(subject_records),
            ShownSubjects::Database { reported, oids, .. } => reported.tabular_subject_ids(
                *oids,
                outputs.formats.iter().any(|format| {
                    shows_ids(format)
                        && crate::report::tabular::reads_subject(
                            super::tabular::tabular_spec(format.outfmt).as_ref(),
                            crate::blastinput::app::Program::Tblastn,
                        )
                }),
            )?,
        }
    } else {
        Vec::new()
    };
    let hitlists: &[KappaResultHitList] = hitlists;
    let xml_is_xml2 = outputs
        .formats
        .iter()
        .any(|format| xml2_kind(format.outfmt).is_some());
    // Every structured format is XML2 or JSON (outfmt 5 is not among them; the library takes
    // several formats).
    let xml_only_xml2 = outputs
        .formats
        .iter()
        .filter(|format| is_structured_xml(format.outfmt))
        .all(|format| xml2_kind(format.outfmt).is_some());
    let xml = if outputs
        .formats
        .iter()
        .any(|format| is_structured_xml(format.outfmt))
    {
        Some(super::blast_xml::prepare(
            xml_values,
            query_records,
            subject_records,
            subject_letters,
            shown,
            hitlists,
            parameters,
            ungapped_karlin,
            query_validity,
            query_batch_skipped,
            scoring,
            matrix_name,
            seg_filter,
            ranges,
            xml_is_xml2,
            xml_only_xml2,
            xml_taxa,
            pssm,
        )?)
    } else {
        None
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411:
    // The alignments are rendered once from the final result, for outfmt 0 and for
    // the caller's hit records, in the order of the tabular rows.
    let anchored_formats = outputs
        .formats
        .iter()
        .any(|format| (1..=4).contains(&format_number(format.outfmt)));
    // The masks of the rows, kept for the sections of outfmt 1 to 4 only (`pairwise_hits`), and
    // under `-html` those of each hit's rows (the spans of outfmt 0).
    let mut section_masks: Vec<Vec<(usize, usize)>> = Vec::new();
    let mut html_masks = tabular.html.is_some().then(Vec::new);
    // The pairwise views of the formats (outfmt 0 to 4).
    let pairwise_views: Vec<crate::report::pairwise::PairwiseView> = outputs
        .formats
        .iter()
        .filter_map(|format| {
            crate::blastinput::app::ReportFormat::from_number(format_number(format.outfmt))
                .and_then(crate::report::pairwise::PairwiseView::of)
        })
        .collect();
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331
    // The reported sequences whose Bioseq NCBI's scope finds as a query (line RG item X7-3,
    // `report::pairwise::ReportedFinds`), where a pairwise format (outfmt 0 to 4) is written: the
    // rows of such a pair read that query's letters (`pairwise_hits`), and the reports write its
    // record in the subject's place (`found_list`), the query-anchored sections its Bioseq
    // (`anchored::AnchoredSequences`).
    let finds = if !pairwise_views.is_empty() {
        shown.reported_finds()
    } else {
        crate::report::pairwise::ReportedFinds::default()
    };
    let pairwise_hits = if outputs.hits.is_some()
        || outputs
            .formats
            .iter()
            .any(|format| (0..=4).contains(&format_number(format.outfmt)))
    {
        Some(std::sync::Arc::new(pairwise_hits(
            query_records,
            subject_records,
            shown,
            subject_letters,
            hitlists,
            scoring,
            genetic_code,
            seg,
            mask_lowercase,
            ranges,
            crate::report::record::carries_query_masks(super::in_pssm::program_type(
                pssm.is_some(),
            )),
            query_bioseq,
            anchored_formats.then_some(&mut section_masks),
            html_masks.as_mut(),
            finds,
        )?))
    } else {
        None
    };
    // The found queries' records by (query, rank), ascending (`ReportedFinds::records`, each by
    // its query Bioseq's molecule), which outfmt 0 to 4 write; empty where the scope finds and
    // describes none, which costs one test.
    let mut found_list = finds.records(
        hitlists.iter().enumerate().flat_map(|(q_idx, hitlist)| {
            hitlist
                .lists()
                .iter()
                .filter(|list| !list.hsps.hsps.is_empty())
                .filter_map(move |list| {
                    Some((u32::try_from(q_idx).ok()?, u32::try_from(list.oid).ok()?))
                })
        }),
        show_gis,
    );
    // The holders' records that the reports of some query batches only write for subjects, by
    // (query, rank) (`ShownSubjects::scoped_records`, line DBID hlb step 2e), in the same list:
    // the description lines and the headings read both in the subjects' places. A holder's record
    // takes the place of the subject's own with a query's title (`described_record`), as one of
    // every batch does (`ReportedFinds::holds_other`).
    let scoped_list = match pairwise_hits.as_deref() {
        Some(rows) if !pairwise_views.is_empty() => shown.scoped_records(rows, finds),
        _ => Vec::new(),
    };
    if !scoped_list.is_empty() {
        found_list.retain(|(pair, _)| {
            scoped_list
                .binary_search_by_key(pair, |&(scoped, _)| scoped)
                .is_err()
        });
        found_list.extend(scoped_list.iter().cloned());
        found_list.sort_unstable_by_key(|&(pair, _)| pair);
    }
    let found = crate::report::pairwise::FoundRecords::new(&found_list);
    let scoped_records = crate::report::pairwise::FoundRecords::new(&scoped_list);
    // The scopes of the run's queries, by the run's numbers.
    let shown_scopes = ranges.query_scopes.map(|scopes| scopes.numbered_from(0));
    if let (Some(hits_sink), Some(pairwise_hits)) = (outputs.hits.as_mut(), pairwise_hits.as_ref())
    {
        hits_sink(std::sync::Arc::clone(pairwise_hits));
        // A database sequence that the scope finds as a query of the report has that query's id
        // and length in the tables (`common::tabular::TabularSubjects`), and one for which the
        // query's batch alone writes a holder's record has the holder's (`tabular::values_at`);
        // so in the caller's records (`FormatObserver::found_subjects`), in one call.
        if let (ShownSubjects::Database { reported, seen, .. }, Some(observer)) =
            (shown, outputs.observer.as_deref_mut())
        {
            let mut subjects = if seen.any() {
                crate::api::local_blast::FoundSubject::of_hits(pairwise_hits, |q, rank| {
                    seen.of(q, *reported.ordinals.get(rank)?)
                })
            } else {
                Vec::new()
            };
            let scoped = shown.scoped_subjects(pairwise_hits);
            if !scoped.is_empty() {
                // The found query's first: the tables write it where the scope finds one
                // (`values_at` reads the holder only where `seen_at` finds none); a stable sort
                // keeps it first of its pair.
                subjects.extend(scoped);
                subjects.sort_by_key(|subject| subject.pair);
                subjects.dedup_by_key(|subject| subject.pair);
            }
            if !subjects.is_empty() {
                observer.found_subjects(subjects);
            }
        }
        if let Some(observer) = outputs.observer.as_deref_mut() {
            if observer.wants_subject_scores() {
                // The `Length=` of each query, as the outfmt 0 report shows it.
                let records: Vec<usize> = query_records
                    .iter()
                    .enumerate()
                    .map(|(q_idx, query)| ranges.queries.length(q_idx, query.seq().len()))
                    .collect();
                let lengths = crate::blastinput::query_batch::shown_lengths(shown_scopes, &records);
                observer.subject_scores(crate::report::subject_scores::SubjectScores::of_hits(
                    pairwise_hits,
                    &crate::report::subject_scores::TableReport {
                        sort: formatting.report_sort(),
                        tblastx: false,
                        reads: crate::report::subject_scores::RowReads::StdSegs {
                            remaps: matches!(shown, ShownSubjects::Fasta { .. }),
                        },
                        parsed: shown.parsed_subjects(),
                    },
                    |q_idx| lengths[q_idx],
                ));
            }
        }
    }
    // Before any format of the call is written, the refusals of each pairwise format (outfmt 0 to
    // 4, `FormatRefusal`: it fails the call, or that format alone;
    // `query_bioseq::refuse_pairwise_formats`, line RG item X7-2h, review RV2H-1 A-F5): of what
    // the description lines show (`common::database::refuse_described_lines`, line RG-KB item 12
    // review 1; of the `-subject` records whose ids `-parse_deflines` read,
    // `refuse_described_records`, review 2, as the refusal of their titles,
    // `db_subject::check_pairwise_records`), and of a reported database sequence whose display id
    // NCBI's scope finds as a query of its batch (`common::database::refuse_display_ids_of_queries`,
    // as BLASTN's, line RG T3b and item X7-1): NCBI shows the query's title in its description
    // line. The Seq-align ids are checked per batch (`report::query_bioseq::check`). The records
    // shown in one hit (`db_subject::joins_in_hit`) show one description line, the first's.
    if let Some(rows) = pairwise_hits.as_deref() {
        // Made only where the call makes the rows (review RV2H-2 N7): one view or none per
        // format, by position, read while the formats' refusals are borrowed mutably.
        let pairwise_views: Vec<Option<crate::report::pairwise::PairwiseView>> = outputs
            .formats
            .iter()
            .map(|format| {
                crate::blastinput::app::ReportFormat::from_number(format_number(format.outfmt))
                    .and_then(crate::report::pairwise::PairwiseView::of)
            })
            .collect();
        let reported_ranks = |q_idx: usize| -> Vec<u32> {
            hitlists[q_idx]
                .lists()
                .iter()
                .filter(|list| !list.hsps.hsps.is_empty())
                .filter_map(|list| u32::try_from(list.oid).ok())
                .collect()
        };
        // The subjects whose description lines the reports of query `q_idx` show (`view`'s
        // `-sorthits` and `-sorthsps`), joined as the reports join them: a database's copies of
        // one sequence or the `-subject` records of one hit, and after a sort the subjects whose
        // Seq-align ids match (`rank_search_joins`).
        let described = |view: crate::report::pairwise::PairwiseView, q_idx: usize| {
            crate::report::pairwise::blastp_described_subjects(
                (view.report_sort(formatting.report_sort()), false),
                None,
                report_counts.num_descriptions,
                q_idx,
                rows,
                crate::report::db_subject::rank_search_joins(match shown {
                    ShownSubjects::Database { reported, .. } => &reported.parsed[..],
                    ShownSubjects::Fasta { parsed, .. } => &parsed[..],
                }),
            )
        };
        let oid_of = |rank: u32| {
            shown
                .oid(rank as usize)
                .expect("a database search names its sequences by OID")
        };
        let mut batches = None;
        crate::report::query_bioseq::refuse_pairwise_formats(
            &mut outputs.formats,
            pairwise_views,
            |view| match shown {
                ShownSubjects::Fasta { parsed, .. } if !parsed.is_empty() => {
                    crate::algorithm::common::database::refuse_described_records(
                        query_records.len(),
                        reported_ranks,
                        |q_idx| Ok(described(view, q_idx)),
                        parsed,
                        false,
                        program,
                    )
                }
                ShownSubjects::Fasta { .. } => Ok(()),
                ShownSubjects::Database { reported, .. } => {
                    let batches = &*batches.get_or_insert_with(|| {
                        crate::blastinput::query_batch::AnchoredBatchScopes::of_starts(
                            query_records,
                            batch_starts,
                        )
                    });
                    // Of the queries that `asks` names, whose reports write the records `parsed`.
                    let refuse = |asks: &dyn Fn(usize) -> bool,
                                  parsed: &[Option<
                        Arc<crate::report::db_subject::ParsedSubject>,
                    >]| {
                        crate::algorithm::common::database::refuse_described_lines(
                            query_records.len(),
                            |q_idx| match asks(q_idx) {
                                true => reported_ranks(q_idx),
                                false => Vec::new(),
                            },
                            |q_idx| Ok(described(view, q_idx)),
                            parsed,
                            |rank| reported.loads.load(rank as usize),
                            oid_of,
                            false,
                            program,
                        )?;
                        crate::algorithm::common::database::refuse_display_ids_in_run_scopes(
                            (0..query_records.len()).filter(|&q_idx| asks(q_idx)),
                            reported_ranks,
                            |q_idx| {
                                let ranks = described(view, q_idx);
                                if found.is_empty() {
                                    return Ok(ranks);
                                }
                                // The reports write the found query's record or title in a
                                // subject's place (`found`, line RG item X7-3), checked here as a
                                // shown title (`check_shown_parsed_subject`, as BLASTX's and
                                // BLASTP's, with the database's molecule: a found record reads its
                                // own, a protein query's, and a described subject's heading stays
                                // the nucleotide sequence's, line RG-KB X7-3 PR-D review D2b); a
                                // sequence whose record is a holder's, in every batch
                                // (`ReportedFinds::holds_other`) or in this query's
                                // (`scoped_records`: there also the sequence's own, where the
                                // other batches write none), stays refused (line DBID hr2dl D-6, as
                                // every program's).
                                crate::algorithm::common::database::pairwise_unshown_ranks(
                                    ranks,
                                    |rank| {
                                        finds.holds_other(rank as usize)
                                            || scoped_records.record(q_idx, rank).is_some()
                                    },
                                    |rank| found.record(q_idx, rank).map(|record| &**record),
                                    (false, false),
                                    oid_of,
                                    program,
                                )
                            },
                            parsed,
                            oid_of,
                            (shown_scopes, batches),
                            program,
                        )
                    };
                    // The queries whose reports write the records in the subjects' places, in one
                    // call (each call reads every reported record once), then each query with
                    // records of its batch alone (`scoped_records`) with those of its own scope.
                    let mut apart: Vec<usize> = scoped_list
                        .iter()
                        .map(|&((q_idx, _), _)| q_idx as usize)
                        .collect();
                    apart.dedup();
                    refuse(
                        &|q_idx| apart.binary_search(&q_idx).is_err(),
                        &reported.parsed,
                    )?;
                    apart.iter().try_for_each(|&q_idx| {
                        refuse(
                            &|asked| asked == q_idx,
                            &scoped_records.parsed_of(&reported.parsed, q_idx),
                        )
                    })
                }
            },
        )?;
    }
    // The sequences of the query-anchored sections of outfmt 1 to 4 (line RG T3b), made once.
    let anchored = if anchored_formats {
        let code = GeneticCode::try_from_id(genetic_code).map_err(anyhow::Error::msg)?;
        Some(super::anchored::AnchoredSequences {
            queries: query_records,
            query_bioseq,
            query_placements: ranges.queries,
            subject_records,
            subject_letters,
            subject_placements: ranges.subjects,
            shown,
            show_gis,
            // The masks of outfmt 0's rows (`pairwise_hits`), half-open in the searched letters.
            query_masks: (0..query_records.len())
                .map(|q_idx| {
                    let offset = ranges.queries.offset(q_idx) as u32;
                    section_masks
                        .get(q_idx)
                        .map(Vec::as_slice)
                        .unwrap_or_default()
                        .iter()
                        .filter(|&&(left, right)| left < right)
                        .map(|&(left, right)| (left as u32 + offset, right as u32 - 1 + offset))
                        .collect()
                })
                .collect(),
            code: crate::algorithm::tblastx::report::DisplayCode::new(&code),
            found: crate::report::pairwise::AnchoredFinds::new(
                query_records.len(),
                found,
                finds,
                false,
            ),
        })
    } else {
        None
    };
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2061-2072
    // Before the report's first byte, a query whose own Bioseq NCBI's scope finds for a reported
    // sequence that its section aligns (line RG item X7-3): its merge keeps that sequence's rows
    // on the query's (`fPreserveRows`) and NCBI BLAST+ aborts on some
    // (`pairwise::AnchoredFinds::refuse_aborts`, blast_formatter's too; one that throws is written
    // by the section, NCBI's prefix and then its exception), at each query-anchored format.
    // Asked only where the scope finds a reported sequence, so an ordinary run asks nothing.
    if let (Some(sequences), Some(rows)) = (
        anchored
            .as_ref()
            .filter(|sequences| !sequences.found.is_empty()),
        pairwise_hits.as_deref(),
    ) {
        for &view in &pairwise_views {
            if view == crate::report::pairwise::PairwiseView::Pairwise {
                continue;
            }
            sequences.found.refuse_aborts(
                view,
                formatting.report_sort(),
                report_counts.num_alignments,
                |_| crate::report::pairwise::SectionRows::Tblastn,
                (
                    rows,
                    SubjectTitles::Records(subject_records),
                    shown.parsed_subjects(),
                    match shown {
                        ShownSubjects::Fasta { .. } => None,
                        ShownSubjects::Database { reported, .. } => Some(&reported.loads),
                    },
                ),
                |q_idx| query_records[q_idx].seq_loc_believed(),
                program,
            )?;
        }
    }
    // The warnings of each query are written before its report, once, with the first
    // format (`QueryWarnings`); the taxonomy database's messages of XML2 and JSON go to the
    // format's standard error (the diagnostics, or a later format's receiver, or nowhere where the
    // caller gives none) at every format.
    // A format whose batches prefetch by the other answer than the call's first format's (the
    // BLAST archive after outfmt 6) makes none of its reads, so it writes none of their texts,
    // neither the prefetch's (`lead_posts`) nor those of the reads one by one
    // (`QueryWarnings::with_reads_of_first`), also as the first written format, where those before
    // it failed alone.
    let by_other = crate::algorithm::common::database::FormatBatches::answers_by_other(
        (outputs.formats.iter()).map(super::database::format_prefetch),
    );
    let lead_posts = outputs.lead_posts(query_posts, |format| by_other[format]);
    let mut warning_lines = Some(&*lead_posts);
    // What each format's reports write to standard error also goes to the caller's receiver of
    // the format (`ReportOutputs::later_warnings`, `local_blast::later_receivers`).
    let later_search = outputs.later_search();
    let observer = &mut outputs.observer;
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:82-89
    // The statistics of each query for the observer, the values of the XML reports.
    if let Some(observer) = observer.as_deref_mut() {
        let stats = super::blast_xml::query_stats(
            parameters,
            query_validity,
            scoring,
            ungapped_karlin,
            pssm,
        );
        for (q_idx, stats) in stats.into_iter().enumerate() {
            observer.query_stats(q_idx, stats);
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:257-293
        // The messages of each query's result, those of its warning (an empty list for none).
        if let Some(messages) = xml_values.messages {
            messages.hand_over(query_records.len(), observer);
        }
    }
    // What the archive reads of the report's data.
    let archive_data = || super::archive::ArchiveData {
        queries: query_records,
        subject_records,
        subject_letters,
        shown,
        hitlists,
        parameters,
        ungapped_karlin,
        query_validity,
        query_batch_skipped,
        gapped: scoring.gapped.then(|| {
            lookup_protein_params(&ProteinScoringSpec {
                matrix: scoring.matrix,
                gap_open: scoring.gap_open,
                gap_extend: scoring.gap_extend,
            })
        }),
        seg,
        mask_lowercase,
        ranges,
        program_type: super::in_pssm::program_type(pssm.is_some()),
    };
    // The formats mute the archive's handle in turn; their end, or an error that returns before
    // it, drops the posts held for the archive that it did not reach (`SearchFormats`).
    let search_formats =
        archive.map(|render| crate::report::archive::ArchiveHandle::formats(render.handle));
    for (format_index, format) in outputs.formats.iter_mut().enumerate() {
        // A format that failed alone writes nothing more; the next takes the warnings.
        if format.refusal.refused() {
            continue;
        }
        // The warnings that a format other than the archive writes are not the archive's
        // messages (a call with several formats, `run_local`), except the posts of its queries
        // that the first format writes and a run of the archive alone writes too, which the
        // archive saves where it reaches each query (`ArchiveHandle::at_query`).
        if let Some(handle) = archive.map(|render| render.handle) {
            handle.set_format(format_index, format_number(format.outfmt) == ARCHIVE_FORMAT);
        }
        let mut probe = observer
            .as_deref_mut()
            .map(|observer| FormatProbe::new(observer, format_index));
        // A tabular report with a field list or a delimiter, or outfmt 10 or 20
        // (`tabular::tabular_spec`); `None` for the default 6 and 7.
        let custom_tabular = super::tabular::tabular_spec(format.outfmt);
        // So do the warnings of the formatters of a tabular field list that shows a taxonomy
        // name (`x_CheckTaxDB`, `tabular`), and the Seq-annots' posts of the bytes that NCBI's
        // stream replaces (`seqalign::write_query_to`).
        // NCBI reference (598d8ae6): blast_format.cpp:1450-1452 (at `QueryWarnings::with_later`).
        let receivers = format.later_receivers(
            &mut outputs.later_warnings,
            format_index,
            later_search,
            warning_lines.is_some(),
        );
        // On while the first format writes the search's posts before a query's report, which
        // its receiver's copy leaves out (`LaterReceivers::stderr`).
        let shared_posts = std::cell::Cell::new(false);
        let received = receivers.received();
        let (mut stderr, later_lines, diagnostics) = receivers.stderr(
            &mut *outputs.diagnostics,
            (
                format_number(format.outfmt) == ARCHIVE_FORMAT,
                by_other[format_index],
            ),
            &shared_posts,
            archive.map(|render| render.handle),
        );
        let mut warnings = (warning_lines.is_some()
            || received
            || !tabular.title_decodes.is_empty()
            || crate::report::query_warnings::report_posts(
                format.report_format(),
                tabular.html.is_some(),
            )
            || custom_tabular
                .as_ref()
                .is_some_and(crate::report::tabular::TabularSpec::looks_up_every_taxid))
        .then(|| {
            let first = warning_lines.take();
            let warnings = crate::report::query_warnings::QueryWarnings::of_posts(
                first.unwrap_or(&[]),
                archive.map(|render| render.handle),
                &mut stderr,
            )
            .with_later_lines(query_posts, later_lines)
            .with_shared_posts(&shared_posts)
            .for_report(format_index)
            .with_html_posts(
                outputs
                    .html_posts
                    .as_deref_mut()
                    .map(|posts| posts as &mut dyn std::io::Write)
                    .or(diagnostics),
            )
            .with_title_decodes(Some(&tabular.title_decodes));
            let of = (first.is_some(), by_other[format_index]);
            warnings.with_reads_of_first(query_reads, of)
        });
        // The caller's receiver of the side files of outfmt 13 and 14, if it gives one.
        let side_sink = format.sink.side_files().cloned();
        // The format's report, whose error goes to its refusal (below).
        let written = (|| -> Result<()> {
            let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
            match format_number(format.outfmt) {
                // The tabular reports with a field list or a delimiter, and outfmt 10 and 20
                // (`tabular`); never the default 6 and 7 below.
                6 | 7 | 10 | 18 | 20 if custom_tabular.is_some() => {
                    super::tabular::write_tblastn_tabular(
                        &super::tabular::TblastnTabular {
                            spec: custom_tabular.as_ref().expect("a custom tabular report"),
                            inputs: tabular,
                            queries: query_records,
                            query_bioseq,
                            letters: subject_letters,
                            subject_ids: &subject_ids,
                            subject_records,
                            shown,
                            query_batch_skipped,
                            ranges,
                            genetic_code,
                            matrix: scoring.matrix,
                            program_version: super::tabular::program_version(pssm.is_some()),
                            query_other_coding: pssm.and_then(|psi| psi.query_other_coding),
                        },
                        hitlists,
                        &mut writer,
                        warnings.as_mut(),
                        probe.as_mut(),
                    )?
                }
                6 | 7 => write_tabular(
                    &mut writer,
                    program,
                    format_number(format.outfmt) == 7,
                    query_records,
                    subject_records,
                    subject_letters,
                    &subject_ids,
                    shown,
                    hitlists,
                    query_batch_skipped,
                    ranges,
                    probe.as_mut(),
                    warnings.as_mut(),
                    pssm.and_then(|psi| psi.query_other_coding),
                )?,
                number @ 0..=4 => {
                    let view = crate::report::pairwise::PairwiseView::of(
                        crate::blastinput::app::ReportFormat::from_number(number)
                            .expect("a format number 0 to 4"),
                    )
                    .expect("a pairwise view of formats 0 to 4");
                    write_pairwise(
                        &mut writer,
                        pairwise_hits
                            .as_deref()
                            .expect("pairwise hits prepared for TBLASTN outfmt 0 to 4"),
                        query_records,
                        subject_records,
                        subject_letters,
                        shown,
                        subject_set,
                        parameters,
                        ungapped_karlin,
                        query_validity,
                        query_batch_skipped,
                        scoring,
                        matrix_name,
                        report_counts,
                        formatting,
                        ranges,
                        probe.as_mut(),
                        warnings.as_mut(),
                        pssm,
                        view,
                        anchored.as_ref(),
                        tabular.html.as_ref(),
                        html_masks.as_deref(),
                        found,
                    )?
                }
                // BLAST XML: one document per run, a header before the first query and a
                // trailer after the last (`blast_xml`).
                5 => xml
                    .as_ref()
                    .expect("XML prepared for TBLASTN outfmt 5")
                    .write(
                        &mut crate::report::blast_xml::BlastXmlWriter::new(0),
                        &mut writer,
                        query_records,
                        subject_letters,
                        hitlists,
                        genetic_code,
                        seg,
                        mask_lowercase,
                        ranges,
                        warnings.as_mut(),
                    )?,
                // The XML2 and JSON documents (outfmt 16 and 15, and 14 and 13 as side files next to
                // `out` with this output as the master file): the same records, written by
                // `Xml2Writer`.
                13..=16 => {
                    let kind = xml2_kind(format.outfmt).expect("a checked XML2 or JSON format");
                    let xml = xml
                        .as_ref()
                        .expect("XML prepared for TBLASTN outfmt 13 to 16");
                    xml.write(
                        &mut crate::report::blast_xml2::Xml2Writer::for_run(
                            kind,
                            xml.xml2_run(),
                            out,
                            side_sink.as_ref(),
                        ),
                        &mut writer,
                        query_records,
                        subject_letters,
                        hitlists,
                        genetic_code,
                        seg,
                        mask_lowercase,
                        ranges,
                        warnings.as_mut(),
                    )?;
                }
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:690-698
                // (`eAsnBinary` is the same pruning and `MSerial_AsnBinary`,
                // blast_format.cpp:699-705.) The Seq-annot of each query with alignments.
                number @ (8 | 9 | 12) => super::seqalign::write_tblastn_seqalign(
                    match number {
                        8 => crate::report::serial::SerialFormat::AsnText,
                        9 => crate::report::serial::SerialFormat::AsnBinary,
                        _ => crate::report::serial::SerialFormat::Json,
                    },
                    &mut writer,
                    query_records,
                    subject_records,
                    subject_letters,
                    shown,
                    hitlists,
                    ranges,
                    // PSI-TBLASTN's own "Blast Type" (`psitblastn`).
                    super::in_pssm::program_type(pssm.is_some()),
                    warnings
                        .as_mut()
                        .expect("a Seq-annot writes its posts to the diagnostics"),
                    scoring.gapped,
                )?,
                // NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:294-296
                // One BLAST archive per query batch (`archive`).
                ARCHIVE_FORMAT => {
                    let render = archive.expect("a BLAST archive request has its handle");
                    super::archive::write_tblastn_archives(
                        render.handle,
                        render,
                        &archive_data(),
                        warnings
                            .as_mut()
                            .expect("the BLAST archive writes its posts to the diagnostics"),
                        &mut writer,
                    )?
                }
                _ => bail!(
                    "unsupported TBLASTN outfmt {}",
                    String::from_utf8_lossy(format.outfmt)
                ),
            }
            writer.flush()?;
            Ok(())
        })();
        // An error of the format's report fails the call, or this format alone (`FormatRefusal`):
        // the formats after it are written then.
        format.refusal.check(written)?;
        // The archive after a first format that stopped alone has the posts of every query.
        if let (true, Some(warnings)) = (format.refusal.refused(), warnings.as_mut()) {
            warnings.hold_unreached()?;
        }
    }
    // The messages that `search` writes after the formats (the stop messages) are the archive's
    // again, whichever format came last (as in blastn and blastp).
    if let Some(formats) = search_formats {
        formats.end();
    }
    Ok(())
}

/// Writes `CBlastFormat::PrintProlog` for every requested format when `-subject` remapping throws
/// `CAnnotMapperException::eBadAlignment` (`nullb_report::has_mapped_empty`) before any query's
/// report runs: outfmt 0–4's banner and database header and outfmt 15/16's XML2/JSON opening
/// (outfmt 20's CSV field header came before the search, `tblastn_app::write_first_batch_prologs`);
/// nothing for the remaining formats (outfmt 11's error archive is
/// written by `tblastn_app::run` when the exception returns).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:348-442
/// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:270,327
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn write_mapped_empty_prologs(
    outputs: &mut ReportOutputs<'_>,
    subject_records: &[FastaRecord],
    subject_letters: SubjectLetters<'_>,
    shown: &ShownSubjects<'_>,
    subject_set: SubjectSetNumbers,
    parameters: &LocalSubjectParameters,
    scoring: LocalStageDScoring,
    matrix_name: &str,
    report_counts: crate::blastinput::report_counts::ReportCounts,
    formatting: crate::blastinput::report_counts::FormattingArgs,
    ranges: &ReportRanges<'_>,
    tabular: &super::tabular::TabularInputs,
    pssm: Option<&crate::algorithm::pssm_search::PsiSearch>,
    archive: Option<&super::archive::ArchiveRender<'_>>,
) -> Result<()> {
    let empty_ranges = ReportRanges {
        queries: ranges.queries,
        subjects: ranges.subjects,
        epilog: false,
        query_scopes: ranges.query_scopes,
    };
    // What a format's prolog posts goes to its standard error, which also goes to the caller's
    // receiver of the format (`local_blast::later_receivers`), as in the formats' loop of the
    // reports: the first written format's is copied there from the diagnostics.
    let later_search = outputs.later_search();
    let first_written = outputs.lead();
    for (format_index, format) in outputs.formats.iter_mut().enumerate() {
        if format.refusal.refused() {
            continue;
        }
        let shared_posts = std::cell::Cell::new(false);
        let (mut stderr, _, diagnostics) = format
            .later_receivers(
                &mut outputs.later_warnings,
                format_index,
                later_search,
                first_written == Some(format_index),
            )
            .stderr(
                &mut *outputs.diagnostics,
                (format_number(format.outfmt) == ARCHIVE_FORMAT, None),
                &shared_posts,
                archive.map(|render| render.handle),
            );
        let number = format_number(format.outfmt);
        let report_format = format.report_format();
        let outfmt = format.outfmt;
        let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
        match number {
            0..=4 => {
                let mut warnings = crate::report::query_warnings::report_posts(
                    report_format,
                    tabular.html.is_some(),
                )
                .then(|| {
                    crate::report::query_warnings::QueryWarnings::of_posts(
                        &[],
                        archive.map(|render| render.handle),
                        &mut stderr,
                    )
                    .for_report(format_index)
                    .with_html_posts(
                        outputs
                            .html_posts
                            .as_deref_mut()
                            .map(|posts| posts as &mut dyn std::io::Write)
                            .or(diagnostics),
                    )
                });
                write_pairwise(
                    &mut writer,
                    &[],
                    &[],
                    subject_records,
                    subject_letters,
                    shown,
                    subject_set,
                    parameters,
                    &[],
                    &[],
                    &[],
                    scoring,
                    matrix_name,
                    report_counts,
                    formatting,
                    &empty_ranges,
                    None,
                    warnings.as_mut(),
                    pssm,
                    crate::report::pairwise::PairwiseView::of(
                        crate::blastinput::app::ReportFormat::from_number(number)
                            .expect("a format number 0 to 4"),
                    )
                    .expect("a pairwise view of formats 0 to 4"),
                    None,
                    tabular.html.as_ref(),
                    None,
                    crate::report::pairwise::FoundRecords::default(),
                )?;
            }
            13..=16 => {
                let kind = xml2_kind(outfmt).expect("a checked XML2 or JSON format");
                writer.write_all(&crate::report::blast_xml2::framing::prolog_bytes(kind))?;
            }
            _ => {}
        }
        writer.flush()?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1266-1338:
// CBlastTabularInfo::PrintNumProcessed appends the final query count.
#[allow(clippy::too_many_arguments)]
fn write_tabular(
    writer: &mut impl crate::report::ostream::ReportWrite,
    // The program of outfmt 7's first line (`TBLASTN`, `PSITBLASTN`).
    program: &str,
    comments: bool,
    query_records: &[FastaRecord],
    subject_records: &[FastaRecord],
    subject_letters: SubjectLetters<'_>,
    subject_ids: &[crate::algorithm::common::tabular::SubjectId],
    shown: &ShownSubjects<'_>,
    hitlists: &[KappaResultHitList],
    query_batch_skipped: &[bool],
    ranges: &ReportRanges<'_>,
    mut probe: Option<&mut FormatProbe<'_>>,
    mut warnings: Option<&mut crate::report::query_warnings::QueryWarnings<'_>>,
    // A PSSM query of the molecule `other` (`PsiSearch::query_other_coding`): the default fields
    // read its letters, which throw at the first row (`report::tabular::query_sequence_end`).
    query_other_coding: Option<i32>,
) -> Result<()> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-224:
    // a skipped batch has a null align set for each query it contains.
    ensure!(
        query_batch_skipped.len() == query_records.len(),
        "TBLASTN batch validity count mismatch"
    );
    // The rows are printed in the order of the final HSP list, so a running count is
    // each row's HSP index.
    let mut hsp_index: HspIndex = 0;
    // What the reports do at each subject (`report::db_subject::HitLoads`; a subject set's
    // subjects are all loaded).
    let every_loaded = crate::report::db_subject::HitLoads::default();
    let loads = match shown {
        ShownSubjects::Fasta { .. } => &every_loaded,
        ShownSubjects::Database { reported, .. } => &reported.loads,
    };
    for (q_idx, ((query, hitlist), &search_skipped)) in query_records
        .iter()
        .zip(hitlists)
        .zip(query_batch_skipped)
        .enumerate()
    {
        // The query's warnings come before its lines (`QueryWarnings`).
        if let Some(warnings) = warnings.as_deref_mut() {
            warnings.before_query(q_idx, &mut *writer)?;
        }
        let hit_count: usize = hitlist
            .lists()
            .iter()
            .map(|list| list.hsps.hsps.len())
            .sum();
        if comments {
            writeln!(writer, "# {program} {}", crate::wording::REPORT_VERSION)?;
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1305-1308
            // The title's bytes (`write_outfmt7_query_line`).
            crate::report::outfmt6::write_outfmt7_query_line(writer, &query.query_line())?;
            writer.write_all(b"# Database: ")?;
            writer.write_all(&shown.name())?;
            writer.write_all(b"\n")?;
            if hit_count > 0 {
                writeln!(writer, "# Fields: query acc.ver, subject acc.ver, % identity, alignment length, mismatches, gap opens, q. start, q. end, s. start, s. end, evalue, bit score")?;
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180,204-208:
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1266-1338:
            // Writes the hit-count comment line to `m_Ostream` only when an alignment set exists.
            // A skipped search has a null alignment set, so the count line
            // is omitted. An ordinary searched no-hit query retains it.
            if !search_skipped {
                writeln!(writer, "# {hit_count} hits found")?;
            }
        }
        // The query's formatter is new: its rows keep no subject before the first one that
        // loads it (`TabularRows`).
        let mut rows = crate::report::tabular::TabularRows::default();
        for list in hitlist.lists() {
            let oid = usize::try_from(list.oid).context("negative TBLASTN subject OID")?;
            let _subject = subject_records
                .get(oid)
                .context("TBLASTN subject OID out of range")?;
            // The subject's load throws where the query's batch has its prefetch off
            // (`report::db_subject::HitLoads`): each row is written as the catch leaves it
            // (`TabularRows::write_thrown_default`).
            let thrown = loads.thrown(oid).is_some();
            // The subject's lookups that fail at its rows' `saccver` (`TabularRows::default_stop`).
            // The id that the query's batch writes for it (`ShownSubjects::id_index`).
            let id_index = shown.id_index(q_idx, oid);
            let failure =
                crate::algorithm::common::tabular::default_failure(subject_ids, thrown, id_index);
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-838
            // The subject's first row (the default fields read it) loads it where the query's
            // batch did not prefetch it (`QueryWarnings::subject_read`).
            if !list.hsps.hsps.is_empty() && !thrown {
                if let Some(warnings) = warnings.as_deref_mut() {
                    warnings.subject_read(q_idx, oid as u32, &mut *writer)?;
                }
            }
            ensure!(
                list.payloads.len() == list.hsps.hsps.len(),
                "TBLASTN report payload count mismatch"
            );
            for (linked, payload) in list.hsps.hsps.iter().zip(&list.payloads) {
                if let Some(coding) = query_other_coding {
                    return Err(crate::report::tabular::query_sequence_end(
                        &mut *writer,
                        &[],
                        coding,
                    ));
                }
                // A row where NCBI has no result ends the run after the bytes before its stop.
                if let Some((written, stop)) = rows.default_stop(query.shown_id(), failure, oid) {
                    return Err(crate::report::tabular::row_stop_end(
                        writer,
                        &written,
                        stop,
                        stopped_subject(shown, subject_records, stop.subject),
                        "TBLASTN",
                        || {
                            if let Some(warnings) = warnings.as_deref_mut() {
                                warnings.end_run();
                            }
                        },
                    ));
                }
                if thrown {
                    if let Some(probe) = probe.as_mut() {
                        writer.flush()?;
                        probe.begin(hsp_index);
                    }
                    rows.write_thrown_default(
                        writer,
                        query.shown_id(),
                        |kept| crate::algorithm::common::tabular::printed_id(subject_ids, kept),
                        linked.evalue,
                        payload.bit_score,
                    )?;
                    if let Some(probe) = probe.as_mut() {
                        writer.flush()?;
                        probe.end(hsp_index);
                    }
                    hsp_index += 1;
                    continue;
                }
                if let Some(nullb) = payload.nullb {
                    let exc = if nullb.std_seg_lengths_inaccurate {
                        Some(crate::report::serial::seqalign::std_seg_lengths_not_accurate())
                    } else if nullb.subject_row_empty {
                        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:986
                        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:240
                        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:716-733
                        Some(crate::report::serial::seqalign::aln_vec_row_gaps_only(
                            1, true,
                        ))
                    } else if nullb.translate_na_failure {
                        Some(crate::report::serial::seqalign::translate_na_to_aa_exception())
                    } else {
                        None
                    };
                    if let Some(exc) = exc {
                        writer.flush()?;
                        return Err(crate::cli::NativeError::exception(&exc).into());
                    }
                }
                let hsp = &linked.hsp;
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1087-1105:
                // Stage D's local subject coordinate conversion is 1-offset.
                let subject_len = SubjectPos::try_from(subject_letters.length(oid))?;
                let (s_start, s_end) = subject_endpoints(hsp, subject_len);
                // The coordinates in the searched letters, moved into the records
                // (`record_coordinates`).
                let (q_start, q_end, s_start, s_end) = record_coordinates(
                    ranges,
                    q_idx,
                    oid,
                    (hsp.q_start + 1, hsp.q_end, s_start, s_end),
                )?;
                // The columns inside the query row's range (a Smith-Waterman alignment's end gaps
                // in the query's row are left out), as every table counts them.
                let counts = crate::report::serial::seqalign::AlignLengths {
                    length: payload.align_length,
                    gaps: payload.gap_letters,
                    gap_opens: payload.gap_opens,
                }
                .within_query_range(&payload.edit_script);
                let percent =
                    format_percent_identity_ncbi(payload.report_num_ident, counts.length, 3);
                let bits = format_bitscore_ncbi(payload.bit_score);
                let evalue = format_evalue_ncbi_tabular(linked.evalue);
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108:
                // One printed row is one HSP; the probe marks it without changing it.
                if let Some(probe) = probe.as_mut() {
                    writer.flush()?;
                    probe.begin(hsp_index);
                }
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:482-497
                // The query ID is the first word of its title, or its local ID without a title
                // (`FastaRecord::shown_id`); the subject's is `tabular_subject_ids`'s. Both are
                // written as bytes.
                writer.write_all(query.shown_id())?;
                writer.write_all(b"\t")?;
                // A failed lookup's row stopped before its subject id (`default_stop`).
                rows.found(id_index);
                writer.write_all(crate::algorithm::common::tabular::printed_id(
                    subject_ids,
                    id_index,
                ))?;
                writeln!(
                    writer,
                    "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    percent,
                    counts.length,
                    payload.report_mismatches,
                    counts.gap_opens,
                    q_start,
                    q_end,
                    s_start,
                    s_end,
                    evalue,
                    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:986-993:
                    // kBitScoreFormat is "%4.1lf", retaining width for scores below ten.
                    bits,
                )?;
                if let Some(probe) = probe.as_mut() {
                    writer.flush()?;
                    probe.end(hsp_index);
                }
                hsp_index += 1;
            }
        }
        // `~CBlastTabularInfo` of the query's report flushes the stream.
        writer.ncbi_flush()?;
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:342
    // A search that stops at a query batch (`Empty CBlastQueryVector` with `-query_loc`)
    // writes no epilog.
    if comments && ranges.epilog {
        writeln!(writer, "# BLAST processed {} queries", query_records.len())?;
        // The epilog's `CBlastTabularInfo` flushes the stream in its destructor.
        writer.ncbi_flush()?;
    }
    Ok(())
}

/// How the end of the run at a row of subject `s_idx` where NCBI has no result
/// (`report::tabular::RowStop`, the default fields' rows) names it
/// (`report::tabular::StoppedSubject`): a database sequence and the load that throws
/// (`report::tabular::failed_database_subject`), or a `-subject` record's title
/// (`report::tabular::failed_record_title`).
#[cold]
fn stopped_subject(
    shown: &ShownSubjects<'_>,
    subject_records: &[FastaRecord],
    s_idx: usize,
) -> crate::report::tabular::StoppedSubject {
    match shown {
        ShownSubjects::Database { reported, oids, .. } => {
            crate::report::tabular::StoppedSubject::database(
                oids.oid(reported.ordinals[s_idx]),
                reported.loads.thrown(s_idx),
                reported.parsed.get(s_idx).and_then(Option::as_deref),
                false,
            )
        }
        ShownSubjects::Fasta { .. } => {
            crate::report::tabular::StoppedSubject::record(s_idx, subject_records[s_idx].shown_id())
        }
    }
}

/// The 1-based reported coordinates of an HSP (query start and end, subject start and end
/// in nucleotides) moved from the searched letters into the records: by the start of the
/// query's interval and of the subject's interval, on either frame. Without ranges nothing
/// moves.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1630-1637
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1520-1534
/// A subject interval has the strand both, so `RemapAlignToLoc` (seq_align_util.cpp:71-78)
/// moves its row by the interval's start.
pub(super) fn record_coordinates(
    ranges: &ReportRanges<'_>,
    q_idx: usize,
    s_idx: usize,
    (q_start, q_end, s_start, s_end): (i32, i32, SubjectPos, SubjectPos),
) -> Result<(i32, i32, SubjectPos, SubjectPos)> {
    let q_shift = i32::try_from(ranges.queries.offset(q_idx))?;
    let s_shift = SubjectPos::try_from(ranges.subjects.offset(s_idx))?;
    Ok((
        q_start + q_shift,
        q_end + q_shift,
        s_start + s_shift,
        s_end + s_shift,
    ))
}

/// The subject ID of the tabular formats of every subject, by subject index
/// (`report::defline::tabular_subject_id`: the title's first word, or the local ID, and
/// for `lcl|Subject_...` the first word of `GenerateDefline`), as BLASTN's and TBLASTX's; `None`
/// where `GenerateDefline` throws (`common::tabular::SubjectId`), whose rows NCBI writes with its catch's values
/// (`report::tabular::SubjectLookup::Failed`) or stops at (`report::tabular::row_stop_end`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:863-870
fn tabular_subject_ids(
    subjects: &[FastaRecord],
) -> Vec<crate::algorithm::common::tabular::SubjectId> {
    subjects
        .iter()
        .map(|subject| {
            // A nucleotide record's ids are never refused (`FastaRecord::subject_tabular_id`).
            subject
                .subject_tabular_id(false)
                .ok()
                .flatten()
                .map(Arc::from)
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1087-1105: the nucleotide coordinates of a
// translated frame, descending on a minus frame.
/// The 1-based subject coordinates of the rows of `hsp` (the pairwise, tabular and BLAST XML
/// reports) in a subject of `subject_len` nucleotides: those of its frame's codons, from the end
/// of the minus strand, before the records' offsets (`record_coordinates`).
pub(super) fn subject_endpoints(
    hsp: &super::search_gapped::GappedHsp,
    subject_len: SubjectPos,
) -> (SubjectPos, SubjectPos) {
    // The 64-bit sums of NCBI's int ones: the same values where those fit.
    let frame = SubjectPos::from(hsp.frame);
    let (start, end) = (SubjectPos::from(hsp.s_start), SubjectPos::from(hsp.s_end));
    if frame > 0 {
        (3 * start + frame, 3 * end + frame - 1)
    } else {
        (
            subject_len - 3 * start + frame + 1,
            subject_len - 3 * end + frame + 2,
        )
    }
}

/// The values of the outfmt 0 row of `linked` with its payload `payload` in a subject of
/// `subject_len` nucleotides (`pairwise_hits`) that the report's sorts read (`HspScores::of`),
/// without making the row, for the model of the reads (`TblastnDatabase::subject_read_texts`):
/// the payload's bit score and columns, the linked E-value, the engine's identities (the row's
/// `seqalign_num_ident`) and the row's coordinates (`subject_endpoints`). The records' offsets of
/// a ranged query move every HSP of the query alike (a database subject has none), which no sort
/// reads, and are left out.
pub(super) fn hsp_scores(
    linked: &super::stage_d_linking::LinkedHsp,
    payload: &super::stage_d_results::KappaHspPayload,
    subject_len: usize,
) -> Result<crate::report::hit_sort::HspScores> {
    let hsp = &linked.hsp;
    let (s_start, s_end) = subject_endpoints(hsp, SubjectPos::try_from(subject_len)?);
    Ok(crate::report::hit_sort::HspScores::of_values(
        payload.bit_score,
        linked.evalue,
        usize::try_from(payload.num_ident)? as i64,
        payload.align_length,
        (
            usize::try_from(hsp.q_start + 1)?,
            usize::try_from(hsp.q_end)?,
        ),
        (usize::try_from(s_start)?, usize::try_from(s_end)?),
    ))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1490-1589;
// c++/src/objtools/align_format/showalign.cpp:1600-1625:
// AcknowledgeBlastQuery; x_DisplayDeflines; DisplaySeqalign;
// the formatted result contains full aligned protein strings and the
// translated subject nucleotide endpoints.
/// The final HSP list with rendered alignments, in the order of the tabular rows.
#[allow(clippy::too_many_arguments)]
fn pairwise_hits(
    query_records: &[FastaRecord],
    subject_records: &[FastaRecord],
    // The subjects' Seq-align ids (`ShownSubjects::seq_id`), which `query_row_masks` compares with
    // the query's.
    shown: &ShownSubjects<'_>,
    subject_letters: SubjectLetters<'_>,
    hitlists: &[KappaResultHitList],
    scoring: LocalStageDScoring,
    genetic_code: u8,
    seg: Option<&SegParams>,
    mask_lowercase: bool,
    ranges: &ReportRanges<'_>,
    // Whether the alignments show the query's masks (`report::record::carries_query_masks`: not a
    // PSSM query's).
    query_masks: bool,
    // The PSSM query's Bioseq letters where they are not its record's (`PsiSearch::bioseq_letters`),
    // which the rows show (`QueryLetters`); a run of such a query has no other.
    query_bioseq: Option<&[u8]>,
    // With `Some`, the masks of each query's rows (half-open, in the searched letters; none for a
    // PSSM query) are pushed in query order, for the query-anchored sections of outfmt 1 to 4,
    // which show the same masks (`render`: SEG runs once per query).
    mut masks_out: Option<&mut Vec<Vec<(usize, usize)>>>,
    // Under `-html`, the rows' masks of each hit, in the order of the hits
    // (`report::pairwise::HtmlRowMasks`).
    mut html_masks: Option<&mut Vec<crate::report::query_anchored::HspMasks>>,
    // The query Bioseqs that NCBI's scope finds for the reported sequences, where outfmt 0 is
    // written (`render`; the default elsewhere): the rows of such a pair read that query's
    // letters (`found_query_rows`, line RG item X7-3).
    finds: crate::report::pairwise::ReportedFinds<'_>,
) -> Result<Vec<PairwiseHit>> {
    let code = GeneticCode::try_from_id(genetic_code).map_err(anyhow::Error::msg)?;
    // The display's genetic code of the found pairs' rows (`found_query_rows`), made where some is found.
    let found_code = finds
        .any()
        .then(|| crate::algorithm::tblastx::report::DisplayCode::new(&code));
    let mut hits = Vec::new();
    let mut x_window = Vec::new();
    // The rows' masks, kept from row to row (`query_row_masks`).
    let mut row_masks = crate::report::query_anchored::HspMasks::default();
    for (q_idx, hitlist) in hitlists.iter().enumerate() {
        let query = query_records[q_idx].seq();
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1547-1556,1581:
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:294
        // A PSSM query's search (`CPsiBlastImpl::Run`, psiblast_impl.cpp:120-170) never sets the
        // filtered regions: its alignments show no masks. The others show NCBI's list
        // (`blast_xml::row_masks`).
        let report_masks = if query_masks {
            super::blast_xml::row_masks(query, seg, mask_lowercase)
        } else {
            Vec::new()
        };
        for list in hitlist.lists() {
            let oid = usize::try_from(list.oid).context("negative TBLASTN subject OID")?;
            let subject = subject_records
                .get(oid)
                .context("TBLASTN subject OID out of range")?;
            ensure!(
                list.payloads.len() == list.hsps.hsps.len(),
                "TBLASTN report payload count mismatch"
            );
            // The subject's letters, or (EXPERIMENT, LOSAT_X_TBNSTORE) its packed form, of which
            // the translations and the rows below read windows: those of the holder whose record
            // the query's batch alone writes for it, at its places (`ShownSubjects::scoped_at`),
            // where the scope finds no query for it (`found`).
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331
            // The query Bioseq that NCBI's scope finds for the subject (`ReportedFinds::of`, line
            // RG item X7-3), whose letters the rows read (`found_query_rows`): one test per list where
            // none is found.
            let found = found_code.and_then(|display| Some((finds.of(q_idx, oid)?, display)));
            let held = match found {
                Some(_) => None,
                None => shown.scoped_at(q_idx, oid),
            };
            let subject_seq = held_letters(held, subject_letters, oid);
            // Whether the rows' Seq-ids match (`seqid::relation::row_matches`): a query mask that
            // misses the query's row then goes through the subject's (`query_row_masks`).
            let pair = !report_masks.is_empty()
                && shown.rows_match_by_id()
                && crate::seqid::relation::row_matches(
                    query_records[q_idx].seq_id(),
                    shown.seq_id(oid, subject_records),
                );
            let mut translation = TargetTranslation::of(subject_seq, &code);
            for (linked, payload) in list.hsps.hsps.iter().zip(&list.payloads) {
                let hsp = &linked.hsp;
                let frame = i32::from(hsp.frame);
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1087-1105:
                // translated coordinates use three nucleotide letters per
                // residue and reverse strand endpoints run in descending order.
                let (s_start, s_end) =
                    subject_endpoints(hsp, SubjectPos::try_from(subject_seq.len())?);
                let query_letters = QueryLetters::new(query, query_bioseq);
                // The rows are read from the searched letters; the report prints record
                // coordinates (`record_coordinates`).
                let searched = (hsp.q_start + 1, hsp.q_end, s_start, s_end);
                let record = record_coordinates(ranges, q_idx, oid, searched)?;
                let mut edge = match payload.nullb {
                    Some(nullb) if nullb.subject_row_empty => {
                        crate::report::pairwise::PairwiseEdge::NullbEmptySubjectRow {
                            left: nullb.wrapped_minus_tail == 0,
                        }
                    }
                    Some(nullb) if nullb.std_seg_lengths_inaccurate => {
                        crate::report::pairwise::PairwiseEdge::NullbStdSegLengths
                    }
                    Some(nullb) if nullb.translate_na_failure => {
                        crate::report::pairwise::PairwiseEdge::NullbSkipTranslate
                    }
                    _ => crate::report::pairwise::PairwiseEdge::Normal,
                };
                // A found query's rows and its record's frame and length (`found_query_rows`); the HSP
                // whose translation of the query's letters throws is skipped
                // (`PairwiseEdge::NullbSkipTranslate`, the shared writer's line).
                let found_rows = match found {
                    Some((bioseq, display))
                        if edge == crate::report::pairwise::PairwiseEdge::Normal =>
                    {
                        let rows = found_query_rows(
                            bioseq,
                            (query_bioseq.unwrap_or(query), ranges.queries.offset(q_idx)),
                            record,
                            frame > 0,
                            &payload.edit_script,
                            display,
                        )?;
                        if rows.0.is_none() {
                            edge = crate::report::pairwise::PairwiseEdge::NullbSkipTranslate;
                        }
                        Some(rows)
                    }
                    _ => None,
                };
                let (qseq, sseq, report_positives) =
                    if edge != crate::report::pairwise::PairwiseEdge::Normal {
                        if html_masks.is_some() {
                            row_masks.clear();
                        }
                        (String::new(), String::new(), 0)
                    } else {
                        let (qseq, sseq) = aligned_sequences(
                            query_letters,
                            subject_seq,
                            &mut x_window,
                            &code,
                            &mut translation,
                            hsp.frame,
                            hsp.q_start,
                            hsp.s_start,
                            hsp.s_end,
                            &payload.edit_script,
                            payload.nullb,
                        )?;
                        // A found query's subject row: the translation of that query's letters, in
                        // the columns of the searched subject's (`found_query_rows`).
                        let sseq = match &found_rows {
                            Some((Some(rows), ..)) => {
                                String::from_utf8_lossy(&rows.letters[1]).into_owned()
                            }
                            _ => sseq,
                        };
                        // The row holds its masks in lower case; the lists are left to the next row
                        // (`query_anchored::output_seq`), or copied under `-html`.
                        if html_masks.is_some() {
                            row_masks.clear();
                        }
                        // The subject's row in its record's nucleotides (`record_coordinates`),
                        // its range and strand those of its ends (`LocRow::of_ends`): a minus
                        // frame's run down from the high end (`subject_endpoints`), so their
                        // direction is the frame's sign.
                        let s_shift = ranges.subjects.offset(oid) as u64;
                        let sbjct_letters = sseq.as_bytes();
                        // A found query's row: its `-` past that query's end is a residue of the
                        // map (`AlnRows::fills`), where `x_FillLocList` places a mask
                        // (`GetAlnPosFromSeqPos`), as blast_formatter's and BLASTX's rows of a
                        // found Bioseq count it (`subject_stored_gaps`).
                        let fills = match &found_rows {
                            Some((Some(rows), ..)) => Some(&rows.fills[1]),
                            _ => None,
                        };
                        let subject_row = if pair && !sbjct_letters.is_empty() {
                            let mut row = crate::report::query_anchored::LocRow::of_ends(
                                sbjct_letters,
                                move |column: usize| {
                                    sbjct_letters[column] != b'-'
                                        || fills.is_some_and(|fills| fills.contains(column as u32))
                                },
                                (usize::try_from(s_start)?, usize::try_from(s_end)?),
                                3,
                            );
                            row.seq_range = (row.seq_range.0 + s_shift, row.seq_range.1 + s_shift);
                            Some(row)
                        } else {
                            None
                        };
                        let qseq = query_row_masks(
                            qseq,
                            &report_masks,
                            (hsp.q_start, hsp.q_end),
                            ranges.queries.offset(q_idx) as u32,
                            subject_row,
                            &mut row_masks,
                        )?;
                        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2120-2154
                        let report_positives = crate::report::row_letters::display_positives(
                            qseq.as_bytes(),
                            sseq.as_bytes(),
                            scoring.matrix,
                            query_letters.case(),
                        );
                        (qseq, sseq, report_positives)
                    };
                if let Some(table) = html_masks.as_deref_mut() {
                    table.push(row_masks.copy_rows());
                }
                let (q_start, q_end, s_start, s_end) = record;
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:411-422
                // The report's frame comes from the record coordinate of the subject row's
                // start and the record's length (the search's frame without
                // `-subject_loc`).
                // A found query's (`found_query_rows`): its length, and the frame in a record of that
                // length that holds the row (the writer shows the strand's for a row past its
                // end, `PairwiseHit::shown_subject_frame`).
                let (subject_length, subject_frame) = match &found_rows {
                    Some((_, found_frame, found_length)) => (*found_length, *found_frame),
                    None => {
                        let subject_length = held.map_or_else(
                            || ranges.subjects.length(oid, subject_seq.len()),
                            |(_, held)| held.length,
                        );
                        let subject_frame = if matches!(
                            edge,
                            crate::report::pairwise::PairwiseEdge::NullbEmptySubjectRow { .. }
                        ) && s_start < 1
                        {
                            frame
                        } else {
                            crate::blastinput::seq_range::record_frame(
                                frame > 0,
                                usize::try_from(s_start - 1)?,
                                subject_length,
                            )
                        };
                        (subject_length, subject_frame)
                    }
                };
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2127-2140
                // A found query's identities are those of its rows' letters (as
                // blast_formatter's, `found_query_rows`).
                let num_ident = match &found_rows {
                    Some((Some(rows), ..)) => rows.letters[0]
                        .iter()
                        .zip(&rows.letters[1])
                        .filter(|&(query, subject)| query.eq_ignore_ascii_case(subject))
                        .count(),
                    _ => payload.report_num_ident,
                };
                let hit = Hit {
                    identity: if payload.align_length > 0 {
                        100.0 * num_ident as f64 / payload.align_length as f64
                    } else {
                        0.0
                    },
                    length: payload.align_length,
                    mismatch: payload.report_mismatches,
                    gapopen: payload.gap_opens,
                    q_start: usize::try_from(q_start)?,
                    q_end: usize::try_from(q_end)?,
                    s_start: usize::try_from(s_start)?,
                    s_end: usize::try_from(s_end)?,
                    e_value: linked.evalue,
                    bit_score: payload.bit_score,
                    num_ident,
                    query_frame: 0,
                    query_length: query.len(),
                    q_idx: u32::try_from(q_idx)?,
                    s_idx: u32::try_from(oid)?,
                    raw_score: hsp.score,
                    sort_query_offset: usize::try_from(hsp.q_start)?,
                    sort_query_end: usize::try_from(hsp.q_end)?,
                    sort_subject_offset: usize::try_from(hsp.s_start)?,
                    sort_subject_end: usize::try_from(hsp.s_end)?,
                    has_sort_offsets: true,
                    gap_info: Some(payload.edit_script.clone()),
                    num_positives: report_positives,
                };
                hits.push(PairwiseHit {
                    hit,
                    query_seq: Some(qseq),
                    subject_seq: Some(sseq),
                    query_frame: None,
                    subject_frame: Some(i8::try_from(subject_frame)?),
                    positives: Some(report_positives),
                    gaps: Some(payload.gap_letters),
                    subject_length: Some(subject_length),
                    // The record that the query's batch writes for the subject: a holder's of
                    // that batch alone (`held`), else the one in the subject's place.
                    subject_title: crate::blastinput::fasta_reader::hit_subject_title(
                        held.map_or(subject.title.as_slice(), |(_, held)| {
                            held.bioseq.record.first_title()
                        }),
                    ),
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:331-342:
                    // eDontAdjustMatrix -> 0; eCompoScaleOldMatrix -> 1;
                    // every other adjusted matrix -> 2.
                    comp_adjust_method: Some(match payload.matrix_adjust_rule {
                        EMatrixAdjustRule::DontAdjustMatrix => 0,
                        EMatrixAdjustRule::CompoScaleOldMatrix => 1,
                        _ => 2,
                    }),
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1765-1810 sets the HSP
                    // linked count; showalign.cpp:3595-3598 prints sum_n.
                    sum_n: Some(SumN::Linked(linked.num)),
                    // No writer of these rows needs their gap residues (a PSSM query's, a found
                    // query's fills): their end gaps come from the edit script
                    // (`pairwise::row_spans`); the masks read a found query's fills from its rows
                    // (`found_query_rows`).
                    subject_stored_gaps: crate::report::row_letters::ColumnRuns::new(),
                    query_stored_gaps: crate::report::row_letters::ColumnRuns::new(),
                    query_case: query_letters.case(),
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:519-531
                    // The Seq-align's `num_ident` (`tabular.rs`, the outfmt 8 / 11 / 12
                    // writers): the engine's identities, counted on the masked query, so that a
                    // SEG-masked letter is a mismatch there and an identity in the rows
                    // (`report_num_ident`).
                    seqalign_num_ident: usize::try_from(payload.num_ident)? as i64,
                    edge,
                });
                // The model of the reads sorts by `hsp_scores` without the rows
                // (`TblastnDatabase::subject_read_texts`): the row's values where the records'
                // offsets move nothing.
                debug_assert!(
                    payload.nullb.is_some()
                        || searched != (q_start, q_end, s_start, s_end)
                        || hsp_scores(linked, payload, subject_seq.len()).ok()
                            == hits.last().map(crate::report::hit_sort::HspScores::of),
                    "TBLASTN hsp_scores differs from its row"
                );
            }
        }
        if let Some(masks_out) = masks_out.as_deref_mut() {
            masks_out.push(report_masks);
        }
    }
    Ok(hits)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331
/// The rows of a TBLASTN HSP whose subject's Bioseq NCBI's scope finds as a query, `found` (line
/// RG item X7-3), with the frame and the length that its report shows: the Seq-align's rows
/// (`seqalign::translated_row_segments` of the record coordinates `record`, `(q_start, q_end,
/// s_start, s_end)`, and the edit script `ops`, the subject's row in the frame of its strand
/// `plus` in a record of `found`'s length that holds it, `seq_range::record_frame`) over the
/// query's letters `query` (held from its record's offset) and `found`'s letters, which the
/// display reads as the subject's nucleotides and translates in `display`
/// (`aln_vec::read_aln_rows`, blast_formatter's reader), with the columns of each row that the
/// gap character fills past its Bioseq's end (`AlnRows::fills`: residues of the map, where the
/// subject row's masks go): `None` where that translation throws (a slice clipped at `found`'s
/// end that is not whole codons), whose HSP outfmt 0 skips.
fn found_query_rows(
    found: &crate::report::shown_bioseq::FoundBioseq,
    (query, query_offset): (&[u8], usize),
    (q_start, q_end, s_start, s_end): (i32, i32, SubjectPos, SubjectPos),
    plus: bool,
    ops: &[GapEditOp],
    display: crate::algorithm::tblastx::report::DisplayCode,
) -> Result<(
    Option<crate::report::query_anchored::aln_vec::AlnRows>,
    i32,
    usize,
)> {
    use crate::report::query_anchored::aln_vec::{read_aln_rows, AlnMap, MapBuffers};
    use crate::report::tabular_seqalign::{RowLetters, RowSequence, RowSource};
    let length = found.length();
    let frame = crate::blastinput::seq_range::record_frame(
        plus,
        usize::try_from(s_start - 1)?,
        length.max(usize::try_from(s_start.max(s_end))?),
    );
    let hit = Hit {
        identity: 0.0,
        length: 0,
        mismatch: 0,
        gapopen: 0,
        q_start: usize::try_from(q_start)?,
        q_end: usize::try_from(q_end)?,
        s_start: usize::try_from(s_start)?,
        s_end: usize::try_from(s_end)?,
        e_value: 0.0,
        bit_score: 0.0,
        num_ident: 0,
        query_frame: 0,
        query_length: 0,
        q_idx: 0,
        s_idx: 0,
        raw_score: 0,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: Some(ops.to_vec()),
        num_positives: 0,
    };
    let mut segments = crate::report::serial::seqalign::Segments::default();
    crate::report::serial::seqalign::translated_row_segments(
        &hit,
        None,
        Some((i8::try_from(frame)?, length)),
        &mut segments,
    );
    let strands = segments.strands();
    ensure!(
        strands.len() >= 2,
        "TBLASTN found query's alignment without segments"
    );
    let denseg = crate::report::query_anchored::Denseg::pair(
        [
            crate::report::query_anchored::SeqKey::Query,
            crate::report::query_anchored::SeqKey::Subject(0),
        ],
        segments.stored_starts(),
        &segments
            .lens()
            .iter()
            .map(|&len| u32::try_from(len))
            .collect::<std::result::Result<Vec<u32>, _>>()?,
        [strands[0], strands[1]],
        [1, 3],
        false,
    );
    let mut buffers = MapBuffers::default();
    let aln = AlnMap::new_in(&denseg, &mut buffers).map_err(anyhow::Error::msg)?;
    // A protein's letters held from the record's position `offset` on.
    fn held(letters: &[u8], offset: usize) -> Result<RowSequence<'_>> {
        Ok(RowSequence {
            letters: RowSource::Held(letters, u64::try_from(offset)?),
            size: u64::try_from(offset + letters.len())?,
            protein: true,
            // A protein's letters can hold a stored `-` (`RowSequence::gap_letters`). No reader
            // here asks: the query's row is the search's, and the subject's is a translation
            // (width 3), whose `-` columns are the fills (`AlnRows::fills`).
            gap_letters: true,
        })
    }
    let letters = RowLetters {
        query: held(query, query_offset)?,
        subject: held(found.letters(), 0)?,
        codes: [None, Some(display)],
    };
    Ok((read_aln_rows(&aln, &letters)?.ok(), frame, length))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1490-1589;
// c++/src/objtools/align_format/showalign.cpp:1600-1625:
// AcknowledgeBlastQuery; x_DisplayDeflines; DisplaySeqalign;
#[allow(clippy::too_many_arguments)]
fn write_pairwise(
    writer: &mut impl crate::report::ostream::ReportWrite,
    hits: &[PairwiseHit],
    query_records: &[FastaRecord],
    subject_records: &[FastaRecord],
    subject_letters: SubjectLetters<'_>,
    shown: &ShownSubjects<'_>,
    subject_set: SubjectSetNumbers,
    parameters: &LocalSubjectParameters,
    ungapped_karlin: &[crate::stats::tables::KarlinParams],
    query_validity: &[bool],
    query_batch_skipped: &[bool],
    scoring: LocalStageDScoring,
    matrix_name: &str,
    report_counts: crate::blastinput::report_counts::ReportCounts,
    formatting: crate::blastinput::report_counts::FormattingArgs,
    ranges: &ReportRanges<'_>,
    probe: Option<&mut FormatProbe<'_>>,
    warnings: Option<&mut crate::report::query_warnings::QueryWarnings<'_>>,
    pssm: Option<&crate::algorithm::pssm_search::PsiSearch>,
    // The alignment section: outfmt 0's, or a query-anchored section (outfmt 1 to 4) of the
    // sequences `anchored`.
    view: crate::report::pairwise::PairwiseView,
    anchored: Option<&super::anchored::AnchoredSequences<'_>>,
    // `-html`: the HTML form of the report (`TabularInputs::html`), and the rows' masks of `hits`
    // (`pairwise_hits`).
    html: Option<&Arc<crate::report::html_ids::HtmlLinks>>,
    html_masks: Option<&[crate::report::query_anchored::HspMasks]>,
    // The found queries' records in their subjects' places (line RG item X7-3,
    // `report::pairwise::FoundRecords`) and the holders' of some query batches only
    // (`ShownSubjects::scoped_records`), passed to every view of the report (outfmt 0 and
    // the query-anchored sections write them; the shown titles of the others are checked).
    found: crate::report::pairwise::FoundRecords<'_>,
) -> Result<()> {
    ensure!(
        ungapped_karlin.len() == query_records.len() && query_validity.len() == query_records.len(),
        "TBLASTN query statistics count mismatch"
    );
    let spec = ProteinScoringSpec {
        matrix: scoring.matrix,
        gap_open: scoring.gap_open,
        gap_extend: scoring.gap_extend,
    };
    // The set's numbers, NCBI's `Int8`: a database's, or those of the subject records (the whole
    // set, each held in memory).
    let (num_sequences, total_nt) = match shown {
        ShownSubjects::Fasta { .. } => (
            subject_records.len() as i64,
            subject_letters
                .lengths()
                .map(|length| length as i64)
                .sum::<i64>(),
        ),
        // A database's lines print `pairwise` itself (NCBI's signed counts); these numbers serve
        // a FASTA set's lines only.
        ShownSubjects::Database { pairwise, .. } => {
            (pairwise.num_sequences, pairwise.total_letters)
        }
    };
    // The Gumbel block's database length takes `-dbsize` (`SubjectSetNumbers`). An ungapped
    // search has neither a Gumbel nor a gapped block (its gap costs need not be in the matrix's
    // table, `args.rs`): the footers print the ungapped block only.
    let gumbel = scoring
        .gapped
        .then(|| subject_set.gumbel_block(&spec, total_nt))
        .flatten();
    if scoring.gapped && gumbel.is_none() && !subject_set.old_fsc {
        anyhow::bail!("TBLASTN pairwise Spouge parameters are unavailable");
    }
    let report = BlastpPairwiseReport {
        version: crate::wording::REPORT_VERSION.into(),
        database_name: shown.pairwise_name(),
        database_num_sequences: num_sequences,
        database_total_letters: total_nt,
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2267
        // Matrix name from `GetMatrixName`, as typed.
        matrix_name: Some(match scoring.unlisted_matrix {
            Some(matrix) => matrix.name.to_vec(),
            None => matrix_name.as_bytes().to_vec(),
        }),
        gap_open: scoring.gap_open,
        gap_extend: scoring.gap_extend,
        word_threshold: scoring.threshold,
        window_size: scoring.window,
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:101-103
        // `kbp_gap`: a PSSM query's `kbp_gap_psi` (the PSSM's gapped values; the Gumbel values
        // stay the matrix's).
        gapped_karlin: match pssm {
            _ if !scoring.gapped => Default::default(),
            Some(psi) => psi.gapped_karlin(&lookup_protein_params(&spec)),
            None => lookup_protein_params(&spec),
        },
        gumbel,
        gapped: scoring.gapped,
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:165-167
        // The formatter shows the size of each linked set (the `N` column) when the search is
        // ungapped and uses sum statistics (the link parameters are made with sum statistics,
        // `local_subject_parameters`).
        show_linked_set_size: !scoring.gapped && parameters.link.is_some(),
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2913-2927
        // The defaults are 500 descriptions and 250 alignments (format_flags.cpp:219,221);
        // `blastinput::report_counts` applies the -num_descriptions, -num_alignments and
        // -max_target_seqs values.
        num_descriptions: report_counts.num_descriptions,
        num_alignments: report_counts.num_alignments,
        ancillary: None,
    };
    let mut queries: Vec<_> = query_records
        .iter()
        .zip(ungapped_karlin)
        .zip(&parameters.lengths)
        .enumerate()
        .map(|(q_idx, ((query, &karlin), length))| BlastpPairwiseQuery {
            // TBLASTN's report reads the validity from its own arrays.
            valid: true,
            batch_skipped: false,
            // TBLASTN's report reads the query's title bytes by query index (`query_titles`).
            query_name: Vec::new(),
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:742-744
            // The query record's length, also with `-query_loc`.
            query_length: ranges.queries.length(q_idx, query.seq().len()),
            ungapped_karlin: karlin,
            effective_search_space: length.eff_searchsp,
        })
        .collect();
    // A query whose ids repeat an earlier record's shows the length of that record, whose Bioseq
    // the scope finds (`RepeatQuery`).
    let call_queries = queries.len();
    crate::blastinput::query_batch::fix_run_repeats(
        ranges.query_scopes,
        call_queries,
        |q_idx, repeat| queries[q_idx].query_length = repeat.first_length,
    );
    let query_titles: Vec<Arc<[u8]>> = query_records
        .iter()
        .map(|record| Arc::from(record.query_line().as_ref()))
        .collect();
    let subject_oids: Option<Arc<[u32]>> =
        matches!(shown, ShownSubjects::Database { .. }).then(|| {
            shown
                .report_oids()
                .into_iter()
                .map(|oid| oid.get())
                .collect()
        });
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:263-265
    let config = PairwiseConfig {
        program: "tblastn".into(),
        protein_matrix: scoring.matrix,
        line_length: formatting.line_length(),
        // `-sorthits` for every view, `-sorthsps` for outfmt 0 only (NCBI's warning for the others,
        // `PairwiseView::report_sort`).
        sort: view.report_sort(formatting.report_sort()),
        view,
        html: html
            .map(|links| crate::report::html_ids::HtmlReport::new(links, shown.report_oids())),
        // A PSSM query of the molecule `other` (`PsiSearch::query_other_coding`), whose letters
        // NCBI's alignment display cannot read.
        unreadable_query: pssm.and_then(|psi| psi.query_other_coding).map(|_| {
            crate::report::pairwise::UnreadableQuery {
                oids: subject_oids.clone(),
                program: "TBLASTN".into(),
            }
        }),
        ..PairwiseConfig::default()
    };
    // A subject set's subjects are all loaded.
    let every_loaded = crate::report::db_subject::HitLoads::default();
    write_tblastn_pairwise_report(
        hits,
        writer,
        &config,
        &queries,
        &query_titles,
        query_validity,
        query_batch_skipped,
        SubjectTitles::Records(subject_records),
        shown.parsed_subjects(),
        found,
        shown.subject_sources(),
        &report,
        shown.pairwise_database(),
        probe,
        warnings,
        ranges.epilog,
        anchored.map(|sequences| sequences as &dyn crate::report::query_anchored::ReportSequences),
        html_masks,
        match shown {
            ShownSubjects::Fasta { .. } => &every_loaded,
            ShownSubjects::Database { reported, .. } => &reported.loads,
        },
        subject_oids.as_deref(),
    )
    // A subject whose load throws may end the run there (`x_pairwise_par::alignment_end`); a
    // sort or the description table may stop at a query row that starts with a gap
    // (`EmptyRowsStop`, `TblastnSections::head`).
    .map_err(|error| {
        crate::report::pairwise::empty_rows_stop(
            error,
            crate::blastinput::app::Program::Tblastn.name(),
        )
    })?;
    Ok(())
}

/// The outfmt 0 query row `row` of an HSP, which holds the searched letters `q_start..q_end`
/// (0-based, `q_end` excluded), with its masks in lower case, which it sets as row 0 of `masks`
/// (`HspMasks`, the rows' builder's, which keeps its buffers from row to row): the query's masks
/// `report_masks` (half-open in the searched letters, frame 0: the list `pairwise_hits` hands to
/// the query-anchored sections, which show the same masks) at the row's columns
/// (`HspMasks::set_row`, `x_FillLocList`), which `x_OutputSeq` puts in lower case when it writes
/// the row; the row comes back so (`HspMasks::lower_row`), as the hit records of the library API
/// and the Web adapter show it (and outfmt 0, which gets no lists, `query_anchored::output_seq`).
/// A query with masks is a FASTA record, which holds no `-` (a PSSM query's search sets none).
/// The subject row has no masks: it is a translation (width 3, a frame of ±1 to 3), and the
/// subjects' masks have no frame (`anchored`), so NCBI shows none of them there. The masks and the
/// row are placed in the query record's positions (`q_shift`, `-query_loc`'s start), which
/// `x_FillLocList` compares with the subject's row `subject` (in its record's nucleotides, given
/// where the rows' Seq-ids match): a mask that misses the query's row and meets the subject's goes
/// to the subject row's columns (line RG-KB item 12d).
fn query_row_masks<R: Fn(usize) -> bool>(
    row: String,
    report_masks: &[(usize, usize)],
    (q_start, q_end): (i32, i32),
    q_shift: u32,
    subject: Option<crate::report::query_anchored::LocRow<'_, R>>,
    masks: &mut crate::report::query_anchored::HspMasks,
) -> Result<String> {
    if report_masks.is_empty() {
        return Ok(row);
    }
    let range = (
        u64::try_from(q_start)? + u64::from(q_shift),
        u64::try_from(q_end)?.saturating_sub(1) + u64::from(q_shift),
    );
    let letters = row.as_bytes();
    masks.set_row(
        0,
        0,
        crate::report::query_anchored::LocRow {
            letters,
            residue: |column: usize| letters[column] != b'-',
            seq_range: range,
            plus: true,
            width: 1,
        },
        subject,
        report_masks
            .iter()
            .filter(|&&(left, right)| left < right)
            .map(|&(left, right)| (left as u32 + q_shift, right as u32 - 1 + q_shift, 0)),
    );
    if masks.row(0).is_none() {
        return Ok(row);
    }
    let mut row = row.into_bytes();
    masks.lower_row(0, &mut row);
    Ok(String::from_utf8(row)?)
}

/// Whether the reports read other letters than the search, so that they count its HSPs again
/// from their rows (`recount_shown_counts`): the PSSM query `pssm` (`-in_pssm`) with
/// `QueryLetters::shows_other_letters` (its Bioseq's letters in lower case, or its gap residue),
/// or a search with `-db_hard_mask` (`hard_masked`, series NP, M4b PR 2), which read `B` over the
/// masked bases of the database sequences where the reports read their stored bases.
pub(super) fn recounts_shown_counts(
    pssm: Option<&crate::algorithm::pssm_search::PsiSearch>,
    hard_masked: bool,
) -> bool {
    hard_masked
        || pssm.is_some_and(|psi| {
            QueryLetters::new(psi.query.seq(), psi.bioseq_letters.as_deref()).shows_other_letters()
        })
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:996-1022 (cited at
// `blastp::blast_engine::build_pairwise_hits`) and
// c++/include/objtools/align_format/tabular.hpp:476-480
/// The report counts (`report_num_ident`, `report_mismatches`) of the HSPs
/// of `hitlists`, counted again from their rows (`aligned_sequences`) for a query whose reports
/// read other letters than its search (`QueryLetters::shows_other_letters`: a PSSM query's Bioseq
/// letters `query_bioseq`, or its gap residue), for every query of a search with
/// `-db_hard_mask` (`hard_masked`: the search read `B` over the masked bases, the rows read the
/// stored bases; series NP, M4b PR 2) and for a PSSM query's HSPs with a `nullb` report
/// (`has_nullb`), these where a report reads the subjects' letters (`reads`,
/// `reads_subject_letters`), and for the subjects `held` (ranks, ascending) whose
/// holders' letters, other than the subjects', the rows read (line DBID hr-2b: NCBI's scope gives
/// the holder's Bioseq for the Seq-align id, `database::ReportedSubjects::recounted`), or in the
/// reports of the queries of some batches only (`shown`'s `ShownSubjects::scoped_at`, line DBID
/// hlb step 2e: on that holder's letters, `database::ScopedSubject::recount`). Stage D
/// counts on the searched NCBIstdaa codes;
/// NCBI's reports compare the rows' letters, where a lower-case letter is identical to no subject
/// letter and the gap residue's `-` is identical to a gap of the subject (an identity and a gap,
/// so the mismatches can be fewer than none). Every report then reads these counts: the default
/// tabular rows, the custom rows without the alignment's rows, and outfmt 0's.
fn recount_shown_counts(
    query_records: &[FastaRecord],
    query_bioseq: Option<&[u8]>,
    subject_letters: SubjectLetters<'_>,
    hitlists: &mut [KappaResultHitList],
    genetic_code: u8,
    (hard_masked, has_nullb, held): (bool, bool, &[usize]),
    (reads, shown): (bool, &ShownSubjects<'_>),
) -> Result<()> {
    let code = GeneticCode::try_from_id(genetic_code).map_err(anyhow::Error::msg)?;
    let has_nullb = reads && has_nullb;
    let has_scoped = shown.has_scoped();
    let mut x_window = Vec::new();
    for (q_idx, (query, hitlist)) in query_records.iter().zip(hitlists.iter_mut()).enumerate() {
        let letters = QueryLetters::new(query.seq(), query_bioseq);
        let recount_query = reads && (hard_masked || letters.shows_other_letters());
        if !recount_query && !has_nullb && held.is_empty() && !has_scoped {
            continue;
        }
        for list in hitlist.lists_mut() {
            let oid = usize::try_from(list.oid).context("negative TBLASTN subject OID")?;
            // A record of some query batches only is counted on its holder's letters where they
            // are other than the subject's (`database::ScopedSubject::recount`), as a rank's.
            let scoped = shown.scoped_at(q_idx, oid);
            let recount_all = recount_query
                || scoped.map_or_else(
                    || held.binary_search(&oid).is_ok(),
                    |(_, held)| held.recount,
                );
            // A list with nothing to count again reads no letters (where no report reads them,
            // only the held subjects' are kept).
            let counts_again =
                recount_all || (has_nullb && list.payloads.iter().any(|p| p.nullb.is_some()));
            if !counts_again {
                continue;
            }
            let subject_seq = match scoped {
                Some((_, held)) => SubjectNt::Packed(&held.store),
                None => subject_letters.nt(oid),
            };
            let mut translation = TargetTranslation::of(subject_seq, &code);
            for (linked, payload) in list.hsps.hsps.iter().zip(list.payloads.iter_mut()) {
                if !recount_all && payload.nullb.is_none() {
                    continue;
                }
                if payload.nullb.is_some_and(|n| {
                    n.subject_row_empty || n.std_seg_lengths_inaccurate || n.translate_na_failure
                }) {
                    continue;
                }
                let hsp = &linked.hsp;
                let (qseq, sseq) = aligned_sequences(
                    letters,
                    subject_seq,
                    &mut x_window,
                    &code,
                    &mut translation,
                    hsp.frame,
                    hsp.q_start,
                    hsp.s_start,
                    hsp.s_end,
                    &payload.edit_script,
                    payload.nullb,
                )?;
                let ident = qseq
                    .bytes()
                    .zip(sseq.bytes())
                    .filter(|(q, s)| q == s)
                    .count();
                payload.report_num_ident = ident;
                payload.report_mismatches = i64::try_from(payload.align_length)?
                    - i64::try_from(ident + payload.gap_letters)?;
            }
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:971-1021;
// c++/src/objtools/align_format/showalign.cpp:2122-2149:
// the edit script consumes query and translated subject residues in order.
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:911-918
// The subject row is translated again from the nucleotides for the display, with the
// table of `CTrans_table` (an ambiguous codon is B, Z or J where its residues are D/N, E/Q
// or I/L; TBLASTX's `display_residue`), not taken from the search's translation.
#[allow(clippy::too_many_arguments)]
fn aligned_sequences(
    // The query's letters as the reports read them (a PSSM query's Bioseq letters as they are,
    // a record's in upper case).
    query: QueryLetters<'_>,
    // EXPERIMENT (LOSAT_X_TBNSTORE): the letters, or a packed subject.
    subject: SubjectNt<'_>,
    window_buffer: &mut Vec<u8>,
    code: &GeneticCode,
    target: &mut TargetTranslation<'_>,
    frame: i8,
    q_start: i32,
    s_start: i32,
    s_end: i32,
    script: &[GapEditOp],
    nullb: Option<super::nullb_report::NullbReport>,
) -> Result<(String, String)> {
    if let Some(nullb) = nullb.filter(|n| n.trailing_nullb_dash || n.wrapped_minus_tail > 0) {
        return super::nullb_report::aligned_sequences_nullb(
            query,
            subject,
            window_buffer,
            code,
            target,
            frame,
            q_start,
            s_start,
            script,
            nullb,
        );
    }
    ensure!(!script.is_empty(), "TBLASTN report HSP has no edit script");
    let (translated, _, base) = target.get(frame, s_start, s_end)?;
    let mut q = usize::try_from(q_start)?;
    let mut s = super::search_gapped::window_index(s_start, base)
        .context("TBLASTN report translation window starts after HSP")?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1508-1516
    // The nucleotides the row is translated from: the record's letters, or (EXPERIMENT,
    // LOSAT_X_TBNSTORE) the letters of the HSP's codons made from the store, the window NCBI
    // translates for the residues the script reads (from `s_start` on). Its codon of residue `o`
    // is the one `display_residue` reads in the whole subject: from `3 * (o - s_start) +
    // |frame| - 1` on the plus strand, and as far from the window's end as from the subject's on
    // the minus strand.
    let (nucleotides, first) = match subject {
        SubjectNt::Letters(letters) => (letters, 0),
        SubjectNt::Packed(_) => {
            let first = usize::try_from(s_start)?;
            let residues: usize = script
                .iter()
                .filter(|op| !matches!(op, GapEditOp::Ins(_)))
                .map(|op| op.num() as usize)
                .sum();
            let frame_shift = usize::from(frame.unsigned_abs());
            let length = 3 * residues + frame_shift - 1;
            let start = if frame > 0 {
                Some(3 * first)
            } else {
                (subject.len() + 1).checked_sub(3 * (first + residues) + frame_shift)
            }
            .filter(|start| start + length <= subject.len())
            .context("TBLASTN report HSP outside the subject")?;
            (subject.fetch(start, start + length, window_buffer), first)
        }
    };
    let display = crate::algorithm::tblastx::report::DisplayCode::new(code);
    let displayed_subject = |s: usize| -> u8 {
        display.residue(nucleotides, frame, (base + s as isize) as usize - first)
    };
    const NCBISTDAA_TO_AA: &[u8; 28] = b"-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";
    // The rows live in a `PairwiseHit` while the reports are written: their exact size.
    let columns = script.iter().map(|op| op.num() as usize).sum();
    let mut query_string = String::with_capacity(columns);
    let mut subject_string = String::with_capacity(columns);
    for &op in script {
        for _ in 0..op.num() {
            match op {
                GapEditOp::Sub(_) => {
                    let qa = query
                        .get(q)
                        .context("TBLASTN report query offset overflow")?;
                    let &sa = translated
                        .get(s)
                        .context("TBLASTN report subject offset overflow")?;
                    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:184-187
                    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:945-949
                    // The Bioseq's letters as the reports read them (`QueryLetters`: a
                    // record's in upper case, a PSSM query's Bioseq letters as they are); the
                    // masks' lower case is `x_OutputSeq`'s (`query_row_masks`).
                    query_string.push(char::from(qa));
                    ensure!(
                        NCBISTDAA_TO_AA.get(sa as usize).is_some(),
                        "invalid TBLASTN subject amino acid"
                    );
                    subject_string.push(char::from(displayed_subject(s)));
                    q += 1;
                    s += 1;
                }
                GapEditOp::Del(_) => {
                    let &sa = translated
                        .get(s)
                        .context("TBLASTN report subject offset overflow")?;
                    query_string.push('-');
                    ensure!(
                        NCBISTDAA_TO_AA.get(sa as usize).is_some(),
                        "invalid TBLASTN subject amino acid"
                    );
                    subject_string.push(char::from(displayed_subject(s)));
                    s += 1;
                }
                GapEditOp::Ins(_) => {
                    let qa = query
                        .get(q)
                        .context("TBLASTN report query offset overflow")?;
                    // The Bioseq's letters (`GapEditOp::Sub`).
                    query_string.push(char::from(qa));
                    subject_string.push('-');
                    q += 1;
                }
            }
        }
    }
    Ok((query_string, subject_string))
}

/// `aligned_sequences` into two strings the caller keeps, for the outfmt 5 rows, which are
/// made for one HSP at a time. It calls `aligned_sequences` as it is (the rows of 0/6/7 are
/// made by that function alone, unchanged since the base of OF4b, DECISIONS 23) and moves its
/// strings into the caller's.
#[allow(clippy::too_many_arguments)]
pub(super) fn aligned_sequences_into(
    query: QueryLetters<'_>,
    subject: SubjectNt<'_>,
    window_buffer: &mut Vec<u8>,
    code: &GeneticCode,
    target: &mut TargetTranslation<'_>,
    frame: i8,
    q_start: i32,
    s_start: i32,
    s_end: i32,
    script: &[GapEditOp],
    nullb: Option<super::nullb_report::NullbReport>,
    query_string: &mut String,
    subject_string: &mut String,
) -> Result<()> {
    (*query_string, *subject_string) = aligned_sequences(
        query,
        subject,
        window_buffer,
        code,
        target,
        frame,
        q_start,
        s_start,
        s_end,
        script,
        nullb,
    )?;
    Ok(())
}

#[cfg(test)]
#[path = "stage_e_report_tests.rs"]
mod tests;
