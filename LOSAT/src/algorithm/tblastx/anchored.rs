//! TBLASTX's sequences for the query-anchored reports (outfmt 1 to 4, `report::query_anchored`):
//! the letters, labels and masks of a query's section, read where outfmt 0's rows read them
//! (`report::PairwiseRows`).
//!
//! - Letters: the searched nucleotides of the queries and of the subjects (the records' letters,
//!   or a packed subject's, `report::SubjectLetters`), upper case, in their records' positions (the
//!   searched letters start at the `-query_loc` or `-subject_loc` interval); the section translates
//!   the query's rows with the query's genetic code (`-query_gencode`, NCBI's
//!   `m_MasterGeneticCode`) and the subjects' with the database's (`-db_gencode`,
//!   `m_SlaveGeneticCode`).
//! - Labels: `x_FillSeqid` of the Bioseq's Seq-ids (`query_anchored::record_label`,
//!   `query_anchored::database_label`).
//! - Masks: the query's SEG and `-lcase_masking` masks of every frame (`report::query_frame_masks`,
//!   as outfmt 0's rows show them), which a group's query row shows where they have its frame.
//!   The subjects' masks have no frame (`CSeqLocInfo::eFrameNotSet`), and a subject's row of
//!   width 3 has one, so NCBI shows none of them (`query_anchored::prepare_rows`): none are read.
//! - Found queries: a database sequence whose Bioseq NCBI's scope finds as a query (line RG item
//!   X7-3) reads that query's Bioseq, its letters, length, molecule and record
//!   (`report::pairwise::AnchoredFinds`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1547-1548,1579-1584
//! (`CBlastFormat::PrintOneResultSet`, formats 0 to 4)
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2100-2101
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1244-1251
//! (`x_FillSeqid`, the labels: showalign.cpp:4545-4572, cited at `query_anchored::fill_seqid`.)

use super::report::{DisplayCode, SubjectLetters};
use super::seqalign::SeqalignSubjects;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::seq_range::Placements;
use crate::report::query_anchored::{
    database_label, query_record_letters, record_label, subject_is_query_record, Mask,
    ReportSequences,
};

/// What the sections of a TBLASTX report read (module doc).
pub(crate) struct AnchoredSequences<'a> {
    pub(crate) queries: &'a [FastaRecord],
    pub(crate) query_placements: &'a Placements,
    pub(crate) subjects: &'a [FastaRecord],
    pub(crate) subject_letters: SubjectLetters<'a>,
    /// The subjects as the Seq-aligns name them (`seqalign::SeqalignSubjects`): the `-subject`
    /// records with their placements (`SeqalignSubjects::record_offset`), or `-db`'s reported
    /// sequences (their parsed Seq-ids and OIDs, by rank).
    pub(crate) names: SeqalignSubjects<'a>,
    pub(crate) show_gis: bool,
    /// The masks of each query (`Mask`), by query index.
    pub(crate) query_masks: Vec<Vec<Mask>>,
    pub(crate) query_code: DisplayCode,
    pub(crate) db_code: DisplayCode,
    /// The reported sequences whose Bioseq NCBI's scope finds as a query (line RG item X7-3,
    /// `report::pairwise::AnchoredFinds`): their records, found Bioseqs and molecules.
    pub(crate) found: crate::report::pairwise::AnchoredFinds<'a>,
}

impl ReportSequences for AnchoredSequences<'_> {
    /// A `-subject` record read with `-parse_deflines` that is the query's record
    /// (`subject_is_query_record`, as BLASTN's): its HSPs with the query are one `CAlnMixSeq` of
    /// both rows (`query_anchored::aln_mix`, `fForceTranslation`); a database sequence for which
    /// the scope of the query finds the query's own Bioseq (`AnchoredFinds::is_query`, line RG
    /// item X7-3).
    fn subject_is_query(&self, q_idx: usize, s_idx: u32) -> bool {
        match self.names {
            SeqalignSubjects::Records { .. } => {
                match (self.queries.get(q_idx), self.subjects.get(s_idx as usize)) {
                    (Some(query), Some(subject)) => subject_is_query_record(query, subject, None),
                    _ => false,
                }
            }
            SeqalignSubjects::Database { .. } => self.found.is_query(q_idx, s_idx),
        }
    }

    fn query_letters(&self, q_idx: usize, from: u64, to: u64, out: &mut Vec<u8>) {
        query_record_letters(
            crate::report::row_letters::QueryLetters::new(self.queries[q_idx].seq(), None),
            self.query_placements.offset(q_idx),
            from,
            to,
            out,
        );
    }

    /// The subject's letters, or those of the query Bioseq that the scope of the query finds for
    /// it (`AnchoredFinds::letters`, line RG item X7-3).
    fn subject_letters(&self, q_idx: usize, s_idx: u32, from: u64, to: u64, out: &mut Vec<u8>) {
        if self.found.letters(q_idx, s_idx, from, to, out) {
            return;
        }
        let s_idx = s_idx as usize;
        let shift = self.names.record_offset(q_idx, s_idx);
        let length = self.subject_letters.length(s_idx);
        let end = (to as usize + 1 - shift).min(length);
        let start = (from as usize - shift).min(end);
        self.subject_letters.letters_of(s_idx, start, end, out);
    }

    fn query_label(&self, q_idx: usize, out: &mut Vec<u8>) {
        record_label(&self.queries[q_idx], self.show_gis, out);
    }

    /// The length of the query Bioseq that the scope of the query finds for the subject
    /// (`AnchoredFinds::size`), whose rows can read past its end.
    fn subject_size(&self, q_idx: usize, s_idx: u32) -> Option<u64> {
        self.found.size(q_idx, s_idx)
    }

    fn subject_proteins(&self, q_idx: usize) -> Option<&[bool]> {
        self.found.proteins(q_idx)
    }

    /// The found query's record where the scope of the query finds one (`FoundRecords`, line RG
    /// item X7-3), else the sequence's parsed Seq-ids, else its OID (`database_label`); a
    /// `-subject` record's own Seq-ids.
    fn subject_label(&self, q_idx: usize, s_idx: u32, out: &mut Vec<u8>) {
        let rank = s_idx as usize;
        match self.names {
            SeqalignSubjects::Database {
                ordinals,
                oids,
                parsed,
                ..
            } => database_label(
                self.found
                    .record(q_idx, s_idx)
                    .map(std::sync::Arc::as_ref)
                    .or_else(|| parsed.get(rank).and_then(Option::as_deref)),
                oids.oid(ordinals[rank]),
                out,
            ),
            SeqalignSubjects::Records { .. } => {
                record_label(&self.subjects[rank], self.show_gis, out)
            }
        }
    }

    fn query_seq_id(&self, q_idx: usize) -> crate::report::seqid::SeqId<'_> {
        self.queries[q_idx].seq_id()
    }

    fn subject_seq_id(&self, s_idx: u32) -> crate::report::seqid::SeqId<'_> {
        self.names.seq_id(s_idx as usize)
    }

    fn query_masks(&self, q_idx: usize, out: &mut Vec<Mask>) {
        if let Some(masks) = self.query_masks.get(q_idx) {
            out.extend_from_slice(masks);
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1273
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2501-2503
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqinfosrc_seqdb.cpp:118-130
    // NCBI draws no subject database mask on a translated row, so there is none to give: a mask
    // of the database has frame 0 (`eFrameNotSet`), the row a frame of +-1 to +-3, and
    // `x_OutputSeq` applies a mask only where the two are equal.
    fn subject_masks(&self, _q_idx: usize, _s_idx: u32, _out: &mut Vec<Mask>) {}

    fn query_genetic_code(&self) -> Option<DisplayCode> {
        Some(self.query_code)
    }

    fn subject_genetic_code(&self) -> Option<DisplayCode> {
        Some(self.db_code)
    }
}

/// The refusals of a pairwise format of a TBLASTX report call (outfmt 0 to 4), before
/// any byte of it that is not NCBI's own prefix (the prolog, and with the stream of
/// `report_stream` the earlier batches) (`run`, its final hits `hits` in report order with record coordinates and their
/// Seq-aligns' identities `seqalign_identities`, `-sorthits` and `-sorthsps` `sort`): a
/// description line that shows what LOSAT does not write as NCBI
/// (`common::database::refuse_described_lines`, line RG-KB item 12 review 1; of the `-subject`
/// records whose ids `-parse_deflines` read, `records`, `refuse_described_records`, review 2),
/// and with `-db` a reported sequence whose display id NCBI's scope finds as a query of its batch
/// (`common::database::refuse_display_ids_of_queries`, as BLASTN's, TBLASTN's and BLASTX's;
/// line RG item X7-1; the Seq-align ids are checked per batch, `report::query_bioseq::check`):
/// NCBI shows the query's title in its description line; the pairwise formats write the record of
/// the query that the scope finds or describes in that sequence's place (`found`, line RG item
/// X7-3, `report::pairwise::FoundRecords`), so only its other sequences are asked (`common::database::pairwise_unshown_ranks`;
/// one whose record is a holder's, `report::pairwise::ReportedFinds::holds_other`, stays refused,
/// line DBID hr2dl D-6). With the stream of `report_stream` a call is one query batch (NCBI's
/// scope is the batch's), so the refusal of a generated id comes after the
/// reports of the batches before, and so does that of a description line that LOSAT refuses and,
/// under `-parse_deflines`, of a database sequence with the id of a query of the run
/// (`common::database::refuse_reported_ids_of_queries`, in the batch loop), as outfmt 0's (line RG
/// series D, D-SO-5).
///
/// A query whose own record is one of its `-subject` records (`-parse_deflines`) has no refusal
/// here: its section is NCBI's (`query_anchored::aln_mix`), also where NCBI's merge throws, which
/// ends the report after the query's description table with NCBI's exception
/// (`query_anchored::write_section`, `cli::NativeError::of_writer`).
pub(crate) fn refuse_pairwise_reports(
    run: &super::blast_engine::TblastxReportRun<'_>,
    hits: &[super::blast_engine::TblastxHsp],
    seqalign_identities: Option<&[u32]>,
    sort: crate::report::hit_sort::ReportSort,
    num_descriptions: usize,
    records: &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
    found: crate::report::pairwise::FoundRecords<'_>,
) -> anyhow::Result<()> {
    if run.database.is_none() && records.is_empty() {
        return Ok(());
    }
    // The subjects that the report shows in one hit (`db_subject::joins_in_hit`): the reported
    // database sequences', or the `-subject` records'.
    let joined: &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>] =
        match run.database {
            Some(database) => &database.reported.parsed,
            None => records,
        };
    let query_hits = |q_idx: usize| {
        let from = hits.partition_point(|hsp| (hsp.hit.q_idx as usize) < q_idx);
        let to = hits.partition_point(|hsp| (hsp.hit.q_idx as usize) <= q_idx);
        from..to.max(from)
    };
    let reported_ranks = |q_idx: usize| {
        let mut ranks: Vec<u32> = Vec::new();
        for hsp in &hits[query_hits(q_idx)] {
            if !ranks.contains(&hsp.hit.s_idx) {
                ranks.push(hsp.hit.s_idx);
            }
        }
        ranks
    };
    let described = |q_idx: usize| {
        // The rows of the query's hits as the report sorts them (`QueryGroup::sorted`, with
        // TBLASTX's alignment lengths in nucleotides), each with its Seq-align's identities.
        let range = query_hits(q_idx);
        let rows: Vec<crate::report::pairwise::PairwiseHit> = hits[range.clone()]
            .iter()
            .zip(range)
            .map(|(hsp, index)| {
                let mut row = crate::report::pairwise::PairwiseHit::from(hsp.hit.clone());
                if let Some(identities) = seqalign_identities {
                    row.seqalign_num_ident = identities[index] as i64;
                }
                row
            })
            .collect();
        let indexed: Vec<_> = rows.iter().enumerate().collect();
        Ok(crate::report::x_pairwise_par::QueryGroup::sorted(
            &indexed,
            &[],
            |previous, s_idx| {
                crate::report::db_subject::rank_joins_in_hit(
                    joined,
                    previous as usize,
                    s_idx as usize,
                )
            },
            sort,
            (true, crate::report::hit_sort::GivenScores::NONE),
        )
        .map_or_else(Vec::new, |group| group.described(num_descriptions).to_vec()))
    };
    // TBLASTX's subjects are nucleotide sequences; the refusals name the running application.
    let program = run.args.app().name();
    let Some(database) = run.database else {
        return crate::algorithm::common::database::refuse_described_records(
            run.queries.len(),
            reported_ranks,
            described,
            records,
            false,
            program,
        );
    };
    let (reported, finds) = (database.reported, database.reported_finds(run.seen));
    let oid_of = |rank: u32| database.oids.oid(reported.ordinals[rank as usize]);
    crate::algorithm::common::database::refuse_described_lines(
        run.queries.len(),
        reported_ranks,
        described,
        &reported.parsed,
        |rank| reported.loads.load(rank as usize),
        oid_of,
        false,
        program,
    )?;
    let scopes = crate::blastinput::query_batch::AnchoredBatchScopes::new(
        run.queries,
        run.archive_spans.to_vec(),
    );
    crate::algorithm::common::database::refuse_display_ids_in_run_scopes(
        0..run.queries.len(),
        reported_ranks,
        |q_idx| {
            // The reports write the found query's record or title in the sequence's place
            // (`found`), checked here as a shown title (`check_shown_parsed_subject`, as BLASTX's):
            // no taxid of its own is fetched (a query's record, or the sequence's, whose heading
            // `check_pairwise_parsed` checked with the database's taxonomy).
            crate::algorithm::common::database::pairwise_unshown_ranks(
                described(q_idx)?,
                (
                    |rank: u32| finds.holds_other(rank as usize),
                    |rank: u32| finds.writes_itself(q_idx, rank as usize),
                ),
                |rank| found.record(q_idx, rank).map(|record| &**record),
                (false, false),
                oid_of,
                program,
            )
        },
        &reported.parsed,
        oid_of,
        (run.query_scopes, &scopes),
        program,
    )
}
