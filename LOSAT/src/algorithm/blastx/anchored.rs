//! BLASTX's sequences for the query-anchored reports (outfmt 1 to 4, `report::query_anchored`):
//! the letters, labels and masks of a query's section, read where outfmt 0's rows read them
//! (`report::alignment`, `report::pairwise_hits`).
//!
//! - Letters: the searched nucleotides of the queries and the residues of the subjects (the
//!   records' letters, a database's reported sequences), upper case, in their records' positions
//!   (the searched letters start at the `-query_loc` or `-subject_loc` interval); the section
//!   translates a query row with the query's genetic code (`query_genetic_code`, NCBI's
//!   `m_MasterGeneticCode`, `-query_gencode`). A reported database sequence whose Bioseq NCBI's
//!   scope finds as a query (line RG item X7-3) reads that query's nucleotides, untranslated, in
//!   the protein row's positions, a query's own Bioseq taking the query's row
//!   (`subject_is_query`, `subject_proteins`).
//! - Labels: `x_FillSeqid` of the Bioseq's Seq-ids (`query_anchored::seq_id_label`,
//!   `query_anchored::database_label`; a found query's record, `FoundRecords`).
//! - Masks: the query's masks of every frame (`blast_xml::query_masks`, NCBI's
//!   `TMaskedQueryRegions` with each context's frame, which a group's query row shows where it is
//!   that group's frame), and each subject's `-lcase_masking` runs of its HSP list with the query
//!   (`x_soft_subject::x_subject_masks`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1547-1548,1579-1584
//! (`CBlastFormat::PrintOneResultSet`, formats 0 to 4)
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2100-2101
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1244-1251
//! (`x_FillSeqid`, the labels: showalign.cpp:4545-4572, cited at `query_anchored::fill_seqid`.)

use std::collections::HashMap;

use super::input::FastaRecord;
use super::runtime::BatchResults;
use super::seqalign::SeqalignSubjects;
use crate::algorithm::tblastx::report::DisplayCode;
use crate::report::query_anchored::{database_label, seq_id_label, Mask, ReportSequences};

/// What the sections of a BLASTX report read (module doc).
pub(super) struct AnchoredSequences<'a> {
    pub(super) queries: &'a [FastaRecord],
    pub(super) subjects: &'a [FastaRecord],
    /// The subjects as the Seq-aligns name them (`seqalign::SeqalignSubjects`): the `-subject`
    /// records, or a database's reported sequences by rank (their parsed Seq-ids and OIDs).
    pub(super) names: SeqalignSubjects<'a>,
    pub(super) show_gis: bool,
    /// The masks of each query (`Mask`), by query index.
    pub(super) query_masks: Vec<Vec<Mask>>,
    /// The subjects' masks by (query, subject) (`x_soft_subject::x_subject_masks`).
    pub(super) subject_masks: HashMap<(u32, u32), Vec<(i32, i32)>>,
    /// The query's genetic code.
    pub(super) code: DisplayCode,
    /// The records that the reports write in the places of the reported sequences whose Bioseq
    /// NCBI's scope finds as a query (line RG item X7-3, `report::pairwise::FoundRecords`): empty
    /// where it finds none, so that an ordinary run asks nothing more per row.
    pub(super) found: crate::report::pairwise::FoundRecords<'a>,
    /// The finds of the reported database sequences as queries (`ReportedFinds::of_with_own`),
    /// read where `found` is not empty.
    pub(super) finds: crate::report::pairwise::ReportedFinds<'a>,
    /// Whether the Bioseq that NCBI's scope of each query finds for each subject is a protein
    /// (`ReportSequences::subject_proteins`), by query index; empty where `found` is.
    pub(super) found_proteins: Vec<Vec<bool>>,
}

impl<'a> AnchoredSequences<'a> {
    /// The masks of the queries of `batches` (by query index of `queries`): the masks of each
    /// query's contexts in their order (`blast_xml::query_masks`).
    pub(super) fn query_masks(queries: &[FastaRecord], batches: &[BatchResults]) -> Vec<Vec<Mask>> {
        let mut masks = vec![Vec::new(); queries.len()];
        for batch in batches {
            for qidx in 0..batch.queries.len() {
                let absolute = batch.query_ordinal + qidx;
                masks[absolute] = query_record_masks(batch, qidx, &queries[absolute]);
            }
        }
        masks
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:251-258
    /// The molecules of the Bioseqs that NCBI's scope of each of the `queries` queries finds for
    /// the subjects of the pairs `found_pairs` (the call's query, rank; `found`'s records), by
    /// query index (`found_proteins`): a nucleotide query's Bioseq where `finds` finds one for the
    /// subject's Seq-align id (`CAlnMixSeq::m_IsAA` false), else the program's protein. A query
    /// with none has an empty vector, so that only a section with a find reads one.
    pub(super) fn found_proteins(
        queries: usize,
        found_pairs: impl IntoIterator<Item = (u32, u32)>,
        finds: crate::report::pairwise::ReportedFinds<'_>,
    ) -> Vec<Vec<bool>> {
        let mut proteins: Vec<Vec<bool>> = Vec::new();
        for (q_idx, rank) in found_pairs {
            let (q_idx, rank) = (q_idx as usize, rank as usize);
            if finds.of(q_idx, rank).is_none() {
                continue;
            }
            if proteins.is_empty() {
                proteins = vec![Vec::new(); queries];
            }
            let of_query = &mut proteins[q_idx];
            if of_query.len() <= rank {
                of_query.resize(rank + 1, true);
            }
            of_query[rank] = false;
        }
        proteins
    }

    /// The query Bioseq that the scope of the call's query `q_idx` finds for the reported
    /// sequence of rank `s_idx`, with whether it is that query's own (`ReportedFinds::of_with_own`),
    /// asked only where it finds one for some sequence: every such find has its record in `found`,
    /// so a run that finds none asks nothing per row.
    fn found_at(
        &self,
        q_idx: usize,
        s_idx: u32,
    ) -> Option<(&crate::report::shown_bioseq::FoundBioseq, bool)> {
        if self.found.is_empty() {
            return None;
        }
        self.finds.of_with_own(q_idx, s_idx as usize)
    }

    /// Whether some subject that query `q_idx`'s section aligns is the query's own Bioseq
    /// (`found_at`), asked only where the scope of that query finds a reported sequence: its
    /// section's merge then keeps that subject's rows on the query's (`fPreserveRows`), and NCBI
    /// BLAST+ aborts on or throws in some (`report::pairwise::anchored_section_stop`).
    pub(super) fn has_own_find(&self, q_idx: usize) -> bool {
        self.found_proteins.get(q_idx).is_some_and(|proteins| {
            proteins
                .iter()
                .enumerate()
                .any(|(rank, &protein)| !protein && self.subject_is_query(q_idx, rank as u32))
        })
    }
}

/// The masks of query `qidx` of `batch` (its record `query`) as `Mask`s: its contexts' masks in
/// their order, each with its context's frame, in record positions (`blast_xml::query_masks`,
/// NCBI's `TMaskedQueryRegions`). The query-anchored reports (`AnchoredSequences::query_masks`)
/// and outfmt 0's query rows (`report::pairwise_hits`) place them (`x_FillLocList`).
pub(super) fn query_record_masks(
    batch: &BatchResults,
    qidx: usize,
    query: &FastaRecord,
) -> Vec<Mask> {
    super::blast_xml::query_masks(batch, qidx, query)
        .into_iter()
        .map(|mask| (mask.from as u32, mask.to as u32, mask.frame as i8))
        .collect()
}

/// Appends the letters `from..=to` (positions in `record`'s whole record) of `record`, whose
/// searched letters start at its interval's start, upper case, as far as the record has them.
fn record_letters(record: &FastaRecord, from: u32, to: u32, out: &mut Vec<u8>) {
    let shift = record.placement().offset;
    for position in from as usize - shift..=to as usize - shift {
        let Some(&letter) = record.sequence.get(position) else {
            break;
        };
        out.push(letter.to_ascii_uppercase());
    }
}

impl ReportSequences for AnchoredSequences<'_> {
    /// A database sequence for which the scope of the query finds the query's own Bioseq
    /// (`found_at`, line RG item X7-3); a `-subject` record, a protein, never is the nucleotide
    /// query's.
    fn subject_is_query(&self, q_idx: usize, s_idx: u32) -> bool {
        self.found_at(q_idx, s_idx).is_some_and(|(_, own)| own)
    }

    fn query_letters(&self, q_idx: usize, from: u32, to: u32, out: &mut Vec<u8>) {
        record_letters(&self.queries[q_idx], from, to, out);
    }

    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:304-305
    /// The subject's residues, or the letters of the query Bioseq that the scope of the query finds
    /// for it (`found_at`, upper case, `shown_bioseq::FoundBioseq::letters`), a nucleotide
    /// sequence that the protein row's positions read untranslated, its `CSeqVector` stopping at
    /// its end.
    fn subject_letters(&self, q_idx: usize, s_idx: u32, from: u32, to: u32, out: &mut Vec<u8>) {
        match self.found_at(q_idx, s_idx) {
            Some((found, _)) => {
                let letters = found.letters();
                let end = (to as usize + 1).min(letters.len());
                let start = (from as usize).min(end);
                out.extend_from_slice(&letters[start..end]);
            }
            None => record_letters(&self.subjects[s_idx as usize], from, to, out),
        }
    }

    /// The length of the query Bioseq that the scope of the query finds for the subject
    /// (`found_at`), whose rows can read past its end; a subject's own residues hold every row.
    fn subject_size(&self, q_idx: usize, s_idx: u32) -> Option<u32> {
        self.found_at(q_idx, s_idx)
            .map(|(found, _)| u32::try_from(found.letters().len()).unwrap_or(u32::MAX))
    }

    fn subject_proteins(&self, q_idx: usize) -> Option<&[bool]> {
        self.found_proteins
            .get(q_idx)
            .filter(|proteins| !proteins.is_empty())
            .map(Vec::as_slice)
    }

    fn query_label(&self, q_idx: usize, out: &mut Vec<u8>) {
        let query = &self.queries[q_idx];
        seq_id_label(query.believed(), query.seq_id(), self.show_gis, out);
    }

    fn subject_label(&self, q_idx: usize, s_idx: u32, out: &mut Vec<u8>) {
        match self.names {
            // The found query's record where the scope of the query finds one (its Bioseq's
            // Seq-ids, `FoundRecords`, line RG item X7-3), else the sequence's parsed Seq-ids, else
            // its OID (`database_label`).
            SeqalignSubjects::Database { oids, .. } => database_label(
                self.found
                    .record(q_idx, s_idx)
                    .map(std::sync::Arc::as_ref)
                    .or_else(|| self.names.parsed_subject(s_idx as usize)),
                oids[s_idx as usize],
                out,
            ),
            SeqalignSubjects::Records => {
                let subject = &self.subjects[s_idx as usize];
                seq_id_label(subject.believed(), subject.seq_id(), self.show_gis, out);
            }
        }
    }

    fn query_seq_id(&self, q_idx: usize) -> crate::report::seqid::SeqId<'_> {
        self.queries[q_idx].seq_id()
    }

    fn subject_seq_id(&self, s_idx: u32) -> crate::report::seqid::SeqId<'_> {
        self.names.seq_id(s_idx as usize, self.subjects)
    }

    fn query_masks(&self, q_idx: usize, out: &mut Vec<Mask>) {
        if let Some(masks) = self.query_masks.get(q_idx) {
            out.extend_from_slice(masks);
        }
    }

    fn subject_masks(&self, q_idx: usize, s_idx: u32, out: &mut Vec<Mask>) {
        if let Some(masks) = self.subject_masks.get(&(q_idx as u32, s_idx)) {
            out.extend(
                masks
                    .iter()
                    .map(|&(from, to)| (from.max(0) as u32, to.max(0) as u32, 0)),
            );
        }
    }

    fn query_genetic_code(&self) -> Option<DisplayCode> {
        Some(self.code)
    }
}
