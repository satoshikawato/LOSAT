//! BLASTN's sequences for the query-anchored reports (outfmt 1 to 4, `report::query_anchored`):
//! the letters, labels and masks of a query's section, read where outfmt 0's rows read them
//! (`pairwise::Rows`).
//!
//! - Letters: the letters of the queries' records (with `-query_loc` the whole record, as outfmt
//!   0's rows read them, `pairwise::QueryRecords`) and the subjects' searched letters, upper case,
//!   in their records' positions (the searched letters start at the `-subject_loc` interval); a
//!   database's reported sequences are the letters that outfmt 0 reads (`SubjectLetters`).
//! - Labels: `x_FillSeqid` of the Bioseq's Seq-ids (`query_anchored::record_label`,
//!   `query_anchored::database_label`).
//! - Found queries: where the scope of a query finds a query's Bioseq for a database sequence
//!   (line RG item X7-3), that query's rows read the found Bioseq's letters and length
//!   (`pairwise::Rows::found_at`, as outfmt 0's rows) and its label (`FoundRecords`, the records
//!   that outfmt 0's description lines and headings read); a query's own Bioseq takes the query's
//!   row (`pairwise::Rows::found_at` tells which).
//! - Masks: the query's `TMaskedQueryRegions` (`pairwise::Rows::query_masks`) and each subject's
//!   masks of its HSP list with the query (`GetSubjectMasks`, `pairwise::Rows::subject_masks`).

use super::hsp::BlastnHitList;
use super::pairwise::{QueryRecords, Rows};
use super::x_subject_store::SubjectLetters;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::seq_range::Placements;
use crate::report::pairwise::FoundRecords;
use crate::report::query_anchored::{
    database_label, query_record_letters, record_label, subject_is_query_record, Mask,
    ReportSequences,
};
use crate::report::record::SubjectNames;

/// What the sections of a BLASTN report read (module doc).
pub(crate) struct AnchoredSequences<'a> {
    pub(crate) queries: &'a [FastaRecord],
    /// The records whose letters the sections read (`pairwise::QueryRecords`).
    pub(crate) query_records: QueryRecords<'a>,
    /// The subjects' letters by subject index (a database's by rank).
    pub(crate) subjects: SubjectLetters<'a>,
    pub(crate) subject_placements: &'a Placements,
    /// The subjects as the report names them: the `-subject` records, or a `-db` search's
    /// ordinal ids with their OIDs and parsed Seq-ids by rank (`report_write::subject_names_of`,
    /// which outfmt 0's rows read too).
    pub(crate) names: SubjectNames<'a>,
    pub(crate) show_gis: bool,
    /// The masks that the report shows and the found queries' Bioseqs that the rows read (outfmt
    /// 0's `Rows`).
    pub(crate) rows: &'a Rows<'a>,
    /// The found queries' records in their subjects' places (`FoundRecords`, outfmt 0's).
    pub(crate) found: FoundRecords<'a>,
    /// The final hit lists of the report's queries (the subjects' masks of each list).
    pub(crate) hit_lists: &'a [Option<BlastnHitList>],
}

/// Appends the half-open masks `masks` as inclusive positions (`shown_masks`).
fn push_masks(masks: &[crate::utils::dust::MaskedInterval], out: &mut Vec<Mask>) {
    out.extend(shown_masks(masks));
}

/// The half-open masks `masks` as inclusive positions (`Mask`), those of no position left out:
/// the masks of the query-anchored reports and of outfmt 0's rows (`pairwise::Rows`).
pub(crate) fn shown_masks(
    masks: &[crate::utils::dust::MaskedInterval],
) -> impl Iterator<Item = Mask> + '_ {
    masks
        .iter()
        .filter(|mask| mask.start < mask.end)
        .map(|mask| (mask.start as u32, mask.end as u32 - 1, 0))
}

impl AnchoredSequences<'_> {
    /// The query Bioseq that the scope of the call's query `q_idx` finds for the reported
    /// sequence `s_idx` (`pairwise::Rows::found_at`), asked only where it finds one for some
    /// sequence: every such find has its record in `found`, so a run that finds none asks nothing
    /// per row.
    fn found_at(
        &self,
        q_idx: usize,
        s_idx: u32,
    ) -> Option<(&crate::report::shown_bioseq::FoundBioseq, bool)> {
        if self.found.is_empty() {
            return None;
        }
        self.rows.found_at(q_idx, s_idx)
    }
}

impl ReportSequences for AnchoredSequences<'_> {
    /// A `-subject` record read with `-parse_deflines` that is the query's record, or for which
    /// the scope of the query finds the query's own Bioseq (`subject_is_query_record`, line RG-XT
    /// item X7-6), or a database sequence for which it finds the query's own Bioseq
    /// (`pairwise::Rows::found_at`, line RG item X7-3).
    fn subject_is_query(&self, q_idx: usize, s_idx: u32) -> bool {
        match self.names {
            SubjectNames::Records(records) => {
                match (self.queries.get(q_idx), records.get(s_idx as usize)) {
                    (Some(query), Some(subject)) => {
                        subject_is_query_record(query, subject, self.found_at(q_idx, s_idx))
                    }
                    _ => false,
                }
            }
            SubjectNames::Database { .. } => {
                self.found_at(q_idx, s_idx).is_some_and(|(_, own)| own)
            }
        }
    }

    fn query_letters(&self, q_idx: usize, from: u64, to: u64, out: &mut Vec<u8>) {
        // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:304-305
        // The letters of the query's Bioseq at record positions (`QueryRecord::letters`, from
        // position 0), whose `CSeqVector` stops at the record's end.
        let record = self
            .query_records
            .record(q_idx)
            .expect("BLASTN HSP of an unknown query");
        query_record_letters(
            crate::report::row_letters::QueryLetters::new(record.letters, None),
            0,
            from,
            to,
            out,
        );
    }

    /// The subject's searched letters at the record positions `from..=to`, read back by the start
    /// of its `-subject_loc` interval; a found query's Bioseq, whole, at the record positions
    /// themselves (line WUX item D-59-1, as `pairwise::found_rows_into`).
    fn subject_letters(&self, q_idx: usize, s_idx: u32, from: u64, to: u64, out: &mut Vec<u8>) {
        let found = self
            .found_at(q_idx, s_idx)
            .map(|(found, _)| found.letters());
        let shift = self
            .rows
            .subject_placement(q_idx, s_idx, self.subject_placements)
            .map_or(0, |placement| placement.offset);
        let s_idx = s_idx as usize;
        let len = found.map_or_else(|| self.subjects.len(s_idx), <[u8]>::len);
        let end = (to as usize + 1 - shift).min(len);
        let start = (from as usize - shift).min(end);
        match found {
            // The found query's letters, upper case (`shown_bioseq::FoundBioseq::letters`).
            Some(found) => out.extend_from_slice(&found[start..end]),
            None => out.extend(self.subjects.upper_letters(s_idx, start, end)),
        }
    }

    /// The holder's length of a database subject whose letters are another sequence's
    /// (`SubjectLetters::held`, line DBID hr-2): its rows read what `GetSeqString` reads of the
    /// holder's vector (outfmt 0's `row_letters::shown_subject_row`); a found query's Bioseq
    /// likewise (line RG item X7-3). A subject's own letters hold every row.
    fn subject_size(&self, q_idx: usize, s_idx: u32) -> Option<u64> {
        if let Some((found, _)) = self.found_at(q_idx, s_idx) {
            return Some(found.letters().len() as u64);
        }
        let s_idx = s_idx as usize;
        self.subjects
            .held(s_idx)
            .then(|| self.subjects.len(s_idx) as u64)
    }

    fn query_label(&self, q_idx: usize, out: &mut Vec<u8>) -> crate::seqid::rank::PrintedRank {
        record_label(&self.queries[q_idx], self.show_gis, out);
        crate::seqid::rank::PrintedRank::none()
    }

    fn subject_label(
        &self,
        q_idx: usize,
        s_idx: u32,
        out: &mut Vec<u8>,
    ) -> crate::seqid::rank::PrintedRank {
        match self.names {
            // A database sequence: the found query's record where the scope of the query finds
            // one (its Bioseq's Seq-ids, `FoundRecords`; a sequence whose description line only
            // writes a found query's title keeps its own ids there), else its parsed Seq-ids,
            // else its OID (`database_label`).
            SubjectNames::Database {
                ordinals,
                oids,
                parsed,
                ..
            } => {
                let found = self.found.record(q_idx, s_idx);
                let s_idx = s_idx as usize;
                database_label(
                    found
                        .or_else(|| parsed.get(s_idx).and_then(Option::as_ref))
                        .map(std::sync::Arc::as_ref),
                    oids.oid(ordinals[s_idx]),
                    out,
                )
            }
            // A `-subject` record: the found query's record where the scope of the query finds
            // one (line RG-XT item X7-6), else its own ids.
            SubjectNames::Records(records) => match self.found.record(q_idx, s_idx) {
                Some(found) => found.anchored_label(out),
                None => {
                    record_label(&records[s_idx as usize], self.show_gis, out);
                    crate::seqid::rank::PrintedRank::none()
                }
            },
        }
    }

    fn query_seq_id(&self, q_idx: usize) -> crate::report::seqid::SeqId<'_> {
        self.queries[q_idx].seq_id()
    }

    fn subject_seq_id(&self, s_idx: u32) -> crate::report::seqid::SeqId<'_> {
        self.names.seq_id(s_idx as usize)
    }

    fn query_masks(&self, q_idx: usize, out: &mut Vec<Mask>) {
        push_masks(self.rows.query_masks(q_idx), out);
    }

    fn subject_masks(&self, q_idx: usize, s_idx: u32, out: &mut Vec<Mask>) {
        let Some(hit_list) = self.hit_lists.get(q_idx).and_then(Option::as_ref) else {
            return;
        };
        if let Some(hsp_list) = hit_list
            .hsplist_array
            .iter()
            .find(|list| list.hsps.first().is_some_and(|hsp| hsp.s_idx == s_idx))
        {
            push_masks(&self.rows.subject_masks(&hsp_list.hsps), out);
        }
    }
}
