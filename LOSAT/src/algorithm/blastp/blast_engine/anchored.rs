//! BLASTP's sequences for the query-anchored reports (outfmt 1 to 4, `report::query_anchored`):
//! the letters, labels and masks of a query's section, read where outfmt 0's rows read them.
//!
//! - Letters: the searched letters as the rows decode them (`ncbistdaa_to_ascii` of the query's
//!   unmasked context, `query_nomask_sequence`, and of the subject's residues), with an O that the
//!   search read as X shown as O (`displayed_letter`) and a PSSM query's Bioseq letters as they are
//!   (lower-case iupacaa: `ShownQueries`, `ShownLetters::shown`); a section's positions are the
//!   records', the searched letters start at the `-query_loc` or `-subject_loc` interval.
//! - Labels: `x_FillSeqid` of the Bioseq's Seq-ids (`query_anchored::fill_seqid`): a record read
//!   with `-parse_deflines` by its ids, else its local id (`Query_N`, `Subject_N`); a database
//!   sequence by its parsed Seq-ids (`ParsedSubject::anchored_label`), else by its OID.
//! - Found queries: where the scope of a query finds a query's Bioseq for a database subject
//!   (line RG item X7-3, `report_prep::HeldLetters`) or a `-subject` record (line RG-XT item
//!   X7-6), that query's rows read the found Bioseq's
//!   letters, length and label, as outfmt 0's rows and description lines read them.
//! - Masks: the query's `TMaskedQueryRegions` (`query_record_masks`) and each subject's
//!   `-lcase_masking` runs of its HSP list with the query (`x_soft_subject::x_subject_masks`).

use std::collections::HashMap;

use super::{displayed_letter, query_nomask_sequence, ShownLetters, ShownQueries, ShownSubjects};
use crate::algorithm::blastp::encoding::{ncbistdaa_to_ascii, EncodedProtein};
use crate::algorithm::tblastx::lookup::QueryContext;
use crate::blastinput::seq_range::Placements;
use crate::report::query_anchored::{
    database_label, record_label, subject_is_query_record, Mask, ReportSequences,
};
use crate::report::record::SubjectNames;

/// What the sections of a BLASTP report read (module doc).
pub(super) struct AnchoredSequences<'a> {
    /// Whether every hit is shown as its own sequence (`ResolvedBlastpArgs::shows_own_records`):
    /// no subject is the query's record, and the query's masks lie on the query's rows alone.
    pub(super) own_records: bool,
    pub(super) contexts: &'a [QueryContext],
    /// The query records (their letters, with a PSSM query's Bioseq letters, and their labels).
    pub(super) queries: ShownQueries<'a>,
    pub(super) query_placements: &'a Placements,
    /// The encoded subjects by subject index (a database's by rank), with their sentinels.
    pub(super) subjects: &'a [EncodedProtein],
    pub(super) shown_subjects: ShownSubjects<'a>,
    /// The holders' letters of the subjects whose Seq-align ids NCBI's places give another
    /// sequence for (`report_prep::HeldLetters`): a section's row of such a subject shows the
    /// holder's letters (CAlnVec reads the Bioseq of the Seq-align id), line DBID hr2dl; and the
    /// found queries' letters and records by (the call's query, subject), line RG item X7-3.
    pub(super) held: &'a super::report_prep::HeldLetters,
    pub(super) subject_placements: &'a Placements,
    /// The subjects as the report names them: the records of a `-subject` set, or a `-db`
    /// search's ordinal ids with their OIDs and parsed Seq-ids by rank
    /// (`report_write::ReportView::subject_names`, which the Seq-aligns read too).
    pub(super) names: SubjectNames<'a>,
    /// The queries whose Bioseqs NCBI's scope finds for the `-subject` records, by the call's
    /// query and subject index (`report_write::ReportView::subject_seen`, line RG-XT item X7-6).
    pub(super) subject_seen: crate::report::query_bioseq::FoundFrom<'a>,
    pub(super) show_gis: bool,
    pub(super) query_masks: Option<&'a [Vec<(i32, i32)>]>,
    pub(super) subject_masks: HashMap<(u32, u32), Vec<(i32, i32)>>,
}

/// Appends the masks `masks` as positions.
fn push_masks(masks: &[(i32, i32)], out: &mut Vec<Mask>) {
    out.extend(
        masks
            .iter()
            .map(|&(from, to)| (from.max(0) as u32, to.max(0) as u32, 0)),
    );
}

impl ReportSequences for AnchoredSequences<'_> {
    fn rows_match_by_id(&self) -> bool {
        !self.own_records
    }

    /// A `-subject` record read with `-parse_deflines` that is the query's record, or for which
    /// the scope of the query finds the query's own Bioseq (`subject_is_query_record`, line RG-XT
    /// item X7-6), or a database sequence for which it finds the query's own Bioseq
    /// (`report_prep::HeldLetters::found_is_query`, line RG item X7-3).
    fn subject_is_query(&self, q_idx: usize, s_idx: u32) -> bool {
        if self.own_records {
            return false;
        }
        match self.names {
            SubjectNames::Records(_) | SubjectNames::Coded(_) => {
                let records = self.names.records();
                match (self.queries.records.get(q_idx), records.get(s_idx as usize)) {
                    (Some(query), Some(subject)) => subject_is_query_record(
                        query,
                        subject,
                        self.subject_seen.of_with_own(q_idx, s_idx),
                    ),
                    _ => false,
                }
            }
            SubjectNames::Database { .. } => self.held.found_is_query(q_idx, s_idx as usize),
        }
    }

    fn query_letters(&self, q_idx: usize, from: u64, to: u64, out: &mut Vec<u8>) {
        let shift = self.query_placements.offset(q_idx);
        let letters = query_nomask_sequence(&self.contexts[q_idx]);
        let input = self
            .queries
            .letters(q_idx)
            .unwrap_or(ShownLetters::Ascii(&[]));
        for position in from as usize - shift..=to as usize - shift {
            let Some(&residue) = letters.get(position) else {
                break;
            };
            out.push(input.shown(ncbistdaa_to_ascii(residue), position) as u8);
        }
    }

    /// The subject's searched letters at the record positions `from..=to`, read back by the start
    /// of its `-subject_loc` interval; a found query's or a holder's Bioseq at the record
    /// positions themselves (`report_prep::HeldLetters::placement`, line WUX item D-59-1).
    fn subject_letters(&self, q_idx: usize, s_idx: u32, from: u64, to: u64, out: &mut Vec<u8>) {
        let shift = self
            .held
            .placement(q_idx, s_idx as usize, self.subject_placements)
            .map_or(0, |placement| placement.offset);
        let encoded = &self
            .held
            .subject(q_idx, s_idx as usize)
            .unwrap_or(&self.subjects[s_idx as usize])
            .aa_seq;
        let letters = encoded
            .get(1..encoded.len().saturating_sub(1))
            .unwrap_or_default();
        let input = self
            .held
            .letters(q_idx, s_idx as usize)
            .or_else(|| self.shown_subjects.letters(s_idx as usize));
        for position in from as usize - shift..=to as usize - shift {
            let Some(&residue) = letters.get(position) else {
                break;
            };
            let shown = input.and_then(|input| input.get(position));
            out.push(displayed_letter(ncbistdaa_to_ascii(residue), shown) as u8);
        }
    }

    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:287-313
    /// The holder's length of a database subject whose letters are another sequence's
    /// (`report_prep::HeldLetters`, line DBID hr-2): its rows read what `GetSeqString` reads of
    /// the holder's vector, none of the gap residues that `HeldLetters` keeps past the holder's end
    /// for the pairwise rows (`row_letters::shown_subject_row`), so a row's inserted letters past
    /// that end show none (BLASTN's `subject_size`); a found query's Bioseq likewise (line RG item
    /// X7-3). A subject's own letters hold every row.
    fn subject_size(&self, q_idx: usize, s_idx: u32) -> Option<u64> {
        self.held
            .subject(q_idx, s_idx as usize)
            .map(|held| held.aa_len as u64)
    }

    fn query_label(&self, q_idx: usize, out: &mut Vec<u8>) {
        record_label(&self.queries.records[q_idx], self.show_gis, out);
    }

    fn subject_label(&self, q_idx: usize, s_idx: u32, out: &mut Vec<u8>) {
        match self.names {
            // A database sequence: the found query's record where the scope of the query finds
            // one (its Bioseq's Seq-ids, `HeldLetters::found_records`; a subject whose description
            // line only writes a found query's title keeps its own ids there), else its parsed
            // Seq-ids, else its OID (`database_label`).
            SubjectNames::Database {
                ordinals,
                oids,
                parsed,
                ..
            } => {
                let found = self.held.found_records().record(q_idx, s_idx);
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
            // one (`HeldLetters::found_records`, line RG-XT item X7-6), else its own ids.
            SubjectNames::Records(_) | SubjectNames::Coded(_) => {
                let records = self.names.records();
                match self.held.found_records().record(q_idx, s_idx) {
                    Some(found) => found.anchored_label(out),
                    None => record_label(&records[s_idx as usize], self.show_gis, out),
                }
            }
        }
    }

    fn query_seq_id(&self, q_idx: usize) -> crate::report::seqid::SeqId<'_> {
        self.queries.records[q_idx].seq_id()
    }

    fn subject_seq_id(&self, s_idx: u32) -> crate::report::seqid::SeqId<'_> {
        self.names.seq_id(s_idx as usize)
    }

    fn query_masks(&self, q_idx: usize, out: &mut Vec<Mask>) {
        if let Some(masks) = self.query_masks.and_then(|masks| masks.get(q_idx)) {
            push_masks(masks, out);
        }
    }

    fn subject_masks(&self, q_idx: usize, s_idx: u32, out: &mut Vec<Mask>) {
        if let Some(masks) = self.subject_masks.get(&(q_idx as u32, s_idx)) {
            push_masks(masks, out);
        }
    }
}
