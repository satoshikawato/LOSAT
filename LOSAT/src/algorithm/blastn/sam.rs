//! BLASTN's SAM records (outfmt 17): the report records of each query's final hit list
//! (`report::record`) added to the run's [`SamDocument`], one query at a time. The records are
//! built as for the Seq-annot of outfmt 8 and 12 (`algorithm::blastn::seqalign`); the SAM
//! formatter reads the Dense-seg segments (of an `-ungapped` search, a subject's Dense-diags
//! joined), the scores, the sequences' lengths and, with `SQ`, their letters.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:750-755
//! (a query without alignments writes nothing: no unmapped record). The Seq-aligns are those of
//! `BlastHitList2SeqAlign_OMF`, without `PruneSeqalign` (`algorithm::blastn::seqalign`).

use crate::core::subject_pos::SubjectPos;
use anyhow::{Context, Result};

use super::hsp::BlastnHitList;
use super::pairwise::QueryRecords;
use super::x_subject_store::SubjectLetters;
use crate::blastinput::app::Program;
use crate::blastinput::query_batch::QueryScopesFrom;
use crate::blastinput::seq_range::{KeptSearched, Placements};
use crate::report::query_bioseq::ShownQuery;
use crate::report::record::{
    HspRecord, QueryNames, RunRecord, SubjectNames, SubjectRecord, NO_USE_THIS_SEQID,
};
use crate::report::sam::{
    database_reference, fasta_sam_id, record_reference, row_key, FoundLetters, SamDocument,
    SamFinds, SamId, SamKey, SamLetters, SamRow, SamSequence,
};
use crate::report::shown_bioseq::FoundBioseq;

/// The lengths of the subjects the hit lists name, by index (rank for a database).
pub(crate) struct SubjectLengths<'a> {
    /// The letters that were searched: `SubjectRecord::searched_length`.
    pub searched: &'a dyn Fn(usize) -> usize,
    /// The whole Bioseq (`GetBioseqLength`): also where `-subject_loc` searched an interval.
    pub whole: &'a dyn Fn(usize) -> usize,
}

/// Adds the records of the queries of `hit_lists` (indexed by query) to `document`.
/// `queries_before` is the number of queries earlier calls added (a query's reference key);
/// `query_scopes`: the run's query scopes from the call's first query (`-parse_deflines`), by
/// which a repeat's `@SQ` length is that of its earlier record (`RepeatQuery::first_length`:
/// NCBI's `GetBioseqLength` of the Bioseq the scope finds for the id), or of the record that SAM
/// finds by the query's accession (`QueryScopes::named_letters`); `ungapped`: an `-ungapped`
/// search, whose Seq-align of a subject holds all its HSPs (one record per subject). A subject
/// whose Bioseq the scope of the query finds as a query (`found`, line RG item X7-2b) is that
/// query's Bioseq: its length (`@SQ LN:` and the clips), with `SQ` its letters, and the SAM id
/// that `GetAccVer` gives from the sequence's Seq-align id and the query's ids
/// (`ParsedSubject::sam_id_found_as`, decision XT-X7-2b-10; a query found only by the id that SAM
/// names the subject by gives its length and letters, not the id), listed in `@SQ` by that Bioseq and
/// the Seq-id's handle (`report::sam::database_reference`, decision XT-X7-2b-15; a `-subject`
/// record's, `report::sam::record_reference`, line RG-XT item X7-6).
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_blastn_sam<'s>(
    document: &mut SamDocument,
    ungapped: bool,
    hit_lists: &[Option<BlastnHitList>],
    queries: &QueryNames<'_>,
    queries_before: usize,
    query_scopes: Option<QueryScopesFrom<'_>>,
    subjects: SubjectNames<'s>,
    (subject_placements, subject_kept): (&Placements, &KeptSearched),
    (lengths, finds): (&SubjectLengths<'_>, SamFinds<'_, 's>),
    letters: &mut dyn SamLetters,
) -> Result<()> {
    let run = RunRecord {
        program: Program::Blastn,
        db_title: subjects.db_title(),
        gapped: !ungapped,
        program_type: None,
    };
    let mut sam_subjects: Vec<SamSequence<'_>> = Vec::new();
    let mut hsp_records: Vec<HspRecord<'_>> = Vec::new();
    let mut found_subjects: Vec<(usize, &FoundBioseq)> = Vec::new();
    for (q_idx, hit_list) in hit_lists.iter().enumerate() {
        let Some(hit_list) = hit_list else {
            continue;
        };
        sam_subjects.clear();
        hsp_records.clear();
        found_subjects.clear();
        for hsp_list in &hit_list.hsplist_array {
            if hsp_list.hsps.is_empty() {
                continue;
            }
            let s_idx = hsp_list.hsps[0].s_idx as usize;
            let subject = sam_subjects.len() as u32;
            let shown = (finds.of)(q_idx, s_idx);
            let seen = shown.and_then(ShownQuery::found);
            let ((id, key), offset) = match subjects {
                SubjectNames::Records(records) => (
                    record_reference(&records[s_idx], seen, s_idx),
                    subject_placements.remap_offset(subject_kept, q_idx, s_idx) as i32,
                ),
                // A sequence with parsed Seq-ids is named by an id of its Bioseq
                // (`ParsedSubject::sam_id`), or of the query's that the scope finds for it.
                SubjectNames::Database {
                    ordinals,
                    oids,
                    parsed,
                    ..
                } => (
                    database_reference(
                        parsed.get(s_idx).and_then(Option::as_deref),
                        seen,
                        oids,
                        ordinals[s_idx],
                    ),
                    0,
                ),
            };
            let (searched_length, length) = match shown.map(ShownQuery::bioseq) {
                Some(bioseq) => {
                    found_subjects.push((s_idx, bioseq));
                    (bioseq.length(), bioseq.length())
                }
                None => ((lengths.searched)(s_idx), (lengths.whole)(s_idx)),
            };
            sam_subjects.push(SamSequence {
                record: SamId::Subject(SubjectRecord {
                    id,
                    searched_length: searched_length as SubjectPos,
                    offset: SubjectPos::from(offset),
                    use_this_seqid: &NO_USE_THIS_SEQID,
                }),
                key: row_key(key, shown),
                index: s_idx,
                length: length as SubjectPos,
            });
            for hsp in &hsp_list.hsps {
                debug_assert_eq!(hsp.s_idx as usize, s_idx, "one subject per HSP list");
                hsp_records.push(HspRecord {
                    subject,
                    q_offset: hsp.internal_q_offset_0,
                    q_end: hsp.internal_q_end_0,
                    q_left_out: 0,
                    s_offset: hsp.internal_s_offset_0 as SubjectPos,
                    s_end: hsp.internal_s_end_0 as SubjectPos,
                    q_frame: if hsp.query_frame < 0 { -1 } else { 1 },
                    s_frame: 1,
                    score: hsp.raw_score,
                    num: 0,
                    evalue: hsp.e_value,
                    bit_score: hsp.bit_score,
                    num_ident: hsp.num_ident as i32,
                    num_positives: 0,
                    comp_adjust: 0,
                    ops: hsp.gap_info.as_deref().unwrap_or(&[]),
                    std_seg_nullb: None,
                });
            }
        }
        let mut query_record = queries.record(q_idx);
        if queries.records[q_idx].believed().is_some() {
            query_record.id = fasta_sam_id(&queries.records[q_idx]);
        }
        let named = query_scopes.and_then(|scopes| scopes.named_letters(q_idx));
        let length = match query_scopes.and_then(|scopes| scopes.repeat(q_idx)) {
            _ if named.is_some() => named.unwrap_or_default(),
            Some(repeat) => repeat.first_length,
            None => queries
                .placements
                .length(q_idx, query_record.searched_length as usize),
        };
        let query = SamSequence {
            record: SamId::Query(query_record),
            key: SamKey::Own((queries_before + q_idx) as u64),
            index: q_idx,
            length: length as SubjectPos,
        };
        if found_subjects.is_empty() {
            document.query(&run, &query, &sam_subjects, &hsp_records, letters)?;
        } else {
            let mut letters = FoundLetters {
                letters: &mut *letters,
                found: &found_subjects,
            };
            document.query(&run, &query, &sam_subjects, &hsp_records, &mut letters)?;
        }
    }
    Ok(())
}

/// Where the letters of the subjects come from.
pub(crate) enum SubjectSource<'a> {
    /// A `-subject` set: the records (`SubjectLetters`, in record coordinates).
    Records(SubjectLetters<'a>),
    /// A database: letters `[from, to)` of the sequence of a rank (the range decoder of
    /// `seqdb`).
    Database(&'a dyn Fn(usize, usize, usize) -> Result<Vec<u8>>),
}

/// The letters of the queries and the subjects for SEQ.
pub(crate) struct BlastnSamLetters<'a> {
    /// The query records (with `-query_loc`, their input records, whole: NCBI's `CSeqVector` of
    /// the query's Bioseq, sam_formatter.cpp:222-233).
    pub queries: QueryRecords<'a>,
    pub subjects: SubjectSource<'a>,
}

impl SamLetters for BlastnSamLetters<'_> {
    fn letters(
        &mut self,
        row: SamRow,
        index: usize,
        from: usize,
        to: usize,
        out: &mut Vec<u8>,
    ) -> Result<()> {
        match row {
            SamRow::Query => {
                // `from` and `to` are record positions within the record's length
                // (`SamDocument::query`).
                let letters = self
                    .queries
                    .record(index)
                    .and_then(|record| record.letters.get(from..to))
                    .context("a SAM record lies outside its query's record")?;
                out.extend(letters.iter().map(u8::to_ascii_uppercase));
            }
            SamRow::Subject => match &self.subjects {
                SubjectSource::Records(letters) => {
                    out.extend_from_slice(&letters.upper_letters_uncounted(index, from, to))
                }
                SubjectSource::Database(read) => out.extend_from_slice(&read(index, from, to)?),
            },
        }
        Ok(())
    }
}
