//! BLASTN's SAM records (outfmt 17): the report records of each query's final hit list
//! (`report::record`) added to the run's [`SamDocument`], one query at a time. The records are
//! built as for the Seq-annot of outfmt 8 and 12 (`algorithm::blastn::seqalign`); the SAM
//! formatter reads the Dense-seg segments (of an `-ungapped` search, a subject's Dense-diags
//! joined), the scores, the sequences' lengths and, with `SQ`, their letters.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:750-755
//! (a query without alignments writes nothing: no unmapped record). The Seq-aligns are those of
//! `BlastHitList2SeqAlign_OMF`, without `PruneSeqalign` (`algorithm::blastn::seqalign`).

use anyhow::{Context, Result};

use super::hsp::BlastnHitList;
use super::pairwise::QueryRecords;
use super::x_subject_store::SubjectLetters;
use crate::blastinput::app::Program;
use crate::blastinput::seq_range::Placements;
use crate::report::record::{HspRecord, QueryNames, RunRecord, SubjectNames, SubjectRecord};
use crate::report::sam::{
    database_sam_id, fasta_sam_id, SamDocument, SamId, SamLetters, SamRow, SamSequence,
};
use crate::report::shown_bioseq::FoundBioseq;

/// The lengths of the subjects the hit lists name, by index (rank for a database).
pub(crate) struct SubjectLengths<'a> {
    /// The letters that were searched: `SubjectRecord::searched_length`.
    pub searched: &'a dyn Fn(usize) -> usize,
    /// The whole Bioseq (`GetBioseqLength`): also where `-subject_loc` searched an interval.
    pub whole: &'a dyn Fn(usize) -> usize,
}

/// The query Bioseq that NCBI's scope finds for a reported database sequence, by the call's query
/// and the subject's rank (`report::query_bioseq::FoundFrom::of`; none for a subject set).
pub(crate) type FoundOf<'a, 's> = &'a dyn Fn(usize, usize) -> Option<&'s FoundBioseq>;

/// Adds the records of the queries of `hit_lists` (indexed by query) to `document`.
/// `queries_before` is the number of queries earlier calls added (a query's reference key);
/// `ungapped`: an `-ungapped` search, whose Seq-align of a subject holds all its HSPs (one
/// record per subject). A subject whose Bioseq the scope of the query finds as a query (`found`,
/// line RG item X7-2b) is that query's Bioseq: its length (`@SQ LN:` and the clips), with `SQ`
/// its letters, and the SAM id that `GetAccVer` gives from the sequence's Seq-align id and the
/// query's ids (`ParsedSubject::sam_id_found_as`, decision XT-X7-2b-10).
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_blastn_sam<'s>(
    document: &mut SamDocument,
    ungapped: bool,
    hit_lists: &[Option<BlastnHitList>],
    queries: &QueryNames<'_>,
    queries_before: usize,
    subjects: SubjectNames<'s>,
    subject_placements: &Placements,
    (lengths, found): (&SubjectLengths<'_>, FoundOf<'_, 's>),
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
            let seen = found(q_idx, s_idx);
            let (id, offset, key) = match subjects {
                SubjectNames::Records(records) => (
                    fasta_sam_id(&records[s_idx]),
                    subject_placements.offset(s_idx) as i32,
                    s_idx as u64,
                ),
                // A sequence with parsed Seq-ids is named by an id of its Bioseq
                // (`ParsedSubject::sam_id`), or of the query's that the scope finds for it.
                SubjectNames::Database {
                    ordinals,
                    oids,
                    parsed,
                    ..
                } => (
                    database_sam_id(
                        parsed.get(s_idx).and_then(Option::as_deref),
                        seen.map(|bioseq| &*bioseq.record),
                        oids,
                        ordinals[s_idx],
                    ),
                    0,
                    u64::from(ordinals[s_idx]),
                ),
            };
            let (searched_length, length) = match seen {
                Some(bioseq) => {
                    found_subjects.push((s_idx, bioseq));
                    (bioseq.length(), bioseq.length())
                }
                None => ((lengths.searched)(s_idx), (lengths.whole)(s_idx)),
            };
            sam_subjects.push(SamSequence {
                record: SamId::Subject(SubjectRecord {
                    id,
                    searched_length: searched_length as i32,
                    offset,
                    use_this_seqid: &[],
                }),
                key,
                index: s_idx,
                length: length as i32,
            });
            for hsp in &hsp_list.hsps {
                debug_assert_eq!(hsp.s_idx as usize, s_idx, "one subject per HSP list");
                hsp_records.push(HspRecord {
                    subject,
                    q_offset: hsp.internal_q_offset_0,
                    q_end: hsp.internal_q_end_0,
                    q_left_out: 0,
                    s_offset: hsp.internal_s_offset_0 as i32,
                    s_end: hsp.internal_s_end_0 as i32,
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
        let query = SamSequence {
            record: SamId::Query(query_record),
            key: (queries_before + q_idx) as u64,
            index: q_idx,
            length: queries
                .placements
                .length(q_idx, query_record.searched_length as usize) as i32,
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

/// The letters of a query's SAM records where the scope finds a query for some of its subjects
/// (`add_blastn_sam`): those subjects' are the found queries' (`FoundBioseq::letters`), the
/// others' are `letters`'.
struct FoundLetters<'l, 'f> {
    letters: &'l mut dyn SamLetters,
    /// By subject index: the Bioseq that the scope finds for it.
    found: &'l [(usize, &'f FoundBioseq)],
}

impl SamLetters for FoundLetters<'_, '_> {
    fn letters(
        &mut self,
        row: SamRow,
        index: usize,
        from: usize,
        to: usize,
        out: &mut Vec<u8>,
    ) -> Result<()> {
        match self.found.iter().find(|(s_idx, _)| *s_idx == index) {
            Some((_, bioseq)) if row == SamRow::Subject => {
                // `from` and `to` lie within the found query's length (`SamDocument::query`).
                let letters = bioseq
                    .letters()
                    .get(from..to)
                    .context("a SAM record lies outside its found query's letters")?;
                out.extend_from_slice(letters);
                Ok(())
            }
            _ => self.letters.letters(row, index, from, to, out),
        }
    }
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
