//! BLASTX's Seq-annot of Seq-aligns (outfmt 8, 12): the report records of each query batch's
//! final hit lists (`report::record`), one query at a time, written by
//! `report::serial::write_query`.
//!
//! NCBI makes the Seq-aligns of each query from its final hit list
//! (`BlastHitList2SeqAlign_OMF`): subject by subject in hit-list order, each subject's HSPs
//! sorted by e-value (`render_queries` sorts them, `HspList::sort_evalue`). A gapped search
//! makes one Seq-align per HSP of score other than 0, with one Std-seg per edit-script
//! operation and the query row translated; an ungapped search (`-ungapped`) one `diags`
//! Seq-align per subject, one Std-seg per HSP.
//!
//! What NCBI's `BlastHSP` holds, from LOSAT's `Hsp`:
//! - `query.offset/end`, `query.frame`: `hsp.q_start`, `hsp.q_end` (letters of the query's
//!   frame, end exclusive), `hsp.frame`; `subject.offset/end`: `hsp.s_start`, `hsp.s_end`,
//!   `subject.frame` 0;
//! - `score`, `num`, `evalue`, `bit_score`: `hsp.score`, `num`, `evalue` (the sum e-value of a
//!   linked set), `bit_score`;
//! - `num_ident`, `num_positives`: `identity`, `positive` (`statistics::identity_and_positive`:
//!   NCBI's `Blast_HSPGetNumIdentitiesAndPositives` on the unmasked query frame, positives by
//!   the match's composition-adjusted matrix, `RedoneHsp::identity_matrix`), not the
//!   tabular formatter's recount from the displayed rows;
//! - `comp_adjustment_method`: `composition_method`; `gap_info`: `edit_script` (empty for an
//!   ungapped HSP);
//! - the lengths of the construction: the searched letters' lengths (with `-query_loc` /
//!   `-subject_loc`, the interval's), and the intervals' starts, which `RemapToQueryLoc` and
//!   `s_RemapToSubjectLoc` add to the rows (`FastaRecord::placement`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:518-531

use crate::core::subject_pos::SubjectPos;
use std::io::Write;
use std::sync::Arc;

use anyhow::Result;

use super::database::ReportedSubjects;
use super::input::FastaRecord;
use super::runtime::BatchResults;
use crate::blastinput::app::Program;
use crate::report::db_subject::ParsedSubject;
use crate::report::record::{HspRecord, QueryRecord, RunRecord, SubjectRecord};
use crate::report::seqid::SeqId;
use crate::report::serial::{write_query_to, SerialFormat};

/// The subjects of a BLASTX search as the Seq-aligns name them: the records of `-subject`
/// (`Subject_N`), or a database's reported sequences by rank with the database's title, named
/// by their Seq-align ids where they have parsed Seq-ids (`parsed`, by rank; empty without
/// them) and by their OIDs otherwise (`oids`).
pub(crate) enum SeqalignSubjects<'a> {
    Records,
    Database {
        parsed: &'a [Option<Arc<ParsedSubject>>],
        oids: &'a [crate::seqdb::Oid],
        title: &'a [u8],
    },
}

impl<'a> SeqalignSubjects<'a> {
    /// The reported sequences `reported` of a database titled `title`.
    pub(crate) fn database(reported: &'a ReportedSubjects, title: &'a [u8]) -> Self {
        SeqalignSubjects::Database {
            parsed: reported.parsed(),
            oids: reported.oids(),
            title,
        }
    }

    /// The parsed Seq-ids of the reported database sequence `index` (`None` for a `-subject`
    /// record and for a sequence without them).
    pub(crate) fn parsed_subject(&self, index: usize) -> Option<&'a ParsedSubject> {
        match *self {
            SeqalignSubjects::Records => None,
            SeqalignSubjects::Database { parsed, .. } => {
                parsed.get(index).and_then(Option::as_deref)
            }
        }
    }

    /// The Seq-align id of the subject `index` (`subjects`, the records of the report's subjects):
    /// a `-subject` record's (`FastaRecord::seq_id`), a reported database sequence's
    /// (`query_anchored::database_seq_id`).
    pub(crate) fn seq_id(&self, index: usize, subjects: &'a [FastaRecord]) -> SeqId<'a> {
        match *self {
            SeqalignSubjects::Records => subjects[index].seq_id(),
            SeqalignSubjects::Database { oids, .. } => {
                crate::report::query_anchored::database_seq_id(
                    self.parsed_subject(index),
                    oids[index],
                )
            }
        }
    }
}

/// Writes the documents of every query of `batches` to `writer`, each of the lists that the
/// formatter's cut keeps (`PruneSeqalign` with `m_HitlistSize`, blast_format.cpp:690-704, quoted
/// in `report::render_queries_with`: RPSTBLASTN's merged lists of several volumes,
/// `BatchResults::shown_lists`, of `options`). A structured format writes
/// none of a query's own warnings (`ReportFormat::writes_query_warnings`); what goes to
/// `stderr` here are NCBI's posts of the bytes that its stream replaces in a query's document
/// (`write_query_to`).
#[allow(clippy::too_many_arguments)]
pub(super) fn write_blastx_seqalign(
    format: SerialFormat,
    writer: &mut impl crate::report::ostream::ReportWrite,
    stderr: &mut dyn Write,
    options: &super::args::ResolvedOptions,
    queries: &[FastaRecord],
    subjects: &[FastaRecord],
    names: &SeqalignSubjects<'_>,
    batches: &[BatchResults],
) -> Result<()> {
    let run = RunRecord {
        program: Program::Blastx,
        db_title: match names {
            SeqalignSubjects::Records => None,
            SeqalignSubjects::Database { title, .. } => Some(title),
        },
        gapped: options.gapped,
        program_type: options.program_type(),
    };
    let mut subject_records: Vec<SubjectRecord<'_>> = Vec::new();
    let mut hsp_records: Vec<HspRecord<'_>> = Vec::new();
    let mut buf: Vec<u8> = Vec::new();
    for batch in batches {
        for qidx in 0..batch.queries.len() {
            let query = &queries[batch.query_ordinal + qidx];
            query_records(
                batch.shown_lists(qidx, options),
                subjects,
                names,
                &mut subject_records,
                &mut hsp_records,
            )?;
            let query_record = QueryRecord {
                id: query.seq_id(),
                searched_length: i32::try_from(query.sequence.len())?,
                offset: i32::try_from(query.placement().offset)?,
            };
            write_query_to(
                format,
                &run,
                options.app_name(),
                &query_record,
                &subject_records,
                &hsp_records,
                &mut buf,
                writer,
                &mut *stderr,
            )?;
        }
    }
    writer.flush()?;
    Ok(())
}

/// The subject and HSP records of one query's hit lists (what `write_query` and the archive
/// write), replacing the contents of `subject_records` and `hsp_records`.
pub(super) fn query_records<'a>(
    lists: &'a [super::results::HspList],
    subjects: &'a [FastaRecord],
    names: &SeqalignSubjects<'a>,
    subject_records: &mut Vec<SubjectRecord<'a>>,
    hsp_records: &mut Vec<HspRecord<'a>>,
) -> Result<()> {
    subject_records.clear();
    hsp_records.clear();
    for list in lists {
        if list.hsps.is_empty() {
            continue;
        }
        let subject_index = subject_records.len() as u32;
        let subject = &subjects[list.oid];
        let parsed = names.parsed_subject(list.oid);
        subject_records.push(SubjectRecord {
            id: names.seq_id(list.oid, subjects),
            searched_length: SubjectPos::try_from(subject.sequence.len())?,
            // `-subject_loc` (a `-db` subject is never cut).
            offset: SubjectPos::try_from(subject.placement().offset)?,
            use_this_seqid: crate::report::db_subject::use_this_seqid(parsed),
        });
        for hsp in &list.hsps {
            // The subject's end is the Seq-align's (the edit script from the starts); the query's
            // is the HSP's own, which `Blast_HSPGetQueryCoverage` reads for `hsp_percent_coverage`
            // (blast_seqalign.cpp:1222-1225): the redo of RPSTBLASTN leaves an HSP whose own end
            // is not the script's, as the tabular `qcovhsp` reads it (`raw.q_end - raw.q_start`).
            let (_, s_end) = hsp.seqalign_ends();
            hsp_records.push(HspRecord {
                subject: subject_index,
                q_offset: hsp.hsp.q_start,
                q_end: hsp.hsp.q_end,
                q_left_out: i32::try_from(hsp.query_left_out)?,
                s_offset: SubjectPos::from(hsp.hsp.s_start),
                s_end: SubjectPos::from(s_end),
                q_frame: hsp.hsp.frame,
                s_frame: 0,
                score: hsp.hsp.score,
                num: hsp.num,
                evalue: hsp.evalue,
                bit_score: hsp.bit_score,
                num_ident: i32::try_from(hsp.identity)?,
                num_positives: i32::try_from(hsp.positive)?,
                comp_adjust: u8::try_from(hsp.composition_method)?,
                ops: &hsp.edit_script,
                std_seg_nullb: None,
            });
        }
    }
    Ok(())
}
