//! BLASTP's Seq-annot of Seq-aligns (outfmt 8, 12): the report records of its final hit lists
//! (`report::record`), one query at a time, written by `report::serial::write_query`.
//!
//! NCBI makes the Seq-aligns of each query from its final hit list
//! (`BlastHitList2SeqAlign_OMF`, see `algorithm::blastn::seqalign`); BLASTP's reports are made
//! from the lists after `hit_list_to_seqalign_order`, which puts them in that order, so the
//! documents walk them as the tabular rows do (`write_blastp_tabular_hit_lists`).
//!
//! What NCBI's `BlastHSP` holds, from LOSAT's `BlastpHsp` (after `shift_hsp_to_records`,
//! which moved the coordinates to the records):
//! - `query.offset/end`: `q_start - 1` and `q_end` less the `-query_loc` start;
//!   `subject.offset/end`: `s_start - 1` and `s_end` less the `-subject_loc` start
//!   (`RemapToQueryLoc` / `s_RemapToSubjectLoc` add them back to the rows);
//! - frames 0 (proteins: strand `unknown`); `gap_info`: `gap_info`;
//! - `score`, `evalue`, `bit_score`, `comp_adjustment_method`: `raw_score`, `e_value`,
//!   `bit_score`, `comp_adjustment_method`; `num` 0 (no linking);
//! - `num_ident`, `num_positives`: the engine's counts (`kappa.rs` `recompute_num_identities`,
//!   NCBI's `Blast_HSPGetNumIdentitiesAndPositives` on the search's letters, where O is read
//!   as X), which `recount_shown_identities` replaces by the display counts for the pairs with O
//!   and the subjects with a gap character; `EngineCounts` keeps the engine's values of those
//!   HSPs.
//! - the query length of the construction: the searched length (`query_lengths`, with
//!   `-query_loc` the interval's), not `BlastpHsp::query_length`, which holds the range as
//!   given.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:518-531

use crate::core::subject_pos::SubjectPos;
use anyhow::Result;

use super::hsp::BlastpHitList;
use crate::blastinput::app::Program;
use crate::blastinput::seq_range::{KeptSearched, Placements};
use crate::report::query_warnings::QueryWarnings;
use crate::report::record::{HspRecord, QueryNames, RunRecord, SubjectNames, SubjectRecord};
use crate::report::serial::{write_hit_list_seqaligns, SerialFormat};

/// Where an HSP lies in the final hit lists: (query, HSP list, HSP).
type HspKey = (u32, u32, u32);

/// The engine's `(num_ident, num_positives)` of the HSPs whose counts the display recount
/// replaced (`recount_shown_identities`), which the Seq-aligns show (outfmt 8, 11, 12) and the
/// outfmt 0 report reads from them (`PairwiseHit::seqalign_num_ident`). The keys are kept sorted.
/// Empty unless a query or subject has pyrrolysine, a subject a stored gap character, the
/// reports show a holder's letters for a subject (line DBID hr-2), or rpsblast counted a masked
/// query's identities for its reports (`take_replaced`). PHI-BLAST's engine counts
/// nothing (`EngineCounts::of_call`).
#[derive(Clone)]
pub(crate) struct EngineCounts {
    /// `None` in most calls: one box, as deltablast holds a result for each query and subject
    /// (`psi_round_tests::a_subject_result_holds_no_more_than_what_is_its_own`).
    recounted: Option<Box<Recounted>>,
    /// Every HSP's engine counts are 0: PHI-BLAST's call (`EngineCounts::of_call`).
    uncounted: bool,
}

/// What the display recount changed (`EngineCounts`).
#[derive(Clone, Default)]
struct Recounted {
    saved: Vec<(HspKey, (usize, usize))>,
    /// The pairs of a query of the call and a subject (`BlastpHsp::q_idx` and `s_idx` at the
    /// recount), ascending, whose HSPs' identities changed when they were counted again on another
    /// record's letters (`note_other`). Empty where the reports show no holder and no found query.
    others: Vec<(u32, u32)>,
}

impl EngineCounts {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:739-818
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:76-95
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:141-145
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1492-1496
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/psiblast_args.cpp:123-131
    /// The engine counts of a call, PHI-BLAST's (`phi`) or another's, which every reader of the
    /// call's counts reads: the rows and tables of its lists and of PHI-BLAST's occurrence lists,
    /// the Seq-aligns, the read orders and the checks of the queries found by a subject's id
    /// (`report_prep::GeneratedIdCheck`). Another call's are the HSPs' own counts, but those that
    /// a recount replaced (`keep`). PHI-BLAST's are 0 for every HSP: its traceback
    /// (`s_PHITracebackFromHSPList`) counts no identities (`Blast_HSPUpdateWithTraceback` sets the
    /// score and the ends only), so `num_ident` stays the 0 of `Blast_HSPNew`'s `calloc`; the
    /// Seq-align writes it as it is (the program is `eBlastTypePhiBlastp`, also for psiblast
    /// `-phi_pattern`, so the psiblast `0` to `-1` does not apply). The reports read 0
    /// where NCBI does (a table of `nident` alone opens no alignment for it, so a query found by a
    /// subject's id is not read; the sorts by identity read none, `hit_sort`). A table's row shows
    /// the count of its letters instead (`TabularSpec::shows_counts`), and the 0 only where that
    /// count is another record's (`shows_other`, `TabularSpec::keeps_engine_count`).
    pub(crate) fn of_call(phi: bool) -> Self {
        Self {
            recounted: None,
            uncounted: phi,
        }
    }

    /// Keeps `counts`, the engine's counts of the HSP at `key`, before they are replaced, unless
    /// they are kept already (a second recount, of a holder's letters, after the first: line DBID
    /// hr-2), in key order; none where the engine counted nothing (`EngineCounts::of_call`).
    pub(crate) fn keep(&mut self, key: HspKey, counts: (usize, usize)) {
        if self.uncounted {
            return;
        }
        let saved = &mut self.recounted.get_or_insert_default().saved;
        if let Err(index) = saved.binary_search_by(|(saved, _)| saved.cmp(&key)) {
            saved.insert(index, (key, counts));
        }
    }

    /// Keeps the engine's counts of the HSPs of `hit_lists` whose identities an RPS search replaced
    /// (`BlastpHsp::replace_num_ident`).
    pub(crate) fn take_replaced(&mut self, hit_lists: &mut [Option<BlastpHitList>]) {
        for (q_idx, hit_list) in hit_lists.iter_mut().enumerate() {
            let Some(hit_list) = hit_list else {
                continue;
            };
            let lists = hit_list.hsplist_array.iter_mut();
            for (list_index, hsp_list) in lists.take(hit_list.hsplist_count).enumerate() {
                for (hsp_index, hsp) in hsp_list.hsps.iter_mut().enumerate() {
                    if let Some(num_ident) = hsp.take_replaced_num_ident() {
                        self.keep(
                            (q_idx as u32, list_index as u32, hsp_index as u32),
                            (num_ident, hsp.num_positives),
                        );
                    }
                }
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908
    /// Notes that the count of identities of the call's query `q_idx` and the subject `s_idx` is one
    /// of another record's letters and not the hit's own (`recount_shown_identities` with a holder's
    /// or a found query's letters, in every call, PHI-BLAST's too).
    pub(crate) fn note_other(&mut self, q_idx: u32, s_idx: u32) {
        let others = &mut self.recounted.get_or_insert_default().others;
        if let Err(index) = others.binary_search(&(q_idx, s_idx)) {
            others.insert(index, (q_idx, s_idx));
        }
    }

    /// Whether the identities that the reports show for the call's query `q_idx` and the subject
    /// `s_idx` are another record's (`note_other`): `TabularSpec::keeps_engine_count`.
    pub(crate) fn shows_other(&self, q_idx: u32, s_idx: u32) -> bool {
        self.recounted
            .as_ref()
            .is_some_and(|counts| counts.others.binary_search(&(q_idx, s_idx)).is_ok())
    }

    /// The engine's counts of the HSP at `key`, if the recount replaced them or the engine counted
    /// none (`EngineCounts::of_call`).
    fn get(&self, key: HspKey) -> Option<(usize, usize)> {
        if self.uncounted {
            return Some((0, 0));
        }
        let saved = &self.recounted.as_ref()?.saved;
        saved
            .binary_search_by(|(saved, _)| saved.cmp(&key))
            .ok()
            .map(|index| saved[index].1)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1199-1203
    /// The Seq-align's `num_ident` of the HSP at `key` whose identities are now `shown`: the
    /// engine's, if the recount replaced them (as `query_records` writes it).
    pub(crate) fn num_ident(&self, key: HspKey, shown: usize) -> usize {
        self.get(key).map_or(shown, |(num_ident, _)| num_ident)
    }
}

/// Writes the documents of every query of `hit_lists` (indexed by query) to `writer`, each
/// query's warnings before it (`write_hit_list_seqaligns`). `program_type` is the app's
/// (`BlastpApp::program_type`: psiblast's, rpsblast's; `None` for BLASTP's) and `app` its name in
/// the posts (`BlastpApp::post_name`: `[rpsblast]`). `gapped` is `!args.ungapped`: an ungapped
/// search's HSPs are Dense-diag Seq-aligns (`report::serial::seqalign`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_blastp_seqalign(
    format: SerialFormat,
    program_type: Option<crate::report::record::ProgramType>,
    app: &str,
    gapped: bool,
    hit_lists: &[Option<BlastpHitList>],
    queries: &QueryNames<'_>,
    subjects: SubjectNames<'_>,
    (subject_placements, subject_kept): (&Placements, &KeptSearched),
    engine_counts: &EngineCounts,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    warnings: &mut QueryWarnings<'_>,
) -> Result<()> {
    let run = RunRecord {
        program: Program::Blastp,
        db_title: subjects.db_title(),
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1397-1440
        // (`BLASTUngappedHspListToSeqAlign`, cited at `report::serial::seqalign`): an ungapped
        // search's HSPs are Dense-diags (no gap information: `ops` is empty, the strands are
        // unknown as in the Dense-seg of a gapped one).
        gapped,
        program_type,
    };
    write_hit_list_seqaligns(
        format,
        &run,
        app,
        hit_lists,
        queries,
        writer,
        warnings,
        |q_idx, hit_list, subject_records, hsp_records| {
            query_records(
                hit_list,
                q_idx,
                &subjects,
                (subject_placements, subject_kept),
                engine_counts,
                queries.placements.offset(q_idx) as i32,
                subject_records,
                hsp_records,
            );
        },
    )
}

/// The subject and HSP records of query `q_idx`'s hit list (what `write_query` and the archive
/// write), replacing the contents of `subject_records` and `hsp_records`. `q_shift` is the start
/// of the query's interval in its record (the HSPs' coordinates are the record's, less the shift);
/// a subject's, the start of its interval, except for a pair that `-subject_loc`'s remap keeps at
/// the searched coordinates (`Placements::remap_offset`, line WUX item D-59-3).
#[allow(clippy::too_many_arguments)]
pub(crate) fn query_records<'a>(
    hit_list: &'a BlastpHitList,
    q_idx: usize,
    subjects: &SubjectNames<'a>,
    (subject_placements, subject_kept): (&Placements, &KeptSearched),
    engine_counts: &EngineCounts,
    q_shift: i32,
    subject_records: &mut Vec<SubjectRecord<'a>>,
    hsp_records: &mut Vec<HspRecord<'a>>,
) {
    subject_records.clear();
    hsp_records.clear();
    for (list_index, hsp_list) in hit_list
        .hsplist_array
        .iter()
        .take(hit_list.hsplist_count)
        .enumerate()
    {
        if hsp_list.hsps.is_empty() {
            continue;
        }
        let s_idx = hsp_list.hsps[0].s_idx as usize;
        let subject = subject_records.len() as u32;
        // A protein subject row (strand unknown) does not read its length.
        let s_shift = subject_placements.remap_offset(subject_kept, q_idx, s_idx);
        subject_records.push(subjects.record(s_idx, s_shift, 0));
        let s_shift = s_shift as i32;
        for (hsp_index, hsp) in hsp_list.hsps.iter().enumerate() {
            debug_assert_eq!(hsp.s_idx as usize, s_idx, "one subject per HSP list");
            let (num_ident, num_positives) = engine_counts
                .get((q_idx as u32, list_index as u32, hsp_index as u32))
                .unwrap_or((hsp.num_ident, hsp.num_positives));
            hsp_records.push(HspRecord {
                subject,
                q_offset: hsp.q_start as i32 - 1 - q_shift,
                q_end: hsp.q_end as i32 - q_shift,
                q_left_out: 0,
                s_offset: SubjectPos::from(hsp.s_start as i32 - 1 - s_shift),
                s_end: SubjectPos::from(hsp.s_end as i32 - s_shift),
                q_frame: 0,
                s_frame: 0,
                score: hsp.raw_score,
                num: 0,
                evalue: hsp.e_value,
                bit_score: hsp.bit_score,
                num_ident: num_ident as i32,
                num_positives: num_positives as i32,
                comp_adjust: hsp.comp_adjustment_method,
                ops: hsp.gap_info.as_deref().unwrap_or(&[]),
                std_seg_nullb: None,
            });
        }
    }
}
