//! The RPS-BLAST traceback without composition-based statistics (`s_RPSComputeTraceback` with
//! `compositionBasedStats` 0): for each preliminary list of a query, the profile's rows rescaled
//! to the query's composition (`RPSRescalePssm`), the profile's K, `Blast_TracebackFromHSPList`
//! with the profile as the query and the user query as the subject (no containment test before
//! each alignment), then `s_HSPListPostTracebackUpdate`: the roles swapped back, the e-values at
//! the database's scale, the scores divided back and the bit scores.

use crate::utils::glibc_fma_libm::GlibcLibm;
use anyhow::Result;

use super::engine::{MovedSetUp, RpsQuery};
use super::profile::{ProfileRead, RowAfter};
use super::redo::RpsQueryStats;
use super::rescale::{residue_probabilities, rps_rescale_pssm};
use super::score_check::ScoreCheck;
use super::shares::{ProfileShares, RpsProfileScratch};
use super::volumes::ProfileLetters;
use super::RPS_K_MULT;
use crate::algorithm::blastp::hsp::{BlastpHitList, BlastpHsp, BlastpHspList};
use crate::algorithm::blastp::x_prelim_compact::XPrelimHsp;
use crate::algorithm::pssm_search::evalue::EvalueStats;
use crate::algorithm::pssm_search::redo1::{FrameSubject, ProteinSubject};
use crate::algorithm::pssm_search::traceback0::{trace_hsps, TraceHsps, TraceSubject};
use crate::common::GapEditOp;
use crate::stats::BlastGumbelBlk;
use crate::stats::KarlinParams;

/// What the traceback of every query of a volume reads besides the query.
pub(crate) struct RpsTraceback<'a> {
    /// The concatenated rows and the profiles' offsets.
    pub(crate) rows: &'a [[i32; 28]],
    pub(crate) offsets: &'a [i32],
    /// NCBI's row after the rows (`RpsVolumeFiles::row_after_rows`), the last entry of its row
    /// pointers, which only the traceback without the redo reads (`TracebackProfile::rows`,
    /// `mapped_rows`): read from the `.rps` file where `redo` is `None`, else `None`.
    pub(crate) row_after_rows: Option<RowAfter>,
    /// The `.psq` letters of the profiles, read when a list first needs them
    /// (`ProfileLetters`; `TracebackProfile` reads them).
    pub(crate) letters: &'a ProfileLetters<'a>,
    /// The database's alphabet (26 or 28 columns).
    pub(crate) alphabet: usize,
    /// The `.aux` scale (`score_params->scale_factor`).
    pub(crate) scale: f64,
    /// The `.aux` K of each profile.
    pub(crate) karlin_k: &'a [f64],
    /// The gap costs at the scale.
    pub(crate) gap_open: i32,
    pub(crate) gap_extend: i32,
    /// The final X-drop at the scale of a batch whose set-up reads the table's Lambda.
    pub(crate) x_drop_final: i32,
    /// The set-ups of the batches that read a moved one (`RpsRun::traceback_set_ups`).
    pub(crate) set_ups: Vec<MovedSetUp>,
    /// The `.aux` matrix (`RpsRun::matrix`).
    pub(crate) matrix: crate::config::ScoringMatrix,
    /// `kbp_gap_std` (the table's values of the `.aux` matrix and gap costs), whose K each list
    /// replaces.
    pub(crate) gapped: KarlinParams,
    /// `hit_options->expect_value`.
    pub(crate) expect_value: f64,
    /// `hit_options->hitlist_size`.
    pub(crate) hitlist_size: usize,
    /// The composition-based redo (modes 1 to 3), else the rescaled PSSM's traceback.
    pub(crate) redo: Option<super::redo::RpsRedoParams<'a>>,
    /// The gapped Lambda after an e-value at the scale (`RpsRun::lambda_after`), which the bit
    /// scores of the traceback without the redo read.
    pub(crate) lambda_after: f64,
    /// The gapped Lambda when the traceback starts, which the redo reads: with the Gumbel block
    /// the preliminary e-values have moved it (`RpsRun::lambda_after`), without it (`-searchsp`,
    /// `OLD_FSC`) that stage has none.
    pub(crate) start_lambda: f64,
    /// The program of LOSAT's refusals (`RPSBLAST`, `RPSTBLASTN`).
    pub(crate) program: &'static str,
}

/// The memory of one worker's traceback, but the profiles' (`RpsProfileScratch`).
#[derive(Default)]
pub(crate) struct RpsTraceScratch {
    /// The array that the next query's hit list is built on (`BlastpHitList::on_array`): the
    /// array of the worker's last hit list, emptied (`keep_exact`), whose reservations (NCBI's
    /// pointer array, 100 lists and doubling up to the hit list size) the next list then makes
    /// in memory already allocated. A trace that fails drops its list and the array with it;
    /// the next list reserves anew.
    pub(super) lists: Vec<BlastpHspList>,
}

impl RpsTraceScratch {
    /// The hit list of a query from its lists `traced` in the stream's order, sorted by E-value, or
    /// `None` without a list.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1272-1306
    pub(super) fn hit_list(
        &mut self,
        hitlist_size: usize,
        traced: impl Iterator<Item = BlastpHspList>,
    ) -> Option<BlastpHitList> {
        let mut traced = traced.peekable();
        traced.peek()?;
        let mut hit_list = BlastpHitList::on_array(hitlist_size, std::mem::take(&mut self.lists));
        for list in traced {
            hit_list.update(list);
        }
        hit_list.sort_by_evalue();
        Some(hit_list)
    }

    /// A traced query's hit list in its final form (`finish_volume_list`,
    /// `hit_list_to_seqalign_scores`) leaves with an array of exactly its `hsplist_count` lists
    /// (one allocation of the size), and the array it was built on (`lists`) comes back here
    /// emptied for the worker's next query. The final lists of all queries live until the
    /// report; the working array, with the reservations of the list's growth, stays the
    /// worker's. The lists past `hsplist_count` (none in practice) are dropped, as the cut to the
    /// count after the volume dropped them before. Lists, order and counts are unchanged; only the
    /// capacity changes, which no reader reads.
    // No NCBI counterpart: memory only. NCBI keeps the hit list's `hsplist_array` of pointers as
    // it grew; LOSAT's lists are held by value, so their array is cut to the count here.
    pub(super) fn keep_exact(&mut self, hit_list: &mut BlastpHitList) {
        let mut kept = std::mem::take(&mut hit_list.hsplist_array);
        kept.truncate(hit_list.hsplist_count);
        // One allocation of the size, and one move of the lists (`append` copies them as a
        // block and leaves `kept` empty with its memory).
        let mut exact = Vec::with_capacity(kept.len());
        exact.append(&mut kept);
        hit_list.hsplist_array = exact;
        self.lists = kept;
    }
}

/// The final hit list of a query and the profile of the last list, in the stream's order
/// (`stream_lists`), that wrote its K (without composition-based statistics, the highest profile
/// whose rescaled PSSM exists): the K the query's batch may print (`batch_gapped_k`).
pub(crate) struct RpsTraced {
    pub(crate) hit_list: Option<BlastpHitList>,
    pub(crate) k_mark: Option<u32>,
}

/// What the traceback of each list of a query without the redo reads (`RpsTraceback::trace_list`).
struct TracedQuery<'a> {
    query: &'a RpsQuery<'a>,
    q_idx: u32,
    gumbel: Option<&'a BlastGumbelBlk>,
    /// A protein query's letters.
    letters: &'a [u8],
    /// The letters of the contexts (`frame_letters`).
    frames: &'a [&'a [u8]],
    probabilities: &'a [f64; crate::core::blast_util::BLASTAA_SIZE],
}

/// The traceback of a list without the redo: whether the list wrote its K (its rescaled PSSM
/// exists; a translated query's never does), and the list, if an HSP is left.
struct TracedList {
    wrote_k: bool,
    list: Option<BlastpHspList>,
}

/// The letters of a query's contexts without their sentinels, in the context order (NCBI's
/// `translation_buffer + frame_offsets[context] + 1`; a protein query's one context).
fn frame_letters<'q>(query: &'q RpsQuery<'_>) -> Vec<&'q [u8]> {
    query
        .frames
        .iter()
        .map(|frame| &frame.aa_seq[1.min(frame.aa_seq.len())..frame.aa_seq.len().max(1) - 1])
        .collect()
}

/// A translated query's translation buffer as the redo reads it (NCBI's `one_query->sequence`,
/// `RpsQuery::translation_length` bytes): the frames' letters in the context order, each frame
/// with letters followed by its sentinel but the last context (an empty frame takes no byte).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:378-381
/// (`query_offset` is the first context's, blast_setup_cxx.cpp:72-77 the layout, cited at
/// `RpsQuery::translation_length`.)
fn translation_buffer(query: &RpsQuery<'_>) -> Vec<u8> {
    let (last, earlier) = query.frames.split_last().expect("a query has a context");
    let mut buffer = Vec::with_capacity(query.translation_length());
    for frame in earlier {
        let length = frame.length();
        if length > 0 {
            buffer.extend_from_slice(&frame.aa_seq[1..length + 2]);
        }
    }
    buffer.extend_from_slice(&last.aa_seq[1.min(last.aa_seq.len())..last.aa_seq.len().max(1) - 1]);
    debug_assert_eq!(buffer.len(), query.translation_length());
    buffer
}

/// `s_BlastHSPListRPSUpdate`'s part before the sort: the query and the subject of each HSP
/// switched back (the HSPs are in the profile's and the user query's local coordinates; the
/// frames too: a translated query's frame becomes the HSP's query frame), the insertions and
/// deletions of its edit script switched, and the user query's fields (`query_length` of the
/// HSP's query frame: the length of the user query or of its frame).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:165-184
/// (The sort is the caller's.)
pub(super) fn swap_roles(hsp_list: &mut BlastpHspList, query_length: impl Fn(i32) -> usize) {
    for hsp in &mut hsp_list.hsps {
        std::mem::swap(&mut hsp.q_start, &mut hsp.s_start);
        std::mem::swap(&mut hsp.q_end, &mut hsp.s_end);
        std::mem::swap(&mut hsp.gapped_q_start, &mut hsp.gapped_s_start);
        std::mem::swap(&mut hsp.query_frame, &mut hsp.subject_frame);
        if let Some(ops) = hsp.gap_info.as_mut() {
            for op in ops.iter_mut() {
                *op = match *op {
                    GapEditOp::Ins(n) => GapEditOp::Del(n),
                    GapEditOp::Del(n) => GapEditOp::Ins(n),
                    sub => sub,
                };
            }
        }
        hsp.query_length = query_length(hsp.query_frame);
        hsp.query_context = hsp_list.query_index as i32;
        hsp.q_idx = hsp_list.query_index;
        hsp.s_idx = hsp_list.oid;
    }
}

/// The identities of a volume's final HSPs of one query as NCBI's formatter counts them: the
/// columns where the query's letters as read (`query_letters`, without the SEG and lower-case
/// masks and without the X of `Blast_MaskUnsupportedAA`) equal the profile's `.psq` letters
/// (`letters` of each OID: `ProfileLetters::of`).
/// The traceback counts on the searched letters (`num_ident` of `final_hsp` and of the redo, as
/// NCBI's core does), which differ where the query is masked; NCBI's reports do not read that
/// count but the aligned sequences of their scope (the outfmt 0 `Identities`, the tabular
/// `nident`, `pident` and `mismatch`), so the HSPs of a run whose writer prints the HSP's count
/// (outfmt 0, the default outfmt 6 and 7) take these; a tabular report with a field list counts on
/// its rows and keeps the traceback's count, by which NCBI reads the subject for `nident` alone
/// (`blastp::tabular::needs_rows`, `rps_hooks::rps_search`). The traceback's count stays with the
/// HSP for its Seq-align's `num_ident` (`BlastpHsp::replace_num_ident`). The roles are
/// swapped already (`swap_roles`: query offsets on the user query, subject offsets on the profile).
/// An HSP that the engine handed back uncounted (`BlastpHsp::engine_uncounted`: a list that the
/// redo hands back raw) keeps its counts of 0: the reports' recount counts its identities and
/// positives on the letters and its Seq-align keeps 0
/// (`blastp::blast_engine::recount_shown_identities`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:973-1007
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2120-2140
pub(super) fn formatter_identities<'l>(
    hit_list: &mut BlastpHitList,
    query: &RpsQuery<'_>,
    letters: impl Fn(u32) -> Result<&'l [u8]>,
) -> Result<()> {
    for hsp_list in hit_list
        .hsplist_array
        .iter_mut()
        .take(hit_list.hsplist_count)
    {
        let profile = letters(hsp_list.oid)?;
        for hsp in &mut hsp_list.hsps {
            let Some(ops) = hsp.gap_info.as_ref() else {
                continue;
            };
            if hsp.engine_uncounted {
                continue;
            }
            // The letters as read of the HSP's query context (its frame).
            let Some(nomask) = query.context(hsp.query_frame).aa_seq_nomask else {
                continue;
            };
            let query_letters = &nomask[1..nomask.len() - 1];
            let (mut q, mut s) = (hsp.q_start - 1, hsp.s_start - 1);
            let mut num_ident = 0usize;
            for op in ops {
                match *op {
                    GapEditOp::Sub(n) => {
                        let n = n as usize;
                        num_ident += query_letters[q..q + n]
                            .iter()
                            .zip(&profile[s..s + n])
                            .filter(|(a, b)| a == b)
                            .count();
                        q += n;
                        s += n;
                    }
                    GapEditOp::Del(n) => s += n as usize,
                    GapEditOp::Ins(n) => q += n as usize,
                }
            }
            hsp.mismatch += hsp.num_ident as i64 - num_ident as i64;
            if hsp.num_ident != num_ident {
                hsp.replace_num_ident(num_ident);
            }
            hsp.identity = if hsp.length > 0 {
                (num_ident as f64 * 100.0) / (hsp.length as f64)
            } else {
                0.0
            };
        }
    }
    Ok(())
}

/// A query's preliminary lists in the order the traceback reads them from NCBI's HSP stream:
/// sorted by E-value (`BlastpHitList::sort_by_evalue`, the lists without HSPs dropped) where the
/// stream sorts by score (`by_score`: a protein query with composition-based statistics, so
/// rpsblast's redo), else by ordinal id, up (the stream of the batch's queries sorts them down
/// and reads from the end; a query has one list per profile).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:676-686
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:196-203
fn stream_lists(
    mut prelim: BlastpHitList<XPrelimHsp>,
    by_score: bool,
) -> Vec<BlastpHspList<XPrelimHsp>> {
    if by_score {
        prelim.sort_by_evalue();
    }
    let count = prelim.hsplist_count;
    let mut lists: Vec<BlastpHspList<XPrelimHsp>> =
        prelim.hsplist_array.into_iter().take(count).collect();
    if !by_score {
        lists.sort_by_key(|list| list.oid);
    }
    lists
}

impl RpsTraceback<'_> {
    /// NCBI's row after the rows, for the traceback without the redo.
    fn row_after(&self) -> &RowAfter {
        self.row_after_rows
            .as_ref()
            .expect("read where the volume's traceback has no redo")
    }

    /// The final X-drop at the scale of the batch of the query `q_idx`.
    pub(super) fn x_drop_final_of(&self, q_idx: u32) -> i32 {
        MovedSetUp::of(&self.set_ups, q_idx as usize)
            .map_or(self.x_drop_final, |set_up| set_up.x_drop_final)
    }

    /// The traceback of the query of letters `query` (without sentinels) and index `q_idx` from
    /// its preliminary hit list.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1191-1236
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1272-1306
    /// The lists are read in the stream's order (`stream_lists`); a list's traceback reads
    /// nothing another writes, and the hit list's order is total, so the read order changes only
    /// the K that the last list leaves (`RpsTraced::k_mark`) and which error ends the query: the
    /// first in that order. The threads of `shares` take lists.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn trace_query(
        &self,
        prelim: BlastpHitList<XPrelimHsp>,
        query: &RpsQuery<'_>,
        q_idx: u32,
        gumbel: Option<&BlastGumbelBlk>,
        shares: ProfileShares<'_>,
        scratch: &mut RpsTraceScratch,
    ) -> Result<RpsTraced> {
        let first = &query.frames[0];
        // A translated query's contexts are its frames; a protein query has one, frame 0.
        let translated = first.frame != 0;
        // A protein query's letters (a frame of a translated query may have none).
        let letters: &[u8] = if first.aa_seq.len() >= 2 {
            &first.aa_seq[1..first.aa_seq.len() - 1]
        } else {
            &[]
        };
        // NCBI's stream sorts by score a protein query's lists with composition-based statistics
        // (the redo); it reads every other query's by ordinal id.
        let lists = stream_lists(prelim, self.redo.is_some() && !translated);
        if let Some(redo) = self.redo.as_ref() {
            // Without the Gumbel block the redo reads context 0's search space (the redo's copy
            // of the query information keeps it, blast_traceback.c:1238-1245).
            let moved = MovedSetUp::of(&self.set_ups, q_idx as usize);
            let statistics = RpsQueryStats {
                batch_kbp: &query.batch_kbp,
                stats: match moved.and_then(|set_up| set_up.lengths) {
                    // (With the Gumbel block only the Smith-Waterman redo reads the space.)
                    Some(moved) if (moved.query, moved.context) == (q_idx as usize, 0) => {
                        EvalueStats::new(gumbel, moved.lengths.eff_searchsp)
                    }
                    _ => first.stats(gumbel),
                },
                context_0_valid: first.valid,
            };
            return if translated {
                let frames = frame_letters(query);
                let buffer = translation_buffer(query);
                self.trace_query_redo(
                    redo,
                    &lists,
                    &buffer,
                    FrameSubject {
                        frames: &frames,
                        segs: query.segs,
                    },
                    q_idx,
                    statistics,
                    shares,
                    scratch,
                )
            } else {
                self.trace_query_redo(
                    redo,
                    &lists,
                    letters,
                    ProteinSubject,
                    q_idx,
                    statistics,
                    shares,
                    scratch,
                )
            };
        }
        let traced_query = TracedQuery {
            query,
            q_idx,
            gumbel,
            letters,
            frames: &frame_letters(query),
            probabilities: &residue_probabilities(letters),
        };
        let traced = shares.each(lists.len(), |scratch, index| {
            #[cfg(test)]
            shares.pool.stop().note("rps traceback");
            self.trace_list(&traced_query, &lists[index], scratch)
        })?;
        // The last list that wrote its K.
        let k_mark = (lists.iter().zip(&traced).rev())
            .find(|(_, traced)| traced.wrote_k)
            .map(|(list, _)| list.oid);
        let traced = traced.into_iter().filter_map(|traced| traced.list);
        Ok(RpsTraced {
            hit_list: scratch.hit_list(self.hitlist_size, traced),
            k_mark,
        })
    }

    /// The traceback of one preliminary list without the redo (`trace_query`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1184-1275
    #[inline(never)]
    fn trace_list(
        &self,
        traced_query: &TracedQuery<'_>,
        list: &BlastpHspList<XPrelimHsp>,
        scratch: &mut RpsProfileScratch,
    ) -> Result<TracedList> {
        let &TracedQuery {
            query,
            q_idx,
            gumbel,
            letters,
            frames,
            probabilities,
        } = traced_query;
        let translated = query.frames[0].frame != 0;
        let x_drop_final = self.x_drop_final_of(q_idx);
        let oid = list.oid as usize;
        // The profile as NCBI's traceback reads it: `L_pin` (its `.pin` length) its length,
        // its `.psq` letters, its rows from its offset (`TracebackProfile`).
        let profile = self.letters.profile(list.oid, self.offsets, self.program)?;
        if let Some(rows) = profile.rows_past_own(self.rows, self.row_after()) {
            ScoreCheck {
                checked: None,
                alphabet: self.alphabet,
                program: self.program,
            }
            .rows(oid, &rows)?;
        }
        let length = profile.length();
        let consensus = profile.letters();
        let hsps = list.hsps.iter().map(|hsp| hsp.hsp);
        let (hsps, karlin, stat_length) = if translated {
            // The profile's rows at the database's scale, without the rescale and the K of
            // composition-based statistics 0 (blast_traceback.c:1184-1198); each HSP aligns
            // on its frame after the containment test (blast_traceback.c:402-417).
            let rows = profile.mapped_rows(self.rows, self.row_after());
            let reads = profile.trace_reads(ProfileRead::StartInMapping);
            let (hsps, stat_length) = trace_hsps(
                &TraceHsps {
                    rows: &rows,
                    query_nomask: consensus,
                    query_length: length,
                    tree_query_bound: length as i32 + 1,
                    subject: TraceSubject::Frames {
                        frames,
                        // NCBI reference (598d8ae6):
                        // c++/src/algo/blast/core/blast_traceback.c:371-373 (the subject's
                        // length is 0 for a translated subject: `subject_blk->length`, the
                        // frames with their sentinels, over `CODON_LENGTH`)
                        tree_bound: (query.translation_length() / 3) as i32 + 1,
                    },
                    gap_open: self.gap_open,
                    gap_extend: self.gap_extend,
                    x_drop_final,
                    contained_before: true,
                    matrix: self.matrix,
                    reads: Some(&reads),
                },
                hsps,
                &mut scratch.gap,
            );
            profile.check()?;
            (hsps, self.gapped, stat_length)
        } else {
            let profile_rows = profile.rows(self.rows, self.row_after(), self.alphabet)?;
            if !rps_rescale_pssm(
                (
                    crate::stats::lookup_protein_params_ungapped(self.matrix).lambda,
                    self.scale,
                ),
                probabilities,
                &profile_rows,
                self.alphabet,
                &mut scratch.pssm.rows,
            )? {
                return Ok(TracedList {
                    wrote_k: false,
                    list: None,
                });
            }
            // `trace_reads` refuses a start at or past the `L_pin` rows before the alignment
            // reads them (read D), so the alignment reads the rescaled matrix as it is.
            let reads = profile.trace_reads(ProfileRead::Start);
            let (hsps, _) = trace_hsps(
                &TraceHsps {
                    rows: &scratch.pssm,
                    query_nomask: consensus,
                    query_length: length,
                    tree_query_bound: length as i32 + 1,
                    subject: TraceSubject::One(letters),
                    gap_open: self.gap_open,
                    gap_extend: self.gap_extend,
                    x_drop_final,
                    contained_before: false,
                    matrix: self.matrix,
                    reads: Some(&reads),
                },
                hsps,
                &mut scratch.gap,
            );
            profile.check()?;
            let karlin = KarlinParams {
                k: RPS_K_MULT * self.karlin_k[oid],
                ..self.gapped
            };
            (hsps, karlin, length)
        };
        let mut hsp_list = BlastpHspList {
            oid: list.oid,
            query_index: q_idx,
            hsps,
            best_evalue: f64::MAX,
        };
        self.post_update(&mut hsp_list, &karlin, query, gumbel, length, stat_length);
        Ok(TracedList {
            wrote_k: !translated,
            list: (!hsp_list.hsps.is_empty()).then_some(hsp_list),
        })
    }

    /// `s_HSPListPostTracebackUpdate` of one list: the roles switched back, then each HSP's
    /// e-value (`m` the user query's length, `n` the profile's; for a translated query `m` the
    /// length of the frame of the list's last HSP aligned, the traceback's `stat_length`, and `n`
    /// the length of the HSP's frame, whose search space it reads without the Gumbel block), the
    /// reap by `-evalue`, the scores rescaled and the bit scores.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1876-1883 (cited at
    /// `EvalueStats::e_value`: `isRPS` for both RPS programs, `subject_length` the traceback's
    /// `stat_length`, `query_info` the user query's, whose contexts are a translated query's
    /// frames)
    fn post_update(
        &self,
        hsp_list: &mut BlastpHspList,
        karlin: &KarlinParams,
        query: &RpsQuery<'_>,
        gumbel: Option<&BlastGumbelBlk>,
        profile_length: usize,
        stat_length: usize,
    ) {
        let translated = query.frames[0].frame != 0;
        swap_roles(hsp_list, |frame| query.context(frame).length());
        sort_by_score(&mut hsp_list.hsps);
        let scaled = KarlinParams {
            lambda: karlin.lambda / self.scale,
            ..*karlin
        };
        for hsp in &mut hsp_list.hsps {
            let context = query.context(hsp.query_frame);
            let (m, n) = evalue_lengths(
                translated,
                hsp.query_frame,
                context.length(),
                profile_length,
                stat_length,
            );
            hsp.e_value = context
                .stats(gumbel)
                .e_value(hsp.raw_score, &scaled, m as i32, n as i32);
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1976-2003
        // NCBI drops an HSP whose e-value is above `-evalue`: a NaN e-value stays, and an
        // `-evalue` of NaN (NCBI's option check lets it pass) keeps every HSP.
        hsp_list
            .hsps
            .retain(|hsp| crate::common::evalue_not_above(hsp.e_value, self.expect_value));
        for hsp in &mut hsp_list.hsps {
            hsp.raw_score = ((f64::from(hsp.raw_score) + 0.5 * self.scale) / self.scale) as i32;
        }
        sort_by_score(&mut hsp_list.hsps);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1926-1928
        // The bit scores read Lambda as the e-values left it.
        let lambda = self.lambda_after;
        let log_k = karlin.k.glibc_ln();
        for hsp in &mut hsp_list.hsps {
            hsp.bit_score = (f64::from(hsp.raw_score) * lambda - log_k) / std::f64::consts::LN_2;
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1922
        hsp_list.best_evalue =
            crate::common::best_evalue(hsp_list.hsps.iter().map(|hsp| hsp.e_value));
    }
}

/// The lengths `m` and `n` of an HSP's e-value in a list's traceback (`Blast_HSPListGetEvalues`
/// with `isRPS`: `m` the traceback's `stat_length`, `n` the length of the HSP's context of the
/// user query; cited at `EvalueStats::e_value`): a protein query's length and the profile's;
/// for a translated query the frame length of the list's last HSP aligned past the containment
/// test and the HSP's frame length, but the profile's length for frame +1 (DECISIONS 46):
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:346-354
/// The copy shares the user query's contexts (`BlastMemDup` copies the structure
/// only), so context 0 holds the profile's length in the e-values of the list:
/// an HSP of frame +1 reads the profile's length, the other frames their own.
fn evalue_lengths(
    translated: bool,
    frame: i32,
    frame_length: usize,
    profile_length: usize,
    stat_length: usize,
) -> (usize, usize) {
    if !translated {
        (frame_length, profile_length)
    } else if crate::core::blast_util::frame_to_context(frame) == 0 {
        (stat_length, profile_length)
    } else {
        (stat_length, frame_length)
    }
}

/// `Blast_HSPListSortByScore` on final HSPs: sorted with `ScoreCompareHSPs` (score down, subject
/// offset up, subject end down, query offset up, query end down) when not sorted already, stable
/// as glibc's qsort.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1347-1354
pub(super) fn sort_by_score(hsps: &mut [BlastpHsp]) {
    let compare = |a: &BlastpHsp, b: &BlastpHsp| {
        b.raw_score
            .cmp(&a.raw_score)
            .then_with(|| a.s_start.cmp(&b.s_start))
            .then_with(|| b.s_end.cmp(&a.s_end))
            .then_with(|| a.q_start.cmp(&b.q_start))
            .then_with(|| b.q_end.cmp(&a.q_end))
    };
    if hsps
        .windows(2)
        .any(|pair| compare(&pair[0], &pair[1]) == std::cmp::Ordering::Greater)
    {
        hsps.sort_by(compare);
    }
}

/// `s_FilterBlastResults` for RPS-BLAST: `-max_hsps` (the first HSPs of each list) and
/// `-qcov_hsp_perc`, whose query length is that of the context of the HSP, 0 for every RPS-BLAST
/// HSP: the length of the first query of the batch (`first_query_length`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:845-866
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2026-2044
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1034-1051
pub(crate) fn filter_results(
    hit_list: &mut BlastpHitList,
    max_hsps: usize,
    query_cov_hsp_perc: f64,
    first_query_length: impl Fn(i32) -> usize,
) {
    if max_hsps == 0 && query_cov_hsp_perc <= 0.0 {
        return;
    }
    for hsp_list in hit_list
        .hsplist_array
        .iter_mut()
        .take(hit_list.hsplist_count)
    {
        if max_hsps > 0 && hsp_list.hsps.len() > max_hsps {
            hsp_list.hsps.truncate(max_hsps);
        }
        if query_cov_hsp_perc > 0.0 {
            let count = hsp_list.hsps.len();
            hsp_list.hsps.retain(|hsp| {
                let first_query_length = first_query_length(hsp.query_frame);
                let mut pct = 0.0;
                if first_query_length > 0 {
                    pct = 100.0 * (hsp.q_end + 1 - hsp.q_start) as f64 / first_query_length as f64;
                    if pct < 99.0 {
                        pct += 0.5;
                    }
                }
                pct >= query_cov_hsp_perc
            });
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2042-2044
            if hsp_list.hsps.len() != count {
                hsp_list.best_evalue =
                    crate::common::best_evalue(hsp_list.hsps.iter().map(|hsp| hsp.e_value));
            }
        }
    }
    if query_cov_hsp_perc > 0.0 {
        hit_list.purge_empty_hsp_lists();
    }
}

#[cfg(test)]
#[path = "traceback_tests.rs"]
mod tests;
