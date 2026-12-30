//! BLASTX HSP statistics; protein-subject lengths remain in amino acids.
use super::{
    args::ResolvedOptions,
    linking::{link_even, link_parameters, link_uneven, LinkedHsp, LinkedHspList},
    parameters::ContextParameters,
    preliminary::PreliminaryHsp,
    query_setup::PreparedQueryBatch,
    results::{query_extent, subject_besthit_preliminary, Hsp},
};
use crate::core::blast_hits::reap_by_query_coverage;
use crate::core::link_hsps::{EvenGapLinkParams, LinkBuffers, LinkCutoffs, LinkHsp};
use crate::utils::glibc_fma_libm::GlibcLibm;
use crate::{
    config::{ProteinScoringSpec, ScoringMatrix},
    stats::{
        karlin::evalue_from_raw_score, lookup_protein_params, spouge::blast_spouge_stoe,
        spouge::BlastGumbelBlk, KarlinParams,
    },
};
use anyhow::{ensure, Result};

/// The gapped Karlin block, its lambda divided by `scale`, and the Gumbel block that
/// `evaluate_gapped` reads: the same for every subject of a query batch.
pub(crate) struct GappedBlocks {
    ka: KarlinParams,
    gumbel: Option<BlastGumbelBlk>,
}

impl GappedBlocks {
    pub(crate) fn new(options: &ResolvedOptions, db_length: i64, scale: f64) -> Self {
        let mut ka = lookup_protein_params(&ProteinScoringSpec {
            matrix: options.scoring,
            gap_open: options.gap_open,
            gap_extend: options.gap_extend,
        });
        ka.lambda /= scale;
        Self {
            ka,
            gumbel: super::parameters::gumbel_block(options, db_length),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1811-1839
pub(crate) fn evaluate_gapped(
    input: &[PreliminaryHsp],
    batch: &PreparedQueryBatch,
    parameters: &[ContextParameters],
    options: &ResolvedOptions,
    subject_length: i32,
    blocks: &GappedBlocks,
) -> Result<LinkedHspList> {
    ensure!(
        options.gapped,
        "BLASTX's gapped statistics called for an ungapped search"
    );
    let GappedBlocks { ka, gumbel } = blocks;
    if let Some(link) = link_parameters(options) {
        return link_uneven(
            input,
            &batch.contexts,
            parameters,
            subject_length,
            |_| *ka,
            gumbel.as_ref(),
            &link,
        );
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1875-1906
    let hsps: Vec<_> = input
        .iter()
        .enumerate()
        .map(|(source_index, h)| LinkedHsp {
            hsp: h.clone(),
            num: 0,
            evalue: match gumbel {
                Some(gumbel) => blast_spouge_stoe(
                    h.score,
                    ka,
                    gumbel,
                    batch.contexts[h.context].length as i32,
                    i64::from(subject_length),
                ),
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1886-1891
                None => {
                    evalue_from_raw_score(h.score, ka, parameters[h.context].search_space as f64)
                }
            },
            source_index,
        })
        .collect();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1737-1749
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1900-1904
    let best_evalue = if hsps.is_empty() {
        0.0
    } else {
        crate::common::best_evalue(hsps.iter().map(|h| h.evalue))
    };
    Ok(LinkedHspList { hsps, best_evalue })
}
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:868,931-941
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:1015-1017
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1434-1443
/// NCBI's `params->prelim_evalue`, the e-value of the preliminary reap (`reap_preliminary`):
/// `-evalue`, stretched 5 times with the Gumbel block (`ResolvedOptions::has_gumbel_block`) and a
/// composition-based statistics above 1, except where NCBI computes the statistics of each subject
/// (`per_subject`: a database whose length is 0; a `-subject` set is scanned as a database whose
/// length is the sum of its records, and stretched), whose update of the hit-saving parameters
/// passes a composition of 0 before the subject's search (line RG item X-evalue-nan: LOSAT
/// stretched it for a database of length 0 too, row db.cnt.l0.bx; no output difference found).
pub fn prelim_evalue(options: &ResolvedOptions, per_subject: bool) -> f64 {
    if options.composition > 1 && options.has_gumbel_block() && !per_subject {
        5.0 * options.evalue
    } else {
        options.evalue
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:643-669
/// NCBI's preliminary reap of the HSPs whose e-value is greater than `cutoff`
/// (`prelim_evalue`); an HSP of NaN, or of any e-value with a cutoff of NaN, stays.
fn reap_preliminary(hsps: &mut Vec<LinkedHsp>, cutoff: f64) {
    #[expect(
        clippy::neg_cmp_op_on_partial_ord,
        reason = "an e-value or a cutoff of NaN keeps the HSP, as NCBI's `evalue > cutoff` does"
    )]
    hsps.retain(|h| !(h.evalue > cutoff));
}

/// What the statistics of a subject's preliminary HSPs read besides the subject and its query
/// chunk, made once per query batch (`search::search_core`).
pub(super) struct SubjectStatistics {
    /// The blocks of a gapped search.
    blocks: Option<GappedBlocks>,
    /// Whether the search's sink reads the HSPs before these statistics too
    /// (`PreliminarySink::x_wants_containment`).
    pub(super) observed: bool,
}

impl SubjectStatistics {
    /// `db_length`: the Gumbel block's length (`SubjectNumbers::gumbel_total`).
    pub(super) fn new(options: &ResolvedOptions, db_length: i64, observed: bool) -> Self {
        Self {
            blocks: options
                .gapped
                .then(|| GappedBlocks::new(options, db_length, 1.0)),
            observed,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:171-179
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-900,1480-1554
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:346-385
    // Each of NCBI's threads runs the whole preliminary search of its subjects, these steps too;
    // only `BlastHSPStreamWrite` after them holds the stream's lock.
    /// The steps between the search of a subject and the HSP stream: `-subject_besthit`, the sum
    /// statistics or e-values, the reap at the preliminary e-value and, for an ungapped search, the
    /// identities, the second link and the query coverage. `hsps` are the subject's HSPs after the
    /// purge of the ones with common endpoints, in score order; `params` the parameters the
    /// subject was searched with; `prepared` its even-gap link cutoffs; `residues` its residues and
    /// `kept` the worker's lists (an ungapped search reads both). Returns the HSPs for the stream.
    #[inline(never)]
    #[allow(clippy::too_many_arguments)]
    pub(super) fn finish<'r>(
        &self,
        mut hsps: Vec<PreliminaryHsp>,
        batch: &PreparedQueryBatch,
        params: &[ContextParameters],
        options: &ResolvedOptions,
        subject_length: i32,
        prepared: Option<LinkCutoffs>,
        residues: impl FnOnce() -> std::borrow::Cow<'r, [u8]>,
        kept: &mut Option<Box<UngappedBuffers>>,
    ) -> Result<Vec<Hsp>> {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2538-2588
        if options.subject_besthit {
            subject_besthit_preliminary(&mut hsps);
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:643-676
        let reap_cutoff = prelim_evalue(options, batch.subject_option_spaces.is_some());
        let Some(blocks) = &self.blocks else {
            return finish_ungapped(
                hsps,
                batch,
                params,
                options,
                subject_length,
                prepared,
                reap_cutoff,
                &residues(),
                kept.get_or_insert_default(),
            );
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1765-1789
        let mut linked = evaluate_gapped(&hsps, batch, params, options, subject_length, blocks)?;
        reap_preliminary(&mut linked.hsps, reap_cutoff);
        Ok(linked
            .hsps
            .into_iter()
            .map(|h| Hsp::preliminary(h.hsp, h.num, h.evalue))
            .collect())
    }
}

/// No NCBI counterpart (buffer reuse only): the lists that `finish_ungapped` makes for one subject.
/// A worker keeps them in its table (`seed::Diagonals::x_ungapped`) from one subject to the next:
/// with sum statistics an ungapped search links every subject with an initial hit, and those with
/// HSPs left after the reap a second time. Each list is emptied and filled again before it is read.
#[derive(Default)]
pub(crate) struct UngappedBuffers {
    link_hsps: Vec<LinkHsp>,
    link: LinkBuffers,
    linked: Vec<LinkedHsp>,
    /// The identities and positives of each HSP.
    counts: Vec<(usize, usize)>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1490-1542
/// `SubjectStatistics::finish` of an ungapped search, after `-subject_besthit`.
#[allow(clippy::too_many_arguments)]
fn finish_ungapped(
    mut hsps: Vec<PreliminaryHsp>,
    batch: &PreparedQueryBatch,
    params: &[ContextParameters],
    options: &ResolvedOptions,
    subject_length: i32,
    prepared: Option<LinkCutoffs>,
    reap_cutoff: f64,
    encoded: &[u8],
    buffers: &mut UngappedBuffers,
) -> Result<Vec<Hsp>> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1765-1789
    evaluate_ungapped(
        &hsps,
        batch,
        params,
        options,
        subject_length,
        prepared,
        buffers,
    )?;
    let UngappedBuffers { linked, counts, .. } = buffers;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:643-676
    reap_preliminary(linked, reap_cutoff);
    linked.sort_by(|a, b| super::preliminary::compare_score(&a.hsp, &b.hsp));
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2708-2736
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:776-790
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1448
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastx_args.cpp:74
    // BLASTX has protein subjects: ambiguity rescoring is inactive. Every HSP's query and
    // subject lengths are equal (`q_end - q_start`, NCBI's `Int4`), so its alignment length
    // is that difference. BLASTX shows no `-perc_identity` (`CGenericSearchArgs`' default
    // `show_perc_identity` false) and no minimal hit length (calloc's 0), so
    // `Blast_HSPTest` (`core::blast_hits::hsp_test`) runs with both at 0: it deletes the
    // HSPs of negative length that the one-hit word finder saves with `-window_size 0` and
    // a low `-threshold` (aa_ungapped.c:1054,1083), whose identity loop does not run, here,
    // after they took part in the first link and the reap above; it keeps those of length
    // 0, which are linked again and reported.
    hsps.clear();
    counts.clear();
    for LinkedHsp { hsp, .. } in linked.drain(..) {
        let align_length = hsp.q_end - hsp.q_start;
        let (identity, positive) = match u32::try_from(align_length) {
            Ok(length) => count_identities(
                &hsp,
                &[crate::common::GapEditOp::Sub(length)],
                batch,
                encoded,
                |q, s| crate::utils::matrix::protein_score(options.scoring, q, s) > 0,
            ),
            Err(_) => (0, 0),
        };
        if !crate::core::blast_hits::hsp_test(identity as i64, i64::from(align_length), 0.0, 0) {
            hsps.push(hsp);
            counts.push((identity, positive));
        }
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1765-1789
    evaluate_ungapped(
        &hsps,
        batch,
        params,
        options,
        subject_length,
        prepared,
        buffers,
    )?;
    let UngappedBuffers { linked, counts, .. } = buffers;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:643-676
    reap_preliminary(linked, reap_cutoff);
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1521-1538
    // An ungapped search removes the HSPs below the query coverage before the hit list
    // receives the subject (a subject left without HSPs never reaches it); the
    // traceback's reap then removes nothing, because NCBI never splits the query of an
    // ungapped search (split_query_cxx.cpp:60-61, "No split for ungapped mode"), so
    // both reaps read the same context lengths.
    if options.query_cov_hsp_perc > 0.0 {
        reap_by_query_coverage(linked, options.query_cov_hsp_perc, |h| {
            query_extent(&h.hsp, &batch.contexts)
        });
    }
    Ok(linked
        .drain(..)
        .map(|h| {
            let p = &params[h.hsp.context];
            let bit_score = (h.hsp.score as f64 * p.ungapped.lambda - p.ungapped.k.glibc_ln())
                / std::f64::consts::LN_2;
            let (identity, positive) = counts[h.source_index];
            Hsp {
                bit_score,
                identity,
                positive,
                ..Hsp::preliminary(h.hsp, h.num, h.evalue)
            }
        })
        .collect())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1976-2008
pub fn reap_final(list: &mut LinkedHspList, options: &ResolvedOptions) -> Vec<LinkedHsp> {
    let mut deleted = Vec::new();
    list.hsps.retain(|h| {
        if h.evalue > options.evalue {
            deleted.push(h.clone());
            false
        } else {
            true
        }
    });
    deleted
}
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:102-114
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1917-1934
pub fn normalize_scores(list: &mut LinkedHspList, options: &ResolvedOptions) -> Vec<f64> {
    let ka = lookup_protein_params(&ProteinScoringSpec {
        matrix: options.scoring,
        gap_open: options.gap_open,
        gap_extend: options.gap_extend,
    });
    let scale = super::kappa::redo_scale(options);
    list.hsps
        .iter_mut()
        .map(|h| {
            if scale != 1.0 {
                let value = h.hsp.score as f64 / scale;
                h.hsp.score = (value + if value >= 0.0 { 0.5 } else { -0.5 }) as i32;
            }
            (h.hsp.score as f64 * (ka.lambda / scale) * scale - ka.k.glibc_ln())
                / std::f64::consts::LN_2
        })
        .collect()
}
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:511-532
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:745-836
pub fn identity_and_positive(
    h: &super::kappa::RedoneHsp,
    batch: &PreparedQueryBatch,
    subject: &[u8],
    matrix: ScoringMatrix,
) -> (usize, usize) {
    count_identities(&h.hsp, &h.edit_script, batch, subject, |q, s| {
        h.identity_matrix.as_ref().map_or_else(
            || crate::utils::matrix::protein_score(matrix, q, s) > 0,
            |matrix| matrix.score(q, s) > 0,
        )
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:745-836
/// The identities and positives of the alignment `edit_script` of `p`: `positive_pair` is whether a
/// pair of two different letters scores above 0.
fn count_identities(
    p: &PreliminaryHsp,
    edit_script: &[crate::common::GapEditOp],
    batch: &PreparedQueryBatch,
    subject: &[u8],
    positive_pair: impl Fn(u8, u8) -> bool,
) -> (usize, usize) {
    let c = &batch.contexts[p.context];
    let query = &batch.sequence_start_nomask[1 + c.offset..1 + c.offset + c.length];
    let mut qi = p.q_start as usize;
    let mut si = p.s_start as usize;
    let mut identity = 0;
    let mut positive = 0;
    for op in edit_script {
        match *op {
            crate::common::GapEditOp::Sub(n) => {
                for _ in 0..n {
                    let q = query[qi];
                    let s = subject[si];
                    if q == s {
                        identity += 1;
                        positive += 1;
                    } else if positive_pair(q, s) {
                        positive += 1;
                    }
                    qi += 1;
                    si += 1;
                }
            }
            crate::common::GapEditOp::Del(n) => si += n as usize,
            crate::common::GapEditOp::Ins(n) => qi += n as usize,
        }
    }
    (identity, positive)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:4157-4171
/// The HSPs of `input` with their links or e-values, in `buffers.linked`.
fn evaluate_ungapped(
    input: &[PreliminaryHsp],
    batch: &PreparedQueryBatch,
    parameters: &[ContextParameters],
    options: &ResolvedOptions,
    subject_length: i32,
    prepared: Option<LinkCutoffs>,
    buffers: &mut UngappedBuffers,
) -> Result<()> {
    let UngappedBuffers {
        link_hsps,
        link: link_buffers,
        linked,
        ..
    } = buffers;
    linked.clear();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1768-1769
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1830-1831
    // Both `BLAST_LinkHsps` and `Blast_HSPListGetEvalues` return immediately when the HSP list is
    // empty, so skipped subjects with no per-subject link cutoffs do not reach the `prepared`
    // unwrap below.
    if input.is_empty() {
        return Ok(());
    }
    if let Some(link) = link_parameters(options) {
        if link.longest_intron <= 0 {
            link_even(
                input,
                batch,
                parameters,
                subject_length,
                &EvenGapLinkParams::ungapped(prepared.expect("per-subject even-gap cutoffs"), true),
                (link_hsps, link_buffers),
                linked,
            );
            return Ok(());
        }
        *linked = link_uneven(
            input,
            &batch.contexts,
            parameters,
            subject_length,
            |context| parameters[context].ungapped,
            None,
            &link,
        )?
        .hsps;
        return Ok(());
    }
    linked.extend(input.iter().enumerate().map(|(source_index, h)| {
        let p = &parameters[h.context];
        LinkedHsp {
            hsp: h.clone(),
            num: 0,
            evalue: evalue_from_raw_score(h.score, &p.ungapped, p.search_space as f64),
            source_index,
        }
    }));
    Ok(())
}

#[cfg(test)]
#[path = "statistics_reap_tests.rs"]
mod reap_tests;
