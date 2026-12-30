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
use crate::core::link_hsps::{EvenGapLinkParams, LinkCutoffs};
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
fn reap_preliminary(list: &mut LinkedHspList, cutoff: f64) {
    #[expect(
        clippy::neg_cmp_op_on_partial_ord,
        reason = "an e-value or a cutoff of NaN keeps the HSP, as NCBI's `evalue > cutoff` does"
    )]
    list.hsps.retain(|h| !(h.evalue > cutoff));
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
    /// subject was searched with; `prepared` its even-gap link cutoffs; `residues` its residues
    /// (read by an ungapped search only). Returns the HSPs for the stream.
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
    ) -> Result<Vec<Hsp>> {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2538-2588
        if options.subject_besthit {
            subject_besthit_preliminary(&mut hsps);
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:643-676
        let reap_cutoff = prelim_evalue(options, batch.subject_option_spaces.is_some());
        let Some(blocks) = &self.blocks else {
            return finish_ungapped(
                &hsps,
                batch,
                params,
                options,
                subject_length,
                prepared,
                reap_cutoff,
                &residues(),
            );
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1765-1789
        let mut linked = evaluate_gapped(&hsps, batch, params, options, subject_length, blocks)?;
        reap_preliminary(&mut linked, reap_cutoff);
        Ok(linked
            .hsps
            .into_iter()
            .map(|h| Hsp::preliminary(h.hsp, h.num, h.evalue))
            .collect())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1490-1542
/// `SubjectStatistics::finish` of an ungapped search, after `-subject_besthit`.
#[allow(clippy::too_many_arguments)]
fn finish_ungapped(
    input: &[PreliminaryHsp],
    batch: &PreparedQueryBatch,
    params: &[ContextParameters],
    options: &ResolvedOptions,
    subject_length: i32,
    prepared: Option<LinkCutoffs>,
    reap_cutoff: f64,
    encoded: &[u8],
) -> Result<Vec<Hsp>> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1765-1789
    let mut linked = evaluate_ungapped(input, batch, params, options, subject_length, prepared)?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:643-676
    reap_preliminary(&mut linked, reap_cutoff);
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
    let mut payloads: Vec<_> = linked
        .hsps
        .into_iter()
        .filter_map(|h| {
            let align_length = h.hsp.q_end - h.hsp.q_start;
            let (identity, positive) = match u32::try_from(align_length) {
                Ok(length) => identity_and_positive(
                    &super::kappa::RedoneHsp {
                        hsp: h.hsp.clone(),
                        edit_script: vec![crate::common::GapEditOp::Sub(length)],
                        composition_method: 0,
                        identity_matrix: None,
                    },
                    batch,
                    encoded,
                    options.scoring,
                ),
                Err(_) => (0, 0),
            };
            if crate::core::blast_hits::hsp_test(identity as i64, i64::from(align_length), 0.0, 0) {
                return None;
            }
            Some(Hsp {
                hsp: h.hsp,
                num: h.num,
                evalue: h.evalue,
                bit_score: 0.0,
                identity,
                positive,
                edit_script: Vec::new(),
                composition_method: 0,
                query_left_out: 0,
            })
        })
        .collect();
    payloads.sort_by(|a, b| super::preliminary::compare_score(&a.hsp, &b.hsp));
    let input: Vec<_> = payloads.iter().map(|h| h.hsp.clone()).collect();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1765-1789
    let mut linked = evaluate_ungapped(&input, batch, params, options, subject_length, prepared)?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:643-676
    reap_preliminary(&mut linked, reap_cutoff);
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1521-1538
    // An ungapped search removes the HSPs below the query coverage before the hit list
    // receives the subject (a subject left without HSPs never reaches it); the
    // traceback's reap then removes nothing, because NCBI never splits the query of an
    // ungapped search (split_query_cxx.cpp:60-61, "No split for ungapped mode"), so
    // both reaps read the same context lengths.
    if options.query_cov_hsp_perc > 0.0 {
        reap_by_query_coverage(&mut linked.hsps, options.query_cov_hsp_perc, |h| {
            query_extent(&h.hsp, &batch.contexts)
        });
    }
    Ok(linked
        .hsps
        .into_iter()
        .map(|h| {
            let p = &params[h.hsp.context];
            let mut payload = payloads[h.source_index].clone();
            payload.bit_score = (h.hsp.score as f64 * p.ungapped.lambda - p.ungapped.k.glibc_ln())
                / std::f64::consts::LN_2;
            payload.hsp = h.hsp;
            payload.num = h.num;
            payload.evalue = h.evalue;
            payload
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
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:767-833
pub fn identity_and_positive(
    h: &super::kappa::RedoneHsp,
    batch: &PreparedQueryBatch,
    subject: &[u8],
    matrix: ScoringMatrix,
) -> (usize, usize) {
    let p = &h.hsp;
    let c = &batch.contexts[p.context];
    let query = &batch.sequence_start_nomask[1 + c.offset..1 + c.offset + c.length];
    let mut qi = p.q_start as usize;
    let mut si = p.s_start as usize;
    let mut identity = 0;
    let mut positive = 0;
    for op in &h.edit_script {
        match *op {
            crate::common::GapEditOp::Sub(n) => {
                for _ in 0..n {
                    let q = query[qi];
                    let s = subject[si];
                    if q == s {
                        identity += 1;
                        positive += 1;
                    } else if h.identity_matrix.as_ref().map_or_else(
                        || crate::utils::matrix::protein_score(matrix, q, s) > 0,
                        |matrix| matrix.score(q, s) > 0,
                    ) {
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
fn evaluate_ungapped(
    input: &[PreliminaryHsp],
    batch: &PreparedQueryBatch,
    parameters: &[ContextParameters],
    options: &ResolvedOptions,
    subject_length: i32,
    prepared: Option<LinkCutoffs>,
) -> Result<LinkedHspList> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1768-1769
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1830-1831
    // Both `BLAST_LinkHsps` and `Blast_HSPListGetEvalues` return immediately when the HSP list is
    // empty (keeping `best_evalue` at 0.0), so skipped subjects with no per-subject link cutoffs
    // do not reach the `prepared` unwrap below.
    if input.is_empty() {
        return Ok(LinkedHspList {
            hsps: Vec::new(),
            best_evalue: 0.0,
        });
    }
    if let Some(link) = link_parameters(options) {
        if link.longest_intron <= 0 {
            return Ok(link_even(
                input,
                batch,
                parameters,
                subject_length,
                &EvenGapLinkParams::ungapped(prepared.expect("per-subject even-gap cutoffs"), true),
            ));
        }
        return link_uneven(
            input,
            &batch.contexts,
            parameters,
            subject_length,
            |context| parameters[context].ungapped,
            None,
            &link,
        );
    }
    let hsps: Vec<_> = input
        .iter()
        .enumerate()
        .map(|(source_index, h)| {
            let p = &parameters[h.context];
            LinkedHsp {
                hsp: h.clone(),
                num: 0,
                evalue: evalue_from_raw_score(h.score, &p.ungapped, p.search_space as f64),
                source_index,
            }
        })
        .collect();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1900-1904
    let best_evalue = if hsps.is_empty() {
        0.0
    } else {
        crate::common::best_evalue(hsps.iter().map(|h| h.evalue))
    };
    Ok(LinkedHspList { hsps, best_evalue })
}

#[cfg(test)]
#[path = "statistics_reap_tests.rs"]
mod reap_tests;
