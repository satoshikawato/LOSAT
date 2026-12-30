//! The volumes of an rpsblast search (and of deltablast's domain search) as `volume_flow` opens
//! and merges them: the set-up of a volume for the run's queries (`VolumeSteps::open`) and the
//! merge of its lists into the run's (`VolumeMerge::volume`).

use std::ops::Range;
use std::sync::OnceLock;

use super::*;
use crate::algorithm::rps_search::engine::volume_flow::RpsVolumeStart;
use crate::algorithm::rps_search::engine::RpsVolumeResults;
use crate::algorithm::rps_search::volumes::RpsUnit;
use crate::core::psi::PsiScoreBlk;
use crate::stats::BlastGumbelBlk;

/// The sum over the valid queries: a query is searched where it is valid and has letters.
pub(super) fn searched(ctx: &QueryContext) -> bool {
    ctx.is_valid && ctx.aa_len > 0
}

/// What the volumes' openings read, the same for every volume of the search.
pub(super) struct VolumeSteps<'s> {
    pub(super) rps: &'s RpsSearch,
    pub(super) args: &'s ResolvedBlastpArgs,
    pub(super) run: &'s RpsSearchRun<'s>,
    pub(super) units: &'s RpsUnits,
    pub(super) volumes: &'s RpsVolumeSet<'s>,
    /// The set-up of the volumes when the search starts: each opening checks its volume with one
    /// of its own (`RpsVolumeSetup::for_volume`), which the merge admits in the volumes' order.
    pub(super) setup: &'s RpsVolumeSetup,
    pub(super) cbs: u8,
    /// The score block for the matrix information of the redo.
    pub(super) sbp: Option<&'s PsiScoreBlk>,
    /// The first query of each query's batch: its length (`-qcov_hsp_perc`) and, among the batch's
    /// valid queries, the ungapped block that the redo's score block copy holds (`kbp_psi[0]`).
    pub(super) batch_firsts: Vec<(usize, KarlinParams)>,
    /// The number of queries of each batch.
    pub(super) spans: Vec<usize>,
    /// The queries' letters masked for a database of 26 columns (`mask_unsupported_letters`),
    /// made when the first such volume opens.
    pub(super) masked: OnceLock<Vec<Option<Vec<u8>>>>,
}

/// What the opening of a volume leaves for its merge.
pub(super) struct VolumeSetUp {
    /// The set-up that checked the volume.
    setup: RpsVolumeSetup,
    /// The error or refusal of the set-up, which ends the run.
    failed: Option<anyhow::Error>,
    /// The `.aux` Ks of the first volume, which the footers' K reads.
    karlin_k: Vec<f64>,
}

impl<'s> VolumeSteps<'s> {
    /// The first query of each query's batch (`batch_firsts`).
    pub(super) fn batch_firsts(run: &RpsSearchRun<'_>) -> Vec<(usize, KarlinParams)> {
        let mut firsts: Vec<(usize, KarlinParams)> =
            (run.contexts.iter().map(|ctx| (0, ctx.karlin_params))).collect();
        for batch in &run.batches {
            let contexts = &run.contexts[batch.clone()];
            let (Some(first), firsts) = (contexts.first(), &mut firsts[batch.clone()]) else {
                continue;
            };
            let valid = contexts.iter().find(|ctx| searched(ctx));
            for (length, kbp) in firsts {
                *length = first.aa_len;
                if let Some(valid) = valid {
                    *kbp = valid.karlin_params;
                }
            }
        }
        firsts
    }

    /// The volume at `position` of the order, set up for the run's queries.
    pub(super) fn open(&'s self, position: usize) -> (VolumeSetUp, RpsVolumeStart<'s>) {
        let mut set_up = VolumeSetUp {
            setup: self.setup.for_volume(),
            failed: None,
            karlin_k: Vec::new(),
        };
        let start = self.set_up(position, &mut set_up).unwrap_or_else(|error| {
            set_up.failed = Some(error);
            RpsVolumeStart::Ended(None)
        });
        (set_up, start)
    }

    fn set_up(&'s self, position: usize, set_up: &mut VolumeSetUp) -> Result<RpsVolumeStart<'s>> {
        let (run, args, rps) = (self.run, self.args, self.rps);
        let index = self.volumes.order[position];
        let unit = &self.units.units()[position];
        let volume = &self.volumes.volumes[index];
        // The unit's Gumbel block (none with `-searchsp`, at any value, or `OLD_FSC`), from its
        // own length (`RpsUnits::gumbel_length`).
        let gumbel = if run.gumbel {
            let length = self.units.gumbel_length(unit);
            Some(
                crate::stats::lookup_protein_gumbel_params(&args.scoring, length).ok_or_else(
                    || {
                        anyhow::anyhow!(
                            "missing NCBI gumbel parameters for supported blastp scoring"
                        )
                    },
                )?,
            )
        } else {
            None
        };
        let opened = set_up
            .setup
            .open_in_pool(volume, self.cbs > 0, None, rps.domain_search)?;
        let files = opened.map_err(|error| {
            let first = run.batches.first().cloned().unwrap_or_default();
            let records = &run.query_records[first.clone()];
            rps_volume_error(error, records, run.query_scopes, first.start)
        })?;
        if position == 0 {
            set_up.karlin_k = files.aux.karlin_k.clone();
        }
        let engine = self.engine(unit, gumbel, files.alphabet)?;
        // The volume's search, or its refusal before any query is searched (the unit's
        // concatenated length where NCBI's engine meets it, in the unit's search of the first
        // batch with a valid query, after the queries' set-up and the unit's setup, which
        // `run_call` checked: `RpsUnit::check_engine_length`), which that batch meets
        // (`RpsRun::refused_volume`; none where no query is searched). `-sum_stats true` is refused
        // in the search of each query whose preliminary list keeps an HSP
        // (`RpsSearch::sum_stats`).
        Ok(
            match unit.check_engine_length(args.window_size, rps.program()) {
                Err(refusal) => RpsVolumeStart::Ended(Some(engine.refused_volume(refusal))),
                Ok(()) => {
                    let start = self.volumes.starts[index];
                    RpsVolumeStart::of(
                        engine,
                        files,
                        ProfileLetters::new(self.setup, volume, start),
                    )
                }
            },
        )
    }

    /// The run of the queries on the volume of `unit`, whose alphabet has `alphabet` letters.
    fn engine(
        &'s self,
        unit: &RpsUnit,
        gumbel: Option<BlastGumbelBlk>,
        alphabet: usize,
    ) -> Result<RpsRun<'s>> {
        let (run, args) = (self.run, self.args);
        let program = self.rps.program();
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:932-940
        // (The stretch is NCBI's only inside the Gumbel block's branch: blast_parameters.c:922-945.)
        let prelim_evalue = if self.cbs > 1 && gumbel.is_some() {
            5.0 * args.evalue
        } else {
            args.evalue
        };
        let lengths = self.units.eff_lengths(unit);
        let search_spaces = self.search_spaces(unit)?;
        let x_drops = self.rps.x_drop_bits();
        Ok(RpsRun {
            queries: self.queries(&search_spaces, alphabet),
            matrix: args.scoring.matrix,
            gapped: *run.gapped_params,
            // The hit cutoff's subject length (`RpsUnit::setup_subject_length`): the unit's
            // shortest length with the Gumbel block (where the cutoff reads it), else its total
            // over its count, which only the cutoff with sum statistics reads. `None` (NCBI's
            // setup error) is refused before (`call_setup::setup_fails`).
            cutoff_subject_length: unit.setup_subject_length(run.gumbel).unwrap_or(0),
            gumbel,
            batches: self.spans.clone(),
            eff_lengths: lengths,
            evalue: args.evalue,
            prelim_evalue,
            cbs: self.cbs,
            sbp: self.sbp,
            hitlist_size: args.traceback_hitlist_size(),
            prelim_hitlist_size: run.prelim_hitlist_size,
            window: args.window_size,
            // The unit's concatenated length `Lc` (an alias file's `LENGTH` and `NSEQ` over one
            // volume).
            concat_length: unit.concat_length(),
            sorts_results: unit.sorts_results,
            prelim_spaces: self.prelim_spaces(unit)?,
            x_drop_ungapped_bits: x_drops.ungapped,
            x_drop_gapped_bits: x_drops.gapped,
            x_drop_final_bits: x_drops.final_,
            gap_trigger_bits: x_drops.gap_trigger,
            options: self.rps,
            program,
        })
    }

    /// Each query's effective search space in the unit: the set-up's are the first unit's; a unit
    /// of other lengths (`RpsUnits::eff_lengths`) computes its own (`RpsUnits::search_space`; in
    /// the common case every unit's lengths are the first's).
    fn search_spaces(&self, unit: &RpsUnit) -> Result<Vec<i64>> {
        let run = self.run;
        let contexts = run.contexts.iter().zip(run.search_spaces);
        if self.units.eff_lengths(unit) == self.units.eff_lengths(self.units.first()) {
            return Ok(contexts
                .map(|(ctx, space)| space.filter(|_| searched(ctx)).unwrap_or(0))
                .collect());
        }
        let searchsp = self.args.searchsp.unwrap_or(0);
        contexts
            .map(|(ctx, _)| {
                if !searched(ctx) {
                    return Ok(0);
                }
                let length = ctx.aa_len as i64;
                let program = self.rps.program();
                (self.units).search_space(unit, length, run.gapped_params, searchsp, program)
            })
            .collect()
    }

    /// The preliminary stage's spaces where its lengths are not the setup's
    /// (`RpsUnits::prelim_lengths`: one volume whose total is negative; `RpsRun::prelim_spaces`).
    fn prelim_spaces(&self, unit: &RpsUnit) -> Result<Option<Vec<i64>>> {
        let run = self.run;
        let searchsp = self.args.searchsp.unwrap_or(0);
        self.units
            .prelim_lengths(unit, searchsp)
            .map(|(length, count)| {
                run.contexts
                    .iter()
                    .map(|ctx| {
                        if !searched(ctx) {
                            return Ok(0);
                        }
                        Ok(crate::stats::setup::calc_eff_lengths(
                            ctx.aa_len as i64,
                            length,
                            count,
                            run.gapped_params,
                            0,
                            self.rps.program(),
                        )?
                        .eff_searchsp)
                    })
                    .collect::<Result<Vec<i64>>>()
            })
            .transpose()
    }

    /// The run's queries with their search spaces in a unit, their letters masked for a database
    /// of `alphabet` columns.
    fn queries(&'s self, search_spaces: &[i64], alphabet: usize) -> Vec<RpsQuery<'s>> {
        let run = self.run;
        let masked = (alphabet < crate::core::blast_util::BLASTAA_SIZE).then(|| {
            self.masked.get_or_init(|| {
                (run.contexts.iter())
                    .map(|ctx| mask_unsupported_letters(&ctx.aa_seq, alphabet))
                    .collect()
            })
        });
        run.contexts
            .iter()
            .zip(&self.batch_firsts)
            .zip(search_spaces)
            .enumerate()
            .map(
                |(query, ((ctx, &(first_query_length, batch_kbp)), &search_space))| {
                    let masked = masked.and_then(|masked| masked[query].as_deref());
                    RpsQuery {
                        frames: vec![RpsFrame {
                            frame: 0,
                            search_space,
                            aa_seq: masked.unwrap_or(&ctx.aa_seq),
                            valid: searched(ctx),
                            kbp_std: ctx.karlin_params,
                            first_query_length,
                            // The letters as read where the searched ones are masked: before
                            // SEG and the lower-case masks (`aa_seq_nomask`), else before the
                            // 26-column mask. The tabular report with a field list counts its
                            // identities on the rows itself, inside NCBI's alignment block,
                            // which the engine's count opens (`tabular::needs_rows`): it keeps
                            // that count.
                            aa_seq_nomask: if run.recount_identities {
                                ctx.aa_seq_nomask
                                    .as_deref()
                                    .or(masked.map(|_| ctx.aa_seq.as_slice()))
                            } else {
                                None
                            },
                        }],
                        batch_kbp,
                        segs: &[],
                    }
                },
            )
            .collect()
    }
}

/// The merge of the volumes' results into the run's, in the volumes' order.
pub(super) struct VolumeMerge<'m> {
    pub(super) batches: &'m [Range<usize>],
    pub(super) spans: &'m [usize],
    /// The first ordinal id of each volume in the order.
    pub(super) starts: Vec<u32>,
    pub(super) table_k: f64,
    pub(super) cbs: u8,
    pub(super) hit_lists: &'m mut [Option<BlastpHitList>],
    /// The volumes' set-up, with those of the volumes merged.
    pub(super) setup: RpsVolumeSetup,
    /// The error or refusal that ends the run at once: a volume's set-up.
    pub(super) refused: Option<anyhow::Error>,
    /// The first failing batch (its number and error) of the volumes merged so far: the run
    /// ends there after the reports of the batches before it (`batch_report_error`).
    pub(super) failed: Option<(usize, anyhow::Error)>,
    /// The first query batch whose merge of the volumes compared a Seq-align without its E-value
    /// (`merge_volume`): refused where NCBI would report it, after its searches of every volume
    /// and the reports of the batches before it (`batch_report_error`).
    pub(super) evalue_absent: Option<usize>,
    pub(super) gapped_k: Vec<f64>,
    pub(super) moved_lengths: Vec<(usize, ContextEffLengths)>,
}

impl VolumeMerge<'_> {
    /// The volume at `position`; false where the run ends.
    pub(super) fn volume(
        &mut self,
        position: usize,
        set_up: VolumeSetUp,
        results: Option<RpsVolumeResults>,
    ) -> bool {
        let refused = (self.setup.admit(set_up.setup).err()).or(set_up.failed);
        if refused.is_some() {
            self.refused = refused;
            return false;
        }
        let Some(results) = results else {
            return true;
        };
        if position == 0 {
            let moved = results.moved_lengths().iter();
            self.moved_lengths = moved.map(|moved| (moved.query, moved.lengths)).collect();
        }
        // The query batches (`run.batches`) whose search of this volume NCBI reaches: NCBI
        // finishes batch 0 over every volume before it sets up batch 1, so a failing batch ends
        // the run only when it is batch 0; otherwise the later volumes go on for the batches
        // before it (one of them may fail there first), as `search_window` of RPSTBLASTN does.
        let live = (self.failed.as_ref()).map_or(self.spans.len(), |(batch, _)| *batch);
        // The live batches' results in NCBI's order (`RpsVolumeResults::batches`): each batch's
        // traced lists, up to the first batch that fails. After a failing batch, the volume's
        // lists of the batches before it are merged still, as NCBI searches each of them over
        // every volume before it reaches the failing one, whose reports they precede. A failure of
        // batch 0 leaves nothing to merge or report: blastp's driver writes what NCBI writes
        // before it (`batch_report_error`).
        let mut traced = Vec::new();
        let batches = results.batches(self.spans).into_iter();
        for (number, batch) in batches.take(live).enumerate() {
            match batch {
                Ok(results) => traced.extend(results),
                Err(error) => {
                    self.failed = Some((number, error));
                    break;
                }
            }
        }
        if matches!(self.failed, Some((0, _))) {
            return false;
        }
        // The volume's local ordinal ids become the database's.
        let start = self.starts[position];
        let mut lists: Vec<Option<BlastpHitList>> = Vec::with_capacity(traced.len());
        let mut k_marks = Vec::with_capacity(traced.len());
        for traced in traced {
            let mut list = traced.hit_list;
            if let Some(list) = list.as_mut() {
                // (Each list holds exactly its `hsplist_count` lists already: the volume's search
                // cut it to its count, `RpsTraceScratch::keep_exact`.)
                shift_ordinal_ids(list, start);
            }
            lists.push(list);
            k_marks.push(traced.k_mark);
        }
        if position > 0 {
            // Merged into the running lists at once: no later volume's lists are held.
            if let Some(query) = merge_volume(self.hit_lists, lists) {
                let batch = (self.batches.iter())
                    .take_while(|batch| batch.end <= query)
                    .count();
                self.evalue_absent = Some(self.evalue_absent.map_or(batch, |b| b.min(batch)));
            }
            return true;
        }
        // The K of the footers: volume 0's marks and `.aux` Ks (`thread_results[0]`), of every
        // batch (a failed run reports none of them here: at the failing batch, NCBI's error
        // or LOSAT's refusal, blastp's driver searches the batches before again alone and
        // reports them, `batch_report_error`).
        if self.failed.is_none() {
            let (karlin_k, cbs) = (&set_up.karlin_k, self.cbs > 0);
            self.gapped_k = batch_gapped_k(self.batches, &k_marks, karlin_k, self.table_k, cbs);
        }
        for (slot, list) in self.hit_lists.iter_mut().zip(lists) {
            *slot = list;
        }
        true
    }
}
