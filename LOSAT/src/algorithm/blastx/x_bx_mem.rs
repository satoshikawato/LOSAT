//! BLASTX's memory at many threads: the diagonal tables of the pool's workers kept one per thread
//! (`LOSAT_X_BXDIAGKEEP`), and at most K query batches or chunks searched at a time
//! (`LOSAT_X_BXUNITCAP[=K]`). Both are in the strict set (on unless `=0`);
//! the third part, the lookup tables' neighbour lists shared by all threads and their vectors
//! kept between builds, was `LOSAT_X_BXLUTPOOL` (graduated 2026-10-27, no variable;
//! `tblastx/lookup/x_lut_direct.rs`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:237-271
//! NCBI builds one lookup table per query chunk and searches the chunks one after another; with
//! `-subject` it runs one thread. LOSAT searches query batches (`LOSAT_X_BXFLOW`) and the chunks of
//! a split query (`LOSAT_X_BXPAR`) side by side, one per thread, each with a lookup table of its
//! own (about 3-4 MiB for a batch of 10,002 bases), and a batch searched with the pool inside makes
//! one diagonal table per pool thread. Every thread that ever built a table keeps that much in its
//! glibc arena after the table is freed, so the maximum RSS grew by 4-9 MiB per thread and passed
//! NCBI's `-subject` maximum at 17-20 threads (v4-MEM REPORT §9.3, §10.3).
//!
//! - `LOSAT_X_BXDIAGKEEP`: where the subject flow (`x_subject_flow.rs`) searches a chunk's
//!   subjects, each helper takes the diagonal table its thread keeps (one of the chunk's length and
//!   window, else a new one) and gives it back when it ends, instead of a table per helper made by
//!   the searching thread for each chunk; the chunks' subject tasks of `LOSAT_X_BXUNITCAP` do the
//!   same.
//! - `LOSAT_X_BXUNITCAP[=K]` (built-in K = 8): with more than K threads, where K units have tasks
//!   for all threads, at most K query batches are searched at a time by the batch flow, each with the
//!   pool inside (the subject flow, `flow_unit_cap`), instead of one batch per thread; the chunks of a
//!   split query are searched in waves of at most K chunks, each chunk's subjects as tasks of
//!   `UNIT_CAP_SUBJECTS_PER_TASK` on the pool (`chunk_unit_cap`), instead of waves of one chunk per
//!   thread. A wave of a split batch's chunks inside the capped batch flow has K + 1 chunks less the
//!   capped batches searched and the chunks other waves hold at its start (at least one; it holds its
//!   chunks until it ends, `chunk_wave`), so the lookup tables alive at once stay near K (at most
//!   about 2K) whatever the number of threads. The capped flow keeps the
//!   threads busy: it counts the batches being searched, not the batches not yet written (up to
//!   `flow_bound` of those, so a slow batch at the head of the output does not stop the others), a
//!   search that ends starts the next batch itself, and the subject flow's helpers inside a capped
//!   batch leave once every task of the chunk is claimed (`in_capped_batch`) instead of waiting for
//!   the batch's thread to finish. These counts are the run's: the native run attaches them to its
//!   pool (`XCapRun`), so searches side by side in one process (lib tests, an embedding host) do
//!   not see each other's batches; a search on a pool without them counts process-wide.
//! - `LOSAT_X_BXW4CAP[=K]` (built-in K = 1; acts with the 4-letter lookup table, the standard table
//!   of `-word_size 4`, and with the compressed lookup table, `-word_size` 5 to 7 and
//!   `-task blastx-fast`: `w4_cap_table`): `LOSAT_X_BXUNITCAP`'s K is at most this K, whatever the
//!   threads and the subjects, and a capped unit with such a table is left `ceil(threads / K)`
//!   threads also where its subjects are one task (`ONE_TASK_SHARE` does not bound it,
//!   `one_task_bound`): the build of its table in that many parts (`LOSAT_X_BXBUILDPAR`) is most of
//!   its work. With K = 1 one unit is searched at a time with all the threads inside it and its
//!   table built in as many parts, as NCBI builds one table per query chunk and searches the chunks
//!   one after another. The 4-letter table: a 10,002-base batch's table and its search hold about
//!   90 MB (K = 8 less K = 1 over 7 units at 8 and 16 threads). With the table built by stripe of
//!   cells (line NP, SC9b-3; ws node 1, 2 rounds, reports equal in every arm), 50 cDNAs x scer_pep
//!   at 8 / 16 / 32 threads: K = 1 0.77 / 0.47 / 0.36 s and 148 / 154 / 174 MB, K = 8 0.79 / 0.41 /
//!   0.27 s and 764 / 803 / 730 MB, NCBI 7.73 / 7.21 / 7.05 s and 237 / 234 / 230 MB; 800 cDNAs:
//!   K = 1 16.5 / 9.9 / 7.0 s and 325 / 421 / 495 MB, K = 8 15.4 / 7.9 / 4.9 s and 1,088 / 1,207 /
//!   1,232 MB, NCBI 48.2 / 27.8 / 33.8 s and 1,563 / 2,338 / 4,404 MB. A rule the Owner approved as
//!   a deadline fallback (2026-11-12, `docs/decisions/SWITCH_APPROVALS.md`) and kept at K = 1
//!   (Owner, 2026-11-13), until the table's memory is reduced in shape (line NP, SC9b). With few
//!   subjects a clause of `ceil(threads / subjects)` had raised K to 2 at 16 threads and 4 at 32
//!   for 8 proteins, and the tables held side by side took the memory past NCBI's (ws node 1, 800
//!   cDNAs x 8 yeast proteins `-subject`, 2 rounds, reports equal: 16 / 32 threads 3.16 / 2.25 s
//!   and 520 / 795 MB with it, 4.47 / 3.38 s and 309 / 316 MB without, NCBI 140.7 s and 386 MB at
//!   one thread; 50 proteins unchanged); the Owner chose K = 1 for this table whatever the subjects
//!   (2026-11-14, `docs/decisions/OWNER_DECISIONS.md`). The compressed table had a K of its own,
//!   `LOSAT_X_BXCLUTCAP` (2026-10-31: built-in K = 3, or `ceil(threads / subjects)` where that is
//!   more, and a batch of one task left `ONE_TASK_SHARE` threads), under which the tables of the
//!   large query batches were alive side by side: 1.7 to 3.8 times NCBI's maximum RSS, as 6,410 MiB
//!   against NCBI's 3,252 MiB for two batches of two 8,714-base queries at
//!   `-word_size 5 -threshold 5`, 8 threads. The Owner chose the 4-letter table's form for it,
//!   K = 1 whatever the subjects (2026-11-30, `docs/decisions/OWNER_DECISIONS.md`), with the
//!   numbers of ws node 1 (8 threads, 5 rounds,
//!   reports equal in every arm): that run 3.21 s and 3,249 MiB instead of 9.68 s and 6,410 MiB;
//!   four such queries at `-threshold 11` x scer_pep 1.00 s and 472 MiB instead of 0.97 s and
//!   919 MiB (NCBI 529 MiB); `-task blastx-fast` runs of many small batches under a second 1.23 to
//!   1.33 times the time (+0.08 s) and half the memory (cDNAs x scer_pep 0.48 s and 31 MiB instead
//!   of 0.39 s and 59 MiB, NCBI 94 MiB at one thread). With the small-batch stalls removed in the
//!   same change (ws A/B of 2026-12-05 (0d2d2defde against 7602de283d), 5 rounds, reports equal in every
//!   arm and to NCBI's), those runs take 0.50 to 1.11 times the time before it: cDNAs x scer_pep
//!   0.35 s and 34 MiB at 8 threads instead of 0.35 s and 59 MiB (NCBI 97 MiB), cDNAs x 8 yeast
//!   proteins (`-subject`) 0.11 s instead of 0.22 s at 32 threads. `LOSAT_X_BXCLUTCAP` went with
//!   that rule: `LOSAT_X_BXW4CAP=0` gives either table `LOSAT_X_BXUNITCAP`'s K. The batch flow
//!   keeps K units live with these tables as with the others (`native.rs` `x_flow`), not K more in
//!   their batch ends: with 2K live at K = 1 (a form of #1893, 2026-12-04) the next unit built its
//!   table and scanned beside the batch end of the one before (its redo and traceback, which hold
//!   its matches), and `-word_size 4` took 1.02 to 1.27 times the maximum RSS of K live (1.10 or
//!   more in 13 of 15 cases) in 0.96 to 1.02 of its time (ws node 1, 5 rounds, 15 cases of 50 to
//!   800 cDNAs x scer_pep, the yeast proteins or Swiss-Prot at 4 to 32 threads; locally, the batch
//!   ends of 50 cDNAs at 8 threads take 0.07 s of 1.4 s).
//! - `LOSAT_X_BXCAPFILL[=f]` (built-in f = 4; acts where `LOSAT_X_BXUNITCAP` caps, and for a
//!   reader batch searched whole, below): the capped units keep the threads busy with few subjects
//!   too. A capped unit's subjects run as tasks of
//!   `capped_subjects_per_task` subjects: f tasks for each of the `ceil(threads / K)` threads a unit
//!   is left, at least one subject and at most the size without the cap (64 for the batch flow's
//!   subject flow, 16 for the chunk waves; a set keeps that size from 64 x f x ceil(threads / K)
//!   subjects, 512 at 16 threads), and the cap holds wherever there are more threads than K
//!   (`unit_cap`; without the fill it also needs K units with a task for every thread). A batch
//!   whose subjects the subject flow without the cap searches as one task (64 subjects or fewer,
//!   `one_task`), which had no subject flow at all without the fill, is left at most
//!   `ONE_TASK_SHARE` = 2 threads instead (its own and one helper, and its table's build in two
//!   parts): the share of a unit at 16 threads, where the fill was measured. Past that, such a
//!   batch's search is short beside its preparation and the reader, and every thread that took one
//!   of its tasks kept a diagonal table and grew its glibc arena for the rest of the run, so the
//!   memory rose with the threads and the time did not fall (ws, 800 cDNAs x 2, 8 or 50 yeast
//!   proteins `-subject`, 64 threads: peak 95-107 MiB before, 75-81 MiB with the bound, NCBI's
//!   `-subject` at one thread 80-81 MiB; wall 0.97). A chunk of a split query's waves keeps
//!   `ceil(threads / K)`, as its threads come from the K chunks: the same bound on the chunks'
//!   tasks took the 50-protein case to 74 MiB (three of the cDNAs are split) but one 650 kb
//!   genome x 50 proteins to 1.12 of the time at 64 threads. And the
//!   capped batch flow prepares each query batch of at most two search units' letters
//!   (translation, filtering, Karlin blocks: `reader_batch::prepare_lone_unit`, which
//!   `search::search_core` runs when a batch prepares itself) as a task of its own when the reader
//!   delivers it, as it prepares the units of a reader batch of several (`native.rs`
//!   `XUnit::split`), so that the lookup table's build and the subject search are what the cap
//!   holds to K at a time (a batch spawned before its preparation ends holds one of the K places
//!   while it waits). Without it, a unit of 64 subjects or fewer had no subject flow, so the cap
//!   left the batch flow alone and every thread searched its own batch with its own table; forced
//!   on, the cap ran the preparation (about half of the work at one thread) on K threads. Measured
//!   (ws node 0, untimed, 800 cDNAs x 50 yeast proteins `-subject`, 16 threads): one batch per
//!   thread 0.17 s and 128 MiB; the cap with tasks of 4 subjects but the preparation inside it
//!   x1.59 and 68 MiB; this switch x0.98 and 71 MiB (NCBI `-subject`, one thread: 6.0 s, 80 MiB);
//!   200 proteins x0.74. With `LOSAT_TIMING` the preparation ahead is not in the batch's
//!   `QuerySetup` clock.
//! - `LOSAT_X_BXENDMEM`: at the end of a query batch, no table of the word hashes of each context
//!   for the near-identical test (8 bytes per letter, 84 MiB for a 5.6 Mb query) and no copy of the
//!   batch's residues in its results (21 MiB; the report reads the contexts alone). NCBI makes the
//!   table for each query (`s_CreateWordArray`, blast_kappa.c:2235-2272); the test reads the same
//!   words from the residues (`redo_alignment::x_test_near_identical_on_residues`).
//! - `LOSAT_X_BXBUILDPAR` (acts where `LOSAT_X_BXUNITCAP` caps, and for a reader batch searched
//!   whole, below): the lookup table of a capped unit
//!   is built on `ceil(threads / K)` tasks of the pool (the threads a unit is left), its passes by
//!   ranges of source cells (`tblastx/lookup/x_lut_direct.rs` `x_partitioned_passes`, which gives
//!   the argument that the table is the one-thread build's), instead of on the unit's thread
//!   alone: with K units at a time the builds were the part of the unit no other thread could
//!   take (2.7 ms of a 3.6 ms batch at 32 threads, 800 cDNAs x 8 yeast proteins). Build alone (ws,
//!   a 10,002-base batch's six frames): 7.8 ms on one thread, 1.8 ms in 4 parts on 4 threads.
//!   The compressed lookup table (`-word_size` 5 to 7; line NP, SC9b (2), SC9d, SC9e) is built the
//!   same way, with K the one the search keeps to (`LOSAT_X_BXW4CAP`): the build was nearly all
//!   of such a unit's work (131 of 138 thread-seconds, 800 cDNAs x scer_pep, word 6, 8 threads).
//!   By the bucket fill in parts (`tblastx/lookup/x_clut_direct.rs` `x_bx_buckets_with`, and
//!   `x_buckets_with` past 2^16 letters: the query offsets cut into runs, each run's appends of its
//!   own, the buckets laid out and filled by ranges; word sizes 6 and 7 too since line RG item
//!   X-bxmem-r), and with LOSAT_X_BPFFILL off by the parallel flat builder
//!   (`tblastx/lookup/x_clut_par.rs`); each gives the argument that the table is the one-thread
//!   build's. The parallel flat builder's appends and stripes passes touch each append
//!   about twice as often as the bucket fill: in their place for word size 5, at 4 threads (3
//!   units on 4 threads, little idle) its builds took 6 % more instructions than the bucket fill
//!   on one thread and the run 2-4 % more time. The vectors are a set the pool of BLASTX's tables
//!   lends (`LOSAT_X_BXCLUTPOOL`), the stripes writing the `u16` offsets.
//! - A reader batch searched whole (`-use_sw_tback`, or a `-db_hard_mask` walk that keeps a
//!   sequence apart: `query_setup::searches_batch_whole`) takes the places of the units the split
//!   would make of it (`query_setup::unit_places`), so that the batch flow scans no more letters at
//!   a time than with the split's units (a scan holds the lookup table and the diagonal tables of
//!   its letters), and one of more places than the threads (K under the cap) with no other unit
//!   scanning. It gives them back when its scan ends (`search::search_core`'s `scan_end`): its
//!   batch end (the redo and the traceback) holds neither table and leaves the threads its redo
//!   does not take to the next unit's scan, as the batch ends of the split's units ran beside the
//!   scans of others. Held to the end of the search (line NP, M4b-3b fix round 6 alone), the
//!   places let one batch be searched at a time where a batch takes all of them: q200k against
//!   `ov_atha` with `-use_sw_tback` and `BATCH_SIZE` 40000 (4 places a batch) took 1.095 / 1.068
//!   / 1.009 times the wall of the split's units at 4 / 8 / 16 threads, its threads idle at the
//!   end of each batch's redo; given back at the end of the scan, 1.018 / 1.016 / 0.949 times
//!   (fix round 8; ws node 1, 5 rounds, CPU time equal, max RSS 39.0 / 59.0 / 80.8 MB against the
//!   split's 60.0 / 78.6 / 81.2). It is left the threads of its places (`whole_batch_threads`:
//!   one per place without the cap, a unit's share under it, at most all of them). These threads
//!   take its subjects as the flow's tasks, `LOSAT_X_BXCAPFILL`'s f tasks for each of them, and
//!   no more threads than have f tasks (`flow_subjects_per_task`, `flow_threads`: each holds a
//!   diagonal table of the batch's letters; the helpers leave once every task is claimed, as
//!   inside the capped flow), build its lookup table in as many parts (`LOSAT_X_BXBUILDPAR`), and
//!   compute its contexts' Karlin blocks on the pool (`parameters::score_block_for_in`), the work
//!   that the split's units had done side by side. Without them such a batch searched its subjects
//!   on one thread (two inside the capped flow) wherever they make one task of the flow (64
//!   subjects or fewer, the 40 proteins of `ov_atha`), and built its table and its blocks on one,
//!   also when it was searched alone. NCBI searches one query batch at a time, all its threads
//!   taking the batch's subjects from one source
//!   (`CBlastPrelimSearch::x_LaunchMultiThreadedSearch`, prelim_stage.cpp:142-180). The other units'
//!   schedule is unchanged: a unit of one place searched alone with the pool inside (the end of the
//!   input, one long query) keeps tasks of 64 subjects.
//!
//! Exactness. A subject's computation depends on the subject and the query chunk alone, not on the
//! diagonal table it runs on, while no diagonal offset passes 2^30 (`x_subject_flow.rs`, module
//! comment); both switches act only where `x_subject_flow::offsets_stay_below_2_30` holds. The batch
//! flow writes each batch's reports in the reader's order, and a capped batch is searched by the
//! same function as the batches the flow searches with the pool inside; the chunk waves hand the
//! sink every chunk and subject in the order of the serial chunk loop, as before. A batch prepared
//! ahead (`LOSAT_X_BXCAPFILL`) is prepared by the statements its search runs when it prepares
//! itself, from the same records and options, and its search takes that preparation instead (a
//! preparation that fails is dropped, and the search prepares again and meets the error where it
//! met it before). Only which thread computes what, and when, changes.

use super::{compute_subject_any, SubjectComputation};
use crate::algorithm::blastx::{
    args::ResolvedOptions,
    parameters::ContextParameters,
    query_setup::PreparedQueryBatch,
    seed::{BxLookup, Diagonals},
    subjects::Subjects,
};
use crate::utils::stop::Stop;
use anyhow::Result;
use std::cell::RefCell;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::OnceLock;

/// No NCBI counterpart: whether the pool's workers keep one diagonal table per thread
/// (`LOSAT_X_BXDIAGKEEP`, on unless `=0`; module comment), and so may run on a table another chunk
/// or batch used. No rule of its own: the places that keep tables (the subject flow, `run` and
/// `run_chunks` of `x_subject_flow.rs`, and the cap's chunk tasks, `chunk_subjects_on_pool`) run
/// only where `x_subject_flow::offsets_stay_below_2_30` holds (`x_subject_flow::fits`,
/// `keeps_tables`).
pub(crate) fn diag_keep() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BXDIAGKEEP"))
}

/// No NCBI counterpart: whether `LOSAT_X_BXUNITCAP`'s units may keep tables: the workers keep them
/// (`diag_keep`) and no diagonal offset passes 2^30 (`x_subject_flow::offsets_stay_below_2_30`, the
/// bound the subject flow requires; the cap's chunk tasks run on kept tables).
fn keeps_tables(options: &ResolvedOptions, subjects: Subjects<'_>) -> bool {
    diag_keep()
        && super::x_subject_flow::offsets_stay_below_2_30(
            options.window_size,
            subjects.longest_length(),
        )
}

/// No NCBI counterpart: the built-in K of `LOSAT_X_BXUNITCAP` (units searched at a time).
const UNIT_CAP: usize = 8;

/// No NCBI counterpart: the built-in K of `LOSAT_X_BXW4CAP` (units at a time of the tables it
/// holds, `w4_cap_table`).
pub(crate) const W4_UNIT_CAP: usize = 1;

/// No NCBI counterpart: subjects per task of a chunk searched with the pool inside under
/// `LOSAT_X_BXUNITCAP`; 543 subjects make 34 tasks, enough for the threads a chunk is left.
const UNIT_CAP_SUBJECTS_PER_TASK: usize = 16;

/// No NCBI counterpart: K of `LOSAT_X_BXUNITCAP[=K]`; `None` when the switch is off.
fn cap_k() -> Option<usize> {
    static K: OnceLock<Option<usize>> = OnceLock::new();
    *K.get_or_init(|| crate::utils::xswitch::value("LOSAT_X_BXUNITCAP", 2..=4_096, UNIT_CAP))
}

/// No NCBI counterpart: K of `LOSAT_X_BXW4CAP[=K]`; `None` when the switch is off.
fn w4_cap_k() -> Option<usize> {
    static K: OnceLock<Option<usize>> = OnceLock::new();
    *K.get_or_init(|| crate::utils::xswitch::value("LOSAT_X_BXW4CAP", 1..=4_096, W4_UNIT_CAP))
}

/// No NCBI counterpart: whether the search's lookup table is one whose units `LOSAT_X_BXW4CAP`
/// holds to its K: the 4-letter table (the standard table of `-word_size 4`, `seed::x_new_of`) or
/// the compressed lookup table (`-word_size` 5 to 7 and `-task blastx-fast`).
fn w4_cap_table(options: &ResolvedOptions) -> bool {
    options.compressed_lookup() || options.word_size == 4
}

/// No NCBI counterpart: the K a search keeps to: `cap_k`, and with a table of `LOSAT_X_BXW4CAP`
/// (`w4_cap_table`) at most that switch's K, whatever the threads and the subjects (Owner,
/// 2026-11-14 and 2026-11-30, module comment). Also the second value: whether that switch's K
/// holds (its table, the switch on).
fn search_cap_k(options: &ResolvedOptions) -> Option<(usize, bool)> {
    let k = cap_k()?;
    Some(match w4_cap_k().filter(|_| w4_cap_table(options)) {
        Some(own) => (k.min(own), true),
        None => (k, false),
    })
}

/// No NCBI counterpart: the built-in f of `LOSAT_X_BXCAPFILL` (tasks per thread of the capped units).
const CAP_FILL: usize = 4;

/// No NCBI counterpart: f of `LOSAT_X_BXCAPFILL[=f]`; `None` when the switch is off.
fn cap_fill() -> Option<usize> {
    static F: OnceLock<Option<usize>> = OnceLock::new();
    *F.get_or_init(|| crate::utils::xswitch::value("LOSAT_X_BXCAPFILL", 2..=64, CAP_FILL))
}

/// No NCBI counterpart: the most threads `LOSAT_X_BXCAPFILL` leaves a capped batch of one task
/// (`one_task`): the batch's own thread and one helper, the share of a unit at 16 threads with the
/// built-in K = 8.
const ONE_TASK_SHARE: usize = 2;

/// No NCBI counterpart (scheduling only, `LOSAT_X_BXCAPFILL`): whether a batch of the capped batch
/// flow with `subjects` subjects is one the subject flow without the cap searches as one task (at
/// most `x_subject_flow::subjects_per_task`, 64: no flow then, `x_subject_flow::fits`; the tasks
/// `LOSAT_X_BXTASKRES` cuts by residues are never fewer subjects than the mean length allows, so
/// that many subjects are one task there too). The fill spreads such a batch over the threads the
/// cap leaves it (module comment).
fn one_task(subjects: usize) -> bool {
    cap_fill().is_some()
        && super::x_subject_flow::subjects_per_task().is_some_and(|most| subjects <= most)
}

/// No NCBI counterpart: whether `LOSAT_X_BXW4CAP` holds the search's units: its table
/// (`w4_cap_table`) with the switch on.
fn w4_capped(options: &ResolvedOptions) -> bool {
    w4_cap_table(options) && w4_cap_k().is_some()
}

/// No NCBI counterpart (scheduling only): whether a capped batch of `subjects` subjects is left at
/// most `ONE_TASK_SHARE` threads (`unit_share`): a batch of one task (`one_task`), unless its table
/// is one of `LOSAT_X_BXW4CAP` (`w4_capped`), whose K units at a time are left all the threads
/// (module comment).
fn one_task_bound(options: &ResolvedOptions, subjects: usize) -> bool {
    one_task(subjects) && !w4_capped(options)
}

/// No NCBI counterpart (scheduling only): the threads a unit searched under the cap K with
/// `threads` threads is left: `ceil(threads / K)`, and at most `ONE_TASK_SHARE` for a batch of one
/// task (`one_task`, `LOSAT_X_BXCAPFILL`).
fn unit_share(threads: usize, k: usize, one_task: bool) -> usize {
    let share = threads.div_ceil(k.max(1));
    if one_task {
        share.min(ONE_TASK_SHARE)
    } else {
        share
    }
}

/// No NCBI counterpart (scheduling only, `LOSAT_X_BXCAPFILL`): subjects per task of a unit searched
/// with `share` threads (`unit_share`): `most` (the size without the cap) when the switch is off;
/// otherwise few enough that the unit has f tasks for each of its threads, at least one subject
/// and at most `most`.
fn capped_subjects_per_task(share: usize, subjects: usize, most: usize) -> usize {
    cap_fill().map_or(most, |f| filled_subjects_per_task(f, share, subjects, most))
}

/// No NCBI counterpart: `capped_subjects_per_task` with f tasks per thread.
fn filled_subjects_per_task(f: usize, share: usize, subjects: usize, most: usize) -> usize {
    subjects
        .div_ceil(f.saturating_mul(share).max(1))
        .clamp(1, most.max(1))
}

/// No NCBI counterpart: `Some(K)` where `LOSAT_X_BXUNITCAP[=K]` caps the units searched at a time,
/// each unit with `tasks(K)` tasks for the pool: the switch is on, there are more than K threads, K
/// units have a task for every thread (else threads would wait that one unit per thread keeps busy;
/// with `LOSAT_X_BXCAPFILL` this condition is dropped), and the workers keep their diagonal tables
/// (else each of the K units would make a table per thread). `LOSAT_X_BXCAPFILL` acts exactly where
/// the cap does.
fn unit_cap(
    threads: usize,
    options: &ResolvedOptions,
    subjects: Subjects<'_>,
    tasks: impl FnOnce(usize) -> usize,
) -> Option<usize> {
    let (k, w4_cap) = search_cap_k(options)?;
    if w4_cap {
        crate::utils::xreach::x_reach!("LOSAT_X_BXW4CAP", true);
    }
    // With LOSAT_X_BXCAPFILL the cap holds wherever there are more threads than K: K units of few
    // subjects leave threads without a subject task, but those threads take the parts of the K
    // units' lookup-table builds (LOSAT_X_BXBUILDPAR) and the query batches prepared ahead, and a
    // unit per thread would make a lookup table per thread.
    let filled = cap_fill().is_some();
    let own = threads > k
        && (filled || k.saturating_mul(tasks(k)) >= threads)
        && keeps_tables(options, subjects);
    crate::utils::xreach::x_reach!("LOSAT_X_BXUNITCAP", own);
    if cap_fill().is_some() {
        crate::utils::xreach::x_reach!("LOSAT_X_BXCAPFILL", own);
    }
    own.then_some(k)
}

/// No NCBI counterpart: `LOSAT_X_BXUNITCAP`'s K for the batch flow (`native.rs`), where each capped
/// batch's subjects would run as the subject flow (`x_subject_flow::fits`) in tasks of its `k`
/// (`LOSAT_X_BXCAPFILL`: of `capped_subjects_per_task`). The tasks counted are the grid's (`k`
/// subjects each); `LOSAT_X_BXTASKRES`'s tasks are never fewer, so where the count matters
/// (`LOSAT_X_BXCAPFILL=0`, a task for every thread) the rule only asks for more than it needs.
pub(crate) fn flow_unit_cap(
    pool: &crate::utils::threading::SearchPool<'_>,
    options: &ResolvedOptions,
    subjects: Subjects<'_>,
) -> Option<usize> {
    let threads = pool.threads();
    let share = |cap| unit_share(threads, cap, one_task_bound(options, subjects.len()));
    unit_cap(threads, options, subjects, |cap| {
        super::x_subject_flow::subjects_per_task()
            .map(|most| capped_subjects_per_task(share(cap), subjects.len(), most))
            .filter(|&k| super::x_subject_flow::fits(k, pool, options, subjects))
            .map_or(0, |k| subjects.len().div_ceil(k))
    })
}

/// No NCBI counterpart (scheduling only): the threads a reader batch searched whole of `places`
/// places (`query_setup::unit_places`, more than one) is left on `pool`: those of its places, each
/// standing for the threads a unit of one place is left (in the batch flow without the cap, one:
/// such a unit is searched on its own thread; inside the capped batch flow, `unit_share`), and at
/// most the pool's. The batch flow keeps the places scanning at a time to the threads, or to K
/// under the cap (`native.rs`, `x_flow`), so the batches scanned whole side by side are left
/// at most the pool's threads together, and one of more places than that, scanned with no other
/// unit scanning, is left all of them. Such a batch is one query chunk (NCBI splits no
/// batch of several queries): the threads go to its subjects (`flow_subjects_per_task`,
/// `flow_threads`) and the build of its lookup table (`build_parts`), as NCBI's threads share the
/// subjects of the one batch it searches at a time. `None`: a unit of one place, whose schedule
/// this does not change.
pub(crate) fn whole_batch_threads(
    pool: &crate::utils::threading::SearchPool<'_>,
    options: &ResolvedOptions,
    subjects: usize,
    places: usize,
) -> Option<usize> {
    if places <= 1 || !pool.enabled() {
        return None;
    }
    let threads = pool.threads();
    let one = match search_cap_k(options) {
        Some((k, _)) if in_capped_batch(pool) => {
            unit_share(threads, k, one_task_bound(options, subjects))
        }
        _ => 1,
    };
    Some(places.saturating_mul(one).min(threads))
}

/// No NCBI counterpart: subjects per task of the subject flow in a chunk of a batch searched with
/// the pool inside: `most`; inside the capped batch flow (`in_capped_batch`) the size of
/// `flow_unit_cap`'s tasks; for a reader batch searched whole (`whole`: the threads it is left,
/// `whole_batch_threads`) the size that gives it f tasks for each of them (`LOSAT_X_BXCAPFILL`).
pub(crate) fn flow_subjects_per_task(
    pool: &crate::utils::threading::SearchPool<'_>,
    options: &ResolvedOptions,
    subjects: usize,
    most: usize,
    whole: Option<usize>,
) -> usize {
    if let Some(share) = whole {
        if cap_fill().is_some() {
            crate::utils::xreach::x_reach!("LOSAT_X_BXCAPFILL", true);
        }
        return capped_subjects_per_task(share, subjects, most);
    }
    match search_cap_k(options) {
        Some((k, _)) if in_capped_batch(pool) => capped_subjects_per_task(
            unit_share(pool.threads(), k, one_task_bound(options, subjects)),
            subjects,
            most,
        ),
        _ => most,
    }
}

/// No NCBI counterpart (scheduling only, `LOSAT_X_BXCAPFILL`): the threads the subject flow of a
/// batch searched on `pool` takes (its own and the helpers): the pool's, for a batch of one task
/// of the capped batch flow (`one_task`) the threads the cap leaves it, and for a reader batch
/// searched whole those it is left (`whole`, `whole_batch_threads`), at most ceil(subjects / f)
/// with the fill's f: every thread then has f tasks (of one subject where the subjects are few),
/// and no thread holds a diagonal table of the batch's letters (the power of two at or above the
/// letters plus the window, in cells of 4 bytes: 8 MiB for 1,000,000 letters) for fewer subjects
/// than that.
pub(crate) fn flow_threads(
    pool: &crate::utils::threading::SearchPool<'_>,
    options: &ResolvedOptions,
    subjects: usize,
    whole: Option<usize>,
) -> usize {
    if let Some(share) = whole {
        return cap_fill().map_or(share, |f| share.min(subjects.div_ceil(f).max(1)));
    }
    match search_cap_k(options) {
        Some((k, _)) if in_capped_batch(pool) && one_task_bound(options, subjects) => {
            unit_share(pool.threads(), k, true)
        }
        _ => pool.threads(),
    }
}

/// No NCBI counterpart: `LOSAT_X_BXUNITCAP`'s K for the chunk waves of a split query
/// (`search::search_core`) and the subjects per task of each chunk on the pool:
/// `UNIT_CAP_SUBJECTS_PER_TASK` (`LOSAT_X_BXCAPFILL`: at most that, `capped_subjects_per_task`).
pub(crate) fn chunk_unit_cap(
    pool: &crate::utils::threading::SearchPool<'_>,
    options: &ResolvedOptions,
    subjects: Subjects<'_>,
) -> Option<(usize, usize)> {
    let threads = pool.threads();
    let per_task = |k| {
        capped_subjects_per_task(
            unit_share(threads, k, false),
            subjects.len(),
            UNIT_CAP_SUBJECTS_PER_TASK,
        )
    };
    let k = unit_cap(threads, options, subjects, |k| {
        subjects.len().div_ceil(per_task(k))
    })?;
    Some((k, per_task(k)))
}

/// No NCBI counterpart: whether the capped batch flow prepares each query batch as a task of its
/// own outside the cap (`LOSAT_X_BXCAPFILL`, module comment).
pub(crate) fn prepares_batches_ahead() -> bool {
    cap_fill().is_some()
}

/// No NCBI counterpart: whether `LOSAT_X_BXBUILDPAR` is on.
fn build_par_on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BXBUILDPAR"))
}

/// No NCBI counterpart (scheduling only, `LOSAT_X_BXBUILDPAR`): the parts of the lookup table of
/// a unit of `pool`'s search with `subjects` subjects: the threads a unit is left (`unit_share`:
/// `ceil(threads / K)`, at most `ONE_TASK_SHARE` for a batch of one task, `one_task_bound`) for a
/// unit the cap K holds (`capped`: a chunk of the capped chunk waves, or any chunk inside the
/// capped batch flow), else 1 (the build on one thread). K is the one the search keeps to
/// (`search_cap_k`: `LOSAT_X_BXUNITCAP`'s, at most `LOSAT_X_BXW4CAP`'s with the compressed and
/// the 4-letter tables, whose units its K = 1 leaves all the threads). `whole_batch`: the unit is
/// a whole batch (not a chunk of a split query's waves). `whole`: a reader batch searched whole,
/// built on the threads it is left (`whole_batch_threads`) with the cap or without.
pub(crate) fn build_parts(
    pool: &crate::utils::threading::SearchPool<'_>,
    options: &ResolvedOptions,
    capped: bool,
    subjects: usize,
    whole_batch: bool,
    whole: Option<usize>,
) -> usize {
    if !build_par_on() {
        return 1;
    }
    let k = search_cap_k(options)
        .map(|(k, _)| k)
        .filter(|_| capped || in_capped_batch(pool));
    let parts = whole.unwrap_or_else(|| {
        k.map_or(1, |k| {
            unit_share(
                pool.threads(),
                k,
                whole_batch && one_task_bound(options, subjects),
            )
        })
    });
    crate::utils::xreach::x_reach!("LOSAT_X_BXBUILDPAR", parts > 1);
    parts
}

/// No NCBI counterpart (scheduling only, `LOSAT_X_BXBUILDPAR`): the parts of each chunk's lookup
/// table in the flow across chunks (`LOSAT_X_BXCHUNKFLOW`, `x_subject_flow::run_chunks`): one per
/// thread (the direct builder of word sizes 2 and 3 at most `X_MOST_PARTS` = 8, `x_lut_direct.rs`).
/// Each chunk's table is built when the loop's thread reaches the chunk, its parts taken by that
/// thread and by the flow's helpers that wait for the chunk's setup (`XBuildBoard`,
/// `x_clut_par.rs`); the loop's thread builds the parts nobody else takes.
pub(crate) fn cross_build_parts(pool: &crate::utils::threading::SearchPool<'_>) -> usize {
    if !build_par_on() {
        return 1;
    }
    let parts = pool.threads();
    crate::utils::xreach::x_reach!("LOSAT_X_BXBUILDPAR", parts > 1);
    parts
}

// No NCBI counterpart: the counts of one run's capped batch flow (scheduling only): the batches it
// is searching now and the chunks the waves of its split batches hold. The native run attaches one
// to its pool (`XCapRun::attach`); a search on a pool without one counts in `X_PROCESS_RUN`.
#[derive(Default)]
pub(crate) struct XCapRun {
    batches: AtomicUsize,
    wave_chunks: AtomicUsize,
    redo_board:
        OnceLock<std::sync::Arc<crate::algorithm::blastx::runtime::x_redo_board::XRedoBoard>>,
}

// No NCBI counterpart: the counts of the searches whose pool carries no `XCapRun`.
static X_PROCESS_RUN: XCapRun = XCapRun {
    batches: AtomicUsize::new(0),
    wave_chunks: AtomicUsize::new(0),
    redo_board: OnceLock::new(),
};

/// No NCBI counterpart (scheduling only): the run's composition-redo board (`x_redo_board.rs`)
/// when `XCapRun` is attached to `pool`.
pub(crate) fn redo_board<'a>(
    pool: &crate::utils::threading::SearchPool<'a>,
) -> Option<&'a std::sync::Arc<crate::algorithm::blastx::runtime::x_redo_board::XRedoBoard>> {
    pool.x_ext::<XCapRun>().map(|run| {
        run.redo_board.get_or_init(|| {
            std::sync::Arc::new(crate::algorithm::blastx::runtime::x_redo_board::XRedoBoard::new())
        })
    })
}

impl XCapRun {
    /// No NCBI counterpart: `pool` with `self` attached, so that the run's batches count here and
    /// not with another search in the process (lib tests in parallel, an embedding host).
    pub(crate) fn attach<'b>(
        &'b self,
        pool: &'b crate::utils::threading::SearchPool<'_>,
    ) -> crate::utils::threading::SearchPool<'b> {
        pool.x_with_ext(self)
    }

    /// No NCBI counterpart: the counts of the run searched on `pool`.
    fn of<'a>(pool: &crate::utils::threading::SearchPool<'a>) -> &'a XCapRun {
        pool.x_ext::<XCapRun>().unwrap_or(&X_PROCESS_RUN)
    }
}

/// No NCBI counterpart: counts one batch of the capped batch flow while it is searched.
pub(crate) struct XCappedBatch<'a>(&'a XCapRun);

impl<'a> XCappedBatch<'a> {
    pub(crate) fn enter(pool: &crate::utils::threading::SearchPool<'a>) -> Self {
        let run = XCapRun::of(pool);
        run.batches.fetch_add(1, Ordering::Relaxed);
        Self(run)
    }
}

impl Drop for XCappedBatch<'_> {
    fn drop(&mut self) {
        self.0.batches.fetch_sub(1, Ordering::Relaxed);
    }
}

/// No NCBI counterpart: the chunks of one wave of a split query, held until the wave ends.
pub(crate) struct XChunkWave<'a>(usize, &'a XCapRun);

impl XChunkWave<'_> {
    pub(crate) fn size(&self) -> usize {
        self.0
    }
}

impl Drop for XChunkWave<'_> {
    fn drop(&mut self) {
        self.1.wave_chunks.fetch_sub(self.0, Ordering::Relaxed);
    }
}

/// No NCBI counterpart: the next wave of a split query under the cap K: K + 1 chunks less the capped
/// batches searched now (the batch itself among them) and the chunks other waves hold, at least
/// one, at most K. Waves that start at once take their chunks one after another, and a wave keeps
/// its chunks until it ends, so a batch that starts later does not take K as well. The counts are
/// those of the run searched on `pool`.
pub(crate) fn chunk_wave<'a>(
    pool: &crate::utils::threading::SearchPool<'a>,
    k: usize,
) -> XChunkWave<'a> {
    let run = XCapRun::of(pool);
    let batches = run.batches.load(Ordering::Relaxed);
    let mut held = run.wave_chunks.load(Ordering::Relaxed);
    loop {
        let size = (k + 1).saturating_sub(batches + held).clamp(1, k);
        match run.wave_chunks.compare_exchange_weak(
            held,
            held + size,
            Ordering::Relaxed,
            Ordering::Relaxed,
        ) {
            Ok(_) => return XChunkWave(size, run),
            Err(now) => held = now,
        }
    }
}

/// No NCBI counterpart: whether a batch of the capped batch flow of the run searched on `pool` is
/// being searched now (every batch of that run then is one).
pub(crate) fn in_capped_batch(pool: &crate::utils::threading::SearchPool<'_>) -> bool {
    XCapRun::of(pool).batches.load(Ordering::Relaxed) > 0
}

/// No NCBI counterpart: batches the capped batch flow may have read and not yet written, under the
/// cap K: four per batch searched at a time.
pub(crate) fn flow_bound(k: usize) -> usize {
    4 * k
}

/// No NCBI counterpart: the capped batch flow's bounds at the cap K, in the order `x_flow` takes
/// them: `flow_bound(k)` batches read and not yet written, a lookahead of one batch, `k` batches
/// searched at a time and `k` places scanning at a time. Live and places are both K: more live
/// batches than K would build the next unit's table and scan it beside the batch end of the one
/// before (its redo and traceback, which hold its matches), as the 2K flow of #1893's first forms
/// did. The batch flow's call site (`native.rs`) and its test read the bounds from here.
pub(crate) fn flow_bounds(k: usize) -> (usize, usize, usize, usize) {
    (flow_bound(k), 1, k, k)
}

thread_local! {
    // No NCBI counterpart: the diagonal table this thread keeps between searches (buffer reuse).
    static X_DIAG: RefCell<Option<Diagonals>> = const { RefCell::new(None) };
}

/// No NCBI counterpart (buffer reuse, `LOSAT_X_BXDIAGKEEP`): a worker's diagonal table, taken on
/// first use from the thread that uses it (the table that thread keeps where its length and window
/// are the chunk's, else a new one) and given back to the thread that drops it.
pub(crate) struct XDiagSlot {
    table: Option<Diagonals>,
    length: usize,
    window: i32,
}

impl XDiagSlot {
    // No NCBI counterpart: buffer reuse only.
    /// A slot for a chunk of `length` letters and `window`; nothing is taken yet.
    pub(crate) fn new(length: usize, window: i32) -> Self {
        Self {
            table: None,
            length,
            window,
        }
    }

    // No NCBI counterpart: buffer reuse only (a new table is `Diagonals::new`, the NCBI port).
    /// The slot's table, taken from this thread on first use.
    pub(crate) fn get(&mut self) -> Result<&mut Diagonals> {
        if self.table.is_none() {
            let kept = X_DIAG.with(|kept| kept.borrow_mut().take());
            self.table = Some(match kept {
                Some(table) if table.x_fits(self.length, self.window) => table,
                // A table of another length is made again in its own allocation.
                Some(mut table) => {
                    table.x_remake(self.length, self.window)?;
                    table
                }
                None => Diagonals::new(self.length, self.window)?,
            });
        }
        Ok(self.table.as_mut().expect("set above"))
    }
}

// No NCBI counterpart: buffer reuse only. A table left while a panic unwinds (written for a
// subject whose `finish_subject` did not run) is dropped, not kept.
impl Drop for XDiagSlot {
    fn drop(&mut self) {
        if let Some(mut table) = self.table.take() {
            // The gapped stage's scratch ends with the unit's preliminary search, as NCBI's
            // `BlastGapAlignStruct` does: the thread does not hold it through the traceback.
            table.x_gapped = None;
            if !std::thread::panicking() {
                let _ = X_DIAG.try_with(|kept| *kept.borrow_mut() = Some(table));
            }
        }
    }
}

/// No NCBI counterpart (buffer reuse): the diagonal table a task of the subject flow runs on: the
/// loop thread's own, a helper's own (made for the chunk), or a helper's thread's (`XDiagSlot`).
pub(crate) enum XScratch<'a> {
    Borrowed(&'a mut Diagonals),
    Owned(Diagonals),
    Slot(XDiagSlot),
}

impl XScratch<'_> {
    // No NCBI counterpart: buffer reuse only.
    /// The task's table.
    pub(crate) fn get(&mut self) -> Result<&mut Diagonals> {
        match self {
            Self::Borrowed(table) => Ok(table),
            Self::Owned(table) => Ok(table),
            Self::Slot(slot) => slot.get(),
        }
    }
}

// No NCBI counterpart: buffer reuse only.
/// The scratches of the gapped stage that wait for a task (`chunk_subjects_on_pool`).
pub(super) type XGappedSpare =
    std::sync::Mutex<Vec<Option<Box<crate::algorithm::blastx::preliminary::XGapped>>>>;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1413
// NCBI scans a chunk's subjects one after another on one diagonal table. Here they are tasks of
// consecutive subjects on the pool, each task on its thread's table (module comment: the table's
// history does not change a subject's computation), and the results are kept in subject order.
/// `search::x_compute_chunk`'s subject loop as tasks of `k` consecutive subjects on the pool
/// (`LOSAT_X_BXUNITCAP`, `chunk_unit_cap`): the subjects with something for the sink, in subject
/// order, or the error of the first subject that failed. `spare` holds the scratches of the gapped
/// stage that no task has now, for the tasks of all the split query's chunks: a task takes one and
/// gives it back, so there are at most as many as threads.
#[allow(clippy::too_many_arguments)]
pub(super) fn chunk_subjects_on_pool(
    (k, spare): (usize, &XGappedSpare),
    subjects: Subjects<'_>,
    batch: &PreparedQueryBatch,
    params: &[ContextParameters],
    options: &ResolvedOptions,
    lookup: &BxLookup,
    xdrop: i32,
    x_containment: bool,
    stop: Stop<'_>,
) -> Result<Vec<(usize, SubjectComputation)>> {
    use rayon::prelude::*;
    // The cap acts only where the workers keep their tables (`unit_cap`, `keeps_tables`).
    let last = batch.contexts.last().expect("BLASTX contexts");
    let length = last.offset + last.length;
    let n = subjects.len();
    // The fused loop's choice for the chunk's table, worked out once for every task (a thread
    // takes tasks of the wave's chunks in turn).
    let ratio = crate::algorithm::blastx::seed::x_seed_diag::x_shared_table_ratio(lookup, options);
    let parts: Vec<Result<Vec<(usize, SubjectComputation)>>> = (0..n.div_ceil(k))
        .into_par_iter()
        .with_max_len(1)
        .map(|task| {
            crate::algorithm::blastx::seed::x_seed_diag::x_take_table_ratio(lookup, ratio);
            let (first, end) = (task * k, n.min((task + 1) * k));
            // The task's subjects read as one block.
            let block = subjects.x_read_range(first, end)?;
            let subjects = subjects.x_with_block(block.as_ref());
            let mut slot = XDiagSlot::new(length, options.window_size);
            let table = slot.get()?;
            table.x_gapped = spare
                .lock()
                .expect("no panic under this lock")
                .pop()
                .flatten();
            let mut kept = Vec::new();
            for oid in first..end {
                let computed = compute_subject_any(
                    subjects,
                    batch,
                    params,
                    options,
                    lookup,
                    table,
                    xdrop,
                    oid,
                    x_containment,
                    stop,
                )?;
                if !computed.is_empty() {
                    kept.push((oid, computed));
                }
            }
            // Back before the slot ends: the slot drops a scratch that is still in the table.
            let scratch = table.x_gapped.take();
            if scratch.is_some() {
                spare
                    .lock()
                    .expect("no panic under this lock")
                    .push(scratch);
            }
            Ok(kept)
        })
        .collect();
    let mut results = Vec::new();
    for part in parts {
        results.extend(part?);
    }
    Ok(results)
}

#[cfg(test)]
#[path = "x_bx_mem_tests.rs"]
mod tests;
