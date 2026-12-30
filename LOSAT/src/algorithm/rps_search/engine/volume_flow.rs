//! LOSAT_X_RPSVOLFLOW (speed, default on): the units of all volumes of an RPS search as one
//! sequence, volume after volume, which the threads of the run's pool take in order. A thread that
//! finds no unit left in the open volumes opens the next one and goes on, so none waits at a
//! volume's end; with `LOSAT_X_RPSVOLFLOW=0` the same steps run on one volume at a time.
//!
//! The volumes' results are merged in the volumes' order, one volume at a time, by the caller's
//! `merge`: what it does and when it ends the run is what it would do after the search of each
//! volume alone, and nothing of a volume searched ahead shows before the volumes before it are
//! merged. A volume's files close when its last unit has finished.
//!
//! NCBI maps the volumes to its threads before the search, by the sizes of their `.loo` files.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:207-245

use std::collections::BTreeMap;
use std::ops::Range;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, OnceLock};

use super::volume_search::{locked, RpsVolumeSearch, VolumeSearch};
use super::{RpsRun, RpsVolumeResults, RpsWorkers};
use crate::algorithm::rps_search::volumes::ProfileLetters;
use crate::seqdb::rps::RpsVolumeFiles;
use crate::utils::threading::SearchPool;

/// LOSAT_X_RPSVOLFLOW: a strict-set switch (`utils/xswitch.rs`), read once per process.
fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_RPSVOLFLOW"))
}

/// What the opening of a volume gives the flow.
pub(crate) enum RpsVolumeStart<'r> {
    /// The volume's search, set up.
    Search(Box<RpsVolumeTask<'r>>),
    /// No search: the results of a volume whose search is refused (`RpsRun::refused_volume`), or
    /// none where the volume has nothing to search.
    Ended(Option<RpsVolumeResults>),
}

/// An open volume: its run, its files and its search.
pub(crate) struct RpsVolumeTask<'r> {
    run: RpsRun<'r>,
    files: RpsVolumeFiles,
    letters: ProfileLetters<'r>,
    search: RpsVolumeSearch,
}

impl<'r> RpsVolumeStart<'r> {
    /// The search of `run` on the volume `files`, whose profiles' `.psq` letters are `letters`,
    /// or the volume's refusal before the queries' cutoffs.
    pub(crate) fn of(run: RpsRun<'r>, files: RpsVolumeFiles, letters: ProfileLetters<'r>) -> Self {
        match run.set_up_volume(&files) {
            Ok(search) => Self::Search(Box::new(RpsVolumeTask {
                run,
                files,
                letters,
                search,
            })),
            Err(refusal) => Self::Ended(Some(run.refused_volume(refusal))),
        }
    }
}

impl RpsVolumeTask<'_> {
    fn volume(&self) -> VolumeSearch<'_> {
        VolumeSearch {
            run: &self.run,
            files: &self.files,
            letters: &self.letters,
            search: &self.search,
        }
    }
}

/// The caller's opening of the volume at a position of the volumes' order: what `merge` reads of
/// its set-up, and its search. Any thread calls it at any time, so it depends on the position and
/// on values that do not change during the search.
pub(crate) type OpenVolume<'f, 'r, T> = dyn Fn(usize) -> (T, RpsVolumeStart<'r>) + Sync + 'f;

/// The caller's merge of a volume at a position, called once per volume in the volumes' order;
/// false ends the run.
pub(crate) type MergeVolume<'f, T> =
    dyn FnMut(usize, T, Option<RpsVolumeResults>) -> bool + Send + 'f;

/// The search of `volumes` volumes on the threads of `pool`. `units` is the most units that a
/// volume has: the valid contexts of the run's queries.
pub(crate) fn search_volumes<T: Send>(
    volumes: usize,
    units: usize,
    pool: &SearchPool<'_>,
    workers: &RpsWorkers,
    open: &OpenVolume<'_, '_, T>,
    merge: &mut MergeVolume<'_, T>,
) {
    if on() {
        Flow::new(0..volumes, units, workers, open, merge).run(pool);
        return;
    }
    for position in 0..volumes {
        if !Flow::new(position..position + 1, units, workers, open, merge).run(pool) {
            break;
        }
    }
}

struct Flow<'f, 'r, T> {
    open: &'f OpenVolume<'f, 'r, T>,
    merge: Mutex<&'f mut MergeVolume<'f, T>>,
    workers: &'f RpsWorkers,
    units: usize,
    /// The positions of the volumes that this flow searches.
    positions: Range<usize>,
    state: Mutex<FlowState<'r, T>>,
    /// Signalled when a volume has opened, and at the end of the run.
    opened: Condvar,
    /// Whether `merge` ended the run.
    ended: AtomicBool,
}

struct FlowState<'r, T> {
    /// The open volumes that have units left to take, by position.
    open: BTreeMap<usize, Arc<FlowVolume<'r, T>>>,
    /// The position of the next volume to open.
    next: usize,
    /// The volumes that a thread is opening, and the threads that wait for one of them.
    opening: usize,
    waiting: usize,
    /// The volumes searched, not merged yet, by position.
    searched: BTreeMap<usize, (T, Option<RpsVolumeResults>)>,
    /// The position of the next volume to merge, and whether a thread is merging.
    merged: usize,
    merging: bool,
}

struct FlowVolume<'r, T> {
    position: usize,
    set_up: Mutex<Option<T>>,
    task: Box<RpsVolumeTask<'r>>,
}

impl<'f, 'r, T: Send> Flow<'f, 'r, T> {
    fn new(
        positions: Range<usize>,
        units: usize,
        workers: &'f RpsWorkers,
        open: &'f OpenVolume<'f, 'r, T>,
        merge: &'f mut MergeVolume<'f, T>,
    ) -> Self {
        Self {
            open,
            merge: Mutex::new(merge),
            workers,
            units,
            state: Mutex::new(FlowState {
                open: BTreeMap::new(),
                next: positions.start,
                opening: 0,
                waiting: 0,
                searched: BTreeMap::new(),
                merged: positions.start,
                merging: false,
            }),
            positions,
            opened: Condvar::new(),
            ended: AtomicBool::new(false),
        }
    }

    /// Searches and merges the flow's volumes; false where `merge` ended the run.
    fn run(self, pool: &SearchPool<'_>) -> bool {
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        {
            let units = self.positions.len().saturating_mul(self.units);
            let active = pool.threads().min(units);
            if pool.enabled() && active > 1 {
                use rayon::prelude::*;
                pool.install(|| {
                    (0..active)
                        .into_par_iter()
                        .with_max_len(1)
                        .for_each(|_| self.work());
                });
                return !self.has_ended();
            }
        }
        let _ = pool;
        self.work();
        !self.has_ended()
    }

    fn has_ended(&self) -> bool {
        self.ended.load(Ordering::Relaxed)
    }

    /// One thread's part: units of the open volumes, on one scratch of the free list in each,
    /// until no volume is left to open.
    fn work(&self) {
        while let Some(volume) = self.next_volume() {
            let Some(mut unit) = volume.task.search.take_unit() else {
                continue;
            };
            let last = self.workers.with(|scratch| loop {
                if self.has_ended() {
                    break false;
                }
                if volume.task.volume().run_unit(scratch, unit) {
                    break true;
                }
                match volume.task.search.take_unit() {
                    Some(next) => unit = next,
                    None => break false,
                }
            });
            if last {
                self.finished(volume);
            }
        }
    }

    /// The first open volume with a unit left, opening the next one where there is none; `None`
    /// at the end of the flow.
    ///
    /// The volumes that open now will have `units` units each, at most: a thread opens another
    /// one where the threads that want a unit (those that wait and those that open) already take
    /// all of these, else it waits for them. So a run of one short query opens as many volumes at
    /// once as it has threads, and a run of many queries opens one.
    fn next_volume(&self) -> Option<Arc<FlowVolume<'r, T>>> {
        let mut state = locked(&self.state);
        loop {
            if self.has_ended() {
                return None;
            }
            state
                .open
                .retain(|_, volume| volume.task.search.has_units());
            if let Some(volume) = state.open.values().next() {
                return Some(volume.clone());
            }
            if state.next < self.positions.end
                && state.waiting + state.opening >= state.opening.saturating_mul(self.units)
            {
                state = self.open_next(state);
            } else if state.opening > 0 {
                state.waiting += 1;
                state = self
                    .opened
                    .wait(state)
                    .unwrap_or_else(|poisoned| poisoned.into_inner());
                state.waiting -= 1;
            } else {
                return None;
            }
        }
    }

    /// Opens the next volume, with the flow's state free meanwhile.
    fn open_next<'s>(
        &'s self,
        mut state: MutexGuard<'s, FlowState<'r, T>>,
    ) -> MutexGuard<'s, FlowState<'r, T>> {
        /// Ends the opening, also of a volume whose opening panics: no thread waits for it.
        struct Opening<'o, 'f, 'r, T>(&'o Flow<'f, 'r, T>);
        impl<T> Drop for Opening<'_, '_, '_, T> {
            fn drop(&mut self) {
                locked(&self.0.state).opening -= 1;
                self.0.opened.notify_all();
            }
        }
        let position = state.next;
        state.next += 1;
        state.opening += 1;
        drop(state);
        let opening = Opening(self);
        let (set_up, start) = (self.open)(position);
        let ended = match start {
            RpsVolumeStart::Search(task) if task.search.has_units() => {
                let volume = Arc::new(FlowVolume {
                    position,
                    set_up: Mutex::new(Some(set_up)),
                    task,
                });
                locked(&self.state).open.insert(position, volume);
                None
            }
            RpsVolumeStart::Search(task) => {
                Some((set_up, Some(task.search.take_results(&task.run))))
            }
            RpsVolumeStart::Ended(results) => Some((set_up, results)),
        };
        drop(opening);
        if let Some((set_up, results)) = ended {
            self.merge_from(position, set_up, results);
        }
        locked(&self.state)
    }

    /// The volume whose last unit has finished: its results go to the merge, its files close (the
    /// threads that took its last units have left them, or leave them now).
    fn finished(&self, volume: Arc<FlowVolume<'r, T>>) {
        let position = volume.position;
        let results = volume.task.search.take_results(&volume.task.run);
        let set_up = locked(&volume.set_up)
            .take()
            .expect("a volume finishes once");
        locked(&self.state).open.remove(&position);
        drop(volume);
        self.merge_from(position, set_up, Some(results));
    }

    /// Keeps the results of the volume at `position` and merges the volumes that follow the last
    /// one merged, unless another thread is merging: that one goes on with these.
    fn merge_from(&self, position: usize, set_up: T, results: Option<RpsVolumeResults>) {
        let mut state = locked(&self.state);
        state.searched.insert(position, (set_up, results));
        if state.merging || self.has_ended() {
            return;
        }
        state.merging = true;
        loop {
            let position = state.merged;
            let Some((set_up, results)) = state.searched.remove(&position) else {
                break;
            };
            drop(state);
            let go_on = (*locked(&self.merge))(position, set_up, results);
            state = locked(&self.state);
            state.merged += 1;
            if !go_on {
                self.ended.store(true, Ordering::Relaxed);
                self.opened.notify_all();
                break;
            }
        }
        state.merging = false;
    }
}
