//! The model of NCBI's cache of released blobs (`BlobCache`, `SeqDb::batch_blobs`), against the
//! batches of the probes of line RG-KB 9b-2 (`K/kb/i9b2/probe/probe3.py`, NCBI BLAST+ 2.17.0 under
//! several allocator settings: a subject that a partly emptied release holds or not changes with
//! the allocator, one of a whole release or of none does not).

use super::{BlobCache, BlobHeld, RELEASED_BLOBS};
use BlobHeld::{Held, Out, Unsure};

/// The batch of subjects `ordinals`.
fn batch(cache: &mut BlobCache, ordinals: std::ops::Range<u32>) -> Vec<BlobHeld> {
    cache.batch(&ordinals.collect::<Vec<_>>())
}

#[test]
fn a_release_that_fits_is_held_whole() {
    let mut cache = BlobCache::default();
    assert_eq!(batch(&mut cache, 0..6), vec![Out; 6]);
    assert_eq!(batch(&mut cache, 0..6), vec![Held; 6]);
    // Held again, the subjects are the last release's alone.
    assert_eq!(batch(&mut cache, 6..10), vec![Out; 4]);
    assert_eq!(batch(&mut cache, 0..6), vec![Held; 6]);
}

#[test]
fn a_release_partly_pushed_out_is_unsure() {
    // probe3 `aba`: families A (6), B (5), A: the release of B pushes one of A out.
    let mut cache = BlobCache::default();
    batch(&mut cache, 0..6);
    assert_eq!(batch(&mut cache, 6..11), vec![Out; 5]);
    assert_eq!(batch(&mut cache, 0..6), vec![Unsure; 6]);
    // `bac` (B, A, C) and `acb` (A, C, B): the third batch's subjects were never loaded.
    let mut cache = BlobCache::default();
    batch(&mut cache, 6..11);
    batch(&mut cache, 0..6);
    assert_eq!(batch(&mut cache, 11..14), vec![Out; 3]);
    let mut cache = BlobCache::default();
    batch(&mut cache, 0..6);
    batch(&mut cache, 11..14);
    assert_eq!(batch(&mut cache, 6..11), vec![Out; 5]);
    // `manymb`: a batch of more than the cache keeps leaves some of itself.
    let mut cache = BlobCache::default();
    let big = u32::try_from(RELEASED_BLOBS).unwrap() + 12;
    batch(&mut cache, 0..big);
    assert_eq!(
        batch(&mut cache, big - 2..big + 2),
        vec![Unsure, Unsure, Out, Out]
    );
}

#[test]
fn a_release_pushed_out_whole_is_out() {
    let mut cache = BlobCache::default();
    batch(&mut cache, 0..6);
    batch(&mut cache, 6..10);
    // A (6) and B (4) fill the cache; C (10) pushes them all out.
    assert_eq!(batch(&mut cache, 10..20), vec![Out; 10]);
    assert_eq!(batch(&mut cache, 0..10), vec![Out; 10]);
    // A partly pushed out leaves at the release that pushes out what is left of it.
    let mut cache = BlobCache::default();
    batch(&mut cache, 0..6);
    batch(&mut cache, 6..11);
    batch(&mut cache, 20..24);
    assert_eq!(batch(&mut cache, 0..1), vec![Unsure]);
    let mut cache = BlobCache::default();
    batch(&mut cache, 0..6);
    batch(&mut cache, 6..11);
    batch(&mut cache, 20..25);
    assert_eq!(batch(&mut cache, 0..1), vec![Out]);
}

// The audit of PR #2201 (case A, 2026-12-23): the model meets the batches before any title that
// posts as any other (`SeqDb::prefetch_blobs`), so a release that fits is
// held whole in the batch that meets the first such title, and one of more than the cache keeps
// (row `db.tchar.blastp.slot.r6t`: OID 258 with ten others) is unsure.
#[test]
fn a_release_before_the_first_title_that_posts_is_known() {
    let mut cache = BlobCache::default();
    assert_eq!(cache.batch(&[258]), vec![Out]);
    assert_eq!(cache.batch(&[2, 258]), vec![Out, Held]);
    let mut cache = BlobCache::default();
    let eleven: Vec<u32> = [258].into_iter().chain(4..14).collect();
    assert_eq!(cache.batch(&eleven), vec![Out; 11]);
    assert_eq!(cache.batch(&[2, 258]), vec![Out, Unsure]);
}

/// The batch of subjects `ordinals` of a run whose formatter keeps its scope.
fn kept_batch(cache: &mut BlobCache, ordinals: std::ops::Range<u32>) -> Vec<BlobHeld> {
    cache.batch_kept(&ordinals.collect::<Vec<_>>())
}

#[test]
fn a_kept_scope_holds_every_subject_loaded_before() {
    let mut cache = BlobCache::default();
    assert_eq!(kept_batch(&mut cache, 0..6), vec![Out; 6]);
    // More than the cache of released blobs holds: the scope still holds them all.
    assert_eq!(kept_batch(&mut cache, 6..20), vec![Out; 14]);
    assert_eq!(kept_batch(&mut cache, 0..1), vec![Held]);
    assert_eq!(kept_batch(&mut cache, 18..22), vec![Held, Held, Out, Out]);
}

// A load of a sequence that LOSAT cannot name may have pushed out any blob, or hold any.
#[test]
fn a_load_that_cannot_be_named_leaves_no_blob_known() {
    let mut cache = BlobCache {
        unsure: true,
        ..Default::default()
    };
    assert_eq!(batch(&mut cache, 0..2), vec![Unsure; 2]);
    // Nor does a batch that fills the cache.
    cache.prefetch(&(20..40).collect::<Vec<_>>());
    assert_eq!(batch(&mut cache, 0..2), vec![Unsure; 2]);
    assert_eq!(kept_batch(&mut cache, 0..2), vec![Unsure; 2]);
    assert!(cache.releases.is_empty());
}

/// The model as it was where each batch's reads were walked for it: the distinct ones of `reads`,
/// each release a set, every subject asked.
#[derive(Default)]
struct Walked(Vec<(std::collections::BTreeSet<u32>, usize, bool)>);

impl Walked {
    fn batch(&mut self, reads: &[u32]) -> Vec<BlobHeld> {
        let mut seen = std::collections::BTreeSet::new();
        let subjects = reads.iter().copied().filter(|&read| seen.insert(read));
        let mut states = Vec::new();
        for ordinal in subjects.collect::<Vec<_>>() {
            let holds = |release: &&mut (std::collections::BTreeSet<u32>, usize, bool)| {
                release.0.contains(&ordinal)
            };
            states.push(match self.0.iter_mut().find(holds) {
                None => Out,
                Some((subjects, kept, whole)) => {
                    subjects.remove(&ordinal);
                    *kept = if *whole {
                        *kept - 1
                    } else {
                        (*kept).min(subjects.len())
                    };
                    [Unsure, Held][usize::from(*whole)]
                }
            });
        }
        self.0.retain(|(subjects, ..)| !subjects.is_empty());
        self.0.push((seen.clone(), seen.len(), true));
        let kept: usize = self.0.iter().map(|&(_, kept, _)| kept).sum();
        let mut excess = kept.saturating_sub(RELEASED_BLOBS);
        while excess > 0 {
            let (_, kept, whole) = &mut self.0[0];
            let dropped = excess.min(*kept);
            *kept -= dropped;
            *whole = false;
            excess -= dropped;
            if *kept == 0 {
                self.0.remove(0);
            }
        }
        states
    }

    fn assert_is(&self, cache: &BlobCache) {
        let releases = cache.releases.iter().map(|release| {
            let subjects = release.listed.iter().chain(&release.subjects);
            (subjects.copied().collect(), release.kept, release.whole)
        });
        assert_eq!(self.0, releases.collect::<Vec<_>>());
    }
}

// The model takes a batch's distinct subjects from the reader of its titles, walks no reads and
// asks no release before one that fills the cache: its state after each batch, and its answers to
// a batch whose loads post, are those of the model that walked every read.
#[test]
fn a_batch_of_repeated_reads_leaves_the_state_of_its_distinct_subjects() {
    use crate::algorithm::common::database::BatchSubjects;
    let (mut asked, mut filled) = (0, 0);
    for seed in 0..64u32 {
        let (mut cache, mut walked) = (BlobCache::default(), Walked::default());
        let mut state = seed.wrapping_mul(0x9E37_79B9) | 1;
        let mut next = |below: u32| {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            state % below
        };
        for _ in 0..40 {
            // 0 to 23 reads of up to 6, 12 or 24 subjects, some one after the other.
            let (reads, subjects) = (next(24), 6 << next(3));
            let reads: Vec<u32> = (0..reads)
                .flat_map(|_| vec![next(subjects); 1 + next(3) as usize])
                .collect();
            let distinct = BatchSubjects::of(reads.iter().copied());
            let states = walked.batch(&reads);
            if next(4) == 0 {
                asked += usize::from(states.contains(&Held) && states.contains(&Unsure));
                assert_eq!(cache.batch(distinct.listed()), states);
            } else {
                filled += usize::from(distinct.listed().len() >= RELEASED_BLOBS);
                cache.prefetch(distinct.listed());
            }
            walked.assert_is(&cache);
        }
    }
    assert!(asked > 0 && filled > 0, "{asked} {filled}");
}

/// A batch noted (`prefetch`) leaves the model as the same batch asked about does: runs of batches of
/// 0 to 14 subjects, the batches before the last noted in one of the two models.
#[test]
fn a_noted_batch_leaves_the_caches_as_one_asked_about() {
    let mut state = 1u32;
    let mut random = |below: u32| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        (state >> 16) % below
    };
    let mut seen = [0; 3];
    for _ in 0..2_000 {
        let (mut asked, mut noted) = (BlobCache::default(), BlobCache::default());
        for _ in 0..=random(5) {
            let reads: Vec<u32> = (0..random(15)).map(|_| random(24)).collect();
            let mut subjects: Vec<u32> = Vec::new();
            for &ordinal in &reads {
                if !subjects.contains(&ordinal) {
                    subjects.push(ordinal);
                }
            }
            asked.batch(&subjects);
            noted.prefetch(&subjects);
        }
        // Batches after them, asked about in both, of every subject and of some again.
        for last in [6..11, 0..24, 3..9] {
            let states = batch(&mut asked, last.clone());
            for state in &states {
                seen[*state as usize] += 1;
            }
            assert_eq!(batch(&mut noted, last), states);
        }
    }
    assert!(seen.iter().all(|&count| count > 500), "{seen:?}");
}
