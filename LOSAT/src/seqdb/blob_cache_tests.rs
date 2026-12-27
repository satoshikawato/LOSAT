//! The model of NCBI's cache of released blobs (`BlobCache`, `SeqDb::batch_blobs`), against the
//! batches of the probes of line RG-KB 9b-2 (`K/kb/i9b2/probe/probe3.py`, NCBI BLAST+ 2.17.0 under
//! several allocator settings: a subject that a partly emptied release holds or not changes with
//! the allocator, one of a whole release or of none does not).

use super::{BlobCache, BlobHeld, RELEASED_BLOBS};
use BlobHeld::{Held, Out, Unsure};

/// The batch of subjects `ordinals` (every title posts).
fn batch(cache: &mut BlobCache, ordinals: std::ops::Range<u32>) -> Vec<BlobHeld> {
    let subjects: Vec<(u32, bool)> = ordinals.map(|ordinal| (ordinal, true)).collect();
    cache.batch(&subjects, false)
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

#[test]
fn batches_before_the_model_leave_any_title_that_does_not_post_unsure() {
    let mut cache = BlobCache::default();
    assert_eq!(
        cache.batch(&[(0, true), (1, false)], true),
        vec![Out, Unsure]
    );
    // Ten blobs released after them push out what the batches before held.
    let subjects: Vec<(u32, bool)> = (10..18).map(|ordinal| (ordinal, false)).collect();
    cache.batch(&subjects, true);
    assert_eq!(cache.batch(&[(2, false)], true), vec![Out]);
}

/// The batch of subjects `ordinals` of a run whose formatter keeps its scope (every title posts).
fn kept_batch(cache: &mut BlobCache, ordinals: std::ops::Range<u32>) -> Vec<BlobHeld> {
    let subjects: Vec<(u32, bool)> = ordinals.map(|ordinal| (ordinal, true)).collect();
    cache.batch_kept(&subjects, false)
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

#[test]
fn a_kept_scope_after_batches_before_the_model_leaves_a_new_title_that_does_not_post_unsure() {
    let mut cache = BlobCache::default();
    assert_eq!(
        cache.batch_kept(&[(0, true), (1, false)], true),
        vec![Out, Unsure]
    );
    assert_eq!(
        cache.batch_kept(&[(0, true), (1, false), (2, false)], true),
        vec![Held, Held, Unsure]
    );
}

/// A batch noted (`note`, `note_kept`) leaves the model as the same batch asked about does: runs of
/// batches of 0 to 14 subjects, some repeated, the batches before the last noted in one of the
/// two models.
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
        let (mut asked_kept, mut noted_kept) = (BlobCache::default(), BlobCache::default());
        for _ in 0..=random(5) {
            let reads: Vec<u32> = (0..random(15)).map(|_| random(24)).collect();
            let mut subjects: Vec<(u32, bool)> = Vec::new();
            for &ordinal in &reads {
                if !subjects.contains(&(ordinal, false)) {
                    subjects.push((ordinal, false));
                }
            }
            asked.batch(&subjects, false);
            noted.note(reads.clone());
            asked_kept.batch_kept(&subjects, false);
            noted_kept.note_kept(reads);
        }
        // Batches after them, asked about in both, of every subject and of some again.
        for last in [6..11, 0..24, 3..9] {
            let states = batch(&mut asked, last.clone());
            for state in &states {
                seen[*state as usize] += 1;
            }
            assert_eq!(batch(&mut noted, last.clone()), states);
            assert_eq!(
                kept_batch(&mut noted_kept, last.clone()),
                kept_batch(&mut asked_kept, last)
            );
        }
    }
    assert!(seen.iter().all(|&count| count > 500), "{seen:?}");
}
