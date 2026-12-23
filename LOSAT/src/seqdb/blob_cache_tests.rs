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
// posts as any other (`algorithm::common::database::prefetch_blobs`), so a release that fits is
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
