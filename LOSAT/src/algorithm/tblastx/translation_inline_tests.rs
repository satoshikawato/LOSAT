use super::*;

/// `translate_frame_into` (and `frame_length`) against `generate_frames`: each frame's
/// residues, appended after what `out` holds, and length, and no frame (`out` unchanged) where
/// `generate_frames` makes none (also frames 0, 4 and -4), for every length up to 40 and a long
/// sequence, with every byte the readers give (IUPAC letters, `-`, both cases), under two codes.
#[test]
fn translate_frame_into_is_the_frame_of_generate_frames() {
    let letters = b"ACGTMRSVWYHKDBN-acgtmrsvwyhkdbn";
    let mut state = 7u64;
    let mut sequence = |length: usize| -> Vec<u8> {
        (0..length)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                let draw = (state >> 33) as usize;
                // mostly unambiguous bases, so stop codons and ordinary residues occur
                if draw.is_multiple_of(4) {
                    letters[draw / 4 % letters.len()]
                } else {
                    b"ACGTacgt"[draw / 4 % 8]
                }
            })
            .collect()
    };
    let mut compared = 0;
    for id in [1, 4] {
        let code = GeneticCode::try_from_id(id).unwrap();
        let residues = x_codon_residues(&code);
        for length in (0..=40).chain([3_001]) {
            let seq = sequence(length);
            let frames = generate_frames(&seq, &code);
            for frame in [1, 2, 3, -1, -2, -3, 0, 4, -4] {
                let expected = frames
                    .iter()
                    .find(|candidate| candidate.frame == frame)
                    .map(|candidate| candidate.aa_seq[1..1 + candidate.aa_len].to_vec());
                let mut out = b"kept".to_vec();
                let got = translate_frame_into(&seq, frame, &residues, &mut out);
                assert_eq!(got, frame_length(length, frame), "{length} {frame}");
                assert_eq!(got, expected.as_ref().map(Vec::len), "{length} {frame}");
                assert_eq!(&out[..4], b"kept", "{length} {frame}");
                assert_eq!(
                    out[4..],
                    expected.clone().unwrap_or_default()[..],
                    "{length} {frame}"
                );
                compared += usize::from(expected.is_some());
            }
        }
    }
    // lengths 3 and 4 have two and four frames, 5 to 40 and 3,001 all six
    assert_eq!(compared, 2 * (2 + 4 + 6 * 36 + 6));
}

/// `x_frames_in_windows` against `generate_frames`: every field of every frame.
fn assert_same_frames(seq: &[u8], window: usize, code: &GeneticCode) {
    let expected = generate_frames(seq, code);
    let mut fills: Vec<(usize, usize)> = Vec::new();
    let got = x_frames_in_windows(
        seq.len(),
        window,
        &mut |from, out| {
            fills.push((from, out.len()));
            out.copy_from_slice(&seq[from..from + out.len()]);
        },
        code,
    );
    assert_eq!(
        got.len(),
        expected.len(),
        "len {} window {window}",
        seq.len()
    );
    for (g, e) in got.iter().zip(&expected) {
        assert_eq!(g.frame, e.frame);
        assert_eq!(
            g.aa_seq,
            e.aa_seq,
            "frame {} len {} window {window}",
            e.frame,
            seq.len()
        );
        assert!(g.aa_seq_nomask.is_none() && e.aa_seq_nomask.is_none());
        assert_eq!(g.aa_len, e.aa_len);
        assert_eq!(g.orig_len, e.orig_len);
        assert!(g.seg_masks.is_empty() && e.seg_masks.is_empty());
    }
    // The windows cover the letters once, in order.
    let mut next = 0;
    for (from, n) in fills {
        assert_eq!(from, next);
        assert!(n > 0);
        next += n;
    }
    assert_eq!(next, seq.len());
}

#[test]
fn the_mask_letters_have_their_masks() {
    for (mask, &letter) in X_MASK_LETTERS.iter().enumerate() {
        assert_eq!(crate::utils::genetic_code::base_mask(letter) as usize, mask);
    }
}

#[test]
fn frames_in_windows_are_the_frames_of_the_letters() {
    // Letters of both cases, every IUPAC code, U, a gap and bytes that are not letters.
    let alphabet = b"ACGTACGTACGTacgtNnRYKMSWBDHVrykmswbdhvUu-*X.";
    let mut state: u64 = 0x2545_f491_4f6c_dd1d;
    let mut letter = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        alphabet[(state % alphabet.len() as u64) as usize]
    };
    let codes = [1u8, 2, 4, 11];
    for len in (0..40).chain([95, 96, 97, 98, 99, 100, 101, 1000, 3001]) {
        let seq: Vec<u8> = (0..len).map(|_| letter()).collect();
        for window in [1, 2, 3, 4, 5, 7, 32, 33, 34, 100, X_FRAME_WINDOW] {
            for &id in &codes {
                assert_same_frames(&seq, window, &GeneticCode::from_id(id));
            }
        }
    }
    let long: Vec<u8> = (0..2 * X_FRAME_WINDOW + 5).map(|_| letter()).collect();
    assert_same_frames(&long, X_FRAME_WINDOW, &GeneticCode::from_id(1));
}

#[test]
fn test_generate_frames() {
    let code = GeneticCode::from_id(1);
    let seq = b"ATGCGATCGATCGATCG";
    let frames = generate_frames(seq, &code);

    // Should generate up to 6 frames
    assert!(frames.len() <= 6);

    // Check that frames have valid frame numbers and sentinel structure
    for frame in &frames {
        assert!(frame.frame >= -3 && frame.frame <= 3 && frame.frame != 0);
        assert_eq!(frame.orig_len, seq.len());
        // Check sentinels
        assert_eq!(frame.aa_seq[0], SENTINEL_BYTE);
        assert_eq!(frame.aa_seq[frame.aa_seq.len() - 1], SENTINEL_BYTE);
        // Check aa_len matches actual amino acids
        assert_eq!(frame.aa_len, frame.aa_seq.len() - 2);
    }
}

#[test]
fn test_sentinel_positions() {
    let code = GeneticCode::from_id(1);
    let seq = b"ATGATGATGATG"; // 4 codons = 4 amino acids
    let frames = generate_frames(seq, &code);

    let frame = &frames[0]; // Frame 1
                            // aa_seq should be: [SENTINEL(0), aa0, aa1, aa2, aa3, SENTINEL(0)]
    assert_eq!(frame.aa_seq.len(), 6); // 4 AAs + 2 sentinels
    assert_eq!(frame.aa_len, 4);
    assert_eq!(frame.aa_seq[0], SENTINEL_BYTE);
    assert_eq!(frame.aa_seq[5], SENTINEL_BYTE);
    // Middle positions should be valid amino acids (not sentinels)
    // Note: NCBISTDAA encodes actual AAs as 1-27, so they are never 0
    for i in 1..5 {
        assert_ne!(frame.aa_seq[i], SENTINEL_BYTE);
    }
}

#[test]
fn test_ncbistdaa_encoding() {
    use crate::utils::matrix::ncbistdaa;

    let code = GeneticCode::from_id(1);
    // ATG = Met (M), NCBISTDAA M = 12
    let seq = b"ATG";
    let frames = generate_frames(seq, &code);
    let frame = &frames[0];
    assert_eq!(frame.aa_seq[1], ncbistdaa::M);

    // TAA = Stop (*), NCBISTDAA * = 25
    let seq_stop = b"TAA";
    let frames_stop = generate_frames(seq_stop, &code);
    let frame_stop = &frames_stop[0];
    assert_eq!(frame_stop.aa_seq[1], ncbistdaa::STOP);
}

/// LOSAT_X_TBXFRAMEPAR: `x_frames_on_pool` (windows of `window` codon starts on the threads of
/// `pool`) against `x_frames_in_windows` (the one pass of `=0`, windows of `window` letters):
/// every field of every frame (bytes with both sentinels, lengths, frame numbers and order), and
/// the windows' fills: window w reads the letters from w * window, its codon starts and the two
/// letters after the last of them, each window once.
fn assert_pool_frames(seq: &[u8], window: usize, id: u8, pool: &SearchPool<'_>) {
    let what = format!("len {} window {window} code {id}", seq.len());
    let code = &GeneticCode::from_id(id);
    let expected = x_frames_in_windows(
        seq.len(),
        window,
        &mut |from, out| out.copy_from_slice(&seq[from..from + out.len()]),
        code,
    );
    let fills = std::sync::Mutex::new(Vec::new());
    let got = x_frames_on_pool(
        seq.len(),
        window,
        &|from: usize, out: &mut [u8]| {
            fills.lock().unwrap().push((from, out.len()));
            out.copy_from_slice(&seq[from..from + out.len()]);
        },
        code,
        pool,
        &mut Vec::new(),
    );
    assert_eq!(got.len(), expected.len(), "{what}");
    for (g, e) in got.iter().zip(&expected) {
        assert_eq!(g.frame, e.frame, "{what}");
        assert_eq!(g.aa_seq, e.aa_seq, "frame {} {what}", e.frame);
        assert!(g.aa_seq_nomask.is_none() && e.aa_seq_nomask.is_none());
        assert_eq!(g.aa_len, e.aa_len, "{what}");
        assert_eq!(g.orig_len, e.orig_len, "{what}");
        assert!(g.seg_masks.is_empty() && e.seg_masks.is_empty());
    }
    let mut fills = fills.into_inner().unwrap();
    fills.sort_unstable();
    let starts = seq.len().saturating_sub(2);
    let want: Vec<(usize, usize)> = (0..starts.div_ceil(window))
        .map(|w| (w * window, window.min(starts - w * window) + 2))
        .collect();
    assert_eq!(fills, want, "{what}");
}

/// LOSAT_X_TBXFRAMEPAR: `x_translate_codons`, which reads the two residues of a codon from one
/// table read per letter (`x_codon_words`), gives the residues of `codon_to_aa_ncbistdaa` for the
/// codon and for its reverse complement (`complement`), for every byte at each of the three places
/// of a codon with a letter of every mask at the other two, in genetic codes 1, 2, 4 and 11.
#[test]
fn codon_words_give_the_residues_of_every_byte() {
    let mut letters = Vec::new();
    for place in 0..3 {
        for byte in 0..=255u8 {
            for &a in &X_MASK_LETTERS {
                for &b in &X_MASK_LETTERS {
                    let mut codon = [a, b, b];
                    codon[2] = codon[place];
                    codon[place] = byte;
                    letters.extend(codon);
                }
            }
        }
    }
    let count = letters.len() / 3;
    for id in [1, 2, 4, 11] {
        let code = GeneticCode::from_id(id);
        let (mut forward, mut reverse) = (vec![0u8; count], vec![0u8; count]);
        x_translate_codons(
            &letters,
            &mut forward,
            &mut reverse,
            &x_codon_residues(&code),
            x_codon_words(),
        );
        for (k, codon) in letters.chunks_exact(3).enumerate() {
            let what = format!("codon {codon:?} code {id}");
            assert_eq!(forward[k], codon_to_aa_ncbistdaa(codon, &code), "{what}");
            let complements = [codon[2], codon[1], codon[0]].map(complement);
            assert_eq!(
                reverse[count - 1 - k],
                codon_to_aa_ncbistdaa(&complements, &code),
                "reverse of {what}"
            );
        }
    }
}

/// Letters of both cases, every IUPAC code, `U`, a gap, bytes that are not letters, and runs of
/// `N` (1 to 40 letters) among mostly unambiguous bases.
fn letters_with_runs(state: &mut u64, len: usize) -> Vec<u8> {
    let alphabet = b"ACGTACGTACGTacgtNnRYKMSWBDHVrykmswbdhvUu-*X.";
    let mut next = || {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        *state
    };
    let mut seq = Vec::with_capacity(len);
    while seq.len() < len {
        let draw = next();
        if draw % 50 == 0 {
            let run = (draw / 50 % 40 + 1) as usize;
            seq.extend(std::iter::repeat_n(b'N', run.min(len - seq.len())));
        } else {
            seq.push(alphabet[(draw / 50 % alphabet.len() as u64) as usize]);
        }
    }
    seq
}

/// LOSAT_X_TBXFRAMEPAR: the frames of the pool form are those of the one pass, for lengths 0 to
/// 10 and the lengths around one, two and three windows' borders (w * window - 3 to
/// w * window + 3), small windows and `X_FRAME_WINDOW`, genetic codes 1, 4 and 11, on the pool of a
/// one-thread search (the windows on this thread) and on a pool of three threads.
#[test]
fn frames_on_the_pool_are_the_frames_of_the_one_pass() {
    let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
    let mut lengths: Vec<(usize, usize)> = Vec::new();
    for window in [1, 2, 3, 4, 5, 7, 32, 33] {
        lengths.extend((0..=10).map(|len| (len, window)));
        for w in 1..=3 {
            lengths
                .extend(((w * window).saturating_sub(3)..=w * window + 3).map(|len| (len, window)));
        }
    }
    let seqs: Vec<(Vec<u8>, usize)> = lengths
        .into_iter()
        .map(|(len, window)| (letters_with_runs(&mut state, len), window))
        .collect();
    let long: Vec<Vec<u8>> = [-3isize, -1, 0, 2, 3]
        .into_iter()
        .map(|d| letters_with_runs(&mut state, (2 * X_FRAME_WINDOW).saturating_add_signed(d)))
        .collect();
    let run = |pool: &SearchPool<'_>| {
        for id in [1, 4, 11] {
            for (seq, window) in &seqs {
                assert_pool_frames(seq, *window, id, pool);
            }
        }
        for seq in &long {
            assert_pool_frames(seq, X_FRAME_WINDOW, 1, pool);
        }
    };
    run(&SearchPool::x_serial(crate::utils::stop::Stop::NONE));
    #[cfg(feature = "parallel")]
    crate::utils::threading::with_search_pool(3, "tblastx", |pool| {
        run(pool);
        Ok(())
    })
    .unwrap();
}

/// LOSAT_X_TBXFRAMEPAR: with threads, the windows are translated by the threads of the search
/// pool, and by more than one of them: the fill of each window (called once per window) sees a
/// rayon worker of a pool of three threads, and the windows are spread over at least two workers.
/// (Each fill waits until a second worker has filled (`Signal`; the first that waits a minute in
/// vain ends all waiting), so that the spread does not depend on the scheduler; windows on one
/// thread have no second worker, and fail after that minute.) On the pool of one thread, the
/// fills run on this thread, which is no rayon worker.
#[cfg(feature = "parallel")]
#[test]
fn windows_run_on_the_pool_threads() {
    use crate::utils::thread_wait_tests::Signal;
    use std::collections::BTreeSet;
    use std::sync::atomic::{AtomicUsize, Ordering};

    let mut state: u64 = 0x2545_f491_4f6c_dd1d;
    let seq = letters_with_runs(&mut state, 32 * 8 + 5);
    let code = GeneticCode::from_id(1);
    let expected = generate_frames(&seq, &code);
    let windows = (seq.len() - 2).div_ceil(32);
    let same = |got: &[OwnedFrame]| {
        assert_eq!(got.len(), expected.len());
        for (g, e) in got.iter().zip(&expected) {
            assert_eq!(
                (g.frame, &g.aa_seq, g.aa_len),
                (e.frame, &e.aa_seq, e.aa_len)
            );
        }
    };
    crate::utils::threading::with_search_pool(3, "tblastx", |pool| {
        let calls = AtomicUsize::new(0);
        let in_pool_of_three = AtomicUsize::new(0);
        let workers = Signal::<BTreeSet<usize>>::default();
        let fill = |from: usize, out: &mut [u8]| {
            calls.fetch_add(1, Ordering::SeqCst);
            if let Some(index) = rayon::current_thread_index() {
                workers.update(|workers| {
                    workers.insert(index);
                });
                if rayon::current_num_threads() == 3 {
                    in_pool_of_three.fetch_add(1, Ordering::SeqCst);
                }
            }
            workers.wait_until(|workers| workers.len() >= 2);
            out.copy_from_slice(&seq[from..from + out.len()]);
        };
        same(&x_frames_on_pool(
            seq.len(),
            32,
            &fill,
            &code,
            pool,
            &mut Vec::new(),
        ));
        assert_eq!(calls.load(Ordering::SeqCst), windows);
        assert_eq!(
            in_pool_of_three.load(Ordering::SeqCst),
            windows,
            "every window is filled by a worker of the 3-thread pool"
        );
        let spread = workers.read(BTreeSet::clone);
        assert!(
            !workers.gave_up() && spread.len() >= 2 && spread.iter().all(|&index| index < 3),
            "workers {spread:?}"
        );
        Ok(())
    })
    .unwrap();
    for threads in [1, 0] {
        let on_workers = AtomicUsize::new(0);
        let fill = |from: usize, out: &mut [u8]| {
            if rayon::current_thread_index().is_some() {
                on_workers.fetch_add(1, Ordering::SeqCst);
            }
            out.copy_from_slice(&seq[from..from + out.len()]);
        };
        if threads == 1 {
            crate::utils::threading::with_search_pool(1, "tblastx", |pool| {
                same(&x_frames_on_pool(
                    seq.len(),
                    32,
                    &fill,
                    &code,
                    pool,
                    &mut Vec::new(),
                ));
                Ok(())
            })
            .unwrap();
        } else {
            same(&x_frames_on_pool(
                seq.len(),
                32,
                &fill,
                &code,
                &SearchPool::x_serial(crate::utils::stop::Stop::NONE),
                &mut Vec::new(),
            ));
        }
        assert_eq!(on_workers.load(Ordering::SeqCst), 0, "threads {threads}");
    }
}

/// LOSAT_X_TBXFRAMEPAR with several subjects (LOSAT_X_TBXBOARD): in the subject loop of a pool of
/// three threads, the windows of each of two subjects are translated by at least two threads. The
/// thread without a subject takes items from the board only (`XBoard::help`), as does one whose
/// subject has ended, so windows given to the pool as jobs would find no second thread: each fill
/// waits for one (`Signal`, as in `windows_run_on_the_pool_threads`), and would fail after a minute.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn windows_of_the_subjects_of_a_loop_run_on_its_threads() {
    use crate::algorithm::tblastx::x_work_board::enter;
    use crate::utils::thread_wait_tests::Signal;
    use std::collections::BTreeSet;
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
    use std::sync::OnceLock;

    let mut state: u64 = 0x5851_f42d_4c95_7f2d;
    let seqs = [32 * 6 + 5, 32 * 9 + 1].map(|len| letters_with_runs(&mut state, len));
    let code = GeneticCode::from_id(1);
    let workers: [Signal<BTreeSet<usize>>; 2] = Default::default();
    let made: [OnceLock<Vec<OwnedFrame>>; 2] = Default::default();
    crate::utils::threading::with_search_pool(3, "tblastx", |pool| {
        let board = XBoard::default();
        let batch = board.batch(seqs.len(), pool.threads());
        let next = AtomicUsize::new(0);
        pool.install(|| {
            rayon::broadcast(|_| {
                loop {
                    let s = next.fetch_add(1, Ordering::SeqCst);
                    let Some(seq) = seqs.get(s) else {
                        break;
                    };
                    let _entered = enter(&board, &batch);
                    let fill = |from: usize, out: &mut [u8]| {
                        let index = rayon::current_thread_index().expect("a thread of the pool");
                        workers[s].update(|workers| workers.insert(index));
                        workers[s].wait_until(|workers| workers.len() >= 2);
                        out.copy_from_slice(&seq[from..from + out.len()]);
                    };
                    let frames =
                        x_frames_on_pool(seq.len(), 32, &fill, &code, pool, &mut Vec::new());
                    assert!(made[s].set(frames).is_ok(), "a subject is taken once");
                    batch.close_without_units(s);
                }
                board.help(&batch, &AtomicBool::new(false));
            });
        });
        board.end_batch(&batch);
        Ok(())
    })
    .unwrap();
    for ((seq, made), workers) in seqs.iter().zip(made).zip(&workers) {
        let made = made.into_inner().expect("every subject ran");
        let expected = generate_frames(seq, &code);
        assert_eq!(made.len(), expected.len());
        for (got, want) in made.iter().zip(&expected) {
            assert_eq!((got.frame, &got.aa_seq), (want.frame, &want.aa_seq));
        }
        let spread = workers.read(BTreeSet::clone);
        assert!(
            !workers.gave_up() && spread.len() >= 2,
            "workers {spread:?}"
        );
    }
}

/// LOSAT_X_TBXPACKXLATE: the frames that the windows make of 2-bit bases from their bytes, and
/// from their letters (`=0`), are those of the one pass over the letters: every field of every
/// frame.
fn assert_packed_frames(
    packed: &[u8],
    len: usize,
    window: usize,
    code: &GeneticCode,
    pool: &SearchPool<'_>,
) {
    let view = PackedRef::x_stored(packed, len, &[]);
    let bases = &mut |from: usize, out: &mut [u8]| view.bases_into(from, out);
    let expected = x_frames_in_windows(len, X_FRAME_WINDOW, bases, code);
    for direct in [true, false] {
        let what = format!(
            "len {len} of {} bytes, window {window}, code {}, direct {direct}",
            packed.len(),
            code.id()
        );
        let got = x_frames_on_pool(
            len,
            window,
            &XStoredBases { view, direct },
            code,
            pool,
            &mut Vec::new(),
        );
        assert_eq!(got.len(), expected.len(), "{what}");
        for (g, e) in got.iter().zip(&expected) {
            assert_eq!(
                (g.frame, &g.aa_seq, g.aa_len, g.orig_len),
                (e.frame, &e.aa_seq, e.aa_len, e.orig_len),
                "{what}"
            );
            assert!(
                g.aa_seq_nomask.is_none() && g.seg_masks.is_empty(),
                "{what}"
            );
        }
    }
}

/// LOSAT_X_TBXPACKXLATE: `assert_packed_frames` for every genetic code with every length up to 400
/// bases and the lengths around the steps of the loops (24, 48, 96 and 192 bases) in windows of 12, 60,
/// 96, 204 and 252 codon starts (the last two hold a step of 64 codons in every phase), and for codes 1, 4 and 11 around one and two windows of `X_FRAME_WINDOW`; of
/// random bytes that end with the last base or go on after it, on a pool of one and of four threads.
#[test]
fn packed_windows_give_the_frames_of_the_letters() {
    let mut state = 11u64;
    let mut bytes = |count: usize| -> Vec<u8> {
        (0..count)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                (state >> 33) as u8
            })
            .collect()
    };
    let mut lengths: Vec<usize> = (0..=400).collect();
    for step in [24usize, 48, 96, 192] {
        lengths.extend((5..=12).flat_map(|k| k * step - 3..=k * step + 3));
    }
    lengths.sort_unstable();
    lengths.dedup();
    let mut subject = |len: usize, after: usize| (bytes(len.div_ceil(4) + after), len);
    let short: Vec<(Vec<u8>, usize)> = lengths
        .iter()
        .flat_map(|&len| [0, 40].map(|after| (len, after)))
        .map(|(len, after)| subject(len, after))
        .collect();
    let long: Vec<(Vec<u8>, usize)> = [X_FRAME_WINDOW, 2 * X_FRAME_WINDOW]
        .into_iter()
        .flat_map(|len| len - 3..=len + 5)
        .map(|len| subject(len, len % 2 * 9))
        .collect();
    let codes: Vec<GeneticCode> = (0..=u8::MAX)
        .filter_map(|id| GeneticCode::try_from_id(id).ok())
        .collect();
    assert_eq!(codes.len(), 27);
    let run = |pool: &SearchPool<'_>| {
        for code in &codes {
            for (i, (packed, len)) in short.iter().enumerate() {
                assert_packed_frames(packed, *len, [12, 60, 96, 204, 252][i % 5], code, pool);
            }
        }
        for id in [1, 4, 11] {
            for (packed, len) in &long {
                let code = GeneticCode::from_id(id);
                assert_packed_frames(packed, *len, X_FRAME_WINDOW, &code, pool);
            }
        }
    };
    run(&SearchPool::x_serial(crate::utils::stop::Stop::NONE));
    #[cfg(feature = "parallel")]
    crate::utils::threading::with_search_pool(4, "tblastx", |pool| {
        run(pool);
        Ok(())
    })
    .unwrap();
}

/// A window of packed bases that does not start at a byte and at class 0 is refused.
#[test]
#[should_panic(expected = "a window of packed bases starts at a byte")]
fn a_packed_window_is_a_multiple_of_twelve() {
    let view = PackedRef::x_stored(&[0x1b; 8], 32, &[]);
    let bases = XStoredBases { view, direct: true };
    let code = GeneticCode::from_id(1);
    x_frames_on_pool(
        32,
        8,
        &bases,
        &code,
        &SearchPool::x_serial(crate::utils::stop::Stop::NONE),
        &mut Vec::new(),
    );
}

/// The frames made in the memory of an earlier subject's (`x_keep_frames`), which had more, fewer,
/// longer or shorter ones, are those made new: every field. Frames of 1 MiB or more are not kept.
#[test]
fn frames_in_the_memory_of_an_earlier_subject_are_the_same() {
    let code = GeneticCode::from_id(1);
    let pool = SearchPool::x_serial(crate::utils::stop::Stop::NONE);
    let mut kept = Vec::new();
    for (n, len) in [40, 3, 900, 0, 5, 30_000, 4, 700_000, 2, 61, 60, 1_300]
        .into_iter()
        .enumerate()
    {
        let seq: Vec<u8> = (0..len)
            .map(|i| b"ACGTTGCAAN"[(i * (n + 3) + i / 7) % 10])
            .collect();
        let fill = |from: usize, out: &mut [u8]| {
            out.copy_from_slice(&seq[from..from + out.len()]);
        };
        let frames = x_frames_on_pool(len, X_FRAME_WINDOW, &fill, &code, &pool, &mut kept);
        assert!(kept.is_empty(), "len {len}");
        let expected = generate_frames(&seq, &code);
        assert_eq!(
            format!("{frames:?}"),
            format!("{expected:?}"),
            "len {len} after others"
        );
        let several = !frames.is_empty();
        x_keep_frames(&mut kept, frames);
        assert_eq!(kept.is_empty(), !several || len == 700_000, "len {len}");
    }
}

/// Frames of 1 MiB or more, made in the mapped buffers that longer and shorter subjects gave to the
/// pool (`x_keep_frames`; other tests may take some first), are those made new; a thread keeps none.
#[test]
fn long_frames_in_lent_buffers_are_the_same() {
    let code = GeneticCode::from_id(1);
    let pool = SearchPool::x_serial(crate::utils::stop::Stop::NONE);
    let mut kept = Vec::new();
    for (n, len) in [3_300_000, 3_200_001, 3_400_002].into_iter().enumerate() {
        let seq: Vec<u8> = (0..len)
            .map(|i| b"ACGTTGCAAN"[(i * (n + 3) + i / 7) % 10])
            .collect();
        let fill = |from: usize, out: &mut [u8]| {
            out.copy_from_slice(&seq[from..from + out.len()]);
        };
        let frames = x_frames_on_pool(len, X_FRAME_WINDOW, &fill, &code, &pool, &mut kept);
        let expected = generate_frames(&seq, &code);
        assert_eq!(frames.len(), expected.len());
        for (got, want) in frames.iter().zip(&expected) {
            assert_eq!((got.frame, got.aa_len), (want.frame, want.aa_len));
            assert!(got.aa_seq == want.aa_seq, "len {len} frame {}", got.frame);
        }
        if n == 1 {
            x_free_frames(frames);
        } else {
            x_keep_frames(&mut kept, frames);
        }
        assert!(kept.is_empty(), "len {len}");
    }
}
