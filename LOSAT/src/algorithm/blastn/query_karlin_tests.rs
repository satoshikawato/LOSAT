use super::*;
use crate::core::blast_encoding::encode_iupac_to_blastna;

fn bits(block: Option<KarlinParams>) -> Option<[u64; 5]> {
    block.map(|b| [b.lambda, b.k, b.h, b.alpha, b.beta].map(f64::to_bits))
}

/// The block computed for the context alone: letters counted one by one, no kept profile.
fn computed_alone(blastna: &[u8], reward: i32, penalty: i32) -> Option<KarlinParams> {
    let mut counts = [0f64; 16];
    for &code in blastna {
        counts[usize::from(code & 0x0f)] += 1.0;
    }
    counts[14] = 0.0;
    counts[15] = 0.0;
    let sum: f64 = counts.iter().sum();
    if sum == 0.0 {
        return None;
    }
    let matrix = build_blastna_matrix(reward, penalty);
    let mut probabilities = Vec::new();
    for (residue, &count) in counts.iter().enumerate().filter(|(_, &count)| count != 0.0) {
        for base in 0..4 {
            probabilities.push((matrix[residue * 16 + base], count / sum * 0.25));
        }
    }
    let profile = score_freq_profile_from_probabilities(
        penalty.min(reward),
        reward.max(penalty),
        &probabilities,
    );
    compute_karlin_params_ungapped(&profile).ok()
}

// A context in BLASTNA (either letter case, no uppercase copy) gives the block of the
// letters it was encoded from.
#[test]
fn karlin_of_blastna_equals_karlin_of_letters() {
    for seq in [
        &b"ACGTACGTTTGA"[..],
        b"acgtnACGTRYKMSWBDHVnn-",
        b"NNNN",
        b"",
        b"aaaaCCCCggggTTTTUu",
    ] {
        let blastna = encode_iupac_to_blastna(seq);
        assert_eq!(
            bits(query_ungapped_karlin(seq, 2, -3)),
            bits(query_ungapped_karlin_blastna(&blastna, 2, -3)),
            "{seq:?}"
        );
    }
}

#[test]
fn an_all_n_query_has_no_ungapped_block() {
    assert!(query_ungapped_karlin(b"NNNN", 2, -3).is_none());
    let acgt = query_ungapped_karlin(b"ACGTACGTTTGA", 2, -3).unwrap();
    assert!((acgt.lambda - 0.634).abs() < 5e-4);
}

// The block of a context is the one computed for it alone, bit for bit, whatever the thread
// computed before: contexts of the four bases (few profiles), contexts with ambiguity codes (more
// profiles than a thread keeps, so entries are replaced and come back), scores that change in
// between, and scores whose blocks NCBI cannot compute.
#[test]
fn a_kept_block_is_the_block_of_the_context_alone() {
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = |below: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) % below
    };
    let scores = [(1, -2), (2, -3), (1, -2), (5, -4), (1, -1), (4, -1)];
    let mut contexts: Vec<Vec<u8>> = Vec::new();
    for index in 0..240 {
        let length = [1, 30, 223, 224, 225, 448, 1430][next(7) as usize] + next(3) as usize;
        let codes = if index % 2 == 0 { 4 } else { 16 };
        contexts.push((0..length).map(|_| next(codes) as u8).collect());
    }
    let mut keys = Vec::new();
    for &(reward, penalty) in &scores {
        for blastna in contexts.iter().chain(contexts.iter().rev()) {
            let alone = bits(computed_alone(blastna, reward, penalty));
            assert_eq!(
                bits(query_ungapped_karlin_blastna(blastna, reward, penalty)),
                alone,
                "{reward}/{penalty} {blastna:?}"
            );
            if (reward, penalty) == (2, -3) && !keys.contains(&alone) {
                keys.push(alone);
            }
        }
    }
    assert!(keys.len() > 2 * KEPT_PROFILES, "{} blocks", keys.len());
}

// A thread keeps one entry per profile, and no more than `KEPT_PROFILES`.
#[test]
fn a_profile_is_computed_once() {
    let mut blocks = Blocks::new(2, -3);
    let same: Vec<u8> = (0..400).map(|i| (i % 4) as u8).collect();
    for length in [4, 8, 400, 4, 400] {
        assert!(blocks.of_context(&same[..length]).is_some());
    }
    assert_eq!(blocks.kept.len(), 1);
    for ambiguous in 1..100 {
        let mut context = same.clone();
        context[..ambiguous].fill(4);
        blocks.of_context(&context);
    }
    assert_eq!(blocks.kept.len(), KEPT_PROFILES);
}

#[test]
fn letter_counts_are_the_counts_one_by_one() {
    for length in [0, 1, 223, 224, 225, 1000] {
        for codes in [1usize, 4, 16, 256] {
            let blastna: Vec<u8> = (0..length).map(|i| (i * 7 % codes) as u8).collect();
            let mut counts = [0f64; BLASTNA_SIZE];
            for &code in &blastna {
                counts[usize::from(code & 0x0f)] += 1.0;
            }
            assert_eq!(letter_counts(&blastna), counts, "{length} {codes}");
        }
    }
}
