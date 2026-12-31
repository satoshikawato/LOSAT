use super::*;

impl DustMasker {
    #[inline]
    fn convert_iupac_to_ncbi2na(base: u8, rng: &mut NcbiRandom) -> u8 {
        // NCBI reference (598d8ae6): c++/include/algo/dustmask/symdust.hpp:75-84
        match base {
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' | b'U' | b'u' => 3,
            b'N' | b'n' => (rng.get_rand() & 0x3) as u8,
            _ => 0,
        }
    }

    /// `CSymDustMasker::operator()`, the oracle of `x_mask_range` and `x_mask_range_regs`.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/dustmask/symdust.cpp:214-285
    fn mask_range_reference(
        &self,
        seq: &[u8],
        start: usize,
        stop: usize,
        rng: &mut NcbiRandom,
    ) -> Vec<MaskedInterval> {
        let mut result = Vec::new();
        let mut current_start = start;

        while stop > current_start + 2 {
            // Initialize perfect intervals list for this window
            let mut perfect_list: VecDeque<PerfectInterval> = VecDeque::new();

            // Create triplet window tracker
            let mut window = TripletWindow::new(self.window, self.low_k, &self.thresholds);

            // NCBI reference (598d8ae6): c++/src/algo/dustmask/symdust.cpp:235-249
            let mut current_triplet = (Self::convert_iupac_to_ncbi2na(seq[current_start], rng)
                << 2)
                + Self::convert_iupac_to_ncbi2na(seq[current_start + 1], rng);
            let mut pos = current_start + 2;
            let mut done = false;

            while !done && pos <= stop {
                // Save masked regions from previous window position
                self.save_masked_regions(
                    &mut result,
                    window.start(),
                    current_start,
                    &mut perfect_list,
                );

                // Shift window by adding new triplet
                let new_triplet =
                    ((current_triplet << 2) & 0x3F) + Self::convert_iupac_to_ncbi2na(seq[pos], rng);
                current_triplet = new_triplet;
                pos += 1;

                if window.shift_window(new_triplet, &mut perfect_list) {
                    if window.needs_processing() {
                        window.find_perfect(&mut perfect_list);
                    }
                } else {
                    // Window contains only one triplet value - fast path
                    while pos <= stop {
                        self.save_masked_regions(
                            &mut result,
                            window.start(),
                            current_start,
                            &mut perfect_list,
                        );

                        let new_triplet = ((current_triplet << 2) & 0x3F)
                            + Self::convert_iupac_to_ncbi2na(seq[pos], rng);
                        current_triplet = new_triplet;

                        if window.shift_window(new_triplet, &mut perfect_list) {
                            done = true;
                            break;
                        }
                        pos += 1;
                    }
                }
            }

            // Append remaining perfect intervals to result
            let mut wstart = window.start();
            while !perfect_list.is_empty() {
                self.save_masked_regions(&mut result, wstart, current_start, &mut perfect_list);
                wstart += 1;
            }

            // Move to next segment
            if window.start() > 0 {
                current_start += window.start();
            } else {
                break;
            }
        }

        result
    }
}

/// Triplet window tracker for DUST algorithm
/// Uses VecDeque to match NCBI BLAST's deque with push_front/pop_back semantics
// NCBI reference (598d8ae6): c++/src/algo/dustmask/symdust.cpp:40-45
struct TripletWindow<'a> {
    triplet_list: VecDeque<u8>,
    start: usize,
    stop: usize,
    max_size: usize,
    low_k: u8,
    l: usize,      // suffix start position (L in NCBI code)
    c_w: [u8; 64], // triplet counts for whole window
    c_v: [u8; 64], // triplet counts for suffix
    r_w: u32,      // running sum for whole window
    r_v: u32,      // running sum for suffix
    num_diff: u32,
    thresholds: &'a [u32],
}

impl<'a> TripletWindow<'a> {
    fn new(window: usize, low_k: u8, thresholds: &'a [u32]) -> Self {
        Self {
            triplet_list: VecDeque::with_capacity(window),
            start: 0,
            stop: 0,
            max_size: window - 2,
            low_k,
            l: 0, // suffix start position
            c_w: [0; 64],
            c_v: [0; 64],
            r_w: 0,
            r_v: 0,
            num_diff: 0,
            thresholds,
        }
    }

    fn start(&self) -> usize {
        self.start
    }

    #[inline]
    fn add_triplet(sum: &mut u32, counts: &mut [u8; 64], triplet: u8) {
        let idx = triplet as usize;
        *sum += counts[idx] as u32;
        counts[idx] += 1;
    }

    #[inline]
    fn rem_triplet(sum: &mut u32, counts: &mut [u8; 64], triplet: u8) {
        let idx = triplet as usize;
        counts[idx] -= 1;
        *sum -= counts[idx] as u32;
    }

    fn needs_processing(&self) -> bool {
        let count = self.stop - self.l;
        if count >= self.triplet_list.len() {
            return false;
        }
        if count >= self.thresholds.len() {
            return false;
        }
        10 * self.r_w > self.thresholds[count]
    }

    fn shift_window(&mut self, triplet: u8, perfect_list: &mut VecDeque<PerfectInterval>) -> bool {
        if self.triplet_list.len() >= self.max_size {
            if self.num_diff <= 1 {
                return self.shift_high(triplet, perfect_list);
            }

            // Remove oldest triplet from back (NCBI: pop_back)
            let old_triplet = self.triplet_list.pop_back().unwrap();
            Self::rem_triplet(&mut self.r_w, &mut self.c_w, old_triplet);
            if self.c_w[old_triplet as usize] == 0 {
                self.num_diff -= 1;
            }

            if self.l == self.start {
                self.l += 1;
                Self::rem_triplet(&mut self.r_v, &mut self.c_v, old_triplet);
            }

            self.start += 1;
        }

        // Add new triplet at front (NCBI: push_front)
        self.triplet_list.push_front(triplet);
        if self.c_w[triplet as usize] == 0 {
            self.num_diff += 1;
        }
        Self::add_triplet(&mut self.r_w, &mut self.c_w, triplet);
        Self::add_triplet(&mut self.r_v, &mut self.c_v, triplet);

        // Update suffix start if triplet count exceeds low_k
        // Compute the deque offset of suffix start L from `triplet_list_` length and `start_`.
        // With push_front/pop_back, index 0 is newest, back() is oldest
        // So off maps position L to deque index near the back
        if self.c_v[triplet as usize] > self.low_k {
            let mut off = self.triplet_list.len() - (self.l - self.start) - 1;
            loop {
                let t = self.triplet_list[off];
                Self::rem_triplet(&mut self.r_v, &mut self.c_v, t);
                self.l += 1;
                if t == triplet {
                    break;
                }
                if off == 0 {
                    break;
                }
                off -= 1;
            }
        }

        self.stop += 1;

        if self.triplet_list.len() >= self.max_size && self.num_diff <= 1 {
            perfect_list.clear();
            perfect_list.push_front(PerfectInterval::new(self.start, self.stop + 1, 0, 0));
            return false;
        }

        true
    }

    fn shift_high(&mut self, triplet: u8, perfect_list: &mut VecDeque<PerfectInterval>) -> bool {
        // Remove oldest triplet from back (NCBI: pop_back)
        let old_triplet = self.triplet_list.pop_back().unwrap();
        Self::rem_triplet(&mut self.r_w, &mut self.c_w, old_triplet);
        if self.c_w[old_triplet as usize] == 0 {
            self.num_diff -= 1;
        }
        self.start += 1;

        // Add new triplet at front (NCBI: push_front)
        self.triplet_list.push_front(triplet);
        if self.c_w[triplet as usize] == 0 {
            self.num_diff += 1;
        }
        Self::add_triplet(&mut self.r_w, &mut self.c_w, triplet);
        self.stop += 1;

        if self.num_diff <= 1 {
            perfect_list.push_front(PerfectInterval::new(self.start, self.stop + 1, 0, 0));
            return false;
        }

        true
    }

    // NCBI reference (598d8ae6): c++/src/algo/dustmask/symdust.cpp:123-166
    // Same walk over the triplets with the same tests and the same integer updates. Only
    // the list update differs: NCBI inserts into a `std::list`; here the old list and the
    // new elements are merged into a new vector in the order the inserts would give. The
    // argument is in the comment below. (Was LOSAT_X_DUSTFAST; the literal std::list port
    // that it replaced was deleted when the merge graduated.)
    //
    // NCBI reference (598d8ae6): c++/src/algo/dustmask/symdust.cpp:137-166
    // NCBI's P is a std::list, so the insert is O(1); a VecDeque insert moves
    // every later element. Insert positions never move backwards during one
    // call, and stepping over an element this call inserted leaves
    // max_perfect_score/max_len unchanged (it compares the element with
    // itself), so the result is the old list with the new elements merged in
    // at the positions where the walk stood.
    fn find_perfect(&mut self, perfect_list: &mut VecDeque<PerfectInterval>) {
        let suffix_len = self.stop - self.l;
        if suffix_len >= self.triplet_list.len() {
            return;
        }
        let mut counts = self.c_v;
        let mut score = self.r_v;
        let mut max_perfect_score = 0u32;
        let mut max_len = 0usize;
        let mut pos = self.l.saturating_sub(1);
        let mut count = suffix_len;
        // `read` walks the list as it was on entry; `merged` is only filled
        // once something has been inserted.
        let mut read = 0usize;
        let mut merged: Vec<PerfectInterval> = Vec::new();
        let mut inserted = false;
        let old_len = perfect_list.len();
        for idx in suffix_len..self.triplet_list.len() {
            let triplet = self.triplet_list[idx];
            let cnt = counts[triplet as usize];
            Self::add_triplet(&mut score, &mut counts, triplet);
            if cnt > 0 && count < self.thresholds.len() && score * 10 > self.thresholds[count] {
                while read < old_len && pos <= perfect_list[read].start {
                    let p = perfect_list[read];
                    if max_perfect_score == 0
                        || max_len * p.score as usize > max_perfect_score as usize * p.len
                    {
                        max_perfect_score = p.score;
                        max_len = p.len;
                    }
                    if inserted {
                        merged.push(p);
                    }
                    read += 1;
                }
                if max_perfect_score == 0
                    || score as usize * max_len >= max_perfect_score as usize * count
                {
                    max_perfect_score = score;
                    max_len = count;
                    if !inserted {
                        inserted = true;
                        merged.reserve(old_len + 8);
                        merged.extend(perfect_list.iter().take(read).copied());
                    }
                    merged.push(PerfectInterval::new(
                        pos,
                        self.stop + 1,
                        max_perfect_score,
                        count,
                    ));
                }
            }
            count += 1;
            pos = pos.saturating_sub(1);
        }
        if inserted {
            merged.extend(perfect_list.iter().skip(read).copied());
            perfect_list.clear();
            perfect_list.extend(merged);
        }
    }
}

#[test]
fn test_simple_repeat() {
    let masker = DustMasker::with_defaults();

    // Simple repeat sequence should be masked
    let seq = b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
    let intervals = masker.mask_sequence(seq);

    // Should have at least one masked interval
    assert!(!intervals.is_empty(), "Poly-A sequence should be masked");
}

#[test]
fn test_complex_sequence() {
    let masker = DustMasker::with_defaults();

    // Use a de Bruijn sequence B(4,3) over A/C/G/T: each 3-mer appears exactly once.
    // This is a more appropriate \"high complexity\" control than a short periodic repeat.
    fn debruijn_acgt_k3() -> Vec<u8> {
        fn db(t: usize, p: usize, k: usize, n: usize, a: &mut [usize], seq: &mut Vec<usize>) {
            if t > n {
                if n.is_multiple_of(p) {
                    for i in 1..=p {
                        seq.push(a[i]);
                    }
                }
            } else {
                a[t] = a[t - p];
                db(t + 1, p, k, n, a, seq);
                for j in (a[t - p] + 1)..k {
                    a[t] = j;
                    db(t + 1, t, k, n, a, seq);
                }
            }
        }

        let alphabet: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let k = alphabet.len();
        let n = 3usize;
        let mut a = vec![0usize; k * n + 1];
        let mut idx_seq: Vec<usize> = Vec::new();
        db(1, 1, k, n, &mut a, &mut idx_seq);

        let mut out: Vec<u8> = idx_seq.into_iter().map(|i| alphabet[i]).collect();
        // Linearize the cyclic de Bruijn sequence by appending the first n-1 symbols.
        let prefix: Vec<u8> = out[..(n - 1)].to_vec();
        out.extend_from_slice(&prefix);
        out
    }

    let seq = debruijn_acgt_k3();
    let intervals = masker.mask_sequence(&seq);

    // Complex sequence should have few or no masked regions
    let total_masked: usize = intervals.iter().map(|i| i.end - i.start).sum();
    assert!(
        total_masked < seq.len() / 2,
        "Complex sequence should not be heavily masked"
    );
}

/// NCBI reference (598d8ae6): c++/src/algo/dustmask/symdust.cpp:214-216,229-233
/// The test compares the ring-buffer masker with the port of this function on random
/// sequences, levels, windows and ranges.
/// The ring-buffer window must give the reference intervals on random
/// sequences of every kind the masker distinguishes: plain, biased,
/// tandem repeats of every short period, homopolymer runs and Ns.
#[test]
fn x_ring_buffer_dust_matches_reference_on_random_sequences() {
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
    }
    let cases: usize = std::env::var("LOSAT_FUZZ_CASES")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(3000);
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let bases = b"ACGT";
    let mut masked_cases = 0usize;
    for case in 0..cases {
        let len = 1 + rng.below(1500) as usize;
        let mut seq = Vec::with_capacity(len);
        while seq.len() < len {
            let piece = 1 + rng.below(200) as usize;
            match rng.below(7) {
                0 | 1 => {
                    for _ in 0..piece {
                        seq.push(bases[rng.below(4) as usize]);
                    }
                }
                2 => {
                    // biased composition
                    let major = bases[rng.below(4) as usize];
                    for _ in 0..piece {
                        seq.push(if rng.below(5) == 0 {
                            bases[rng.below(4) as usize]
                        } else {
                            major
                        });
                    }
                }
                3 => {
                    // tandem repeat with a few substitutions
                    let period = 1 + rng.below(7) as usize;
                    let unit: Vec<u8> = (0..period).map(|_| bases[rng.below(4) as usize]).collect();
                    for i in 0..piece {
                        seq.push(if rng.below(25) == 0 {
                            bases[rng.below(4) as usize]
                        } else {
                            unit[i % period]
                        });
                    }
                }
                4 => {
                    let base = bases[rng.below(4) as usize];
                    seq.extend(std::iter::repeat_n(base, piece));
                }
                5 => {
                    let n = 1 + rng.below(12) as usize;
                    seq.extend(std::iter::repeat_n(b'N', n));
                }
                _ => {
                    // other IUPAC letters and lower case
                    for _ in 0..piece.min(20) {
                        seq.push(b"acgtRYKMSWnBDHV"[rng.below(15) as usize]);
                    }
                }
            }
        }
        seq.truncate(len);
        let (level, window, linker) = match case % 4 {
            0 => (20, 64, 1),
            1 => (
                10 + rng.below(40) as u32,
                8 + rng.below(57) as usize,
                1 + rng.below(32) as usize,
            ),
            2 => (20, 64, 1),
            _ => (2 + rng.below(63) as u32, 64, 1),
        };
        let masker = DustMasker::new(level, window, linker);
        let start = if case % 5 == 0 {
            rng.below(len as u64) as usize
        } else {
            0
        };
        // `stop` is the last position, `start` at most `stop` (as `mask_range` makes them).
        let stop = if case % 7 == 0 {
            rng.below(len as u64) as usize
        } else {
            len - 1
        };
        let start = start.min(stop);
        let reference = masker.mask_range_reference(&seq, start, stop, &mut NcbiRandom::default());
        let fast = masker.x_mask_range(&seq, start, stop, &mut NcbiRandom::default());
        assert_eq!(
            fast, reference,
            "case {case}: level={level} window={window} linker={linker} start={start} stop={stop}"
        );
        // `LOSAT_X_DUSTREG` (`x_dust_regs.rs`): the same intervals as the reference.
        let regs = masker.x_mask_range_regs(&seq, start, stop, &mut NcbiRandom::default());
        assert_eq!(
            regs, reference,
            "regs case {case}: level={level} window={window} linker={linker} start={start} stop={stop}"
        );
        if !reference.is_empty() {
            masked_cases += 1;
        }
    }
    // the generator must actually exercise the masking paths
    assert!(
        masked_cases * 2 > cases,
        "only {masked_cases} of {cases} cases masked anything"
    );
}

#[test]
fn test_short_sequence() {
    let masker = DustMasker::with_defaults();

    // Very short sequences should return empty
    let seq = b"AC";
    let intervals = masker.mask_sequence(seq);
    assert!(intervals.is_empty());
}

#[test]
fn test_params_validation() {
    // Test parameter validation
    let params = DustParams::new(1, 5, 0);
    assert_eq!(params.level, 20); // Should default to 20 (out of range)
    assert_eq!(params.window, 64); // Should default to 64 (out of range)
    assert_eq!(params.linker, 1); // Should default to 1 (out of range)

    // The largest window is the capacity of the ring buffers.
    assert_eq!(DustParams::new(20, X_RING, 1).window, X_RING);
    assert_eq!(DustParams::new(20, X_RING + 1, 1).window, 64);

    let params = DustParams::new(30, 32, 16);
    assert_eq!(params.level, 30);
    assert_eq!(params.window, 32);
    assert_eq!(params.linker, 16);
}
