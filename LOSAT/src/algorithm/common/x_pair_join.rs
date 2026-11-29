//! Experimental occupied-pair index for the ordinary amino-acid two-hit scan.
//!
//! The index retains precisely the hits having another eligible hit on the same
//! diagonal at a positive distance below the window. It includes overlapping
//! words: retaining only distances at least the word size is not equivalent.
//! It never constructs the complete subject/query hit stream. The ordinary
//! consumer remains responsible for the context check, extension and HSP order.
//!
//! This is a LOSAT data-layout transformation, not an NCBI algorithm port.
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:510-607
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:42-65
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
//! The inspected official 2.17.0 source is af393bc9ff24bdd0ac77a8d88a8adf66c887cacb,
//! at the same paths below src/ and the same cited line ranges. Its bytes have
//! not been established equal to the repository's unavailable reference pin.
//!
//! A removed isolated hit is at least a window from its neighbours on the ring.
//! At the next retained hit an old unflagged anchor therefore resets. A flagged
//! extension barrier either suppresses both streams, or both streams reset to
//! that next hit. This proves equality of candidate arguments and subsequent
//! decisions, not equality of stale raw cells at subject end. A normal subject
//! exit advances the offset by length plus window, making both stale states
//! expire. The caller must exclude nonmonotone/repeated scan ranges, hard chunks,
//! arithmetic wrapping, one-hit scans, and any boundary without that expiry.
//! With ring length at least query span plus window, two ring aliases cannot
//! occur less than a window apart; each retained pair has q2-q1 == s2-s1.
//!
//! The query permutation is stored once per distance, without neighbourhood
//! expansion or stored pair keys. The six interleaved source letters form an
//! implicit radix trie over that permutation. Probes visit occupied prefixes,
//! applying a separate score bound and exact-word exception to each anchor.
//! A bounded endpoint set is completed and sorted before the caller may replay
//! anything. An error therefore permits an ordinary scan of the entire block.

use std::mem::size_of;

// No NCBI counterpart: marks a position not present in the original lookup.
pub(crate) const INVALID_WORD: u16 = u16::MAX;

// No NCBI counterpart: explicit allocation and traversal limits for this experiment.
#[derive(Clone, Copy, Debug)]
pub(crate) struct PairLimits {
    pub(crate) max_index_bytes: usize,
    pub(crate) max_scratch_bytes: usize,
    pub(crate) max_probe_steps: u64,
}

// No NCBI counterpart: a reason to use the unchanged ordinary scanner.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum Fallback {
    InvalidInput,
    IndexMemory,
    ScratchMemory,
    Allocation,
    WorkBudget,
    EndpointCapacity,
}

impl Fallback {
    // No NCBI counterpart: stable diagnostic names; no search decisions use them.
    pub(crate) const fn name(self) -> &'static str {
        match self {
            Self::InvalidInput => "invalid_input",
            Self::IndexMemory => "index_memory",
            Self::ScratchMemory => "scratch_memory",
            Self::Allocation => "allocation",
            Self::WorkBudget => "work_budget",
            Self::EndpointCapacity => "endpoint_capacity",
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:107-114
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct Endpoint {
    pub(crate) q: u32,
    pub(crate) s: u32,
}

// No NCBI counterpart: payload accounting; allocator metadata is not included.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct PairBuildStats {
    pub(crate) eligible_positions: u64,
    pub(crate) query_pairs: u64,
    pub(crate) permutation_bytes: usize,
    pub(crate) index_payload_bytes: usize,
    pub(crate) construction_temp_bytes: usize,
}

// No NCBI counterpart: work done by one attempted block, including failed attempts.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct PairBlockStats {
    pub(crate) subject_pair_probes: u64,
    pub(crate) trie_nodes: u64,
    pub(crate) trie_children: u64,
    pub(crate) key_reads: u64,
    pub(crate) matched_pairs: u64,
    pub(crate) unique_endpoints: u64,
    pub(crate) duplicate_endpoints: u64,
    pub(crate) work_units: u64,
    pub(crate) scratch_payload_bytes: usize,
    pub(crate) fallback: Option<Fallback>,
}

// No NCBI counterpart: a range in the occupied-pair permutation for one distance.
#[derive(Clone, Copy, Debug, Default)]
struct DeltaRange {
    first: usize,
    end: usize,
}

// No NCBI counterpart: avoids a per-query-position 32-bit offset when 16 bits suffice.
enum Offsets {
    Narrow(Vec<u16>),
    Wide(Vec<u32>),
}

// No NCBI counterpart: the query index owns only words, original order and permutations.
pub(crate) struct PairIndex {
    words: Vec<u16>,
    order: Vec<u32>,
    distances: Vec<DeltaRange>,
    offsets: Offsets,
    matrix: [[i32; 28]; 28],
    column_max: [i32; 28],
    threshold: i32,
    window: usize,
    limits: PairLimits,
    stats: PairBuildStats,
}

// No NCBI counterpart: fixed-capacity, open-addressed set of endpoints and replay storage.
// The set stores no raw hit or matched-pair list. The touched slots make a reset O(endpoints).
pub(crate) struct PairScratch {
    marks: Vec<u64>,
    touched: Vec<u32>,
    endpoints: Vec<Endpoint>,
    endpoint_limit: usize,
    payload_bytes: usize,
    stats: PairBlockStats,
}

impl PairScratch {
    // No NCBI counterpart: allocate a bounded work area before any block can be committed.
    pub(crate) fn new(limits: PairLimits) -> Result<Self, Fallback> {
        let available = limits.max_scratch_bytes.saturating_sub(size_of::<Self>());
        let max_slots = (available / 14).min(u32::MAX as usize);
        if max_slots < 2 {
            return Err(Fallback::ScratchMemory);
        }
        let slots = 1usize << (usize::BITS - 1 - max_slots.leading_zeros());
        let endpoint_limit = slots / 2;
        let mut marks = Vec::new();
        let mut touched = Vec::new();
        let mut endpoints = Vec::new();
        marks
            .try_reserve_exact(slots)
            .map_err(|_| Fallback::Allocation)?;
        touched
            .try_reserve_exact(endpoint_limit)
            .map_err(|_| Fallback::Allocation)?;
        endpoints
            .try_reserve_exact(endpoint_limit)
            .map_err(|_| Fallback::Allocation)?;
        let payload_bytes = size_of::<Self>()
            + marks.capacity() * size_of::<u64>()
            + touched.capacity() * size_of::<u32>()
            + endpoints.capacity() * size_of::<Endpoint>();
        if payload_bytes > limits.max_scratch_bytes {
            return Err(Fallback::ScratchMemory);
        }
        marks.resize(slots, u64::MAX);
        Ok(Self {
            marks,
            touched,
            endpoints,
            endpoint_limit,
            payload_bytes,
            stats: PairBlockStats::default(),
        })
    }

    // No NCBI counterpart: the completed or failed attempt's counters.
    pub(crate) fn stats(&self) -> PairBlockStats {
        self.stats
    }

    // No NCBI counterpart: owned payload, including reserved capacity.
    pub(crate) fn payload_bytes(&self) -> usize {
        self.payload_bytes
    }

    // No NCBI counterpart: discard all endpoints of the previous attempt.
    fn reset(&mut self) {
        for &slot in &self.touched {
            self.marks[slot as usize] = u64::MAX;
        }
        self.touched.clear();
        self.endpoints.clear();
        self.stats = PairBlockStats {
            scratch_payload_bytes: self.payload_bytes,
            ..PairBlockStats::default()
        };
    }

    // No NCBI counterpart: bound trie and hash probing even for an adverse input.
    fn work(&mut self, limit: u64) -> Result<(), Fallback> {
        self.stats.work_units = self
            .stats
            .work_units
            .checked_add(1)
            .ok_or(Fallback::WorkBudget)?;
        if self.stats.work_units > limit {
            return Err(Fallback::WorkBudget);
        }
        Ok(())
    }

    // No NCBI counterpart: deduplicate before materializing a retained endpoint.
    fn insert(&mut self, q: u32, s: u32, limit: u64) -> Result<(), Fallback> {
        let key = (u64::from(q) << 32) | u64::from(s);
        let mut hash = key.wrapping_add(0x9e37_79b9_7f4a_7c15);
        hash = (hash ^ (hash >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        hash = (hash ^ (hash >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        hash ^= hash >> 31;
        let mask = self.marks.len() - 1;
        let mut at = hash as usize & mask;
        loop {
            self.work(limit)?;
            if self.marks[at] == key {
                self.stats.duplicate_endpoints += 1;
                return Ok(());
            }
            if self.marks[at] == u64::MAX {
                if self.endpoints.len() == self.endpoint_limit {
                    return Err(Fallback::EndpointCapacity);
                }
                self.marks[at] = key;
                self.touched.push(at as u32);
                self.endpoints.push(Endpoint { q, s });
                self.stats.unique_endpoints += 1;
                return Ok(());
            }
            at = (at + 1) & mask;
        }
    }
}

// No NCBI counterpart: shared implementation for the two compact offset widths.
trait Offset: Copy + Default {
    fn from_position(q: usize) -> Self;
    fn position(self) -> usize;
}

impl Offset for u16 {
    fn from_position(q: usize) -> Self {
        q as Self
    }
    fn position(self) -> usize {
        self as usize
    }
}

impl Offset for u32 {
    fn from_position(q: usize) -> Self {
        q as Self
    }
    fn position(self) -> usize {
        self as usize
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:429-467
// No NCBI counterpart: the source-word pair's interleaved key, not a reduced alphabet.
fn pair_key(a: u16, b: u16) -> u32 {
    (u32::from((a >> 10) & 31) << 25)
        | (u32::from((b >> 10) & 31) << 20)
        | (u32::from((a >> 5) & 31) << 15)
        | (u32::from((b >> 5) & 31) << 10)
        | (u32::from(a & 31) << 5)
        | u32::from(b & 31)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:436-443
fn letters(word: u16) -> Option<[usize; 3]> {
    let values = [
        usize::from(word >> 10),
        usize::from((word >> 5) & 31),
        usize::from(word & 31),
    ];
    values.iter().all(|&c| c < 28).then_some(values)
}

// No NCBI counterpart: an allocation that can select the ordinary scanner on failure.
fn reserved<T>(n: usize) -> Result<Vec<T>, Fallback> {
    let mut result = Vec::new();
    result
        .try_reserve_exact(n)
        .map_err(|_| Fallback::Allocation)?;
    Ok(result)
}

// No NCBI counterpart: one radix pass over positions; pair keys are never stored.
fn radix_pass<O: Offset>(src: &[O], dst: &mut [O], words: &[u16], delta: usize, shift: u32) {
    let mut counts = [0usize; 256];
    for &item in src {
        let q = item.position();
        counts[((pair_key(words[q], words[q + delta]) >> shift) & 255) as usize] += 1;
    }
    let mut sum = 0;
    for count in &mut counts {
        let n = *count;
        *count = sum;
        sum += n;
    }
    for &item in src {
        let q = item.position();
        let bucket = ((pair_key(words[q], words[q + delta]) >> shift) & 255) as usize;
        dst[counts[bucket]] = item;
        counts[bucket] += 1;
    }
}

// No NCBI counterpart: build each distance with O(query span) temporary storage.
fn build_offsets<O: Offset>(
    words: &[u16],
    distances: &[DeltaRange],
    total: usize,
) -> Result<(Vec<O>, usize), Fallback> {
    let largest = distances.iter().map(|r| r.end - r.first).max().unwrap_or(0);
    let mut temporary = reserved::<O>(largest)?;
    temporary.resize(largest, O::default());
    let mut result = reserved::<O>(total)?;
    for (delta, range) in distances.iter().enumerate().skip(1) {
        for q in 0..words.len().saturating_sub(delta) {
            if words[q] != INVALID_WORD && words[q + delta] != INVALID_WORD {
                result.push(O::from_position(q));
            }
        }
        debug_assert_eq!(result.len(), range.end);
        let values = &mut result[range.first..range.end];
        let temp = &mut temporary[..values.len()];
        radix_pass(values, temp, words, delta, 0);
        radix_pass(temp, values, words, delta, 8);
        radix_pass(values, temp, words, delta, 16);
        radix_pass(temp, values, words, delta, 24);
    }
    Ok((
        result,
        temporary.capacity() * size_of::<O>() + size_of::<[usize; 256]>(),
    ))
}

impl PairIndex {
    /// Build once for a query lookup. Word keys use the unchanged 5-bit encoding.
    /// `eligible[q] != 0` means the original lookup contains q. `lookup_order[q]`
    /// is a unique dense rank below query_words.len(), reproducing every cell's
    /// stored occurrence order. The caller gates ordinary word-3 BLOSUM62 usage.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:429-606
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:99-114
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn build(
        query_words: &[u16],
        eligible: &[u8],
        lookup_order: &[u32],
        matrix: &[[i32; 28]; 28],
        threshold: i32,
        window: u32,
        limits: PairLimits,
    ) -> Result<Self, Fallback> {
        let n = query_words.len();
        if n > i32::MAX as usize
            || eligible.len() != n
            || lookup_order.len() != n
            || window <= 3
            || threshold < 0
            || matrix
                .iter()
                .flatten()
                .any(|&v| !(-32768..=32767).contains(&v))
        {
            return Err(Fallback::InvalidInput);
        }
        let distance_count = (window as usize).min(n.max(1));
        let base_bytes = n
            .checked_mul(size_of::<u16>() + size_of::<u32>())
            .and_then(|v| v.checked_add(distance_count.checked_mul(size_of::<DeltaRange>())?))
            .and_then(|v| v.checked_add(size_of::<Self>()))
            .ok_or(Fallback::IndexMemory)?;
        if base_bytes > limits.max_index_bytes || n > limits.max_scratch_bytes {
            return Err(Fallback::IndexMemory);
        }
        let mut words = reserved::<u16>(n)?;
        let mut order = reserved::<u32>(n)?;
        let mut seen = reserved::<u8>(n)?;
        seen.resize(n, 0);
        let mut eligible_positions = 0u64;
        for q in 0..n {
            if eligible[q] == 0 {
                words.push(INVALID_WORD);
            } else {
                let rank = lookup_order[q] as usize;
                if letters(query_words[q]).is_none() || rank >= n || seen[rank] != 0 {
                    return Err(Fallback::InvalidInput);
                }
                seen[rank] = 1;
                words.push(query_words[q]);
                eligible_positions += 1;
            }
            order.push(lookup_order[q]);
        }
        let rank_temp_bytes = seen.capacity();
        drop(seen);
        let mut distances = reserved::<DeltaRange>(distance_count)?;
        distances.resize(distance_count, DeltaRange::default());
        let width = if n <= usize::from(u16::MAX) + 1 { 2 } else { 4 };
        let mut total = 0usize;
        let mut largest = 0usize;
        for (delta, range) in distances.iter_mut().enumerate().skip(1) {
            range.first = total;
            for q in 0..n.saturating_sub(delta) {
                if words[q] != INVALID_WORD && words[q + delta] != INVALID_WORD {
                    total = total.checked_add(1).ok_or(Fallback::IndexMemory)?;
                }
            }
            range.end = total;
            largest = largest.max(range.end - range.first);
            if total
                .checked_mul(width)
                .and_then(|v| v.checked_add(base_bytes))
                .is_none_or(|v| v > limits.max_index_bytes)
            {
                return Err(Fallback::IndexMemory);
            }
        }
        let radix_temp = largest
            .checked_mul(width)
            .and_then(|v| v.checked_add(size_of::<[usize; 256]>()))
            .ok_or(Fallback::ScratchMemory)?;
        if radix_temp > limits.max_scratch_bytes {
            return Err(Fallback::ScratchMemory);
        }
        let (offsets, construction_temp_bytes, permutation_bytes) = if width == 2 {
            let (values, temporary) = build_offsets::<u16>(&words, &distances, total)?;
            let bytes = values.capacity() * size_of::<u16>();
            (
                Offsets::Narrow(values),
                temporary.max(rank_temp_bytes),
                bytes,
            )
        } else {
            let (values, temporary) = build_offsets::<u32>(&words, &distances, total)?;
            let bytes = values.capacity() * size_of::<u32>();
            (Offsets::Wide(values), temporary.max(rank_temp_bytes), bytes)
        };
        let index_payload_bytes = size_of::<Self>()
            + words.capacity() * size_of::<u16>()
            + order.capacity() * size_of::<u32>()
            + distances.capacity() * size_of::<DeltaRange>()
            + permutation_bytes;
        if index_payload_bytes > limits.max_index_bytes {
            return Err(Fallback::IndexMemory);
        }
        if construction_temp_bytes > limits.max_scratch_bytes {
            return Err(Fallback::ScratchMemory);
        }
        let mut column_max = [i32::MIN; 28];
        for row in matrix {
            for (s, &score) in row.iter().enumerate() {
                column_max[s] = column_max[s].max(score);
            }
        }
        Ok(Self {
            words,
            order,
            distances,
            offsets,
            matrix: *matrix,
            column_max,
            threshold,
            window: window as usize,
            limits,
            stats: PairBuildStats {
                eligible_positions,
                query_pairs: total as u64,
                permutation_bytes,
                index_payload_bytes,
                construction_temp_bytes,
            },
        })
    }

    // No NCBI counterpart: explicit size/work metadata for the experiment's caller.
    pub(crate) fn stats(&self) -> PairBuildStats {
        self.stats
    }

    // No NCBI counterpart: ordinary scan adapter's parameter guard.
    pub(crate) fn window(&self) -> usize {
        self.window
    }

    // No NCBI counterpart: ordinary scan adapter's ring-span guard.
    pub(crate) fn query_span(&self) -> usize {
        self.words.len()
    }

    /// Return only a completed, deduplicated block in original lookup order.
    /// Subject arrays contain the word window and the complete window-1 halo on
    /// either side of [begin,end), truncated only at the actual subject ends.
    /// Returned s coordinates index these arrays; the caller adds their origin.
    /// Unreadable interior halo must not be treated as a subject boundary.
    /// An error leaves the caller's diagonal state and HSP list entirely untouched.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:510-607
    pub(crate) fn scan_block<'a>(
        &self,
        subject_words: &[u16],
        eligible: &[u8],
        begin: usize,
        end: usize,
        scratch: &'a mut PairScratch,
    ) -> Result<&'a [Endpoint], Fallback> {
        scratch.reset();
        let attempt = if subject_words.len() != eligible.len()
            || begin > end
            || end > subject_words.len()
            || subject_words.len() > i32::MAX as usize
            || scratch.payload_bytes > self.limits.max_scratch_bytes
        {
            Err(Fallback::InvalidInput)
        } else {
            match &self.offsets {
                Offsets::Narrow(values) => {
                    self.probe_block(values, subject_words, eligible, begin, end, scratch)
                }
                Offsets::Wide(values) => {
                    self.probe_block(values, subject_words, eligible, begin, end, scratch)
                }
            }
        };
        if let Err(reason) = attempt {
            scratch.stats.fallback = Some(reason);
            return Err(reason);
        }
        scratch
            .endpoints
            .sort_unstable_by_key(|p| (p.s, self.order[p.q as usize]));
        Ok(&scratch.endpoints)
    }

    // No NCBI counterpart: exact endpoint discovery, with no complete raw-hit list.
    #[allow(clippy::too_many_arguments)]
    fn probe_block<O: Offset>(
        &self,
        values: &[O],
        subject: &[u16],
        eligible: &[u8],
        begin: usize,
        end: usize,
        scratch: &mut PairScratch,
    ) -> Result<(), Fallback> {
        if begin == end {
            return Ok(());
        }
        for (delta, &range) in self.distances.iter().enumerate().skip(1) {
            if range.first == range.end || delta >= subject.len() {
                continue;
            }
            // A pair can contribute its right endpoint from the left halo or its
            // left endpoint from the right halo. Neither endpoint is replayed twice.
            let first = begin.saturating_sub(delta);
            let stop = end.min(subject.len() - delta);
            for s in first..stop {
                if eligible[s] == 0 || eligible[s + delta] == 0 {
                    continue;
                }
                scratch.work(self.limits.max_probe_steps)?;
                scratch.stats.subject_pair_probes += 1;
                let target = [
                    letters(subject[s]).ok_or(Fallback::InvalidInput)?,
                    letters(subject[s + delta]).ok_or(Fallback::InvalidInput)?,
                ];
                let mut remaining = [[0i32; 4]; 2];
                for anchor in 0..2 {
                    for pos in (0..3).rev() {
                        remaining[anchor][pos] =
                            remaining[anchor][pos + 1] + self.column_max[target[anchor][pos]];
                    }
                }
                self.probe_range(
                    values,
                    range,
                    delta,
                    0,
                    [0, 0],
                    [true, true],
                    &target,
                    &remaining,
                    s,
                    begin,
                    end,
                    scratch,
                )?;
            }
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:492-519
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:546-606
    // Each anchor keeps the exact-word exception independently of the score bound.
    #[allow(clippy::too_many_arguments)]
    fn probe_range<O: Offset>(
        &self,
        values: &[O],
        range: DeltaRange,
        delta: usize,
        depth: usize,
        score: [i32; 2],
        exact: [bool; 2],
        target: &[[usize; 3]; 2],
        remaining: &[[i32; 4]; 2],
        s: usize,
        begin: usize,
        end: usize,
        scratch: &mut PairScratch,
    ) -> Result<(), Fallback> {
        scratch.work(self.limits.max_probe_steps)?;
        scratch.stats.trie_nodes += 1;
        if depth == 6 {
            for &value in &values[range.first..range.end] {
                scratch.work(self.limits.max_probe_steps)?;
                scratch.stats.matched_pairs += 1;
                let q = value.position();
                if begin <= s && s < end {
                    scratch.insert(q as u32, s as u32, self.limits.max_probe_steps)?;
                }
                let right = s + delta;
                if begin <= right && right < end {
                    scratch.insert(
                        (q + delta) as u32,
                        right as u32,
                        self.limits.max_probe_steps,
                    )?;
                }
            }
            return Ok(());
        }
        let anchor = depth & 1;
        let pos = depth >> 1;
        let shift = 25 - 5 * depth;
        let mut at = range.first;
        while at < range.end {
            let letter = self.digit(values[at], delta, shift, scratch)?;
            let mut lo = at + 1;
            let mut hi = range.end;
            while lo < hi {
                let mid = lo + (hi - lo) / 2;
                if self.digit(values[mid], delta, shift, scratch)? <= letter {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            scratch.stats.trie_children += 1;
            let mut next_score = score;
            let mut next_exact = exact;
            next_score[anchor] += self.matrix[letter][target[anchor][pos]];
            next_exact[anchor] &= letter == target[anchor][pos];
            let next_depth = depth + 1;
            let used = [next_depth.div_ceil(2), next_depth / 2];
            let allowed = (0..2).all(|a| {
                if self.threshold == 0 {
                    next_exact[a]
                } else {
                    next_exact[a] || next_score[a] + remaining[a][used[a]] >= self.threshold
                }
            });
            if allowed {
                self.probe_range(
                    values,
                    DeltaRange { first: at, end: lo },
                    delta,
                    depth + 1,
                    next_score,
                    next_exact,
                    target,
                    remaining,
                    s,
                    begin,
                    end,
                    scratch,
                )?;
            }
            at = lo;
        }
        Ok(())
    }

    // No NCBI counterpart: one occupied-trie digit read, charged to the work budget.
    fn digit<O: Offset>(
        &self,
        value: O,
        delta: usize,
        shift: usize,
        scratch: &mut PairScratch,
    ) -> Result<usize, Fallback> {
        scratch.work(self.limits.max_probe_steps)?;
        scratch.stats.key_reads += 1;
        let q = value.position();
        Ok(((pair_key(self.words[q], self.words[q + delta]) >> shift) & 31) as usize)
    }
}

#[cfg(test)]
#[path = "x_pair_join_tests.rs"]
mod tests;
