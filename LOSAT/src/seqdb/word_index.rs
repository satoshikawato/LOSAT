//! A bounded negative index for one open, immutable database view.
//! The normal pass supplies DB words, never query hits. A missing span, a partial
//! fill or an unsupported search must not be interpreted as a negative answer.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1454
//! This is LOSAT-specific storage for the pre-read decision. The NCBI indexed
//! nucleotide path already makes this decision. Other word finders can use it
//! only if *all* of their candidate keys are covered, including neighboring words.
//! The reader still owns the OID walk, cutoffs, statistics and result ordering.

use super::BlockRange;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

// Explicit payload budget, plus one shared builder and the allocator's bookkeeping.
// Charge small entries for their table slot as well. No unbounded negative cache.
#[path = "word_pairs.rs"]
mod pairs;
pub(crate) use pairs::{MuIndex, Positions};

const BUDGET: usize = 32 * 1024 * 1024;
const ROW: usize = 256;
const MAX_WORDS: usize = 512 * 1024;
const MAX_BITMAP: usize = 1 << 25;

#[derive(Debug, Clone, Copy, Hash, PartialEq, Eq)]
pub(crate) struct Span(u64, u64);

impl From<u32> for Span {
    fn from(oid: u32) -> Self {
        Self(u64::from(oid), u64::from(oid) + 1)
    }
}

impl From<(u32, u32)> for Span {
    fn from((first, end): (u32, u32)) -> Self {
        Self(u64::from(first), u64::from(end))
    }
}

impl From<BlockRange> for Span {
    fn from(block: BlockRange) -> Self {
        (block.first_ordinal, block.end_ordinal()).into()
    }
}

// Family, width, representation and translation/template identity. Equal keys
// must describe exactly the same DB-side encoding and coverage.
type Scheme = [u64; 4];
type Key = (Span, Scheme);

#[derive(Debug, Default)]
pub(crate) struct Words {
    values: Vec<u64>,
    bitmap: bool,
    failed: bool,
}

impl Words {
    pub(crate) fn failed(&self) -> bool {
        self.failed
    }

    fn set(&mut self, word: u64) {
        if word >= MAX_BITMAP as u64 {
            self.failed = true;
            return;
        }
        let at = word as usize / 64;
        if at >= self.values.len() {
            let len = (at + 1).next_power_of_two();
            if self.values.try_reserve_exact(len - self.values.len()).is_err() {
                self.failed = true;
                return;
            }
            self.values.resize(len, 0);
        }
        self.values[at] |= 1u64 << (word % 64);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-105
    // One distinct DB key suffices for a negative test. Never deduplicate hits
    // or their offsets in the real word finder.
    pub(crate) fn push(&mut self, word: u64) {
        if self.failed {
            return;
        }
        if self.bitmap {
            self.set(word);
            return;
        }
        if self.values.len() == MAX_WORDS {
            self.values.sort_unstable();
            self.values.dedup();
            if self.values.len() > MAX_WORDS / 2 {
                if self.values.last().is_some_and(|&x| x >= MAX_BITMAP as u64) {
                    self.failed = true;
                    return;
                }
                self.bitmap = true;
                let old = std::mem::take(&mut self.values);
                for x in old {
                    self.set(x);
                    if self.failed {
                        return;
                    }
                }
                self.set(word);
                return;
            }
        }
        if self.values.try_reserve(1).is_err() {
            self.failed = true;
            return;
        }
        self.values.push(word);
    }

    fn finish(&mut self) {
        if !self.bitmap {
            self.values.sort_unstable();
            self.values.dedup();
        }
    }
}

#[derive(Debug)]
struct Entry {
    bitmap: bool,
    values: Box<[u64]>,
}

impl Entry {
    fn any(&self, mut hit: impl FnMut(u64) -> bool) -> bool {
        if !self.bitmap {
            return self.values.iter().copied().any(hit);
        }
        for (i, &bits) in self.values.iter().enumerate() {
            let mut rest = bits;
            while rest != 0 {
                let word = 64 * i as u64 + u64::from(rest.trailing_zeros());
                if hit(word) {
                    return true;
                }
                rest &= rest - 1;
            }
        }
        false
    }
}

#[derive(Debug, Default)]
struct Cache {
    entries: HashMap<Key, Arc<Entry>>,
    positions: HashMap<Span, Arc<Positions>>,
    mu_blocks: HashMap<Span, Arc<MuIndex>>,
    used: usize,
    sealed: bool,
}

#[derive(Debug, Default)]
pub(crate) struct WordIndex {
    cache: Mutex<Cache>,
    // A competing fill falls through. No reader waits on a DB decode.
    writer: Mutex<()>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-115
    pub(crate) two_hit: bool,
    pub(crate) direct: bool,
    pub(crate) mu: Option<bool>,
    pub(crate) build_ns: std::sync::atomic::AtomicUsize,
    pub(crate) mu_pairs: std::sync::atomic::AtomicUsize,
    pub(crate) mu_calls: std::sync::atomic::AtomicUsize,
    pub(crate) direct_rows: std::sync::atomic::AtomicUsize,
    pub(crate) direct_starts: std::sync::atomic::AtomicUsize,
    pub(crate) residues_avoided: std::sync::atomic::AtomicUsize,
    pub(crate) protein_reads_avoided: std::sync::atomic::AtomicUsize,
    #[cfg(feature = "xstats")]
    skipped: std::sync::atomic::AtomicUsize,
}

impl WordIndex {
    pub(crate) fn known(&self, span: impl Into<Span>, scheme: Scheme) -> bool {
        let key = (span.into(), scheme);
        self.cache.lock().is_ok_and(|c| c.entries.contains_key(&key))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1428
    // A successful empty fill represents a checked range with no searchable words
    // (or the validation marker of an existing index, in its own namespace).
    pub(crate) fn record(
        &self,
        span: impl Into<Span>,
        scheme: Scheme,
        fill: impl FnOnce(&mut Words) -> bool,
    ) {
        let span = span.into();
        if span.0 >= span.1 {
            return;
        }
        let key = (span, scheme);
        let Ok(_writer) = self.writer.try_lock() else {
            return;
        };
        {
            let Ok(cache) = self.cache.lock() else {
                return;
            };
            if cache.sealed || cache.used + ROW > BUDGET || cache.entries.contains_key(&key) {
                return;
            }
        }
        let mut words = Words::default();
        if !fill(&mut words) || words.failed() {
            return;
        }
        words.finish();
        let cost = ROW + words.values.len() * size_of::<u64>();
        let Ok(mut cache) = self.cache.lock() else {
            return;
        };
        if cache.used + cost > BUDGET || cache.entries.try_reserve(1).is_err() {
            // Avoid building then discarding the same oversized span on every pass.
            cache.sealed = true;
            return;
        }
        let entry = Entry {
            values: words.values.into_boxed_slice(),
            bitmap: words.bitmap,
        };
        cache.entries.insert(key, Arc::new(entry));
        cache.used += cost;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1418-1428
    pub(crate) fn excludes(
        &self,
        span: impl Into<Span>,
        scheme: Scheme,
        hit: impl FnMut(u64) -> bool,
    ) -> bool {
        let key = (span.into(), scheme);
        let entry = self.cache.lock().ok().and_then(|c| c.entries.get(&key).cloned());
        let excluded = entry.is_some_and(|e| !e.any(hit));
        #[cfg(feature = "xstats")]
        if excluded {
            self.skipped.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
        excluded
    }
}

// Diagnostic builds only. Counts negative predicates, not physical disk reads.
#[cfg(feature = "xstats")]
impl Drop for WordIndex {
    fn drop(&mut self) {
        let negatives = self.skipped.load(std::sync::atomic::Ordering::Relaxed);
        if negatives > 0 && std::env::var_os("LOSAT_X_STATS").is_some_and(|s| s == "1") {
            use std::io::Write;
            let _ = writeln!(std::io::stderr(), "word_index negatives={negatives}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:272-320
#[cfg(unix)]
#[path = "word_index_scope.rs"]
mod scope;
#[cfg(unix)]
pub(super) use scope::for_reopen;
#[cfg(unix)]
pub use scope::{
    database_direct_stats, database_index_stats, with_database_direct_index,
    database_mu_stats, database_query_worker, with_database_mu_index,
    with_database_two_hit_index, with_database_word_index,
};

#[cfg(test)]
#[path = "word_index_tests.rs"]
mod tests;
