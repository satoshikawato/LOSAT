//! Line RG-KB item 7d: the earlier query records whose letters a later record's repeat reads
//! (`query_batch::RepeatQuery`), the one owner of them for every program whose batches no longer
//! hold an earlier batch's records (BLASTN's LOSAT_X_BNQPACK store, BLASTX's and RPSTBLASTN's
//! reader batches, the library's BLASTX).
//!
//! NCBI's scope holds every query record of a run whose scope spans it (`-subject`, the XML
//! family), so a later record's set-up finds the earlier record's Bioseq by its ids. LOSAT finds
//! such a record in one of two ways, by what the input allows, and what a run without repeated ids
//! costs is the same as without this module:
//! - an input that can be read again (a regular query file; the library's records in memory)
//!   keeps nothing ahead and reads the earlier records again when a repeat asks for them
//!   (`EarlierRecords::read_again`, whose reader is the program's: `ReadAgain`);
//! - one that cannot (the standard input, a pipe, an imported search strategy's queries) keeps,
//!   as the records leave the program (`EarlierRecords::keep`), the records listed before the
//!   search where its records are all read then (`Keep::Listed`: BLASTN,
//!   `query_batch::repeated_earlier`; empty in a run without repeated ids, which keeps nothing),
//!   else every record of a run whose later batches can repeat an earlier one's ids
//!   (`Keep::Every`: a streamed input, which cannot know them before).
//!
//! Records asked of the input read again are kept once read, so a second repeat of one record
//! reads it once.

use anyhow::Result;
use std::collections::BTreeMap;
use std::sync::Mutex;

/// The program's reading again of its query input (`EarlierRecords::read_again`): of the input
/// records asked (ascending and distinct), those it could read, by input record. A record that
/// the input no longer holds is left out (the file changed during the search): the caller's error.
pub(crate) type ReadAgain<'a, R> =
    Box<dyn Fn(&[usize]) -> Result<Vec<(usize, R)>> + Send + Sync + 'a>;

/// Which of the records leaving the program `EarlierRecords::keep` keeps, besides those its
/// caller names (the repeats that the scopes knew ahead: `QueryScopes::read_ahead`).
#[derive(Debug, PartialEq, Eq)]
pub(crate) enum Keep {
    /// The input records listed (ascending and distinct): those a later record repeats, known
    /// before the search. Empty: none (a run without repeated ids, or an input read again).
    Listed(Vec<usize>),
    /// Every record: a later batch's repeat can read any earlier record of the run, which the
    /// program can neither know before the search nor read again.
    Every,
}

/// The earlier query records of a run that its repeats read (the module's): those kept, by input
/// record, what else is kept (`keep`), and the program's reading again of an input that allows it
/// (`again`).
pub(crate) struct EarlierRecords<'a, R> {
    held: Mutex<BTreeMap<usize, R>>,
    keep: Keep,
    again: Option<ReadAgain<'a, R>>,
}

impl<'a, R: Clone> EarlierRecords<'a, R> {
    /// The earlier records of an input that can be read again (`again`): none is kept ahead.
    pub(crate) fn read_again(again: ReadAgain<'a, R>) -> Self {
        Self {
            held: Mutex::new(BTreeMap::new()),
            keep: Keep::Listed(Vec::new()),
            again: Some(again),
        }
    }

    /// The earlier records of an input that cannot be read again: those `keep` keeps.
    pub(crate) fn held(keep: Keep) -> Self {
        Self {
            held: Mutex::new(BTreeMap::new()),
            keep,
            again: None,
        }
    }

    /// Whether a record leaving the program can be kept only where its caller names it: no
    /// record is listed and not every one is kept (a run without repeated ids read before its
    /// search, an input read again), so the caller's look at each record can be skipped.
    pub(crate) fn keeps_named_only(&self) -> bool {
        matches!(&self.keep, Keep::Listed(listed) if listed.is_empty())
    }

    /// Keeps the input record `input` as it leaves the program (`record`, made only where it is
    /// kept: a move where the program drops it, else a copy; `None` where the program does not
    /// hold its letters) where a later repeat reads it: `named` by the caller, listed, or every
    /// record (`Keep`). A record kept already stays as it is.
    pub(crate) fn keep(&self, input: usize, named: bool, record: impl FnOnce() -> Option<R>) {
        let wanted = named
            || match &self.keep {
                Keep::Listed(listed) => listed.binary_search(&input).is_ok(),
                Keep::Every => true,
            };
        if !wanted {
            return;
        }
        let mut held = self
            .held
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if let std::collections::btree_map::Entry::Vacant(entry) = held.entry(input) {
            if let Some(record) = record() {
                entry.insert(record);
            }
        }
    }

    /// The earlier records `wanted` (ascending and distinct), in that order: each kept one, else
    /// read again where the input allows it (then kept); `None` for a record neither holds (the
    /// input changed during the search, or a record the rule did not keep): the caller's error.
    pub(crate) fn records(&self, wanted: &[usize]) -> Result<Vec<Option<R>>> {
        debug_assert!(wanted.windows(2).all(|pair| pair[0] < pair[1]));
        let mut held = self
            .held
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some(again) = &self.again {
            let missing: Vec<usize> = wanted
                .iter()
                .copied()
                .filter(|input| !held.contains_key(input))
                .collect();
            if !missing.is_empty() {
                held.extend(again(&missing)?);
            }
        }
        Ok(wanted
            .iter()
            .map(|input| held.get(input).cloned())
            .collect())
    }
}

#[cfg(test)]
#[path = "earlier_records_tests.rs"]
mod tests;
