//! The Seq-ids of an XML2/JSON object's Seq-aligns, read once as the numbers of the object's
//! table of Seq-ids ([`AlignRows`]).

use super::archive::prune_seqalign_len;
use super::tabular::Handles;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::seqalign_read::{iter_set, ReadAlign};
use crate::seqid::ParsedSeqId;

/// The number of a row whose Seq-id does not read (`CSeq_align::GetSeq_id` throws): no entry of
/// a table has it. Its readers stop or skip there, each as NCBI does, so the row stays.
const NO_ID: u32 = u32::MAX;

/// A Seq-id that a lookup of the object asks, with the number of its entry in the object's table
/// ([`Handles::number`]) where the caller has it.
pub(super) type Asked<'i> = (Option<u32>, &'i ParsedSeqId);

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1014-1040
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3160-3212
/// The rows of result sets of an XML2/JSON object, each the query's and the subject's Seq-id by
/// the number of its entry in the object's table ([`Handles::number`]), read once for every
/// lookup of the object that asks them. NCBI's readers do not all read the same rows, so both
/// forms are kept: the Seq-aligns as the archive holds them (`whole`: the prefetch's and the
/// replay's) and, where an ungapped search's Seq-align of several Dense-diags or Std-segs
/// becomes one per segment (`PrepareBlastUngappedSeqalign`), the segments' (`split`: the
/// report's), whose Seq-ids can be others than the Seq-align's.
#[derive(Default)]
pub(super) struct AlignRows<'i> {
    /// The Seq-id of each entry of the table that was noted here, by its number.
    ids: Vec<Option<&'i ParsedSeqId>>,
    whole: RowList,
    /// `None` where no Seq-align is split: the report's rows are then `whole`.
    split: Option<RowList>,
}

/// Rows (query, subject) of result sets, in order.
#[derive(Default)]
struct RowList {
    rows: Vec<[u32; 2]>,
    sets: Vec<RowSet>,
}

/// The end of a result set in [`RowList::rows`] (it starts where the one before ends), and of
/// the rows of its Seq-aligns that `PruneSeqalign` keeps: `None` where the pruning throws.
struct RowSet {
    kept: Option<u32>,
    end: u32,
}

/// A count of rows as [`RowSet`] keeps it.
fn row_count(rows: usize) -> u32 {
    u32::try_from(rows).expect("an object's rows are numbered in u32")
}

impl RowList {
    /// Adds the result set `set`, whose first `kept` Seq-aligns the pruning keeps, with each
    /// row's numbers by `numbers`.
    fn add<'i>(
        &mut self,
        set: &[V<'i>],
        kept: Option<usize>,
        ungapped: bool,
        mut numbers: impl FnMut(&ReadAlign<'i>) -> [u32; 2],
    ) {
        // The pruning counts Seq-aligns, the list the rows read of them.
        let (first, rest) = set.split_at(kept.unwrap_or(set.len()));
        for align in iter_set(first, ungapped) {
            self.rows.push(numbers(&align));
        }
        let kept = kept.map(|_| row_count(self.rows.len()));
        for align in iter_set(rest, ungapped) {
            self.rows.push(numbers(&align));
        }
        let end = row_count(self.rows.len());
        self.sets.push(RowSet { kept, end });
    }

    /// The place in `rows` of the first row of the result set `set`.
    fn start(&self, set: usize) -> usize {
        set.checked_sub(1).map_or(0, |before| self.sets[before].end) as usize
    }

    /// Every row of the result set `set`.
    fn all(&self, set: usize) -> &[[u32; 2]] {
        &self.rows[self.start(set)..self.sets[set].end as usize]
    }

    /// The rows of the result set `set` that the pruning keeps, else (`Err`: it throws) all.
    fn kept(&self, set: usize) -> Result<&[[u32; 2]], &[[u32; 2]]> {
        match self.sets[set].kept {
            Some(kept) => Ok(&self.rows[self.start(set)..kept as usize]),
            None => Err(self.all(set)),
        }
    }
}

impl<'i> AlignRows<'i> {
    /// The rows of the result sets `sets` alone ([`Self::add_sets`]).
    pub(super) fn of<'s>(
        sets: impl Iterator<Item = &'s [V<'i>]> + Clone,
        read: (u32, bool),
        table: &mut Handles,
    ) -> Self
    where
        'i: 's,
    {
        let mut rows = AlignRows::default();
        rows.add_sets(sets, &[], read, table);
        rows
    }

    /// Notes `id` in the object's table `table`; the number of its entry.
    pub(super) fn note(&mut self, id: &'i ParsedSeqId, table: &mut Handles) -> u32 {
        let (number, _) = table.number(id);
        let at = number as usize;
        if at >= self.ids.len() {
            self.ids.resize(at + 1, None);
        }
        self.ids[at].get_or_insert(id);
        number
    }

    /// Adds the result sets `sets` pruned to `cut` subjects, of a search that is `ungapped` or
    /// not, whose Seq-ids `table` numbers in the order in which the report looks them up: of
    /// each row the subject's (the `Hit`'s), then the query's. `queries`: the Seq-id of the query
    /// of each set with its number ([`Self::note`]), where the caller has them.
    pub(super) fn add_sets<'s>(
        &mut self,
        sets: impl Iterator<Item = &'s [V<'i>]> + Clone,
        queries: &[(&'i ParsedSeqId, u32)],
        (cut, ungapped): (u32, bool),
        table: &mut Handles,
    ) where
        'i: 's,
    {
        let splits =
            ungapped && (sets.clone()).any(|set| iter_set(set, true).nth(set.len()).is_some());
        let mut whole = std::mem::take(&mut self.whole);
        let mut split = splits.then(RowList::default);
        // Each row's Seq-id before with its number (of a set's first row, its query's): most
        // rows repeat it.
        type Last<'l> = [Option<(&'l ParsedSeqId, u32)>; 2];
        let mut last: Last<'i> = [None; 2];
        let mut numbers = |last: &mut Last<'i>, align: &ReadAlign<'i>| {
            let mut row = [NO_ID; 2];
            for side in [1, 0] {
                let Ok(id) = align.seq_id(side) else { continue };
                row[side] = match last[side] {
                    Some((before, number)) if before == id => number,
                    _ => self.note(id, table),
                };
                last[side] = Some((id, row[side]));
            }
            row
        };
        for (at, set) in sets.enumerate() {
            if let Some(&query) = queries.get(at) {
                last[0] = Some(query);
            }
            let kept = prune_seqalign_len(set, cut, |_, _| {}).ok();
            // The segments first: they hold every Seq-id that the Seq-align gives.
            if let Some(split) = &mut split {
                split.add(set, kept, true, |align| numbers(&mut last, align));
            }
            whole.add(set, kept, false, |align| numbers(&mut last, align));
        }
        self.whole = whole;
        self.split = split;
    }

    /// The Seq-ids noted here with their numbers, each once, in the order of the numbers.
    pub(super) fn entries(&self) -> impl Iterator<Item = (u32, &'i ParsedSeqId)> + '_ {
        (0..)
            .zip(&self.ids)
            .filter_map(|(number, id)| Some((number, (*id)?)))
    }

    /// The Seq-id of the number `number`; `None` for a row whose Seq-id does not read.
    pub(super) fn id(&self, number: u32) -> Option<&'i ParsedSeqId> {
        *self.ids.get(number as usize)?
    }

    /// The rows (query, subject) of the Seq-aligns of the result set `set`, as the archive holds
    /// them, that the pruning keeps; `None` where it throws.
    pub(super) fn whole_kept(&self, set: usize) -> Option<&[[u32; 2]]> {
        self.whole.kept(set).ok()
    }

    /// The subject's Seq-id of the Seq-align `align` of the result sets, counted over all of them
    /// as the archive holds them (the prefetch reads every one, cut or not): the one reference of
    /// each Seq-id noted here, so that equal ids of two rows have one address.
    pub(super) fn prefetch_id(&self, align: usize) -> Option<&'i ParsedSeqId> {
        self.id(self.prefetch_number(align)?)
    }

    /// The number of [`Self::prefetch_id`].
    pub(super) fn prefetch_number(&self, align: usize) -> Option<u32> {
        Some(self.whole.rows.get(align)?[1]).filter(|&number| number != NO_ID)
    }

    /// Every row (query, subject) of the result set `set` as the report reads its Seq-aligns
    /// (split where the search is ungapped), in the order of `read_set`; the pruning is the
    /// reader's (`group_set`).
    pub(super) fn report_rows(&self, set: usize) -> &[[u32; 2]] {
        self.split.as_ref().unwrap_or(&self.whole).all(set)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-150
    /// Pushes to `out` the Seq-ids that the XML2/JSON report of the result set `set` looks up,
    /// in order: of each row that the pruning keeps (every row where it throws) the subject's,
    /// then the query's, each run of equal ones once, with its number; a row whose Seq-id does
    /// not read adds none.
    pub(super) fn push_lookups(&self, set: usize, out: &mut Vec<Asked<'i>>) {
        let list = self.split.as_ref().unwrap_or(&self.whole);
        let (Ok(rows) | Err(rows)) = list.kept(set);
        let mut last = [NO_ID; 2];
        for row in rows {
            for side in [1, 0] {
                let Some(id) = self.id(row[side]) else {
                    continue;
                };
                if std::mem::replace(&mut last[side], row[side]) != row[side] {
                    out.push((Some(row[side]), id));
                }
            }
        }
    }
}

/// The numbered rows of an XML2/JSON object's plan (`PrefetchAligns::numbered`): of the held
/// report's result sets that it flushes (`PrefetchAligns::held`; `located`: the `-subject` Bioseq
/// that the query location of each takes, whose title the flush makes; `titles`: whether a title
/// may bind Seq-ids, `ScopeBioseqs::titles_may_bind`) and of its own
/// (`PrefetchAligns::sets`), both of the object's one table (`PrefetchAligns::table`).
#[derive(Clone, Copy)]
pub(super) struct NumberedRows<'p> {
    pub(super) held: &'p AlignRows<'p>,
    pub(super) located: &'p [Option<usize>],
    pub(super) titles: bool,
    pub(super) own: &'p AlignRows<'p>,
}

#[cfg(test)]
#[path = "align_rows_tests.rs"]
mod tests;
