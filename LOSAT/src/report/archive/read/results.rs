//! The results of an archive object (`Blast4-get-search-results-reply`): what NCBI's archive
//! reader makes of them for blast_formatter (`CRemoteBlast::GetResultSet`): the alignments of each
//! query (`GetSeqAlignSets`), the masks of each query (`GetMasks`), the Karlin-Altschul
//! parameters (`GetKABlocks`) and the effective search space, length adjustment and matrix of the
//! search statistics (`GetSearchStats`). The reply stays the value read: the Seq-aligns are
//! written again as read by the formats that write them (`asn_types::write::write_value`), and
//! the members NCBI does not read here (`phi-alignments`, `pssm`, `simple-results`) stay in it.

use std::ops::Range;

use rustc_hash::FxHashMap;

use super::request::Queries;
use super::{seq_align_id, seq_loc_id, Stop};
use crate::report::serial::asn_types::table::{member, named};
use crate::report::serial::asn_types::view::V;
use crate::report::serial::asn_types::{Value, M};
use crate::seqid::defline_set::{compare, Sic};
use crate::seqid::ParsedSeqId;

/// The results of a search, as read.
#[derive(Debug)]
pub(crate) struct Results {
    reply: Value,
}

/// A masked range of a query (`CSeqLocInfo` of `GetMasks`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct MaskRange<'a> {
    pub(crate) id: &'a ParsedSeqId,
    pub(crate) from: i64,
    pub(crate) to: i64,
    /// `CSeqLocInfo::ETranslationFrame`: 1, 2, 3, -1, -2, -3, or 0 (`eFrameNotSet`) for a
    /// program that does not translate the query.
    pub(crate) frame: i32,
}

/// The Karlin-Altschul parameters of the results: (lambda, K, H), ungapped and gapped, 0.0 where
/// the reply has no block of the kind.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct KarlinBlocks {
    pub(crate) ungapped: (f64, f64, f64),
    pub(crate) gapped: (f64, f64, f64),
}

/// What `GetResultSet` reads of the search statistics.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct SearchStats {
    pub(crate) effective_search_space: i64,
    pub(crate) length_adjustment: i64,
    /// The matrix of an `rpsblast` or `rpstblastn` service ("Matrix: X").
    pub(crate) matrix: Option<Vec<u8>>,
}

impl Results {
    pub(crate) fn from_value(reply: Value) -> Results {
        Results { reply }
    }

    /// The reply.
    pub(crate) fn reply(&self) -> V<'_> {
        V::new(named::BLAST4_GET_SEARCH_RESULTS_REPLY, &self.reply)
    }

    /// The Seq-aligns of `alignments` (`GetAlignments()`), in order.
    pub(crate) fn alignments(&self) -> Vec<V<'_>> {
        match self
            .reply()
            .get(member::blast4_get_search_results_reply::ALIGNMENTS)
        {
            Some(set) => set.items().collect(),
            None => Vec::new(),
        }
    }

    /// Whether `alignments` holds a Seq-align ([`Results::alignments`] not empty), without
    /// collecting them.
    pub(crate) fn has_alignments(&self) -> bool {
        self.reply()
            .get(member::blast4_get_search_results_reply::ALIGNMENTS)
            .is_some_and(|set| set.items().next().is_some())
    }

    /// `GetSeqAlignSets()`: for each query of `queries` in order (its id: `Queries::query_ids`),
    /// the alignments of that query, as a range of [`Results::alignments`]. The alignments are in
    /// the order of the queries; the id of their first row names the query
    /// ([`QueryIds::assign`]). Refused where that does not tell each hit's query, and where two
    /// queries have one id, also without hits: NCBI's search writes the record of the first in both
    /// places, so the second's letters and title are not in the archive. (NCBI gives each
    /// query the next run of alignments of one id when the id matches its own, and drops the runs
    /// left; with no query, `GetResultSet` gives one empty set: `alignments.resize(1)`.)
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:405-468
    pub(crate) fn alignment_sets(&self, queries: &Queries) -> Result<Vec<Range<usize>>, Stop> {
        let mut runs: Vec<(usize, &ParsedSeqId)> = Vec::new();
        let alignments = self.alignments();
        for (at, align) in alignments.iter().enumerate() {
            let id = seq_align_id(*align, 0)?;
            if runs.last().is_none_or(|(_, run)| *run != id) {
                runs.push((at, id));
            }
        }
        let query_ids = QueryIds::new(queries.query_ids()?);
        if query_ids.shared {
            return Err(Stop::HitsOutOfOrder);
        }
        let ids: Vec<&ParsedSeqId> = runs.iter().map(|(_, id)| *id).collect();
        let places = query_ids.assign(&ids)?;
        // The first alignment of a query after `q`, else the end.
        let mut next = 0;
        let mut start = 0;
        let sets = (0..query_ids.ids.len()).map(|q| {
            while places.get(next).is_some_and(|&place| place <= q) {
                next += 1;
            }
            let end = runs.get(next).map_or(alignments.len(), |(at, _)| *at);
            std::mem::replace(&mut start, end)..end
        });
        Ok(sets.collect())
    }

    /// `GetMasks()`: the masked ranges of each of the `num_queries` queries
    /// (`Queries::num_queries`) of the ids `query_ids` (`Queries::query_ids`). The masks are taken in
    /// order: a mask whose first location's id is not the previous mask's belongs to the query
    /// of exactly that id (of two queries of one id as [`QueryIds::assign`] tells, else refused), or
    /// where no query has it, as NCBI's, to the next query; each interval of
    /// that location (a `packed-int`) is a range, its frame the mask's for a program that translates
    /// the query (`query_translated`, asked only when there are masks), else none.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:489-546
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1990-2017
    // (`_ASSERT`s are not in NCBI's release build. A mask without locations (`front()` of an
    // empty list), or one more query than `GetNumQueries` (`retval[++query_index]`), reads
    // memory the input does not decide; a first location without one id is a null `CConstRef`.)
    pub(crate) fn masks(
        &self,
        num_queries: usize,
        query_ids: Vec<Option<&ParsedSeqId>>,
        query_translated: impl FnOnce() -> Result<bool, Stop>,
    ) -> Result<Vec<Vec<MaskRange<'_>>>, Stop> {
        let mut out: Vec<Vec<MaskRange<'_>>> = vec![Vec::new(); num_queries];
        let Some(masks) = self
            .reply()
            .get(member::blast4_get_search_results_reply::MASKS)
            .filter(|masks| masks.item(0).is_some())
        else {
            return Ok(out);
        };
        let translated = query_translated()?;
        let query_ids = QueryIds::new(query_ids);
        let held = |id: &&ParsedSeqId| query_ids.first.contains_key(id);
        let mut told = Vec::new();
        if query_ids.shared {
            let ids = masks
                .items()
                .filter_map(|mask| seq_loc_id(mask.field(member::blast4_mask::LOCATIONS).item(0)?));
            told = query_ids.assign(&ids.filter(held).collect::<Vec<_>>())?;
        }
        let mut told = told.into_iter();
        let mut previous: Option<&ParsedSeqId> = None;
        let mut index = 0;
        for mask in masks.items() {
            let first =
                mask.field(member::blast4_mask::LOCATIONS)
                    .item(0)
                    .ok_or(Stop::Undefined(
                        "the first location of a mask without locations",
                    ))?;
            let current = seq_loc_id(first);
            let current =
                current.ok_or(Stop::NullPointer("a mask whose first location has no id"))?;
            if query_ids.shared && held(&current) {
                index = told.next().expect("a place for each id that a query has");
                previous = Some(current);
            } else if !previous
                .as_mut()
                .is_some_and(|last| query_ids.goes_on(current, last))
            {
                let next = previous.map_or(0, |_| index + 1);
                index = query_ids.first.get(current).copied().unwrap_or(next);
                previous = Some(current);
            }
            let ranges = out
                .get_mut(index)
                .ok_or(Stop::Undefined("a mask of a query after the last query"))?;
            let (variant, intervals) = first.choice();
            if variant != "packed-int" {
                return Err(Stop::InvalidSelection {
                    module: "NCBI-Seqloc",
                    type_name: "Seq-loc",
                    required: "packed-int",
                    current: variant,
                });
            }
            let frame = mask.field(member::blast4_mask::FRAME).int();
            for interval in intervals.items() {
                let frame = match (translated, frame) {
                    (false, _) => 0,
                    (true, 1..=3) => frame as i32,
                    (true, 4..=6) => 3 - frame as i32,
                    (true, _) => {
                        return Err(Stop::Abort(
                            "a mask frame other than plus1-minus3 of a translated query",
                        ))
                    }
                };
                ranges.push(MaskRange {
                    id: interval.field(member::seq_interval::ID).seq_id(),
                    from: interval.field(member::seq_interval::FROM).int(),
                    to: interval.field(member::seq_interval::TO).int(),
                    frame,
                });
            }
        }
        Ok(out)
    }

    /// The Karlin-Altschul blocks as `GetResultSet` takes them (the pairwise report's footer,
    /// `blast_formatter::pairwise`): in order, a gapped block sets
    /// the gapped parameters and another the ungapped ones, until both kinds are found.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2218-2238
    pub(crate) fn karlin_blocks(&self) -> KarlinBlocks {
        let mut out = KarlinBlocks::default();
        let (mut gapped, mut ungapped) = (false, false);
        let Some(blocks) = self
            .reply()
            .get(member::blast4_get_search_results_reply::KA_BLOCKS)
        else {
            return out;
        };
        for block in blocks.items() {
            let real = |m: M| match block.field(m).value {
                Value::Real(real) => *real,
                other => unreachable!("a REAL of the table, not {other:?}"),
            };
            let params = (
                real(member::blast4_ka_block::LAMBDA),
                real(member::blast4_ka_block::K),
                real(member::blast4_ka_block::H),
            );
            if matches!(
                block.field(member::blast4_ka_block::GAPPED).value,
                Value::Bool(true)
            ) {
                out.gapped = params;
                gapped = true;
            } else {
                out.ungapped = params;
                ungapped = true;
            }
            if gapped && ungapped {
                break;
            }
        }
        out
    }

    /// The search statistics as `GetResultSet` reads them for the `service` of the request: in
    /// each string, "Effective search space used: " and then "Length adjustment: " are removed
    /// where found and the rest read as a number (0 when it is not one; the last string that
    /// has one gives it); for `rpsblast` and `rpstblastn`, the first string (as left) with
    /// "Matrix: " gives the matrix, the rest after the text is removed.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2187-2215
    pub(crate) fn search_stats(&self, service: &[u8]) -> SearchStats {
        let mut out = SearchStats::default();
        let mut stats: Vec<Vec<u8>> = match self
            .reply()
            .get(member::blast4_get_search_results_reply::SEARCH_STATS)
        {
            Some(list) => list.items().map(|text| text.str().to_vec()).collect(),
            None => return out,
        };
        let number = |text: &[u8]| crate::ncbi_str::string_to_int8(text, 0).unwrap_or(0);
        for text in &mut stats {
            if replace_all(text, b"Effective search space used: ") {
                out.effective_search_space = number(text);
            }
            if replace_all(text, b"Length adjustment: ") {
                out.length_adjustment = number(text);
            }
        }
        if service == b"rpsblast" || service == b"rpstblastn" {
            for mut text in stats {
                if replace_all(&mut text, b"Matrix: ") {
                    out.matrix = Some(text);
                    break;
                }
            }
        }
        out
    }
}

/// The ids of the queries, by which their results and masks find them.
struct QueryIds<'a> {
    ids: Vec<Option<&'a ParsedSeqId>>,
    /// The first query of each id.
    first: FxHashMap<&'a ParsedSeqId, usize>,
    /// Whether two queries have one id.
    shared: bool,
}

impl<'a> QueryIds<'a> {
    fn new(ids: Vec<Option<&'a ParsedSeqId>>) -> Self {
        let mut first = FxHashMap::default();
        let mut shared = false;
        for (at, id) in ids.iter().enumerate() {
            if let Some(id) = *id {
                shared |= *first.entry(id).or_insert(at) != at;
            }
        }
        QueryIds { ids, first, shared }
    }

    /// The query of each of `ids`, which are in the order of the queries: one of exactly the id, or
    /// where no query has it, one whose id NCBI matches to it (`CSeq_id::Compare`: `gb|X|` and
    /// `gb|X.1|`). Refused where no choice of queries keeps the order, or more than one does.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:405-468
    // (A null query id, `(*it)->Compare`, is dereferenced only while a run is left.)
    fn assign(&self, ids: &[&ParsedSeqId]) -> Result<Vec<usize>, Stop> {
        let is_of = |id: &ParsedSeqId, exact: bool, query: &ParsedSeqId| {
            id == query || (!exact && compare(id, query) == Sic::Yes)
        };
        let mut only = !self.shared;
        // Each id's first possible query, from the left.
        let mut places = Vec::with_capacity(ids.len());
        let mut at = 0;
        for id in ids {
            let exact = self.first.contains_key(id);
            only &= exact;
            loop {
                let query = self.ids.get(at).ok_or(Stop::HitsOutOfOrder)?;
                let query = query.ok_or(Stop::NullPointer(
                    "a null query id where NCBI groups the alignments by query",
                ))?;
                if is_of(id, exact, query) {
                    break;
                }
                at += 1;
            }
            places.push(at);
        }
        if only {
            return Ok(places);
        }
        // Each id's last possible query, from the right: another one leaves two choices.
        let mut end = self.ids.len();
        for (id, &place) in ids.iter().zip(&places).rev() {
            let exact = self.first.contains_key(id);
            let of = |query: &Option<&ParsedSeqId>| query.is_some_and(|q| is_of(id, exact, q));
            let last = self.ids[..end].iter().rposition(of);
            if last != Some(place) {
                return Err(Stop::HitsOutOfOrder);
            }
            end = place + 1;
        }
        Ok(places)
    }

    /// Whether `id` goes on with the run of `run`, a query's exact id once one was in it: equal,
    /// or a match of NCBI's unless two queries have exactly these ids.
    fn goes_on<'b>(&self, id: &'b ParsedSeqId, run: &mut &'b ParsedSeqId) -> bool {
        if id == *run {
            return true;
        }
        let exact = self.first.contains_key(id);
        let goes_on = !(exact && self.first.contains_key(*run)) && compare(id, run) == Sic::Yes;
        if goes_on && exact {
            *run = id;
        }
        goes_on
    }
}

/// `NStr::Find`, then `NStr::ReplaceInPlace` with the empty string: every `search` removed, each
/// search going on from where the last was removed. Whether one was found.
// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:3401-3428
// (`start_pos` 0 and `max_replace` 0 by default; the search was found, so the first test
// does not return.)
fn replace_all(text: &mut Vec<u8>, search: &[u8]) -> bool {
    let mut from = 0;
    let mut found = false;
    while let Some(at) = text[from..]
        .windows(search.len())
        .position(|window| window == search)
    {
        let at = from + at;
        text.drain(at..at + search.len());
        from = at;
        found = true;
    }
    found
}
