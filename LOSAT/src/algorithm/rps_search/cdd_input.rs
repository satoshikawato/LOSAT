//! The conserved-domain input of DELTA-BLAST's PSSM (`CCddInputData`): the domain hits of the
//! RPS search are filtered by their E-value, the overlapping hits of one domain are trimmed, and
//! the alignment of the hits' columns with the query is made, which `core::psi::cd_stages` turns
//! into the PSSM.
//!
//! NCBI keeps the ranges of a hit as `CRange<int>` made of a start and an end that the range
//! reads as closed (`GetTo` is the last position, `GetToOpen` one past it), while `CCddInputData`
//! builds them as start and start plus length: a segment of `n` columns at `f` is the range
//! `f..f+n`, `n + 1` positions long. The intersection, the emptiness and the comparisons of the
//! trimming read that range, the columns of the alignment its `n`. `Range` holds `from` and the
//! closed `to` so that each test below is NCBI's.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:96-330
//! NCBI reference (598d8ae6): c++/include/algo/blast/api/cdd_pssm_input.hpp:195-400
//! NCBI reference (598d8ae6): c++/include/util/range.hpp:105-381

use std::cmp::Ordering;
use std::collections::HashMap;

use crate::core::psi::{CdCell, CdColumn, PsiCdMsa};
use crate::seqdb::rps::{CdProfileFiles, RpsOpenError};
use crate::seqid::defline_set::{compare, compare_ordered, match_keys, Sic};
use crate::seqid::model::ParsedSeqId;

/// A `CRange<int>` as `CCddInputData` uses it: `from` and the closed end `to` (`GetTo`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Range {
    pub(crate) from: i32,
    pub(crate) to: i32,
}

impl Range {
    /// `COpenRange::Empty`: the open end `to + 1` is not past `from`.
    fn is_empty(self) -> bool {
        self.to < self.from
    }

    /// `COpenRange::IntersectionWith`: the later start and the earlier end.
    fn intersection(self, other: Range) -> Range {
        Range {
            from: self.from.max(other.from),
            to: self.to.min(other.to),
        }
    }
}

/// One aligned segment of a hit (`CHitSegment`): a run of the query and of the domain's columns.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Segment {
    pub(crate) query: Range,
    pub(crate) subject: Range,
}

impl Segment {
    /// `CHitSegment::AdjustRanges`.
    fn adjust(&mut self, d_from: i32, d_to: i32) {
        self.query.from += d_from;
        self.query.to += d_to;
        self.subject.from += d_from;
        self.subject.to += d_to;
    }

    /// `CHitSegment::IsEmpty`.
    fn is_empty(&self) -> bool {
        self.query.from > self.query.to || self.subject.from > self.subject.to
    }
}

/// A hit of the domain search (`CHit`): the domain, its E-value and the aligned segments.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Hit {
    /// The Seq-align id of the domain.
    pub(crate) id: ParsedSeqId,
    /// The domain's OID in the domain database, whose files hold its columns.
    pub(crate) oid: u32,
    pub(crate) e_value: f64,
    pub(crate) segments: Vec<Segment>,
}

/// What LOSAT does not run as NCBI does.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum CddRefusal {
    /// Two domain hits whose ids are patent ids with one sequence number of two patents:
    /// `CSeq_id::CompareOrdered`, and so NCBI's sort of the hits, orders them by their addresses
    /// in memory (`compare_ordered`'s `None`).
    PatentOrder(String, String),
    /// Two domain hits whose ids `CSeq_id::Match` finds to be one domain while `CompareOrdered`
    /// sorts them apart, or the reverse: NCBI's sort of the hits is then not by a strict order,
    /// and its result is its C++ library's.
    IdOrder(String, String),
    /// A hit segment of negative length or start: NCBI writes outside its alignment.
    Range(String),
}

impl CddRefusal {
    /// The text after `... is not supported by LOSAT's DELTABLAST`'s subject.
    pub(crate) fn message(&self) -> String {
        match self {
            CddRefusal::PatentOrder(a, b) => format!(
                "a query whose domain hits {a} and {b} have patent ids with one sequence number of two patents (NCBI BLAST+ orders such ids by their addresses in memory) is not supported by LOSAT's DELTABLAST"
            ),
            CddRefusal::IdOrder(a, b) => format!(
                "a query whose domain hits {a} and {b} have ids that NCBI BLAST+ finds to be one domain but sorts as two, or sorts as one but finds to be two, is not supported by LOSAT's DELTABLAST"
            ),
            CddRefusal::Range(id) => format!(
                "a query whose domain hit {id} has a segment of negative length or start (NCBI BLAST+ writes outside its alignment) is not supported by LOSAT's DELTABLAST"
            ),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:335-376
/// The hit of a gapped alignment: its segments of aligned letters (the gaps of either sequence
/// are dropped), each `len` columns from `query_start` and `subject_start` (0-based).
pub(crate) fn hit_of_segments(
    id: ParsedSeqId,
    oid: u32,
    e_value: f64,
    aligned: impl IntoIterator<Item = (i32, i32, i32)>,
) -> Hit {
    Hit {
        id,
        oid,
        e_value,
        segments: aligned
            .into_iter()
            .map(|(query, subject, len)| Segment {
                query: Range {
                    from: query,
                    to: query + len,
                },
                subject: Range {
                    from: subject,
                    to: subject + len,
                },
            })
            .collect(),
    }
}

/// NCBI's error where a Seq-align of the domain search lacks its E-value (`included_hits`).
pub(crate) const EVALUE_NOT_FOUND: &str = "Evalue not found in Seq-align";

// NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:151-165
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1185-1190
/// `x_ProcessAlignments`: the hits whose E-value is below the domains' inclusion threshold (the
/// lowest accepted is -1), or NCBI's error (`EVALUE_NOT_FOUND`, thrown before any hit is kept)
/// where a hit's Seq-align lacks its E-value (`seqalign_evalue_absent`: a NaN, which an RPS
/// profile whose 1.2 K is infinite gives a score whose exponential underflows).
pub(crate) fn included_hits(
    hits: Vec<Hit>,
    inclusion_ethresh: f64,
) -> Result<Vec<Hit>, &'static str> {
    if hits
        .iter()
        .any(|hit| crate::report::serial::seqalign::seqalign_evalue_absent(hit.e_value))
    {
        return Err(EVALUE_NOT_FOUND);
    }
    Ok(hits
        .into_iter()
        .filter(|hit| hit.e_value >= -1.0 && hit.e_value < inclusion_ethresh)
        .collect())
}

impl Hit {
    /// `CHit::IsEmpty`.
    fn is_empty(&self) -> bool {
        self.segments.iter().all(Segment::is_empty)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:442-538
    /// The intersection of `CHit` with a list of ranges: the segments cut to the sorted `ranges`,
    /// by the subject's positions or the query's.
    fn intersect_with_ranges(&mut self, ranges: &[Range], by_subject: bool) {
        let mut slots: Vec<Option<Segment>> = std::mem::take(&mut self.segments)
            .into_iter()
            .map(Some)
            .collect();
        let mut new_segments: Vec<Segment> = Vec::new();
        let mut range = 0;
        let mut at = 0;
        while at < slots.len() && range < ranges.len() {
            let segment = slots[at].expect("segments before `at` are looked at once");
            let seg_range = if by_subject {
                segment.subject
            } else {
                segment.query
            };
            // The ranges strictly below the segment.
            while range < ranges.len() && ranges[range].to < seg_range.from {
                range += 1;
            }
            if range == ranges.len() {
                break;
            }
            let intersection = seg_range.intersection(ranges[range]);
            if intersection == seg_range {
                at += 1;
                continue;
            }
            if intersection.is_empty() {
                slots[at] = None;
                at += 1;
                continue;
            }
            while range < ranges.len() && ranges[range].from < seg_range.to {
                let d_from = seg_range.from.max(ranges[range].from) - seg_range.from;
                let d_to = seg_range.to.min(ranges[range].to) - seg_range.to;
                let mut piece = segment;
                piece.adjust(d_from, d_to);
                new_segments.push(piece);
                range += 1;
            }
            slots[at] = None;
            at += 1;
        }
        // The segments behind the last range have an empty intersection.
        for slot in &mut slots[at..] {
            *slot = None;
        }
        new_segments.extend(slots.into_iter().flatten());
        // `compare_hitseg_range`: by the subject's start (Rust's stable sort keeps equal starts in
        // intersection order; PD-LOSAT-NCBI-DEFECTS 1.128 / Owner Q-DL-SEGTIE=A, 2026-11-26).
        new_segments.sort_by_key(|segment| segment.subject.from);
        self.segments = new_segments;
    }

    /// The intersection of `CHit` with another hit: this hit's segments cut to the other hit's ranges.
    fn intersect_with(&mut self, other: &Hit, by_subject: bool) {
        let mut ranges: Vec<Range> = other
            .segments
            .iter()
            .map(|segment| {
                if by_subject {
                    segment.subject
                } else {
                    segment.query
                }
            })
            .collect();
        // `compare_range`
        ranges.sort_by_key(|range| (range.from, range.to));
        self.intersect_with_ranges(&ranges, by_subject);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:569-755
    /// `CHit::Subtract`: takes the query range that `hit` covers out of this hit's segments.
    fn subtract(&mut self, hit: &Hit) {
        if self.is_empty() || hit.is_empty() {
            return;
        }
        let (Some(first), Some(last)) = (hit.segments.first(), hit.segments.last()) else {
            return;
        };
        let from = first.query.from;
        let to = last.query.to;
        let segments = &self.segments;
        // No overlap between the hits.
        if segments[0].query.from >= to || segments[segments.len() - 1].query.to <= from {
            return;
        }
        let mut new_segments: Vec<Segment> = Vec::with_capacity(segments.len());
        let mut at = 0;
        // The segments that end before the subtracted hit starts stay.
        while at < segments.len() && segments[at].query.to <= from {
            new_segments.push(segments[at]);
            at += 1;
        }
        // Nothing of the hit overlaps the subtracted one: no change.
        if at == segments.len() || segments[at].query.from > to {
            return;
        }
        if segments[at].query.to > to {
            // The segment covers the whole subtracted hit: what is left and right of it.
            let mut right = segments[at];
            if segments[at].query.from < from {
                let mut left = segments[at];
                left.adjust(0, from - segments[at].query.to);
                new_segments.push(left);
            }
            right.adjust(to - right.query.from, 0);
            new_segments.push(right);
            at += 1;
            new_segments.extend_from_slice(&segments[at..]);
        } else {
            // A segment inside the subtracted hit is deleted, one that starts before it ends there.
            if segments[at].query.from < from {
                let mut kept = segments[at];
                kept.adjust(0, from - segments[at].query.to);
                new_segments.push(kept);
            }
            at += 1;
            while at < segments.len() && segments[at].query.to <= to {
                at += 1;
            }
            if at < segments.len() {
                if segments[at].query.from < to {
                    let mut kept = segments[at];
                    kept.adjust(to - segments[at].query.from, 0);
                    new_segments.push(kept);
                }
                at += 1;
                new_segments.extend_from_slice(&segments[at..]);
            }
        }
        self.segments = new_segments;
    }
}

/// The text of an id for LOSAT's messages.
fn id_label(id: &ParsedSeqId) -> String {
    let mut out = Vec::new();
    crate::seqid::label::fasta(id, &mut out);
    String::from_utf8_lossy(&out).into_owned()
}

// NCBI reference (598d8ae6): c++/include/algo/blast/api/cdd_pssm_input.hpp:393-404
// NCBI reference (598d8ae6): c++/include/objects/seqloc/Seq_id.hpp:1067-1070
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:392-482
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Patent_seq_id.cpp:60-67
/// Refuses the hits, sorted by `compare_ordered` and E-value, whose order NCBI's sort leaves to
/// its C++ library. `compare_hits_by_seqid_eval` orders two hits by their E-values where their
/// ids match (`CSeq_id::Match`: `compare`'s `Yes`) and by `CSeq_id::CompareOrdered` where they do
/// not: that is LOSAT's order only when the ids of each run of hits that `compare_ordered` finds
/// equal match one another and no id matches one of another run. Otherwise the comparison is not
/// a strict order and NCBI's result is its sort's; for two patent ids with one sequence number of
/// two patents (`compare_ordered`'s `None`, which the sort takes as equal, so that they fall in
/// one run) it is the order of the hits' ids in memory. A run's pairs are each compared; the
/// pairs of two runs only where their ids share a key (`match_keys`, a necessary condition of a
/// match).
fn refuse_mixed_ids(hits: &[Hit]) -> Result<(), CddRefusal> {
    let mut run_of = Vec::with_capacity(hits.len());
    let mut start = 0;
    for (at, hit) in hits.iter().enumerate() {
        if at > 0
            && compare_ordered(&hits[at - 1].id, &hit.id).is_some_and(|o| o != Ordering::Equal)
        {
            start = at;
        }
        for earlier in &hits[start..at] {
            let labels = || (id_label(&earlier.id), id_label(&hit.id));
            match compare_ordered(&earlier.id, &hit.id) {
                None => {
                    let (a, b) = labels();
                    return Err(CddRefusal::PatentOrder(a, b));
                }
                Some(_) if compare(&earlier.id, &hit.id) != Sic::Yes => {
                    let (a, b) = labels();
                    return Err(CddRefusal::IdOrder(a, b));
                }
                Some(_) => {}
            }
        }
        run_of.push(start);
    }
    let mut buckets: HashMap<u64, Vec<usize>> = HashMap::new();
    let mut keys = Vec::new();
    for (at, hit) in hits.iter().enumerate() {
        keys.clear();
        match_keys(&hit.id, &mut keys);
        keys.sort_unstable();
        keys.dedup();
        for &key in &keys {
            buckets.entry(key).or_default().push(at);
        }
    }
    // The first such pair in the hits' order, whatever the order of the buckets.
    let mut first: Option<(usize, usize)> = None;
    for members in buckets.values() {
        for (i, &a) in members.iter().enumerate() {
            for &b in &members[i + 1..] {
                if run_of[a] != run_of[b] && compare(&hits[a].id, &hits[b].id) == Sic::Yes {
                    first = Some(first.map_or((a, b), |pair| pair.min((a, b))));
                }
            }
        }
    }
    match first {
        Some((a, b)) => Err(CddRefusal::IdOrder(
            id_label(&hits[a].id),
            id_label(&hits[b].id),
        )),
        None => Ok(()),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:168-219
/// `x_RemoveMultipleCdHits`: the hits sorted by domain (`CSeq_id::CompareOrdered`) and E-value,
/// and each trimmed by the kept hits of its domain (`CSeq_id::Match`) so that no query range of a
/// domain is counted twice; a hit left empty is dropped. Hits whose order NCBI leaves to its C++
/// library are refused (`refuse_mixed_ids`).
pub(crate) fn remove_multiple_cd_hits(mut hits: Vec<Hit>) -> Result<Vec<Hit>, CddRefusal> {
    if hits.len() < 2 {
        return Ok(hits);
    }
    // `compare_hits_by_seqid_eval`: the domain's id, then the E-value. Rust's stable sort keeps hits
    // of one domain with one E-value in the order of the domain search's results; NCBI's sort
    // leaves them in the order its C++ library's sort gives, which can trim a hit of the domain
    // differently (PD-LOSAT-NCBI-DEFECTS, approved difference of version 1.128; Owner, 2026-11-24).
    // Two ids that `compare_ordered` leaves to addresses (`None`) sort as equal, so that the order
    // stays total, and `refuse_mixed_ids` refuses them.
    hits.sort_by(|a, b| {
        compare_ordered(&a.id, &b.id)
            .unwrap_or(Ordering::Equal)
            .then_with(|| a.e_value.partial_cmp(&b.e_value).unwrap_or(Ordering::Equal))
    });
    refuse_mixed_ids(&hits)?;
    let mut kept: Vec<Hit> = Vec::with_capacity(hits.len());
    let mut hits = hits.into_iter();
    kept.extend(hits.next());
    for mut hit in hits {
        // Each kept hit of the same domain, the last first.
        let mut emptied = false;
        for earlier in kept.iter().rev() {
            if compare(&hit.id, &earlier.id) != Sic::Yes {
                break;
            }
            // The kept hit cut to this hit's subject ranges, with its own query ranges.
            let mut intersection = earlier.clone();
            intersection.intersect_with(&hit, true);
            hit.subtract(&intersection);
            if hit.is_empty() {
                emptied = true;
                break;
            }
        }
        if !emptied {
            kept.push(hit);
        }
    }
    Ok(kept)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:222-272
/// `x_FillHitsData` and `x_CreateMsa`: the alignment of the kept hits' columns with the query,
/// one row for each hit with the columns of its segments in place (`place_cells`); the columns'
/// data come from the domain database's `.wcounts` and `.obsr` files. `query`: the searched
/// letters (a `-query_loc` range's), whose record starts `range_start` letters before them (0
/// without a range): the hits' query starts are the record's (`DomainSide::hits`).
pub(crate) fn build_msa(
    query: &[u8],
    hits: &[Hit],
    files: &CdProfileFiles,
    range_start: usize,
) -> Result<PsiCdMsa, anyhow::Error> {
    let mut columns: Vec<CdColumn> = Vec::new();
    // Each segment's cells: the hit, the record position of its first column and the index of
    // that column in `columns`, in the hits' and segments' order.
    let mut segments: Vec<(usize, usize, usize, usize)> = Vec::new();
    for (index, hit) in hits.iter().enumerate() {
        // The profile's columns that the hit's segments read, at most up to the last one's end
        // (`CdHitData`: a few reads for the hit).
        let end = hit
            .segments
            .iter()
            .map(|segment| {
                i64::from(segment.subject.from) + i64::from(segment.query.to - segment.query.from)
            })
            .max()
            .map_or(0, |end| usize::try_from(end).unwrap_or(0));
        let mut data = files.hit(hit.oid as usize, end);
        for segment in &hit.segments {
            let len = segment.query.to - segment.query.from;
            if len < 0 || segment.query.from < 0 || segment.subject.from < 0 {
                anyhow::bail!(CddRefusal::Range(id_label(&hit.id)).message());
            }
            let from = segment.subject.from as usize;
            let data = data
                .columns(from, from + len as usize)
                .map_err(open_error)?;
            segments.push((
                index,
                segment.query.from as usize,
                len as usize,
                columns.len(),
            ));
            columns.extend(
                data.wfreqs
                    .into_iter()
                    .zip(data.iobsr)
                    .map(|(wfreqs, iobsr)| CdColumn { wfreqs, iobsr }),
            );
        }
    }
    let rows = place_cells(&segments, hits.len(), query.len(), range_start)?;
    Ok(PsiCdMsa {
        query: query.to_vec(),
        rows,
        columns,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:240-283
/// The cells of the kept hits in NCBI's one array of `hits * length` cells: hit h's cell at record
/// position q at index h * length + q (`segments`: each segment's hit, first record position,
/// length and first column, `build_msa`), each write in the hits' order over the ones before, so a
/// range that starts past 1 shifts or spills them into the next hits' rows (NCBI's deterministic
/// result). Where an index reaches the array's end NCBI writes past its heap block; LOSAT then
/// places every hit at the range's own coordinates (q - `range_start`; PD-LOSAT-NCBI-DEFECTS
/// approved exception 37, `Q-DL-QLOC=B`). Without a range, or with one that starts at 1, every
/// position is inside its row and both placements are the same.
fn place_cells(
    segments: &[(usize, usize, usize, usize)],
    hits: usize,
    length: usize,
    range_start: usize,
) -> Result<Vec<Vec<CdCell>>, anyhow::Error> {
    let cells = hits * length;
    let past_end = segments
        .iter()
        .any(|&(hit, from, len, _)| len > 0 && hit * length + from + len > cells);
    if !past_end {
        let mut flat = vec![CdCell::UNALIGNED; cells];
        for &(hit, from, len, column) in segments {
            for offset in 0..len {
                flat[hit * length + from + offset] = CdCell::aligned(column + offset);
            }
        }
        return Ok(if length == 0 {
            vec![Vec::new(); hits]
        } else {
            flat.chunks_exact(length).map(<[CdCell]>::to_vec).collect()
        });
    }
    let mut rows = vec![vec![CdCell::UNALIGNED; length]; hits];
    for &(hit, from, len, column) in segments {
        let inside = from >= range_start && from - range_start + len <= length;
        debug_assert!(inside, "a domain hit outside the searched range");
        if !inside {
            anyhow::bail!(
                "LOSAT internal error: a domain hit at {from}..{} lies outside the searched range {range_start}..{}",
                from + len,
                range_start + length
            );
        }
        for offset in 0..len {
            rows[hit][from - range_start + offset] = CdCell::aligned(column + offset);
        }
    }
    Ok(rows)
}

/// NCBI's error of the RPS files as the engine's (exit status 3), LOSAT's refusal as its own.
pub(crate) fn open_error(error: RpsOpenError) -> anyhow::Error {
    match error {
        RpsOpenError::Ncbi(text) => crate::blastinput::app::engine_error(&text),
        RpsOpenError::Refused(text) => anyhow::anyhow!(text),
    }
}

#[cfg(test)]
#[path = "cdd_input_tests.rs"]
mod tests;
