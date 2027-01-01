//! EXPERIMENT (LOSAT_X_PAIRWISEPAR): the per-query parts of the pairwise reports (outfmt 0, and the
//! query-anchored 1 to 4) of BLASTN, TBLASTX, BLASTP, TBLASTN and BLASTX (RPSTBLASTN with BLASTX's
//! writer) formatted on the search's pool, and BLASTN's and BLASTP's outfmt 0
//! rows (`algorithm/blastn/pairwise.rs`, `pairwise_hits`; `algorithm/blastp/blast_engine.rs`,
//! `build_pairwise_hits`) made on it.
//!
//! The writers (`write_blastn_pairwise_report`, `write_tblastx_pairwise_report`,
//! `write_blastp_pairwise_report` in `pairwise.rs`) run on the thread of the search's loop while
//! the other threads of the pool wait. megablast q100 x 16S (`-subject`, 12 NCBI query batches,
//! LOSAT_X_RPTSTREAM writes each batch's reports after its search) spent 1.4-2.0 s of 7-10 s on
//! that thread at 8 and 16 threads (local, 2026-10-19), 0.26 s of it in the rows; TBLASTX's
//! outfmt 0 text 0.41 s of the genome 3 x 3 input at 16 threads, after LOSAT_X_TBXRPTPAR.
//!
//! The writers of the five programs have one shape (`write`; TBLASTN gives it no pool, BLASTX
//! the pool of a query batch whose searches are done, `write_blastx_pairwise_report`): after the
//! prolog, for each query its warnings
//! (`QueryWarnings`), then its head (`QuerySections::head`: `\n\n`, the query's header, and
//! either "No hits found" with its footer or the description table and a blank line), the
//! alignments of each of the first `num_alignments` subjects in the order of the table
//! (`QuerySections::subject`) and its footer (`QuerySections::foot`); the epilog after the last.
//! Each part reads only its query's hits (grouped by subject, `QueryGroup`), the subject titles
//! and the report's fixed data.
//!
//! What the switch changes (read once per process, `mode`), when the caller gives a pool of two
//! threads or more (`pool`) and there is no format observer (`FormatProbe`, which flushes around
//! every subject and HSP; the Web adapter): the queries are taken in windows whose estimated
//! bytes (`query_estimate`) reach `WINDOW_BYTES_PER_THREAD` per thread (at least one query), and
//! the pool groups each window's hits. The window's pieces (a query's head, runs of its
//! alignments of about `PIECE_BYTES` estimated bytes, cut between HSPs, also within one
//! subject's, or the one section of a query-anchored report, `QuerySections::alignments`, and its
//! footer) are formatted by the pool into one buffer each, in chunks of at
//! most the same estimated bytes (at least one piece); the calling thread writes a chunk's
//! buffers in order, each query's warnings before its head, before the next chunk is formatted.
//! BLASTN's rows: each subject's HSP list of each query on the pool, collected in the list order
//! (also with a format observer: the rows are values, not writes). BLASTP's rows: each hit of the
//! final list on the pool, collected in the list order, the first error in that order.
//!
//! Why the bytes are those of the serial writer: every piece is the serial writer's calls on the
//! same arguments (the same functions, `write_serial` calls them on the writer), into a buffer
//! instead of the writer. An HSP's text reads only that HSP and its subject's title
//! (`write_subject_alignments_part`). Whether it has a heading depends on the HSP shown last before
//! it, in its hit or an earlier one, and with `-html` the heading's rank on every heading before it
//! (`AlignmentDisplay`): the serial writer carries that display along, and a piece asks it once, at
//! the place of the first HSP that it writes (`DisplayAt::before`, `QueryGroup::display_before`).
//! The pieces are collected by index and written in the serial
//! order; the warnings come where the serial writer writes them (before the query's head, after a
//! flush). A piece whose call fails has its bytes up to the failure written, then the error, as
//! the serial writer's buffer would. No value is summed across queries. The same bytes go to the
//! writer in larger writes; a failed write stops the report as before. Each row is the serial
//! function of its HSP list.
//!
//! Off (the serial writer, `write_serial`): the switch off (`LOSAT_X_PAIRWISEPAR=0`);
//! no pool or one of one thread (`-num_threads 1`,
//! builds without the `parallel` feature, Wasm without threads); a format observer (the text
//! only); a caller that gives no pool.
//!
//! Memory: formatted text of at most `WINDOW_BYTES_PER_THREAD` x threads estimated bytes (16 MiB
//! at 16 threads) plus one piece (`PIECE_BYTES` plus one HSP) at a time, also for one large
//! query; the groups of one window of queries. The estimates count the report's lines
//! (`hit_estimate` at its `-line_length`), so the budget holds at every line length.
//!
//! BLASTN's and TBLASTX's outfmt 0 make their rows a window of queries at a time (line DBID, ID4f
//! and ID4t): the windows of `query_windows` over the queries' estimates (`query_estimate_of` of
//! their HSPs' lengths, before any row is made) with `window_bytes` of the pool (one thread's
//! budget without a pool, also with the switch off), each written (`write` of the window,
//! `first_query` its first query) before the next window's rows are made, as NCBI formats one
//! query's result set at a time (`PrintOneResultSet`). With the same budget a row window is one
//! window of the parallel writer. Not where the caller's hit records or a format observer read
//! every row (the Web adapter; `algorithm::blastn::blast_engine::run`,
//! `algorithm::tblastx::blast_engine::run_impl::rows_up_front`).

use rustc_hash::FxHashMap;
use std::io;
use std::sync::OnceLock;

use super::pairwise::PairwiseHit;
use super::query_warnings::{QueryWarnings, ReportHook, ReportHooks, ReportPlace};
use super::subject_titles::SubjectTitles;
use crate::api::local_blast::{FormatProbe, HspIndex};
use crate::report::ostream::{DisplaySeqalign, ReportWrite};
use crate::utils::threading::SearchPool;

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use rayon::prelude::*;

/// The estimated bytes of a run of subjects' alignments formatted as one piece.
const PIECE_BYTES: usize = 256 << 10;

/// The estimated bytes of a window per thread of the pool.
const WINDOW_BYTES_PER_THREAD: usize = 1 << 20;

// No NCBI counterpart: chooses which threads format the report; it does not change any value NCBI
// computes. Read once per process.
/// LOSAT_X_PAIRWISEPAR, a strict-set switch: on unless it is `0` (`utils/xswitch.rs`).
pub(crate) fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_PAIRWISEPAR"))
}

/// The pool the pairwise writers format on (`Some` with the switch on and a pool of two threads
/// or more), or `None` for the serial writer.
pub(crate) fn pool<'p, 'q>(pool: &'p SearchPool<'q>) -> Option<&'p SearchPool<'q>> {
    const PARALLEL: bool = cfg!(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ));
    (PARALLEL && on() && pool.enabled() && pool.threads() > 1).then_some(pool)
}

/// What the heading of a subject does where NCBI's display tries it at an alignment
/// (`AlignmentDisplay`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum HeadingStarts {
    /// The heading is made.
    Once,
    /// The heading is started and throws: its title cannot be made, so the next alignment tries
    /// a heading again.
    EachAlignment,
    /// None is started, and no alignment of the subject is shown: the subject's load throws.
    Never,
}

/// The `HeadingStarts` asked last, by what it was asked of (a subject): the alignments of one
/// subject follow each other, and its answer can take the making of its title.
pub(crate) struct LastStarts<K>(Option<(K, HeadingStarts)>);

impl<K: PartialEq + Copy> LastStarts<K> {
    pub(crate) fn new() -> Self {
        Self(None)
    }

    /// The answer of `of`: the last one where it was asked of `of`, else `ask`'s.
    pub(crate) fn of(&mut self, of: K, ask: impl FnOnce() -> HeadingStarts) -> HeadingStarts {
        match self.0 {
            Some((asked, starts)) if asked == of => starts,
            _ => self.0.insert((of, ask())).1,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
/// NCBI's pairwise display over the alignments of one query, in their order: `m_cur_align`, the
/// headings it started (`started`), and `previousId`, the alignment `H` whose subject Seq-align id
/// it holds (`shown_last`), that of the alignment shown last. Each alignment that the display does
/// not skip before (`PairwiseHit::skips_pairwise_hsp`, whose throw comes first in the same `try`)
/// has a heading, that of its own subject, unless its id `Match`es `previousId` (`continues`), and
/// becomes the one shown last unless it throws (`take`): where its subject's load throws no
/// heading starts, and where the heading throws it is started; both leave `previousId` as it was.
/// The hits do not matter to it: a hit whose ids `Match` only in a chain (`X.1`, `X`, `X.2`), of
/// which the display does not show `X`, has a second heading at `X.2`, and a hit whose id matches
/// that of the last one shown, with none between them shown, has none. The one rule of the
/// headings: the writer (`pairwise::write_subject_alignments_part`), the display before a part of
/// a report (`QueryGroup::display_before`) and `blast_formatter`'s plan of the Bioseqs whose
/// definition lines the headings extract (`pairwise::shown_runs`) take it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct AlignmentDisplay<H> {
    started: usize,
    shown_last: Option<H>,
}

impl<H: Copy> AlignmentDisplay<H> {
    /// The display before the query's first alignment.
    pub(crate) fn new() -> Self {
        Self {
            started: 0,
            shown_last: None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1929, 2307
    /// NCBI's `m_cur_align` at the next heading, the `blast_rank` of its `-html` links, from 1
    /// for each query: `x_PrintDefLine` counts each heading it starts.
    pub(crate) fn rank(&self) -> usize {
        self.started + 1
    }

    /// The alignment shown last (`previousId`'s), under whose heading one that `continues` stands.
    pub(crate) fn shown_last(&self) -> Option<H> {
        self.shown_last
    }

    /// Whether the alignment `hsp` is shown without a heading (NCBI's `showDefLine` is false):
    /// its Seq-align id `Match`es that of the last one shown (`same_ids`).
    #[inline]
    pub(crate) fn continues(&self, hsp: H, same_ids: impl Fn(H, H) -> bool) -> bool {
        self.shown_last.is_some_and(|last| same_ids(last, hsp))
    }

    /// The display after the alignment `hsp`, which `continues` or not and whose subject's heading
    /// `starts`.
    #[inline]
    pub(crate) fn take(&mut self, hsp: H, continues: bool, starts: HeadingStarts) {
        if starts == HeadingStarts::Never {
            return;
        }
        if !continues {
            self.started += 1;
            if starts == HeadingStarts::EachAlignment {
                return;
            }
        }
        self.shown_last = Some(hsp);
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2299-2302
    /// `take` of the alignment `hsp`, and whether it starts its subject's heading, at which
    /// NCBI's `x_PrintDefLine` extracts the subject's definition lines
    /// (`CSeqDB::ExtractBlastDefline`) before the title that may throw.
    pub(crate) fn next(
        &mut self,
        hsp: H,
        same_ids: impl Fn(H, H) -> bool,
        starts: HeadingStarts,
    ) -> bool {
        let continues = self.continues(hsp, same_ids);
        self.take(hsp, continues, starts);
        !continues && starts != HeadingStarts::Never
    }
}

/// An HSP as the reports compare it with another (`hit_continues`): its own subject and its index
/// in the query's hits.
pub(crate) type HspOfSubject = (u32, HspIndex);

/// NCBI's display of one query as the writer of its hits' alignments (`QuerySections::subject`)
/// comes to a hit: the writer leaves it as the display is after the HSPs it wrote.
pub(crate) enum DisplayAt {
    /// The display there.
    Known(AlignmentDisplay<HspOfSubject>),
    /// A part of the report that starts at the aligned hit of this position (`QueryGroup::aligned`)
    /// after another hit, or inside it: the writer asks the display that the HSPs before leave
    /// (`QueryGroup::display_before`).
    Hit(usize),
}

impl DisplayAt {
    /// The display before the query's first alignment.
    pub(crate) fn start() -> Self {
        Self::Known(AlignmentDisplay::new())
    }

    /// The display before a part of the report whose first HSP written is HSP `hsp` of the aligned
    /// hit at `position`: the place of its first `QuerySections::subject` call, not the end of the
    /// part before it, which can be the end of a hit whose HSPs then count too.
    fn before((position, hsp): (usize, usize)) -> Self {
        if (position, hsp) == (0, 0) {
            Self::start()
        } else {
            Self::Hit(position)
        }
    }

    /// The display, `before` of the hit's position where it is not known yet.
    pub(crate) fn known(
        &mut self,
        before: impl FnOnce(usize) -> AlignmentDisplay<HspOfSubject>,
    ) -> &mut AlignmentDisplay<HspOfSubject> {
        if let Self::Hit(position) = *self {
            *self = Self::Known(before(position));
        }
        match self {
            Self::Known(display) => display,
            Self::Hit(_) => unreachable!("made known above"),
        }
    }
}

/// One hit of a query's report (`QueryGroup`): its subject's index (`QueryGroup::subject`), or,
/// for the second and later hits of one subject, a key past every subject's. NCBI's readers of a
/// sorted Seq-align set start a hit where a Seq-align's id does not `Match` the one before it
/// (`read_sorted_hits`), so one subject's HSPs can make two hits after `-sorthsps`. A key is no
/// subject index: the writer asks `QueryGroup::subject` for the subject of a hit.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) struct HitKey(u32);

#[cfg(test)]
impl HitKey {
    /// The key of the one hit of subject `s_idx` (every hit of a query that no sort reads again
    /// into more hits than subjects).
    pub(crate) fn of_subject(s_idx: u32) -> Self {
        HitKey(s_idx)
    }
}

// The tests name a hit by its number: its key's (a subject's index where no sort split one).
#[cfg(test)]
impl PartialEq<u32> for HitKey {
    fn eq(&self, other: &u32) -> bool {
        self.0 == *other
    }
}

// The derived `Hash` of the key is its number's, so a test's map lookup by the number finds it.
#[cfg(test)]
impl std::borrow::Borrow<u32> for HitKey {
    fn borrow(&self) -> &u32 {
        &self.0
    }
}

#[cfg(test)]
impl std::fmt::Display for HitKey {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.fmt(f)
    }
}

/// One query's hits, as the serial writers group them: the hits (`HitKey`) in the order of their
/// first HSP, each hit's HSPs and their indices in the report's hit list, and the hits' title
/// bytes (those of their description lines' subjects, `description_subject`). The hits of a subject
/// that the report shows in the hit of the subject before it (`QuerySections::joins`) are that
/// subject's hit's. Without a sort that reads them again (`sorted`), each hit is one subject's and
/// its key the subject's index.
///
/// Its maps, and those of this module's other reads of its grouping (`shown_subjects`,
/// `read_order`, `sorted_reads`), are `FxHashMap`s: their keys are subject
/// indices and `HitKey`s, and the writers look a hit up in them several times for each hit (its
/// description line, its heading, its HSPs), where SipHash would cost more than the rest of the
/// lookup. No output depends on their iteration order (a hit's place is `subject_order`'s).
pub(crate) struct QueryGroup<'h> {
    pub(crate) subject_order: Vec<HitKey>,
    pub(crate) subject_hits: FxHashMap<HitKey, Vec<&'h PairwiseHit>>,
    pub(crate) subject_hit_indices: FxHashMap<HitKey, Vec<HspIndex>>,
    pub(crate) subject_titles: FxHashMap<HitKey, Vec<u8>>,
    /// The titles of the subjects whose HSPs a hit shows that are not the subject of its
    /// description line (`description_subject`: a subject shown in the hit of another,
    /// `QuerySections::joins`, one whose HSPs the sort's reread puts in another's hit, `regroup`,
    /// or the hit's own subject where the sort puts another's HSP first, `retitle_sorted`), by
    /// subject index: those that may title a hit's alignment heading (`subject_title`). Empty (no
    /// allocation) where each hit shows its own subject's HSPs only.
    other_titles: FxHashMap<u32, Vec<u8>>,
    /// Whether a sort may have put another subject's HSP first in a hit (`retitle_sorted`).
    /// Otherwise each hit's first HSP is its own subject's.
    retitled: bool,
    /// The subjects of the hits whose keys are past every subject's (from `first_split`, in
    /// order); empty without them.
    split_subjects: Vec<u32>,
    first_split: u32,
    /// NCBI's display before each hit and inside the long ones (`display_before` with the ranks of
    /// the headings), made at the first call of the query.
    displays: std::sync::OnceLock<HitDisplays>,
}

/// NCBI's display before every `STEP`th HSP of each hit of a query, from its first: a part of the
/// report that starts inside a hit reads at most that many of its HSPs to know its display.
struct HitDisplays {
    /// Where in `before` the displays of the hit at each position start.
    first: Vec<usize>,
    before: Vec<AlignmentDisplay<HspOfSubject>>,
}

impl HitDisplays {
    const STEP: usize = 256;
}

impl<'h> QueryGroup<'h> {
    /// The group of `query_hits`; `None` for a query without hits. `joins(previous, s_idx)`:
    /// whether the hits of subject `s_idx`, whose first hit follows a hit of subject
    /// `previous`, are shown in `previous`'s hit (`QuerySections::joins`).
    pub(crate) fn new(
        query_hits: &[(HspIndex, &'h PairwiseHit)],
        subject_titles: SubjectTitles<'_>,
        joins: impl Fn(u32, u32) -> bool,
    ) -> Option<Self> {
        if query_hits.is_empty() {
            return None;
        }
        let mut subject_hits: FxHashMap<HitKey, Vec<&PairwiseHit>> = FxHashMap::default();
        let mut subject_hit_indices: FxHashMap<HitKey, Vec<HspIndex>> = FxHashMap::default();
        let mut subject_order: Vec<HitKey> = Vec::new();
        let mut other_titles: FxHashMap<u32, Vec<u8>> = FxHashMap::default();
        let shown = shown_subjects(query_hits.iter().map(|(_, hit)| hit.hit.s_idx), joins);
        for (&(hsp_index, hit), shown) in query_hits.iter().zip(shown) {
            if hit.hit.s_idx != shown {
                other_titles
                    .entry(hit.hit.s_idx)
                    .or_insert_with(|| title_of(subject_titles, hit.hit.s_idx).to_vec());
            }
            let shown = HitKey(shown);
            if !subject_hits.contains_key(&shown) {
                subject_order.push(shown);
            }
            subject_hits.entry(shown).or_default().push(hit);
            subject_hit_indices
                .entry(shown)
                .or_default()
                .push(hsp_index);
        }
        let subject_titles: FxHashMap<HitKey, Vec<u8>> = subject_order
            .iter()
            .map(|&key| (key, title_of(subject_titles, key.0).to_vec()))
            .collect();
        Some(QueryGroup {
            subject_order,
            subject_hits,
            subject_hit_indices,
            subject_titles,
            other_titles,
            retitled: false,
            split_subjects: Vec::new(),
            first_split: u32::MAX,
            displays: std::sync::OnceLock::new(),
        })
    }

    /// The subject of hit `key`: that of its first HSP before a sort (the subject that shows the
    /// HSPs of those joined to it, `QuerySections::joins`; for a hit that the sort split, the
    /// subject of the hit it was split from). Without a sort it is the subject of the hit's
    /// description line and, where its first HSP is shown, of its alignment heading; under a sort
    /// those are `description_subject`'s and that HSP's own.
    pub(crate) fn subject(&self, key: HitKey) -> u32 {
        match key.0.checked_sub(self.first_split) {
            Some(at) => self.split_subjects[at as usize],
            None => key.0,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1096-1127
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4247-4262
    /// The subject whose Bioseq titles hit `key`'s description line: that of the hit's first HSP
    /// (NCBI's table reads every Seq-align, so none is skipped there), else the hit's subject
    /// (`subject`). NCBI's table starts a line at each Seq-align whose subject id does not `Match`
    /// the one before, and labels the line with the id of the first Seq-align of the line's hit
    /// (`GetSeqAlignSetCalcParams`), in the order of the sort (`for_sections`: NCBI sorts the set
    /// before the table). Without a sort that is the hit's subject's own HSP (`new`); under
    /// `-sorthits` or `-sorthsps` a hit that shows the HSPs of another subject whose ids match (a
    /// `-subject` Bioseq; copies of a database record, `db_subject::joins_as_copy`, show the same
    /// names) may start with one of them, and NCBI titles the line with that subject's Bioseq
    /// (line WQA D63-sh1). The one owner of the description line's subject: every writer's
    /// description table asks it, and `subject_titles` holds its title.
    pub(crate) fn description_subject(&self, key: HitKey) -> u32 {
        let first = || self.subject_hits[&key].first().map(|hit| hit.hit.s_idx);
        if !self.retitled {
            // No lookup of the hit: the writers ask this several times for each.
            debug_assert!(first().is_none_or(|s_idx| s_idx == self.subject(key)));
            return self.subject(key);
        }
        first().unwrap_or_else(|| self.subject(key))
    }

    /// The subject whose names hit `key` shows for `s_idx`, one of its subjects: in a program that
    /// shows every hit as its own sequence, the copy of the record of the lowest ordinal id in the
    /// hit, which NCBI's lookup gives first (copies can differ in their taxids).
    pub(crate) fn named_subject(
        &self,
        key: HitKey,
        s_idx: u32,
        parsed: &[Option<std::sync::Arc<super::db_subject::ParsedSubject>>],
    ) -> u32 {
        let own = || parsed.get(s_idx as usize)?.as_ref()?.own_record();
        if self.other_titles.is_empty() || own().is_none() {
            return s_idx;
        }
        let subjects = self.subject_hits[&key].iter().map(|hit| hit.hit.s_idx);
        subjects.min().unwrap_or(s_idx)
    }

    /// The title of subject `s_idx`, one whose HSPs hit `key` shows (an HSP that has a heading has
    /// its own subject's, `AlignmentDisplay`): that of the hit's description line
    /// (`subject_titles`), or that of another subject the hit shows (`other_titles`).
    pub(crate) fn subject_title(&self, key: HitKey, s_idx: u32) -> &[u8] {
        if s_idx == self.description_subject(key) {
            return &self.subject_titles[&key];
        }
        self.other_titles.get(&s_idx).map_or(&[][..], Vec::as_slice)
    }

    /// After the sort (`sort`, and its reread, `regroup`): each hit's description line takes the
    /// title of its first HSP's subject (`description_subject`, from `subject_titles` by subject
    /// index), and the HSPs of the hit that are not that subject's keep their subjects' titles
    /// (`other_titles`). Allocates only for a hit whose first HSP is not its subject's, or that
    /// shows the HSPs of another subject.
    fn retitle_sorted(&mut self, subject_titles: SubjectTitles<'_>) {
        self.retitled = true;
        for key in &self.subject_order {
            let described = self.description_subject(*key);
            if described != self.subject(*key) {
                self.subject_titles
                    .insert(*key, title_of(subject_titles, described).to_vec());
            }
            for hit in &self.subject_hits[key] {
                let s_idx = hit.hit.s_idx;
                if s_idx != described {
                    self.other_titles
                        .entry(s_idx)
                        .or_insert_with(|| title_of(subject_titles, s_idx).to_vec());
                }
            }
        }
    }

    /// The group's hits as `read_sorted_hits` read them again after the sort (`read`, each of
    /// parts of the sorted hits): a hit that starts with the first HSP of a hit before keeps its
    /// key, subject and title; one that starts inside it (a hit that the sort split) is a hit of
    /// the same subject under a new key (`subject`).
    fn regroup(&mut self, read: &[SortedHit<HitKey>]) {
        fn hsps_of<T: Copy>(parts: &SortedHit<HitKey>, of: &FxHashMap<HitKey, Vec<T>>) -> Vec<T> {
            parts
                .iter()
                .flat_map(|(group, range)| of[group][range.clone()].iter().copied())
                .collect()
        }
        let first_split = self
            .subject_order
            .iter()
            .map(|key| key.0)
            .max()
            .unwrap_or(0)
            + 1;
        let (mut order, mut split_subjects) = (Vec::with_capacity(read.len()), Vec::new());
        let (mut hits, mut indices, mut titles) = (
            FxHashMap::default(),
            FxHashMap::default(),
            FxHashMap::default(),
        );
        for parts in read {
            let Some((first, from)) = parts.first() else {
                continue;
            };
            let key = if from.start == 0 {
                *first
            } else {
                split_subjects.push(self.subject(*first));
                HitKey(first_split + split_subjects.len() as u32 - 1)
            };
            hits.insert(key, hsps_of(parts, &self.subject_hits));
            indices.insert(key, hsps_of(parts, &self.subject_hit_indices));
            titles.insert(key, self.subject_titles[first].clone());
            order.push(key);
        }
        self.subject_order = order;
        self.subject_hits = hits;
        self.subject_hit_indices = indices;
        self.subject_titles = titles;
        self.split_subjects = split_subjects;
        self.first_split = first_split;
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
    /// NCBI's display (`AlignmentDisplay`) before HSP `hsp` of the hit at `position` in the order of
    /// the hits, for a part of the report that starts there. `same_ids`: whether the Seq-align ids
    /// of two HSPs `Match`; `starts` of a hit and the subject of one of its HSPs. With `ranked`
    /// (`-html`, whose headings' links hold their rank) the headings before are counted: from the
    /// query's first hit once, then from the last place kept (`HitDisplays`). Without it, only
    /// the HSP shown last matters: that is the nearest one before whose heading can be made,
    /// continued or not, but for those after it that throw, which are read from it on. So a part
    /// reads the HSP before it, and more only where that one is not shown.
    pub(crate) fn display_before(
        &self,
        (position, hsp): (usize, usize),
        ranked: bool,
        same_ids: impl Fn(HspOfSubject, HspOfSubject) -> bool,
        starts: impl Fn(HitKey, u32) -> HeadingStarts,
    ) -> AlignmentDisplay<HspOfSubject> {
        let mut last = LastStarts::new();
        let mut starts_of = |key: HitKey, s_idx: u32| last.of((key, s_idx), || starts(key, s_idx));
        if ranked {
            let mut show =
                |display: &mut AlignmentDisplay<_>, key: HitKey, hsps: std::ops::Range<usize>| {
                    for own in self.displayed(key, hsps) {
                        display.next(own, &same_ids, starts_of(key, own.0));
                    }
                };
            let step = HitDisplays::STEP;
            let displays = self.displays.get_or_init(|| {
                let mut display = AlignmentDisplay::new();
                let mut displays = HitDisplays {
                    first: Vec::with_capacity(self.subject_order.len()),
                    before: Vec::with_capacity(self.subject_order.len()),
                };
                for &key in &self.subject_order {
                    displays.first.push(displays.before.len());
                    for from in (0..=self.subject_hits[&key].len()).step_by(step) {
                        displays.before.push(display);
                        show(&mut display, key, from..from + step);
                    }
                }
                displays
            });
            let mut display = displays.before[displays.first[position] + hsp / step];
            let from = hsp / step * step;
            show(&mut display, self.subject_order[position], from..hsp);
            return display;
        }
        let mut read = Vec::new();
        'back: for at in (0..=position).rev() {
            let key = self.subject_order[at];
            let to = if at == position { hsp } else { usize::MAX };
            for own in self.displayed(key, 0..to).rev() {
                let starts = starts_of(key, own.0);
                read.push((own, starts));
                if starts == HeadingStarts::Once {
                    break 'back;
                }
            }
        }
        let mut display = AlignmentDisplay::new();
        for (own, starts) in read.into_iter().rev() {
            display.next(own, &same_ids, starts);
        }
        display
    }

    /// The HSPs `hsps` of hit `key`, as far as it has them, that NCBI's display does not skip
    /// before its heading (`PairwiseHit::skips_pairwise_hsp`), in their order.
    fn displayed(
        &self,
        key: HitKey,
        hsps: std::ops::Range<usize>,
    ) -> impl DoubleEndedIterator<Item = HspOfSubject> + '_ {
        let hits = &self.subject_hits[&key];
        let hsps = hsps.start.min(hits.len())..hsps.end.min(hits.len());
        hits[hsps.clone()]
            .iter()
            .zip(&self.subject_hit_indices[&key][hsps])
            .filter(|(hit, _)| !hit.skips_pairwise_hsp())
            .map(|(hit, &index)| (hit.hit.s_idx, index))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1523-1530
    /// The group of `query_hits` as `new` makes it, in the order of `sections`' `-sorthits` and
    /// `-sorthsps` (`sort`): NCBI sorts one query's Seq-align set before its description table
    /// and its alignments.
    pub(crate) fn for_sections<S: QuerySections>(
        query_hits: &[(HspIndex, &'h PairwiseHit)],
        subject_titles: SubjectTitles<'_>,
        sections: &S,
    ) -> Option<Self> {
        let (sort, tblastx) = sections.sort();
        Self::sorted(
            query_hits,
            subject_titles,
            (
                |previous, s_idx| sections.joins(previous, s_idx),
                |previous, s_idx| sections.rejoins(previous, s_idx),
            ),
            sort,
            (tblastx, sections.given_scores(), sections.reread()),
        )
    }

    /// The group of `query_hits` grouped by `joins` (`new`), sorted by `sort` (`sort`) and its
    /// hits read again after the sort (`SortReread::read`, `regroup`, as `reread` says, by the
    /// subjects by `rejoins`, `QuerySections::rejoins`): the one place
    /// where the writer's grouping and order of one query's subjects are built, for the report
    /// itself (`for_sections`) and for what is decided before it is written (the described subjects
    /// of every program's refusals, `pairwise::blastp_described_subjects`), so that the refusal
    /// model cannot drift from the report. `given`: what an archive gives of the HSPs that the
    /// sorts read (`QuerySections::given_scores`); `reread`: `QuerySections::reread`.
    pub(crate) fn sorted(
        query_hits: &[(HspIndex, &'h PairwiseHit)],
        subject_titles: SubjectTitles<'_>,
        (joins, rejoins): (impl Fn(u32, u32) -> bool, impl Fn(u32, u32) -> bool),
        sort: super::hit_sort::ReportSort,
        (tblastx, given, reread): (bool, super::hit_sort::GivenScores<'_>, SortReread<'_>),
    ) -> Option<Self> {
        let mut group = Self::new(query_hits, subject_titles, &joins)?;
        if group.sort(sort, tblastx, given) {
            let (hits, indices) = (&group.subject_hits, &group.subject_hit_indices);
            // HSP `k` of hit `key`: its own subject and its index in the query's hits.
            let hsp = |key: HitKey, k: usize| (hits[&key][k].hit.s_idx, indices[&key][k]);
            let len = |key: HitKey| hits[&key].len();
            let read = reread.read(&group.subject_order, len, hsp, rejoins);
            if let Some(read) = &read {
                group.regroup(read);
            }
            // The sort puts each hit's HSPs in its order, regrouped or not: a hit that shows its
            // own subject's HSPs only keeps its title in every order.
            if read.is_some() || !group.other_titles.is_empty() {
                group.retitle_sorted(subject_titles);
            }
        }
        Some(group)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1781
    /// Puts the subjects and each subject's HSPs (with their indices) in the order of NCBI's
    /// `SortSeqalignForSortableFormat` (`hit_sort::sort_query_hits`): a hit of NCBI is one
    /// subject of the group (the HSPs of the subjects shown in its hit too, whose Seq-ids
    /// `Match`). NCBI's sort then flattens its hits into one Seq-align set, whose hits the
    /// description table and the alignments read again (`read_sorted_hits`, which `sorted` asks).
    /// Nothing is done (or allocated) when `sort` sorts nothing; returns whether it sorted. Each
    /// HSP's values are its row's with what an archive gives of it (`given`, by its index:
    /// `GivenScores::scores`).
    pub(crate) fn sort(
        &mut self,
        sort: super::hit_sort::ReportSort,
        tblastx: bool,
        given: super::hit_sort::GivenScores<'_>,
    ) -> bool {
        if !sort.sorts() {
            return false;
        }
        let indices = &self.subject_hit_indices;
        let Some(sorted) = sort_group(
            &self.subject_order,
            &self.subject_hits,
            |key, k, hit| {
                // Nothing given (every search's, most archives'): no lookup per HSP.
                given.scores(hit, || indices.get(&key)?.get(k).copied())
            },
            sort,
            tblastx,
        ) else {
            return false;
        };
        for (key, hsp_order) in self.subject_order.iter().zip(&sorted.hsps) {
            if let Some(hits) = self.subject_hits.get_mut(key) {
                *hits = hsp_order.iter().map(|&k| hits[k]).collect();
            }
            if let Some(indices) = self.subject_hit_indices.get_mut(key) {
                *indices = hsp_order.iter().map(|&k| indices[k]).collect();
            }
        }
        self.subject_order = sorted
            .hits
            .iter()
            .map(|&hit| self.subject_order[hit])
            .collect();
        true
    }

    /// Whether hit `key` shows more than one HSP of subject `s_idx` itself, whose alignment
    /// heading it tries, not of the other subjects shown in its hit. Read up to the second one,
    /// since each part of the report that starts inside the hit asks it.
    pub(crate) fn shows_several(&self, key: HitKey, s_idx: u32) -> bool {
        self.subject_hits[&key]
            .iter()
            .filter(|hit| hit.hit.s_idx == s_idx)
            .nth(1)
            .is_some()
    }

    /// The hits of the description table (the first `num_descriptions`; psiblast's two-part
    /// table after the first round shows those of `described_subjects`).
    pub(crate) fn described(&self, num_descriptions: usize) -> &[HitKey] {
        first(&self.subject_order, num_descriptions)
    }

    /// Each HSP of the group in the group's order, with the hit that shows it.
    pub(crate) fn hsps(&self) -> impl Iterator<Item = (HitKey, &'h PairwiseHit)> + '_ {
        self.subject_order.iter().flat_map(move |&shown| {
            self.subject_hits[&shown]
                .iter()
                .map(move |&hit| (shown, hit))
        })
    }

    /// The hits whose description lines the group's report shows, in the order of the lines, each
    /// with the subject that the line loads and names (`described_subjects` of the group's hits and
    /// their HSPs' own subjects; `rejoins`: the report's `QuerySections::rejoins`).
    pub(crate) fn described_subjects(
        &self,
        num_descriptions: usize,
        found_before: Option<&[bool]>,
        rejoins: impl Fn(u32, u32) -> bool,
    ) -> Vec<(HitKey, u32)> {
        described_subjects(
            &self.subject_order,
            |shown| self.subject_hits[&shown].iter().map(|hit| hit.hit.s_idx),
            num_descriptions,
            found_before,
            rejoins,
        )
    }

    /// The hits with alignments (the first `num_alignments`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1014-1040
    /// (PruneSeqalign keeps the alignments of the first `m_NumAlignments` subjects).
    pub(crate) fn aligned(&self, num_alignments: usize) -> &[HitKey] {
        first(&self.subject_order, num_alignments)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3065-3097
    /// The order in which one query's pairwise report reads its HSPs, for the models made before
    /// the rows exist (`blast_formatter`'s Std-seg Seq-aligns that do not convert): the HSPs
    /// `s_idxs` (each one's subject, in the order of the rows: `blast_formatter`'s runs, which
    /// are the writer's groups, `refuse_writer_groups`) with their values `scores`, grouped by
    /// subject, sorted as [`Self::sort`] sorts them (`sort`, `tblastx`) and read again as hits
    /// as [`Self::sorted`] does (`reread`, `SortReread::read` of the writer's Seq-align ids by HSP
    /// index into `s_idxs`), as the hits in their order, each the indices of its HSPs (into
    /// `s_idxs`) in their order, and the first HSP of which the sort read what does not read (its
    /// alignment length while it is unconverted, or the range of a row that does not read), with
    /// what it read (`hit_sort::SortedHits::unconverted_read`); `None` where `sort` sorts nothing.
    pub(crate) fn sorted_reads(
        s_idxs: &[u32],
        scores: &[super::hit_sort::HspScores],
        reread: SortReread<'_>,
        sort: super::hit_sort::ReportSort,
        tblastx: bool,
    ) -> Option<(
        Vec<Vec<usize>>,
        Option<(usize, super::hit_sort::FailedRead)>,
    )> {
        let mut order: Vec<u32> = Vec::new();
        let mut grouped: FxHashMap<u32, Vec<usize>> = FxHashMap::default();
        for (at, &s_idx) in s_idxs.iter().enumerate() {
            grouped
                .entry(s_idx)
                .or_insert_with(|| {
                    order.push(s_idx);
                    Vec::new()
                })
                .push(at);
        }
        let sorted = sort_group(&order, &grouped, |_, _, &at| scores[at], sort, tblastx)?;
        let hsp = |group: usize, k: usize| grouped[&order[group]][k];
        let sorted_order: Vec<u32> = sorted.hits.iter().map(|&group| order[group]).collect();
        let mut sorted_hsps: FxHashMap<u32, Vec<usize>> = sorted
            .hits
            .iter()
            .map(|&group| {
                let hsps = sorted.hsps[group].iter().map(|&k| hsp(group, k)).collect();
                (order[group], hsps)
            })
            .collect();
        let read = reread.read(
            &sorted_order,
            |group| sorted_hsps[&group].len(),
            |group, k| {
                let at = sorted_hsps[&group][k];
                (s_idxs[at], at)
            },
            // No subjects' `rejoins` (the searches'): only `blast_formatter`'s models ask, whose
            // plan says how each query's hits are read again (`IdMatches`).
            |_, _| false,
        );
        let groups = match read {
            Some(read) => read
                .iter()
                .map(|parts| {
                    parts
                        .iter()
                        .flat_map(|(group, range)| {
                            sorted_hsps[group][range.clone()].iter().copied()
                        })
                        .collect()
                })
                .collect(),
            None => sorted_order
                .iter()
                .map(|group| sorted_hsps.remove(group).unwrap_or_default())
                .collect(),
        };
        Some((
            groups,
            sorted
                .unconverted_read
                .map(|(group, k, read)| (hsp(group, k), read)),
        ))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1523-1530
    /// What one query's pairwise report reads, for the models of the reads that are made before
    /// the rows exist (the loads, `report::db_subject::HitLoads::of_noted`; the texts of the reads,
    /// `common::database::subject_read_texts`): `hits`, each HSP of the query's hit list with its
    /// subject as the report's rows name it, in the order of the rows, are grouped as
    /// [`Self::new`] groups the rows (`joins`), and the groups and each group's HSPs put in the
    /// order of `-sorthits` and `-sorthsps` (`reading.sort`, TBLASTX's `tblastx`) as
    /// [`Self::sort`] puts them, by the same `sort_query_hits` of the HSPs' values (`scores`, read
    /// only where the sort sorts: the row's `HspScores::of`), and read again as hits as
    /// [`Self::sorted`] does (`reread`, `SortReread::read` of the writer's Seq-align ids by the
    /// HSPs' places in `hits`, or of `rejoins`, the writer's `QuerySections::rejoins`); of those
    /// hits, the
    /// description
    /// lines show those of `described_subjects` (the counts of `reading.shown`; `found_before`:
    /// psiblast's previous round's set, its two-part table), the alignments the first ones
    /// (`aligned`): the writer's own answers on the same groups.
    // Kept out of line: only pairwise reports (outfmt 0 to 4) run it. Inlined, its body made the
    // generic walks that ask for each query's keys (BLASTN's `HitLoads::walk_call` instance in
    // `reported_subjects`) too large to inline, which cost the tabular runs that never call it
    // instructions on every query (about 18 per query in p4ab row sis1, `-outfmt 6` with `-db`).
    #[inline(never)]
    pub(crate) fn read_order<T>(
        hits: impl IntoIterator<Item = (u32, T)>,
        scores: impl Fn(&T) -> super::hit_sort::HspScores,
        (joins, rejoins): (impl Fn(u32, u32) -> bool, impl Fn(u32, u32) -> bool),
        reread: SortReread<'_>,
        reading: super::pairwise::PairwiseReading,
        tblastx: bool,
        found_before: Option<&[bool]>,
    ) -> super::db_subject::PairwiseReads {
        let hits: Vec<(u32, T)> = hits.into_iter().collect();
        let shown = shown_subjects(hits.iter().map(|&(s_idx, _)| s_idx), &joins);
        let mut order: Vec<u32> = Vec::new();
        // Each group's HSPs (their own subjects and their places in `hits`).
        let mut grouped: FxHashMap<u32, Vec<(u32, HspIndex)>> = FxHashMap::default();
        for (at, (&(s_idx, _), shown)) in hits.iter().zip(shown).enumerate() {
            grouped
                .entry(shown)
                .or_insert_with(|| {
                    order.push(shown);
                    Vec::new()
                })
                .push((s_idx, at));
        }
        if let Some(sorted) = sort_group(
            &order,
            &grouped,
            |_, _, &(_, at)| scores(&hits[at].1),
            reading.sort,
            tblastx,
        ) {
            for (shown, hsp_order) in order.iter().zip(&sorted.hsps) {
                if let Some(hsps) = grouped.get_mut(shown) {
                    *hsps = hsp_order.iter().map(|&k| hsps[k]).collect();
                }
            }
            order = sorted.hits.iter().map(|&group| order[group]).collect();
            let len = |shown: u32| grouped[&shown].len();
            let read = reread.read(&order, len, |shown, k| grouped[&shown][k], &rejoins);
            if let Some(read) = read {
                // The hits by their places in the order, each with the HSPs of its parts.
                let hsps_of = |parts: &SortedHit<u32>| {
                    let part = |(shown, range): &(u32, std::ops::Range<usize>)| {
                        grouped[shown][range.clone()].iter().copied()
                    };
                    parts.iter().flat_map(part).collect()
                };
                let read_hsps = (0u32..).zip(read.iter().map(hsps_of)).collect();
                order = (0u32..).take(read.len()).collect();
                grouped = read_hsps;
            }
        }
        let described = described_subjects(
            &order,
            |shown| grouped[&shown].iter().map(|&(own, ..)| own),
            reading.shown.descriptions,
            found_before,
            &rejoins,
        );
        let position: FxHashMap<u32, usize> = order
            .iter()
            .enumerate()
            .map(|(hit, &shown)| (shown, hit))
            .collect();
        // The subjects of each hit, each once, in the order of its HSPs: the alignments load the
        // Seq-align ids in that order, which the sort gives also inside a hit. `last`: the hit
        // that a subject was last seen in (a subject of a hit that the sort split is in two).
        let mut last: FxHashMap<u32, u32> = FxHashMap::default();
        let hits = order.iter().map(|&shown| {
            let hsps = grouped[&shown].iter().map(|&(own, _)| own);
            hsps.filter(|&own| last.insert(own, shown) != Some(shown))
                .map(|own| own as usize)
                .collect()
        });
        let hits: Vec<Vec<usize>> = hits.collect();
        super::db_subject::PairwiseReads {
            described: described
                .iter()
                .map(|(shown, own)| line_read(&hits, position[shown], *own))
                .collect(),
            hits,
            aligned: first(&order, reading.shown.alignments).len(),
        }
    }
}

/// The writer's reads of the rows of one query (`rows`, all of the query `q_idx`, in the order of
/// the rows; `joins` (with `rejoins`) and `reading` as the writer's sections give them, `tblastx`
/// TBLASTX's sort):
/// its group (`QueryGroup::sorted`), the subjects shown in each hit, each once, in the order of
/// the HSPs that the writer writes (`PairwiseReads::hits`: the alignments load them so), the hits
/// of its description lines (`QueryGroup::described_subjects`) and of its alignments
/// (`QueryGroup::aligned`). The tests of each program's `pairwise_read_order` compare their model
/// with it (review 2 of line DBID pfoff-3, L5): the groups, their order, the order of the subjects
/// in each and what the description lines and alignments show.
#[cfg(test)]
pub(crate) fn writer_reads(
    rows: &[PairwiseHit],
    joins: (impl Fn(u32, u32) -> bool, impl Fn(u32, u32) -> bool),
    reading: super::pairwise::PairwiseReading,
    tblastx: bool,
    found_before: Option<&[bool]>,
) -> super::db_subject::PairwiseReads {
    let query_hits: Vec<(HspIndex, &PairwiseHit)> = rows.iter().enumerate().collect();
    let Some(group) = QueryGroup::sorted(
        &query_hits,
        SubjectTitles::NONE,
        (&joins.0, &joins.1),
        reading.sort,
        (
            tblastx,
            super::hit_sort::GivenScores::NONE,
            SortReread::BY_SUBJECTS,
        ),
    ) else {
        return Default::default();
    };
    let position = |shown: HitKey| {
        let mut order = group.subject_order.iter();
        order.position(|&s| s == shown).unwrap()
    };
    // The subjects of each hit's HSPs, in their order (one that a sort split is in two hits).
    let members = |shown: &HitKey| {
        let mut subjects: Vec<usize> = Vec::new();
        for hit in &group.subject_hits[shown] {
            let own = hit.hit.s_idx as usize;
            if !subjects.contains(&own) {
                subjects.push(own);
            }
        }
        subjects
    };
    let hits: Vec<Vec<usize>> = group.subject_order.iter().map(members).collect();
    super::db_subject::PairwiseReads {
        described: group
            .described_subjects(reading.shown.descriptions, found_before, &joins.1)
            .into_iter()
            .map(|(shown, own)| line_read(&hits, position(shown), own))
            .collect(),
        hits,
        aligned: group.aligned(reading.shown.alignments).len(),
    }
}

/// A description line of hit `hit` that loads subject `own`, as `PairwiseReads::described` holds
/// it: the hit and the place of the subject among the hit's (`hits`).
fn line_read(hits: &[Vec<usize>], hit: usize, own: u32) -> (usize, usize) {
    let place = hits[hit].iter().position(|&s| s == own as usize);
    (hit, place.unwrap_or(0))
}

/// The first `count` hits of `order` (`-num_descriptions`, `-num_alignments`).
fn first<K>(order: &[K], count: usize) -> &[K] {
    &order[..order.len().min(count)]
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:541-554
// `x_SplitSeqAlign` walks the query's Seq-aligns (one per HSP) in order, puts each in the part of
// the subjects of the previous round's set or in the new part by its subject's id, and stops once
// it has put `-num_descriptions` of them, counting after it puts one.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:578-602
// `x_DisplayDeflines` then shows the part of the subjects found before, a blank line, and the new
// part, each a description table of its own.
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1096-1131
// `x_InitDeflineTable` of each part's table starts a new line at a Seq-align whose subject id does
// not `Match` that of the Seq-align before it in the part.
/// psiblast's two-part description table of one query after the first round (`x_SplitSeqAlign`):
/// of the query's HSPs `hsps` (Seq-aligns, in the report's order, each with the subject whose hit
/// shows it), the first `num_descriptions`, counted after an HSP is put in its part (so the count
/// is of HSPs, not hits, and `-num_descriptions 0` keeps the first), each in the part of the
/// subjects found before where `found_before` (by subject index) holds for its own subject `own`,
/// else in the new part. In a part, an HSP continues the line of the HSP before it in that part
/// where the two are of one subject or the subjects' `rejoins` holds (`subject_continues`: their
/// Seq-align ids match), whatever hit of the report shows either: two hits that only subjects of
/// the other part stand between are one line, and a hit whose HSPs in one part do not match each
/// other (`gb|X.1|` and `gb|X.2|` around the `gb|X|` of the other part) has two there. Each line is
/// the hit that shows its first HSP, and its HSPs. Two sequences that are not copies of one record
/// join too: a line reads the id of its first HSP alone, and the scores of all. Returns the part
/// of the subjects found before, then the new part: the table shows them in that order
/// (`psiblast_round`).
pub(crate) fn two_part_lines<K, T>(
    hsps: impl IntoIterator<Item = (K, T)>,
    own: impl Fn(&T) -> u32,
    num_descriptions: usize,
    found_before: &[bool],
    rejoins: impl Fn(u32, u32) -> bool,
) -> [Vec<(K, Vec<T>)>; 2] {
    let mut parts: [Vec<(K, Vec<T>)>; 2] = [Vec::new(), Vec::new()];
    for (shown, hsp) in hsps.into_iter().take(num_descriptions.max(1)) {
        let s_idx = own(&hsp);
        let found = found_before.get(s_idx as usize).copied().unwrap_or(false);
        let part = &mut parts[usize::from(!found)];
        let line = part.last_mut().filter(|(_, hsps)| {
            hsps.last()
                .is_some_and(|before| subject_continues(own(before), s_idx, &rejoins))
        });
        match line {
            Some((_, hsps)) => hsps.push(hsp),
            None => part.push((shown, vec![hsp])),
        }
    }
    parts
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:686-700
// The description table makes a line of each subject of the Seq-aligns in their order, up to
// `-num_descriptions` lines.
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4247-4262
// A line loads, and is labelled with, the subject of its first Seq-align.
/// The hits whose description lines one query's pairwise report shows, in the order of the lines,
/// each with the subject that the line loads and names, that of the line's first HSP: of the
/// report's hits `order` (in its order, `hsps(shown)` the own subjects of the HSPs that hit
/// `shown` shows, in the hit's order), the first `num_descriptions` (`QueryGroup::described`), or
/// after psiblast's first round (`found_before`: whether each subject, by subject index, is in the
/// previous round's inclusion set) those of the lines of its two-part table (`two_part_lines`,
/// which count HSPs and join them in a part by `rejoins`). There a hit that shows subjects of both
/// parts has a line in each, with the first HSP of that part; it has none in a part where its HSPs
/// continue the line of a hit before, and two where they do not match each other. The one answer
/// of what a report's description lines show: for its writer (`psiblast_round`), for the
/// refusals decided before it (`pairwise::blastp_described_subjects`) and for the models of its
/// loads (`QueryGroup::read_order`).
pub(crate) fn described_subjects<K: Copy, I: IntoIterator<Item = u32>>(
    order: &[K],
    hsps: impl Fn(K) -> I,
    num_descriptions: usize,
    found_before: Option<&[bool]>,
    rejoins: impl Fn(u32, u32) -> bool,
) -> Vec<(K, u32)> {
    let Some(found_before) = found_before else {
        return first(order, num_descriptions)
            .iter()
            .filter_map(|&shown| Some((shown, hsps(shown).into_iter().next()?)))
            .collect();
    };
    let parts = two_part_lines(
        order
            .iter()
            .flat_map(|&shown| hsps(shown).into_iter().map(move |own| (shown, own))),
        |&own| own,
        num_descriptions,
        found_before,
        rejoins,
    );
    parts
        .iter()
        .flatten()
        .filter_map(|(shown, owns)| Some((*shown, *owns.first()?)))
        .collect()
}

/// The title of subject `s_idx` among `subject_titles` (empty where it has none).
fn title_of(subject_titles: SubjectTitles<'_>, s_idx: u32) -> &[u8] {
    subject_titles.get(s_idx as usize).unwrap_or_default()
}

/// The subject whose hit shows each of one query's hits, whose subjects are `s_idxs` in the
/// report's order: its own, or, for a subject whose first hit follows a hit of subject `previous`
/// and whose hits `joins(previous, s_idx)` shows in `previous`'s hit, the subject that shows
/// `previous`'s (asked where the subject changes, once per subject). [`QueryGroup::new`] and
/// [`QueryGroup::read_order`] group by it.
pub(crate) fn shown_subjects(
    s_idxs: impl IntoIterator<Item = u32>,
    joins: impl Fn(u32, u32) -> bool,
) -> Vec<u32> {
    let mut shown_in: FxHashMap<u32, u32> = FxHashMap::default();
    let mut previous: Option<(u32, u32)> = None;
    s_idxs
        .into_iter()
        .map(|s_idx| {
            let shown = match previous {
                Some((same, shown)) if same == s_idx => shown,
                _ => match shown_in.get(&s_idx) {
                    Some(&shown) => shown,
                    None => {
                        let shown = match previous {
                            Some((before, shown)) if joins(before, s_idx) => shown,
                            _ => s_idx,
                        };
                        shown_in.insert(s_idx, shown);
                        shown
                    }
                },
            };
            previous = Some((s_idx, shown));
            shown
        })
        .collect()
}

/// One hit read again after a sort (`read_sorted_hits`): the parts of the sorted groups that it
/// shows, each a group's key and a range of that group's HSPs in their sorted order.
pub(crate) type SortedHit<K> = Vec<(K, std::ops::Range<usize>)>;

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1768-1781
// `HitListToHspList` flattens the sorted hits into one Seq-align set
// (`SortSeqalignForSortableFormat`, align_format_util.cpp:3064-3099, which
// blast_format.cpp:1523-1530 asks before the table and the alignments). Its readers form the hits
// again from the Seq-aligns next to each other:
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1096-1131
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1014-1040
// the description table makes one line of the Seq-aligns whose subject id `Match`es the one
// before (its max score, total score and query cover of all of them) and starts a new line at one
// whose id does not, inside a hit of the sort too; `PruneSeqalign` counts them as one subject for
// `-num_alignments` the same way.
/// The hits of one query after a sort, as NCBI's readers of the sorted Seq-align set form them:
/// the HSPs of the groups `order` (in the sort's order, each with `len(group)` HSPs, in their
/// order), read as one list, each start a new hit unless `continues((before, b), (group, k))`
/// holds of the HSP before it (HSP `b` of group `before`) and itself (HSP `k` of `group`), inside
/// a group too (`hit_continues`): two hits of one subject id that the sort puts next to each
/// other are one, and a group whose HSPs the sort puts so that one's id does not `Match` the one
/// before it is two hits (`-sorthsps`), each compared with the one before as NCBI compares each
/// Seq-align. The joined and the split parts keep the sorted order. Returns the hits, or `None`
/// where each is one whole group (most queries: the groups stand as they are). Until the first
/// HSP that regroups, every hit is one whole group, so the hits are written down (allocated) only
/// from there: the groups before it as whole hits, then on as one list; `None` allocates nothing.
pub(crate) fn read_sorted_hits<K: Copy>(
    order: &[K],
    len: impl Fn(K) -> usize,
    continues: impl Fn((K, usize), (K, usize)) -> bool,
) -> Option<Vec<SortedHit<K>>> {
    let mut hits: Vec<SortedHit<K>> = Vec::new();
    let mut previous: Option<(K, usize)> = None;
    let mut regrouped = false;
    for (gi, &group) in order.iter().enumerate() {
        let (group_len, mut start) = (len(group), 0);
        for k in 0..group_len {
            let continued = previous.is_some_and(|before| continues(before, (group, k)));
            previous = Some((group, k));
            // A group's first HSP that continues the hit before, or a later one that does not:
            // the groups before stood whole, and this group's HSPs before `k` (a split) are open.
            if !regrouped && continued == (k == 0) {
                regrouped = true;
                hits = order[..gi]
                    .iter()
                    .filter_map(|&whole| {
                        let whole_len = len(whole);
                        (whole_len > 0).then(|| vec![(whole, 0..whole_len)])
                    })
                    .collect();
                if k > 0 {
                    hits.push(Vec::new());
                }
            }
            if regrouped && !continued {
                if let Some(hit) = hits.last_mut().filter(|_| k > start) {
                    hit.push((group, start..k));
                }
                hits.push(Vec::new());
                start = k;
            }
        }
        if let Some(hit) = hits.last_mut().filter(|_| regrouped && group_len > start) {
            hit.push((group, start..group_len));
        }
    }
    regrouped.then_some(hits)
}

/// How one query's hits are read again after a sort (`QueryGroup::sorted` and the models of its
/// reads).
#[derive(Clone, Copy)]
pub(crate) enum SortReread<'a> {
    /// Each HSP is compared with the one before it (`hit_continues`): by these Seq-align ids
    /// (`PairwiseConfig::seq_align_ids`), or where there are none by the subjects' `rejoins`.
    Read(&'a [(u32, crate::seqid::ParsedSeqId)]),
    /// The sort's hits stand as they are: whatever order the sort gives them, reading them again
    /// by the Seq-align ids joins and parts none (`blast_formatter`'s plan,
    /// `IdMatches::regroup`), so nothing is compared.
    Stands,
}

impl SortReread<'_> {
    /// Every search's: by the subjects' `rejoins`.
    pub(crate) const BY_SUBJECTS: Self = Self::Read(&[]);

    /// `read_sorted_hits` of the groups `order`, whose HSPs are compared as `self` says: `hsp`
    /// gives the subject of a group's HSP `k` and its index in the query's hits.
    fn read<K: Copy>(
        self,
        order: &[K],
        len: impl Fn(K) -> usize,
        hsp: impl Fn(K, usize) -> (u32, HspIndex),
        rejoins: impl Fn(u32, u32) -> bool,
    ) -> Option<Vec<SortedHit<K>>> {
        let Self::Read(ids) = self else {
            return None;
        };
        read_sorted_hits(order, len, |(before, b), (group, k)| {
            hit_continues(ids, hsp(before, b), hsp(group, k), &rejoins)
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1971-1972
    /// Whether the Seq-align ids of two HSPs of the query `Match`, as the alignment display asks
    /// of the one it showed last and the next (`AlignmentDisplay::continues`), sorted or not:
    /// `hit_continues`, or where the hits stand whether the two are of one subject (every id of
    /// a run `Match`es the others, and no two runs' do).
    #[inline]
    pub(crate) fn same_ids(
        self,
        shown: HspOfSubject,
        next: HspOfSubject,
        rejoins: impl Fn(u32, u32) -> bool,
    ) -> bool {
        match self {
            Self::Read(ids) => hit_continues(ids, shown, next, rejoins),
            Self::Stands => shown.0 == next.0,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1766
// `HspListToHitList` compares each Seq-align's subject id with the one before it, never with the
// hit's first.
/// Whether HSP `next` of subject `s_idx` continues the hit whose last HSP is `previous` of
/// subject `before` where a sort puts them next to each other (`read_sorted_hits`): their
/// Seq-align ids `Match` (`pairwise::seq_align_ids_match`) where the report gives the ids of its
/// HSPs (`PairwiseConfig::seq_align_ids`: `blast_formatter`'s, whose subjects are its runs, two
/// runs of one sequence under ids that do not `Match` two hits, and one run whose ids `Match`
/// only in a chain, `X.1`, `X`, `X.2`, two where the sort puts `X.2` after `X.1`), else the two
/// are HSPs of one subject or the subjects' `rejoins` holds (a search's `QuerySections::rejoins`:
/// the subjects' Seq-align ids match, `db_subject::rejoins_in_hit`, also for two database
/// sequences that are not copies of one record, which the grouping before the sort refuses where
/// they follow each other, `common::database::refuse_joined_hits`, but which a sort can make
/// neighbours: line WQA D63-sh1, DBID pv6). Subjects that one hit showed before the sort are asked
/// too: copies whose ids `Match` only in a chain (`pdb|1ABC|AA`, `pdb|1ABC|`, `pdb|1ABC|BB`) are
/// two hits, each with its line and its heading, where the sort puts the last after the first.
pub(crate) fn hit_continues(
    seq_align_ids: &[(u32, crate::seqid::ParsedSeqId)],
    (before, previous): HspOfSubject,
    (s_idx, next): HspOfSubject,
    rejoins: impl Fn(u32, u32) -> bool,
) -> bool {
    if seq_align_ids.is_empty() {
        subject_continues(before, s_idx, rejoins)
    } else {
        super::pairwise::seq_align_ids_match(seq_align_ids, previous, next)
    }
}

/// Whether an HSP of subject `s_idx` continues what the HSP of subject `before` right before it
/// belongs to, by their subjects: one subject, or two whose `rejoins` holds. A hit read again after
/// a sort (`hit_continues`) and a line of a part of psiblast's table (`two_part_lines`) ask it.
fn subject_continues(before: u32, s_idx: u32, rejoins: impl Fn(u32, u32) -> bool) -> bool {
    before == s_idx || rejoins(before, s_idx)
}

/// `hit_sort::sort_query_hits` of a group's subjects `order`, each with its hits `hits` (in the
/// order of the rows) and the values of a hit `scores` (of its subject and its place among the
/// subject's hits): the subjects (indices of `order`) and
/// each one's hits in the order of `-sorthits` and `-sorthsps`, or `None` (nothing read) where
/// `sort` sorts nothing. [`QueryGroup::sort`] and [`QueryGroup::read_order`] sort by it.
fn sort_group<K: Copy + Eq + std::hash::Hash, T>(
    order: &[K],
    hits: &FxHashMap<K, Vec<T>>,
    scores: impl Fn(K, usize, &T) -> super::hit_sort::HspScores,
    sort: super::hit_sort::ReportSort,
    tblastx: bool,
) -> Option<super::hit_sort::SortedHits> {
    if !sort.sorts() {
        return None;
    }
    let scores: Vec<Vec<super::hit_sort::HspScores>> = order
        .iter()
        .map(|&s_idx| {
            hits[&s_idx]
                .iter()
                .enumerate()
                .map(|(k, hit)| scores(s_idx, k, hit))
                .collect()
        })
        .collect();
    super::hit_sort::sort_query_hits(sort, tblastx, &scores)
}

/// The parts of one program's per-query report (`write`).
pub(crate) trait QuerySections: Sync {
    /// The subjects with alignments per query (`QueryGroup::aligned`).
    fn num_alignments(&self) -> usize;

    /// The columns of a line of the report's alignments (`-line_length`, `m_LineLen`), which the
    /// estimates of its windows, chunks and pieces count (`hit_estimate`).
    fn line_length(&self) -> usize;

    /// Whether the hits of subject `s_idx` that follow those of subject `previous` are shown in
    /// `previous`'s hit (`report::db_subject::joins_as_copy`; `QueryGroup::new`).
    fn joins(&self, _previous: u32, _s_idx: u32) -> bool {
        false
    }

    /// Whether the HSPs of subject `s_idx` that a sort puts right after those of subject
    /// `previous` continue `previous`'s hit when the sorted hits are read again
    /// (`QueryGroup::sorted`, `hit_continues`) by the subjects (`reread`), and whether those that
    /// follow them in a part of psiblast's description table continue their line
    /// (`two_part_lines`): a search's subjects whose Seq-align ids match
    /// (`report::db_subject::rank_search_joins`); `joins` by default.
    fn rejoins(&self, previous: u32, s_idx: u32) -> bool {
        self.joins(previous, s_idx)
    }

    /// `-sorthits` and `-sorthsps` of the report and whether it is TBLASTX's
    /// (`QueryGroup::sort`). Every program gives its own: the order of the hits, which the reads
    /// of a batch whose prefetch is off follow (`read_order`), is the report's (review 3 of line
    /// DBID pfoff-3, L-1).
    fn sort(&self) -> (super::hit_sort::ReportSort, bool);

    /// What an archive's Seq-aligns give of the HSPs that their rows do not hold
    /// (`PairwiseConfig::given_scores`: the `seq_` scores that `-sorthits 3` compares, the rows'
    /// ranges as stored); none by default.
    fn given_scores(&self) -> super::hit_sort::GivenScores<'_> {
        super::hit_sort::GivenScores::NONE
    }

    /// How the query's hits are read again after a sort (`QueryGroup::sorted`,
    /// `PairwiseConfig::reread`); by the subjects' `rejoins` by default.
    fn reread(&self) -> SortReread<'_> {
        SortReread::BY_SUBJECTS
    }

    /// `\n\n`, the query's header, then "No hits found" and the query's footer (`group` is
    /// `None`), or the description table and the blank line after it; `place` at each
    /// `ReportPlace` of it: before each description line, where NCBI loads its subject
    /// (`ReportPlace::Load`), and with `-html` the reads of NCBI's formatter registries
    /// (`ReportPlace::Html`).
    fn head<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
        group: Option<&QueryGroup<'_>>,
        place: ReportHook<'_, '_, W>,
    ) -> io::Result<()>;

    /// The alignments of the HSPs `part` of hit `key` of the query (`group`), with the headings
    /// that the HSPs have (`AlignmentDisplay`): the parts of `0..` its HSPs in
    /// order write the hit's alignments; `display`: NCBI's display as the HSPs before leave it;
    /// `place` at the `-html` reads of NCBI's formatter
    /// registries that the heading's links make (`ReportPlace::Html`, before the heading's bytes).
    #[allow(clippy::too_many_arguments)]
    fn subject<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        probe: Option<&mut FormatProbe<'_>>,
        group: &QueryGroup<'_>,
        key: HitKey,
        part: std::ops::Range<usize>,
        display: &mut DisplayAt,
        place: ReportHook<'_, '_, W>,
    ) -> io::Result<()>;

    /// The run's `-html` links (`PairwiseConfig::html_links`), whose reads of NCBI's formatter
    /// registries write their posts (`HtmlLinks::posts_of`); `None` (the default) for the plain
    /// report.
    fn html_links(&self) -> Option<&super::html_ids::HtmlLinks> {
        None
    }

    /// Whether subject `s_idx`'s Seq-align id is a local id (`ParsedSubject::alignment_id_is_local`),
    /// which `GetDbType` does not load before the `-html` alignments read `./.ncbirc`
    /// (`alignments_start`); `false` by default.
    fn alignment_id_is_local(&self, _s_idx: u32) -> bool {
        false
    }

    /// The report's view (`PairwiseView`), which says what the report does after a subject whose
    /// lookup throws (`alignment_end`): every program gives its own (review 3 of line DBID
    /// pfoff-3, L-1).
    fn view(&self) -> super::pairwise::PairwiseView;

    /// The subject whose load shows subject `s_idx` of hit `key` of `group`, where the program
    /// shows every hit as its own sequence: the copy that names the hit
    /// (`QueryGroup::named_subject`); `s_idx` itself by default.
    fn loaded_subject(&self, _group: &QueryGroup<'_>, _key: HitKey, s_idx: u32) -> u32 {
        s_idx
    }

    /// Whether the query's alignments are one section (`alignments`) in place of each subject's
    /// (`subject`): the query-anchored reports, outfmt 1 to 4 (`report::query_anchored`).
    fn merges_alignments(&self) -> bool {
        self.view() != super::pairwise::PairwiseView::Pairwise
    }

    /// The load of subject `s_idx` in the report of the query of `group` where it throws (its
    /// batch's prefetch is off and its lookup fails, `report::db_subject::HitLoads::thrown_in`):
    /// its exception, and whether its Seq-align id is a local id (`pairwise::thrown_load`); `None`
    /// by default (every subject loads). Its description line and alignments are written as
    /// NCBI's `catch`es write them, and the query's alignments may end the run there
    /// (`alignment_end`).
    fn thrown(
        &self,
        _group: &QueryGroup<'_>,
        _s_idx: u32,
    ) -> Option<(&crate::ncbi_exception::NcbiException, bool)> {
        None
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1943-1948
    /// The exception of NCBI's conversion to a Dense-seg (`CreateDensegFromStdseg`) that the
    /// alignment display throws at the first of the query's HSPs marked
    /// `PairwiseEdge::unconverted` (`unconverted_at`), where `blast_formatter` read a Std-seg
    /// Seq-align that NCBI cannot convert and that the description table does not read;
    /// `None` by default (every HSP converts).
    fn unconverted(&self) -> Option<&crate::ncbi_exception::NcbiException> {
        None
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2002-2009
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1817-1824
    /// NCBI's Dense-segs of the Std-segs of aligned subject `s_idx`'s HSPs (`group`), made before
    /// any byte of the query's alignments, which can throw (BLASTX's
    /// `EmptyRowsStop::StdSegLengths`): where `merges_alignments`, the merge's work on the subject
    /// after it reads it and before it reads the next one; in the `-html` pairwise report, for
    /// the aligned subjects that `html_links_densegs` does not pass over, before the first
    /// alignment. Nothing by default.
    fn subject_densegs<W: crate::report::ostream::ReportWrite>(
        &self,
        _writer: &mut W,
        _group: &QueryGroup<'_>,
        _key: HitKey,
    ) -> io::Result<()> {
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4590-4610
    // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:2145-2154
    /// The Seq-id text (`CSeq_id::GetSeqIdString`) of aligned subject `s_idx`'s Seq-align id
    /// without and with its version, which the `-html` pairwise report compares with the last
    /// subject whose Dense-segs it made (`html_links_densegs`). `None` (the default) where the
    /// report's Dense-segs never throw (`subject_densegs` makes nothing there): then that pass
    /// makes none for the subject.
    fn alignment_id_texts(&self, _s_idx: u32) -> Option<[Vec<u8>; 2]> {
        None
    }

    /// The one section of the alignments of the query's aligned subjects (`group`), where
    /// `merges_alignments`.
    fn alignments<W: crate::report::ostream::ReportWrite>(
        &self,
        _writer: &mut W,
        _q_idx: usize,
        _group: &QueryGroup<'_>,
    ) -> io::Result<()> {
        Err(io::Error::other(
            "LOSAT internal error: this report has no query-anchored section",
        ))
    }

    /// The footer of a query with hits.
    fn foot<W: crate::report::ostream::ReportWrite>(
        &self,
        writer: &mut W,
        q_idx: usize,
    ) -> io::Result<()>;
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:286-304 (each app's `Run`)
/// Writes the per-query reports of `hits_by_query` (each query's hits with their indices in
/// the report's hit list; the first is query `first_query`) between a writer's prolog and
/// epilog: on `pool` (`pool`) without a `probe`, else by the serial writer. An error of the
/// writer (NCBI's exception out of `PrintOneResultSet`, a failed write of its stream) ends the
/// run: NCBI leaves its formatting loop for `CATCH_ALL` and loads no subject after it, so no text
/// of a read is written after it (`QueryWarnings::end_run`), also not when the warnings end.
#[allow(clippy::too_many_arguments)]
pub(crate) fn write<S: QuerySections, W: ReportWrite>(
    writer: &mut W,
    sections: &S,
    first_query: usize,
    hits_by_query: &[Vec<(HspIndex, &PairwiseHit)>],
    subject_titles: SubjectTitles<'_>,
    probe: Option<&mut FormatProbe<'_>>,
    mut warnings: Option<&mut QueryWarnings<'_>>,
    pool: Option<&SearchPool<'_>>,
) -> io::Result<()> {
    let written = match pool {
        Some(pool) if probe.is_none() && sections.unconverted().is_none() => {
            crate::utils::xreach::x_reach!("LOSAT_X_PAIRWISEPAR", true);
            write_parallel(
                writer,
                sections,
                first_query,
                hits_by_query,
                subject_titles,
                warnings.as_deref_mut(),
                pool,
            )
            .map(|_| ())
        }
        _ => {
            if on() {
                crate::utils::xreach::x_reach!("LOSAT_X_PAIRWISEPAR", false);
            }
            write_serial(
                writer,
                sections,
                first_query,
                hits_by_query,
                subject_titles,
                probe,
                warnings.as_deref_mut(),
            )
        }
    };
    if written.is_err() {
        if let Some(warnings) = warnings {
            warnings.end_run();
        }
    }
    written
}

/// Where the alignments of the query of `group` end the run (`aligned_end` of what the report's
/// view does after a throw, with `-html` where the report has its links,
/// `PairwiseView::after_throw`, the answer that the model of the loads takes too,
/// `FormatThrow::of`, and of the loads of its aligned subjects, `QuerySections::thrown`).
pub(crate) fn alignment_end<'s, S: QuerySections>(
    sections: &'s S,
    group: &QueryGroup<'_>,
) -> Option<(usize, &'s crate::ncbi_exception::NcbiException)> {
    aligned_end(
        sections.view().after_throw(sections.html_links().is_some()),
        group.aligned(sections.num_alignments()),
        |key| sections.thrown(group, group.subject(key)),
    )
}

/// Where the alignments of the subjects `aligned` (in their order) of a report whose writer does
/// `after` after a throw end the run (`AfterThrow::alignment_end` of the loads `thrown`: the
/// exception of a subject whose load throws, and whether its Seq-align id is local): the position
/// among the aligned subjects and the exception, which the writers return there (`end_here`)
/// after the loads before it, as NCBI's application ends with it (`CATCH_ALL`).
pub(super) fn aligned_end<'t, K: Copy>(
    after: crate::report::db_subject::AfterThrow,
    aligned: &[K],
    thrown: impl Fn(K) -> Option<(&'t crate::ncbi_exception::NcbiException, bool)>,
) -> Option<(usize, &'t crate::ncbi_exception::NcbiException)> {
    let end = after.alignment_end(
        aligned.iter().copied(),
        |hit| thrown(hit).is_some(),
        |hit| thrown(hit).is_some_and(|(_, local)| local),
    )?;
    Some((end, thrown(aligned[end])?.0))
}

/// The exception of `end` (`alignment_end`) as the writer's error where the alignments reach its
/// position `position` (before the load of that aligned subject).
pub(super) fn end_here(
    end: Option<(usize, &crate::ncbi_exception::NcbiException)>,
    position: usize,
) -> io::Result<()> {
    match end {
        Some((at, exception)) if at == position => Err(exception.clone().into_io_error()),
        _ => Ok(()),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1943-1948
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1997-2009
/// Where the alignment display throws the conversion of the query's HSPs that NCBI cannot
/// convert (`QuerySections::unconverted`) at aligned hit `key` of `group`: the position of
/// its first HSP marked `PairwiseEdge::unconverted` (the HSPs before it convert and are shown
/// whole) and the exception. The writers return it there (`unconverted_end`), where NCBI makes
/// that HSP's Dense-seg, after the load of its subject (the first alignment's, by `GetDbType`)
/// and before its alignment.
fn unconverted_at(group: &QueryGroup<'_>, key: HitKey) -> Option<usize> {
    group.subject_hits[&key]
        .iter()
        .position(|hit| hit.edge.as_unconverted().is_some())
}

/// The end of the run at an unconverted HSP: the writer's flushed text, then the exception.
fn unconverted_end<W: ReportWrite>(
    writer: &mut W,
    exception: &crate::ncbi_exception::NcbiException,
) -> io::Result<()> {
    writer.flush()?;
    Err(exception.clone().into_io_error())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1881-1885
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1907-1914
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1921-1934
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4577-4613
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4188-4212
/// The start of the alignment of aligned hit `key` at position `position` of the query's
/// alignments (`group`), at its `place`s, before its heading: the end of the run where `end`
/// (`alignment_end`) is at that position, then its load (`ReportPlace::Load`). Before the first
/// alignment, with `-html`, `x_InitAlignParams` reads `./.ncbirc` after `GetDbType` loads the
/// first alignment's subject, so before that load (and before the end of the run there) where
/// its Seq-align id is local (`GetDbType` does not load it; the merge of a query-anchored
/// section, outfmt 1 to 4, or the pairwise heading does); then the pairwise report (outfmt 0)
/// makes the Dense-segs of the HSPs of the aligned subjects that `html_links_densegs` does not
/// pass over, for its links (`x_PreProcessSeqAlign`, `QuerySections::subject_densegs`), which
/// can throw, before any alignment. One order for both writers (line RG T4b review a B1, N3).
/// A query-anchored section (outfmt 1 to 4) then loads the hit's other subjects (`joined_loads`),
/// the pairwise report at their own alignments (`pairwise::write_subject_alignments_part`).
pub(crate) fn alignment_start<S: QuerySections, W: ReportWrite>(
    sections: &S,
    group: &QueryGroup<'_>,
    end: Option<(usize, &crate::ncbi_exception::NcbiException)>,
    position: usize,
    key: HitKey,
    writer: &mut W,
    place: ReportHook<'_, '_, W>,
) -> io::Result<()> {
    let s_idx = group.subject(key);
    let loaded = sections.loaded_subject(group, key, s_idx);
    if position > 0 || sections.html_links().is_none() {
        end_here(end, position)?;
        place.load(loaded, writer)?;
        return joined_loads(sections, group, key, writer, place);
    }
    let ncbirc = ReportPlace::Html(super::html_ids::HtmlPost::Ncbirc);
    if sections.alignment_id_is_local(s_idx) {
        place.at(ncbirc, writer)?;
        html_links_densegs(sections, group, writer)?;
        end_here(end, position)?;
        place.load(loaded, writer)?;
    } else {
        end_here(end, position)?;
        place.load(loaded, writer)?;
        place.at(ncbirc, writer)?;
        html_links_densegs(sections, group, writer)?;
    }
    joined_loads(sections, group, key, writer, place)
}

/// The subjects of the HSPs of hit `key` of `group`, in their order, where the subject changes: in
/// a hit that shows several (`QuerySections::joins`, `rejoins`) those after its first, up to the
/// HSP that ends the run (`unconverted_at`).
fn joined_subjects<'g, 'h, S: QuerySections>(
    sections: &S,
    group: &'g QueryGroup<'h>,
    key: HitKey,
) -> impl Iterator<Item = u32> + use<'g, 'h, S> {
    let unconverted = sections
        .unconverted()
        .and_then(|_| unconverted_at(group, key));
    let mut loaded = group.subject(key);
    group.subject_hits[&key]
        .iter()
        .take(unconverted.map_or(usize::MAX, |at| at + 1))
        .map(|hit| hit.hit.s_idx)
        .filter(move |&s_idx| std::mem::replace(&mut loaded, s_idx) != s_idx)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1997-2003
/// The loads of the subjects of aligned hit `key` after its first in a query-anchored section
/// (outfmt 1 to 4), before its first byte: NCBI's merge asks the scope for each Seq-align's own
/// subject id, in order, outside any `catch`, so the first that throws ends the run, as a hit's
/// first subject does (`alignment_end`). The model of the loads reads them alike
/// (`report::db_subject::PairwiseReads::loads`). Subjects that load apart are in one hit where a
/// sort joined them, or as copies of one id in two databases, each of which loads by its own id
/// without the prefetch: those are joined before any sort, also in a PHI-BLAST round.
fn joined_loads<S: QuerySections, W: ReportWrite>(
    sections: &S,
    group: &QueryGroup<'_>,
    key: HitKey,
    writer: &mut W,
    place: ReportHook<'_, '_, W>,
) -> io::Result<()> {
    if !sections.merges_alignments() {
        return Ok(());
    }
    for s_idx in joined_subjects(sections, group, key) {
        if let Some((exception, _)) = sections.thrown(group, s_idx) {
            return Err(exception.clone().into_io_error());
        }
        place.load(s_idx, writer)?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4590-4610
/// The Dense-segs that the `-html` pairwise report (outfmt 0) makes of the HSPs of the aligned
/// subjects of the query (`group`), in their order, before its first alignment, for the
/// alignments' links (`x_PreProcessSeqAlign`, `x_CalcUrlLinksParams`; `alignment_start`). A
/// subject is passed over where both texts of the last subject whose Dense-segs were made are
/// not empty, its text without the version is that subject's and its text with the version is
/// not (`QuerySections::alignment_id_texts`: another version of one accession); the passed
/// subject does not become the last one, and its Dense-segs are made at its own alignment, as in
/// the plain report (line RG T4b review b F1). The plain report makes each at its alignment, the
/// query-anchored section at its merge.
fn html_links_densegs<S: QuerySections, W: ReportWrite>(
    sections: &S,
    group: &QueryGroup<'_>,
    writer: &mut W,
) -> io::Result<()> {
    if sections.merges_alignments() {
        return Ok(());
    }
    let unconverted_err = sections.unconverted();
    let mut last: [Vec<u8>; 2] = Default::default();
    for &key in group.aligned(sections.num_alignments()) {
        let Some(texts) = sections.alignment_id_texts(group.subject(key)) else {
            continue;
        };
        let [id, versioned] = &last;
        if !id.is_empty() && !versioned.is_empty() && *id == texts[0] && *versioned != texts[1] {
            continue;
        }
        sections.subject_densegs(writer, group, key)?;
        if let Some(exception) = unconverted_err {
            if unconverted_at(group, key).is_some() {
                return unconverted_end(writer, exception);
            }
        }
        last = texts;
    }
    Ok(())
}

/// What the report of query `query` writes to the run's diagnostics at `place`, after the report
/// written so far (`writer`, flushed first): a load's text (`QueryWarnings::subject_read`), the
/// posts of the formatter's reads of a definition line (`title_reads`) or what a `-html` read of
/// NCBI's formatter registries posts (`html_at_place`). Always inlined at each hook of the
/// writers: the plain report's places are the loads that it reads alone (line RG T4a2 fix round 2,
/// review c C5: an out-of-line call at each load of a plain run), and with the arm of the reads of
/// the definition lines the hint alone left it out of line (line RG-KB item 9b-2, PR2's cost run
/// fx3f: +2.4k instructions in BLASTN's outfmt 0 run, +18.8k in TBLASTX's).
#[inline(always)]
pub(crate) fn at_place<W: io::Write>(
    warnings: Option<&mut QueryWarnings<'_>>,
    links: Option<&super::html_ids::HtmlLinks>,
    query: usize,
    place: ReportPlace,
    writer: &mut W,
) -> io::Result<()> {
    match place {
        ReportPlace::Load(s_idx) => match warnings {
            Some(warnings) => warnings.subject_read(query, s_idx, writer),
            None => Ok(()),
        },
        ReportPlace::Titles(s_idx, reads) => match warnings {
            Some(warnings) => title_reads(warnings, s_idx, reads, writer),
            None => Ok(()),
        },
        ReportPlace::Html(post) => html_at_place(warnings, links, post, writer),
    }
}

/// `at_place` of `reads` reads of the definition line of subject `s_idx` (`ReportPlace::Titles`),
/// out of line: the hooks call it only where a read of some subject's posts
/// (`ReportHooks::takes_titles`), and `at_place` stays small enough to inline at each load.
#[cold]
#[inline(never)]
fn title_reads<W: io::Write>(
    warnings: &mut QueryWarnings<'_>,
    s_idx: u32,
    reads: u8,
    writer: &mut W,
) -> io::Result<()> {
    if !warnings.title_posts(s_idx) {
        return Ok(());
    }
    (0..reads).try_for_each(|_| warnings.title_read(s_idx, writer))
}

/// `at_place` of a `-html` read `post`: what it writes (`HtmlLinks::posts_of` of the run's `links`
/// for the report of `warnings`, `QueryWarnings::report`), after the report written so far. One
/// that posts without warnings is LOSAT's internal error
/// (`query_warnings::HTML_POSTS_WITHOUT_WARNINGS`).
fn html_at_place<W: io::Write>(
    warnings: Option<&mut QueryWarnings<'_>>,
    links: Option<&super::html_ids::HtmlLinks>,
    post: super::html_ids::HtmlPost,
    writer: &mut W,
) -> io::Result<()> {
    let Some(links) = links else {
        return Ok(());
    };
    let report = warnings.as_deref().map_or(0, QueryWarnings::report);
    let posts = links.posts_of(post, report);
    if posts.is_empty() {
        return Ok(());
    }
    let Some(warnings) = warnings else {
        return Err(io::Error::other(
            super::query_warnings::HTML_POSTS_WITHOUT_WARNINGS,
        ));
    };
    warnings.html_post(&posts, writer)
}

/// The serial writer: each query's warnings and parts on `writer`, in order.
fn write_serial<S: QuerySections, W: ReportWrite>(
    writer: &mut W,
    sections: &S,
    first_query: usize,
    hits_by_query: &[Vec<(HspIndex, &PairwiseHit)>],
    subject_titles: SubjectTitles<'_>,
    mut probe: Option<&mut FormatProbe<'_>>,
    mut warnings: Option<&mut QueryWarnings<'_>>,
) -> io::Result<()> {
    let unconverted_err = sections.unconverted();
    for (q_idx, query_hits) in (first_query..).zip(hits_by_query) {
        // The query's warnings (and those of its batch's reading) come before its preamble
        // (`QueryWarnings`).
        if let Some(warnings) = warnings.as_deref_mut() {
            warnings.before_query(q_idx, &mut *writer)?;
        }
        let group = QueryGroup::for_sections(query_hits, subject_titles, sections);
        // NCBI loads each subject that the query's batch did not prefetch at its description
        // line, or one the table does not show at its alignment's heading
        // (`QueryWarnings::subject_read`); with `-html` its formatter reads its registries
        // (`ReportPlace::Html`).
        let links = sections.html_links();
        let loads = warnings
            .as_deref()
            .is_some_and(|warnings| warnings.reads_loads(q_idx));
        let titles = warnings.as_deref().is_some_and(QueryWarnings::reads_titles);
        let mut at = |place: ReportPlace, writer: &mut W| {
            at_place(warnings.as_deref_mut(), links, q_idx, place, writer)
        };
        let mut place = ReportHooks::new(&mut at, titles).with_loads(loads);
        sections.head(writer, q_idx, group.as_ref(), &mut place)?;
        if let Some(group) = &group {
            let mut display = DisplaySeqalign::default();
            if sections.merges_alignments() {
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1997-2003
                // The merge loads every aligned subject before the section's first byte
                // (`subject_densegs` after each load); without one (`-num_alignments 0`) there is
                // no section (`DisplaySeqalign` returns at once). A load that throws ends the run
                // there (`alignment_end`). With `-html` the section reads `./.ncbirc` where the
                // pairwise alignments do, at the first load (`alignment_start`).
                let aligned = group.aligned(sections.num_alignments());
                let end = alignment_end(sections, group);
                if !aligned.is_empty() {
                    for (position, &key) in aligned.iter().enumerate() {
                        alignment_start(
                            sections,
                            group,
                            end,
                            position,
                            key,
                            &mut *writer,
                            &mut place,
                        )?;
                        sections.subject_densegs(writer, group, key)?;
                        if let Some(exception) = unconverted_err {
                            if unconverted_at(group, key).is_some() {
                                return unconverted_end(writer, exception);
                            }
                        }
                    }
                    display.enter(writer)?;
                    sections.alignments(writer, q_idx, group)?;
                }
            } else {
                // `GetDbType`'s load of the first alignment's subject may end the run before any
                // alignment (`alignment_end`).
                let end = alignment_end(sections, group);
                let mut shown_so_far = DisplayAt::start();
                for (position, &key) in group.aligned(sections.num_alignments()).iter().enumerate()
                {
                    if let Some(exception) = unconverted_err {
                        // NCBI converts each HSP's Seq-align as it reaches it: an HSP that does
                        // not convert ends the run before its subject's load, or, for the first
                        // alignment's subject, which `GetDbType` has loaded, after it.
                        let unconverted = unconverted_at(group, key);
                        if unconverted == Some(0) && position > 0 {
                            return unconverted_end(writer, exception);
                        }
                        alignment_start(
                            sections,
                            group,
                            end,
                            position,
                            key,
                            &mut *writer,
                            &mut place,
                        )?;
                        display.enter(writer)?;
                        let hsps = group.subject_hits[&key].len();
                        let shown = unconverted.unwrap_or(hsps);
                        if shown > 0 {
                            sections.subject(
                                writer,
                                probe.as_deref_mut(),
                                group,
                                key,
                                0..shown,
                                &mut shown_so_far,
                                &mut place,
                            )?;
                        }
                        if unconverted.is_some() {
                            return unconverted_end(writer, exception);
                        }
                        continue;
                    }
                    alignment_start(
                        sections,
                        group,
                        end,
                        position,
                        key,
                        &mut *writer,
                        &mut place,
                    )?;
                    display.enter(writer)?;
                    let hsps = group.subject_hits[&key].len();
                    sections.subject(
                        writer,
                        probe.as_deref_mut(),
                        group,
                        key,
                        0..hsps,
                        &mut shown_so_far,
                        &mut place,
                    )?;
                }
            }
            display.leave(writer)?;
            sections.foot(writer, q_idx)?;
        }
    }
    Ok(())
}

/// The estimated bytes of a hit's alignment in a report of `line_length` columns a line
/// (`hit_estimate`). Only the windows', chunks' and pieces' sizes depend on the estimates.
fn estimate(hit: &PairwiseHit, line_length: usize) -> usize {
    hit_estimate(hit.hit.length, line_length)
}

/// The estimated bytes of the alignment of a hit of alignment length `length` in a report of
/// `line_length` columns a line (`alignments_estimate` of one hit).
#[inline]
pub(crate) fn hit_estimate(length: usize, line_length: usize) -> usize {
    alignments_estimate(1, length as u64, line_length)
}

/// The estimated bytes of the alignments of `hits` hits of `columns` alignment columns in all, in
/// a report of `line_length` columns a line (`-line_length`, `QuerySections::line_length`): 400
/// per hit for its header lines, three letters per column (the query row, the middle line and the
/// subject row) and about 60 bytes of labels, coordinates and margins per line of three rows,
/// `columns / line_length` lines (a line's rows of coordinates of width `w` take `35 + 5 * w`
/// bytes besides their letters, 60 at `w` = 5). It holds at every line length: about 63 bytes
/// per column at `-line_length 1`, the 3 letters per column and one line of margins (in the 400)
/// at the largest. At the default 60 it is `400 * hits + 4 * columns`, the estimate before the
/// line length was counted, so the default reports' windows, chunks and pieces are as they were.
/// The query-anchored reports (outfmt 1 to 4) write fewer rows per hit and are estimated by it
/// too. Counted in `u64`, which no alignment length overflows (a 32-bit target's estimate above
/// `usize::MAX` saturates); a line length of 0, which `-line_length` refuses, counts as 1.
#[inline]
fn alignments_estimate(hits: u64, columns: u64, line_length: usize) -> usize {
    let bytes = 400 * hits + 3 * columns + 60 * columns / line_length.max(1) as u64;
    usize::try_from(bytes).unwrap_or(usize::MAX)
}

/// The estimated bytes of a query's header with "No hits found" or the start of its table, and
/// of its footer (the statistics lines).
const QUERY_BYTES: usize = 512;

/// The estimated bytes of one row of a query's description table.
const DESCRIPTION_BYTES: usize = 100;

/// The estimated bytes of a query's report of `line_length` columns a line (windows of queries).
fn query_estimate(query_hits: &[(HspIndex, &PairwiseHit)], line_length: usize) -> usize {
    query_estimate_of(
        query_hits.iter().map(|&(_, hit)| hit.hit.length),
        line_length,
    )
}

/// `query_estimate` of a query whose hits have the alignment lengths `lengths`, in a report of
/// `line_length` columns a line (the report's `-line_length`, as its sections give it,
/// `QuerySections::line_length`): the one estimate of the writer's windows and of the windows of
/// rows that its callers make before it (BLASTN's, BLASTP's and TBLASTX's). The lines are counted
/// over the query's columns in all (`alignments_estimate`), one division per query.
pub(crate) fn query_estimate_of(
    lengths: impl IntoIterator<Item = usize>,
    line_length: usize,
) -> usize {
    let (hits, columns) = lengths
        .into_iter()
        .fold((0u64, 0u64), |(hits, columns), length| {
            (hits + 1, columns + length as u64)
        });
    let heads = QUERY_BYTES as u64 + DESCRIPTION_BYTES as u64 * hits;
    usize::try_from(heads)
        .unwrap_or(usize::MAX)
        .saturating_add(alignments_estimate(hits, columns, line_length))
}

/// The estimated bytes of a window of queries: `WINDOW_BYTES_PER_THREAD` per thread of `pool`
/// (one without a pool).
pub(crate) fn window_bytes(pool: Option<&SearchPool<'_>>) -> usize {
    WINDOW_BYTES_PER_THREAD.saturating_mul(pool.map_or(1, |pool| pool.threads()))
}

/// The windows of the queries of `estimates` (each query's estimated bytes, in order): from each
/// window's first query, the queries up to the one that brings the window to `budget` (at least
/// one query).
pub(crate) fn query_windows(estimates: &[usize], budget: usize) -> Vec<std::ops::Range<usize>> {
    let mut windows = Vec::new();
    let mut first = 0;
    while first < estimates.len() {
        let mut end = first;
        let mut bytes = 0usize;
        while end < estimates.len() && (end == first || bytes < budget) {
            bytes = bytes.saturating_add(estimates[end]);
            end += 1;
        }
        windows.push(first..end);
        first = end;
    }
    windows
}

/// What a piece of a query's report holds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Part {
    Head,
    /// The alignments from (position in the aligned subjects, HSP of that subject) up to the
    /// second, exclusive: a run of whole subjects, or part of one subject's HSPs.
    Alignments((usize, usize), (usize, usize)),
    /// The one section of a query-anchored report (`QuerySections::alignments`).
    Section,
    Foot,
}

#[derive(Clone, Copy, Debug)]
struct Piece {
    query: usize,
    part: Part,
    /// Its estimated bytes (chunks of pieces).
    estimate: usize,
}

/// The pieces of the queries `first..` (`groups`, in order): each query's head, its alignments
/// cut after the HSP that brings a run to `piece_bytes` estimated bytes, and its footer.
fn pieces<S: QuerySections>(
    sections: &S,
    first: usize,
    groups: &[Option<QueryGroup<'_>>],
    piece_bytes: usize,
) -> Vec<Piece> {
    let line_length = sections.line_length();
    let mut pieces = Vec::new();
    for (offset, group) in groups.iter().enumerate() {
        let query = first + offset;
        let Some(group) = group else {
            pieces.push(Piece {
                query,
                part: Part::Head,
                estimate: QUERY_BYTES,
            });
            continue;
        };
        pieces.push(Piece {
            query,
            part: Part::Head,
            estimate: QUERY_BYTES + DESCRIPTION_BYTES * group.subject_order.len(),
        });
        let aligned = group.aligned(sections.num_alignments());
        if sections.merges_alignments() {
            if !aligned.is_empty() {
                pieces.push(Piece {
                    query,
                    part: Part::Section,
                    estimate: aligned
                        .iter()
                        .flat_map(|key| &group.subject_hits[key])
                        .fold(0usize, |bytes, hit| {
                            bytes.saturating_add(estimate(hit, line_length))
                        }),
                });
            }
            pieces.push(Piece {
                query,
                part: Part::Foot,
                estimate: QUERY_BYTES,
            });
            continue;
        }
        let (mut start, mut bytes, mut end) = ((0, 0), 0usize, (0, 0));
        for (position, key) in aligned.iter().enumerate() {
            for (hsp, hit) in group.subject_hits[key].iter().enumerate() {
                bytes = bytes.saturating_add(estimate(hit, line_length));
                end = (position, hsp + 1);
                if bytes >= piece_bytes {
                    pieces.push(Piece {
                        query,
                        part: Part::Alignments(start, end),
                        estimate: bytes,
                    });
                    (start, bytes) = (end, 0);
                }
            }
        }
        if start != end {
            pieces.push(Piece {
                query,
                part: Part::Alignments(start, end),
                estimate: bytes,
            });
        }
        pieces.push(Piece {
            query,
            part: Part::Foot,
            estimate: QUERY_BYTES,
        });
    }
    pieces
}

/// One piece into its own buffer, by the serial writer's calls; with the places in the buffer
/// where the serial writer writes to the diagnostics (`ReportPlace`, `at_place`; only when
/// `marks`, those of the reads of the definition lines only when `titles` too), what a failed
/// call left in the buffer (the serial writer has written it before the error) and the error.
fn format_piece<S: QuerySections>(
    sections: &S,
    group: Option<&QueryGroup<'_>>,
    piece: Piece,
    (marks, titles): (bool, bool),
) -> Formatted {
    let mut buffer = crate::report::ostream::CutBuffer::default();
    let mut places: Vec<(usize, ReportPlace)> = Vec::new();
    let mut at = |place: ReportPlace, buffer: &mut crate::report::ostream::CutBuffer| {
        if marks {
            places.push((buffer.bytes.len(), place));
        }
        Ok(())
    };
    // The reads of the definition lines are marked only where some subject's read posts
    // (`titles`, `QueryWarnings::reads_titles`): a piece marked for its texts or its `-html`
    // posts alone makes no call for them (`ReportHooks`; review 5 of line RG-KB item 9b-2, R5b-N1).
    let mut mark = ReportHooks::new(&mut at, marks && titles).with_loads(marks);
    let result = (|| match piece.part {
        Part::Head => sections.head(&mut buffer, piece.query, group, &mut mark),
        Part::Alignments((first, first_hsp), (last, end_hsp)) => {
            let group = group.expect("a query with alignment pieces has hits");
            let aligned = group.aligned(sections.num_alignments());
            let end = alignment_end(sections, group);
            let mut display = None;
            for (position, &key) in aligned.iter().enumerate().take(last + 1).skip(first) {
                let from = if position == first { first_hsp } else { 0 };
                let to = if position == last {
                    end_hsp
                } else {
                    group.subject_hits[&key].len()
                };
                if from < to {
                    if from == 0 {
                        alignment_start(
                            sections,
                            group,
                            end,
                            position,
                            key,
                            &mut buffer,
                            &mut mark,
                        )?;
                    }
                    sections.subject(
                        &mut buffer,
                        None,
                        group,
                        key,
                        from..to,
                        display.get_or_insert_with(|| DisplayAt::before((position, from))),
                        &mut mark,
                    )?;
                }
            }
            Ok(())
        }
        Part::Section => {
            let group = group.expect("a query with a section has hits");
            let end = alignment_end(sections, group);
            for (position, &key) in group.aligned(sections.num_alignments()).iter().enumerate() {
                alignment_start(sections, group, end, position, key, &mut buffer, &mut mark)?;
                sections.subject_densegs(&mut buffer, group, key)?;
            }
            sections.alignments(&mut buffer, piece.query, group)
        }
        Part::Foot => sections.foot(&mut buffer, piece.query),
    })();
    Formatted {
        buffer,
        places,
        result,
    }
}

/// A piece formatted into its own buffer (`format_piece`), with NCBI's flushes made in it (a
/// query footer's).
struct Formatted {
    buffer: crate::report::ostream::CutBuffer,
    /// Where the serial writer writes to the diagnostics: the buffer's length then and the place.
    places: Vec<(usize, ReportPlace)>,
    result: io::Result<()>,
}

impl Formatted {
    /// Writes the piece of query `query` to `writer`, with NCBI's insertions, regions and flushes
    /// of its buffer (`CutCursor`), and what the serial writer writes to the diagnostics at its
    /// places, after the bytes before each (`at_place`).
    fn write<W: ReportWrite>(
        &self,
        query: usize,
        writer: &mut W,
        mut warnings: Option<&mut QueryWarnings<'_>>,
        links: Option<&super::html_ids::HtmlLinks>,
    ) -> io::Result<()> {
        let report = &self.buffer.bytes;
        let mut cuts = self.buffer.cuts.cursor();
        let mut written = 0;
        for &(at, place) in &self.places {
            cuts.write(writer, report, written, at)?;
            written = at;
            at_place(warnings.as_deref_mut(), links, query, place, writer)?;
        }
        cuts.write(writer, report, written, report.len())
    }
}

/// `f` of every item, in order: on `pool`, or in order on this thread without threads (where
/// `pool` gives `None`: the fallback only lets the writer compile there).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn map<T: Sync, R: Send>(
    pool: &SearchPool<'_>,
    items: &[T],
    f: impl Fn(&T) -> R + Sync + Send,
) -> Vec<R> {
    pool.install(|| items.par_iter().map(f).collect())
}

#[cfg(not(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
)))]
fn map<T: Sync, R: Send>(
    _pool: &SearchPool<'_>,
    items: &[T],
    f: impl Fn(&T) -> R + Sync + Send,
) -> Vec<R> {
    items.iter().map(f).collect()
}

/// The parallel writer (module header): windows of queries grouped on `pool`, their pieces
/// formatted on `pool` in chunks of at most the budget's estimated bytes (at least one piece),
/// each chunk written in order by the calling thread before the next. Returns the numbers of
/// chunks and pieces.
fn write_parallel<S: QuerySections, W: ReportWrite>(
    writer: &mut W,
    sections: &S,
    first_query: usize,
    hits_by_query: &[Vec<(HspIndex, &PairwiseHit)>],
    subject_titles: SubjectTitles<'_>,
    warnings: Option<&mut QueryWarnings<'_>>,
    pool: &SearchPool<'_>,
) -> io::Result<(usize, usize)> {
    write_parallel_with(
        writer,
        sections,
        first_query,
        hits_by_query,
        subject_titles,
        warnings,
        pool,
        window_bytes(Some(pool)),
        PIECE_BYTES,
    )
}

/// `write_parallel` with windows and chunks of `budget` and pieces of `piece_bytes` estimated
/// bytes.
#[allow(clippy::too_many_arguments)]
fn write_parallel_with<S: QuerySections, W: ReportWrite>(
    writer: &mut W,
    sections: &S,
    first_query: usize,
    hits_by_query: &[Vec<(HspIndex, &PairwiseHit)>],
    subject_titles: SubjectTitles<'_>,
    mut warnings: Option<&mut QueryWarnings<'_>>,
    pool: &SearchPool<'_>,
    budget: usize,
    piece_bytes: usize,
) -> io::Result<(usize, usize)> {
    let (mut chunks, mut pieces_written) = (0, 0);
    let estimates: Vec<usize> = hits_by_query
        .iter()
        .map(|query_hits| query_estimate(query_hits, sections.line_length()))
        .collect();
    let mut display = DisplaySeqalign::default();
    for window in query_windows(&estimates, budget) {
        let groups = map(pool, &hits_by_query[window.clone()], |query_hits| {
            QueryGroup::for_sections(query_hits, subject_titles, sections)
        });
        let first = first_query + window.start;
        let planned = pieces(sections, first, &groups, piece_bytes);
        let mut at = 0;
        while at < planned.len() {
            let mut to = at;
            let mut bytes = 0usize;
            while to < planned.len() && (to == at || bytes < budget) {
                bytes = bytes.saturating_add(planned[to].estimate);
                to += 1;
            }
            let chunk = &planned[at..to];
            // The pieces of a query whose reads write texts, of a report whose reads of the
            // titles post (`QueryWarnings::reads_titles`), and of a `-html` report, mark where
            // the serial writer writes to the diagnostics; the texts are written there
            // (`at_place`).
            let links = sections.html_links();
            let titles = warnings.as_deref().is_some_and(QueryWarnings::reads_titles);
            let marked: Vec<bool> = chunk
                .iter()
                .map(|piece| {
                    links.is_some()
                        || titles
                        || warnings
                            .as_deref()
                            .is_some_and(|warnings| warnings.reads_loads(piece.query))
                })
                .collect();
            let indexed: Vec<(Piece, bool)> = chunk.iter().copied().zip(marked).collect();
            let buffers = map(pool, &indexed, |&(piece, marks)| {
                let group = groups[piece.query - first].as_ref();
                format_piece(sections, group, piece, (marks, titles))
            });
            for (piece, formatted) in chunk.iter().zip(buffers) {
                match piece.part {
                    Part::Alignments(..) | Part::Section => display.enter(&mut *writer)?,
                    Part::Head | Part::Foot => display.leave(&mut *writer)?,
                }
                if piece.part == Part::Head {
                    if let Some(warnings) = warnings.as_deref_mut() {
                        warnings.before_query(piece.query, &mut *writer)?;
                    }
                }
                formatted.write(piece.query, &mut *writer, warnings.as_deref_mut(), links)?;
                formatted.result?;
            }
            chunks += 1;
            at = to;
        }
        pieces_written += planned.len();
    }
    Ok((chunks, pieces_written))
}

#[cfg(test)]
#[path = "x_pairwise_par_tests.rs"]
pub(crate) mod tests;
