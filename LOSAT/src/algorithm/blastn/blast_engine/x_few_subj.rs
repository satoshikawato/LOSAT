//! EXPERIMENT (LOSAT_X_BNFEWSUBJ, a strict-set switch): in a search (`-subject` or `-db`) a subject
//! whose longest 5 Mb work unit is a large part of the letters of the subjects no longer than it is
//! searched alone, and a subject's batch of chunks the same way its chunks one at a time, each on
//! the whole pool with the subject scan in strips (`x_pair_seed.rs`, PAIRPAR, LOSAT_X_PAIRPARDISC
//! and LOSAT_X_PAIRPARDISCARR). The other subjects are searched as tasks of the pool.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1426
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-484
//!
//! Without the switch, a search of two subjects or more at two threads or more searches each
//! subject as one task of the pool (`use_parallel`: `search_subjects`, or the blocks of a
//! database's sequences, `database::search_blocks`), and a subject of two
//! chunks or more (`MAX_DBSEQ_LEN`) searches the chunks of each batch as tasks of the pool
//! (`reuse_prelim_hits` false). The strips of the seed stage run only for a chunk that one
//! subject's owner searches by itself (`one_subject_owner`), so neither shape has them: the Sakai
//! genome against MG1655 and its 92 kb plasmid used two of 16 threads for MG1655's scan
//! (dc-megablast 2.22 s against 0.53 s with MG1655 alone), and against EDL933 (5.53 Mb, two
//! chunks) two threads too (line G `PROBE_1.md` #4). A worker of the pool does not know the
//! one-thread diagonal hash either, so with dense hits its subject can be searched twice
//! (`diag_spec.rs`): 4.7 Mb of 1 kb fragments against a database of a 1 kb and a 4 Mb sequence
//! (`-task blastn`, 16 threads asked) took 290 G instructions, and against the 4 Mb sequence alone
//! 134 G.
//!
//! With the switch on, a search whose strips would run (`x_pair_seed::takes_owner_chunks`, on a
//! thread of the search pool) asks the rule below which subjects it searches alone
//! (`ByLength::alone`). Its preliminary stage then runs in segments (`segments`), in ordinal order:
//! the subjects before the first of these as tasks of the pool, that one alone on the calling
//! thread, the subjects up to the next one as tasks, and so on. A segment ends, all its results
//! handed over, before the next starts, so nothing else runs in the pool while a subject is searched
//! alone. That subject is searched as the subject of a one-subject search is (strips,
//! LOSAT_X_QGROUPPAR): on a copy of the batch whose `use_parallel` is false
//! (`SubjectPasses::alone_batch`). When every subject is alone, the whole batch has `use_parallel`
//! false: the one-thread loop over the subjects on the calling thread, with the shape of a
//! one-subject search in the traceback too. When none is, the search is one segment of tasks, as
//! without the switch. The traceback of a mixed search, and of every database, keeps the pool's
//! tasks, one per listed subject (`SubjectPasses::traceback_pass`): it reads no diagonal table and
//! has no strips.
//! And of a subject searched by its owner, a batch of chunks for which the rule says so
//! (`serial_chunks`) searches its chunks in order with `reuse_prelim_hits`, the statements of the
//! one-chunk batch and of the one-thread loop.
//!
//! The lengths of a database are those of the sequences that the search includes (an id list, a
//! taxid list or an alias file can leave some out; `-dbsize` changes none), read from its index
//! alone (`BlastnDatabase::x_alone`), and only where its longest sequence and its letters pass the
//! rule's first step (`longest_is_alone`), so at most `MAX_DBSEQ_LEN` x Ŝ(p) letters are walked,
//! once per search. An index that cannot be read leaves the tasks, whose reads give the error.
//! Two database searches keep the pool's tasks whatever the lengths (`subject_env`): with a
//! MegaBLAST database index, whose seeds take the place of the scan, and with `-db_hard_mask`,
//! whose work units are the ranges between the masks, not the sequences.
//!
//! Why the reports do not change: every shape is one LOSAT already runs with the same bytes as
//! one thread.
//! - All subjects alone: the subject loop of `search_subjects`, and of a database
//!   `database::search_blocks_of` without `parallel`, is the one-thread loop for any number of
//!   subjects and threads. It starts from one scratch (`new_state`) and searches the subjects in
//!   OID order, so every subject meets the scratch history it meets at one thread (the diagonal
//!   hash, kept across chunks with an advancing offset, included); only the stages inside a chunk
//!   use the pool, each with its own exactness argument.
//! - Segments: the one-hit diagonal hash is the only history of a subject's search that can change
//!   a decision (`diag_spec.rs`; the diagonal array and two-hit tables need nothing, but for the
//!   soft masks stored out of order named there). One hand-over in ordinal order
//!   (`OrdinalOwner`) covers all segments and knows the one-thread table's chain lengths after
//!   every subject handed over. A subject that is searched alone starts from the one-thread table
//!   made from them (`DiagHashTable::begin_first`) and hands over the lengths after it, from which
//!   the checks of the next segment go on. A task is checked as in a search without segments.
//! - A database's blocks end at a segment's borders too (`database::BlockSpan`). Where they end
//!   changes no sequence's search (`x_db_cut.rs`), and a failed read gives the error of the
//!   one-thread order, for which the blocks of the whole search are read again.
//!
//! `sink` receives the subjects in OID order in every shape (the tasks hand them over in order:
//! collected, or streamed with LOSAT_X_BNSTREAM or LOSAT_X_BNDBSTREAM). The
//! chunks of a batch searched in order are the one-thread loop's statements (search with
//! `reuse_prelim_hits`, merge, `-subject_besthit`, buffer back), and the parallel batch merges its
//! chunks' lists in the same order. The parts that come on with the shape (strips, per-query
//! gapped stages, speculative traceback) have their own exactness arguments and gates.
//!
//! The rule (scheduling only; no NCBI counterpart): a subject searched alone takes about its
//! letters over the strips' speed-up S(p) at p threads, and as a task at least the time of its
//! longest work unit (a 5 Mb chunk, `MAX_DBSEQ_LEN`, or a shorter subject: the chunks of a
//! subject's batch are tasks of the pool too). The longest subject is asked first, against all the
//! letters: it is searched alone when its longest unit's letters times Ŝ(p) are more than those
//! (`serial`). Then the next longest is asked against the letters that are left without it, and so
//! on; the first that fails, and every shorter one, stay tasks. A batch of chunks is asked once, for
//! all its chunks. In this model a step never loses: with L letters in the subject (at most one
//! unit), T in it and the shorter ones, and time counted in letters of one thread, alone and then the
//! rest as tasks take L / S + (T - L) / p at best, and the tasks at least L. Where
//! L x S > T, (T - L) / p is below (L x S - L) / p, which is at most L - L / S as S <= p. So the first
//! sum is below L. Asking every subject and not the search as a whole keeps the many short subjects
//! beside a long one out of the strips, which wake the pool and make their partition tables again
//! for every subject however short: 4 Mb and 10,000 sequences of 1 kb all one at a time took 0.95 s,
//! and as tasks 0.07 s (`-task blastn`, 16 threads). Ŝ(p) (`SPEEDUP_TENTHS`) is the lowest S(p) =
//! one-thread wall / wall of the
//! shape that line G's probe measured for the kind of table, at the largest of 2, 4, 8 and 16
//! threads not above p, floored to tenths (workstation, node 1, 2026-10-20: Sakai against MG1655 +
//! pO157, EDL933, MG1655 + EDL933, and MG1655 in 3 and in 10 parts; dc-megablast 1.75 / 2.56 /
//! 3.24 / 3.40 with EDL933, blastn 1.74 / 2.94 / 4.18 / 4.75, megablast 1.51 / 2.06 / 2.55 / 2.74).
//! Every cell of the probe that the rule changes was faster in the new shape; MG1655 in 10 parts,
//! where the subject tasks fill the pool (x1.01-1.48 slower in the new shape), and 2,000 16S genes
//! (x5.2 slower) keep theirs.

use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::sync::OnceLock;

use super::MAX_DBSEQ_LEN;

// No NCBI counterpart: reads the LOSAT_X_BNFEWSUBJ switch once; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BNFEWSUBJ): a strict-set switch, on unless it is `0`.
pub(super) fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNFEWSUBJ"))
}

/// No NCBI counterpart: the kind of seed stage whose strips' speed-up the rule uses (a row of
/// `SPEEDUP_TENTHS`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Kind {
    /// A discontiguous table (dc-megablast).
    Disc,
    /// A contiguous table of `-task blastn` (or `-task rmblastn`, the same table and stages).
    Blastn,
    /// Any other contiguous table (megablast; the lowest row).
    Other,
}

impl Kind {
    // No NCBI counterpart: the shape of the search (scheduling); it changes no value NCBI computes.
    pub(super) fn of(disc: bool, task: &str) -> Kind {
        if disc {
            Kind::Disc
        } else if matches!(task, "blastn" | "rmblastn") {
            Kind::Blastn
        } else {
            Kind::Other
        }
    }
}

/// No NCBI counterpart: Ŝ(p) in tenths per `Kind` at 2, 4, 8 and 16 threads (see the module
/// comment).
const SPEEDUP_TENTHS: [[u64; 4]; 3] = [[17, 25, 32, 34], [17, 29, 41, 47], [15, 20, 25, 27]];

// No NCBI counterpart: the shape of the search (scheduling); it changes no value NCBI computes.
/// Ŝ(p) in tenths: the row of `kind` at the largest of 2, 4, 8 and 16 threads not above
/// `threads`, and 10 (no speed-up) below two threads.
fn speedup_tenths(kind: Kind, threads: usize) -> u64 {
    let column = match threads {
        0 | 1 => return 10,
        2..=3 => 0,
        4..=7 => 1,
        8..=15 => 2,
        _ => 3,
    };
    SPEEDUP_TENTHS[kind as usize][column]
}

// No NCBI counterpart: the shape of the search (scheduling); it changes no value NCBI computes.
/// Whether work of `letters` letters whose longest unit has `longest` takes the one-subject shape
/// on `threads` threads: `longest` x Ŝ(p) > `letters` (the switch on).
fn serial(longest: usize, letters: usize, threads: usize, kind: Kind) -> bool {
    on() && (longest as u64).saturating_mul(speedup_tenths(kind, threads))
        > (letters as u64).saturating_mul(10)
}

// No NCBI counterpart: the shape of the search (scheduling); it changes no value NCBI computes.
/// One step of the rule on subjects: whether the longest of the subjects that are left, of
/// `longest` letters, is searched alone on a pool of `threads` threads, where `letters` are those of
/// all that are left, its own included (the caller has checked that the strips would run). Asked
/// of the longest subject of a search and all its letters, it bounds the walk over the lengths:
/// where it is false no subject is searched alone.
pub(super) fn longest_is_alone(longest: usize, letters: usize, threads: usize, kind: Kind) -> bool {
    serial(longest.min(MAX_DBSEQ_LEN), letters, threads, kind)
}

/// No NCBI counterpart (scheduling only): the subjects of a search (`-subject` or `-db`) by length,
/// as the rule takes them.
#[derive(Default)]
pub(super) struct ByLength {
    /// Each subject's length and ordinal id.
    subjects: Vec<(usize, Reverse<usize>)>,
    letters: usize,
}

impl ByLength {
    // No NCBI counterpart: the shape of the search (scheduling); it changes no value NCBI computes.
    /// The next subject in ordinal order, of `length` letters.
    pub(super) fn add(&mut self, length: usize) {
        let ordinal = self.subjects.len();
        self.subjects.push((length, Reverse(ordinal)));
        self.letters = self.letters.saturating_add(length);
    }

    // No NCBI counterpart: as `add`.
    /// The ordinal ids of the subjects that are searched alone, ascending: from the longest on
    /// (of equal ones the first), while `longest_is_alone` holds for the letters that are left. A
    /// heap, since only the longest few are taken: each takes at least 1 / Ŝ(p) of the letters left.
    pub(super) fn alone(self, threads: usize, kind: Kind) -> Vec<usize> {
        let mut left = self.letters;
        let mut by_length = BinaryHeap::from(self.subjects);
        let mut alone = Vec::new();
        while let Some((longest, Reverse(ordinal))) = by_length.pop() {
            if !longest_is_alone(longest, left, threads, kind) {
                break;
            }
            left -= longest;
            alone.push(ordinal);
        }
        alone.sort_unstable();
        alone
    }
}

/// No NCBI counterpart (scheduling only): the subjects `first..end` of a search, which its
/// preliminary stage searches before the next segment starts: one subject by itself (`alone`), or
/// subjects in the shape of the batch (`PrelimBatch::use_parallel`: tasks of the pool, or the
/// one-thread loop).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Segment {
    pub(super) first: usize,
    pub(super) end: usize,
    pub(super) alone: bool,
}

// No NCBI counterpart: the shape of the search (scheduling); it changes no value NCBI computes.
/// The segments of a search of `subjects` subjects in ordinal order: each of `alone` (ascending)
/// one of its own, and the subjects between them. Without `alone` the whole search is one.
pub(super) fn segments(alone: &[usize], subjects: usize) -> Vec<Segment> {
    let mut segments = Vec::with_capacity(2 * alone.len() + 1);
    let mut first = 0;
    for &ordinal in alone {
        if first < ordinal {
            segments.push(Segment {
                first,
                end: ordinal,
                alone: false,
            });
        }
        first = ordinal + 1;
        segments.push(Segment {
            first: ordinal,
            end: first,
            alone: true,
        });
    }
    if first < subjects || alone.is_empty() {
        segments.push(Segment {
            first,
            end: subjects,
            alone: false,
        });
    }
    segments
}

// No NCBI counterpart: the shape of the search (scheduling); it changes no value NCBI computes.
/// Whether a batch of chunks of these lengths (with their overlaps), which one subject's owner
/// searches on a pool of `threads` threads, searches its chunks one at a time (the caller has
/// checked that the strips would run): two chunks or more, and `serial` with the longest chunk.
#[cfg(any(
    test,
    all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )
))]
pub(super) fn serial_chunks(
    lengths: impl Iterator<Item = usize>,
    threads: usize,
    kind: Kind,
) -> bool {
    let (mut chunks, mut longest, mut letters) = (0usize, 0usize, 0usize);
    for length in lengths {
        chunks += 1;
        longest = longest.max(length);
        letters = letters.saturating_add(length);
    }
    chunks >= 2 && serial(longest, letters, threads, kind)
}

#[cfg(test)]
#[path = "x_few_subj_tests.rs"]
mod tests;
