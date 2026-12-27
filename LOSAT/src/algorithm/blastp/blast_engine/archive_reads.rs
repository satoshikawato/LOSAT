//! The reads of the subjects that psiblast's PSSMs make at the boundaries between rounds, kept
//! for the archive that shares another format's search (`LOSAT_X_PSIARCH`,
//! `BlastpArgs::archive_joins`; every archive after its search's first format at rounds under
//! the rule, whatever its refusal, `BlastpArgs::archive_share`, `ArchiveShare::Checked`).
//!
//! The joined search writes the archive round by round. At each boundary after a round the
//! search's PSSM is made of the reads that the first format's reports leave; the archive's own
//! run would make it of its own reads. Where they cannot differ the archive goes on in the
//! shared search; where they may, the round driver stops it (`ArchiveDiverged`) and the caller
//! runs it alone (`api::alone`), or, for an archive that fails the call
//! (`FormatRefusal::FailsCall`), the call fails there.
//!
//! The check is conservative: "same" only where it is proven, so a wrong "same" (bytes that
//! NCBI's `-outfmt 11` run does not write) cannot happen, and a rare input may rerun the archive
//! for nothing (the archive alone, as `LOSAT_X_PSIARCH=0` runs it). Per read of a subject S at a
//! boundary, "same" needs all of:
//! - (a) or (b), on how S is read: (a) S has no parsed Seq-ids, so it is read by its ordinal id
//!   from its own blob; (b) the lookup of its Seq-align id gives S (`found` none, no holders from
//!   earlier calls, `ParsedSubject::found`, `has_unrecorded_holders`) and no other sequence T
//!   that an earlier or this boundary read holds a Seq-id that NCBI's places give for it: a line
//!   of T with S's handle, or T's loaded line with a scope key or a weak key of S's Seq-align id
//!   (`common::database::held_keys`, `asked_keys`);
//! - (c) the read of the walk whose PSSM it is gave S's own letters (`PssmReads::is_held` of
//!   that walk is false: the call's lead walk's, or an apart answer's for the PSSM of a line
//!   apart, `SubjectKeys::held`), or the letters of the query whose Bioseq NCBI's scope finds for
//!   S's Seq-align id (`SubjectKeys::found_letters`, `PssmReads::found`, line RG-XT item X7-2d):
//!   such a read loads nothing in either run and takes that query's letters in both, as the
//!   archive's own run notes every find that the shared walk notes (the shared notes are those of
//!   the walk of the formats that stay, the archive among them, and `FoundWriters::shows_shown` is
//!   the AND over those writers under the one program rule), and a find that the archive alone
//!   would note and the shared walk does not is refused by that walk, so no shared PSSM reads it;
//! - (d) no load posts a text, so no post depends on which loads came before
//!   (`BlastpDatabase::loads_may_post`, and a UTF8String header at the lookup).
//!
//! Besides the batches' prefetches, which a run of the archive alone makes only where the
//! shared run's first format makes the same (psiblast's at `PRE_FETCH_SEQS_LIMIT` `INT_MAX`, which
//! prefetches every batch for every format: `PrefetchFormat::reads_at`), the archive's own run
//! loads only members of R (the subjects read so far), so where none of them holds a key of S and
//! the lookup gives S, its read of S gives S; (c) says the shared run's read gave S as well (or,
//! for a found S, the found query's letters in both runs), so the PSSMs and their messages are the
//! same.
//!
//! No NCBI counterpart: NCBI's psiblast writes one format per run.

use crate::algorithm::common::database::{asked_keys, held_keys, HeldKeys};
use crate::report::db_subject::ParsedSubject;
use std::collections::HashMap;

/// What the check needs of one subject that a PSSM reads at a boundary (one producer of each
/// fact: `ReadKeys::of`).
#[derive(Debug, Default)]
pub(crate) struct ReadKeys {
    /// The subject's OID in the database.
    pub(crate) oid: u32,
    /// (a): the subject has no parsed Seq-ids and is read by its ordinal id.
    pub(crate) own: bool,
    /// (b): the lookup of its Seq-align id gives it, and no call before may hold the id.
    pub(crate) lookup_gives_self: bool,
    /// (c): the read of the walk whose PSSM it is gave another sequence's letters or none
    /// (`PssmReads::is_held` of that walk). A read that a found query's Bioseq answers is not
    /// held: it takes that query's letters in the archive's own run too (module doc, (c)).
    pub(crate) held: bool,
    /// (d): a load of this run can post a text, or the lookup reads a UTF8String header.
    pub(crate) load_posts: bool,
    /// What the subject's lines hold for the other subjects' Seq-align ids.
    pub(crate) holds: HeldKeys,
    /// What its Seq-align id asks for: the key of its handle (`None`: it has none), and its
    /// scope keys and weak keys.
    pub(crate) asks_handle: Option<Vec<u8>>,
    pub(crate) asks: Vec<u64>,
    /// A Seq-id of the subject has a handle that depends on others (`HeldKeys::unsure`, or the
    /// Seq-align id's): its keys are not known.
    pub(crate) unsure: bool,
}

impl ReadKeys {
    /// The facts of the read of the database's sequence `oid`, whose parsed Seq-ids are `subject`
    /// (`None`: it has none). `held`: `PssmReads::is_held` of the PSSM's walk; `loads_may_post`:
    /// `BlastpDatabase::loads_may_post`.
    pub(crate) fn of(
        oid: u32,
        subject: Option<&ParsedSubject>,
        held: bool,
        loads_may_post: bool,
    ) -> Self {
        let Some(subject) = subject else {
            return Self {
                oid,
                own: true,
                held,
                load_posts: loads_may_post,
                ..Self::default()
            };
        };
        let holds = held_keys(subject.defline_set());
        let (handle, asks) = asked_keys(subject.alignment_id());
        Self {
            oid,
            own: false,
            lookup_gives_self: subject.found().is_none() && !subject.has_unrecorded_holders(),
            held,
            load_posts: loads_may_post || subject.scope_utf8_read().is_some(),
            unsure: holds.unsure || handle.is_err(),
            asks_handle: handle.ok().flatten(),
            holds,
            asks,
        }
    }
}

/// The OIDs of R that hold a key: the first one, and whether another one holds it too.
#[derive(Clone, Copy, Debug)]
struct Holder {
    first: u32,
    others: bool,
}

impl Holder {
    /// Whether a sequence other than `oid` holds the key.
    fn other_than(self, oid: u32) -> bool {
        self.first != oid || self.others
    }
}

/// What the call has read of its subjects over the rounds so far (R above), kept in
/// `run_queries` for a call whose search shares its lists with an archive (`PsiRoundIo::
/// archive_keys`), one for each line of a query's rounds (`psi_round::ArchiveLines`: a line apart
/// starts from the reads of the line it leaves, the first line or a line apart, before the
/// boundary that made its PSSM). One owner of the verdict at a boundary.
#[derive(Clone, Debug, Default)]
pub(crate) struct ArchiveReads {
    /// By the key of a handle, the sequences of R with a line holding it (`Lines::Every`).
    handles: HashMap<Vec<u8>, Holder>,
    /// By scope key or kind key, the sequences of R whose loaded line holds it.
    loaded: HashMap<u64, Holder>,
    /// A boundary said "may differ": every later one does too (the archive runs alone then).
    differs: bool,
}

/// Notes that the sequence `oid` holds `key` in `map`.
fn note<K: std::hash::Hash + Eq>(map: &mut HashMap<K, Holder>, key: K, oid: u32) {
    map.entry(key)
        .and_modify(|holder| holder.others |= holder.first != oid)
        .or_insert(Holder {
            first: oid,
            others: false,
        });
}

/// Notes in `map` that the holders `holder` of another line's reads hold `key`.
fn join_holder<K: std::hash::Hash + Eq>(map: &mut HashMap<K, Holder>, key: K, holder: Holder) {
    map.entry(key)
        .and_modify(|known| known.others |= holder.others || holder.first != known.first)
        .or_insert(holder);
}

impl ArchiveReads {
    /// A call's reads before its first boundary.
    pub(crate) fn new() -> Self {
        Self::default()
    }

    /// Whether the PSSM made at this boundary, of the subjects `reads`, is the one the archive's
    /// own run would make. `true` only where that is proven. The whole boundary joins R before
    /// any of its subjects is checked (a superset of what the archive-alone run has read at each
    /// of them, so the order of the reads does not matter).
    pub(crate) fn boundary(&mut self, reads: &[ReadKeys]) -> bool {
        for read in reads.iter().filter(|read| !read.own) {
            for handle in &read.holds.handles {
                note(&mut self.handles, handle.clone(), read.oid);
            }
            for &key in &read.holds.loaded {
                note(&mut self.loaded, key, read.oid);
            }
        }
        let same = !self.differs && reads.iter().all(|read| self.same(read));
        self.differs |= !same;
        same
    }

    /// Joins the reads of another line of a query's rounds (`other`, a line apart that has ended)
    /// to these, the first line's, which the run's later queries go on with: their R holds every
    /// subject that the run of any archive of theirs has read so far (an archive of a line apart
    /// read its line's), so "same" stays proven only. Its verdict stays these reads' own: an
    /// archive of that line that may differ stopped there.
    pub(crate) fn join(&mut self, other: Self) {
        for (key, holder) in other.handles {
            join_holder(&mut self.handles, key, holder);
        }
        for (key, holder) in other.loaded {
            join_holder(&mut self.loaded, key, holder);
        }
    }

    /// Whether the archive's own run reads what this read gives.
    fn same(&self, read: &ReadKeys) -> bool {
        if read.held || read.load_posts {
            return false;
        }
        if read.own {
            return true;
        }
        read.lookup_gives_self
            && !read.unsure
            && !read
                .asks_handle
                .as_ref()
                .and_then(|handle| self.handles.get(handle))
                .is_some_and(|holder| holder.other_than(read.oid))
            && !read
                .asks
                .iter()
                .filter_map(|key| self.loaded.get(key))
                .any(|holder| holder.other_than(read.oid))
    }
}

#[cfg(test)]
#[path = "archive_reads_tests.rs"]
mod tests;
