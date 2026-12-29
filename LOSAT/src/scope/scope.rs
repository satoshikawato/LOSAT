//! The scope (`CScope_Impl`): its sources by priority and the map of its answers; and the state of
//! a run, one value that can be copied to play a later report ahead.

use std::hash::Hash;
use std::ops::Range;

use rustc_hash::FxHashMap;

use super::held::{Held, Place};
use super::ids::Handle;
use super::loader::{BioseqId, Process};
use super::source::Source;
use super::{Answer, Database, Found, Origin, Reason, Record, Stop, Throw};
use crate::seqid::defline_set::compare_sortable;
use crate::seqid::model::ParsedSeqId;
use crate::seqid::relation::matches;

pub(crate) type ScopeId = usize;

/// The priority of the FASTA queries' source (OM/scope_impl.cpp:180-240, 1332-1350).
const QUERIES: i32 = -1;

/// Ids up to which the prefetch is one piece, the size of a piece, and what the last may have
/// (OM/scope_impl.cpp:3355-3366).
const ONE_PIECE: usize = 200;
const PIECE: usize = 100;
const LAST_PIECE: usize = 150;

#[derive(Clone, Copy, Debug)]
struct Entry {
    found: Result<Option<BioseqId>, Reason>,
    /// The scope's change counter at the answer (OM/scope_impl.cpp:2203-2217).
    stamp: u32,
}

/// Neighbours in the order of the sources, of one priority: what they hold is asked in one step.
#[derive(Clone, Debug)]
struct Stretch {
    first: Place,
    /// Never empty; only the last may have a loader.
    sources: Vec<Source>,
}

impl Stretch {
    fn end(&self) -> Place {
        (self.first.0, self.first.1 + self.sources.len() as u32)
    }

    fn at(&self, place: Place) -> usize {
        (place.1 - self.first.1) as usize
    }

    fn last(&mut self) -> &mut Source {
        self.sources.last_mut().expect("a stretch has a source")
    }

    /// The number of its loader.
    fn loader(&self) -> Option<u8> {
        self.sources.last()?.loader
    }

    /// The sources that have no loader.
    fn entries(&self) -> Range<Place> {
        let end = self.end();
        self.first..(end.0, end.1 - u32::from(self.loader().is_some()))
    }
}

#[derive(Clone, Debug, Default)]
struct Scope {
    /// By priority, then in the order added (c++/include/objmgr/impl/priority.hpp:67).
    stretches: Vec<Stretch>,
    held: Held,
    queries_open: bool,
    map: FxHashMap<Handle, Entry>,
    stamp: u32,
}

/// An id that the synonyms of a Bioseq found bound to another one
/// (`CScope::GetSynonyms: Bioseq[..]: id X is resolved to another Bioseq`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct BoundElsewhere {
    pub(crate) id: ParsedSeqId,
    /// `Undetermined` where that depends on addresses.
    pub(crate) other: Answer,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct Scopes {
    process: Process,
    scopes: Vec<Scope>,
}

/// Empties a map, and gives back what a large batch made it take.
pub(super) fn empty<K: Eq + Hash, V>(map: &mut FxHashMap<K, V>) {
    let used = map.len();
    map.clear();
    if map.capacity() > 64 + 8 * used {
        map.shrink_to(2 * used);
    }
}

impl Scope {
    /// Whether the map answers, and what (OM/scope_impl.cpp:1769-1786,
    /// c++/include/objmgr/impl/scope_info.hpp:569-572).
    fn known(&self, handle: Handle) -> Option<Result<Option<BioseqId>, Reason>> {
        let entry = self.map.get(&handle)?;
        (entry.found != Ok(None) || entry.stamp == self.stamp).then_some(entry.found)
    }

    fn keep(
        &mut self,
        process: &mut Process,
        handle: Handle,
        found: Result<Option<BioseqId>, Reason>,
    ) {
        if self
            .map
            .insert(
                handle,
                Entry {
                    found,
                    stamp: self.stamp,
                },
            )
            .is_none()
        {
            process.ids.hold(handle);
        }
        if let Ok(Some(bioseq)) = found {
            process.bioseq_mut(bioseq).resolved = true;
        }
    }

    /// The loader's source that `bioseq` is from.
    fn source_of(&mut self, process: &Process, bioseq: BioseqId) -> Option<&mut Source> {
        let Origin::Loader(loader) = process.bioseq(bioseq).origin else {
            return None;
        };
        let mut loaders = self.stretches.iter_mut();
        let own = loaders.find(|stretch| stretch.loader() == Some(loader))?;
        Some(own.last())
    }

    /// A handle of an answer of the map is taken: a dropped blob is loaded again (rule 3.9).
    fn used(
        &mut self,
        process: &mut Process,
        db: &dyn Database,
        bioseq: BioseqId,
    ) -> Result<(), Throw> {
        let source = self.source_of(process, bioseq);
        source.map_or(Ok(()), |source| source.used(process, db, bioseq))
    }

    /// `GetBioseqHandle`: every source of one priority is asked, a lower one only where they find
    /// nothing; of two answers the one editable entry wins (OM/scope_impl.cpp:2117-2157).
    fn choose(
        &mut self,
        process: &mut Process,
        db: &dyn Database,
        handle: Handle,
        id: &ParsedSeqId,
    ) -> Result<Option<BioseqId>, Stop> {
        let Scope {
            stretches, held, ..
        } = self;
        let mut matching = None;
        for group in stretches.chunk_by_mut(|a, b| a.first.0 == b.first.0) {
            let mut found = Vec::new();
            for stretch in group {
                let all = stretch.first..stretch.end();
                let mut picks = held.picks(process, &all, handle, &mut matching);
                let loaders = stretch.entries().end;
                let own = picks.pop_if(|(place, _)| *place == loaders);
                for (place, pick) in picks {
                    let bioseq = pick.map_err(Stop::Undetermined)?;
                    found.push((bioseq, stretch.sources[stretch.at(place)].editable));
                }
                if stretch.loader().is_none() {
                    continue;
                }
                matching = None;
                let source = stretch.last();
                let got = match own {
                    Some((_, pick)) => {
                        let bioseq = pick.map_err(Stop::Undetermined)?;
                        source.used(process, db, bioseq)?;
                        Some(bioseq)
                    }
                    None => source.load(process, held, db, handle, id)?,
                };
                found.extend(got.map(|bioseq| (bioseq, source.editable)));
            }
            match found[..] {
                [] => {}
                [(bioseq, _)] => return Ok(Some(bioseq)),
                _ => {
                    let mut editable = found.iter().filter(|found| found.1);
                    let one = editable.next().filter(|_| editable.next().is_none());
                    return Ok(one.map(|found| found.0));
                }
            }
        }
        Ok(None)
    }

    /// Adds a source behind those of its priority, and gives the place of its stretch.
    fn add_source(&mut self, priority: i32, mut source: Source) -> usize {
        let at = self
            .stretches
            .partition_point(|stretch| stretch.first.0 <= priority);
        let before = self.stretches[..at].last_mut();
        let before = before.filter(|stretch| stretch.first.0 == priority);
        source.place = before.as_ref().map_or((priority, 0), |own| own.end());
        if let Some(open) = before.filter(|stretch| stretch.loader().is_none()) {
            open.sources.push(source);
            return at - 1;
        }
        let stretch = Stretch {
            first: source.place,
            sources: vec![source],
        };
        self.stretches.insert(at, stretch);
        at
    }
}

impl Scopes {
    /// A data loader of the process; its state outlives every scope.
    pub(crate) fn add_loader(&mut self) -> u8 {
        self.process.add_loader()
    }

    /// A scope over `loaders`, each with its priority.
    pub(crate) fn add_scope(&mut self, loaders: &[(i32, u8)]) -> ScopeId {
        self.scopes.push(Scope::default());
        let scope = self.scopes.len() - 1;
        for &(priority, loader) in loaders {
            self.scopes[scope].add_source(priority, Source::of_loader(loader));
        }
        scope
    }

    /// The `-subject` records as one source (c++/include/algo/blast/blastinput/blast_args.hpp:951-958).
    pub(crate) fn add_subjects(
        &mut self,
        scope: ScopeId,
        priority: i32,
        records: impl IntoIterator<Item = Record>,
    ) -> Vec<BioseqId> {
        let (own, process) = (&mut self.scopes[scope], &mut self.process);
        let at = own.add_source(priority, Source::default());
        let source = own.stretches[at].last();
        let held = &mut own.held;
        let added = records.into_iter().zip(0..).map(|(record, number)| {
            let bioseq = process.add_bioseq(Origin::Subject, number, record, 0);
            source.take(process, held, bioseq);
            process.release(bioseq);
            bioseq
        });
        added.collect()
    }

    /// A query joins the scope. The first makes the queries' source, which re-opens every
    /// unresolved id; a later one re-opens its own ids (OM/scope_impl.cpp:984-1057, 1115-1126).
    pub(crate) fn add_query(&mut self, scope: ScopeId, number: u32, record: Record) -> BioseqId {
        let (own, process) = (&mut self.scopes[scope], &mut self.process);
        if !own.queries_open {
            own.add_source(QUERIES, Source::of_queries());
            own.queries_open = true;
            own.stamp += 1;
        }
        let bioseq = process.add_bioseq(Origin::Query, number, record, 0);
        let last = own
            .stretches
            .partition_point(|stretch| stretch.first.0 <= QUERIES)
            - 1;
        let source = own.stretches[last].last();
        source.take(process, &mut own.held, bioseq);
        process.release(bioseq);
        for at in 0..process.bioseq(bioseq).handles.len() {
            let handle = process.bioseq(bioseq).handles[at];
            if own
                .map
                .get(&handle)
                .is_some_and(|entry| entry.found == Ok(None))
            {
                own.map.remove(&handle);
                process.ids.release(handle);
            }
        }
        bioseq
    }

    /// The next query makes a source of its own (blast_formatter's further archives).
    pub(crate) fn end_queries(&mut self, scope: ScopeId) {
        self.scopes[scope].queries_open = false;
    }

    fn answer(&self, got: Result<Option<BioseqId>, Stop>) -> Answer {
        match got {
            Ok(None) => Answer::NotFound,
            Err(Stop::Throws(throw)) => Answer::Throws(throw),
            Err(Stop::Undetermined(why)) => Answer::Undetermined(why),
            Ok(Some(id)) => {
                let bioseq = self.process.bioseq(id);
                let (origin, number, line) = (bioseq.origin, bioseq.number, bioseq.line);
                Answer::Found(Found {
                    bioseq: Some(id),
                    origin,
                    number,
                    length: bioseq.record.length,
                    line,
                })
            }
        }
    }

    /// `GetBioseqHandle`: the map keeps the answer, but not a throw.
    pub(crate) fn resolve(
        &mut self,
        db: &dyn Database,
        scope: ScopeId,
        id: &ParsedSeqId,
    ) -> Answer {
        let (own, process) = (&mut self.scopes[scope], &mut self.process);
        let handle = process.ids.intern(id);
        let got = match own.known(handle) {
            Some(Ok(Some(bioseq))) => own
                .used(process, db, bioseq)
                .map(|()| Some(bioseq))
                .map_err(Stop::Throws),
            Some(found) => found.map_err(Stop::Undetermined),
            None => {
                let got = own.choose(process, db, handle, id);
                match &got {
                    Ok(found) => own.keep(process, handle, Ok(*found)),
                    Err(Stop::Undetermined(why)) => own.keep(process, handle, Err(*why)),
                    Err(Stop::Throws(_)) => {}
                }
                got
            }
        };
        process.ids.release(handle);
        self.answer(got)
    }

    /// What the map has for `id`, asking nobody.
    pub(crate) fn resolved(&self, scope: ScopeId, id: &ParsedSeqId) -> Option<Answer> {
        let entry = self.scopes[scope].map.get(&self.process.ids.find(id)?)?;
        Some(self.answer(entry.found.map_err(Stop::Undetermined)))
    }

    /// `GetIds`, `GetAccVer`, `GetGi`: a found entry of the map, else the first source that knows the
    /// id; the map stays as it is (OM/scope_impl.cpp:2696-2787). A loader loads.
    pub(crate) fn peek(&mut self, db: &dyn Database, scope: ScopeId, id: &ParsedSeqId) -> Answer {
        self.peek_as(db, scope, id, false)
    }

    /// `GetSequenceLength`: as [`Self::peek`], but a loader reads its index alone
    /// (BDB/bdbloader.cpp:292-343).
    pub(crate) fn peek_length(
        &mut self,
        db: &dyn Database,
        scope: ScopeId,
        id: &ParsedSeqId,
    ) -> Answer {
        self.peek_as(db, scope, id, true)
    }

    fn peek_as(
        &mut self,
        db: &dyn Database,
        scope: ScopeId,
        id: &ParsedSeqId,
        length: bool,
    ) -> Answer {
        let (own, process) = (&mut self.scopes[scope], &mut self.process);
        let handle = process.ids.intern(id);
        let mut got = own
            .map
            .get(&handle)
            .map_or(Ok(None), |entry| entry.found)
            .map_err(Stop::Undetermined);
        // A length is read through a handle, ids are not (OM/scope_impl.cpp:2713-2717, 2950-2954).
        if let (true, Ok(Some(bioseq))) = (length, &got) {
            if let Err(throw) = own.used(process, db, *bioseq) {
                got = Err(throw.into());
            }
        }
        let (mut loaded, mut matching) = (None, None);
        for stretch in &own.stretches {
            if !matches!(got, Ok(None)) {
                break;
            }
            let entries = stretch.entries();
            let picks = own.held.picks(process, &entries, handle, &mut matching);
            if let Some(&(_, pick)) = picks.first() {
                got = pick.map(Some).map_err(Stop::Undetermined);
                break;
            }
            let Some(loader) = stretch.loader() else {
                continue;
            };
            matching = None;
            got = match length {
                false => {
                    let got = process.load(db, loader, handle, id);
                    loaded = got.as_ref().ok().copied().flatten();
                    got
                }
                true => match db.oid(loader, &process.ids.written(id)) {
                    Ok(None) => Ok(None),
                    Err(throw) => Err(throw.into()),
                    Ok(Some(oid)) => {
                        process.ids.release(handle);
                        let (origin, length) = (Origin::Loader(loader), db.length(loader, oid));
                        return Answer::Found(Found {
                            bioseq: None,
                            origin,
                            number: oid,
                            length,
                            line: 0,
                        });
                    }
                },
            };
        }
        let answer = self.answer(got);
        loaded
            .into_iter()
            .for_each(|blob| self.process.unlock(blob));
        self.process.ids.release(handle);
        answer
    }

    /// The prefetch: `GetBioseqHandles`, where the first source that has an id wins and a throw
    /// leaves the ids of its piece out of the map (OM/scope_impl.cpp:3286-3366); then the blobs are
    /// linked to a virtual Bioseq, up to the first id without one: they stay loaded until the reset
    /// (c++/src/algo/blast/api/blast_aux.cpp:1111-1152, OM/seq_map.cpp:1076-1094).
    pub(crate) fn prefetch(
        &mut self,
        db: &dyn Database,
        scope: ScopeId,
        ids: &[&ParsedSeqId],
    ) -> Result<(), Throw> {
        let sorted;
        let mut rest = ids;
        if ids.len() > ONE_PIECE {
            sorted = {
                let mut ids = ids.to_vec();
                ids.sort_by(|a, b| compare_sortable(a, b).unwrap_or_else(|| a.cmp(b)));
                ids
            };
            rest = &sorted;
        }
        let whole = rest.len() <= ONE_PIECE;
        // One lock for each id that has a blob.
        let mut locked = FxHashMap::default();
        let mut thrown = Ok(());
        while !rest.is_empty() && thrown.is_ok() {
            let size = if whole || rest.len() <= LAST_PIECE {
                rest.len()
            } else {
                PIECE
            };
            let (piece, after) = rest.split_at(size);
            rest = after;
            thrown = self.bulk_piece(db, scope, piece, &mut locked);
        }
        let (own, process) = (&mut self.scopes[scope], &mut self.process);
        let handles: Vec<Option<Handle>> = ids.iter().map(|id| process.ids.find(id)).collect();
        if thrown.is_ok() {
            for handle in handles.iter().flatten() {
                match own.map.get(handle).map(|entry| entry.found) {
                    Some(Ok(Some(bioseq))) => {
                        if let Some(source) = own.source_of(process, bioseq) {
                            source.link(process, db, bioseq);
                        }
                    }
                    Some(Err(_)) => {}
                    _ => break,
                }
            }
        }
        // The handles go in the order of `ids`, a repeated one at its last place.
        let mut last: FxHashMap<Handle, usize> = FxHashMap::default();
        last.extend(
            handles
                .iter()
                .zip(0..)
                .filter_map(|(handle, at)| Some(((*handle)?, at))),
        );
        for (handle, at) in handles.iter().zip(0..) {
            if let Some(handle) = handle.filter(|handle| last[handle] == at) {
                if let Some(bioseq) = locked.remove(&handle) {
                    let source = own.source_of(process, bioseq).expect("a blob's source");
                    source.give_back(process, bioseq);
                }
            }
        }
        thrown
    }

    fn bulk_piece(
        &mut self,
        db: &dyn Database,
        scope: ScopeId,
        ids: &[&ParsedSeqId],
        locked: &mut FxHashMap<Handle, BioseqId>,
    ) -> Result<(), Throw> {
        let (own, process) = (&mut self.scopes[scope], &mut self.process);
        let mut answers: FxHashMap<Handle, Result<Option<BioseqId>, Reason>> = FxHashMap::default();
        let mut asked: Vec<(Handle, &ParsedSeqId)> = Vec::with_capacity(ids.len());
        let mut thrown = None;
        for &id in ids {
            let handle = process.ids.intern(id);
            let found = own.map.get(&handle).map_or(Ok(None), |entry| entry.found);
            if let Ok(Some(bioseq)) = found {
                let is_blob = matches!(process.bioseq(bioseq).origin, Origin::Loader(_));
                if thrown.is_none() && is_blob && !locked.contains_key(&handle) {
                    match process.lock(db, bioseq) {
                        Ok(()) => drop(locked.insert(handle, bioseq)),
                        Err(throw) => thrown = Some(throw),
                    }
                }
            }
            if found != Ok(None) || answers.insert(handle, Ok(None)).is_some() {
                process.ids.release(handle);
            } else {
                asked.push((handle, id));
            }
        }
        let mut left = asked.clone();
        for stretch in &mut own.stretches {
            if left.is_empty() || thrown.is_some() {
                break;
            }
            let entries = stretch.entries();
            left.retain(|&(handle, _)| {
                let picks = own.held.picks(process, &entries, handle, &mut None);
                let Some(&(_, pick)) = picks.first() else {
                    return true;
                };
                answers.insert(handle, pick.map(Some));
                false
            });
            let Some(loader) = stretch.loader().filter(|_| !left.is_empty()) else {
                continue;
            };
            let source = stretch.last();
            match source.bulk(process, &mut own.held, db, loader, &mut left) {
                Ok(got) => {
                    for (&(handle, _), got) in left.iter().zip(got) {
                        if let Ok(Some(bioseq)) = got {
                            locked.insert(handle, bioseq);
                        }
                        answers.insert(handle, got);
                    }
                }
                Err(Stop::Throws(throw)) => thrown = Some(throw),
                Err(Stop::Undetermined(_)) => unreachable!("a piece answers id by id"),
            }
            left.retain(|(handle, _)| answers[handle] == Ok(None));
        }
        for (handle, _) in asked {
            if thrown.is_none() && own.known(handle).is_none() {
                own.keep(process, handle, answers[&handle]);
            }
            process.ids.release(handle);
        }
        thrown.map_or(Ok(()), Err)
    }

    /// `GetSynonyms`, once a Bioseq: its ids and those that match them in reverse are bound to it
    /// where the map has no answer; those that are bound to another one are given back, one for each
    /// warning
    /// (OM/scope_impl.cpp:1788-1804, 3136-3198).
    pub(crate) fn synonyms(&mut self, scope: ScopeId, bioseq: BioseqId) -> Vec<BoundElsewhere> {
        let mut elsewhere = Vec::new();
        let own = self.process.bioseq_mut(bioseq);
        if std::mem::replace(&mut own.synonyms, true) {
            return elsewhere;
        }
        for handle in own.handles.clone() {
            for handle in self.process.ids.reverse_matching(handle) {
                let own = &mut self.scopes[scope];
                match own.known(handle) {
                    None => own.keep(&mut self.process, handle, Ok(Some(bioseq))),
                    Some(Ok(Some(other))) if other == bioseq => {}
                    Some(found) => elsewhere.push(BoundElsewhere {
                        id: (**self.process.ids.id(handle)).clone(),
                        other: self.answer(found.map_err(Stop::Undetermined)),
                    }),
                }
                self.process.ids.release(handle);
            }
        }
        elsewhere
    }

    /// `ResetDataAndHistory` (OM/scope_impl.cpp:2638-2653): the map and the entries go, the sources
    /// stay in their places, the loaders keep their remembered ids and ten blobs.
    pub(crate) fn reset(&mut self, scope: ScopeId) {
        let (own, process) = (&mut self.scopes[scope], &mut self.process);
        own.map
            .keys()
            .for_each(|&handle| process.ids.release(handle));
        empty(&mut own.map);
        own.held.clear();
        let sources = own.stretches.iter_mut().flat_map(|own| &mut own.sources);
        sources.for_each(|source| source.clear(process));
    }

    pub(crate) fn record(&self, bioseq: BioseqId) -> &Record {
        &self.process.bioseq(bioseq).record
    }

    /// The definition line that a report shows for the Seq-align id `id`: the first that has it, or
    /// a `general` id of its database, else the last
    /// (c++/src/objtools/align_format/align_format_util.cpp:4727-4786).
    pub(crate) fn line_shown(&self, bioseq: BioseqId, id: &ParsedSeqId) -> usize {
        let lines = &self.record(bioseq).lines.deflines;
        let one_database = |held: &ParsedSeqId| matches!((held, id), (ParsedSeqId::General(a), ParsedSeqId::General(b)) if a.db.eq_ignore_ascii_case(&b.db));
        let shown = lines.iter().position(|line| {
            line.ids
                .iter()
                .any(|held| matches(held, id) || one_database(held))
        });
        shown.unwrap_or(lines.len().saturating_sub(1))
    }

    /// The id as NCBI writes it now: a packed accession with the type of the first id of its info
    /// (SEQ/seq_id_tree.cpp:965, 1176-1178).
    pub(crate) fn written(&self, id: &ParsedSeqId) -> ParsedSeqId {
        self.process.ids.written(id)
    }

    /// A handle that a formatter keeps for the run (the header of outfmt 17).
    pub(crate) fn hold(&mut self, id: &ParsedSeqId) {
        self.process.ids.intern(id);
    }

    #[cfg(test)]
    pub(super) fn bytes(&self) -> (usize, usize) {
        let scopes = self.scopes.iter().map(|own| {
            own.map.capacity() * 21
                + own.held.bytes()
                + own
                    .stretches
                    .iter()
                    .flat_map(|stretch| &stretch.sources)
                    .map(Source::bytes)
                    .sum::<usize>()
        });
        (
            self.process.bytes() + scopes.sum::<usize>(),
            self.process.ids.len(),
        )
    }
}
