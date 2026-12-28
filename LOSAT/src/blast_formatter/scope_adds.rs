//! The Bioseqs of an archive's request that blast_formatter adds to NCBI's scope one by one: the
//! throw of a Bioseq that holds one Seq-id twice, and the `giim` ids that the scope does not find.

use std::collections::HashSet;

use super::refusals::FormatsName;
use super::tabular::refused_in;
use crate::cli::NativeError;
use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::report::archive::read::queries::{duplicate_bioseq_id, RenderError, REPR_VIRTUAL};
use crate::report::archive::read::request::{Bioseq, Queries};
use crate::report::serial::asn_types::table::member;
use crate::seqid::label::fasta;
use crate::seqid::mask_handle::{
    handle_fasta_is_own, handle_seq_id, handle_tree, mask_handle_key, mask_info_key, GiimTree,
};
use crate::seqid::relation::for_each_value_hash;
use crate::seqid::ParsedSeqId;

/// What the document of the formats `formats`, which spans the archive's objects, keeps of the
/// objects before the one whose Bioseqs are added.
#[derive(Clone, Copy)]
pub(super) struct EarlierObjects {
    pub(super) formats: FormatsName,
    /// Whether one of them held a `giim` Seq-id (`SeqIdsRead::giim`).
    pub(super) giims: bool,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:148-218
/// The query Bioseqs of `queries` that NCBI adds to the queries' scope, in order, each checked as
/// it is added (`check_added`); none for query locations. The first query Bioseq of a run without
/// letters of its own (`has_raw_sequence`) is not added: NCBI adds the data loaders in its place,
/// once in the process (`loaders_added`). `objects`: as `check_added`'s.
pub(super) fn add_queries<'a>(
    queries: &'a Queries,
    loaders_added: &mut bool,
    objects: Option<EarlierObjects>,
) -> anyhow::Result<Vec<Bioseq<'a>>> {
    let mut added = Vec::new();
    let mut hashes = ValueHashes::default();
    for bioseq in queries.bioseqs() {
        if !*loaders_added && !has_raw_sequence(bioseq) {
            *loaders_added = true;
            continue;
        }
        check_added(bioseq, [&added, &[]], objects, &mut hashes)?;
        added.push(bioseq);
    }
    Ok(added)
}

/// The hashes of the values of the ids of the Bioseq whose add is checked (`check_added`), in a
/// buffer that the adds of a request share, so that a Bioseq costs no allocation of its own.
#[derive(Default)]
pub(super) struct ValueHashes(Vec<u64>);

impl ValueHashes {
    /// Whether two ids of `bioseq` have a hash in common (`for_each_value_hash`): where none do, no
    /// two have one handle, nor are two of them `giim` ids of one number.
    fn repeat_in(&mut self, bioseq: Bioseq<'_>) -> bool {
        self.0.clear();
        for id in bioseq.ids() {
            for_each_value_hash(id, |hash| self.0.push(hash));
        }
        self.0.sort_unstable();
        self.0.windows(2).any(|pair| pair[0] == pair[1])
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:884-904
// NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:1221-1230
/// The add of `bioseq`, an entry of its own, after the Bioseqs `earlier` of the same archive
/// object (its queries, then its `-subject` Bioseqs): NCBI's throw (exit status 255) where an
/// earlier id of the Bioseq has the handle of a later one, as `lcl|SH` and `lcl|sh`, or one
/// accession as GenBank's and as EMBL's. The message spells each id as its handle does, by the
/// first id of the object that made the handle's record (`handle_seq_id`): the handles of an
/// archive's earlier `-subject` object are gone by then. In a document that spans the archive's
/// objects they are not (`objects`): refused where they can decide. The keys of the handles are
/// made only for a Bioseq two of whose ids have a hash in common (`hashes`): one that holds no Seq-id twice
/// costs a hash for each id, not a key and an entry of a set.
pub(super) fn check_added<'a>(
    bioseq: Bioseq<'a>,
    earlier: [&[Bioseq<'a>]; 2],
    objects: Option<EarlierObjects>,
    hashes: &mut ValueHashes,
) -> anyhow::Result<()> {
    let mut trees = 0u32;
    let shares_tree = bioseq.ids().any(|id| {
        let tree = 1u32 << handle_tree(id);
        let met = trees & tree != 0;
        trees |= tree;
        met
    });
    if !shares_tree || !hashes.repeat_in(bioseq) {
        // Ids of different trees, or of different hashes, have different handles.
        return Ok(());
    }
    let giims_decide = |objects: &EarlierObjects| objects.giims && holds_one_giim_twice(bioseq);
    if let Some(objects) = objects.filter(giims_decide) {
        return Err(refused_in(
            objects.formats,
            "a query with two Giimport-ids of one number after an object with a Giimport-id",
        ));
    }
    let earlier = || earlier.into_iter().flatten().flat_map(|added| added.ids());
    let Some(repeated) = repeated_id(bioseq, earlier()) else {
        return Ok(());
    };
    if let Some(objects) = objects.filter(|_| !bioseq.ids().all(handle_fasta_is_own)) {
        return Err(refused_in(
            objects.formats,
            "a query that holds one Seq-id twice, spelled by an earlier object's id",
        ));
    }
    let text = |id: &ParsedSeqId| {
        let info = mask_info_key(id).ok().flatten();
        let first = info.and_then(|info| {
            earlier()
                .chain(bioseq.ids())
                .find(|first| mask_info_key(first).ok().flatten().as_ref() == Some(&info))
        });
        let mut text = Vec::new();
        fasta(&handle_seq_id(first.unwrap_or(id), id), &mut text);
        text
    };
    let ids = bioseq.ids().map(text).collect::<Vec<_>>().join(&b" | "[..]);
    Err(NativeError::exception(&duplicate_bioseq_id(&text(repeated), &ids, &ids)).into())
}

/// The first id of `bioseq` whose handle an id before it in the Bioseq has. A `giim` id's handle
/// depends on those of its number made before it, of the ids `earlier` too (`GiimTree`), which are
/// read only where the Bioseq holds two of one number.
fn repeated_id<'a>(
    bioseq: Bioseq<'a>,
    earlier: impl Iterator<Item = &'a ParsedSeqId>,
) -> Option<&'a ParsedSeqId> {
    let mut giims = if holds_one_giim_twice(bioseq) {
        giims_made(earlier)
    } else {
        GiimTree::default()
    };
    let mut keys = HashSet::new();
    let mut giim_handles = HashSet::new();
    bioseq.ids().find(|&id| match id {
        ParsedSeqId::Giim(giim) => !giim_handles.insert(giims.find_or_create(giim).0),
        _ => match mask_handle_key(id) {
            Ok(Some(key)) => !keys.insert(key),
            // A handle of its own.
            _ => false,
        },
    })
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:2926-2941
/// Whether `bioseq` holds more than one `giim` id of one number: ids of two numbers never share a
/// handle.
fn holds_one_giim_twice(bioseq: Bioseq<'_>) -> bool {
    let mut numbers = HashSet::new();
    bioseq
        .ids()
        .any(|id| matches!(id, ParsedSeqId::Giim(giim) if !numbers.insert(giim.id)))
}

/// The tree of the handles that the `giim` ids of `ids`, in the order they are added, make.
fn giims_made<'a>(ids: impl Iterator<Item = &'a ParsedSeqId>) -> GiimTree {
    let mut giims = GiimTree::default();
    for id in ids {
        if let ParsedSeqId::Giim(giim) = id {
            giims.find_or_create(giim);
        }
    }
    giims
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:2926-2941
// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:396-405
/// The `giim` handles of a scope that holds an object's query and `-subject` Bioseqs, by which the
/// setup of the subjects finds each again by its best id. NCBI's tree finds a handle made from a
/// *different* Giimport-id of the number (`!gid.Equals(gid2)`): the first one of a number is never
/// found again, and any other one of it finds the first one's handle.
pub(super) struct ScopeGiims(GiimTree);

impl ScopeGiims {
    pub(super) fn of(queries: &[Bioseq<'_>], subjects: &[Bioseq<'_>]) -> ScopeGiims {
        let added = queries.iter().chain(subjects);
        ScopeGiims(giims_made(added.flat_map(|bioseq| bioseq.ids())))
    }

    /// The throw of the read of `bioseq` by its best id (`FindBestChoice` with `BestRank`), where
    /// that is a `giim` id that the scope does not find.
    pub(super) fn check_found(&self, bioseq: Bioseq<'_>) -> Result<(), RenderError> {
        const UNRESOLVED: ThrowSite = ThrowSite {
            file: "src/objmgr/seq_map_ci.cpp",
            line: 403,
            kind: "CSeqMapException::eFail",
            function: None,
        };
        match bioseq.best_id() {
            Some(id @ ParsedSeqId::Giim(giim)) if self.0.find(giim).is_none() => {
                let mut message = b"Cannot resolve ".to_vec();
                fasta(id, &mut message);
                message.extend_from_slice(b": unknown");
                Err(RenderError::Exception(NcbiException::new(
                    UNRESOLVED, message,
                )))
            }
            _ => Ok(()),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:301-329
/// Whether a Bioseq holds its letters itself (`HasRawSequenceData`): letters, a delta without a
/// location, or a virtual Bioseq of length 0.
fn has_raw_sequence(bioseq: Bioseq<'_>) -> bool {
    let inst = bioseq.value().field(member::bioseq::INST);
    if inst.get(member::seq_inst::SEQ_DATA).is_some() {
        return true;
    }
    match inst.field(member::seq_inst::REPR).int() {
        REPR_VIRTUAL => bioseq.length() == Some(0),
        REPR_DELTA => inst
            .get(member::seq_inst::EXT)
            .is_some_and(|ext| match ext.choice() {
                ("delta", delta) => delta.items().all(|item| item.choice().0 != "loc"),
                _ => false,
            }),
        _ => false,
    }
}

/// `Seq-inst.repr` `delta`.
const REPR_DELTA: i64 = 8;

#[cfg(test)]
#[path = "scope_adds_tests.rs"]
mod scope_adds_tests;
