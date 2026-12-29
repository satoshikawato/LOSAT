//! NCBI's object manager as BLAST+ uses it: which Bioseq a lookup of a Seq-id gives, in the order
//! of a run's lookups (`CScope`, `CDataSource`, `CBlastDbDataLoader`). Prototype of line RG-ID.
//! It opens no database and formats nothing: it asks [`Index`] and [`Records`].
//! Source paths: OM = c++/src/objmgr, BDB = c++/src/objtools/data_loaders/blastdb,
//! SEQ = c++/src/objects/seq; revision 598d8ae6.

mod held;
mod ids;
mod loader;
#[cfg(test)]
mod lock_tests;
#[cfg(test)]
mod micro_tests;
#[cfg(test)]
mod replay_tests;
#[allow(clippy::module_inception)]
mod scope;
mod source;
pub(crate) mod tables;

use std::sync::Arc;

use crate::seqid::defline_set::DeflineSet;
use crate::seqid::model::ParsedSeqId;

pub(crate) use loader::BioseqId;
pub(crate) use scope::{ScopeId, Scopes};

/// The kind of an NCBI exception that leaves a lookup, by who catches it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ThrowKind {
    /// `CSeqDBException`: ends the run also from the prefetch.
    Database,
    /// `CSerialException`, `CInvalidChoiceSelection`.
    Serial,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Throw {
    pub(crate) kind: ThrowKind,
    pub(crate) text: Arc<str>,
}

/// Why NCBI's answer cannot be known.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Reason {
    /// Handles of one rank match, and they are walked by address (`scope_info.cpp:865-882`).
    HandleOrder,
    /// Two loads of one piece share an id, and their order is that of addresses
    /// (`data_source.cpp:2005-2060`).
    LoadOrder,
}

/// Where a Bioseq comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Origin {
    Query,
    Subject,
    /// The data loader of this number (the order of [`Scopes::add_loader`]).
    Loader(u8),
}

/// The Bioseq that a lookup gives.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Found {
    /// `None`: a length read by the index alone.
    pub(crate) bioseq: Option<BioseqId>,
    pub(crate) origin: Origin,
    /// The query's or subject's number, or the OID.
    pub(crate) number: u32,
    pub(crate) length: u32,
    /// The definition line whose ids and title the Bioseq has.
    pub(crate) line: u32,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Answer {
    Found(Found),
    NotFound,
    Throws(Throw),
    Undetermined(Reason),
}

/// A sequence as its source has it: the definition lines that the database's filter leaves.
#[derive(Clone, Debug)]
pub(crate) struct Record {
    pub(crate) lines: Arc<DeflineSet>,
    pub(crate) length: u32,
}

/// `CSeqDB::SeqidToOid` of a loader's database: the first OID, not checked against the header.
pub(crate) trait Index {
    fn oid(&self, loader: u8, id: &ParsedSeqId) -> Result<Option<u32>, Throw>;
}

/// What a loader reads of an OID.
pub(crate) trait Records {
    fn length(&self, loader: u8, oid: u32) -> u32;
    fn record(&self, loader: u8, oid: u32) -> Result<Record, Throw>;
    /// The letters that a load reads after the header (`cached_sequence.cpp:120-155`).
    fn letters(&self, loader: u8, oid: u32) -> Result<(), Throw>;
}

pub(crate) trait Database: Index + Records {}
impl<T: Index + Records> Database for T {}

/// What ends a lookup before it has a Bioseq or none.
#[derive(Clone, Debug)]
enum Stop {
    Throws(Throw),
    Undetermined(Reason),
}

impl From<Throw> for Stop {
    fn from(throw: Throw) -> Self {
        Stop::Throws(throw)
    }
}
