//! What the report calls of a run whose XML2 and JSON documents several calls write (psiblast's
//! and deltablast's rounds, deltablast's domain sections, the experimental block search's blocks)
//! hand from call to call ([`HeldCarries`]): the states of the documents, and the `Hit`s of the
//! held database report, which NCBI loads where it makes the report (at the next query's first
//! result or at the epilog, `report::db_subject::HitLoads::made`), not in the call that wrote it.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2203-2216

use crate::report::db_subject::HeldCarry;

/// What a run whose reports are written by several calls hands from call to call, in the order
/// NCBI's formatter receives their results: the states of its XML2 and JSON documents (`xml2`, by
/// the format's place in the run's outputs), and the `Hit`s of the database report held at the
/// end of the call before (`take_held_hits`, `put_held_hits`), which the next call whose result
/// is another query's, or the rounds' epilog, makes. One carry for every call that writes such a
/// report (each of psiblast's rounds, each of deltablast's results of round 1 and its later
/// rounds), so that every held report is checked where NCBI makes it.
#[derive(Default)]
pub(crate) struct HeldCarries {
    pub xml2: crate::report::blast_xml2::Xml2Carries,
    held: std::sync::Mutex<HeldCarry>,
}

impl HeldCarries {
    /// The `Hit`s of the held report that the calls before handed on, leaving none.
    pub(crate) fn take_held_hits(&self) -> HeldCarry {
        std::mem::take(&mut *self.held.lock().expect("the held report's Hits"))
    }

    /// Hands the `Hit`s of the report held at the call's end, `held`, on to the next call.
    pub(crate) fn put_held_hits(&self, held: HeldCarry) {
        *self.held.lock().expect("the held report's Hits") = held;
    }
}
