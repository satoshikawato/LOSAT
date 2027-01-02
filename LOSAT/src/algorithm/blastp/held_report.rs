//! What the report calls of psiblast's and deltablast's rounds hand from call to call for the XML2
//! and JSON documents (outfmt 13 to 16) of a database search ([`HeldCarries`]): NCBI holds a
//! query's report, all its rounds, until the next query's first result arrives or the epilog, and
//! loads each `Hit`'s subject there. Each round's `Search` is written at its round, as each `Hit`
//! shows the sequence that it is aligned to; the document holds the bytes, and the texts of the
//! `Hit`s' loads come where NCBI makes the report.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2203-2216

use crate::report::db_subject::HeldHit;

/// The states of the documents, and the `-db` `Hit`s of the report that the calls before hold, in
/// the order of the report (not a domain section's, whose loads write no text).
#[derive(Default)]
pub(crate) struct HeldCarries {
    pub xml2: crate::report::blast_xml2::Xml2Carries,
    hits: std::sync::Mutex<Vec<HeldHit>>,
}

impl HeldCarries {
    fn lock(&self) -> std::sync::MutexGuard<'_, Vec<HeldHit>> {
        self.hits.lock().expect("the held report's Hits")
    }

    /// The `Hit`s of the held report that the calls before handed on, leaving none.
    pub(crate) fn take_hits(&self) -> Vec<HeldHit> {
        std::mem::take(&mut *self.lock())
    }

    /// The `Hit`s of the held report, which stay.
    pub(crate) fn hits(&self) -> Vec<HeldHit> {
        self.lock().clone()
    }

    /// Hands the `Hit`s of the held report on to the next call, or to the epilog.
    pub(crate) fn put_hits(&self, hits: Vec<HeldHit>) {
        *self.lock() = hits;
    }
}
