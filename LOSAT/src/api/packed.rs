//! Nucleotide records that a library caller holds with packed letters ([`PackedRecords`]), for
//! blastn: about a quarter of a byte per base where the records of
//! [`read_fasta`](super::read_fasta) hold one.
//!
//! No NCBI counterpart: the form of the caller's records in memory. A search of packed records
//! writes what the search of the same records with their letters writes.

#![warn(missing_docs, unused)]

use super::error::{input_message, Error};
use super::input::{reader_config, Inputs, Role};
use super::program::Program;
use super::search::Search;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::packed_records::PackedRecordSet;

/// Nucleotide records with packed letters, for a blastn search ([`Inputs::packed`],
/// [`Inputs::packed_database`]): two bits per base, and the runs of ambiguity codes and of
/// lower-case letters beside them. A search borrows the records and changes nothing in them, so
/// one set can be the queries of one search and the subjects of another, or both of one search,
/// and can serve searches on several threads at the same time.
///
/// The letters of a query batch are unpacked for the batch's search; those of the subjects are
/// unpacked where the search and the reports read them. Some searches unpack more and hold it
/// until they end:
/// - all queries: [`run_collect`](super::run_collect), a call with several formats of which one
///   shows query letters, `-query_loc` (except with [`run_batches`](super::run_batches)), and
///   `-outfmt 5` against a database when the set holds records added with [`push`](Self::push);
/// - all subjects: `-subject_loc` and `-outfmt 11`.
///
/// [`Inputs::packed`]: super::Inputs::packed
/// [`Inputs::packed_database`]: super::Inputs::packed_database
#[derive(Clone, Debug, Default)]
pub struct PackedRecords {
    set: PackedRecordSet,
}

impl PackedRecords {
    /// A set without records.
    pub fn new() -> Self {
        Self::default()
    }

    /// Reads every record of the nucleotide FASTA `bytes`, as [`read_fasta`](super::read_fasta)
    /// reads it, and packs the letters of each as soon as it has read it.
    ///
    /// The set serves both roles: a record that this function reads has the local ID `Query_N` as a
    /// query and `Subject_N` as a subject, N being its place in the set. A reader error is the
    /// one that `read_fasta` gives for the subject. A program other than blastn is refused
    /// (`Error::Argv`).
    pub fn read(program: Program, bytes: &[u8]) -> Result<Self, Error> {
        blastn_only(program)?;
        // The configuration of `read_fasta`: the formats of the searches are not known here.
        let config = reader_config(program, Role::Subject, None, true);
        PackedRecordSet::read(bytes, config)
            .map(|set| Self { set })
            .map_err(|error| Error::Input(input_message(&error)))
    }

    /// Adds `record` at the end and packs its letters. The record keeps its local ID in both
    /// roles, as with [`Inputs::new`](super::Inputs::new).
    ///
    /// Refused (`Error::Input`, naming the record), with the set as it was: a record with a byte
    /// that is no IUPAC nucleotide letter or `-` (`U` too, which the readers write as `T`), and a
    /// record read under `-parse_deflines`.
    pub fn push(&mut self, record: FastaRecord) -> Result<(), Error> {
        self.set
            .push(record)
            .map_err(|refusal| Error::Input(refusal.into()))
    }

    /// The number of records.
    pub fn len(&self) -> usize {
        self.set.records().len()
    }

    /// Whether the set has no record.
    pub fn is_empty(&self) -> bool {
        self.set.records().is_empty()
    }

    /// The records without their letters and what the search reads beside them (`Inputs::packed`).
    pub(super) fn set(&self) -> &PackedRecordSet {
        &self.set
    }
}

/// Refuses packed records for a program other than blastn.
fn blastn_only(program: Program) -> Result<(), Error> {
    if program == Program::Blastn {
        return Ok(());
    }
    Err(Error::Argv(
        format!(
            "Packed records are for blastn searches, not for {}: read the input with read_fasta and \
             search it with Inputs::new",
            program.name()
        )
        .into(),
    ))
}

/// Refuses packed records (`Error::Argv`) for a program other than blastn. Every call checks this
/// before its start, which opens files.
pub(super) fn check_call(search: &Search, inputs: Inputs<'_>) -> Result<(), Error> {
    match inputs.packed {
        Some(_) => blastn_only(search.program()),
        None => Ok(()),
    }
}

#[cfg(test)]
#[path = "packed_tests.rs"]
mod tests;
