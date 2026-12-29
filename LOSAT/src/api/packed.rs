//! PROTOTYPE, not a part of the public API: FASTA records that a library caller holds with packed
//! letters, and the search of two such sets. It exists to measure the memory and the time of this
//! form against the records of [`read_fasta`](super::read_fasta), which hold one byte per letter.
//! It may change or go away without notice.
//!
//! [`PackedFasta::read`] packs the letters of each record as soon as it has read the record. A
//! search borrows its sets and changes nothing in them, so one set can be the query of one search
//! and the subject of another, and it can serve any number of searches.
//!
//! [`run_packed`] takes blastn and writes `-outfmt 6`. The report and the diagnostics are those of
//! [`run`](super::run()) with the records of `read_fasta`, byte for byte. The preliminary stage and
//! the traceback read the packed subjects as the command line's search does. The batch loop makes
//! the letters of a query batch when it takes the batch and drops them after their last reader.

use std::io::Write;

use super::error::{input_bytes, Error};
use super::input::{reader_config, Inputs, RecordFiles, Role};
use super::program::Program;
use super::run::run;
use super::search::Search;
use crate::algorithm::blastn::x_subject_store::x_read_subject_stores;
use crate::blastinput::fasta_reader::{FastaInputSource, FastaRecord};
use crate::cli::Commands;
use crate::sequence::packed_subject::PackedNucleotide;

/// The nucleotide records of a FASTA input with their letters packed: two bits per base, the runs
/// of ambiguity codes and the lower-case intervals.
#[derive(Debug)]
pub struct PackedFasta {
    /// The records without letters. Their local IDs are those of the subject reader; a search
    /// makes the IDs of its queries itself.
    records: Vec<FastaRecord>,
    /// The letters of each record.
    letters: Vec<PackedNucleotide>,
}

impl PackedFasta {
    /// Reads every record of the nucleotide FASTA `bytes`, for either role of a search without
    /// `-parse_deflines`. The records hold no defline of the BLAST archive. A record that cannot
    /// be packed is an error (`Error::Input`).
    pub fn read(bytes: &[u8]) -> Result<Self, Error> {
        let files = Some(RecordFiles::default());
        let config = reader_config(Program::Blastn, Role::Subject, files, true);
        let mut source = FastaInputSource::from_bytes(bytes, config);
        // Each record keeps its messages, which the search writes.
        let read = x_read_subject_stores(&mut source, &mut |_| Ok(()));
        match read.map_err(|error| Error::Input(input_bytes(&error)))? {
            (records, Some(letters)) => Ok(Self { records, letters }),
            (_, None) => Err(Error::Input(
                "a record holds a byte that LOSAT cannot pack as a nucleotide".into(),
            )),
        }
    }
}

/// The packed letters of the query and the subject records of an [`Inputs`], one per record.
#[derive(Clone, Copy, Debug)]
pub(crate) struct PackedSides<'a> {
    pub(crate) query: &'a [PackedNucleotide],
    pub(crate) subject: &'a [PackedNucleotide],
}

/// Runs the blastn search `search` of `query` against `subject` as [`run`](super::run()) does, with
/// the `-outfmt 6` report into `report`. Refused (`Error::Argv`): another program, and the options
/// `-parse_deflines`, `-query_loc` and `-subject_loc`.
pub fn run_packed(
    search: &Search,
    query: &PackedFasta,
    subject: &PackedFasta,
    report: &mut (dyn Write + Send),
    diagnostics: &mut (dyn Write + Send),
) -> Result<(), Error> {
    let Commands::Blastn(args) = search.any_subject() else {
        return Err(Error::Argv("packed inputs are for blastn only".into()));
    };
    let refused = [
        ("-parse_deflines", args.parse_deflines),
        ("-query_loc", args.query_loc.is_some()),
        ("-subject_loc", args.subject_loc.is_some()),
    ];
    if let Some((option, _)) = refused.iter().find(|(_, given)| *given) {
        return Err(Error::Argv(
            format!("{option} is not supported with packed inputs").into(),
        ));
    }
    let inputs = Inputs {
        packed: Some(PackedSides {
            query: &query.letters,
            subject: &subject.letters,
        }),
        ..Inputs::new(&query.records, &subject.records)
    };
    run(search, inputs, &mut [("6", report)], diagnostics)
}

#[cfg(test)]
#[path = "packed_tests.rs"]
mod tests;
