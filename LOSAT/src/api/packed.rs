//! Nucleotide records that a library caller holds with packed letters ([`PackedRecords`]), for
//! blastn: about a quarter of a byte per base where the records of
//! [`read_fasta`](super::read_fasta) hold one.
//!
//! No NCBI counterpart: the form of the caller's records in memory. A search of packed records
//! writes what the search of the same records with their letters writes.

use super::error::{input_bytes, Error};
use super::input::{reader_config, Inputs, Role};
use super::program::Program;
use super::search::Search;
use crate::blastinput::fasta_reader::{
    read_subjects_map, FastaInputSource, FastaRecord, ReaderConfig, RecordSource,
};
use crate::core::blast_encoding::iupacna_to_ncbi4na;
use crate::sequence::packed_subject::PackedNucleotide;

/// Nucleotide records with packed letters, for a blastn search ([`Inputs::packed`],
/// [`Inputs::packed_database`]): two bits per base, and the runs of ambiguity codes and of
/// lower-case letters beside them. A search borrows the records and changes nothing in them, so
/// one set can be the queries of one search and the subjects of another, or both of one search,
/// and can serve searches on several threads at the same time.
///
/// The letters of a query batch are unpacked for the batch's search; those of the subjects are
/// unpacked where the search and the reports read them. Under `-query_loc` or `-subject_loc` the
/// search holds the letters of that input until it ends.
///
/// [`Inputs::packed`]: super::Inputs::packed
/// [`Inputs::packed_database`]: super::Inputs::packed_database
#[derive(Clone, Debug, Default)]
pub struct PackedRecords {
    /// The records without their letters. A record of `read` has the local ID of the subject
    /// reader, which the engine reads from here; the ID it has as a query is made from its place
    /// (`PackedSide::query_id`).
    records: Vec<FastaRecord>,
    /// The letters of each record.
    letters: Vec<PackedNucleotide>,
    /// How many records come from `read`: the first ones, whose local IDs the reader made. The
    /// records after them are pushed ones, with the caller's.
    read: usize,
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
        let mut source = FastaInputSource::from_bytes(bytes, config);
        let mut set = Self::default();
        read_subjects_map(&mut source, None, &mut |_| Ok(()), |mut record| {
            // The reader gives only letters that pack, at most as many as a record can hold.
            let letters = PackedNucleotide::from_subject_letters(&record.sequence)
                .ok_or_else(|| anyhow::Error::msg(unpackable(&record)))?;
            record.sequence = Vec::new();
            drop_plain_source(&mut record);
            set.records.push(record);
            set.letters.push(letters);
            Ok(())
        })
        .map_err(|error| Error::Input(input_bytes(&error)))?;
        set.records.shrink_to_fit();
        set.letters.shrink_to_fit();
        set.read = set.records.len();
        Ok(set)
    }

    /// Adds `record` at the end and packs its letters. The record keeps its local ID in both
    /// roles, as with [`Inputs::new`](super::Inputs::new).
    ///
    /// Refused (`Error::Input`, naming the record), with the set as it was: a record with a byte
    /// that is no IUPAC nucleotide letter or `-` (`U` too, which the readers write as `T`), and a
    /// record read under `-parse_deflines`.
    pub fn push(&mut self, mut record: FastaRecord) -> Result<(), Error> {
        if record.believed().is_some() {
            return Err(Error::Input(
                format!(
                    "The record {} was read under -parse_deflines, which packed records do not take",
                    record.local_id
                )
                .into(),
            ));
        }
        let letters = PackedNucleotide::from_subject_letters(&record.sequence)
            .ok_or_else(|| Error::Input(unpackable(&record).into()))?;
        record.sequence = Vec::new();
        self.records.push(record);
        self.letters.push(letters);
        Ok(())
    }

    /// The number of records.
    pub fn len(&self) -> usize {
        self.records.len()
    }

    /// Whether the set has no record.
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    /// The records without their letters (`Inputs::query`, `Inputs::subject`).
    pub(super) fn records(&self) -> &[FastaRecord] {
        &self.records
    }

    /// What the search reads of the set beside `records`.
    pub(super) fn side(&self) -> PackedSide<'_> {
        PackedSide {
            letters: &self.letters,
            read: self.read,
        }
    }
}

/// Refuses packed records for a program other than blastn.
pub(super) fn blastn_only(program: Program) -> Result<(), Error> {
    if program == Program::Blastn {
        return Ok(());
    }
    Err(Error::Argv(
        format!(
            "Packed records are for blastn searches, not for {}",
            program.name()
        )
        .into(),
    ))
}

/// Refuses packed records (`Error::Argv`) for a program other than blastn, and in a call that
/// hands over records (`gives_records`: `run_collect`, `run_batches`), which reads the letters and
/// the IDs of the input records. Every call checks this before its start, which opens files.
pub(super) fn check_call(
    search: &Search,
    inputs: Inputs<'_>,
    gives_records: bool,
) -> Result<(), Error> {
    if inputs.packed.is_none() {
        return Ok(());
    }
    blastn_only(search.program())?;
    if gives_records {
        return Err(Error::Argv(
            "run_collect and run_batches do not take packed records: `run` and `run_to_file` do"
                .into(),
        ));
    }
    Ok(())
}

/// The refusal of `record`, whose letters the packed form cannot hold: its first such letter.
fn unpackable(record: &FastaRecord) -> String {
    let id = &record.local_id;
    let held = |&letter: &u8| iupacna_to_ncbi4na(letter).is_some();
    match record.sequence.iter().position(|letter| !held(letter)) {
        Some(at) => {
            let letter = record.sequence[at];
            let hint = if letter.eq_ignore_ascii_case(&b'U') {
                " (write U as T, as read_fasta does)"
            } else {
                ""
            };
            format!(
                "The record {id} holds '{}' at position {}, which packed records cannot hold{hint}",
                letter.escape_ascii(),
                at + 1
            )
        }
        None => format!("The record {id} is too long for packed records"),
    }
}

/// The defline that the archive (outfmt 11) writes for a record whose defline was not kept: `>`
/// and the title.
fn plain_defline(title: &[u8]) -> Vec<u8> {
    [b">", title].concat()
}

/// Drops the source of a record that `read` gives where it holds only the defline that the title
/// gives again, so that the usual record holds nothing for the archive. The other deflines
/// stay: further white space, control bytes, and the empty one of a first record without a `>`
/// line.
fn drop_plain_source(record: &mut FastaRecord) {
    let plain = record.source.as_ref().is_some_and(|source| {
        source.uncut.is_none()
            && source.believed.is_none()
            && (source.cut_from, source.uncut_length) == (0, 0)
            && source.defline.strip_prefix(b">") == Some(record.title.as_slice())
    });
    if plain {
        record.source = None;
    }
}

/// The packed letters of the query and the subject records of an [`Inputs`](super::Inputs). The
/// side of an input that holds its letters in its records, or that has none (a database), is `None`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct PackedSides<'a> {
    pub(crate) query: Option<PackedSide<'a>>,
    pub(crate) subject: Option<PackedSide<'a>>,
}

/// The packed letters of the records of one input, one per record, whose `sequence` is empty.
#[derive(Clone, Copy, Debug)]
pub(crate) struct PackedSide<'a> {
    pub(crate) letters: &'a [PackedNucleotide],
    /// How many records, from the first, have the local IDs of a reader (`PackedRecords::read`).
    read: usize,
}

impl PackedSide<'_> {
    /// Whether the set holds a pushed record, which keeps its caller's local ID.
    pub(crate) fn has_pushed(&self) -> bool {
        self.read < self.letters.len()
    }

    /// The local ID that `record`, record `ordinal` of the set, has as a query: `Query_N` for a
    /// record that the reader read, which holds the ID it has as a subject, and a pushed record's
    /// own.
    pub(crate) fn query_id(&self, ordinal: usize, record: &FastaRecord) -> String {
        if ordinal < self.read {
            let prefix = ReaderConfig::query("BLASTN", false, true).id_prefix;
            format!("{prefix}{}", ordinal + 1)
        } else {
            record.local_id.clone()
        }
    }

    /// `records`, the records of the side, with their letters, as the reader of `role` gives them:
    /// for a search that reads the records of the run at once (`-query_loc` and `-subject_loc`,
    /// which cut them; the subjects of the archive). The defline is there again, because a cut
    /// keeps the whole letters for the archive with it (`FastaRecord::cut`).
    pub(crate) fn unpacked(&self, records: &[FastaRecord], role: Role) -> Vec<FastaRecord> {
        let with_letters = |(ordinal, record): (usize, &FastaRecord)| {
            let mut record = record.clone();
            if role == Role::Query {
                record.local_id = self.query_id(ordinal, &record);
            }
            self.letters[ordinal].ascii_into(&mut record.sequence);
            if ordinal < self.read && record.source.is_none() {
                record.source = Some(Box::new(RecordSource {
                    defline: plain_defline(&record.title),
                    uncut: None,
                    believed: None,
                    cut_from: 0,
                    uncut_length: 0,
                }));
            }
            record
        };
        records.iter().enumerate().map(with_letters).collect()
    }
}

#[cfg(test)]
#[path = "packed_tests.rs"]
mod tests;
