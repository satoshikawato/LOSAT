//! Nucleotide records with packed letters, which a library caller holds and searches several times
//! (`api::PackedRecords`), in either role: the set, its reading, and what a blastn search reads of
//! it ([`PackedSide`]).
//!
//! No NCBI counterpart: the form of the records in memory.

use super::fasta_reader::{
    read_subjects_map, FastaInputSource, FastaRecord, ReaderConfig, RecordSource,
};
use super::x_packed_subjects::x_packed;
use crate::core::blast_encoding::iupacna_to_ncbi4na;
use crate::sequence::packed_subject::PackedNucleotide;

/// The records of a caller's set and their packed letters.
#[derive(Clone, Debug, Default)]
pub(crate) struct PackedRecordSet {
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

impl PackedRecordSet {
    /// Every record of the FASTA `bytes`, read as subjects under `config`, a nucleotide reader's
    /// that keeps the deflines; the letters of each are packed as soon as it is read.
    pub(crate) fn read(bytes: &[u8], config: ReaderConfig) -> anyhow::Result<Self> {
        let mut source = FastaInputSource::from_bytes(bytes, config);
        let mut set = Self::default();
        read_subjects_map(&mut source, None, &mut |_| Ok(()), |mut record| {
            drop_plain_source(&mut record);
            // The reader gives only letters that pack, at most as many as a record can hold.
            set.pack(record).map_err(anyhow::Error::msg)
        })?;
        set.records.shrink_to_fit();
        set.letters.shrink_to_fit();
        set.read = set.records.len();
        Ok(set)
    }

    /// Adds the caller's `record` at the end. The refusal, which names the record, of one that was
    /// read under `-parse_deflines` or whose letters do not pack; the set is then as it was.
    pub(crate) fn push(&mut self, record: FastaRecord) -> Result<(), String> {
        if record.believed().is_some() {
            return Err(format!(
                "The record {} was read under -parse_deflines, which packed records do not take",
                record.local_id
            ));
        }
        self.pack(record)
    }

    /// Adds `record` with its letters packed.
    fn pack(&mut self, record: FastaRecord) -> Result<(), String> {
        let (record, letters) = x_packed(record);
        self.letters
            .push(letters.ok_or_else(|| unpackable(&record))?);
        self.records.push(record);
        Ok(())
    }

    /// The records without their letters.
    pub(crate) fn records(&self) -> &[FastaRecord] {
        &self.records
    }

    /// What the search reads of the set beside `records`.
    pub(crate) fn side(&self) -> PackedSide<'_> {
        PackedSide {
            letters: &self.letters,
            first: 0,
            read: self.read,
        }
    }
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

/// The packed letters of the query and the subject records of a call. The side of an input that
/// holds its letters in its records, or that has none (a database), is `None`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct PackedSides<'a> {
    pub(crate) query: Option<PackedSide<'a>>,
    pub(crate) subject: Option<PackedSide<'a>>,
}

/// The packed letters of the records of one input, one per record, whose `sequence` is empty: a
/// set's, or those of a run of its records (`batch`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct PackedSide<'a> {
    pub(crate) letters: &'a [PackedNucleotide],
    /// The place of the first record in its set, which numbers the reader's local IDs.
    first: usize,
    /// How many records, from the first, have the local IDs of a reader (`PackedRecordSet::read`).
    read: usize,
}

impl PackedSide<'_> {
    /// The records `range` of the side alone, with the IDs that they have in the whole set.
    pub(crate) fn batch(self, range: std::ops::Range<usize>) -> Self {
        Self {
            first: self.first + range.start,
            read: self.read.min(range.end).saturating_sub(range.start),
            letters: &self.letters[range],
        }
    }

    /// The letters of record `index`; `None` past the last record.
    pub(crate) fn length(&self, index: usize) -> Option<usize> {
        self.letters.get(index).map(PackedNucleotide::len)
    }

    /// Whether the side holds a pushed record, which keeps its caller's local ID.
    pub(crate) fn has_pushed(&self) -> bool {
        self.read < self.letters.len()
    }

    /// The local ID that `record`, record `ordinal` of the side, has as a query: `Query_N` for a
    /// record that the reader read, which holds the ID it has as a subject, and a pushed record's
    /// own.
    pub(crate) fn query_id(&self, ordinal: usize, record: &FastaRecord) -> String {
        if ordinal < self.read {
            let prefix = ReaderConfig::query("BLASTN", false, true).id_prefix;
            format!("{prefix}{}", self.first + ordinal + 1)
        } else {
            record.local_id.clone()
        }
    }

    /// `records`, the query records of the side, with their letters, as the query reader gives
    /// them (`unpacked_subjects`).
    pub(crate) fn unpacked_queries(&self, records: &[FastaRecord]) -> Vec<FastaRecord> {
        let mut queries = self.unpacked_subjects(records);
        for (ordinal, record) in queries.iter_mut().enumerate() {
            record.local_id = self.query_id(ordinal, record);
        }
        queries
    }

    /// `records`, the subject records of the side, with their letters, as the subject reader gives
    /// them: for a search that reads the records of the run at once (`-query_loc` and
    /// `-subject_loc`, which cut them; the subjects of the archive). The defline is there again,
    /// because a cut keeps the whole letters for the archive with it (`FastaRecord::cut`).
    pub(crate) fn unpacked_subjects(&self, records: &[FastaRecord]) -> Vec<FastaRecord> {
        let with_letters = |(ordinal, record): (usize, &FastaRecord)| {
            let mut record = record.clone();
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
