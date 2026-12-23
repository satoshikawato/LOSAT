//! The Seq-ids of the queries and subjects of one search under `-parse_deflines`, which NCBI keeps
//! in one scope: it finds a sequence again by its id, so a query and a subject with one id show as
//! one sequence (`dropin-survey-20261029/DI7/DECISIONS.md` 8, 12). A database sequence with the id
//! of a query, which shows as that query, is the query batches' (`query_batch::QueryScopes`):
//! against a database NCBI empties the scope after each batch.
//!
//! A record given as both query and subject (its defline and letters: `RecordMark`) is one
//! sequence to the scope too, and the reports are those of two records, except where outfmt 0
//! draws its masks (`DECISIONS.md` 15, 19). A record of a nucleotide and of a protein reader never
//! is one record: NCBI stops with an exception when it reports such a hit (`eBadAlignment`).

use rustc_hash::{FxHashMap, FxHashSet};
use std::hash::{DefaultHasher, Hash, Hasher};
use std::num::NonZeroU64;
use std::sync::Mutex;

use super::defline_set::scope_keys;
use super::label;
use super::model::ParsedSeqId;

// The scope's keys moved to `seqid::relation`, the owner of the relations between Seq-ids; their
// callers keep this path.
pub(crate) use super::relation::{
    kind_keys, match_form, name_kind_bit, name_other_kind_keys, version_key, version_keys,
    weak_keys, weak_match_choice, Finds, ScopeIndex, MATCH_FORMS_ACCESSION, MATCH_FORMS_PDB,
};

/// What tells a record from another of the same ids, taken while it is read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RecordMark {
    /// Of its molecule, its defline as written (the archive shows the query's for both: `>a` and
    /// `>lcl|a` are one id, not one record) and its letters in upper case (`U` as `T` in a
    /// nucleotide record: NCBI's packed letters do not tell them apart; a gap line as its run of
    /// `N` or `X`: NCBI's reader makes it one). Non-zero so `Option<RecordMark>` stays 8 bytes.
    digest: NonZeroU64,
}

impl RecordMark {
    fn finish(hasher: DefaultHasher) -> Self {
        Self {
            digest: NonZeroU64::new(hasher.finish() | 1).expect("low bit is set"),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:1351-1448 (`AssembleSeq`
    // without `fParseGaps`: each gap a run of `N` or `X` among the letters)
    /// The mark of the record with the defline `defline`, whose letters are `letters` (in upper
    /// case: the mark takes them so, without a copy) with the gaps `gaps` (position in `letters`,
    /// length; ascending) among them, each as the run of `N` (`X` in a protein record) that the
    /// record's letters hold (`FastaReader::assemble_seq`).
    ///
    /// Used by [`IdScope`] for query-vs-subject sharing in `-subject` searches: a query and a
    /// subject record are one record only where their raw deflines match too (for example
    /// `>lcl|q1 t` and `>q1 t` differ in the archive's `CFastaReader` `DefLine` user object), so the
    /// mark holds the defline as written with the letters. A gap line (`>?5`) and the run it makes
    /// written as letters are one record's letters: NCBI's reader makes the one the other, and
    /// NCBI BLAST+ 2.17.0 writes the same bytes for both, its archive's included (line RG-XT item
    /// lib-two-read-tx-anchored, fix round 1, probe LTRC), so the mark holds no place of a gap,
    /// and a record read again from its letters (`api::run::call_reading`) has its reading's mark.
    pub fn new(
        defline: &[u8],
        protein: bool,
        letters: &[u8],
        gaps: impl Iterator<Item = (u32, u32)>,
    ) -> Self {
        let mut hasher = DefaultHasher::new();
        protein.hash(&mut hasher);
        defline.hash(&mut hasher);
        // `write` takes the bytes as one stream, in any pieces.
        let mut piece = [0u8; 4096];
        let mut from = 0;
        for (position, length) in gaps {
            let to = (position as usize).clamp(from, letters.len());
            Self::write_letters(&mut hasher, &mut piece, &letters[from..to], protein);
            Self::write_gap(&mut hasher, &mut piece, length, protein);
            from = to;
        }
        Self::write_letters(&mut hasher, &mut piece, &letters[from..], protein);
        Self::finish(hasher)
    }

    /// `letters` to the mark's stream, in upper case (a nucleotide record's `U` as `T`).
    #[inline]
    fn write_letters(
        hasher: &mut DefaultHasher,
        piece: &mut [u8; 4096],
        letters: &[u8],
        protein: bool,
    ) {
        for part in letters.chunks(piece.len()) {
            for (out, &letter) in piece.iter_mut().zip(part) {
                let letter = letter.to_ascii_uppercase();
                *out = if letter == b'U' && !protein {
                    b'T'
                } else {
                    letter
                };
            }
            hasher.write(&piece[..part.len()]);
        }
    }

    /// A gap of `length` letters to the mark's stream: its run of `N` (`X` in a protein record).
    #[cold]
    #[inline(never)]
    fn write_gap(hasher: &mut DefaultHasher, piece: &mut [u8; 4096], length: u32, protein: bool) {
        let letter = if protein { b'X' } else { b'N' };
        let mut left = length as usize;
        while left > 0 {
            let part = left.min(piece.len());
            piece[..part].fill(letter);
            hasher.write(&piece[..part]);
            left -= part;
        }
    }
}

/// A record that a reader of the other role has read too.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SharedRecord;

/// What NCBI's scope finds for a record that a reader adds to the search's ids
/// (`IdScope::add_record`) or that the search asks about (`IdScope::collision`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Collision {
    /// No record of the other role has one of its ids.
    None,
    /// The record is one that a reader of the other role has read too (its mark is that
    /// record's): one record, reported as two (`DECISIONS.md` 15, 19).
    Shared(SharedRecord),
    /// The scope finds a record of the other role for it that is not the same record (or finds it
    /// weakly): the ids of the record from `id` on (`id`: the index in its ids of the first such
    /// id, the one LOSAT's refusal names, `subject_find_refusal`).
    Differs { id: usize },
}

/// LOSAT's refusal of a query and a subject record with the Seq-id `id` under `-parse_deflines`
/// that NCBI's scope finds as one sequence, in `program`'s words (BLASTX and TBLASTN, whose query
/// and subjects are of two molecule types, with their own): the one text of every such refusal,
/// at the resolution of a batch's finds (`query_batch::SubjectFinds::resolve`), at the report
/// (`report::query_bioseq::check` with `Named::Record`), and where a search writes no such find:
/// the PSSM's query (`pssm_search::PsiSearch::query_record_in`) and the library's records that
/// left the scope of their reading (`api::read_inputs`, `api::run::check_inputs`).
pub fn subject_find_refusal(id: &ParsedSeqId, program: &str) -> anyhow::Error {
    let mut fasta = Vec::new();
    label::fasta(id, &mut fasta);
    let ncbi = if matches!(program, "BLASTX" | "TBLASTN") {
        "NCBI BLAST+ finds the subject as the query, of the other molecule type"
    } else {
        "NCBI BLAST+ shows them as one sequence"
    };
    anyhow::anyhow!(
        "a query and a subject record have the Seq-id {} under -parse_deflines \
         ({ncbi}); this is not supported by LOSAT's {program}",
        String::from_utf8_lossy(&fasta)
    )
}

/// The ids of the records of one role (`IdScope::add_record`).
#[derive(Clone, Debug, Default)]
struct RoleIds {
    /// By `scope_keys`. A record without a mark is never one record with another: BLASTX's, whose
    /// reader takes none, and a record whose id is generated or local `Subject_N`, which the
    /// reports show another way.
    own: FxHashMap<u64, Option<RecordMark>>,
    /// The queries' `kind_keys`, the subjects' `weak_keys`: a subject's id matches a query's
    /// weakly where they share one.
    weak: FxHashSet<u64>,
}

/// The ids of the records that the readers of one search have read (`IdScope::add_record`).
#[derive(Debug, Default)]
pub struct IdScope {
    records: Mutex<Records>,
}

/// What `IdScope` holds.
#[derive(Clone, Debug, Default)]
struct Records {
    /// The queries', the subjects'.
    roles: [RoleIds; 2],
    /// Whether a record was added that the scope finds as another record of the other role
    /// (`Collision::Differs`), so the search resolves its finds (`IdScope::differs`). Sticky.
    differs: bool,
}

impl IdScope {
    /// A scope of a search, which keeps the records it finds as records of the other role
    /// (`differs`) and resolves them after its reads (line RG-XT item X7-6).
    pub fn new() -> Self {
        Self::default()
    }

    /// Whether a record added to this scope was found as another record of the other role
    /// (`Collision::Differs`): the search then resolves its finds
    /// (`query_batch::SubjectFinds::resolve`); none in an ordinary run.
    pub fn differs(&self) -> bool {
        self.lock().differs
    }

    fn lock(&self) -> std::sync::MutexGuard<'_, Records> {
        self.records
            .lock()
            .unwrap_or_else(|error| error.into_inner())
    }

    /// A scope with the ids added so far, for a read that the search repeats later (BLASTX's reads
    /// of the query file before the search): it finds what the search will find and leaves this
    /// scope as it is.
    pub fn copy(&self) -> Self {
        Self {
            records: Mutex::new(self.lock().clone()),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (`x_GetSeqMatch`: the
    // id itself, else `GetMatchingHandles` with `eAllowWeakMatch`)
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:256-259 and 1355-1393 (GenBank,
    // EMBL and DDBJ share one tree, whose match by name does not test the choice; a `pir` or `prf`
    // accession alone finds a name with nothing else, `eOnlyName`, 1385-1390 and 1480-1487)
    /// What NCBI's scope finds for a record with the ids `ids` and the mark `mark` among the records
    /// of the other role (`Collision`), and adds the ids. A record that it finds as another record
    /// (`Collision::Differs`) is kept, and the search resolves it (`differs`, line RG-XT item X7-6):
    /// it writes the find or refuses it (`subject_find_refusal`). NCBI looks a subject's id up
    /// among the queries first: a query with that id itself (`scope_keys`), else one that the id
    /// matches weakly (`weak_keys` against `kind_keys`: an
    /// accession without a version finds its versions, a name its ids by NCBI's rule of
    /// accessions and releases, in any of GenBank, EMBL and DDBJ, and a `pir` or `prf` accession
    /// alone a query's name with nothing else). So `-subject` `emb||LOCUSY` shows as the query
    /// `gb||LOCUSY`, `pir|KCPIR7|` as the query `gb||KCPIR7` (not `sp||KCPIR7`, whose release
    /// NCBI's reader sets; line RG-XT probe x72l), and `ref|NP_1.1|` as itself beside the query
    /// `ref|NP_1|` (probe of review 1 of line RG-X item X7-1w, P1e6, P5, N1 and S2). A query is
    /// found as itself. The order of the readers does not change it (`pssm_search` reads the
    /// subjects first): each role keeps the keys that the other role's lookups ask (`RoleIds`).
    /// BLASTX and TBLASTN, whose query and subjects are of two molecule types, refuse such a pair
    /// with their own text where they do not write it: NCBI BLAST+ 2.17.0 shows the subject as the
    /// query, or stops with one of several C++ exceptions or an engine error, by the formats and
    /// the batches (probes fw and fs of fix round 2 of X7-1w). A pair that the scope does not find
    /// runs, though its ids `CSeq_id::Match` (the query `ref|NP_1|` beside `-subject`
    /// `ref|NP_1.1|`, which the scope finds the other way round; `tr||N` beside `sp||N`); where an
    /// alignment's remap takes them for one sequence, it stops there
    /// (`serial::seqalign::subject_remap_stop`).
    pub fn add_record(
        &self,
        ids: &[ParsedSeqId],
        mark: Option<RecordMark>,
        role: &str,
    ) -> Collision {
        let mut records = self.lock();
        let query = role == "query";
        let Records {
            roles: [queries, subjects],
            differs,
        } = &mut *records;
        let (own, other) = if query {
            (queries, subjects)
        } else {
            (subjects, queries)
        };
        let mut collision = Collision::None;
        let (mut keys, mut weak) = (Vec::new(), Vec::new());
        for (index, id) in ids.iter().enumerate() {
            Self::keys_of(id, query, (&mut keys, &mut weak));
            collision = Self::met(collision, index, other, (&keys, &weak), Some(mark));
            if let Collision::Differs { .. } = collision {
                *differs = true;
            }
            for &key in &keys {
                own.own.entry(key).or_insert(mark);
            }
            own.weak.extend(weak.iter().copied());
        }
        collision
    }

    /// What NCBI's scope finds for a record with the ids `ids` of the role `role` that was added
    /// to this scope (`add_record`; its mark is the one it was added with) among the records of
    /// the other role, as `add_record` answered or would answer now, adding nothing: whether it
    /// is a record that the scope finds as another one (`Collision::Differs`), not the same record
    /// (`Collision::Shared`), the read-only test of `query_batch::SubjectFinds::resolve`.
    pub fn collision(&self, ids: &[ParsedSeqId], role: &str) -> Collision {
        let records = self.lock();
        let query = role == "query";
        let [queries, subjects] = &records.roles;
        let (own, other) = if query {
            (queries, subjects)
        } else {
            (subjects, queries)
        };
        let mut collision = Collision::None;
        let (mut keys, mut weak) = (Vec::new(), Vec::new());
        for (index, id) in ids.iter().enumerate() {
            Self::keys_of(id, query, (&mut keys, &mut weak));
            let mark = keys.iter().find_map(|key| own.own.get(key)).copied();
            collision = Self::met(collision, index, other, (&keys, &weak), mark);
        }
        collision
    }

    /// The scope's own keys (`keys`) and the weak keys (`weak`) of the id `id` of a query (`query`)
    /// or a subject record.
    fn keys_of(id: &ParsedSeqId, query: bool, (keys, weak): (&mut Vec<u64>, &mut Vec<u64>)) {
        keys.clear();
        weak.clear();
        scope_keys(id, keys);
        if query {
            kind_keys(id, weak);
        } else {
            weak_keys(id, weak);
        }
    }

    /// `collision` after the record's id `index`, whose keys are `keys` and `weak`, is looked up
    /// among the records of the other role (`other`), for a record with the mark `mark` (`None`:
    /// unknown, a record that differs).
    fn met(
        collision: Collision,
        index: usize,
        other: &RoleIds,
        (keys, weak): (&[u64], &[u64]),
        mark: Option<Option<RecordMark>>,
    ) -> Collision {
        let found = keys.iter().find_map(|key| other.own.get(key));
        // Found weakly, the subject shows with the query's other id, whatever the record.
        let weakly = found.is_none() && weak.iter().any(|key| other.weak.contains(key));
        match collision {
            Collision::Differs { .. } => collision,
            _ if found.is_none() && !weakly => collision,
            _ => {
                let copy = found
                    .copied()
                    .flatten()
                    .zip(mark.flatten())
                    .is_some_and(|(theirs, mine)| theirs == mine);
                if copy {
                    Collision::Shared(SharedRecord)
                } else {
                    Collision::Differs { id: index }
                }
            }
        }
    }
}
