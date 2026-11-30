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

use std::collections::{HashMap, HashSet};
use std::hash::{DefaultHasher, Hash, Hasher};
use std::sync::Mutex;

use super::defline_set::scope_keys;
use super::label;
use super::model::ParsedSeqId;
// The scope's keys moved to `seqid::relation`, the owner of the relations between Seq-ids; their
// callers keep this path.
pub(crate) use super::relation::{
    kind_keys, match_form, name_held_keys, name_keys, scope_finds, version_key, version_keys,
    weak_keys, ScopeIndex, MATCH_FORMS_ACCESSION, MATCH_FORMS_PDB,
};

/// What tells a record from another of the same ids, taken while it is read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RecordMark {
    /// Of its molecule, its defline as written (the archive shows the query's for both: `>a` and
    /// `>lcl|a` are one id, not one record) and its letters in upper case (`U` as `T` in a
    /// nucleotide record: NCBI's packed letters do not tell them apart).
    digest: u64,
    /// Whether it has lower-case letters.
    lowercase: bool,
}

impl RecordMark {
    /// The mark of the record with the defline `defline`, whose letters are `letters` in upper case
    /// and `gaps` (position, length) between them.
    pub fn new(
        defline: &[u8],
        protein: bool,
        letters: &[u8],
        gaps: impl Iterator<Item = (u32, u32)>,
        lowercase: bool,
    ) -> Self {
        let mut hasher = DefaultHasher::new();
        protein.hash(&mut hasher);
        defline.hash(&mut hasher);
        for gap in gaps {
            gap.hash(&mut hasher);
        }
        // `write` takes the bytes as one stream, in any pieces.
        let mut piece = [0u8; 4096];
        for part in letters.chunks(piece.len()) {
            for (out, &letter) in piece.iter_mut().zip(part) {
                *out = if letter == b'U' && !protein {
                    b'T'
                } else {
                    letter
                };
            }
            hasher.write(&piece[..part.len()]);
        }
        Self {
            digest: hasher.finish(),
            lowercase,
        }
    }
}

/// A record that a reader of the other role has read too.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SharedRecord {
    /// Whether one of the two copies has lower-case letters.
    pub lowercase: bool,
}

/// The ids of the records of one role (`IdScope::add_record`).
#[derive(Clone, Debug, Default)]
struct RoleIds {
    /// By `scope_keys`. A record without a mark is never one record with another: BLASTX's, whose
    /// reader takes none, and a record whose id is generated or local `Subject_N`, which the
    /// reports show another way.
    own: HashMap<u64, Option<RecordMark>>,
    /// The queries' `kind_keys`, the subjects' `weak_keys`: a subject's id matches a query's
    /// weakly where they share one.
    weak: HashSet<u64>,
    /// The queries' `weak_keys`, the subjects' `kind_keys`: a query's id matches a subject's
    /// weakly where they share one (`IdScope::add_record`, BLASTX and TBLASTN).
    back: HashSet<u64>,
}

/// The ids of the records that the readers of one search have read (`IdScope::add_record`).
#[derive(Debug, Default)]
pub struct IdScope {
    /// The queries', the subjects'.
    records: Mutex<[RoleIds; 2]>,
}

impl IdScope {
    /// A scope with the ids added so far, for a read that the search repeats later (BLASTX's reads
    /// of the query file before the search): it refuses the record the search will refuse and
    /// leaves this scope as it is.
    pub fn copy(&self) -> Self {
        let records = self
            .records
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        Self {
            records: Mutex::new(records.clone()),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (`x_GetSeqMatch`: the
    // id itself, else `GetMatchingHandles` with `eAllowWeakMatch`)
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:256-259 and 1355-1393 (GenBank,
    // EMBL and DDBJ share one tree, whose match by name does not test the choice)
    /// LOSAT's refusal of a record with the ids `ids` and the mark `mark` when NCBI's scope finds a
    /// subject as a query and they are not the same record; else that record, if there is one. Adds
    /// the ids. NCBI looks a subject's id up among the queries first: a query with that id itself
    /// (`scope_keys`), else one that the id matches weakly (`weak_keys` against `kind_keys`: an
    /// accession without a version finds its versions, a name its ids by NCBI's rule of
    /// accessions and releases, in any of GenBank, EMBL and DDBJ). So `-subject` `emb||LOCUSY` shows
    /// as the query `gb||LOCUSY`, and `ref|NP_1.1|` as itself beside the query `ref|NP_1|` (probe
    /// of review 1 of line RG-X item X7-1w, P1e6, P5, N1 and S2). A query is found as itself.
    /// BLASTX and TBLASTN, whose query and subjects are of two molecule types, also stop where a
    /// query's id matches a subject's weakly: NCBI BLAST+ 2.17.0 ends `ref|NP_1|` beside
    /// `-subject` `ref|NP_1.1|` (and the reverse) with the C++ exception "Segment lengths in
    /// std-seg alignment are inconsistent with sequence types" (rc 255; probe of fix round 1 of
    /// X7-1w, fix1/tr), where BLASTN and TBLASTX show each record as itself.
    pub fn add_record(
        &self,
        ids: &[ParsedSeqId],
        mark: Option<RecordMark>,
        role: &str,
        program: &str,
    ) -> anyhow::Result<Option<SharedRecord>> {
        let mut records = self
            .records
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        let [queries, subjects] = &mut *records;
        let query = role == "query";
        let (own, other) = if query {
            (queries, subjects)
        } else {
            (subjects, queries)
        };
        let two_molecules = matches!(program, "BLASTX" | "TBLASTN");
        let mut shared = None;
        let (mut keys, mut weak, mut back) = (Vec::new(), Vec::new(), Vec::new());
        for id in ids {
            keys.clear();
            weak.clear();
            back.clear();
            scope_keys(id, &mut keys);
            if query {
                kind_keys(id, &mut weak);
                weak_keys(id, &mut back);
            } else {
                weak_keys(id, &mut weak);
                kind_keys(id, &mut back);
            }
            let found = keys.iter().find_map(|key| other.own.get(key));
            // Found weakly, the subject shows with the query's other id, whatever the record.
            let weakly = found.is_none() && weak.iter().any(|key| other.weak.contains(key));
            if two_molecules
                && found.is_none()
                && !weakly
                && back.iter().any(|key| other.back.contains(key))
            {
                let mut fasta = Vec::new();
                label::fasta(id, &mut fasta);
                anyhow::bail!(
                    "a query and a subject record have the Seq-id {} under -parse_deflines, one \
                     matching the other's (NCBI BLAST+ stops with an error); this is not \
                     supported by LOSAT's {program}",
                    String::from_utf8_lossy(&fasta)
                );
            }
            if found.is_some() || weakly {
                let copy = found
                    .copied()
                    .flatten()
                    .zip(mark)
                    .filter(|(theirs, mine)| theirs.digest == mine.digest);
                let Some((theirs, mine)) = copy else {
                    let mut fasta = Vec::new();
                    label::fasta(id, &mut fasta);
                    anyhow::bail!(
                        "a query and a subject record have the Seq-id {} under -parse_deflines \
                         (NCBI BLAST+ shows them as one sequence); this is not supported by \
                         LOSAT's {program}",
                        String::from_utf8_lossy(&fasta)
                    );
                };
                shared = Some(SharedRecord {
                    lowercase: theirs.lowercase || mine.lowercase,
                });
            }
            own.own.extend(keys.iter().map(|&key| (key, mark)));
            own.weak.extend(weak.iter().copied());
            own.back.extend(back.iter().copied());
        }
        Ok(shared)
    }
}
