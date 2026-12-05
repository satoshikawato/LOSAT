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
    kind_keys, match_form, name_kind_bit, name_other_kind_keys, scope_finds, version_key,
    version_keys, weak_keys, weak_match_choice, Finds, ScopeIndex, MATCH_FORMS_ACCESSION,
    MATCH_FORMS_PDB,
};

/// What tells a record from another of the same ids, taken while it is read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RecordMark {
    /// Of its molecule, its defline as written (the archive shows the query's for both: `>a` and
    /// `>lcl|a` are one id, not one record) and its letters in upper case (`U` as `T` in a
    /// nucleotide record: NCBI's packed letters do not tell them apart). Non-zero so
    /// `Option<RecordMark>` stays 8 bytes.
    digest: NonZeroU64,
}

impl RecordMark {
    fn finish(hasher: DefaultHasher) -> Self {
        Self {
            digest: NonZeroU64::new(hasher.finish() | 1).expect("low bit is set"),
        }
    }

    /// The mark of the record with the defline `defline`, whose letters are `letters` in upper case
    /// and `gaps` (position, length) between them.
    ///
    /// Used by [`IdScope`] for `-subject` searches (both query-vs-subject sharing and `-subject`
    /// query-repeat checks in BLASTN and BLASTX): stricter than [`RecordMark::of_query`] /
    /// `query_batch::ScopeRecord::same` because query-vs-subject sharing refuses differing raw
    /// deflines (for example `>lcl|q1 t` vs `>q1 t`, which differ in the archive's `CFastaReader`
    /// `DefLine` user object) and reusing this single mark per record avoids a second hash pass or
    /// second map in `-subject` runs.
    pub fn new(
        defline: &[u8],
        protein: bool,
        letters: &[u8],
        gaps: impl Iterator<Item = (u32, u32)>,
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
        Self::finish(hasher)
    }

    /// The mark of a query record from its parsed Seq-ids, title, optional kept defline (non-empty
    /// when `keep_defline` is set, e.g. archive/strategy), and assembled letters (whose `U` is
    /// already `T` and whose gaps are already `N`/`X`; lower-case mask folded to upper case).
    ///
    /// Hashes the exact same fields that `query_batch::ScopeRecord::same` compares directly when
    /// both records are in memory; used only when an earlier record's letters are not in memory
    /// (`-query_loc` cut/skipped records or the retry pass of a streaming `-db -outfmt 5` prescan
    /// after a cross-batch duplicate id is encountered). Unlike [`RecordMark::new`], without
    /// `keep_defline` raw defline bytes are not retained per record, so `>lcl|q1 t` and `>q1 t`
    /// with identical parsed Seq-ids, title, and letters produce the same mark (matching NCBI's
    /// non-archive Bioseq).
    pub(crate) fn of_query(
        ids: &[ParsedSeqId],
        title: &[u8],
        defline: &[u8],
        letters: &[u8],
    ) -> Self {
        let mut hasher = DefaultHasher::new();
        ids.hash(&mut hasher);
        title.hash(&mut hasher);
        defline.hash(&mut hasher);
        letters.len().hash(&mut hasher);
        let mut piece = [0u8; 4096];
        for part in letters.chunks(piece.len()) {
            for (out, &letter) in piece.iter_mut().zip(part) {
                *out = letter.to_ascii_uppercase();
            }
            hasher.write(&piece[..part.len()]);
        }
        Self::finish(hasher)
    }
}

/// A record that a reader of the other role has read too.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SharedRecord;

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
    /// Number of query records added via `add_record` (in reader order, 0-based).
    query_count: usize,
    /// Ordinals of query records whose every `scope_key` was already held by an earlier query
    /// record with the same `Some(RecordMark)`. Empty (no heap allocation) when no query id
    /// repeats.
    query_repeats: FxHashSet<usize>,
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

    /// Whether query record `ordinal` (0-based in reader order) had every `scope_key` already
    /// held by an earlier query record with the same `RecordMark` (`add_record`).
    pub(crate) fn is_exact_query_repeat(&self, ordinal: usize) -> bool {
        let records = self
            .records
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        !records.query_repeats.is_empty() && records.query_repeats.contains(&ordinal)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (`x_GetSeqMatch`: the
    // id itself, else `GetMatchingHandles` with `eAllowWeakMatch`)
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:256-259 and 1355-1393 (GenBank,
    // EMBL and DDBJ share one tree, whose match by name does not test the choice; a `pir` or `prf`
    // accession alone finds a name with nothing else, `eOnlyName`, 1385-1390 and 1480-1487)
    /// LOSAT's refusal of a record with the ids `ids` and the mark `mark` when NCBI's scope finds a
    /// subject as a query and they are not the same record; else that record, if there is one. Adds
    /// the ids. NCBI looks a subject's id up among the queries first: a query with that id itself
    /// (`scope_keys`), else one that the id matches weakly (`weak_keys` against `kind_keys`: an
    /// accession without a version finds its versions, a name its ids by NCBI's rule of
    /// accessions and releases, in any of GenBank, EMBL and DDBJ, and a `pir` or `prf` accession
    /// alone a query's name with nothing else). So `-subject` `emb||LOCUSY` shows as the query
    /// `gb||LOCUSY`, `pir|KCPIR7|` as the query `gb||KCPIR7` (not `sp||KCPIR7`, whose release
    /// NCBI's reader sets; line RG-XT probe x72l), and `ref|NP_1.1|` as itself beside the query
    /// `ref|NP_1|` (probe of review 1 of line RG-X item X7-1w, P1e6, P5, N1 and S2). A query is
    /// found as itself. The order of the readers does not change it (`pssm_search` reads the
    /// subjects first): each role keeps the keys that the other role's lookups ask (`RoleIds`).
    /// BLASTX and TBLASTN, whose query and subjects are of two molecule types, refuse such a pair
    /// with their own text: NCBI BLAST+ 2.17.0 shows the subject as the query, or stops with one
    /// of several C++ exceptions or an engine error, by the formats and the batches (probes fw and
    /// fs of fix round 2 of X7-1w). A pair that the scope does not find runs, though its ids
    /// `CSeq_id::Match` (the query `ref|NP_1|` beside `-subject` `ref|NP_1.1|`, which the scope
    /// finds the other way round; `tr||N` beside `sp||N`); where an alignment's remap takes them for
    /// one sequence, it stops there (`serial::seqalign::subject_remap_stop`).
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
        let Records {
            roles: [queries, subjects],
            query_count,
            query_repeats,
        } = &mut *records;
        let query = role == "query";
        let (own, other) = if query {
            (queries, subjects)
        } else {
            (subjects, queries)
        };
        let mut shared = None;
        let mut all_matched_query = query && mark.is_some() && !ids.is_empty();
        let (mut keys, mut weak) = (Vec::new(), Vec::new());
        for id in ids {
            keys.clear();
            weak.clear();
            scope_keys(id, &mut keys);
            if query {
                kind_keys(id, &mut weak);
            } else {
                weak_keys(id, &mut weak);
            }
            let found = keys.iter().find_map(|key| other.own.get(key));
            // Found weakly, the subject shows with the query's other id, whatever the record.
            let weakly = found.is_none() && weak.iter().any(|key| other.weak.contains(key));
            if found.is_some() || weakly {
                let copy = found
                    .copied()
                    .flatten()
                    .zip(mark)
                    .is_some_and(|(theirs, mine)| theirs == mine);
                if !copy {
                    let mut fasta = Vec::new();
                    label::fasta(id, &mut fasta);
                    let ncbi = if matches!(program, "BLASTX" | "TBLASTN") {
                        "NCBI BLAST+ finds the subject as the query, of the other molecule type"
                    } else {
                        "NCBI BLAST+ shows them as one sequence"
                    };
                    anyhow::bail!(
                        "a query and a subject record have the Seq-id {} under -parse_deflines \
                         ({ncbi}); this is not supported by LOSAT's {program}",
                        String::from_utf8_lossy(&fasta)
                    );
                }
                shared = Some(SharedRecord);
            }
            for &key in &keys {
                match own.own.entry(key) {
                    std::collections::hash_map::Entry::Occupied(entry) => {
                        if all_matched_query && *entry.get() != mark {
                            all_matched_query = false;
                        }
                    }
                    std::collections::hash_map::Entry::Vacant(entry) => {
                        entry.insert(mark);
                        all_matched_query = false;
                    }
                }
            }
            own.weak.extend(weak.iter().copied());
        }
        if query {
            let ordinal = *query_count;
            *query_count += 1;
            if all_matched_query {
                query_repeats.insert(ordinal);
            }
        }
        Ok(shared)
    }
}
