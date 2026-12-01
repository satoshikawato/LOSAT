//! The Seq-ids of the queries and subjects of one search under `-parse_deflines`, which NCBI keeps
//! in one scope: it finds a sequence again by the id of its Seq-loc, so a subject whose
//! best-ranked id is an id of a query shows as that query (`dropin-survey-20261029/DI7/
//! DECISIONS.md` 8, 12). A database sequence with the id of a query, which shows as that query,
//! is the query batches' (`query_batch::QueryScopes`): against a database NCBI empties the scope
//! after each batch.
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
use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::blastinput::ncbi_environment::check_seq_id_rank;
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

/// The ids of the records of one role (`IdScope::add_record`): every id of a query, the best-ranked
/// id of a subject.
#[derive(Clone, Debug, Default)]
struct RoleIds {
    /// By `scope_keys`. A record without a mark is never one record with another: BLASTX's, whose
    /// reader takes none, and a record whose id is generated or local `Subject_N`, which the
    /// reports show another way.
    own: HashMap<u64, Option<RecordMark>>,
    /// The queries' `kind_keys`, the subjects' `weak_keys`: a subject's id matches a query's
    /// weakly where they share one.
    weak: HashSet<u64>,
}

/// The ids of the records that the readers of one search have read (`IdScope::add_record`).
#[derive(Debug, Default)]
pub struct IdScope {
    /// The queries', the subjects'.
    records: Mutex<[RoleIds; 2]>,
    /// The first of the variables that change NCBI's rank of a gi that is set
    /// (`ApplicationSettings::seq_id_rank_variable`).
    rank_variable: Option<&'static str>,
}

impl IdScope {
    /// The scope of a search that reads its records under `-parse_deflines` (`parse_deflines`;
    /// `None` without it) in the environment of `rank_variable`
    /// (`ApplicationSettings::seq_id_rank_variable`).
    pub fn of_search(
        parse_deflines: bool,
        rank_variable: Option<&'static str>,
    ) -> Option<std::sync::Arc<Self>> {
        parse_deflines.then(|| {
            std::sync::Arc::new(Self {
                rank_variable,
                ..Self::default()
            })
        })
    }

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
            rank_variable: self.rank_variable,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (`x_GetSeqMatch`: the
    // id itself, else `GetMatchingHandles` with `eAllowWeakMatch`)
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:256-259 and 1355-1393 (GenBank,
    // EMBL and DDBJ share one tree, whose match by name does not test the choice)
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395 and 463
    // (every id of a record joins the scope; its Seq-loc takes `FindBestChoice` with `BestRank`)
    // NCBI reference (598d8ae6): c++/include/algo/blast/blastinput/blast_args.hpp:886 and 951-958,
    // c++/src/objmgr/scope_impl.cpp:2195-2202 (the subjects' scope at priority 10, after the
    // queries' data source at 9: a lookup finds a query first)
    /// LOSAT's refusal of a record with the ids `believed` and the mark `mark` when NCBI's scope finds a
    /// subject as a query and they are not the same record; else that record, if there is one. Adds
    /// the ids. NCBI looks a subject up only by the id of its Seq-loc, its best-ranked id
    /// (`BelievedIds::best`, `rank::best_rank_score`), and among the queries first, every id of
    /// which the scope holds: a query with that id itself (`scope_keys`), else one that the id
    /// matches weakly (`weak_keys` against `kind_keys`: an accession without a version finds its
    /// versions, a name its ids by NCBI's rule of accessions and releases, in any of GenBank, EMBL
    /// and DDBJ). So `-subject` `emb||LOCUSY` shows as the query `gb||LOCUSY`, and `ref|NP_1.1|` as
    /// itself beside the query `ref|NP_1|` (probe of review 1 of line RG-X item X7-1w, P1e6, P5, N1
    /// and S2), and so does `gi|123|gb|AB000017|` beside the query `gb|AB000017.1|`, whose gi ranks
    /// first; `emb|AB000004.1|gb|AB000003.1|` shows as the query `emb|AB000004.1|`, the first of
    /// two ids of one rank, `gb|AB000003.1|emb|AB000004.1|` as itself (probe of line RG-X item
    /// X7-db1, G1 to M2). A query is found as itself. Where the description line of outfmt 0 to 4
    /// looks a subject's title up again by its display id, which may find a query that its
    /// best-ranked id does not, the reports refuse it
    /// (`common::database::refuse_described_records`).
    /// BLASTX and TBLASTN, whose query and subjects are of two molecule types, refuse such a pair
    /// with their own text: NCBI BLAST+ 2.17.0 shows the subject as the query, or stops with one
    /// of several C++ exceptions or an engine error, by the formats and the batches (probes fw and
    /// fs of fix round 2 of X7-1w). A pair that the scope does not find runs, though its ids
    /// `CSeq_id::Match` (the query `ref|NP_1|` beside `-subject` `ref|NP_1.1|`, which the scope
    /// finds the other way round; `tr||N` beside `sp||N`); where an alignment's remap takes them for
    /// one sequence, it stops there (`serial::seqalign::subject_remap_stop`).
    /// Under `SEQ_ID_PREFER_ACCESSION_OVER_GI` or `SEQ_ID_AVOID_GI` a record with a gi is refused
    /// first (`check_rank_variable`).
    pub fn add_record(
        &self,
        believed: &BelievedIds,
        mark: Option<RecordMark>,
        role: &str,
        program: &str,
    ) -> anyhow::Result<Option<SharedRecord>> {
        check_rank_variable(self.rank_variable, believed, program)?;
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
        // A subject meets the queries by the id of its Seq-loc only; a query by all of its ids.
        let ids = if query {
            &believed.ids[..]
        } else {
            std::slice::from_ref(&believed.best)
        };
        let mut shared = None;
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
                    .filter(|(theirs, mine)| theirs.digest == mine.digest);
                let Some((theirs, mine)) = copy else {
                    let mut fasta = Vec::new();
                    label::fasta(id, &mut fasta);
                    let fasta = String::from_utf8_lossy(&fasta);
                    // Weakly, the subject's id is not the query's: the record read now has `id`.
                    let what = match (weakly, query) {
                        (false, _) => {
                            format!("a query and a subject record have the Seq-id {fasta}")
                        }
                        (true, true) => format!(
                            "a subject record's Seq-id finds the query record of the Seq-id {fasta}"
                        ),
                        (true, false) => {
                            format!("the Seq-id {fasta} of a subject record finds a query record")
                        }
                    };
                    let ncbi = if matches!(program, "BLASTX" | "TBLASTN") {
                        "NCBI BLAST+ finds the subject as the query, of the other molecule type"
                    } else {
                        "NCBI BLAST+ shows them as one sequence"
                    };
                    anyhow::bail!(
                        "{what} under -parse_deflines ({ncbi}); this is not supported by LOSAT's \
                         {program}"
                    );
                };
                shared = Some(SharedRecord {
                    lowercase: theirs.lowercase || mine.lowercase,
                });
            }
            own.own.extend(keys.iter().map(|&key| (key, mark)));
            own.weak.extend(weak.iter().copied());
        }
        Ok(shared)
    }
}

/// LOSAT's refusal of the record `believed`, read under `-parse_deflines`, where `rank_variable`
/// (`ApplicationSettings::seq_id_rank_variable`) is set and the record has a gi: NCBI's
/// Seq-aligns then name such a query or subject by its other id (probe qprobe of fix round 1 of
/// line RG-X item X7-db1). The readers of a search check it as they add a record
/// (`IdScope::add_record`), the library's call the records it read before its start
/// (`api::run::run_local_entry`).
pub(crate) fn check_rank_variable(
    rank_variable: Option<&'static str>,
    believed: &BelievedIds,
    program: &str,
) -> anyhow::Result<()> {
    check_seq_id_rank(
        rank_variable,
        believed
            .ids
            .iter()
            .any(|id| matches!(id, ParsedSeqId::Gi(_))),
        "a query or subject record with a gi under -parse_deflines",
        program,
    )
}
