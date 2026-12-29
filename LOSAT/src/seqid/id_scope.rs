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
use crate::blastinput::fasta_reader::gap_letter;

// The scope's keys moved to `seqid::relation`, the owner of the relations between Seq-ids; their
// callers keep this path.
pub(crate) use super::relation::{
    kind_keys, match_form, name_kind_bit, name_other_kind_keys, version_key, version_keys,
    weak_keys, weak_match_choice, Finds, ScopeIndex, MATCH_FORMS_ACCESSION, MATCH_FORMS_PDB,
    MATCH_FORM_VERSIONLESS,
};

/// The piece through which a record's mark takes its letters and runs into its stream
/// (`RecordMark::new_in`): 4 KiB at a time.
pub type MarkPiece = [u8; 4096];

/// What tells a record from another of the same ids, taken while it is read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RecordMark {
    /// Of its molecule, its defline as written (the archive shows the query's for both: `>a` and
    /// `>lcl|a` are one id, not one record) and its letters in upper case (`U` as `T` in a
    /// nucleotide record: NCBI's packed letters do not tell them apart), a `>?` gap as the run of
    /// `N` or `X` that NCBI's reader makes of it (one raw Bioseq of a gap and of its run written
    /// out). Non-zero so `Option<RecordMark>` stays 8 bytes.
    digest: NonZeroU64,
}

impl RecordMark {
    fn finish(hasher: DefaultHasher) -> Self {
        Self {
            digest: NonZeroU64::new(hasher.finish() | 1).expect("low bit is set"),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:1386-1425 (each gap becomes
    // its run, and `m_Gaps` is cleared)
    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:1441-1448 (with `fNoSplit` the
    // Bioseq is raw)
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:319-334 (the
    // BLAST input sets `fNoSplit` and not `fParseGaps`)
    /// The mark of the record with the defline `defline`, whose letters are `letters` (in upper
    /// case: the mark takes them so, without a copy) with the gaps `gaps` (position in `letters`,
    /// length; in order) between them: each gap is the run of its length of the letter that the
    /// reader puts there (`fasta_reader::gap_letter`), so a record read with a gap line and one
    /// whose letters hold that run (a record of the library's reading, `api::run::call_reading`)
    /// are one record, as NCBI's reader makes one raw Bioseq of both (line RG-XT item X7-6e).
    ///
    /// Used by [`IdScope`] for query-vs-subject sharing in `-subject` searches: a query and a
    /// subject record are one record only where their raw deflines match too (for example
    /// `>lcl|q1 t` and `>q1 t` differ in the archive's `CFastaReader` `DefLine` user object), so the
    /// mark holds the defline as written with the letters.
    pub fn new(
        defline: &[u8],
        protein: bool,
        letters: &[u8],
        gaps: impl Iterator<Item = (u32, u32)>,
    ) -> Self {
        Self::new_in(&mut [0; 4096], defline, protein, letters, gaps)
    }

    /// [`RecordMark::new`] through `piece`, whose bytes may be any: the mark writes each byte of
    /// it before it reads it. A reader makes its piece once, with its id scope
    /// (`FastaReader::set_id_scope`), so the end of a record (`FastaReader::assemble_seq`), which
    /// every record runs with or without `-parse_deflines`, holds no 4 KiB of it in its frame (a
    /// stack probe per record) and no record fills it with zeros first.
    pub fn new_in(
        piece: &mut MarkPiece,
        defline: &[u8],
        protein: bool,
        letters: &[u8],
        mut gaps: impl Iterator<Item = (u32, u32)>,
    ) -> Self {
        let mut hasher = DefaultHasher::new();
        protein.hash(&mut hasher);
        defline.hash(&mut hasher);
        // `write` takes the bytes as one stream, in any pieces: the letters up to each gap, then
        // its run, both through `piece`; the letters after the last gap end the record.
        let mut from = 0;
        loop {
            let gap = gaps.next();
            // The reader's gaps are in order and within the letters; another caller's are
            // clamped there.
            let to = gap.map_or(letters.len(), |(position, _)| {
                (position as usize).clamp(from, letters.len())
            });
            Self::write_letters(&mut hasher, piece, &letters[from..to], protein);
            let Some((_, length)) = gap else {
                break;
            };
            Self::write_run(&mut hasher, piece, gap_letter(protein), length as usize);
            from = to;
        }
        Self::finish(hasher)
    }

    /// `letters` into the mark's stream, in upper case (`U` as `T` in a nucleotide record), through
    /// `piece`.
    fn write_letters(
        hasher: &mut DefaultHasher,
        piece: &mut MarkPiece,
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

    /// A run of `length` letters `letter` into the mark's stream, through `piece`, whose first
    /// `length` bytes (at most all of it) it fills with `letter`: no more than the run's own
    /// letters, which the hash reads after it.
    #[cold]
    fn write_run(hasher: &mut DefaultHasher, piece: &mut MarkPiece, letter: u8, length: usize) {
        let filled = length.min(piece.len());
        piece[..filled].fill(letter);
        let mut left = length;
        while left > 0 {
            let part = left.min(piece.len());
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
/// the PSSM's query (`pssm_search::PsiSearch::join_subject_scope`) and the library's records that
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
    /// The forms of the ids added ([`match_form`]).
    forms: u8,
    /// Whether an id was added after another with one of its keys of `weak`
    /// ([`IdScope::queries_share`]).
    shares: bool,
    /// Of the subjects, the handles that [`named_handle`] keys.
    named: FxHashSet<u64>,
}

/// The key of the handle of `id`, an accession with a name or a release, which tells it from the
/// accession alone and beside another; `None` for every other id.
fn named_handle(id: &ParsedSeqId) -> Option<u64> {
    use std::hash::{Hash, Hasher};
    let text = id.textseq()?;
    text.accession.as_ref()?;
    text.name.as_ref().or(text.release.as_ref())?;
    crate::seqid::mask_handle::with_handle_key(id, |handle| {
        let mut hasher = DefaultHasher::new();
        handle.hash(&mut hasher);
        hasher.finish()
    })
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
    /// Whether the scope finds such a record by a weak match (`IdScope::finds_weakly`). Sticky.
    weakly: bool,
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

    /// Whether one of them is a `-subject` record whose id no query has and one matches weakly: a
    /// synonym that BLASTN's DUST asked for may be it
    /// (`query_batch::QueryScopes::open_log`).
    pub(crate) fn finds_weakly(&self) -> bool {
        self.lock().weakly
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
            weakly,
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
                *weakly |= !keys.iter().any(|key| other.own.contains_key(key));
            }
            for &key in &keys {
                own.own.entry(key).or_insert(mark);
            }
            for &key in &weak {
                own.shares |= !own.weak.insert(key);
            }
            own.forms |= match_form(id);
            if !query {
                own.named.extend(named_handle(id));
            }
        }
        collision
    }

    /// Whether a `-subject` record added has the Seq-id `id` itself, an accession with a name or a release.
    pub(crate) fn subject_names(&self, id: &ParsedSeqId) -> bool {
        named_handle(id).is_some_and(|handle| self.lock().roles[1].named.contains(&handle))
    }

    /// The forms ([`match_form`]) of the ids of the `-subject` records added.
    pub(crate) fn subject_forms(&self) -> u8 {
        self.lock().roles[1].forms
    }

    /// Whether two ids of the queries added share an accession, both with a version or both without
    /// one, or a name (`kind_keys`).
    pub(crate) fn queries_share(&self) -> bool {
        self.lock().roles[0].shares
    }

    /// Whether one of the `-subject` records `records` (its ids, and whether it has a title of its
    /// own) without a title has an accession with a version that a query has without one, whatever
    /// its name: NCBI's scope takes that query for the record once a report has made the record's
    /// title (`seqid::scope_log::ScopeLog::title`), which no lookup of the record's own ids shows
    /// ([`Self::differs`]). Known once the queries are read.
    pub(crate) fn binds_query<'r>(
        &self,
        records: impl IntoIterator<Item = (&'r [ParsedSeqId], bool)>,
    ) -> bool {
        let scope = self.lock();
        let queries = &scope.roles[0];
        queries.forms & MATCH_FORM_VERSIONLESS != 0
            && (records.into_iter()).any(|(ids, titled)| {
                !titled
                    && (ids.iter()).any(|id| {
                        id.textseq().is_some_and(|text| text.version.is_some())
                            && version_key(id, false).is_some_and(|key| queries.weak.contains(&key))
                    })
            })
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

    /// Gives `emit` the keys of the query ids `ids` by which a lookup of a subject record of this
    /// scope can find the query: the own keys that a subject has too, and the weak keys that a
    /// subject's id looks up (`met`'s two tests, key by key).
    pub(crate) fn asked_query_keys(&self, ids: &[ParsedSeqId], mut emit: impl FnMut(u64)) {
        let records = self.lock();
        let [_, subjects] = &records.roles;
        let (mut keys, mut weak) = (Vec::new(), Vec::new());
        for id in ids {
            Self::keys_of(id, true, (&mut keys, &mut weak));
            keys.retain(|key| subjects.own.contains_key(key));
            weak.retain(|key| subjects.weak.contains(key));
            keys.iter().chain(&weak).for_each(|&key| emit(key));
        }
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
