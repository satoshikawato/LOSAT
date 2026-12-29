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
use std::collections::hash_map::Entry;
use std::hash::{DefaultHasher, Hash, Hasher};
use std::num::NonZeroU64;
use std::sync::{Mutex, OnceLock};

use super::defline_set::scope_keys;
use super::label;
use super::model::ParsedSeqId;
use crate::blastinput::fasta_reader::believed::SubjectPairs;
use crate::blastinput::fasta_reader::gap_letter;

// The scope's keys moved to `seqid::relation`, the owner of the relations between Seq-ids; their
// callers keep this path.
pub(crate) use super::relation::{
    kind_keys, match_form, name_kind_bit, name_other_kind_keys, version_key, version_keys,
    weak_keys, weak_match_choice, Finds, ScopeIndex, MATCH_FORMS_ACCESSION, MATCH_FORMS_PDB,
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
    /// A query that is one record with a subject (`shared`), whose id `id` (its index, the first
    /// such) another subject also matches weakly: the query `gb|X.1|` beside the subjects
    /// `gb|X.1|`, its copy, and `gb|X|`. The scope finds the query for that subject unless a query
    /// has the subject's own id.
    SharedAndFound { id: usize, shared: SharedRecord },
}

impl Collision {
    /// The index of the record's first id by which the scope finds another record for it, or it
    /// for another record.
    pub fn other(self) -> Option<usize> {
        match self {
            Collision::Differs { id } | Collision::SharedAndFound { id, .. } => Some(id),
            Collision::None | Collision::Shared(_) => None,
        }
    }

    /// The mark of a record that a reader of the other role has read too.
    pub fn shared(self) -> Option<SharedRecord> {
        match self {
            Collision::Shared(shared) | Collision::SharedAndFound { shared, .. } => Some(shared),
            Collision::None | Collision::Differs { .. } => None,
        }
    }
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
    /// The keys of `weak` that several ids of subjects gave; empty for the queries.
    shared_weak: FxHashSet<u64>,
    /// The queries' `kind_keys` that ids of two `scope_keys` have (`IdScope::finds_weakly`).
    weak_of_several: FxHashSet<u64>,
}

/// The ids of the records that the readers of one search have read (`IdScope::add_record`).
#[derive(Debug, Default)]
pub struct IdScope {
    records: Mutex<Records>,
    /// The subjects' pairs of one weak family, made where a search first judges them
    /// (`subject_pairs`).
    pairs: OnceLock<SubjectPairs>,
}

/// What `IdScope` holds.
#[derive(Clone, Debug, Default)]
struct Records {
    /// The queries', the subjects'.
    roles: [RoleIds; 2],
    /// How many records were added of each role (`IdScope::has_read`).
    added: [usize; 2],
    /// Whether a record was added that the scope finds as another record of the other role
    /// (`Collision::other`), so the search resolves its finds (`IdScope::differs`). Sticky.
    differs: bool,
    /// Whether a subject record was added with several ids (`IdScope::subjects_have_display_ids`).
    /// Sticky.
    several_ids: bool,
    /// Whether a query was added with a key of one before (`IdScope::queries_share_a_key`). Sticky.
    queries_repeat: bool,
    /// Whether one of those records is no copy of a record of the other role (`Collision::Differs`;
    /// `IdScope::refuses_finds`). Sticky.
    apart: bool,
    /// Whether two subjects of one weak family were read (`IdScope::note_subject_pair`). Sticky.
    subject_pair: bool,
}

/// The keys of the `-subject` records that NCBI's scope holds once the run's first archive is
/// written, each with the first record of the key.
pub(crate) struct ListedSubjects {
    /// By the scope's own keys (`scope_keys`).
    own: FxHashMap<u64, usize>,
    /// By the keys that a weak lookup matches (`kind_keys`).
    kinds: FxHashMap<u64, usize>,
}

impl ListedSubjects {
    /// Of the records with the ids `subjects`, in their order: those that the archive lists as
    /// themselves (`report::db_subject::archive_listed`), as the scope reads no other.
    pub(crate) fn of<'a>(subjects: impl Iterator<Item = &'a [ParsedSeqId]>) -> Self {
        let (mut own, mut kinds) = (FxHashMap::default(), FxHashMap::default());
        let mut keys = Vec::new();
        for (index, ids) in subjects.enumerate() {
            for id in ids {
                for (add, first) in [
                    (scope_keys as fn(&ParsedSeqId, &mut Vec<u64>), &mut own),
                    (kind_keys, &mut kinds),
                ] {
                    keys.clear();
                    add(id, &mut keys);
                    for &key in &keys {
                        first.entry(key).or_insert(index);
                    }
                }
            }
        }
        Self { own, kinds }
    }

    /// Whether the lookup of the id `id` of a query finds one of the records weakly before one that
    /// has the id itself. NCBI's archive of a later query batch then takes that record for the
    /// query: it holds the record in the query's place, or the run stops (exit 3).
    pub(crate) fn finds_another_first(&self, id: &ParsedSeqId) -> bool {
        let (mut keys, mut weak) = (Vec::new(), Vec::new());
        IdScope::keys_of(id, false, (&mut keys, &mut weak));
        let first = |keys: &[u64], of: &FxHashMap<u64, usize>| {
            keys.iter().filter_map(|key| of.get(key).copied()).min()
        };
        first(&weak, &self.kinds)
            .is_some_and(|other| first(&keys, &self.own).is_none_or(|own| other < own))
    }
}

impl IdScope {
    /// A scope of a search, which keeps the records it finds as records of the other role
    /// (`differs`) and resolves them after its reads (line RG-XT item X7-6).
    pub fn new() -> Self {
        Self::default()
    }

    /// Whether a record added to this scope was, or may be, found as another record of the other
    /// role (`Collision::other`: `Differs`, or `SharedAndFound`, also where no subject finds the
    /// query, as in a file against itself), whose finds the search resolves (`resolves`); none in
    /// an ordinary run.
    pub fn differs(&self) -> bool {
        self.lock().differs
    }

    /// Whether a subject record was added to this scope: none in a database search.
    pub(crate) fn has_subjects(&self) -> bool {
        !self.lock().roles[1].own.is_empty()
    }

    /// Whether two ids of the queries added to this scope have one own key (`scope_keys`): where not, no
    /// query's scope holds an id of an earlier query of the run.
    pub(crate) fn queries_share_a_key(&self) -> bool {
        self.lock().queries_repeat
    }

    /// Whether a subject record added to this scope has several ids: only such a record has a
    /// display id that is not its Seq-align id (`db_subject::ParsedSubject::display_other_id`), by
    /// which the description lines find a query.
    pub(crate) fn subjects_have_display_ids(&self) -> bool {
        self.lock().several_ids
    }

    /// Notes that two subjects read are of one weak family (`believed::duplicate_id`).
    pub(crate) fn note_subject_pair(&self) {
        self.lock().subject_pair = true;
    }

    /// Whether two subjects of one weak family were noted (`note_subject_pair`).
    pub(crate) fn has_subject_pair(&self) -> bool {
        self.lock().subject_pair
    }

    /// Whether the scope would answer as it does now after the records of `records` were added to
    /// it, adding nothing: the records of a call that carries the scope of a reading are of that
    /// reading (`api::run::check_inputs`). A record is the role `query` or a subject, its ids, and
    /// its mark. Each of its ids is one that a record of its role has (`scope_keys`), with every
    /// key that the other role's lookups ask of it (`weak_keys`, `kind_keys`: `gb|X.1|LOCN` is not
    /// held where `gb|X.1|` is); and where a record of the other role has the id too, which the
    /// marks tell apart or not (`met`), the mark is that of the record added. Only then is the mark
    /// asked, which reads the record's letters. And they are as many of each role as were added; one
    /// replaced by a copy of another, or by one of fewer ids, is not seen. One lock for them all.
    pub(crate) fn has_read<'a, M: FnOnce() -> Option<RecordMark>>(
        &self,
        records: impl Iterator<Item = (bool, &'a [ParsedSeqId], M)>,
    ) -> bool {
        let scope = self.lock();
        let [queries, subjects] = &scope.roles;
        let (mut keys, mut weak) = (Vec::new(), Vec::new());
        let mut asked = [0; 2];
        for (query, ids, mark) in records {
            asked[usize::from(!query)] += 1;
            let (own, other) = if query {
                (queries, subjects)
            } else {
                (subjects, queries)
            };
            let mut mark = Some(mark);
            let mut marked = None;
            for id in ids {
                Self::keys_of(id, query, (&mut keys, &mut weak));
                if !weak.iter().all(|key| own.weak.contains(key)) {
                    return false;
                }
                for key in &keys {
                    let Some(added) = own.own.get(key) else {
                        return false;
                    };
                    if other.own.contains_key(key) {
                        if let Some(mark) = mark.take() {
                            marked = mark();
                        }
                        if marked != *added {
                            return false;
                        }
                    }
                }
            }
        }
        asked == scope.added
    }

    /// Whether the search asks `query_batch::SubjectFinds::resolve`: a record was found as another
    /// one (`differs`) or two subjects are of one weak family; not in an ordinary run.
    pub(crate) fn resolves(&self) -> bool {
        let records = self.lock();
        records.differs || records.subject_pair
    }

    /// Whether `query_batch::SubjectFinds::resolve` may refuse a find: where a query that is no
    /// copy of a subject was found as one (`finds_apart`) or two subjects are of one weak family.
    /// Not where every query found is a copy of a subject (`Collision::SharedAndFound`): the query
    /// `emb||N` beside the subjects `emb||N` and `gb||N`, whether `gb||N` is a query too or not.
    /// NCBI shows such a `gb||N` as itself or as the query by the batches that report it, which
    /// LOSAT does not follow.
    pub(crate) fn refuses_finds(&self) -> bool {
        let records = self.lock();
        records.apart || records.subject_pair
    }

    /// Whether a record that is no copy was found as another one (`Collision::Differs`).
    pub(crate) fn finds_apart(&self) -> bool {
        self.lock().apart
    }

    /// The pairs among the subjects of this scope, `subjects` (their ids and whether each has a
    /// title), made once; `None` where no two are of one weak family.
    pub(crate) fn subject_pairs<'a>(
        &self,
        subjects: impl Iterator<Item = (&'a [ParsedSeqId], bool)> + Clone,
    ) -> Option<&SubjectPairs> {
        let paired = self.lock().subject_pair;
        paired.then(|| self.pairs.get_or_init(|| SubjectPairs::of(subjects)))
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
            pairs: OnceLock::new(),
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
            added,
            differs,
            several_ids,
            queries_repeat,
            apart,
            ..
        } = &mut *records;
        *several_ids |= !query && ids.len() > 1;
        added[usize::from(!query)] += 1;
        let (own, other) = if query {
            (queries, subjects)
        } else {
            (subjects, queries)
        };
        let mut collision = Collision::None;
        let (mut keys, mut weak) = (Vec::new(), Vec::new());
        for (index, id) in ids.iter().enumerate() {
            Self::keys_of(id, query, (&mut keys, &mut weak));
            collision = Self::met(
                collision,
                (index, query.then_some(id)),
                other,
                (&keys, &weak),
                Some(mark),
            );
            let mut new = false;
            for &key in &keys {
                match own.own.entry(key) {
                    Entry::Vacant(place) => {
                        new = true;
                        place.insert(mark);
                    }
                    Entry::Occupied(_) => *queries_repeat |= query,
                }
            }
            for &key in &weak {
                if own.weak.insert(key) {
                    continue;
                }
                if !query {
                    own.shared_weak.insert(key);
                } else if new {
                    own.weak_of_several.insert(key);
                }
            }
        }
        *differs |= collision.other().is_some();
        *apart |= matches!(collision, Collision::Differs { .. });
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
            collision = Self::met(
                collision,
                (index, query.then_some(id)),
                other,
                (&keys, &weak),
                mark,
            );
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

    /// The index in `ids` of the first Seq-id of a subject record that a query of this scope holds
    /// weakly (`weak_keys`) by another id, whatever query has the id itself (a name alone matches
    /// itself too): a record that `collision` answers `Shared` for may show as such a query, where
    /// NCBI's scope read it first.
    pub fn finds_weakly(&self, ids: &[ParsedSeqId]) -> Option<usize> {
        let records = self.lock();
        let [queries, _] = &records.roles;
        let (mut keys, mut weak, mut itself) = (Vec::new(), Vec::new(), Vec::new());
        ids.iter().position(|id| {
            Self::keys_of(id, false, (&mut keys, &mut weak));
            itself.clear();
            if keys.iter().any(|key| queries.own.contains_key(key)) {
                kind_keys(id, &mut itself);
            }
            weak.iter().any(|key| {
                queries.weak.contains(key)
                    && (!itself.contains(key) || queries.weak_of_several.contains(key))
            })
        })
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
    /// unknown, a record that differs). `query`: the id, of a query.
    fn met(
        collision: Collision,
        (index, query): (usize, Option<&ParsedSeqId>),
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
                if !copy {
                    return Collision::Differs { id: index };
                }
                if let Collision::SharedAndFound { .. } = collision {
                    return collision;
                }
                // A weak key of a query's copy that the copy's own id does not give alone is
                // another subject's.
                let another = query.is_some_and(|id| {
                    let mut own = None;
                    weak.iter().any(|key| {
                        other.weak.contains(key)
                            && (other.shared_weak.contains(key)
                                || !own
                                    .get_or_insert_with(|| {
                                        let mut keys = Vec::new();
                                        weak_keys(id, &mut keys);
                                        keys
                                    })
                                    .contains(key))
                    })
                });
                if another {
                    Collision::SharedAndFound {
                        id: index,
                        shared: SharedRecord,
                    }
                } else {
                    Collision::Shared(SharedRecord)
                }
            }
        }
    }
}
