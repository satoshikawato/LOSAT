//! `-parse_deflines` (`CBlastInputSourceConfig::SetBelieveDeflines`, `fParseRawID`): a record's
//! first word is its Seq-ids, and the rest of its defline its title.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:319-322
//! The ids are parsed by the reader of `makeblastdb -parse_seqids` (`process_ids`, with the same
//! `fQuickIDCheck` and `fAssumeNuc` or `fAssumeProt`).
//!
//! What NCBI's object manager does with these ids where it shows another sequence than the
//! record's (`dropin-survey-20261029/DI7/DECISIONS.md` 8) is reproduced where the reports write
//! the query that NCBI's scope finds (the tables, the organism report and BLASTN's SAM; line RG
//! items X7-1 and X7-2b, `report::query_bioseq::FoundWriters`); the other formats refuse such
//! input. NCBI keeps the queries of a batch in one scope (every batch's with `-subject` and in
//! outfmt 5) and finds a sequence again by its id, so of two queries with one id there it searches
//! the first's letters twice, and it shows a database sequence with the id of such a query as that
//! query (probe of 2026-10-30; per batch: series Q of line RG, Q1c, `query_batch::QueryScopes`).
//! A query whose Seq-ids repeat an earlier query of its scope (`query_batch::RepeatQuery`) is
//! searched in that earlier record's letters (or invalidated past its end), as NCBI BLAST+ does,
//! and one that a `-query_loc` range skips is passed over as NCBI's reader passes it (decision
//! KB-B52-R1); partial id matches and `psiblast` past-end repeats stay refused.
//! When an id's accession names the other molecule (`named_molecule`), LOSAT reproduces NCBI's
//! deterministic reading (`fasta_reader::reader::FastaReader::parse_data_line`, line RG-XT item X7-5).

use std::collections::HashSet;

use crate::report::archive::bioseq::{QuerySeqLoc, SeqLocStrand};
use crate::seqid::accguide::{identify_seq_id, is_local_id, parse_flags};
use crate::seqid::defline_set::{scope_keys, scope_keys_with, tabular_id, TabularId};
use crate::seqid::id_scope::{
    kind_keys, name_kind_bit, name_other_kind_keys, version_keys, weak_keys, SharedRecord,
};
use crate::seqid::label;
use crate::seqid::model::{Dbtag, ObjectId, ParsedSeqId};
use crate::seqid::rank::{best_rank_score, find_best, text_score};
use crate::writedb::fasta_source::defline_ids::{parse_range, post_seq_id_warning_of, process_ids};
use crate::writedb::fasta_source::reader::ReaderWarning;

/// The Seq-ids of a record that `-parse_deflines` read.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BelievedIds {
    /// `CBioseq::GetId()`: the Bioseq of the archive.
    pub ids: Vec<ParsedSeqId>,
    /// `FindBestChoice` of `ids` with `BestRank`: the id of the record's Seq-aligns.
    pub best: ParsedSeqId,
    /// `qseqid`, `qacc` and `qaccver` (`s_GetSeqIdListString`).
    pub tabular: [Vec<u8>; 3],
    /// `qgi`.
    pub gi: i64,
    /// `id->GetSeqIdString()`: the id of the record in NCBI's warnings.
    pub warning_id: Vec<u8>,
    /// `IsLocalId` of `best` (blast_aux.cpp:1094-1108): the archive then holds the Bioseqs.
    pub local: bool,
    /// The strand of the record's Seq-loc.
    pub strand: SeqLocStrand,
    /// Whether the record is one that a reader of the other role read before it
    /// (`crate::seqid::id_scope::IdScope::add_record`).
    pub shared: Option<SharedRecord>,
    /// Whether the reports show these ids as `-parse_deflines` shows a record's ids: false for the
    /// ids of a Bioseq that the reports show as a record without them, which only the record's
    /// Seq-id takes (`FastaRecord::keeping_bioseq_ids`, `RecordNames::seq_id`).
    pub shown: bool,
    /// `CFastaReader::xSetSeqMol`: whether the defline's ids named protein (`Some(true)`),
    /// nucleotide (`Some(false)`), or neither (`None`) when the record was read.
    pub named_molecule: Option<bool>,
    /// Whether the ids were written on the record's defline (not generated for a blank or ranged
    /// defline, not a `-subject` local id `Subject_N`, and not a PSSM Bioseq's ids): a later query
    /// of the scope with these ids may repeat this record (`query_batch::QueryScope::add`). Fits
    /// in the existing trailing padding of `BelievedIds`.
    pub written_ids: bool,
    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:619-645
    /// Whether the Bioseq of the record holds the Seq-hist alignment that NCBI's reader records
    /// where it read the defline's first word as Seq-ids with a range, whose ids it replaced with
    /// a generated one (`CFastaReader::PostProcessIDs`): set by the reader that keeps the defline
    /// (`ReaderConfig::keep_defline`) as it reads such a line, from which the Bioseq writer of the
    /// archive and the strategy gives the alignment (`range_hist`,
    /// `report::archive::bioseq::write_bioseq`). A line read without the ids gives none, whatever
    /// its first word, as NCBI's reader gives none (`fNoParseID`). The mark goes where these ids
    /// go: a query whose ids repeat an earlier record's takes that record's ids
    /// (`query_batch::RepeatQuery::set_up_source_of`), as the archive writes the earlier record's
    /// Bioseq for it, which NCBI's scope finds for the id. Fits in the trailing padding, as
    /// `written_ids`.
    pub hist: bool,
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:474-505
    /// Whether the tabular formats show a local id of these as the first word of the record's
    /// title (`s_ReplaceLocalId` without `parse_local`): a subject Bioseq of a search strategy in
    /// a run without `-parse_deflines` (`StrategySubjects`). Every other format shows the id. Fits
    /// in the trailing padding, as `written_ids`.
    pub titled: bool,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:354-367
/// The ids of the subject Bioseqs of a search strategy, which the import
/// (`report::archive::read::queries::render_subjects`) gives the reader of their text beside it, by
/// the records' places: NCBI searches each Bioseq under its own ids, and a definition line cannot
/// say every id.
#[derive(Debug, Default)]
pub(crate) struct StrategySubjects {
    /// By the record's place (from 0), its own ids; `None`, and nothing at the end, for a Bioseq
    /// whose one id is the `Subject_N` that the reader gives the record of that place.
    own: Vec<Option<Box<OwnIds>>>,
    /// Whether the run has `-parse_deflines`: a line without own ids then starts with
    /// `lcl|Subject_N`, and the tabular formats show a local id as it is (`BelievedIds::titled`).
    parse_deflines: bool,
}

/// The ids of a subject Bioseq of a strategy other than the reader's.
#[derive(Debug)]
pub(crate) struct OwnIds {
    pub(crate) ids: Vec<ParsedSeqId>,
    /// Where the title starts in the record's definition line, after the word that shows the ids.
    pub(crate) title_at: usize,
}

impl StrategySubjects {
    pub(crate) fn new(parse_deflines: bool) -> Self {
        Self {
            own: Vec::new(),
            parse_deflines,
        }
    }

    /// Adds the ids of the record of the place `place`, after those of the places before it.
    pub(crate) fn push(&mut self, place: usize, own: OwnIds) {
        self.own.resize_with(place, || None);
        self.own.push(Some(Box::new(own)));
    }

    /// Whether the reader needs them: without them it reads the records as those of any `-subject`
    /// file without `-parse_deflines`.
    pub(crate) fn needed(&self) -> bool {
        self.parse_deflines || !self.own.is_empty()
    }

    /// The ids of the record of the place `place` and where its title starts in its definition
    /// line; `generated` is the id `Subject_N` that the reader gives it.
    pub(crate) fn ids_at(&self, place: usize, generated: &str) -> SubjectIds {
        match self.own.get(place) {
            Some(Some(own)) => SubjectIds {
                ids: own.ids.clone(),
                title_at: own.title_at,
                shown: true,
            },
            _ => SubjectIds {
                ids: generated_ids(generated),
                title_at: match self.parse_deflines {
                    true => 1 + Self::GENERATED_PREFIX.len() + generated.len(),
                    false => 1,
                },
                shown: self.parse_deflines,
            },
        }
    }

    /// What stands before the id `Subject_N` in a line under `-parse_deflines`.
    pub(crate) const GENERATED_PREFIX: &'static str = "lcl|";

    pub(crate) fn parse_deflines(&self) -> bool {
        self.parse_deflines
    }
}

/// The ids of one record of a strategy's subjects (`StrategySubjects::ids_at`).
pub(crate) struct SubjectIds {
    pub(crate) ids: Vec<ParsedSeqId>,
    pub(crate) title_at: usize,
    /// Whether the record has them (`FastaRecord::believed`): not a generated id without
    /// `-parse_deflines`, which is shown as that of any record read without the option.
    pub(crate) shown: bool,
}

impl BelievedIds {
    /// The ids `ids` of a record.
    pub(crate) fn new(ids: Vec<ParsedSeqId>, strand: SeqLocStrand) -> Self {
        let best = find_best(&ids, best_rank_score)
            .cloned()
            .expect("a defline parse gives at least one id");
        Self::with_alignment_id(ids, best, strand)
    }

    /// Records the molecule `CFastaReader::xSetSeqMol` inferred from the defline's parsed ids
    /// (before `PostProcessIDs` replaces ranged ids with generated ones).
    pub(crate) fn with_named_molecule(mut self, named_molecule: Option<bool>) -> Self {
        self.named_molecule = named_molecule;
        self
    }

    /// The ids `ids` (at least one) of a Bioseq that is the query as it is (the PSSM's of
    /// `-in_pssm`): its Seq-aligns and warnings take the first, of which NCBI makes the query's
    /// Seq-loc (psiblast_app.cpp:540, where `SetWhole().Assign` takes the first id of the PSSM's query
    /// Seq), where a FASTA query's Seq-loc takes `FindBestChoice` of the ids it read
    /// (`new`).
    pub(crate) fn of_bioseq(ids: Vec<ParsedSeqId>, strand: SeqLocStrand) -> Self {
        let first = ids.first().cloned().expect("a Bioseq with a Seq-id");
        Self::with_alignment_id(ids, first, strand)
    }

    fn with_alignment_id(ids: Vec<ParsedSeqId>, best: ParsedSeqId, strand: SeqLocStrand) -> Self {
        let field = |kind| {
            let mut out = Vec::new();
            tabular_id(&ids, kind, &mut out);
            out
        };
        let tabular = [
            field(TabularId::Full),
            field(TabularId::Accession),
            field(TabularId::AccessionVersion),
        ];
        let gi = label::first_gi(&ids);
        let mut warning_id = Vec::new();
        label::content(&best, false, &mut warning_id);
        let local = is_local_id(&best);
        Self {
            ids,
            best,
            tabular,
            gi,
            warning_id,
            local,
            strand,
            shared: None,
            shown: true,
            named_molecule: None,
            written_ids: false,
            hist: false,
            titled: false,
        }
    }

    /// `CAlignFormatUtil::GetSeqIdString` of `ids` with `true`: the id of `Query=` and of the XML query.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4944-4956
    /// The record as the Seq-loc of the archive's `seq-loc-list`, `None` for a local id.
    pub(crate) fn seq_loc(&self, from: i32, to: i32) -> Option<QuerySeqLoc<'_>> {
        (!self.local).then_some(QuerySeqLoc {
            from,
            to,
            strand: self.strand,
            id: &self.best,
        })
    }

    /// Whether these are the ids of a `-subject` record that the reports show as a record without
    /// `-parse_deflines` shows (a local id `Subject_N`, written or generated): the branch of
    /// `CShowBlastDefline::GetSeqIdList` on `lcl|Subject_` puts the first word of the title in its
    /// place. A `gnl|BL_ORD_ID|n` subject takes that branch too (`seq_id_list`), but the XML and
    /// JSON reports write its own ids (`SubjectNames::of_bioseq_record`), so it is a record with
    /// parsed ids.
    pub(crate) fn subject_local(&self) -> bool {
        matches!(
            self.ids.as_slice(),
            [ParsedSeqId::Local(ObjectId::Str(name))] if name.starts_with(b"Subject_")
        )
    }

    pub(crate) fn bare_id(&self) -> String {
        let mut out = Vec::new();
        if let Some(id) = find_best(&self.ids, text_score) {
            label::bare(id, &mut out);
        }
        // `from_utf8_lossy` of the bytes, without a copy where they are UTF-8 (every id but one
        // of bytes that are not).
        String::from_utf8(out)
            .unwrap_or_else(|error| String::from_utf8_lossy(error.as_bytes()).into_owned())
    }
}

/// A record's defline as `-parse_deflines` reads it: where its title starts, and its ids.
#[derive(Debug)]
pub(crate) struct BelievedDefline {
    /// The position of the first byte after the first word (the title's search starts here).
    pub title_search: usize,
    /// The ids of the first word; empty for a blank defline (`GenerateID`).
    pub ids: Vec<ParsedSeqId>,
    /// `ParseRange` of the first word: its 0-based start and end (`TSeqPos`, start above end for
    /// a range of the minus strand `x:c40-10`), `None` without a range.
    pub range: Option<(u32, u32)>,
}

/// `CFastaDeflineReader::ParseDefline` with `fParseRawID` and `fQuickIDCheck`. `Err` is the
/// message of the `CObjReaderParseException`.
///
/// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta_reader_utils.cpp:157-207
/// `defline[pos]` is a signed `char` on the platforms compared: a byte from 0x80 up ends the id.
pub(crate) fn parse_believed_defline(
    defline: &[u8],
    protein: bool,
    program: &str,
    line_number: u64,
    warn: &mut dyn FnMut(&[u8]),
) -> Result<BelievedDefline, String> {
    use crate::ncbi_str::is_blank;
    let Some((start, pos)) = first_word(defline) else {
        return Ok(BelievedDefline {
            title_search: defline.len(),
            ids: Vec::new(),
            range: None,
        });
    };
    let (range_len, range_start, range_end) = parse_range(&defline[start..pos]);
    let id_string = &defline[start..pos - range_len];
    if is_blank(id_string) {
        return Err("Unable to locate sequence id in definition line".to_string());
    }
    // A warning of the Seq-id parser names the application (`post_seq_id_warning_of`); the
    // reader's own warnings are lines without a prefix.
    let name = program.to_ascii_lowercase();
    let mut warn_named = |warning: ReaderWarning<'_>| match warning {
        ReaderWarning::Line(line) => warn(line),
        ReaderWarning::SeqId(warning) => post_seq_id_warning_of(&name, warning, &mut *warn),
    };
    let ids = process_ids(id_string, protein, true, true, line_number, &mut warn_named)
        .map_err(|error| error.message)?;
    Ok(BelievedDefline {
        title_search: pos,
        ids,
        range: (range_len > 0).then_some((range_start, range_end)),
    })
}

/// The first word of the defline line `defline` (with its `>`) as `ParseDefline` finds it with
/// the ids parsed: its start (the first byte after the `>` that is not a space) and its end (the
/// first byte from there that is not above `' '` as a signed `char`); `None` for a line without
/// one (`>` alone or spaces after it).
///
/// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta_reader_utils.cpp:157-186
pub(crate) fn first_word(defline: &[u8]) -> Option<(usize, usize)> {
    use crate::ncbi_str::{is_blank, is_space};
    let len = defline.len();
    if len <= 1 || is_blank(&defline[1..]) {
        return None;
    }
    let start = 1 + defline[1..]
        .iter()
        .position(|&byte| !is_space(byte))
        .unwrap_or(len - 1);
    let mut pos = start;
    while pos < len && (defline[pos] as i8) > (b' ' as i8) {
        pos += 1;
    }
    Some((start, pos))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:220-246
// `ReadSequencesToBlast` reads `-subject` into a scope of its own without a data loader, so a
// subject record with letters is found as itself whatever its ids say; the id lists of its
// formatters show a `gnl|BL_ORD_ID|n` id as they show a local id `Subject_N`: the title's first
// word in its place (`seq_id_list`), and n names no sequence of the subject set (probe of
// 2026-12-23: NCBI BLAST+ 2.17.0 shows `s1` for the record `gnl|BL_ORD_ID|1 s1` ahead of the
// record `s2`).
/// LOSAT's refusal of an id of a record, or `None`: a `gnl|BL_ORD_ID|n` id of a query and a Geninfo
/// import id. A subject record keeps its `gnl|BL_ORD_ID|n` id. The query refusal stands for every
/// run (`-db`, `-subject`, `-in_pssm`, `-in_msa`): with `-db` NCBI's database loader finds such a
/// query as the database's sequence n; NCBI's reading of one in the other runs is not compared.
/// `origin` names where the id comes from (`-parse_deflines`, the PSSM of `-in_pssm`, or the master
/// sequence of psiblast's `-in_msa` alignment).
pub(crate) fn refused_id(
    ids: &[ParsedSeqId],
    role: &str,
    origin: &str,
    program: &str,
) -> Option<anyhow::Error> {
    let fasta = |id: &ParsedSeqId| {
        let mut out = Vec::new();
        label::fasta(id, &mut out);
        String::from_utf8_lossy(&out).into_owned()
    };
    if role != "subject" {
        for id in ids {
            if matches!(id, ParsedSeqId::General(Dbtag { db, .. }) if db.as_slice() == b"BL_ORD_ID")
            {
                return Some(anyhow::anyhow!(
                    "the {role} Seq-id {} of {origin} names a database ordinal; this is not \
                     supported by LOSAT's {program}",
                    fasta(id)
                ));
            }
        }
    }
    for id in ids {
        // NCBI stops with `Cannot resolve gim|n` (probe of the review of DECISIONS 15).
        if matches!(id, ParsedSeqId::Giim(_)) {
            return Some(anyhow::anyhow!(
                "the {role} Seq-id {} of {origin} is a Geninfo import id, which NCBI BLAST+ \
                 cannot resolve; this is not supported by LOSAT's {program}",
                fasta(id)
            ));
        }
    }
    None
}

/// Where the ids of two records come from in the words of `duplicate_id`.
pub(crate) const UNDER_PARSE_DEFLINES: &str = " under -parse_deflines";

/// The ids that the records of a role read before have (`duplicate_id`): the subjects of a
/// reader, the queries of a scope (`query_batch::QueryScope`): the keys of `scope_keys` and
/// `kind_keys`, as the scope's one key store ([`crate::seqid::relation::QueryIndex`]) holds them.
pub(crate) trait SeenIds {
    /// Whether an id read before has the key `key`: of its `scope_keys` or its `kind_keys` (the
    /// own kind of its `version_keys` and its `name_held_keys`).
    fn holds(&self, key: u64) -> bool;

    /// Whether an id read before is `id`, whose `scope_keys` are `scope_keys`: one with its key, or
    /// in a query scope with its handle (`seqid::relation::QueryHandles`).
    fn holds_id(&self, _id: &ParsedSeqId, scope_keys: &[u64]) -> bool {
        scope_keys.iter().any(|&key| self.holds(key))
    }

    /// Whether an id read before has the same name as `id` with the opposite accession presence
    /// (`!accession`), whatever its release.
    fn has_other_name_kind(&self, id: &ParsedSeqId) -> bool;

    /// Adds the keys of the id `id` that `holds` asks; `scope_keys` are its `scope_keys`, which
    /// the caller made.
    fn add_id(&mut self, id: &ParsedSeqId, scope_keys: &[u64]);

    /// Notes that an id of a subject record is of one weak family with one read before.
    fn note_weak_pair(&mut self) {}
}

/// The weak families: Seq-ids that `scope_keys` tells apart and NCBI's scope may take for one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum WeakFamily {
    /// A name with and without an accession.
    Name,
    /// An accession with and without a version.
    Version,
}

/// The family by which `id` is weakly one with an id that `seen` holds.
fn weak_family(id: &ParsedSeqId, seen: &impl SeenIds) -> Option<WeakFamily> {
    if seen.has_other_name_kind(id) {
        return Some(WeakFamily::Name);
    }
    version_keys(id)
        .is_some_and(|(_, other)| seen.holds(other))
        .then_some(WeakFamily::Version)
}

/// `id` as LOSAT's refusals write it.
fn fasta(id: &ParsedSeqId) -> String {
    let mut out = Vec::new();
    label::fasta(id, &mut out);
    String::from_utf8_lossy(&out).into_owned()
}

/// The subject reader's `SeenIds` set: an `FxHashSet<u64>` with a 2-bit name-kind presence mask
/// (`name_kind_bit`) so opposite-kind name lookups skip hashing when no record of that kind exists.
#[derive(Debug, Default)]
pub(crate) struct SeenIdSet {
    keys: rustc_hash::FxHashSet<u64>,
    name_kinds: u8,
    weak_pair: bool,
}

impl SeenIdSet {
    /// Whether two subject records read so far are of one weak family (`duplicate_id`).
    pub(crate) fn weak_pair(&self) -> bool {
        self.weak_pair
    }

    fn add_record(&mut self, ids: &[ParsedSeqId]) {
        let mut keys = Vec::new();
        for id in ids {
            keys.clear();
            scope_keys(id, &mut keys);
            self.add_id(id, &keys);
        }
    }
}

impl SeenIds for SeenIdSet {
    fn holds(&self, key: u64) -> bool {
        self.keys.contains(&key)
    }

    fn has_other_name_kind(&self, id: &ParsedSeqId) -> bool {
        let bit = name_kind_bit(id);
        if bit == 0 || self.name_kinds & (bit ^ 0b11) == 0 {
            return false;
        }
        name_other_kind_keys(id).is_some_and(|keys| keys.iter().any(|key| self.keys.contains(key)))
    }

    fn add_id(&mut self, id: &ParsedSeqId, scope_keys: &[u64]) {
        self.keys.extend(scope_keys.iter().copied());
        self.name_kinds |= name_kind_bit(id);
        kind_keys(id, &mut self.keys);
    }

    fn note_weak_pair(&mut self) {
        self.weak_pair = true;
    }
}

impl SeenIds for HashSet<u64> {
    fn holds(&self, key: u64) -> bool {
        self.contains(&key)
    }

    fn has_other_name_kind(&self, id: &ParsedSeqId) -> bool {
        name_other_kind_keys(id).is_some_and(|keys| keys.iter().any(|key| self.contains(key)))
    }

    fn add_id(&mut self, id: &ParsedSeqId, scope_keys: &[u64]) {
        self.extend(scope_keys.iter().copied());
        kind_keys(id, self);
    }
}

/// LOSAT's refusal of the ids of a record, or `None`: an id that a record of the role read before
/// has: the subjects of a reader, the queries of a scope (`query_batch::QueryScopes`, which follows
/// full-id repeats via `RepeatQuery` and refuses partial id matches and `psiblast`
/// past-end repeats). The readers
/// refuse what `refused_id` refuses first. A name with and without an accession count as one id
/// for two records, and so do an accession with a version and the same accession without one for
/// two BLASTN queries (`dropin-survey-20261029/DI7/DECISIONS.md` 11, 12): those weak families are
/// refused for queries. Two subjects of one weak family are read and noted
/// (`SeenIds::note_weak_pair`; the search refuses the pairs with an untitled record,
/// `SubjectPairs`): every report of NCBI BLAST+
/// 2.17.0 shows each as its scope reads it, which LOSAT's reports model (line DBID items s7wk-a11
/// and s7v: the archive lists the record that the scope finds weakly among those read before,
/// `report::db_subject::archive_listed`; the tables show each record as itself, the pairwise
/// and XML reports group the records' hits by NCBI's Match of their ids,
/// `report::db_subject::rank_joins_in_hit`, and the prefetch off is refused at psiblast's and
/// deltablast's report, `report::db_subject::refuse_weak_reads`; NCBI-frozen rows `db.x7.s7.v.*`:
/// `.bp.f6` the tables, `.bp.f0` and `.bp.f5` one hit, `.bp.f8` one Seq-align per record,
/// `.bp.t2.cov` the group of the hit's first id). Adds the ids to `seen`, each after its checks
/// (its own keys answer none of them). A record of the other role is
/// `crate::seqid::id_scope::IdScope::add_record`'s. `program`: the program whose rules of the
/// queries' scope apply (BLASTN's, PSIBLAST's); `name`: the name in the refusal (`program`'s, or
/// the running application's where it runs another program's strategy). `origin` names where the
/// ids come from: [`UNDER_PARSE_DEFLINES`], or nothing for a strategy's subjects without the option.
pub(crate) fn duplicate_id(
    ids: &[ParsedSeqId],
    seen: &mut impl SeenIds,
    role: &str,
    origin: &str,
    program: &str,
    name: &str,
) -> Option<anyhow::Error> {
    // Where two queries are in one scope (`query_batch::QueryScopeSpan`): psiblast's batches
    // hold one query, after each of which NCBI's formatter empties the scope against a database
    // (`CBlastFormat::ResetScopeHistory`), so only `-subject` and outfmt 5 keep two, where NCBI
    // BLAST+ 2.17.0 searches the first's letters for both or crashes (review of RG Q1, S1; series
    // Q, Q1c; review 5 of line WQA D10, L3: g2a with `-subject` exits 1 with the reader's error
    // after two searched batches, g2b crashes, exit 139; probe 4 of line RG-KB item 7d: a repeat
    // read past its earlier record's end crashes with `-subject` and with `-db` in outfmt 5).
    let scope = match (role, program) {
        ("query", "PSIBLAST") => " with -subject or outfmt 5",
        ("query", _) => " in one query batch, or in any with -subject or outfmt 5",
        _ => "",
    };
    let mut keys = Vec::new();
    for id in ids {
        keys.clear();
        scope_keys(id, &mut keys);
        if seen.holds_id(id, &keys) {
            let why: std::borrow::Cow<'static, str> = match (role, program) {
                ("query", "PSIBLAST") => {
                    "NCBI BLAST+'s psiblast crashes where a repeat reads past its earlier record's \
                     end, or its scope picks among partial id matches"
                        .into()
                }
                ("query", _) => "NCBI BLAST+'s scope picks among partial id matches".into(),
                _ => subject_pair_reason(ids, id, &*seen, fasta).into(),
            };
            return Some(anyhow::anyhow!(
                "two {role} records have the Seq-id {}{origin}{scope} ({why}); this \
                 is not supported by LOSAT's {name}",
                fasta(id)
            ));
        }
        // The two weak families below (a name with and without an accession, an accession with
        // and without a version): the reports answer them for subjects.
        let family = weak_family(id, &*seen);
        if role != "query" {
            if family.is_some() {
                seen.note_weak_pair();
            }
            seen.add_id(id, &keys);
            continue;
        }
        if family == Some(WeakFamily::Name) {
            return Some(anyhow::anyhow!(
                "two {role} records have the name of {} with and without an \
                 accession{origin}{scope} (NCBI BLAST+ shows them as one sequence); this is not \
                 supported by LOSAT's {name}",
                fasta(id)
            ));
        }
        if program == "BLASTN" && family == Some(WeakFamily::Version) {
            return Some(anyhow::anyhow!(
                "two {role} records have the accession of {} with and without a \
                 version{origin}{scope} (NCBI BLAST+'s BLASTN writes a warning of its scope); \
                 this is not supported by LOSAT's {name}",
                fasta(id)
            ));
        }
        seen.add_id(id, &keys);
    }
    None
}

/// The `-subject` records of one weak family (`duplicate_id`), where a report that makes a title
/// for a record without one (`report::query_bioseq::FoundWriter::makes_titles`) may show one in
/// the other's place: what LOSAT refuses of them (`query_batch::SubjectFinds::resolve`).
#[derive(Debug, Default)]
pub(crate) struct SubjectPairs {
    /// The id of the first record that completes a pair with an untitled record.
    untitled: Option<(ParsedSeqId, WeakFamily)>,
    /// The ids of the records of the pairs, and the keys of the ids that they find weakly.
    paired: SeenIdSet,
    found: rustc_hash::FxHashSet<u64>,
}

impl SubjectPairs {
    /// The pairs among `subjects`: the ids of each record and whether it has a title.
    pub(crate) fn of<'a>(
        subjects: impl Iterator<Item = (&'a [ParsedSeqId], bool)> + Clone,
    ) -> Self {
        let mut pairs = Self::default();
        let (mut all, mut untitled) = (SeenIdSet::default(), SeenIdSet::default());
        for (ids, titled) in subjects.clone() {
            let others = if titled { &untitled } else { &all };
            pairs.untitled = ids
                .iter()
                .find_map(|id| Some((id.clone(), weak_family(id, others)?)));
            if pairs.untitled.is_some() {
                return pairs;
            }
            all.add_record(ids);
            if !titled {
                untitled.add_record(ids);
            }
        }
        let mut keys = Vec::new();
        for (ids, _) in subjects {
            if ids.iter().any(|id| weak_family(id, &all).is_some()) {
                pairs.paired.add_record(ids);
                ids.iter().for_each(|id| weak_keys(id, &mut keys));
                pairs.found.extend(keys.drain(..));
            }
        }
        pairs
    }

    /// LOSAT's refusal of a pair with an untitled record, in `program`'s words.
    pub(crate) fn untitled_refusal(&self, program: &str) -> Option<anyhow::Error> {
        let (id, family) = self.untitled.as_ref()?;
        let (what, id) = match family {
            WeakFamily::Name => ("an accession", format!("the name of {}", fasta(id))),
            WeakFamily::Version => ("a version", format!("the accession of {}", fasta(id))),
        };
        Some(anyhow::anyhow!(
            "two subject records have {id} with and without {what} under -parse_deflines, one of \
             them without a title (NCBI BLAST+'s reports make one and may then show one record in \
             the other's place); this is not supported by LOSAT's {program}"
        ))
    }

    /// LOSAT's refusal of the untitled query of the ids `ids`, where one is weakly or exactly one
    /// with an id of a record of a pair.
    pub(crate) fn query_refusal(
        &self,
        ids: &[ParsedSeqId],
        program: &str,
    ) -> Option<anyhow::Error> {
        let mut keys = Vec::new();
        let id = ids.iter().find(|&id| {
            keys.clear();
            scope_keys(id, &mut keys);
            if keys.iter().any(|&key| self.paired.holds(key))
                || weak_family(id, &self.paired).is_some()
            {
                return true;
            }
            keys.clear();
            kind_keys(id, &mut keys);
            keys.iter().any(|key| self.found.contains(key))
        })?;
        Some(anyhow::anyhow!(
            "the query {} has no title and is one sequence to NCBI BLAST+ with one of two subject \
             records that differ in a version or an accession under -parse_deflines (NCBI BLAST+'s \
             reports make a title and may then show one record in the other's place); this is not \
             supported by LOSAT's {program}",
            fasta(id)
        ))
    }
}

/// `CFastaReader::xSetSeqMol`: whether the first id whose accession names a molecule names a
/// protein, `None` when none does.
///
/// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:547-562
pub(crate) fn named_molecule(ids: &[ParsedSeqId]) -> Option<bool> {
    use crate::seqid::accguide::{F_NUC, F_PROT};
    for id in ids {
        let info = identify_seq_id(
            id,
            parse_flags::ANY_RAW | parse_flags::ANY_LOCAL,
            &mut |_| {},
        );
        if info & F_NUC != 0 {
            return Some(false);
        }
        if info & F_PROT != 0 {
            return Some(true);
        }
    }
    None
}

/// `CFastaReader::xSetSeqMol` for a defline read under `-parse_deflines`: parses the defline's
/// first word with `parse_believed_defline` and returns `named_molecule` of its ids, or
/// `None` when the defline does not parse or names neither molecule.
///
/// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:547-562
pub fn defline_named_molecule(defline: &[u8], protein: bool) -> Option<bool> {
    parse_believed_defline(defline, protein, "", 0, &mut |_| {})
        .ok()
        .and_then(|parsed| named_molecule(&parsed.ids))
}

/// `CFastaReader::x_NucOrProt`, in the reader's message about invalid letters: the molecule the
/// accession named, nothing without one.
///
/// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:2117-2125
pub(crate) fn nuc_or_prot(named: Option<bool>) -> &'static str {
    match named {
        Some(true) => "protein ",
        Some(false) => "nucleotide ",
        None => "",
    }
}

/// The Seq-hist alignment that NCBI's reader records in the Bioseq of a record whose first word
/// had a range (`x:10-40`), when it replaces the defline's ids with a generated one: the best of
/// the defline's ids and the range (`CFastaReader::PostProcessIDs`, `xCreateAlignment`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:619-645
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RangeHist {
    /// The best of the defline's ids (`FindBestChoice` with `BestRank`): the alignment's second
    /// row.
    pub old_id: ParsedSeqId,
    /// `ParseRange`'s 0-based start and end of the range (`TSeqPos`; the start is above the end
    /// for a range of the minus strand).
    pub start: u32,
    pub end: u32,
}

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta_reader_utils.cpp:175-216
/// The Seq-hist alignment that NCBI's reader of molecule `protein` records when it reads the
/// defline line `defline` (as read, with its `>`) with the ids (`-parse_deflines`,
/// `parse_believed_defline`): `Some` where the line's first word is Seq-ids with a range, `None`
/// where it is not. Whether a Bioseq holds one is not read from its line: a reader without the ids
/// (`fNoParseID`) makes none from the same line, and the title does not tell the two readings
/// apart (`>x:10-40<TAB>x:10-40` gives the title `x:10-40` to both). The reader marks the records
/// whose Bioseqs hold one as it reads them (`BelievedIds::hist`), and the Bioseq writer of the
/// archive and the strategy calls this for those with the kept defline
/// (`report::archive::bioseq::write_bioseq`).
pub(crate) fn range_hist(defline: &[u8], protein: bool) -> Option<RangeHist> {
    let parsed = parse_believed_defline(defline, protein, "", 0, &mut |_| {}).ok()?;
    let (start, end) = parsed.range?;
    let old_id = find_best(&parsed.ids, best_rank_score)?.clone();
    Some(RangeHist { old_id, start, end })
}

/// The local id `id_prefix` + `n` that `GenerateID` makes for a record without ids.
pub(crate) fn generated_ids(id: &str) -> Vec<ParsedSeqId> {
    vec![ParsedSeqId::Local(ObjectId::Str(id.as_bytes().to_vec()))]
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:463 (a record's
// Seq-loc id: `FindBestChoice` of its ids with `CSeq_id::BestRank`)
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:762-797
// (`SetupSubjects_OMF` reads the letters of each subject by its Seq-loc, `GetBlastSequence`; an
// exception of that read, `CSeqVector_CI: cannot locate segment at <length>`, ends the run with
// exit status 3)
/// The reason of `duplicate_id`'s refusal of the `-subject` record of the ids `ids` at `id`, the
/// first of them whose key a record read before has (each id before it passed the check, so no
/// record read before has its keys; `seen` holds the keys of the records read before and of the ids
/// before `id`; `fasta` writes an id as the refusal does): what NCBI BLAST+ 2.17.0 does with the
/// record. NCBI's set-up reads the letters of a subject by its Seq-loc id, the `BestRank` best of
/// its ids, which the scope finds in the earliest record that has that id: the record itself, or a
/// record read before it, whose letters are then read in its place and which stops the run with
/// that error where it is shorter. Hence:
/// - no record read before has the key of the Seq-loc id ([`scope_keys`]): NCBI reads the record's
///   own letters, and its reports may show one of the two records in the other's place, by the ids
///   of both and the format (`gb|X.1|N` then `gi|2|gb|X.1|N`: the second for both; `lcl|a` then
///   `lcl|a|gb|X.1|N`: each as its own);
/// - a record read before has the key of an id without an accession (a local, general, gi, PDB,
///   patent or GIBBSQ id, or a name alone; the key finds what the set-up finds, whatever the case
///   of the letters, and a patent whatever the kind of its number, `pat` or `pgp`): NCBI shows
///   that record in the later one's place (its id, title, length and letters), or stops with the
///   error where that record is shorter;
/// - a record read before has the key of an accession (the accession and version in any
///   alternative and with any name), where the set-up also tells the name and the alternative
///   (`seqid::mask_handle`), from the earlier record's ids, which the reader does not keep: NCBI
///   may show one in the other's place either way (another name of one accession: the first or
///   the second for both), or stop with the error (one handle: the same id twice, `gb|X.1|` and
///   `emb|X.1|`, a name in another case).
///
/// Probes of line RG-XT item subj-pair-other-handle, 2026-12-24: 21 pairs in BLASTP, BLASTN,
/// BLASTX, TBLASTN, TBLASTX and PSIBLAST, outfmt 0, 5, 6 and 11; 74 more pairs and sets of three
/// records in BLASTP and BLASTN, outfmt 0, 6 and 11 (and 5 for 51 of them), with the first record longer and shorter
/// (`>gi|7` of 320 letters, `>lcl|a` of 160, `>lcl|a|gi|7` of 200: the first in the third's place;
/// `>lcl|a` of 320, `>gi|7` of 160, `>lcl|a|gi|7` of 200: the error at 160).
fn subject_pair_reason(
    ids: &[ParsedSeqId],
    id: &ParsedSeqId,
    seen: &impl SeenIds,
    fasta: impl Fn(&ParsedSeqId) -> String,
) -> String {
    // `scope_keys` gives an id at most one key.
    let key = |of: &ParsedSeqId| {
        let mut key = None;
        scope_keys_with(of, |each| key = Some(each));
        key
    };
    // The Seq-loc id, where a record read before has its key: not an id before `id` that has it.
    let held = find_best(ids, best_rank_score).filter(|&best| {
        key(best).is_some_and(|best_key| {
            let mut before = ids.iter().take_while(|&other| !std::ptr::eq(other, id));
            seen.holds(best_key) && !before.any(|other| key(other) == Some(best_key))
        })
    });
    let Some(best) = held else {
        return "NCBI BLAST+ may show one in the other's place".to_owned();
    };
    if best.textseq().is_none_or(|text| text.accession.is_none()) {
        format!(
            "NCBI BLAST+ shows the earlier record of {} in the later one's place, or stops with an \
             error where that record is shorter",
            fasta(best)
        )
    } else {
        format!(
            "NCBI BLAST+ may show the earlier record of {} in the later one's place or the other \
             way round, or stop with an error where that record is shorter",
            fasta(best)
        )
    }
}

#[cfg(test)]
#[path = "believed_tests.rs"]
mod tests;
