//! A database sequence with parsed Seq-ids in the reports: what each format prints of its
//! definition lines (`seqid::DeflineSet`), chosen and printed by the functions of `seqid`.
//!
//! NCBI's formatters find a subject again by its Seq-align id: the scope gives the Bioseq of
//! the definition line that holds the id (`DeflineSet::bioseq_defline`, the "target") with
//! the whole set as a user object. The ids and title of the target are the Bioseq's (tabular
//! `sseqid`, `sacc`, `saccver`, the description titles of outfmt 0, the XML `Hit_accession`);
//! the formats that show every definition line read the set (the outfmt 0 alignment heading,
//! the XML `Hit_def`, the XML2 and JSON `HitDescr` list, `stitle`).
//!
//! A database without parsed Seq-ids keeps its own path (the title and `gnl|BL_ORD_ID|n`,
//! `algorithm::common::database::stored_title`); `SeqDb::read_header` tells the two apart.
//!
//! LOSAT writes the names of the sequence it searched. NCBI's formatters look the Seq-align id
//! up again in the database, and where the lookup finds another sequence first (an accession
//! without a version after the same accession with one, `gb|X.1|` and `emb|X.1|`, `lcl|X` after
//! `gb|X.1|`: PLAN §9.6 of line DBID) they write that sequence's names and letters, or stop.
//! LOSAT looks the id up as NCBI does (`seqdb::lookup::SeqidLookup`, `found_instead`) and refuses
//! such a subject where a format reads its Bioseq (`fetched`). The two-letter PDB chains of one
//! molecule (`A`, `AA`, `B`) are not such a case (probe of the ID2a review).

use crate::seqdb::DbSequence;
use crate::seqid::defline_set::{
    alignment_line_id, compare, description_id, held_by_own_lines, replaces_an_id, seq_id_list,
    tabular_id, BioseqLines, Sic, TabularId,
};
use crate::seqid::mask_handle::{handle_tree, mask_handle_order, mask_handle_packed};
use crate::seqid::model::PatentNumber;
use crate::seqid::rank::{find_best, text_score};
use crate::seqid::relation::{self, weak_match_ends_of, HandleRank, LoadedFind};
use crate::seqid::{label, BlastDefline, DeflineSet, ParsedSeqId};

use super::blast_xml::HitTaxonomy;
use super::defline::{
    bioseq_facts, bioseq_title_from_source, first_word, generate_bioseq_defline, BioseqFacts,
    Defline, SourceTaxname, UnknownEncoding,
};
use super::html_ids::{self, HtmlHeading};

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:144-145
/// `kMaxDescrLength`: the length past which the outfmt 0 description's walk of the definition
/// lines stops (`ParsedSubject::description_meets_lineless_line`).
const MAX_DESCRIPTION_LENGTH: usize = 4096;

/// A reported database sequence with parsed Seq-ids: its definition lines, its Seq-align id
/// and the definition line of its Bioseq.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParsedSubject {
    set: DeflineSet,
    alignment_id: ParsedSeqId,
    /// The first Seq-id of the subject's own database sequence where this is a holder's record
    /// ([`ParsedSubject::shown_by`]), which keeps the subject's masks ([`ParsedSubject::masks_id`]);
    /// `None` for a sequence's own record.
    masks_id: Option<Box<ParsedSeqId>>,
    /// The definition line of the subject Bioseq: `DeflineSet::bioseq_defline` of the Seq-id that
    /// NCBI's data loader builds it for (`loader_id`; of `alignment_id` but where another line
    /// holds the Seq-id of its handle, `handle_lookup`).
    target: u32,
    /// The definition line whose title the description line of a pairwise report writes: the
    /// line of the Bioseq that its second lookup, by the display id, gives (`described_by`; the
    /// target but where a holder's record names another, [`HitLoads::described_line`], or where
    /// the hit's list chooses another, [`Self::under_hit_lists`]).
    described: u32,
    /// The record of another Bioseq whose title the description line writes, with that Bioseq's
    /// molecule ([`ParsedSubject::with_molecule`]), where its second lookup, by the display id,
    /// finds a Bioseq that LOSAT holds as a record, not a line of this sequence
    /// (`set_described_as`: a query of the request, in blast_formatter, whose molecule is not the
    /// database's in tblastn and blastx); `None` for the lines' own title (`described`). The
    /// record is shared with its maker (a found query's Bioseq, `report::shown_bioseq::FoundBioseq`),
    /// not copied (line RG item X7-3 b-6b P4), and carries that Bioseq's molecule.
    described_other: Option<std::sync::Arc<ParsedSubject>>,
    /// The Seq-align id of the hit that the description line describes where it is another id than
    /// the subject's own (`alignment_id`): one Bioseq that NCBI's scope holds for several ids is
    /// one subject in blast_formatter, whose hits each have the line of their own id
    /// ([`ParsedSubject::describing`]), and a query's record in a found subject's place has the
    /// subject's id ([`ParsedSubject::in_place_of`]). Only the description line reads it
    /// (`described_id`).
    described_id: Option<Box<ParsedSeqId>>,
    /// Whether this record's Bioseq is a protein where that is not the database's molecule
    /// ([`ParsedSubject::with_molecule`]: a query's record found in a subject's place or written
    /// for its description); `None` for a Bioseq of the database's (or `-subject`'s) molecule,
    /// which the callers pass ([`ParsedSubject::bioseq_protein`]).
    molecule: Option<bool>,
    /// Whether NCBI's formatters find no Bioseq by the Seq-align id whatever its lookup gives
    /// (`new`, `fetched`).
    unfetchable: bool,
    /// What NCBI's lookup of the Seq-align id gives (`resolved`, the one producer
    /// `common::database::HeaderReader::resolution`): the answer where it is not this sequence
    /// (`found`, refused by `fetched`), the sequence that it gives first where that is another
    /// one, the header with a UTF8String that it reads (`scope_utf8_read`), and in an API call
    /// after the first the holders listed from the database ([`ScopeResolution`]).
    resolution: ScopeResolution,
    /// Whether NCBI's data loader does not serve this sequence for its Seq-align id although
    /// its lookup gives it (`scope_finds_none`).
    scope_finds_none: bool,
    /// Whether the data loader's build of the Bioseq throws: another id of the sequence holds the
    /// Seq-id of the Seq-align id's handle, but no definition line does as the load reads the
    /// ids (`HandleLookup::Throws`, `bioseq_load_throws`); with it, whether deltablast's domain
    /// database gives the length ([`OwnBuild`]).
    own_build: OwnBuild,
    /// The sequence of the database that this subject is (`in_database`; `None` for a `-subject`
    /// record), by which the run's loads name it ([`ScopeWalk`]).
    sequence: Option<DbSequence>,
    /// `-show_gis`: the outfmt 0 description line and heading show it (`description`, `heading`).
    show_gis: bool,
    /// The name of the organism of the subject Bioseq's first source, from which NCBI makes its
    /// title (`with_source`).
    source: SourceTaxname,
    /// What a `-subject` record (`of_record`) is: a Bioseq of the request, its one line its own
    /// ids and title; `None` for a sequence of a database.
    record: Option<RequestRecord>,
    /// The strings of the Seq-aligns' `use_this_seqid` (`under_positive_list`), or those that
    /// blast_formatter reads of a hit's Seq-aligns (`under_hit_lists`); empty without a list.
    use_this_seqid: Vec<Vec<u8>>,
    /// Whose list `use_this_seqid` is.
    listed_by: ListedBy,
    /// `tabular_saccver`, kept for the reports of later query batches.
    saccver: std::sync::OnceLock<Option<std::sync::Arc<[u8]>>>,
    /// `reported_keys`, made at the first report that asks.
    reported_keys: std::sync::OnceLock<crate::seqid::relation::ReportedKeys>,
    /// `skipped_id`, made at the first line that asks.
    skipped_id: std::sync::OnceLock<Vec<u8>>,
    /// The titles that NCBI generates of a Bioseq of the request from the whole Bioseq (its own
    /// descriptors: `with_bioseq_titles`); `None` for a database sequence and a record from
    /// FASTA, whose titles `bioseq_title` makes of the line's title. One allocation of both texts
    /// (no box of its own): a database sequence's record holds none.
    titles: Option<crate::report::defline::BioseqTitles>,
    /// blast_formatter's hit of this subject (`in_hit`), where the hit's Seq-aligns are not all
    /// of one Bioseq, as the hit's index plus 1: `None` elsewhere. A `NonZeroU32` so that the
    /// field fits the struct's padding (the size of a subject without it).
    hit: Option<std::num::NonZeroU32>,
}

// The size of a subject on 64-bit targets and on 32-bit ones (the Web build), so that a field added
// later shows here. `titles` takes 16 and 8 bytes of it (the pointer and length of the one
// allocation of a request Bioseq's two titles), which every database subject pays without holding
// a title: one per reported database subject with parsed Seq-ids of a query batch (at most the
// database's sequences, and at most the batch's queries times `-max_target_seqs`). `described_id`
// takes 8 bytes on 64-bit targets.
const _: () = assert!(
    std::mem::size_of::<Option<crate::report::defline::BioseqTitles>>()
        == 2 * std::mem::size_of::<usize>()
        && std::mem::size_of::<crate::report::defline::BioseqTitles>()
            == 2 * std::mem::size_of::<usize>()
);
#[cfg(target_pointer_width = "64")]
const _: () = assert!(std::mem::size_of::<ParsedSubject>() == 704);
#[cfg(target_pointer_width = "32")]
const _: () = assert!(std::mem::size_of::<ParsedSubject>() == 416);

/// A `-subject` record ([`ParsedSubject::of_record`]), in one field of its subject.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct RequestRecord {
    /// Whether the reports show it as a record without `-parse_deflines`
    /// (`BelievedIds::subject_local`): only its tabular ids are its own (`shown_as_record`).
    local: bool,
    /// How its heading is written.
    heading: RecordHeading,
}

/// How the heading of a `-subject` record is written, by the binary definition lines that its
/// Bioseq holds ([`ParsedSubject::set_binary_lines`]), which `CSeqDB::ExtractBlastDefline` returns
/// for its handle.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RecordHeading {
    /// As a Bioseq without Blast-def-lines, which it is (`heading_of_bioseq`).
    Bioseq,
    /// As a Bioseq with Blast-def-lines, with its generated title: that of a line without a title,
    /// and of one whose title is the generated one.
    Lines,
    /// As a Bioseq with Blast-def-lines, with its own title, which is that of each line.
    LinesOwnTitle,
}

/// Whose "use this seqid" list a subject has, and which parts of a pairwise report read it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum ListedBy {
    /// The database's positive list: the heading of a Seq-align that is not split.
    #[default]
    Database,
    /// The archive's Seq-align that the hit's heading heads.
    Heading,
    /// The archive's first Seq-align of the hit, by its scores in the description table: the
    /// description line alone.
    Description,
    /// Both of the archive's.
    HeadingAndDescription,
}

/// Whether the data loader's build of the Bioseq by the Seq-align id throws (the subject's own;
/// after [`ParsedSubject::thrown_by_domain`], that of the domain database's sequence), with
/// whether [`ParsedSubject::length_by_domain`] noted that deltablast's domain database
/// (`-show_domain_hits`) gives the length where `-db`'s throw stays. Without the note a build's
/// throw keeps its length too ([`ParsedSubject::throw_keeps_length`]), which can be the domain
/// database's. The two do not depend on each other; one value holds both, so that a subject takes
/// no more bytes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum OwnBuild {
    /// It does not throw.
    #[default]
    Built,
    /// It does not throw, and the domain database's length is noted.
    BuiltDomainLength,
    /// It throws.
    Throws,
    /// It throws, and the domain database's length is noted.
    ThrowsDomainLength,
}

impl OwnBuild {
    /// The build that throws where `throws`, without a note of the length.
    fn throwing(throws: bool) -> Self {
        if throws {
            Self::Throws
        } else {
            Self::Built
        }
    }

    /// Whether the build throws.
    fn throws(self) -> bool {
        matches!(self, Self::Throws | Self::ThrowsDomainLength)
    }

    /// Whether the domain database's length is noted.
    fn domain_length(self) -> bool {
        matches!(self, Self::BuiltDomainLength | Self::ThrowsDomainLength)
    }

    /// The same build, with the note of the domain database's length.
    fn with_domain_length(self) -> Self {
        if self.throws() {
            Self::ThrowsDomainLength
        } else {
            Self::BuiltDomainLength
        }
    }
}

/// The `use_this_seqid` strings of a database subject, `subject` when it has parsed Seq-ids: a
/// sequence without them has a `general` id of `BL_ORD_ID`, which is neither a text Seq-id nor a
/// GI (`ParsedSubject::under_positive_list`).
pub fn use_this_seqid(subject: Option<&ParsedSubject>) -> &Vec<Vec<u8>> {
    subject.map_or(
        &crate::report::record::NO_USE_THIS_SEQID,
        ParsedSubject::use_this_seqid,
    )
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2743-2747
/// Whether `id` is an accession with a version, which `CScope::GetAccVer` (the
/// `eGetId_ForceAcc` of `forced_accession`) gives back as it is, without a lookup.
pub(crate) fn is_acc_ver(id: &ParsedSeqId) -> bool {
    id.textseq().is_some_and(text_acc_ver)
}

/// Whether the text Seq-id `id` has an accession and a version (`is_acc_ver`).
fn text_acc_ver(id: &crate::seqid::model::TextseqId) -> bool {
    id.accession.is_some() && id.version.is_some()
}

/// `AdjustSeqIdType` with `eGetId_ForceAcc` (`ParsedSubject::sam_id`) of a Bioseq with the ids
/// `ids` and the Seq-align id `alignment_id`.
pub fn forced_accession<'a>(
    alignment_id: &'a ParsedSeqId,
    ids: impl IntoIterator<Item = &'a ParsedSeqId>,
) -> &'a ParsedSeqId {
    if is_acc_ver(alignment_id) {
        return alignment_id;
    }
    let mut found = None;
    for id in ids {
        if let Some(text) = id.textseq() {
            found = Some(id);
            if text_acc_ver(text) {
                break;
            }
        }
    }
    found.unwrap_or(alignment_id)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:996-998
/// What the reports that read a subject's Bioseq by its Seq-align id write of it
/// ([`ParsedSubject::fetched_with_scope`]): its taxids or their names (`taxonomy`: outfmt 13 to
/// 16, a table of taxonomy fields, the organism report of outfmt 18). A subject whose handle is
/// empty (`ParsedSubject::empty_handle`) is written by every report as NCBI writes it, the
/// organism report leaving its HSPs out (`report::tax_report::TaxSubjects::throws`); the check of
/// each query's hits refuses it where NCBI shows it and another hit as one and the two are not
/// copies of one record (`common::database::check_joined_hits`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BioseqReads {
    pub taxonomy: bool,
}

/// What NCBI's lookup of a subject's Seq-align id in its database finds where that is not the
/// subject (`ParsedSubject::found_instead`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FoundInstead {
    /// Another sequence of the database (`DbSequence`) first: NCBI's formatters show it where
    /// its ids compare equal to the Seq-align id, else no sequence.
    Sequence(DbSequence),
    /// Another sequence of the database (`DbSequence`) with the same definition lines but for
    /// their taxids and the same letters (the same record in two databases made with other
    /// taxids), that the lookup gives first or that also holds the Seq-align id: NCBI's
    /// formatters can show it for the subject, which only the reports that write the subject's
    /// taxids show apart (`fetched`).
    OtherTaxids(DbSequence),
    /// Such a sequence, also with the same taxids in another volume, that every report that
    /// reads the Bioseq can show apart, for the reason given.
    CopyApart(DbSequence, CopyApart),
    /// No sequence.
    Nothing,
    /// The lookup fails on a file of the database (`LookupFailure`): NCBI's formatters, and its
    /// prefetch, stop with the `CSeqDBException`.
    Failed(LookupFailure),
    /// The lookup throws this exception on the id itself before it reads a file
    /// (`SeqidLookup::throws_on_id`: a `gnl|PIG|abc` or `gnl|BL_ORD_ID|zz` that makeblastdb stores
    /// with a text tag, `CObject_id::GetId`'s `CInvalidChoiceSelection`; a `gnl|ti|xyz`,
    /// `NStr::StringToInt8`'s `CStringException`): NCBI's prefetch catches it with its warning
    /// (`ParsedSubject::prefetch_fails`), which ends its loads, and its formatters, which then
    /// load the batch's subjects one by one, meet it where they load the subject
    /// (`ParsedSubject::lookup_throws`): each format writes it as where a lookup fails on a file
    /// with the prefetch off (`FormatThrow`, `HitLoad::Throws`; line DBID pfoff-7), and a run that
    /// it ends ends with `Error: ` and its `what()`, exit status 255 (`cli::NativeError::exception`).
    ThrowsOnId(crate::ncbi_exception::NcbiException),
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-939 (cited at `ScopeWalk::load`)
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
// In an API call after the first (`LoadsBefore::unrecorded`), LOSAT has no record of what the
// calls before loaded into the BLAST database data loader (`m_Ids`, kept for the run), so the
// sequences that hold an id by which NCBI's places can give one of them for a Seq-align id are
// listed from the database (`common::database::HeaderReader::unrecorded_holders`): the loader's,
// those with an id of the Seq-align id's handle on any definition line; the scope's, those whose
// definition line of their own Seq-align id holds an id that the scope takes for it or matches
// weakly (review 3 of line DBID pfoff-4, M1).
/// The other sequences of the database that hold an id by which NCBI's places may give one of
/// them for the Seq-align id of a subject, listed only in an API call after the first, whose
/// calls before LOSAT has no record of ([`ScopeWalk`] with `unrecorded`): any of them may have
/// been loaded there.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ScopeHolders {
    /// The holders of an id of the Seq-align id's own `CSeq_id_Handle`
    /// (`seqid::mask_handle::mask_handle_key`) in any of their definition lines, which the BLAST
    /// database data loader gives for it from the ids of the sequences that it loaded (`m_Ids`)
    /// for the rest of the run, in every format.
    pub loader: Holders,
    /// The holders of an id that NCBI's scope finds for it in its index, in the definition line by
    /// which their load made their Bioseq (an id that it takes for it,
    /// `defline_set::scope_keys`, or one that it matches weakly, `id_scope::weak_keys`), which the
    /// scope holds to the end of the run in outfmt 5 (`RunThrow::keeps_scope`).
    pub scope: Holders,
}

/// A list of [`ScopeHolders`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Holders {
    /// These sequences, in the order of their ordinal ids (none: no other sequence holds such an
    /// id).
    Listed(Vec<DbSequence>),
    /// LOSAT cannot make the list, for this reason (written only in LOSAT's refusal): it fails on
    /// a file, or it asks for the weak matches of a name, or of a `pir` or `prf` id, which a
    /// version 5 database cannot list.
    Unknown(String),
}

impl Default for Holders {
    fn default() -> Self {
        Holders::Listed(Vec::new())
    }
}

impl Holders {
    /// The first of these holders (`Some(None)` where LOSAT cannot list them).
    fn first(&self) -> Option<Option<DbSequence>> {
        match self {
            Holders::Listed(holders) => holders.first().copied().map(Some),
            Holders::Unknown(_) => Some(None),
        }
    }

    /// Why LOSAT cannot list these holders.
    fn unknown(&self) -> Option<&str> {
        match self {
            Holders::Unknown(why) => Some(why),
            Holders::Listed(_) => None,
        }
    }
}

/// What NCBI's lookup of a subject's Seq-align id gives (step 4 of [`ScopeWalk::load`], made
/// once per subject: `common::database::HeaderReader::resolution`, the one producer): the
/// answer where it is not the subject ([`FoundInstead`]), the sequence that it gives first where
/// that is another one (`gives`: also a copy of the record that the reports show as the
/// subject; its blob is what the load then holds), the header with a UTF8String that the lookup
/// reads (`utf8`, posted where the lookup is made), and in an API call after the first the
/// holders that LOSAT lists from the database ([`ScopeHolders`]).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ScopeResolution {
    pub found: Option<FoundInstead>,
    pub gives: Option<DbSequence>,
    /// The keys of the sequence that the lookup gives where its record differs
    /// (`FoundInstead::Sequence`: its blob registers its own lines, `ParsedSubject::shown_keys`).
    pub gives_keys: Option<std::sync::Arc<BlobKeys>>,
    /// Whether NCBI's data loader keeps the sequence that the lookup gives where its record
    /// differs and what it builds of it (`FoundInstead::Sequence`; [`GivenBuild`]). One field, so a subject keeps no more
    /// bytes than before line DBID hr-2a's review 3 M2 (max RSS with the prefetch off, 200,000
    /// subjects).
    pub gives_build: GivenBuild,
    pub utf8: Option<crate::seqdb::VolumeRecord>,
    pub unrecorded: ScopeHolders,
}

/// LOSAT's words for a sequence whose blob the data loader holds for a Seq-align id, and whose
/// Bioseq the scope does not find by it.
const NO_BIOSEQ_OF_ID: &str = "whose Bioseq NCBI BLAST+'s scope does not get for that id";

/// LOSAT's words, after a Seq-align id, for the empty handle of an id for which the ids of the
/// run's earlier loads give the database sequence `holder` ([`GivenBuild::Registered`],
/// [`NO_BIOSEQ`]).
pub(crate) fn registered_cause(holder: DbSequence) -> String {
    format!("by which the ids that earlier loads of the run registered give database sequence {holder}, {NO_BIOSEQ_OF_ID}")
}

/// What NCBI's data loader makes of the sequence that the lookup of a Seq-align id gives first
/// where its record differs (`FoundInstead::Sequence`; `common::database::scope_bioseq`):
/// whether the loader keeps it and what it builds (`x_GetOid`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum GivenBuild {
    /// Not read: the lookup gives no such sequence, or that sequence's header cannot be read
    /// (an ordinal header, `gnl|BL_ORD_ID|` of its own number, is read as its line, whose Bioseq
    /// NCBI's scope gets: `common::database::bioseq_lines`, line RG-KB item 12i-b). The
    /// subject's refusal is the lookup's.
    #[default]
    Unread,
    /// A Bioseq that NCBI's scope does not get for the Seq-align id, so its handle is null: the
    /// data loader does not keep that sequence, or the line it builds the Bioseq of does not hold
    /// the id as the scope finds it (`gi|777` of `lcl|777 ^A gi|777`; `pdb|1ABC|` of
    /// `pdb|1ABC|AB`, line RG-KB item 12i; `common::database::scope_bioseq`): that sequence's
    /// length, which NCBI's `GetSequenceLength` reads by the Seq-align id without the Bioseq
    /// (`ParsedSubject::given_length`).
    Null(usize),
    /// As [`GivenBuild::Null`], of the sequence that the ids of the run's earlier loads give, and
    /// not the lookup ([`ParsedSubject::emptied_by`]): the length of the lookup's sequence.
    Registered(usize),
    /// A Bioseq that holds the Seq-align id (the scope finds it by an id of its definition line
    /// that holds the id or its local form, `scope_bioseq`'s `bioseq`): a holder whose record the
    /// writers write ([`ParsedSubject::lookup_gives_holder`]).
    Bioseq,
    /// A Bioseq that NCBI's scope gets for the Seq-align id or not by the Seq-id handles that
    /// the run holds besides that sequence's own (`kept_bioseq`'s `LoadedFind::Unsure`, line
    /// RG-KB item 12i-c), which LOSAT does not know: refused
    /// ([`ParsedSubject::scope_unsure_reason`]).
    Unsure,
    /// The build throws (none of its definition lines holds the Seq-align id as the load reads
    /// the ids, `scope_bioseq`'s `throws`; `ParsedSubject::bioseq_load_throws`): that sequence's
    /// length, which NCBI's `GetSequenceLength` reads by the Seq-align id without the Bioseq
    /// (`ParsedSubject::thrown_length`).
    Throws(usize),
}

impl GivenBuild {
    /// The length of the sequence whose build throws ([`GivenBuild::Throws`]).
    pub fn thrown_length(self) -> Option<usize> {
        match self {
            GivenBuild::Throws(length) => Some(length),
            GivenBuild::Unread
            | GivenBuild::Null(_)
            | GivenBuild::Registered(_)
            | GivenBuild::Bioseq
            | GivenBuild::Unsure => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    /// The length that NCBI's `GetSequenceLength` reads of the sequence that the lookup gives,
    /// where the formatters read no Bioseq of it for the Seq-align id: its build throws
    /// ([`GivenBuild::Throws`]) or the scope gets none ([`GivenBuild::Null`]).
    pub fn read_length(self) -> Option<usize> {
        match self {
            GivenBuild::Throws(length)
            | GivenBuild::Null(length)
            | GivenBuild::Registered(length) => Some(length),
            GivenBuild::Unread | GivenBuild::Bioseq | GivenBuild::Unsure => None,
        }
    }
}

/// The key of a `CSeq_id_Handle` (`seqid::mask_handle::mask_handle_key`) in NCBI's places that
/// [`ScopeWalk`] keeps: 128 bits of the key's bytes (two 64-bit SipHash values), so a run keeps
/// small keys. Two handles share a key with a chance below 2^-100 per pair.
pub(crate) type HandleKey = u128;

/// A subject of a batch's prefetch ([`ScopeWalk::bulk`]): its place in NCBI's pass (the piece,
/// then its handle's order in the piece, [`pass_places`]), its handle, its key and the subject.
type BulkEntry<'p> = ((u32, u64), Option<HandleKey>, usize, &'p ParsedSubject);

/// The most Seq-align ids that NCBI's prefetch resolves in one pass; with more it sorts them by
/// `CSortableSeq_id` and resolves pieces of [`PASS_PIECE`] ([`pass_places`]).
pub(crate) const PASS_ONE_PIECE_IDS: usize = 200;

/// The ids of each piece of a pass of more than [`PASS_ONE_PIECE_IDS`], but the last, which takes
/// what remains where that is at most [`PASS_LAST_PIECE`].
const PASS_PIECE: usize = 100;

/// See [`PASS_PIECE`].
const PASS_LAST_PIECE: usize = 150;

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3299, 3340-3368
// NCBI reference (598d8ae6): c++/src/objmgr/seq_id_sort.cpp:144-163
// NCBI's prefetch (`GetBioseqHandles`) sorts the batch's ids by `CSortableSeq_id` and keeps one of
// equal handles; with more than 200 it resolves pieces of 100 in that order (the last piece takes
// what remains where at most 150 do), each piece through one map of `CSeq_id_Handle`'s order, so
// a blob of an earlier piece registers a later piece's handles before that piece asks the loader
// (line DBID ord-hold, `R/ad43/ordh/big260`: NCBI gives the holder of `gb|ZZ000001.1|`, whose own
// handle comes first in `CSeq_id_Handle`'s order).
/// Sets the place of each subject of a batch's prefetch, `keyed` (each with its handle's order in
/// the place's second field), in NCBI's pass: one piece where the batch has at most
/// [`PASS_ONE_PIECE_IDS`] distinct handles; else the piece of its handle in their
/// `CSortableSeq_id` order (`seqid::defline_set::compare_sortable`). Where that order does not
/// decide which of two handles comes first at a piece's end (a tie of the sort, which NCBI's
/// `std::sort` puts either way), and where LOSAT does not know how many ids NCBI's pass has (a
/// Seq-align id without a handle that LOSAT knows: NCBI makes one for each Seq-align of a text id
/// with neither accession nor name), the pieces that LOSAT cannot tell apart are one place: their
/// subjects are one group in an order that LOSAT does not know (`ScopeWalk::bulk_ties`).
fn pass_places(keyed: &mut [BulkEntry<'_>]) {
    if keyed.iter().any(|&(_, handle, _, _)| handle.is_none()) {
        for entry in keyed.iter_mut() {
            entry.0 = (0, 0);
        }
        return;
    }
    // At most as many distinct handles as subjects: one piece.
    if keyed.len() <= PASS_ONE_PIECE_IDS {
        return;
    }
    let sortable = |a: &BulkEntry<'_>, b: &BulkEntry<'_>| {
        crate::seqid::defline_set::compare_sortable(&a.3.alignment_id, &b.3.alignment_id)
            .unwrap_or(std::cmp::Ordering::Equal)
    };
    // In place (no copy of the batch's ids): the subjects in `CSortableSeq_id` order, those of one
    // handle together.
    keyed.sort_unstable_by(|a, b| sortable(a, b).then(a.1.cmp(&b.1)));
    let distinct = 1 + keyed
        .windows(2)
        .filter(|pair| pair[0].1 != pair[1].1)
        .count();
    if distinct <= PASS_ONE_PIECE_IDS {
        return;
    }
    // The ids of the piece that starts at the `at`th distinct handle.
    let piece_ids = |at: usize| pass_piece_ids(distinct - at);
    let (mut piece, mut piece_start, mut ordered) = (0u32, 0usize, true);
    let (mut id, mut next_piece) = (0usize, piece_ids(0));
    for at in 0..keyed.len() {
        if at > 0 && keyed[at].1 != keyed[at - 1].1 {
            id += 1;
            if id == next_piece {
                next_piece += piece_ids(id);
                if sortable(&keyed[at - 1], &keyed[at]) == std::cmp::Ordering::Less {
                    (piece, piece_start, ordered) = (piece.saturating_add(1), at, true);
                } else if ordered {
                    // A tie at the piece's end: this piece joins the one before, unordered.
                    ordered = false;
                    for entry in &mut keyed[piece_start..at] {
                        entry.0 .1 = 0;
                    }
                }
            }
        }
        let order = if ordered { keyed[at].0 .1 } else { 0 };
        keyed[at].0 = (piece, order);
    }
}

/// The ids of the piece of a pass of more than [`PASS_ONE_PIECE_IDS`] distinct handles that starts
/// where `rest` of them are left: [`PASS_PIECE`], or all of them where at most
/// [`PASS_LAST_PIECE`] are left (the one owner of NCBI's rule: [`pass_places`], [`pass_pieces`]).
fn pass_piece_ids(rest: usize) -> usize {
    if rest > PASS_LAST_PIECE {
        PASS_PIECE
    } else {
        rest
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3299, 3340-3368
/// The piece of NCBI's prefetch pass ([`pass_places`]) of each of `ids`, every Seq-align subject
/// id of a prefetch (repeats allowed): all 0 where they have at most [`PASS_ONE_PIECE_IDS`]
/// distinct handles. Each piece's lookups in the request's data sources come before its loads,
/// and a later piece's after them (line RG-F3 item WKF, probe X1L: a load of piece 1 registers
/// an id that blocks a weak find of piece 2). `None` where LOSAT does not know the pieces, as in
/// [`pass_places`]: an id without a handle that LOSAT knows, or a tie of the sort at a piece's
/// end.
pub(crate) fn pass_pieces(ids: &[&ParsedSeqId]) -> Option<Vec<u32>> {
    let mut pieces = vec![0u32; ids.len()];
    if ids.len() <= PASS_ONE_PIECE_IDS {
        return Some(pieces);
    }
    let mut keyed = ids
        .iter()
        .enumerate()
        .map(|(at, &id)| handle_key(id).map(|key| (key, at)))
        .collect::<Option<Vec<_>>>()?;
    let sortable = |a: usize, b: usize| {
        crate::seqid::defline_set::compare_sortable(ids[a], ids[b])
            .unwrap_or(std::cmp::Ordering::Equal)
    };
    keyed.sort_unstable_by(|a, b| sortable(a.1, b.1).then(a.0.cmp(&b.0)));
    let distinct = 1 + keyed
        .windows(2)
        .filter(|pair| pair[0].0 != pair[1].0)
        .count();
    if distinct <= PASS_ONE_PIECE_IDS {
        return Some(pieces);
    }
    let (mut piece, mut id, mut next_piece) = (0u32, 0usize, pass_piece_ids(distinct));
    for at in 0..keyed.len() {
        if at > 0 && keyed[at].0 != keyed[at - 1].0 {
            id += 1;
            if id == next_piece {
                next_piece += pass_piece_ids(distinct - id);
                if sortable(keyed[at - 1].1, keyed[at].1) != std::cmp::Ordering::Less {
                    return None;
                }
                piece += 1;
            }
        }
        pieces[keyed[at].1] = piece;
    }
    Some(pieces)
}

/// The first Seq-align id (in `CSeq_id::CompareOrdered` order) of each handle info
/// (`seqid::mask_handle::mask_info_key`) among the ids of a prefetch, `keyed`: the id whose handle
/// made the info ([`ScopeWalk::bulk_made`]); `None` where that order has no answer.
type MadeInfos<'p> = rustc_hash::FxHashMap<Vec<u8>, Option<&'p ParsedSeqId>>;

/// [`MadeInfos`] of the ids of `keyed`, made only for a prefetch with a group to order
/// ([`made_order`]).
fn made_infos<'p>(keyed: &[BulkEntry<'p>]) -> MadeInfos<'p> {
    let mut infos = MadeInfos::default();
    for &(_, _, _, subject) in keyed {
        let id = &subject.alignment_id;
        let Ok(Some(info)) = crate::seqid::mask_handle::mask_info_key(id) else {
            continue;
        };
        infos
            .entry(info)
            .and_modify(|kept| {
                *kept = kept.and_then(|kept| {
                    match crate::seqid::defline_set::compare_ordered(id, kept)? {
                        std::cmp::Ordering::Less => Some(id),
                        _ => Some(kept),
                    }
                })
            })
            .or_insert(Some(id));
    }
    infos
}

/// The order of a group of [`ScopeWalk::bulk_sorted`] (the indices of `group`, a part of the
/// prefetch's ids `keyed`) where its ids have one packed number and NCBI's prefetch made their
/// handles ([`ScopeWalk::bulk_made`]): by the first id of each one's info ([`MadeInfos`] of
/// `keyed`, made at the prefetch's first such group and kept in `infos`), in
/// `CSeq_id::CompareOrdered` order. `None` where an id has no handle that LOSAT knows or no packed
/// number, where their numbers differ (pieces that LOSAT cannot tell apart, [`pass_places`]), and
/// where that order does not tell two handles apart.
fn made_order<'p>(
    group: &[BulkEntry<'p>],
    keyed: &[BulkEntry<'p>],
    infos: &mut Option<MadeInfos<'p>>,
) -> Option<Vec<usize>> {
    use crate::seqid::mask_handle::{mask_handle_packed, mask_info_key};
    let packed = mask_handle_packed(&group.first()?.3.alignment_id);
    if packed == 0
        || group.iter().any(|&(_, handle, _, subject)| {
            handle.is_none() || mask_handle_packed(&subject.alignment_id) != packed
        })
    {
        return None;
    }
    let infos = infos.get_or_insert_with(|| made_infos(keyed));
    let mut made = Vec::with_capacity(group.len());
    for (at, &(_, handle, _, subject)) in group.iter().enumerate() {
        let first = (*infos.get(&mask_info_key(&subject.alignment_id).ok()??)?)?;
        made.push((at, handle, first));
    }
    made.sort_by(|a, b| {
        crate::seqid::defline_set::compare_ordered(a.2, b.2).unwrap_or(std::cmp::Ordering::Equal)
    });
    made.windows(2)
        .all(|pair| {
            pair[0].1 == pair[1].1
                || crate::seqid::defline_set::compare_ordered(pair[0].2, pair[1].2)
                    == Some(std::cmp::Ordering::Less)
        })
        .then(|| made.into_iter().map(|(at, ..)| at).collect())
}

/// [`HandleKey`] of the handle of `id`; `None` for an id that no handle holds again (a
/// Textseq-id with neither accession nor name) or whose handle depends on a tree's state (a
/// `giim` id, which NCBI's handles never take for another).
pub(crate) fn handle_key(id: &ParsedSeqId) -> Option<HandleKey> {
    // `perf stat` of `blastn` and `blastp` runs counts fewer instructions with this closure than
    // with the function's name.
    #[expect(clippy::redundant_closure)]
    crate::seqid::mask_handle::with_handle_key(id, |key| handle_hash(key))
}

/// [`handle_key`] of a Textseq-id with the accession of `id` alone, without its version, name and
/// release; `None` for an id that has no accession.
pub(crate) fn accession_key(id: &ParsedSeqId) -> Option<HandleKey> {
    let accession = id.textseq()?.accession.as_deref()?;
    crate::seqid::mask_handle::with_textseq_handle_key(
        id,
        Some(accession),
        None,
        None,
        None,
        handle_hash,
    )
}

/// The [`HandleKey`] of the bytes `key` of a handle's key (`inline(always)`: every report makes
/// the keys of its subjects' Seq-ids).
#[inline(always)]
fn handle_hash(key: &[u8]) -> HandleKey {
    use std::hash::{Hash, Hasher};
    let mut low = std::hash::DefaultHasher::new();
    key.hash(&mut low);
    let mut high = std::hash::DefaultHasher::new();
    0x9e37_79b9_7f4a_7c15_u64.hash(&mut high);
    key.hash(&mut high);
    (u128::from(high.finish()) << 64) | u128::from(low.finish())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
/// The display id of a record of the definition lines `set` reported for the Seq-align id
/// `alignment_id` (`DeflineSet::display_defline`: the best id of its first line that holds that
/// id, else of its last line), by which the description table (outfmt 0 to 4) looks the title up
/// again ([`ScopeWalk::display`], [`ScopeWalk::display_held`]); `None` where that lookup is the
/// Seq-align id's own (the same handle, or no display id): the one producer of
/// [`ParsedSubject::display_other_id`], [`ParsedSubject::display_keys`] and of a holder's
/// ([`described_line`]).
fn display_other_id_of<'a>(
    set: &'a crate::seqid::DeflineSet,
    alignment_id: &ParsedSeqId,
) -> Option<&'a ParsedSeqId> {
    let defline = match set.deflines.as_slice() {
        [] => return None,
        [only] => only,
        deflines => &deflines[set.display_defline(alignment_id)?.index],
    };
    line_other_id(defline, alignment_id)
}

/// The display id of the line `defline` where its handle is not that of `alignment_id`
/// ([`display_other_id_of`]).
fn line_other_id<'a>(
    defline: &'a BlastDefline,
    alignment_id: &ParsedSeqId,
) -> Option<&'a ParsedSeqId> {
    let display = match defline.ids.as_slice() {
        [] => return None,
        [only] => only,
        _ => defline.display_id()?,
    };
    if display == alignment_id {
        return None;
    }
    if crate::seqid::mask_handle::handle_tree(display)
        != crate::seqid::mask_handle::handle_tree(alignment_id)
    {
        // Different handle trees never share a handle (`seq_id_tree.cpp:244-275`); skip hashing
        // both ids and check only whether `display` has a static handle key (neither Giim nor an
        // empty Textseq-id).
        let has_key = match display {
            ParsedSeqId::Giim(_) => false,
            _ => display
                .textseq()
                .is_none_or(|text| text.accession.is_some() || text.name.is_some()),
        };
        return has_key.then_some(display);
    }
    let display_handle = handle_key(display)?;
    if Some(display_handle) == handle_key(alignment_id) {
        return None;
    }
    Some(display)
}

fn display_keys_of(set: &crate::seqid::DeflineSet, alignment_id: &ParsedSeqId) -> Option<IdKeys> {
    display_other_id_of(set, alignment_id).map(IdKeys::of)
}

/// The keys of a sequence with parsed Seq-ids that NCBI loads (`BlobKeys::of_deflines`): all exact
/// handles of all definition lines flattened into one slice, plus flat per-line ids ([`HeldId`])
/// for a holder loaded by `LoaderIds`, and the line of its own Seq-align id (`target`, the
/// line by which a load by that id makes its Bioseq). A sequence that NCBI's places give for a
/// subject that is not the subject or the sequence that the subject's lookup gives (a copy of its
/// record) is another sequence, also a copy of the record, which LOSAT refuses where a format
/// reads it (`ParsedSubject::fetched`).
#[derive(Debug, PartialEq, Eq)]
pub struct BlobKeys {
    sequence: Option<DbSequence>,
    target: usize,
    /// Exact handles (`mask_handle_key`) of every Seq-id of every definition line, flattened.
    handles: Box<[HandleKey]>,
    /// Line index for each entry in `handles`; empty when every line `0..handles.len()` holds
    /// exactly one handle (the common case, where handle `i` belongs to line `i`).
    handle_lines: Box<[u32]>,
    /// The entries of `handles` (by their index, ascending) by which a load makes the Bioseq of
    /// another line than the one that holds the handle, with that line ([`NO_BIOSEQ`]: the scope
    /// does not find the id in its Bioseq; [`NO_LINE`]: LOSAT does not know, or the load
    /// makes none), [`BlobKeys::line_of`]; empty for nearly every sequence.
    other_lines: Box<[(u32, u32)]>,
    /// The end of each line's ids (as an offset into this slice), then each line's ids as
    /// [`HeldId::add`] writes them: one box for every line (a walk builds one `BlobKeys` for each
    /// load of a sequence that `LoaderIds` holds).
    keys: Box<[u64]>,
    /// The number of definition lines.
    lines: usize,
}

impl BlobKeys {
    /// Builds compact flat keys for `deflines` of `sequence`, targeting `target`.
    fn of_deflines(sequence: Option<DbSequence>, target: usize, deflines: &[BlastDefline]) -> Self {
        let lines = deflines.len();
        let ids: usize = deflines.iter().map(|defline| defline.ids.len()).sum();
        let mut handles = Vec::with_capacity(ids);
        let mut handle_lines = Vec::new();
        let mut one_to_one = true;
        // One head, one scope key and at most two kind keys for standard ids (`kind_keys`: an
        // accession's kind and one name key; an ASN.1 id with a custom release can add one more),
        // after the end of each line.
        let mut keys = Vec::with_capacity(lines + 4 * ids);
        keys.resize(lines, 0);
        for (line_idx, defline) in deflines.iter().enumerate() {
            let start_h = handles.len();
            for id in &defline.ids {
                HeldId::add(id, &mut handles, &mut keys);
            }
            keys[line_idx] = keys.len() as u64;
            let added_h = handles.len() - start_h;
            if one_to_one && added_h != 1 {
                one_to_one = false;
                handle_lines.reserve(handles.len());
                for prev in 0..line_idx {
                    handle_lines.push(prev as u32);
                }
            }
            if !one_to_one {
                for _ in 0..added_h {
                    handle_lines.push(line_idx as u32);
                }
            }
        }
        let other_lines = match held_by_own_lines(deflines, HeldId::scope_keys_of(&keys[lines..])) {
            true => Box::default(),
            false => Self::other_lines(deflines),
        };
        BlobKeys {
            sequence,
            target,
            handles: handles.into_boxed_slice(),
            handle_lines: handle_lines.into_boxed_slice(),
            other_lines,
            keys: keys.into_boxed_slice(),
            lines,
        }
    }

    /// [`BlobKeys::other_lines`] of the definition lines `deflines`.
    fn other_lines(deflines: &[BlastDefline]) -> Box<[(u32, u32)]> {
        let bioseq_lines = BioseqLines::new(deflines);
        let mut other_lines = Vec::new();
        let mut at = 0;
        for (line_idx, defline) in deflines.iter().enumerate() {
            for id in &defline.ids {
                if handle_key(id).is_none() {
                    continue;
                }
                let id = loader_seq_id(id);
                let line = bioseq_lines.of(&id);
                if line != Some(line_idx) {
                    let found = line.map(|line| {
                        let registered = || deflines.iter().flat_map(|held| &held.ids);
                        let unknown = relation::NameBlockers::Unknown;
                        let ids = &deflines[line].ids;
                        match relation::loaded_find(ids, registered, &id, unknown) {
                            LoadedFind::Found => line_number(line),
                            LoadedFind::NotFound => NO_BIOSEQ,
                            LoadedFind::Unsure => NO_LINE,
                        }
                    });
                    other_lines.push((at, found.unwrap_or(NO_LINE)));
                }
                at += 1;
            }
        }
        other_lines.into_boxed_slice()
    }

    /// The ids of definition line `line` ([`HeldId::add`]), from the end of the line before or, for
    /// the first line, of the ends.
    fn line_ids(&self, line: usize) -> &[u64] {
        if line >= self.lines {
            return &[];
        }
        let start = line
            .checked_sub(1)
            .map_or(self.lines, |prev| self.keys[prev] as usize);
        &self.keys[start..self.keys[line] as usize]
    }

    /// All exact handles across every definition line, in order.
    fn all_handles(&self) -> &[HandleKey] {
        &self.handles
    }

    /// Whether a line of this sequence holds an id of the handle `handle`.
    fn registers(&self, handle: HandleKey) -> bool {
        self.handles.contains(&handle)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1359
    /// The line of the Bioseq that a load by the handle `handle` makes: the first that holds the
    /// Seq-id of that handle (`GetBioseq` with it as its target, `DeflineSet::bioseq_defline`),
    /// which can come before the line of the id that has the handle (`gb|X.1|NAME` is found on a
    /// line `gb||NAME`). [`NO_BIOSEQ`] where the scope does not find the id in that line's Bioseq
    /// (`gb|X.2|` in that of `gb|X|`: `seqid::relation::loaded_find`, the rule of
    /// [`GivenBuild::Null`] for the lookup's sequence). `None` where no line of this sequence has
    /// the handle, the load makes no Bioseq, or the run's other handles decide the find
    /// ([`GivenBuild::Unsure`]).
    fn line_of(&self, handle: HandleKey) -> Option<usize> {
        let pos = self.handles.iter().position(|&h| h == handle)?;
        let other = self
            .other_lines
            .binary_search_by_key(&(pos as u32), |&(at, _)| at);
        if let Ok(other) = other {
            let (_, line) = self.other_lines[other];
            return (line != NO_LINE).then_some(line as usize);
        }
        Some(if self.handle_lines.is_empty() {
            pos
        } else {
            self.handle_lines[pos] as usize
        })
    }

    /// Exact handles of definition line `line`.
    fn line_handles(&self, line: usize) -> &[HandleKey] {
        if self.handle_lines.is_empty() {
            return self.handles.get(line..line + 1).unwrap_or(&[]);
        }
        let target = line as u32;
        let start = self.handle_lines.partition_point(|&l| l < target);
        let end = self.handle_lines.partition_point(|&l| l <= target);
        &self.handles[start..end]
    }
}

/// One Seq-id of the definition line by which a sequence was loaded, as [`ScopePlaces`] and
/// [`BlobKeys`] keep it for NCBI's scope's index: its handle (among the line's handles, `None`
/// where it has none, [`handle_key`]), what the scope asks of it where it takes one matching id
/// over another (`rank`), and the keys by which another id finds it: `defline_set::scope_keys`,
/// then `id_scope::kind_keys` (hashes that no key of the other kind equals, `relation::ScopeIndex`).
struct HeldId<'k> {
    handle: Option<HandleKey>,
    /// Its place among the handles (`HandleRank::order`) is that of every packed handle or of every
    /// unpacked one: the packed ones that one id matches have its number (an accession's digits).
    /// An accession alone stands here as packed; whether it is, [`IdKeys::packs`] tells.
    rank: HandleRank,
    keys: &'k [u64],
}

impl<'k> HeldId<'k> {
    /// The bits of an id's head after its version (32 bits): whether it has a version, whether it
    /// has a handle, whether that is packed (of a text id: whether it is an accession alone, the
    /// only form that packs), whether its first key is a scope key (it has at most one), its tree
    /// (8 bits) and the number of its keys.
    const VERSIONED: u64 = 1 << 32;
    const HANDLE: u64 = 1 << 33;
    const PACKED: u64 = 1 << 34;
    const SCOPED: u64 = 1 << 35;
    const TREE: u32 = 36;
    const COUNT: u32 = 44;

    /// Adds `id` to a line: its handle, where it has one, to the line's `handles`, its head and its
    /// keys to the line's `ids`.
    fn add(id: &ParsedSeqId, handles: &mut Vec<HandleKey>, ids: &mut Vec<u64>) {
        let handle = handle_key(id);
        handles.extend(handle);
        let head = ids.len();
        ids.push(0);
        crate::seqid::defline_set::scope_keys(id, ids);
        let scoped = ids.len() > head + 1;
        crate::seqid::id_scope::kind_keys(id, ids);
        let text = id.textseq();
        let packed = match text {
            Some(text) => text.accession.is_some() && text.name.is_none() && text.release.is_none(),
            None => mask_handle_packed(id) != 0,
        };
        let version = text.and_then(|text| text.version);
        let versioned = |version| Self::VERSIONED | u64::from(version as u32);
        ids[head] = version.map_or(0, versioned)
            | handle.map_or(0, |_| Self::HANDLE)
            | (u64::from(packed) * Self::PACKED)
            | (u64::from(scoped) * Self::SCOPED)
            | (u64::from(handle_tree(id)) << Self::TREE)
            | (((ids.len() - head - 1) as u64) << Self::COUNT);
    }

    /// The scope keys of the ids that [`HeldId::add`] wrote to `ids`.
    fn scope_keys_of(mut ids: &[u64]) -> impl Iterator<Item = u64> + '_ {
        std::iter::from_fn(move || {
            while let Some((&head, rest)) = ids.split_first() {
                let (keys, rest) = rest.split_at((head >> Self::COUNT) as usize);
                ids = rest;
                if head & Self::SCOPED != 0 {
                    return keys.first().copied();
                }
            }
            None
        })
    }

    /// The ids of a line whose handles are `handles`, from what [`HeldId::add`] wrote.
    fn of_line(
        handles: &'k [HandleKey],
        mut ids: &'k [u64],
    ) -> impl Iterator<Item = HeldId<'k>> + 'k {
        let mut handles = handles.iter().copied();
        std::iter::from_fn(move || {
            let (&head, rest) = ids.split_first()?;
            let (keys, rest) = rest.split_at((head >> Self::COUNT) as usize);
            ids = rest;
            Some(HeldId {
                handle: (head & Self::HANDLE != 0).then(|| handles.next()).flatten(),
                rank: HandleRank {
                    tree: (head >> Self::TREE) as u8,
                    version: (head & Self::VERSIONED != 0).then_some(head as u32 as i32),
                    order: mask_handle_order(i64::from(head & Self::PACKED != 0)),
                },
                keys,
            })
        })
    }
}

/// The keys of a subject's Seq-align id ([`ScopeWalk`]): its handle, the keys of the ids that
/// NCBI's scope takes for it (`defline_set::scope_keys`) and matches weakly
/// (`id_scope::weak_keys`). `packs`: whether an accession alone that it finds is packed. It finds
/// one by the accession only (a name finds ids with a name), so this is whether its own accession
/// packs, asked here once and not of each id that a scope holds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IdKeys {
    handle: Option<HandleKey>,
    scope: Vec<u64>,
    weak: Vec<u64>,
    packs: bool,
}

impl IdKeys {
    /// The keys of the Seq-id `id`.
    pub(crate) fn of(id: &ParsedSeqId) -> Self {
        let mut scope = Vec::new();
        crate::seqid::defline_set::scope_keys(id, &mut scope);
        let mut weak = Vec::new();
        crate::seqid::id_scope::weak_keys(id, &mut weak);
        IdKeys {
            handle: handle_key(id),
            scope,
            weak,
            packs: id.textseq().is_none() || crate::seqid::mask_handle::accession_packs(id),
        }
    }
}

/// A sequence that registered a handle in the data loader's `m_Ids` last, and whether LOSAT knows
/// that it was the last (`sure`: not where several sequences of one record of loads registered
/// it, whose order the record does not keep, `ScopeRecord::note_with`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Registrant {
    sequence: DbSequence,
    sure: bool,
}

impl Registrant {
    /// `sequence`, surely the last.
    fn of(sequence: DbSequence) -> Self {
        Registrant {
            sequence,
            sure: true,
        }
    }
}

// NCBI reference (598d8ae6): c++/include/objtools/data_loaders/blastdb/bdbloader.hpp:155, 222
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:186, 379-423
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
// NCBI reference (598d8ae6): c++/include/util/limited_size_map.hpp:199-206, 233-280
// The BLAST database data loader's `m_Ids` is a map of at most 1,000 handles with least recently
// used eviction: a find of a present handle marks it used, an insert adds a new one or marks a
// present one used without changing it, `RegisterIds`' assignment adds or marks used and assigns;
// each addition then drops the least recently used handles while the map holds more than 1,000
// (`x_GC`). So a handle is held exactly where fewer than 1,000 other handles were added or used
// after its last use (review 1 of line DBID holdrec, M1: `lru12x100`, 1,202 registrations after a
// holder's, is NCBI's own record; `lru9x100`, 902, and `lru12x1`, 12, still the holder's).
/// The loader's `m_Ids` as LOSAT knows it ([`ScopeWalk`], [`ScopeRecord`]): each handle's last
/// registrant ([`Registrant`]) and the times of its last use, a range where LOSAT does not know
/// when it was last used (`lo` the earliest, `hi` the latest; `lo == 0` where LOSAT does not know
/// that the handle was ever added: a load that may not have happened). A handle is held ([`Held`])
/// where fewer than 1,000 others may have been used after its earliest last use, and gone where at
/// least 1,000 others were used after its latest; in between LOSAT does not know. Timestamp counts
/// (`by_lo`, `by_hi`) store one entry per distinct timestamp rather than per handle, and `gc`
/// drops handles that are surely gone.
#[derive(Clone, Debug, Default)]
struct LoaderIds {
    entries: rustc_hash::FxHashMap<HandleKey, IdEntry>,
    /// Count of active entries with each earliest last-use time `lo > 0`.
    by_lo: std::collections::BTreeMap<u64, u32>,
    /// Count of active entries with each latest last-use time `hi > 0`.
    by_hi: std::collections::BTreeMap<u64, u32>,
    /// Count of active entries whose registrant is each sequence ordinal (so callers can drop
    /// `BlobKeys` of evicted sequences in O(1)).
    seq_counts: rustc_hash::FxHashMap<u32, u32>,
    /// For handles with `!registrant.sure`, all sequences that may have registered the handle last
    /// (for O(1) `ScopeRecord::registrants_of` without scanning earlier loads).
    ambiguous: rustc_hash::FxHashMap<HandleKey, Vec<DbSequence>>,
    /// The number of uses so far (each use takes the next time, starting at 1).
    clock: u64,
    /// The last scan of [`Self::gc`] dropped nothing, and no [`Self::set`] since can have made a
    /// scan drop anything: `gc(false)` returns at once, as its scan would (see `set`; a forced
    /// `gc` scans).
    gc_idle: bool,
}

/// One handle of [`LoaderIds`].
#[derive(Clone, Copy, Debug)]
struct IdEntry {
    registrant: Registrant,
    /// `0` means `None` (maybe-only use); `>= 1` is `Some(lo)`.
    lo: u64,
    hi: u64,
}

/// Whether the loader's `m_Ids` holds a handle ([`LoaderIds::held`]): surely, with its
/// registrant; maybe (LOSAT does not know whether 1,000 other handles were used after it, or
/// whether it was added at all), with the registrant it holds if it does; surely not.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Held {
    Present(Registrant),
    Maybe(Registrant),
    Absent,
}

/// The size of the loader's `m_Ids` (bdbloader.cpp:186).
const LOADER_IDS: usize = 1000;

impl LoaderIds {
    /// Increments the count for timestamp `time` in `counts`.
    #[inline]
    fn inc_time(counts: &mut std::collections::BTreeMap<u64, u32>, time: u64) {
        *counts.entry(time).or_insert(0) += 1;
    }

    /// Decrements the count for timestamp `time` in `counts`, removing it at zero.
    #[inline]
    fn dec_time(counts: &mut std::collections::BTreeMap<u64, u32>, time: u64) {
        if let std::collections::btree_map::Entry::Occupied(mut e) = counts.entry(time) {
            let c = e.get_mut();
            *c -= 1;
            if *c == 0 {
                e.remove();
            }
        }
    }

    /// Increments the active handle count for sequence `ordinal`.
    #[inline]
    fn inc_seq(&mut self, ordinal: u32) {
        *self.seq_counts.entry(ordinal).or_insert(0) += 1;
    }

    /// Decrements the active handle count for sequence `ordinal`, removing it at zero.
    #[inline]
    fn dec_seq(&mut self, ordinal: u32) {
        if let std::collections::hash_map::Entry::Occupied(mut e) = self.seq_counts.entry(ordinal) {
            let c = e.get_mut();
            *c -= 1;
            if *c == 0 {
                e.remove();
            }
        }
    }

    /// Whether `m_Ids` still holds at least one entry registered to `ordinal`.
    #[inline]
    fn has_sequence(&self, ordinal: u32) -> bool {
        self.seq_counts.contains_key(&ordinal)
    }

    /// Records `sequence` as a possible last registrant of an unsure `handle`.
    fn push_ambiguous(&mut self, handle: HandleKey, sequence: DbSequence) {
        let list = self.ambiguous.entry(handle).or_default();
        if !list.contains(&sequence) {
            list.push(sequence);
        }
    }

    /// What a load of `subject` by `handle` gives where `m_Ids` holds the handle with the
    /// registrant `registrant`, which LOSAT does not know to have registered it last
    /// (`!registrant.sure`): that registrant, in an order LOSAT does not know, as every check of
    /// the holder takes it; where it is the subject's own sequence, with another sequence that may
    /// have registered the handle last (`ambiguous`; one note of a batch registers its loads as a
    /// set, `ScopeRecord::note_with`) for the words of LOSAT's refusal alone (review of line RG
    /// D-SO-5, L6; re-review M1, D-SO-10).
    fn unsure(
        &self,
        handle: HandleKey,
        registrant: Registrant,
        subject: &ParsedSubject,
    ) -> Resolved {
        let named = subject
            .own(registrant.sequence)
            .then(|| self.ambiguous.get(&handle))
            .flatten()
            .and_then(|sequences| {
                sequences
                    .iter()
                    .copied()
                    .find(|&sequence| !subject.own(sequence))
            });
        Resolved::Unknown(Some(registrant.sequence), ShownBy::Order, named)
    }

    /// Whether `m_Ids` holds `handle` now.
    fn held(&self, handle: HandleKey) -> Held {
        let Some(entry) = self.entries.get(&handle) else {
            return Held::Absent;
        };
        if entry.lo != 0 {
            // At most `self.clock - entry.lo` handles were used after its earliest last use.
            let present = self.clock - entry.lo < LOADER_IDS as u64 || {
                let self_in_range = usize::from(entry.hi > entry.lo);
                let limit = LOADER_IDS + self_in_range;
                let mut total = 0usize;
                for (_, &cnt) in self.by_hi.range((entry.lo + 1)..) {
                    total += cnt as usize;
                    if total >= limit {
                        break;
                    }
                }
                total.saturating_sub(self_in_range) < LOADER_IDS
            };
            if present {
                return Held::Present(entry.registrant);
            }
        }
        // Invariant: `entry.lo <= entry.hi`, so `handle` itself is never in `by_lo` past `entry.hi`.
        let mut after_hi = 0usize;
        for (_, &cnt) in self.by_lo.range((entry.hi + 1)..) {
            after_hi += cnt as usize;
            if after_hi >= LOADER_IDS {
                return Held::Absent;
            }
        }
        Held::Maybe(entry.registrant)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
    // NCBI reference (598d8ae6): c++/include/util/limited_size_map.hpp:243-250
    /// Retains in `self.entries` only the handles surely used after `start` (`lo > start`) that
    /// [`Self::held`] still surely holds (`Held::Present` with a sure registrant) and drops the
    /// `by_lo`/`by_hi` B-trees, `seq_counts`, and `ambiguous` in place without allocating: at most
    /// `LOADER_IDS` entries, so [`WalkIds`] keeps neither B-trees nor extra copies across the
    /// batch's prefetch and note.
    fn into_present_after(self, start: u64) -> rustc_hash::FxHashMap<HandleKey, IdEntry> {
        let LoaderIds {
            mut entries,
            by_hi,
            clock,
            ..
        } = self;
        if clock <= start || entries.is_empty() {
            return Default::default();
        }
        let mut acc = 0usize;
        let mut k: Option<u64> = None;
        let mut k_plus: Option<u64> = None;
        for (&t, &cnt) in by_hi.iter().rev() {
            acc += cnt as usize;
            if k.is_none() && acc >= LOADER_IDS {
                k = Some(t);
            }
            if acc > LOADER_IDS {
                k_plus = Some(t);
                break;
            }
        }
        drop(by_hi);
        entries.retain(|_, entry| {
            if entry.lo <= start || !entry.registrant.sure {
                return false;
            }
            clock - entry.lo < LOADER_IDS as u64
                || match k {
                    None => true,
                    Some(tk) if entry.lo >= tk => true,
                    Some(_) => entry.hi > entry.lo && k_plus.is_none_or(|tp| entry.lo >= tp),
                }
        });
        if entries.is_empty() {
            return Default::default();
        }
        entries
    }

    /// Moves `handle`'s times to `lo` (`0` for `None`) and `hi`, with the registrant `registrant`.
    ///
    /// A scan of [`Self::gc`] that dropped nothing stays so (`gc_idle`) after a set that keeps the
    /// handle's `lo` (a new handle: none, `lo == 0`) and moves its `hi` to now (`clock`, the
    /// latest time that any handle holds): `by_lo` is unchanged, so the threshold (the 1,000th
    /// latest `lo`) is; `hi` goes from its old time, if any, to one at or after the threshold, so
    /// the least `hi` does not fall below it and the evictable count (`hi` before the threshold)
    /// does not rise; the entry count does not fall. Every other set (a `lo` that moves, a `hi`
    /// before now) may make a scan drop handles, so it re-arms the scan (`maybe_use` keeps `lo`
    /// and moves `hi` to now; `use_now` and `use_unordered_map` move `lo`).
    fn set(&mut self, handle: HandleKey, registrant: Registrant, lo: u64, hi: u64) {
        let new_ord = registrant.sequence.ordinal();
        let old = self.entries.insert(handle, IdEntry { registrant, lo, hi });
        if old.map_or(0, |old| old.lo) != lo || hi != self.clock {
            self.gc_idle = false;
        }
        if let Some(old) = old {
            if old.lo != 0 {
                Self::dec_time(&mut self.by_lo, old.lo);
            }
            Self::dec_time(&mut self.by_hi, old.hi);
            let old_ord = old.registrant.sequence.ordinal();
            if old_ord != new_ord {
                self.dec_seq(old_ord);
                self.inc_seq(new_ord);
            }
        } else {
            self.inc_seq(new_ord);
        }
        if lo != 0 {
            Self::inc_time(&mut self.by_lo, lo);
        }
        Self::inc_time(&mut self.by_hi, hi);
        if registrant.sure {
            self.ambiguous.remove(&handle);
        }
    }

    /// A use of `handle` now (a find that marks it used, or an insert of a new one) whose
    /// registrant is `registrant`; then amortized eviction.
    fn use_now(&mut self, handle: HandleKey, registrant: Registrant) {
        self.clock += 1;
        self.set(handle, registrant, self.clock, self.clock);
        self.gc(false);
    }

    /// `RegisterIds` of a new blob of `sequence` whose lines hold the handles `handles`, in their
    /// order: each assigned (added, or marked used) now.
    fn register(&mut self, handles: impl IntoIterator<Item = HandleKey>, sequence: DbSequence) {
        for handle in handles {
            self.use_now(handle, Registrant::of(sequence));
        }
    }

    /// A use of `handle` with the registrant `registrant` that may not have happened (a blob that
    /// a failed prefetch may have loaded, one that NCBI may have dropped and loaded again): its
    /// latest last use is now, its registrant is `registrant`'s sequence, not sure where it held
    /// another.
    fn maybe_use(&mut self, handle: HandleKey, registrant: Registrant) {
        self.clock += 1;
        let (lo, old_seq, registrant) = match self.entries.get(&handle) {
            Some(entry) => (
                entry.lo,
                Some(entry.registrant.sequence),
                Registrant {
                    sure: entry.registrant.sure
                        && registrant.sure
                        && entry.registrant.sequence == registrant.sequence,
                    ..registrant
                },
            ),
            None => (0, None, registrant),
        };
        self.set(handle, registrant, lo, self.clock);
        if !registrant.sure {
            if let Some(old_seq) = old_seq {
                self.push_ambiguous(handle, old_seq);
            }
            self.push_ambiguous(handle, registrant.sequence);
        }
        self.gc(false);
    }

    /// Uses of pre-merged `merged` (handles with their registrants, plus optional extra sequences
    /// where a handle had multiple registrants) in an order that LOSAT does not know, advancing
    /// `clock` by `total_uses` (at least `merged.len()`).
    fn use_unordered_map(
        &mut self,
        merged: rustc_hash::FxHashMap<HandleKey, Registrant>,
        extra_ambiguous: rustc_hash::FxHashMap<HandleKey, Vec<DbSequence>>,
        total_uses: u64,
    ) {
        if merged.is_empty() {
            return;
        }
        let start = self.clock + 1;
        self.clock += total_uses.max(merged.len() as u64);
        let end = self.clock;
        for (handle, registrant) in merged {
            self.set(handle, registrant, start, end);
        }
        for (handle, seqs) in extra_ambiguous {
            if self
                .entries
                .get(&handle)
                .is_some_and(|e| !e.registrant.sure)
            {
                for seq in seqs {
                    self.push_ambiguous(handle, seq);
                }
            }
        }
        self.gc(true);
    }

    /// Convenience wrapper over [`Self::use_unordered_map`] for unit tests.
    #[cfg(test)]
    fn use_unordered(&mut self, registered: &[(HandleKey, Registrant)]) {
        let mut merged: rustc_hash::FxHashMap<HandleKey, Registrant> = Default::default();
        let mut extra_ambiguous: rustc_hash::FxHashMap<HandleKey, Vec<DbSequence>> =
            Default::default();
        for &(handle, registrant) in registered {
            merged
                .entry(handle)
                .and_modify(|existing| {
                    if !existing.sure
                        || !registrant.sure
                        || existing.sequence != registrant.sequence
                    {
                        existing.sure = false;
                        let list = extra_ambiguous.entry(handle).or_default();
                        if !list.contains(&existing.sequence) {
                            list.push(existing.sequence);
                        }
                        if !list.contains(&registrant.sequence) {
                            list.push(registrant.sequence);
                        }
                    }
                })
                .or_insert(registrant);
        }
        self.use_unordered_map(merged, extra_ambiguous, registered.len() as u64);
    }

    // NCBI reference (598d8ae6): c++/include/util/limited_size_map.hpp:243-250 (`x_GC`)
    /// Drops the handles that are surely gone: those after whose latest last use at least 1,000
    /// handles were surely used (the 1,000th latest earliest use is after it). When `force` is
    /// false, runs only once at least `max(LOADER_IDS, entries.len() / 4)` handles are evictable
    /// so every use pays O(1) amortized cost; when `force` is true (batch boundary), drops every
    /// surely-evicted handle immediately. Returns whether any entry was removed. A scan that drops
    /// nothing is not repeated by `gc(false)` until a set re-arms it (`gc_idle`, [`Self::set`]),
    /// which gives the same handles as scanning each time.
    fn gc(&mut self, force: bool) -> bool {
        if !force && (self.gc_idle || self.entries.len() <= 2 * LOADER_IDS) {
            return false;
        }
        let dropped = self.drop_gone(force);
        self.gc_idle = !dropped;
        dropped
    }

    /// The scan of [`Self::gc`]: drops the handles that are surely gone where `force` or enough of
    /// them are; whether it dropped any.
    fn drop_gone(&mut self, force: bool) -> bool {
        let mut seen = 0usize;
        let mut threshold = None;
        for (&lo, &cnt) in self.by_lo.iter().rev() {
            seen += cnt as usize;
            if seen >= LOADER_IDS {
                threshold = Some(lo);
                break;
            }
        }
        let Some(threshold) = threshold else {
            return false;
        };
        let Some((&min_hi, _)) = self.by_hi.first_key_value() else {
            return false;
        };
        if min_hi >= threshold {
            return false;
        }
        let evictable: usize = self
            .by_hi
            .range(..threshold)
            .map(|(_, &cnt)| cnt as usize)
            .sum();
        if evictable == 0 {
            return false;
        }
        if !force && evictable < (self.entries.len() / 4).max(LOADER_IDS) {
            return false;
        }
        let by_lo = &mut self.by_lo;
        let by_hi = &mut self.by_hi;
        let seq_counts = &mut self.seq_counts;
        let ambiguous = &mut self.ambiguous;
        self.entries.retain(|handle, entry| {
            if entry.hi >= threshold {
                return true;
            }
            if entry.lo != 0 {
                Self::dec_time(by_lo, entry.lo);
            }
            Self::dec_time(by_hi, entry.hi);
            let ord = entry.registrant.sequence.ordinal();
            if let std::collections::hash_map::Entry::Occupied(mut e) = seq_counts.entry(ord) {
                let c = e.get_mut();
                *c -= 1;
                if *c == 0 {
                    e.remove();
                }
            }
            ambiguous.remove(handle);
            false
        });
        true
    }
}

/// What a load of a Seq-align id gave in [`ScopeWalk`], as the scope's cache (`m_Seq_idMap`)
/// keeps it: the sequence whose blob it holds, how it came to it and the definition line by which
/// that blob's Bioseq was loaded (its `Bioseq.id` and title, the B-line; [`NO_LINE`] where LOSAT
/// does not hold the blob's lines), or a sequence whose place LOSAT does not know (`Unknown`:
/// another sequence, `None` where LOSAT does not name it, may have come first; with the sequence
/// that the words of LOSAT's refusal name, [`ShownInstead::named`]), or a lookup that throws
/// (never kept).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Resolved {
    Blob(DbSequence, ShownBy, u32),
    Unknown(Option<DbSequence>, ShownBy, Option<DbSequence>),
    Throws,
    /// No Bioseq (the loader gave none: the lookup found nothing, or a sequence whose lines do
    /// not hold the id), which the scope keeps as unresolved: a later load of the id in the
    /// scope gets none either, without asking the loader again (`Nothing` is kept in the cache
    /// only; [`ScopeWalk::resolve`] answers it as `None`).
    Nothing,
}

impl Resolved {
    /// This place where LOSAT does not know that NCBI's places reach it (whether `m_Ids` still
    /// holds a handle, whether a failed prefetch loaded a blob): a holder or a weak match answers
    /// [`ShownBy::Order`], so that [`ShownBy::Holder`] and [`ShownBy::Weak`] with a holder name
    /// the sequence that NCBI gives (whose record the writers write, `report::shown_bioseq`, and
    /// whose letters psiblast's PSSM reads, `ListedTitles::pssm_holds` of BLASTP).
    fn unsure(self) -> Self {
        match self {
            Self::Blob(sequence, ShownBy::Holder | ShownBy::Weak, line) => {
                Self::Blob(sequence, ShownBy::Order, line)
            }
            Self::Unknown(holder, ShownBy::Holder | ShownBy::Weak, named) => {
                Self::Unknown(holder, ShownBy::Order, named)
            }
            other => other,
        }
    }
}

/// How a load came to another sequence than the subject ([`ShownInstead`]): the words of LOSAT's refusal.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum ShownBy {
    /// The lookup itself (step 4), the loader's `m_Ids` by the exact handle (step 3), or the
    /// scope's index by the exact handle or an id that it takes for the Seq-align id (step 2),
    /// where LOSAT knows that NCBI's places reach it.
    Holder,
    /// The scope's index by a weak match (an accession with a version for one without, a name),
    /// where LOSAT knows that NCBI's places reach it.
    Weak,
    /// An order that LOSAT does not know: of a prefetch, two handles that no Seq-id orders (their
    /// infos' addresses); of a record of loads, two sequences of one batch that registered the
    /// same handle; whether `m_Ids` still holds a handle, or a failed prefetch loaded a blob
    /// (`Resolved::unsure`); or whether NCBI keeps its scope for the run (a call whose formats
    /// LOSAT refuses a throw for, `FormatThrow::Refused`).
    Order,
    /// The calls of the run before this one, of which LOSAT has no record
    /// ([`ScopeHolders`]).
    Calls,
    /// The description table's second lookup, by the display id ([`ScopeWalk::display`]).
    Display,
}

/// What the second lookup of a description line gives in a scope that keeps the order of its loads
/// ([`ScopeWalk::report_display`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DisplayFound {
    /// The Bioseq of `sequence` by its definition line `line`; `loaded`: the lookup loaded it.
    Bioseq {
        sequence: DbSequence,
        line: usize,
        loaded: bool,
    },
    /// LOSAT does not know which (an unknown order or line).
    Unknown,
    /// None of the scope's Bioseqs nor of the loader's registered ids: NCBI asks the loader anew.
    Nowhere,
}

/// Whose title the description line of a hit writes ([`ParsedSubject::describing`]).
#[derive(Clone, Debug)]
pub enum DescribedTitle {
    /// The hit's own Bioseq's: the line by which it was loaded.
    Own,
    /// A Bioseq of the same sequence loaded by this definition line.
    Line(usize),
    /// Another Bioseq's: its record, with its molecule ([`ParsedSubject::with_molecule`]).
    Of(std::sync::Arc<ParsedSubject>),
}

/// The line of a [`ShownInstead`] (and of a `Resolved::Blob`) where LOSAT does not know by which
/// definition line the holder's blob was loaded (its keys are not held).
pub const NO_LINE: u32 = u32::MAX;

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-396
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1489
/// In place of a definition line: the load made the blob, whose lines it registers, but the line
/// that `GetBioseq` builds the Bioseq from does not hold the requested id as the scope finds it
/// ([`BlobKeys::line_of`]), so the scope gets no Bioseq and the handle is empty
/// ([`ParsedSubject::emptied_by`]). No sequence has that line: its blob adds no id to a scope.
pub const NO_BIOSEQ: u32 = u32::MAX - 1;

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1359
/// What a report's refusal adds of a holder without its line ([`NO_LINE`],
/// `ParsedSubject::fetched_with_scope`): `GetBioseq` throws where none of its lines is the
/// target's (`BlobKeys::line_of`; row `db.sh1ids.blastp.twogb.b1`), so NCBI then writes nothing.
const UNLINED_HOLDER_STOPS: &str = "; where no definition line of that sequence gives its Bioseq for this id, NCBI BLAST+ 2.17.0 stops at the load instead (oid headers do not contain target gi/seq_id)";

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1305-1470
// The holder's Bioseq (`CSeqDBVol::GetBioseq` with the blob's handle as the target) has the ids
// and title of the target line, every line in its user object, and the holder's length and
// letters (design of line DBID holdrec, `R/hr/logs/ncbi_model.md` 1.2).
/// Another sequence that NCBI gives for a subject's Seq-align id at a load ([`HitLoad::Shown`]):
/// that sequence (`None` where LOSAT does not name it), how it came to it, and the definition
/// line of it by which its Bioseq was loaded (`line`, the B-line: its `Bioseq.id` and title;
/// [`NO_LINE`] where LOSAT does not know it), whose record the writers write for the subject
/// ([`ShownInstead::written`], `report::shown_bioseq`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ShownInstead {
    /// The sequence with how the load came to it, and the sequence that the words of LOSAT's
    /// refusal name where LOSAT names none, in one field so that a [`HitLoad`] keeps 16 bytes: the
    /// answers of a batch's prefetch hold one for each subject shown as another sequence
    /// (`HitLoads::prefetched`; review 3 of line DBID hr-2a, M3; a field of its own for the named
    /// sequence made it 28 bytes and the max RSS of a 200,000-subject BLASTP run 2.3 % higher,
    /// line DBID's report of 2026-11-29).
    holder: ShownHolder,
    line: u32,
}

/// The sequence of a [`ShownInstead`] (`Unnamed` or `UnnamedNaming` where LOSAT does not name it)
/// and how the load came to it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ShownHolder {
    Named(DbSequence, ShownBy),
    Unnamed(ShownBy),
    /// `Unnamed`, where the sequence that may have registered the id's handle last is the
    /// subject's own, though one note of a batch registered it with others
    /// ([`ScopeRecord::note_with`]): one of those others, which the words of LOSAT's refusal name
    /// ([`ParsedSubject::shown_reason`], [`ShownInstead::named`]). The checks that decide by the
    /// holder never read it (review of line RG D-SO-5, L6; re-review M1, D-SO-10).
    UnnamedNaming(DbSequence, ShownBy),
}

// Neither the B-line nor the sequence that the words of a refusal name adds a byte to a
// `HitLoad`: the size of a holder with how the load came to it.
const _: () =
    assert!(std::mem::size_of::<HitLoad>() <= std::mem::size_of::<(Option<DbSequence>, ShownBy)>());

impl ShownInstead {
    /// The sequence `holder` (or none) given by `by`, whose Bioseq was loaded by its definition
    /// line `line` ([`NO_LINE`] where LOSAT does not know it).
    pub fn new(holder: Option<DbSequence>, by: ShownBy, line: u32) -> Self {
        let holder = match holder {
            Some(sequence) => ShownHolder::Named(sequence, by),
            None => ShownHolder::Unnamed(by),
        };
        ShownInstead { holder, line }
    }

    /// A sequence (or none) given by `by`, of a line that LOSAT does not know.
    pub fn unlined(holder: Option<DbSequence>, by: ShownBy) -> Self {
        Self::new(holder, by, NO_LINE)
    }

    /// Whether the load gave that sequence's blob but no Bioseq ([`NO_BIOSEQ`]): the handle is
    /// empty ([`ParsedSubject::emptied_by`]).
    pub fn no_bioseq(self) -> bool {
        self.line == NO_BIOSEQ
    }

    /// The other sequence (`None` where LOSAT does not name it).
    pub fn holder(self) -> Option<DbSequence> {
        match self.holder {
            ShownHolder::Named(sequence, _) => Some(sequence),
            ShownHolder::Unnamed(_) | ShownHolder::UnnamedNaming(..) => None,
        }
    }

    /// With `named`, the sequence that the words of LOSAT's refusal name where the holder is
    /// unnamed (`named`); a named holder is the sequence that they name.
    pub fn naming(self, named: Option<DbSequence>) -> Self {
        let holder = match (self.holder, named) {
            (ShownHolder::Named(..), _) => self.holder,
            (ShownHolder::Unnamed(by) | ShownHolder::UnnamedNaming(_, by), Some(named)) => {
                ShownHolder::UnnamedNaming(named, by)
            }
            (ShownHolder::Unnamed(by) | ShownHolder::UnnamedNaming(_, by), None) => {
                ShownHolder::Unnamed(by)
            }
        };
        ShownInstead { holder, ..self }
    }

    /// The sequence that the words of LOSAT's refusal name where the holder is unnamed: one of
    /// the others that one note of a batch registered with the subject's own sequence.
    pub fn named(self) -> Option<DbSequence> {
        match self.holder {
            ShownHolder::UnnamedNaming(sequence, _) => Some(sequence),
            ShownHolder::Named(..) | ShownHolder::Unnamed(_) => None,
        }
    }

    /// How the load came to it.
    pub fn by(self) -> ShownBy {
        match self.holder {
            ShownHolder::Named(_, by)
            | ShownHolder::Unnamed(by)
            | ShownHolder::UnnamedNaming(_, by) => by,
        }
    }

    /// The same sequence and line, given by `by`.
    fn given_by(self, by: ShownBy) -> Self {
        Self::new(self.holder(), by, self.line)
    }

    /// The holder and its B-line where LOSAT knows the Bioseq that NCBI's place gives, so that the
    /// record writers write it (`report::shown_bioseq::ShownBioseq`): a holder that the scope's
    /// index, the loader's `m_Ids`, the prefetch's order or the lookup gives (`ShownBy::Holder`,
    /// `ShownBy::Weak`); `None` where LOSAT does not name the holder or its line, or does not know
    /// the order (`Order`, `Calls`), and for the description table's second lookup (`Display`,
    /// a pairwise title). With [`NO_BIOSEQ`] for the line, the record of the empty handle
    /// ([`ParsedSubject::emptied_by`]).
    pub fn written(self) -> Option<(DbSequence, usize)> {
        match self.by() {
            ShownBy::Holder | ShownBy::Weak if self.line != NO_LINE => {
                Some((self.holder()?, self.line as usize))
            }
            _ => None,
        }
    }
}

/// What one alignment of a query-anchored section (outfmt 1 to 4) loads ([`HitLoads::note_rows`]):
/// another sequence's Bioseq by a line (`ShownInstead::written`; `None` where LOSAT does not name
/// it), or the subject's own record: the sequence whose Bioseq its load gave (itself or a copy of
/// its record; `None` where the prefetch's answers do not say) and the line by which it was loaded
/// ([`NO_LINE`] where LOSAT does not know it), and the line of its record, `target`; or the Bioseq
/// that the domain database serves for its Seq-align id, by that database's sequence and the line
/// that its loader builds it of ([`CallReads::domain`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum AnchoredRow {
    Shown(Option<(DbSequence, usize)>),
    Own {
        sequence: Option<DbSequence>,
        line: u32,
        target: u32,
    },
    Domain {
        ordinal: u32,
        line: u32,
    },
}

/// A Bioseq in the scope of one query's section, or of a prefetch ([`HitLoads::note_rows`]), in
/// the order of the rows.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum RowBioseq {
    /// The prefetch's: a blob for each Seq-align id handle.
    Handle(HandleKey),
    /// One by one: a sequence of `-db` by one line.
    Sequence(u32, u32),
    /// One by one: a sequence of deltablast's domain database by one line.
    Domain(u32, u32),
}

impl AnchoredRow {
    /// The row of an alignment whose load of `subject` gave `shown`: another sequence's, or the
    /// subject's own ([`ScopeWalk::answer`], where its lookup alone would leave the handle empty),
    /// whose record the writers write by the line of that load. `None` where the handle is empty
    /// ([`NO_BIOSEQ`]): no Bioseq, no row.
    fn of_shown(shown: ShownInstead, subject: &ParsedSubject) -> Option<Self> {
        if shown.no_bioseq() {
            return None;
        }
        Some(match shown.written() {
            Some((sequence, line)) if subject.sequence == Some(sequence) => Self::Own {
                sequence: Some(sequence),
                line: line as u32,
                target: line as u32,
            },
            written => Self::Shown(written),
        })
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-462 (cited at
// `ScopeWalk`: a blob is the OID and the requested handle; a new one registers every line)
/// A load of a walk ([`ScopeWalk`]) that NCBI's places before the lookup answered with a sequence
/// other than the one the lookup gives (another record, or the subject's own where the lookup
/// gives none of it): the requested handle (the subject's Seq-align id's), the sequence, and, where
/// it came from the loader's `m_Ids` (step 3), the keys of the blob that the load made and the line
/// by which its Bioseq entered the scope; `None` where the scope gave it (steps 1 and 2: no new
/// blob, the scope's cache keeps the answer). The run's record ([`ScopeRecord::note_with`]) takes
/// these loads instead of the subjects' own (review 1 of line DBID hr-3, H1: a held read's new blob
/// registers the holder's lines again for the later calls of the run). `ordered`: the walk made it
/// one at a time, after the held loads before it (not a tie of the prefetch's pass,
/// [`ScopeWalk::bulk_ties`], whose order LOSAT does not know).
#[derive(Clone, Debug)]
pub struct HeldLoad {
    requested: HandleKey,
    sequence: DbSequence,
    blob: Option<(std::sync::Arc<BlobKeys>, usize)>,
    /// The B-line of the answer: the blob's line, or that by which the scope's Bioseq that it gave
    /// was loaded (`Resolved::Blob`), which a later read of the recorded scope gives (line DBID
    /// hr2w2: not the line of the scope's last load).
    line: u32,
    ordered: bool,
}

/// Inverted index built lazily for [`ScopePlaces`] only when `holders()` is actually queried
/// (prefetch-off, failed prefetch, or pairwise display lookup): stays unallocated on prefetch-on
/// tabular and XML runs.
#[derive(Debug, Default)]
struct ScopeIndex {
    exact: rustc_hash::FxHashMap<HandleKey, Vec<u32>>,
    /// By each key of the ids ([`HeldId`]).
    keys: rustc_hash::FxHashMap<u64, Vec<u32>>,
}

impl ScopeIndex {
    /// Indexes load `at` with its line's `handles` and `ids`.
    fn add_load(&mut self, at: u32, handles: &[HandleKey], ids: &[u64]) {
        for &handle in handles {
            self.exact.entry(handle).or_default().push(at);
        }
        for &key in HeldId::of_line(handles, ids).flat_map(|id| id.keys) {
            self.keys.entry(key).or_default().push(at);
        }
    }

    /// Builds the inverted index from `places`'s flat arenas in one linear pass.
    fn build(places: &ScopePlaces) -> Self {
        let mut index = ScopeIndex::default();
        for at in 0..places.loads.len() as u32 {
            let (handles, ids) = places.line_of(at);
            index.add_load(at, handles, ids);
        }
        index
    }
}

/// One id by which a scope finds sequences that it loaded ([`ScopePlaces::matches`]), and what the
/// loads that hold it give ([`ScopePlaces::first_of`]).
struct IdMatch {
    handle: Option<HandleKey>,
    rank: HandleRank,
    resolved: Resolved,
    definite: bool,
}

impl IdMatch {
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:858-880 (`x_GetSeqMatch`)
    /// What the scope gives of the ids `ids` that match one Seq-align id (`keys`), and whether it
    /// surely holds one of them (not only a failed prefetch's load): the sequence of the id at which
    /// its walk of the matching ids ends (`relation::weak_match_ends_of`: the highest version of one
    /// tree, an unpacked id, as one with a name, after a packed one). `Unknown` where the walk may
    /// end at ids that give other sequences: where the addresses of the ids' records order them
    /// (`gb|X.1|` and `ref|X.1|`), or as the failed prefetch loaded.
    fn best(ids: &[IdMatch], keys: &IdKeys) -> Option<(Resolved, bool)> {
        let definite = ids.iter().any(|id| id.definite);
        if let [only] = ids {
            return Some((only.resolved, definite));
        }
        let ranks: Vec<HandleRank> = (ids.iter())
            .map(|id| HandleRank {
                order: match keys.packs {
                    true => id.rank.order,
                    false => mask_handle_order(0),
                },
                ..id.rank
            })
            .collect();
        let ends: Vec<Resolved> = weak_match_ends_of(&ranks, |at| ids[at].definite, |_| None)
            .into_iter()
            .flatten()
            .map(|at| ids[at].resolved)
            .collect();
        let &first = ends.first()?;
        let Resolved::Blob(holder, by, _) = first else {
            return Some((first, definite));
        };
        let one =
            (ends.iter()).all(|end| matches!(end, Resolved::Blob(other, ..) if *other == holder));
        let resolved = if one {
            let line = one_line(ends.iter().map(|end| match end {
                Resolved::Blob(_, _, line) => *line,
                _ => NO_LINE,
            }));
            Resolved::Blob(holder, by, line)
        } else {
            Resolved::Unknown(Some(holder), ShownBy::Order, None)
        };
        Some((resolved, definite))
    }
}

/// One cached scope answer in [`ScopePlaces::cache`] and [`WalkIds::answers`].
///
/// Storing `asked` alongside `resolved` fits inside the padding of `(HandleKey, Resolved)` so
/// [`ScopeRecord::note_with`] marks handles read by the note's subjects in place without
/// allocating a separate tracking buffer or rehashing keys.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct CachedAnswer {
    resolved: Resolved,
    asked: bool,
}

impl CachedAnswer {
    #[inline]
    fn new(resolved: Resolved) -> Self {
        Self {
            resolved,
            asked: false,
        }
    }
}

/// One scope's places ([`ScopeRecord`], [`ScopeWalk`]): the ids resolved (`m_Seq_idMap`) and
/// the sequences loaded, in the order of their loads (`m_TSE_BySeqId`), with the keys of the one
/// definition line by which each was loaded stored in flat arenas and indexed lazily on demand.
#[derive(Debug, Default)]
struct ScopePlaces {
    cache: rustc_hash::FxHashMap<HandleKey, CachedAnswer>,
    /// The sequences loaded, in order (8 bytes per load).
    loads: Vec<DbSequence>,
    /// The definition line of each load (its B-line) up to the last load by another line than the
    /// first: a load past its end was made by line 0, so that a scope of loads by their first
    /// lines keeps none (`ScopePlaces::note_line`; review 3 of line DBID hr-2a, M3).
    lines: Vec<u32>,
    /// Flat arenas of the ONE loaded definition line per entry in `loads`.
    line_handles: Vec<HandleKey>,
    handle_ends: Vec<u32>,
    /// The ids of each line ([`HeldId::add`]).
    line_ids: Vec<u64>,
    id_ends: Vec<u32>,
    /// Inverted index over `loads`, built only on the first `holders()` query.
    index: std::sync::OnceLock<ScopeIndex>,
    /// The ranges of loads from a failed prefetch ([`ScopeWalk::failed_prefetch`]), whose
    /// occurrence and order among themselves LOSAT does not know.
    maybe: Vec<std::ops::Range<u32>>,
}

impl Clone for ScopePlaces {
    fn clone(&self) -> Self {
        ScopePlaces {
            cache: self.cache.clone(),
            loads: self.loads.clone(),
            lines: self.lines.clone(),
            line_handles: self.line_handles.clone(),
            handle_ends: self.handle_ends.clone(),
            line_ids: self.line_ids.clone(),
            id_ends: self.id_ends.clone(),
            index: std::sync::OnceLock::new(),
            maybe: self.maybe.clone(),
        }
    }
}

impl ScopePlaces {
    /// Adds a load of `sequence` by its definition line `line`, directly from that line's Seq-ids
    /// `ids` (zero temporary heap allocations).
    fn add_ids(&mut self, sequence: DbSequence, line: usize, ids: &[ParsedSeqId]) {
        let at = u32::try_from(self.loads.len()).unwrap_or(u32::MAX);
        for id in ids {
            HeldId::add(id, &mut self.line_handles, &mut self.line_ids);
        }
        self.add_line(at, sequence, line);
    }

    /// Adds a load of `keys` by the line `line`.
    fn add_blob(&mut self, keys: &BlobKeys, line: usize) {
        let Some(sequence) = keys.sequence else {
            return;
        };
        let at = u32::try_from(self.loads.len()).unwrap_or(u32::MAX);
        self.line_handles.extend_from_slice(keys.line_handles(line));
        self.line_ids.extend_from_slice(keys.line_ids(line));
        self.add_line(at, sequence, line);
    }

    /// Ends the load `at` of `sequence` by its line `line`, whose handles and ids are the last of
    /// the arenas.
    fn add_line(&mut self, at: u32, sequence: DbSequence, line: usize) {
        self.handle_ends.push(self.line_handles.len() as u32);
        self.id_ends.push(self.line_ids.len() as u32);
        self.note_line(line);
        self.loads.push(sequence);
        if let Some(mut index) = self.index.take() {
            let (handles, ids) = self.line_of(at);
            index.add_load(at, handles, ids);
            self.index = index.into();
        }
    }

    /// The handles and the ids of the line of the load `at`.
    fn line_of(&self, at: u32) -> (&[HandleKey], &[u64]) {
        let at = at as usize;
        let range = |ends: &[u32]| {
            let start = at.checked_sub(1).map_or(0, |before| ends[before] as usize);
            start..ends[at] as usize
        };
        (
            &self.line_handles[range(&self.handle_ends)],
            &self.line_ids[range(&self.id_ends)],
        )
    }

    /// The loads whose line holds the id of `keys` exactly (`exact`), else by an id that the scope
    /// takes for it or matches weakly, in the order of the loads, each with how it holds it.
    fn holders(&self, keys: &IdKeys, exact: bool) -> Vec<(u32, ShownBy)> {
        if self.loads.is_empty() {
            return Vec::new();
        }
        let index = self.index.get_or_init(|| ScopeIndex::build(self));
        let mut found: Vec<(u32, ShownBy)> = Vec::new();
        if exact {
            if let Some(at) = keys.handle.and_then(|handle| index.exact.get(&handle)) {
                found.extend(at.iter().map(|&at| (at, ShownBy::Holder)));
            }
        } else {
            for key in &keys.scope {
                if let Some(at) = index.keys.get(key) {
                    found.extend(at.iter().map(|&at| (at, ShownBy::Holder)));
                }
            }
            for key in &keys.weak {
                if let Some(at) = index.keys.get(key) {
                    found.extend(at.iter().map(|&at| (at, ShownBy::Weak)));
                }
            }
        }
        found.sort_unstable();
        found.dedup_by_key(|(at, _)| *at);
        found
    }

    /// Whether the load `at` comes from a failed prefetch (`maybe`) and may not have happened.
    fn is_maybe(&self, at: u32) -> bool {
        self.maybe.iter().any(|range| range.contains(&at))
    }

    /// The ids of the loads that the id of `keys` finds, exactly (`exact`) or as
    /// [`ScopePlaces::holders`] tells (then without that id itself, which the scope asks first),
    /// each once, with what the scope gives for it, in the order of their first loads.
    /// `recorded`: of a recorded scope, its first `recorded` loads, whose order LOSAT does not know.
    fn matches(&self, keys: &IdKeys, exact: bool, recorded: Option<u32>) -> Vec<IdMatch> {
        let mut found = self.holders(keys, exact);
        found.retain(|&(at, _)| recorded.is_none_or(|loads| at < loads));
        let mut held: Vec<(Option<HandleKey>, (u32, ShownBy), HandleRank)> = Vec::new();
        for (at, _) in found {
            let (handles, ids) = self.line_of(at);
            held.extend(HeldId::of_line(handles, ids).filter_map(|id| {
                let holds = |sought: &[u64]| id.keys.iter().any(|key| sought.contains(key));
                let itself = id.handle.is_some() && id.handle == keys.handle;
                let by = match exact {
                    true => itself.then_some(ShownBy::Holder),
                    false if itself => None,
                    false if holds(&keys.scope) => Some(ShownBy::Holder),
                    false => holds(&keys.weak).then_some(ShownBy::Weak),
                };
                Some((id.handle, (at, by?), id.rank))
            }));
        }
        held.sort_unstable();
        let mut ids: Vec<(u32, IdMatch)> = held
            .chunk_by(|a, b| a.0.is_some() && a.0 == b.0)
            .map(|loads| {
                let (handle, (first, _), rank) = loads[0];
                let loads = loads.iter().map(|&(_, load, _)| load);
                let (resolved, definite) = self.first_of(loads, recorded.is_none());
                let id = IdMatch {
                    handle,
                    rank,
                    resolved,
                    definite,
                };
                (first, id)
            })
            .collect();
        ids.sort_by_key(|&(first, _)| first);
        ids.into_iter().map(|(_, id)| id).collect()
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:884-945 (`x_FindBestTSE`,
    // `x_IsBetter`)
    /// The first of the loads `found` that hold one id (at least one, in their order) as the
    /// scope's index gives it, and whether a load in `found` is definite (not only from a failed
    /// prefetch, `maybe`): `Unknown` where another sequence's load could come first (among `maybe`
    /// loads before the first definite load, or against that definite load; any of them where the
    /// loads are not in their order, `ordered` false).
    fn first_of(
        &self,
        found: impl Iterator<Item = (u32, ShownBy)> + Clone,
        ordered: bool,
    ) -> (Resolved, bool) {
        let sure = found.clone().position(|(at, _)| !self.is_maybe(at));
        let read = match sure {
            Some(sure) if ordered => sure + 1,
            _ => usize::MAX,
        };
        let candidates = found.take(read).map(|(at, by)| (self.sequence(at), by, at));
        let mut others = candidates.clone();
        let Some((sequence, by, _)) = others.next() else {
            return (Resolved::Nothing, false);
        };
        let resolved = if others.any(|(other, ..)| other != sequence) {
            Resolved::Unknown(Some(sequence), ShownBy::Order, None)
        } else {
            let line = one_line(candidates.map(|(.., at)| self.line(at)));
            Resolved::Blob(sequence, by, line)
        };
        (resolved, sure.is_some())
    }

    /// The sequence of the load `at`.
    fn sequence(&self, at: u32) -> DbSequence {
        self.loads[at as usize]
    }

    /// The definition line by which the load `at` was made.
    fn line(&self, at: u32) -> u32 {
        self.lines.get(at as usize).copied().unwrap_or(0)
    }

    /// Notes the line `line` of the load about to be added (`lines`).
    fn note_line(&mut self, line: usize) {
        let line = line_number(line);
        if line != 0 {
            self.lines.resize(self.loads.len(), 0);
            self.lines.push(line);
        }
    }
}

/// The B-line number of a definition line index ([`NO_LINE`] past `u32`).
fn line_number(line: usize) -> u32 {
    u32::try_from(line).unwrap_or(NO_LINE)
}

/// The line of the loads of one sequence whose lines are `lines` where they are one line, else
/// [`NO_LINE`]: the scope then holds that sequence's blob by several lines, and which Bioseq it
/// gives is LOSAT's open point (the sequence is the same: the subject itself stays loaded, and no
/// holder's record is written).
fn one_line(mut lines: impl Iterator<Item = u32>) -> u32 {
    let Some(first) = lines.next() else {
        return NO_LINE;
    };
    match lines.all(|line| line == first) {
        true => first,
        false => NO_LINE,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:438-447 (the blob
// id: the OID and the requested handle)
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1999-2070 (cited at `ScopeWalk`)
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1515-1560
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3365 (cited at `ScopeWalk`)
// A blob that the data source holds (locked by a scope, or among the unlocked blobs it keeps) is
// given again without `x_LoadData`, so its `RegisterIds` does not run again: only a new blob id
// registers. The data source keeps up to 10 unlocked blobs (`OBJMGR_BLOB_CACHE`) and a scope up to
// 10 that no handle locks (`OBJMGR_SCOPE_AUTORELEASE_SIZE`); a blob dropped from both is loaded
// again, with `RegisterIds`, where a later read of the scope reaches it (`SUnloadedInfo::LockTSE`,
// `GetBlobById`). Which blobs the formatters' handles keep locked LOSAT does not follow, so in a
// run with more than 10 blob ids each read of a blob loaded before may register its lines again
// (`LoaderIds::maybe_use`); with 10 or fewer, nothing is ever dropped.
/// The number of blobs that NCBI's data source keeps unlocked (`OBJMGR_BLOB_CACHE`'s default):
/// with no more blob ids in the run, no blob is dropped and loaded again.
const BLOBS_KEPT: usize = 10;

/// One recorded scope (`ScopeRecord`'s latest batch, or the whole run when the run keeps one
/// scope): its loads (`places`), Seq-align id resolutions (`by_id`), and unresolved handles
/// (`unresolved`). Queries read only the entries from before a walk's snapshot `(notes, loads)`,
/// without scanning or filtering unrelated batches.
#[derive(Clone, Debug, Default)]
struct RecordedBatchScope {
    batch: usize,
    places: ScopePlaces,
    /// By Seq-align id handle: the first `(load_index, sequence)` in this scope whose B-line is
    /// the load's own ([`ScopePlaces::line`]), kept inline so a handle with one answer makes no
    /// per-handle `Vec` allocation; further answers for that handle go to `by_id_extra`.
    by_id: rustc_hash::FxHashMap<HandleKey, (u32, DbSequence)>,
    /// Overflow `(load_index, sequence)` answers for handles recorded more than once in `by_id`.
    by_id_extra: rustc_hash::FxHashMap<HandleKey, Vec<(u32, DbSequence)>>,
    /// By Seq-align id handle: the first `(load_index, sequence, line)` whose line is not that of
    /// the load at `load_index` ([`RecordedBatchScope::add_answer`]): a scope's answer that made
    /// no load of its own, or by another line than the blob's (rare, so apart from `by_id`, which
    /// holds one entry per handle of the run's outfmt 5 scope). Further answers for the same
    /// handle go to `answered_extra`.
    answered: rustc_hash::FxHashMap<HandleKey, (u32, DbSequence, u32)>,
    /// Overflow `(load_index, sequence, line)` answers for handles recorded more than once in
    /// `answered`.
    answered_extra: rustc_hash::FxHashMap<HandleKey, Vec<(u32, DbSequence, u32)>>,
    /// Handles that resolved to no Bioseq in this scope, with the notes that recorded them.
    unresolved: rustc_hash::FxHashMap<HandleKey, Vec<u32>>,
    /// Handles whose load in this scope LOSAT does not know the answer of ([`ScopeRecord::note_with`]),
    /// with the notes that recorded them and that answer (`Resolved::Unknown`), which a later read
    /// of the scope gets.
    unknown: rustc_hash::FxHashMap<HandleKey, Vec<(u32, Resolved)>>,
}

impl RecordedBatchScope {
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3365
    /// Records one note's unresolved handles, loads, held loads, walk-cached answers, and unknown
    /// handles into this scope, reserving once for `loads`, `held`, and `given` together so the
    /// answer map does not regrow between them.
    fn add_note(
        &mut self,
        note: u32,
        unresolved: &[HandleKey],
        loads: &[(&ParsedSubject, LoadedBlobRef)],
        held: &[&HeldLoad],
        given: &[(HandleKey, DbSequence, u32)],
        unknown: &[(HandleKey, Resolved)],
    ) {
        for &handle in unresolved {
            self.unresolved.entry(handle).or_default().push(note);
        }
        self.reserve_answers(loads, held, given);
        self.add_loads(loads);
        self.add_held(held);
        self.add_given(given);
        self.add_unknown(note, unknown);
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3365
    /// Reserves space once per note in `by_id` (or `answered` when no load exists or is added)
    /// for `loads`, `held`, and `given` together.
    fn reserve_answers(
        &mut self,
        loads: &[(&ParsedSubject, LoadedBlobRef)],
        held: &[&HeldLoad],
        given: &[(HandleKey, DbSequence, u32)],
    ) {
        let count = loads.len() + held.len() + given.len();
        if count == 0 {
            return;
        }
        let has_loads = !self.places.loads.is_empty()
            || !loads.is_empty()
            || held.iter().any(|load| load.blob.is_some());
        if has_loads {
            self.by_id.reserve(count);
        } else {
            self.answered.reserve(count);
        }
    }

    /// Adds the note's own loads `loads` ([`ScopeRecord::note_with`]): each blob's Bioseq enters
    /// the scope by its line, and the subject's Seq-align id resolves to its sequence.
    fn add_loads(&mut self, loads: &[(&ParsedSubject, LoadedBlobRef)]) {
        for (subject, blob) in loads {
            let at = u32::try_from(self.places.loads.len()).unwrap_or(u32::MAX);
            blob.add_to_places(&mut self.places, subject);
            if let Some(id) = subject.id_handle() {
                let line = self.places.line(at);
                self.add_answer(id, at, blob.sequence(), line);
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3365
    /// Records that the handle `handle` resolved to `sequence` by the line `line`, as the load
    /// `at` (an earlier load where the answer made none of its own): in `by_id` where `line` is
    /// that load's, else in `answered`, storing the first answer inline and further answers in
    /// the matching overflow map.
    fn add_answer(&mut self, handle: HandleKey, at: u32, sequence: DbSequence, line: u32) {
        if (at as usize) < self.places.loads.len() && self.places.line(at) == line {
            match self.by_id.entry(handle) {
                std::collections::hash_map::Entry::Vacant(slot) => {
                    slot.insert((at, sequence));
                }
                std::collections::hash_map::Entry::Occupied(_) => {
                    self.by_id_extra
                        .entry(handle)
                        .or_default()
                        .push((at, sequence));
                }
            }
        } else {
            match self.answered.entry(handle) {
                std::collections::hash_map::Entry::Vacant(slot) => {
                    slot.insert((at, sequence, line));
                }
                std::collections::hash_map::Entry::Occupied(_) => {
                    self.answered_extra
                        .entry(handle)
                        .or_default()
                        .push((at, sequence, line));
                }
            }
        }
    }

    /// Records the answers `given` of the walk's cache that no load of the note made (the
    /// description table's second lookup by a display id, [`ScopeWalk::display`]): the scope keeps
    /// them as it does the loads' (`m_Seq_idMap`), as the load that came last.
    fn add_given(&mut self, given: &[(HandleKey, DbSequence, u32)]) {
        let at = u32::try_from(self.places.loads.len().saturating_sub(1)).unwrap_or(u32::MAX);
        for &(handle, sequence, line) in given {
            self.add_answer(handle, at, sequence, line);
        }
    }

    /// Adds the loads `held` that NCBI's places answered before the lookup ([`HeldLoad`]): a new
    /// blob's Bioseq enters the scope by its line; each requested id resolves to the sequence
    /// (one that the scope gave, after the loads that it gave it from, by the line of the walk's
    /// answer).
    fn add_held(&mut self, held: &[&HeldLoad]) {
        for load in held {
            let at = match &load.blob {
                Some((keys, line)) => {
                    let at = u32::try_from(self.places.loads.len()).unwrap_or(u32::MAX);
                    self.places.add_blob(keys, *line);
                    at
                }
                None => {
                    u32::try_from(self.places.loads.len().saturating_sub(1)).unwrap_or(u32::MAX)
                }
            };
            self.add_answer(load.requested, at, load.sequence, load.line);
        }
    }

    /// Records the handles `unknown` of the note `note` whose answer LOSAT does not know, each with
    /// its answer (`Resolved::Unknown`: the other sequence that may have come first where LOSAT
    /// names it).
    fn add_unknown(&mut self, note: u32, unknown: &[(HandleKey, Resolved)]) {
        for &(handle, answer) in unknown {
            self.unknown.entry(handle).or_default().push((note, answer));
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3365
    /// Step 1 (`m_Seq_idMap`) of `handle` among the first `loads` loads and `notes` notes of this
    /// recorded scope.
    fn cached(&self, handle: HandleKey, notes: u32, loads: u32) -> Option<Resolved> {
        if !self.unknown.is_empty() {
            if let Some(&(_, answer)) = self
                .unknown
                .get(&handle)
                .and_then(|at| at.iter().find(|&&(note, _)| note < notes))
            {
                return Some(answer);
            }
        }
        let unresolved = !self.unresolved.is_empty()
            && self
                .unresolved
                .get(&handle)
                .is_some_and(|at| at.iter().any(|&note| note < notes));
        let by_id_rest = (!self.by_id_extra.is_empty())
            .then(|| self.by_id_extra.get(&handle))
            .flatten();
        let by_load = self
            .by_id
            .get(&handle)
            .into_iter()
            .chain(by_id_rest.into_iter().flatten())
            .filter(|&&(at, _)| at < loads)
            .map(|&(at, sequence)| (sequence, self.places.line(at)));
        let answered_first = (!self.answered.is_empty())
            .then(|| self.answered.get(&handle))
            .flatten();
        let answered_rest = (!self.answered_extra.is_empty())
            .then(|| self.answered_extra.get(&handle))
            .flatten();
        let apart = answered_first
            .into_iter()
            .chain(answered_rest.into_iter().flatten())
            .filter(|&&(at, ..)| at < loads)
            .map(|&(_, sequence, line)| (sequence, line));
        let found = by_load.chain(apart);
        let Some((first, _)) = found.clone().next() else {
            return unresolved.then_some(Resolved::Nothing);
        };
        Some(
            if !unresolved && found.clone().all(|(sequence, _)| sequence == first) {
                let line = one_line(found.map(|(_, line)| line));
                Resolved::Blob(first, ShownBy::Holder, line)
            } else {
                Resolved::Unknown(None, ShownBy::Order, None)
            },
        )
    }
}

/// The uses of one note ([`NoteUses`]) with its `maybe` uses by handle: the first sequence that
/// they register the handle with, and the first other one ([`NoteUses::others`]).
struct NoteOthers<'u> {
    uses: &'u NoteUses,
    maybe: rustc_hash::FxHashMap<HandleKey, (DbSequence, Option<DbSequence>)>,
}

impl NoteOthers<'_> {
    /// Another sequence than `sequence` that a use of the note registers `handle` with (in any
    /// order, or perhaps), where one does: a load of the note by that handle may have come after
    /// it and given its blob, where LOSAT does not know the order of the note's loads. Of the
    /// `maybe` uses, the first in the note's order whose sequence is not `sequence`.
    fn other_than(&self, handle: HandleKey, sequence: DbSequence) -> Option<DbSequence> {
        let uses = self.uses;
        let merged = uses
            .merged
            .get(&handle)
            .map(|registrant| registrant.sequence);
        let ambiguous = uses
            .extra_ambiguous
            .get(&handle)
            .into_iter()
            .flatten()
            .copied();
        let ordered = uses
            .ordered
            .get(&handle)
            .map(|registrant| registrant.sequence);
        let maybe = self.maybe.get(&handle).and_then(|&(first, other)| {
            if first != sequence {
                Some(first)
            } else {
                other
            }
        });
        merged
            .into_iter()
            .chain(ambiguous)
            .chain(ordered)
            .chain(maybe)
            .find(|&other| other != sequence)
    }
}

/// How a load of one note of [`ScopeRecord::note_with`] uses the loader's `m_Ids`
/// ([`NoteUses`]): in an order that LOSAT does not know (the note's own loads, a tie of the
/// prefetch's pass), in the walk's order (a held load that the walk made one at a time), or
/// perhaps not at all (a load that one of a run's two possible scope lifetimes makes and the
/// other does not).
#[derive(Clone, Copy, PartialEq, Eq)]
enum NoteUse {
    Unordered,
    Ordered,
    Maybe,
}

/// The uses of the loader's `m_Ids` that one note of [`ScopeRecord::note_with`] makes, before they
/// enter [`LoaderIds`]: those whose order LOSAT does not know (`merged`, where a handle that two
/// sequences register is not sure and `extra_ambiguous` lists them), those of the held loads in the
/// walk's order (`ordered`, the last registrant of each handle), and those that may not have
/// happened (`maybe`).
#[derive(Default)]
struct NoteUses {
    merged: rustc_hash::FxHashMap<HandleKey, Registrant>,
    extra_ambiguous: rustc_hash::FxHashMap<HandleKey, Vec<DbSequence>>,
    /// The number of uses (each takes a time of the loader's clock).
    total: u64,
    maybe: Vec<(HandleKey, Registrant)>,
    ordered: rustc_hash::FxHashMap<HandleKey, Registrant>,
    ordered_uses: u64,
}

impl NoteUses {
    /// A use of `handle` with the registrant `sequence`, as `kind` orders it.
    fn add(&mut self, kind: NoteUse, handle: HandleKey, sequence: DbSequence) {
        let registrant = Registrant::of(sequence);
        match kind {
            NoteUse::Unordered => self.unordered(handle, registrant),
            NoteUse::Ordered => {
                self.ordered_uses += 1;
                self.ordered.insert(handle, registrant);
            }
            NoteUse::Maybe => self.maybe.push((handle, registrant)),
        }
    }

    /// A use of `handle` among the note's unordered ones: where another sequence registered it
    /// too, the handle's registrant is not sure.
    fn unordered(&mut self, handle: HandleKey, registrant: Registrant) {
        self.total += 1;
        self.merged
            .entry(handle)
            .and_modify(|existing| {
                if !existing.sure || !registrant.sure || existing.sequence != registrant.sequence {
                    existing.sure = false;
                    let list = self.extra_ambiguous.entry(handle).or_default();
                    for sequence in [existing.sequence, registrant.sequence] {
                        if !list.contains(&sequence) {
                            list.push(sequence);
                        }
                    }
                }
            })
            .or_insert(registrant);
    }

    /// The note's uses indexed by handle for [`NoteOthers::other_than`] (line DBID hr2w2 review,
    /// F1: its `maybe` uses, which a run of many blob ids makes for every handle of a blob that is
    /// not new, are indexed once, not scanned at each load of the note).
    fn others(&self) -> NoteOthers<'_> {
        let mut maybe: rustc_hash::FxHashMap<HandleKey, (DbSequence, Option<DbSequence>)> =
            rustc_hash::FxHashMap::default();
        for &(handle, registrant) in &self.maybe {
            let sequence = registrant.sequence;
            maybe
                .entry(handle)
                .and_modify(|(first, other)| {
                    if other.is_none() && *first != sequence {
                        *other = Some(sequence);
                    }
                })
                .or_insert((sequence, None));
        }
        NoteOthers { uses: self, maybe }
    }

    /// Merges the held loads' ordered uses into `merged` and resolves any handle registered by
    /// several sequences of the note where the walk of the note's loads (`last`, [`WalkIds`])
    /// registered it last with one of them (line DBID ord-hold: NCBI's loads of a batch in the
    /// walk's order). Split from [`Self::apply`] so the caller drops [`WalkIds`] before `ids`
    /// grows.
    fn resolve_last(&mut self, last: impl Fn(HandleKey) -> Option<DbSequence>) {
        self.total += self.ordered_uses - self.ordered.len() as u64;
        for (handle, registrant) in std::mem::take(&mut self.ordered) {
            self.unordered(handle, registrant);
        }
        if self.extra_ambiguous.is_empty() {
            return;
        }
        for (handle, registrant) in self.merged.iter_mut().filter(|(_, r)| !r.sure) {
            let Some(sequence) = last(*handle) else {
                continue;
            };
            let named = self.extra_ambiguous.get(handle);
            if registrant.sequence == sequence || named.is_some_and(|all| all.contains(&sequence)) {
                *registrant = Registrant::of(sequence);
                self.extra_ambiguous.remove(handle);
            }
        }
    }

    /// Enters the resolved uses into `ids` (after [`Self::resolve_last`]): the unordered uses and
    /// then the uses that may not have happened.
    fn apply(self, ids: &mut LoaderIds) {
        ids.use_unordered_map(self.merged, self.extra_ambiguous, self.total);
        for (handle, registrant) in self.maybe {
            ids.maybe_use(handle, registrant);
        }
    }
}

/// What a run loaded before a walk of its reports' loads ([`LoadsBefore`], noted batch by batch
/// by `common::database::note_batch`, the one producer: the run's record,
/// `TaxdbRun::note_loaded`, and a stop's copy, `TaxdbRun::loads_at_stop`):
/// - the data loader's `m_Ids` ([`LoaderIds`], copy-on-write via `Arc`);
/// - the compact `BlobKeys` of sequences that `m_Ids` may still hold as registrants (plus kept
///   scope sequences when the run keeps one scope, `keeps_scope != Some(false)`);
/// - the blob ids loaded (ordinal id, requested handle, with the first note of each: a blob loaded
///   again registers nothing while at most [`BLOBS_KEPT`] blob ids exist);
/// - the current batch's scope (`current_batch`: dropped immediately on every new batch when
///   `keeps_scope == Some(false)` so memory and lookup time stay bounded per batch), and the
///   run-wide scope (`all_scope`: populated only when `keeps_scope != Some(false)`, i.e. outfmt 5
///   or unknown, where lookups never filter out earlier batches).
#[derive(Clone, Debug, Default)]
pub struct ScopeRecord {
    /// Whether the run keeps one scope across query batches (`Some(false)` for every format that
    /// calls `ResetScopeHistory`, `Some(true)` for outfmt 5, `None` when unknown / tests).
    keeps_scope: Option<bool>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// Whether each query batch's scope is reset once noted (`CBlastFormat::ResetScopeHistory`
    /// at the end of a single-round batch in `blastx`, `blastn`, `tblastx`, `tblastn`; `false`
    /// for `psiblast` iterations and unit tests, which may re-enter the same batch's scope).
    single_round_scope: bool,
    ids: std::sync::Arc<LoaderIds>,
    /// Compact `BlobKeys` of sequences that `ids` may still hold (and, when `keeps_scope !=
    /// Some(false)`, sequences of the kept scope for `relock`). Copy-on-write via `Arc` so
    /// `LoadsBefore` reads it in O(1) without locking or scanning.
    loader_blobs: std::sync::Arc<rustc_hash::FxHashMap<u32, std::sync::Arc<BlobKeys>>>,
    /// The blob ids loaded (ordinal id, requested handle; 0 for none), with the first note of
    /// each.
    blob_ids: rustc_hash::FxHashMap<(u32, HandleKey), u32>,
    /// The first note after which the run had loaded more than [`BLOBS_KEPT`] blob ids.
    many_blobs: Option<u32>,
    /// Latest batch's recorded scope (dropped on every new batch when `keeps_scope ==
    /// Some(false)`, and snapshot-shared via `Arc` with `LoadsBefore`).
    current_batch: Option<std::sync::Arc<RecordedBatchScope>>,
    /// Run-wide recorded scope, kept only when `keeps_scope != Some(false)` (outfmt 5 or unknown).
    all_scope: Option<RecordedBatchScope>,
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): in place of the recorded scopes, what the walk of the block
    /// search's last call held at its end ([`ScopeRecord::take_walk`]); `None` elsewhere.
    walked: Option<std::sync::Arc<WalkedState>>,
    notes: u32,
    total_loads: u32,
}

/// EXPERIMENT (LOSAT_X_BPQBLOCK): what a [`ScopeWalk`] holds at the end of its call beside the
/// loader's ids, blobs and blob ids, which the record holds in its own fields
/// ([`ScopeRecord::take_walk`]): the parts that the next call's walk goes on with
/// ([`ScopeWalk::go_on_with`]).
#[derive(Debug)]
struct WalkedState {
    /// The walk's last batch, whose scope `scope` is where the run does not keep one scope.
    batch: Option<usize>,
    scope: ScopePlaces,
    scope_handles: rustc_hash::FxHashMap<u32, Box<[HandleKey]>>,
    maybe_blobs: rustc_hash::FxHashSet<(u32, HandleKey)>,
    loader_holds: rustc_hash::FxHashSet<u32>,
}

impl WalkedState {
    /// Whether loads of the batch `batch` (`None`: of the record's last) in a run that keeps one
    /// scope where `keeps_scope` find this state's scope.
    fn holds_scope_of(&self, keeps_scope: bool, batch: Option<usize>) -> bool {
        keeps_scope || batch.is_none_or(|batch| self.batch == Some(batch))
    }
}

impl ScopeRecord {
    /// Records whether the run keeps one scope across batches (`Some(false)` drops earlier
    /// batches' scope places on every new batch; `Some(true)` or `None` keeps run-wide scope).
    pub fn set_keeps_scope(&mut self, keeps: Option<bool>) {
        self.keeps_scope = keeps;
        if self.single_round_scope && keeps == Some(false) {
            self.current_batch = None;
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// Records whether each query batch's scope ends as soon as it is noted (single-round
    /// programs whose `CBlastFormat::ResetScopeHistory` clears the batch scope before any later
    /// walk can enter that batch again).
    pub fn set_single_round_scope(&mut self, single_round: bool) {
        self.single_round_scope = single_round;
        if single_round && self.keeps_scope == Some(false) {
            self.current_batch = None;
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// Mirrors `CBlastFormat::ResetScopeHistory`: clears the recorded batch scope when the run
    /// does not keep one scope across batches (`keeps_scope == Some(false)`).
    pub fn reset_scope(&mut self) {
        if self.keeps_scope == Some(false) {
            self.current_batch = None;
        }
    }

    /// [`ScopeRecord::note_with`] without held loads, for unit tests.
    #[cfg(test)]
    pub fn note<'p>(
        &mut self,
        batch: usize,
        subjects: impl IntoIterator<Item = &'p ParsedSubject>,
    ) {
        self.note_with(batch, subjects, &[], None);
    }

    /// Records the loads `subjects` of the query batch `batch`, each by the subject's own
    /// Seq-align id: its lookup in `m_Ids` (the sequence that the notes before registered for it,
    /// [`ScopeRecord::held_instead`]), else the blob that its lookup gives
    /// ([`ParsedSubject::loaded_blob_ref`]), whose lines register every handle where its blob id
    /// is new (where it is not, and the run has more than [`BLOBS_KEPT`] blob ids, they may
    /// register again), and its id resolves to it; an id whose
    /// lookup gives no blob (none, or a record whose lines do not hold it) resolves to no Bioseq
    /// where no blob of the run may have registered its handle (where one may have, the order of
    /// the note's loads decides, which LOSAT does not know: a later read asks the loader).
    ///
    /// With them the loads `held`, the loads of the same batch that NCBI's places answered before
    /// the lookup with another sequence than its ([`HeldLoad`], [`HitLoads::held_loads`]): a
    /// subject whose Seq-align id's handle such a load requested loaded that load's sequence, not
    /// its own (review 1 of line DBID hr-3, H1). A held load
    /// from the loader's `m_Ids` is a load of its blob by the requested handle (its lines register
    /// where its blob id is new, its Bioseq enters the scope by its line); one from the scope
    /// (steps 1 and 2) loads nothing, and the scope's cache keeps its answer. So does a subject
    /// whose Seq-align id the batch's scope resolved at an earlier note (psiblast's round before:
    /// [`ScopeRecord::scope_resolved`]): its load asks the loader nothing, and `m_Ids` keeps what
    /// it held (review 1 of line DBID hr-3, M3: the prefetch of a query's second round).
    ///
    /// `order`: the walk of the batch's loads where one ran ([`WalkIds`]), consumed here so its
    /// tables are freed before `NoteUses`, `LoaderIds`, and `RecordedBatchScope` allocate; it tells
    /// which of the note's sequences registered a handle last, and what each load gave (its scope's
    /// cache); without it, the note's own loads are a set whose order LOSAT does not know. Where
    /// LOSAT does not know what a load gave (the walk's answer is unknown; without one, `m_Ids` may
    /// hold another sequence, [`ScopeRecord::held_instead`] `Err`; without a walk, another load of
    /// the note registers the handle with another sequence), the recorded scopes keep the handle
    /// as unknown (`RecordedBatchScope::unknown`): a later read of the batch (psiblast's second
    /// round) refuses where it would write a guess (line DBID hr2w2, S2).
    pub fn note_with<'p>(
        &mut self,
        batch: usize,
        subjects: impl IntoIterator<Item = &'p ParsedSubject>,
        held: &[&HeldLoad],
        order: Option<WalkIds>,
    ) {
        let held_handles: rustc_hash::FxHashSet<HandleKey> =
            held.iter().map(|load| load.requested).collect();
        let mut loads: Vec<(&ParsedSubject, LoadedBlobRef)> = Vec::new();
        let mut unresolved: Vec<HandleKey> = Vec::new();
        // The handles of loads that `m_Ids` may hold for another sequence than the lookup's,
        // with that sequence: LOSAT does not know which the load gives.
        let mut unsure: Vec<(HandleKey, DbSequence)> = Vec::new();
        let mut throwing: Vec<(HandleKey, DbSequence)> = Vec::new();
        // The handles of the loads whose answer LOSAT does not know (the walk's, or the note's
        // where `m_Ids` may hold another sequence, or where the note's loads, whose order LOSAT
        // does not know, register the handle with another sequence), for the recorded scopes:
        // a later read there refuses where it writes (line DBID hr2w2, S2).
        let mut unknown: Vec<(HandleKey, Resolved)> = Vec::new();
        let unknown_of = |(handle, other): (HandleKey, DbSequence)| {
            (handle, Resolved::Unknown(Some(other), ShownBy::Order, None))
        };
        let keeps_all = self.keeps_scope != Some(false);
        let keep_current_batch = self.keeps_scope != Some(true)
            && !(self.single_round_scope && self.keeps_scope == Some(false));
        let needs_scope = keep_current_batch || keeps_all;
        let has_order = order.is_some();
        let (mut walk_answers, walk_last) = match order {
            Some(walk) if walk.batch == Some(batch) => (walk.answers, walk.last),
            _ => (Default::default(), Default::default()),
        };
        let mut asked_answers = 0usize;
        for subject in subjects {
            let answer = if let Some(handle) = subject.id_handle() {
                let answer = if !walk_answers.is_empty() {
                    if needs_scope {
                        walk_answers.get_mut(&handle).map(|entry| {
                            if !entry.asked {
                                entry.asked = true;
                                asked_answers += 1;
                            }
                            entry.resolved
                        })
                    } else {
                        walk_answers.get(&handle).map(|entry| entry.resolved)
                    }
                } else {
                    None
                };
                if held_handles.contains(&handle)
                    || self.scope_resolved(batch, handle) == Some(true)
                {
                    continue;
                }
                answer
            } else {
                None
            };
            let walked = match answer {
                Some(Resolved::Blob(sequence, ..)) => Some(sequence),
                _ => None,
            };
            if needs_scope {
                if let (Some(handle), Some(unknown_answer @ Resolved::Unknown(..))) =
                    (subject.id_handle(), answer)
                {
                    unknown.push((handle, unknown_answer));
                }
            }
            match subject.loaded_blob_ref() {
                Some(blob) => match self.held_instead(subject, blob.sequence(), walked) {
                    Ok(held) => loads.push((subject, held.unwrap_or(blob))),
                    Err(other) => {
                        if needs_scope {
                            unknown.extend(walked.is_none().then_some(unknown_of(other)));
                        }
                        unsure.push(other);
                        loads.push((subject, blob));
                    }
                },
                // The lookup adds the handle, then the Bioseq's build throws (`throwing_blob`),
                // again where `m_Ids` holds it for a copy of this record; for another sequence,
                // the load gives that sequence's blob.
                None => match subject.id_handle().zip(subject.throwing_blob()) {
                    Some((handle, looked_up)) => {
                        match self.held_instead(subject, looked_up, walked) {
                            Ok(Some(held)) if !subject.own(held.sequence()) => {
                                loads.push((subject, held));
                            }
                            Ok(held) => {
                                throwing
                                    .push((handle, held.map_or(looked_up, |held| held.sequence())));
                            }
                            Err(other) => {
                                if needs_scope {
                                    unknown.extend(walked.is_none().then_some(unknown_of(other)));
                                }
                                unsure.push(other);
                                throwing.push((handle, looked_up));
                            }
                        }
                    }
                    None if !subject.load_throws_by_id() => {
                        if needs_scope {
                            unresolved.extend(subject.id_handle());
                        }
                    }
                    None => {}
                },
            }
        }
        // The walk's cache is `m_Seq_idMap`: it keeps the answer of a lookup that no load of the
        // note made too (the description table's second lookup by a display id,
        // [`ScopeWalk::display`], whose answer a later load of that id in the scope gets: line
        // DBID hr2w2, F3). A later read of the recorded scope finds it there, not by working
        // it out again from the batch's places and `m_Ids` after all its loads. Skip when the
        // batch's scope is reset immediately (`!needs_scope`, single-round `ResetScopeHistory`).
        let mut given: Vec<(HandleKey, DbSequence, u32)> = Vec::new();
        if needs_scope {
            let unasked = walk_answers.len().saturating_sub(asked_answers);
            let scope_empty = match self.keeps_scope {
                Some(true) => self.all_scope.is_none(),
                Some(false) => self
                    .current_batch
                    .as_deref()
                    .is_none_or(|current| current.batch != batch),
                None => {
                    self.all_scope.is_none()
                        && self
                            .current_batch
                            .as_deref()
                            .is_none_or(|current| current.batch != batch)
                }
            };
            if unasked > 0 && scope_empty {
                given.reserve(unasked);
            }
            for (handle, entry) in walk_answers {
                if entry.asked || (!scope_empty && self.scope_resolved(batch, handle) == Some(true))
                {
                    continue;
                }
                match entry.resolved {
                    Resolved::Blob(sequence, _, line) => given.push((handle, sequence, line)),
                    Resolved::Unknown(..) => unknown.push((handle, entry.resolved)),
                    Resolved::Throws | Resolved::Nothing => {}
                }
            }
        } else {
            drop(walk_answers);
        }
        // `walk_answers` is consumed and dropped above before `NoteUses`, `LoaderIds`, and
        // `RecordedBatchScope` allocate.
        // Neither before the note nor after it may `m_Ids` hold the handle.
        if needs_scope {
            unresolved.retain(|&handle| self.ids.held(handle) == Held::Absent);
        }
        if loads.is_empty()
            && unresolved.is_empty()
            && throwing.is_empty()
            && held.is_empty()
            && unknown.is_empty()
            && given.is_empty()
        {
            return;
        }
        let note = self.notes;
        self.notes += 1;
        let many = self.many_blobs.is_some();
        let mut uses = NoteUses::default();
        for &(handle, sequence) in &throwing {
            uses.add(self.lifetime_use(batch, handle), handle, sequence);
        }
        for (subject, blob) in &loads {
            let sequence = blob.sequence();
            let requested = subject.id_handle();
            let kind = requested.map_or(NoteUse::Unordered, |handle| {
                self.lifetime_use(batch, handle)
            });
            if let Some(handle) = requested {
                uses.add(kind, handle, sequence);
            }
            let id = (sequence.ordinal(), requested.unwrap_or(0));
            let is_new = *self.blob_ids.entry(id).or_insert(note) == note;
            let maybe_loaded = self.maybe_loaded(id);
            if is_new && !maybe_loaded {
                blob.for_each_handle(subject, |handle| uses.add(kind, handle, sequence));
            } else if is_new || many {
                blob.for_each_handle(subject, |handle| {
                    uses.add(NoteUse::Maybe, handle, sequence);
                });
            }
        }
        self.held_uses(note, batch, held, &mut uses);
        if !has_order && needs_scope {
            let others = uses.others();
            let answers = loads
                .iter()
                .filter_map(|(subject, blob)| Some((subject.id_handle()?, blob.sequence())))
                .chain(held.iter().map(|load| (load.requested, load.sequence)));
            for (handle, sequence) in answers {
                if let Some(other) = others.other_than(handle, sequence) {
                    unknown.push(unknown_of((handle, other)));
                }
            }
        }
        uses.resolve_last(|handle| {
            walk_last
                .get(&handle)
                .map(|entry| entry.registrant.sequence)
        });
        drop(walk_last);
        let ids = std::sync::Arc::make_mut(&mut self.ids);
        uses.apply(ids);
        for (handle, sequence) in unsure {
            ids.maybe_use(
                handle,
                Registrant {
                    sequence,
                    sure: false,
                },
            );
        }
        ids.gc(true);
        // Retain compact `BlobKeys` for sequences that `ids` may still hold (and, where the run
        // keeps one scope, for `relock`).
        let blobs = std::sync::Arc::make_mut(&mut self.loader_blobs);
        if !keeps_all {
            blobs.retain(|&ord, _| ids.has_sequence(ord));
        }
        for (subject, blob) in &loads {
            let ord = blob.sequence().ordinal();
            if keeps_all || ids.has_sequence(ord) {
                blobs
                    .entry(ord)
                    .or_insert_with(|| blob.to_arc_blob_keys(subject));
            }
        }
        for load in held {
            let ord = load.sequence.ordinal();
            if let Some((keys, _)) = load
                .blob
                .as_ref()
                .filter(|_| keeps_all || ids.has_sequence(ord))
            {
                blobs.entry(ord).or_insert_with(|| keys.clone());
            }
        }
        let maybe_blobs = self
            .walked
            .as_ref()
            .map_or(0, |walked| walked.maybe_blobs.len());
        if self.many_blobs.is_none() && self.blob_ids.len() + maybe_blobs > BLOBS_KEPT {
            self.many_blobs = Some(note);
        }
        if needs_scope {
            unresolved.retain(|&handle| self.ids.held(handle) == Held::Absent);
        }
        if loads.is_empty()
            && unresolved.is_empty()
            && held.is_empty()
            && unknown.is_empty()
            && given.is_empty()
        {
            return;
        }
        let held_loads = held.iter().filter(|load| load.blob.is_some()).count();
        self.total_loads = self
            .total_loads
            .saturating_add((loads.len() + held_loads) as u32);
        // Update `current_batch` (dropping the previous batch whenever `batch` changes), unless
        // `keeps_scope == Some(true)` (where only `all_scope` is ever read) or a single-round
        // program resets the scope immediately after the batch (`ResetScopeHistory`).
        if keep_current_batch {
            if self
                .current_batch
                .as_ref()
                .is_none_or(|current| current.batch != batch)
            {
                self.current_batch = Some(std::sync::Arc::new(RecordedBatchScope {
                    batch,
                    ..RecordedBatchScope::default()
                }));
            }
            let current = std::sync::Arc::make_mut(
                self.current_batch.as_mut().expect("current batch created"),
            );
            current.add_note(note, &unresolved, &loads, held, &given, &unknown);
        } else if self.keeps_scope == Some(false) {
            self.current_batch = None;
        }
        // Update `all_scope` only when the run may keep one scope across batches (outfmt 5 or
        // unknown).
        if keeps_all {
            let all = self.all_scope.get_or_insert_with(Default::default);
            all.add_note(note, &unresolved, &loads, held, &given, &unknown);
        }
    }

    /// EXPERIMENT (LOSAT_X_BPQBLOCK): takes the state of the finished walk `order` of a call of the
    /// block search (`WalkIds::whole`) as it is: the loader's `m_Ids`, the blob ids and blobs that
    /// the walk loaded or may have loaded, and its places. The next block's walks and prefetch stops
    /// start from it ([`LoadsBefore`]), so that they are where the search of all queries' one walk
    /// is at that block's first batch. Nothing is worked out from the reported subjects, as
    /// [`ScopeRecord::note_with`] does it for the other programs: a reported subject whose load the
    /// scope answered loaded no blob id, which its subject alone does not tell.
    pub fn take_walk(&mut self, order: WalkIds) {
        let mut walk = order
            .walk
            .expect("LOSAT internal error: a block search's call kept no walk for the next one");
        // A call without hits of parsed Seq-ids loads nothing and does not know that
        // the run keeps its scope (`FormatThrow::Unread`): the state stays the one before it.
        if self.keeps_scope == Some(true) && !walk.keeps_scope {
            return;
        }
        // A database whose sequences have no parsed Seq-ids: no load by an id.
        if walk.ids.clock == 0 && walk.blob_ids.is_empty() && walk.maybe_blobs.is_empty() {
            return;
        }
        let note = self.notes;
        self.notes += 1;
        walk.ids.gc(true);
        // The blobs of the sequences that `m_Ids` may hold, those of the calls before too; of the
        // others, a kept scope's locks read the handles alone (`ScopeWalk::relock`).
        for (&ordinal, keys) in walk.before.loader_blobs.iter() {
            walk.blobs.entry(ordinal).or_insert_with(|| keys.clone());
        }
        walk.prune_blobs(true);
        let ScopeWalk {
            ids,
            blob_ids,
            maybe_blobs,
            scope,
            blobs,
            scope_handles,
            batch,
            loader_holds,
            ..
        } = *walk;
        self.ids = std::sync::Arc::new(ids);
        self.loader_blobs = std::sync::Arc::new(blobs);
        for id in blob_ids {
            self.blob_ids.entry(id).or_insert(note);
        }
        if self.many_blobs.is_none() && self.blob_ids.len() + maybe_blobs.len() > BLOBS_KEPT {
            self.many_blobs = Some(note);
        }
        self.walked = Some(std::sync::Arc::new(WalkedState {
            batch,
            scope,
            scope_handles,
            maybe_blobs,
            loader_holds,
        }));
    }

    /// Whether the recorded scope that a load of the query batch `batch` finds (the run's where it
    /// keeps one scope, else the batch's own from its earlier notes) resolved the handle `handle`
    /// (to a Bioseq or to none): step 1 of [`ScopeWalk`] answers its load there, before the
    /// loader. Where LOSAT does not know whether the run keeps one scope (`keeps_scope` `None`),
    /// `None` where the two lifetimes differ in it (the run's scope resolved it and the batch's own
    /// did not): the load asks the loader in one of them only (review 2 of line DBID hr-3, L-A).
    /// `None` too where the scope holds the handle only as unknown (`RecordedBatchScope::unknown`:
    /// a load whose Bioseq's build throws, where `m_Ids` may hold another sequence, gave that
    /// sequence's Bioseq or threw; line DBID hr2w2 review, F4).
    fn scope_resolved(&self, batch: usize, handle: HandleKey) -> Option<bool> {
        if let Some(walked) = &self.walked {
            let cache = walked
                .holds_scope_of(self.keeps_scope == Some(true), Some(batch))
                .then_some(&walked.scope.cache);
            if let Some(answer) = cache.and_then(|cache| cache.get(&handle)) {
                return (!matches!(answer.resolved, Resolved::Unknown(..))).then_some(true);
            }
        }
        let resolved = |scope: &RecordedBatchScope| {
            if scope.by_id.contains_key(&handle)
                || (!scope.answered.is_empty() && scope.answered.contains_key(&handle))
                || (!scope.unresolved.is_empty() && scope.unresolved.contains_key(&handle))
            {
                Some(true)
            } else {
                (scope.unknown.is_empty() || !scope.unknown.contains_key(&handle)).then_some(false)
            }
        };
        let run = || self.all_scope.as_ref().map_or(Some(false), resolved);
        let own = || {
            self.current_batch
                .as_deref()
                .filter(|current| current.batch == batch)
                .map_or(Some(false), resolved)
        };
        match self.keeps_scope {
            Some(true) => run(),
            Some(false) => own(),
            None => {
                let (run, own) = (run(), own());
                run.filter(|_| run == own)
            }
        }
    }

    /// How a load of the query batch `batch` by the handle `handle` that reaches the loader uses
    /// its `m_Ids` in the note: perhaps not at all where only one of the run's two possible scope
    /// lifetimes reaches the loader ([`ScopeRecord::scope_resolved`] `None`), else in the note's
    /// order.
    fn lifetime_use(&self, batch: usize, handle: HandleKey) -> NoteUse {
        match self.scope_resolved(batch, handle) {
            None => NoteUse::Maybe,
            Some(_) => NoteUse::Unordered,
        }
    }

    /// The uses of `m_Ids` of the note `note`'s loads `held` ([`ScopeRecord::note_with`]): each
    /// held load from the loader's `m_Ids` is a find of its requested handle and, where its blob
    /// id is new, its blob's registration of its lines. Those that the walk made one at a time
    /// (`HeldLoad::ordered`) follow its order (review 2 of line DBID hr-3, M-A), a tie of the
    /// prefetch's pass joins the note's unordered uses, and one that only one of the run's two
    /// possible scope lifetimes makes may not have happened ([`ScopeRecord::lifetime_use`]).
    fn held_uses(&mut self, note: u32, batch: usize, held: &[&HeldLoad], uses: &mut NoteUses) {
        let many = self.many_blobs.is_some();
        let mut registered: rustc_hash::FxHashSet<(u32, HandleKey)> = Default::default();
        for load in held {
            let Some((keys, _)) = &load.blob else {
                continue;
            };
            let sequence = load.sequence;
            let kind = match self.lifetime_use(batch, load.requested) {
                NoteUse::Unordered if load.ordered => NoteUse::Ordered,
                kind => kind,
            };
            uses.add(kind, load.requested, sequence);
            let id = (sequence.ordinal(), load.requested);
            // A blob that a held load before in the note loaded registers nothing again.
            let is_new = *self.blob_ids.entry(id).or_insert(note) == note && registered.insert(id);
            let maybe_loaded = self.maybe_loaded(id);
            for &handle in keys.all_handles() {
                if is_new && !maybe_loaded {
                    uses.add(kind, handle, sequence);
                } else if is_new || many {
                    uses.add(NoteUse::Maybe, handle, sequence);
                }
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-423
    /// Where `m_Ids` before this note holds the Seq-align id of `subject` for another sequence
    /// than its lookup's blob `blob` (step 3 of [`ScopeWalk::load`], which the lookup follows):
    /// `Ok(Some)` that sequence's blob by the line of a load by the id, where `m_Ids` surely
    /// holds it and LOSAT holds that sequence's keys (a holder that a batch before loaded, which
    /// the reports of the later batches write too: line DBID hr2c2, rows `db.hr2.mb.slH.*`);
    /// `Err` the handle with that sequence where LOSAT does not know whether the load gives it;
    /// `Ok(None)` where the lookup answers.
    ///
    /// `walked`: the sequence that the walk of the note's batch gave at this load
    /// ([`WalkIds`]). The walk read `m_Ids` at the load, after the batch's loads
    /// before it, whose new blobs register their lines again (`RegisterIds` overwrites); this
    /// note reads it before the batch. Where the walk gave the lookup's blob, the load gave it
    /// (line DBID hr2w: psiblast's first round of a query loads a holder's new blob by another
    /// id, whose lines register the subject's handle back to the lookup's sequence before the
    /// subject's load; its second round reads the scope that this note records).
    fn held_instead(
        &self,
        subject: &ParsedSubject,
        looked_up: DbSequence,
        walked: Option<DbSequence>,
    ) -> Result<Option<LoadedBlobRef>, (HandleKey, DbSequence)> {
        let Some(handle) = subject.id_handle() else {
            return Ok(None);
        };
        if walked == Some(looked_up) {
            return Ok(None);
        }
        let held = self.ids.held(handle);
        let (Held::Present(registrant) | Held::Maybe(registrant)) = held else {
            return Ok(None);
        };
        let sequence = registrant.sequence;
        if sequence == looked_up {
            return Ok(None);
        }
        if !registrant.sure || held != Held::Present(registrant) {
            return Err((handle, sequence));
        }
        if subject.own(sequence) {
            let line = subject.bioseq_line();
            return Ok(Some(LoadedBlobRef::Own { sequence, line }));
        }
        let keys = self.loader_blobs.get(&sequence.ordinal());
        match keys.and_then(|keys| Some((keys, keys.line_of(handle)?))) {
            Some((keys, line)) => Ok(Some(LoadedBlobRef::External {
                blob: keys.clone(),
                sequence,
                line,
            })),
            None => Err((handle, sequence)),
        }
    }

    /// Whether a failed prefetch of the walk that the record took may have loaded the blob id `id`
    /// (`WalkedState::maybe_blobs`), so that a load of it registers its lines again or not, as in
    /// [`ScopeWalk::load_blob`].
    fn maybe_loaded(&self, id: (u32, HandleKey)) -> bool {
        self.walked
            .as_ref()
            .is_some_and(|walked| walked.maybe_blobs.contains(&id))
    }

    /// Whether the blob id `id` was loaded before the note `notes`.
    fn loaded_before(&self, id: (u32, HandleKey), notes: u32) -> bool {
        self.blob_ids.get(&id).is_some_and(|&note| note < notes)
    }

    /// The sequences that `m_Ids` as `ids` holds (a walk's start, [`LoadsBefore`]) may hold for
    /// the handle of `subject`'s Seq-align id: the last registrant where the handle may still be
    /// held, and where LOSAT does not know that it registered it last, every sequence recorded in
    /// `ids.ambiguous` for that handle (O(1), never scans earlier loads).
    fn registrants_of(ids: &LoaderIds, subject: &ParsedSubject) -> Vec<DbSequence> {
        let Some(handle) = subject.id_handle() else {
            return Vec::new();
        };
        let (Held::Present(last) | Held::Maybe(last)) = ids.held(handle) else {
            return Vec::new();
        };
        if last.sure {
            return vec![last.sequence];
        }
        let mut found = ids.ambiguous.get(&handle).cloned().unwrap_or_default();
        found.push(last.sequence);
        found.sort_unstable_by_key(|sequence| sequence.ordinal());
        found.dedup();
        found
    }

    /// The sequences that `m_Ids` may hold now, by ordinal id, in order
    /// (`common::database::TaxdbRun::loaded`).
    pub fn registered_sequences(&self) -> Vec<u32> {
        let mut ordinals: Vec<u32> = self
            .ids
            .entries
            .keys()
            .filter_map(|&handle| match self.ids.held(handle) {
                Held::Present(registrant) | Held::Maybe(registrant) => {
                    Some(registrant.sequence.ordinal())
                }
                Held::Absent => None,
            })
            .collect();
        ordinals.sort_unstable();
        ordinals.dedup();
        ordinals
    }

    /// The number of notes and loads now: a walk's start ([`LoadsBefore`]).
    fn now(&self) -> (u32, u32) {
        (self.notes, self.total_loads)
    }

    /// The record as it is now, for a return to it ([`ScopeRecord::restore`]): every part but the
    /// blob ids, whose shared parts (`ids`, `loader_blobs`, `current_batch`, `walked`) are `Arc`s; the blob
    /// ids are not copied, as a note only adds blob ids, each with the note's number, and the
    /// numbers only rise (`take_walk`), so the mark's `notes` tells those of the notes after it.
    pub fn mark(&self) -> ScopeRecordMark {
        ScopeRecordMark(ScopeRecord {
            keeps_scope: self.keeps_scope,
            single_round_scope: self.single_round_scope,
            ids: self.ids.clone(),
            loader_blobs: self.loader_blobs.clone(),
            blob_ids: Default::default(),
            many_blobs: self.many_blobs,
            current_batch: self.current_batch.clone(),
            all_scope: self.all_scope.clone(),
            walked: self.walked.clone(),
            notes: self.notes,
            total_loads: self.total_loads,
        })
    }

    /// Back to the record of `mark` ([`ScopeRecord::mark`]): its parts, and the blob ids of the
    /// notes before it.
    pub fn restore(&mut self, mark: ScopeRecordMark) {
        let ScopeRecordMark(mark) = mark;
        let mut blob_ids = std::mem::take(&mut self.blob_ids);
        blob_ids.retain(|_, &mut note| note < mark.notes);
        *self = ScopeRecord { blob_ids, ..mark };
    }
}

/// A [`ScopeRecord`] as it was at a mark ([`ScopeRecord::mark`]), without its blob ids.
#[derive(Debug)]
pub struct ScopeRecordMark(ScopeRecord);

/// The run's [`ScopeRecord`], shared by the record (`common::database::TaxdbRun`) and the walks
/// that read it as it was at their start.
pub type SharedRecord = std::sync::Arc<std::sync::RwLock<ScopeRecord>>;

/// What a run loaded before the reports that [`HitLoads::of_call`] walks
/// (`common::database::TaxdbRun::loads_of`, the one producer from a record, of the run's record or
/// a stop's copy; `LoadsBefore::after_calls` without one): the record of the batches,
/// psiblast's rounds and their PSSM reads before ([`ScopeRecord`], as it was: its first `notes`
/// notes and `loads` loads), the query batch of the reports' first report (`batch`, whose scope
/// the record's last batch is where they are the same; `None`: the record's last batch), and
/// whether calls of the run before this one loaded sequences that no record here holds
/// (`unrecorded`: `api::run_batches`' calls after the first, each a query batch of its own).
#[derive(Clone, Debug, Default)]
pub struct LoadsBefore {
    record: SharedRecord,
    notes: u32,
    loads: u32,
    /// Number of loads in `ScopeRecord::all_scope` at this snapshot.
    all_loads: u32,
    batch: Option<usize>,
    unrecorded: bool,
    /// The record's `m_Ids` as it was ([`ScopeRecord::ids`]).
    ids: std::sync::Arc<LoaderIds>,
    /// The record's `loader_blobs` as it was ([`ScopeRecord::loader_blobs`]).
    loader_blobs: std::sync::Arc<rustc_hash::FxHashMap<u32, std::sync::Arc<BlobKeys>>>,
    /// Snapshot of the matching latest batch's scope (when `batch` is `None` or equals the
    /// record's latest batch), with the number of loads in that batch at snapshot time.
    batch_scope: Option<(std::sync::Arc<RecordedBatchScope>, u32)>,
    /// The number of blob ids that the record had loaded.
    blobs: usize,
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): the record's `walked` as it was ([`ScopeRecord::walked`]).
    walked: Option<std::sync::Arc<WalkedState>>,
}

impl LoadsBefore {
    /// Nothing loaded before: the reports are the run's first.
    pub fn none() -> Self {
        LoadsBefore::default()
    }

    /// The loads that `record` holds now, before reports of the query batch `batch`, after calls
    /// whose loads no record holds where `unrecorded`.
    pub fn new(record: &SharedRecord, batch: Option<usize>, unrecorded: bool) -> Self {
        let read = record.read().expect("the run's record");
        let (notes, loads) = read.now();
        let all_loads = read.all_scope.as_ref().map_or(0, |s| {
            u32::try_from(s.places.loads.len()).unwrap_or(u32::MAX)
        });
        let batch_scope = read.current_batch.as_ref().and_then(|current| {
            batch.is_none_or(|b| b == current.batch).then(|| {
                (
                    std::sync::Arc::clone(current),
                    u32::try_from(current.places.loads.len()).unwrap_or(u32::MAX),
                )
            })
        });
        LoadsBefore {
            record: record.clone(),
            notes,
            loads,
            all_loads,
            batch,
            unrecorded,
            ids: read.ids.clone(),
            loader_blobs: read.loader_blobs.clone(),
            batch_scope,
            blobs: read.blob_ids.len(),
            walked: read.walked.clone(),
        }
    }

    /// No record, after calls whose loads no record holds where `unrecorded`.
    pub fn after_calls(unrecorded: bool) -> Self {
        LoadsBefore {
            unrecorded,
            ..Self::default()
        }
    }

    /// These loads, also after calls whose loads no record holds where `unrecorded`.
    pub fn with_calls_before(self, unrecorded: bool) -> Self {
        LoadsBefore {
            unrecorded: self.unrecorded || unrecorded,
            ..self
        }
    }

    /// The query batch of the reports (`None`: not named).
    pub fn batch(&self) -> Option<usize> {
        self.batch
    }

    /// Whether calls of the run before this one loaded sequences that no record here holds.
    pub fn after_unrecorded_calls(&self) -> bool {
        self.unrecorded
    }

    /// The sequences that the loader's record held for the handle of `subject`'s Seq-align id
    /// before these reports ([`ScopeRecord::registrants_of`]).
    pub fn registrants_of(&self, subject: &ParsedSubject) -> Vec<DbSequence> {
        ScopeRecord::registrants_of(&self.ids, subject)
    }

    /// Whether the run had loaded the blob id `id` before these reports.
    fn loaded_before(&self, id: (u32, HandleKey)) -> bool {
        self.notes > 0 && self.read(|record| record.loaded_before(id, self.notes))
    }

    /// Whether `other` is the same record as these loads, as it was (no note since).
    fn same_record(&self, other: &LoadsBefore) -> bool {
        // Two records with no note (`TaxdbRun::calls_before` makes one each time) are the same.
        let empty = |loads: &LoadsBefore| (loads.notes, loads.loads) == (0, 0);
        (std::sync::Arc::ptr_eq(&self.record, &other.record) || (empty(self) && empty(other)))
            && (self.notes, self.loads, self.unrecorded)
                == (other.notes, other.loads, other.unrecorded)
    }

    /// Reads the record as it was.
    fn read<T>(&self, read: impl FnOnce(&ScopeRecord) -> T) -> T {
        read(&self.record.read().expect("the run's record"))
    }
}

/// Reference to the blob that a load of a [`ParsedSubject`] loads (step 4 of
/// [`ScopeWalk::load`]), without allocating a `BlobKeys` when the blob is the subject's own
/// `DeflineSet`.
#[derive(Clone, Debug)]
enum LoadedBlobRef {
    Own {
        sequence: DbSequence,
        line: usize,
    },
    External {
        blob: std::sync::Arc<BlobKeys>,
        sequence: DbSequence,
        line: usize,
    },
}

impl LoadedBlobRef {
    #[inline]
    fn sequence(&self) -> DbSequence {
        match self {
            LoadedBlobRef::Own { sequence, .. } | LoadedBlobRef::External { sequence, .. } => {
                *sequence
            }
        }
    }

    #[inline]
    fn line(&self) -> usize {
        match self {
            LoadedBlobRef::Own { line, .. } | LoadedBlobRef::External { line, .. } => *line,
        }
    }

    fn for_each_handle(&self, subject: &ParsedSubject, mut f: impl FnMut(HandleKey)) {
        match self {
            LoadedBlobRef::Own { .. } => {
                for handle in subject.line_handles() {
                    f(handle);
                }
            }
            LoadedBlobRef::External { blob, .. } => {
                for &handle in blob.all_handles() {
                    f(handle);
                }
            }
        }
    }

    fn add_to_places(&self, places: &mut ScopePlaces, subject: &ParsedSubject) {
        match self {
            LoadedBlobRef::Own { sequence, line } => {
                places.add_ids(*sequence, *line, &subject.set.deflines[*line].ids);
            }
            LoadedBlobRef::External { blob, line, .. } => {
                places.add_blob(blob, *line);
            }
        }
    }

    fn to_arc_blob_keys(&self, subject: &ParsedSubject) -> std::sync::Arc<BlobKeys> {
        match self {
            LoadedBlobRef::Own { sequence, .. } => subject.blob_keys_as(*sequence),
            LoadedBlobRef::External { blob, .. } => blob.clone(),
        }
    }
}

/// How a single tie item in [`ScopeWalk::bulk_ties`] registers its blob's handles.
#[derive(Clone, Copy, PartialEq, Eq)]
enum TieRegister {
    None,
    Definite,
    Maybe,
}

/// What resolving one tie item alone against an immutable `&ScopeWalk` would load.
struct AloneBlobLoad {
    sequence: DbSequence,
    line: usize,
    new_blob_id: Option<(u32, HandleKey)>,
    register: TieRegister,
    /// `None` when the blob's handles and loaded line come directly from the item's `ParsedSubject`.
    external: Option<std::sync::Arc<BlobKeys>>,
    /// `Some(handles)` only for a `relock` on a foreign sequence whose handles came from
    /// `scope_handles` (no `BlobKeys` needed, `add_to_scope` is false).
    relock_handles: Option<Box<[HandleKey]>>,
    add_to_scope: bool,
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
/// The order and answers of a call's walk of its query batch ([`HitLoads::of_noted`]), moved out
/// of the walk without copying or sorting and consumed by [`ScopeRecord::note_with`]: where
/// several sequences of the batch registered a handle, `last` holds the walk's sure registrants
/// still in `m_Ids` ([`LoaderIds::into_present_after`], retained in place, at most `LOADER_IDS`
/// entries), and `answers` holds the moved scope cache (`m_Seq_idMap`). Each map is dropped as
/// soon as `note_with` finishes reading it, before `NoteUses`, `LoaderIds`, and
/// `RecordedBatchScope` allocate.
#[derive(Debug)]
pub struct WalkIds {
    batch: Option<usize>,
    last: rustc_hash::FxHashMap<HandleKey, IdEntry>,
    answers: rustc_hash::FxHashMap<HandleKey, CachedAnswer>,
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): the walk itself, whose state the run's record takes as it is
    /// ([`ScopeRecord::take_walk`]) where the call's next one goes on with it
    /// ([`CallReads::walk_goes_on`]); the order and the answers are then empty. `None` elsewhere.
    walk: Option<Box<ScopeWalk>>,
}

impl WalkIds {
    /// Moves the order and answers out of a finished [`ScopeWalk`] without allocating or sorting,
    /// retaining only the sure present entries of `ids` in place and dropping the B-trees and
    /// `ScopePlaces`.
    fn from_walk(walk: ScopeWalk) -> Self {
        let ScopeWalk {
            ids,
            scope,
            batch,
            batch_start,
            ..
        } = walk;
        let last = ids.into_present_after(batch_start);
        let answers = scope.cache;
        WalkIds {
            batch,
            last,
            answers,
            walk: None,
        }
    }

    /// EXPERIMENT (LOSAT_X_BPQBLOCK): the finished walk `walk` as it is ([`WalkIds::walk`]).
    fn whole(walk: ScopeWalk) -> Self {
        WalkIds {
            batch: walk.batch,
            last: Default::default(),
            answers: Default::default(),
            walk: Some(Box::new(walk)),
        }
    }

    /// The sequence that `m_Ids` gives for `handle` at the next batch's lookup after the walk's
    /// loads of `batch` registered it (tests).
    #[cfg(test)]
    fn last(&self, batch: usize, handle: HandleKey) -> Option<DbSequence> {
        if self.batch != Some(batch) {
            return None;
        }
        self.last
            .get(&handle)
            .map(|entry| entry.registrant.sequence)
    }
}

/// Outcome of resolving one tie item alone against an immutable `&ScopeWalk`.
struct AloneResult {
    resolved: Option<Resolved>,
    /// `(handle, registrant, maybe)` for the item's own handle use before `load_blob`.
    requested_use: Option<(HandleKey, Registrant, bool)>,
    blob_load: Option<AloneBlobLoad>,
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1810, 2195-2230
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-939
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:229-286, 379-462
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3365 (the prefetch's bulk load)
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1999-2070
// NCBI's formatters find a subject again by its Seq-align id at each load, in four places, the
// first that answers winning (design of line DBID holdrec, `R/hr/logs/ncbi_model.md` 2.2): (1) the
// scope's cache of the ids it resolved (`m_Seq_idMap`; a lookup that threw is not kept); (2) the
// scope's index of the Bioseqs it loaded (`m_TSE_BySeqId`), by the ids of the one definition line
// each was loaded by: the id's exact handle first, then the handles that match it, weak matches
// included (`GetMatchingHandles` with `eAllowWeakMatch`), of which it takes the highest version
// of one handle tree (`x_GetSeqMatch`, `IsBetter`), and of one handle's holders the one loaded
// first (`x_IsBetter`, P3.a of that probe: not the lower OID); (3) the BLAST database data loader's
// `m_Ids`, the exact handle of every Seq-id of every definition line of each new blob it loaded
// (`RegisterIds`, which overwrites: the last registered wins, P3.b), kept for the run up to its
// 1,000 most recently used handles ([`LoaderIds`]; a blob id loaded before registers nothing
// again, [`BLOBS_KEPT`]); (4) the
// lookup (`SeqidToOid`). The scope (1, 2) is emptied after each query batch (`ResetScopeHistory`),
// but for outfmt 5, and psiblast's is the query's. A batch whose prefetch runs resolves all its
// Seq-align ids at once before its reports, in `CSeq_id_Handle`'s order (a gi's value, the digits
// of an accession that packs, then the infos' addresses), each by (1), then (3) with the
// registrations of the ids before it in that pass, then (4); the scope's index plays no part
// there (the data source's answer replaces it), and the reports then find the pass's answers in
// the cache (review 4 of line DBID pfoff-4, M1: 100 prefetch-on cases).
/// NCBI's places that answer the loads of a run's reports ([`HitLoads::of_call`]), in NCBI's order of
/// the loads: the one owner of "which sequence does a load by a Seq-align id give". It starts
/// from the run's record ([`LoadsBefore`]) and adds its own loads; each load is answered by
/// [`ScopeWalk::load`] (a report that reads one by one) or [`ScopeWalk::bulk`] (a batch's
/// prefetch). Where LOSAT does not know whether the run keeps one scope (`None`), it walks both
/// ways (`other`) and answers `ShownBy::Order` where they differ.
#[derive(Debug, Default)]
pub struct ScopeWalk {
    before: LoadsBefore,
    /// The loader's `m_Ids`: the record's as it was, then the walk's own uses.
    ids: LoaderIds,
    /// The blob ids (ordinal id, requested handle; 0 for none) that the walk loaded, and those
    /// that a failed prefetch may have loaded (`maybe_blobs`): a blob loaded before registers
    /// nothing again ([`ScopeWalk::load_blob`]).
    blob_ids: rustc_hash::FxHashSet<(u32, HandleKey)>,
    maybe_blobs: rustc_hash::FxHashSet<(u32, HandleKey)>,
    /// The walk's own places of the current scope.
    scope: ScopePlaces,
    /// Compact `BlobKeys` of sequences that `self.ids` may still hold (pruned when evicted from
    /// `self.ids`), so `held_blob` and `first_blob` can load a holder by any of its lines.
    blobs: rustc_hash::FxHashMap<u32, std::sync::Arc<BlobKeys>>,
    /// Flat handles of sequences loaded in the current scope (cleared on `enter` when
    /// `!keeps_scope`), used only if `relock` needs a foreign holder whose handles were already
    /// evicted from `self.ids`.
    scope_handles: rustc_hash::FxHashMap<u32, Box<[HandleKey]>>,
    /// The query batch of the current scope (`None`: none named yet).
    batch: Option<usize>,
    /// The loader's clock where the walk's loads of `batch` began ([`WalkIds`]).
    batch_start: u64,
    /// Whether the current scope began in the record (`before.batch`'s scope).
    in_record: bool,
    /// Whether the run keeps one scope (outfmt 5, `RunThrow::keeps_scope`).
    keeps_scope: bool,
    /// The walk that keeps one scope where this one does not, where LOSAT does not know which.
    other: Option<Box<ScopeWalk>>,
    /// The loads that NCBI's places answered before the lookup with another sequence than its
    /// ([`HeldLoad`]), in their order, until [`ScopeWalk::take_held`].
    held: Vec<HeldLoad>,
    /// The ordinal ids of the subjects for which the loader loaded another sequence's blob by the
    /// subject's Seq-align id (step 3 or 4 of [`ScopeWalk::loader`], not the scope's places):
    /// NCBI reads that Bioseq with the id as its target ([`ScopeWalk::loaded_by_loader`]).
    loader_holds: rustc_hash::FxHashSet<u32>,
}

impl ScopeWalk {
    /// A walk after the loads `before`, in a run that keeps one scope where `keeps_scope` (`None`:
    /// LOSAT does not know).
    pub fn new(before: LoadsBefore, keeps_scope: Option<bool>) -> Self {
        let other = keeps_scope
            .is_none()
            .then(|| Box::new(ScopeWalk::new(before.clone(), Some(true))));
        let batch = before.batch;
        let walked = before.walked.clone();
        let mut walk = ScopeWalk {
            batch_start: before.ids.clock,
            ids: (*before.ids).clone(),
            before,
            blob_ids: Default::default(),
            maybe_blobs: Default::default(),
            scope: ScopePlaces::default(),
            blobs: Default::default(),
            scope_handles: Default::default(),
            batch,
            in_record: true,
            keeps_scope: keeps_scope.unwrap_or(false),
            other,
            held: Vec::new(),
            loader_holds: Default::default(),
        };
        if let Some(walked) = walked {
            walk.go_on_with(&walked);
        }
        walk
    }

    /// EXPERIMENT (LOSAT_X_BPQBLOCK): goes on where the walk of the call before ended
    /// (`walked`, [`ScopeRecord::take_walk`]; the loader's ids and blobs are the record's), as one
    /// walk of both calls' reports would: with what does not end with a scope, and with its last
    /// batch's scope where this walk starts in it.
    fn go_on_with(&mut self, walked: &WalkedState) {
        self.maybe_blobs = walked.maybe_blobs.clone();
        self.loader_holds = walked.loader_holds.clone();
        if walked.holds_scope_of(self.keeps_scope, self.batch) {
            self.scope = walked.scope.clone();
            self.scope_handles = walked.scope_handles.clone();
        }
    }

    /// The loads that the walk's places answered before the lookup with another sequence than its
    /// since the last take ([`HeldLoad`]). Those of the walk that keeps one scope where this one
    /// does not (`other`, where LOSAT does not know which) are dropped: the record takes this one's.
    pub fn take_held(&mut self) -> Vec<HeldLoad> {
        if let Some(other) = &mut self.other {
            other.take_held();
        }
        std::mem::take(&mut self.held)
    }

    /// Consumes this walk into its compact order and answers ([`WalkIds`]); `None` where LOSAT
    /// does not know whether the run keeps one scope (`other`: two walks).
    #[cfg(test)]
    pub fn into_ids(self) -> Option<WalkIds> {
        self.other.is_none().then(|| WalkIds::from_walk(self))
    }

    /// Notes a load of `subject` by its handle `handle` that the places before the lookup answered
    /// with `sequence` ([`HeldLoad`]; `blob`: the new blob of a step 3 answer), where that is not
    /// what the lookup gives (`ParsedSubject::lookup_gives_other_than`); `line`: the B-line of the
    /// answer ([`HeldLoad`]); `ordered`: not a tie of the prefetch's pass
    /// ([`ScopeWalk::bulk_ties`]).
    fn note_held(
        &mut self,
        subject: &ParsedSubject,
        (handle, sequence, line): (HandleKey, DbSequence, u32),
        blob: Option<(std::sync::Arc<BlobKeys>, usize)>,
        ordered: bool,
    ) {
        if subject.lookup_gives_other_than(sequence) {
            self.held.push(HeldLoad {
                requested: handle,
                sequence,
                blob,
                line,
                ordered,
            });
        }
    }

    /// The scope of a report of the query batch `batch` (`None`: of the batch of the report
    /// before): where it is another batch, NCBI's formatter emptied the scope at the end of that
    /// one (`ResetScopeHistory`), but where the run keeps one scope. Returns whether it emptied
    /// this walk's scope: the record's scopes ([`HitLoads::scope_of`]) are this walk's, not those
    /// of the walk that keeps one scope where LOSAT does not know which (`other`).
    pub fn enter(&mut self, batch: Option<usize>) -> bool {
        if let Some(other) = &mut self.other {
            other.enter(batch);
        }
        let Some(batch) = batch else {
            return false;
        };
        if self.batch != Some(batch) {
            self.batch_start = self.ids.clock;
        }
        let reset = self.batch.is_some_and(|current| current != batch) && !self.keeps_scope;
        if reset {
            self.reset_scope();
        }
        self.batch = Some(batch);
        reset
    }

    /// Empties the walk's places of the current scope (NCBI's `ResetScopeHistory`): the loader's
    /// registrations and its blobs stay.
    fn reset_scope(&mut self) {
        self.scope = ScopePlaces::default();
        self.scope_handles.clear();
        self.in_record = false;
        self.prune_blobs(false);
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// The walk of a later call that makes the held report that this call hands on
    /// ([`HitLoads::hand_held_on`]), as it starts: a copy of this one at the call's end, in a
    /// scope of its own where NCBI's loop drops the call's batch from the scope before the report
    /// is made (`dropped`, [`CallReads::dropped`]: the first later result that does not join the
    /// report, or the epilog, makes it), but where the run keeps one scope; the loader's
    /// registrations stay. The copy of the walk that keeps one scope (`other`) is made the same
    /// way.
    fn made_later(&self, dropped: bool) -> ScopeWalk {
        let reset = dropped && !self.keeps_scope;
        let mut made = ScopeWalk {
            before: self.before.clone(),
            ids: self.ids.clone(),
            blob_ids: self.blob_ids.clone(),
            maybe_blobs: self.maybe_blobs.clone(),
            scope: if reset {
                ScopePlaces::default()
            } else {
                self.scope.clone()
            },
            blobs: self.blobs.clone(),
            scope_handles: if reset {
                Default::default()
            } else {
                self.scope_handles.clone()
            },
            batch: self.batch,
            batch_start: self.batch_start,
            in_record: self.in_record,
            keeps_scope: self.keeps_scope,
            other: self
                .other
                .as_ref()
                .map(|other| Box::new(other.made_later(dropped))),
            held: Vec::new(),
            loader_holds: self.loader_holds.clone(),
        };
        if dropped {
            made.batch_start = made.ids.clock;
            made.batch = Some(EPILOG_SCOPE);
            if reset {
                made.reset_scope();
            }
        }
        made
    }

    /// Whether a load of the subject `ordinal` gave another sequence's blob that the loader loaded
    /// by the subject's Seq-align id, in this walk or the one that keeps one scope.
    fn loaded_by_loader(&self, ordinal: u32) -> bool {
        self.loader_holds.contains(&ordinal)
            || self
                .other
                .as_ref()
                .is_some_and(|other| other.loaded_by_loader(ordinal))
    }

    /// Drops cached `BlobKeys` for sequences no longer held by `self.ids`. When `save_handles` is
    /// true (still inside a live scope), preserves their handle lists in `scope_handles` so
    /// [`Self::relock`] stays exact for sequences still in the scope.
    fn prune_blobs(&mut self, save_handles: bool) {
        let ids = &self.ids;
        let scope_handles = &mut self.scope_handles;
        self.blobs.retain(|&ord, keys| {
            if ids.has_sequence(ord) {
                return true;
            }
            if save_handles {
                scope_handles
                    .entry(ord)
                    .or_insert_with(|| keys.all_handles().to_vec().into_boxed_slice());
            }
            false
        });
    }

    /// Step 1: the cache of the current scope.
    fn cached(&self, handle: HandleKey) -> Option<Resolved> {
        if let Some(entry) = self.scope.cache.get(&handle) {
            return Some(entry.resolved);
        }
        if self.keeps_scope {
            if self.before.all_loads == 0 && self.before.notes == 0 {
                return None;
            }
            let notes = self.before.notes;
            let all_loads = self.before.all_loads;
            return self.before.read(|record| {
                record
                    .all_scope
                    .as_ref()
                    .and_then(|scope| scope.cached(handle, notes, all_loads))
            });
        }
        if !self.in_record {
            return None;
        }
        let (batch_scope, loads) = self.before.batch_scope.as_ref()?;
        if self.batch.is_some_and(|b| b != batch_scope.batch) {
            return None;
        }
        batch_scope.cached(handle, self.before.notes, *loads)
    }

    /// Whether the run has loaded more than [`BLOBS_KEPT`] blob ids, so that NCBI may have dropped
    /// one and loads it again where a read reaches it.
    fn many_blobs(&self) -> bool {
        self.before.blobs + self.blob_ids.len() + self.maybe_blobs.len() > BLOBS_KEPT
    }

    /// Whether the run loaded the blob id `id` before (the record's, or the walk's).
    fn loaded_before(&self, id: (u32, HandleKey)) -> bool {
        self.blob_ids.contains(&id) || self.before.loaded_before(id)
    }

    /// Step 3 as a place, without a load: the registrant of `handle` where `m_Ids` may hold it,
    /// `Unknown` where LOSAT does not know that it registered it last.
    fn registered_place(&self, handle: HandleKey) -> Option<Resolved> {
        match self.ids.held(handle) {
            Held::Present(registrant) | Held::Maybe(registrant) => {
                Some(self.place(registrant, handle))
            }
            Held::Absent => None,
        }
    }

    /// The place that `m_Ids`' registrant `registrant` gives for `handle`: its blob by that
    /// handle, whose Bioseq's line is that of the load by it ([`BlobKeys::line_of`],
    /// `CSeqDBVol::GetBioseq`'s target; [`NO_LINE`] where LOSAT does not hold its keys).
    fn place(&self, registrant: Registrant, handle: HandleKey) -> Resolved {
        match registrant.sure {
            true => Resolved::Blob(
                registrant.sequence,
                ShownBy::Holder,
                self.registered_line(registrant.sequence, handle),
            ),
            false => Resolved::Unknown(Some(registrant.sequence), ShownBy::Order, None),
        }
    }

    /// The line of the Bioseq that a load of `sequence` by `handle` makes ([`BlobKeys::line_of`]),
    /// where LOSAT holds its keys.
    fn registered_line(&self, sequence: DbSequence, handle: HandleKey) -> u32 {
        self.blob_of(sequence)
            .and_then(|keys| keys.line_of(handle))
            .map_or(NO_LINE, line_number)
    }

    /// Step 2: the scope's index, for the Seq-align id of `keys`: the exact handle first, then
    /// the best of the ids that it takes for it or matches weakly ([`IdMatch::best`]); of one id,
    /// the sequence loaded first (the record's before the walk's; among the record's, which LOSAT
    /// holds as sets, one where they are the same sequence, else `Unknown`), and whether a matching
    /// load is definite (not only from a failed prefetch, where a miss can fall through to a weak
    /// match or the loader).
    fn scope_match(&self, keys: &IdKeys) -> Option<(Resolved, bool)> {
        let exact = self.scope_match_pass(keys, true);
        if let Some((resolved, true)) = exact {
            return Some((resolved, true));
        }
        let weak = self.scope_match_pass(keys, false);
        match (exact, weak) {
            (None, weak) => weak,
            (Some(exact), None) => Some(exact),
            (
                Some((Resolved::Blob(a, by, line), false)),
                Some((Resolved::Blob(b, _, other_line), definite)),
            ) if a == b => Some((
                Resolved::Blob(a, by, one_line([line, other_line].into_iter())),
                definite,
            )),
            (Some((exact, false)), Some((weak, _))) => {
                let holder = match weak {
                    Resolved::Blob(sequence, ..) => Some(sequence),
                    Resolved::Unknown(holder, ..) => holder,
                    Resolved::Throws | Resolved::Nothing => None,
                };
                let holder = holder.or(match exact {
                    Resolved::Blob(sequence, ..) => Some(sequence),
                    Resolved::Unknown(holder, ..) => holder,
                    Resolved::Throws | Resolved::Nothing => None,
                });
                // Which of the two NCBI's scope gives depends on what the failed prefetch loaded.
                Some((Resolved::Unknown(holder, ShownBy::Order, None), true))
            }
            (Some((_, true)), _) => unreachable!("definite exact match returned above"),
        }
    }

    /// One pass of [`ScopeWalk::scope_match`] (`exact` or weak/taken), returning whether a
    /// matching load is definite.
    fn scope_match_pass(&self, keys: &IdKeys, exact: bool) -> Option<(Resolved, bool)> {
        let of_scope = |scope: &RecordedBatchScope, loads: u32| match loads {
            0 => Vec::new(),
            _ => scope.places.matches(keys, exact, Some(loads)),
        };
        let mut ids = if self.keeps_scope {
            let loads = self.before.all_loads;
            (loads > 0)
                .then(|| {
                    self.before
                        .read(|record| Some(of_scope(record.all_scope.as_ref()?, loads)))
                })
                .flatten()
        } else if self.in_record {
            (self.before.batch_scope.as_ref())
                .filter(|(scope, _)| self.batch.is_none_or(|b| b == scope.batch))
                .map(|(scope, loads)| of_scope(scope, *loads))
        } else {
            None
        }
        .unwrap_or_default();
        // The record's loads of an id come before the walk's.
        let recorded = ids.len();
        for id in self.scope.matches(keys, exact, None) {
            let before = |other: &IdMatch| id.handle.is_some() && other.handle == id.handle;
            if !ids[..recorded].iter().any(before) {
                ids.push(id);
            }
        }
        IdMatch::best(&ids, keys)
    }

    /// Loads `subject`'s own blob (as `sequence`) by `line` and `requested`: registers its handles
    /// directly from `subject.set.deflines` without allocating a `BlobKeys` unless `self.ids`
    /// retains `sequence`.
    fn load_subject_blob(
        &mut self,
        subject: &ParsedSubject,
        sequence: DbSequence,
        line: usize,
        requested: Option<HandleKey>,
    ) {
        let ord = sequence.ordinal();
        let id = (ord, requested.unwrap_or(0));
        if self.loaded_before(id) {
            if self.many_blobs() {
                for handle in subject.line_handles() {
                    self.ids.maybe_use(handle, Registrant::of(sequence));
                }
            }
        } else if self.maybe_blobs.remove(&id) {
            for handle in subject.line_handles() {
                self.ids.maybe_use(handle, Registrant::of(sequence));
            }
            self.blob_ids.insert(id);
        } else {
            self.ids.register(subject.line_handles(), sequence);
            self.blob_ids.insert(id);
        }
        self.scope
            .add_ids(sequence, line, &subject.set.deflines[line].ids);
        if self.ids.has_sequence(ord) {
            self.blobs
                .entry(ord)
                .or_insert_with(|| subject.blob_keys_as(sequence));
        } else if !self.blobs.contains_key(&ord) {
            self.scope_handles.entry(ord).or_insert_with(|| {
                let handles: Vec<HandleKey> = subject.line_handles().collect();
                handles.into_boxed_slice()
            });
        }
        if self.blobs.len() > self.ids.seq_counts.len() * 2 + 64 {
            self.prune_blobs(true);
        }
    }

    /// The blob of `keys` loaded by the requested handle `requested` (its blob id): where it is
    /// new, `RegisterIds` (every handle of every line, overwriting); where the run loaded it
    /// before, nothing, unless NCBI may have dropped it (more than [`BLOBS_KEPT`] blob ids) or a
    /// failed prefetch may have loaded it, where its lines may register again
    /// ([`LoaderIds::maybe_use`]); then its Bioseq enters the scope by its line `line`.
    fn load_blob(
        &mut self,
        keys: &std::sync::Arc<BlobKeys>,
        line: usize,
        requested: Option<HandleKey>,
    ) {
        let Some(sequence) = keys.sequence else {
            return;
        };
        let ord = sequence.ordinal();
        let id = (ord, requested.unwrap_or(0));
        if self.loaded_before(id) {
            if self.many_blobs() {
                self.maybe_register(keys);
            }
        } else if self.maybe_blobs.remove(&id) {
            self.maybe_register(keys);
            self.blob_ids.insert(id);
        } else {
            self.ids
                .register(keys.all_handles().iter().copied(), sequence);
            self.blob_ids.insert(id);
        }
        self.scope.add_blob(keys, line);
        if self.ids.has_sequence(ord) {
            self.blobs.entry(ord).or_insert_with(|| keys.clone());
        } else {
            self.scope_handles
                .entry(ord)
                .or_insert_with(|| keys.all_handles().to_vec().into_boxed_slice());
        }
        if self.blobs.len() > self.ids.seq_counts.len() * 2 + 64 {
            self.prune_blobs(true);
        }
    }

    /// A `RegisterIds` of the blob of `keys` that may run (a blob that NCBI may have dropped and
    /// loads again, or that a failed prefetch may have loaded).
    fn maybe_register(&mut self, keys: &BlobKeys) {
        let Some(sequence) = keys.sequence else {
            return;
        };
        for &handle in keys.all_handles() {
            self.ids.maybe_use(handle, Registrant::of(sequence));
        }
    }

    /// Where NCBI may have dropped the blob of `sequence` (more than [`BLOBS_KEPT`] blob ids in
    /// the run), a read that the scope answers with it may load it again, which registers its
    /// lines ([`LoaderIds::maybe_use`]). Where it is `subject`'s own record
    /// ([`ParsedSubject::own`]), reads `subject` directly with zero lookup or allocation; another
    /// sequence's by its keys ([`ScopeWalk::holder_keys`]).
    fn relock(&mut self, subject: &ParsedSubject, resolved: Option<Resolved>) {
        let Some(Resolved::Blob(sequence, ..) | Resolved::Unknown(Some(sequence), ..)) = resolved
        else {
            return;
        };
        if !self.many_blobs() {
            return;
        }
        if subject.own(sequence) {
            for handle in subject.line_handles() {
                self.ids.maybe_use(handle, Registrant::of(sequence));
            }
            return;
        }
        if let Some(keys) = self.holder_keys(subject, sequence) {
            self.maybe_register(&keys);
        } else if let Some(handles) = self.scope_handles.get(&sequence.ordinal()).cloned() {
            for &handle in &handles {
                self.ids.maybe_use(handle, Registrant::of(sequence));
            }
        }
    }

    /// Steps 3 and 4 of a load of `subject` (also the prefetch's, which skips step 2): the
    /// sequence that the loader registered for the handle last (where that is another one, its
    /// new blob registers its lines again), else in a call after the first a holder that the calls
    /// before may have registered ([`ScopeHolders::loader`]), else the lookup
    /// ([`ScopeResolution`]): its blob, which registers its lines, a failure (`Throws`), or
    /// nothing (no blob: the lookup gives none). A blob of the subject's own record
    /// ([`ParsedSubject::own`]) enters the scope by the line of the Seq-align id
    /// ([`ParsedSubject::bioseq_line`]); another sequence's, also the holder that the lookup
    /// gives, by the line of a load by the handle ([`ScopeWalk::held_blob`]). Where `x_GetOid` does
    /// not keep the sequence that the lookup gives (`kept` false, [`ScopeWalk::report_load`]), the
    /// lookup serves nothing: no blob, no handle added.
    fn loader(
        &mut self,
        subject: &ParsedSubject,
        handle: Option<HandleKey>,
        kept: bool,
    ) -> Option<Resolved> {
        if let Some(handle) = handle {
            let registrant = match self.ids.held(handle) {
                Held::Present(registrant) => Some(registrant),
                // Where LOSAT does not know whether `m_Ids` still holds the handle, the lookup
                // that would answer instead gives the same sequence, or LOSAT does not know.
                Held::Maybe(registrant)
                    if registrant.sure && self.looked_up(subject) == Some(registrant.sequence) =>
                {
                    Some(registrant)
                }
                Held::Maybe(registrant) => {
                    self.ids.maybe_use(handle, registrant);
                    return Some(match subject.own(registrant.sequence) {
                        true => Resolved::Unknown(Some(registrant.sequence), ShownBy::Order, None),
                        false => self.place(registrant, handle).unsure(),
                    });
                }
                Held::Absent => None,
            };
            if let Some(registrant) = registrant {
                // The find marks the handle used.
                self.ids.use_now(handle, registrant);
                if !registrant.sure {
                    return Some(self.ids.unsure(handle, registrant, subject));
                }
                if subject.own(registrant.sequence) && subject.bioseq_load_throws() {
                    // Added by a load before whose Bioseq's build threw: it throws again.
                    return Some(Resolved::Throws);
                }
                if subject.own(registrant.sequence) {
                    // The subject's own blob, loaded before in the run: its Bioseq enters this
                    // scope by the line of the Seq-align id, where a later load finds it (review 4
                    // of line DBID pfoff-4, `pq.zr1.V.U1.b1.0`: a description's load, then a
                    // failing lookup's alignment that this Bioseq holds weakly); it registers its
                    // lines only where its blob id is new (`load_subject_blob`).
                    let line = subject.bioseq_line();
                    self.load_subject_blob(subject, registrant.sequence, line, Some(handle));
                    if subject.lookup_gives_other_than(registrant.sequence) {
                        let keys = subject.blob_keys_as(registrant.sequence);
                        let held = (handle, registrant.sequence, line_number(line));
                        self.note_held(subject, held, Some((keys, line)), true);
                    }
                    return Some(Resolved::Blob(
                        registrant.sequence,
                        ShownBy::Holder,
                        line_number(line),
                    ));
                }
                self.loader_holds
                    .extend(subject.sequence.map(DbSequence::ordinal));
                let blob = self.held_blob(subject, registrant.sequence, handle);
                let line = blob
                    .as_ref()
                    .map_or(NO_LINE, |&(_, line)| line_number(line));
                self.note_held(subject, (handle, registrant.sequence, line), blob, true);
                return Some(Resolved::Blob(registrant.sequence, ShownBy::Holder, line));
            }
        }
        if self.before.unrecorded {
            if let Some(holder) = subject.resolution.unrecorded.loader.first() {
                return Some(Resolved::Unknown(holder, ShownBy::Calls, None));
            }
        }
        // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393-417
        // `x_GetOid` gives -1 before any build and adds nothing to `m_Ids`.
        if !kept {
            return None;
        }
        if subject.load_throws_by_id() {
            // A lookup that gives the record whose Bioseq's build throws adds the handle first.
            if let Some((handle, sequence)) = handle.zip(subject.throwing_blob()) {
                self.ids.use_now(handle, Registrant::of(sequence));
            }
            return Some(Resolved::Throws);
        }
        let blob = subject.loaded_blob_ref()?;
        let (sequence, line) = (blob.sequence(), line_number(blob.line()));
        // The lookup adds the handle with the sequence it gives.
        if let Some(handle) = handle {
            self.ids.use_now(handle, Registrant::of(sequence));
        }
        match blob {
            LoadedBlobRef::Own { sequence, line } => {
                self.load_subject_blob(subject, sequence, line, handle);
            }
            LoadedBlobRef::External { blob, line, .. } => {
                self.loader_holds
                    .extend(subject.sequence.map(DbSequence::ordinal));
                self.load_blob(&blob, line, handle);
            }
        }
        Some(Resolved::Blob(sequence, ShownBy::Holder, line))
    }

    /// The sequence whose blob the lookup of `subject`'s Seq-align id gives ([`ScopeResolution`]),
    /// where LOSAT knows it: `None` for none, a lookup that throws, and a call after the first
    /// whose calls before may hold another ([`ScopeHolders::loader`]).
    fn looked_up(&self, subject: &ParsedSubject) -> Option<DbSequence> {
        if self.before.unrecorded && subject.resolution.unrecorded.loader.first().is_some() {
            return None;
        }
        if subject.load_throws_by_id() {
            // The record whose Bioseq's build throws, where the lookup gives it.
            return subject.throwing_blob();
        }
        subject.loaded_blob_ref().map(|blob| blob.sequence())
    }

    /// Where step 3 gave another sequence than `subject`'s own record, `holder`, for the handle
    /// `handle`: its new blob (by that handle) registers its lines again and puts its Bioseq into
    /// the scope by the line of that load ([`ScopeWalk::holder_blob`]), where LOSAT holds its
    /// keys (the lookup's, the walk's or the record's). The blob's keys and that line, where it
    /// loaded it.
    fn held_blob(
        &mut self,
        subject: &ParsedSubject,
        holder: DbSequence,
        handle: HandleKey,
    ) -> Option<(std::sync::Arc<BlobKeys>, usize)> {
        let (keys, line) = self.holder_blob(subject, holder, handle)?;
        self.load_blob(&keys, line, Some(handle));
        Some((keys, line))
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2961
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1489, 1629-1646, 2152-2175
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    /// What a read of `subject`'s length by its Seq-align id alone gives (`slen` on a row that
    /// loads nothing else of the subject, `sequence::GetLength`), as [`ScopeWalk::load`] gives
    /// its answer, where LOSAT knows it. NCBI's scope looks the id up in its cache, then asks its
    /// data source, which looks among the sequences that the caller locks (`x_GetSeqMatch` with an
    /// empty lock set: none, whatever the run loaded before), then asks the loader, whose
    /// `SeqidToOid` gives the length of the lookup's first sequence, not of the one that `m_Ids`
    /// holds, and loads no blob (survey hr2cs of line DBID, class C: `mb.snH.AP.6l` writes the
    /// subject's own 480 where a load would give the holder's 200; line DBID item pdbblank:
    /// `pdb|1ABC|` is as long as `pdb|1ABC|A` in a batch without the prefetch, also after a batch
    /// that loaded the sequence of `pdb|1ABC|` by that id). So the answer is the lookup's sequence
    /// where the current scope resolved no such id ([`ScopeWalk::may_be_in_scope`]). `None` where
    /// it may have (a row of the batch that loads the subject, a failed prefetch), and where the
    /// lookup throws or gives no blob: the caller loads the subject as before. Where LOSAT does
    /// not know the lifetime of the run's scope (`other`), neither walk's scope may hold the id.
    fn light(&self, subject: &ParsedSubject) -> Option<HitLoad> {
        if self.may_be_in_scope(subject)
            || subject.lookup_throws().is_some()
            || subject.load_throws_by_id()
        {
            return None;
        }
        let blob = subject.loaded_blob_ref()?;
        let resolved = Resolved::Blob(blob.sequence(), ShownBy::Holder, line_number(blob.line()));
        Some(Self::answer(subject, Some(resolved)))
    }

    /// Whether the current scope may give a Bioseq for the Seq-align id of `subject` before NCBI's
    /// loader is asked ([`ScopeWalk::light`]): its cache holds the id, a sequence that it loaded
    /// holds or matches it (whose other ids the scope may have resolved with it), or it is the
    /// one scope of the run and LOSAT has no record of the calls before. The scope of the walk
    /// that keeps one scope where LOSAT does not know which (`other`) counts too.
    fn may_be_in_scope(&self, subject: &ParsedSubject) -> bool {
        (self.keeps_scope && self.before.unrecorded)
            || subject
                .id_handle()
                .is_some_and(|handle| self.cached(handle).is_some())
            || self.scope_match(&subject.id_keys()).is_some()
            || self
                .other
                .as_ref()
                .is_some_and(|other| other.may_be_in_scope(subject))
    }

    /// Resolves the Seq-align id of `subject` at a load by a report that reads it (steps 1 to 4,
    /// [`ScopeWalk`]), records what the load holds, and gives the answer as the reports take it:
    /// `HitLoad::Loaded` where it is the subject or a copy of its record that the lookup gives
    /// (or no blob, where the lookup's answer refuses it), `HitLoad::Throws` where the lookup
    /// throws, `HitLoad::Shown` where it is another sequence.
    pub fn load(&mut self, subject: &ParsedSubject) -> HitLoad {
        self.load_place(subject, true).0
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:579-597
    /// The lookup of a held report's query `query`, before the report's `Hit`s: a dropped query's
    /// Seq-id is resolved as a subject's ([`ScopeWalk::load`]), and an id that no place gives is
    /// kept unresolved in the scope's cache. Returns whether the places give another sequence than
    /// the lookup of the id.
    fn load_query(&mut self, query: &HeldQuery) -> bool {
        let keys = match query {
            HeldQuery::InScope | HeldQuery::ServedElsewhere | HeldQuery::Throws => return false,
            HeldQuery::Served(sequence) => {
                return matches!(self.load(sequence), HitLoad::Shown(_));
            }
            HeldQuery::Unserved(keys) => keys,
        };
        let held = keys
            .handle
            .and_then(|handle| self.cached(handle))
            .or_else(|| self.scope_match(keys).map(|(resolved, _)| resolved));
        if let (Some(handle), None) = (keys.handle, held) {
            self.scope
                .cache
                .insert(handle, CachedAnswer::new(Resolved::Nothing));
        }
        let other = (self.other.as_mut()).is_some_and(|other| other.load_query(query));
        other || held.is_some_and(|held| held != Resolved::Nothing)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-842
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393-417
    /// [`ScopeWalk::load`] of a report's load of `subject`; `kept`: whether `x_GetOid` keeps its
    /// sequence for its Seq-align id (one of its ids compares equal to the id's, or the loader's
    /// map of ids gives it: `tabular::database_sequence_of`). Where it keeps it, the answer of
    /// [`ScopeWalk::load`]. Where it does not, the places before the lookup (the cache, the scope's
    /// index, the loader's `m_Ids`) answer as for a load, so that a Bioseq that the scope already
    /// holds is found first (line RG-KB item 12i-d2, review 3, R3-1); where none gives a blob, the
    /// loader serves nothing for the id and NCBI's scope asks its next loader, GenBank's, which
    /// asks NCBI's servers, or for an id that it does not process (a local id, `gnl|SRA|...`:
    /// `tabular::asks_no_server`) gives none (`None` either way, refused by the caller). Only the
    /// load of a hit that the report reads asks this; the prefetch, which loads every hit, read
    /// or not, asks `tabular::kept_or_refused`, and without the prefetch a hit that NCBI's report
    /// never reads makes no load (`tabular::Subjects::index_unread`).
    ///
    /// The second answer is the Bioseq that the scope held for the id, by the sequence and the line
    /// of its load ([`NO_LINE`] where LOSAT does not know it): the cache or the scope's index gave
    /// it, so this load made none (no blob entered the scope). `None` where the loader answered: a
    /// Bioseq of its own, whose blob id is the sequence and the handle asked
    /// (bdbloader.cpp:440-449), also where a Bioseq of the same line is loaded. A held Bioseq of
    /// another sequence comes only where NCBI's places reach it (`ShownBy::Holder`,
    /// `ShownBy::Weak`). Of a walk of one scope lifetime (blast_formatter's).
    pub fn report_load(
        &mut self,
        subject: &ParsedSubject,
        kept: bool,
    ) -> (Option<HitLoad>, Option<(DbSequence, u32)>) {
        debug_assert!(self.other.is_none());
        let loads = self.scope.loads.len();
        let resolved = self.resolve(subject, true, kept);
        let answer = Self::answer(subject, resolved);
        let Some(Resolved::Blob(sequence, by, line)) = resolved else {
            let none = !kept && matches!(answer, HitLoad::Loaded | HitLoad::Placed);
            return ((!none).then_some(answer), None);
        };
        let reached = matches!(by, ShownBy::Holder | ShownBy::Weak)
            || matches!(answer, HitLoad::Loaded | HitLoad::Placed);
        let held = reached && self.scope.loads.len() == loads;
        (Some(answer), held.then_some((sequence, line)))
    }

    /// [`ScopeWalk::load`] and the Bioseq that it gives: its sequence (the subject's own, a copy's
    /// or another sequence's) and the line by which it was loaded ([`NO_LINE`] where LOSAT does
    /// not know it); `None` where it gives none, or where two walks give two sequences. `kept`:
    /// whether `x_GetOid` keeps the sequence that the lookup gives ([`ScopeWalk::report_load`]).
    fn load_place(
        &mut self,
        subject: &ParsedSubject,
        kept: bool,
    ) -> (HitLoad, Option<(DbSequence, u32)>) {
        let resolved = self.resolve(subject, true, kept);
        let place = match resolved {
            Some(Resolved::Blob(sequence, _, line)) => Some((sequence, line)),
            _ => None,
        };
        let answer = Self::answer(subject, resolved);
        match &mut self.other {
            Some(other) => {
                let (other, other_place) = other.load_place(subject, kept);
                let place = match (place, other_place) {
                    (Some(one), Some(other)) if one == other => Some(one),
                    (Some((one, _)), Some((other, _))) if one == other => Some((one, NO_LINE)),
                    _ => None,
                };
                (Self::either(answer, other), place)
            }
            None => (answer, place),
        }
    }

    /// [`ScopeWalk::load`] of a read that takes the letters of the sequence it gives (psiblast's
    /// PSSM, [`HitLoads::read_after`]): also where that is the subject's own record and the
    /// lookup gives none of it (another record, none or a failure,
    /// `ParsedSubject::lookup_gives_other_than`), which a place before the lookup gave
    /// (`HitLoad::Placed` of a report's load, here `HitLoad::Shown` of the subject's own sequence,
    /// review 1 of line DBID hr-3, M3). The holder that the subject's own lookup gives
    /// ([`ParsedSubject::lookup_gives_holder`]), whose record the reports write, is the lookup's
    /// answer for a read (`HitLoad::Loaded`): the read takes the letters that the lookup gives
    /// (`common::database::scope_bioseq`) and loads what the lookup loads.
    pub fn read(&mut self, subject: &ParsedSubject) -> HitLoad {
        let resolved = self.resolve(subject, true, true);
        let answer = match (Self::answer(subject, resolved), resolved) {
            (HitLoad::Placed, Some(Resolved::Blob(sequence, by, line))) => {
                HitLoad::Shown(ShownInstead::new(Some(sequence), by, line))
            }
            (HitLoad::Shown(_), Some(Resolved::Blob(sequence, ..)))
                if !subject.lookup_gives_other_than(sequence) =>
            {
                HitLoad::Loaded
            }
            (answer, _) => answer,
        };
        match &mut self.other {
            Some(other) => Self::either(answer, other.read(subject)),
            None => answer,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
    /// The description table's second lookup of a described subject whose load gave its own
    /// record (outfmt 0 to 4: the title of the Bioseq of its display id,
    /// [`ParsedSubject::display_keys`]), after its load: the cache, then the scope's index (the
    /// Bioseq loaded first whose line holds it: the subject's own holds it, so the index answers
    /// at the latest there), then the loader's `m_Ids`; kept in the cache. `Some` where that is
    /// another sequence (`ShownBy::Display`; probe `R/hr/bin/hr1open.py` D.ab: one batch whose
    /// prefetch is off finds the first record's title for the second, the prefetch the first
    /// loaded by the bulk order for both).
    pub fn display(&mut self, subject: &ParsedSubject) -> Option<ShownInstead> {
        let one = self.display_one(subject);
        let Some(other) = &mut self.other else {
            return one;
        };
        let other = other.display_one(subject);
        if one == other {
            return one;
        }
        Some(ShownInstead::unlined(
            one.or(other).and_then(ShownInstead::holder),
            ShownBy::Display,
        ))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
    /// The description table's second lookup (outfmt 0 to 4) of a described subject whose load gave
    /// the Bioseq of another sequence, `holder`, by its line `line` (`ShownInstead::written`):
    /// `display` is the keys of that Bioseq's display id ([`display_keys_of`] of the holder's
    /// lines and the subject's Seq-align id: the best id of the first of the holder's lines that
    /// holds that Seq-align id, else of its last line), `None` where that id's handle is the
    /// Seq-align id's: the lookup finds the same Bioseq (`Some(line)`). Else the places answer as
    /// for [`ScopeWalk::display`], and the title written is that of the line by which the holder's
    /// Bioseq that they give was loaded (`Some`), or LOSAT does not know it (`None`: another
    /// sequence, an unknown order or line, or no place, where NCBI's lookup would load a blob).
    pub fn display_held(
        &mut self,
        display: Option<&IdKeys>,
        holder: DbSequence,
        line: u32,
    ) -> Option<u32> {
        let Some(keys) = display else {
            return Some(line);
        };
        let one = self.display_held_one(keys, holder);
        let Some(other) = &mut self.other else {
            return one;
        };
        let other = other.display_held_one(keys, holder);
        one.filter(|_| one == other)
    }

    /// The second lookup by the display id's keys `keys`: the cache, then the scope's index, then
    /// the loader's `m_Ids`, kept in the cache; and whether a Bioseq of the scope answered (not
    /// `m_Ids`, by whose answer NCBI loads a blob).
    fn display_place(&mut self, keys: &IdKeys) -> Option<(Resolved, bool)> {
        let handle = keys.handle?;
        let held = self
            .cached(handle)
            .or_else(|| self.scope_match(keys).map(|(resolved, _)| resolved));
        let found = match held {
            Some(resolved) => (resolved, true),
            None => (self.registered_place(handle)?, false),
        };
        self.scope.cache.insert(handle, CachedAnswer::new(found.0));
        Some(found)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:440-449
    /// The description table's second lookup, by the display id of the keys `keys`, in a walk of
    /// one scope lifetime (blast_formatter's), whichever sequence it gives; also the lookup of a
    /// Seq-align id that the database does not have. A lookup that the
    /// loader answers loads a blob of the display id's handle, whose Bioseq the later lookups of
    /// the scope find.
    pub fn report_display(&mut self, keys: &IdKeys) -> DisplayFound {
        debug_assert!(self.other.is_none());
        let Some((resolved, held)) = self.display_place(keys) else {
            return DisplayFound::Nowhere;
        };
        let Resolved::Blob(sequence, ShownBy::Holder | ShownBy::Weak, line) = resolved else {
            return DisplayFound::Unknown;
        };
        if line == NO_LINE || line == NO_BIOSEQ {
            return DisplayFound::Unknown;
        }
        if !held {
            let Some(blob) = self.blob_of(sequence) else {
                return DisplayFound::Unknown;
            };
            self.load_blob(&blob, line as usize, keys.handle);
        }
        DisplayFound::Bioseq {
            sequence,
            line: line as usize,
            loaded: !held,
        }
    }

    /// [`ScopeWalk::display_held`] of this walk alone, by the display id's keys `keys`.
    fn display_held_one(&mut self, keys: &IdKeys, holder: DbSequence) -> Option<u32> {
        match self.display_place(keys)?.0 {
            Resolved::Blob(sequence, ShownBy::Holder | ShownBy::Weak, line)
                if sequence == holder && line != NO_LINE && line != NO_BIOSEQ =>
            {
                Some(line)
            }
            _ => None,
        }
    }

    /// [`ScopeWalk::display`] of this walk alone.
    fn display_one(&mut self, subject: &ParsedSubject) -> Option<ShownInstead> {
        let (resolved, _) = self.display_place(&subject.display_keys()?)?;
        match Self::answer(subject, Some(resolved)) {
            // The subject's own Bioseq: its own title, as where the load gave it.
            HitLoad::Shown(shown)
                if shown.holder().is_some() && shown.holder() == subject.sequence =>
            {
                None
            }
            HitLoad::Shown(shown) => Some(shown.given_by(ShownBy::Display)),
            _ => None,
        }
    }

    /// Whether the answers `one` and `other` give the same sequence the same way, whatever the
    /// line of a holder's Bioseq ([`ScopeWalk::bulk_ties`]).
    fn same_sequence(one: HitLoad, other: HitLoad) -> bool {
        match (one, other) {
            (HitLoad::Shown(one), HitLoad::Shown(other)) => {
                (one.holder(), one.by()) == (other.holder(), other.by())
            }
            (one, other) => one == other,
        }
    }

    /// The answer of two walks that differ in whether the run keeps one scope.
    fn either(one: HitLoad, other: HitLoad) -> HitLoad {
        if one == other {
            return one;
        }
        let shown = |part: fn(ShownInstead) -> Option<DbSequence>| {
            [one, other].into_iter().find_map(|load| match load {
                HitLoad::Shown(shown) => part(shown),
                _ => None,
            })
        };
        HitLoad::Shown(
            ShownInstead::unlined(shown(ShownInstead::holder), ShownBy::Order)
                .naming(shown(ShownInstead::named)),
        )
    }

    /// [`ScopeWalk::load`]'s resolution; `scope`: whether the scope's index answers (a report's
    /// load, not the prefetch's); `kept`: whether `x_GetOid` keeps the sequence that the lookup
    /// gives ([`ScopeWalk::loader`]).
    fn resolve(&mut self, subject: &ParsedSubject, scope: bool, kept: bool) -> Option<Resolved> {
        let handle = subject.id_handle();
        if let Some(handle) = handle {
            if let Some(resolved) = self.cached(handle) {
                if resolved == Resolved::Nothing {
                    return None;
                }
                self.relock(subject, Some(resolved));
                // The cache answers before the lookup too, as the scope's index does: an entry
                // that the description table's second lookup by a display id made
                // (`ScopeWalk::display`), which no held load notes, gives its sequence here,
                // and the scope keeps it for the later reads of the batch (line DBID hr2w2, S1:
                // psiblast's second round).
                if let Resolved::Blob(sequence, _, line) = resolved {
                    self.note_held(subject, (handle, sequence, line), None, true);
                }
                return Some(resolved);
            }
        }
        let resolved = if scope {
            let keys = subject.id_keys();
            match self.scope_match(&keys) {
                Some((resolved, true)) => {
                    self.relock(subject, Some(resolved));
                    if let (Some(handle), Resolved::Blob(sequence, _, line)) = (handle, resolved) {
                        self.note_held(subject, (handle, sequence, line), None, true);
                    }
                    Some(resolved)
                }
                Some((resolved, false)) => {
                    // Only a failed prefetch's load (`ScopePlaces::maybe`) matched in the scope:
                    // where that blob was loaded before the failure, the scope gives `resolved`;
                    // where it was not, the read misses the scope and reaches the loader.
                    match resolved {
                        Resolved::Blob(sequence, ..) if subject.mine(sequence) => {
                            match self.resolve_after_scope(subject, handle, true, kept) {
                                // The same answer (the subject's own record, or the holder that
                                // its lookup gives by the same line).
                                Some(after @ Resolved::Blob(other, ..))
                                    if other == sequence
                                        && Self::answer(subject, Some(after))
                                            == Self::answer(subject, Some(resolved)) =>
                                {
                                    Some(resolved)
                                }
                                other => {
                                    let (holder, by, named) = match other {
                                        Some(Resolved::Blob(holder, by, _)) => {
                                            (Some(holder), by, None)
                                        }
                                        Some(Resolved::Unknown(holder, by, named)) => {
                                            (holder, by, named)
                                        }
                                        _ => (Some(sequence), ShownBy::Order, None),
                                    };
                                    Some(Resolved::Unknown(holder, by, named).unsure())
                                }
                            }
                        }
                        other => {
                            let other = other.unsure();
                            self.relock(subject, Some(other));
                            Some(other)
                        }
                    }
                }
                None => self.resolve_after_scope(subject, handle, true, kept),
            }
        } else {
            self.resolve_after_scope(subject, handle, false, kept)
        };
        // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3300-3330
        // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2200-2218
        // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1115-1125
        // NCBI reference (598d8ae6): c++/include/objmgr/impl/scope_info.hpp:569-572
        // A Seq-id that the loader gives no Bioseq for is kept unresolved in the scope's cache,
        // and only a new data source (none in a BLAST run) makes the scope resolve it again
        // (review 1 of line DBID holdrec, `ahA1`: A's lookup gives Y, whose lines do not hold
        // A's id, before Z registers that id; the PSSM's read of A then gets nothing, and NCBI
        // warns).
        if let Some(handle) = handle {
            if resolved != Some(Resolved::Throws) {
                self.scope.cache.insert(
                    handle,
                    CachedAnswer::new(resolved.unwrap_or(Resolved::Nothing)),
                );
            }
        }
        resolved
    }

    /// Steps 3 and 4 of [`ScopeWalk::resolve`] after the scope's index misses (or only had a
    /// failed prefetch's `maybe` load): unrecorded-call scope holders for outfmt 5, then the
    /// loader.
    fn resolve_after_scope(
        &mut self,
        subject: &ParsedSubject,
        handle: Option<HandleKey>,
        scope: bool,
        kept: bool,
    ) -> Option<Resolved> {
        // A scope kept for the run (outfmt 5) after calls whose loads LOSAT has no record
        // of may hold a holder that LOSAT lists from the database (`ScopeHolders::scope`).
        if scope && self.keeps_scope && self.before.unrecorded {
            if let Some(holder) = subject.resolution.unrecorded.scope.first() {
                return Some(Resolved::Unknown(holder, ShownBy::Calls, None));
            }
        }
        self.loader(subject, handle, kept)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-423
    /// The reports' answer of `resolved` for `subject` ([`ScopeWalk::load`]): a blob of the
    /// subject's own record ([`ParsedSubject::own`]: the subject or a copy of its record) is
    /// `HitLoad::Loaded`, or `HitLoad::Placed` where the lookup gives none of it
    /// ([`ParsedSubject::lookup_gives_other_than`]: a place before the lookup gave it) by a
    /// holder or a weak match, which NCBI's places reach, or, where the lookup alone would leave
    /// the handle empty ([`ParsedSubject::empty_handle_by_lookup_alone`]), `HitLoad::Shown` with
    /// that sequence as its own holder, so that the writers write its record instead of the empty
    /// handle's; by an order that LOSAT does not know
    /// (`ShownBy::Order`, `ShownBy::Calls`), it is an unnamed sequence (`HitLoad::Shown`,
    /// refused: the lookup's answer may come first). Another sequence's, also the one that the
    /// subject's own lookup gives
    /// first where its Bioseq holds the id ([`ParsedSubject::lookup_gives_holder`]: the holder
    /// sorts first in NCBI's OID order), is a holder whose record the writers write
    /// (`HitLoad::Shown`; review 3 of line DBID hr-2a, M2). The one mapping of the loads, the
    /// prefetch's walk and the description table's lookup.
    fn answer(subject: &ParsedSubject, resolved: Option<Resolved>) -> HitLoad {
        match resolved {
            None | Some(Resolved::Nothing) => HitLoad::Loaded,
            Some(Resolved::Throws) => HitLoad::Throws,
            Some(Resolved::Blob(sequence, by, line)) if subject.own(sequence) => {
                if !subject.lookup_gives_other_than(sequence) {
                    HitLoad::Loaded
                } else if !matches!(by, ShownBy::Holder | ShownBy::Weak) {
                    HitLoad::Shown(ShownInstead::new(None, by, line))
                } else if subject.empty_handle_by_lookup_alone() {
                    HitLoad::Shown(ShownInstead::new(Some(sequence), by, line))
                } else {
                    HitLoad::Placed
                }
            }
            Some(Resolved::Blob(sequence, by, line)) => {
                HitLoad::Shown(ShownInstead::new(Some(sequence), by, line))
            }
            Some(Resolved::Unknown(holder, by, named)) => HitLoad::Shown(
                ShownInstead::unlined(holder.filter(|&holder| !subject.own(holder)), by)
                    .naming(named),
            ),
        }
    }

    /// The prefetch of a batch whose reported subjects are `subjects` (key and parsed record, in
    /// any order): each Seq-align id resolved once, in NCBI's pass order ([`pass_places`]: in
    /// `CSeq_id_Handle`'s order, `mask_handle_order`, within each piece of a pass of more than 200
    /// ids), by the cache, then the loader with the registrations of the ids before it, then the lookup
    /// ([`ScopeWalk`]); where two different handles have the same place in that order and the
    /// order decides what one of them gives (another's blob registers its handle),
    /// `ShownBy::Order`. The answers by key, as [`ScopeWalk::load`] gives them; the reports find
    /// them in the cache.
    pub fn bulk<'p>(
        &mut self,
        subjects: impl IntoIterator<Item = (usize, &'p ParsedSubject)>,
    ) -> std::collections::HashMap<usize, HitLoad> {
        self.bulk_in_order(subjects).1
    }

    /// [`ScopeWalk::bulk`] with the keys in the order of NCBI's pass, which is the order in which
    /// its blobs are loaded (a scope that keeps the loads in order reads it, `blast_formatter`'s
    /// prefetch).
    pub fn bulk_in_order<'p>(
        &mut self,
        subjects: impl IntoIterator<Item = (usize, &'p ParsedSubject)>,
    ) -> (Vec<usize>, std::collections::HashMap<usize, HitLoad>) {
        self.bulk_keyed(subjects, false)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:659-698
    // NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:201-207
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364
    // `s_ExtractSeqidsAndRanges` makes the handle of every Seq-align id of the prefetch
    // (`CSeq_id_Handle::GetHandle`) in the order of its map (`CConstRefCSeqId_LessThan`, which is
    // `CSeq_id::CompareOrdered`) before the bulk loads any; handles of one packed number compare
    // by their infos' addresses. That an info made later has the higher address is not in the
    // code: it rests on deltablast's one-round runs, whose order held in every run under other
    // malloc settings and title lengths, while the rounds' prefetch (deltablast_app.cpp:490), after
    // the iterations' own uses of the ids, flips from run to run.
    /// [`ScopeWalk::bulk`] of a prefetch that makes the handle of each Seq-align id of `subjects`,
    /// in `CSeq_id::CompareOrdered` order, before it loads any (`made`: deltablast's one round,
    /// [`CallReads::pass_made`]): where the walk holds no handle before (the run's first scope;
    /// [`ScopeWalk::holds_no_handle`]), ids of one packed number but different handles resolve in
    /// the order in which their infos were made ([`made_order`]), as ids of different places do;
    /// elsewhere, and where that order has no answer, [`ScopeWalk::bulk_ties`].
    pub fn bulk_made<'p>(
        &mut self,
        subjects: impl IntoIterator<Item = (usize, &'p ParsedSubject)>,
        made: bool,
    ) -> std::collections::HashMap<usize, HitLoad> {
        self.bulk_keyed(subjects, made).1
    }

    /// [`ScopeWalk::bulk_in_order`], with the ties of `made` ([`ScopeWalk::bulk_made`]).
    fn bulk_keyed<'p>(
        &mut self,
        subjects: impl IntoIterator<Item = (usize, &'p ParsedSubject)>,
        made: bool,
    ) -> (Vec<usize>, std::collections::HashMap<usize, HitLoad>) {
        let mut keyed: Vec<BulkEntry<'_>> = subjects
            .into_iter()
            .map(|(key, subject)| {
                let (handle, order) = subject.id_handle_order();
                ((0, order), handle, key, subject)
            })
            .collect();
        pass_places(&mut keyed);
        keyed.sort_unstable_by_key(|&(place, _, key, _)| (place, key));
        let order = keyed.iter().map(|&(_, _, key, _)| key).collect();
        (order, self.bulk_sorted(&keyed, made))
    }

    /// Whether the walk holds no handle yet: no load of the run came before (the record's or its
    /// own), so the handles of a prefetch are its own.
    fn holds_no_handle(&self) -> bool {
        self.before.loads == 0
            && !self.before.unrecorded
            && self.ids.entries.is_empty()
            && self.blob_ids.is_empty()
            && self.scope.cache.is_empty()
    }

    /// Non-generic core of [`ScopeWalk::bulk`] over pre-keyed, sorted subjects (`made`:
    /// [`ScopeWalk::bulk_made`]).
    fn bulk_sorted(
        &mut self,
        keyed: &[BulkEntry<'_>],
        made: bool,
    ) -> std::collections::HashMap<usize, HitLoad> {
        let mut answers = std::collections::HashMap::with_capacity(keyed.len());
        // Whether the prefetch's handles are its own, before this bulk loads any; the infos of
        // its ids are made at its first group of ids with one packed number ([`made_order`]).
        let first_scope = made && self.holds_no_handle();
        let mut infos: Option<MadeInfos<'_>> = None;
        let mut at = 0;
        while at < keyed.len() {
            let order = keyed[at].0;
            let end = at
                + keyed[at..]
                    .iter()
                    .take_while(|&&(o, _, _, _)| o == order)
                    .count();
            let group = &keyed[at..end];
            let first = group[0].1;
            if first.is_some() && group.iter().all(|&(_, h, _, _)| h == first) {
                for &(_, _, key, subject) in group {
                    let resolved = self.resolve(subject, false, true);
                    answers.insert(key, Self::answer(subject, resolved));
                }
            } else if let Some(made) = first_scope
                .then(|| made_order(group, keyed, &mut infos))
                .flatten()
            {
                for at in made {
                    let (_, _, key, subject) = group[at];
                    let resolved = self.resolve(subject, false, true);
                    answers.insert(key, Self::answer(subject, resolved));
                }
            } else {
                self.bulk_ties(group, &mut answers);
            }
            at = end;
        }
        if let Some(other) = &mut self.other {
            let others = other.bulk_sorted(keyed, made);
            for (key, answer) in &mut answers {
                if let Some(&other) = others.get(key) {
                    *answer = Self::either(*answer, other);
                }
            }
        }
        answers
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:756-788
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1999-2070
    // NCBI's prefetch loads the batch's blobs in `CSeq_id_Handle`'s order until the lookup that
    // throws on the id, whose exception ends the bulk pass (caught with its warning): the blobs
    // loaded before it have registered their lines; which ones those are LOSAT does not follow
    // (the pass's pieces of 100 and 200 ids, line DBID pfoff-7).
    /// The prefetch of a batch that fails at a subject whose lookup throws on the id
    /// (`ParsedSubject::prefetch_fails`): each other subject of its reports, `subjects`, may have
    /// been loaded before the failure, in an order that LOSAT does not follow, so each blob that
    /// its load would give (the loader's registrant of its handle, else its lookup's) may have
    /// registered its lines (a handle that such a blob and another sequence may hold last is not
    /// sure afterwards) and entered the scope by the line of that load, where their order is not
    /// known either (`ScopePlaces::maybe`). No id is resolved: the reports load each one by one.
    pub fn failed_prefetch<'p>(
        &mut self,
        subjects: impl IntoIterator<Item = (usize, &'p ParsedSubject)> + Clone,
    ) {
        if let Some(other) = &mut self.other {
            other.failed_prefetch(subjects.clone());
        }
        let start = u32::try_from(self.scope.loads.len()).unwrap_or(u32::MAX);
        let mut additions: Vec<(&ParsedSubject, LoadedBlobRef)> = Vec::new();
        for (_, subject) in subjects {
            let Some(blob) = self.first_blob(subject) else {
                continue;
            };
            let sequence = blob.sequence();
            let requested = subject.id_handle();
            if let Some(handle) = requested {
                self.ids.maybe_use(handle, Registrant::of(sequence));
            }
            let id = (sequence.ordinal(), requested.unwrap_or(0));
            if !self.loaded_before(id) {
                blob.for_each_handle(subject, |handle| {
                    self.ids.maybe_use(handle, Registrant::of(sequence));
                });
                self.maybe_blobs.insert(id);
            } else if self.many_blobs() {
                blob.for_each_handle(subject, |handle| {
                    self.ids.maybe_use(handle, Registrant::of(sequence));
                });
            }
            let ord = sequence.ordinal();
            if self.ids.has_sequence(ord) {
                self.blobs
                    .entry(ord)
                    .or_insert_with(|| blob.to_arc_blob_keys(subject));
            }
            additions.push((subject, blob));
        }
        for (subject, blob) in additions {
            blob.add_to_places(&mut self.scope, subject);
        }
        let end = u32::try_from(self.scope.loads.len()).unwrap_or(u32::MAX);
        if end > start {
            self.scope.maybe.push(start..end);
        }
    }

    /// What the prefetch's resolution of the Seq-align id of `subject` gives now without loading
    /// anything (steps 1 and 3, [`ScopeWalk::bulk`]'s order of places): the scope's cache, else the
    /// loader's registrant of its handle, else nothing that LOSAT knows (`HitLoad::Loaded`; the
    /// lookup's own answer). For a failed prefetch ([`HitLoads::of_call`]): where a blob loaded before
    /// the failure registered the id of a subject whose lookup throws, the pass gave that blob.
    pub fn peek(&self, subject: &ParsedSubject) -> HitLoad {
        let resolved = subject.id_handle().and_then(|handle| {
            self.cached(handle)
                .or_else(|| self.registered_place(handle))
        });
        let answer = Self::answer(subject, resolved);
        match &self.other {
            Some(other) => Self::either(answer, other.peek(subject)),
            None => answer,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-387
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
    /// The ordinal id of the sequence that the walk's places give for the Seq-align id of
    /// `subject`, whose lookup in the database throws: the scope's cache, else the loader's map of
    /// ids, which NCBI reads before that lookup and where a load registered every id of its
    /// sequence. `None` where no load registered the id (the lookup throws), `Err` where LOSAT
    /// does not know which load did, or whether the map still holds the id.
    pub(crate) fn registered_ordinal(&self, subject: &ParsedSubject) -> Result<Option<u32>, ()> {
        let resolved = subject.id_handle().and_then(|handle| {
            self.cached(handle).or_else(|| match self.ids.held(handle) {
                Held::Maybe(registrant) => Some(self.place(registrant, handle).unsure()),
                Held::Present(_) | Held::Absent => self.registered_place(handle),
            })
        });
        match resolved {
            _ if self.other.is_some() => Err(()),
            Some(Resolved::Blob(_, ShownBy::Order, _) | Resolved::Unknown(..)) => Err(()),
            Some(Resolved::Blob(sequence, ..)) => Ok(Some(sequence.ordinal())),
            Some(Resolved::Throws | Resolved::Nothing) | None => Ok(None),
        }
    }

    /// The blob that a load of `subject` by the loader would give without the scope's index
    /// ([`ScopeWalk::loader`] without its records): none where the scope's cache resolved its
    /// Seq-align id, the blob of the sequence that the loader registered for its handle last (by
    /// the line of a load by it), else its lookup's.
    fn first_blob(&self, subject: &ParsedSubject) -> Option<LoadedBlobRef> {
        if let Some(handle) = subject.id_handle() {
            if self.cached(handle).is_some() {
                return None;
            }
            if let Held::Present(registrant) | Held::Maybe(registrant) = self.ids.held(handle) {
                if subject.own(registrant.sequence) {
                    if subject.bioseq_load_throws() {
                        // Its Bioseq's build throws again: no blob (`load_throws_by_id`).
                        return None;
                    }
                    return Some(LoadedBlobRef::Own {
                        sequence: registrant.sequence,
                        line: subject.bioseq_line(),
                    });
                }
                let (blob, line) = self.holder_blob(subject, registrant.sequence, handle)?;
                return Some(LoadedBlobRef::External {
                    sequence: registrant.sequence,
                    blob,
                    line,
                });
            }
        }
        if subject.load_throws_by_id() {
            return None;
        }
        subject.loaded_blob_ref()
    }

    /// The keys of the sequence `sequence` where LOSAT holds them (the walk's blobs, or the
    /// record's snapshot `loader_blobs`, in O(1) without locking or scanning).
    fn blob_of(&self, sequence: DbSequence) -> Option<std::sync::Arc<BlobKeys>> {
        let ord = sequence.ordinal();
        self.blobs
            .get(&ord)
            .cloned()
            .or_else(|| self.before.loader_blobs.get(&ord).cloned())
    }

    /// The keys of `sequence`, another sequence than `subject`'s own record
    /// ([`ParsedSubject::own`]), where LOSAT holds them: the lookup's where it is the holder that
    /// `subject`'s lookup gives ([`ParsedSubject::lookup_holder_keys`]), else the walk's or the
    /// record's ([`ScopeWalk::blob_of`]); never the subject's own lines.
    fn holder_keys(
        &self,
        subject: &ParsedSubject,
        sequence: DbSequence,
    ) -> Option<std::sync::Arc<BlobKeys>> {
        subject
            .lookup_holder_keys(sequence)
            .or_else(|| self.blob_of(sequence))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:46-73
    /// [`ScopeWalk::holder_keys`] of `sequence` and the line by which its blob, loaded by the
    /// handle `handle` of `subject`'s Seq-align id, puts its Bioseq into the scope: for the holder
    /// that `subject`'s lookup gives, the lookup's line (the Bioseq that NCBI's loader builds for
    /// the id, `BlobKeys::target`: the same blob whether `m_Ids` or the lookup gives it, review
    /// hr2br of line DBID hr-2a, H1), else that of the load by the handle ([`BlobKeys::line_of`]).
    fn holder_blob(
        &self,
        subject: &ParsedSubject,
        sequence: DbSequence,
        handle: HandleKey,
    ) -> Option<(std::sync::Arc<BlobKeys>, usize)> {
        if let Some(keys) = subject.lookup_holder_keys(sequence) {
            let line = keys.target;
            return Some((keys, line));
        }
        if subject.scope_finds_none_of_other() && subject.resolution.gives == Some(sequence) {
            // `m_Ids` gives the sequence that the lookup gives: the same blob, the same find.
            let keys = subject.resolution.gives_keys.clone()?;
            return Some((keys, NO_BIOSEQ as usize));
        }
        let keys = self.blob_of(sequence)?;
        let line = keys.line_of(handle)?;
        Some((keys, line))
    }

    /// Plans what `load_blob` / `load_subject_blob` would do for a single tie item against the
    /// immutable walk state `&self`.
    fn plan_alone_blob(
        &self,
        sequence: DbSequence,
        line: usize,
        requested: Option<HandleKey>,
        external: Option<std::sync::Arc<BlobKeys>>,
    ) -> AloneBlobLoad {
        let id = (sequence.ordinal(), requested.unwrap_or(0));
        let (register, new_blob_id) = if self.loaded_before(id) {
            (
                if self.many_blobs() {
                    TieRegister::Maybe
                } else {
                    TieRegister::None
                },
                None,
            )
        } else if self.maybe_blobs.contains(&id) {
            (TieRegister::Maybe, Some(id))
        } else {
            (TieRegister::Definite, Some(id))
        };
        AloneBlobLoad {
            sequence,
            line,
            new_blob_id,
            register,
            external,
            relock_handles: None,
            add_to_scope: true,
        }
    }

    /// Resolves one tie item of [`ScopeWalk::bulk_ties`] as if it came first against `&self`,
    /// without cloning `self.ids`, `self.scope`, `self.blobs`, or `self.blob_ids`.
    fn resolve_alone_bulk(
        &self,
        subject: &ParsedSubject,
        handle: Option<HandleKey>,
    ) -> AloneResult {
        if let Some(handle) = handle {
            if let Some(resolved) = self.cached(handle) {
                if resolved == Resolved::Nothing {
                    return AloneResult {
                        resolved: None,
                        requested_use: None,
                        blob_load: None,
                    };
                }
                let blob_load = if self.many_blobs() {
                    match resolved {
                        Resolved::Blob(seq, ..) | Resolved::Unknown(Some(seq), ..) => {
                            if subject.own(seq) {
                                Some(AloneBlobLoad {
                                    sequence: seq,
                                    line: 0,
                                    new_blob_id: None,
                                    register: TieRegister::Maybe,
                                    external: None,
                                    relock_handles: None,
                                    add_to_scope: false,
                                })
                            } else if let Some(ext) = self.holder_keys(subject, seq) {
                                Some(AloneBlobLoad {
                                    sequence: seq,
                                    line: 0,
                                    new_blob_id: None,
                                    register: TieRegister::Maybe,
                                    external: Some(ext),
                                    relock_handles: None,
                                    add_to_scope: false,
                                })
                            } else {
                                self.scope_handles.get(&seq.ordinal()).map(|handles| {
                                    AloneBlobLoad {
                                        sequence: seq,
                                        line: 0,
                                        new_blob_id: None,
                                        register: TieRegister::Maybe,
                                        external: None,
                                        relock_handles: Some(handles.clone()),
                                        add_to_scope: false,
                                    }
                                })
                            }
                        }
                        _ => None,
                    }
                } else {
                    None
                };
                return AloneResult {
                    resolved: Some(resolved),
                    requested_use: None,
                    blob_load,
                };
            }
        }
        // Steps 3 and 4 (`scope = false`): check `self.ids`, then `unrecorded`, then lookup.
        if let Some(handle) = handle {
            let registrant = match self.ids.held(handle) {
                Held::Present(registrant) => Some(registrant),
                Held::Maybe(registrant)
                    if registrant.sure && self.looked_up(subject) == Some(registrant.sequence) =>
                {
                    Some(registrant)
                }
                Held::Maybe(registrant) => {
                    return AloneResult {
                        resolved: Some(match subject.own(registrant.sequence) {
                            true => {
                                Resolved::Unknown(Some(registrant.sequence), ShownBy::Order, None)
                            }
                            false => self.place(registrant, handle).unsure(),
                        }),
                        requested_use: Some((handle, registrant, true)),
                        blob_load: None,
                    };
                }
                Held::Absent => None,
            };
            if let Some(registrant) = registrant {
                if !registrant.sure {
                    return AloneResult {
                        resolved: Some(self.ids.unsure(handle, registrant, subject)),
                        requested_use: Some((handle, registrant, false)),
                        blob_load: None,
                    };
                }
                if subject.own(registrant.sequence) && subject.bioseq_load_throws() {
                    // Added by a load before whose Bioseq's build threw: it throws again.
                    return AloneResult {
                        resolved: Some(Resolved::Throws),
                        requested_use: Some((handle, registrant, false)),
                        blob_load: None,
                    };
                }
                let blob_load = if subject.own(registrant.sequence) {
                    let line = subject.bioseq_line();
                    Some(self.plan_alone_blob(registrant.sequence, line, Some(handle), None))
                } else {
                    self.holder_blob(subject, registrant.sequence, handle)
                        .map(|(ext, line)| {
                            self.plan_alone_blob(registrant.sequence, line, Some(handle), Some(ext))
                        })
                };
                let line = blob_load
                    .as_ref()
                    .map_or(NO_LINE, |load| line_number(load.line));
                return AloneResult {
                    resolved: Some(Resolved::Blob(registrant.sequence, ShownBy::Holder, line)),
                    requested_use: Some((handle, registrant, false)),
                    blob_load,
                };
            }
        }
        if self.before.unrecorded {
            if let Some(holder) = subject.resolution.unrecorded.loader.first() {
                return AloneResult {
                    resolved: Some(Resolved::Unknown(holder, ShownBy::Calls, None)),
                    requested_use: None,
                    blob_load: None,
                };
            }
        }
        if subject.load_throws_by_id() {
            // A lookup that gives the record whose Bioseq's build throws adds the handle first.
            return AloneResult {
                resolved: Some(Resolved::Throws),
                requested_use: handle
                    .zip(subject.throwing_blob())
                    .map(|(handle, sequence)| (handle, Registrant::of(sequence), false)),
                blob_load: None,
            };
        }
        let Some(blob) = subject.loaded_blob_ref() else {
            return AloneResult {
                resolved: None,
                requested_use: None,
                blob_load: None,
            };
        };
        let sequence = blob.sequence();
        let line = blob.line();
        let external = match blob {
            LoadedBlobRef::Own { .. } => None,
            LoadedBlobRef::External { blob, .. } => Some(blob),
        };
        AloneResult {
            resolved: Some(Resolved::Blob(sequence, ShownBy::Holder, line_number(line))),
            requested_use: handle.map(|h| (h, Registrant::of(sequence), false)),
            blob_load: Some(self.plan_alone_blob(sequence, line, handle, external)),
        }
    }

    /// [`ScopeWalk::bulk`] of ids with one place in `CSeq_id_Handle`'s order but different handles
    /// (or none), whose order LOSAT does not know: each resolved as if it came first against the
    /// unmodified walk; where another's blob registers its handle with another answer, the order
    /// decides (`ShownBy::Order`); a handle that two of their blobs register is not sure
    /// afterwards. Runs in O(total handles in `group`) time and O(`group.len()`) space with no
    /// per-item clones of the walk state.
    fn bulk_ties(
        &mut self,
        group: &[BulkEntry<'_>],
        answers: &mut std::collections::HashMap<usize, HitLoad>,
    ) {
        // Target handles that are not yet cached in this scope: only uses touching one of these
        // can move another tie item's answer.
        let mut target_handles: rustc_hash::FxHashSet<HandleKey> =
            rustc_hash::FxHashSet::with_capacity_and_hasher(group.len(), Default::default());
        for &(_, handle, _, _) in group {
            if let Some(handle) = handle {
                if self.cached(handle).is_none() {
                    target_handles.insert(handle);
                }
            }
        }

        let mut results: Vec<AloneResult> = Vec::with_capacity(group.len());
        let mut merged_uses: rustc_hash::FxHashMap<HandleKey, Registrant> = Default::default();
        let mut extra_ambiguous: rustc_hash::FxHashMap<HandleKey, Vec<DbSequence>> =
            Default::default();
        let mut total_uses = 0u64;
        // For each target handle, at most two `(index, sequence)` entries per distinct sequence
        // (preserving ascending `index` order), so Pass 2 checks every `other != index` in O(1).
        let mut target_hits: rustc_hash::FxHashMap<HandleKey, Vec<(usize, DbSequence)>> =
            Default::default();

        for (index, &(_, handle, _, subject)) in group.iter().enumerate() {
            let alone = self.resolve_alone_bulk(subject, handle);
            let definite_req = alone
                .requested_use
                .and_then(|(h, _, maybe)| (!maybe).then_some(h));
            let mut record_use = |h: HandleKey, reg: Registrant, maybe: bool| {
                let effective = if maybe && definite_req != Some(h) {
                    match self.ids.entries.get(&h) {
                        Some(entry) => Registrant {
                            sure: entry.registrant.sure
                                && reg.sure
                                && entry.registrant.sequence == reg.sequence,
                            ..reg
                        },
                        None => reg,
                    }
                } else {
                    reg
                };
                total_uses += 1;
                merged_uses
                    .entry(h)
                    .and_modify(|existing| {
                        if !existing.sure
                            || !effective.sure
                            || existing.sequence != effective.sequence
                        {
                            existing.sure = false;
                            let list = extra_ambiguous.entry(h).or_default();
                            if !list.contains(&existing.sequence) {
                                list.push(existing.sequence);
                            }
                            if !list.contains(&effective.sequence) {
                                list.push(effective.sequence);
                            }
                        }
                    })
                    .or_insert(effective);
                if target_handles.contains(&h) {
                    let hits = target_hits.entry(h).or_default();
                    let seq = effective.sequence;
                    if !hits.iter().any(|&(i, s)| i == index && s == seq)
                        && hits.iter().filter(|&&(_, s)| s == seq).count() < 2
                    {
                        hits.push((index, seq));
                    }
                }
            };
            if let Some((h, reg, maybe)) = alone.requested_use {
                record_use(h, reg, maybe);
            }
            if let Some(load) = &alone.blob_load {
                if load.register != TieRegister::None {
                    let is_maybe = load.register == TieRegister::Maybe;
                    let reg = Registrant::of(load.sequence);
                    if let Some(ext) = &load.external {
                        for &h in ext.all_handles() {
                            record_use(h, reg, is_maybe);
                        }
                    } else if let Some(handles) = &load.relock_handles {
                        for &h in handles {
                            record_use(h, reg, is_maybe);
                        }
                    } else {
                        for h in subject.line_handles() {
                            record_use(h, reg, is_maybe);
                        }
                    }
                }
            }
            results.push(alone);
        }

        // Pass 2: compute answers and `moved` flags in O(group.len()).
        let mut moved = vec![false; group.len()];
        for (index, &(_, handle, key, subject)) in group.iter().enumerate() {
            let resolved = results[index].resolved;
            let mut answer = Self::answer(subject, resolved);
            if let Some(handle) = handle {
                if target_handles.contains(&handle) {
                    if let Some(hits) = target_hits.get(&handle) {
                        for &(other, seq) in hits {
                            if other == index {
                                continue;
                            }
                            // The line of that blob's Bioseq does not move the answer: the same
                            // holder by the line of the load ([`BlobKeys::line_of`]).
                            let later = Self::answer(
                                subject,
                                Some(Resolved::Blob(seq, ShownBy::Holder, NO_LINE)),
                            );
                            if !Self::same_sequence(later, answer) {
                                answer = Self::either(answer, later);
                                moved[index] = true;
                            }
                        }
                    }
                }
            }
            answers.insert(key, answer);
        }

        // Pass 3: commit cache, scope loads, blob ids, `m_Ids`, and active `blobs`.
        self.ids
            .use_unordered_map(merged_uses, extra_ambiguous, total_uses);
        for (index, &(_, handle, key, subject)) in group.iter().enumerate() {
            let alone = &results[index];
            // Another sequence's blob that the loader loaded by the id (steps 3 and 4, which use
            // the handle; `ScopeWalk::loaded_by_loader`).
            if let (Some(_), Some(Resolved::Blob(sequence, ..))) =
                (alone.requested_use, alone.resolved)
            {
                if !subject.own(sequence) {
                    self.loader_holds
                        .extend(subject.sequence.map(DbSequence::ordinal));
                }
            }
            // A tie whose answer the order moves: NCBI's scope keeps for its handle what came
            // first, its own answer (also nothing) or the sequence that another's blob registered
            // for it, so a later read of the handle in the scope gets either (`ShownBy::Order`;
            // line DBID hr-3: `db.id.prd.ah4.reject`, whose PSSM reads Z or warns by memory
            // layout). A lookup that throws is never kept: a later read asks the loader, which
            // holds the other's registration then. The sequence that the words name comes along
            // only beside no holder (a named holder is the sequence that they name).
            let kept = match alone.resolved {
                Some(Resolved::Throws) => None,
                _ if moved[index] => Some(match answers.get(&key) {
                    Some(&HitLoad::Shown(shown)) => {
                        Resolved::Unknown(shown.holder(), ShownBy::Order, shown.named())
                    }
                    _ => Resolved::Unknown(None, ShownBy::Order, None),
                }),
                _ => Some(alone.resolved.unwrap_or(Resolved::Nothing)),
            };
            if let (Some(handle), Some(kept)) = (handle, kept) {
                self.scope
                    .cache
                    .entry(handle)
                    .or_insert_with(|| CachedAnswer::new(kept));
            }
            // A tie that the places answered before the lookup with another sequence than its
            // (`ScopeWalk::note_held`), for the run's record.
            if let (Some(handle), Some(Resolved::Blob(sequence, _, line)), false) =
                (handle, alone.resolved, moved[index])
            {
                if subject.lookup_gives_other_than(sequence) {
                    let blob = alone
                        .blob_load
                        .as_ref()
                        .filter(|load| load.add_to_scope && load.sequence == sequence)
                        .map(|load| {
                            let keys = load
                                .external
                                .clone()
                                .unwrap_or_else(|| subject.blob_keys_as(sequence));
                            (keys, load.line)
                        });
                    self.note_held(subject, (handle, sequence, line), blob, false);
                }
            }
            if let Some(load) = &alone.blob_load {
                if let Some(id) = load.new_blob_id {
                    self.maybe_blobs.remove(&id);
                    self.blob_ids.insert(id);
                }
                if load.add_to_scope {
                    if let Some(ext) = &load.external {
                        self.scope.add_blob(ext, load.line);
                    } else {
                        self.scope.add_ids(
                            load.sequence,
                            load.line,
                            &subject.set.deflines[load.line].ids,
                        );
                    }
                }
                let ord = load.sequence.ordinal();
                if self.ids.has_sequence(ord) {
                    self.blobs
                        .entry(ord)
                        .or_insert_with(|| match &load.external {
                            Some(ext) => ext.clone(),
                            None => subject.blob_keys_as(load.sequence),
                        });
                } else if load.add_to_scope && !self.blobs.contains_key(&ord) {
                    self.scope_handles
                        .entry(ord)
                        .or_insert_with(|| match &load.external {
                            Some(ext) => ext.all_handles().to_vec().into_boxed_slice(),
                            None => subject
                                .line_handles()
                                .collect::<Vec<_>>()
                                .into_boxed_slice(),
                        });
                }
            }
        }
        self.prune_blobs(true);
    }
}

/// What NCBI's prefetch of a query batch reads for a subject that no report shows, by its
/// Seq-align id (`ParsedSubject::prefetched`): psiblast's traceback hit lists beyond
/// `-max_target_seqs`, and the Seq-annots with `PRE_FETCH_SEQS_LIMIT=2147483647`
/// (`common::database::prefetch_reads`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Prefetched {
    /// The sequence itself, or the same record whose lookups of its taxids write the same texts
    /// (`ParsedSubject::fetched` without the taxonomy formats).
    Itself,
    /// No sequence: the prefetch reads nothing for it.
    Nothing,
    /// Another sequence (`DbSequence`) where LOSAT knows it, whose taxids the prefetch can look up
    /// instead: `FoundInstead::Sequence` (that sequence where one of its ids compares equal to the
    /// Seq-align id, else none), and the same record whose lookups write other texts (`None`);
    /// `reason` as `fetched` gives it. Another sequence that NCBI's places give for the id
    /// without the lookup is [`ScopeWalk::bulk`]'s answer, which the callers ask.
    Another {
        other: Option<DbSequence>,
        reason: String,
    },
    /// A lookup that fails (the reason): on the id itself NCBI's prefetch catches the exception
    /// and writes the warning `Error pre-fetching sequence data`
    /// (`ParsedSubject::prefetch_fails`, `common::database::batch_prefetch`); on a file it
    /// rethrows the `CSeqDBException` and stops.
    Failed(String),
}

/// A lookup of a Seq-align id that fails on a file of the database (`FoundInstead::Failed`): the
/// message, and whether it is NCBI's own (`SeqDbError::ncbi_message`: the text of the
/// `CSeqDBException` that NCBI writes after `BLAST Database error: `, as "DB contains no accession
/// info." of a list that puts version 5 databases with and without the accession table side by
/// side), else LOSAT's text of an error NCBI does not have.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LookupFailure {
    message: Vec<u8>,
    ncbi: NcbiFailure,
}

/// What NCBI's lookup does where LOSAT's fails on a file ([`LookupFailure`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum NcbiFailure {
    /// It throws a `CSeqDBException` with the message (NCBI's own text).
    Message,
    /// It throws, with a message that LOSAT does not reproduce.
    Other,
    /// It crashes on the file (`SeqDbError::ncbi_crashes`).
    Crashes,
}

impl LookupFailure {
    /// What NCBI does where it reads a subject whose lookup fails on a file: its prefetch rethrows
    /// the `CSeqDBException` (`BLAST Database error`, exit status 2); where `PRE_FETCH_SEQS_LIMIT`
    /// turns the prefetch off, its formatters catch it and write `Unknown`, then stop or not as
    /// the format decides (DECISIONS 53 (1) of line DBID).
    pub const NCBI_READS: &'static str = "NCBI BLAST+ 2.17.0's prefetch stops with a BLAST Database error, and where the prefetch is off its formatters fail to read it";

    /// What NCBI does where it reads a subject whose lookup throws NCBI's exception at a place
    /// LOSAT knows ([`LookupFailure::exception`]): LOSAT writes each format's failure as NCBI does
    /// (`FormatThrow::of`), and refuses it only for the reason that the run gives
    /// ([`ThrowRefusal::words`], added by [`LookupFailure::what_ncbi_does`]).
    pub const NCBI_THROWS: &'static str = "NCBI BLAST+ 2.17.0's prefetch stops with a BLAST Database error, and where the prefetch is off its formatters fail to read it and stop or go on as each format does";

    /// What NCBI does where its lookup reads a file that it crashes on (an ISAM whose header does
    /// not fit its files, as an empty `.psi` or `.psd`: SIGSEGV; review 4 of line DBID loadord):
    /// a run whose lookups never reach it (the sequence was loaded before by another id) goes on.
    pub const NCBI_CRASHES: &'static str =
        "NCBI BLAST+ 2.17.0 crashes where its lookup reads that file";

    /// NCBI's own message.
    pub fn ncbi(message: impl Into<Vec<u8>>) -> Self {
        Self {
            message: message.into(),
            ncbi: NcbiFailure::Message,
        }
    }

    /// LOSAT's text of an error that NCBI does not have.
    pub fn losat(message: impl Into<String>) -> Self {
        Self {
            message: message.into().into_bytes(),
            ncbi: NcbiFailure::Other,
        }
    }

    /// The failure of a lookup with the error `error`: NCBI's message where it is one of NCBI's
    /// (`SeqDbError::ncbi_message`), NCBI's crash where LOSAT refuses a file that NCBI crashes on
    /// (`SeqDbError::ncbi_crashes`) or where a read fails after the file's first byte
    /// (`SeqDbError::Read`: NCBI reads bytes of its mapping that the system no longer gives,
    /// SIGBUS; line WQA D18, 2026-11-21), else LOSAT's text. A first byte that cannot be read
    /// where the file is opened (`SeqDbError::Map`) is NCBI's failed mapping, an error that NCBI
    /// reports: without NCBI's text for it (a code outside `utils::os_error_text` on WASI,
    /// Windows) it is LOSAT's text, as a file that does not open (review r2 of D18, L1).
    pub fn of_error(error: &crate::seqdb::SeqDbError) -> Self {
        match error.ncbi_message() {
            Some(message) => Self::ncbi(message),
            None if error.ncbi_crashes()
                || matches!(error, crate::seqdb::SeqDbError::Read { .. }) =>
            {
                Self {
                    message: error.to_string().into_bytes(),
                    ncbi: NcbiFailure::Crashes,
                }
            }
            None => Self::losat(error.to_string()),
        }
    }

    /// The text NCBI writes after `BLAST Database error: `, where the message is NCBI's own.
    pub fn ncbi_message(&self) -> Option<&[u8]> {
        (self.ncbi == NcbiFailure::Message).then_some(self.message.as_slice())
    }

    /// The `CSeqDBException` that NCBI's lookup throws, where the message is NCBI's own
    /// (`ncbi_message`) and is one that NCBI's lookup of a Seq-align id was seen to throw, with
    /// its place (`seqdb::lookup_throw_site`: "DB contains no accession info." of
    /// `CBlastLMDBManager::CBlastEnv::GetDbi`, at a list that puts version 5 databases with and
    /// without the accession table side by side); `None` for every other text (also the other
    /// texts of NCBI's database reader whose places LOSAT knows, `seqdb::throw_site`, which no
    /// lookup was seen to throw), where only the prefetch's report of it (`BLAST Database error:
    /// <message>`) is known.
    pub fn exception(&self) -> Option<crate::ncbi_exception::NcbiException> {
        let message = self.ncbi_message()?;
        let site = crate::seqdb::lookup_throw_site(message)?;
        Some(crate::ncbi_exception::NcbiException::new(site, message))
    }

    /// What NCBI does where it reads the subject ([`LookupFailure::NCBI_READS`],
    /// [`LookupFailure::NCBI_THROWS`] where its exception is known,
    /// [`LookupFailure::NCBI_CRASHES`]), for the reason of LOSAT's refusal: where its exception is
    /// known and the run's formats refuse it (`refused`, [`FormatThrow::Refused`]), with the
    /// words of that situation ([`ThrowRefusal::words`]), the one text of each situation.
    pub fn what_ncbi_does(&self, refused: Option<ThrowRefusal>) -> std::borrow::Cow<'static, str> {
        match (self.ncbi, refused) {
            (NcbiFailure::Message, Some(refused)) if self.exception().is_some() => {
                format!("{}; {}", Self::NCBI_THROWS, refused.words()).into()
            }
            (NcbiFailure::Message, None) if self.exception().is_some() => Self::NCBI_THROWS.into(),
            (NcbiFailure::Message | NcbiFailure::Other, _) => Self::NCBI_READS.into(),
            (NcbiFailure::Crashes, _) => Self::NCBI_CRASHES.into(),
        }
    }
}

impl std::fmt::Display for LookupFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&String::from_utf8_lossy(&self.message))
    }
}

/// What NCBI does where it reads a subject whose lookup throws on the id itself
/// (`FoundInstead::ThrowsOnId`), for the reason of LOSAT's refusal: its prefetch writes its warning
/// and its formatters meet the exception where they load the subject, each format as where a
/// lookup fails on a file with the prefetch off ([`LookupFailure::what_ncbi_does`]'s situation);
/// where the run's formats refuse it (`refused`, [`FormatThrow::Refused`]), with the words of that
/// situation ([`ThrowRefusal::words`]).
fn throws_on_id_does(refused: Option<ThrowRefusal>) -> std::borrow::Cow<'static, str> {
    const DOES: &str = "NCBI BLAST+ 2.17.0's prefetch writes Error pre-fetching sequence data, and its formatters fail to read it and stop or go on as each format does";
    match refused {
        Some(refused) => format!("{DOES}; {}", refused.words()).into(),
        None => DOES.into(),
    }
}

/// Why the reports can show apart a copy of a subject with the same definition lines but for
/// their taxids (`FoundInstead::CopyApart`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CopyApart {
    /// A title can be made from the taxids (`ParsedSubject::title_reads_source`), which only
    /// the reports that show a generated title show apart
    /// (`ParsedSubject::generated_title_fetched`).
    Title,
    /// The taxonomy database writes a text at a lookup that the volume of the copy makes for
    /// its taxids.
    TaxonomyTexts,
}

/// One `HitDescr` of the XML2 and JSON formats (`s_SeqAlignToXMLHit`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HitDescription {
    pub id: Vec<u8>,
    /// Not written when empty.
    pub accession: Vec<u8>,
    /// Not written when the definition line has no title member.
    pub title: Option<Vec<u8>>,
    /// Not written when 0.
    pub taxid: i32,
    /// What the taxonomy database said about `taxid` (`Unnamed` where nothing was asked); a
    /// `Named` scientific name is written after the taxid.
    pub taxonomy: HitTaxonomy,
}

/// The XML ids of a `-subject` record (`ParsedSubject::record_xml_ids`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RecordXmlIds {
    /// The outfmt 5 `Hit_id` and the XML2 `HitDescr` id.
    pub id: Vec<u8>,
    /// The outfmt 5 `Hit_accession`.
    pub accession: Vec<u8>,
    /// The XML2 `HitDescr` accession; `None` where the best listed id is local (the `HitDescr`
    /// then has no accession).
    pub listed_accession: Option<Vec<u8>>,
}

impl ParsedSubject {
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:390-395
    // NCBI's formatters find the subject's sequence again from its Seq-align id, by the lookup that
    // `found_instead` ports, whatever kind of id it is: in version 5 `bbs|123`, `nat|X.1|` and
    // `lcl|777` by their LMDB keys, in version 4 the ISAM files that makeblastdb writes for neither
    // `bbs|` nor `nat|`, a `gnl|PIG|` id in the PIG files that it fills from no FASTA id, and a
    // `gnl|BL_ORD_ID|n` as the stored n plus the first OID of its volume
    // (`SeqDb::defline_set`), looked up from the start of each volume, so as its own sequence where
    // the stored n is its own number in its volume, also beside another id (probe of line DBID N2b,
    // `blastdb-ids-20261021/R/unfetch/p1`: 317 cases of NCBI 2.17.0, databases of NCBI's and
    // LOSAT's makeblastdb). The lookup does not decide one case: where the definition line of the
    // Bioseq is found by the content of a local id alone (`lcl|777` before the definition line of
    // the Seq-align id `gi|777`, `DeflineSet::bioseq_defline`), NCBI 2.17.0 finds no Bioseq, in
    // version 4 and 5 (outfmt 6 stops with a CCoreException, XML2 writes the Seq-align id alone;
    // probe of the ID2a review). LOSAT refuses that subject instead of repeating a defect of
    // NCBI's.
    /// The subject of the definition lines `set` of a database. `Err` names what LOSAT does not
    /// write as NCBI: a stored Seq-id with a byte outside ' ' ..= '~' (NCBI writes an error
    /// message each time it reads the definition line; such a title is the reports' refusal,
    /// `replaced_title_bytes`). A definition line without a Seq-id (makeblastdb writes none such)
    /// beside one with a Seq-id is a subject as any other: NCBI's scope loads it, and each format
    /// that walks its definition lines meets that line where its own code says
    /// (`has_lineless_line`). A set without any Seq-id gets no Seq-align
    /// (`algorithm::common::database::SeqAligned` drops its hits before the reports), so it never
    /// comes here: LOSAT's internal error.
    pub fn new(set: DeflineSet) -> Result<Self, String> {
        Self::of_seq_align_id(set, None)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:374-396
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:534-548
    /// [`ParsedSubject::new`] of the definition lines that a request's Bioseq carries (an
    /// `ASN1_BlastDefLine` user object, `writedb::deflines::decode_request_deflines`): NCBI's
    /// handle is that Bioseq, found by its Seq-align id whatever the lines' ids, so no lookup of a
    /// database's loader applies (the scope finds it, its load does not throw, it is fetched).
    pub(crate) fn of_request(set: DeflineSet) -> Result<Self, String> {
        let mut subject = Self::new(set)?;
        subject.unfetchable = false;
        subject.scope_finds_none = false;
        subject.own_build = OwnBuild::Built;
        Ok(subject)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:58
    /// [`ParsedSubject::new`] of a sequence that NCBI's data loader loads by the Seq-id `id`
    /// (`None`: the Seq-align id that NCBI's search programs give it, `DeflineSet::alignment_id`):
    /// blast_formatter's loads by the ids that an archive holds, a Seq-align's subject id or a
    /// query location's id, which can be another line's.
    pub fn of_seq_align_id(set: DeflineSet, id: Option<&ParsedSeqId>) -> Result<Self, String> {
        if set
            .deflines
            .iter()
            .any(|defline| defline.replaced_id_bytes > 0)
        {
            return Err("has a stored Seq-id with a byte outside ' ' to '~' (NCBI BLAST+ shows it as '#' and writes an error message each time it reads the definition line)".into());
        }
        let Some(alignment_id) = id.or_else(|| set.alignment_id()).cloned() else {
            return Err(
                "has no Seq-id in any definition line, which gets no Seq-align (internal error)"
                    .into(),
            );
        };
        let Some(own_line) = set.bioseq_defline(&alignment_id) else {
            return Err("has no definition line that holds its Seq-align id".into());
        };
        // A giim Seq-align id is never found again: NCBI's handles never take it for one with an
        // equal id (`algorithm::psiblast::rounds::SetKey`), so its scope finds no Bioseq by it
        // (NCBI BLAST+ 2.17.0 writes `Unknown`; review 2 of line DBID pssmrows, H1).
        let unfetchable = matches!(alignment_id, ParsedSeqId::Giim(_))
            || set
                .display_defline(&alignment_id)
                .is_some_and(|shown| shown.index != own_line);
        let lookup = handle_lookup(&set, &alignment_id, own_line);
        let target = match lookup {
            Some(HandleLookup::Line(line)) => line,
            _ => own_line,
        };
        Ok(Self {
            set,
            alignment_id,
            target: target as u32,
            described: target as u32,
            described_other: None,
            described_id: None,
            molecule: None,
            unfetchable,
            resolution: ScopeResolution::default(),
            scope_finds_none: lookup == Some(HandleLookup::NoBioseq),
            own_build: OwnBuild::throwing(lookup == Some(HandleLookup::Throws)),
            sequence: None,
            show_gis: false,
            source: SourceTaxname::Unnamed,
            record: None,
            use_this_seqid: Vec::new(),
            listed_by: ListedBy::Database,
            saccver: std::sync::OnceLock::new(),
            reported_keys: std::sync::OnceLock::new(),
            masks_id: None,
            skipped_id: std::sync::OnceLock::new(),
            titles: None,
            hit: None,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1305-1470
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:46-73
    /// The Bioseq of the sequence `holder` (its record as the reports read it: its source, GIs and
    /// sequence) that NCBI's places give for another subject `subject`'s Seq-align id, loaded
    /// by its line `line` (the B-line, `ShownInstead::written`): its ids and title are that
    /// line's (`tabular_ids`, `xml_hit`'s accession), every other writer reads all its lines, and
    /// the reports name the Seq-align id of the subject (`alignment_id`) and show the subject's
    /// own masks ([`ParsedSubject::masks_id`]). Its lookup is the places' answer, so nothing of
    /// the holder's own lookup is refused for it. `Err` for a line that the holder does not have
    /// (LOSAT's internal error).
    pub fn shown_by(
        holder: &ParsedSubject,
        line: usize,
        subject: &ParsedSubject,
    ) -> Result<Self, String> {
        if line >= holder.set.deflines.len() {
            return Err(format!(
                "is shown by definition line {line} of a sequence of {} (internal error)",
                holder.set.deflines.len()
            ));
        }
        Ok(Self {
            set: holder.set.clone(),
            alignment_id: subject.alignment_id.clone(),
            masks_id: subject.masks_id().cloned().map(Box::new),
            target: line as u32,
            described: line as u32,
            described_other: None,
            described_id: None,
            molecule: holder.molecule,
            unfetchable: false,
            resolution: ScopeResolution::default(),
            scope_finds_none: false,
            own_build: OwnBuild::Built,
            sequence: holder.sequence,
            show_gis: holder.show_gis,
            source: holder.source.clone(),
            record: None,
            use_this_seqid: holder.use_this_seqid.clone(),
            listed_by: holder.listed_by,
            saccver: std::sync::OnceLock::new(),
            reported_keys: std::sync::OnceLock::new(),
            skipped_id: std::sync::OnceLock::new(),
            titles: None,
            hit: None,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:497-498
    /// This record whose description line (outfmt 0 to 4) writes the title of its line `line`:
    /// the line of the Bioseq that the description's second lookup, by the display id, gives
    /// (a holder's record whose display line is not its B-line, [`HitLoads::described_line`]).
    /// `Err` for a line that it does not have (LOSAT's internal error).
    pub fn described_by(mut self, line: usize) -> Result<Self, String> {
        if line >= self.set.deflines.len() {
            return Err(format!(
                "is described by definition line {line} of a sequence of {} (internal error)",
                self.set.deflines.len()
            ));
        }
        self.described = line as u32;
        Ok(self)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
    /// Sets this record so its description line (outfmt 0 to 4) keeps the id of this sequence and
    /// writes the title of `record`: the Bioseq that the description's second lookup, by the
    /// display id, gives where that is not a Bioseq of this sequence (a query of the request that
    /// has the display id: its title, the id and the heading, `Length=` and rows staying the
    /// subject's). `record` carries that Bioseq's molecule ([`ParsedSubject::with_molecule`]),
    /// whose rules `GenerateDefline` applies to its title ([`ParsedSubject::description_protein`]).
    pub fn set_described_as(&mut self, record: std::sync::Arc<ParsedSubject>) {
        self.described_other = Some(record);
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:4075-4093
    /// This record as a Bioseq whose molecule is `protein` whatever the database's: a query of
    /// the request written in a subject's place or for its description (`FoundBioseq::of_query`,
    /// [`ParsedSubject::set_described_as`]), whose title `GenerateDefline` makes by its own
    /// Bioseq's molecule ([`ParsedSubject::bioseq_protein`]).
    pub fn with_molecule(mut self, protein: bool) -> Self {
        self.molecule = Some(protein);
        self
    }

    /// Whether this record's Bioseq is a protein: its own molecule where it has one
    /// ([`ParsedSubject::with_molecule`]), else `protein` (the database's, which the callers pass).
    /// The one rule by which its title ([`ParsedSubject::bioseq_title`]), its description and
    /// heading checks read the molecule.
    pub fn bioseq_protein(&self, protein: bool) -> bool {
        self.molecule.unwrap_or(protein)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
    /// This record as the description line (outfmt 0 to 4) of a hit whose Seq-align id is `id`
    /// shows it, where NCBI's scope gives this Bioseq for `id`: the id and the GI are those of the
    /// definition line that `GetDisplayIds` takes for `id` (`display_defline`), the title is
    /// `title`'s, that of the Bioseq which the second lookup, by the display id, gives. Every other
    /// reader keeps the subject's own Seq-align id. `Err` for a line that the record does not have
    /// (LOSAT's internal error).
    pub fn describing(&self, id: &ParsedSeqId, title: DescribedTitle) -> Result<Self, String> {
        let mut record = self.clone();
        record.described_id = (!self.is_alignment_id(id)).then(|| Box::new(id.clone()));
        let line = match title {
            DescribedTitle::Own => self.bioseq_line(),
            DescribedTitle::Line(line) => line,
            DescribedTitle::Of(titled) => {
                record.set_described_as(titled);
                return Ok(record);
            }
        };
        record.described_other = None;
        record.described_by(line)
    }

    /// The Seq-align id of the hit that the description line describes: the subject's own but in
    /// a record of [`ParsedSubject::describing`] or [`ParsedSubject::in_place_of`].
    pub fn described_id(&self) -> &ParsedSeqId {
        self.described_id.as_deref().unwrap_or(&self.alignment_id)
    }

    /// Whether the description line writes the title of another Bioseq
    /// ([`ParsedSubject::set_described_as`]).
    pub fn described_by_other(&self) -> bool {
        self.described_other.is_some()
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:4075-4093
    /// Whether the Bioseq whose title the description line writes is a protein: that of
    /// [`ParsedSubject::set_described_as`], else this record's own
    /// ([`ParsedSubject::bioseq_protein`] of `protein`, the database's).
    pub fn description_protein(&self, protein: bool) -> bool {
        self.described_other
            .as_deref()
            .unwrap_or(self)
            .bioseq_protein(protein)
    }

    /// The record whose title the description line writes ([`ParsedSubject::described_by`]): this
    /// one, or its view by the described line.
    fn described_record(&self) -> std::borrow::Cow<'_, ParsedSubject> {
        if let Some(record) = self.described_other.as_deref() {
            return std::borrow::Cow::Borrowed(record);
        }
        if self.described == self.target {
            return std::borrow::Cow::Borrowed(self);
        }
        match Self::shown_by(self, self.described as usize, self) {
            Ok(record) => std::borrow::Cow::Owned(record),
            Err(_) => std::borrow::Cow::Borrowed(self),
        }
    }

    /// The sequence of the database whose Bioseq this record is (`in_database`; the holder of a
    /// record of [`ParsedSubject::shown_by`]), `None` for a `-subject` record: its length is the
    /// subject's `slen` (`report::shown_bioseq`).
    pub fn database_sequence(&self) -> Option<DbSequence> {
        self.sequence
    }

    /// Whether the header of this sequence was read with a UTF8String, whose load NCBI posts a
    /// warning at (`common::database::HeaderReader::note_utf8`).
    pub fn header_utf8(&self) -> bool {
        self.set.utf8
    }

    /// This record of a Bioseq of a request (`of_record`) with the titles that NCBI generates of
    /// the whole Bioseq (`titles`), which `bioseq_title` gives.
    pub fn with_bioseq_titles(mut self, titles: crate::report::defline::BioseqTitles) -> Self {
        self.titles = Some(titles);
        self
    }

    /// The titles that NCBI generates of the whole Bioseq of this record (`with_bioseq_titles`);
    /// `None` for a database sequence and a record from FASTA.
    pub fn bioseq_titles(&self) -> Option<&crate::report::defline::BioseqTitles> {
        self.titles.as_ref()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:458-466
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:257-264
    /// The `-subject` record with the ids `ids` and the FASTA title `title` under
    /// `-parse_deflines`, as one definition line: its Bioseq has no Blast-def-line user object, so
    /// its titles are generated and `stitle` and `salltitles` are `N/A`, and NCBI's scope holds
    /// it, so it is always found.
    pub fn of_record(
        ids: &crate::blastinput::fasta_reader::believed::BelievedIds,
        title: &[u8],
    ) -> Self {
        Self {
            set: DeflineSet {
                deflines: vec![BlastDefline {
                    title: (!title.is_empty()).then(|| title.to_vec()),
                    ids: ids.ids.clone(),
                    ..BlastDefline::default()
                }],
                utf8: false,
            },
            alignment_id: ids.best.clone(),
            target: 0,
            described: 0,
            described_other: None,
            described_id: None,
            molecule: None,
            unfetchable: false,
            resolution: ScopeResolution::default(),
            scope_finds_none: false,
            own_build: OwnBuild::Built,
            sequence: None,
            show_gis: false,
            source: SourceTaxname::Unnamed,
            record: Some(RequestRecord {
                local: ids.subject_local(),
                heading: RecordHeading::Bioseq,
            }),
            use_this_seqid: Vec::new(),
            listed_by: ListedBy::Database,
            saccver: std::sync::OnceLock::new(),
            reported_keys: std::sync::OnceLock::new(),
            masks_id: None,
            skipped_id: std::sync::OnceLock::new(),
            titles: None,
            hit: None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1765
    /// This subject as blast_formatter shows it in its hit `hit` of a query (an index of the
    /// query's hits): NCBI joins each Seq-align to the hit of the one before where their own
    /// Seq-ids match, which the ids of the Bioseqs do not decide where a Bioseq is found by several
    /// ids (such as `gb|X|` and `gb|X.3|`, the Bioseq of `gb|X.3|` after `gb|X.2|`'s: one hit).
    /// [`joins_in_hit`] of two such subjects is whether their hits are one.
    pub fn in_hit(&self, hit: u32) -> Self {
        Self {
            hit: Some(std::num::NonZeroU32::MIN.saturating_add(hit)),
            ..self.clone()
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/genbank/dispatcher.cpp:261-266
    /// The subject of a Seq-align id `alignment_id` that no Bioseq of NCBI's scope holds and for
    /// which NCBI asks no server (a local or SRA Seq-id that neither the request nor the database
    /// holds, as in a database rebuilt without it after the search): the scope gets no Bioseq for
    /// it (`scope_finds_none`), so the reports write what they write of an empty Bioseq handle
    /// (`Unknown`, `no longer exists in database...alignment skipped`) from the Seq-align id
    /// alone. Its one definition line holds that id and no title; it is no database sequence.
    pub fn no_bioseq(alignment_id: ParsedSeqId) -> Self {
        Self {
            set: DeflineSet {
                deflines: vec![BlastDefline {
                    ids: vec![alignment_id.clone()],
                    ..BlastDefline::default()
                }],
                utf8: false,
            },
            alignment_id,
            target: 0,
            described: 0,
            described_other: None,
            described_id: None,
            molecule: None,
            unfetchable: false,
            resolution: ScopeResolution::default(),
            scope_finds_none: true,
            own_build: OwnBuild::Built,
            sequence: None,
            show_gis: false,
            source: SourceTaxname::Unnamed,
            record: None,
            use_this_seqid: Vec::new(),
            listed_by: ListedBy::Database,
            saccver: std::sync::OnceLock::new(),
            reported_keys: std::sync::OnceLock::new(),
            masks_id: None,
            skipped_id: std::sync::OnceLock::new(),
            titles: None,
            hit: None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:482-498
    /// Whether the outfmt 0, XML and archive reports show this `-subject` record as one read
    /// without `-parse_deflines` (a local id `Subject_N`, `BelievedIds::subject_local`); its
    /// `sall*` are still its own ids (`s_ReplaceLocalId` keeps a local id with `parse_local`).
    pub fn shown_as_record(&self) -> bool {
        self.record.is_some_and(|record| record.local)
    }

    /// Marks this record as one whose Bioseq holds binary definition lines
    /// (`Bioseq::binary_deflines`), which decides its heading (`heading_of_bioseq`). `own_title`:
    /// whether the title of every line is this record's own; else its heading generates the title
    /// (`heading_generates`), and the caller writes only lines that show it.
    pub fn set_binary_lines(&mut self, own_title: bool) {
        if let Some(record) = &mut self.record {
            record.heading = if own_title {
                RecordHeading::LinesOwnTitle
            } else {
                RecordHeading::Lines
            };
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2299-2310, 2368-2377
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1195-1263
    /// Whether `x_PrintDefLine` writes this subject's heading by its branch of a Bioseq without
    /// Blast-def-lines (`bdl.empty()`): a `-subject` record (`of_record`) whose Bioseq holds no
    /// binary definition lines (`set_binary_lines`). `CSeqDB::ExtractBlastDefline` returns those
    /// that a request Bioseq holds, so the heading of one that holds them takes the branch of the
    /// Blast-def-lines, as a database sequence's does (`heading`). LOSAT's line of such a record
    /// is still the Bioseq's own ids and title, not those of its binary lines
    /// (blast_formatter's `OwnLines` refuses the lines whose bytes are others).
    pub fn heading_of_bioseq(&self) -> bool {
        self.record
            .is_some_and(|record| record.heading == RecordHeading::Bioseq)
    }

    /// LOSAT's refusal of this `-subject` record (`of_record`) for `reason`, which names the
    /// record by its description id (`description_start`) and `program`.
    pub fn record_refusal(&self, reason: &str, program: &str) -> anyhow::Error {
        anyhow::anyhow!(
            "the subject record {} {reason}, which is not supported by LOSAT's {program}",
            String::from_utf8_lossy(&self.description_start()).trim_end()
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393-416
    // NCBI's data loader serves the Bioseq of the first OID that `SeqidToOid` gives for the
    // Seq-align id (`seqdb::lookup::SeqidLookup::seqid_to_oid`), and only where one of that
    // sequence's ids compares equal to it: a version 5 database finds `gb|X|` under the key `X`,
    // which makeblastdb also writes for `gb|X.1|`, and `gb|X.1|` compares equal to `gb|X|` and
    // to `emb|X.1|`. NCBI 2.17.0 then writes the other sequence's names and counts the
    // alignment's identities against its letters (outfmt 6 `AAA00001.1 100.000 ... 0` for the
    // subject `gb|AAA00001|` of 99.561 % identity), or, for `lcl|X` after `gb|X.1|`, finds no
    // Bioseq and stops with a CCoreException in outfmt 6 (probe of line DBID N1,
    // `blastdb-ids-20261021/R/accoid/p1`; version 4 alike).
    /// The subject as NCBI's formatters find it again: `found` is what NCBI's lookup of the
    /// Seq-align id in the database finds where that is not this sequence (another one or
    /// none), which the formats that read the subject's Bioseq refuse (`fetched`).
    #[cfg(test)]
    pub fn found_instead(mut self, found: Option<FoundInstead>) -> Self {
        self.resolution.found = found;
        self
    }

    /// The subject with `resolution`, what NCBI's lookup of the Seq-align id gives
    /// ([`ScopeResolution`]; `common::database::HeaderReader::resolution`).
    pub fn resolved(mut self, resolution: ScopeResolution) -> Self {
        self.resolution = resolution;
        self
    }

    /// The subject whose lookup gives the sequence `other` first (another sequence, or a copy of
    /// its record that the reports show as the subject: `ScopeResolution::gives`).
    #[cfg(test)]
    pub fn lookup_gives(mut self, other: Option<DbSequence>) -> Self {
        self.resolution.gives = other;
        self
    }

    /// The subject with `holders`, the other sequences that NCBI's places may give for the
    /// Seq-align id after an API call before this one, listed from the database
    /// ([`ScopeHolders`]).
    #[cfg(test)]
    pub fn unrecorded_holders(mut self, holders: ScopeHolders) -> Self {
        self.resolution.unrecorded = holders;
        self
    }

    /// The subject as the sequence `sequence` of its database, by which the run's loads name it
    /// ([`ScopeWalk`]).
    pub fn in_database(mut self, sequence: DbSequence) -> Self {
        self.sequence = Some(sequence);
        self
    }

    /// Whether `sequence` is what a load of this subject by its Seq-align id gives wherever the
    /// load finds it: the subject itself or the sequence that its lookup gives first (a copy of
    /// its record, the holder whose record the writers write, [`ParsedSubject::lookup_gives_holder`],
    /// or another one whose refusal is the lookup's, `FoundInstead::Sequence`).
    fn mine(&self, sequence: DbSequence) -> bool {
        self.sequence == Some(sequence) || self.resolution.gives == Some(sequence)
    }

    /// Whether a blob of `sequence` is this subject's own record as NCBI's load gives it, the
    /// one predicate of [`ScopeWalk`]'s paths: [`ParsedSubject::mine`] but for the holder that
    /// its lookup gives ([`ParsedSubject::lookup_gives_holder`]), whose blob registers and shows
    /// its own lines (`ScopeWalk::holder_keys`; review hr2br of line DBID hr-2a, H1). The
    /// subject's own record is `HitLoad::Loaded` (or refused by the lookup's answer); another
    /// sequence's is a holder, by the line of a load by the Seq-align id's handle. Two paths
    /// keep `mine` on purpose (review 2 of line DBID hr-2a phase B, L2): the scope's match by a
    /// failed prefetch's load alone (`ScopeWalk::resolve`), which takes the scope's answer only
    /// where the loader's is the same answer, line included, so the lookup's holder is checked
    /// there too; and the batch-set note of the subjects whose order LOSAT cannot list
    /// (`HitLoads::unordered`), where `own` would count the lookup's holder among the other sequences that
    /// hold the id and refuse an order that the lookup decides (the holder is the subject's
    /// answer by the same line whichever place gives it).
    fn own(&self, sequence: DbSequence) -> bool {
        self.mine(sequence) && !self.lookup_gives_holder(sequence)
    }

    /// The keys of `sequence` where it is the holder that the lookup of the Seq-align id gives
    /// ([`ParsedSubject::lookup_gives_holder`]): the lookup's (`ScopeResolution::gives_keys`).
    fn lookup_holder_keys(&self, sequence: DbSequence) -> Option<std::sync::Arc<BlobKeys>> {
        self.lookup_gives_holder(sequence)
            .then(|| self.resolution.gives_keys.clone())
            .flatten()
    }

    /// Whether the lookup of the Seq-align id gives `sequence` first, another database sequence
    /// whose record differs and whose Bioseq holds the id (`FoundInstead::Sequence`,
    /// `GivenBuild::Bioseq`): the holder whose record NCBI's formatters write
    /// for the subject ([`ScopeWalk::answer`]), whose letters psiblast's PSSM reads
    /// (`common::database::scope_bioseq`).
    pub fn lookup_gives_holder(&self, sequence: DbSequence) -> bool {
        self.resolution.gives == Some(sequence)
            && matches!(self.resolution.found, Some(FoundInstead::Sequence(_)))
            && self.resolution.gives_build == GivenBuild::Bioseq
    }

    /// The other sequence that the lookup of the Seq-align id gives first, whose header NCBI's
    /// load of this subject reads instead of the subject's own (`x_GetOid`'s `GetSeqIDs`, cited at
    /// `common::database::LoadedRecords`), and whether the load keeps its blob: a copy of this record
    /// or a holder ([`ParsedSubject::lookup_gives_holder`]), not a sequence that the loader does
    /// not keep or whose build throws.
    pub fn load_reads_other(&self) -> Option<(DbSequence, bool)> {
        let other = self.resolution.gives?;
        let kept = match self.resolution.found {
            None | Some(FoundInstead::OtherTaxids(_) | FoundInstead::CopyApart(..)) => true,
            _ => self.lookup_gives_holder(other),
        };
        Some((other, kept))
    }

    /// The other sequences of `db`, this subject's database, whose versions the lookup of its
    /// Seq-align id compared (`SeqDb::version_reads`).
    pub fn version_reads(&self, db: &crate::seqdb::SeqDb) -> Vec<u32> {
        self.sequence
            .map_or_else(Vec::new, |own| db.version_reads(own.ordinal()))
    }

    /// The sequence of [`ParsedSubject::lookup_gives_holder`], where the lookup gives one.
    pub fn lookup_holder(&self) -> Option<DbSequence> {
        (self.resolution.gives).filter(|&sequence| self.lookup_gives_holder(sequence))
    }

    /// Whether `sequence`, which NCBI's places give for this subject's Seq-align id, is not what
    /// the lookup gives (step 4 of [`ScopeWalk::load`]): another sequence than this record or the
    /// copy of it that the lookup gives, or this subject's own where the lookup gives another
    /// record, none or a failure, or a sequence whose Bioseq the scope does not get
    /// (`scope_finds_none`). Its blob and letters are then not the lookup's ([`HeldLoad`],
    /// [`HitLoads::read_after`]).
    fn lookup_gives_other_than(&self, sequence: DbSequence) -> bool {
        !self.mine(sequence)
            || self.scope_finds_none
            || (self.sequence == Some(sequence)
                && matches!(
                    self.resolution.found,
                    Some(
                        FoundInstead::Sequence(_)
                            | FoundInstead::Nothing
                            | FoundInstead::Failed(_)
                            | FoundInstead::ThrowsOnId(_)
                    )
                ))
    }

    /// Whether the lookup gives none of this subject's own record for some sequence that is
    /// (`lookup_gives_other_than` of the subject or of a copy that the lookup gives): a place
    /// before the lookup may then give that record (`HitLoad::Placed`, [`HitLoads::note_own`]).
    fn lookup_gives_other_own(&self) -> bool {
        self.scope_finds_none
            || self
                .sequence
                .is_some_and(|own| self.lookup_gives_other_than(own))
    }

    /// Non-allocating reference to the blob that a load of this subject by its own Seq-align id
    /// loads where no place before the lookup answers (step 4 of [`ScopeWalk::load`]).
    fn loaded_blob_ref(&self) -> Option<LoadedBlobRef> {
        use FoundInstead as F;
        if self.bioseq_load_throws() {
            return None;
        }
        match &self.resolution.found {
            Some(F::Failed(_) | F::ThrowsOnId(_) | F::Nothing) => None,
            Some(F::Sequence(_)) => {
                let blob = self.resolution.gives_keys.clone()?;
                let sequence = blob.sequence?;
                let line = blob.target;
                Some(LoadedBlobRef::External {
                    blob,
                    sequence,
                    line,
                })
            }
            None | Some(F::OtherTaxids(_) | F::CopyApart(..)) => Some(LoadedBlobRef::Own {
                sequence: self.resolution.gives.or(self.sequence)?,
                line: self.target as usize,
            }),
        }
    }

    /// Exact handles of every Seq-id of every definition line of this subject, without allocation.
    fn line_handles(&self) -> impl Iterator<Item = HandleKey> + '_ {
        self.set
            .deflines
            .iter()
            .flat_map(|defline| defline.ids.iter())
            .filter_map(handle_key)
    }

    /// Whether a definition line of this subject holds `handle`, without allocation.
    fn holds_handle(&self, handle: HandleKey) -> bool {
        self.line_handles().any(|held| held == handle)
    }

    /// The exact handle key of this subject's Seq-align id, without allocating `IdKeys`.
    fn id_handle(&self) -> Option<HandleKey> {
        handle_key(&self.alignment_id)
    }

    /// The exact handle key and bulk sort order of this subject's Seq-align id, without
    /// allocating `IdKeys`.
    fn id_handle_order(&self) -> (Option<HandleKey>, u64) {
        (
            handle_key(&self.alignment_id),
            crate::seqid::mask_handle::mask_handle_order(
                crate::seqid::mask_handle::mask_handle_packed(&self.alignment_id),
            ),
        )
    }

    /// Compact flat [`BlobKeys`] for this subject as `sequence`.
    fn blob_keys_as(&self, sequence: DbSequence) -> std::sync::Arc<BlobKeys> {
        std::sync::Arc::new(BlobKeys::of_deflines(
            Some(sequence),
            self.target as usize,
            &self.set.deflines,
        ))
    }

    /// The sequence whose blob a load of `other` by its own Seq-align id loads
    /// ([`ParsedSubject::loaded_blob_ref`]) where that blob registers the handle of this subject's
    /// Seq-align id (`RegisterIds`: a line of it holds an id of that handle; any blob where the id
    /// has no handle that a function can know, `id_handle_unknown`): the loads before the stop of
    /// a prefetch (`common::database::stop_lookup_unsure`).
    pub fn registered_by(&self, other: &ParsedSubject) -> Option<DbSequence> {
        let blob = other.loaded_blob_ref()?;
        let sequence = blob.sequence();
        match self.id_handle() {
            Some(handle) => match blob {
                LoadedBlobRef::Own { .. } => other.holds_handle(handle).then_some(sequence),
                LoadedBlobRef::External { blob, .. } => blob.registers(handle).then_some(sequence),
            },
            None => Some(sequence),
        }
    }

    /// Whether this subject's Seq-align id has no `CSeq_id_Handle` key that LOSAT knows
    /// (`seqid::mask_handle::mask_handle_key`: a giim id, or a Textseq-id with neither accession
    /// nor name), so that the stop of a prefetch takes any load for one that may register it.
    pub fn id_handle_unknown(&self) -> bool {
        self.id_handle().is_none()
    }

    /// The other sequences that NCBI's places may give for this subject's Seq-align id after the
    /// calls of the run before, of which LOSAT has no record ([`ScopeHolders`]; tests).
    #[cfg(test)]
    pub fn unrecorded(&self) -> &ScopeHolders {
        &self.resolution.unrecorded
    }

    /// The other sequences that, in an API call after the first, the data loader may give for
    /// this subject's Seq-align id from the calls before ([`ScopeHolders::loader`]), or why LOSAT
    /// cannot list them.
    pub fn unrecorded_loader(&self) -> Result<&[DbSequence], &str> {
        match &self.resolution.unrecorded.loader {
            Holders::Listed(holders) => Ok(holders),
            Holders::Unknown(why) => Err(why),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:46-73
    /// The keys of the sequence `sequence`, whose definition lines are `set`, as a load by this
    /// subject's Seq-align id loads it ([`ScopeResolution::gives_keys`]): its Bioseq is made by
    /// the line that NCBI's data loader builds it of for the id of that id's handle
    /// (`DeflineSet::bioseq_defline` of `loader_id`, as `common::database::scope_bioseq` reads it;
    /// the first line where none holds it).
    pub fn shown_keys(
        &self,
        set: &crate::seqid::DeflineSet,
        sequence: DbSequence,
    ) -> std::sync::Arc<BlobKeys> {
        let target = set.bioseq_defline(&self.loader_id()).unwrap_or(0);
        std::sync::Arc::new(BlobKeys::of_deflines(Some(sequence), target, &set.deflines))
    }

    /// The keys of the Seq-align id by which NCBI's places find a sequence for it ([`IdKeys`]).
    pub fn id_keys(&self) -> IdKeys {
        IdKeys::of(&self.alignment_id)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
    /// The keys of the display id ([`ParsedSubject::display_id`]) where its handle is not the
    /// Seq-align id's: the description table (outfmt 0 to 4) looks the title up again by it in
    /// NCBI's places ([`ScopeWalk::display`]), which can give another sequence's Bioseq (probe
    /// `R/hr/bin/hr1open.py` D.ab: two records with other GIs and one accession). `None` where
    /// that lookup is the Seq-align id's own.
    pub fn display_keys(&self) -> Option<IdKeys> {
        self.display_other_id().map(IdKeys::of)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
    /// The display id ([`ParsedSubject::display_id`]) where its handle is not the Seq-align id's,
    /// as [`ParsedSubject::display_keys`] has it, without the keys (`None` where the second lookup
    /// is the Seq-align id's own).
    pub fn display_other_id(&self) -> Option<&ParsedSeqId> {
        if self.lists_description() {
            return line_other_id(self.display_defline()?.0, self.described_id());
        }
        self.display_other_id_for(&self.alignment_id)
    }

    /// [`ParsedSubject::display_other_id`] of a hit of this Bioseq whose Seq-align id is `id`.
    pub fn display_other_id_for(&self, id: &ParsedSeqId) -> Option<&ParsedSeqId> {
        display_other_id_of(&self.set, id)
    }

    /// [`ParsedSubject::display_other_id`] of the record of the definition lines `set` in this
    /// one's place, which a load can give for the Seq-align id
    /// (`DescribedHolders::shown_beside` of `algorithm::blastp`).
    pub fn display_other_id_in<'a>(
        &self,
        set: &'a crate::seqid::DeflineSet,
    ) -> Option<&'a ParsedSeqId> {
        display_other_id_of(set, &self.alignment_id)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
    /// This record as the load of its display id gives it, where that is another lookup than the
    /// Seq-align id's ([`ParsedSubject::display_other_id`]): asked for by that id, and viewed by
    /// the first line that holds it (`GetBioseq`'s).
    pub fn by_display_id(&self) -> Option<Self> {
        let id = self.display_other_id()?.clone();
        let line = self.set.bioseq_defline(&loader_seq_id(&id))?;
        let asked = Self {
            alignment_id: id,
            ..self.clone()
        };
        Self::shown_by(self, line, &asked).ok()
    }

    /// Whether NCBI's scope finds the Bioseq of this record (its line's ids) by `id`.
    pub(crate) fn found_by(&self, id: &ParsedSeqId) -> crate::seqid::relation::LoadedFind {
        crate::seqid::relation::loaded_find(
            &self.bioseq_defline().ids,
            || self.set.ids(),
            id,
            crate::seqid::relation::NameBlockers::Unknown,
        )
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:411-451 (cited at
    // `algorithm::psiblast::pssm::input_msa`)
    /// The reason of LOSAT's refusal of psiblast's PSSM read of this subject where NCBI's places
    /// give its Seq-align id another sequence (`shown`, [`ScopeWalk`]), whose letters the read
    /// takes for it (where they reach the end of an included Seq-align's range,
    /// `ListedTitles::pssm_holds` of BLASTP). Not the words of a report that shows the
    /// holder (`shown_reason`): the PSSM reads by the id, also beyond `-max_target_seqs` and in
    /// the formats that show no subject (review 5 of line DBID pfoff-4, L1).
    pub fn pssm_held_reason(&self, shown: ShownInstead) -> String {
        let id = String::from_utf8_lossy(&self.alignment_fasta()).into_owned();
        let failing = if self.lookup_throws().is_some() {
            "whose lookup in the database fails, and "
        } else {
            ""
        };
        match (shown.holder(), shown.by()) {
            (Some(other), ShownBy::Holder) => format!(
                "has the Seq-align id {id}, {failing}which database sequence {other} also holds: psiblast's PSSM reads the subject by that id (also beyond -max_target_seqs), and NCBI BLAST+ 2.17.0 takes that sequence's letters for it"
            ),
            (Some(other), ShownBy::Weak) => format!(
                "has the Seq-align id {id}, {failing}which can match an id of database sequence {other} weakly (an accession with a version for one without, a name with or without an accession, a pir or prf accession as a name): psiblast's PSSM reads the subject by that id (also beyond -max_target_seqs), and NCBI BLAST+ 2.17.0 takes that sequence's letters for it"
            ),
            _ => {
                let why = self.shown_unknown(shown);
                format!(
                    "has the Seq-align id {id}, {failing}for which LOSAT cannot list {why}: psiblast's PSSM reads the subject by that id (also beyond -max_target_seqs), and where such a sequence was loaded before, NCBI BLAST+ 2.17.0 takes its letters for it"
                )
            }
        }
    }

    /// What LOSAT cannot tell of a sequence that NCBI's places may give for the Seq-align id
    /// (`shown`, where [`ShownBy::Order`] or [`ShownBy::Calls`] gives no holder or an order LOSAT
    /// does not know): the words of its refusal.
    fn shown_unknown(&self, shown: ShownInstead) -> String {
        match shown.by() {
            ShownBy::Calls => self
                .resolution
                .unrecorded
                .loader
                .unknown()
                .or(self.resolution.unrecorded.scope.unknown())
                .map_or_else(
                    || "the sequences that the calls of the run before loaded".to_owned(),
                    str::to_owned,
                ),
            ShownBy::Order | ShownBy::Holder | ShownBy::Weak | ShownBy::Display => match shown.holder().or(shown.named()) {
                Some(other) => format!(
                    "whether database sequence {other}, which also holds it, is loaded before it (an order of NCBI BLAST+'s loads that their Seq-ids do not decide)"
                ),
                None => "the sequences that hold it, as NCBI BLAST+ loads them in an order that their Seq-ids do not decide".to_owned(),
            },
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393-406
    /// The subject with `other`, the record whose header the lookup of the Seq-align id reads
    /// first where it holds a UTF8String where a VisibleString is expected (its version check of
    /// an accession, whose candidate no OID of the database need name, or the sequence it gives
    /// first where that is another one;
    /// `common::database::HeaderReader`): NCBI's data loader reads that header (`x_GetOid`'s
    /// `GetSeqIDs` of the first OID) wherever its scope resolves the id, and posts the warning
    /// there where the run has not (probe of line RG item T5d fix 3): the load of the id in LOSAT's
    /// model of the loads (`common::database::load_read_texts`: a batch's prefetch, a report that
    /// reads its subjects one by one, psiblast's PSSM).
    #[cfg(test)]
    pub fn scope_utf8(mut self, other: Option<crate::seqdb::VolumeRecord>) -> Self {
        self.resolution.utf8 = other;
        self
    }

    /// `scope_utf8`: the other record whose header NCBI reads with its warning where it
    /// resolves this subject's Seq-align id.
    pub fn scope_utf8_read(&self) -> Option<crate::seqdb::VolumeRecord> {
        self.resolution.utf8
    }

    /// Whether NCBI's formatters find no Bioseq by the Seq-align id whatever its lookup gives
    /// (see `new`), so that no lookup is needed. The search programs ask
    /// `common::database::scope_bioseq`, which looks it up first; blast_formatter's tabular
    /// formats refuse such a subject.
    pub fn unfetchable(&self) -> bool {
        self.unfetchable
    }

    /// Whether NCBI's scope gets no Bioseq for the Seq-align id although the lookup gives this
    /// sequence (`handle_lookup`): the Bioseq handle that the formatters get is empty, and each
    /// format writes the `catch` of its read, or skips the subject, as NCBI does (outfmt 0
    /// `Unknown` and `no longer exists in database`, XML `Unknown`, the tabular rows of a failed
    /// lookup, `LookupFailure::empty_handle`); the prefetch and psiblast's PSSM read nothing.
    pub fn scope_finds_none(&self) -> bool {
        self.scope_finds_none
    }

    /// Whether the lookup of the Seq-align id gives another database sequence first whose
    /// Bioseq NCBI's scope does not get for that id (`FoundInstead::Sequence`,
    /// `GivenBuild::Null`, which `common::database` sets from that sequence's definition lines,
    /// never `GivenBuild::Unread`: `pdb|1ABC|` of `pdb|1ABC|AB`, line RG-KB item 12i): the Bioseq
    /// handle that the formatters get is empty, as with `scope_finds_none` ([`Self::empty_handle`]),
    /// while the loads read that sequence's blob (its header, its taxids).
    pub fn scope_finds_none_of_other(&self) -> bool {
        matches!(self.resolution.found, Some(FoundInstead::Sequence(_)))
            && matches!(
                self.resolution.gives_build,
                GivenBuild::Null(_) | GivenBuild::Registered(_)
            )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
    /// Whether the Bioseq handle that NCBI's formatters get for the Seq-align id is empty: the
    /// scope gets no Bioseq for the id where the lookup gives this sequence (`scope_finds_none`,
    /// line RG-KB item 12) or another one first (`scope_finds_none_of_other`: `pdb|1ABC|` after
    /// `pdb|1ABC|A`, line DBID item pdbblank, which supersedes the refusal of line RG-KB item 12i,
    /// KB-12i-2 and KB-12i-c-1). The formatters cannot tell the two apart, so every format writer
    /// asks this one predicate and writes the `catch` of its read, or skips the subject, as NCBI
    /// does (outfmt 0 `Unknown` and `no longer exists in database`, XML `Unknown`, the tabular
    /// rows of a failed lookup, `LookupFailure::empty_handle`, the organism report leaves its
    /// HSPs out); the lengths that NCBI reads without the Bioseq are the lookup's
    /// ([`Self::read_length`]). What is loaded differs, and the load side asks the two apart.
    /// This is the lookup's answer: where an earlier load of the run holds the sequence, the load
    /// gives its Bioseq ([`ScopeWalk::answer`]), and the writers get that record
    /// ([`Self::shown_by`] of the sequence itself, which has no lookup), whose handle is not empty.
    pub fn empty_handle(&self) -> bool {
        self.scope_finds_none || self.scope_finds_none_of_other()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
    /// Whether the handle is empty ([`Self::empty_handle`]) only because the lookup gives another
    /// sequence first: a load of this sequence for another subject's id registers every id of its
    /// lines (`RegisterIds`), and the data loader then gives this sequence for the Seq-align id
    /// before any lookup (`x_GetOid`). Not where the scope gets no Bioseq of this sequence itself
    /// for the id (`scope_finds_none`), whichever place gives it.
    fn empty_handle_by_lookup_alone(&self) -> bool {
        self.scope_finds_none_of_other() && !self.scope_finds_none
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
    /// This subject as a load reads it where NCBI's places give its own record for the Seq-align
    /// id before any lookup (`HitLoad::Shown` of the sequence itself, [`ScopeWalk::answer`];
    /// `x_GetOid` returns the registered sequence): the same record without the lookup's answer, so
    /// that the load reads no other sequence's header or taxids
    /// (`common::database::batch_prefetch`).
    pub fn loaded_as_itself(&self) -> Self {
        Self {
            resolution: ScopeResolution::default(),
            ..self.clone()
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319, 379-396
    /// This subject where the data loader holds the sequence `holder` for its Seq-align id from an
    /// earlier load, and the scope does not find the id in the Bioseq of that blob
    /// ([`NO_BIOSEQ`]): the record of an empty handle ([`Self::empty_handle`]), as where the
    /// lookup itself gives such a sequence. `length`: that of the sequence that the lookup gives,
    /// which `GetSequenceLength` asks (it does not read `m_Ids`).
    pub fn emptied_by(&self, holder: DbSequence, length: usize) -> Self {
        Self {
            resolution: ScopeResolution {
                found: Some(FoundInstead::Sequence(holder)),
                gives: Some(holder),
                gives_build: GivenBuild::Registered(length),
                ..ScopeResolution::default()
            },
            ..self.clone()
        }
    }

    /// Whether the lookup of the Seq-align id gives a sequence (this one, a copy of it or another
    /// one), whose length `GetSequenceLength` reads.
    pub fn lookup_gives_sequence(&self) -> bool {
        !matches!(
            self.resolution.found,
            Some(FoundInstead::Nothing | FoundInstead::Failed(_) | FoundInstead::ThrowsOnId(_))
        )
    }

    /// LOSAT's words for why the handle is empty (`empty_handle`), after the Seq-align id in a
    /// refusal at a row where NCBI has no result (`report::tabular::failed_database_subject`).
    pub fn empty_handle_cause(&self) -> String {
        match &self.resolution.found {
            Some(FoundInstead::Sequence(other)) if self.scope_finds_none_of_other() => {
                if matches!(self.resolution.gives_build, GivenBuild::Registered(_)) {
                    return registered_cause(*other);
                }
                format!("by which NCBI BLAST+'s lookup gives database sequence {other} first, {NO_BIOSEQ_OF_ID}")
            }
            _ => "by which NCBI BLAST+'s scope gets no Bioseq (its data loader looks up the id with the PDB chain of the id's handle, which no stored id holds)".to_owned(),
        }
    }

    /// The reason of LOSAT's refusal of this subject where the lookup of its Seq-align id gives
    /// the database sequence `other` first, whose Bioseq NCBI's scope gets for that id or not by
    /// the Seq-id handles of the rest of the run (`GivenBuild::Unsure`,
    /// `seqid::relation::LoadedFind::Unsure`; line RG-KB item 12i-c).
    pub fn scope_unsure_reason(&self, other: DbSequence) -> String {
        format!(
            "has the Seq-align id {}, by which NCBI BLAST+'s lookup gives database sequence {other} first, {}",
            String::from_utf8_lossy(&self.alignment_fasta()),
            crate::seqid::relation::UNSURE_FIND
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1576-1589
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:886-892
    /// Whether the outfmt 0 to 4 description line of the subject prints a GI that nothing set:
    /// with an empty Bioseq handle (`empty_handle`) NCBI's description info keeps the GI it
    /// was allocated with, which `-show_gis` prints when it is positive (a different number in
    /// each run; probe `probe_gis` of line RG-KB item 12).
    pub fn description_gi_unset(&self) -> bool {
        self.empty_handle() && self.show_gis
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1355
    /// Whether NCBI's load of the Seq-align id gets a sequence whose Bioseq's build
    /// (`CSeqDBVol::GetBioseq`) then throws `crate::seqdb::NO_TARGET_IN_HEADERS` (line DBID
    /// pfoff-9): this record, or a copy of it, that the lookup finds (`own_build` not superseded
    /// by a `SeqidToOid` failure, miss, or another sequence), or another sequence that the lookup
    /// gives first and the data loader keeps (`GivenBuild::Throws`; review 2 of
    /// pfoff-9, M1). The load throws the same exception at the same place either way, so every
    /// format answers it alike: the batch's prefetch stops (`prefetch_stops`), and where the
    /// prefetch is off each format writes its catch, goes on or stops (`lookup_throws`).
    /// `GetSequenceLength` still succeeds on the OID without calling `GetBioseq`
    /// (`thrown_length`).
    pub fn bioseq_load_throws(&self) -> bool {
        self.build_throws(self.resolution.found.as_ref())
    }

    /// [`ParsedSubject::bioseq_load_throws`] where the lookup finds `found` (`None` where a place
    /// before the lookup gives the subject's own record, `HitLoad::Placed`: its own build).
    fn build_throws(&self, found: Option<&FoundInstead>) -> bool {
        match found {
            None | Some(FoundInstead::OtherTaxids(_) | FoundInstead::CopyApart(..)) => {
                self.own_build.throws()
            }
            Some(FoundInstead::Sequence(_)) => {
                self.resolution.gives_build.thrown_length().is_some()
            }
            Some(FoundInstead::Nothing | FoundInstead::Failed(_) | FoundInstead::ThrowsOnId(_)) => {
                false
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    /// The length that NCBI writes after its `catch` of the load of this subject (`lookup_throws`)
    /// where a format reads it (`sequence::GetLength`: the tabular `slen`, the `len` of outfmt 13
    /// to 16), `own` being the subject's own length and `domain` the length that the domain
    /// database's loader reads for the Seq-align id ([`ParsedSubject::caught_length`]): where the
    /// throw keeps the length (`throw_keeps_length`), the one that NCBI's scope reads without
    /// the Bioseq (`caught_length`, else `own`); 0 where the lookup itself throws (the length is
    /// not set).
    pub fn thrown_length(&self, own: usize, domain: Option<usize>) -> usize {
        if self.throw_keeps_length() {
            self.caught_length(domain).unwrap_or(own)
        } else {
            0
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    /// The length that NCBI's `GetSequenceLength` reads by the Seq-align id without the Bioseq
    /// in a scope without a domain database (the tabular `slen` of a row that loads nothing else
    /// of the subject), `own` being the subject's own length: [`ParsedSubject::caught_length`],
    /// else `own`.
    pub fn read_length(&self, own: usize) -> usize {
        self.caught_length(None).unwrap_or(own)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2945-2961
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    /// The length that NCBI's scope reads by the Seq-align id where it holds no Bioseq for it
    /// (`GetSequenceLength`, which asks its data loaders in their order), other than the
    /// subject's own: that of the domain database of deltablast's `-show_domain_hits`, whose
    /// loader the scope asks before `-db`'s, where its lookup gives a sequence for the id
    /// (`domain`: `query_bioseq::CaughtLength`, the one reader of it), else that of `-db`'s
    /// lookup where it gives another sequence whose Bioseq's build throws or whose Bioseq the
    /// scope does not get for the id ([`ParsedSubject::given_length`]); `None` where the scope
    /// reads the subject's own. The one rule of the tabular `slen` and the outfmt 13 to 16 `len`
    /// of an empty handle ([`ParsedSubject::empty_handle`]) and after the `catch` of a load
    /// ([`ParsedSubject::thrown_length`], `blast_xml::SubjectNames::of_caught_load`) and of the
    /// `slen` of a row that loads nothing else of the subject ([`ParsedSubject::read_length`]).
    pub fn caught_length(&self, domain: Option<usize>) -> Option<usize> {
        domain.or_else(|| self.given_length())
    }

    /// The length of the sequence that NCBI's lookup of the Seq-align id gives where that is
    /// another sequence whose Bioseq's build throws (`GivenBuild::Throws`) or whose Bioseq the
    /// scope does not get for the id (`GivenBuild::Null`, `scope_finds_none_of_other`), which
    /// NCBI writes in place of this record's own where it reads the length without the Bioseq
    /// ([`ParsedSubject::thrown_length`], [`ParsedSubject::read_length`]; the `Hit` of XML2 and
    /// JSON, `blast_xml::SubjectNames::of_thrown` and `of_parsed`: probe pv4 of line DBID item
    /// pdbblank, `len` 320 of `pdb|1ABC|A` for the 300 letters of `pdb|1ABC|`). `None` for every
    /// other subject.
    pub fn given_length(&self) -> Option<usize> {
        match self.resolution.found {
            Some(FoundInstead::Sequence(_)) => self.resolution.gives_build.read_length(),
            _ => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
    /// The sequence that NCBI's lookup gives where the build of its Bioseq then throws
    /// (`bioseq_load_throws`): `x_GetOid` adds the id's handle to `m_Ids` with it before the
    /// build, so a later load by the handle finds it and throws again ([`ScopeWalk`]).
    fn throwing_blob(&self) -> Option<DbSequence> {
        self.bioseq_load_throws()
            .then(|| self.resolution.gives.or(self.sequence))
            .flatten()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1355
    /// Whether a load by this subject's Seq-align id throws as the load that NCBI's lookup makes
    /// where the data loader's `m_Ids` gives `sequence` for the id's handle without the lookup (a
    /// sequence whose load registered it, `RegisterIds`, or a load by the id whose build threw,
    /// `throwing_blob`): the lookup's load is one whose Bioseq's build throws
    /// (`bioseq_load_throws`), and `sequence` is the sequence that the lookup gives
    /// (`throwing_blob`: this record, a copy of it that the lookup gives first, or another
    /// sequence, `FoundInstead::Sequence`), or this record where its own build throws
    /// (`own_build`). `x_GetOid` then gives that OID, whose build throws the same exception at
    /// the same place, so the batch's prefetch stops the same way without the lookup
    /// (`common::database::stop_lookup_unsure`; review of line DBID pf9b, M1). Never where the
    /// lookup itself fails on a file (`FoundInstead::Failed`): a sequence that `m_Ids` holds for
    /// the handle spares that lookup.
    pub fn throws_alike_from(&self, sequence: DbSequence) -> bool {
        self.bioseq_load_throws()
            && (self.throwing_blob() == Some(sequence)
                || (self.own_build.throws() && self.sequence == Some(sequence)))
    }

    /// Whether NCBI's load of the Seq-align id by the loader throws, whatever the cause and
    /// whether LOSAT knows the exception (`lookup_throws`): the lookup fails on a file or throws
    /// on the id (`FoundInstead::Failed`, `FoundInstead::ThrowsOnId`), or it gives a sequence
    /// whose Bioseq build throws (this record or another, `bioseq_load_throws`). The one test of
    /// the walk's places ([`ScopeWalk`]: `Resolved::Throws`, no blob).
    pub fn load_throws_by_id(&self) -> bool {
        matches!(
            self.resolution.found,
            Some(FoundInstead::Failed(_) | FoundInstead::ThrowsOnId(_))
        ) || self.bioseq_load_throws()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2945-2961
    /// Whether NCBI's scope still reads a length by this subject's Seq-align id
    /// (`GetSequenceLength`, of its data loaders in their order) where the load by the id throws:
    /// only the Bioseq's build throws ([`ParsedSubject::bioseq_load_throws`]), or `-db`'s lookup
    /// throws and deltablast's domain database, asked first, gives a length for the id
    /// ([`ParsedSubject::length_by_domain`]). What a report writes and whether it goes on after
    /// the throw follow it (`RunThrow::end`); a lookup's throw else throws again at the length.
    pub fn throw_keeps_length(&self) -> bool {
        self.own_build.domain_length() || self.bioseq_load_throws()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
    /// This subject where NCBI's scope takes the Bioseq of its Seq-align id from deltablast's
    /// domain database (`-show_domain_hits`), whose loader it asks before `-db`'s: `-db`'s load,
    /// which throws ([`ParsedSubject::load_throws_by_id`]), is never made, so nothing of the
    /// subject throws, as for a `-db` sequence whose load gives its own record
    /// (`ListedTitles::note_domain_loads`). The sequence that `-db`'s lookup gives for the id
    /// (`ScopeResolution::gives`) stays with it: a check of the id's other holders knows that one
    /// (`ParsedSubject::mine`), and would refuse the run for it otherwise.
    pub fn loaded_by_domain(&self) -> Self {
        let mut subject = self.clone();
        subject.own_build = OwnBuild::Built;
        subject.resolution.found = None;
        subject.resolution.gives_build = GivenBuild::default();
        subject
    }

    /// This subject where the domain database's loader, asked before `-db`'s
    /// ([`ParsedSubject::loaded_by_domain`]), throws for its Seq-align id, so that the scope asks
    /// no other: its lookup, as `found` says, or, for `None`, the build of the Bioseq that it
    /// gives.
    pub fn thrown_by_domain(&self, found: Option<FoundInstead>) -> Self {
        let mut subject = self.loaded_by_domain();
        subject.own_build = OwnBuild::throwing(found.is_none());
        subject.resolution.found = found;
        subject
    }

    /// This subject, whose load from `-db` throws, where the domain database's lookup of its
    /// Seq-align id gives a sequence that its loader does not serve for the id: the scope asks
    /// `-db`'s loader for the Bioseq, and that throw stays, but takes the length from the domain
    /// database's ([`ParsedSubject::throw_keeps_length`]).
    pub fn length_by_domain(&self) -> Self {
        let mut subject = self.clone();
        subject.own_build = subject.own_build.with_domain_length();
        subject
    }

    /// The reason of LOSAT's refusal where NCBI's build of the Bioseq throws
    /// (`bioseq_load_throws`) and a run's formats refuse it (`refused`: `FormatThrow::Refused`,
    /// such as outfmt 17 or mixed formats with prefetch off), where the lookup finds `found`
    /// ([`ParsedSubject::build_throws`]).
    fn bioseq_load_throws_reason(
        &self,
        found: Option<&FoundInstead>,
        refused: Option<ThrowRefusal>,
    ) -> String {
        let does = match refused {
            Some(refused) => format!("{}; {}", LookupFailure::NCBI_THROWS, refused.words()),
            None => LookupFailure::NCBI_THROWS.to_owned(),
        };
        format!(
            "has the Seq-align id {}, {} ({}; {does})",
            String::from_utf8_lossy(&self.alignment_fasta()),
            self.bioseq_throw_words(found),
            crate::seqdb::NO_TARGET_IN_HEADERS,
        )
    }

    /// LOSAT's words for the load whose Bioseq's build throws (`bioseq_load_throws`), the one
    /// text of every refusal that names it: that of this record, or that of the sequence that the
    /// lookup gives first (`GivenBuild::Throws`), which LOSAT names (review 2 of line
    /// DBID pfoff-9, L1), where the lookup finds `found` ([`ParsedSubject::build_throws`]).
    fn bioseq_throw_words(&self, found: Option<&FoundInstead>) -> std::borrow::Cow<'static, str> {
        match found {
            Some(FoundInstead::Sequence(other)) => format!(
                "by which NCBI BLAST+'s lookup gives database sequence {other}, whose Bioseq load in the database throws"
            )
            .into(),
            _ => "whose Bioseq load in the database throws".into(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:389-411
    /// The Seq-id that NCBI's data loader looks the Seq-align id up as and compares with the ids
    /// of the sequence its lookup gives (`CSeq_id_Handle::GetSeqId` of the id's handle): the
    /// Seq-align id but for a PDB `chain` that the handle normalizes
    /// (`seqid::mask_handle::pdb_handle_seq_id`).
    pub fn loader_id(&self) -> std::borrow::Cow<'_, ParsedSeqId> {
        loader_seq_id(&self.alignment_id)
    }

    /// What NCBI's lookup of the Seq-align id finds where that is not this sequence
    /// (`found_instead`).
    pub fn found(&self) -> Option<&FoundInstead> {
        self.resolution.found.as_ref()
    }

    /// Whether, in an API call after the first, another sequence may hold this subject's
    /// Seq-align id from the calls before, or LOSAT cannot list them ([`ScopeHolders`]).
    pub fn has_unrecorded_holders(&self) -> bool {
        self.resolution.unrecorded.loader.first().is_some()
            || self.resolution.unrecorded.scope.first().is_some()
    }

    /// The definition lines as a set.
    pub(crate) fn defline_set(&self) -> &DeflineSet {
        &self.set
    }

    /// Whether unrecorded-call holders for this subject could not be listed
    /// (`Holders::Unknown`).
    pub fn holders_unknown(&self) -> bool {
        self.resolution.unrecorded.loader.unknown().is_some()
            || self.resolution.unrecorded.scope.unknown().is_some()
    }

    /// Whether the outfmt 0 description line and heading show GIs (`-show_gis`).
    pub fn shows_gis(&self) -> bool {
        self.show_gis
    }

    /// Sets whether the outfmt 0 description line and heading show GIs (`-show_gis`).
    pub fn set_show_gis(&mut self, show_gis: bool) {
        self.show_gis = show_gis;
    }

    /// The subject as the outfmt 0 report of a run with or without `-show_gis` shows it.
    pub fn showing_gis(mut self, show_gis: bool) -> Self {
        self.set_show_gis(show_gis);
        self
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1146-1168
    // A title made from the source (`x_SetTitleFromBioSrc`, of the first source of the Bioseq,
    // whose volume puts the target's taxids first) names the organism only where the taxonomy
    // database gives a name for the taxid; else NCBI writes the title of a Bioseq without one
    // (review 1 of line DBID N1b L1, `blastdb-ids-20261021/R/titlesrc/review1/r2.tsv`).
    // A RefSeq chromosome, mRNA or ncRNA record gets its title from the source too: NCBI's own
    // functions for them make nothing of a database Bioseq (`report::defline::source_title`).
    // The end of a protein title ending in `]` is rewritten from the same name
    // (`x_AdjustProteinTitleSuffix`, `adjusted_title_shown`; probe of line RG T5c).
    /// The subject with the name of its Bioseq's first source (`names` of its taxid,
    /// `first_source_taxid`, asked only where `title_from_taxonomy` or, of a `protein` database,
    /// `adjusted_title_shown`), from which its generated title is made (`source`,
    /// `bioseq_title`). Other subjects ask nothing.
    pub fn with_source(mut self, protein: bool, names: impl FnOnce(i32) -> SourceTaxname) -> Self {
        if self.title_from_taxonomy() || self.adjusted_title_shown(protein) {
            if let Some(taxid) = self.first_source_taxid() {
                self.source = names(taxid);
            }
        }
        self
    }

    /// The taxid of the subject Bioseq's first source where NCBI fetches it by its Seq-align id
    /// (`DeflineSet::first_source_taxid`, the first of `volume_lookups`).
    pub fn first_source_taxid(&self) -> Option<i32> {
        self.set.first_source_taxid(Some(&*self.loader_id()))
    }

    /// The name of the organism of the subject Bioseq's first source (`with_source`).
    pub fn source(&self) -> &SourceTaxname {
        &self.source
    }

    /// The subject as a database with a positive list (`positive_list`,
    /// `SeqDb::has_positive_list`) reports it: its Seq-aligns name the ids of the definition
    /// lines the list keeps. `use_gi` is whether the Seq-align id is a GI.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqinfosrc_aux.cpp:113-150
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1604-1606
    pub fn under_positive_list(mut self, positive_list: bool) -> Self {
        if !positive_list {
            return self;
        }
        let use_gi = self.alignment_id.gi().is_some();
        for id in self.set.ids() {
            let prefix: &[u8] = if use_gi {
                if id.gi().is_none() {
                    continue;
                }
                b"gi:"
            } else {
                if !(id.textseq().is_some_and(|text| text.accession.is_some())
                    || matches!(id, ParsedSeqId::Pdb(_)))
                {
                    continue;
                }
                b"seqid:"
            };
            let mut string = prefix.to_vec();
            crate::seqid::label::content(id, true, &mut string);
            self.use_this_seqid.push(string);
        }
        self
    }

    /// The strings of the Seq-aligns' `use_this_seqid` (`under_positive_list`).
    pub fn use_this_seqid(&self) -> &Vec<Vec<u8>> {
        &self.use_this_seqid
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1961-1974,3166-3204
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1003-1012
    /// This subject as blast_formatter shows it in a hit whose Seq-aligns carry the lists
    /// `heading` (of the one that outfmt 0's heading or the organism report's rows read) and
    /// `description` (of the one that the description line reads), each empty for none; in place
    /// of the database's positive list, which NCBI's formatter does not ask. Two lists that both
    /// have strings are the same (`blast_formatter::pairwise::plan_hit_lists`). Where the
    /// description line's list gives it another display id, the line has the title of the Bioseq
    /// that the second lookup, by that id, gives of this sequence (a query that has the id is the
    /// caller's to set, `set_described_as`).
    pub(crate) fn under_hit_lists<S: AsRef<[u8]>>(&self, heading: &[S], description: &[S]) -> Self {
        let (list, listed_by) = match (heading.is_empty(), description.is_empty()) {
            (_, true) => (heading, ListedBy::Heading),
            (true, false) => (description, ListedBy::Description),
            (false, false) => (heading, ListedBy::HeadingAndDescription),
        };
        let mut listed = Self {
            use_this_seqid: list.iter().map(|text| text.as_ref().to_vec()).collect(),
            listed_by,
            ..self.clone()
        };
        if !listed.describes_id_of(self) {
            listed.described = match listed.display_other_id() {
                // Another id of the loaded Bioseq finds that Bioseq.
                Some(id) if !self.target().ids.contains(id) => (listed.set.bioseq_defline(id))
                    .and_then(|line| u32::try_from(line).ok())
                    .unwrap_or(listed.target),
                _ => listed.target,
            };
            listed.described_other = None;
        }
        listed
    }

    /// Whether the description line shows the same display id as `other`'s, a view of the same
    /// sequence (`under_hit_lists`).
    pub(crate) fn describes_id_of(&self, other: &Self) -> bool {
        let id = |subject: &Self| subject.description_ids().map(|(id, _)| id.clone());
        !self.lists_description() || id(self) == id(other)
    }

    /// The record of the Bioseq of [`ParsedSubject::set_described_as`].
    pub(crate) fn described_as(&self) -> Option<&std::sync::Arc<ParsedSubject>> {
        self.described_other.as_ref()
    }

    /// Whether `use_this_seqid` is the list of the description line.
    fn lists_description(&self) -> bool {
        matches!(
            self.listed_by,
            ListedBy::Description | ListedBy::HeadingAndDescription
        )
    }

    /// Drops the database's positive list, which NCBI's formatter does not ask
    /// (`under_hit_lists` without a list).
    pub(crate) fn drop_positive_list(subject: &mut std::sync::Arc<Self>) {
        if !subject.use_this_seqid.is_empty() {
            let subject = std::sync::Arc::make_mut(subject);
            subject.use_this_seqid = Vec::new();
            subject.listed_by = ListedBy::Heading;
        }
    }

    /// Whether NCBI reads every string of `list` that it asks of the definition lines (else it
    /// throws at one that is no GI: `use_this_seq::shows`).
    pub(crate) fn list_reads<S: AsRef<[u8]>>(&self, list: &[S]) -> bool {
        let lines = &self.set.deflines;
        lines
            .iter()
            .all(|line| crate::report::use_this_seq::shows(list, line).is_some())
    }

    /// `Err` for a subject whose sequence NCBI's formatters cannot find by its Seq-align id
    /// (see `new` and `found_instead`): the formats that read the subject's Bioseq (outfmt 0, 5,
    /// 6, 7, 10, 13 to 16 and SAM, 17) refuse it; the Seq-annots and the archive (8, 9, 11, 12)
    /// write the Seq-align id alone. `taxonomy`: whether a report writes the subject's taxids
    /// or their names (outfmt 13 to 16, the tabular `staxid`, `staxids` and the names), which
    /// alone refuse a sequence found as the same record with other taxids
    /// (`FoundInstead::OtherTaxids`; also where a generated title can be made from them, which
    /// the reports that show it refuse, `generated_title_fetched`). `load`: what the reports'
    /// loads of the subject give (`HitLoads::load`, the one answer of [`ScopeWalk`]): a subject
    /// whose `Hit` throws (`HitLoad::Throws`: its lookup fails on a file with NCBI's exception in
    /// a batch whose prefetch is off, and every format of the run writes it as NCBI does,
    /// `FormatThrow::of_run`: BLAST XML (outfmt 5), the XML2 and JSON documents of outfmt 13 to
    /// 16, the tables of outfmt 6, 7, 10 and 20, the organism report of outfmt 18, the pairwise
    /// reports of outfmt 0 to 4) is not refused for what the lookup finds (it finds nothing: it
    /// throws before any definition line is read), and one that no report loads
    /// (`HitLoad::Unread`: shown only after such a `Hit`, or as a copy of the record in it) is not
    /// refused at all; one for which NCBI's places give another sequence (`HitLoad::Shown`: its
    /// scope's index, its data loader's `m_Ids`, the prefetch's order, whatever the lookup would
    /// give) is refused with the words of that sequence (`shown_reason`: LOSAT does not write
    /// another sequence's record for a subject yet); one whose own record a place before the
    /// lookup gives (`HitLoad::Placed`) is refused only where its Bioseq's build throws or the
    /// formatters do not find it (the lookup's answer is not read); every other subject
    /// (`HitLoad::Loaded`, `HitLoad::Refused`) is refused as above, a lookup that fails on a file
    /// among them (outfmt 17 here, before any byte is written; the reason of a run whose formats
    /// refuse it, `HitLoad::Refused`). A subject whose handle is empty
    /// (`ParsedSubject::empty_handle`) is no refusal: every report writes it.
    pub fn fetched(&self, taxonomy: bool, load: HitLoad) -> Result<(), String> {
        self.fetched_with_scope(BioseqReads { taxonomy }, load, false)
    }

    /// `fetched` with what the reports that read the subject's Bioseq write of it (`reads`) and
    /// `seen_by_scope`:
    /// whether every reporting query's scope finds a query for this subject's Seq-align id
    /// (`report::query_bioseq::FoundFrom::scope_finds`: a noted query Bioseq or a generated id),
    /// in which case NCBI's scope returns the query Bioseq before calling the BLAST database data
    /// loader (nothing that the id's lookup finds applies).
    pub fn fetched_with_scope(
        &self,
        reads: BioseqReads,
        load: HitLoad,
        seen_by_scope: bool,
    ) -> Result<(), String> {
        match load {
            HitLoad::Unread | HitLoad::Throws => Ok(()),
            HitLoad::Shown(shown) => {
                let mut reason = self.shown_reason(shown);
                if shown.by() == ShownBy::Holder && shown.line == NO_LINE {
                    reason.push_str(UNLINED_HOLDER_STOPS);
                }
                Err(reason)
            }
            HitLoad::Placed => self.found_fetched(reads, None, seen_by_scope, None),
            HitLoad::Loaded => {
                self.found_fetched(reads, None, seen_by_scope, self.resolution.found.as_ref())
            }
            HitLoad::Refused(refused) => self.found_fetched(
                reads,
                Some(refused),
                seen_by_scope,
                self.resolution.found.as_ref(),
            ),
        }
    }

    /// The reason of LOSAT's refusal of a subject for which NCBI's places give another sequence
    /// at a load (`shown`, [`ScopeWalk`]), whatever its lookup gives: the words of a sequence that
    /// also holds the Seq-align id (its exact handle, or an id that the scope takes for it), of a
    /// weak match, or of what LOSAT cannot tell (an order its record does not keep, the calls of
    /// the run before).
    pub fn shown_reason(&self, shown: ShownInstead) -> String {
        let id = String::from_utf8_lossy(&self.alignment_fasta()).into_owned();
        match (shown.holder(), shown.by()) {
            (other, ShownBy::Display) => {
                let mut display = Vec::new();
                if let Some(id) = self.display_id() {
                    label::fasta(id, &mut display);
                }
                format!(
                    "has the display id {} (its description line's), by which the description table of NCBI BLAST+ 2.17.0's outfmt 0 to 4 looks the title up again and finds {}: it can write that sequence's title for it",
                    String::from_utf8_lossy(&display),
                    other.map_or_else(
                        || "another sequence".to_string(),
                        |other| format!("database sequence {other}")
                    )
                )
            }
            // The holder that the lookup gives first: written whether or not it is reported
            // (review hr2br of line DBID hr-2a, L1).
            (Some(other), ShownBy::Holder) if self.lookup_gives_holder(other) => format!(
                "has the Seq-align id {id}, by which NCBI BLAST+'s lookup gives database sequence {other} first: NCBI BLAST+ 2.17.0 writes that sequence's names and letters for it"
            ),
            (Some(own), ShownBy::Holder | ShownBy::Weak) if self.own(own) => format!(
                "has the Seq-align id {id}, by which NCBI BLAST+'s lookup gives another database sequence first and an earlier load of the run this sequence itself: NCBI BLAST+ 2.17.0 writes this sequence's names and letters for it after that load"
            ),
            (Some(other), ShownBy::Holder | ShownBy::Calls) => format!(
                "has the Seq-align id {id}, which database sequence {other} also holds (where both are reported, NCBI BLAST+ 2.17.0 can write that sequence's names and letters for it)"
            ),
            (Some(other), ShownBy::Weak) => format!(
                "has the Seq-align id {id}, which can match an id of database sequence {other} weakly (an accession with a version for one without, a name with or without an accession, a pir or prf accession as a name): in a batch whose prefetch is off (PRE_FETCH_SEQS_LIMIT, or a format that NCBI BLAST+ 2.17.0 does not prefetch for), where NCBI BLAST+ 2.17.0 reads the reported sequences one by one and that sequence first, it can write that sequence's names and letters for it"
            ),
            _ => format!(
                "has the Seq-align id {id}, for which LOSAT cannot list {}: where such a sequence is also reported, NCBI BLAST+ 2.17.0 can write its names and letters for it",
                self.shown_unknown(shown)
            ),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:357-360, 412-417
    // Where the batch's prefetch is off, the `Hit` loads its subject by the Seq-align id: the
    // lookup throws on the file there, and again in the `catch` (`GetLength` loads by the same id),
    // outside any `catch` of the hit; the report function of outfmt 15 and 16 catches it, 13 and 14
    // end the program with it (probe of line DBID mixdb, `PU.off`; DECISIONS 62 (2)).
    /// The exception that NCBI's load of the Seq-align id throws where a formatter loads the
    /// subject one by one (a batch whose prefetch is off, or fails): a lookup that fails on a file
    /// with NCBI's `CSeqDBException` whose place LOSAT knows (`FoundInstead::Failed`,
    /// `LookupFailure::exception`; where the batch prefetches, its prefetch throws first and
    /// stops the run, `prefetch_stops`), one that throws on the id itself
    /// (`FoundInstead::ThrowsOnId`, whose prefetch catches it, `prefetch_fails`), or the build of
    /// the Bioseq of the sequence that the lookup gives, this record's or another's
    /// (`bioseq_load_throws`, `crate::seqdb::GET_BIOSEQ_SITE`). The one owner of "the load by
    /// this id throws": the walk of the reports' loads (`HitLoads`) and every writer's answer to
    /// it (`FormatThrow`) take it, whatever the cause.
    pub fn lookup_throws(&self) -> Option<crate::ncbi_exception::NcbiException> {
        match &self.resolution.found {
            Some(FoundInstead::Failed(failure)) => failure.exception(),
            Some(FoundInstead::ThrowsOnId(_)) => self.throws_on_id().cloned(),
            _ if self.bioseq_load_throws() => Some(crate::ncbi_exception::NcbiException::new(
                crate::seqdb::GET_BIOSEQ_SITE,
                crate::seqdb::NO_TARGET_IN_HEADERS.as_bytes(),
            )),
            _ => None,
        }
    }

    /// The exception of a lookup that throws on the id itself (`FoundInstead::ThrowsOnId`),
    /// borrowed: [`Self::lookup_throws`]'s answer for such an id, and the whole answer for a
    /// subject that no Bioseq holds and no file fails (blast_formatter's
    /// `SubjectSource::load_throws`).
    pub(crate) fn throws_on_id(&self) -> Option<&crate::ncbi_exception::NcbiException> {
        match &self.resolution.found {
            Some(FoundInstead::ThrowsOnId(exception)) => Some(exception),
            _ => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:440-450 (cited at
    // `algorithm::psiblast::pssm::input_msa`)
    /// LOSAT's refusal of what psiblast's PSSM reads by the Seq-align id of a subject that it
    /// includes (the `CSeqVector` of each Seq-align's range in NCBI's scope), where LOSAT does not
    /// read it as NCBI: what the scope gets is `common::database::scope_bioseq`'s, and this
    /// refuses a lookup that fails on a file with LOSAT's error (`FoundInstead::Failed`; with
    /// NCBI's exception, which the read catches, `prefetch_stops`: the caller reads no letters)
    /// and the same record whose read writes other taxonomy texts (`CopyApart::TaxonomyTexts`).
    /// Another sequence that NCBI's places give for the id is the walk's (`ListedTitles::
    /// pssm_holds` of BLASTP, [`ScopeWalk`]). The reasons are what the lookup finds, also
    /// for a subject whose definition line the formatters do not find (`unfetchable`), which the
    /// PSSM reads by the scope as any other (review 2 of line DBID pssmread, M2).
    pub fn pssm_read(&self) -> Result<(), String> {
        match &self.resolution.found {
            Some(
                found @ (FoundInstead::Failed(_)
                | FoundInstead::CopyApart(_, CopyApart::TaxonomyTexts)),
            ) => Err(self
                .found_reason(found, BioseqReads { taxonomy: false }, None)
                .unwrap_or_default()),
            _ => Ok(()),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1437-1439
    /// Whether the Bioseq that `GetBioseqNoData` builds of this sequence for its Seq-align id
    /// holds that id: the ids of the definition line its filter keeps (`target`,
    /// `DeflineSet::bioseq_defline`) hold one that compares equal to the Seq-id of the id's handle
    /// (`loader_id`; the scope's test on the Bioseq's ids, `common::database::scope_bioseq`). Not
    /// where that line is found by the content of a local id alone (`lcl|777` before `gi|777`),
    /// nor for a giim id.
    pub fn bioseq_holds_alignment_id(&self) -> bool {
        let loader_id = self.loader_id();
        !matches!(self.alignment_id, ParsedSeqId::Giim(_))
            && self
                .target()
                .ids
                .iter()
                .any(|id| compare(id, &loader_id) == Sic::Yes)
    }

    /// `fetched` of a subject that the reports load: what the lookup of the Seq-align id finds
    /// (`found`: `found_instead`, whatever the batch's prefetch; `None` where a place before the
    /// lookup gives the subject's own record, `HitLoad::Placed`, so that only its own Bioseq's
    /// build and the formatters' finding are checked).
    fn found_fetched(
        &self,
        reads: BioseqReads,
        refused: Option<ThrowRefusal>,
        seen_by_scope: bool,
        found: Option<&FoundInstead>,
    ) -> Result<(), String> {
        // Where the scope of every query that reports the subject finds a query for its Seq-align
        // id (a `-parse_deflines` id or a generated one), NCBI's scope gives that query's Bioseq
        // and makes no lookup of the id: nothing that the lookup finds is read (a load whose
        // Bioseq's build throws, review of line DBID pf9b, L1; another sequence that the lookup
        // gives first, review 2 of line DBID hr-2a phase B, M1), and X7's check speaks for the
        // record (`report::query_bioseq::check`).
        if seen_by_scope {
            return Ok(());
        }
        if self.build_throws(found) {
            return Err(self.bioseq_load_throws_reason(found, refused));
        }
        if self.unfetchable {
            return Err(format!(
                "has the Seq-align id {}, by which NCBI BLAST+'s formatters do not find the sequence (NCBI BLAST+ 2.17.0 writes Unknown or another sequence's names, or stops)",
                String::from_utf8_lossy(&self.alignment_fasta())
            ));
        }
        match found {
            None => Ok(()),
            Some(found) => self.found_reason(found, reads, refused).map_or(Ok(()), Err),
        }
    }

    /// The reason of a refusal of what the lookup of the Seq-align id finds, `found`, for the
    /// formats that read the Bioseq (`fetched`; `reads` as there), or for psiblast's PSSM
    /// (`pssm_read`); `None` for a copy of the record that such a report shows as the subject.
    fn found_reason(
        &self,
        found: &FoundInstead,
        reads: BioseqReads,
        refused: Option<ThrowRefusal>,
    ) -> Option<String> {
        let taxonomy = reads.taxonomy;
        let id = String::from_utf8_lossy(&self.alignment_fasta()).into_owned();
        Some(match found {
            FoundInstead::OtherTaxids(_) | FoundInstead::CopyApart(_, CopyApart::Title)
                if !taxonomy =>
            {
                return None
            }
            FoundInstead::OtherTaxids(other) | FoundInstead::CopyApart(other, CopyApart::Title) => format!(
                "has the Seq-align id {id}, which database sequence {other} also holds with the same definition lines and letters but other taxids (NCBI BLAST+ 2.17.0 can write that sequence's taxids and their names for it)"
            ),
            FoundInstead::CopyApart(other, CopyApart::TaxonomyTexts) => format!(
                "has the Seq-align id {id}, which database sequence {other} also holds with the same definition lines and letters: where NCBI BLAST+ 2.17.0 shows that sequence for it, the volume of that sequence looks its taxids up, and the taxonomy database writes a text at such a lookup"
            ),
            FoundInstead::Sequence(other)
                if self.resolution.gives_build == GivenBuild::Unsure =>
            {
                self.scope_unsure_reason(*other)
            }
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3065-3082
            // The formatters' handle is empty (`empty_handle`): the formats write it as NCBI
            // does, and the loads read that sequence's blob (line DBID item pdbblank). Where NCBI
            // shows it with another hit as one, the check of the query's hits refuses it
            // (`common::database::check_joined_hits`).
            FoundInstead::Sequence(_) if self.scope_finds_none_of_other() => return None,
            FoundInstead::Sequence(other) => format!(
                "has the Seq-align id {id}, by which NCBI BLAST+'s lookup gives database sequence {other} first (NCBI BLAST+ 2.17.0 writes that sequence's names and letters, or stops)"
            ),
            FoundInstead::Failed(failure) => format!(
                "has the Seq-align id {id}, whose lookup in the database fails ({failure}; {})",
                failure.what_ncbi_does(refused)
            ),
            FoundInstead::ThrowsOnId(exception) => format!(
                "has the Seq-align id {id}, whose lookup in the database throws on the id itself ({}; {})",
                crate::wording::quoted_ncbi_message(exception.get_msg()),
                throws_on_id_does(refused)
            ),
            FoundInstead::Nothing => format!(
                "has the Seq-align id {id}, by which NCBI BLAST+'s formatters do not find the sequence (NCBI BLAST+ 2.17.0 writes Unknown or another sequence's names, or stops)"
            ),
        })
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:770-786
    // The prefetch loads each subject's Bioseq by its Seq-align id, as the formatters find it
    // (`fetched`), by the exact lookup only (the weak matches come where it is off): an id that
    // the lookup finds nowhere loads nothing, without a message (probe of DBID P1 review 1:
    // `gnl|PIG|124`, `gnl|BL_ORD_ID|40` of no sequence); a lookup that fails (a `gnl|BL_ORD_ID|0`
    // stored with a text tag) ends the prefetch with that warning; `lcl|555` that an earlier
    // sequence holds loads that sequence, whose taxids it looks up.
    // The loader reads by the Seq-align id what its lookup gives, also for a subject whose
    // definition line the formatters do not find (`unfetchable`): its own blob where the lookup
    // gives it, whose taxids it looks up (review 2 of DBID P1: `lcl|777` before `gi|777`,
    // `bad_magic`), another sequence's where it gives that one first (review 2 of line DBID
    // pssmread, H3: `gi|777|gb|YYY00001.1|` of taxid 99990 before `lcl|777 ^A gi|777`).
    /// What NCBI's prefetch reads for this subject where no report shows it (`Prefetched`).
    #[cfg(test)]
    pub fn prefetched(&self) -> Prefetched {
        self.prefetched_with_scope(false)
    }

    /// `prefetched` with `seen_by_scope`: where every reporting query's scope finds a noted query
    /// Bioseq for this subject, NCBI's prefetch finds the query in scope and loads nothing from
    /// the BLAST database data loader (`Prefetched::Nothing`).
    pub fn prefetched_with_scope(&self, seen_by_scope: bool) -> Prefetched {
        if seen_by_scope {
            return Prefetched::Nothing;
        }
        if self.bioseq_load_throws() {
            return Prefetched::Failed(
                self.bioseq_load_throws_reason(self.resolution.found.as_ref(), None),
            );
        }
        // The prefetch reads no taxids (`BioseqReads`).
        let reason = || {
            self.resolution
                .found
                .as_ref()
                .and_then(|found| self.found_reason(found, BioseqReads { taxonomy: false }, None))
                .unwrap_or_default()
        };
        match &self.resolution.found {
            // The loader does not serve the sequence that the lookup gives: nothing is loaded.
            None
            | Some(FoundInstead::OtherTaxids(_) | FoundInstead::CopyApart(_, CopyApart::Title))
                if self.scope_finds_none =>
            {
                Prefetched::Nothing
            }
            None
            | Some(FoundInstead::OtherTaxids(_) | FoundInstead::CopyApart(_, CopyApart::Title)) => {
                Prefetched::Itself
            }
            Some(FoundInstead::Nothing) => Prefetched::Nothing,
            // The prefetch catches the exception of a failed lookup and writes its warning, or
            // rethrows a database error (`CSeqDBException`) and stops; the formats that read the
            // Bioseq stop (`fetched`).
            Some(FoundInstead::ThrowsOnId(exception)) => Prefetched::Failed(format!(
                "has the Seq-align id {}, whose lookup in the database throws on the id itself ({}; NCBI BLAST+ 2.17.0's prefetch writes Error pre-fetching sequence data, and its later loads of the batch's subjects are made one by one)",
                String::from_utf8_lossy(&self.alignment_fasta()),
                crate::wording::quoted_ncbi_message(exception.get_msg())
            )),
            Some(FoundInstead::Failed(failure)) => Prefetched::Failed(format!(
                "has the Seq-align id {}, whose lookup in the database fails ({failure}; {})",
                String::from_utf8_lossy(&self.alignment_fasta()),
                failure.what_ncbi_does(None)
            )),
            Some(FoundInstead::Sequence(other)) => Prefetched::Another {
                other: Some(*other),
                reason: reason(),
            },
            Some(FoundInstead::CopyApart(_, CopyApart::TaxonomyTexts)) => Prefetched::Another {
                other: None,
                reason: reason(),
            },
        }
    }

    /// Whether the lookup of this subject's Seq-align id throws on the id where NCBI's prefetch
    /// loads it (`FoundInstead::ThrowsOnId`): the batch's prefetch catches it and writes `Error
    /// pre-fetching sequence data` (`common::database::batch_prefetch`). A lookup that fails on a
    /// file stops NCBI (`FoundInstead::Failed`).
    pub fn prefetch_fails(&self) -> bool {
        matches!(self.resolution.found, Some(FoundInstead::ThrowsOnId(_)))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1355
    /// NCBI's message where its load of this subject's Seq-align id throws a `CSeqDBException`
    /// that NCBI's prefetch of a batch that reports the subject rethrows, which stops the run with
    /// `BLAST Database error: <message>` (exit status 2) before the batch's reports
    /// (`common::database::batch_prefetch`): the lookup fails on a file of the database with
    /// NCBI's own exception (`FoundInstead::Failed`, `LookupFailure::ncbi_message`; "DB contains
    /// no accession info." of a list that puts version 5 databases with and without the accession
    /// table side by side), or it gives a sequence whose Bioseq's build then throws
    /// (`crate::seqdb::NO_TARGET_IN_HEADERS`, `bioseq_load_throws`): this record, or another that
    /// the data loader keeps (`GivenBuild::Throws`; review 1 of line DBID pfoff-9, M3).
    /// Whether the batch stops is the batch's one answer (`common::database::batch_stops`: a
    /// subject that a query of its scope hides, [`ParsedSubject::hidden_by_query`], stops nothing,
    /// and a lookup that throws on its id and surely comes first ends the loads before).
    pub fn prefetch_stops(&self) -> Option<&[u8]> {
        match &self.resolution.found {
            Some(FoundInstead::Failed(failure)) => failure.ncbi_message(),
            _ if self.bioseq_load_throws() => Some(crate::seqdb::NO_TARGET_IN_HEADERS.as_bytes()),
            _ => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297
    /// Whether NCBI's scope finds a query Bioseq (`surely_finds`: whether the query scope at a
    /// batch's prefetch surely finds one for the keys) for this subject's Seq-align id before it
    /// calls the BLAST database data loader, where that changes what NCBI does: the scope surely
    /// finds a query for the id, by the id itself
    /// (`seqid::relation::QueryIndex::surely_finds`, of the one answer that the record
    /// writers ask too; a weak find is not sure, and a stopping lookup that it may take is
    /// `common::database::stop_lookup_unsure`'s refusal: review 1 of line XT item X7-2a-1, B1) and
    /// the data loader's load of it gives no Bioseq, throws at the build of one
    /// (`scope_finds_none`, `own_build`, `GivenBuild::Throws`; line RG-KB item 12, line DBID
    /// pfoff-9) or throws on the id itself (`ParsedSubject::prefetch_fails`; line DBID
    /// pig-rps-range, rows db.dlz.rtpig.two.qxyz.mts1). Such a subject is neither loaded nor looked
    /// up at the prefetch: it stops and fails nothing, and nothing of it is read there. The one
    /// rule of a query that hides a subject at the prefetch (the stop,
    /// `common::database::batch_stops`; the failure,
    /// `common::database::BatchPrefetch::prefetch_fails_in`; the loads,
    /// `common::database::batch_prefetch`; psiblast's traceback lists, BLASTX's reported subjects).
    /// Another subject whose id a query holds is refused before
    /// (`common::database::refuse_id_of_a_query`), and a stopping lookup that a query may take is
    /// `common::database::stop_lookup_unsure`'s.
    #[inline]
    pub(crate) fn hidden_by_query(
        &self,
        surely_finds: impl FnOnce(&crate::seqid::relation::ReportedKeys) -> bool,
    ) -> bool {
        (self.own_build.throws()
            || self.scope_finds_none
            || self.bioseq_load_throws()
            || self.prefetch_fails())
            && surely_finds(self.reported_keys())
    }

    /// Whether LOSAT's load of this subject writes a text that NCBI's does not make where its
    /// scope finds a query for the subject (it loads nothing of it then): a taxid where the run's
    /// loads write the taxonomy database's texts (`load_texts`,
    /// `common::database::TaxdbRun::loads_write_texts`), or the warning of a UTF8String header
    /// that its lookup reads (`scope_utf8_read`): the two loads of a sequence found by a generated
    /// id that `query_bioseq::check` refuses (`LOAD_EFFECT`, where its reports load it), and
    /// those that a batch's prefetch leaves out (`common::database::batch_prefetch`).
    pub fn load_writes_text(&self, load_texts: bool) -> bool {
        (load_texts && self.first_source_taxid().is_some()) || self.scope_utf8_read().is_some()
    }

    /// LOSAT's words for why NCBI's prefetch stops at this subject ([`ParsedSubject::prefetch_stops`]),
    /// for the refusals of a stop whose bytes LOSAT does not know: the Seq-align id, what fails
    /// (the lookup on a file, or the build of the Bioseq of this record or of the sequence that
    /// the lookup gives), NCBI's message and the stop.
    pub fn prefetch_stop_words(&self) -> Option<String> {
        let message = String::from_utf8_lossy(self.prefetch_stops()?);
        let id = String::from_utf8_lossy(&self.alignment_fasta()).into_owned();
        let fails = match &self.resolution.found {
            Some(FoundInstead::Failed(_)) => "whose lookup in the database fails".into(),
            _ => self.bioseq_throw_words(self.resolution.found.as_ref()),
        };
        Some(format!(
            "has the Seq-align id {id}, {fails} ({message}; NCBI BLAST+ 2.17.0's prefetch stops with a BLAST Database error)"
        ))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2250-2255
    // NCBI's formatters generate the title of the Bioseq they fetch (`CDeflineGenerator`, from
    // the sources of that sequence's volume) for the outfmt 0 description (showdefline.cpp:498)
    // and heading, for the first word that replaces an id in the tabular formats
    // (showdefline.cpp:227) and for the XML2 and JSON `title` (blastxml2_format.cpp:405); the
    // tabular `stitle` and `salltitles` (tabular.cpp:415-434) and the XML `Hit_def`
    // (`GetBioseqHandleDeflineAndId`, showdefline.cpp:283-299) write the titles of the
    // definition lines.
    /// `Err` for a subject found as the same record with other taxids from which NCBI's
    /// formatters can make the title they generate for it (`FoundInstead::CopyApart` with
    /// `CopyApart::Title`), for the reports that show a generated title: outfmt 0
    /// (`check_shown_parsed_subject`) and the tabular word of a replaced id
    /// (`check_printed_word`); outfmt 13 to 16 write the taxids (`fetched`). The callers ask
    /// it where the title they show can depend on the source (`pairwise_title_reads_source`, the
    /// word of a nucleotide or of a protein title ending in `]`).
    pub fn generated_title_fetched(&self) -> Result<(), String> {
        match &self.resolution.found {
            Some(FoundInstead::CopyApart(other, CopyApart::Title)) => Err(format!(
                "has the Seq-align id {}, which database sequence {other} also holds with the same definition lines and letters but other taxids, from which NCBI BLAST+ 2.17.0 can make that sequence's title for it (a title made from the taxids with the taxonomy database, or the end of a protein title rewritten)",
                String::from_utf8_lossy(&self.alignment_fasta())
            )),
            _ => Ok(()),
        }
    }

    /// The Seq-align id (outfmt 8, 9, 11, 12; `DeflineSet::alignment_id`).
    pub fn alignment_id(&self) -> &ParsedSeqId {
        &self.alignment_id
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1976-1981
    /// Whether the Seq-align id `id` is this subject's own (`alignment_id`, the id it was made
    /// for): the one owner of that compare. blast_formatter keeps one subject per sequence (per
    /// lookup key of a sequence that no Bioseq holds), of the first Seq-align id that found it,
    /// where NCBI's description line and its line in place of an alignment are those of each
    /// hit's own id: its pairwise report describes each hit by its own id
    /// ([`ParsedSubject::describing`]) and names each Seq-align by its own id
    /// (`PlannedQuery::runs_differ`) or gives it a subject of its own where no Bioseq holds the
    /// sequence (`run_parsed`).
    #[inline]
    pub fn is_alignment_id(&self, id: &ParsedSeqId) -> bool {
        self.alignment_id == *id
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqinfosrc_seqdb.cpp:115-117
    // `CSeqDbSeqInfoSrc::GetMasks` keeps a subject's masks under the first Seq-id that `GetId`
    // gives for the subject's index, the first of `GetSeqIDs` of the subject's own OID
    // (seqinfosrc_seqdb.cpp:69), whatever Bioseq the reports then read for its Seq-align id.
    /// The Seq-id under which NCBI keeps this subject's database masks: the first Seq-id of the
    /// subject's own sequence (of a holder's record, [`ParsedSubject::shown_by`], the subject's,
    /// not the holder's); `None` for a sequence without one.
    pub fn masks_id(&self) -> Option<&ParsedSeqId> {
        match &self.masks_id {
            Some(id) => Some(id),
            None => self
                .set
                .deflines
                .iter()
                .flat_map(|line| line.ids.iter())
                .next(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:131-141
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2743-2757 (`GetAccVer`, which
    // `GetId` with `eGetId_ForceAcc` calls: the id itself where it is an accession with a version,
    // else `x_GetAccVer` of the Bioseq's ids)
    // NCBI reference (598d8ae6): c++/src/objmgr/scope.cpp:425-445
    /// The Seq-id that NCBI's SAM formatter (outfmt 17) names the subject by
    /// (`AdjustSeqIdType` with `eGetId_ForceAcc`): the Seq-align id where it is an accession
    /// with a version, else the first such id of the subject Bioseq (its gis passed over), else
    /// its last Textseq-id, else the Seq-align id.
    pub fn sam_id(&self) -> &ParsedSeqId {
        forced_accession(&self.alignment_id, &self.target().ids)
    }

    /// The Seq-id that NCBI's SAM formatter names the subject by where the scope finds the
    /// Bioseq `found` (a query's: `report::query_bioseq::FoundShown`) for its Seq-align id:
    /// `GetAccVer` answers the Seq-align id itself where it is an accession with a version, else
    /// reads the found Bioseq's ids (as [`ParsedSubject::sam_id`] reads the subject's own), else
    /// keeps the Seq-align id (line RG item X7-2b, decision XT-X7-2b-10).
    pub fn sam_id_found_as<'a>(&'a self, found: &'a ParsedSubject) -> &'a ParsedSeqId {
        forced_accession(&self.alignment_id, &found.target().ids)
    }

    /// The label of the subject's rows in a query-anchored report (outfmt 1 to 4): the Bioseq's
    /// Seq-ids as `x_FillSeqid` reads them, with `-show_gis` (`report::query_anchored::fill_seqid`).
    pub(crate) fn anchored_label(&self, out: &mut Vec<u8>) {
        crate::report::query_anchored::fill_seqid(&self.target().ids, self.show_gis, out);
    }

    /// The definition lines.
    pub fn deflines(&self) -> &[BlastDefline] {
        &self.set.deflines
    }

    /// The definition line of the subject Bioseq.
    fn target(&self) -> &BlastDefline {
        &self.set.deflines[self.target as usize]
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1360
    /// The definition line whose ids and title the Bioseq that the data loader builds for the
    /// Seq-align id has (`GetBioseq` with that id as its target: the first line that holds it).
    pub fn bioseq_defline(&self) -> &BlastDefline {
        self.target()
    }

    /// The index of [`ParsedSubject::bioseq_defline`] among the definition lines: loads of one
    /// sequence by ids of different lines make different Bioseqs (the data loader's blob id is
    /// the OID and the id asked for, bdbloader.cpp:440-449).
    pub fn bioseq_line(&self) -> usize {
        self.target as usize
    }

    /// What `GenerateDefline` reads of the subject Bioseq: its Seq-ids, whether it has a source
    /// and the name of its first source (none where LOSAT refuses it, `source`).
    fn bioseq_facts(&self) -> BioseqFacts {
        let mut facts = bioseq_facts(&self.target().ids);
        facts.has_source = self.has_source();
        facts.taxname = self.source.name().ok().flatten();
        facts
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:730, 4075-4095
    /// `GenerateDefline` of the subject Bioseq: for the alignment heading
    /// (`leave_prefix_suffix` false) or the description table (true), by the rules of the
    /// Bioseq's own molecule ([`ParsedSubject::bioseq_protein`] of `protein`, the database's).
    pub fn bioseq_title(
        &self,
        protein: bool,
        leave_prefix_suffix: bool,
    ) -> Result<Defline, UnknownEncoding> {
        if let Some(titles) = &self.titles {
            return titles.get(leave_prefix_suffix);
        }
        let title = self.target().title.as_deref().unwrap_or_default();
        generate_bioseq_defline(
            title,
            self.bioseq_protein(protein),
            leave_prefix_suffix,
            &self.bioseq_facts(),
        )
    }

    /// Whether the subject Bioseq has a source: some definition line has a positive taxid
    /// (`CSeqDBVol::x_GetTaxonomy` makes a source of each, seqdbvol.cpp:1136).
    fn has_source(&self) -> bool {
        self.first_source_taxid().is_some()
    }

    /// The lookups of the volume's taxonomy cache when NCBI fetches the subject Bioseq by its
    /// Seq-align id: the positive taxids of the definition lines in the order of
    /// `CSeqDBVol::x_GetTaxonomy` (`x_GetTaxDefline` puts the line that holds the id first,
    /// `DeflineSet::taxonomy_lookups`), a taxid of several lines once for each.
    pub fn volume_lookups(&self) -> Vec<i32> {
        self.set.taxonomy_lookups(Some(&*self.loader_id()))
    }

    /// The positive taxids that the volume looks up when it fetches the subject Bioseq, each once,
    /// in the order of their first lookup ([`ParsedSubject::volume_lookups`]).
    pub fn volume_taxids(&self) -> Vec<i32> {
        let mut taxids = Vec::new();
        for taxid in self.volume_lookups() {
            if !taxids.contains(&taxid) {
                taxids.push(taxid);
            }
        }
        taxids
    }

    /// Whether NCBI makes the subject Bioseq's title from its source (`bioseq_title_from_source`)
    /// and that source has a taxid: the title then depends on the taxonomy database.
    pub fn title_from_taxonomy(&self) -> bool {
        let title = self.target().title.as_deref().unwrap_or_default();
        bioseq_title_from_source(title, || self.bioseq_facts()) && self.has_source()
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3964-3972
    // `x_AdjustProteinTitleSuffix` (`report::defline::adjust_protein_title_suffix`) rewrites the
    // end of a protein title ending in `]` from the Bioseq's first source, also without a name
    // (a ` [ ]` end goes): `alpha, partial [Bacillus sp.]` is written `alpha [Bacillus sp.]`
    // (probe of line RG T5c, `T/t5c/out/ncbi/ppar.blastp.f0.tx`).
    /// Whether the subject Bioseq's title can lose its end to `x_AdjustProteinTitleSuffix`
    /// (`report::defline::protein_title_suffix_adjustable` of the target's title).
    fn title_ends_in_bracket(&self) -> bool {
        let title = self.target().title.as_deref().unwrap_or_default();
        crate::report::defline::protein_title_suffix_adjustable(title)
    }

    /// Whether some definition line has an id that `seq_id_list` replaces by the first word of
    /// the generated title (`replaces_an_id`; `all_tabular_ids`).
    fn has_replaced_id(&self) -> bool {
        self.set
            .deflines
            .iter()
            .any(|defline| replaces_an_id(&defline.ids))
    }

    /// Whether a report shows the subject Bioseq's generated title (flags 0) where
    /// `x_AdjustProteinTitleSuffix` can rewrite its end from the source: a protein with a source
    /// whose title ends in `]`, with a line without a title (the outfmt 0 heading, outfmt 18) or
    /// an id that the title's first word replaces (the tabular ids). `with_source` names the
    /// source then.
    fn adjusted_title_shown(&self, protein: bool) -> bool {
        protein
            && self.title_ends_in_bracket()
            && self.has_source()
            && (self.heading_generates_title() || self.has_replaced_id())
    }

    /// Whether a title that the reports write of the subject can depend on its Bioseq's
    /// source, the taxids of its definition lines, whatever they are (`title_from_taxonomy`,
    /// `adjusted_title_shown`): in outfmt 0 (`pairwise_title_reads_source`), and the tabular word
    /// of an id that `seq_id_list` replaces, of a protein title ending in `]` (a title made from
    /// the source with the taxonomy database is also shown in outfmt 0; of a protein the word is
    /// `unnamed` either way).
    pub fn title_reads_source(&self, protein: bool, taxdb_found: bool) -> bool {
        self.pairwise_title_reads_source(protein, taxdb_found)
            || (protein && self.title_ends_in_bracket() && self.has_replaced_id())
    }

    /// Whether a title that outfmt 0 shows of the subject can depend on its Bioseq's source
    /// (`title_reads_source`): a title made from the source where `taxdb.bti` is found
    /// (`taxdb_found`; without it NCBI 2.17.0 writes the title of a Bioseq without a source,
    /// probe of line DBID N1b, `blastdb-ids-20261021/R/copytaxid/p1`) in the description and the
    /// heading, and a protein title ending in `]` in the heading of a set with a definition line
    /// without a title, which shows the generated title without `fLeavePrefixSuffix` (the
    /// description keeps the stored end: probe of line DBID N1b L1,
    /// `blastdb-ids-20261021/R/titlesrc/p1`).
    pub fn pairwise_title_reads_source(&self, protein: bool, taxdb_found: bool) -> bool {
        let title = self.target().title.as_deref().unwrap_or_default();
        (taxdb_found && bioseq_title_from_source(title, || self.bioseq_facts()))
            || (protein && self.title_ends_in_bracket() && self.heading_generates_title())
    }

    /// Whether the outfmt 0 alignment heading shows the subject Bioseq's generated title: some
    /// definition line has no title (`heading`).
    pub fn heading_generates_title(&self) -> bool {
        self.set
            .deflines
            .iter()
            .any(|defline| defline.title.as_deref().is_none_or(<[u8]>::is_empty))
    }

    /// The first word of the subject Bioseq's generated title, which `seq_id_list` puts in the
    /// place of a `gnl|BL_ORD_ID` or `lcl|Subject_` id of the Bioseq; empty when no such id is
    /// there (the title is then not made). `Err` where NCBI's `x_CleanAndCompress` reads past the
    /// end of the title (NCBI crashes) and the other refusals of `generated_title_word`.
    /// `Ok(None)` where `GenerateDefline` throws for that title (a title in no encoding that
    /// `CUtf8::GuessEncoding` recognises): `GetSeqIdList` makes no ids.
    fn title_word(&self, protein: bool) -> Result<Option<Vec<u8>>, &'static str> {
        if !replaces_an_id(&self.target().ids) {
            return Ok(Some(Vec::new()));
        }
        self.generated_title_word(protein)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:222-230
    // The first word of a title that NCBI makes from the source with the taxonomy database is
    // the organism's for a nucleotide (`Homo` for an empty title with taxid 9606) and `unnamed`
    // for a protein, as without a source; of a protein title ending in `]`, the word before the
    // end that `x_AdjustProteinTitleSuffix` rewrites where the Bioseq has a source (probe of line
    // DBID N1b L1, `blastdb-ids-20261021/R/titlesrc/p1`). NCBI prints of the ids that
    // `GetSeqIdList` makes the GI and the best one (`GetSeqIdListString`, showdefline.cpp:155-187),
    // so a replaced id beside a better one is not printed.
    /// `Err` where a tabular report prints (`printed`) an id that the first word of a title
    /// NCBI can make from the source replaces: a title made from the taxids of the same record
    /// found for the subject (`generated_title_fetched`) for a nucleotide or a protein title
    /// ending in `]`. The subject's own title made from its source is made with its name
    /// (`source`); the other refusals of the word are `tabular_ids`' and `all_tabular_ids`'.
    pub fn check_printed_word(
        &self,
        protein: bool,
        printed: super::tabular::PrintedIds,
    ) -> Result<(), &'static str> {
        let problem = if self.generated_title_fetched().is_err()
            && (!protein || self.title_ends_in_bracket())
        {
            "a Seq-align id that another database sequence also holds with the same definition lines and letters but other taxids, from which NCBI BLAST+ 2.17.0 can make the title whose first word replaces a printed id (a title made from the taxids with the taxonomy database, or the end of a protein title rewritten)"
        } else {
            return Ok(());
        };
        // Whether the printed ids of `ids` change with the word.
        let shows_word = |ids: &[ParsedSeqId], kinds: &[TabularId]| {
            let (one, other) = (seq_id_list(ids, b"x"), seq_id_list(ids, b"y"));
            kinds.iter().any(|&kind| {
                let (mut a, mut b) = (Vec::new(), Vec::new());
                tabular_id(&one, kind, &mut a);
                tabular_id(&other, kind, &mut b);
                a != b
            })
        };
        let subject = printed.subject
            && shows_word(
                &self.target().ids,
                &[
                    TabularId::Full,
                    TabularId::Accession,
                    TabularId::AccessionVersion,
                ],
            );
        let all =
            printed.all
                && self.record.is_none()
                && self.set.deflines.iter().any(|defline| {
                    shows_word(&defline.ids, &[TabularId::Full, TabularId::Accession])
                });
        if subject || all {
            return Err(problem);
        }
        Ok(())
    }

    /// The first word of the subject Bioseq's generated title (`title_word` without the check
    /// of the target's ids): `Err` also where LOSAT refuses the source of a title made from it
    /// (`SourceTaxname::Refused`); `Ok(None)` where `GenerateDefline` throws.
    fn generated_title_word(&self, protein: bool) -> Result<Option<Vec<u8>>, &'static str> {
        self.source.name()?;
        let Ok(defline) = self.bioseq_title(protein, false) else {
            return Ok(None);
        };
        // A nucleotide title stops at the end of the string (approved exception 2 of
        // PD-LOSAT-NCBI-DEFECTS for BLASTN, TBLASTN and TBLASTX). `protein` is the database's, or
        // a found query's own molecule, which `shown_bioseq::FoundBioseq`'s makers pass.
        if protein && defline.reads_past_end {
            return Err(concat!(
                "a title ",
                crate::report::defline::punctuation_title!()
            ));
        }
        Ok(Some(first_word(&defline.text).to_vec()))
    }

    /// The tabular `sseqid`, `sacc` and `saccver` (`tabular_id` of the subject Bioseq's ids after
    /// `seq_id_list`); `Ok(None)` where `SetSubjectId`'s `GetSeqIdList` throws.
    pub fn tabular_ids(&self, protein: bool) -> Result<Option<[Vec<u8>; 3]>, &'static str> {
        let Some(word) = self.title_word(protein)? else {
            return Ok(None);
        };
        let ids = seq_id_list(&self.target().ids, &word);
        let field = |kind| {
            let mut out = Vec::new();
            tabular_id(&ids, kind, &mut out);
            out
        };
        Ok(Some([
            field(TabularId::Full),
            field(TabularId::Accession),
            field(TabularId::AccessionVersion),
        ]))
    }

    /// The Seq-align id as `sallseqid` and `sallacc` print it (`tabular_id` of the id alone,
    /// `eFullId` and `eAccession`): what the catch of `SetFields` pushes where a lookup throws
    /// (`report::tabular::FailedLookup::full`, `accession`).
    pub fn alignment_tabular_ids(&self) -> [Vec<u8>; 2] {
        let ids = std::slice::from_ref(&self.alignment_id);
        let field = |kind| {
            let mut out = Vec::new();
            tabular_id(ids, kind, &mut out);
            out
        };
        [field(TabularId::Full), field(TabularId::Accession)]
    }

    /// The Seq-align id as `sallgi` prints it (`FindGi` of the id alone): its GI, 0 for an id that
    /// is none.
    pub fn alignment_gi(&self) -> i64 {
        self.alignment_id.gi().unwrap_or(0)
    }

    /// The keys by which NCBI's scope looks this sequence up among the queries of its scope
    /// (`seqid::relation::ReportedKeys` of the Seq-align id and the display id), made once.
    pub(crate) fn reported_keys(&self) -> &crate::seqid::relation::ReportedKeys {
        self.reported_keys.get_or_init(|| {
            crate::seqid::relation::ReportedKeys::of(&self.alignment_id, self.display_id())
        })
    }

    /// The `saccver` of `tabular_ids`, made once for a subject (`protein` is its database's);
    /// `None` where the lookup throws, as `tabular_ids` (the programs' id lists,
    /// `common::tabular::SubjectId`).
    pub fn tabular_saccver(
        &self,
        protein: bool,
    ) -> Result<Option<std::sync::Arc<[u8]>>, &'static str> {
        if let Some(saccver) = self.saccver.get() {
            return Ok(saccver.clone());
        }
        let saccver = self
            .tabular_ids(protein)?
            .map(|[_, _, saccver]| std::sync::Arc::from(saccver));
        Ok(self.saccver.get_or_init(|| saccver).clone())
    }

    /// `Err` as `tabular_ids`', which it does not make.
    pub fn check_tabular_ids(&self, protein: bool) -> Result<(), &'static str> {
        self.title_word(protein).map(drop)
    }

    /// The tabular `sgi`: the first GI of the subject Bioseq's ids (`FindGi`; `seq_id_list` only
    /// replaces ids that are no GI), 0 for none.
    pub fn tabular_gi(&self) -> i64 {
        self.target().gi()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:544-556
    /// The tabular ids of every definition line (`x_SetSubjectIds`: `sallseqid`, `sallgi`,
    /// `sallacc`), in the stored order: each line's ids after `seq_id_list` with the first word
    /// of the subject Bioseq's title, as `tabular_ids` makes them. Where `GenerateDefline` throws,
    /// the ids of the lines before the first line with an id to replace, which `x_SetSubjectIds`
    /// pushed before it threw (`AllTabularIds::failed`). `Err` as `tabular_ids`'.
    pub fn all_tabular_ids(&self, protein: bool) -> Result<AllTabularIds, &'static str> {
        // `GetSeqIdList` replaces the ids of each definition line, so the word is made when any
        // line has an id to replace, not only the target's.
        let replaced = self.record.is_none() && self.has_replaced_id();
        let word = if replaced {
            self.generated_title_word(protein)?
        } else {
            Some(Vec::new())
        };
        let Some(word) = word else {
            let before = self
                .set
                .deflines
                .iter()
                .take_while(|defline| !replaces_an_id(&defline.ids))
                .map(|defline| defline_tabular_ids(defline, b""))
                .collect();
            return Ok(AllTabularIds {
                ids: before,
                failed: true,
            });
        };
        Ok(AllTabularIds {
            ids: self
                .set
                .deflines
                .iter()
                .map(|defline| defline_tabular_ids(defline, &word))
                .collect(),
            failed: false,
        })
    }

    /// The title of the first definition line, empty for none (`stitle`; the writers show an
    /// empty one as `N/A`).
    pub fn first_title(&self) -> &[u8] {
        self.set
            .deflines
            .first()
            .and_then(|defline| defline.title.as_deref())
            .unwrap_or_default()
    }

    /// Whether a stored title of its definition lines held a byte outside ' ' ..= '~', read as
    /// '#' (`algorithm::common::database::check_reported_title`).
    pub fn replaced_title_bytes(&self) -> bool {
        self.set
            .deflines
            .iter()
            .any(|defline| defline.replaced_title_bytes > 0)
    }

    /// The start of the outfmt 0 description line (`description_id` of `GetDisplayIds`' id) and
    /// its title (`description_line`).
    pub fn description(&self, protein: bool) -> (Vec<u8>, Defline) {
        let (start, title, _) = self.description_line(protein);
        (start, title)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1585-1613
    /// The outfmt 0 description line: the start (`description_id` of `GetDisplayIds`' id) and the
    /// title, `GenerateDefline` of the subject Bioseq with `fLeavePrefixSuffix`, after two spaces
    /// where `gi|N|` was written; and whether it is the line of NCBI's `catch`
    /// (`x_GetDeflineInfo`): where the title throws (NCBI's `HtmlDecode` cannot decode it), the
    /// `catch` keeps the Seq-align id and `Unknown` (`thrown_description`; line RG T4a2 review O1:
    /// `>gi|777|ref|XP_000009.1| ...` with `-subject -parse_deflines` shows `gi|777 Unknown`).
    ///
    /// The `catch` also takes a subject whose walk of the definition lines meets one without a
    /// Seq-id (`description_meets_lineless_line`).
    pub fn description_line(&self, protein: bool) -> (Vec<u8>, Defline, bool) {
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:388-394
        // The scope's Bioseq handle is empty (`empty_handle`): `x_FillDeflineAndId` returns at
        // once, which leaves the Seq-align id and `Unknown` as the `catch` does (without the
        // `catch`'s links, `HtmlReport::description_links`; its GI is never set,
        // `description_gi_unset`).
        let mut title = if self.empty_handle() {
            let (start, title) = self.thrown_description();
            return (start, title, true);
        } else {
            match self
                .described_record()
                .bioseq_title(self.description_protein(protein), true)
            {
                Ok(title) if !self.description_meets_lineless_line(&title.text) => title,
                _ => {
                    let (start, title) = self.thrown_description();
                    return (start, title, true);
                }
            }
        };
        let (start, wrote_gi) = self.description_id();
        if wrote_gi {
            title.text.splice(0..0, *b"  ");
        }
        (start, title, false)
    }

    /// Whether some definition line has no Seq-id (a hand-edited database; makeblastdb writes
    /// none such). NCBI's formatters take the best id of its empty list, a null reference, where
    /// they walk the lines: each format's `catch` decides what it writes (`description_line`,
    /// `heading`, `xml_hit`, `SubjectNames::of_parsed`, `tax_deflines`).
    pub fn has_lineless_line(&self) -> bool {
        self.set
            .deflines
            .iter()
            .any(|defline| defline.ids.is_empty())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1585-1604
    /// Whether `description_line` can take NCBI's `catch` branch (whose start is the Seq-align
    /// id's, not the display id's): a definition line without a Seq-id, or a non-ASCII byte in the
    /// title, source name, or empty-title PDB/patent id fields of the Bioseq whose title the line
    /// writes (`described_record`; the only inputs for which `html_decode` can return
    /// `UnknownEncoding`).
    pub fn description_may_throw(&self) -> bool {
        if self.has_lineless_line() {
            return true;
        }
        let described = self.described_record();
        let title = described.target().title.as_deref().unwrap_or_default();
        if !title.is_ascii() {
            return true;
        }
        if !title.iter().all(|byte| b".,;~ ".contains(byte)) {
            return false;
        }
        if described
            .source
            .name()
            .ok()
            .flatten()
            .is_some_and(|name| !name.is_ascii())
        {
            return true;
        }
        described.target().ids.iter().any(|id| match id {
            ParsedSeqId::Pdb(pdb) => pdb.chain_id.as_deref().is_some_and(|s| !s.is_ascii()),
            ParsedSeqId::Patent(patent) => {
                let number = match &patent.cit.id {
                    PatentNumber::Number(number) | PatentNumber::AppNumber(number) => number,
                };
                !patent.cit.country.is_ascii() || !number.is_ascii()
            }
            _ => false,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4748-4760
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:497-536
    // `GetDisplayIds` takes the label of each line's best id up to the line that holds the
    // Seq-align id, and the walk after the generated title takes it of every line before it looks
    // at the title: a line without a Seq-id throws in either (its best id is null). The walk adds
    // ` >`, `gi|N|` with `-show_gis` and a GI, the FASTA label of the line's `WorstRank`-best id,
    // a space and the title for each titled line (an empty title too) whose ids do not match the
    // display id, and only then stops once the text passes `kMaxDescrLength` (4096 bytes,
    // showdefline.cpp:145): a line after that stop is not reached.
    /// Whether the outfmt 0 description of the subject, whose description title (`GenerateDefline`
    /// with `fLeavePrefixSuffix`) is `title`, reaches a definition line without a Seq-id: one
    /// before the line of the display id (`display_defline`), or one that the walk of the lines
    /// meets before its text passes 4096 bytes. NCBI's `catch` then writes the line
    /// (`thrown_description`). Under a list of the description line, the walk adds the lines that
    /// the list names only.
    fn description_meets_lineless_line(&self, title: &[u8]) -> bool {
        if !self.has_lineless_line() {
            return false;
        }
        let Some((shown, _)) = self.display_line_for(self.described_id()) else {
            return false;
        };
        if self.set.deflines[..shown]
            .iter()
            .any(|defline| defline.ids.is_empty())
        {
            return true;
        }
        let display = self.set.deflines[shown].display_id();
        let mut length = title.len();
        for defline in &self.set.deflines {
            if defline.ids.is_empty() {
                return true;
            }
            let Some(text) = &defline.title else {
                continue;
            };
            if self.lists_description() && !self.list_names(defline) {
                continue;
            }
            if display.is_some_and(|display| {
                defline
                    .ids
                    .iter()
                    .any(|id| compare(id, display) == Sic::Yes)
            }) {
                continue;
            }
            let gi = defline.gi();
            if self.show_gis && gi > 0 {
                length += b"gi|".len() + gi.to_string().len() + 1;
            }
            let mut label = Vec::new();
            if let Some(best) = defline.display_id() {
                label::fasta(best, &mut label);
            }
            length += b" >".len() + label.len() + 1 + text.len();
            if length > MAX_DESCRIPTION_LENGTH {
                return false;
            }
        }
        false
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1576-1604
    /// The outfmt 0 description line (`description`) of a subject whose lookup throws there
    /// (`HitLoad::Throws`): the `catch` keeps the Seq-align id and the title `Unknown`, and the
    /// GI of a GI id; the line's start is made of them as of any other (`description_id`: the bare
    /// id and a space, or with `-show_gis` the FASTA form of an id that is not a GI, which no space
    /// follows: `ref|NP_100001.1|Unknown`). A GI Seq-align id goes the same way (`description_id`,
    /// which the probes check with the loaded lines and the thrown accession, gnl, lcl and giim
    /// ones), though no database makes it throw: NCBI finds a GI by its ISAM index, never by the
    /// accession table whose absence throws (review 2 of pfoff-3, L3).
    pub fn thrown_description(&self) -> (Vec<u8>, Defline) {
        let mut start = Vec::new();
        let id = self.described_id();
        let gi = id.gi().unwrap_or(0);
        let wrote_gi = description_id(id, gi, self.show_gis, &mut start);
        let mut title = b"Unknown".to_vec();
        if wrote_gi {
            title.splice(0..0, *b"  ");
        }
        (
            start,
            Defline {
                text: title,
                reads_past_end: false,
            },
        )
    }

    /// Whether the Seq-align id is a local id, which `CAlignFormatUtil::GetDbType` does not look
    /// up (`AfterThrow::alignment_end`).
    pub fn alignment_id_is_local(&self) -> bool {
        matches!(self.alignment_id, ParsedSeqId::Local(_))
    }

    /// The start of the outfmt 0 description line (`description`) where its title does not make it
    /// the line of NCBI's `catch` (`description_line`).
    pub fn description_start(&self) -> Vec<u8> {
        self.description_id().0
    }

    /// `description`'s start and whether `gi|N|` was written.
    fn description_id(&self) -> (Vec<u8>, bool) {
        let mut start = Vec::new();
        let mut wrote_gi = false;
        if let Some((id, gi)) = self.description_ids() {
            wrote_gi = description_id(id, gi, self.show_gis, &mut start);
        }
        (start, wrote_gi)
    }

    /// The display id of the description line and its GI (`GetDisplayIds`' `wid` and `gi`: the
    /// GI of `display_defline` where it holds the Seq-align id, else 0; of a Bioseq without
    /// Blast-def-lines its own GI whatever the Seq-align id, align_format_util.cpp:4744-4747), of
    /// the hit's Seq-align id (`described_id`).
    pub fn description_ids(&self) -> Option<(&ParsedSeqId, i64)> {
        let (index, found) = self.display_line_for(self.described_id())?;
        let defline = &self.set.deflines[index];
        let id = defline.display_id()?;
        let gi = if found || self.heading_of_bioseq() {
            defline.gi()
        } else {
            0
        };
        Some((id, gi))
    }

    /// The ids of the subject Bioseq (`handle.GetBioseqCore()->GetId()` of the Seq-align id: its
    /// definition line's, a `-subject` record's own), whose link `-html` writes
    /// (`report::html_ids::id_url`).
    pub fn bioseq_ids(&self) -> &[ParsedSeqId] {
        &self.target().ids
    }

    /// The taxid of the first definition line that has one (0 for none; a `-subject` record has
    /// no Blast-def-line), the `<@taxid@>` of a local id's `-html` link (showdefline.cpp:484-491).
    pub fn first_taxid(&self) -> i32 {
        self.set
            .deflines
            .iter()
            .find_map(|defline| defline.taxid)
            .unwrap_or(0)
    }

    /// The definition line whose id the description line of the subject's own Seq-align id shows
    /// (`DeflineSet::display_defline`) and whether it holds that id; where the hit's first
    /// Seq-align gives the description table a "use this seqid" list, the line that it names.
    fn display_defline(&self) -> Option<(&BlastDefline, bool)> {
        let (index, found) = self.display_line_for(&self.alignment_id)?;
        Some((&self.set.deflines[index], found))
    }

    /// The index of the definition line whose id the description line of a hit whose Seq-align id
    /// is `id` shows, and whether it is the one that the id, or the list, names.
    fn display_line_for(&self, id: &ParsedSeqId) -> Option<(usize, bool)> {
        let shown = if self.lists_description() {
            (self.set).display_defline_by(|defline| self.list_names(defline))?
        } else {
            self.set.display_defline(id)?
        };
        Some((shown.index, shown.found))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
    /// The display id: the id of the description line (`GetDisplayIds`' `wid`, the `WorstRank`
    /// best id of `display_defline`), by which the description table (outfmt 0 to 4) looks the
    /// title up again in NCBI's scope, which finds a query of the batch with that id before the
    /// database sequence (`common::database::refuse_display_id_of_a_query`).
    pub fn display_id(&self) -> Option<&ParsedSeqId> {
        self.display_defline()?.0.display_id()
    }

    /// Whether the display id (`display_id`) is a local id, as a generated query id `Query_N` is:
    /// a sequence with another display id never shows such a query
    /// (`common::database::refuse_display_ids_of_queries`). The display id is one of the
    /// definition lines' ids, so a sequence without a local id is answered without choosing it.
    pub fn display_id_is_local(&self) -> bool {
        self.set.deflines.iter().any(|defline| {
            defline
                .ids
                .iter()
                .any(|id| matches!(id, ParsedSeqId::Local(_)))
        }) && matches!(self.display_id(), Some(ParsedSeqId::Local(_)))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2380-2384,2451-2471
    // `out` holds the heading of this subject only; the title of a definition line is its own,
    // or the subject Bioseq's generated title when it is empty (`x_FillDispParams`).
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3166-3183
    /// The definition-line lines of the outfmt 0 alignment of the subject (each ending with a
    /// newline; `Length=` follows): the definition lines (`heading_shows`), the first after `>`
    /// and the others after a space, with its id (`alignment_line_id`: a `-subject` record's
    /// whose Bioseq holds no binary definition lines as a Bioseq without a Blast-def-line set,
    /// `heading_of_bioseq`, which hides a `lcl|Subject_` or `gnl|BL_ORD_ID` id, always writes the
    /// space and always shows the generated title) and its title wrapped at
    /// 60 bytes. `every_line` (of a search's own report: `lists_every_line`): the Seq-align has
    /// no `ext` when the report is made, so nothing limits the lines: a Seq-align of an ungapped
    /// search with two or more HSPs, which the
    /// formatter splits into new ones (`PrepareBlastUngappedSeqalign` above). The generated title
    /// is made once, for the first line without a title; where it throws, `Err` with the Seq-id
    /// text of NCBI's line in place of each alignment (`heading_skipped_id`).
    ///
    /// With `-html` (`html`): each line's id is its link, the id, `</a>` after a link and its
    /// anchor (`HtmlHeading::line_id`; the anchor of a record of `heading_of_bioseq` without the
    /// version, as `x_PrintDefLine` writes a Bioseq without definition lines), then a space and the
    /// HTML-encoded title wrapped; a heading with more than 8 lines (NCBI's `maxNumBdl`: the
    /// definition lines, or the strings of the positive list) hides those after the third in the
    /// "more sequence titles" box (`html_ids::more_titles`, cited there). The id link precedes
    /// the title of each line (`x_FillAlnDispParams`); where the registry throws, `Err` with the
    /// Seq-id text too (`HtmlHeading::skips`). The outer error is the report's.
    pub fn heading(
        &self,
        protein: bool,
        every_line: bool,
        html: Option<HtmlHeading<'_>>,
    ) -> std::io::Result<Result<Vec<u8>, Vec<u8>>> {
        if self.empty_handle() {
            return Ok(Err(self.skipped_id().to_vec()));
        }
        let every_line = self.lists_every_line(every_line);
        let mut out = Vec::new();
        let mut generated = None;
        let mut first = true;
        let max_lines = if every_line || self.use_this_seqid.is_empty() {
            self.set.deflines.len()
        } else {
            self.use_this_seqid.len()
        };
        let (mut shown, mut id_label, mut hides) = (0, Vec::new(), false);
        let bioseq = self.heading_of_bioseq();
        for defline in &self.set.deflines {
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2195-2198
            // `x_FillAlnDispParams` takes the label of each line's best id first, before its
            // link and title: a line without a Seq-id throws there (its best id is null), with
            // or without a limit of the lines (`heading_skipped_id`).
            if defline.ids.is_empty() {
                return Ok(Err(self.skipped_id().to_vec()));
            }
            if !every_line && !self.heading_shows(defline) {
                continue;
            }
            shown += 1;
            let start = out.len();
            out.push(if first { b'>' } else { b' ' });
            match html {
                None => alignment_line_id(defline, self.show_gis, bioseq, &mut out),
                Some(html) => {
                    if max_lines > html_ids::MAX_SHOWN_LINES && shown == html_ids::SHOWN_LINES + 1 {
                        let hidden = max_lines - html_ids::SHOWN_LINES;
                        html_ids::more_titles(&id_label, hidden, &mut out);
                        hides = true;
                    }
                    if let Some(display) = defline.display_id() {
                        match html.line_id(
                            &defline.ids,
                            display,
                            defline.gi(),
                            defline.taxid.unwrap_or(0),
                            !bioseq,
                            |out| alignment_line_id(defline, self.show_gis, bioseq, out),
                            &mut out,
                        ) {
                            Ok(label) => id_label = label,
                            Err(error) => {
                                return HtmlHeading::skips(error, || self.skipped_id().to_vec())
                                    .map(Err)
                            }
                        }
                    }
                }
            }
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2361, 2461-2463
            // The line of a Bioseq without definition lines (`heading_of_bioseq`) always has the
            // space, also after a bare `>` whose id is left out (`alignment_line_id`).
            if bioseq || !first || out.len() - start > 1 {
                out.push(b' ');
            }
            first = false;
            let title = match defline.title.as_deref() {
                Some(title) if !self.heading_generates(title) => title,
                _ => match &generated {
                    Some(text) => text,
                    None => match self.bioseq_title(protein, false) {
                        Ok(defline) => generated.insert(defline.text),
                        Err(UnknownEncoding) => return Ok(Err(self.skipped_id().to_vec())),
                    },
                },
            };
            match html {
                None => wrap_title(title, &mut out),
                Some(_) => wrap_title(&crate::report::html::html_encode(title), &mut out),
            }
            out.push(b'\n');
        }
        if hides {
            out.extend_from_slice(b"</div>");
        }
        Ok(Ok(out))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2251-2255, 2273
    /// Whether the heading shows the generated title for a definition line with the title
    /// `title` (`x_FillAlnDispParams`: an empty one; every line of a Bioseq without
    /// Blast-def-lines, `heading_of_bioseq`, whose title is the record's own, as
    /// `heading_skipped_id` has it; that of a record with binary definition lines whose titles are
    /// not all the record's own, `set_binary_lines`).
    fn heading_generates(&self, title: &[u8]) -> bool {
        title.is_empty()
            || self
                .record
                .is_some_and(|record| record.heading != RecordHeading::LinesOwnTitle)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1976-1981
    // `x_DisplayAlnvecInfo` fills each shown definition line (`x_FillDispParams`) before it
    // writes the heading, and a line without a title gets the Bioseq's generated title, whose
    // `NStr::HtmlDecode` throws where it cannot guess the encoding (a name of the taxonomy
    // database, line RG item T5; a `-subject` record's title, which its heading always generates:
    // probe `T/t5/sub`, `AB999999` for `gb|AB999999.1|`): no heading and no alignment are written,
    // the message instead, for each Seq-align of the subject (`previousId` is not set, so the
    // next one throws too).
    /// The Seq-id text (`CSeq_id::GetSeqIdString` of the Seq-align id) that outfmt 0 writes in
    /// place of the alignments of a subject whose heading (`heading`, with `every_line`) shows the
    /// generated title and NCBI cannot make it (`UnknownEncoding`), or that has a definition line
    /// without a Seq-id (`has_lineless_line`, which every heading meets); `None` otherwise.
    pub fn heading_skipped_id(&self, protein: bool, every_line: bool) -> Option<Vec<u8>> {
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1952-1981
        // `CAlnVec::GetBioseqHandle` throws on a subject whose Bioseq the scope does not get
        // (`empty_handle`), before any heading.
        if self.empty_handle() || self.has_lineless_line() {
            return Some(self.skipped_id().to_vec());
        }
        let every_line = self.lists_every_line(every_line);
        let generated = self.set.deflines.iter().any(|defline| {
            (every_line || self.heading_shows(defline))
                && self.heading_generates(defline.title.as_deref().unwrap_or_default())
        });
        if !generated || self.bioseq_title(protein, false).is_ok() {
            return None;
        }
        Some(self.skipped_id().to_vec())
    }

    /// `CSeq_id::GetSeqIdString` of the Seq-align id: the id of NCBI's line in place of each
    /// alignment of a subject whose heading it cannot make (`heading_skipped_id`).
    pub fn skipped_id(&self) -> &[u8] {
        self.skipped_id.get_or_init(|| {
            let mut id = Vec::new();
            label::content(&self.alignment_id, false, &mut id);
            id
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1580-1604
    /// This record of a query written in the place of a subject that NCBI's scope finds as that
    /// query (`report::pairwise::found_record`), by the subject's Seq-align id `id`: the
    /// description line's `catch` keeps that id (`described_id`: `AAA00001 Unknown` where the
    /// query `gb|AAA00001.1|` has a title that throws), and the line in place of each alignment
    /// names it (`skipped_id`: `GetSeqIdString` of the alignment's id, not of the Bioseq that the
    /// scope finds; showalign.cpp:1976-1981, quoted at `heading_skipped_id`).
    pub(crate) fn in_place_of(self, id: &ParsedSeqId) -> Self {
        let mut text = Vec::new();
        label::content(id, false, &mut text);
        Self {
            described_id: (!self.is_alignment_id(id)).then(|| Box::new(id.clone())),
            skipped_id: std::sync::OnceLock::from(text),
            ..self
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:226-258
    /// The Seq-ids of a query record's Bioseq where this is one (`of_record`): the key by which
    /// a report's query-anchored section tells apart the query Bioseqs that NCBI's scope finds in
    /// its subjects' places (`report::pairwise::found_record` copies one query's record for each
    /// such subject, with that subject's Seq-align id), as `CAlnMix` tells them by their Bioseq
    /// handles. Subjects found with the same Seq-ids are one Bioseq: a Seq-align id that several
    /// queries of one scope hold finds the first added of them alone
    /// (`query_bioseq::OfSeveral::FirstAdded`), so no two queries that share all their Seq-ids are
    /// both found. `None` for a database sequence's record (also a
    /// holder's and one that only writes a query's title, `set_described_as`).
    pub(crate) fn record_bioseq_ids(&self) -> Option<&[ParsedSeqId]> {
        self.record?;
        self.set
            .deflines
            .first()
            .map(|line| line.ids.as_slice())
            .filter(|ids| !ids.is_empty())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:373-407
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:393-406
    // NCBI BLAST+ 2.17.0 writes `gi|123|myword` for the record `gi|123|lcl|Subject_1 myword ...`,
    // `other` (XML2: no accession) for `gnl|lcl|Subject_2 other ...` and `gi|124|unnamed` for
    // an untitled protein `gi|124|lcl|Subject_4`, while its outfmt 5 `Hit_accession` stays
    // `Subject_1`, `Subject_2` and `Subject_4` (probe p28 of line PS, item PS15b-7).
    /// The XML ids of a `-subject` record (`of_record`) whose generated title (`bioseq_title`) is
    /// `title`: its ids after `seq_id_list` with the title's first word (an `lcl|Subject_` id among
    /// them takes the word, as in the tabular formats) make the outfmt 5 `Hit_id` and the XML2
    /// `HitDescr` id (`GetSeqIdListString` with the GI), and the XML2 accession, the label of their
    /// `Score`-best id, none where that id is local; the outfmt 5 `Hit_accession` is the label of
    /// the best of the record's own ids (`sequence::GetId` with `eGetId_Best`).
    pub fn record_xml_ids(&self, title: &[u8]) -> RecordXmlIds {
        let own = &self.target().ids;
        let listed = seq_id_list(own, first_word(title));
        let mut id = Vec::new();
        label::seqid_list_string(&listed, true, &mut id);
        let label_of = |best: Option<&ParsedSeqId>| {
            let mut out = Vec::new();
            if let Some(best) = best {
                label::format_label(best, false, &mut out);
            }
            out
        };
        let listed_accession = match find_best(listed.iter(), text_score) {
            Some(ParsedSeqId::Local(_)) => None,
            best => Some(label_of(best)),
        };
        RecordXmlIds {
            id,
            accession: label_of(find_best(own, text_score)),
            listed_accession,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2196-2202
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4648-4664
    /// Whether the outfmt 0 alignment heading shows `defline`: under a positive list only a line
    /// that `use_this_seqid` names (a line of a local id alone is not shown, nor one without a
    /// GI when the strings are GIs; probe G05 of line DI-8).
    fn heading_shows(&self, defline: &BlastDefline) -> bool {
        self.listed_by == ListedBy::Description || self.list_names(defline)
    }

    /// Whether the outfmt 0 alignment heading (`heading`, with `every_line`; a record shown by its
    /// title, `shown_as_record`: true) has a line: not where the list leaves all of them out.
    pub(crate) fn heading_shown(&self, every_line: bool) -> bool {
        self.lists_every_line(every_line)
            || (self.set.deflines.iter()).any(|defline| self.heading_shows(defline))
    }

    /// Whether the heading shows every definition line: `every_line` where the list is the
    /// database's; blast_formatter's lists are those of the Seq-aligns as the report splits them.
    fn lists_every_line(&self, every_line: bool) -> bool {
        match self.listed_by {
            ListedBy::Database => every_line,
            ListedBy::Heading | ListedBy::HeadingAndDescription => false,
            ListedBy::Description => true,
        }
    }

    /// Whether `use_this_seqid` names `defline` (or is empty).
    fn list_names(&self, defline: &BlastDefline) -> bool {
        crate::report::use_this_seq::shows(&self.use_this_seqid, defline) == Some(true)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:281-298
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:399-407
    // `GetBioseqHandleDeflineAndId` takes the id list of each line while no line had a title
    // (an empty list gives an empty string) and the label of the best id of each titled line
    // after the first titled one: a line without a Seq-id throws only there (its best id is
    // null), and the `Hit`'s `catch` writes the Seq-align id, `Unknown`, `Unknown` and 0.
    /// The outfmt 5 `Hit_id` and `Hit_def` (`DeflineSet::hit_id_and_def` with the GIs shown;
    /// an empty `Hit_def` is written `No definition line`) and `Hit_accession` (the label of
    /// the `Score`-best id of the subject Bioseq, without its version; a `general` id's tag).
    /// `None` where a definition line without a Seq-id has a title (an empty one too) and comes
    /// after the first line with a title: the `Hit` is NCBI's `catch`'s
    /// (`blast_xml::SubjectNames::of_parsed`).
    pub fn xml_hit(&self) -> Option<(Vec<u8>, Vec<u8>, Vec<u8>)> {
        let mut titled = false;
        for defline in &self.set.deflines {
            if defline.title.is_none() {
                continue;
            }
            if titled && defline.ids.is_empty() {
                return None;
            }
            titled = true;
        }
        let (id, def) = self.set.hit_id_and_def(true);
        Some((id, def, Self::accession_of(&self.target().ids)))
    }

    /// The outfmt 5 `Hit_accession` of a subject Bioseq with the Seq-ids `ids`: the label of the
    /// `Score`-best id without its version (a `general` id's tag; empty for no id).
    pub(crate) fn accession_of(ids: &[ParsedSeqId]) -> Vec<u8> {
        let mut accession = Vec::new();
        if let Some(best) = find_best(ids, text_score) {
            label::format_label(best, false, &mut accession);
        }
        accession
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:365-388
    /// The `HitDescr` of each definition line (XML2 and JSON), without the scientific names; those
    /// of the lines from the first one without a Seq-id on are not written
    /// (`blast_xml::SubjectNames::of_parsed`).
    pub fn hit_descriptions(&self) -> Vec<HitDescription> {
        self.set
            .deflines
            .iter()
            .map(|defline| {
                let mut id = Vec::new();
                label::seqid_list_string(&defline.ids, true, &mut id);
                let mut accession = Vec::new();
                if let Some(best) = defline.display_id() {
                    label::format_label(best, false, &mut accession);
                }
                HitDescription {
                    id,
                    accession,
                    title: defline.title.clone(),
                    taxid: defline.taxid.unwrap_or(0),
                    taxonomy: HitTaxonomy::Unnamed,
                }
            })
            .collect()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:935-976
    /// The definition lines of the organism report (outfmt 18, `report::tax_report`): of a
    /// database sequence, each line that a positive list keeps (`heading_shows`) with the label of
    /// its `WorstRank`-best id without version, its title (the Bioseq's generated title where it
    /// has none) and its taxid; of a `-subject` record (no `Blast-def-line`), the Bioseq's
    /// `WorstRank`-best id, its generated title and taxid 0 (`TaxDefline::of_record`). A generated
    /// title that LOSAT does not write as NCBI is a `TaxTitle::Refused` (those of the outfmt 0
    /// heading, which shows the same title, `common::database::check_shown_parsed_subject`; the
    /// one made from a source that LOSAT refuses, `SourceTaxname::Refused`, only where the report
    /// shows it). A title made from the source names the organism of the Bioseq's first source
    /// (`with_source`). NCBI BLAST+ 2.17.0 keeps the positive list in an ungapped search too
    /// (probe `T/t2/fix1` `f1.d3.*.sl*`: tblastx and `blastn -ungapped` with `-seqidlist` show the
    /// listed line alone for a subject of 2 to 5 HSPs); of an archive, the list is the Seq-align's
    /// (`under_hit_lists`), which the pieces of a split one do not have (row `d74_lsu_18`).
    ///
    /// The lines end before the first definition line without a Seq-id (none where it is the
    /// first line): NCBI's walk takes the label of the line's best id before anything else of
    /// the line (`x_FillTaxDispParams` calls `MatchSeqInSeqList`, which reads the null best id,
    /// before it looks at the positive list) and stops there. The report then takes the subject
    /// as shown, so a subject of several HSPs gives its rows once, with its first HSP
    /// (PD-LOSAT-NCBI-DEFECTS approved exception 39: NCBI's `catch` skips that mark and shows
    /// the rows again for each HSP of the subject).
    pub fn tax_deflines(&self, protein: bool) -> Vec<crate::report::tax_report::TaxDefline> {
        use crate::report::tax_report::{title_of, TaxDefline, TaxTitle};
        let label_of = |id: Option<&ParsedSeqId>| {
            let mut label = Vec::new();
            if let Some(id) = id {
                label::format_label(id, false, &mut label);
            }
            label
        };
        let refused = |reason: &str, shown_only: bool| TaxTitle::Refused {
            reason: reason.to_owned(),
            shown_only,
        };
        let generated = || -> TaxTitle {
            if let Err(reason) = self.source.name() {
                return refused(&format!("has {reason}"), true);
            }
            if let Err(reason) = self.generated_title_fetched() {
                return refused(&reason, false);
            }
            // The title of the whole Bioseq where the record has its titles (`bioseq_title`).
            title_of(self.bioseq_title(protein, false), protein)
        };
        if self.record.is_some() {
            return vec![TaxDefline {
                label: label_of(find_best(&self.target().ids, text_score)),
                title: generated(),
                taxid: 0,
            }];
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:944-947
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:1031-1034
        // `x_FillTaxDispParams` takes the label of the line's best id first, null for a line
        // without a Seq-id: the `catch` of `x_InitTaxInfoMap` drops the rest of the subject.
        // NCBI does not then mark the subject shown (`previousId`), so its next HSP shows the
        // lines before again; LOSAT shows them once (approved exception 39, the Owner's answer
        // to line RG's question Q-D1c1cb-18 of 2026-11-28): the walk ends there as a whole one.
        let mut lines = Vec::new();
        for defline in &self.set.deflines {
            if defline.ids.is_empty() {
                break;
            }
            match crate::report::use_this_seq::shows(&self.use_this_seqid, defline) {
                Some(true) => {}
                Some(false) => continue,
                // The same `catch` for a string of an archive's list that is no GI, asked of each
                // line in turn.
                None => {
                    lines.push(TaxDefline::list_throws());
                    break;
                }
            }
            lines.push(TaxDefline {
                label: label_of(defline.display_id()),
                title: match defline.title.as_deref() {
                    Some(title) if !title.is_empty() => TaxTitle::Text(title.to_vec()),
                    _ => generated(),
                },
                taxid: defline.taxid.unwrap_or(0),
            });
        }
        lines
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:1031-1034
    /// Whether the organism report's walk of the definition lines meets a line without a Seq-id
    /// (`tax_deflines` ends before it): NCBI's walk throws there, and its `catch` does not mark
    /// the subject shown (`previousId`), so NCBI reads the subject again at its next HSP
    /// (`tax_report::organism_report`). A `-subject` record has no definition lines to walk.
    pub fn tax_walk_meets_lineless_line(&self) -> bool {
        self.record.is_none() && self.has_lineless_line()
    }

    /// The FASTA form of the Seq-align id (`CSeq_id::AsFastaString`): the id of the `HitDescr`
    /// that NCBI writes in place of the rest when the taxonomy database does not know a taxid
    /// (blastxml2_format.cpp:422-428), and the id that LOSAT's refusals name.
    pub fn alignment_fasta(&self) -> Vec<u8> {
        let mut out = Vec::new();
        label::fasta(&self.alignment_id, &mut out);
        out
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:389-411
/// The Seq-id that NCBI's data loader looks the Seq-id `id` up as and compares with the ids of
/// the sequence its lookup gives (`CSeq_id_Handle::GetSeqId` of the id's handle): `id` but for a
/// PDB `chain` that the handle normalizes (`handle_changes`). The one form of a reported
/// sequence's Seq-align id (`ParsedSubject::loader_id`) and of a dropped query's Seq-id
/// (`report::query_bioseq::ScopeDatabase::serves`).
pub(crate) fn loader_seq_id(id: &ParsedSeqId) -> std::borrow::Cow<'_, ParsedSeqId> {
    match handle_changes(id) {
        Some(handle) => std::borrow::Cow::Owned(handle),
        None => std::borrow::Cow::Borrowed(id),
    }
}

/// The Seq-id of the handle of the Seq-align id `id` where it is not `id` in a way that
/// `compare` sees (`loader_seq_id`): a PDB id whose `chain` the handle normalizes
/// (`seqid::mask_handle::pdb_handle_seq_id`). A branch on the decoded id: other ids cost nothing.
fn handle_changes(id: &ParsedSeqId) -> Option<ParsedSeqId> {
    let ParsedSeqId::Pdb(pdb) = id else {
        return None;
    };
    let handle = crate::seqid::mask_handle::pdb_handle_seq_id(pdb);
    (handle.chain != pdb.chain).then_some(ParsedSeqId::Pdb(handle))
}

/// What NCBI's data loader makes of a sequence whose Seq-align id's handle has another chain
/// (`handle_lookup`, line RG-KB item 12).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum HandleLookup {
    /// No id of the sequence compares equal to the handle's Seq-id: the loader serves no Bioseq
    /// (`ParsedSubject::scope_finds_none`).
    NoBioseq,
    /// The Bioseq is made of this definition line, which holds the handle's Seq-id
    /// (`DeflineSet::bioseq_defline`), another than the Seq-align id's: its ids and title are the
    /// Bioseq's (`ParsedSubject::target`), which the description line, the titles that the
    /// heading and the organism report generate, and the tables read (probes `e15_twoline` and
    /// `e15nt` of the reviews of line RG-KB item 12: `>1AB1_A t1` for an untitled Seq-align id's
    /// line and a line `pdb|1AB1|A t1`).
    Line(usize),
    /// Another id of the sequence compares equal to it, but no definition line holds it as the
    /// load reads the ids (one definition line with the chains 321 and 65: its first pdb id is not
    /// the handle's): the load throws (`ParsedSubject::bioseq_load_throws`).
    Throws,
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:386-431
// NCBI reference (598d8ae6): c++/src/objects/seqloc/PDB_seq_id.cpp:53-67
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1359
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:58
/// What NCBI's data loader makes of the Seq-align id `id` of the sequence of the definition lines
/// `set` where its lookup gives that sequence, `None` where it serves the Bioseq of the Seq-align
/// id's line (`own_line`) as for any id: `x_GetOid` looks up the Seq-id of the id's handle
/// (`seqid::mask_handle::pdb_handle_seq_id`: of a PDB id, its normalized `chain`) and keeps the
/// sequence only where one of its ids compares equal to that Seq-id, which the stored id does not
/// where the handle changes its `chain`; the Bioseq is then built for that Seq-id, of the
/// definition line that holds it as the load reads the ids.
fn handle_lookup(set: &DeflineSet, id: &ParsedSeqId, own_line: usize) -> Option<HandleLookup> {
    let handle = handle_changes(id)?;
    if !set.ids().any(|held| compare(&handle, held) == Sic::Yes) {
        return Some(HandleLookup::NoBioseq);
    }
    match set.bioseq_defline(&handle) {
        Some(line) if line == own_line => None,
        Some(line) => Some(HandleLookup::Line(line)),
        None => Some(HandleLookup::Throws),
    }
}

/// The ids of every definition line of a subject (`ParsedSubject::all_tabular_ids`); where
/// `failed`, those of the lines before the one whose `GetSeqIdList` throws.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct AllTabularIds {
    pub ids: Vec<super::tabular::DeflineIds>,
    pub failed: bool,
}

/// The tabular ids of one definition line after `seq_id_list` with `word`.
fn defline_tabular_ids(defline: &BlastDefline, word: &[u8]) -> super::tabular::DeflineIds {
    let ids = seq_id_list(&defline.ids, word);
    let field = |kind| {
        let mut out = Vec::new();
        tabular_id(&ids, kind, &mut out);
        out
    };
    super::tabular::DeflineIds {
        id: field(TabularId::Full),
        gi: defline.gi(),
        accession: field(TabularId::Accession),
        lineless: defline.ids.is_empty(),
    }
}

/// The subjects of a `-subject` run under `-parse_deflines`, by subject index: `records` gives the
/// ids (`None`: shown as a record without the option) and title of each. LOSAT's refusals of them
/// in outfmt 0 to 4 are `check_pairwise_records` (their titles) and
/// `algorithm::common::database::refuse_described_records` (their description lines).
pub fn parsed_records<'a>(
    records: impl Iterator<
        Item = (
            Option<&'a crate::blastinput::fasta_reader::believed::BelievedIds>,
            &'a [u8],
        ),
    >,
    show_gis: bool,
) -> Vec<Option<std::sync::Arc<ParsedSubject>>> {
    records
        .map(|(ids, title)| {
            ids.map(|ids| {
                std::sync::Arc::new(ParsedSubject::of_record(ids, title).showing_gis(show_gis))
            })
        })
        .collect()
}

/// LOSAT's refusals of outfmt 0 of the subjects of `parsed_records`, in their order: those that
/// outfmt 0 shows by their parsed ids (`ParsedSubject::shown_as_record`) go through
/// `check_pairwise_record`. A call passes the result to the refusal of each of its formats that
/// shows the titles (`FormatRefusal::check`), made right after `parsed_records`; `program` names
/// the program. What a record's description line shows is refused only where a report prints
/// that line (`algorithm::common::database::refuse_described_records`).
pub fn check_pairwise_records(
    subjects: &[Option<std::sync::Arc<ParsedSubject>>],
    protein: bool,
    program: &str,
) -> anyhow::Result<()> {
    subjects
        .iter()
        .flatten()
        .filter(|subject| !subject.shown_as_record())
        .try_for_each(|subject| check_pairwise_record(subject, protein, program))
}

/// LOSAT's refusal of a `-subject` record in outfmt 0, as of a database sequence
/// (`algorithm::common::database::check_shown_parsed_subject`): a protein title that NCBI's
/// `x_CleanAndCompress` reads past the end of.
fn check_pairwise_record(
    subject: &ParsedSubject,
    protein: bool,
    program: &str,
) -> anyhow::Result<()> {
    let (_, title) = subject.description(protein);
    if protein && title.reads_past_end {
        return Err(subject.record_refusal(
            concat!(
                "has a title ",
                crate::report::defline::punctuation_title!(
                    "NCBI BLAST+ 2.17.0 crashes in outfmt 0"
                )
            ),
            program,
        ));
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:336-359
/// `s_WrapOutputLine`: `title`, with a newline after the first white space at or after each
/// multiple of 60 bytes.
pub fn wrap_title(title: &[u8], out: &mut Vec<u8>) {
    let mut do_wrap = false;
    for (i, &c) in title.iter().enumerate() {
        if i > 0 && i % 60 == 0 {
            do_wrap = true;
        }
        out.push(c);
        if do_wrap && (c.is_ascii_whitespace() || c == 11) {
            out.push(b'\n');
            do_wrap = false;
        }
    }
}

/// Whether NCBI's XML and outfmt 0 reports join the hits of two subjects whose Seq-align ids
/// (`ParsedSubject::alignment_id`, or `BelievedIds::best` of a `-subject` record) are `a` and `b`
/// when they follow each other in a hit list: the ids match (`CSeq_id::Match`, which holds when
/// `Compare` gives `e_YES`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:478-487
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1750-1757
pub fn joined_in_reports(a: &ParsedSeqId, b: &ParsedSeqId) -> bool {
    compare(a, b) == Sic::Yes
}

// No NCBI counterpart: NCBI joins any following hits whose Seq-align ids match
// (`joins_in_hit`); copies are the pairs of them that are one Bioseq for its scope.
/// Whether `later`, which follows `earlier` in a hit list, is a copy of `earlier`'s record: their
/// Seq-align ids match (`joined_in_reports`) and they have the same definition lines but for
/// their taxids, so the reports show them as one Bioseq (`rank_own_bioseq_in_hit`). The tabular
/// coverage compares the ids' FASTA strings instead (`tabular::subject_coverage`). NCBI shows that hit
/// with the names of the copy its lookup gives first, and each alignment with the letters of the
/// copy its scope holds for the Seq-align id; the reports that read the Bioseq refuse either
/// subject where another sequence holding its Seq-align id is not shown as it (`fetched`: other
/// letters, other taxids where they are written), so the copies' names and letters are the same.
pub fn joins_as_copy(earlier: &ParsedSubject, later: &ParsedSubject) -> bool {
    let without_taxid = |defline: &BlastDefline| BlastDefline {
        taxid: None,
        ..defline.clone()
    };
    joined_in_reports(&earlier.alignment_id, &later.alignment_id)
        && earlier.set.deflines.len() == later.set.deflines.len()
        && earlier
            .set
            .deflines
            .iter()
            .zip(&later.set.deflines)
            .all(|(a, b)| without_taxid(a) == without_taxid(b))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:478-487 (cited at
// `joined_in_reports`)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1766
/// Whether `later`, which follows `earlier` in a hit list, is shown in `earlier`'s hit by the
/// reports that join following hits (`joined_in_reports`): their Seq-align ids match, before a
/// sort and in the reread after it (`x_pairwise_par::hit_continues`), for two `-subject` records,
/// copies of one database record (`joins_as_copy`) and two database sequences that are no copies
/// (such as `pdb|1ABC|` and `pdb|1ABC|A`, a blank chain matching any chain; line WQA
/// D63-presort-join). Only copies are one Bioseq for NCBI's scope: the others are each their own,
/// each alignment showing its own sequence (`pairwise::section_hsps`,
/// `rank_own_bioseq_in_hit`). Two subjects of blast_formatter's hits
/// ([`ParsedSubject::in_hit`]): whether the hits are one.
pub fn joins_in_hit(earlier: &ParsedSubject, later: &ParsedSubject) -> bool {
    if let (Some(earlier), Some(later)) = (earlier.hit, later.hit) {
        return earlier == later;
    }
    joined_in_reports(&earlier.alignment_id, &later.alignment_id)
}

/// `joins_in_hit` of the subjects of ranks (or subject indices) `earlier` and `later` of `parsed`
/// (the subjects with parsed Seq-ids): false where either has none.
pub fn rank_joins_in_hit(
    parsed: &[Option<std::sync::Arc<ParsedSubject>>],
    earlier: usize,
    later: usize,
) -> bool {
    match (
        parsed.get(earlier).and_then(Option::as_deref),
        parsed.get(later).and_then(Option::as_deref),
    ) {
        (Some(earlier), Some(later)) => joins_in_hit(earlier, later),
        _ => false,
    }
}

// No NCBI counterpart: NCBI reads its hits as it writes them; LOSAT models a pairwise report's
// reads before the rows exist, and this is the one owner of the join of a search's models and
// writers.
/// The join of a search's subjects that its pairwise report makes and that every model of the
/// report's reads makes as it does (`QueryGroup::read_order`, `QueryGroup::sorted`,
/// `writer_reads`; each program's `pairwise_read_order`, for the loads of a database's subjects
/// and the reads of the `-subject` records, `SeqAlignReads::of_batch`; the described subjects;
/// the writers' `QuerySections::joins`), of the keys whose subjects with parsed Seq-ids `parsed`
/// gives (a key without parsed Seq-ids joins nothing): a subject joins the hit before, before
/// the sort and in the reread after it, where their Seq-align ids match (`joins_in_hit`: two
/// `-subject` records, line DBID item s7sort; copies of one database record; two database
/// sequences that are no copies, lines WQA D63-sh1 and D63-presort-join).
pub fn search_joins<'p, P>(parsed: P) -> impl Fn(u32, u32) -> bool + Copy + use<'p, P>
where
    P: Fn(u32) -> Option<&'p ParsedSubject> + Copy,
{
    move |earlier: u32, later: u32| match (parsed(earlier), parsed(later)) {
        (Some(earlier), Some(later)) => joins_in_hit(earlier, later),
        _ => false,
    }
}

/// `search_joins` of the subjects of ranks (or subject indices) of `parsed` (the subjects with
/// parsed Seq-ids).
pub fn rank_search_joins(
    parsed: &[Option<std::sync::Arc<ParsedSubject>>],
) -> impl Fn(u32, u32) -> bool + Copy + '_ {
    search_joins(move |at: u32| parsed.get(at as usize).and_then(Option::as_deref))
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-260
/// Whether two subjects of a database search are one Bioseq for NCBI's scope: copies of one record
/// (`joins_as_copy`) with one Seq-align id. Another id loads by itself, whatever record it finds.
pub fn one_bioseq(a: &ParsedSubject, b: &ParsedSubject) -> bool {
    a.alignment_id == b.alignment_id && joins_as_copy(a, b)
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-260
/// Whether subject `own`, whose HSPs the hit of subject `shown` shows (ranks or subject indices
/// of `parsed`, the subjects with parsed Seq-ids), is a Bioseq of its own for NCBI's scope, which
/// a query-anchored section gives its own row (`CAlnMix` tells its sequences apart by Bioseq
/// handle; `pairwise::section_hsps`): a `-subject` record (`ParsedSubject::of_record`), a
/// database sequence (no `hit`) of another Seq-align id or that is no copy of `shown`'s record
/// (`joins_as_copy`; `parsed` holds one record for two Seq-align ids whose lookups give one
/// sequence, but each id loads by itself, and the section takes the row that the loads give,
/// [`HitLoads::anchored_row_in`]), which that hit shows where their Seq-align ids match
/// (`joins_in_hit` of a search; blast_formatter's reread by the Seq-align ids: its Seq-id is
/// another, whose Bioseq the scope gives), or another subject of blast_formatter's hits
/// ([`ParsedSubject::in_hit`]), which makes one subject of each
/// Bioseq that the Seq-align ids find: also each definition line's of one database sequence
/// (`bioseq_line`; NCBI BLAST+ 2.17.0 labels the rows of `gb|AAA00001.1|` and `gb|AAA00001|` of
/// one sequence `AAA00001.1` and `AAA00001.2`, blast_formatter row `sh1_ids_one_hs2_3`). Copies of
/// one record are one Bioseq; subjects without parsed Seq-ids keep their hit's row.
pub fn rank_own_bioseq_in_hit(
    parsed: &[Option<std::sync::Arc<ParsedSubject>>],
    shown: usize,
    own: usize,
) -> bool {
    if rank_is_record(parsed, own) {
        return true;
    }
    let subject = |at: usize| parsed.get(at).and_then(Option::as_deref);
    match (subject(shown), subject(own)) {
        (Some(shown), Some(own)) => match (shown.hit, own.hit) {
            (None, None) => !one_bioseq(shown, own),
            (Some(_), Some(_)) => true,
            _ => false,
        },
        _ => false,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:142-165
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153
/// Whether the HSPs of subject `own`, which the `Hit` of subject `shown` shows (keys of both
/// `parsed`, the subjects with parsed Seq-ids, and `loads`, what the reports do at each subject),
/// are the `catch`'s in outfmt 5, XML2 and JSON: each HSP's `try` gets the Bioseq handle of its
/// own Seq-align's subject, so the HSPs of a subject that is a Bioseq of its own
/// ([`rank_own_bioseq_in_hit`]) are the `catch`'s (`Some(true)`) where its load throws
/// (`HitLoad::Throws`, `HitLoads::load_joined`; a copy of its record after it throws as it does)
/// or NCBI's scope gets no Bioseq for it ([`ParsedSubject::scope_finds_none`]), and are written
/// whole (`Some(false)`) otherwise, whatever the `Hit`'s subject does (line WQA D63-presort-join,
/// probe p15 rows a and b). `None` where the HSPs read the `Hit`'s subject (`own` is `shown`, a
/// copy of its record, a blast_formatter subject that a hit holds, or a subject without parsed
/// Seq-ids): the writer keeps the `Hit`'s state (`blast_xml::writer::HspSink::subject`). The one
/// rule of every program's XML adapter (`XmlSubjects::hsps_caught` for the reports that name
/// their subjects by `XmlSubjects`).
pub fn hsps_caught_in_hit(
    parsed: &[Option<std::sync::Arc<ParsedSubject>>],
    loads: &HitLoads,
    shown: usize,
    own: usize,
) -> Option<bool> {
    if own == shown || !rank_own_bioseq_in_hit(parsed, shown, own) {
        return None;
    }
    let unserved = parsed
        .get(own)
        .and_then(Option::as_deref)
        .is_some_and(ParsedSubject::scope_finds_none);
    Some(loads.load(own) == HitLoad::Throws || unserved)
}

/// Subjects 0 and 1 for the tests of each program's `pairwise_read_order`: the `-subject`
/// records `emb||LOCUSY x` and `gb||LOCUSY y` read with `-parse_deflines` (one name under two
/// types), which the writer shows in one hit (`joins_in_hit`) and which are no copies of one
/// record (`joins_as_copy`: other titles). A model that joined them as copies only would read
/// two hits (review 2 of line DBID item s7sort, note a).
#[cfg(test)]
pub fn records_joined_in_hit() -> Vec<Option<std::sync::Arc<ParsedSubject>>> {
    let record = |kind: fn(crate::seqid::model::TextseqId) -> ParsedSeqId, title: &[u8]| {
        record_of(
            kind(crate::seqid::model::TextseqId {
                name: Some(b"LOCUSY".to_vec()),
                ..Default::default()
            }),
            title,
        )
    };
    let records = vec![
        record(ParsedSeqId::Embl, b"x"),
        record(ParsedSeqId::Genbank, b"y"),
    ];
    assert!(rank_joins_in_hit(&records, 0, 1));
    assert!(!joins_as_copy(
        records[0].as_deref().unwrap(),
        records[1].as_deref().unwrap()
    ));
    records
}

/// The `-subject` record of the one id `id` and the title `title` read with `-parse_deflines`
/// (`ParsedSubject::of_record`), for tests.
#[cfg(test)]
pub fn record_of(id: ParsedSeqId, title: &[u8]) -> Option<std::sync::Arc<ParsedSubject>> {
    let ids = crate::blastinput::fasta_reader::believed::BelievedIds::new(
        vec![id],
        crate::report::archive::bioseq::SeqLocStrand::Unknown,
    );
    Some(std::sync::Arc::new(ParsedSubject::of_record(&ids, title)))
}

/// Whether subject `index` of `parsed` (the subjects with parsed Seq-ids) is a `-subject` record
/// (`ParsedSubject::of_record`).
pub fn rank_is_record(parsed: &[Option<std::sync::Arc<ParsedSubject>>], index: usize) -> bool {
    parsed
        .get(index)
        .and_then(Option::as_deref)
        .is_some_and(|subject| subject.record.is_some())
}

/// Where NCBI's scope looks the `-subject` records up by their ids one by one, which
/// `refuse_weak_records` refuses.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RecordLookups {
    /// The archive (outfmt 11) lists each record as `archive_listed` finds it, whatever the hits:
    /// LOSAT writes that list and refuses only where `archive_listed` does.
    Archive,
    /// The reports of a query batch whose prefetch `PRE_FETCH_SEQS_LIMIT` turns off, or whose
    /// prefetch fails, read the batch's records with hits one by one: a family of records shows
    /// the one that the scope finds first. A pairwise report (outfmt 0 to 4) that sorts its hits
    /// reads them in the sorted order (`SeqAlignReads::of_batch`).
    PrefetchOff,
}

impl RecordLookups {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1066-1133 (cited at
    // `algorithm::common::database::PrefetchFormat::report_rows`)
    /// The lookups of the `-subject` records that `program`'s report of `format` makes (`spec`:
    /// its field list, `None` for the default fields and the formats that are no table): the
    /// archive's (outfmt 11, whatever the prefetch); in a query batch whose reports read the
    /// records one by one (its prefetch off, `refuse_weak_batches`), those of a report whose rows
    /// read the subjects (not the Seq-annots 8, 9 and 12, as `PrefetchFormat::report_rows`; a
    /// table of fields that read them, `TabularSpec::subject_fetch`, the rule of the reads that
    /// blastp's batches refuse, `PrefetchFormat::report_rows`: `slen` alone reads none, as the
    /// scope's length of a Seq-align id does not take a weakly found record, probes sl1, sl2 and
    /// bxsl of line DBID item s7wk-pscut review 2, `blastdb-ids-20261021/R/ad72/pscutrv2/work/p/`,
    /// unlike `TabularSpec::reads_subject`), but outfmt 18, whose
    /// report of the subjects' taxids shows NCBI's bytes there (line DBID item S7,
    /// `blastdb-ids-20261021/R/ad63/s7wk/p1/`, o18pf); `None` for the others and for a `format`
    /// of `None` (an outfmt that NCBI's reading refuses, which writes no report). The order of a
    /// batch's reads is its `SeqAlignReads`' (`SeqAlignReads::of_batch`).
    pub fn of(
        format: Option<crate::blastinput::app::ReportFormat>,
        spec: Option<&crate::report::tabular::TabularSpec>,
        program: crate::blastinput::app::Program,
    ) -> Option<Self> {
        use crate::blastinput::app::ReportFormat;
        match format {
            Some(ReportFormat::ArchiveFormat) => Some(RecordLookups::Archive),
            Some(
                ReportFormat::TaxFormat
                | ReportFormat::AsnText
                | ReportFormat::AsnBinary
                | ReportFormat::JsonSeqalign,
            ) => None,
            Some(_)
                if spec.is_none_or(|spec| {
                    spec.subject_fetch(program) != crate::report::tabular::SubjectFetch::Never
                }) =>
            {
                Some(RecordLookups::PrefetchOff)
            }
            _ => None,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:673-678 (cited at blastp's
// `report_prep::seq_align_subjects`)
/// The `-subject` records that the reports of one query batch read (or its prefetch loads), in
/// NCBI's read order: the subjects of the batch's Seq-aligns in the order of its reports (queries
/// in order, each query's final hit list in the order that its writers write it), each record once
/// where it follows itself (a subject's HSPs follow each other in its list); where the batch reads
/// one by one and its pairwise report sorts its hits, the order of the sorted reports'
/// reads (`SeqAlignReads::of_batch`). The one form in which the refusals take a batch's reads
/// (`refuse_weak_batches`, `refuse_weak_reads`), whose rule is in order (`refuse_batch_reads`: a
/// read finds the records held before it, never one read after it). Each program makes it from
/// the hit lists that its writers write, after its last step that orders or cuts them
/// (`SeqAlignReads::of_batch`; blastp, psiblast and deltablast by each format's reads, whose
/// pairwise ones are in the writer's order, `report_prep::RecordReads::format_loads`), never in
/// another order than its reports': line DBID item s7wk-pscut, combined review B1
/// (`blastdb-ids-20261021/R/ad73/s7cmbrv/`): tblastx's sorted (query, subject) pairs and blastn's
/// hit lists before their final sort gave the file's order, and the in-order rule wrote a weakly
/// found record's bytes where NCBI shows the other.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct SeqAlignReads(Vec<usize>);

impl SeqAlignReads {
    /// The reads of the subjects `subjects` of a batch's Seq-aligns, in the reports' order.
    pub fn of_report(subjects: impl IntoIterator<Item = usize>) -> Self {
        let mut reads = SeqAlignReads::default();
        reads.extend(subjects);
        reads
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1530 (cited at
    // `hit_sort::ReportSort::sorts`)
    /// The reads of a query batch of the queries `queries` (by query index) whose Seq-aligns'
    /// subjects are `seq_aligns` (in the reports' order, `of_report`) and which reads its records
    /// one by one or not (`one_by_one`), for a format whose report reads them as `reading` (its
    /// `report::pairwise::PairwiseReading` where it is a pairwise one, outfmt 0 to 4; `None` for
    /// the others). Where the batch reads one by one and the report sorts its hits
    /// (`ReportSort::sorts_hits`, `-sorthits` 1 to 4), each query's report's reads in their order,
    /// `read_order` of the query (the program's model of what the writer reads,
    /// `x_pairwise_par::QueryGroup::read_order`, the one that its `-db` reports' loads take), in
    /// `PairwiseReads::subjects`' order, the queries in theirs: NCBI's formatter sorts each
    /// query's Seq-aligns before its description lines and alignments, which read the records, so
    /// a record is looked up in the sorted order, and one whose id finds a record looked up before
    /// it shows that one (`refuse_batch_reads`; probes of line DBID item s7sort,
    /// `blastdb-ids-20261021/R/ad73/s7sort/p/`: blastp, blastn, blastx, tblastn and tblastx, b1s3,
    /// sorted `pir||ABCD` before `pir|ABCD|`, shows the one for the other; b1s1 and b2s3, the
    /// finder first, NCBI's bytes). Otherwise the Seq-aligns' order (`of_report`): the reports'
    /// where they do not sort the hits, and a batch that prefetches loads its records at once,
    /// before its reports (`refuse_weak_batches`). `read_order` runs only for a batch that reads
    /// one by one with a report that sorts its hits.
    pub fn of_batch(
        reading: Option<crate::report::pairwise::PairwiseReading>,
        one_by_one: bool,
        queries: std::ops::Range<usize>,
        seq_aligns: impl IntoIterator<Item = usize>,
        mut read_order: impl FnMut(
            usize,
            crate::report::pairwise::PairwiseReading,
        ) -> anyhow::Result<PairwiseReads>,
    ) -> anyhow::Result<Self> {
        match reading.filter(|reading| one_by_one && reading.sort.sorts_hits()) {
            Some(reading) => {
                let mut reads = SeqAlignReads::default();
                for query in queries {
                    reads.extend(read_order(query, reading)?.subjects());
                }
                Ok(reads)
            }
            None => Ok(SeqAlignReads::of_report(seq_aligns)),
        }
    }

    /// Adds the subjects `subjects`, read after those before, each once where it follows itself.
    pub fn extend(&mut self, subjects: impl IntoIterator<Item = usize>) {
        for subject in subjects {
            if self.0.last() != Some(&subject) {
                self.0.push(subject);
            }
        }
    }

    /// The reads in their order.
    pub fn iter(&self) -> impl Iterator<Item = usize> + '_ {
        self.0.iter().copied()
    }
}

/// The `-subject` records with hits in the query batches of a run so far, by subject index: the
/// records that NCBI's scope holds after those batches, each batch's prefetch or reports having
/// loaded its records with hits (`refuse_weak_batches`; psiblast's prefetch those beyond the
/// formatter's cut, and its PSSM every subject that it includes, `refuse_weak_reads`). A program
/// that writes its reports in several calls keeps one for the run (one for each format where its
/// reads depend on the format, `FormatRecordHits`), to which each call adds its records after its
/// refusals. It keeps the kind keys of the held records with parsed ids
/// (`HeldKinds`), which a refusal first needs (`RecordHits::keyed`), and then those of the records
/// added since only: a call's refusal costs its own records, not the run's (deltablast's round 1
/// makes one call for each query and subject; line DBID item s7wk-dl, review 1 B1).
#[derive(Debug, Default)]
pub struct RecordHits {
    with_hits: Vec<bool>,
    /// The records added since `kinds` last took them (`keyed`).
    unkeyed: Vec<usize>,
    kinds: HeldKinds,
    /// Whether one of the run's calls so far wrote the run's first archive (outfmt 11), whose
    /// lookups fixed each record's listing for the rest of the run (`refuse_archive_reads`).
    archived: bool,
}

impl RecordHits {
    /// Adds the records `subjects` (by subject index; a record may come more than once).
    pub fn add(&mut self, subjects: impl IntoIterator<Item = usize>) {
        for subject in subjects {
            if self.with_hits.len() <= subject {
                self.with_hits.resize(subject + 1, false);
            }
            if !self.with_hits[subject] {
                self.with_hits[subject] = true;
                self.unkeyed.push(subject);
            }
        }
    }

    /// The records with hits so far, with the kind keys of those of them with parsed ids in
    /// `records` (the run's records, by the same subject indices), each key with the least record
    /// that holds it.
    fn keyed(
        &mut self,
        records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
    ) -> &Self {
        for index in self.unkeyed.drain(..) {
            if let Some(ids) = records.get(index).copied().flatten() {
                self.kinds.hold_least(index, ids);
            }
        }
        self
    }
}

/// The `-subject` records with hits in a run's calls so far, one set for each of the run's formats
/// (by the format's index among them): each format's reports are those of its command line's run
/// (a library search that writes several formats, `api::local_blast`), whose scope holds what that
/// run's batches read, its reports by its own rows. A program whose reads depend on the format
/// keeps one for the run: blastx (`RecordsParsed::hits`; its reports read the records where the
/// format's lookups do) and blastp, psiblast and deltablast (`BlastpReports::record_hits`; each
/// format's reports read the rows that it shows, `report_prep::RecordReads::format_loads`, and
/// the PSSM reads every format's). Line DBID item s7wk-pscut, combined review S1
/// (`blastdb-ids-20261021/R/ad73/s7cmbrv/`): a later format's check in a later call missed the
/// records that only its reports read in an earlier call where the run kept the first format's.
#[derive(Debug, Default)]
pub struct FormatRecordHits(Vec<RecordHits>);

impl FormatRecordHits {
    /// The records with hits held for the format `format` (its index among the run's formats).
    pub fn format(&mut self, format: usize) -> &mut RecordHits {
        if self.0.len() <= format {
            self.0.resize_with(format + 1, RecordHits::default);
        }
        &mut self.0[format]
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753 (`s_PreFetchSeqs`
// counts the Seq-aligns of one batch's results)
// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:304-312 (the archive in place of
// the prefetch and the reports; blastp_app.cpp:280-288, blastx_app.cpp:283-291,
// tblastn_app.cpp:294-302 and tblastx_app.cpp:197-205 alike)
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1768-1784 (`x_InitBioseq_Info`: an
// id's first lookup resolves it, and a resolved id keeps its sequence)
// NCBI reference (598d8ae6): c++/include/objmgr/impl/scope_info.hpp:569-572 (`NeedsReResolve`
// only of an id that found none)
/// LOSAT's refusal (`refuse_weak_records`) of the `-subject` records `records` in a run's reports
/// whose lookups are `lookups` (`RecordLookups::of` the format): the archive's, of all the records;
/// otherwise per query batch of `batches`, the run's batches in order (or those of a call, whose
/// earlier calls' records are `earlier`), each with whether its reports read the records one by
/// one (its prefetch off or failing, `common::database::BatchPrefetch::report_batches`, or
/// BLASTX's `native::BatchPrefetch::loads_one_by_one`) and its records with hits that the scope
/// reads (by subject index, a record maybe more than once: one that reads one by one, those that
/// its reports read; another, those that its prefetch loads, psiblast's also beyond the
/// formatter's cut, blastp's `ReportValues::record_reads`; `SeqAlignReads::of_batch`, whose error,
/// that of a model of the batch's sorted reports, is the refusal's): in a batch that reads one by
/// one, of its records that had no hits in the earlier batches, each in the order of the batch's
/// reads against the batch's records read before it and the records of the earlier batches
/// (`earlier` and those of the batches before it in `batches`; `refuse_batch_reads`). NCBI's
/// prefetch counts the Seq-aligns of one batch, so a batch whose own count stays within the limit
/// reads each record by its own id (probe `blastdb-ids-20261021/R/ad68/s7wkrv1/work/blk/`,
/// xye_b1pf); its scope keeps the records loaded in the run's earlier batches, by their prefetch
/// or by their reports, and a batch that reads one by one finds them weakly (probes
/// `blastdb-ids-20261021/R/ad63/s7wk/i8/probe/`, p_b1pf0, p_A, and `i8c/probe/`, pe_A, n_A, xe_A,
/// ps_A; a later batch whose prefetch is on reads its own: pe_B, n_B, xe_C; line DBID item S7),
/// but a record that the scope holds finds itself by its own id (`refuse_batch_reads`; probes
/// `blastdb-ids-20261021/R/ad70/s7wkrv2/work/p/`, a1, a3b, a7, tx1). psiblast's prefetch loads
/// the records beyond its `-max_target_seqs` cut (probes `blastdb-ids-20261021/R/ad70/pscut/i1/
/// probe/`, pscut; line DBID item s7wk-pscut); the reads of its PSSM are `refuse_weak_reads`'s.
/// Where no batch reads one by one (the default prefetch), nothing is refused.
///
/// The archive's (outfmt 11) lookups are `refuse_archive_reads`'s: an id's first lookup in NCBI's
/// scope that finds a sequence fixes it for the rest of the run, `WriteArchive`'s own lookups
/// included, so the run's first archive fixes each record's listing and a later archive repeats
/// it. Where no batch prefetches before its archive, which in an archive's run is the run's one
/// answer for every batch (`common::database::PrefetchFormat`: never for blastn, blastp, blastx,
/// tblastn and tblastx, whose applications write the archive in place of the prefetch and the
/// reports), nothing is loaded before the first archive, which lists the records as
/// `archive_listed`, and a later call's archive repeats that listing: `earlier`, the records with
/// hits of the run's earlier batches, read after the first archive, are not loaded as themselves
/// for it (held only where the batches prefetch). Line DBID item s7wk-a11's probe cells n2, n3
/// and nub (`blastdb-ids-20261021/R/ad70/a11/i1/probe/`), NCBI's bytes: blastn's later call
/// (BATCH_SIZE=1, or the call of the epilog) had taken the earlier batches' records for loaded and
/// refused.
pub fn refuse_weak_batches(
    records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
    lookups: RecordLookups,
    listing: &ArchiveListing,
    earlier: &mut RecordHits,
    batches: impl IntoIterator<Item = (bool, anyhow::Result<SeqAlignReads>)>,
    program: &str,
) -> anyhow::Result<()> {
    let batches: Vec<(bool, anyhow::Result<SeqAlignReads>)> = batches.into_iter().collect();
    // Nothing held, but whether the run's first archive is written (`RecordHits::archived`).
    let mut none_held = RecordHits {
        archived: earlier.archived,
        ..RecordHits::default()
    };
    let none =
        lookups == RecordLookups::Archive && batches.iter().all(|(one_by_one, _)| *one_by_one);
    refuse_weak_reads(
        records,
        Some(lookups),
        listing,
        true,
        if none { &mut none_held } else { &mut *earlier },
        batches
            .into_iter()
            .map(|(one_by_one, batch)| (one_by_one, batch, std::iter::empty())),
        program,
    )?;
    earlier.archived |= none_held.archived;
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:256-309
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:420-450
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:490-497
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:518-533
/// `refuse_weak_batches` of a call whose query batches may also make a PSSM (psiblast's and
/// deltablast's), for a format of lookups `lookups` (`RecordLookups::of`; `None` for one whose
/// reports NCBI's scope does not look up or whose bytes do not change by it, such as outfmt 8, 9,
/// 12 and 18 and a table of fields that read no subject). Each batch of `batches` (the call's, in
/// order) comes with whether it reads one by one, the records that its reports read or its
/// prefetch loads (`SeqAlignReads::of_batch`, or its error, as `refuse_weak_batches`) and those
/// that its PSSM reads, every subject that it includes, in their order (none where the call makes
/// no PSSM; in a batch that prefetches, records that the prefetch loaded, which only the
/// archive's check reads, `refuse_archive_reads`). NCBI makes a batch's PSSM after its
/// reports (`PrintOneResultSet`, then `ComputePssmForNextIteration`), whatever the format, and
/// reads each subject's letters by its Seq-align id (`refuse_batch_reads`): in a batch that reads
/// one by one, the reports' records are refused as `refuse_weak_batches` does (where `lookups`
/// says so), then the PSSM's reads in their order, each against the records held before it, never
/// a record against one read after it (`seqid::relation::weak_keys` is one-way for some ids,
/// `pir|ABCD|` finding `pir||ABCD`). Probes of line DBID item
/// s7wk-pscut: psw2 (`blastdb-ids-20261021/R/ad70/pscut/i1/probe/`) and pw2f, ge8, ge6f (outfmt
/// 8 and a table of fields that read no subject, `R/ad71/pscutrv1/work/p/`): the PSSM takes the
/// weakly found record's letters; p1: the reports' `pir|ABCD|`, then the PSSM's `pir||ABCD`,
/// which finds nothing (NCBI's bytes); p2, the other way round: the PSSM's `pir|ABCD|` finds the
/// reports' `pir||ABCD`. The refusal comes before any byte of the call (the callers check it
/// before the call's reports), also where NCBI writes the batch's reports before its PSSM reads
/// the record (review 2 of line DBID item s7wk-pscut, N2): a refused run writes no report. The
/// archive's lookups (`RecordLookups::Archive`) are `refuse_archive_reads`'s, where
/// `archive_written` says that the archive is written at the call's batch; it is not for a
/// result of deltablast's round 1 other than its batch's last (blastp's `DeltaResult::last`):
/// NCBI prefetches all of the batch's results, then writes the batch's one archive
/// (`deltablast_app.cpp:490-497`), so the loads before it are checked at the last result's call,
/// with `records` the run's and `earlier` holding the loads of the batch's earlier results, and
/// only that call's archive fixes the run's listing (`RecordHits::archived`; line DBID s7dl
/// review 5, B1). An earlier result's call checks no load and fixes no listing: it refuses where
/// `archive_listed` of its own records (the first result's, the run's) is not sure of NCBI's
/// choice, and its PSSM's reads, which come after the batch's archive
/// (`deltablast_app.cpp:518-533`), against that listing (line DBID s7dl review 6, N2).
pub fn refuse_weak_reads<P: IntoIterator<Item = usize>>(
    records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
    lookups: Option<RecordLookups>,
    listing: &ArchiveListing,
    archive_written: bool,
    earlier: &mut RecordHits,
    batches: impl IntoIterator<Item = (bool, anyhow::Result<SeqAlignReads>, P)>,
    program: &str,
) -> anyhow::Result<()> {
    let batches: Vec<(bool, anyhow::Result<SeqAlignReads>, Vec<usize>)> = batches
        .into_iter()
        .map(|(one_by_one, reads, pssm)| (one_by_one, reads, pssm.into_iter().collect()))
        .collect();
    // The archive's list of the records (`listing`, the run's `archive_listed`), which each
    // batch's archive writes, and whether the run's first archive is written (by an earlier call,
    // `RecordHits::archived`), or the loads are checked at a later call (`archive_written` false).
    let mut archive = match lookups {
        Some(RecordLookups::Archive) => {
            listing.check(program)?;
            Some(ArchiveCheck {
                listed: listing,
                loads_checked: earlier.archived || !archive_written,
            })
        }
        _ => None,
    };
    if archive.is_none()
        && !batches
            .iter()
            .any(|(one_by_one, _, pssm)| *one_by_one && (lookups.is_some() || !pssm.is_empty()))
    {
        return Ok(());
    }
    let mut held = HeldBefore::of(earlier.keyed(records));
    for (one_by_one, reads, pssm) in batches {
        let reads = reads?;
        if let Some(archive) = archive.as_mut() {
            refuse_archive_reads(
                records,
                archive,
                &mut held,
                (one_by_one, &reads, &pssm),
                program,
            )?;
            continue;
        }
        if one_by_one {
            refuse_batch_reads(records, &held, (&reads, lookups), &pssm, program)?;
        }
        held.add(records, reads.iter().chain(pssm.iter().copied()));
    }
    // The run's later calls follow the listing of its first archive, which this call's first
    // batch wrote or an earlier call did (none where the call has no batch: no archive, and none
    // before the archive is written).
    if archive_written && archive.is_some_and(|archive| archive.loads_checked) {
        earlier.archived = true;
    }
    Ok(())
}

/// The archive's list of a call's records (`archive_listed`) and whether the loads before the
/// run's first archive are checked (`refuse_loaded_before_archive`), at the call's first batch or
/// by an earlier call of the run (`RecordHits::archived`): the run's first archive fixes each
/// record's listing, so the loads of the later batches and calls change none.
struct ArchiveCheck<'l> {
    listed: &'l ArchiveListing,
    loads_checked: bool,
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:262-311
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:715-772
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1066-1088
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2301
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:490-497
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:518-533
/// `refuse_weak_reads`'s step of one query batch of an archive (outfmt 11; `records` the call's,
/// as `archive_listed`, the run's for psiblast, whose calls hold every `-subject` record, and for
/// the last result of deltablast's batch): the
/// batch reads one by one or not, with its reads and its PSSM's (`refuse_weak_reads`'s), and
/// `held` holds the records loaded before it (`earlier`, the run's earlier calls' loads, and the
/// call's earlier batches'). Each batch's `WriteArchive` looks every record up in file order
/// (`archive_listed`, of `archive`, which also refuses where NCBI's choice is not sure). An id's
/// first lookup in NCBI's scope that finds a sequence fixes it for the rest of the run, the
/// archive's own lookups included (`refuse_weak_batches`), so the run's first archive fixes each
/// record's listing and a later archive repeats it: reads made between the two do not change it
/// (line DBID s7dl review 3, B1, `blastdb-ids-20261021/R/ad78/s7dlrv3/work/p/`: z.ps.sp.VU.A.*,
/// whose second archive NCBI writes as in the cell without the PSSM; c.ps.sp.w.B.pd.f11, whose
/// PSSM made after the archive takes the letters of the record that the archive's lookup found).
/// LOSAT writes `archive_listed`. Two reads around the archives can make NCBI's differ:
/// - psiblast's prefetch, which runs before its archive only at `PRE_FETCH_SEQS_LIMIT=2147483647`
///   (`s_PreFetchSeqs` takes `INT_MAX` before `s_IsPrefetchFormat`, which leaves the archive out;
///   `common::database::PrefetchFormat`): a batch that does not read one by one loads the records
///   with hits of its Seq-aligns at once, each as itself, before its archive looks the records
///   up, and those of the run's earlier calls and of the call's earlier batches stay loaded
///   (`held`). The first archive follows the loads before it, not those of the call's later
///   batches (x.ps.i1.VU.A.pm, two queries in one call: the first query's archive follows the
///   load of `pir||ABCD` alone and lists it for `pir|ABCD|` too, which LOSAT, checking the call's
///   loads together, listed as itself; line DBID s7dl fix 5, D2). A loaded record is then listed
///   as itself, and a record that is not finds a loaded one weakly wherever it stands in the
///   file. Refused where that can list a record otherwise than `archive_listed`: a loaded record
///   that it lists as another, or a record that is not loaded whose best id finds weakly a loaded
///   record other than one before it that it lists as itself (`refuse_loaded_before_archive`).
///   A later batch's prefetch, after the first archive, looks the records up by the ids that the
///   first archive's lookups fixed, so it is not checked: NCBI repeats the first listing
///   (x.ps.i1.VU.B.pm, `pir||ABCD` loaded first, then `pir|ABCD|`: NCBI's bytes, line DBID item
///   VUB). Where such a batch makes a PSSM that reaches a file, its reads of the records that it
///   includes (`batches`, also in a batch that prefetches) are the next case's (z.ps.sp.VU.B.pm,
///   whose second PSSM takes the letters of `pir||ABCD` for `pir|ABCD|`: refused). The run's
///   first archive may be an earlier call's (`RecordHits::archived`): psiblast with
///   `-num_iterations` other than 1 runs each query, and each round, as its own call, and NCBI's
///   scope lasts the run (`ResetScopeHistory` keeps it for `-subject`), so a later call's loads
///   are not checked either (line DBID s7dl review 4, S1: v.ps.i2.0w.B.pm, whose first query has
///   no hits and whose second query's prefetch loads both records; NCBI lists `pir||ABCD` for
///   both, as in the cell of one round, `blastdb-ids-20261021/R/ad79/s7dlrv4/work/p/`). Where no
///   earlier call wrote the archive, the loads of the run's earlier calls are checked as this
///   call's at its first archive;
/// - a PSSM made after the archive and written to a file (the next round's, where
///   `-num_iterations` makes one and `-out_pssm` or `-out_ascii_pssm` takes it at the top of that
///   round, or the last round's, `-save_pssm_after_last_round`; `batches` as `refuse_weak_reads`'s,
///   the PSSM's reads in every batch), whose read of each subject that it includes finds, for a record that the archive lists as another, that record and takes its
///   letters: refused. Its reads change no later archive's listing. A next round's PSSM without a
///   file reaches only that round's search, whose archive NCBI does not write with `-subject`
///   (round 1's archive, then exit 3, `Empty reference for CSearchDatabase`): its reads are not
///   given (`RecordReads::pssm_reads` of blastp's report preparation), and that round's call is
///   not checked: its archive is NCBI's engine error, which lists no record, and the run ends
///   there (`report_write::psi_archive_fails` of blastp's engine; probes x.ps.i2.B and x.ps.i2.C,
///   `blastdb-ids-20261021/R/ad77/s7dl/p/`, `run_x.sh`, at `PRE_FETCH_SEQS_LIMIT` 0, 1 and the
///   default: NCBI's bytes and exit 3, which LOSAT refused as loaded by round 1, line DBID s7dl
///   fix 7). deltablast writes the archive of its round 1 once for its query batch, after the
///   prefetch of all of the batch's results, each a call of LOSAT's (`deltablast_app.cpp:490-497`;
///   blastp's `DeltaResult`): the loads before it are checked at the batch's last result's call,
///   over the run's records, those of the batch's earlier results held as an earlier call's
///   (`refuse_weak_reads`'s `archive_written`; line DBID s7dl review 5, B1, cells x.dl.i2.B.pm,
///   x.dl.i2.C.pm and w.dl.i1.vo, `blastdb-ids-20261021/R/ad80/s7dlrv5/`, which LOSAT wrote
///   unchecked where NCBI's listing may differ). Round 1's PSSM, which the batch's first result
///   makes, reads after that archive (`deltablast_app.cpp:518-533`), this case's; the archives of
///   the later rounds are NCBI's engine error with `-subject` (`psi_archive_fails`).
///
/// Probes of the merge of line DBID items s7wk-dl and s7wk-a11 (`blastdb-ids-20261021/R/ad76/
/// s7dl/merge/p/`, `run_x.sh` x.ps.i1.B.pm.f11 and x.ps.i1.C.pm.f11, `run_y.sh` y.ps.sp.B.* and
/// y.ps.sp.C.*): NCBI BLAST+ 2.17.0 lists `pir||ABCD` and `pir|ABCD|` each as itself after the
/// prefetch, and its PSSM after the archive takes the letters of the record found in the other's
/// place; x.ps.i1.A.pm.f11 and y.ps.sp.A.pm.f11 (`pir|ABCD|` first, which finds `pir||ABCD`, both
/// loaded): each as itself, as `archive_listed` lists them. Round 4 (`R/ad77/s7dl/p/`,
/// `run_n.sh`, `run_n2.sh`, `run_n3.sh`, and `p2/`): x.ps.i1.An.pm (`pir||ABCD` alone loaded)
/// lists it in the place of `pir|ABCD|` before it; x.ps.i1.UV.A.pm and x.ps.i1.UV.B.pm (two
/// queries, the first loading `pir|ABCD|`, the second `pir||ABCD`) list each as itself in both
/// archives; x.ps.i1.VU.B.pm (`pir||ABCD` loaded first) lists `pir||ABCD` for both, as
/// `archive_listed` (refused before line DBID item VUB); vmps (two queries, `gb|LOCUSV.2|`, `gb|LOCUSV|`, `gb|LOCUSV.3|`,
/// default prefetch) lists `gb|LOCUSV.2|` for `gb|LOCUSV|` in both archives, vmpspf lists it as
/// itself.
fn refuse_archive_reads(
    records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
    archive: &mut ArchiveCheck<'_>,
    held: &mut HeldBefore<'_>,
    (one_by_one, reads, pssm): (bool, &SeqAlignReads, &[usize]),
    program: &str,
) -> anyhow::Result<()> {
    // The loads before the run's first archive, where it is the call's first: the run's earlier
    // calls' and the prefetch of the call's first batch where that does not read one by one.
    if !archive.loads_checked {
        archive.loads_checked = true;
        if !one_by_one {
            held.add(records, reads.iter());
        }
        refuse_loaded_before_archive(records, archive.listed, held, program)?;
    }
    let listed = archive.listed;
    let listed_as_other = pssm.iter().find_map(|&index| {
        let found = listed.listed(index);
        (found != index).then_some((index, found))
    });
    if let Some((index, found)) = listed_as_other {
        return Err(weak_refusal(
            records,
            index,
            found,
            PSSM_AFTER_ARCHIVE,
            program,
        ));
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:715-772
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:490-497
/// `refuse_archive_reads`'s refusal of the records loaded before the call's first archive (those
/// that `held` holds), where NCBI's listing may differ from `archive_listed` of `records`
/// (`listed`): a loaded record listed as another (NCBI lists it as itself), and a record that is
/// not loaded whose best id finds weakly (`seqid::relation::weak_keys` among the loaded records'
/// `kind_keys`) a loaded record that `archive_listed` does not find for it, one after it or one
/// before it that it lists as another (NCBI's scope holds every loaded record). A refusal names
/// the prefetch, which loads every record held before the run's first archive: that of the
/// call's first batch, or, in deltablast, that of the batch's earlier results, held as an earlier
/// call's (`refuse_weak_reads`'s `archive_written`; NCBI's one prefetch of the batch). No other
/// call holds a load before the run's first archive: every other program's first call with a
/// batch fixes the listing (`RecordHits::archived`), and a PSSM search's archive is NCBI's engine
/// error, which ends the run (blastp's `report_write::psi_archive_fails`). Line DBID s7dl review
/// 6, S1 (`blastdb-ids-20261021/R/ad84/s7dlrv6/`, cells i0.p2.B.pm.f11 and i0.pUV.B.pm.f11 of
/// `-num_iterations 0`, one batch of two queries): LOSAT had named the earlier result's loads as
/// an earlier query batch's.
fn refuse_loaded_before_archive(
    records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
    listed: &ArchiveListing,
    held: &HeldBefore<'_>,
    program: &str,
) -> anyhow::Result<()> {
    let loads: Vec<usize> = (0..records.len())
        .filter(|&index| held.holds(index))
        .collect();
    if loads.is_empty() {
        return Ok(());
    }
    if let Some(&index) = loads.iter().find(|&&index| listed.listed(index) != index) {
        return Err(weak_refusal(
            records,
            index,
            listed.listed(index),
            PREFETCH_BEFORE_ARCHIVE,
            program,
        ));
    }
    // The loads' kind keys, each with its loads in file order.
    let mut kinds = std::collections::HashMap::<u64, Vec<usize>>::new();
    let mut keys = Vec::new();
    for &index in &loads {
        let Some(ids) = records.get(index).copied().flatten() else {
            continue;
        };
        keys.clear();
        for id in &ids.ids {
            crate::seqid::relation::kind_keys(id, &mut keys);
        }
        keys.sort_unstable();
        keys.dedup();
        for &key in &keys {
            kinds.entry(key).or_default().push(index);
        }
    }
    let weak = weak_key_records(records);
    let finds = |index: usize, found: usize| {
        found != index && !(found < index && listed.listed(found) == found)
    };
    // The first record not loaded whose best id finds a load so, and the load that it finds first.
    let index = kinds
        .iter()
        .filter_map(|(key, loads)| Some((weak.get(key)?, loads)))
        .flat_map(|(indices, loads)| {
            indices.iter().copied().filter(move |&index| {
                !held.holds(index) && loads.iter().any(|&found| finds(index, found))
            })
        })
        .min();
    let Some((index, ids)) = index.and_then(|index| Some((index, records.get(index).copied()??)))
    else {
        return Ok(());
    };
    keys.clear();
    crate::seqid::relation::weak_keys(&ids.best, &mut keys);
    let found = keys
        .iter()
        .filter_map(|key| kinds.get(key))
        .flatten()
        .copied()
        .find(|&found| finds(index, found));
    match found {
        Some(found) => Err(weak_refusal(
            records,
            index,
            found,
            PREFETCH_BEFORE_ARCHIVE,
            program,
        )),
        None => Ok(()),
    }
}

/// The records of `records` with parsed ids by each weak key of their best ids
/// (`seqid::relation::weak_keys`), each record once under a key, in file order.
fn weak_key_records(
    records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
) -> std::collections::HashMap<u64, Vec<usize>> {
    let mut weak = std::collections::HashMap::<u64, Vec<usize>>::new();
    let mut keys = Vec::new();
    for (index, ids) in records.iter().enumerate() {
        let Some(ids) = ids else {
            continue;
        };
        keys.clear();
        crate::seqid::relation::weak_keys(&ids.best, &mut keys);
        keys.sort_unstable();
        keys.dedup();
        for &key in &keys {
            weak.entry(key).or_default().push(index);
        }
    }
    weak
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:420-450 (cited at
// `refuse_weak_reads`)
/// LOSAT's refusal of the reads of one query batch that reads its records one by one, in NCBI's
/// order: its reports' (`reports.0`, in the order of the reports' reads, `SeqAlignReads`: the
/// Seq-aligns' or, for a pairwise report that sorts its hits, the sorted one,
/// `SeqAlignReads::of_batch`; refused where `reports.1`, the format's lookups, says that its
/// reports show them), then its PSSM's (`pssm`, in their order), each against the records that
/// NCBI's scope holds before it (`held`, those of the earlier calls and batches, and the batch's
/// reads before it that found none): a read of a record that the scope does not hold that finds a
/// held record weakly (`seqid::relation::weak_keys` of its ids among the other's `kind_keys`)
/// shows that record in its place, or the PSSM takes its letters.
/// The lookups are one-way for some ids (`pir|ABCD|` finds `pir||ABCD`, not the reverse), so a
/// read never finds a record read after it (probes of line DBID item s7wk-pscut review 2,
/// `blastdb-ids-20261021/R/ad72/pscutrv2/work/p/`: p1m2i1, p1m2, bp1m2, bp1m2f0 NCBI's bytes,
/// p2m2i1 refused). A record held before is found by its own id; a read that finds none holds its
/// record for the later reads; a read of reports whose finds are not refused (outfmt 18, whose
/// bytes stay NCBI's) holds nothing, and a later read of that record looks again.
fn refuse_batch_reads(
    records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
    held: &HeldBefore<'_>,
    reports: (&SeqAlignReads, Option<RecordLookups>),
    pssm: &[usize],
    program: &str,
) -> anyhow::Result<()> {
    // The records that the reads hold, after those held before them.
    let mut scope = HeldKinds::default();
    let mut holds = std::collections::HashSet::new();
    let (reports, lookups) = reports;
    let shown = lookups.is_some();
    let reads = reports
        .iter()
        .map(|index| (false, index))
        .chain(pssm.iter().map(|&index| (true, index)));
    for (by_pssm, index) in reads {
        let Some(ids) = records.get(index).copied().flatten() else {
            continue;
        };
        if held.holds(index) || holds.contains(&index) {
            continue;
        }
        match scope.finds(Some(held), index, ids) {
            Some(found) if by_pssm => {
                return Err(weak_refusal(
                    records,
                    index,
                    found,
                    "where the PSSM of a query batch whose prefetch is off (PRE_FETCH_SEQS_LIMIT, which -outfmt 8, 9 and 12 take as 0 below 2147483647) or fails reads one after the scope holds the other, the PSSM takes the letters of",
                    program,
                ));
            }
            Some(found) if shown => {
                return Err(weak_refusal(
                    records,
                    index,
                    found,
                    PREFETCH_OFF_SHOWN,
                    program,
                ));
            }
            Some(_) => {}
            None => {
                scope.hold(index, ids);
                holds.insert(index);
            }
        }
    }
    Ok(())
}

/// Where NCBI shows a record found weakly in the reports of a query batch that reads its records
/// one by one (`weak_refusal`'s `where_`).
const PREFETCH_OFF_SHOWN: &str = "where one without hits in an earlier query batch has hits in one whose prefetch is off (PRE_FETCH_SEQS_LIMIT) or fails and the other in that batch or an earlier one, its reports show";

/// Where NCBI's archive may list a record otherwise after the prefetch of psiblast or deltablast
/// (`refuse_loaded_before_archive`).
const PREFETCH_BEFORE_ARCHIVE: &str = "where the prefetch of a query batch (PRE_FETCH_SEQS_LIMIT=2147483647) loads either before the archive (-outfmt 11) looks them up, the archive lists each loaded one as itself and may list";

/// Where NCBI's PSSM made after the archive takes a record found weakly (`refuse_archive_reads`).
const PSSM_AFTER_ARCHIVE: &str = "where the archive (-outfmt 11) lists one as the other and a PSSM made after it and written to -out_pssm or -out_ascii_pssm (the next round's, -num_iterations, or the last round's, -save_pssm_after_last_round) reads that one, the PSSM takes the letters of";

/// Whether one of the `-subject` records `records` (as `refuse_weak_records`, by subject index)
/// has an id by which NCBI's scope may find another of them weakly, whatever the order of their
/// lookups, their hits and the batches: a weak key (`seqid::relation::weak_keys`) of one of its
/// ids that is a kind key (`kind_keys`) of an id of another record. Every weak find that LOSAT
/// refuses or lists is one (`refuse_weak_among`, `refuse_batch_reads`, and by a record's best id,
/// one of its ids, `BelievedIds::new`, `refuse_loaded_before_archive` and `archive_listed`), so
/// where this is false none of them refuses (`reads_refusable`). Each pair counts, also where the
/// record that finds holds the key itself (`gb|X|` with `emb|X.2|`, which finds `gb|X.1|` of
/// another record held before it), which `refuse_weak_among`, holding one record for a key, does
/// not see. The weak keys come first: a set whose ids find none (accessions with a version and no
/// name, a common `-subject` set; records without parsed ids) makes no kind key and no map entry.
pub fn records_find_each_other<'r>(
    records: impl Iterator<Item = Option<&'r crate::blastinput::fasta_reader::believed::BelievedIds>>
        + Clone,
) -> bool {
    // Each weak key with the first record that looks it up, and whether another record does too
    // (the keys are hashes already).
    let mut finding = rustc_hash::FxHashMap::<u64, (usize, bool)>::default();
    let mut keys = Vec::new();
    for (index, ids) in records.clone().enumerate() {
        let Some(ids) = ids else {
            continue;
        };
        keys.clear();
        for id in &ids.ids {
            crate::seqid::relation::weak_keys(id, &mut keys);
        }
        for &key in &keys {
            finding
                .entry(key)
                .and_modify(|(first, several)| *several |= *first != index)
                .or_insert((index, false));
        }
    }
    if finding.is_empty() {
        return false;
    }
    records.enumerate().any(|(index, ids)| {
        let Some(ids) = ids else {
            return false;
        };
        keys.clear();
        for id in &ids.ids {
            crate::seqid::relation::kind_keys(id, &mut keys);
        }
        keys.iter().any(|key| {
            finding
                .get(key)
                .is_some_and(|&(first, several)| several || first != index)
        })
    })
}

/// Whether a call's reads of a run's `-subject` records `records` (by subject index), whose
/// archive listing is `listing` (`ArchiveListing::of_run`), can be refused (`refuse_weak_reads`,
/// `refuse_weak_batches`): where no record finds another (`records_find_each_other`) and the
/// listing lists each record as itself without a refusal (`ArchiveListing::lists_own`), none of
/// their steps refuses, whatever the reads, the batches and the records held before:
/// `refuse_batch_reads` refuses a read whose ids find another record weakly; the archive's,
/// `ArchiveListing::check` by the listing's refusal, `refuse_archive_reads` a PSSM's read of a
/// record listed as another, and `refuse_loaded_before_archive` a loaded record listed as another
/// or a record whose best id finds a loaded one weakly. A run where none can keeps none of its
/// calls' reads (blastp's `RunRecords::refusable`; line DBID s7dl, the Owner's P4 kind K2 of
/// 2026-12-06: no cost per call or per record where nothing can be found).
pub fn reads_refusable<'r>(
    records: impl Iterator<Item = Option<&'r crate::blastinput::fasta_reader::believed::BelievedIds>>
        + Clone,
    listing: &ArchiveListing,
) -> bool {
    !listing.lists_own() || records_find_each_other(records)
}

// No NCBI counterpart: LOSAT refuses where NCBI's scope finds a record weakly
// (`seqid::relation::weak_keys`).
/// LOSAT's refusal of the `-subject` records whose ids `-parse_deflines` read (`records`, by
/// subject index; `None`: a record without them) that NCBI's scope takes for one where it looks
/// them up one by one (`lookups`, `RecordLookups::of` the format): for the archive, those of
/// `archive_listed`'s refusal (the archive lists the record found in the other's place, which
/// LOSAT writes); of the records with hits (`with_hits`), a record with an id by which the scope
/// finds another such record weakly (`seqid::relation::weak_keys` of the id among the other's
/// `kind_keys`), either way, where the reports of a batch whose prefetch is off may read them in
/// either order (`records_find_each_other`; the reports of a batch read them in their order,
/// `refuse_batch_reads`). NCBI then shows the record found in the other's place (probes of line
/// DBID item S7, `blastdb-ids-20261021/R/ad63/s7wk/HANDOVER1.md` and `p2/`), which LOSAT's reports
/// do not act on (a weak find is only refused, decision XT-X7-2a1-11). At the default prefetch the
/// batch reads each record by its own id, and its reports show each record's letters
/// (`blast_xml::subjects::XmlSubjects::joins`).
/// `program` names the running application. The tests' statement of the refusal of the records
/// together: a run refuses its calls' reads (`refuse_weak_reads`), which none can refuse where
/// no record finds another (`records_find_each_other`, `reads_refusable`; line DBID s7dl).
#[cfg(test)]
pub fn refuse_weak_records(
    records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
    with_hits: impl Fn(usize) -> bool,
    lookups: RecordLookups,
    program: &str,
) -> anyhow::Result<()> {
    let where_ = match lookups {
        RecordLookups::Archive => {
            return archive_listed(records, ArchiveQueries::Unknown).check(program)
        }
        RecordLookups::PrefetchOff => PREFETCH_OFF_SHOWN,
    };
    let considered: Vec<usize> = (0..records.len())
        .filter(|&index| with_hits(index))
        .collect();
    refuse_weak_among(records, &considered, where_, program)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1074-1088
// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:60-69
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-882
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:918-938
/// The `-subject` record whose Bioseq NCBI's archive (outfmt 11) lists in the place of each of
/// the records `records` (as `refuse_weak_records`), by subject index. The archive's writer looks
/// the records up in its scope one by one in file order, each by its best id
/// (`BelievedIds::best`, the id of its whole Seq-loc): the scope first asks the records it has
/// read (those whose own lookup gave their own Bioseq), exactly and then weakly, and only then
/// reads the record's own Bioseq. So a record whose best id finds a read record weakly
/// (`seqid::relation::weak_keys` among the read records' `kind_keys`, which `weak_match_holds`
/// confirms) is listed as that record, and any other as itself, which the scope has then read
/// (probes of line DBID item s7wk-a11, `blastdb-ids-20261021/R/ad70/a11/NOTES.md` section 1:
/// every program, whatever the hits, the query batches and the prefetch). Where the id finds
/// several read records, the scope takes the one of NCBI's choice among the ids found
/// (`seqid::relation::weak_match_choice`: an accession without a version lists the read record of
/// its highest version, in any of GenBank, EMBL and DDBJ, and so does a name without an accession
/// among records of that name with accessions; probes of s7wk-a11 implementers 2 and 3,
/// `R/ad70/a11/i2/probe/` s_v2 to s_v4, s_ve, and of its fix round 1, `R/ad72/a11/fix1/probe/` nd).
/// The search strategy lists the records as read.
/// LOSAT's refusal where that choice is not sure (it follows the order of the scope's handles,
/// which an id's text does not settle for handles of one packed value: `gb|X.1|` and `tpg|X.2|`,
/// two trees, probe s_vo) or where the exact rule does not confirm a found record; where the
/// scope finds it or not by the other handles of the run (a `pir` or `prf` accession alone that
/// packs and a read record that holds that name alone, `seqid::relation::loaded_find`'s `Unsure`,
/// line RG-KB item 12i-c), in the words of `UNSURE_FIND` ([`archive_unsure`]), kept with the
/// listing and raised by [`ArchiveListing::check`] where the callers check it.
///
/// That name match is decided by the handles that NCBI's process holds at the lookup
/// (`seqid::relation::NameBlockers`): those of every `-subject` record (the reader's scope holds
/// the whole file from the start) and of every query record read so far (NCBI's reader adds each
/// record that it reads to the scope, one batch at a time, and a `-subject` search never resets
/// that scope, `CBlastFormat::ResetScopeHistory`). The run's first archive looks every record up,
/// and an id's first lookup fixes the record that it finds for the rest of the run, so a later
/// archive repeats the first one's listing (`refuse_weak_batches`): the listing is made with the
/// handles of the `-subject` records and of the query records that the run's first batch reads
/// (`ArchiveQueries::FirstBatch`), and those of a later batch's queries change none of it (line
/// RG-KB item 12i-d3: NCBI BLAST+ 2.17.0 lists `pir|AB12|` as the record `lcl|AB12|gb||AB12`
/// before it, and as itself where another `-subject` record, after it too, or a query of the
/// first batch is `gb|AB34|NAMEX`, and lists `gb||AB12` in both archives where that query is the
/// first of the second batch; probes `remaining-gaps-20261112/K/kb/m65/ws2067/R/probe`,
/// `K/kb/m79/i12d3c`, `K/kb/m82/i12d3g`). With `ArchiveQueries::Unknown` the handles are not
/// known and such a match is refused.
///
/// The one producer of a run's listing: the run makes it once, after its `-subject` records are
/// read and before its search, where a format writes the archive (`ArchiveListing::of_run`). Its
/// working set is one sorted list of the records' kind keys (the records that a record's best id
/// may find are those before it, listed as themselves, under one of its weak keys).
pub fn archive_listed<R: ListedIds>(
    records: &[Option<&R>],
    queries: ArchiveQueries<'_>,
) -> ArchiveListing {
    use crate::seqid::relation::{
        asks_name_blockers, kind_keys, weak_keys_with, weak_match_choice, weak_match_holds_with,
        LoadedFind, NameBlockers,
    };
    // The handles' unpacked accessions at the run's first archive, made only where a record's
    // lookup asks them.
    let handles = match queries {
        ArchiveQueries::FirstBatch(first_batch)
            if records
                .iter()
                .flatten()
                .any(|ids| asks_name_blockers(ids.best())) =>
        {
            Some(crate::seqid::mask_handle::UnpackedAccessions::of(
                records
                    .iter()
                    .flatten()
                    .flat_map(|ids| ids.ids())
                    .chain(
                        first_batch
                            .iter()
                            .filter_map(crate::blastinput::fasta_reader::FastaRecord::believed)
                            .flat_map(|ids| ids.ids.iter()),
                    )
                    .filter_map(crate::seqid::mask_handle::unpacked_accession),
            ))
        }
        _ => None,
    };
    let blockers = match &handles {
        Some(held) => NameBlockers::Known(held, held.now()),
        None => NameBlockers::Unknown,
    };
    // The kind keys of every record with ids, each with its record, sorted: a key's records in
    // file order.
    let mut kinds: Vec<(u64, usize)> = Vec::new();
    let mut keys = Vec::new();
    for (index, ids) in records.iter().enumerate() {
        let Some(ids) = ids else {
            continue;
        };
        keys.clear();
        for id in ids.ids() {
            kind_keys(id, &mut keys);
        }
        keys.sort_unstable();
        keys.dedup();
        kinds.extend(keys.iter().map(|&key| (key, index)));
    }
    kinds.sort_unstable();
    let mut listing = ArchiveListing::default();
    let (mut weak, mut found) = (Vec::new(), Vec::new());
    let name = |index: usize| {
        let mut fasta = Vec::new();
        label::fasta(
            records[index].expect("a record with ids").best(),
            &mut fasta,
        );
        String::from_utf8_lossy(&fasta).into_owned()
    };
    for (index, ids) in records.iter().enumerate() {
        let Some(ids) = ids else {
            continue;
        };
        weak.clear();
        weak_keys_with(ids.best(), blockers, &mut weak);
        // The records read before this one (listed as themselves) that hold one of its weak keys.
        found.clear();
        for &key in &weak {
            let from = kinds.partition_point(|&(held, _)| held < key);
            found.extend(
                kinds[from..]
                    .iter()
                    .take_while(|&&(held, read)| held == key && read < index)
                    .map(|&(_, read)| read)
                    .filter(|&read| listing.listed(read) == read),
            );
        }
        found.sort_unstable();
        found.dedup();
        if found.is_empty() {
            continue;
        }
        // The ids of the found records that `best` finds (the scope's handles), each with its
        // record; a found record with none is one that the keys alone take.
        let mut handles = Vec::new();
        for &read in &found {
            let before = handles.len();
            let read_ids = records[read].expect("a read record has ids").ids();
            handles.extend(
                read_ids
                    .iter()
                    .filter(|id| weak_match_holds_with(ids.best(), id, blockers))
                    .map(|id| (id, read)),
            );
            if handles.len() == before {
                // The keys alone take it: NCBI's scope does not find it, or finds it or not by
                // the other handles of the run (`loaded_find`, with the handles of the read
                // records' ids, which the scope holds, where the run's are not known); refused in
                // those words.
                let registered = || {
                    (0..index)
                        .filter(|&other| listing.listed(other) == other)
                        .filter_map(|other| records[other])
                        .flat_map(|other| other.ids())
                };
                let unsure =
                    crate::seqid::relation::loaded_find(read_ids, registered, ids.best(), blockers)
                        == LoadedFind::Unsure;
                listing.refuse(name(index), name(read), unsure);
                return listing;
            }
        }
        let Some(best) = weak_match_choice(&handles) else {
            listing.refuse(name(index), name(found[0]), false);
            return listing;
        };
        listing.others.push((index, best));
    }
    listing
}

/// A `-subject` record whose Bioseq `archive_listed` finds, by its ids.
pub trait ListedIds {
    /// The id by which the archive's writer looks the record up.
    fn best(&self) -> &ParsedSeqId;
    /// The ids of its Bioseq.
    fn ids(&self) -> &[ParsedSeqId];
}

impl ListedIds for crate::blastinput::fasta_reader::believed::BelievedIds {
    fn best(&self) -> &ParsedSeqId {
        &self.best
    }

    fn ids(&self) -> &[ParsedSeqId] {
        &self.ids
    }
}

/// The record as the reports hold it (`ParsedSubject::of_record`).
impl ListedIds for ParsedSubject {
    fn best(&self) -> &ParsedSeqId {
        self.alignment_id()
    }

    fn ids(&self) -> &[ParsedSeqId] {
        self.bioseq_ids()
    }
}

/// The query records whose handles NCBI's process holds at the run's first archive, whose
/// lookups of the run's `-subject` records fix every archive's listing (`archive_listed`), where
/// they decide a `pir` or `prf` accession's name match (`seqid::relation::NameBlockers`).
#[derive(Clone, Copy, Debug)]
pub enum ArchiveQueries<'q> {
    /// Not known to the caller: a lookup that they decide is refused (`UNSURE_FIND`).
    Unknown,
    /// The input records that the run's first query batch reads, in input order (each with the
    /// ids that `-parse_deflines` read of it, `FastaRecord::believed`; a record without them
    /// holds no text Seq-id): NCBI's reader adds each record that it reads to the scope
    /// (`CBlastFastaInputSource::x_FastaToSeqLoc`), one batch at a time, before the batch's
    /// archive.
    FirstBatch(&'q [crate::blastinput::fasta_reader::FastaRecord]),
}

/// `archive_listed`'s answer for a run's `-subject` records: the records that the archive lists in
/// another record's place (none, and nothing allocated, where each record lists itself), and its
/// refusal, which the callers raise where they check the records (`check`), before any byte of
/// the run.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ArchiveListing {
    /// Each record listed in another's place, with that record, in ascending order.
    others: Vec<(usize, usize)>,
    /// The refusal of the records, where NCBI's choice is not sure (`archive_unsure`,
    /// `archive_refusal`).
    refusal: Option<Box<ListingRefusal>>,
}

/// `archive_listed`'s refusal: the record refused and the read record found (each its best id in
/// FASTA form), and whether the scope finds it or not by the other handles of the run
/// (`archive_unsure`).
#[derive(Clone, Debug, PartialEq, Eq)]
struct ListingRefusal {
    record: String,
    found: String,
    unsure: bool,
}

impl ArchiveListing {
    /// The listing of a set where each record lists itself: a run without `-subject` records or
    /// archive, and a set of one record.
    pub fn own() -> &'static ArchiveListing {
        static OWN: ArchiveListing = ArchiveListing {
            others: Vec::new(),
            refusal: None,
        };
        &OWN
    }

    /// The listing of a run's `-subject` records, of the ids `believed` that `-parse_deflines`
    /// read of each, with the run's query records `queries` (`archive_listed`), made where a
    /// format of the run writes the archive (`writes_archive`); `own` elsewhere, which no caller
    /// reads.
    pub fn of_run<'r>(
        believed: impl IntoIterator<
            Item = Option<&'r crate::blastinput::fasta_reader::believed::BelievedIds>,
        >,
        writes_archive: bool,
        queries: ArchiveQueries<'_>,
    ) -> ArchiveListing {
        if !writes_archive {
            return ArchiveListing::default();
        }
        let records: Vec<_> = believed.into_iter().collect();
        archive_listed(&records, queries)
    }

    /// The record that the archive lists in the place of record `index`.
    pub fn listed(&self, index: usize) -> usize {
        match self
            .others
            .binary_search_by_key(&index, |&(record, _)| record)
        {
            Ok(at) => self.others[at].1,
            Err(_) => index,
        }
    }

    /// The records listed in another's place, each with that record, in ascending order.
    pub fn others(&self) -> &[(usize, usize)] {
        &self.others
    }

    /// Whether the archive lists each record as itself, without a refusal (`own`'s answer).
    pub fn lists_own(&self) -> bool {
        self.others.is_empty() && self.refusal.is_none()
    }

    /// The refusal of the records, in the words of the running application `program`.
    pub fn check(&self, program: &str) -> anyhow::Result<()> {
        match self.refusal.as_deref() {
            None => Ok(()),
            Some(refusal) if refusal.unsure => {
                Err(archive_unsure(&refusal.record, &refusal.found, program))
            }
            Some(refusal) => Err(archive_refusal(&refusal.record, &refusal.found, program)),
        }
    }

    fn refuse(&mut self, record: String, found: String, unsure: bool) {
        self.refusal = Some(Box::new(ListingRefusal {
            record,
            found,
            unsure,
        }));
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1444-1487
/// `archive_listed`'s refusal of the record `record` (its best id in FASTA form), whose id the
/// read record `found` holds only by a name alone, which NCBI's scope takes or not by the other
/// handles of the run (`seqid::relation::LoadedFind::Unsure`, `UNSURE_FIND`; line RG-KB item
/// 12i-c).
fn archive_unsure(record: &str, found: &str, program: &str) -> anyhow::Error {
    crate::algorithm::common::database::parsed_records_refusal(format!(
        "the subject record {record} has a Seq-id for which the subject record {found} before it is a sequence {} (the archive (-outfmt 11) lists the record found in its place); this is not supported by LOSAT's {program}",
        crate::seqid::relation::UNSURE_FIND
    ))
}

/// `archive_listed`'s refusal of the record `record` (its best id in FASTA form), whose id finds
/// the read record `found` and maybe others where the scope's choice is not sure.
fn archive_refusal(record: &str, found: &str, program: &str) -> anyhow::Error {
    crate::algorithm::common::database::parsed_records_refusal(format!(
        "the subject record {record} has a Seq-id by which NCBI BLAST+ may find several subject records before it, as {found} (the archive (-outfmt 11) lists the record found in its place); this is not supported by LOSAT's {program}"
    ))
}

/// `refuse_weak_records` of the records `considered` (subject indices in ascending order) of a
/// batch whose prefetch is off, each found either way, refused with where NCBI shows the record
/// found (`where_`, `weak_refusal`'s).
#[cfg(test)]
fn refuse_weak_among(
    records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
    considered: &[usize],
    where_: &str,
    program: &str,
) -> anyhow::Result<()> {
    let considered: Vec<(
        usize,
        &crate::blastinput::fasta_reader::believed::BelievedIds,
    )> = considered
        .iter()
        .filter_map(|&index| Some((index, records.get(index).copied().flatten()?)))
        .collect();
    // The records held: all of them, as the lookups go either way.
    let mut held = HeldKinds::default();
    for &(index, ids) in &considered {
        held.hold(index, ids);
    }
    for &(index, ids) in &considered {
        if let Some(found) = held.finds(None, index, ids) {
            return Err(weak_refusal(records, index, found, where_, program));
        }
    }
    Ok(())
}

// No NCBI counterpart: LOSAT refuses where NCBI's scope finds a record weakly
// (`seqid::relation::weak_keys`).
/// The kind keys (`seqid::relation::kind_keys`) of the ids of the `-subject` records that NCBI's
/// scope holds, each with one record that holds it: the one store of the lookups of
/// `refuse_weak_among` and `refuse_batch_reads`, in which a record's ids (`weak_keys`) find a held
/// record weakly. A key's record is the first that holds it in the scope's order (`hold`) or,
/// for the records held before a batch (`HeldBefore`, `RecordHits`), which NCBI's scope holds
/// whatever the order in which LOSAT learns them, the least (`hold_least`): that of the records in
/// ascending order.
#[derive(Debug, Default)]
struct HeldKinds {
    keys: std::collections::HashMap<u64, usize>,
    scratch: Vec<u64>,
}

impl HeldKinds {
    /// The kind keys of the ids `ids`, in `scratch`.
    fn kind_keys(&mut self, ids: &crate::blastinput::fasta_reader::believed::BelievedIds) {
        self.scratch.clear();
        for id in &ids.ids {
            crate::seqid::relation::kind_keys(id, &mut self.scratch);
        }
    }

    /// Holds the record `index` of the ids `ids`, under each key not yet held.
    fn hold(&mut self, index: usize, ids: &crate::blastinput::fasta_reader::believed::BelievedIds) {
        self.kind_keys(ids);
        for &key in &self.scratch {
            self.keys.entry(key).or_insert(index);
        }
    }

    /// Holds the record `index` of the ids `ids`, under each key held by no lesser record.
    fn hold_least(
        &mut self,
        index: usize,
        ids: &crate::blastinput::fasta_reader::believed::BelievedIds,
    ) {
        self.kind_keys(ids);
        for &key in &self.scratch {
            self.keys
                .entry(key)
                .and_modify(|held| *held = (*held).min(index))
                .or_insert(index);
        }
    }

    /// The held record other than `index` that a lookup by the ids `ids` (the record `index`'s)
    /// finds weakly, if any: by each weak key in turn, the record that `before` holds under it
    /// (the records held before these, `HeldBefore::holder`), else the one that these hold.
    fn finds(
        &mut self,
        before: Option<&HeldBefore<'_>>,
        index: usize,
        ids: &crate::blastinput::fasta_reader::believed::BelievedIds,
    ) -> Option<usize> {
        self.scratch.clear();
        for id in &ids.ids {
            crate::seqid::relation::weak_keys(id, &mut self.scratch);
        }
        self.scratch
            .iter()
            .filter_map(|key| {
                before
                    .and_then(|before| before.holder(*key))
                    .or_else(|| self.keys.get(key).copied())
            })
            .find(|&found| found != index)
    }
}

/// The records that NCBI's scope holds when a query batch of a call starts to read its records one
/// by one (`refuse_weak_reads`): those of the run's earlier calls (`RecordHits`, its kind keys made
/// before) and those of the call's earlier batches (`call`), each kind key with the least record
/// that holds it.
struct HeldBefore<'e> {
    earlier: &'e RecordHits,
    call: HeldKinds,
    call_held: std::collections::HashSet<usize>,
}

impl<'e> HeldBefore<'e> {
    /// The records held after the run's earlier calls (`RecordHits::keyed`).
    fn of(earlier: &'e RecordHits) -> Self {
        HeldBefore {
            earlier,
            call: HeldKinds::default(),
            call_held: std::collections::HashSet::new(),
        }
    }

    /// Whether the record `index` is held: the one answer of the refusals' reads
    /// (`refuse_batch_reads`) and of the archive's loads (`refuse_loaded_before_archive`).
    fn holds(&self, index: usize) -> bool {
        self.earlier_holds(index) || self.call_held.contains(&index)
    }

    /// Whether the run's earlier calls hold the record `index` (`RecordHits::with_hits`).
    fn earlier_holds(&self, index: usize) -> bool {
        self.earlier.with_hits.get(index).copied().unwrap_or(false)
    }

    /// The least held record that holds the kind key `key`.
    fn holder(&self, key: u64) -> Option<usize> {
        let earlier = self.earlier.kinds.keys.get(&key).copied();
        match (earlier, self.call.keys.get(&key).copied()) {
            (Some(earlier), Some(call)) => Some(earlier.min(call)),
            (earlier, call) => earlier.or(call),
        }
    }

    /// Holds the records `indices` of `records` (the run's), a batch's after its reads.
    fn add(
        &mut self,
        records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
        indices: impl IntoIterator<Item = usize>,
    ) {
        for index in indices {
            if self.call_held.insert(index) {
                if let Some(ids) = records.get(index).copied().flatten() {
                    self.call.hold_least(index, ids);
                }
            }
        }
    }
}

/// LOSAT's refusal of the `-subject` records `index` and `found` of `records` (each with parsed
/// ids), of which a lookup of `index` finds `found` weakly: named in the file's order, with where
/// NCBI shows or reads `found` in the other's place (`where_`, which runs into "the record found
/// in the other's place").
fn weak_refusal(
    records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
    index: usize,
    found: usize,
    where_: &str,
    program: &str,
) -> anyhow::Error {
    let name = |index: usize| {
        let mut fasta = Vec::new();
        label::fasta(
            &records[index].expect("a record with parsed ids").best,
            &mut fasta,
        );
        String::from_utf8_lossy(&fasta).into_owned()
    };
    let (first, second) = (index.min(found), index.max(found));
    crate::algorithm::common::database::parsed_records_refusal(format!(
        "the subject records {} and {} have Seq-ids by which NCBI BLAST+ finds one for the other ({where_} the record found in the other's place); this is not supported by LOSAT's {program}",
        name(first),
        name(second)
    ))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:476-506
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:357-360, 412-417
// (cited at `ParsedSubject::lookup_throws`: the `Hit` loads its subject by the Seq-align id of
// its first Seq-align, and a lookup that throws there throws again outside the hit's `catch`)
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:750-760
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:376-407 (cited at
// `report::blast_xml::writer::Xml5Hits`: outfmt 5's `catch` of the `Hit`'s lookup), 143-164 (cited
// at `report::blast_xml::writer::Xml5Hsps`: the `catch` of each HSP's lookup; neither throws again)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-870 (cited at
// `report::tabular::TabularSpec::row_throw`: a table's row whose subject block catches the throw)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:891-898 (cited at
// `report::tabular::TabularSpec::reads_subject`: `slen` read outside any `catch`)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1586-1592 (cited at
// `ParsedSubject::thrown_description`: the description line's `catch`)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4188-4197
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1881 (`x_InitAlignParams`,
// called by `DisplaySeqalign` before the alignments of outfmt 0 to 4, without a `catch`)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1981 (cited at
// `report::pairwise::write_subject_alignments_part`: outfmt 0's `catch` of each alignment, which
// writes the skipped line), 1998-2003 (cited at `report::x_pairwise_par::write_serial`: the merge
// of outfmt 1 to 4 loads each shown alignment's subject without a `catch`)
/// What a report does after a subject whose lookup throws where its batch's prefetch is off
/// (`ParsedSubject::lookup_throws`; DECISIONS 62 of line DBID): the one answer of each writer,
/// which [`HitLoads::of_call`] takes for the run ([`FormatThrow::of_run`]). The first four are ordered
/// by what the reports load after the throw (each loads at least what the one before it loads);
/// the pairwise reports' two (`is_pairwise`) load the subjects of their description lines and of
/// their alignments, an order of their own (sorted by `-sorthits`), which is in no such order with
/// the others ([`FormatThrow::and`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum AfterThrow {
    /// NCBI's application ends the run with the exception (`CATCH_ALL`'s `BLAST Database error:
    /// <message>`, exit status 2; `blast_xml::writer::run_ending_exception`): outfmt 13 and 14,
    /// and a table whose rows read the subject only after its subject block (`slen`, the letters
    /// and frames), at the subject's first row that reads it.
    EndsRun,
    /// The report function catches it and leaves the query's report out (outfmt 15 and 16,
    /// `BlastXML2_FormatReport`, `BlastJSON_FormatReport`); the next query's report goes on.
    EndsReport,
    /// BLAST XML, outfmt 5: the `catch` of the `Hit` writes it with the Seq-align id and
    /// `Unknown`, and the `catch` of each of its HSPs writes the HSP's Seq-align scores alone
    /// (`blast_xml::writer`, `XmlHit::lookup_throws`); the report goes on with the next `Hit`,
    /// which looks its own subject up. The copies of the record in the thrown `Hit` load nothing,
    /// as in outfmt 13 to 16, where a table's row of such a copy looks it up itself (`WritesRow`).
    WritesHit,
    /// The `catch` of the table's subject block ends the row's fields, the row is written with
    /// what the query's formatter kept (`report::tabular::TabularWriter::row`), and the report
    /// goes on: a table with a field of that block (outfmt 6, 7, 10 and 20); the organism report
    /// (outfmt 18, `CTaxFormat::x_InitTaxInfoMap`'s `catch`) leaves the HSP out and goes on.
    WritesRow,
    /// The pairwise report, outfmt 0: the `catch` of the description line writes it with the
    /// Seq-align id and `Unknown` (`ParsedSubject::thrown_description`) and the report goes on,
    /// but with `-html` (`html`), where the run ends there ([`AfterThrow::description_end`]);
    /// then `GetDbType` loads the subject of the first alignment shown, without a `catch` for an
    /// id that is not local: where it throws, the run ends after the query's description lines
    /// (`alignment_end`); otherwise the `catch` of each alignment writes NCBI's skipped line in
    /// place of each alignment of a subject that throws (`report::pairwise::DatabaseHeading::
    /// Thrown`), and the report goes on.
    SkipsAlignment { html: bool },
    /// The query-anchored reports, outfmt 1 to 4: the description lines as outfmt 0's
    /// (`SkipsAlignment`, with `html` alike: these formats write `-html`'s links since line RG
    /// item T4b, `blastinput::app::formats_link_ids`); then `GetDbType` and the merge load the
    /// subject of each alignment shown, in order, without a `catch`: the run ends after the
    /// query's description lines at the first that throws (`alignment_end`).
    EndsAtAlignment { html: bool },
}

impl AfterThrow {
    /// Whether the writer is the pairwise report's (outfmt 0 to 4: `SkipsAlignment`,
    /// `EndsAtAlignment`), whose reports read what their writers show ([`PairwiseReads`]).
    pub fn is_pairwise(self) -> bool {
        matches!(
            self,
            AfterThrow::SkipsAlignment { .. } | AfterThrow::EndsAtAlignment { .. }
        )
    }

    /// Whether the throw leaves the report (or the run) at the `Hit` whose load throws, so that
    /// none of its later `Hit`s loads (`EndsRun`, `EndsReport`); after the others the `catch`
    /// writes the `Hit` and each later `Hit` loads its own Seq-align id. The one rule of the
    /// report's walk ([`HitLoads::of_call`]) and of its held reports (`HitLoads::make_held`,
    /// `HitLoads::hand_held_on`).
    pub fn ends_report(self) -> bool {
        matches!(self, AfterThrow::EndsRun | AfterThrow::EndsReport)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1588-1611 (cited at
    // `report::pairwise::HtmlRows::end`)
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3904-3907
    // With `-html`, the `catch` of a description line's load makes the line's link, and
    // `GetIDUrl` loads the subject again by the same id outside any `catch` of the report: the
    // throw leaves the formatter and NCBI's application ends with it (`CATCH_ALL`, exit status 2,
    // `BLAST Database error: <message>`), with no alignment, and no report or later batch's
    // prefetch after it (line RG item T4a2; review 3 of line DBID pfoff-4, M2: 81 `-html` runs of
    // NCBI BLAST+ 2.17.0 end there; line RG item T4b review b F2: in formats 0 to 4, a later
    // batch's prefetch of an empty taxdb.btd is not reached).
    // The `catch` of an alignment makes no link (showalign.cpp:1950-1981), so the alignments do as
    // without `-html`, and so does a report without description lines (`-num_descriptions 0`).
    /// Where the description lines of a pairwise report end the run: the position, among the hits
    /// whose lines it shows, in their order (`described`), of the first whose load throws
    /// (`throws`, asked in that order up to it), with `-html` (`html` of `SkipsAlignment` and
    /// `EndsAtAlignment`); `None` without it, for the other writers, and where none throws. The one
    /// decision of the model of the loads ([`HitLoads::of_call`], with the lookups and holds) and of the
    /// writer (`report::pairwise::HtmlRows`, with the loads).
    pub fn description_end<K>(
        self,
        described: impl IntoIterator<Item = K>,
        throws: impl FnMut(K) -> bool,
    ) -> Option<usize> {
        match self {
            AfterThrow::SkipsAlignment { html: true }
            | AfterThrow::EndsAtAlignment { html: true } => described.into_iter().position(throws),
            _ => None,
        }
    }

    /// Where the alignments of a pairwise report (outfmt 0 to 4) end the run: the position, among
    /// the subjects of the alignments it shows, in order (`aligned`), of the one whose load ends it
    /// (`throws`: its load throws; `local`: its Seq-align id is a local id, which `GetDbType` does
    /// not look up). `SkipsAlignment`: the first, where it throws and is not local; `EndsAtAlignment`:
    /// the first that throws; `None` for the other writers and where none ends it. The one decision
    /// of both the model of the loads ([`HitLoads::of_call`], with the lookups) and the writer
    /// (`report::x_pairwise_par`, with the loads).
    pub fn alignment_end<K: Copy>(
        self,
        aligned: impl IntoIterator<Item = K>,
        throws: impl Fn(K) -> bool,
        local: impl Fn(K) -> bool,
    ) -> Option<usize> {
        let mut aligned = aligned.into_iter();
        match self {
            AfterThrow::SkipsAlignment { .. } => aligned
                .next()
                .filter(|&first| throws(first) && !local(first))
                .map(|_| 0),
            AfterThrow::EndsAtAlignment { .. } => aligned.position(throws),
            AfterThrow::EndsRun
            | AfterThrow::EndsReport
            | AfterThrow::WritesHit
            | AfterThrow::WritesRow => None,
        }
    }
}

/// The counts of the description lines and the alignments that a pairwise report (outfmt 0 to 4)
/// shows of each query (`-num_descriptions`, `-num_alignments`;
/// `report::x_pairwise_par::described_subjects`, `QueryGroup::aligned`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Shown {
    pub descriptions: usize,
    pub alignments: usize,
}

/// What one query's pairwise report (outfmt 0 to 4) reads where its batch's prefetch is off, as
/// its writer reads it (`report::x_pairwise_par::QueryGroup::read_order`, for
/// [`HitLoads::of_call`] and the texts of its reads): its hits in its order, each the subjects that
/// it shows (each once, in the order of its HSPs, also where a sort orders those), its description
/// lines in their order (`x_pairwise_par::described_subjects`), each as its hit (an index of
/// `hits`) and which of that hit's subjects the line names and loads (0, the first, but in
/// psiblast's table of two parts, where a line takes the subject of the first HSP of its part and
/// a hit can have a line in each), and the number of its first hits whose alignments it shows
/// (`QueryGroup::aligned`). Where its lines or alignments end the run is the run's answer
/// ([`AfterThrow::description_end`] with `-html`, [`AfterThrow::alignment_end`]).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PairwiseReads {
    pub hits: Vec<Vec<usize>>,
    pub described: Vec<(usize, usize)>,
    pub aligned: usize,
}

impl PairwiseReads {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:686-700 (cited at
    // `HitLoads::pairwise_report`)
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984 (cited at
    // `report::x_pairwise_par::AlignmentDisplay`)
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:525-548
    // (`x_SplitSeqAlign`: each Seq-align goes to a part by its own subject id, and each part is a
    // table of its own)
    /// The subjects in the order that the report reads them, each hit's once: that of each
    /// description line (a line loads one Seq-align id alone, that of its first HSP), then those
    /// of its alignments, which load the id of each Seq-align (the texts of the reads one by one,
    /// `common::database::subject_read_texts`). A subject that a sort splits into two hits
    /// (`blast_formatter`'s, `x_pairwise_par::read_sorted_hits`) comes once per hit; a subject of
    /// a hit that neither shows is never read.
    pub fn subjects(&self) -> Vec<usize> {
        let (loads, places, aligned) = self.loads();
        let mut read = vec![false; loads.len()];
        (places.into_iter().chain(aligned))
            .filter(|&place| !std::mem::replace(&mut read[place], true))
            .filter_map(|place| loads[place])
            .collect()
    }

    /// The loads of the report by its Seq-align ids, one per subject and hit: the first subject of
    /// hit `h` (`None` of a hit without subjects) at `h`, the later subjects of all hits after
    /// those, in the order of the hits; and the places of those that the description lines load,
    /// one per line, and of those that the alignments load, each in their order (`described`,
    /// `aligned`).
    fn loads(&self) -> (Vec<Option<usize>>, Vec<usize>, Vec<usize>) {
        let firsts = self.hits.iter().map(|subjects| subjects.first().copied());
        let mut loads: Vec<Option<usize>> = firsts.collect();
        let mut later = Vec::with_capacity(self.hits.len());
        let mut order = Vec::with_capacity(self.aligned);
        for (hit, subjects) in self.hits.iter().enumerate() {
            let start = loads.len();
            later.push(start);
            loads.extend(subjects.iter().skip(1).copied().map(Some));
            if hit < self.aligned {
                order.push(hit);
                order.extend(start..loads.len());
            }
        }
        let place = |&(hit, nth): &(usize, usize)| match nth {
            0 => hit,
            _ => later[hit] + nth - 1,
        };
        (loads, self.described.iter().map(place).collect(), order)
    }
}

/// The subjects of one query's report for [`HitLoads::of_call`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ReportKeys {
    /// The subject key of each of the report's entries (HSP lists or HSPs) in its order (`None`
    /// for an entry that shows nothing), of which the entries make `Hit`s as the XML writers make
    /// them (`blast_xml::hit_ranges`); of a pairwise report (outfmt 0 to 4), those of a batch that
    /// prefetches, which loads every subject, in any order.
    Entries(Vec<Option<usize>>),
    /// The reads of a pairwise report whose batch reads one by one ([`PairwiseReads`]).
    Pairwise(PairwiseReads),
}

/// Zero-allocation iterator over the subject keys of [`ReportKeys`].
enum ReportKeyIter<'a> {
    Entries(std::slice::Iter<'a, Option<usize>>),
    Pairwise {
        hits: std::slice::Iter<'a, Vec<usize>>,
        current: std::slice::Iter<'a, usize>,
    },
}

impl Iterator for ReportKeyIter<'_> {
    type Item = usize;

    #[inline]
    fn next(&mut self) -> Option<usize> {
        match self {
            ReportKeyIter::Entries(iter) => iter.find_map(|&key| key),
            ReportKeyIter::Pairwise { hits, current } => loop {
                if let Some(&key) = current.next() {
                    return Some(key);
                }
                *current = hits.next()?.iter();
            },
        }
    }
}

impl ReportKeys {
    /// The subject keys of the report, each entry's (or each hit's subjects) in order.
    fn keys(&self) -> ReportKeyIter<'_> {
        match self {
            ReportKeys::Entries(entries) => ReportKeyIter::Entries(entries.iter()),
            ReportKeys::Pairwise(reads) => ReportKeyIter::Pairwise {
                hits: reads.hits.iter(),
                current: [].iter(),
            },
        }
    }

    /// Upper bound on the number of keys yielded by [`ReportKeys::keys`], used to reserve
    /// destination sets before single-loop insertion.
    fn len_hint(&self) -> usize {
        match self {
            ReportKeys::Entries(entries) => entries.len(),
            ReportKeys::Pairwise(reads) => reads.hits.iter().map(Vec::len).sum(),
        }
    }
}

/// Reserves capacity in `set` for `count` incoming keys, matching `HashSet::extend`'s growth
/// heuristic (`count` when empty, `ceil(count / 2)` otherwise) so single-loop insertion avoids
/// repeated rehashes.
#[inline]
fn reserve_keys<S: std::hash::BuildHasher>(
    set: &mut std::collections::HashSet<usize, S>,
    count: usize,
) {
    let extra = if set.is_empty() {
        count
    } else {
        count.div_ceil(2)
    };
    set.reserve(extra);
}

impl From<Vec<Option<usize>>> for ReportKeys {
    fn from(entries: Vec<Option<usize>>) -> Self {
        ReportKeys::Entries(entries)
    }
}

/// What the reports of a run do after a subject whose lookup throws where its batch's prefetch is
/// off ([`FormatThrow::of_run`]): `after` ([`AfterThrow`]), at the rows that load the subject,
/// `rows`: every row, or for a table that reads the subject for `nident` alone the rows of HSPs
/// with identities (`report::tabular::SubjectFetch::WithIdentities`, `TabularSpec::throw_rows`);
/// a row of no identities there reads nothing of the subject, so its load neither throws nor ends
/// anything (it prints the 0 of `x_ResetFields`). `first_row_ends`: a table whose run NCBI ends
/// where a report's first row throws (`report::tabular::first_thrown_row_ends_run`: the null
/// pointer of `sacc` or `saccver`, exit 255), where LOSAT ends the run after NCBI's bytes before
/// it (`report::tabular::row_stop_end`); no report after it is reached, so no subject is
/// held in one (review 1 of line DBID pfoff-4, H2: the null pointer's words, not a later report's
/// holder's). `keeps_scope`: the run writes outfmt 5, whose formatter keeps NCBI's scope for the
/// whole run (`CBlastFormat::ResetScopeHistory` empties it after each query batch for every other
/// format), so that a sequence that NCBI's scope finds for a subject whose lookup fails holds it
/// in a later batch too ([`ScopeHolders::scope`]; review 2 of line DBID pfoff-4, M1). The formats
/// of one search of a call of the library, outfmt 5 and another, take the scope of the outfmt 5
/// run for all ([`FormatThrow::and`]) in a call of one batch, whose two scopes are one. Over
/// several batches the two scopes may give a subject different records, so BLASTN, BLASTX, TBLASTN
/// and TBLASTX refuse each subject that another sequence may answer for
/// ([`FormatThrow::over_batches`]; the library then runs each format alone); BLASTP walks once for
/// each answer ([`FormatAnswers`]). The call's searches by hit list size each walk with their own
/// formats' answer ([`FormatThrow::of_search`] keeps it where the call does not refuse), each
/// format's own NCBI run (review 3 of line DBID pfoff-4, L1).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RunThrow {
    pub after: AfterThrow,
    pub rows: super::tabular::SubjectFetch,
    /// What the report does where only `GetBioseqNoData` throws while `sequence::GetLength`
    /// succeeds (`ParsedSubject::bioseq_load_throws`, line DBID pfoff-9): XML2 and JSON (outfmt
    /// 13 to 16) write the caught `Hit` with the real length and go on (`WritesHit`), while the
    /// other formats do `after`.
    pub bioseq_after: AfterThrow,
    /// Which rows load the Bioseq where only `GetBioseqNoData` throws
    /// (`ParsedSubject::bioseq_load_throws`, line DBID pfoff-9): `TabularSpec::subject_fetch` for
    /// a table (`slen` alone does not load the Bioseq and succeeds), `Every` for every other
    /// format.
    pub bioseq_rows: super::tabular::SubjectFetch,
    /// Whether the formats of a call of the library end apart after a throw of the Bioseq's build
    /// alone (`bioseq_after`, `bioseq_rows`) though they agree after a lookup's
    /// ([`FormatThrow::and`]): a subject whose Bioseq's build throws is refused there
    /// (`ThrowRefusal::Mixed`, [`HitLoads::load`]), every other is written.
    pub bioseq_mixed: bool,
    pub first_row_ends: bool,
    pub keeps_scope: bool,
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:114-165
    /// Whether a format of the run is a BLAST XML report (outfmt 5, 13 to 16), whose `Hit` holds
    /// the subjects whose Seq-align ids match its first subject's (`joins_in_hit`) and whose HSP
    /// loop looks each of them up by its own id and catches the throw, the report going on
    /// (`HitLoad::Throws`, `HitLoads::load_joined`). A table's row looks its subject up
    /// alone, as any other row: where the table reads the subject after its subject block
    /// (`AfterThrow::EndsRun`), the throw of a joined subject's row ends the run there.
    pub xml_hits: bool,
    /// Whether the formats of a call of the library end apart after the lookup's throw of a
    /// subject that joins an earlier subject's `Hit` in the BLAST XML reports (`xml_hits`)
    /// though they agree after a `Hit`'s own ([`FormatThrow::and`], [`RunThrow::joined_apart`]):
    /// outfmt 13 or 14 with a table that reads the subject after its subject block at its every
    /// row (`-outfmt "6 qseqid slen"`), whose runs both end at a `Hit`'s throw, where the XML
    /// report's HSPs catch the joined subject's throw and go on and the table's row of it ends
    /// the run. Such a subject is refused (`ThrowRefusal::Mixed`, `HitLoads::load_joined`); one
    /// whose Bioseq's build alone throws is refused where `bioseq_mixed` holds
    /// ([`RunThrow::refuses_joined`]).
    pub joined_mixed: bool,
}

impl RunThrow {
    /// What a format whose every row (or `Hit`) loads its subject does: `after`. BLAST XML's
    /// (`AfterThrow::WritesHit`, outfmt 5) keeps NCBI's scope for the run.
    pub fn every_row(after: AfterThrow) -> Self {
        RunThrow {
            after,
            rows: super::tabular::SubjectFetch::Every,
            bioseq_after: after,
            bioseq_rows: super::tabular::SubjectFetch::Every,
            bioseq_mixed: false,
            first_row_ends: false,
            keeps_scope: after == AfterThrow::WritesHit,
            xml_hits: matches!(after, AfterThrow::WritesHit | AfterThrow::EndsReport),
            joined_mixed: false,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:750-760 (cited at
    // `report::blast_xml2::framing::Xml2Kind::after_throw`: the `catch` of outfmt 15's and 16's
    // report posts the exception)
    /// Whether NCBI's runs of a format that does `self` and of one that does `other` end apart
    /// after a throw ([`FormatThrow::and`]): with another exit status, or other standard errors,
    /// which a call of the library cannot both write (it has one result and one stream of
    /// diagnostics, `api::run`). A pairwise report's run ends at an alignment
    /// (`AfterThrow::alignment_end`), an `EndsRun` format's at the first row that loads the
    /// subject (`rows`); outfmt 15 and 16 (`EndsReport`) go on but post NCBI's error on standard
    /// error for each report that they leave out (`Error: [blastp] DB contains no accession
    /// info.`); outfmt 5 and the formats that write the row (`WritesHit`, `WritesRow`) go on and
    /// write nothing there, as a format that reads nothing of the subject does
    /// ([`FormatThrow::Unread`], `None` here: review 2 of line DBID pfoff-4, M3). Two formats of
    /// one writer agree. After a lookup's throw (`after`, `rows`); [`RunThrow::bioseq_apart`]
    /// after the Bioseq's build's.
    fn stops_apart(self, other: Option<Self>) -> bool {
        Self::ends_apart(self.end(false), other.map(|other| other.end(false)))
    }

    /// [`RunThrow::stops_apart`] after a throw of the Bioseq's build alone (`bioseq_after`,
    /// `bioseq_rows`; `ParsedSubject::bioseq_load_throws`).
    fn bioseq_apart(self, other: Option<Self>) -> bool {
        Self::ends_apart(self.end(true), other.map(|other| other.end(true)))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:142-165
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153
    /// [`RunThrow::stops_apart`] after the lookup's throw of a subject that joins an earlier
    /// subject's `Hit` (`HitLoads::load_joined`): the HSPs of a BLAST XML report (`xml_hits`, outfmt
    /// 5 and 13 to 16) catch it and the report goes on, posting nothing (as outfmt 5's `Hit`
    /// does, `WritesHit`); a table's row looks the subject up alone and does what it does after
    /// any lookup's throw (`after`, `rows`).
    fn joined_apart(self, other: Option<Self>) -> bool {
        let end = |run: Self| {
            if run.xml_hits {
                (AfterThrow::WritesHit, super::tabular::SubjectFetch::Every)
            } else {
                run.end(false)
            }
        };
        Self::ends_apart(end(self), other.map(end))
    }

    /// Whether LOSAT refuses the throw of the load of `subject` where it joins an earlier
    /// subject's `Hit` (`HitLoads::load_joined`), the formats ending apart after it: where only
    /// its Bioseq's build throws (`ParsedSubject::throw_keeps_length`), `bioseq_mixed`, which
    /// the BLAST XML reports' `catch` of a `Hit` and of its HSPs answer alike (`bioseq_after`:
    /// `WritesHit`); after its lookup's throw, `joined_mixed`.
    fn refuses_joined(self, subject: &ParsedSubject) -> bool {
        if subject.throw_keeps_length() {
            self.bioseq_mixed
        } else {
            self.joined_mixed
        }
    }

    /// What the report does after a throw at a load of a subject and at which rows it loads it:
    /// after a lookup's throw (`after`, `rows`), or where only the build of the subject's Bioseq
    /// throws (`bioseq_only`: `bioseq_after`, `bioseq_rows`). The one choice of the kind.
    fn end(self, bioseq_only: bool) -> (AfterThrow, super::tabular::SubjectFetch) {
        if bioseq_only {
            (self.bioseq_after, self.bioseq_rows)
        } else {
            (self.after, self.rows)
        }
    }

    /// Whether the runs of a format that does `one` (what it does after the throw, at which rows)
    /// and of one that does `other` (`None`: one that reads nothing, which goes on) end apart:
    /// runs that go on and post nothing (`WritesHit`, `WritesRow`, an `EndsRun` table whose rows
    /// never load the subject) agree, and any other agrees only with one that does the same, at
    /// the same rows where it ends the run.
    fn ends_apart(
        one: (AfterThrow, super::tabular::SubjectFetch),
        other: Option<(AfterThrow, super::tabular::SubjectFetch)>,
    ) -> bool {
        let quiet = |(after, rows): (AfterThrow, super::tabular::SubjectFetch)| {
            matches!(after, AfterThrow::WritesHit | AfterThrow::WritesRow)
                || (after == AfterThrow::EndsRun && rows == super::tabular::SubjectFetch::Never)
        };
        let Some(other) = other else {
            return !quiet(one);
        };
        if quiet(one) && quiet(other) {
            return false;
        }
        one.0 != other.0 || (one.0 == AfterThrow::EndsRun && one.1 != other.1)
    }
}

/// Why LOSAT refuses a subject whose lookup throws where its batch's prefetch is off
/// ([`FormatThrow::Refused`]): the one owner of the words of each situation
/// ([`ThrowRefusal::words`], in the refusal's reason, `LookupFailure::what_ncbi_does`): the words
/// of a format that refuses it alone come before those of a mix of formats (`FormatThrow::and`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ThrowRefusal {
    /// A call of the library whose formats NCBI's runs of each end apart after the throw
    /// (`FormatThrow::and`, `RunThrow::stops_apart`): outfmt 0, outfmt 1 to 4, the formats that
    /// end the run there (outfmt 13 and 14, and the tables that read the subject after its subject
    /// block, at the rows that read it; but at a subject that joins an earlier subject's `Hit`,
    /// where outfmt 13 and 14 go on, `RunThrow::joined_mixed`), outfmt 15 and 16 (which post the
    /// error on standard error) and the other formats (those that read nothing of the subject
    /// among them), in one search or in one search per hit list size (`FormatThrow::of_search`).
    Mixed,
    /// A format whose writer LOSAT does not make write it as NCBI does (outfmt 17).
    Format,
    /// `Format` beside other formats of a call of the library that read the subjects.
    FormatBeside,
    /// A call of the library over several query batches whose formats read in different scopes
    /// (outfmt 5 in the run's, the others in each batch's: [`FormatThrow::over_batches`]), whatever
    /// else its formats refuse.
    Scopes,
}

impl ThrowRefusal {
    /// Whether formats that load in orders of their own share the reports
    /// ([`HitLoads::unordered`]).
    pub fn of_several(self) -> bool {
        self != ThrowRefusal::Format
    }

    /// The reason of two formats of one call that refuse for `self` and `other`.
    fn beside(self, other: Self) -> Self {
        if self == other {
            self
        } else {
            ThrowRefusal::FormatBeside
        }
    }

    /// What LOSAT does not write, after NCBI's part of the reason
    /// (`LookupFailure::NCBI_THROWS`): the command line meets `Format` alone (its one format),
    /// a call of the library either.
    pub fn words(self) -> &'static str {
        match self {
            ThrowRefusal::Format | ThrowRefusal::FormatBeside => "LOSAT does not write that for outfmt 17",
            ThrowRefusal::Mixed | ThrowRefusal::Scopes => "LOSAT does not write that in a call of its library whose formats NCBI BLAST+ stops at different places after it or answers with different standard errors (outfmt 0; outfmt 1 to 4; outfmt 13, 14 and the tables that read the subject after its subject block, each at the rows that read it; outfmt 15 and 16, which post the error on standard error; the other formats, those that read nothing of the subject among them) or reads in different scopes (outfmt 5 in one scope for the run, the others in one for each query batch), also where the call searches once for each hit list size: NCBI BLAST+ writes each format in a run of its own, and those runs may end with different exit statuses or standard errors, where the call has one result and one standard error",
        }
    }
}

/// What one format of a run does with a subject whose lookup throws where its batch's prefetch is
/// off ([`RunThrow`]), as [`FormatThrow::of_run`] takes it for the run.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FormatThrow {
    /// LOSAT refuses such a subject (`ParsedSubject::fetched`), for the reason given: a format
    /// whose writer LOSAT does not make write it as NCBI does (outfmt 17), or a call whose
    /// formats stop at different places after it (`and`, `of_search`).
    Refused(ThrowRefusal),
    /// The format reads nothing of the subject (a table of fields that read nothing of it; the
    /// Seq-annots and the archive), so NCBI never looks it up there.
    #[default]
    Unread,
    /// The format writes it as NCBI does, then does as the [`RunThrow`] says.
    Writes(RunThrow),
}

impl FormatThrow {
    /// What the format `format` does, with its field list `spec` (`None` for a format without
    /// one, and for the default outfmt 6 and 7, whose `saccver` is a field of the subject block),
    /// in `program`'s reports, with `-html` where `html` (the pairwise reports',
    /// `PairwiseView::after_throw`).
    pub fn of(
        format: crate::blastinput::app::ReportFormat,
        spec: Option<&super::tabular::TabularSpec>,
        program: crate::blastinput::app::Program,
        html: bool,
    ) -> Self {
        use crate::blastinput::app::ReportFormat;
        if let Some(kind) = super::blast_xml2::Xml2Kind::of(format) {
            return FormatThrow::Writes(RunThrow {
                bioseq_after: AfterThrow::WritesHit,
                xml_hits: true,
                ..RunThrow::every_row(kind.after_throw())
            });
        }
        if let Some(view) = super::pairwise::PairwiseView::of(format) {
            return FormatThrow::Writes(RunThrow::every_row(view.after_throw(html)));
        }
        match format {
            ReportFormat::Tabular
            | ReportFormat::TabularWithComments
            | ReportFormat::CommaSeparatedValues
            | ReportFormat::CommaSeparatedValuesWithHeader
            | ReportFormat::TaxFormat => spec.map_or(
                FormatThrow::Writes(RunThrow {
                    first_row_ends: super::tabular::first_thrown_row_ends_run(None),
                    ..RunThrow::every_row(AfterThrow::WritesRow)
                }),
                |spec| spec.format_throw(program),
            ),
            ReportFormat::Xml => FormatThrow::Writes(RunThrow::every_row(AfterThrow::WritesHit)),
            ReportFormat::AsnText
            | ReportFormat::AsnBinary
            | ReportFormat::ArchiveFormat
            | ReportFormat::JsonSeqalign => FormatThrow::Unread,
            _ => FormatThrow::Refused(ThrowRefusal::Format),
        }
    }

    /// What the `-outfmt` value `outfmt` does in `program`'s reports, as NCBI reads it
    /// (`app::parse_formatting_string`; a value that NCBI refuses is refused) and `app`'s
    /// formatter writes it (`TabularSpec::of_app`), with `-html` where `html`.
    pub fn of_outfmt(
        outfmt: impl AsRef<[u8]>,
        program: crate::blastinput::app::Program,
        app: crate::report::archive::options::RequestKind,
        html: bool,
    ) -> Self {
        match parsed_outfmt(outfmt, app) {
            Some((format, spec)) => Self::of(format, spec.as_ref(), program, html),
            None => FormatThrow::Refused(ThrowRefusal::Format),
        }
    }

    fn report_format(outfmt: impl AsRef<[u8]>) -> Option<crate::blastinput::app::ReportFormat> {
        use crate::blastinput::app::{parse_formatting_string, ReportFormat};
        ReportFormat::from_number(parse_formatting_string(outfmt).ok()?.number)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// Whether NCBI's formatter keeps its scope across the query batches of a run whose first
    /// format is `outfmt` (`CBlastFormat::ResetScopeHistory` returns without emptying the scope
    /// only for `eXml`, outfmt 5).
    pub fn outfmt_keeps_scope(outfmt: impl AsRef<[u8]>) -> bool {
        Self::report_format(outfmt) == Some(crate::blastinput::app::ReportFormat::Xml)
    }

    /// Whether `outfmt` is an XML2 or JSON format (outfmt 13 to 16), whose taxonomy lookups run
    /// through `read_reported_taxonomy`.
    pub fn is_xml2(outfmt: impl AsRef<[u8]>) -> bool {
        Self::report_format(outfmt)
            .and_then(super::blast_xml2::Xml2Kind::of)
            .is_some()
    }

    /// Whether `outfmt` writes a description table (outfmt 0 to 4).
    pub fn describes(outfmt: impl AsRef<[u8]>) -> bool {
        Self::report_format(outfmt)
            .and_then(super::pairwise::PairwiseView::of)
            .is_some()
    }

    /// `(keeps_scope, separate_xml2)` for the first format `outfmt` of a run (`None` when a call
    /// has no output format): whether NCBI's formatter keeps its scope across query batches
    /// ([`Self::outfmt_keeps_scope`]), and whether any XML2/JSON format in the call is secondary
    /// (`!Self::is_xml2`).
    pub fn scope_flags(outfmt: Option<impl AsRef<[u8]>>) -> (bool, bool) {
        match outfmt {
            Some(outfmt) => (
                Self::outfmt_keeps_scope(outfmt.as_ref()),
                !Self::is_xml2(outfmt.as_ref()),
            ),
            None => (false, false),
        }
    }

    /// Whether the run's [`ScopeRecord`] keeps earlier batches' scopes across query batches:
    /// `Some(true)` where the sole format is outfmt 5, `Some(false)` where there is at most one
    /// known non-XML non-SAM format (so `ResetScopeHistory` empties the scope after each batch),
    /// and `None` where multiple formats or outfmt 17 / an unrecognised format may walk both
    /// scope lifetimes.
    pub fn record_keeps_scope<T: AsRef<[u8]>>(
        outfmts: impl IntoIterator<Item = T>,
    ) -> Option<bool> {
        let mut iter = outfmts.into_iter();
        let Some(first) = iter.next() else {
            return Some(false);
        };
        if iter.next().is_some() {
            return None;
        }
        match Self::report_format(first) {
            Some(crate::blastinput::app::ReportFormat::Xml) => Some(true),
            Some(crate::blastinput::app::ReportFormat::Sam) | None => None,
            Some(_) => Some(false),
        }
    }

    /// The answer of two formats of one run: a refusal by either refuses, a format that reads
    /// nothing leaves the other's answer, and of two that write, the one that loads more after the
    /// throw (a subject is loaded where some report loads it), at the rows that either loads at,
    /// with the scope of either that keeps it (`keeps_scope`: outfmt 5's, which holds what the
    /// other's holds). Two formats whose runs in NCBI BLAST+ end apart after the throw refuse
    /// (`ThrowRefusal::Mixed`, `RunThrow::stops_apart`; the library's calls of several formats,
    /// which have one result and one standard error): a pairwise report (outfmt 0 to 4,
    /// `AfterThrow::is_pairwise`) with a format of another writer (it loads in an order of its
    /// own, and its run ends at an alignment), a format whose run ends at the throw
    /// (`AfterThrow::EndsRun`) with one whose run goes on, two such formats that end at different
    /// rows (`rows`; review 1 of line DBID pfoff-4, M1: outfmt 5 writes its whole document with
    /// exit status 0 where `-outfmt "6 qseqid slen"` stops at the throw with exit status 2), and
    /// outfmt 15 or 16, which post the error on standard error, with one that posts nothing; a
    /// format that reads nothing goes on to its end with exit status 0 and posts nothing, so it
    /// is apart from each of these (review 2 of line DBID pfoff-4, M3: `["0", "8"]`). Formats
    /// whose runs all go on and post nothing (outfmt 5, the tables that write the row, the
    /// organism report, the formats that read nothing) agree, and so do 15 and 16; of two
    /// refusals, a format's own comes first. Formats that agree there but end apart after the
    /// throw of the Bioseq's build alone (`bioseq_mixed`) or of a subject that joins an earlier
    /// subject's `Hit` in the BLAST XML reports (`joined_mixed`: outfmt 13 with `-outfmt "6
    /// qseqid slen"`) refuse those subjects alone.
    pub fn and(self, other: Self) -> Self {
        match (self, other) {
            (FormatThrow::Refused(one), FormatThrow::Refused(other)) => {
                FormatThrow::Refused(one.beside(other))
            }
            (FormatThrow::Refused(why), FormatThrow::Unread)
            | (FormatThrow::Unread, FormatThrow::Refused(why)) => FormatThrow::Refused(why),
            (FormatThrow::Refused(why), FormatThrow::Writes(_))
            | (FormatThrow::Writes(_), FormatThrow::Refused(why)) => {
                FormatThrow::Refused(why.beside(ThrowRefusal::Mixed))
            }
            (FormatThrow::Unread, FormatThrow::Unread) => FormatThrow::Unread,
            (FormatThrow::Unread, FormatThrow::Writes(run))
            | (FormatThrow::Writes(run), FormatThrow::Unread) => {
                if run.stops_apart(None) {
                    FormatThrow::Refused(ThrowRefusal::Mixed)
                } else {
                    FormatThrow::Writes(RunThrow {
                        bioseq_mixed: run.bioseq_mixed || run.bioseq_apart(None),
                        joined_mixed: run.joined_mixed || run.joined_apart(None),
                        ..run
                    })
                }
            }
            (FormatThrow::Writes(one), FormatThrow::Writes(other))
                if one.stops_apart(Some(other)) =>
            {
                FormatThrow::Refused(ThrowRefusal::Mixed)
            }
            (FormatThrow::Writes(one), FormatThrow::Writes(other)) => {
                FormatThrow::Writes(RunThrow {
                    after: one.after.max(other.after),
                    rows: one.rows.or(other.rows),
                    bioseq_after: one.bioseq_after.max(other.bioseq_after),
                    bioseq_rows: one.bioseq_rows.or(other.bioseq_rows),
                    bioseq_mixed: one.bioseq_mixed
                        || other.bioseq_mixed
                        || one.bioseq_apart(Some(other)),
                    first_row_ends: one.first_row_ends || other.first_row_ends,
                    keeps_scope: one.keeps_scope || other.keeps_scope,
                    xml_hits: one.xml_hits || other.xml_hits,
                    joined_mixed: one.joined_mixed
                        || other.joined_mixed
                        || one.joined_apart(Some(other)),
                })
            }
        }
    }

    /// The answer of the formats `formats` of a run ([`FormatThrow::and`] of them; `Unread`
    /// without one): the one answer of every program, which [`HitLoads::of_call`] takes. `Unread` is
    /// the answer of a format that reads nothing, not the answer of no format: a run of one
    /// format answers as that format does, so the first format starts the answer.
    pub fn of_formats(formats: impl IntoIterator<Item = Self>) -> Self {
        formats
            .into_iter()
            .reduce(FormatThrow::and)
            .unwrap_or(FormatThrow::Unread)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// This answer of a call's formats for reports of a run of several query batches (`several`):
    /// where the formats read in different scopes (`scopes_apart`,
    /// `common::database::FormatBatches::scopes_apart`: outfmt 5 in the run's, every other one in
    /// each batch's), a refusal (`ThrowRefusal::Scopes`), whose loads assume no order
    /// ([`HitLoads::of_call`]). In a run of one batch the two scopes are one.
    pub fn over_batches(self, several: bool, scopes_apart: bool) -> Self {
        if several && scopes_apart {
            FormatThrow::Refused(ThrowRefusal::Scopes)
        } else {
            self
        }
    }

    /// Whether NCBI keeps one scope for the run ([`ScopeWalk`], `RunThrow::keeps_scope`: outfmt
    /// 5); not where no format reads the subjects (outfmt 5 reads them), and `None` where a format
    /// refuses a throw (`Refused`: the formats' answer no longer tells).
    pub fn keeps_scope(self) -> Option<bool> {
        match self {
            FormatThrow::Writes(run) => Some(run.keeps_scope),
            FormatThrow::Unread => Some(false),
            FormatThrow::Refused(_) => None,
        }
    }

    /// What the reports do after a subject whose lookup throws: `None` where a format refuses it
    /// or no format reads it, so that every subject is loaded ([`HitLoads::of_call`]).
    pub fn run(self) -> Option<RunThrow> {
        match self {
            FormatThrow::Writes(run) => Some(run),
            FormatThrow::Refused(_) | FormatThrow::Unread => None,
        }
    }

    /// Whether the query's report or the run ends at the first subject whose load throws
    /// ([`AfterThrow::EndsReport`], [`AfterThrow::EndsRun`]): the subjects after it are not read.
    pub fn ends_on_throw(self) -> bool {
        self.run()
            .is_some_and(|run| matches!(run.after, AfterThrow::EndsReport | AfterThrow::EndsRun))
    }

    /// Whether NCBI's run of the format goes on to its end, with exit status 0 and nothing on
    /// standard error, where only the build of a subject's Bioseq throws while
    /// `sequence::GetLength` succeeds (`ParsedSubject::bioseq_load_throws`; a deltablast domain
    /// section's subject whose `-db` load throws, blastp's `LoaderAnswers::catch_sections`):
    /// a format that reads nothing of the subject (`Unread`: outfmt 8, 9, 11, 12, a table of
    /// fields that read nothing of it), which never meets the throw, and one whose run goes on
    /// after it and posts nothing ([`RunThrow::bioseq_apart`] against a format that reads
    /// nothing: XML2 and JSON and outfmt 5 write the `Hit`, a table with a field of the subject
    /// block and the organism report write the row, a table whose rows never load the Bioseq,
    /// `slen` alone, writes the length that NCBI reads without it), where its run does not end at
    /// the first row whose load throws (`RunThrow::first_row_ends`: the default outfmt 6, 7 and
    /// 10) and its formats do not end apart (`RunThrow::bioseq_mixed`). Not a pairwise report, a
    /// table whose rows read the Bioseq after the subject block (its letters, frames or
    /// identities), or a format that LOSAT refuses (`Refused`).
    pub fn goes_on_after_bioseq_throw(self) -> bool {
        match self {
            FormatThrow::Unread => true,
            FormatThrow::Writes(run) => {
                !run.first_row_ends && !run.bioseq_mixed && !run.bioseq_apart(None)
            }
            FormatThrow::Refused(_) => false,
        }
    }

    /// Whether the format's run loads the Bioseq of a reported subject (`RunThrow::bioseq_rows`):
    /// not one that reads nothing of it (`Unread`), nor a table of `slen` alone, whose length NCBI
    /// reads without it.
    pub fn loads_bioseq(self) -> bool {
        match self {
            FormatThrow::Unread => false,
            FormatThrow::Writes(run) => run.bioseq_rows != super::tabular::SubjectFetch::Never,
            FormatThrow::Refused(_) => true,
        }
    }

    /// [`FormatThrow::run`] of the answer of the formats `formats` ([`FormatThrow::of_formats`]).
    pub fn of_run(formats: impl IntoIterator<Item = Self>) -> Option<RunThrow> {
        Self::of_formats(formats).run()
    }

    /// [`FormatThrow::of_formats`] of the `-outfmt` values `outfmts` of `program`'s run in `app`'s
    /// application, with `-html` where `html`.
    pub fn of_outfmts<O: AsRef<[u8]>>(
        outfmts: impl IntoIterator<Item = O>,
        program: crate::blastinput::app::Program,
        app: crate::report::archive::options::RequestKind,
        html: bool,
    ) -> Self {
        Self::of_formats(
            outfmts
                .into_iter()
                .map(|outfmt| Self::of_outfmt(outfmt, program, app, html)),
        )
    }

    /// The answer of one search of a call, whose own formats answer `self`: the call's refusal
    /// where the formats of the whole call refuse the throw together, `self` with those that the
    /// call's other searches write (`others`, their `-outfmt` values of `program` in `app`'s
    /// application, with the call's `-html` where `html`: `api::run`'s searches by hit list size,
    /// `ReportOutputs::other_outfmts`; none on the command line), else `self`. The rule is the
    /// call's in the shared search, so that the split of its formats by `-num_descriptions` and
    /// `-num_alignments` does not change it (review 3 of line DBID pfoff-3, N2), in the programs
    /// whose formats of one search take one answer (BLASTN, BLASTX, TBLASTN and TBLASTX); the
    /// call's refusal diverges each format that the shared search refuses so, and that format's run
    /// alone, of no other format (`other_outfmts` empty), decides it (`api::alone`,
    /// `ReportOutputs::search_formats_alone`, through which every caller of several searches
    /// searches): the call never returns it. BLASTP's programs answer each format of a search as
    /// its run alone, so a search of theirs is its formats' runs whatever the call's other searches
    /// write (`blastp::report_prep::run_answers`). A search whose own formats read nothing keeps
    /// `Unread` where the call does not refuse.
    pub fn of_search(
        self,
        others: &[&str],
        program: crate::blastinput::app::Program,
        app: crate::report::archive::options::RequestKind,
        html: bool,
    ) -> Self {
        let call = Self::of_formats(
            std::iter::once(self).chain(
                others
                    .iter()
                    .map(|outfmt| Self::of_outfmt(outfmt, program, app, html)),
            ),
        );
        match call {
            FormatThrow::Refused(why) => FormatThrow::Refused(why),
            FormatThrow::Unread | FormatThrow::Writes(_) => self,
        }
    }
}

/// A run's answer given as [`FormatThrow::run`] gives it (`None`: every subject is loaded).
impl From<Option<RunThrow>> for FormatThrow {
    fn from(run: Option<RunThrow>) -> Self {
        run.map_or(FormatThrow::Unread, FormatThrow::Writes)
    }
}

/// One throw answer of a call ([`FormatAnswers`]): what decides the loads of its formats' NCBI
/// run alone, so that formats of equal answers load alike (lead decision L19 (1)).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FormatAnswer {
    /// What the formats do where a subject's lookup throws.
    pub throw: FormatThrow,
    /// Whether the query batches of the formats' run prefetch by the other answer of NCBI's
    /// `s_PreFetchSeqs` than those of the call's first format (outfmt 6 after outfmt 8, or the
    /// reverse): `common::database::FormatBatches::by_other`, a call having two kinds of batches
    /// at most.
    pub by_other: bool,
}

/// The answer of a format whose batches prefetch as those of the call's first.
impl From<FormatThrow> for FormatAnswer {
    fn from(throw: FormatThrow) -> Self {
        FormatAnswer {
            throw,
            by_other: false,
        }
    }
}

/// The throw answers of a call's formats (line RG item X7-2h, lead answer L14): each format's
/// own [`FormatAnswer`], the answer of its NCBI run alone, the formats whose answers are equal
/// sharing one, in the order of their first format. A call walks its reports' loads once per
/// answer, with that answer's batches (`blastp::report_prep::AnswerBatches`) and run record
/// (`common::database::TaxdbRun::loads_before`), and each format reads the walk, the records and
/// the checks of its own answer (`query_bioseq::per_answer`, [`RecordSets`]). A call of one format, or of formats that answer
/// alike, has one answer: the one walk of the ordinary path. A call with no format has the answer
/// of a format that reads nothing ([`FormatThrow::Unread`]), so that every call has one.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FormatAnswers {
    /// The distinct answers, in the order of their first format; never empty.
    answers: Vec<FormatAnswer>,
    /// Each format's answer (an index of `answers`), by its position in the call's format list;
    /// empty where the call has one answer, which is every format's.
    of_format: Vec<usize>,
}

impl FormatAnswers {
    /// The answer of the call's first format: the one answer of a call whose formats agree, and
    /// the walk that the run-wide reads take (the posts and texts of the first format's own).
    pub const FIRST: usize = 0;

    /// The call's one answer `answer`, which every format reads.
    pub fn one(answer: FormatThrow) -> Self {
        FormatAnswers {
            answers: vec![answer.into()],
            of_format: Vec::new(),
        }
    }

    /// The answers of a call whose formats answer `formats` (each its own, in the call's order),
    /// equal answers kept once, at their first format.
    pub fn of_formats(formats: impl IntoIterator<Item = FormatAnswer>) -> Self {
        let mut answers: Vec<FormatAnswer> = Vec::new();
        let of_format: Vec<usize> = formats
            .into_iter()
            .map(
                |answer| match answers.iter().position(|known| *known == answer) {
                    Some(index) => index,
                    None => {
                        answers.push(answer);
                        answers.len() - 1
                    }
                },
            )
            .collect();
        match answers.len() {
            0 => Self::one(FormatThrow::Unread),
            1 => Self::one(answers[0].throw),
            _ => FormatAnswers { answers, of_format },
        }
    }

    /// The distinct answers, in the order of their first format (index = answer).
    pub fn answers(&self) -> &[FormatAnswer] {
        &self.answers
    }

    /// The call's answer to a lookup that throws, which its held XML2 and JSON report takes to
    /// the next call (`HeldCarry::run`): the answer of the call's first format ([`Self::FIRST`]),
    /// whose batches are the call's.
    pub fn run_throw(&self) -> FormatThrow {
        self.answers[Self::FIRST].throw
    }

    /// The answer (an index of [`Self::answers`]) of the format at position `format` of the
    /// call's format list.
    pub fn answer_of(&self, format: usize) -> usize {
        if self.answers.len() == 1 {
            Self::FIRST
        } else {
            self.of_format[format]
        }
    }
}

/// Places that a [`RecordSets`] fills: each place, by its index, holds a value that a set puts
/// there and takes back.
pub trait RecordPlaces<V> {
    /// Puts `value` at `place` and returns what was there; `None` (and nothing put) where there
    /// is no such place.
    fn swap(&mut self, place: usize, value: V) -> Option<V>;
}

impl<V> RecordPlaces<V> for [V] {
    fn swap(&mut self, place: usize, value: V) -> Option<V> {
        self.get_mut(place)
            .map(|slot| std::mem::replace(slot, value))
    }
}

/// The record sets of a call's throw answers (line RG item X7-2h, lead answer L14;
/// [`FormatAnswers`]): what each answer's walk puts in the subjects' places before a format of
/// that answer is written (the holders' records, by the subject's rank), answers whose lists are
/// equal (`==` of each place and value: an `Arc`'s contents, not its address) sharing one set.
/// [`RecordSets::enter`] puts a set in, after taking back what the set entered before put there,
/// so that every format's writers read its own answer's records where they read them today. A
/// call with one set enters it once and keeps nothing to take back.
#[derive(Debug)]
pub struct RecordSets<V> {
    /// The distinct sets, each a list of (place, value).
    sets: Vec<Vec<(usize, V)>>,
    /// Each answer's set (an index of `sets`).
    of_answer: Vec<usize>,
    /// The set in the places now, if any.
    entered: Option<usize>,
    /// What the entered set replaced, in the order it was put (with two sets or more).
    kept: Vec<(usize, V)>,
}

impl<V: Clone + PartialEq> RecordSets<V> {
    /// The sets of answers whose walks give the (place, value) lists `lists`, by answer.
    pub fn of_answers(lists: impl IntoIterator<Item = Vec<(usize, V)>>) -> Self {
        let mut sets: Vec<Vec<(usize, V)>> = Vec::new();
        let of_answer = lists
            .into_iter()
            .map(|list| match sets.iter().position(|set| *set == list) {
                Some(index) => index,
                None => {
                    sets.push(list);
                    sets.len() - 1
                }
            })
            .collect();
        RecordSets {
            sets,
            of_answer,
            entered: None,
            kept: Vec::new(),
        }
    }

    /// The number of distinct sets.
    #[cfg(test)]
    pub fn sets(&self) -> usize {
        self.sets.len()
    }

    /// Puts the set of answer `answer` in `places`: nothing where it is in already; else what
    /// the set entered before replaced is put back (last put first), then each value of the set
    /// is put at its place.
    pub fn enter<P: RecordPlaces<V> + ?Sized>(&mut self, answer: usize, places: &mut P) {
        let set = self.of_answer[answer];
        if self.entered == Some(set) {
            return;
        }
        while let Some((place, value)) = self.kept.pop() {
            places.swap(place, value);
        }
        let keep = self.sets.len() > 1;
        for (place, value) in &self.sets[set] {
            if let Some(before) = places.swap(*place, value.clone()) {
                if keep {
                    self.kept.push((*place, before));
                }
            }
        }
        self.entered = Some(set);
    }
}

/// The report and field list of the `-outfmt` value `outfmt` as NCBI reads it
/// (`app::parse_formatting_string`) and `app`'s formatter writes it (`TabularSpec::of_app`);
/// `None` for a value that NCBI refuses.
pub(crate) fn parsed_outfmt(
    outfmt: impl AsRef<[u8]>,
    app: crate::report::archive::options::RequestKind,
) -> Option<(
    crate::blastinput::app::ReportFormat,
    Option<super::tabular::TabularSpec>,
)> {
    use crate::blastinput::app::{parse_formatting_string, ReportFormat};
    let choice = parse_formatting_string(outfmt).ok()?;
    let format = ReportFormat::from_number(choice.number)?;
    Some((
        format,
        super::tabular::TabularSpec::of_app(format, &choice, app),
    ))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1146-1155 (cited at
// `common::database::taxdb_error`)
/// Whether `program`'s report `format` (with its field list `spec`; `None` for a format without
/// one and for the default outfmt 6 and 7, whose `saccver` loads the subject) writes what it
/// writes with a readable taxonomy database where a file of that database does not open
/// (`SeqDbError::TaxdbThrows`), so that every load of a database sequence with a positive taxid
/// and every taxid lookup throw: a table or organism report that LOSAT writes the same
/// (`tabular::TabularSpec::unchanged_by_load_throws`),
/// and the Seq-align and archive formats, which load no subject. Such a run's only change is the
/// batches' prefetch, which catches the throw with its warning
/// (`common::database::batch_prefetch`), and psiblast's PSSM, which reads no letters of such a
/// subject (`common::database::TaxdbRun::load_throws`). The other formats read such a subject as
/// their own `catch` decides (`Unknown` ids, `N/A` names, alignments without letters) or end the
/// run, which LOSAT refuses.
pub fn unchanged_by_load_throws(
    format: crate::blastinput::app::ReportFormat,
    spec: Option<&super::tabular::TabularSpec>,
    program: crate::blastinput::app::Program,
) -> bool {
    use crate::blastinput::app::ReportFormat;
    match format {
        ReportFormat::Tabular
        | ReportFormat::TabularWithComments
        | ReportFormat::CommaSeparatedValues
        | ReportFormat::CommaSeparatedValuesWithHeader
        | ReportFormat::TaxFormat => {
            spec.is_some_and(|spec| spec.unchanged_by_load_throws(program))
        }
        ReportFormat::AsnText
        | ReportFormat::AsnBinary
        | ReportFormat::ArchiveFormat
        | ReportFormat::JsonSeqalign => true,
        ReportFormat::Pairwise
        | ReportFormat::QueryAnchoredIdentities
        | ReportFormat::QueryAnchoredNoIdentities
        | ReportFormat::FlatQueryAnchoredIdentities
        | ReportFormat::FlatQueryAnchoredNoIdentities
        | ReportFormat::Xml
        | ReportFormat::Json
        | ReportFormat::Xml2
        | ReportFormat::JsonS
        | ReportFormat::Xml2S
        | ReportFormat::Sam => false,
    }
}

/// [`unchanged_by_load_throws`] of every `-outfmt` value of `outfmts` of `program`'s run in
/// `app`'s application (a value that NCBI refuses is not).
pub fn unchanged_by_load_throws_outfmts<O: AsRef<[u8]>>(
    outfmts: impl IntoIterator<Item = O>,
    program: crate::blastinput::app::Program,
    app: crate::report::archive::options::RequestKind,
) -> bool {
    outfmts.into_iter().all(|outfmt| {
        parsed_outfmt(outfmt, app)
            .is_some_and(|(format, spec)| unchanged_by_load_throws(format, spec.as_ref(), program))
    })
}

/// What the description line of a pairwise report (outfmt 0 to 4) writes for a subject whose
/// loads give another sequence ([`HitLoads::described_line`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Described {
    /// The title of the other sequence's line that its second lookup, by the display id, gives
    /// (`ScopeWalk::display_held`, `ShownBioseq::described_by`).
    Line(u32),
    /// The line of NCBI's `catch` (`ParsedSubject::thrown_description`): the load threw there,
    /// before a later load of the report (its alignment's) gave the other sequence, whose record
    /// the alignment writes.
    Thrown,
}

/// What NCBI's reports do at the `Hit` (outfmt 5, 13 to 16), the rows (outfmt 6, 7, 10 and 20) or
/// the organism report's HSPs (outfmt 18) of a subject: the one answer to "this subject's lookup
/// throws there" and "this subject is never loaded", which the refusals
/// (`ParsedSubject::fetched`, the tables' rows at which NCBI has no result,
/// `report::tabular::row_stop_end`), the names of the `Hit`s
/// (`blast_xml::subjects::HitNames`), the tables' rows (`report::tabular::SubjectLookup::Throws`)
/// and their names and taxonomy (`common::tabular::tabular_taxonomy`, the taxonomy database's
/// lookups), the organism report (`tax_report::SubjectTable`), the taxonomy reads
/// (`common::database::read_reported_taxonomy`, the texts of the subjects that a report reads one
/// by one) and the run's record of the loads (`TaxdbRun::note_loaded`, the stop's `before`) take
/// ([`HitLoads::of_call`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum HitLoad {
    /// A report loads the subject (or the batch's prefetch does), as every subject of a run that
    /// writes another format.
    #[default]
    Loaded,
    /// A report loads the subject's own record where its lookup gives another record, none or a
    /// failure (`ParsedSubject::lookup_gives_other_than`): a place before the lookup (the scope's
    /// cache or index, the data loader's `m_Ids`) holds the subject's blob from an earlier load,
    /// and LOSAT knows that NCBI's places reach it ([`ScopeWalk::answer`]). The reports write the
    /// subject's own record, as for `Loaded`; what the lookup would give is not checked
    /// (`ParsedSubject::fetched_with_scope`). Not where the lookup would leave the Bioseq handle
    /// empty: the load is then `Shown` with the subject's own sequence, whose record the writers
    /// write in place of the empty handle's. A read that takes the letters (psiblast's PSSM,
    /// [`ScopeWalk::read`]) keeps it as the subject's own sequence given instead of the lookup's.
    Placed,
    /// The subject's lookup throws where a report loads it (`lookup_throws`): NCBI loads nothing
    /// for it, its rows are written as NCBI's formatter leaves them, and the report goes on or
    /// ends at its first row that loads it as the run's [`RunThrow`] says.
    Throws,
    /// No report loads the subject: it is shown only after a subject that throws where the
    /// reports end there, or only in rows that read nothing of it (a table of `nident` alone, HSPs
    /// of no identities).
    Unread,
    /// A report loads the subject, as `Loaded`, in a run whose formats LOSAT refuses after a
    /// subject whose lookup throws (`FormatThrow::Refused`): such a lookup is refused there
    /// (`ParsedSubject::fetched`), for this reason.
    Refused(ThrowRefusal),
    /// A load of the subject gives another sequence ([`ScopeWalk`]: NCBI's scope or data loader
    /// holds it from a load before, or the prefetch's order gives it first; `ShownInstead::holder`, `None`
    /// where LOSAT cannot name it), or the subject's own sequence where its lookup alone would
    /// leave an empty handle: nothing throws there, and NCBI writes that sequence's record
    /// for the subject, which LOSAT refuses (`ParsedSubject::fetched`). Where the subject throws in
    /// one report and is shown in a later one, it is shown.
    Shown(ShownInstead),
}

/// How one query's report reads its subjects in [`HitLoads::of_call`]: whether its batch's prefetch is
/// off or fails, so that the report loads each subject where it reaches it (`one_by_one`,
/// `common::database::BatchPrefetch::loads_one_by_one`), the query batch whose scope it reads in
/// (`batch`: a number that the program gives each query batch of the run, the same in its record,
/// `common::database::TaxdbRun::loads_before`; `None` for a report read in the scope of the report
/// before, as `From<bool>` makes it: one query batch), and whether the batch's prefetch ran and
/// failed at a subject whose lookup throws on the id (`prefetch_fails`,
/// `ParsedSubject::prefetch_fails`; `one_by_one` then holds too): the prefetch may have loaded
/// each other subject of the batch before the failure, in an order that LOSAT does not follow
/// (`common::database::batch_prefetch` refuses such a batch where a load writes a text), so the
/// walk takes every subject of the batch's reports whose load does not throw as loaded before
/// them, a superset of the loads that NCBI's scope may hold there (line DBID pfoff-7).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ReportRead {
    pub one_by_one: bool,
    pub batch: Option<usize>,
    pub prefetch_fails: bool,
}

impl From<bool> for ReportRead {
    fn from(one_by_one: bool) -> Self {
        ReportRead {
            one_by_one,
            batch: None,
            prefetch_fails: false,
        }
    }
}

/// What the prefetch of one query batch gave for a subject ([`HitLoads::prefetched`]): the batch's
/// number (`ReportRead::batch`) with its answer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PrefetchAnswer {
    /// The batch's number, `PrefetchAnswer::UNNUMBERED` for `None`: a query's index in the run
    /// (`common::database::BatchPrefetch::report_read`), which LOSAT holds as a `u32`
    /// (`common::Hit::q_idx`).
    batch: u32,
    load: HitLoad,
}

// What an answer costs against the maps before the record ([`PrefetchRecord`]; reviews of RG-D
// pf-batch, M1, M1-r7, L1-r7, M1-r8 and L1-r8), on 64-bit targets and on 32-bit ones (the Web
// build). Those kept one answer, `Loaded` too, for every prefetched subject, in a slot of `(usize,
// HitLoad)`, 24 and 20 bytes, and for one whose answer was another sequence a second slot of
// `(usize, Option<usize>)`, 24 and 12 bytes, naming its batch. The record keeps only the answers
// that are another sequence: a subject that the prefetches load as itself, or whose lookup throws,
// costs nothing (was 24 and 20 bytes); one with one answer that is another sequence takes a slot of
// 24 bytes on both (was 48 and 32); one with such answers of K batches, which those kept as one, a
// slot of 32 and 16 bytes and a vector of the answers on the heap, of four answers' capacity at
// least (80 bytes; it doubles past four).
const _: () = assert!(std::mem::size_of::<PrefetchAnswer>() == 20);
#[cfg(target_pointer_width = "64")]
const _: () = assert!(
    std::mem::size_of::<(u32, PrefetchAnswer)>() == 24
        && std::mem::size_of::<(u32, Vec<PrefetchAnswer>)>() == 32
        && std::mem::size_of::<(usize, HitLoad)>() == 24
);
#[cfg(target_pointer_width = "32")]
const _: () = assert!(
    std::mem::size_of::<(u32, PrefetchAnswer)>() == 24
        && std::mem::size_of::<(u32, Vec<PrefetchAnswer>)>() == 16
        && std::mem::size_of::<(usize, HitLoad)>() == 20
);

impl PrefetchAnswer {
    /// The number of a batch that LOSAT does not number (`ReportRead::from`).
    const UNNUMBERED: u32 = u32::MAX;

    /// The answer `load` of the prefetch of the batch `batch`.
    fn new(batch: Option<usize>, load: HitLoad) -> Self {
        PrefetchAnswer {
            batch: Self::number(batch).expect("a query batch's number is a query's index"),
            load,
        }
    }

    #[cfg(test)]
    pub(crate) fn for_test(batch: Option<usize>, load: HitLoad) -> Self {
        Self::new(batch, load)
    }

    /// The record's number of the batch `batch`: `None` for a number that no query has.
    fn number(batch: Option<usize>) -> Option<u32> {
        match batch {
            None => Some(Self::UNNUMBERED),
            Some(batch) => u32::try_from(batch)
                .ok()
                .filter(|&batch| batch != Self::UNNUMBERED),
        }
    }

    /// The batch's number (`ReportRead::batch`).
    pub fn batch(self) -> Option<usize> {
        Self::batch_numbered(self.batch)
    }

    /// The batch that [`PrefetchAnswer::number`] numbers `number`.
    fn batch_numbered(number: u32) -> Option<usize> {
        (number != Self::UNNUMBERED).then_some(number as usize)
    }

    /// What the batch's prefetch gave for the subject.
    pub fn load(self) -> HitLoad {
        self.load
    }
}

/// What the prefetches of the walk's query batches gave for the subjects of their prefetch sets
/// ([`HitLoads::prefetched`]) where that is another sequence (`HitLoad::Shown`), by the subject's
/// key; the one record of the prefetch answers, whose one writer is `HitLoads::note_prefetched`
/// (RG-D pf-batch D1). No answer reads as any other answer (the subject itself, `Loaded`, or a
/// throw) or as no prefetch, which every reader takes alike: each acts on `Shown` alone (BLASTP's
/// `check_prefetched_traceback` and `check_prefetched`, the reads after a report of `HitLoads::unordered`,
/// `common::database::PrefetchLookups::each_shown`, and the walk's reports for the subjects that
/// their batch's prefetch read, `HitLoads::note_batch_answer`). A subject with one such answer
/// has it in `one`, in a slot of 24 bytes (the keys, ordinal ids or their ranks among a call's
/// subjects, are `u32`s); one with such answers of K batches has them in `several` instead, in a
/// vector by batch number (the walk notes its batches in that order; a note of an earlier batch is
/// put in its place too), read by batch in O(log K) (reviews of RG-D pf-batch, M1 and M2: K
/// answers of 20 bytes; M1-r7 and M1-r8: a subject loaded as itself, or whose lookup throws, costs
/// nothing).
///
/// Its size: one answer for each parsed subject of each batch's prefetch set (the subjects of its
/// reports, its further ones, `CallReads::prefetched`, and those of the stopping batch,
/// `CallReads::stop`) for which the prefetch gave another sequence, summed over the call's batches.
/// No answer is dropped after its batch is reported: the checks of the reported subjects read
/// every batch's answer of a subject ([`HitLoads::prefetched_batches`]; BLASTP's before the
/// reports of its batches, BLASTN's, TBLASTN's and TBLASTX's after the walk of the call's
/// reports), the walk notes every batch's answers before any reader after the walk reads one
/// (so dropping a reported batch's would not lower the peak), and the record goes with the
/// call's `HitLoads` (BLASTX: one for each batch).
#[derive(Debug, Default)]
struct PrefetchRecord {
    one: rustc_hash::FxHashMap<u32, PrefetchAnswer>,
    several: rustc_hash::FxHashMap<u32, Vec<PrefetchAnswer>>,
}

impl PrefetchRecord {
    /// The record's key of the subject `key`, an ordinal id or its rank among a call's subjects
    /// (`HitLoads::renamed`).
    fn key(key: usize) -> u32 {
        u32::try_from(key).expect("a subject's key is an ordinal id or its rank")
    }

    /// Notes the answer `load` of the prefetch of the batch `batch` for the subject `key`: it
    /// replaces that batch's earlier answer (without numbered batches, `ReportRead::from`, the
    /// last answer is kept), else it is added by its batch's number; an answer that is not another
    /// sequence (`Loaded`, a throw) is kept as no answer.
    fn note(&mut self, batch: Option<usize>, key: usize, load: HitLoad) {
        let (key, answer) = (Self::key(key), PrefetchAnswer::new(batch, load));
        let kept = matches!(load, HitLoad::Shown(_));
        // The subject's answers by batch number, out of the record until this one is in its
        // batch's place.
        let mut answers = match self.several.remove(&key) {
            Some(answers) => answers,
            None => self.one.remove(&key).into_iter().collect(),
        };
        match answers.binary_search_by_key(&answer.batch, |earlier| earlier.batch) {
            Ok(at) if kept => answers[at] = answer,
            Ok(at) => {
                answers.remove(at);
            }
            Err(at) if kept => answers.insert(at, answer),
            Err(_) => {}
        }
        match answers.len() {
            0 => {}
            1 => {
                self.one.insert(key, answers[0]);
            }
            _ => {
                self.several.insert(key, answers);
            }
        }
    }

    /// The answers for the subject `key`, by batch number.
    fn of_key(&self, key: usize) -> &[PrefetchAnswer] {
        let Ok(key) = u32::try_from(key) else {
            return &[];
        };
        match self.one.get(&key) {
            Some(answer) => std::slice::from_ref(answer),
            None => self.several.get(&key).map_or(&[], Vec::as_slice),
        }
    }

    /// The answer of the prefetch of the batch `batch` for the subject `key`.
    fn get(&self, batch: Option<usize>, key: usize) -> Option<HitLoad> {
        let batch = PrefetchAnswer::number(batch)?;
        let answers = self.of_key(key);
        let at = answers
            .binary_search_by_key(&batch, |answer| answer.batch)
            .ok()?;
        Some(answers[at].load)
    }

    /// This record with each subject's key renamed by `key` (`HitLoads::renamed`).
    fn renamed(self, key: impl Fn(usize) -> Option<usize>) -> Self {
        let rename = |old: u32| key(old as usize).map(Self::key);
        PrefetchRecord {
            one: self
                .one
                .into_iter()
                .filter_map(|(old, answer)| Some((rename(old)?, answer)))
                .collect(),
            several: self
                .several
                .into_iter()
                .filter_map(|(old, answers)| Some((rename(old)?, answers)))
                .collect(),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
/// The record of one scope of a call's walk for one subject ([`CallScopes`]): what
/// [`HitLoads`]'s per-subject maps hold (`shown`, `written`, `described`, `rows`, `read_alone`,
/// `loader_holds`), from the loads of that scope alone. NCBI's formatter empties the scope after
/// each query batch (`ResetScopeHistory`; the loader's registrations stay), so a subject's Bioseq,
/// its description line and the row its HSPs join are those of the batch's scope (line DBID hlb,
/// `RCA_O23` O2 and O3).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct ScopeEntry {
    shown: Option<ShownInstead>,
    written: Option<Option<(DbSequence, usize)>>,
    described: Option<Option<Described>>,
    row: Option<Option<usize>>,
    read_alone: bool,
    loader_holds: bool,
}

/// EXPERIMENT (LOSAT_X_BPQBLOCK): what the loads of the block search's calls gave one subject
/// with parsed Seq-ids that the one call of all queries merges in its record
/// ([`HitLoads::run_shown`], `blastp::blast_engine::database::BlastpDatabase::shown_after_calls`):
/// whether a lookup threw (`threw`: [`HitLoads::writes_shown_records`] reads the throws of every
/// scope), the other sequence that a load gave (`shown`: in a run that keeps one scope the last,
/// which that call's one record holds; else the first scope's, where its checks refuse first),
/// and in a run that keeps one scope the holder written (`written`: `Some(None)` after a load
/// that read the subject itself or gave another holder, as `HitLoads::note_shown` and
/// `HitLoads::note_unwritten` leave it).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RunShown {
    pub threw: bool,
    pub shown: Option<ShownInstead>,
    pub written: Option<Option<(DbSequence, usize)>>,
}

impl RunShown {
    /// Whether the loads gave nothing that a later call reads.
    pub fn is_empty(&self) -> bool {
        !self.threw && self.shown.is_none() && self.written.is_none()
    }

    /// These loads after those of the calls before (`before`), in a run that keeps one scope or
    /// not (`keeps_scope`). The same loads after their own merge give that merge again.
    pub fn after(self, before: RunShown, keeps_scope: bool) -> RunShown {
        RunShown {
            threw: before.threw || self.threw,
            shown: if keeps_scope {
                self.shown.or(before.shown)
            } else {
                before.shown.or(self.shown)
            },
            written: match (before.written, self.written) {
                (None, now) => now,
                (before, None) => before,
                (Some(before), Some(now)) => Some(before.filter(|_| before == now)),
            },
        }
    }

    /// Whether the one call's record writes no holder for the subject though a load gave another
    /// sequence for it, so that its checks refuse it ([`ParsedSubject::shown_reason`] of
    /// `shown`): a lookup threw, or (keeping one scope) a load read the subject itself or another
    /// holder.
    pub fn refuses(&self, keeps_scope: bool) -> bool {
        self.shown.is_some()
            && (self.threw || (keeps_scope && !matches!(self.written, Some(Some(_)))))
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:509-517
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2399
/// The records of the scopes of a call's walk ([`HitLoads::scope_of`]), the scopes that the walk
/// empties at a batch change (`ScopeWalk::enter`): none where the call's reports are of one scope
/// (one batch, or a run that keeps one scope, outfmt 5), whose record is [`HitLoads`]'s
/// per-subject maps, so that such a call keeps nothing more. Once the walk enters a second scope,
/// each scope's own entries ([`ScopeEntry`]), the first's copied from those maps as it ends; the
/// maps go on merging every scope's loads (the record of the call that the writers read).
///
/// A report is of the scope whose loads write it, that of its making: of its arrival, but for
/// the held reports (`CallReads::held`, psiblast's and deltablast's XML2 and JSON documents),
/// which NCBI makes at a later query's arrival, in the scope of that query's batch (psiblast's
/// queries are each a batch of their own, so that scope is a later one, which the formatter
/// emptied first, `ResetScopeHistory`; a later query of deltablast's batch of several arrives
/// in the batch's scope), or at the epilog (`HitLoads::make_held`), or which a later call makes
/// (`HitLoads::hand_held_on`): each making's reports are of the scope that it makes them in
/// (`CallScopes::made`), line DBID hlb step 2d-1.
#[derive(Debug, Default)]
struct CallScopes {
    /// The walk's current scope (0: the scope of the call's first report).
    current: u32,
    /// Whether the call's reports are held (`CallReads::held`): each scope's reports are those
    /// that its makings make (`CallScopes::made`), not those that arrive in it.
    by_making: bool,
    /// The first report of a held call that no making made yet (`by_making`).
    unmade: u32,
    /// Whether the walk entered a second scope (`entries` then holds each scope's record).
    split: bool,
    /// Each scope's record of a subject, by scope and key. Its order reaches nothing: each walk
    /// over it rewrites or tests an entry by its own value (`share_row`, `renamed`'s keys are
    /// distinct, `HitLoads::note_scope_reads`) or collects its keys in a set
    /// (`HitLoads::next_scope`).
    entries: rustc_hash::FxHashMap<(u32, usize), ScopeEntry>,
    /// The first report and number of the scopes, in order: of a scope that takes its first entry
    /// unnoted (`CallScopes::entry`), and of each scope that the walk enters after a noted one, or
    /// after scope 0 where that holds an entry (`HitLoads::next_scope`), so that none is noted
    /// until a scope holds an entry and every scope after it is. A report of a scope before the
    /// first noted maps to scope 0 ([`HitLoads::scope_of`]), which holds no entry where that
    /// report is of a later scope. A held call's (`by_making`) scopes are noted alike, with the
    /// reports of their makings (`start`): one of many queries none of whose scopes holds an entry
    /// notes none.
    scopes: Vec<(u32, u32)>,
    /// The first report of the current scope: the first that arrives in it, or for a held call
    /// (`by_making`) the first that a making in it makes (the first that no making made as the
    /// walk entered it, `unmade`: every making of the scope before made its reports there).
    start: u32,
    /// The subjects of `watched` that a load of the current scope (after the first) read as
    /// themselves (`HitLoads::note_own`): none of the scope's later loads writes a holder for them
    /// (`HitLoads::note_shown`), as the walk's `loaded` does for the first scope. The loads that
    /// `loaded` records alone: a lookup that throws reads nothing (`HitLoads::note_unwritten`).
    /// Emptied at each scope's entry and dropped as the walk ends; empty where the call is of one
    /// scope.
    own: rustc_hash::FxHashSet<usize>,
    /// The subjects whose own loads `own` records: those of `unsure` after the call's first walk
    /// (`HitLoads::walk_call` walks it again for them), none in that first walk, so that a walk
    /// whose loads give no other sequence records no load. Dropped as the walk ends.
    watched: rustc_hash::FxHashSet<usize>,
    /// The subjects for which a load of a scope after the first gave another sequence first in
    /// that scope after a load of the call read them itself, not `watched`: the walk does not
    /// know whether that load was of the same scope (2a's open point O-6), and the call is walked
    /// again with these `watched` (`HitLoads::walk_call`). The rule: a holder first in a later
    /// scope is unsure where the walk's `loaded` holds the subject (every load that `own` would
    /// record is in `loaded`) and the call's record had no holder written for it before
    /// (`HitLoads::written`: a written holder tells that no load of the call read the subject
    /// itself, since `note_own` clears it and an own load before the first holder keeps it from
    /// being written); a subject shown with one holder in several batches is walked once.
    unsure: rustc_hash::FxHashSet<usize>,
    /// The subjects that hold an entry in some scope's record (`entries`), so that a subject
    /// without one is told by one lookup ([`HitLoads::record_scopes`], `HitLoads::scopes_of`).
    keyed: rustc_hash::FxHashSet<usize>,
    /// The number of the call's reports (`HitLoads::scope_reports` of the last scope).
    end: u32,
}

impl CallScopes {
    /// The scope of the report `report`.
    fn scope_of(&self, report: usize) -> u32 {
        let at = self
            .scopes
            .partition_point(|&(first, _)| first as usize <= report);
        at.checked_sub(1).map_or(0, |at| self.scopes[at].1)
    }

    /// The entry of `key` in the current scope, noting the scope's first report (`start`) where
    /// it is its first entry (a held call's: the first that a making in it made,
    /// `CallScopes::made`).
    fn entry(&mut self, key: usize) -> &mut ScopeEntry {
        let current = self.current;
        debug_assert!(
            !self.by_making || self.unmade > self.start,
            "a held call's scopes record its makings' loads alone"
        );
        if self
            .scopes
            .last()
            .is_none_or(|&(_, scope)| scope != current)
        {
            self.scopes.push((self.start, current));
        }
        let keyed = &mut self.keyed;
        self.entries.entry((current, key)).or_insert_with(|| {
            keyed.insert(key);
            ScopeEntry::default()
        })
    }

    /// A making of a held call's reports (`by_making`) before the report `next`, in the current
    /// scope: the reports held since the making before (`unmade`) are of that scope, whose
    /// reports run from its `start` to its last making's `next`. The making notes nothing: the map
    /// notes the scope as it notes a scope of arrivals (`CallScopes::scopes`), so that a
    /// making in a scope that holds no entry, after scopes that hold none, maps nothing.
    fn made(&mut self, next: usize) {
        self.unmade = self.unmade.max(next as u32);
    }

    /// The records with the keys that `key` gives the subjects (`HitLoads::renamed`): the
    /// scopes stay.
    fn renamed(self, key: impl Fn(usize) -> Option<usize>) -> Self {
        CallScopes {
            entries: self
                .entries
                .into_iter()
                .filter_map(|((scope, old), mut entry)| {
                    entry.row = entry.row.map(|row| row.and_then(&key));
                    Some(((scope, key(old)?), entry))
                })
                .collect(),
            own: self.own.into_iter().filter_map(&key).collect(),
            watched: self.watched.into_iter().filter_map(&key).collect(),
            unsure: self.unsure.into_iter().filter_map(&key).collect(),
            keyed: self.keyed.into_iter().filter_map(&key).collect(),
            ..self
        }
    }

    /// [`HitLoads::note_row`] in the current scope's record.
    fn note_row(&mut self, key: usize, row: Option<usize>) {
        let current = self.current;
        let noted = self
            .entries
            .get(&(current, key))
            .and_then(|entry| entry.row);
        match (noted, row) {
            (Some(Some(_)), Some(row)) => self.share_row(key, row),
            (Some(None), _) => {}
            (_, row) => {
                let row = row.map(|row| self.row_in(current, row));
                self.entry(key).row = Some(row);
            }
        }
    }

    /// [`HitLoads::join_rows`] in the current scope's record.
    fn share_row(&mut self, key: usize, row: usize) {
        let current = self.current;
        let refused = |key: usize| {
            self.entries
                .get(&(current, key))
                .and_then(|entry| entry.row)
                == Some(None)
        };
        if refused(key) || refused(row) {
            return;
        }
        let (one, other) = (self.row_in(current, key), self.row_in(current, row));
        let (kept, joined) = (one.min(other), one.max(other));
        if kept == joined {
            return;
        }
        for (&(scope, _), entry) in self.entries.iter_mut() {
            if scope == current && entry.row == Some(Some(joined)) {
                entry.row = Some(Some(kept));
            }
        }
        self.entry(joined).row = Some(Some(kept));
    }

    /// The row of `key` in the scope `scope` ([`HitLoads::row_of`]).
    fn row_in(&self, scope: u32, key: usize) -> usize {
        match self.entries.get(&(scope, key)).and_then(|entry| entry.row) {
            Some(Some(row)) => row,
            _ => key,
        }
    }
}

// No NCBI counterpart: indexing only.
/// The subjects that a call's walk leaves out of its loads, by report and key
/// ([`CallReads::found`], [`HitLoads::found`]), held as (key, report) pairs in order: whether the
/// scope of some report of a range finds a key ([`HitLoads::found_in`], asked for each subject
/// of a batch's reports with the batch's range) is one binary search, not a test per report of
/// the range (line PAUD PRE-FOUNDIN: a self-search, whose batches find their own queries among
/// the subjects, tested each subject against every report of its batch). The one record of the
/// found subjects in the loads: made from `CallReads::found` (`HitLoads::after_in`) and renamed
/// with the keys (`HitLoads::renamed`) by [`FoundSubjects::new`] alone. 16 bytes a pair, at most
/// the pairs of `CallReads::found` (whose hash set holds 17 bytes a pair and its free slots);
/// empty, with nothing allocated, where no reported subject is found.
#[derive(Debug, Default)]
struct FoundSubjects(Vec<(usize, usize)>);

impl FoundSubjects {
    /// The subjects `found` (report, key), in any order, each pair kept once.
    fn new(found: impl IntoIterator<Item = (usize, usize)>) -> Self {
        let mut by_key: Vec<(usize, usize)> = found
            .into_iter()
            .map(|(report, key)| (key, report))
            .collect();
        by_key.sort_unstable();
        by_key.dedup();
        FoundSubjects(by_key)
    }

    fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Whether the scope of report `report` finds the subject `key`.
    fn has(&self, report: usize, key: usize) -> bool {
        self.0.binary_search(&(key, report)).is_ok()
    }

    /// Whether the scope of some report of `reports` finds the subject `key`: the first pair of
    /// `key` at or after the range's start is before its end (none in an empty range).
    fn has_in(&self, reports: std::ops::Range<usize>, key: usize) -> bool {
        let first = self.0.partition_point(|&pair| pair < (key, reports.start));
        self.0
            .get(first)
            .is_some_and(|&(found, report)| found == key && report < reports.end)
    }

    /// The pairs (report, key), by key and then report.
    fn pairs(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.0.iter().map(|&(key, report)| (report, key))
    }

    /// The subjects with each key renamed by `key` (one that `key` does not name is dropped).
    fn renamed(self, key: impl Fn(usize) -> Option<usize>) -> Self {
        FoundSubjects::new(
            self.pairs()
                .filter_map(|(report, old)| Some((report, key(old)?))),
        )
    }
}

/// [`HitLoad`] of each subject of a call's reports, by the key that the caller gives its subjects
/// (a rank, or an ordinal id): those whose lookup throws where a report reaches them, with the
/// exception, those for which a load gives another sequence ([`ScopeWalk`]), and those that no
/// report loads; every other subject is loaded. Where a format of the run refuses a lookup that
/// throws, every subject that no other sequence stands for is loaded, with the refusal's reason.
/// With the reports that NCBI's run reaches ([`HitLoads::reaches`]).
#[derive(Debug, Default)]
pub struct HitLoads {
    throws: std::collections::HashMap<usize, crate::ncbi_exception::NcbiException>,
    /// Keys whose throw ended a report or the run (`AfterThrow::EndsReport` / `EndsRun`,
    /// distinguishing `bioseq_load_throws` in XML2/JSON, which writes the `Hit` and goes on).
    stops_report: std::collections::HashSet<usize>,
    /// The subjects for which a load gives another sequence (`HitLoad::Shown`).
    shown: std::collections::HashMap<usize, ShownInstead>,
    /// Whether every load of a subject whose lookup gives another record, none or a failure
    /// gave its own record from a place before the lookup (`HitLoad::Placed`, `true`), or one
    /// gave the lookup's answer (`false`): written by [`HitLoads::note_unwritten`] alone (of
    /// [`HitLoads::note_own`] too), an entry only for such subjects ([`HitLoads::own_load`]).
    placed: std::collections::HashMap<usize, bool>,
    unread: std::collections::HashSet<usize>,
    /// Whether every `Hit` of the call's own held reports at the subject was one whose Seq-align
    /// id the scope of the arrival that makes its report finds as a query (`true`;
    /// `CallReads::held_found`, `CallReads::later_found`), or a load read it (`false`): an entry
    /// only where the call finds a subject, for subjects with such a `Hit` (a `false` one where a
    /// `true` may be). A `true` one is loaded by no report there
    /// (`HitLoad::Unread`, [`HitLoads::own_load`]); the reports write the found query's record
    /// (`held_report::MadeRecord`).
    made_found: std::collections::HashMap<usize, bool>,
    /// The subjects that a batch's failed prefetch may have loaded (`ReportRead::prefetch_fails`)
    /// and that no report reaches: loaded, but read by no report (`HitLoads::reached`).
    prefetched_only: std::collections::HashSet<usize>,
    /// Why the run's formats refuse a lookup that throws (`FormatThrow::Refused`).
    refused: Option<ThrowRefusal>,
    /// The subjects whose Bioseq's build throws at a load where the formats end apart after
    /// that throw alone (`RunThrow::bioseq_mixed`), and those that join an earlier subject's
    /// `Hit` whose load throws where the formats end apart after that throw
    /// (`RunThrow::refuses_joined`, `HitLoads::load_joined`): refused (`ThrowRefusal::Mixed`).
    mixed: std::collections::HashSet<usize>,
    /// The number of the reports given that NCBI's run reaches, where a report's load ended it
    /// (`None`: the run reaches every one).
    reached: Option<usize>,
    /// Where a load of a pairwise report ended the run, how many of the query's first hits hold
    /// those of the description lines that the report had written ([`HitLoads::joining_hits`]);
    /// `None` for a report of several results ([`CallReads::several_results`]).
    ended_lines: Option<usize>,
    /// Whether the run ended at the arrival of report `reached`, after its batch's prefetch: the
    /// held report before it threw (`CallReads::held`; [`HitLoads::prefetches`]); not where it
    /// threw before that prefetch (`CallReads::held_made_first`).
    ended_at_arrival: bool,
    /// The held reports that NCBI made in the walk, in order (`CallReads::held`).
    made: Vec<HeldMade>,
    /// What each making of `made` loads besides its `Hit`s' first subjects.
    made_loads: Vec<MadeLoads>,
    /// The query of the held report that the call hands on ([`HitLoads::held_out`]).
    held_out_query: HeldQuery,
    /// What the loads of the `Hit`s handed on from the calls before gave, by place
    /// (`CallReads::held_in`; `HitLoad::Loaded` for one not loaded in this call; the exception of
    /// one that threw is its made report's, [`HeldMade::exception`]).
    carried: Vec<HitLoad>,
    /// What the loads of the joined subjects of each such `Hit` gave ([`HeldHit::joined`], in its
    /// order; `HitLoad::Unread` for one that the scope finds as a query,
    /// [`CallReads::joined_found`]), by the `Hit`'s place; empty where its HSPs load none in this
    /// call.
    carried_joined: Vec<Vec<HitLoad>>,
    /// The `Hit`s of the report held at the end of the call, which the call hands on.
    held_out: Vec<HeldKey>,
    /// The keys of the joined subjects of each `Hit` of `held_out` ([`own_bioseqs`]; none for one
    /// that the calls before handed on, which keeps its [`HeldHit::joined`]).
    held_out_joined: Vec<Vec<usize>>,
    /// What each batch's prefetch gave for each subject of its prefetch set where that is another
    /// sequence (`HitLoad::Shown`), by key, with the batch's number (`ReportRead::batch`;
    /// [`HitLoads::prefetched`], [`HitLoads::prefetched_batches`]; the one record of the prefetch
    /// answers, RG-D pf-batch D1).
    /// Looked up for every reported subject of a batch (its checks and writes), by a hasher of the
    /// integer key rather than SipHash (~150 instructions a lookup); nothing reads it in its
    /// iteration order.
    prefetched: PrefetchRecord,
    /// The subjects with a written holder that a report of a batch without the prefetch reads
    /// ([`HitLoads::read_alone`]).
    read_alone: std::collections::HashSet<usize>,
    /// The subjects with a written holder whose blob NCBI's loader loaded by the subject's
    /// Seq-align id ([`HitLoads::loaded_for_id`]).
    loader_holds: std::collections::HashSet<usize>,
    /// The reads after the reports ([`CallReads::after`]) for which a load gives another
    /// sequence, by report and key ([`HitLoads::read_after`], made by `HitLoads::load_after`).
    after_shown: std::collections::HashMap<(usize, usize), ShownInstead>,
    /// The loads that NCBI's places answered before the lookup with another sequence than its, by
    /// report ([`HitLoads::held_loads`]).
    held: Vec<(usize, HeldLoad)>,
    /// The subjects of the batch's other calls that the walk's first prefetch loaded
    /// ([`CallReads::batch_pass`]), for the run's record of the call's loads.
    batch_pass: Vec<PassSubject>,
    /// The sequence and its loaded line that the loads (each report's, or its batch's prefetch;
    /// a held report's where it is made, [`CallReads::held`]) give for a subject where that is
    /// another sequence ([`ShownInstead::written`]), by key:
    /// `None` where two loads give other ones, or one names no line ([`HitLoads::written_holder`]).
    /// `None` also where another load gives the subject itself (one subject can be itself in one
    /// batch's scope and another sequence in the next): a load after the first holder's sets it
    /// (`HitLoads::note_own`), one before is among the walk's loads (`HitLoads::note_shown`), so
    /// that neither the walk nor the call keeps anything per subject that no load shows as
    /// another sequence (review 3 of line DBID hr-2a, M3).
    written: std::collections::HashMap<usize, Option<(DbSequence, usize)>>,
    /// What the description line of a pairwise report writes for a subject whose loads give
    /// another sequence ([`HitLoads::described_line`], `ScopeWalk::display_held`), by key: `None`
    /// where LOSAT does not know the line, or two descriptions give other lines.
    described: std::collections::HashMap<usize, Option<Described>>,
    /// The subject whose row of outfmt 1 to 4 a subject's HSPs join where its loads give a Bioseq
    /// that another row has (another sequence's, or a copy's of its record), by key
    /// ([`HitLoads::anchored_row`]): `None` where LOSAT does not merge it as NCBI does. Its order
    /// reaches nothing: each walk over it rewrites a row by its own value (`join_rows`), fills
    /// distinct keys (`next_scope`) or renames them to distinct keys (`renamed`).
    rows: rustc_hash::FxHashMap<usize, Option<usize>>,
    /// How each report of the walk reads its subjects ([`HitLoads::prefetch_of_report`]).
    reads: ReportReads,
    /// Whether the run's formats write the record of the sequence that a load gives for a subject
    /// (`ShownInstead::written`, the record writers of line DBID hr-2a: the tables of outfmt 6,
    /// 7, 10 and 20, BLAST XML, outfmt 13 to 16 and 18; of hr-2b: the pairwise reports, outfmt 0
    /// to 4; SAM, outfmt 17, still refuses such a subject), not a run whose formats refuse a throw
    /// (`HitLoads::unordered`, whose holders are only possible).
    writes_shown: bool,
    /// Whether NCBI keeps one scope for the run (`FormatThrow::keeps_scope`: outfmt 5), where
    /// the formats write such records ([`HitLoads::run_shown`]).
    keeps_scope: bool,
    /// The subjects that the walk leaves out of its loads, by report and key
    /// ([`CallReads::found`], [`HitLoads::found`], by key for [`HitLoads::found_in`]): empty
    /// where no reported subject is found.
    found: FoundSubjects,
    /// The subjects that the scope of every report that reaches them finds as a query and that
    /// no report or read loads ([`HitLoads::loaded`]: not loaded): empty where no reported
    /// subject is found.
    found_only: std::collections::HashSet<usize>,
    /// The found subjects whose `Hit` the making of a held report loads, in either walk
    /// (`CallReads::making_reads`: at an arrival or the epilog whose scope finds no query for its
    /// Seq-align id, or by a later call after NCBI drops the batch): that load asks the BLAST
    /// database data loader, so the scope's find does not spare them what the lookup finds
    /// ([`ScopeLoads::load_seen`]). By subject, the makings that load it (`HeldMade::at`; the number
    /// of the reports for the epilog and a later call). Empty where no reported subject is found.
    made_reads: rustc_hash::FxHashMap<usize, Vec<usize>>,
    /// The found subjects whose Bioseq is a sequence of deltablast's domain database
    /// ([`CallReads::domain`]): loaded, though `-db`'s loader is not asked for them.
    domain: std::collections::HashMap<usize, (u32, u32)>,
    /// The subjects of a deltablast domain section whose `-db` load throws, which every format
    /// of the call catches, with the exception (`ListedTitles::section_shown`,
    /// [`HitLoads::note_section_throws`]): kept apart from `throws`, which the walk's own loads
    /// answer (an XML2 report ends at those, while its catch of these writes the `Hit`), and read
    /// only by a table's rows ([`HitLoads::section_thrown`]).
    section_throws: std::collections::HashMap<usize, crate::ncbi_exception::NcbiException>,
    /// The records of the walk's scopes where the reports are of more than one
    /// ([`HitLoads::scope_of`], the `_in` forms of the per-subject answers).
    scoped: CallScopes,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:756-788
/// How a walk's reports read their subjects ([`ReportRead`]), as runs of reports that read alike,
/// in their order: the reports of one query batch are one run, so most calls have the first run
/// alone and allocate nothing.
#[derive(Clone, Debug, Default)]
struct ReportReads {
    /// The first run.
    first: Option<ReadRun>,
    /// The runs after it.
    more: Vec<ReadRun>,
}

/// One run of [`ReportReads`]: the reports from the end of the run before (0 for the first).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct ReadRun {
    /// The report after its last.
    end: u32,
    /// `ReportRead::batch`, numbered as [`PrefetchAnswer::number`] numbers it.
    batch: u32,
    one_by_one: bool,
    prefetch_fails: bool,
}

impl ReportReads {
    /// The reads of the walk's `reports`. A report that reads as the one before it costs one
    /// comparison: a call has a report for each of its queries.
    fn of(reports: &[(ReportRead, ReportKeys)]) -> Self {
        let mut reads = Self::default();
        let mut end = 0;
        for alike in reports.chunk_by(|(one, _), (other, _)| one == other) {
            end += alike.len();
            let read = alike[0].0;
            let run = ReadRun {
                end: end as u32,
                batch: PrefetchAnswer::number(read.batch)
                    .expect("a query batch's number is a query's index"),
                one_by_one: read.one_by_one,
                prefetch_fails: read.prefetch_fails,
            };
            if reads.first.is_none() {
                reads.first = Some(run);
            } else {
                reads.more.push(run);
            }
        }
        reads
    }

    /// How report `report` reads its subjects.
    fn read(&self, report: usize) -> Option<ReportRead> {
        let first = self.first?;
        let run = if report < first.end as usize {
            first
        } else {
            let at = self.more.partition_point(|run| run.end as usize <= report);
            *self.more.get(at)?
        };
        Some(ReportRead {
            one_by_one: run.one_by_one,
            batch: PrefetchAnswer::batch_numbered(run.batch),
            prefetch_fails: run.prefetch_fails,
        })
    }
}

/// The definition lines of a database sequence as the database holds them (its header), which a
/// call's walk reads for a holder that no report of the call names: the description line of a
/// pairwise report looks its title up again by the display id of those lines
/// ([`described_line`]): the program's database's (`common::database::holder_lines`); a test's
/// walk without a database reads none (`NO_HOLDER_LINES`). A call's walk reads each holder's
/// lines once ([`HitLoads::after`]).
pub type HolderLines<'h> =
    &'h dyn Fn(DbSequence) -> Option<std::sync::Arc<crate::seqid::DeflineSet>>;

/// [`HolderLines`] of a test's walk without a database: only the records of the call's reports.
#[cfg(test)]
pub const NO_HOLDER_LINES: HolderLines<'static> = &|_| None;

/// What a call's walk ([`HitLoads::of_call`]) loads besides its reports' own subjects, by report
/// (the index of the report among those given): `prefetched`, the further subjects of the
/// report's batch's prefetch, which no report shows (psiblast's traceback hits beyond
/// `-max_target_seqs`, `report_prep`'s `psiblast_prefetched`; the batch's prefetch loads those
/// of all its reports at once); `after`, the subjects read by their Seq-align ids after the
/// report, in the order of the reads (psiblast's PSSM of the query, read after its report and
/// before the next one, `ListedTitles::pssm_holds`); and `stop`, the prefetch of the batch
/// after the reports whose lookup stops the run (`common::database::batch_prefetch`): its query
/// batch and subjects. Empty for a call that loads nothing else. `found`: the subjects of each
/// report (by report and key) whose Seq-align id the scope of the report's batch finds as a query
/// (`report::query_bioseq::FoundShown`, `FoundFrom::hides_ordinal`: a `-parse_deflines` id or a
/// generated one): NCBI's scope gives the query's Bioseq for them before its BLAST database data
/// loader is asked (step 0 of line RG item X7-2a-2), so the walk loads nothing of them: no blob, no
/// id that the loader registers ([`WalkIds`]), no holder; their answer is `HitLoad::Loaded`, and a
/// subject that no other report loads is not loaded ([`HitLoads::loaded`]: its rows are the found
/// query's, which look nothing up). Empty where no reported subject is found (one test per report
/// on an ordinary run). `domain`: the keys of `found` (and of `after`) whose Bioseq NCBI's scope
/// finds in deltablast's domain database (`-show_domain_hits`, BLASTP's
/// `ListedTitles::domain_shown`) rather than as a query, with that database's sequence (its
/// ordinal id) and the line that its loader builds the Bioseq of: `-db`'s loader is not asked for them
/// either (nor by the reads after a report, `load_after`), but their Bioseq is the domain
/// sequence's, which is loaded and whose taxids the rows look up ([`HitLoads::loaded`]).
/// `held`: the call's reports are held until the next report arrives
/// (psiblast's XML2 and JSON documents, `blast_xml2::reports_held`): NCBI loads a held report's
/// `Hit`s when it makes the report ([`HitLoads::made`]), at the arrival of the next report whose
/// results do not join it (`joins`, by report), after that report's batch's prefetch, or at the
/// epilog (`epilog`: the call's end is the run's epilog; `later`: a later call makes it, and the
/// call hands the held report on, [`HitLoads::held_out`]; neither: the run stops after the call,
/// and NCBI never makes it), so a `Hit` that throws ends the run there; `dropped`: the call that
/// makes the report handed on (`later`) makes it after NCBI drops this call's batch from the
/// scope (the batch's last report: the first later result that does not join it, or the
/// epilog, makes it);
/// `held_in`: the `Hit`s of the held report that the calls before handed on (psiblast's rounds
/// and queries, each a call of its own), loaded at this call's first arrival or its epilog;
/// `held_made_first`: a result of another database made that report before this call's prefetch
/// (`HeldCarry::made_first`), so they load as the walk enters the call's first batch, before its
/// prefetch: where `hand_held_on` made their bytes (`ScopeWalk::made_later`). A held report's
/// `Hit`s give the written holders as their loads where it is made give them (or the loads of
/// `hand_held_on`), in the scope there: the arrival's batch's, and at the epilog a scope of its
/// own, which the formatter emptied after the last query, unless it keeps the last batch's
/// (`epilog_in_scope`).
#[derive(Clone, Debug, Default)]
pub struct CallReads {
    pub prefetched: Vec<Vec<usize>>,
    pub after: Vec<Vec<usize>>,
    pub stop: Option<(Option<usize>, Vec<usize>)>,
    pub found: std::collections::HashSet<(usize, usize)>,
    pub domain: std::collections::HashMap<usize, (u32, u32)>,
    pub held: bool,
    pub held_in: Vec<HeldHit>,
    /// The query of the report of [`CallReads::held_in`], as the scope that makes it has it.
    pub held_in_query: HeldQuery,
    /// Each report's query, as the scope that makes the held report has it; empty where that
    /// scope still has the call's queries (not [`CallReads::dropped`]).
    pub held_queries: Vec<HeldQuery>,
    /// The `Hit`s of the held reports that the call makes at an arrival (arrival report, `Hit`:
    /// one that the calls before handed on, or one of the call's own reports before that arrival)
    /// whose Seq-align id the scope of the query whose report arrives there finds as a query: NCBI
    /// loads nothing of them there and writes that query's record ([`CallReads::held_found`]).
    pub held_found: std::collections::HashSet<(usize, HeldKey)>,
    /// The `Hit`s of the held report that the call hands on (`later`) whose Seq-align id the scope
    /// where the later call makes it finds as a query, where the call knows that scope: after NCBI
    /// drops the call's batch (`dropped`), the queries of the batch of the first later query of
    /// another Seq-id, which makes it (psiblast's and deltablast's rounds), for the call's own
    /// `Hit`s and the carried ones; in the batch's kept scope (not `dropped`), for the carried ones
    /// (`HeldKey::Carried`) that it still holds there ([`CallReads::makes_carried`] false), by the
    /// making's own lookup (psiblast's PSSM query of `-in_pssm` or `-in_msa`, which the epilog's
    /// scope holds; else the batch's queries), the call's own found ones being
    /// [`CallReads::found`]; empty elsewhere. `hand_held_on` loads nothing of them
    /// ([`CallReads::later_found`]).
    pub later_found: std::collections::HashSet<HeldKey>,
    /// The joined subjects of the carried `Hit`s (`Hit`'s place in `held_in`, place in
    /// [`HeldHit::joined`]) whose Seq-align id the scope where the call makes their report, or
    /// hands it on to be made, finds as a query: their HSPs load nothing. A call's own joined
    /// subjects are asked by their keys (`found`, `held_found`, `later_found`).
    pub joined_found: std::collections::HashSet<(usize, usize)>,
    pub held_made_first: bool,
    pub joins: Vec<bool>,
    pub epilog: bool,
    /// Whether the epilog (`epilog`) makes the held report in the scope of the run's last query
    /// batch, which NCBI's formatter keeps there: psiblast's PSSM query of `-in_pssm` or
    /// `-in_msa`, which its loop of queries never drops (`blast_xml2::Xml2Run::query_dropped`
    /// false), so that the `Hit`s find what the rounds' loads resolved (their prefetch's cache);
    /// else the formatter emptied the scope after the last query (`ResetScopeHistory`), and the
    /// epilog's scope is its own.
    pub epilog_in_scope: bool,
    pub later: bool,
    pub dropped: bool,
    /// The subjects with parsed Seq-ids (ordinal id, parsed record) of the other calls of the
    /// call's query batch that NCBI's one prefetch of the batch loads with this call's
    /// (deltablast's round 1 of a batch of several queries: NCBI prefetches the whole batch's
    /// results in one pass, `ScopeWalk::bulk`'s order, where LOSAT holds a call for each query);
    /// given to the batch's first call, whose walk's first prefetch loads them, and noted with its
    /// loads (`HitLoads::batch_pass`), so that the later calls find their answers in the batch's
    /// scope. Empty elsewhere.
    pub batch_pass: Vec<PassSubject>,
    /// Whether NCBI's one prefetch of the batch ([`CallReads::batch_pass`]) makes the handle of
    /// each Seq-align id that it resolves, in their `CSeq_id::CompareOrdered` order, before any
    /// load (deltablast's one round, its queries' ids local): ties of one packed number resolve in
    /// the order in which their infos were made ([`ScopeWalk::bulk_made`]).
    pub pass_made: bool,
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): whether the run's next call goes on with this call's walk (a
    /// call of the block search: the search of all queries is one walk), so that the run's record
    /// takes the walk's state as it is ([`WalkIds::walk`], [`ScopeRecord::take_walk`]). False
    /// elsewhere: a call of psiblast's rounds notes its one batch, the search of all queries none.
    pub walk_goes_on: bool,
    /// Whether a report shows several results of its query, one after another (PHI-BLAST's, one per
    /// pattern occurrence): the places of the hits in its reads are not those in the query's hit
    /// list, and the results before the one whose load ended the run have their alignments, so the
    /// lines of such a report do not tell which hits of that list it shows
    /// ([`HitLoads::joining_hits`]).
    pub several_results: bool,
}

/// A subject of another call of a query batch that the batch's one prefetch loads
/// ([`CallReads::batch_pass`]): its ordinal id in the database and its parsed record.
pub type PassSubject = (u32, std::sync::Arc<ParsedSubject>);

/// The keys of [`CallReads::batch_pass`] in a walk, after every key of the call's own subjects:
/// no report of the call shows them, so no answer of the call's is noted for them.
const PASS_KEYS: usize = usize::MAX / 2;

/// A `Hit` of a held report that a call hands on to the next ([`CallReads::held_in`],
/// [`HitLoads::held_out`]): the subject that its load asks for (the first of the `Hit`'s copies;
/// `None` for one without parsed Seq-ids, which every load finds as itself), its ordinal id in
/// the database (the texts of its load), and the holder whose record the reports of the call that
/// found it write for it (`written`, [`HitLoads::written_holder`] of that call, with its line;
/// `None` where they write the subject's own): the bytes of the `Hit`, made before NCBI makes
/// the report. `joined`: the `Hit`'s other subjects that are Bioseqs of their own
/// ([`own_bioseqs`], in the report's order; each with no `joined`), which its HSPs look up by
/// their own Seq-align ids after its load.
#[derive(Clone, Debug)]
pub struct HeldHit {
    pub subject: Option<std::sync::Arc<ParsedSubject>>,
    pub ordinal: u32,
    pub written: Option<(DbSequence, usize)>,
    pub joined: Vec<HeldHit>,
}

/// What LOSAT checks of a [`HeldHit`] whose load gave `load` where a later call made its report
/// ([`HeldHit::check_load`]; `BlastpDatabase::check_held_in` checks it).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HeldHitCheck {
    /// Nothing: the load gives the record that the call of the report wrote (the subject's own,
    /// checked in that call), or a later `Hit`'s throw fails the report and the load finds the
    /// subject.
    Nothing,
    /// The texts of the load, another sequence's blob, whose taxonomy texts can differ from the
    /// subject's (`shared::check_prefetched_parsed`): the record that the call of the report wrote
    /// is that sequence's (`HeldHit::written`), or a later `Hit`'s throw fails the report (no
    /// record of the report is written).
    Texts,
    /// This load checked as a call's own `Hit`s' are (`ParsedSubject::fetched`): the load gives
    /// another sequence than the one whose record the call of the report wrote, or is refused; or
    /// it finds the subject, where the call of the report wrote the record of a holder: the
    /// subject's own load where its lookup refuses it (the words of a one-round search), else the
    /// holder's (the words of a sequence that also holds its id), so that no byte differs unseen.
    Fetched(HitLoad),
}

impl HeldHit {
    /// The sequence that a dropped query's Seq-id loads ([`MadeLoads::query`]), for the run's
    /// record of the loads.
    pub fn of_query(query: std::sync::Arc<ParsedSubject>) -> Option<Self> {
        Some(HeldHit {
            ordinal: query.database_sequence()?.ordinal(),
            subject: Some(query),
            written: None,
            joined: Vec::new(),
        })
    }

    /// What LOSAT checks of the `Hit`'s load `load` where a later call made its report, after
    /// which a later `Hit`'s throw failed the report or not (`report_fails`).
    pub fn check_load(&self, load: HitLoad, report_fails: bool) -> HeldHitCheck {
        let Some(subject) = self.subject.as_deref() else {
            return HeldHitCheck::Nothing;
        };
        match load {
            HitLoad::Shown(_) | HitLoad::Refused(_) if report_fails => HeldHitCheck::Texts,
            _ if report_fails => HeldHitCheck::Nothing,
            HitLoad::Shown(shown)
                if shown.written().is_some() && shown.written() == self.written =>
            {
                HeldHitCheck::Texts
            }
            HitLoad::Shown(_) | HitLoad::Refused(_) => HeldHitCheck::Fetched(load),
            _ => match self.written {
                None => HeldHitCheck::Nothing,
                Some(_) if subject.fetched(true, HitLoad::Loaded).is_err() => {
                    HeldHitCheck::Fetched(HitLoad::Loaded)
                }
                Some((holder, _)) => {
                    let shown = ShownInstead::unlined(Some(holder), ShownBy::Holder);
                    HeldHitCheck::Fetched(HitLoad::Shown(shown))
                }
            },
        }
    }
}

/// What a call of a run whose reports are written by several calls (psiblast's rounds and
/// queries) hands to the next call's walk, or to the rounds' epilog: the `Hit`s of the report
/// held at its end ([`HitLoads::held_out`], as [`HeldHit`]s), the run's answer for a subject
/// whose lookup throws ([`FormatThrow`], the same for every call of the run).
/// `made_first`: a result of another database made the report before the next call's prefetch
/// (deltablast's domain section, which NCBI formats before its batch's round 1 is prefetched,
/// `deltablast_app.cpp:405-417`, for the `-db` `Hit`s held before it; the first query's round 1
/// after the sections of a batch of several queries, for the last section's domain `Hit`s): the
/// next call loads the `Hit`s as its walk enters its first batch, before that prefetch
/// ([`CallReads::held_made_first`]), and its writer reads none of them ([`HeldMade::made_first`]).
#[derive(Clone, Debug, Default)]
pub struct HeldCarry {
    pub hits: Vec<HeldHit>,
    /// The report's query, as the scope that makes it has it.
    pub query: HeldQuery,
    pub run: FormatThrow,
    pub made_first: bool,
}

impl HeldCarry {
    /// Whether the making of the report asks this walk's database for a sequence: a `Hit`'s, or
    /// that of the query's Seq-id.
    pub fn loads(&self) -> bool {
        !self.hits.is_empty() || self.query.asks_loaders()
    }
}

/// Where the `Hit` of a held report comes from in a call's walk: the key of its first subject in
/// the call's reports, or its place among the `Hit`s that the calls before handed on
/// ([`CallReads::held_in`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum HeldKey {
    Key(usize),
    Carried(usize),
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2205-2216
/// A held report that NCBI made in a call's walk ([`HitLoads::made`]): at the arrival of report
/// `at` of those given (after its batch's prefetch; the number of the reports for the epilog), its
/// `Hit`s in the order of their loads, what each `Hit`'s load there gave (`answers`, by place, up
/// to the one whose throw fails the report; `HitLoad::Throws` for a `Hit` that the `catch` writes,
/// the Bioseq's build alone throwing, after which the next `Hit` loads its own Seq-align id;
/// `HitLoad::Loaded` for a `Hit` that no format of the run reads, and for
/// one without parsed Seq-ids: the record that the writers write for the `Hit` at the made point,
/// a `Key`'s and a `Carried` one's alike), and the place among them
/// of the `Hit` whose load threw and failed the report (`thrown`, [`AfterThrow::ends_report`])
/// and its exception (`exception`): no `Hit` after it is
/// loaded, and the report fails there (outfmt 15 and 16 leave it out with the exception's post,
/// 13 and 14 end the run). `made_first`: the walk made it as it entered its first batch, before
/// that batch's prefetch (`at` 0, [`CallReads::held_made_first`]): the report that a result of
/// another database before the call makes at its arrival ([`HeldCarry::made_first`]): with
/// rounds, deltablast's domain section, whose writer writes it with this walk's answers (of
/// `-db`'s walk), or the first query's round 1 after the sections of a batch of several queries,
/// whose writer wrote the last section's report before (of the domain database's walk, at the
/// next batch's first section); the call's own writer makes no report with them. Nothing is left
/// to make at that arrival after it: a walk makes at most one report at an arrival.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HeldMade {
    pub at: usize,
    pub hits: Vec<HeldKey>,
    pub answers: Vec<HitLoad>,
    pub thrown: Option<usize>,
    pub exception: Option<crate::ncbi_exception::NcbiException>,
    pub made_first: bool,
}

impl HeldMade {
    /// The exception with which the report fails after it is made, where the `Hit` whose load
    /// threw is one that the calls before handed on (`HeldKey::Carried`: its kept record does not
    /// throw; a call's own `Hit` fails the report at its names' lookup, `XmlHit::lookup_throws`).
    pub fn failure(&self) -> Option<&crate::ncbi_exception::NcbiException> {
        self.thrown
            .and_then(|thrown| self.hits.get(thrown))
            .filter(|hit| matches!(hit, HeldKey::Carried(_)))
            .and(self.exception.as_ref())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:579-597
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153
/// What the scope where NCBI makes a held report (`CallReads::held`) gives for the Seq-id of the
/// report's query, which the report asks for before its first `Hit` (`s_SetBlastXMLSearch`), and
/// each HSP before its subject's.
#[derive(Clone, Debug, Default)]
pub enum HeldQuery {
    /// The query's own Bioseq: its batch is still in the scope.
    #[default]
    InScope,
    /// NCBI dropped the query, and the lookup of its Seq-id gives this sequence of the walk's
    /// database (its record by the query's Seq-id): the report loads it.
    Served(std::sync::Arc<ParsedSubject>),
    /// NCBI dropped the query, and the other database of the scope serves its Seq-id.
    ServedElsewhere,
    /// NCBI dropped the query, and no data loader serves its Seq-id (these keys): the scope keeps
    /// the id unresolved.
    Unserved(IdKeys),
    /// NCBI dropped the query, and the load of its Seq-id throws.
    Throws,
}

impl HeldQuery {
    /// Whether the report's scope asks this walk's database for the query's Seq-id.
    fn asks_loaders(&self) -> bool {
        matches!(self, HeldQuery::Served(_) | HeldQuery::Unserved(_))
    }

    /// Whether the report's HSPs find a Bioseq for the query: where they find none, each throws
    /// before it asks for its subject's.
    fn has_bioseq(&self) -> bool {
        !matches!(self, HeldQuery::Unserved(_) | HeldQuery::Throws)
    }
}

/// What the making of a held report loads besides its `Hit`s' first subjects
/// ([`HitLoads::made_loads`]).
#[derive(Clone, Debug, Default)]
pub struct MadeLoads {
    /// The sequence that the query's Seq-id loads, before the `Hit`s ([`HeldQuery::Served`]).
    pub query: Option<std::sync::Arc<ParsedSubject>>,
    /// Whether NCBI's places give another sequence for the query's Seq-id than its lookup, which
    /// LOSAT writes ([`ScopeWalk::load_query`]).
    pub query_other: bool,
    /// The joined subjects that the HSPs load as themselves, in their order: the place of the
    /// `Hit`, and the subject's key, or for a carried `Hit` its index in [`HeldHit::joined`].
    pub joined: Vec<(usize, usize)>,
}

/// Where a call's held report is made after its last report ([`CallReads::held_end`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum HeldEnd {
    /// At the run's epilog.
    Epilog,
    /// By a later call, to which the call hands it on ([`HitLoads::held_out`]).
    Later,
    /// Never: the run stops at the call's stopping batch, or after the call.
    Never,
}

impl CallReads {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399 (cited at
    // `HitLoads::make_held`)
    /// Whether the arrival of report `report`'s results makes the held report before it: unless
    /// they join it (`joins`, the query's next round). The one rule of the walks of the held
    /// reports (`HitLoads::after`).
    pub fn arrival_makes_held(&self, report: usize) -> bool {
        !self.joins.get(report).copied().unwrap_or(false)
    }

    /// Where the report held after the call's last report is made: never where a batch's prefetch
    /// stops the run first (`stop`), at the epilog, by a later call, or never (the run stops
    /// after the call). The one rule of the walks, as [`CallReads::arrival_makes_held`].
    fn held_end(&self) -> HeldEnd {
        if self.stop.is_some() {
            HeldEnd::Never
        } else if self.epilog {
            HeldEnd::Epilog
        } else if self.later {
            HeldEnd::Later
        } else {
            HeldEnd::Never
        }
    }

    /// The further prefetched subjects of report `report`.
    fn prefetched(&self, report: usize) -> &[usize] {
        self.prefetched.get(report).map_or(&[], Vec::as_slice)
    }

    /// The reads after report `report`.
    fn after(&self, report: usize) -> &[usize] {
        self.after.get(report).map_or(&[], Vec::as_slice)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
    // `ParsedSubject::hidden_by_query`)
    /// Whether the scope of report `report`'s batch finds a query for the subject `key`
    /// ([`CallReads::found`]): the walk leaves it out of its loads.
    fn found(&self, report: usize, key: usize) -> bool {
        !self.found.is_empty() && self.found.contains(&(report, key))
    }

    /// The reports of the `reports` given whose arrival makes a held report
    /// ([`CallReads::arrival_makes_held`]), in order: the first makes the held report of the
    /// `Hit`s that the calls before handed on (`held_in`; none: its epilog or a later call makes
    /// it), and each the report of the call's own reports before it that no earlier one made.
    /// With no report given, arrival 0 where the walk makes that report as it enters the call's
    /// first batch, whose prefetch stops the run ([`CallReads::stop_makes_first`]).
    pub fn held_arrivals(&self, reports: usize) -> impl Iterator<Item = usize> + '_ {
        (self.stop_makes_first(reports).then_some(0).into_iter())
            .chain((0..reports).filter(|&report| self.arrival_makes_held(report)))
    }

    /// Whether a making of the call's walk of its `reports` takes the `Hit`s that the calls
    /// before handed on (`held_in`): the first arrival that makes the held report
    /// ([`CallReads::held_arrivals`]), or the making as the walk enters the call's first batch
    /// ([`CallReads::held_made_first`]; also where that batch's prefetch stops the run before any
    /// report, [`CallReads::stop_makes_first`]). Else they are still held where the call hands the
    /// report on (`HitLoads::hand_held_on`, [`CallReads::later_found`]).
    pub fn makes_carried(&self, reports: usize) -> bool {
        (reports > 0 && self.held_made_first) || self.held_arrivals(reports).next().is_some()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:405-423,489-490
    /// Whether the walk makes the held report that a result of another database made before this
    /// call's prefetch ([`CallReads::held_made_first`]) where the prefetch of the call's first
    /// batch stops the run before any of its `reports` (`stop`): as the walk enters that batch,
    /// before the stop, at arrival 0 and in that batch's scope, as it does with a report there.
    pub fn stop_makes_first(&self, reports: usize) -> bool {
        reports == 0 && self.held && self.held_made_first && self.stop.is_some()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-360
    /// Whether the scope of the arrival of report `at`, which makes the held report, finds a
    /// query for its `Hit` `hit` ([`CallReads::held_found`]): the walk leaves it out of its loads.
    fn held_found(&self, at: usize, hit: HeldKey) -> bool {
        !self.held_found.is_empty() && self.held_found.contains(&(at, hit))
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3289-3299
    /// Whether the scope where a later call makes the held report that the call hands on finds a
    /// query for its `Hit` `hit` ([`CallReads::later_found`]): NCBI resolves the `Hit`'s Seq-align
    /// id in what that scope holds before it asks a loader, so the prediction loads nothing of it,
    /// a carried `Hit` in the batch's kept scope too.
    fn later_found(&self, hit: HeldKey) -> bool {
        !self.later_found.is_empty() && self.later_found.contains(&hit)
    }

    /// Whether the making of a held report loads its `Hit` `hit`, so that the call reads the
    /// `Hit`'s subjects there (their records, whose taxids the reports look up,
    /// [`HitLoads::loaded`]), though the scope of their batch found them as a query: at the
    /// arrival of report `at` (`Some`; the number of the reports for the epilog) unless the scope
    /// of that arrival finds a query for its Seq-align id ([`CallReads::held_found`]); by the
    /// later call to which the call hands it on (`None`) where that call makes it after NCBI drops
    /// the call's batch (`dropped`) and the scope there finds no query for it
    /// ([`CallReads::later_found`]): a making in the batch's scope finds what the batch found. The
    /// one rule of the walks of the held reports (`HitLoads::make_held`,
    /// `HitLoads::hand_held_on`), as [`CallReads::arrival_makes_held`].
    fn making_reads(&self, at: Option<usize>, hit: HeldKey) -> bool {
        match at {
            Some(at) => !self.held_found(at, hit),
            None => self.dropped && !self.later_found(hit),
        }
    }

    /// Whether the `Hit` at `place` of the held report `made` is one whose Seq-align id the scope
    /// of the arrival that makes the report finds as a query ([`CallReads::held_found`]): it
    /// loads nothing there.
    pub fn finds_held(&self, made: &HeldMade, place: usize) -> bool {
        made.hits
            .get(place)
            .is_some_and(|&hit| self.held_found(made.at, hit))
    }
}

/// The subjects of one-by-one reports answered by a light read (`ScopeWalk::light`), and those
/// loaded one by one: a key in `light` and not in `alone` is not [`HitLoads::read_alone`].
#[derive(Default)]
struct LightReads {
    light: std::collections::HashSet<usize>,
    alone: std::collections::HashSet<usize>,
}

impl LightReads {
    fn is_light_only(&self, key: usize) -> bool {
        self.light.contains(&key) && !self.alone.contains(&key)
    }
}

/// The query batch of the scope in which the epilog makes the held report (`CallReads::epilog`)
/// after the formatter emptied the scope after the last query (not `CallReads::epilog_in_scope`):
/// no batch of the run's.
const EPILOG_SCOPE: usize = usize::MAX;

/// The `Hit`s of a held report's entries `subjects` (keys in the report's order, `None` for an
/// entry that shows nothing), as the XML2 and JSON writers make them (`blast_xml::hit_ranges` with
/// `joins_in_hit`: a subject whose Seq-align id matches the `Hit`'s first subject's joins it, a
/// copy of its record or not; line WQA D63-presort-join): the key of each `Hit`'s first subject,
/// which its load asks for (NCBI's `Hit` reads the names and taxids of its first Seq-align alone,
/// blastxml2_format.cpp:476-509), with the keys of all its subjects.
fn held_hits<'p>(
    subjects: &[Option<usize>],
    parsed: &impl Fn(usize) -> Option<&'p ParsedSubject>,
) -> Vec<(HeldKey, Vec<usize>)> {
    super::blast_xml::hit_ranges(
        subjects,
        |subject| *subject,
        |earlier, later| match (parsed(earlier), parsed(later)) {
            (Some(earlier), Some(later)) => joins_in_hit(earlier, later),
            _ => false,
        },
    )
    .into_iter()
    .filter_map(|range| {
        let first = subjects[range.start]?;
        Some((
            HeldKey::Key(first),
            subjects[range].iter().flatten().copied().collect(),
        ))
    })
    .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153 (cited at
// `HitLoads::load_joined`)
/// The subjects of a database search's `Hit` (`keys`, in the report's order; its first `first`)
/// that are Bioseqs of their own (`rank_own_bioseq_in_hit`), each record once, by its first
/// subject there: those that the `Hit`'s HSPs look up by their own Seq-align ids
/// ([`HitLoads::load_joined`]).
fn own_bioseqs<'p>(
    (first, keys): (usize, &[usize]),
    parsed: &impl Fn(usize) -> Option<&'p ParsedSubject>,
) -> Vec<usize> {
    let Some(first_subject) = parsed(first) else {
        return Vec::new();
    };
    let mut records: Vec<(usize, &ParsedSubject)> = Vec::new();
    for &key in keys {
        let Some(subject) = parsed(key) else {
            continue;
        };
        let known = key == first
            || one_bioseq(first_subject, subject)
            || records
                .iter()
                .any(|&(record, earlier)| record == key || one_bioseq(earlier, subject));
        if !known {
            records.push((key, subject));
        }
    }
    records.into_iter().map(|(key, _)| key).collect()
}

impl HitLoads {
    /// The loads of a report whose subjects `thrown` (by key, with the exception) throw where the
    /// report loads them, every other subject loaded: blast_formatter's subjects whose lookup in
    /// the database throws on the id (`blast_formatter::tabular::SubjectSource::load_throws`),
    /// which its writers load one by one after the failed prefetch.
    pub fn of_throws(
        thrown: impl IntoIterator<Item = (usize, crate::ncbi_exception::NcbiException)>,
    ) -> Self {
        Self {
            throws: thrown.into_iter().collect(),
            ..Self::default()
        }
    }

    /// The loads of the query reports `reports`, in the order of the reports: whether the
    /// query's batch has its prefetch off, so that its report loads each subject where it reaches
    /// it (`one_by_one`, `common::database::BatchPrefetch::loads_one_by_one`), and the subject key
    /// of each of its HSP lists (or HSPs) in the report's order (`None` for an entry that shows
    /// nothing). There is one report per query of the call, numbered by it (a query without hits
    /// gives one without entries), as the writers number the queries: the `_in` answers
    /// ([`HitLoads::anchored_row_in`]) and [`HitLoads::prefetch_of_report`] read that number.
    /// Each load asks NCBI's places ([`ScopeWalk`], after the loads `before` of the run: its record
    /// of the batches, rounds and calls before these reports; [`LoadsBefore::none`] for the run's
    /// first reports),
    /// which give the subject itself, another sequence (`HitLoad::Shown`) or a lookup that throws.
    /// The entries make `Hit`s as the XML writers make
    /// them (`blast_xml::hit_ranges`: a subject whose Seq-align id matches that of the `Hit`'s
    /// first subject joins it, `joins_in_hit`; the entries of one subject that follow each other
    /// are one). In a report that reads one by one, a `Hit` loads its first subject at its first
    /// row of the first's record that loads it, and each other subject that is no copy of that
    /// record by its own Seq-align id where a row of its own reads it (`HitLoads::load_joined`; a
    /// lookup that throws there is caught at its HSPs, whatever the run's `after`, and nothing
    /// ends): every row for the run's `rows` `Every`, the rows of HSPs with identities for
    /// `WithIdentities` (`identities(report, entry)`: the largest of the identities of the HSPs of
    /// entry `entry` of report `report`, the Seq-align's `num_ident`, asked only there); a `Hit`
    /// none of whose rows loads it is not loaded and ends nothing (`HitLoad::Unread`, unless
    /// another report loads it).
    /// A `Hit` whose load throws (`lookup_throws` of `parsed(key)`) loads nothing more of the first's
    /// record; what comes after it is the run's `after` ([`FormatThrow::of_run`]):
    /// - `WritesRow` (a table of a field of the subject block, the organism report): each row looks
    ///   its own Seq-align id up, so every subject whose lookup throws throws, every other one
    ///   loads;
    /// - `WritesHit` (outfmt 5): each `Hit` looks its own subject up, so every `Hit` whose
    ///   subject's lookup throws throws, every other one loads; the copies in a `Hit` that throws
    ///   load nothing;
    /// - `EndsReport` (outfmt 15 and 16): the `Hit`s after it in the report load nothing, the next
    ///   report goes on;
    /// - `EndsRun` (outfmt 13 and 14, a table that reads the subject after its subject block):
    ///   nothing after it in the run loads (`ended`, carried from the reports before: see
    ///   [`HitLoads::after`]);
    /// - `SkipsAlignment` and `EndsAtAlignment` (outfmt 0 to 4): a report that reads one by one
    ///   gives its reads as its writer makes them (`ReportKeys::Pairwise`,
    ///   `x_pairwise_par::QueryGroup::read_order`): each description line loads its subject or
    ///   throws (with `-html` the first that throws ends the run, `AfterThrow::description_end`),
    ///   then the alignments load theirs up to the one that ends the run, if any
    ///   (`pairwise_report`); one whose batch prefetches gives its entries in any order.
    ///
    /// A batch whose prefetch runs loads every subject of its reports at once before them
    /// ([`ScopeWalk::bulk`]; a lookup that fails on a file stops the prefetch first,
    /// `common::database::batch_prefetch`); one whose prefetch fails at a lookup that throws on the
    /// id (`ReportRead::prefetch_fails`) may have loaded each other subject of the batch before
    /// the failure ([`ScopeWalk::failed_prefetch`]), and its reports then read one by one. A
    /// subject is loaded where some report loads it; one that throws in a report throws in every
    /// report that reaches it. `run` (the run's answer, [`FormatThrow::of_formats`]; `None` for
    /// `Unread`): where a format of the run refuses the throw (`HitLoad::Refused`, with the
    /// reason), LOSAT does not know the order of the loads of each format's NCBI run, so a subject
    /// is shown wherever another sequence loaded in the run may stand for it
    /// ([`HitLoads::unordered`]); where no format reads the subjects, only the batches' prefetch
    /// loads them.
    ///
    /// NCBI's application ends at the report whose load ends the run (`CATCH_ALL`): no report,
    /// and no batch's prefetch, after it runs ([`HitLoads::reaches`]).
    ///
    /// The one walk of a call also loads the subjects of `call` ([`CallReads`]): each batch's
    /// prefetch loads the further subjects of its reports with theirs, the reads after a report
    /// come after its loads (none after the report whose load ends the run), and a stopping
    /// batch's prefetch after the reports; `holders` reads the database's lines of a holder that
    /// no report names ([`HolderLines`]).
    ///
    /// With each scope's record (`CallScopes`), as [`HitLoads::of_noted`] without the walk's
    /// `m_Ids`: TBLASTN's checks make a subject's record in each scope whose reports read it
    /// ([`HitLoads::record_scopes`], line DBID hlb step 2e), and its writers read the rows and
    /// lines of each report's scope ([`HitLoads::anchored_row_in`],
    /// [`HitLoads::describes_thrown_in`]): two subjects of one Bioseq in a batch read one by one
    /// are two in a batch that the prefetch loaded. A call whose reports are of one scope keeps
    /// none.
    pub fn of_call<'p, R: Into<ReportRead>, K: Into<ReportKeys>>(
        before: LoadsBefore,
        run: impl Into<FormatThrow>,
        reports: impl IntoIterator<Item = (R, K)>,
        parsed: impl Fn(usize) -> Option<&'p ParsedSubject>,
        identities: impl Fn(usize, usize) -> usize,
        (call, holders): (&CallReads, HolderLines<'_>),
    ) -> Self {
        Self::walk_call(
            before,
            run,
            reports,
            parsed,
            identities,
            (call, holders),
            (false, true),
        )
        .0
    }

    /// [`HitLoads::of_call`] of a test's reports alone: no further subjects of the call
    /// ([`CallReads::default`]) and no holder's lines from a database (`NO_HOLDER_LINES`).
    #[cfg(test)]
    pub fn of<'p, R: Into<ReportRead>, K: Into<ReportKeys>>(
        before: LoadsBefore,
        run: impl Into<FormatThrow>,
        reports: impl IntoIterator<Item = (R, K)>,
        parsed: impl Fn(usize) -> Option<&'p ParsedSubject>,
        identities: impl Fn(usize, usize) -> usize,
    ) -> Self {
        Self::walk_call(
            before,
            run,
            reports,
            parsed,
            identities,
            (&CallReads::default(), NO_HOLDER_LINES),
            (false, true),
        )
        .0
    }

    /// [`HitLoads::of_call`] with the loader's `m_Ids` after the call's walk ([`WalkIds`]), for
    /// the record of the call's batch, which reads the order of the walk's loads
    /// (`common::database::TaxdbRun::note_loaded_with`; line DBID ord-hold). The caller keeps it
    /// only until that note: a walk of many subjects holds as many handles, which no report
    /// reads (`None` where the walk tells no order: two walks, `ScopeWalk::other`, or a run whose
    /// formats refuse a throw and that loads one by one, in an order that LOSAT does not know,
    /// `HitLoads::unordered`).
    pub fn of_noted<'p, R: Into<ReportRead>, K: Into<ReportKeys>>(
        before: LoadsBefore,
        run: impl Into<FormatThrow>,
        reports: impl IntoIterator<Item = (R, K)>,
        parsed: impl Fn(usize) -> Option<&'p ParsedSubject>,
        identities: impl Fn(usize, usize) -> usize,
        (call, holders): (&CallReads, HolderLines<'_>),
    ) -> (Self, Option<WalkIds>) {
        Self::walk_call(
            before,
            run,
            reports,
            parsed,
            identities,
            (call, holders),
            (true, true),
        )
    }

    fn walk_call<'p, R: Into<ReportRead>, K: Into<ReportKeys>>(
        before: LoadsBefore,
        run: impl Into<FormatThrow>,
        reports: impl IntoIterator<Item = (R, K)>,
        parsed: impl Fn(usize) -> Option<&'p ParsedSubject>,
        identities: impl Fn(usize, usize) -> usize,
        (call, holders): (&CallReads, HolderLines<'_>),
        (keep_ids, scopes): (bool, bool),
    ) -> (Self, Option<WalkIds>) {
        let run = run.into();
        let reports: Vec<(ReportRead, ReportKeys)> = reports
            .into_iter()
            .map(|(read, keys)| (read.into(), keys.into()))
            .collect();
        let unordered = matches!(run, FormatThrow::Refused(_))
            && reports.iter().any(|(read, _)| read.one_by_one);
        let walk_reports = |before, watched| {
            let mut walk = ScopeWalk::new(before, run.keeps_scope());
            let loads = Self::after_in(
                &std::cell::Cell::new(false),
                &mut walk,
                (run, call, holders),
                &reports,
                &parsed,
                &identities,
                scopes.then_some(watched),
            );
            (walk, loads)
        };
        let (mut walk, mut loads) = walk_reports(before, Default::default());
        // 2a's open point O-6 (line DBID hlb): where a scope after the first gave another
        // sequence first for a subject that a load of the call read before, the first walk,
        // which records no scope's own loads, does not know whether that load was of the same
        // scope (`CallScopes::unsure`); the same walk again records the own loads of those
        // subjects alone. A call whose loads give no other sequence is walked once.
        if !loads.scoped.unsure.is_empty() {
            let watched = std::mem::take(&mut loads.scoped.unsure);
            (walk, loads) = walk_reports(std::mem::take(&mut walk.before), watched);
            debug_assert!(
                loads.scoped.unsure.is_empty(),
                "the second walk watches them"
            );
        }
        // Kept only when the caller notes the batch (`of_noted`): moves `last` and `answers` out
        // of the walk in place without copying or sorting, consumed by `note_with`.
        // A call that the next goes on with keeps the walk itself.
        let ids = (keep_ids && walk.other.is_none() && !unordered).then(|| {
            if call.walk_goes_on {
                WalkIds::whole(walk)
            } else {
                WalkIds::from_walk(walk)
            }
        });
        (loads, ids)
    }

    /// [`HitLoads::of_call`] of the reports `reports` that follow those whose loads ended the run where
    /// `ended` holds true (an `EndsRun` subject that threw), which it holds after these reports
    /// too, with the walk `walk` of the loads before ([`RunLoads::loads`]). The call's record
    /// alone, unlike `of_call`, which keeps each scope's: the reports of a `RunLoads` walk are
    /// those of one batch (BLASTN's and TBLASTX's `report_loads` give each the batch of their
    /// `LoadsBefore`), whose readers read that one scope's record ([`HitLoads::merged`]).
    fn after<'p, R: Into<ReportRead>, K: Into<ReportKeys>>(
        ended: &std::cell::Cell<bool>,
        walk: &mut ScopeWalk,
        (run, call, holders): (FormatThrow, &CallReads, HolderLines<'_>),
        reports: impl IntoIterator<Item = (R, K)>,
        parsed: impl Fn(usize) -> Option<&'p ParsedSubject>,
        identities: impl Fn(usize, usize) -> usize,
    ) -> Self {
        let reports: Vec<(ReportRead, ReportKeys)> = reports
            .into_iter()
            .map(|(read, keys)| (read.into(), keys.into()))
            .collect();
        Self::after_in(
            ended,
            walk,
            (run, call, holders),
            &reports,
            &parsed,
            &identities,
            None,
        )
    }

    /// [`HitLoads::after`] of the reports `reports`: with each scope's record where `scopes` is
    /// `Some`, whose subjects are those whose own loads the scopes after the first record
    /// (`CallScopes::watched`), else the call's record alone (the one scope of a `RunLoads` walk,
    /// `HitLoads::after`).
    fn after_in<'p>(
        ended: &std::cell::Cell<bool>,
        walk: &mut ScopeWalk,
        (run, call, holders): (FormatThrow, &CallReads, HolderLines<'_>),
        reports: &[(ReportRead, ReportKeys)],
        parsed: impl Fn(usize) -> Option<&'p ParsedSubject>,
        identities: impl Fn(usize, usize) -> usize,
        scopes: Option<rustc_hash::FxHashSet<usize>>,
    ) -> Self {
        let mut loads = HitLoads {
            found: FoundSubjects::new(call.found.iter().copied()),
            domain: call.domain.clone(),
            reads: ReportReads::of(reports),
            ..HitLoads::default()
        };
        let keeps_scopes = scopes.is_some();
        loads.scoped.watched = scopes.unwrap_or_default();
        loads.scoped.end = reports.len() as u32;
        loads.scoped.by_making = call.held;
        let run = match run {
            FormatThrow::Writes(run) => Some(run),
            FormatThrow::Refused(why) => {
                loads.refused = Some(why);
                loads.unordered(walk, (reports, call), &parsed);
                // Their order unknown, such loads give the record nothing sure.
                walk.take_held();
                return loads;
            }
            FormatThrow::Unread => None,
        };
        loads.writes_shown = run.is_some();
        loads.keeps_scope = run.is_some_and(|run| run.keeps_scope);
        // The subjects that a load reads (as themselves or as another sequence: a subject in
        // `loaded` before any load gives another sequence for it was read as itself,
        // `HitLoads::note_shown`), and those counted as loaded that no load reads (`counted`: a
        // copy in another subject's `Hit`, a `Hit` none of whose rows reads its subject, one
        // whose formats end apart after its throw).
        let mut loaded = rustc_hash::FxHashSet::default();
        let mut counted = rustc_hash::FxHashSet::default();
        let mut passed = rustc_hash::FxHashSet::default();
        // The subjects that the scope of a report's batch finds as a query (`CallReads::found`):
        // counted for that report, loaded by none; `found_only` keeps those that no other report
        // loads or counts.
        let mut found_keys = rustc_hash::FxHashSet::default();
        // The subjects read by their length alone in a batch without the prefetch, answered by
        // the lookup (`ScopeWalk::light`), and those that such a batch's rows loaded: the light
        // reads of the first and not the second are not `HitLoads::read_alone`.
        let mut light_reads = LightReads::default();
        // The subjects of the reports of each batch whose prefetch fails, which that prefetch may
        // have loaded before its failure (`ReportRead::prefetch_fails`), and those of them noted
        // (`failed_prefetched`): loaded for the holders and the run's record, but read only where
        // a report reaches them (review 1 of line DBID pf7, H1).
        let mut failed_prefetches: std::collections::HashMap<Option<usize>, Vec<usize>> =
            Default::default();
        let mut failed_prefetched = std::collections::HashSet::new();
        // The records of the call's subjects by sequence, made at the first description of a
        // subject whose load gives another sequence (`ScopeWalk::display_held`); a holder that
        // these reports do not name (reported in a batch before, where each batch's reports
        // come apart), by its ordinal id where the keys are ordinal ids.
        let records = std::cell::OnceCell::new();
        let holder_record = |holder: DbSequence| {
            records
                .get_or_init(|| subject_records(reports, &parsed))
                .get(&holder.ordinal())
                .copied()
                .or_else(|| {
                    parsed(holder.ordinal() as usize).filter(|record| {
                        record.database_sequence().map(DbSequence::ordinal)
                            == Some(holder.ordinal())
                    })
                })
        };
        // The database's lines of a holder that no report names, read once per holder (each
        // description of a subject that it holds asks them; review of line DBID hr2dl, N3).
        let holder_sets = std::cell::RefCell::new(rustc_hash::FxHashMap::<
            u32,
            Option<std::sync::Arc<crate::seqid::DeflineSet>>,
        >::default());
        let read_holder = |holder: DbSequence| {
            holder_sets
                .borrow_mut()
                .entry(holder.ordinal())
                .or_insert_with(|| holders(holder))
                .clone()
        };
        let holders: HolderLines<'_> = &read_holder;
        for (report, (read, keys)) in reports.iter().enumerate() {
            if read.prefetch_fails {
                let subjects = failed_prefetches.entry(read.batch).or_default();
                // A found subject is not loaded (`CallReads::found`).
                subjects.extend(keys.keys().filter(|&key| !call.found(report, key)));
                subjects.extend_from_slice(call.prefetched(report));
            }
        }
        // The reports given, of which the run reaches those before the first that comes after
        // its end (`reached`).
        let mut given = 0;
        // The batch whose prefetch ran last (`ScopeWalk::bulk`), by the index of its first report,
        // with its end (`batch_end`).
        let mut prefetched: Option<(usize, usize)> = None;
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2363-2399
        // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:509-517
        // The held report's `Hit`s not loaded yet (`CallReads::held`): those that the calls before
        // handed on, then each report's own, with the keys of each `Hit`'s copies. NCBI makes the
        // report, and loads them, at the next report's arrival whose results do not join it, after
        // its batch's prefetch and in its scope (the formatter emptied the scope after the query
        // before, `ResetScopeHistory`), or at the epilog (`HitLoads::make_held`); the prefetch of a
        // stopping batch after the reports comes first, and the held report is never made.
        let mut pending: Vec<(HeldKey, Vec<usize>)> = (0..call.held_in.len())
            .map(|place| (HeldKey::Carried(place), Vec::new()))
            .collect();
        // The query of the report of `pending`.
        let mut held_query = call.held_in_query.clone();
        loads.carried = vec![HitLoad::Loaded; call.held_in.len()];
        loads.carried_joined = vec![Vec::new(); call.held_in.len()];
        for (report, (read, keys)) in reports.iter().enumerate() {
            // The reads after the report before (psiblast's PSSM), in its batch's scope.
            if let Some(before) = report.checked_sub(1) {
                loads.load_after(before, call, (ended, &mut *walk), &parsed);
                loads.keep_held(before, walk);
            }
            if ended.get() {
                loads.reached.get_or_insert(report);
            }
            given = report + 1;
            if walk.enter(read.batch) && report > 0 && keeps_scopes {
                loads.next_scope(report);
            }
            // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:405-417
            // A held report that a result of another database made before this call's prefetch
            // (`CallReads::held_made_first`) loads the `Hit`s handed on as the walk enters the
            // call's first batch.
            if report == 0 && call.held && call.held_made_first && !ended.get() {
                loads.make_held(
                    (report, false),
                    (&mut pending, &held_query),
                    (run, call),
                    (ended, &mut *walk),
                    &parsed,
                    (&mut loaded, &mut passed),
                );
            }
            // The batch's prefetch, which the run reaches, may have loaded every subject of the
            // batch whose load does not throw before it failed (`ScopeWalk::failed_prefetch`).
            // Only a call with such a batch looks its batch up (a lookup hashes the batch even
            // where the map holds nothing).
            if let Some(keys) = (!failed_prefetches.is_empty())
                .then(|| failed_prefetches.remove(&read.batch))
                .flatten()
                .filter(|_| read.prefetch_fails && !ended.get())
            {
                failed_prefetched.extend(loads.failed_prefetch(walk, (read.batch, keys), &parsed));
            }
            if !read.one_by_one {
                // A batch's prefetch loads every subject of its reports before them, and the
                // further subjects of its prefetch set (`CallReads::prefetched`), unless the run
                // ended before.
                if ended.get() {
                    passed.extend(keys.keys());
                } else if prefetched.is_none_or(|(_, end)| report >= end) {
                    // The batch's other calls' subjects load in the walk's first prefetch, in
                    // one pass with the call's own (`CallReads::batch_pass`).
                    if prefetched.is_none() {
                        loads.batch_pass.clone_from(&call.batch_pass);
                    }
                    let end = batch_end(reports, report);
                    prefetched = Some((report, end));
                    let (shown_keys, further) = batch_prefetch_set(reports, report..end, call);
                    let subjects: Vec<(usize, &ParsedSubject)> = shown_keys
                        .iter()
                        .chain(&further)
                        .filter_map(|&key| parsed(key).map(|subject| (key, subject)))
                        .collect();
                    let pass = loads.batch_pass.iter().enumerate();
                    let answers = walk.bulk_made(
                        subjects.iter().copied().chain(
                            pass.map(|(at, (_, subject))| (PASS_KEYS + at, subject.as_ref())),
                        ),
                        call.pass_made,
                    );
                    for (&key, &answer) in answers.iter().filter(|(&key, _)| key < PASS_KEYS) {
                        loads.note_prefetched(read.batch, key, answer);
                        // A held report reads its `Hit`s when it is made, in a later scope
                        // (`make_held`), not in the cache of its batch's prefetch.
                        if let HitLoad::Shown(shown) = answer {
                            if shown_keys.contains(&key) && !call.held {
                                loads.show(key, shown);
                            }
                        }
                    }
                    // The description lines of a pairwise report look each title up again
                    // (`ScopeWalk::display`); the bulk resolved every Seq-align id, so the order
                    // of the lines does not change what each finds.
                    if run.is_some_and(|run| run.after.is_pairwise()) {
                        for &(key, subject) in &subjects {
                            match answers.get(&key) {
                                Some(HitLoad::Loaded | HitLoad::Placed) => {
                                    if let Some(shown) = walk.display(subject) {
                                        loads.show(key, shown);
                                    }
                                }
                                Some(&HitLoad::Shown(shown)) if shown_keys.contains(&key) => {
                                    let line = described_line(
                                        walk,
                                        subject,
                                        shown,
                                        (&holder_record, holders),
                                    );
                                    if let Some(line) = line {
                                        loads.note_described(key, line.map(Described::Line));
                                    }
                                }
                                _ => {}
                            }
                        }
                    }
                    if run
                        .is_some_and(|run| matches!(run.after, AfterThrow::EndsAtAlignment { .. }))
                    {
                        // The subjects that the domain database serves, which `-db`'s loader is
                        // not asked for (`CallReads::found`): the scope holds their Bioseqs.
                        let domain: rustc_hash::FxHashSet<usize> = if call.domain.is_empty() {
                            Default::default()
                        } else {
                            reports[report..end]
                                .iter()
                                .flat_map(|(_, keys)| keys.keys())
                                .filter(|key| call.domain.contains_key(key))
                                .collect()
                        };
                        let served = domain.iter().filter_map(|&key| {
                            let &(ordinal, line) = call.domain.get(&key)?;
                            let row = AnchoredRow::Domain { ordinal, line };
                            Some((key, parsed(key)?.id_handle(), row))
                        });
                        loads.note_rows(
                            served.chain(shown_keys.iter().filter_map(|&key| {
                                let subject = parsed(key)?;
                                let row = match answers.get(&key)? {
                                    HitLoad::Shown(shown) => {
                                        AnchoredRow::of_shown(*shown, subject)?
                                    }
                                    // Its handle is empty: no Bioseq, no row (`note_rows`).
                                    _ if subject.empty_handle() => return None,
                                    HitLoad::Loaded | HitLoad::Placed => AnchoredRow::Own {
                                        sequence: None,
                                        line: NO_LINE,
                                        target: subject.target,
                                    },
                                    _ => return None,
                                };
                                Some((key, subject.id_handle(), row))
                            })),
                            true,
                        );
                    }
                }
                if !ended.get() {
                    // A found subject is neither loaded nor noted (`CallReads::found`): an
                    // earlier batch's answer for it is not this batch's, and a later batch's
                    // load of it is its first (rows `db.hr2.bp.gmi3.b1.*`). The batch's prefetch
                    // read each other subject with parsed Seq-ids. No writer reads a held
                    // report's `Hit`s in its batch's cache: they are read where it is made
                    // (`make_held`, `hand_held_on`).
                    let batch = prefetched.map(|(first, _)| reports[first].0.batch);
                    let cached = !call.held;
                    reserve_keys(
                        if cached { &mut loaded } else { &mut counted },
                        keys.len_hint(),
                    );
                    for key in keys.keys() {
                        if call.found(report, key) {
                            found_keys.insert(key);
                        } else if !cached {
                            counted.insert(key);
                        } else {
                            if let (Some(batch), Some(subject)) = (batch, parsed(key)) {
                                loads.note_batch_answer((batch, key, subject), &loaded);
                            }
                            loaded.insert(key);
                        }
                    }
                }
                if !call.held {
                    continue;
                }
            }
            if call.held {
                // The arrival of this report's results: NCBI makes the held report before it,
                // unless they join it; this report's `Hit`s are held in turn.
                if !ended.get() && call.arrival_makes_held(report) {
                    loads.make_held(
                        (report, true),
                        (&mut pending, &held_query),
                        (run, call),
                        (ended, &mut *walk),
                        &parsed,
                        (&mut loaded, &mut passed),
                    );
                }
                // The reports that join a held one are of its query.
                held_query = call.held_queries.get(report).cloned().unwrap_or_default();
                match keys {
                    _ if ended.get() => passed.extend(keys.keys()),
                    ReportKeys::Entries(subjects) => pending.extend(held_hits(subjects, &parsed)),
                    ReportKeys::Pairwise(_) => {
                        debug_assert!(false, "only the XML2 and JSON reports are held");
                    }
                }
                continue;
            }
            let Some(run) = run else {
                // No format reads the subjects: a report that reads one by one loads nothing.
                continue;
            };
            let subjects = match keys {
                ReportKeys::Pairwise(reads) => {
                    debug_assert!(run.after.is_pairwise());
                    // The scope of the report's batch gives a query for a hit's id: no load,
                    // nothing thrown, as in a table (`CallReads::found`).
                    loads.pairwise_report(
                        run,
                        reads,
                        (
                            &parsed,
                            &|key| call.found(report, key),
                            (&holder_record, holders),
                        ),
                        (ended, &mut *walk),
                        (&mut loaded, &mut passed, &mut counted, &mut found_keys),
                    );
                    if call.several_results {
                        loads.ended_lines = None;
                    }
                    continue;
                }
                ReportKeys::Entries(subjects) => subjects,
            };
            // A table and the organism report look each row's Seq-align id up; the XML reports
            // each `Hit`'s first subject, as their writers group them (`held_hits`), and a table
            // that reads the subject after its subject block each record's first row that reads
            // it (the copies of one record are one `Bioseq`; a joined subject's row looks its own
            // id up, `RunThrow::xml_hits`).
            let joins: fn(&ParsedSubject, &ParsedSubject) -> bool = if run.xml_hits {
                joins_in_hit
            } else {
                joins_as_copy
            };
            let hits = if run.after == AfterThrow::WritesRow {
                (0..subjects.len()).map(|entry| entry..entry + 1).collect()
            } else {
                super::blast_xml::hit_ranges(
                    subjects,
                    |subject| *subject,
                    |earlier, later| match (parsed(earlier), parsed(later)) {
                        (Some(earlier), Some(later)) => joins(earlier, later),
                        _ => false,
                    },
                )
            };
            // The report ended at a `Hit` that threw (`EndsReport`), or the run did (`EndsRun`).
            let mut thrown = ended.get();
            for range in hits {
                let Some(first) = subjects[range.start] else {
                    continue;
                };
                let keys = subjects[range.clone()].iter().flatten().copied();
                if thrown {
                    passed.extend(keys);
                    continue;
                }
                let Some(subject) = parsed(first) else {
                    loaded.extend(keys);
                    continue;
                };
                let bioseq_only = subject.throw_keeps_length();
                let (after, row_fetch) = run.end(bioseq_only);
                // The subjects of the first's record (the first and its copies, one `Bioseq`);
                // the others of the `Hit` are each looked up by their own Seq-align ids
                // (`HitLoads::load_joined`), where a row of theirs reads them.
                let first_unit = |key: usize| {
                    key == first || parsed(key).is_some_and(|other| one_bioseq(subject, other))
                };
                let entry_reads = |entry: usize| {
                    row_fetch == super::tabular::SubjectFetch::Every
                        || row_fetch.reads(identities(report, entry))
                };
                // The scope of the report's batch gives a query for the id: no load, nothing
                // held, nothing thrown (`CallReads::found`); so for the first and for each joined
                // subject by its own id.
                let found = |key: usize| call.found(report, key);
                let row_reads = |key: usize| {
                    !found(key)
                        && range
                            .clone()
                            .any(|entry| subjects[entry] == Some(key) && entry_reads(entry))
                };
                // A subject that no load reads, or whose load throws at its HSPs (the caught ones
                // of `HitLoads::load_joined`, which read nothing): a lookup that throws is passed,
                // another counts as loaded (its rows read nothing of it).
                let own_throws =
                    |key: usize| parsed(key).is_some_and(|other| other.lookup_throws().is_some());
                if found(first) {
                    let keys: Vec<usize> = keys.collect();
                    let load = |joined: &ParsedSubject| walk.load(joined);
                    let (joined, _) = loads.load_joined(
                        (first, &keys),
                        load,
                        (&parsed, row_reads),
                        (&loaded, true),
                        run,
                    );
                    loaded.extend(joined.iter().copied());
                    for key in keys.into_iter().filter(|key| !joined.contains(key)) {
                        if first_unit(key) || found(key) {
                            found_keys.insert(key);
                        } else if own_throws(key) {
                            passed.insert(key);
                        } else {
                            counted.insert(key);
                        }
                    }
                    continue;
                }
                // The `Hit`'s first row that loads its subject (`row_fetch`).
                let loads_it = range
                    .clone()
                    .any(|entry| subjects[entry].is_some_and(first_unit) && entry_reads(entry));
                if !loads_it {
                    // No row of the first's record reads it: no load, so nothing is held or
                    // thrown for it; its joined subjects whose rows read them load.
                    let keys: Vec<usize> = keys.collect();
                    let load = |joined: &ParsedSubject| walk.load(joined);
                    let (joined, _) = loads.load_joined(
                        (first, &keys),
                        load,
                        (&parsed, row_reads),
                        (&loaded, true),
                        run,
                    );
                    loaded.extend(joined.iter().copied());
                    let first_throws = subject.lookup_throws().is_some();
                    for key in keys.into_iter().filter(|key| !joined.contains(key)) {
                        let throws = if first_unit(key) {
                            first_throws
                        } else {
                            own_throws(key)
                        };
                        if found(key) {
                            found_keys.insert(key);
                        } else if throws {
                            passed.insert(key);
                        } else {
                            counted.insert(key);
                        }
                    }
                    continue;
                }
                if bioseq_only && run.bioseq_mixed {
                    // The formats end apart after this throw: refused (`HitLoads::load`).
                    loads.mixed.insert(first);
                    counted.extend(keys);
                    continue;
                }
                // A row that reads the subject's length alone (`slen` without a field that loads
                // its Bioseq, `RunThrow::bioseq_rows`) loads no blob (`ScopeWalk::light`).
                if run.bioseq_rows != super::tabular::SubjectFetch::Every {
                    let light = !bioseq_only
                        && !range.clone().any(|entry| {
                            subjects[entry].is_some()
                                && run.bioseq_rows.reads(identities(report, entry))
                        });
                    if loads.note_light_hit(
                        walk,
                        light,
                        &subjects[range.clone()],
                        &parsed,
                        &mut loaded,
                        &mut light_reads,
                    ) {
                        continue;
                    }
                }
                let answer = walk.load(subject);
                let exception = match answer {
                    HitLoad::Shown(shown) => {
                        loads.show(first, shown);
                        loads.note_shown(first, shown, &loaded);
                        None
                    }
                    HitLoad::Throws => subject.lookup_throws(),
                    _ => None,
                };
                let Some(exception) = exception else {
                    if !matches!(answer, HitLoad::Shown(_)) {
                        loads.note_own(first, answer, subject);
                    }
                    // The `Hit`'s HSPs load its joined subjects (`HitLoads::load_joined`).
                    let keys: Vec<usize> = keys.collect();
                    let load = |joined: &ParsedSubject| walk.load(joined);
                    let (joined, _) = loads.load_joined(
                        (first, &keys),
                        load,
                        (&parsed, row_reads),
                        (&loaded, true),
                        run,
                    );
                    loaded.insert(first);
                    loaded.extend(joined.iter().copied());
                    for key in keys
                        .into_iter()
                        .filter(|&key| key != first && !joined.contains(&key))
                    {
                        if found(key) {
                            found_keys.insert(key);
                        } else if !first_unit(key) && own_throws(key) {
                            passed.insert(key);
                        } else {
                            counted.insert(key);
                        }
                    }
                    continue;
                };
                loads.throws.insert(first, exception);
                // Outfmt 13 to 16 load nothing after a lookup throw in the report (or the run);
                // a `bioseq_load_throws` subject (`bioseq_after: WritesHit`) writes the `Hit` and
                // goes on. BLAST XML's next `Hit` and a table's next row look their own subjects
                // up, but where the report's first row throws, a table of `sacc` or `saccver` ends
                // the run.
                let ends_run =
                    after == AfterThrow::EndsRun || (run.first_row_ends && range.start == 0);
                thrown = ends_run || after.ends_report();
                if thrown {
                    loads.stops_report.insert(first);
                }
                if ends_run {
                    ended.set(true);
                }
                // A `Hit` that its `catch` writes goes on to its HSPs (`HitLoads::load_joined`).
                let keys: Vec<usize> = keys.collect();
                let (joined, _) = if thrown {
                    (Vec::new(), Vec::new())
                } else {
                    let load = |joined: &ParsedSubject| walk.load(joined);
                    loads.load_joined(
                        (first, &keys),
                        load,
                        (&parsed, row_reads),
                        (&loaded, true),
                        run,
                    )
                };
                loaded.extend(joined.iter().copied());
                for key in keys
                    .into_iter()
                    .filter(|&key| key != first && !joined.contains(&key))
                {
                    if found(key) {
                        found_keys.insert(key);
                    } else {
                        passed.insert(key);
                    }
                }
            }
        }
        if let Some(last) = given.checked_sub(1) {
            loads.load_after(last, call, (ended, &mut *walk), &parsed);
            loads.keep_held(last, walk);
        }
        if ended.get() {
            loads.reached.get_or_insert(given);
        } else if let Some((batch, keys)) = &call.stop {
            // The stopping batch's prefetch, after the reports (`CallReads::stop`).
            walk.enter(*batch);
            // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:405-423,489-490
            // Where it is the call's first batch (no report given), a held report that a result
            // of another database made before this call's prefetch (`CallReads::held_made_first`)
            // still loads the `Hit`s handed on as the walk enters that batch, before its prefetch,
            // as at the call's first report; a load there that ends the run comes before the stop.
            if call.stop_makes_first(given) {
                loads.make_held(
                    (0, false),
                    (&mut pending, &held_query),
                    (run, call),
                    (ended, &mut *walk),
                    &parsed,
                    (&mut loaded, &mut passed),
                );
            }
            if !ended.get() {
                let answers = walk.bulk(keys.iter().filter_map(|&key| Some((key, parsed(key)?))));
                for (key, answer) in answers {
                    loads.note_prefetched(*batch, key, answer);
                }
            }
        } else if call.held {
            match call.held_end() {
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2205-2216
                // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:509-562
                // The epilog makes the held report, after the reads after the last report (its
                // PSSM): in a scope of its own after the formatter's `ResetScopeHistory` after the
                // last query, else in the last batch's (`CallReads::epilog_in_scope`).
                HeldEnd::Epilog => {
                    // A scope of its own that `enter` emptied is a scope after the first of the
                    // call's record (`next_scope`); the last batch's kept scope is not.
                    if !call.epilog_in_scope
                        && walk.enter(Some(EPILOG_SCOPE))
                        && given > 0
                        && keeps_scopes
                    {
                        loads.next_scope(given);
                    }
                    loads.make_held(
                        (given, true),
                        (&mut pending, &held_query),
                        (run, call),
                        (ended, &mut *walk),
                        &parsed,
                        (&mut loaded, &mut passed),
                    );
                }
                // A later call (psiblast's next round or query) makes it; the subjects that its
                // loads read after NCBI drops the call's batch are read, as the epilog's.
                HeldEnd::Later => {
                    let made = loads.hand_held_on(
                        (&mut pending, held_query),
                        (run, call),
                        walk,
                        &parsed,
                        (&loaded, &mut passed),
                    );
                    loaded.extend(made);
                }
                HeldEnd::Never => {}
            }
        }
        // A held report that the run never makes (its end, or a stop, comes first) loads nothing.
        for (_, keys) in pending {
            passed.extend(keys);
        }
        // The stopping prefetch's loads: NCBI writes no report of its batch, and the run's record
        // keeps the loads before the stop alone.
        walk.take_held();
        // The makings' loads of the call's found subjects (`HitLoads::made_reads`), whether their
        // batches' prefetches asked for them or not.
        let found = &loads.found;
        (loads.made_reads).retain(|&key, _| found.has_in(0..reports.len(), key));
        // A load read the subject, or threw: also one refused where the formats end apart after
        // its throw (`mixed`), which the walk passes as it passes a joined subject whose throw its
        // HSPs catch (`HitLoads::load_joined`), so that it is not one that no report loads.
        let read = |key: &usize| {
            loaded.contains(key)
                || counted.contains(key)
                || loads.throws.contains_key(key)
                || loads.mixed.contains(key)
                || loads.shown.contains_key(key)
        };
        let (prefetched_only, unread) = passed
            .into_iter()
            .filter(|key| !read(key) && !found_keys.contains(key))
            .partition(|key| failed_prefetched.contains(key));
        let found_only = found_keys.into_iter().filter(|key| !read(key)).collect();
        loads.prefetched_only = prefetched_only;
        loads.unread = unread;
        // A subject that a load of the call read is not one that the reports load nothing of.
        for (key, every) in &mut loads.made_found {
            *every &= !loaded.contains(key);
        }
        loads.found_only = found_only;
        loads.note_read_alone(reports, &light_reads);
        let loader_holds = |key: usize| {
            parsed(key)
                .and_then(|subject| subject.sequence)
                .is_some_and(|sequence| walk.loaded_by_loader(sequence.ordinal()))
        };
        loads.loader_holds = loads
            .written
            .iter()
            .filter(|(_, holder)| holder.is_some())
            .map(|(&key, _)| key)
            .filter(|&key| loader_holds(key))
            .collect();
        if loads.scoped.split {
            loads.note_scope_reads(reports, &light_reads, &loader_holds);
            // The walk's alone (`note_shown`); `unsure` goes to `walk_call`.
            loads.scoped.own = Default::default();
            loads.scoped.watched = Default::default();
        }
        loads
    }

    /// [`HitLoads::note_read_alone`] and the subjects whose blob NCBI's loader loaded by their
    /// Seq-align id (`loaded_for_id`) in each scope's record, where the walk entered more than
    /// one ([`CallScopes`]): `read_alone` of the subjects with a written holder in the scope of
    /// a report of `reports` that reads them by its own lookups; `loader_holds` of those with a
    /// written holder in a scope, whose blob the loader (the walk's, kept across the scopes)
    /// loaded by the id.
    #[inline(never)]
    fn note_scope_reads(
        &mut self,
        reports: &[(ReportRead, ReportKeys)],
        light_reads: &LightReads,
        loader_holds: &dyn Fn(usize) -> bool,
    ) {
        let records = &mut self.scoped;
        let holds = |entry: &ScopeEntry| matches!(entry.written, Some(Some(_)));
        if !records.entries.values().any(holds) {
            return;
        }
        for (&(_, key), entry) in records.entries.iter_mut() {
            entry.loader_holds = holds(entry) && loader_holds(key);
        }
        for (report, (_, keys)) in reports
            .iter()
            .enumerate()
            .filter(|(_, (read, _))| read.one_by_one)
        {
            let scope = records.scope_of(report);
            for key in keys.keys() {
                if let Some(entry) = records.entries.get_mut(&(scope, key)) {
                    if holds(entry) && !light_reads.is_light_only(key) {
                        entry.read_alone = true;
                    }
                }
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2961
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    /// Records a light read of a `Hit`'s copies (`ScopeWalk::light`: each copy by its own
    /// Seq-align id, `db.id.join.blastn.light.slen.6`) where `light` and every copy has a light
    /// answer; otherwise notes the copies as loaded one by one (`LightReads::alone`) and returns
    /// `false`. Out of the generic `HitLoads::after` loop so its monomorphizations stay small.
    #[inline(never)]
    fn note_light_hit<'s>(
        &mut self,
        walk: &ScopeWalk,
        light: bool,
        subjects: &[Option<usize>],
        parsed: &dyn Fn(usize) -> Option<&'s ParsedSubject>,
        loaded: &mut rustc_hash::FxHashSet<usize>,
        light_reads: &mut LightReads,
    ) -> bool {
        let range_keys = subjects.iter().flatten().copied();
        let answers = light
            .then(|| {
                range_keys
                    .clone()
                    .map(|key| {
                        let subject = parsed(key)?;
                        Some((key, subject, walk.light(subject)?))
                    })
                    .collect::<Option<Vec<_>>>()
            })
            .flatten();
        let Some(answers) = answers else {
            light_reads.alone.extend(range_keys);
            return false;
        };
        for (key, subject, answer) in answers {
            match answer {
                HitLoad::Shown(shown) => {
                    self.show(key, shown);
                    self.note_shown(key, shown, loaded);
                }
                _ => self.note_own(key, answer, subject),
            }
            loaded.insert(key);
        }
        light_reads.light.extend(range_keys);
        true
    }

    /// The answer of the prefetch of the batch `batch` ([`ScopeWalk::bulk`], named by its first
    /// report's number; [`HitLoads::prefetched`]) that a report of that batch finds in the scope's
    /// cache for its subject `key` that the prefetch read (it answers each; not one that the
    /// batch's scope finds as a query, [`CallReads::found`]), after the loads `loaded` of the
    /// reports before: another sequence (`note_shown`), or no answer (`note_own`: the subject
    /// itself or a throw, which the record keeps as no answer; its own record from a place before
    /// the lookup too, `HitLoad::Placed`, so that it is noted as the lookup's answer, which
    /// refuses a subject whose lookup gives another record, none or a failure; where that lookup
    /// would only leave the handle empty, which is no refusal, the answer is `HitLoad::Shown` with
    /// the subject's own sequence, which the record keeps, [`ScopeWalk::answer`]).
    fn note_batch_answer(
        &mut self,
        (batch, key, subject): (Option<usize>, usize, &ParsedSubject),
        loaded: &rustc_hash::FxHashSet<usize>,
    ) {
        match self.prefetched((batch, key)) {
            Some(HitLoad::Shown(shown)) => self.note_shown(key, shown, loaded),
            _ => self.note_own(key, HitLoad::Loaded, subject),
        }
    }

    /// A load's answer `shown` for the subject `key` ([`HitLoads::written`]), after the loads
    /// `loaded`: where an earlier one read the subject while no load gave another sequence for
    /// it, it read the subject itself, and no holder is written.
    fn note_shown(
        &mut self,
        key: usize,
        shown: ShownInstead,
        loaded: &rustc_hash::FxHashSet<usize>,
    ) {
        let holder = shown.written();
        let call_entry = self.written.entry(key);
        // A holder written so far (`Some(Some(_))`): no load of the call before read the subject
        // itself (`note_own` clears it, and one before the first holder keeps it from being
        // written), so none of this scope did (`CallScopes::unsure`).
        let own_before = !matches!(
            call_entry,
            std::collections::hash_map::Entry::Occupied(ref entry) if entry.get().is_some()
        );
        call_entry
            .and_modify(|written| {
                if *written != holder {
                    *written = None;
                }
            })
            .or_insert_with(|| holder.filter(|_| !loaded.contains(&key)));
        // The scope's record (`CallScopes`): a load of the scope before that read the subject
        // itself (`CallScopes::own`); the first scope's is the merged one as it ends.
        if self.scoped.split {
            let records = &mut self.scoped;
            let own = records.own.contains(&key);
            let entry = records.entry(key);
            let first = entry.written.is_none();
            entry.written = Some(match entry.written {
                Some(written) if written != holder => None,
                Some(written) => written,
                None => holder.filter(|_| !own),
            });
            // A load of the call read the subject itself before, of this scope or of one before:
            // where the walk did not record the scope's own loads of it, it walks again
            // (`CallScopes::unsure`, `HitLoads::walk_call`). Only at a scope's first holder.
            if first
                && holder.is_some()
                && !own
                && own_before
                && loaded.contains(&key)
                && !records.watched.contains(&key)
            {
                records.unsure.insert(key);
            }
        }
    }

    /// A load whose answer `answer` gives the subject `key` (`subject`) itself (or loads
    /// nothing), which the walk's `loaded` records: no holder is written for it
    /// ([`HitLoads::written`], `HitLoads::note_unwritten`, which also notes where its own record
    /// came from, [`HitLoads::placed`]).
    fn note_own(&mut self, key: usize, answer: HitLoad, subject: &ParsedSubject) {
        // The scope's record (`CallScopes::own`): the own loads in a scope after the first of the
        // subjects `watched`, so that a later load of the same scope that gives another sequence
        // for the subject writes no holder (`note_shown`), whether or not a load of the call gave
        // one before (line DBID hlb, 2a's open point O-6: the subject's first such load in the
        // call can come after its own load in that scope). None in the call's first walk, which
        // tells the subjects to watch (`CallScopes::unsure`): a walk whose loads give no other
        // sequence pays a test of two empty tables here (no hash, no heap).
        if self.scoped.split && self.scoped.watched.contains(&key) {
            self.scoped.own.insert(key);
        }
        self.note_unwritten(key, answer, subject);
    }

    /// A load of the subject `key` (`subject`) with the answer `answer` after which no holder is
    /// written for it in the call's record or its scope's ([`HitLoads::written`]): one that gives
    /// the subject itself (`note_own`), or one whose lookup throws (`make_held`, `hand_held_on`),
    /// which reads nothing: as the walk's `loaded` leaves it out, `CallScopes::own` does, and a
    /// later load of the scope that gives another sequence writes its holder (as in the first
    /// scope). Where its lookup gives another record, none or a failure
    /// ([`ParsedSubject::lookup_gives_other_own`]), whether the load gave its own record from a
    /// place before the lookup ([`HitLoads::placed`]): a load that gave the lookup's answer
    /// (`HitLoad::Loaded`, `HitLoad::Refused`) leaves it to the lookup's refusal, whatever the
    /// other loads gave.
    fn note_unwritten(&mut self, key: usize, answer: HitLoad, subject: &ParsedSubject) {
        if self.scoped.split {
            let current = self.scoped.current;
            if let Some(entry) = self.scoped.entries.get_mut(&(current, key)) {
                if entry.written.is_some() {
                    entry.written = Some(None);
                }
            }
        }
        if let Some(written) = self.written.get_mut(&key) {
            *written = None;
        }
        match answer {
            HitLoad::Placed => {
                self.placed.entry(key).or_insert(true);
            }
            HitLoad::Loaded | HitLoad::Refused(_) if subject.lookup_gives_other_own() => {
                self.placed.insert(key, false);
            }
            _ => {}
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153, 270-285
    /// Loads, after the load of a `Hit` whose first subject is `first` (its subjects `keys` in the
    /// report's order), each of its subjects that is no copy of the first's record nor of one
    /// loaded here before it (`joins_in_hit` joins a matching Seq-align id, `held_hits`): NCBI's
    /// HSPs look each Seq-align up by its own id in the `Hit`'s scope (the subject's length and
    /// letters), where a copy's lookup gives the first's Bioseq. Another sequence that the load
    /// gives is shown as at a `Hit` (refused, `HitLoad::Shown`); a lookup that throws there is
    /// caught by the HSP's own `catch`, whatever the run does after a `Hit`'s throw, and its HSPs
    /// are written without letters or places: the subject's load throws (`HitLoad::Throws`, with
    /// its exception; no holder written, `note_unwritten`), the report goes on, and the walk's
    /// `loaded` leaves it out, as it does a `Hit`'s first subject whose load throws; where the
    /// run's formats end apart after that throw (`run`, `RunThrow::refuses_joined`: a table's row
    /// of it ends the run), it is refused instead (`ThrowRefusal::Mixed`), as the copies of its
    /// record whose rows read it; any other
    /// answer is the subject's own load (`own`: `note_own`; else a later call's making,
    /// `note_unwritten`). A subject none of whose rows, nor those of the copies of its record,
    /// read it (`reads` of each; a table's rows, `SubjectFetch`) is not looked up: NCBI's table
    /// looks each row's Seq-align id up, the XML reports every HSP's.
    /// Returns the subjects that those loads read (each loaded one with the copies of its record),
    /// and those whose lookup throws there with the copies of their records (caught at their
    /// HSPs, or refused), which read nothing.
    fn load_joined<'p>(
        &mut self,
        (first, keys): (usize, &[usize]),
        mut load: impl FnMut(&ParsedSubject) -> HitLoad,
        (parsed, reads): (
            &impl Fn(usize) -> Option<&'p ParsedSubject>,
            impl Fn(usize) -> bool,
        ),
        (loaded, own): (&rustc_hash::FxHashSet<usize>, bool),
        run: RunThrow,
    ) -> (Vec<usize>, Vec<usize>) {
        /// What the load of a record's first subject gave the record's subjects.
        #[derive(Clone, Copy)]
        enum Unit {
            /// No row of the record reads it: not looked up.
            Unread,
            /// Its load read it.
            Read,
            /// Its lookup threw, caught at its HSPs.
            Caught,
            /// Its lookup threw where the formats end apart after it: refused.
            Refused,
        }
        let Some(first_subject) = parsed(first) else {
            return (Vec::new(), Vec::new());
        };
        // Each record's first subject, its `Bioseq` (copies share it), what its load gave, and
        // the other sequence that it gave instead, if any.
        let mut units: Vec<(usize, &ParsedSubject, Unit, Option<ShownInstead>)> = Vec::new();
        let mut covered = Vec::new();
        let mut caught = Vec::new();
        let mut note = |key: usize, unit: Unit| match unit {
            Unit::Read => covered.push(key),
            Unit::Caught | Unit::Refused => caught.push(key),
            Unit::Unread => {}
        };
        for &key in keys {
            let Some(subject) = parsed(key) else {
                continue;
            };
            if key == first || one_bioseq(first_subject, subject) {
                continue;
            }
            let unit = units
                .iter()
                .find(|&&(unit, earlier, ..)| unit == key || one_bioseq(earlier, subject));
            if let Some(&(record, _, unit, shown)) = unit {
                // A copy's HSPs look its record's Bioseq up where its rows read it: they throw
                // as its first's do, and find another sequence where its first's do.
                let other = shown.filter(|shown| shown.holder() != subject.database_sequence());
                if let Some(shown) = other.filter(|_| record != key && reads(key)) {
                    self.show(key, shown);
                    self.note_shown(key, shown, loaded);
                }
                match unit {
                    Unit::Caught if reads(key) => {
                        if let Some(exception) = self.throws.get(&record).cloned() {
                            self.throws.insert(key, exception);
                        }
                    }
                    Unit::Refused if reads(key) => {
                        self.mixed.insert(key);
                    }
                    _ => {}
                }
                note(key, unit);
                continue;
            }
            let read = keys.iter().any(|&other| {
                reads(other)
                    && (other == key || parsed(other).is_some_and(|o| one_bioseq(subject, o)))
            });
            if !read {
                units.push((key, subject, Unit::Unread, None));
                continue;
            }
            let answer = load(subject);
            let exception = match answer {
                HitLoad::Throws => subject.lookup_throws(),
                _ => None,
            };
            let unit = match &exception {
                None => Unit::Read,
                Some(_) if run.refuses_joined(subject) => Unit::Refused,
                Some(_) => Unit::Caught,
            };
            match (answer, exception) {
                (HitLoad::Shown(shown), _) => {
                    self.show(key, shown);
                    self.note_shown(key, shown, loaded);
                }
                // The formats end apart after the throw: refused (`HitLoads::load`), no holder
                // written.
                (_, Some(_)) if matches!(unit, Unit::Refused) => {
                    let refused = HitLoad::Refused(ThrowRefusal::Mixed);
                    self.note_unwritten(key, refused, subject);
                    self.mixed.insert(key);
                }
                // The HSP's `catch` (NCBI's): no holder written, as at a `Hit` whose load
                // throws (`make_held`), and nothing ends.
                (_, Some(exception)) => {
                    self.note_unwritten(key, HitLoad::Throws, subject);
                    self.throws.insert(key, exception);
                }
                (answer, None) if own => self.note_own(key, answer, subject),
                (answer, None) => self.note_unwritten(key, answer, subject),
            }
            let shown = match answer {
                HitLoad::Shown(shown) => Some(shown),
                _ => None,
            };
            units.push((key, subject, unit, shown));
            note(key, unit);
        }
        (covered, caught)
    }

    /// A load's answer `shown` for the subject `key`, another sequence ([`HitLoads::load`]), in
    /// the call's record and its scope's ([`HitLoads::load_in`]).
    fn show(&mut self, key: usize, shown: ShownInstead) {
        self.shown.insert(key, shown);
        if self.scoped.split {
            self.scoped.entry(key).shown = Some(shown);
        }
    }

    /// The walk's entry of a scope after the first at the report `report` (`ScopeWalk::enter`
    /// emptied the scope): at the first, the per-subject maps, the first scope's record so far,
    /// become its entries ([`CallScopes`]); a call of one scope keeps nothing more.
    fn next_scope(&mut self, report: usize) {
        let records = &mut self.scoped;
        let held = if records.split {
            records
                .scopes
                .last()
                .is_some_and(|&(_, scope)| scope == records.current)
        } else {
            records.split = true;
            let first = &mut records.entries;
            for (&key, &shown) in &self.shown {
                first.entry((0, key)).or_default().shown = Some(shown);
            }
            for (&key, &written) in &self.written {
                first.entry((0, key)).or_default().written = Some(written);
            }
            for (&key, &described) in &self.described {
                first.entry((0, key)).or_default().described = Some(described);
            }
            for (&key, &row) in &self.rows {
                first.entry((0, key)).or_default().row = Some(row);
            }
            records.keyed.extend(first.keys().map(|&(_, key)| key));
            !first.is_empty()
        };
        records.current += 1;
        // A held call's reports of this scope are those that its makings make (`CallScopes::made`):
        // from the first that no making made before.
        records.start = if records.by_making {
            records.unmade
        } else {
            report as u32
        };
        records.own.clear();
        if held {
            // The reports of this scope map to it, not to the scope before.
            records.scopes.push((records.start, records.current));
        }
    }

    /// The subjects with a written holder ([`HitLoads::written`]) that a report of `reports`
    /// whose batch's prefetch is off or failed reads by its own lookups ([`HitLoads::read_alone`]),
    /// kept for those alone, but those that such reports read only by their length, which the
    /// lookup answered (`light_reads`, `ScopeWalk::light`): the written holder is its sequence.
    fn note_read_alone(&mut self, reports: &[(ReportRead, ReportKeys)], light_reads: &LightReads) {
        if !self.written.values().any(Option::is_some) {
            return;
        }
        let written = &self.written;
        self.read_alone = reports
            .iter()
            .filter(|(read, _)| read.one_by_one)
            .flat_map(|(_, keys)| keys.keys())
            .filter(|key| {
                matches!(written.get(key), Some(Some(_))) && !light_reads.is_light_only(*key)
            })
            .collect();
    }

    /// The prefetch of the batch `batch` (`ReportRead::batch`) that fails at a subject whose
    /// lookup throws on the id (`ReportRead::prefetch_fails`), whose prefetch set is `prefetched`
    /// (the subjects of its reports and its further ones, `CallReads::prefetched`): each subject
    /// whose load does not throw may have been loaded before the failure
    /// ([`ScopeWalk::failed_prefetch`]); what the places give then for each subject's Seq-align id
    /// ([`ScopeWalk::peek`]: where an earlier blob of the pass registered the id of one that
    /// throws, the prefetch gave that blob for it) is the prefetch's answer
    /// ([`HitLoads::prefetched`]). The keys that may have been loaded.
    fn failed_prefetch<'p>(
        &mut self,
        walk: &mut ScopeWalk,
        (batch, prefetched): (Option<usize>, Vec<usize>),
        parsed: &impl Fn(usize) -> Option<&'p ParsedSubject>,
    ) -> Vec<usize> {
        let keys: Vec<usize> = prefetched
            .iter()
            .copied()
            .filter(|&key| parsed(key).is_none_or(|subject| subject.lookup_throws().is_none()))
            .collect();
        walk.failed_prefetch(keys.iter().filter_map(|&key| Some((key, parsed(key)?))));
        for key in prefetched {
            if let Some(subject) = parsed(key) {
                self.note_prefetched(batch, key, walk.peek(subject));
            }
        }
        keys
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-410
    /// NCBI makes the held report `pending` (`CallReads::held`) at the arrival of report `at`
    /// (after its batch's prefetch, `prefetched`; else as the walk enters its batch,
    /// `CallReads::held_made_first`, [`HeldMade::made_first`]; for the number of the reports, the
    /// epilog): each `Hit` loads
    /// its subject ([`ScopeWalk::load`], in the scope of that arrival), each in its own `catch`:
    /// where only the build of the subject's Bioseq throws (`bioseq_after: WritesHit`), the `Hit`
    /// writes NCBI's caught form and the next `Hit` loads its own Seq-align id; a lookup's throw,
    /// which the held report's `Hit` of the XML2 and JSON documents does not catch
    /// ([`AfterThrow::ends_report`]), fails the report there: no `Hit` after it loads, and where
    /// the run's formats end it there (`AfterThrow::EndsRun`, outfmt 13 and 14), the run ends at
    /// this arrival, though its batch was prefetched ([`HitLoads::prefetches`]). The report
    /// is recorded ([`HitLoads::made`]) also where no format reads the subjects (`run` `None`:
    /// nothing throws or gives another sequence). The report asks for its query `query` first
    /// ([`ScopeWalk::load_query`]); its HSPs load the joined subjects only where they find a
    /// Bioseq for the query ([`HeldQuery::has_bioseq`]).
    fn make_held<'p>(
        &mut self,
        (at, prefetched): (usize, bool),
        (pending, query): (&mut Vec<(HeldKey, Vec<usize>)>, &HeldQuery),
        (run, call): (Option<RunThrow>, &CallReads),
        (ended, walk): (&std::cell::Cell<bool>, &mut ScopeWalk),
        parsed: &impl Fn(usize) -> Option<&'p ParsedSubject>,
        (loaded, passed): (
            &mut rustc_hash::FxHashSet<usize>,
            &mut rustc_hash::FxHashSet<usize>,
        ),
    ) {
        // The reports held since the making before are of this scope (`CallScopes::made`).
        self.scoped.made(at);
        let query_other = run.is_some() && walk.load_query(query);
        // A held report without `Hit`s loads its query's sequence alone.
        if pending.is_empty() && !(run.is_some() && query.asks_loaders()) {
            return;
        }
        let mut thrown = None;
        let mut thrown_exception = None;
        let mut hits = Vec::with_capacity(pending.len());
        let mut answers = Vec::with_capacity(pending.len());
        let mut made_loads = MadeLoads {
            query: match query {
                HeldQuery::Served(sequence) if run.is_some() => Some(sequence.clone()),
                _ => None,
            },
            query_other,
            joined: Vec::new(),
        };
        for (place, (hit, keys)) in pending.drain(..).enumerate() {
            hits.push(hit);
            if thrown.is_some() {
                passed.extend(keys);
                continue;
            }
            // The scope of the arrival gives a query for the id: no load, nothing held,
            // nothing thrown (`CallReads::held_found`), for a call's own `Hit` and a carried
            // one alike; the report writes that query's record (`held_report::MadeRecord`).
            // Each joined subject is asked by its own id, whatever the `Hit`'s first gives.
            let found = |key: usize| !call.making_reads(Some(at), HeldKey::Key(key));
            let hit_found = !call.making_reads(Some(at), hit);
            let subject = match hit {
                HeldKey::Key(key) => parsed(key),
                HeldKey::Carried(carried) => call.held_in[carried].subject.as_deref(),
            };
            // The `Hit`'s load here gives the holder that the writers write
            // (`HitLoads::written`; a carried `Hit`'s is checked where it is made,
            // `BlastpDatabase::check_held_in`), and the made report's answer of the `Hit`
            // (`HeldMade::answers`), a `Key`'s and a `Carried` one's alike.
            let answer = match (run, subject) {
                _ if hit_found => HitLoad::Unread,
                (Some(_), Some(subject)) => walk.load(subject),
                _ => HitLoad::Loaded,
            };
            answers.push(answer);
            let exception = match answer {
                HitLoad::Throws => subject.and_then(|subject| subject.lookup_throws()),
                _ => None,
            };
            match (hit, answer) {
                (HeldKey::Carried(carried), HitLoad::Shown(_) | HitLoad::Unread) => {
                    self.carried[carried] = answer;
                }
                (HeldKey::Carried(carried), _) if exception.is_some() => {
                    self.carried[carried] = HitLoad::Throws;
                }
                (HeldKey::Carried(_), _) | (HeldKey::Key(_), HitLoad::Unread) => {}
                (HeldKey::Key(key), HitLoad::Shown(shown)) => {
                    self.show(key, shown);
                    self.note_shown(key, shown, loaded);
                }
                (HeldKey::Key(key), _) => match (run.and(subject), &exception) {
                    // No holder is written where the `Hit`'s load throws (`note_unwritten`, as
                    // `hand_held_on`'s); `loaded` leaves it out, as `CallScopes::own` does.
                    (Some(subject), Some(exception)) => {
                        self.note_unwritten(key, HitLoad::Throws, subject);
                        self.throws.insert(key, exception.clone());
                    }
                    (Some(subject), None) => self.note_own(key, answer, subject),
                    (None, _) => {}
                },
            }
            // Where the `Hit`'s `catch` writes it (the Bioseq's build alone throws,
            // `bioseq_after: WritesHit`), each later `Hit` loads its own Seq-align id, as in the
            // report's walk (`HitLoads::of_call`), and so do the `Hit`'s HSPs (`load_joined`).
            let fails = run
                .zip(subject)
                .filter(|_| exception.is_some())
                .map(|(run, subject)| run.end(subject.throw_keeps_length()).0)
                .filter(|after| after.ends_report());
            let (read, caught) = match run {
                Some(run) if fails.is_none() => self.load_held_joined(
                    (hit, &keys),
                    (run, call, query),
                    walk,
                    (parsed, &found),
                    (&*loaded, true),
                ),
                _ => (Vec::new(), Vec::new()),
            };
            made_loads.joined.extend(
                self.joined_as_themselves((hit, &keys), &read, parsed)
                    .into_iter()
                    .map(|joined| (place, joined)),
            );
            // A found first's copies are found as it is.
            let found_here = |key: usize| match hit_found {
                true => !read.contains(&key) && !caught.contains(&key),
                false => found(key),
            };
            self.note_made_read(at, keys.iter().copied().filter(|&key| !found_here(key)));
            for key in keys {
                if exception.is_some() {
                    if read.contains(&key) {
                        loaded.insert(key);
                    } else if hit != HeldKey::Key(key) {
                        passed.insert(key);
                    }
                } else if caught.contains(&key) {
                    // A joined subject whose lookup throws at its HSPs reads nothing.
                    passed.insert(key);
                } else if found_here(key) {
                    self.made_found.entry(key).or_insert(true);
                } else {
                    loaded.insert(key);
                }
            }
            let Some(after) = fails else {
                continue;
            };
            thrown = Some(place);
            thrown_exception = exception;
            if after == AfterThrow::EndsRun {
                ended.set(true);
                self.reached.get_or_insert(at);
                self.ended_at_arrival = prefetched;
            }
        }
        self.made_loads.push(made_loads);
        self.made.push(HeldMade {
            at,
            hits,
            answers,
            thrown,
            exception: thrown_exception,
            made_first: !prefetched,
        });
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-410
    /// Hands the held report's `Hit`s `pending` on to a later call (`held_out`), which makes the
    /// report at its arrival or epilog. Until then the call makes the report's bytes as the `Hit`s'
    /// loads would give them where it is made, without loading anything in its own walk: in a copy
    /// of the walk as the later call starts ([`ScopeWalk::made_later`]: a scope of its own where
    /// NCBI drops the call's batch first, `CallReads::dropped`), each `Hit` loads its subject in the
    /// report's order after the report's query `query` (a `Hit` handed on to this call too,
    /// `HeldKey::Carried`, whose blob registers its ids for the later ones), as
    /// `HitLoads::make_held` loads them: another
    /// sequence (`HitLoad::Shown`, refused; its holder is the written one, after the loads
    /// `loaded`), or the exception of a load that throws (no holder written), after which the
    /// report's later `Hit`s load nothing where the throw fails the report
    /// ([`AfterThrow::ends_report`]) and each loads its own Seq-align id where the `Hit`'s `catch`
    /// writes it (the Bioseq's build alone throws); a `Hit` whose Seq-align id the scope where the
    /// report is made finds as a query loads nothing (`CallReads::later_found`, where the call
    /// knows that scope; as `make_held` there), nor a found one of the call's own
    /// (`CallReads::found`) where the later call makes the report in the batch's scope (not
    /// `CallReads::dropped`), which finds what the batch found (a carried one that it finds is in
    /// `later_found`). Its joined subjects that are Bioseqs of their own load by their own ids
    /// there, each unless that scope finds it (`HitLoads::load_held_joined`). The arrival's walk
    /// refuses a `Hit` for which it gives another sequence than written and fails the report at the
    /// first throw that fails it there.
    ///
    /// Returns the call's subjects (with their copies) whose `Hit` that making loads as itself or
    /// as another sequence after NCBI drops the call's batch (`CallReads::making_reads`): read by
    /// the call, as the epilog's loads (`make_held`) are, though the scope of the batch found them
    /// as a query (`HitLoads::loaded`: NCBI loads the database record there and looks its taxids
    /// up). A making in the batch's scope finds what the batch found, and reads none of them.
    ///
    /// The reports handed on are of the call's last scope (`CallScopes::made`), so that they join
    /// the record of a report made in it, though NCBI makes them in the later call's scope
    /// (`ScopeWalk::made_later`), one of its own where `CallReads::dropped`: where a subject is in
    /// both with other loads, that record mixes them. No run reaches it: the calls of psiblast's
    /// rounds hold one query each, and a block of the block search (`LOSAT_X_BPQBLOCK`), which
    /// hands psiblast's last report on in outfmt 13 to 16, is searched only of a database of which
    /// no sequence has parsed Seq-ids (`blast_engine::x_handed_on_loads`).
    fn hand_held_on<'p>(
        &mut self,
        (pending, query): (&mut Vec<(HeldKey, Vec<usize>)>, HeldQuery),
        (run, call): (Option<RunThrow>, &CallReads),
        walk: &ScopeWalk,
        parsed: &impl Fn(usize) -> Option<&'p ParsedSubject>,
        (loaded, passed): (
            &rustc_hash::FxHashSet<usize>,
            &mut rustc_hash::FxHashSet<usize>,
        ),
    ) -> rustc_hash::FxHashSet<usize> {
        // The reports held since the last making (to the call's end) are of the scope in which
        // the loads here are noted (`CallScopes::made`): the call's last.
        let end = self.scoped.end as usize;
        self.scoped.made(end);
        let mut made = run.map(|run| (run, walk.made_later(call.dropped)));
        if let Some((_, made)) = &mut made {
            // The making itself tells where the places give another sequence for the query.
            made.load_query(&query);
        }
        let mut reads = rustc_hash::FxHashSet::default();
        let mut thrown = false;
        // A load of a subject here vetoes its `true` (`made_found`, as the walk's end does for
        // `loaded`); where the walk found no subject and this report finds none
        // (`CallReads::later_found`), no `true` is there to veto, so nothing is noted.
        let vetoes = !call.later_found.is_empty() || !self.made_found.is_empty();
        // The subjects that the scope of the call's batch finds as a query (`CallReads::found`),
        // where the later call makes the report in that scope (not `CallReads::dropped`).
        let batch_found: rustc_hash::FxHashSet<usize> = if call.dropped {
            Default::default()
        } else {
            call.found.iter().map(|&(_, key)| key).collect()
        };
        let found = |key: usize| call.later_found(HeldKey::Key(key)) || batch_found.contains(&key);
        for (hit, keys) in pending.iter() {
            if thrown {
                passed.extend(keys.iter().copied());
                continue;
            }
            let subject = match *hit {
                HeldKey::Key(key) => parsed(key),
                HeldKey::Carried(carried) => call.held_in[carried].subject.as_deref(),
            };
            let (Some((run, made)), Some(subject)) = (made.as_mut(), subject) else {
                continue;
            };
            // The scope where the report is made finds a query for the id
            // (`CallReads::later_found`; a carried `Hit` in the batch's kept scope too): nothing
            // of it is loaded there, nothing thrown, and the report writes that query's record
            // (`held_report::MadeRecord`), whatever the call writes now. A making in the batch's
            // scope finds what the batch found (`CallReads::making_reads`); its reports show the
            // found query by the find that their rows read (`SubjectNameCache::held`). Each
            // joined subject is asked by its own id, as `make_held` does.
            let hit_found = match *hit {
                HeldKey::Key(key) => found(key),
                HeldKey::Carried(_) => call.later_found(*hit),
            };
            let load = match hit_found {
                true => HitLoad::Unread,
                false => made.load(subject),
            };
            let exception = match load {
                HitLoad::Throws => subject.lookup_throws(),
                _ => None,
            };
            // A `Hit` that the `catch` writes (the Bioseq's build alone throws) leaves the later
            // `Hit`s to load their own ids, as `make_held` does.
            thrown = exception.is_some() && run.end(subject.throw_keeps_length()).0.ends_report();
            match (*hit, load) {
                (HeldKey::Carried(_), _) | (HeldKey::Key(_), HitLoad::Unread) => {}
                (HeldKey::Key(key), HitLoad::Shown(shown)) => {
                    self.show(key, shown);
                    self.note_shown(key, shown, loaded);
                }
                // A load that throws writes no holder, as where the call makes the report
                // (`make_held`). These loads are of the later call's walk (`made`), after every
                // scope of the call: `CallScopes::own` leaves them out (`note_unwritten`), and
                // the walk's `loaded` takes those that the making reads only after this walk
                // (the returned set).
                (HeldKey::Key(key), _) => self.note_unwritten(key, load, subject),
            }
            // The `Hit`'s HSPs load its joined subjects unless its throw failed the report; their
            // blobs register their ids for the later `Hit`s.
            let (joined, caught) = if thrown {
                (Vec::new(), Vec::new())
            } else {
                self.load_held_joined(
                    (*hit, keys),
                    (*run, call, &query),
                    made,
                    (parsed, &found),
                    (loaded, false),
                )
            };
            for &key in keys {
                let first = *hit == HeldKey::Key(key);
                let read = joined.contains(&key);
                let caught = caught.contains(&key);
                // A found first's copies are found as it is.
                if (hit_found && !read && !caught) || (!hit_found && found(key)) {
                    if call.later_found(*hit) || call.later_found(HeldKey::Key(key)) {
                        self.made_found.entry(key).or_insert(true);
                    }
                    continue;
                }
                if vetoes {
                    self.made_found.insert(key, false);
                }
                // Where the `Hit`'s load does not throw, its first and that one's copies are read
                // too.
                let read = read || (exception.is_none() && !caught);
                if call.dropped {
                    self.note_made_read(end, std::iter::once(key));
                    if read {
                        reads.insert(key);
                    }
                }
                // A joined subject whose lookup throws at its HSPs reads nothing.
                if !read && !first {
                    passed.insert(key);
                }
            }
            if let (HeldKey::Key(key), Some(exception)) = (*hit, exception) {
                self.throws.insert(key, exception);
            }
        }
        (self.held_out, self.held_out_joined) = pending
            .drain(..)
            .map(|(hit, keys)| {
                let joined = match hit {
                    HeldKey::Key(first) => own_bioseqs((first, &keys), parsed),
                    HeldKey::Carried(_) => Vec::new(),
                };
                (hit, joined)
            })
            .unzip();
        self.held_out_query = query;
        reads
    }

    /// The joined subjects of the held report's `Hit` `hit` (its subjects `keys`) that its HSPs
    /// loaded as themselves ([`MadeLoads::joined`]): of `read`, the keys that
    /// [`HitLoads::load_held_joined`] read, or for a carried `Hit` by its answers.
    fn joined_as_themselves<'p>(
        &self,
        (hit, keys): (HeldKey, &[usize]),
        read: &[usize],
        parsed: &impl Fn(usize) -> Option<&'p ParsedSubject>,
    ) -> Vec<usize> {
        match hit {
            HeldKey::Key(_) if read.is_empty() => Vec::new(),
            HeldKey::Key(first) => own_bioseqs((first, keys), parsed)
                .into_iter()
                .filter(|key| read.contains(key) && !self.shown.contains_key(key))
                .collect(),
            HeldKey::Carried(place) => self.carried_joined[place]
                .iter()
                .enumerate()
                .filter(|(_, answer)| matches!(answer, HitLoad::Loaded | HitLoad::Placed))
                .map(|(index, _)| index)
                .collect(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153, 270-285
    /// Loads in `walk`, after the load of the `Hit` at `place` among those that the calls before
    /// handed on (`CallReads::held_in`), its joined subjects ([`HeldHit::joined`]), as
    /// [`HitLoads::load_joined`] loads a call's own `Hit`'s, and keeps their answers
    /// ([`HitLoads::carried_joined`], which `BlastpDatabase::check_held_in` checks): a lookup that
    /// throws there is caught at the HSPs, or refused where the run's formats end apart after it
    /// (`RunThrow::refuses_joined`). One that the scope there finds as a query
    /// ([`CallReads::joined_found`]) loads nothing (`HitLoad::Unread`).
    fn load_carried_joined(
        &mut self,
        (place, call): (usize, &CallReads),
        walk: &mut ScopeWalk,
        run: RunThrow,
    ) {
        self.carried_joined[place] = call.held_in[place]
            .joined
            .iter()
            .enumerate()
            .map(|(index, joined)| {
                if call.joined_found.contains(&(place, index)) {
                    return HitLoad::Unread;
                }
                let Some(subject) = joined.subject.as_deref() else {
                    return HitLoad::Loaded;
                };
                match walk.load(subject) {
                    HitLoad::Throws
                        if subject.lookup_throws().is_some() && run.refuses_joined(subject) =>
                    {
                        HitLoad::Refused(ThrowRefusal::Mixed)
                    }
                    answer => answer,
                }
            })
            .collect();
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153, 270-285
    /// Loads the joined subjects of the held report's `Hit` `hit` (its subjects `keys`; none for a
    /// carried one, whose joined subjects are [`HeldHit::joined`]) in `walk`, where the report is
    /// made, but those that the scope there finds as a query (`found` of a key,
    /// [`CallReads::joined_found`]): NCBI's HSPs look each up by its own Seq-align id, also where
    /// the scope finds the `Hit`'s first as a query, after the report's query `query`: where the
    /// scope has no Bioseq for that one, no HSP asks for its subject, and none is loaded. Returns
    /// as [`HitLoads::load_joined`] (empty for a carried `Hit`).
    fn load_held_joined<'p>(
        &mut self,
        (hit, keys): (HeldKey, &[usize]),
        (run, call, query): (RunThrow, &CallReads, &HeldQuery),
        walk: &mut ScopeWalk,
        (parsed, found): (
            &impl Fn(usize) -> Option<&'p ParsedSubject>,
            &impl Fn(usize) -> bool,
        ),
        (loaded, own): (&rustc_hash::FxHashSet<usize>, bool),
    ) -> (Vec<usize>, Vec<usize>) {
        if !query.has_bioseq() {
            return match hit {
                HeldKey::Key(first) => {
                    let copy = |key: usize| match (parsed(first), parsed(key)) {
                        (Some(first), Some(subject)) => one_bioseq(first, subject),
                        _ => true,
                    };
                    let unread = keys.iter().copied();
                    let unread = unread.filter(|&key| key != first && !copy(key) && !found(key));
                    (Vec::new(), unread.collect())
                }
                HeldKey::Carried(place) => {
                    self.carried_joined[place] =
                        vec![HitLoad::Unread; call.held_in[place].joined.len()];
                    (Vec::new(), Vec::new())
                }
            };
        }
        match hit {
            HeldKey::Key(first) => self.load_joined(
                (first, keys),
                |joined: &ParsedSubject| walk.load(joined),
                (parsed, |key: usize| !found(key)),
                (loaded, own),
                run,
            ),
            HeldKey::Carried(place) => {
                self.load_carried_joined((place, call), walk, run);
                (Vec::new(), Vec::new())
            }
        }
    }

    /// The reads after report `report` (`CallReads::after`, psiblast's PSSM), in the walk `walk`
    /// after its loads, unless the run ended (`ended`): each a load by the subject's Seq-align id
    /// ([`ScopeWalk::read`]), where its batch's prefetch ran found in the scope's cache.
    fn load_after<'p>(
        &mut self,
        report: usize,
        call: &CallReads,
        (ended, walk): (&std::cell::Cell<bool>, &mut ScopeWalk),
        parsed: &impl Fn(usize) -> Option<&'p ParsedSubject>,
    ) {
        if ended.get() {
            return;
        }
        for &key in call.after(report) {
            // A domain sequence's (`CallReads::domain`): `-db`'s loader is not asked.
            if call.domain.contains_key(&key) {
                continue;
            }
            if let Some(subject) = parsed(key) {
                if let HitLoad::Shown(shown) = walk.read(subject) {
                    self.after_shown.insert((report, key), shown);
                }
            }
        }
    }

    /// Keeps the loads of report `report` and its reads after it that NCBI's places answered
    /// before the lookup with another sequence than its ([`ScopeWalk::take_held`]), for the
    /// run's record ([`HitLoads::held_loads`]).
    fn keep_held(&mut self, report: usize, walk: &mut ScopeWalk) {
        self.held
            .extend(walk.take_held().into_iter().map(|load| (report, load)));
    }

    /// The subjects of the batch's other calls that the walk's first prefetch loaded
    /// ([`CallReads::batch_pass`]): the run's record takes them with the call's own loads.
    pub fn batch_pass(&self) -> &[PassSubject] {
        &self.batch_pass
    }

    /// The loads of the reports `reports` (and their reads after them, [`CallReads::after`]) that
    /// NCBI's places answered before the lookup with another sequence than its ([`HeldLoad`]), in
    /// the walk's order: the run's record takes them instead of the subjects' own
    /// ([`ScopeRecord::note_with`]).
    pub fn held_loads(&self, reports: std::ops::Range<usize>) -> Vec<&HeldLoad> {
        self.held
            .iter()
            .filter(|(report, _)| reports.contains(report))
            .map(|(_, load)| load)
            .collect()
    }

    /// The loads of a run whose formats refuse a lookup that throws (`FormatThrow::Refused`):
    /// every subject of `reports` is loaded, by the batches' prefetch ([`ScopeWalk::bulk`], whose
    /// pass does not depend on the formats: in the walk's order) or by its reports; LOSAT does not
    /// know the order of the loads of each format's run that reads one by one, so where another
    /// sequence loaded before (the record's, `walk`) or in these reports holds an id that NCBI's
    /// places take for such a subject's Seq-align id (on any line by its exact handle, on its
    /// loaded line by an id the scope takes for it or matches weakly), the subject is shown
    /// (`ShownBy::Order`). Such a run makes no held report: the programs whose runs make one
    /// (BLASTP's, `CallReads::held`) answer each format as its run alone, and no format of theirs
    /// refuses a throw (`FormatThrow::of_outfmt`'s refusal is of outfmt 17, which those programs
    /// refuse before).
    ///
    /// The formats of a call whose runs alone end or read apart ([`ThrowRefusal::of_several`]) load
    /// in orders of their own, some in the batches' prefetch and some one by one: there every
    /// subject of `reports` is taken as read one by one; where some also read in a scope that still
    /// finds an earlier batch's query and some not ([`HitLoads::scopes_apart`]), those that a query
    /// hides ([`CallReads::found`]) among them.
    #[inline(never)]
    fn unordered<'p>(
        &mut self,
        walk: &mut ScopeWalk,
        (reports, call): (&[(ReportRead, ReportKeys)], &CallReads),
        parsed: &impl Fn(usize) -> Option<&'p ParsedSubject>,
    ) {
        let mut subjects: Vec<(usize, &ParsedSubject)> = Vec::new();
        let mut seen = std::collections::HashSet::new();
        // The end of the batch whose prefetch ran last (`batch_end`).
        let mut prefetched_end = None;
        let mixed = self.refused.is_some_and(ThrowRefusal::of_several);
        let apart = self.scopes_apart();
        // Every other subject is loaded: those that the scope finds as a query in each report
        // that shows them, which no read of a report reads, are not (`HitLoads::loaded`).
        if !call.found.is_empty() {
            self.found_only = found_only_unordered(reports, call);
        }
        for (report, (read, keys)) in reports.iter().enumerate() {
            walk.enter(read.batch);
            if read.one_by_one || mixed {
                // The reads after a report (`CallReads::after`) load one by one too.
                for key in keys
                    .keys()
                    .chain(call.prefetched(report).iter().copied().filter(|_| mixed))
                    .filter(|&key| apart || !call.found(report, key))
                    .chain(call.after(report).iter().copied())
                {
                    if seen.insert(key) {
                        subjects.extend(parsed(key).map(|subject| (key, subject)));
                    }
                }
            } else if prefetched_end.is_none_or(|end| report >= end) {
                let end = batch_end(reports, report);
                prefetched_end = Some(end);
                let (shown_keys, further) = batch_prefetch_set(reports, report..end, call);
                let batch: Vec<(usize, &ParsedSubject)> = shown_keys
                    .iter()
                    .chain(&further)
                    .filter_map(|&key| parsed(key).map(|subject| (key, subject)))
                    .collect();
                for (key, answer) in walk.bulk(batch) {
                    self.note_prefetched(read.batch, key, answer);
                    if let HitLoad::Shown(shown) = answer {
                        self.shown.insert(key, shown);
                    }
                }
            }
        }
        let mut places = ScopePlaces::default();
        let mut registry: rustc_hash::FxHashMap<HandleKey, Vec<DbSequence>> = Default::default();
        for (_, subject) in &subjects {
            if let Some(sequence) = subject.sequence {
                places.add_ids(
                    sequence,
                    subject.target as usize,
                    &subject.set.deflines[subject.target as usize].ids,
                );
                for handle in subject.line_handles() {
                    registry.entry(handle).or_default().push(sequence);
                }
            }
        }
        for (key, subject) in subjects {
            let keys = subject.id_keys();
            let mut others = places
                .holders(&keys, true)
                .into_iter()
                .chain(places.holders(&keys, false))
                .map(|(at, _)| places.sequence(at))
                .chain(
                    keys.handle
                        .and_then(|handle| registry.get(&handle))
                        .into_iter()
                        .flatten()
                        .copied(),
                )
                .filter(|&other| !subject.mine(other));
            let mut shown = others
                .next()
                .map(|holder| ShownInstead::unlined(Some(holder), ShownBy::Order));
            // A description line's second lookup by the display id (`ScopeWalk::display`).
            if shown.is_none() {
                shown = subject.display_keys().and_then(|keys| {
                    places
                        .holders(&keys, true)
                        .into_iter()
                        .map(|(at, _)| places.sequence(at))
                        .find(|&other| !subject.mine(other))
                        .map(|holder| ShownInstead::unlined(Some(holder), ShownBy::Display))
                });
            }
            if shown.is_none() {
                if let HitLoad::Shown(before) = walk.load(subject) {
                    shown = Some(before);
                }
            }
            if let Some(shown) = shown {
                self.shown.insert(key, shown);
            }
        }
        // A read after a report is shown where its subject is (in the reports or by the
        // prefetch of the report's batch, `HitLoads::prefetched`).
        for (report, (read, _)) in reports.iter().enumerate() {
            for &key in call.after(report) {
                let shown =
                    self.shown
                        .get(&key)
                        .copied()
                        .or(match self.prefetched((read.batch, key)) {
                            Some(HitLoad::Shown(shown)) => Some(shown),
                            _ => None,
                        });
                if let Some(shown) = shown {
                    self.after_shown.insert((report, key), shown);
                }
            }
        }
        if let Some((batch, keys)) = &call.stop {
            walk.enter(*batch);
            let answers = walk.bulk(keys.iter().filter_map(|&key| Some((key, parsed(key)?))));
            for (key, answer) in answers {
                self.note_prefetched(*batch, key, answer);
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:686-700
    // The description lines load the subjects that they show, in their order: those of
    // `x_pairwise_par::described_subjects` (psiblast's later rounds, `two_part_lines`).
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1014-1040
    // (`PruneSeqalign` keeps the alignments of the first `m_NumAlignments` hits, cited at
    // `report::x_pairwise_par::QueryGroup::aligned`)
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1588-1611 (cited at
    // `AfterThrow::description_end`: with `-html` the run ends at the description line, before the
    // later lines, the alignments and the later batches with their prefetch)
    /// The loads of one pairwise report (outfmt 0 to 4, `AfterThrow::is_pairwise`, whose run does
    /// `run` after a throw) in a batch whose prefetch is off, whose reads are `reads` (its
    /// writer's own answers, `x_pairwise_par::QueryGroup::read_order`): unless the run ended
    /// before (`ended`), its description lines load the subjects of the hits that they show, up to
    /// the one whose load ends the run with `-html` (`AfterThrow::description_end`, the writer's
    /// answer too; then nothing after it loads), then its alignments those of its first
    /// `reads.aligned` hits up to the one whose load ends the run (`AfterThrow::alignment_end`),
    /// each in that order in the walk `walk` ([`ScopeWalk::load`]); `ended` records either end. A
    /// description line loads one subject of its hit alone, the first (in psiblast's table of two
    /// parts that of its part's first HSP); the alignments load each subject of the hit
    /// (`PairwiseReads::loads`), copies of one record too: each Seq-align's id is looked
    /// up by itself, so that a Bioseq that the scope holds for it is shown for every one of them.
    /// Each has an answer and a row of its own. A subject whose load throws (`lookup_throws`) loads
    /// nothing there and is loaded again at its next read; one for which a load gives another
    /// sequence is shown (`HitLoad::Shown`: an alignment of it ends nothing). A subject that a read
    /// gives is `loaded` (its holder noted, or none where it loads itself: `note_shown`,
    /// `note_own`). One that neither the lines nor the alignments load is passed, but for the other
    /// subjects of a hit that has one description line and no alignment: NCBI never reads them, and
    /// the line is the record of its own subject, which each of them takes (`counted`, not
    /// `loaded`), so that the writer joins them to the line (`rank_search_joins`). A
    /// subject with parsed Seq-ids that the scope of the report's batch finds as a query (`found`,
    /// [`CallReads::found`]) is read from that query's Bioseq: it loads nothing, throws nothing,
    /// looks no title up and notes no row, and is one of the `found_keys`, as in the walk's other
    /// reports (line DBID dlz-thr-f0: the hit of a subject whose lookup throws on its id had thrown
    /// where NCBI writes the query's record). So is a subject that the domain database serves
    /// ([`CallReads::domain`]), whose row is noted: the subjects that one sequence of it answers
    /// are one Bioseq ([`AnchoredRow::Domain`]). Where the line's subject of a hit without an
    /// alignment is one of these two, or its load throws, the hit's other subjects take no record
    /// of the line: they are passed.
    fn pairwise_report<'p>(
        &mut self,
        run: RunThrow,
        reads: &PairwiseReads,
        (parsed, found, holder_record): (
            &impl Fn(usize) -> Option<&'p ParsedSubject>,
            &impl Fn(usize) -> bool,
            (
                &impl Fn(DbSequence) -> Option<&'p ParsedSubject>,
                HolderLines<'_>,
            ),
        ),
        (ended, walk): (&std::cell::Cell<bool>, &mut ScopeWalk),
        (loaded, passed, counted, found_keys): (
            &mut rustc_hash::FxHashSet<usize>,
            &mut rustc_hash::FxHashSet<usize>,
            &mut rustc_hash::FxHashSet<usize>,
            &mut rustc_hash::FxHashSet<usize>,
        ),
    ) {
        /// What the report's reads of a subject gave so far: its own record, with the load's answer
        /// (`HitLoad::Loaded`, or `HitLoad::Placed` from a place before the lookup), a throw,
        /// another sequence, or the Bioseq that the batch's scope finds for its id before `-db`'s
        /// loader is asked: a query's, or the domain database's (`CallReads::domain`).
        #[derive(Clone, Copy)]
        enum Read {
            Loads(HitLoad),
            Throws,
            Shown(ShownInstead),
            Found,
            Domain(u32, u32),
        }
        // The subject of each load: `subjects[hit]` is the first of the hit `hit`; those after
        // `reads.hits.len()` are the others; the loads of the description lines and those of the
        // alignments (`PairwiseReads::loads`).
        let (subjects, described, order) = reads.loads();
        let subject_of = |load: usize| subjects[load].and_then(parsed);
        let state = std::cell::RefCell::new(vec![None::<Read>; subjects.len()]);
        // The loads whose read threw before a later one gave a sequence: the description line
        // wrote the line of NCBI's `catch`, the alignment the other sequence's record
        // (`Described::Thrown`). Few throw or show another sequence: sets, not a slot per load.
        let threw = std::cell::RefCell::new(std::collections::HashSet::new());
        let walk = std::cell::RefCell::new(walk);
        // The Bioseq of each load: its sequence and line (`ScopeWalk::load_place`), kept
        // only where the report notes its rows (`EndsAtAlignment`, `note_rows` below).
        let rows = matches!(run.after, AfterThrow::EndsAtAlignment { .. });
        let places = std::cell::RefCell::new(vec![None; if rows { subjects.len() } else { 0 }]);
        // A read of the load `at` where the report reaches it, in the report's order: one that
        // threw at a read before is looked up again (a holder may have been loaded since).
        let read = |at: usize| {
            let mut state = state.borrow_mut();
            if let Some(done @ (Read::Loads(_) | Read::Shown(_) | Read::Found | Read::Domain(..))) =
                state[at]
            {
                return done;
            }
            let key = subjects[at];
            let now = match key.and_then(parsed) {
                // The scope finds a query for the subject's id before the data loader is asked.
                Some(_) if key.is_some_and(found) => {
                    match key.and_then(|key| self.domain.get(&key)) {
                        Some(&(ordinal, line)) => Read::Domain(ordinal, line),
                        None => Read::Found,
                    }
                }
                Some(subject) => {
                    let (load, place) = walk.borrow_mut().load_place(subject, true);
                    if let Some(slot) = places.borrow_mut().get_mut(at) {
                        *slot = place;
                    }
                    match load {
                        HitLoad::Shown(shown) => Read::Shown(shown),
                        HitLoad::Throws if subject.lookup_throws().is_some() => Read::Throws,
                        _ => Read::Loads(load),
                    }
                }
                None => Read::Loads(HitLoad::Loaded),
            };
            if matches!(now, Read::Throws) {
                threw.borrow_mut().insert(at);
            }
            state[at] = Some(now);
            now
        };
        // A description line's reads: its load, then the second lookup by its display id, once:
        // where the load gave the subject itself `ScopeWalk::display`, where it gave another
        // sequence `ScopeWalk::display_held` (`titles`: the line whose title it writes).
        let displayed = std::cell::RefCell::new(vec![false; subjects.len()]);
        let titles =
            std::cell::RefCell::new(std::collections::HashMap::<usize, Option<u32>>::new());
        let describe = |load: usize| {
            let now = read(load);
            if let (Read::Shown(shown), Some(subject)) = (now, subject_of(load)) {
                if !titles.borrow().contains_key(&load) {
                    let line =
                        described_line(&mut walk.borrow_mut(), subject, shown, holder_record);
                    if let Some(line) = line {
                        titles.borrow_mut().insert(load, line);
                    }
                }
                return now;
            }
            if !matches!(now, Read::Loads(_))
                || std::mem::replace(&mut displayed.borrow_mut()[load], true)
            {
                return now;
            }
            match subject_of(load).and_then(|subject| walk.borrow_mut().display(subject)) {
                Some(shown) => {
                    state.borrow_mut()[load] = Some(Read::Shown(shown));
                    Read::Shown(shown)
                }
                None => now,
            }
        };
        // The loads whose alignments the report writes (outfmt 1 to 4: their rows, `note_rows`).
        let mut aligned: &[usize] = &[];
        if !ended.get() {
            // With `-html` the description lines end the run at the first whose load throws
            // (`AfterThrow::description_end`, the writer's answer): nothing after it loads.
            let description_end = run
                .after
                .description_end(described.iter().copied(), |load| {
                    matches!(describe(load), Read::Throws)
                });
            // The hits of the lines written before an end (`HitLoads::joining_hits`): psiblast's
            // two-part table does not show its lines in the order of the hits, hence the last hit.
            let lines = |written: &[(usize, usize)]| {
                (written.iter().map(|&(hit, _)| hit).max()).map_or(0, |last| last + 1)
            };
            if let Some(end) = description_end {
                ended.set(true);
                self.ended_lines = Some(lines(&reads.described[..end]));
            } else {
                // The description lines that the end above did not read (all, without `-html`; where `-html`
                // read them all, no line threw, and the loop reads them again, which changes nothing:
                // `read` keeps `Loads` and `Shown`).
                for &load in &described {
                    describe(load);
                }
                let end = run.after.alignment_end(
                    order.iter().copied(),
                    |load| matches!(read(load), Read::Throws),
                    |load| subject_of(load).is_some_and(ParsedSubject::alignment_id_is_local),
                );
                // The alignments that the report reaches, each read once more where the end above
                // did not read it (`SkipsAlignment` reads the first alone there).
                aligned = &order[..end.unwrap_or(order.len())];
                for &load in &order[..end.map_or(order.len(), |end| end + 1)] {
                    read(load);
                }
                ended.set(end.is_some());
                self.ended_lines = end.map(|_| lines(&reads.described));
            }
        }
        if rows {
            let state = state.borrow();
            let places = places.borrow();
            self.note_rows(
                aligned.iter().filter_map(|&load| {
                    let key = subjects[load]?;
                    let subject = parsed(key)?;
                    let row = match state[load]? {
                        Read::Shown(shown) => AnchoredRow::of_shown(shown, subject)?,
                        // Its handle is empty: no Bioseq of the section, no row (`note_rows`).
                        Read::Loads(_) if subject.empty_handle() => return None,
                        Read::Loads(_) => AnchoredRow::Own {
                            sequence: places[load].map(|(sequence, _)| sequence),
                            line: places[load].map_or(NO_LINE, |(_, line)| line),
                            target: subject.target,
                        },
                        Read::Domain(ordinal, line) => AnchoredRow::Domain { ordinal, line },
                        Read::Throws | Read::Found => return None,
                    };
                    Some((key, subject.id_handle(), row))
                }),
                false,
            );
        }
        let state = state.into_inner();
        // The hits with one description line and no alignment: the line's place in its hit and its
        // load. No load reads their other subjects. A hit with two lines in psiblast's table (one in
        // each part, or two in one part around an HSP of the other: `two_part_lines`) gives them no
        // record (`None`): which line such a subject continues is not known here.
        let mut lines_alone: std::collections::HashMap<usize, Option<(usize, usize)>> =
            std::collections::HashMap::new();
        for (&(hit, nth), &load) in reads.described.iter().zip(&described) {
            if hit >= reads.aligned {
                (lines_alone.entry(hit))
                    .and_modify(|line| *line = None)
                    .or_insert(Some((nth, load)));
            }
        }
        let mut next = reads.hits.len();
        for (hit, keys) in reads.hits.iter().enumerate() {
            for (nth, &key) in keys.iter().enumerate() {
                let load = if nth == 0 {
                    hit
                } else {
                    next += 1;
                    next - 1
                };
                let read = state[load];
                let now = read.or_else(|| {
                    // No load reads it. The line is the record that the load of its own subject
                    // gave, by which the writer joins every other one to it
                    // (`rank_search_joins`), copies too.
                    let (line_nth, line_load) = (*lines_alone.get(&hit)?)?;
                    match state[line_load]? {
                        Read::Shown(shown) => Some(Read::Shown(shown)),
                        Read::Loads(_) => {
                            let described = parsed(keys[line_nth])?;
                            let own = described.database_sequence()?;
                            let line = described.target;
                            Some(Read::Shown(ShownInstead::new(
                                Some(own),
                                ShownBy::Holder,
                                line,
                            )))
                        }
                        Read::Throws | Read::Found | Read::Domain(..) => None,
                    }
                    .filter(|given| {
                        // The line's record is this subject's own: nothing to write in its place.
                        let own = parsed(key).and_then(ParsedSubject::database_sequence);
                        !matches!(given, Read::Shown(shown) if shown.holder() == own)
                    })
                });
                match now {
                    Some(Read::Throws) => {
                        match parsed(key).and_then(ParsedSubject::lookup_throws) {
                            Some(exception) => {
                                self.throws.insert(key, exception);
                            }
                            None => {
                                passed.insert(key);
                            }
                        }
                        continue;
                    }
                    Some(Read::Found | Read::Domain(..)) => {
                        found_keys.insert(key);
                        continue;
                    }
                    None => {
                        passed.insert(key);
                        continue;
                    }
                    Some(Read::Shown(shown)) => {
                        self.show(key, shown);
                        self.note_shown(key, shown, loaded);
                        if let Some(&line) = titles.borrow().get(&load) {
                            self.note_described(key, line.map(Described::Line));
                        }
                        if threw.borrow().contains(&load) {
                            self.note_described(key, Some(Described::Thrown));
                        }
                    }
                    Some(Read::Loads(answer)) => {
                        if let Some(subject) = parsed(key) {
                            self.note_own(key, answer, subject);
                        }
                    }
                }
                if read.is_some() {
                    loaded.insert(key);
                } else {
                    counted.insert(key);
                }
            }
        }
    }

    /// These loads with each subject's key renamed by `key` (an ordinal id to its rank; a key
    /// that `key` does not name is dropped, which reads as loaded).
    pub fn renamed(self, key: impl Fn(usize) -> Option<usize>) -> Self {
        debug_assert!(self.made.is_empty() && self.held_out.is_empty());
        HitLoads {
            throws: self
                .throws
                .into_iter()
                .filter_map(|(old, exception)| Some((key(old)?, exception)))
                .collect(),
            stops_report: self.stops_report.into_iter().filter_map(&key).collect(),
            shown: self
                .shown
                .into_iter()
                .filter_map(|(old, shown)| Some((key(old)?, shown)))
                .collect(),
            placed: self
                .placed
                .into_iter()
                .filter_map(|(old, placed)| Some((key(old)?, placed)))
                .collect(),
            unread: self.unread.into_iter().filter_map(&key).collect(),
            made_found: self
                .made_found
                .into_iter()
                .filter_map(|(old, every)| Some((key(old)?, every)))
                .collect(),
            prefetched_only: self.prefetched_only.into_iter().filter_map(&key).collect(),
            refused: self.refused,
            mixed: self.mixed.into_iter().filter_map(&key).collect(),
            reached: self.reached,
            ended_lines: self.ended_lines,
            ended_at_arrival: self.ended_at_arrival,
            prefetched: self.prefetched.renamed(&key),
            read_alone: self.read_alone.into_iter().filter_map(&key).collect(),
            loader_holds: self.loader_holds.into_iter().filter_map(&key).collect(),
            after_shown: self
                .after_shown
                .into_iter()
                .filter_map(|((report, old), shown)| Some(((report, key(old)?), shown)))
                .collect(),
            // By report and Seq-align id: no key to rename.
            held: self.held,
            // By ordinal id: no key to rename.
            batch_pass: self.batch_pass,
            written: self
                .written
                .into_iter()
                .filter_map(|(old, holder)| Some((key(old)?, holder)))
                .collect(),
            described: self
                .described
                .into_iter()
                .filter_map(|(old, line)| Some((key(old)?, line)))
                .collect(),
            rows: self
                .rows
                .into_iter()
                .filter_map(|(old, row)| Some((key(old)?, row.and_then(&key))))
                .collect(),
            // By report: no key to rename.
            reads: self.reads,
            writes_shown: self.writes_shown,
            keeps_scope: self.keeps_scope,
            // Only psiblast holds a database search's reports, and its walk is by rank: the
            // renamed walks (BLASTN's, TBLASTX's) make none.
            made: self.made,
            made_loads: self.made_loads,
            held_out_query: self.held_out_query,
            carried: self.carried,
            carried_joined: self.carried_joined,
            held_out: self.held_out,
            held_out_joined: self.held_out_joined,
            found: self.found.renamed(&key),
            found_only: self.found_only.into_iter().filter_map(&key).collect(),
            made_reads: (self.made_reads.into_iter())
                .filter_map(|(old, at)| Some((key(old)?, at)))
                .collect(),
            domain: self
                .domain
                .into_iter()
                .filter_map(|(old, served)| Some((key(old)?, served)))
                .collect(),
            section_throws: self
                .section_throws
                .into_iter()
                .filter_map(|(old, exception)| Some((key(old)?, exception)))
                .collect(),
            // The scopes are the reports': only the subjects' keys are renamed.
            scoped: self.scoped.renamed(&key),
        }
    }

    /// What the reports do at the `Hit` of the subject `key`.
    pub fn load(&self, key: usize) -> HitLoad {
        match self.shown.get(&key) {
            Some(&shown) => HitLoad::Shown(shown),
            None => self.own_load(key),
        }
    }

    /// [`ScopeLoads::load_seen`] in the call's record ([`HitLoads::merged`]).
    pub fn load_seen(&self, key: usize, every: bool) -> (HitLoad, bool) {
        self.merged().load_seen(key, every)
    }

    /// Notes the subjects `keys` (a held report's `Hit`, with its copies) that the making `at` of
    /// the report loads (`CallReads::making_reads`), where the call finds a subject: the walk keeps
    /// the found ones ([`HitLoads::made_reads`]).
    fn note_made_read(&mut self, at: usize, keys: impl Iterator<Item = usize>) {
        if !self.found.is_empty() {
            for key in keys {
                self.made_reads.entry(key).or_default().push(at);
            }
        }
    }

    /// Whether the making of the held report `report` loads its found subject `key`
    /// ([`HitLoads::made_reads`]).
    fn making_loads(&self, report: usize, key: usize) -> bool {
        self.made_reads.get(&key).is_some_and(|makings| {
            let next = self.made.partition_point(|made| made.at <= report);
            let at = (self.made.get(next)).map_or(self.scoped.end as usize, |made| made.at);
            makings.contains(&at)
        })
    }

    /// What the reports do at the `Hit` of the subject `key` but for another sequence that its
    /// loads give ([`HitLoads::load`]): a throw (also one at the HSPs of a subject that joins an
    /// earlier subject's `Hit`, `HitLoads::load_joined`), then no load (also a subject whose every
    /// held `Hit` the scope where its report is made finds as a query, `HitLoads::made_found`), then
    /// a run's refusal, then its own record from a place before the lookup where every load gave
    /// that (`HitLoad::Placed`, [`HitLoads::placed`]), else the lookup's answer.
    fn own_load(&self, key: usize) -> HitLoad {
        if self.throws.contains_key(&key) {
            HitLoad::Throws
        } else if self.unread.contains(&key) || self.made_found.get(&key) == Some(&true) {
            HitLoad::Unread
        } else if let Some(why) = self.refused {
            HitLoad::Refused(why)
        } else if self.mixed.contains(&key) {
            HitLoad::Refused(ThrowRefusal::Mixed)
        } else if self.placed.get(&key) == Some(&true) {
            HitLoad::Placed
        } else {
            HitLoad::Loaded
        }
    }

    /// What the prefetch of the query batch `batch` (by its number in the run's record,
    /// `ReportRead::batch`) gave for the Seq-align id of the subject `key` (its bulk load,
    /// [`ScopeWalk::bulk`]; for a prefetch that failed, what the places give after it,
    /// [`ScopeWalk::peek`]): `None` for a subject that the batch's prefetch did not read (its
    /// prefetch is off, a subject without parsed Seq-ids, another batch's subject) and for one
    /// for which it gave no other sequence (the subject itself or a throw, which the record does
    /// not keep: every caller acts on `HitLoad::Shown` alone). The answer of that batch's prefetch
    /// checks (`common::database::check_prefetched_parsed`, `common::database::batch_prefetch`); a
    /// subject in the prefetches of several batches has one answer for each (RG-D pf-batch D2).
    pub fn prefetched(&self, (batch, key): (Option<usize>, usize)) -> Option<HitLoad> {
        self.prefetched.get(batch, key)
    }

    /// Each answer of a batch's prefetch for the subject `key` ([`HitLoads::prefetched`]: each
    /// another sequence), with the batch's number (`ReportRead::batch`), by that number: the
    /// walk's order. The checks after the prefetches check each batch's another sequence with the
    /// lookups before that batch's prefetch (`common::database::PrefetchLookups::each_shown`).
    pub fn prefetched_batches(&self, key: usize) -> &[PrefetchAnswer] {
        self.prefetched.of_key(key)
    }

    /// Notes what the prefetch of the query batch `batch` (`ReportRead::batch`) gave for the
    /// subject `key` ([`HitLoads::prefetched`]), the one writer of the record: an answer of the
    /// same batch replaces its earlier one, of another batch is added by its batch's number, and
    /// one that is not another sequence is kept as no answer.
    fn note_prefetched(&mut self, batch: Option<usize>, key: usize, answer: HitLoad) {
        self.prefetched.note(batch, key, answer)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2969
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1390-1437
    /// Whether a report of a batch without the prefetch (`ReportRead::one_by_one`: off, or
    /// failed) reads the subject `key`, asked for a subject with a written holder
    /// ([`HitLoads::written_holder`]: kept for those alone). A light lookup of its Seq-align id (`slen` without
    /// another field of the subject, `report::tabular::TabularSpec::light_length`) finds what the
    /// batch's prefetch put in the scope's cache ([`HitLoads::prefetched`], as the loads), but
    /// in such a batch the lookup's sequence, or what the scope holds of a load of the batch.
    /// Not where such reports read only its length and no load of the batch may have put it in the
    /// scope (`ScopeWalk::light`): the lookup's sequence, the written holder.
    pub fn read_alone(&self, key: usize) -> bool {
        self.read_alone.contains(&key)
    }

    /// The other sequence that a read of the subject `key` after report `report` gives
    /// ([`CallReads::after`]: psiblast's PSSM), where a load gives one, and the subject's own
    /// where a place before the lookup gives it and the lookup gives none of it
    /// ([`ScopeWalk::read`]): whose letters the read takes.
    pub fn read_after(&self, report: usize, key: usize) -> Option<ShownInstead> {
        self.after_shown.get(&(report, key)).copied()
    }

    /// Whether a report (or a batch's prefetch) loads the subject `key`: by a read of its own, or
    /// as the other sequence whose record the writers write ([`HitLoads::writes_shown_records`]:
    /// its taxonomy is that sequence's); not another subject for which a load gives another
    /// sequence (`HitLoad::Shown`), which `ParsedSubject::fetched` refuses with the words of that
    /// sequence (the reads of the taxonomy texts, which BLASTN and TBLASTX make before they ask
    /// `fetched`, would refuse it with the words of its lookup); nor a subject that only a batch's
    /// failed prefetch may have loaded, which no report reaches ([`HitLoads::reached`]): no row,
    /// `Hit` or name of it is written, so none looks it up; nor a subject that the scope of every
    /// report that reaches it finds as a query and that nothing else loads ([`HitLoads::found`];
    /// the held report that a later call makes after NCBI drops the batch loads it,
    /// `HitLoads::hand_held_on`): its rows are the found query's, whose Bioseq has no taxid, so
    /// none looks a taxid up
    /// (NCBI's `x_SetTaxInfo` and `x_SetTaxInfoAll` return at no taxid, tabular.cpp:605-606,
    /// 671-672); one that deltablast's domain database gives ([`CallReads::domain`]) is loaded.
    /// A report's own question is [`HitLoads::loaded_in`]; the question in the scope of a report
    /// is [`HitLoads::loaded_at`].
    pub fn loaded(&self, key: usize) -> bool {
        self.loads_for_rows(key, self.load(key), || self.writes_shown_records(key))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// [`HitLoads::loaded`] in the scope of report `report` ([`HitLoads::load_in`],
    /// [`HitLoads::writes_shown_records_in`]): where the call's reports are of more than one
    /// scope, a subject whose loads gave another sequence in some scopes and itself in others is
    /// loaded as itself in the latter (line DBID hlb), which the call's answer, of every scope's
    /// loads, does not tell. The call's answer where its reports are of one scope.
    pub fn loaded_at(&self, report: usize, key: usize) -> bool {
        self.loads_for_rows(key, self.load_in(report, key), || {
            self.writes_shown_records_in(report, key)
        })
    }

    /// [`HitLoads::loaded`] of the subject `key` whose load is `load` (`writes`: whether the
    /// writers write the record of the other sequence that it gives).
    fn loads_for_rows(&self, key: usize, load: HitLoad, writes: impl FnOnce() -> bool) -> bool {
        let loaded = match load {
            HitLoad::Loaded | HitLoad::Placed | HitLoad::Refused(_) => true,
            HitLoad::Shown(_) => writes(),
            HitLoad::Throws | HitLoad::Unread => false,
        };
        loaded
            && !self.prefetched_only.contains(&key)
            && (!self.found_only.contains(&key) || self.domain.contains_key(&key))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:605-606
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:671-672
    /// Whether the reports `reports` (of those given: one report, or the reports of one batch,
    /// whose scope gives one answer) load the subject `key` for their rows ([`HitLoads::loaded`])
    /// and their batch's scope does not find it as a query ([`HitLoads::found_in`]): a row of a
    /// found subject is the found query's, which looks nothing up, though a report of another
    /// batch loads the subject. A domain sequence's ([`CallReads::domain`]) is loaded.
    pub fn loaded_in(&self, reports: std::ops::Range<usize>, key: usize) -> bool {
        self.loaded(key) && (!self.found_in(reports, key) || self.domain.contains_key(&key))
    }

    /// Whether NCBI's run reaches the report `report` of those given (counted from 0): false for
    /// every report after the one whose load ended the run, and for every report where an earlier
    /// call of the run ended it ([`RunLoads::loads`]). A batch whose first report the run does not
    /// reach is not prefetched either (NCBI's application ends before it, `CATCH_ALL`).
    pub fn reaches(&self, report: usize) -> bool {
        self.reached.is_none_or(|reached| report < reached)
    }

    /// Whether the call holds its reports ([`CallReads::held`]): the walk joins their `Hit`s by
    /// the subjects' own records (`held_hits`).
    pub fn holds_reports(&self) -> bool {
        self.scoped.by_making
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203 (cited at
    // `RunLoads`)
    /// How many of the first hits of the report `report` (counted from 0, in the order that the
    /// report shows them) NCBI's output can show joined with the next, for the check of the empty
    /// handles in joined hits (`common::database::check_joined_hits`): every one
    /// (`usize::MAX`) where the run goes on after the report, none where the run does not reach it
    /// ([`HitLoads::reaches`]). A pairwise report whose load ended the run wrote its description
    /// lines up to there and no alignment ([`AfterThrow::alignment_end`]; with `-html` the lines
    /// before the one that threw, [`AfterThrow::description_end`]), so the hits of those lines;
    /// every one for a report of several results, which may have written the lines and alignments
    /// of those before ([`CallReads::several_results`]), and for the other writers' reports.
    pub(crate) fn joining_hits(&self, report: usize) -> usize {
        match self.reached {
            Some(reached) if report >= reached => 0,
            Some(reached) if report + 1 == reached => self.ended_lines.unwrap_or(usize::MAX),
            _ => usize::MAX,
        }
    }

    /// Whether NCBI's run reaches the prefetch of the batch of report `report` (or of the
    /// stopping batch after the reports, numbered after them), and the reads after the report
    /// before it: as [`HitLoads::reaches`], and also where the run ended at that report's arrival
    /// (a held report's `Hit` that threw, `CallReads::held`), after its batch's prefetch.
    pub fn prefetches(&self, report: usize) -> bool {
        self.reaches(report) || (self.ended_at_arrival && self.reached == Some(report))
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:283-321
    /// Whether NCBI's run passes the report `report` (counted from 0): it reaches the reads after
    /// it ([`HitLoads::prefetches`] of the next report), where psiblast makes the query's PSSM and
    /// writes its file, before the next query's search. A report whose load ended the run, or
    /// whose PSSM's read did, is not passed; a held report made at the next arrival or the epilog
    /// leaves its query passed though it throws there.
    pub fn passes(&self, report: usize) -> bool {
        self.prefetches(report + 1)
    }

    /// Whether a load ended NCBI's run in this call or an earlier one ([`HitLoads::reaches`]): the
    /// run ends with NCBI's exception of that load, after the files of the reports it passed
    /// ([`HitLoads::passes`]).
    pub fn run_ended(&self) -> bool {
        self.reached.is_some()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203 (cited at
    // `RunLoads`)
    /// Whether NCBI's run makes the Seq-aligns of the query batch whose first report is `first`
    /// (numbered after the reports for a batch after them), and so reads the titles they read,
    /// posts them or meets LOSAT's refusal of them: no batch before it ended the run (`ended`, the
    /// first report of the batch whose read failed or whose prefetch stopped, which NCBI makes the
    /// Seq-aligns of before its error), and the run reaches the batch's prefetch
    /// ([`HitLoads::prefetches`]: no report's load ended it before). NCBI's application ends there
    /// and reads no later batch. The one answer of the batches that a call's run reaches (line
    /// RG-XT unit U10, review RV-L2RF1 F1's form, TBLASTN's title posts and held refusals; item
    /// X7-2h-U12, BLASTP's and psiblast's title posts and held title refusal, review RVU12A F1;
    /// `common::database::RankReads`).
    pub fn reaches_batch(&self, first: usize, ended: Option<usize>) -> bool {
        ended.is_none_or(|ended| first <= ended) && self.prefetches(first)
    }

    /// Whether a subject of the reports given may be read by no load ([`HitLoad::Unread`]: one
    /// that only the reports after the run's end, or the `Hit`s after one that threw, show, or one
    /// whose lookup throws and no row of which reads it): where it is false, every load answer is
    /// another, so a caller that asks each subject's answer only for such subjects asks nothing
    /// (`common::database::RunReads`).
    pub fn leaves_unread(&self) -> bool {
        !self.unread.is_empty() || self.made_found.values().any(|&found| found)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp (`SeqidToOid`,
    // cited at `common::database::HeaderReader::resolution`): the lookup of a Seq-align id reads
    // the headers of its candidates (the version check) before it throws on a volume's file.
    /// Whether a report's load reaches the subject `key`, which makes the lookup of its Seq-align id
    /// (`HitLoad::Loaded` or `HitLoad::Throws`, not `HitLoad::Unread`): the lookup that throws has
    /// read the headers of the candidates before it, and posts NCBI's warning of a UTF8String
    /// header among them (`ParsedSubject::scope_utf8_read`, `common::database::load_read_texts`),
    /// though nothing of the subject is loaded (`loaded`: no taxonomy text, no definition line).
    /// A subject for which a load gives another sequence (`HitLoad::Shown`) is reached too:
    /// `ParsedSubject::fetched` refuses it, so no read is written, or the writers write that
    /// sequence's record, whose header LOSAT refuses where its load posts a text
    /// (`common::database::ShownHolders`).
    /// A subject that a batch's failed prefetch may have loaded is loaded (`load`), but reached
    /// only where a report reaches it: one shown only after a `Hit` that threw is read by no
    /// report, and its texts are the prefetch's or none (review 1 of line DBID pf7, H1).
    pub fn reached(&self, key: usize) -> bool {
        self.load(key) != HitLoad::Unread && !self.prefetched_only.contains(&key)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
    // `ParsedSubject::hidden_by_query`)
    /// Whether the scope of the batch of report `report` (of those given) finds the subject `key`
    /// as a query ([`CallReads::found`]): its answer is `HitLoad::Loaded`, but NCBI's data loader
    /// is not asked for it, so its lookup and load write no text (no warning of a UTF8String
    /// header, no taxonomy text of a blob: `common::database::subject_read_texts`), and its rows,
    /// the found query's, look no taxid up ([`HitLoads::loaded_in`]).
    pub fn found(&self, report: usize, key: usize) -> bool {
        self.found.has(report, key)
    }

    /// Whether the reports are of several query batches, of formats that read in different scopes
    /// ([`FormatThrow::over_batches`]).
    pub fn scopes_apart(&self) -> bool {
        self.refused == Some(ThrowRefusal::Scopes)
    }

    /// Whether formats that read in different scopes ([`HitLoads::scopes_apart`]) may write the
    /// subject `subject` (`key`), which the scope of the batch of report `report` finds as a query
    /// in some of them, apart from each other: a format whose scope does not hold that query loads
    /// it, and another sequence may answer that load, or the lookup throws or gives what LOSAT
    /// refuses in that format's run alone ([`ParsedSubject::fetched`]), or its handle is empty
    /// there ([`ParsedSubject::empty_handle`]).
    pub fn found_apart(&self, report: usize, key: usize, subject: &ParsedSubject) -> bool {
        self.scopes_apart()
            && self.found(report, key)
            && (self.shown.contains_key(&key)
                || subject.empty_handle()
                || subject.fetched(true, HitLoad::Loaded).is_err())
    }

    /// Whether the scope of the batch of some report of `reports` finds the subject `key` as a
    /// query ([`HitLoads::found`]): for a batch's reports, NCBI's data loader loaded nothing of
    /// it for the batch (the run's record of the batch's loads leaves it out). One search of the
    /// found subjects by key ([`FoundSubjects::has_in`]), whatever the range's length.
    pub fn found_in(&self, reports: std::ops::Range<usize>, key: usize) -> bool {
        self.found.has_in(reports, key)
    }

    /// The exception that the `Hit` of the subject `key` throws (`HitLoad::Throws`) in the reports
    /// that load it: the call's answer, which is each report's ([`HitLoads::thrown_in`]) where the
    /// call's reports are of one batch's scope (the scope finds the subject in every report of it
    /// that shows it, or in none: the walk records no throw for a found subject). The writers read
    /// `thrown_in`, but the default rows of BLASTN, TBLASTX, TBLASTN and BLASTX, BLASTX's rows of
    /// a field list, `blast_xml::HitNames::of`, the organism report (`report::tax_report`) and
    /// BLASTX's description lines of found queries (`report::pairwise`'s
    /// `BlastxSections::labels_of`), which read this. Every table row asks this: a run without a load that throws makes the one
    /// test here, in the caller.
    #[inline]
    pub fn thrown(&self, key: usize) -> Option<&crate::ncbi_exception::NcbiException> {
        if self.throws.is_empty() {
            return None;
        }
        self.exception_of(key)
    }

    /// [`HitLoads::thrown`] in a run where some load throws.
    #[cold]
    fn exception_of(&self, key: usize) -> Option<&crate::ncbi_exception::NcbiException> {
        let exception = self.throws.get(&key)?;
        (!self.shown.contains_key(&key)).then_some(exception)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:522-532,836-877
    /// Notes the subjects `keys` of a deltablast domain section whose `-db` load throws, which
    /// every format of the call catches (`ListedTitles::section_shown`): the load of `-db`'s
    /// sequence throws as a database sequence whose headers hold no Seq-id of it does
    /// (`ParsedSubject::lookup_throws`), so that a table's row of one is NCBI's `catch` of
    /// `GetBioseqHandle`, which sets the Seq-align id alone and keeps the subject id of the row
    /// before (`SetSubjectId` of a Bioseq handle clears it, the `catch`'s of a Seq-id list does
    /// not), where its empty handle would clear it ([`HitLoads::section_thrown`]).
    pub fn note_section_throws(&mut self, keys: &[usize]) {
        self.section_throws.extend(keys.iter().map(|&key| {
            (
                key,
                crate::ncbi_exception::NcbiException::new(
                    crate::seqdb::GET_BIOSEQ_SITE,
                    crate::seqdb::NO_TARGET_IN_HEADERS.as_bytes(),
                ),
            )
        }));
    }

    /// The exception of the domain section's subject `key` whose `-db` load throws
    /// ([`HitLoads::note_section_throws`]), which a table's rows write as NCBI's `catch` of it.
    pub fn section_thrown(&self, key: usize) -> Option<&crate::ncbi_exception::NcbiException> {
        self.section_throws.get(&key)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
    // `ParsedSubject::hidden_by_query`)
    /// [`HitLoads::thrown`] in the report `report` (of those given): `None` where the scope of
    /// its batch finds the subject as a query ([`HitLoads::found`]), whose Bioseq NCBI's scope
    /// gives before its data loader is asked, so that no lookup there throws, though a report of
    /// another batch of the call threw at it (review 1 of line DBID dlz-thr-f0, B1). The one
    /// answer of each report's throw ([`HitLoads::stops_report_in`],
    /// [`HitLoads::describes_thrown_in`], [`ScopeLoads::thrown`]), which is never a throw where
    /// the call's answer is none: that is asked first, and the finds are searched only for a throw
    /// (line DBID dlz-thr-f0 fix 3: a check of a subject that throws in no report, as every check
    /// of a run where none throws, does what the call's answer alone does; the headings and the
    /// ends of the alignments of every program's pairwise reports ask the call's answer before
    /// they read a group's query, `report::pairwise::group_thrown_load`, and the description
    /// tables of BLASTN, TBLASTX and TBLASTN read it first, once a table).
    #[inline]
    pub fn thrown_in(
        &self,
        report: usize,
        key: usize,
    ) -> Option<&crate::ncbi_exception::NcbiException> {
        let thrown = self.thrown(key)?;
        if self.found(report, key) {
            return None;
        }
        Some(thrown)
    }

    /// How the report `report` of the call reads its subjects (its batch's prefetch,
    /// [`ReportRead`]): `None` where no walk made these loads, or its call has no such report.
    pub fn prefetch_of_report(&self, report: usize) -> Option<ReportRead> {
        self.reads.read(report)
    }

    /// Whether the throw at subject `key` ends the query's report or the run
    /// (`AfterThrow::EndsReport` or `EndsRun` in `HitLoads::after`; `false` for
    /// `bioseq_load_throws` in XML2 and JSON, which write the caught `Hit` and go on): the call's
    /// answer, as [`HitLoads::thrown`].
    pub fn stops_report(&self, key: usize) -> bool {
        !self.shown.contains_key(&key) && self.stops_report.contains(&key)
    }

    /// The loads of a run in which the load of subject `key` throws `exception`.
    /// Built with the tests of the search pool's tables, its only caller.
    #[cfg(all(
        test,
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(crate) fn throwing(key: usize, exception: crate::ncbi_exception::NcbiException) -> Self {
        HitLoads {
            throws: [(key, exception)].into(),
            ..HitLoads::default()
        }
    }

    /// [`HitLoads::stops_report`] in the report `report`: never where the scope of its batch finds
    /// the subject as a query ([`HitLoads::thrown_in`]); the finds are searched only for a throw
    /// that ends a report, as `thrown_in` searches them.
    pub fn stops_report_in(&self, report: usize, key: usize) -> bool {
        self.stops_report(key) && !self.found(report, key)
    }

    /// Whether the load of some subject throws (`HitLoad::Throws`).
    pub fn any_throws(&self) -> bool {
        !self.throws.is_empty()
    }

    /// The held reports that NCBI made in the walk (`CallReads::held`), in order.
    pub fn made(&self) -> &[HeldMade] {
        &self.made
    }

    /// What the load of the `Hit` at `place` among those that the calls before handed on
    /// (`CallReads::held_in`) gave: `HitLoad::Loaded` where the call did not make their report.
    pub fn carried(&self, place: usize) -> HitLoad {
        self.carried.get(place).copied().unwrap_or_default()
    }

    /// What the loads of the joined subjects of the `Hit` at `place` among those that the calls
    /// before handed on gave ([`HeldHit::joined`], in its order): empty where the call loaded
    /// none.
    pub fn carried_joined(&self, place: usize) -> &[HitLoad] {
        self.carried_joined.get(place).map_or(&[], Vec::as_slice)
    }

    /// The exception that the `Hit` at `place` among those that the calls before handed on threw
    /// (its made report's, [`HeldMade::exception`]).
    #[cfg(test)]
    pub fn carried_thrown(&self, place: usize) -> Option<&crate::ncbi_exception::NcbiException> {
        self.made.iter().find_map(|made| {
            made.thrown
                .and_then(|thrown| made.hits.get(thrown))
                .filter(|&&hit| hit == HeldKey::Carried(place))
                .and(made.exception.as_ref())
        })
    }

    /// The exception of the `Hit` among those that the calls before handed on whose load threw
    /// where this call made their report ([`HeldMade::failure`] of the report that the walk made
    /// of them): the report fails with it where it is written
    /// (`blast_xml2::Xml2Document::fail_held`).
    pub fn held_failure(&self) -> Option<&crate::ncbi_exception::NcbiException> {
        self.made.iter().find_map(HeldMade::failure)
    }

    /// What the making `made` of [`HitLoads::made`] loads besides its `Hit`s' first subjects.
    pub fn made_loads(&self, made: &HeldMade) -> Option<&MadeLoads> {
        let place = self.made.iter().position(|one| one.at == made.at)?;
        self.made_loads.get(place)
    }

    /// The query of the held report that the call hands on, for [`HeldCarry::query`].
    pub fn held_out_query(&self) -> &HeldQuery {
        &self.held_out_query
    }

    /// The `Hit`s of the report held at the end of the call, which a later call makes
    /// (`CallReads::epilog` false): keys of the call's reports, and places of those that the calls
    /// before handed on.
    pub fn held_out(&self) -> &[HeldKey] {
        &self.held_out
    }

    /// The keys of the joined subjects of the `Hit` at `place` of [`HitLoads::held_out`]
    /// ([`HeldHit::joined`]): none for one that the calls before handed on.
    pub fn held_out_joined(&self, place: usize) -> &[usize] {
        self.held_out_joined.get(place).map_or(&[], Vec::as_slice)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:749-1096 (cited at
    // `report::shown_bioseq`: every record writer reads the Bioseq of the scope's handle)
    /// Whether the record writers write, for the subject `key`, the record of the other sequence
    /// that its loads give (`HitLoad::Shown`): the run's formats write such records
    /// (`writes_shown`), every load of the subject gives
    /// that sequence and its line ([`HitLoads::written_holder`]: none gives the subject itself),
    /// and no report's load throws (`throws`: one report of a batch whose prefetch is off can
    /// fail the lookup where a later one finds the sequence that the first loaded). `false` where
    /// LOSAT refuses the subject for that sequence (`ParsedSubject::shown_reason`).
    pub fn writes_shown_records(&self, key: usize) -> bool {
        self.writes_shown
            && self.shown.contains_key(&key)
            && !self.throws.contains_key(&key)
            && matches!(self.written.get(&key), Some(Some(_)))
    }

    /// EXPERIMENT (LOSAT_X_BPQBLOCK): what the call's loads gave the subject `key` that the one
    /// call of all queries merges with the loads of the calls before in its record
    /// ([`RunShown`]; `blastp::blast_engine::database::BlastpDatabase::shown_after_calls`): the
    /// throw of any scope, the other sequence of the call's last load (a run that keeps one
    /// scope, [`HitLoads::load`]) or of its first scope that gave one (else: where
    /// [`HitLoads::record_scopes`] refuses first), and in a run that keeps one scope the holder
    /// written (`Some(None)` where a load read the subject itself, `note_unwritten`).
    pub fn run_shown(&self, key: usize) -> RunShown {
        let records = &self.scoped;
        let shown = if self.keeps_scope || !records.split {
            self.shown.get(&key).copied()
        } else {
            (0..=records.current).find_map(|scope| {
                records
                    .entries
                    .get(&(scope, key))
                    .and_then(|entry| entry.shown)
            })
        };
        let written = match self.written.get(&key) {
            _ if !self.keeps_scope => None,
            Some(&written) => Some(written),
            None => self.loaded(key).then_some(None),
        };
        RunShown {
            threw: self.throws.contains_key(&key),
            shown,
            written,
        }
    }

    /// Whether the run keeps one scope where its formats write another sequence's record
    /// ([`HitLoads::run_shown`]).
    pub fn keeps_one_scope(&self) -> bool {
        self.keeps_scope
    }

    /// Whether the writers write another sequence's record for some subject
    /// ([`HitLoads::writes_shown_records`]).
    pub fn writes_any_shown(&self) -> bool {
        self.writes_shown
            && self
                .written
                .iter()
                .any(|(key, holder)| holder.is_some() && self.writes_shown_records(*key))
    }

    /// Whether NCBI's loader loaded the blob of the written holder of the subject `key` by the
    /// subject's Seq-align id (`ScopeWalk::loaded_by_loader`), so that it reads that Bioseq with
    /// the id as its target (`common::database::ShownHolders::holder_lines`), not one that the
    /// scope's places held before.
    pub fn loaded_for_id(&self, key: usize) -> bool {
        self.loader_holds.contains(&key)
    }

    /// The other sequence, and its definition line that NCBI's Bioseq of it names, whose record
    /// the writers write for the subject `key` ([`HitLoads::writes_shown_records`]).
    pub fn written_holder(&self, key: usize) -> Option<(DbSequence, usize)> {
        if !self.writes_shown_records(key) {
            return None;
        }
        self.written.get(&key).copied().flatten()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:497-498
    /// What the description line of a pairwise report (outfmt 0 to 4) writes for the subject `key`
    /// whose loads give another sequence ([`Described`]: the title of that sequence's line that its
    /// second lookup, by the display id, gives, `ScopeWalk::display_held`; or the line of NCBI's
    /// `catch` where its load there threw): `None` where no pairwise report describes it as
    /// another sequence, `Some(None)` where LOSAT does not know that Bioseq (or two reports
    /// describe it apart).
    pub fn described_line(&self, key: usize) -> Option<Option<Described>> {
        self.described.get(&key).copied()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1579-1592
    /// Whether the description line of a pairwise report writes the line of NCBI's `catch` for the
    /// subject `key` (`ParsedSubject::thrown_description`): its `Hit` throws
    /// ([`HitLoads::thrown`]), or its load threw at the description line before its alignment's
    /// load gave another sequence ([`Described::Thrown`]; the alignment writes that sequence's
    /// record).
    pub fn describes_thrown(&self, key: usize) -> bool {
        self.thrown(key).is_some() || self.described.get(&key) == Some(&Some(Described::Thrown))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-260
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:441-449
    /// The subject whose row the HSPs of the subject `key` join in the query-anchored sections of
    /// outfmt 1 to 4 (`CAlnMix` tells its sequences apart by Bioseq handle, and NCBI's places give
    /// the Bioseq of a held subject's Seq-align id): `None` where its loads note no row (a Bioseq
    /// of its own, or none loaded: `pairwise::HitRows::bioseq`), `Some(Some(other))` where its
    /// loads give the Bioseq of the subject `other`'s row ([`HitLoads::note_rows`]; one `other` for
    /// every subject of that Bioseq, whose first in a section holds the row there,
    /// `pairwise::HitRows::row`), `Some(None)` where LOSAT does not merge its rows as NCBI does (no
    /// one row of that Bioseq): only a subject whose loads give another sequence (its own record,
    /// which an earlier load of the run holds, is an own row, [`AnchoredRow::of_shown`]), which the
    /// programs refuse before any report (`common::database::ShownHolders::shown`,
    /// `ParsedSubject::shown_reason`); the rows that a subject takes in several queries are one
    /// Bioseq's and join ([`HitLoads::note_row`], [`HitLoads::join_copies`]).
    pub fn anchored_row(&self, key: usize) -> Option<Option<usize>> {
        self.rows.get(&key).copied()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:756-788
    /// The rows of the alignments `aligned` (key, Seq-align id handle, load) of one query's
    /// section (outfmt 1 to 4), or with `bulk` of the reports of a batch that the prefetch loaded:
    /// the subjects whose loads give one Bioseq share its row. One by one, a Bioseq is one
    /// sequence by one line of the scope (step 2 finds it before step 3 could load another blob);
    /// the prefetch skips step 2, so each Seq-align id handle loads a blob of its own, and one
    /// handle is one Bioseq. The copies of one record that load one Bioseq as their own share the
    /// first's row ([`HitLoads::bioseq_row`]); a subject whose lookup alone would leave its handle
    /// empty is such an own row by the line that its load gave ([`AnchoredRow::of_shown`]). So do
    /// the subjects that one Bioseq of the domain database answers ([`AnchoredRow::Domain`]), one
    /// by one also those of two handles (`gb|AB600003.1|` and `gb|AB600003|`: the scope finds the
    /// second in the sequence that it loaded for the first). Where a subject's load gives another sequence's
    /// Bioseq, it joins the row of the first subject that loads that Bioseq as its own record (by
    /// its record's line), or, where none does, of the first of those whose Seq-align id is its
    /// handle; where neither is so (own loads of two handles, one by another line, two handles, a
    /// sequence whose line LOSAT does not know), its row is refused ([`HitLoads::anchored_row`]).
    fn note_rows(
        &mut self,
        aligned: impl Iterator<Item = (usize, Option<HandleKey>, AnchoredRow)>,
        bulk: bool,
    ) {
        // The rows of each Bioseq: one flat list sorted by Bioseq, not a list per Bioseq (a section
        // of 200,000 subjects has as many Bioseqs, nearly all of one row, which only a held
        // subject or a copy makes count).
        type Row = (usize, Option<HandleKey>, AnchoredRow);
        let mut bioseqs: Vec<(RowBioseq, Row)> = Vec::new();
        // The sequences of own loads whose line LOSAT does not know, and whether one by one an own
        // load's sequence is not known (its Bioseq may be any held subject's).
        let mut unsure = std::collections::HashSet::new();
        let mut unknown_own = false;
        for (key, handle, row) in aligned {
            let bioseq = match (bulk, row) {
                (true, _) => handle.map(RowBioseq::Handle),
                (false, AnchoredRow::Domain { ordinal, line }) => {
                    Some(RowBioseq::Domain(ordinal, line))
                }
                (false, AnchoredRow::Shown(written)) => {
                    written.map(|(holder, line)| RowBioseq::Sequence(holder.ordinal(), line as u32))
                }
                (false, AnchoredRow::Own { sequence, line, .. }) => {
                    if let Some(sequence) = sequence.filter(|_| line == NO_LINE) {
                        unsure.insert(sequence.ordinal());
                    }
                    unknown_own |= sequence.is_none();
                    sequence.map(|sequence| RowBioseq::Sequence(sequence.ordinal(), line))
                }
            };
            match bioseq {
                Some(bioseq) => bioseqs.push((bioseq, (key, handle, row))),
                None if matches!(row, AnchoredRow::Shown(_)) => {
                    // No handle in the prefetch: a blob of its own; one by one: LOSAT does not
                    // know the Bioseq.
                    self.note_row(key, bulk.then_some(key));
                }
                None => {}
            }
        }
        bioseqs.sort_unstable_by_key(|&(bioseq, (key, ..))| (bioseq, key));
        // One by one, whether some own load of the query gives the sequence `sequence`: a subject
        // held by another of its Bioseqs keeps a row of its own where it is in the section too
        // (the Bioseqs of one sequence are next to each other in `bioseqs`).
        let owned = |sequence: u32| {
            let from = bioseqs.partition_point(|&(at, _)| at < RowBioseq::Sequence(sequence, 0));
            bioseqs[from..]
                .iter()
                .take_while(|(at, _)| matches!(at, RowBioseq::Sequence(at, _) if *at == sequence))
                .any(|(_, (_, _, row))| matches!(row, AnchoredRow::Own { .. }))
        };
        for group in bioseqs.chunk_by(|one, other| one.0 == other.0) {
            let sequence = match group[0].0 {
                RowBioseq::Sequence(sequence, _) => Some(sequence),
                RowBioseq::Handle(_) | RowBioseq::Domain(..) => None,
            };
            let held = group
                .iter()
                .any(|(_, (_, _, row))| matches!(row, AnchoredRow::Shown(_)));
            if !held && group.len() < 2 {
                continue;
            }
            let rows: Vec<Row> = group.iter().map(|&(_, row)| row).collect();
            let unknown = held
                && !bulk
                && (unknown_own || sequence.is_some_and(|sequence| unsure.contains(&sequence)));
            let joined = Self::bioseq_row(&rows, bulk, unknown);
            // The row's own subject keeps its row; one by one, a held subject that no other
            // subject of the section joins is noted only where its holder's own Bioseq is
            // another row of it (`anchored_row` of a subject whose row is not in a section
            // is there the row of the first subject of that Bioseq that the section shows,
            // its own where it is the only one, `pairwise::HitRows::row`). The copies
            // of the row's own subject join it where it is known.
            let noted = bulk || joined.is_none() || rows.len() > 1 || sequence.is_some_and(owned);
            for (key, _, row) in rows {
                match (row, joined) {
                    (AnchoredRow::Shown(_), _) if noted => self.note_row(key, joined),
                    (AnchoredRow::Own { .. } | AnchoredRow::Domain { .. }, Some(joined))
                        if joined != key =>
                    {
                        self.join_copies(key, joined)
                    }
                    _ => {}
                }
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-260
    /// The subject whose row the subjects `rows` (sorted by key) of one Bioseq share
    /// ([`HitLoads::note_rows`]): the first own load of it, where its own loads have one Seq-align
    /// id handle (copies of one record: the cache, or the bulk, answers that handle once, so
    /// NCBI's `CAlnMix` takes their Seq-aligns for one sequence's, whatever comes between them)
    /// and, with a held subject, each is by its record's line (or `bulk`); where none loads it as
    /// its own record, the first of one handle. `None` where LOSAT does not know that row
    /// (`unknown`: one by one, an own load of the query whose Bioseq LOSAT does not know may be
    /// this one).
    fn bioseq_row(
        rows: &[(usize, Option<HandleKey>, AnchoredRow)],
        bulk: bool,
        unknown: bool,
    ) -> Option<usize> {
        if unknown {
            return None;
        }
        // One by one, the subjects that one Bioseq of the domain database answers: by whatever
        // handles, for no subject of `-db` is in it.
        if let (false, (first, _, AnchoredRow::Domain { .. })) = (bulk, rows[0]) {
            return Some(first);
        }
        let own: Vec<(usize, Option<HandleKey>, bool)> = rows
            .iter()
            .filter_map(|&(key, handle, row)| match row {
                AnchoredRow::Own { line, target, .. } => {
                    Some((key, handle, bulk || line == target))
                }
                AnchoredRow::Domain { .. } => Some((key, handle, true)),
                AnchoredRow::Shown(_) => None,
            })
            .collect();
        let Some(&(first, handle, _)) = own.first() else {
            let handle = rows[0].1;
            return (handle.is_some() && rows.iter().all(|row| row.1 == handle))
                .then_some(rows[0].0);
        };
        let one_handle = own.len() == 1 || (handle.is_some() && own.iter().all(|o| o.1 == handle));
        let by_line = own.len() == rows.len() || own.iter().all(|&(_, _, by_line)| by_line);
        (one_handle && by_line).then_some(first)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-260
    /// One query's answer `row` for the subject `key` whose load gives another sequence
    /// ([`HitLoads::anchored_row`], the row's subject as [`HitLoads::row_of`] names it). Where
    /// another query gave it another row, both are of one Bioseq, the holder's: a query that shows
    /// the holder names the row by it, one that does not by its first held subject, so the two
    /// join as a copy's do ([`HitLoads::join_rows`]). A subject for which two loads give two
    /// Bioseqs has no written holder ([`HitLoads::note_shown`]) and is refused whatever its row.
    /// `None`, a row that LOSAT does not name, stays.
    fn note_row(&mut self, key: usize, row: Option<usize>) {
        if self.scoped.split {
            self.scoped.note_row(key, row);
        }
        match (self.rows.get(&key), row) {
            (Some(Some(_)), Some(row)) => self.join_rows(key, row),
            (Some(None), _) => {}
            (_, row) => {
                let row = row.map(|row| self.row_of(row));
                self.rows.insert(key, row);
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-260
    /// One query's answer for the copy `key` of a record that loads its own record: it shares the
    /// row of the subject `row` ([`HitLoads::bioseq_row`]: own loads of one Seq-align id handle,
    /// one Bioseq in every scope). Where another query or batch gave it another row, both rows
    /// are of that one Bioseq: they join, every subject of the later of the two taking the
    /// earlier (the row of its first subject in a section is the section's,
    /// `pairwise::HitRows::row`). So a copy's row is always one that LOSAT names. The
    /// scope's record joins them apart from the call's ([`CallScopes::share_row`]): rows that
    /// the call's record joined in an earlier scope are not yet joined in this one.
    fn join_copies(&mut self, key: usize, row: usize) {
        if self.scoped.split {
            self.scoped.share_row(key, row);
        }
        self.join_rows(key, row);
    }

    /// The call's record of the rows of the subjects `key` and `row`, which are of one Bioseq,
    /// joined: every subject of the later of the two takes the earlier.
    fn join_rows(&mut self, key: usize, row: usize) {
        if [key, row]
            .iter()
            .any(|key| self.rows.get(key) == Some(&None))
        {
            // A subject whose loads give another sequence in a query (refused).
            return;
        }
        let (one, other) = (self.row_of(key), self.row_of(row));
        let (kept, joined) = (one.min(other), one.max(other));
        if kept == joined {
            return;
        }
        for target in self.rows.values_mut() {
            if *target == Some(joined) {
                *target = Some(kept);
            }
        }
        self.rows.insert(joined, Some(kept));
    }

    /// Loads whose copies `copies` (key, row) join as [`HitLoads::join_copies`] joins them (the
    /// rows of the query-anchored sections, `pairwise::HitRows::row`).
    #[cfg(test)]
    pub(crate) fn with_joined_copies(copies: &[(usize, usize)]) -> Self {
        let mut loads = Self::default();
        for &(key, row) in copies {
            loads.join_copies(key, row);
        }
        loads
    }

    /// Loads whose held subjects `held` (key, row) give the Bioseq of the row of `row` as
    /// [`HitLoads::note_row`] notes it (the rows of the query-anchored sections,
    /// `pairwise::HitRows`): a held subject of its own row where `row` is its key.
    #[cfg(test)]
    pub(crate) fn with_held_rows(held: &[(usize, usize)]) -> Self {
        let mut loads = Self::default();
        for &(key, row) in held {
            loads.note_row(key, Some(row));
        }
        loads
    }

    /// Loads of a call of `end` reports whose walk enters a second scope at the report `first`,
    /// whose loads join the copies `copies` as [`HitLoads::join_copies`] joins them: in that
    /// scope's record (and the call's), not in the first scope's (a query of a scoped batch,
    /// `pairwise::HitRows`).
    #[cfg(test)]
    pub(crate) fn with_copies_joined_after(
        first: usize,
        end: usize,
        copies: &[(usize, usize)],
    ) -> Self {
        let mut loads = Self::default();
        loads.next_scope(first);
        for &(key, row) in copies {
            loads.join_copies(key, row);
        }
        loads.scoped.end = end as u32;
        loads
    }

    /// The loads whose walk leaves out the subjects `found` (report, key), whose Bioseq the
    /// scope of the report's query finds as a query ([`HitLoads::found_in`]).
    #[cfg(test)]
    pub(crate) fn finding(mut self, found: &[(usize, usize)]) -> Self {
        self.found = FoundSubjects::new(self.found.pairs().chain(found.iter().copied()));
        self
    }

    /// Loads of a run whose formats write the holders' records ([`HitLoads::writes_shown`]) where
    /// the one load of the subject `key` gives the sequence `holder` (`ShownBy::Holder`) by its
    /// definition line `line` ([`HitLoads::written_holder`]; the holder writer's tests,
    /// `common::database::ShownHolders::shown`).
    #[cfg(test)]
    pub(crate) fn writing_holder(key: usize, holder: DbSequence, line: u32) -> Self {
        let mut loads = Self {
            writes_shown: true,
            ..Self::default()
        };
        let shown = ShownInstead::new(Some(holder), ShownBy::Holder, line);
        loads.shown.insert(key, shown);
        loads.note_shown(key, shown, &Default::default());
        loads
    }

    /// Loads of a call of two reports of two scopes (line DBID hlb's O2 shape) whose formats
    /// write the holders' records: the load of the subject `key` in the first gives the sequence
    /// `holder` by its definition line `line`, as [`HitLoads::writing_holder`]'s; the load in the
    /// second gives its own record `own` ([`HitLoads::loaded_at`]; the tables' taxonomy,
    /// `ListedTitles::tabular_taxonomy`).
    #[cfg(test)]
    pub(crate) fn writing_holder_then_own(
        key: usize,
        holder: DbSequence,
        line: u32,
        own: &ParsedSubject,
    ) -> Self {
        let mut loads = Self {
            writes_shown: true,
            ..Self::default()
        };
        let shown = ShownInstead::new(Some(holder), ShownBy::Holder, line);
        loads.show(key, shown);
        loads.note_shown(key, shown, &Default::default());
        loads.next_scope(1);
        loads.note_own(key, HitLoad::Loaded, own);
        loads.scoped.end = 2;
        loads
    }

    /// Loads of a walk that made the held reports `made` ([`HitLoads::made`]; the checks of
    /// their `Hit`s' loads, `BlastpDatabase::check_held_in`).
    #[cfg(test)]
    pub(crate) fn making(made: Vec<HeldMade>) -> Self {
        Self {
            made,
            ..Self::default()
        }
    }

    /// The subject whose row the subject `key` shares ([`HitLoads::join_copies`] keeps every
    /// answer a subject that keeps its own row), or `key` itself.
    fn row_of(&self, key: usize) -> usize {
        match self.rows.get(&key) {
            Some(&Some(row)) => row,
            _ => key,
        }
    }

    /// A description's answer `line` for the subject `key` ([`HitLoads::described_line`]).
    fn note_described(&mut self, key: usize, line: Option<Described>) {
        self.described
            .entry(key)
            .and_modify(|described| {
                if *described != line {
                    *described = None;
                }
            })
            .or_insert(line);
        if self.scoped.split {
            let entry = self.scoped.entry(key);
            entry.described = Some(match entry.described {
                Some(described) if described != line => None,
                Some(described) => described,
                None => line,
            });
        }
    }
}

/// The answers of [`HitLoads`] in the scope of a report ([`CallScopes`]): the checks read them
/// from line DBID hlb step 2b on ([`ScopeLoads`], [`HitLoads::record_scopes`]), the writers from
/// its later steps; the per-subject answers are the call's record.
impl HitLoads {
    /// The scope of the call's walk that the report `report` is of ([`CallScopes`]): the
    /// scopes that the walk empties at a batch change (NCBI's `ResetScopeHistory`,
    /// `ScopeWalk::enter`), counted from the first report's, 0. Every report's is 0 where the
    /// call's reports are of one scope; a report of a scope after the first that noted no entry
    /// maps to a scope that holds none (whose answers are the subjects' own).
    pub fn scope_of(&self, report: usize) -> u32 {
        self.scoped.scope_of(report)
    }

    /// The scopes whose records hold an entry for the subject `key` (a load that gave another
    /// sequence, a description line or a row; [`HitLoads::load_in`]), in order: 0 alone where the
    /// call's reports are of one scope, whose record is the call's. The tests' view of the scope
    /// records (`record_scopes` tells a subject without entries by `CallScopes::keyed`).
    #[cfg(test)]
    pub fn scopes_of(&self, key: usize) -> impl Iterator<Item = u32> + '_ {
        let records = &self.scoped;
        let listed = !records.split || records.keyed.contains(&key);
        std::iter::once(0)
            .chain(records.scopes.iter().map(|&(_, scope)| scope))
            .take_while(move |_| listed)
            .filter(move |&scope| !records.split || records.entries.contains_key(&(scope, key)))
    }

    /// The reports whose scope is `scope` ([`HitLoads::scope_of`]); none for a scope that maps no
    /// report.
    pub fn scope_reports(&self, scope: u32) -> std::ops::Range<usize> {
        let records = &self.scoped;
        let end = records.end as usize;
        let start_of = |at: usize| {
            records
                .scopes
                .get(at)
                .map_or(end, |&(first, _)| first as usize)
        };
        if scope == 0 {
            return 0..start_of(0);
        }
        match records.scopes.iter().position(|&(_, at)| at == scope) {
            Some(at) => start_of(at)..start_of(at + 1),
            None => 0..0,
        }
    }

    /// The entry of the subject `key` in the record of the scope of report `report`, where the
    /// call's reports are of more than one scope (`Some`; the inner `None`: no entry).
    fn entry_in(&self, report: usize, key: usize) -> Option<Option<&ScopeEntry>> {
        let records = &self.scoped;
        records
            .split
            .then(|| records.entries.get(&(records.scope_of(report), key)))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// [`HitLoads::load`] in the scope of report `report` ([`HitLoads::scope_of`]): another
    /// sequence where a load of that scope gave one, else the subject's own answer.
    pub fn load_in(&self, report: usize, key: usize) -> HitLoad {
        match self.entry_in(report, key) {
            None => self.load(key),
            Some(entry) => match entry.and_then(|entry| entry.shown) {
                Some(shown) => HitLoad::Shown(shown),
                None => self.own_load(key),
            },
        }
    }

    /// [`HitLoads::writes_shown_records`] in the scope of report `report`.
    pub fn writes_shown_records_in(&self, report: usize, key: usize) -> bool {
        match self.entry_in(report, key) {
            None => self.writes_shown_records(key),
            Some(entry) => {
                self.writes_shown
                    && entry.is_some_and(|entry| {
                        entry.shown.is_some() && matches!(entry.written, Some(Some(_)))
                    })
                    && !self.throws.contains_key(&key)
            }
        }
    }

    /// [`HitLoads::written_holder`] in the scope of report `report`.
    pub fn written_holder_in(&self, report: usize, key: usize) -> Option<(DbSequence, usize)> {
        match self.entry_in(report, key) {
            None => self.written_holder(key),
            Some(entry) => entry
                .filter(|_| self.writes_shown_records_in(report, key))
                .and_then(|entry| entry.written)
                .flatten(),
        }
    }

    /// [`HitLoads::read_alone`] in the scope of report `report`.
    pub fn read_alone_in(&self, report: usize, key: usize) -> bool {
        match self.entry_in(report, key) {
            None => self.read_alone(key),
            Some(entry) => entry.is_some_and(|entry| entry.read_alone),
        }
    }

    /// [`HitLoads::loaded_for_id`] in the scope of report `report`.
    pub fn loaded_for_id_in(&self, report: usize, key: usize) -> bool {
        match self.entry_in(report, key) {
            None => self.loaded_for_id(key),
            Some(entry) => entry.is_some_and(|entry| entry.loader_holds),
        }
    }

    /// [`HitLoads::described_line`] in the scope of report `report`.
    pub fn described_line_in(&self, report: usize, key: usize) -> Option<Option<Described>> {
        match self.entry_in(report, key) {
            None => self.described_line(key),
            Some(entry) => entry.and_then(|entry| entry.described),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
    // `ParsedSubject::hidden_by_query`)
    /// [`HitLoads::describes_thrown`] in the scope of report `report` (its throw,
    /// [`HitLoads::thrown_in`]): never where that scope finds the subject as a query
    /// ([`HitLoads::found`]), whose description line reads the found query's record and no load.
    pub fn describes_thrown_in(&self, report: usize, key: usize) -> bool {
        // The two answers of a throw first, as at `thrown_in`: a description line whose load
        // throws nowhere asks no search of the found ones.
        (self.thrown(key).is_some()
            || self.described_line_in(report, key) == Some(Some(Described::Thrown)))
            && !self.found(report, key)
    }

    /// [`HitLoads::anchored_row`] in the scope of report `report`.
    pub fn anchored_row_in(&self, report: usize, key: usize) -> Option<Option<usize>> {
        match self.entry_in(report, key) {
            None => self.anchored_row(key),
            Some(entry) => entry.and_then(|entry| entry.row),
        }
    }

    /// The answers of the scope of report `report` ([`HitLoads::scope_of`]), for a check of a
    /// subject's record there.
    pub fn in_report(&self, report: usize) -> ScopeLoads<'_> {
        ScopeLoads {
            loads: self,
            report: Some(report),
        }
    }

    /// The answers of the call's record, every scope's loads merged (the per-subject answers):
    /// those of the one scope of a call whose reports are of one query batch (BLASTX's, and
    /// BLASTN's and TBLASTX's `RunLoads::loads`), the throws of TBLASTN's reports, which LOSAT
    /// takes as the same in every scope that they read (its walk leaves out a subject that the scope
    /// finds as a query, and a found one whose lookup throws is refused before the reports,
    /// `FoundWriters::reads_found_loads`; NCBI's differ where a load between two batches registers
    /// the sequence: the open item hlb-throw-later of line DBID hlb), and the one answer that
    /// [`HitLoads::record_scopes`] gives a subject whose record is the same in every scope.
    pub fn merged(&self) -> ScopeLoads<'_> {
        ScopeLoads {
            loads: self,
            report: None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// The answers in which the checks make the record of the subject `key` that the reports
    /// `reports` (ascending) list: one of each scope ([`HitLoads::in_report`]) where the call's
    /// reports are of more than one scope and some scope holds an entry for the subject; else the
    /// call's record ([`HitLoads::merged`]), the one answer of a call whose reports are of one
    /// scope, and every scope's where none holds an entry (the subject's own). A scope is left
    /// out where its batch's scope finds the subject as a query ([`HitLoads::found`]: that
    /// query's record is written there, but in a held report whose making loads the subject,
    /// `HitLoads::making_loads`), or where it holds no entry for the subject and every
    /// load of the call gives the holder whose record the writers write
    /// ([`HitLoads::writes_shown_records`]): no load of that scope read the subject (a load of it
    /// as itself clears that holder, `note_own`, as one before the first holder keeps it from
    /// being written, `note_shown`), so no writer reads its record there. Where none is left, the
    /// call's record, so that every reported subject is checked as before line DBID hlb.
    pub fn record_scopes<'l>(
        &'l self,
        key: usize,
        reports: impl Iterator<Item = usize> + 'l,
    ) -> impl Iterator<Item = ScopeLoads<'l>> + 'l {
        let records = &self.scoped;
        // One lookup per subject (`CallScopes::keyed`), not one per scope holding an entry.
        let every = !records.split || !records.keyed.contains(&key);
        let holder = !every && self.writes_shown_records(key);
        let mut reports = reports.fuse();
        let (mut last, mut given) = (None, false);
        std::iter::from_fn(move || {
            if !every {
                for report in reports.by_ref() {
                    let scope = records.scope_of(report);
                    let found = self.found(report, key) && !self.making_loads(report, key);
                    if found || last == Some(scope) {
                        continue;
                    }
                    last = Some(scope);
                    if holder && !records.entries.contains_key(&(scope, key)) {
                        continue;
                    }
                    given = true;
                    return Some(self.in_report(report));
                }
            }
            (!std::mem::replace(&mut given, true)).then(|| self.merged())
        })
    }
}

/// The answers of [`HitLoads`] that a check of a subject's record reads
/// (`common::database::ShownHolders::shown`, `shown_bioseq::Written`): those of the scope of a
/// report ([`HitLoads::in_report`], `HitLoads::*_in`) or the call's record
/// ([`HitLoads::merged`]).
#[derive(Clone, Copy, Debug)]
pub struct ScopeLoads<'l> {
    loads: &'l HitLoads,
    /// A report of the scope; `None`: the call's record.
    report: Option<usize>,
}

impl<'l> ScopeLoads<'l> {
    /// The call's answers, of which the scope's are one part.
    pub fn loads(&self) -> &'l HitLoads {
        self.loads
    }

    /// The scope whose answers these are ([`HitLoads::scope_of`] of the report); `None`: the
    /// call's record, every scope's.
    pub fn scope(&self) -> Option<u32> {
        self.report.map(|report| self.loads.scope_of(report))
    }

    /// [`HitLoads::load`] (or [`HitLoads::load_in`]).
    pub fn load(&self, key: usize) -> HitLoad {
        match self.report {
            Some(report) => self.loads.load_in(report, key),
            None => self.loads.load(key),
        }
    }

    /// [`HitLoads::thrown`] (or [`HitLoads::thrown_in`]).
    pub fn thrown(&self, key: usize) -> Option<&'l crate::ncbi_exception::NcbiException> {
        match self.report {
            Some(report) => self.loads.thrown_in(report, key),
            None => self.loads.thrown(key),
        }
    }

    /// [`HitLoads::describes_thrown`] (or [`HitLoads::describes_thrown_in`]).
    pub fn describes_thrown(&self, key: usize) -> bool {
        match self.report {
            Some(report) => self.loads.describes_thrown_in(report, key),
            None => self.loads.describes_thrown(key),
        }
    }

    /// [`HitLoads::stops_report`] (or [`HitLoads::stops_report_in`]).
    pub fn stops_report(&self, key: usize) -> bool {
        match self.report {
            Some(report) => self.loads.stops_report_in(report, key),
            None => self.loads.stops_report(key),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
    // `ParsedSubject::hidden_by_query`)
    /// What the reports do at the `Hit` of the subject `key`, and whether the scope's find spares
    /// it what the lookup of its Seq-align id finds (`ParsedSubject::fetched_with_scope`), of
    /// `every`: whether the scope of every query that reports it finds a query for the id
    /// (`report::query_bioseq::ScopeFinds::every`: a `-parse_deflines` id or a generated one),
    /// whose Bioseq NCBI's scope gives before its data loader is asked. Where it does, the load is
    /// the subject's own (`HitLoads::own_load`): no other sequence that NCBI's places would give
    /// for the id is then loaded (the holder whose record the writers would write,
    /// [`ScopeLoads::written_holder`], and one that the walk's loads give in some place only,
    /// which `note_shown` cleared); the subject's place is the query's, checked as any subject's
    /// (probe L-a of line DBID hr-2a: NCBI's BLASTP, BLASTN, TBLASTN and TBLASTX write the query's
    /// record; review 2 of phase B, M2). Else [`ScopeLoads::load`]. Never where the making of a
    /// held report loads the subject ([`ScopeLoads::making_loads`]): that
    /// load is made in a scope that finds no query for the id, so the BLAST database data loader
    /// is asked, and what it finds is read there (a Bioseq whose build throws, which NCBI's `Hit`
    /// catches, or which a call whose formats refuse a throw refuses; another sequence).
    pub fn load_seen(&self, key: usize, every: bool) -> (HitLoad, bool) {
        let seen_by_scope = every && !self.making_loads(key);
        let load = if seen_by_scope {
            self.loads.own_load(key)
        } else {
            self.load(key)
        };
        (load, seen_by_scope)
    }

    /// Whether the making of the held report loads the subject `key` that the scope of its batch
    /// finds as a query ([`HitLoads::made_reads`]); of some report in the call's record.
    pub fn making_loads(&self, key: usize) -> bool {
        match self.report {
            Some(report) => self.loads.making_loads(report, key),
            None => self.loads.made_reads.contains_key(&key),
        }
    }

    /// [`HitLoads::written_holder`] (or [`HitLoads::written_holder_in`]).
    pub fn written_holder(&self, key: usize) -> Option<(DbSequence, usize)> {
        match self.report {
            Some(report) => self.loads.written_holder_in(report, key),
            None => self.loads.written_holder(key),
        }
    }

    /// [`HitLoads::read_alone`] (or [`HitLoads::read_alone_in`]).
    pub fn read_alone(&self, key: usize) -> bool {
        match self.report {
            Some(report) => self.loads.read_alone_in(report, key),
            None => self.loads.read_alone(key),
        }
    }

    /// [`HitLoads::loaded_for_id`] (or [`HitLoads::loaded_for_id_in`]).
    pub fn loaded_for_id(&self, key: usize) -> bool {
        match self.report {
            Some(report) => self.loads.loaded_for_id_in(report, key),
            None => self.loads.loaded_for_id(key),
        }
    }

    /// [`HitLoads::described_line`] (or [`HitLoads::described_line_in`]).
    pub fn described_line(&self, key: usize) -> Option<Option<Described>> {
        match self.report {
            Some(report) => self.loads.described_line_in(report, key),
            None => self.loads.described_line(key),
        }
    }

    /// [`HitLoads::anchored_row`] (or [`HitLoads::anchored_row_in`]).
    pub fn anchored_row(&self, key: usize) -> Option<Option<usize>> {
        match self.report {
            Some(report) => self.loads.anchored_row_in(report, key),
            None => self.loads.anchored_row(key),
        }
    }
}

/// The records of the subjects of `reports` (`parsed` of each key) by the ordinal id of their
/// sequence: the holders whose Bioseqs the description lines of pairwise reports look up
/// ([`ScopeWalk::display_held`]), local to a call's walk.
fn subject_records<'p>(
    reports: &[(ReportRead, ReportKeys)],
    parsed: &impl Fn(usize) -> Option<&'p ParsedSubject>,
) -> std::collections::HashMap<u32, &'p ParsedSubject> {
    let mut records = std::collections::HashMap::new();
    for key in reports.iter().flat_map(|(_, keys)| keys.keys()) {
        if let Some(subject) = parsed(key) {
            if let Some(sequence) = subject.database_sequence() {
                records.entry(sequence.ordinal()).or_insert(subject);
            }
        }
    }
    records
}

/// The description table's second lookup of `subject`, whose load gave another sequence's Bioseq
/// (`shown`), in `walk` ([`ScopeWalk::display_held`]): `None` where its record is not written
/// (`ShownInstead::written`: no title is asked of it), `Some(None)` where LOSAT does not know the
/// Bioseq that the lookup gives, else the line whose title the description writes. The display
/// id is that of the holder's lines ([`display_keys_of`]): a record of the call's reports
/// (`holder_record`), else the database's (`holders`, [`HolderLines`]: a holder that no report
/// of the call names, as the sequence that the Seq-align id's lookup gives first or one that a
/// load before registered; line DBID hr2dl). `Some(None)` also where neither gives them or
/// `line` is not one of them.
fn described_line<'p>(
    walk: &mut ScopeWalk,
    subject: &ParsedSubject,
    shown: ShownInstead,
    (holder_record, holders): (
        &impl Fn(DbSequence) -> Option<&'p ParsedSubject>,
        HolderLines<'_>,
    ),
) -> Option<Option<u32>> {
    let (holder, line) = shown.written()?;
    if shown.no_bioseq() {
        // The writer's `catch`: the Seq-align id and `Unknown`, without a second lookup.
        return None;
    }
    let display = |set: &crate::seqid::DeflineSet| {
        (line < set.deflines.len()).then(|| display_keys_of(set, &subject.alignment_id))
    };
    let display = match holder_record(holder) {
        Some(record) => display(&record.set),
        None => holders(holder).as_deref().and_then(display),
    };
    Some(display.and_then(|display| walk.display_held(display.as_ref(), holder, line as u32)))
}

/// The end of the query batch of report `first` of `reports`, which the walks enter there: the
/// first report after it that names a batch other than `first`'s (`ReportRead::batch`; a report
/// that names none is read in the scope of the report before, so of the same batch; where `first`
/// names none, any batch named ends it), else the end of `reports`. A later report is of
/// `first`'s batch, with every report between, exactly where it comes before this end; one pass
/// over the batch's reports, so the walks over a call's reports stay linear (line PAUD SIS-1: a
/// test of each report against the batch's first rescanned the reports between, quadratic in a
/// batch's reports).
fn batch_end(reports: &[(ReportRead, ReportKeys)], first: usize) -> usize {
    let batch = reports[first].0.batch;
    reports[first + 1..]
        .iter()
        .position(|(read, _)| read.batch.is_some() && read.batch != batch)
        .map_or(reports.len(), |at| first + 1 + at)
}

/// The prefetch set of the batch whose reports are `batch` of `reports` (its first report to its
/// `batch_end`): the subjects of its reports (as a set), and its further subjects that no report
/// of it shows (`call`, [`CallReads::prefetched`]); not those that the batch's scope finds as a
/// query ([`CallReads::found`]), whose Seq-align ids the scope resolves before the data loader's
/// prefetch, which then neither looks them up nor loads them. The set's order reaches nothing: the
/// bulk sorts its subjects ([`ScopeWalk::bulk`]), each description line's second lookup asks by
/// the subject's own display id, and [`HitLoads::note_rows`] sorts its rows.
fn batch_prefetch_set(
    reports: &[(ReportRead, ReportKeys)],
    batch: std::ops::Range<usize>,
    call: &CallReads,
) -> (rustc_hash::FxHashSet<usize>, Vec<usize>) {
    let mut shown = rustc_hash::FxHashSet::default();
    let mut further = Vec::new();
    let any_found = !call.found.is_empty();
    let mut found = rustc_hash::FxHashSet::default();
    for report in batch {
        reserve_keys(&mut shown, reports[report].1.len_hint());
        for key in reports[report].1.keys() {
            if any_found && call.found(report, key) {
                found.insert(key);
            } else {
                shown.insert(key);
            }
        }
        further.extend_from_slice(call.prefetched(report));
    }
    // Nothing to leave out where no subject of the batch is found (an ordinary run).
    if !found.is_empty() {
        shown.retain(|key| !found.contains(key));
    }
    further.retain(|key| !shown.contains(key) && !found.contains(key));
    further.sort_unstable();
    further.dedup();
    (shown, further)
}

/// The keys of `reports` that every report showing them finds as a query and no prefetch or
/// after-report read of `call` reads (`HitLoads::unordered`, whose run makes no held report).
#[cold]
fn found_only_unordered(
    reports: &[(ReportRead, ReportKeys)],
    call: &CallReads,
) -> std::collections::HashSet<usize> {
    let mut found = std::collections::HashSet::new();
    let mut read = std::collections::HashSet::new();
    for (report, (_, keys)) in reports.iter().enumerate() {
        for key in keys.keys() {
            if call.found(report, key) {
                found.insert(key);
            } else {
                read.insert(key);
            }
        }
        read.extend(call.prefetched(report));
        read.extend(call.after(report));
    }
    found.retain(|key| !read.contains(key));
    found
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203 (the `CATCH_ALL` of
// every application, cited at `cli::NativeError::exception`): an exception that leaves a report
// ends the application; no later report, batch or load runs.
/// The run's record of what its reports do after a subject whose lookup throws where a batch's
/// prefetch is off (`run`, [`FormatThrow::of_run`]) and of whether a report's load ended the run
/// (an `EndsRun` subject that threw): the one record of the run's end where a program makes each
/// query's report's loads apart from the others (the texts of BLASTN's and TBLASTX's reports of a
/// batch whose prefetch is off, their `report_loads`), kept across the run's batches, so that no
/// report after the end loads anything and no batch after it is prefetched (review 2 of line DBID
/// pfoff-2, L1).
#[derive(Debug, Default)]
pub struct RunLoads {
    answer: FormatThrow,
    ended: std::cell::Cell<bool>,
    /// The walk of the reports' loads so far, after the record that it started from
    /// ([`RunLoads::loads`]).
    walk: std::cell::RefCell<Option<ScopeWalk>>,
}

impl RunLoads {
    /// The record of a run whose reports answer a throw with `answer` (the run's answer,
    /// [`FormatThrow::of_formats`]), before any report.
    pub fn new(answer: impl Into<FormatThrow>) -> Self {
        RunLoads {
            answer: answer.into(),
            ended: std::cell::Cell::new(false),
            walk: std::cell::RefCell::new(None),
        }
    }

    /// The run's answer to a subject whose lookup throws, as `new` took it (what its reports do
    /// after it, `FormatThrow::run`, or why it refuses it).
    pub fn answer(&self) -> FormatThrow {
        self.answer
    }

    /// Whether a report's load ended the run (NCBI's application ends there).
    pub fn ended(&self) -> bool {
        self.ended.get()
    }

    /// [`HitLoads::of_call`] of the reports `reports` after those of the run before (none after its
    /// end) and the loads `before` (the run's record before them: [`HitLoads::of_call`]), which records
    /// where these reports end the run. The walk goes on from the reports before where the record
    /// has not grown since (the reports of one batch, which the program records after them); a
    /// record that has grown holds the loads of the reports before (as a set), and the walk starts
    /// again from it. `found`: the subjects of the reports (by report and key) that the scope of
    /// their batch finds as a query ([`CallReads::found`]; empty on an ordinary run), which the
    /// walk leaves out of its loads. `holders`: the database's lines of a holder that no report
    /// names ([`HolderLines`]).
    pub fn loads<'p, R: Into<ReportRead>, K: Into<ReportKeys>>(
        &self,
        (before, found, holders): (
            LoadsBefore,
            std::collections::HashSet<(usize, usize)>,
            HolderLines<'_>,
        ),
        reports: impl IntoIterator<Item = (R, K)>,
        parsed: impl Fn(usize) -> Option<&'p ParsedSubject>,
        identities: impl Fn(usize, usize) -> usize,
    ) -> HitLoads {
        let mut walk = self.walk_after(before);
        HitLoads::after(
            &self.ended,
            &mut walk,
            (
                self.answer,
                &CallReads {
                    found,
                    ..CallReads::default()
                },
                holders,
            ),
            reports,
            parsed,
            identities,
        )
    }

    /// The prefetch of a query batch whose prefetch set is `subjects` ([`ScopeWalk::bulk`]), in
    /// the run's walk after the loads `before` (as [`RunLoads::loads`], in the scope of the batch
    /// that `before` names): the answers by key, which the batch's checks read
    /// (`common::database::batch_prefetch`'s `PrefetchSubject::load`). None after the run's end,
    /// where no batch is prefetched.
    pub fn prefetched<'p>(
        &self,
        before: LoadsBefore,
        subjects: impl IntoIterator<Item = (usize, &'p ParsedSubject)>,
    ) -> std::collections::HashMap<usize, HitLoad> {
        if self.ended.get() {
            return Default::default();
        }
        let batch = before.batch();
        let mut walk = self.walk_after(before);
        walk.enter(batch);
        walk.bulk(subjects)
    }

    /// The run's walk after the loads `before`: the walk so far where the record has not grown
    /// since it started, else a new one from the record ([`RunLoads::loads`]).
    fn walk_after(&self, before: LoadsBefore) -> std::cell::RefMut<'_, ScopeWalk> {
        std::cell::RefMut::map(self.walk.borrow_mut(), |walk| {
            if walk
                .as_ref()
                .is_none_or(|walk| !walk.before.same_record(&before))
            {
                *walk = Some(ScopeWalk::new(before, self.answer.keeps_scope()));
            }
            walk.as_mut().expect("set above")
        })
    }
}

/// The keys of the Seq-align id of `subject` as NCBI's scope finds it
/// (`defline_set::scope_keys`).
pub fn scope_keys(subject: &ParsedSubject, keys: &mut Vec<u64>) {
    crate::seqid::defline_set::scope_keys(&subject.alignment_id, keys);
}

#[cfg(test)]
#[path = "db_subject_tests.rs"]
mod tests;
