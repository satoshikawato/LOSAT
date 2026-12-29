//! The definition lines of one database sequence (`Blast-def-line-set`) and the choices that
//! every report makes from them: the Seq-align id (`alignment_id`), the definition line of the
//! subject Bioseq (`bioseq_defline`) and of the shown id (`display_defline`), and the joins of
//! the formats that show every definition line (the XML `Hit_def`, the lines of an outfmt 0
//! alignment block; the tabular `sall*`, `salltitles` and `staxids` are made by
//! `report::db_subject::ParsedSubject`, `report::tabular::TabularTaxonomy` and the tabular
//! writer from these definition lines).
//!
//! NCBI's formatters read the definition lines through the object manager: the Seq-align id
//! is resolved to the sequence again, whose Bioseq holds the ids and title of one definition
//! line (the first that holds the id) and the whole set as a user object
//! (`CSeqDB::ExtractBlastDefline`). LOSAT knows the sequence and keeps the set; these
//! functions give the parts NCBI takes from each.

use std::borrow::Cow;
use std::collections::BTreeSet;

use super::label::{bare, content, fasta, first_gi, format_label, number, seqid_list_string};
use super::model::{Dbtag, ObjectId, ParsedSeqId, PatentNumber, PatentSeqId, PdbSeqId, TextseqId};
use super::rank::{best_rank_score, find_best, text_score};

/// One `Blast-def-line`, every member decoded (`seqid::ber::decode_full_set`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BlastDefline {
    /// `title`, after NCBI's repair of the stored bytes; `None` when the member is absent
    /// (makeblastdb writes an empty title instead).
    pub title: Option<Vec<u8>>,
    /// The number of stored title bytes outside ' ' ..= '~' that read as '#' (NCBI writes an
    /// error message for each time it reads the definition line).
    pub replaced_title_bytes: usize,
    /// `seqid`, in the stored order.
    pub ids: Vec<ParsedSeqId>,
    /// The number of bytes of the Seq-id strings that read as '#'.
    pub replaced_id_bytes: usize,
    /// `taxid` (NCBI's `TTaxId`, an `int`; `seqid::ber::Reader::int`).
    pub taxid: Option<i32>,
    pub memberships: Option<Vec<i32>>,
    /// `links`: further taxids of the definition line (`GetTaxIds`).
    pub links: Option<Vec<i32>>,
    pub other_info: Option<Vec<i32>>,
}

/// The `Blast-def-line-set` of one sequence.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct DeflineSet {
    pub deflines: Vec<BlastDefline>,
    /// Whether the read of the stored record met a UTF8String where a VisibleString is
    /// expected (`seqid::ber::Reader::visible_string`): NCBI reads it, with its warning once per
    /// process at its first read of such a record (`seqid::ber::utf8_string_path`). A set that
    /// was not read from a record has none.
    pub utf8: bool,
}

impl From<Vec<BlastDefline>> for DeflineSet {
    fn from(deflines: Vec<BlastDefline>) -> Self {
        DeflineSet {
            deflines,
            utf8: false,
        }
    }
}

/// `CSeq_id::E_SIC`, the result of `CSeq_id::Compare`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Sic {
    /// The ids are of types that cannot be compared (`e_DIFF`).
    Diff,
    /// Comparable ids that do not match (`e_NO`).
    No,
    /// The ids match (`e_YES`).
    Yes,
}

/// The definition line whose id an NCBI formatter shows (`display_defline`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DisplayDefline {
    /// The index of the definition line.
    pub index: usize,
    /// Whether it holds the Seq-align id. If none does, NCBI shows the id of the last
    /// definition line and no GI (`gi` is then 0).
    pub found: bool,
    /// The `taxid` of the last definition line up to `index` that has one, 0 for none
    /// (`GetDisplayIds`' `taxid`: it need not be the shown line's).
    pub taxid: i32,
}

/// The kind of id of a tabular field (`CBlastTabularInfo::ESeqIdType`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TabularId {
    /// `sseqid` (`eFullId`).
    Full,
    /// `sacc` (`eAccession`).
    Accession,
    /// `saccver` (`eAccVersion`).
    AccessionVersion,
}

impl BlastDefline {
    // NCBI reference (598d8ae6): c++/src/objects/blastdb/Blast_def_line.cpp:97-125
    /// `CBlast_def_line::GetTaxIds`: the taxid and the links, without 0 unless it is alone.
    pub fn tax_ids(&self) -> BTreeSet<i32> {
        let mut ids: BTreeSet<i32> = self.taxid.into_iter().collect();
        if let Some(links) = &self.links {
            ids.extend(links.iter().copied());
        }
        if ids.len() > 1 {
            ids.remove(&0);
        }
        ids
    }

    /// The first GI of the definition line, 0 for none (`FindGi`).
    pub fn gi(&self) -> i64 {
        first_gi(&self.ids)
    }

    /// The id of the definition line that NCBI's displays choose: the first `WorstRank`-best.
    pub fn display_id(&self) -> Option<&ParsedSeqId> {
        find_best(&self.ids, text_score)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4767-4777
/// Whether the definition line `defline` is the one that the Seq-align id `aln_id` names for the
/// description line (`CAlignFormatUtil::GetDisplayIds`): it holds that id, or a `general` id of
/// the same database.
pub(crate) fn line_names(defline: &BlastDefline, aln_id: &ParsedSeqId) -> bool {
    defline.ids.iter().any(|id| {
        compare(id, aln_id) == Sic::Yes
            || matches!((id, aln_id),
                (ParsedSeqId::General(a), ParsedSeqId::General(b)) if a.db == b.db)
    })
}

impl DeflineSet {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:956-1019
    /// The title of the Bioseq: the first definition line's title, then ` >` with the FASTA
    /// strings of the ids of each later one (joined by `|`) and its title.
    /// Each line's part (NCBI's `oss`) is appended to the title as it is written.
    pub fn bioseq_title(&self) -> Vec<u8> {
        let mut title = Vec::new();
        for (line, defline) in self.deflines.iter().enumerate() {
            if !title.is_empty() {
                title.push(b' ');
            }
            let mut wrote_seqids = false;
            if line > 0 {
                for (at, id) in defline.ids.iter().enumerate() {
                    title.push(if at == 0 { b'>' } else { b'|' });
                    fasta(id, &mut title);
                    wrote_seqids = true;
                }
            }
            if let Some(text) = &defline.title {
                if wrote_seqids {
                    title.push(b' ');
                }
                title.extend_from_slice(text);
            }
        }
        title
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1844-1864
    // `x_GetFilteredHeader` drops definition lines only for a membership bit or a GI list,
    // which LOSAT's searches do not use.
    /// Every Seq-id of every definition line, in order (`CSeqDB::GetSeqIDs`).
    pub fn ids(&self) -> impl Iterator<Item = &ParsedSeqId> {
        self.deflines.iter().flat_map(|defline| defline.ids.iter())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqinfosrc_aux.cpp:51-69
    /// The subject Seq-id of the sequence's Seq-aligns (outfmt 8, 9, 11, 12 print it; NCBI's
    /// formatters find the subject by it): the first GI of any definition line, else the first
    /// id of the first definition line. `None` for a set without ids.
    pub fn alignment_id(&self) -> Option<&ParsedSeqId> {
        let best = find_best(self.ids(), best_rank_score)?;
        if best.gi().is_some() {
            Some(best)
        } else {
            self.ids().next()
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1359
    // The data loader asks for the Bioseq of the Seq-align id (cached_sequence.cpp:58):
    // `target` is the `alignment_id` of the same set.
    /// The definition line of the subject Bioseq that NCBI's formatters read for `target` (the
    /// Seq-align id): the first that holds it (`s_SeqDB_SeqIdIn`, or a local id of its content
    /// label). Its ids and title are the Bioseq's (tabular `sseqid`, `sacc`, ...). `None` when
    /// no definition line holds it (NCBI throws).
    pub fn bioseq_defline(&self, target: &ParsedSeqId) -> Option<usize> {
        let local = local_form(target);
        self.deflines
            .iter()
            .position(|defline| seqid_in(&defline.ids, target) || seqid_in(&defline.ids, &local))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1069-1092
    // The data loader asks for the Bioseq of the id it was asked for (cached_sequence.cpp:58), so
    // `target` is the Seq-align id by which the sequence is read; `x_GetTaxonomy` walks the lines in
    // this order and asks its volume's cache for each positive taxid (seqdbvol.cpp:1129-1153).
    /// The positive taxids of the definition lines in the order in which NCBI's volume looks them
    /// up where it loads this sequence's Bioseq for the id `target` (`CSeqDBVol::x_GetTaxonomy` of
    /// `x_GetTaxDefline`): the first line that holds `target` (`s_SeqDB_SeqIdIn`, without the
    /// local form that `bioseq_defline` also takes) first, then the others in their stored order;
    /// a taxid of several lines comes once for each (each is a lookup of the volume's cache).
    /// Without a target (`GetBioseq` of the oid: blastdbcmd without `-target_only`, the maskers, a
    /// sequence read by its ordinal id) the stored order.
    pub fn taxonomy_lookups(&self, target: Option<&ParsedSeqId>) -> Vec<i32> {
        self.taxonomy_order(target).collect()
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:1004-1011
    /// The taxid of the Bioseq's first source, whose name `CDeflineGenerator` makes an empty title
    /// of (`report::defline::BioseqFacts::taxname`): the first of `taxonomy_lookups(target)`, the
    /// one owner of that order for every reader (the search's headers, blastdbcmd, the maskers).
    /// With `-target_only` it is taken from every definition line the filter keeps, not from the
    /// target's line alone that the Bioseq's ids and title come from.
    pub fn first_source_taxid(&self, target: Option<&ParsedSeqId>) -> Option<i32> {
        self.taxonomy_order(target).next()
    }

    /// `taxonomy_lookups` as an iterator (the maskers' reader walks it without a list).
    pub(crate) fn taxonomy_order(&self, target: Option<&ParsedSeqId>) -> TaxonomyOrder<'_> {
        let front = target.and_then(|target| {
            self.deflines
                .iter()
                .position(|defline| seqid_in(&defline.ids, target))
        });
        TaxonomyOrder {
            deflines: &self.deflines,
            front,
            front_given: false,
            next: 0,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4741-4785
    /// The definition line whose `WorstRank`-best id NCBI shows for the Seq-align id `aln_id`
    /// (`CAlignFormatUtil::GetDisplayIds`: outfmt 0 descriptions): the first that holds
    /// `aln_id` or a `general` id of the same database, else the last one. `None` for a set
    /// without definition lines.
    pub fn display_defline(&self, aln_id: &ParsedSeqId) -> Option<DisplayDefline> {
        self.display_defline_by(|defline| line_names(defline, aln_id))
    }

    /// `display_defline` of the line that `named` finds: of a Seq-align with a "use this seqid"
    /// list, the first that the list names (`report::use_this_seq::shows`).
    pub(crate) fn display_defline_by(
        &self,
        named: impl Fn(&BlastDefline) -> bool,
    ) -> Option<DisplayDefline> {
        let last = self.deflines.len().checked_sub(1)?;
        let found = self.deflines.iter().position(named);
        let index = found.unwrap_or(last);
        let taxid = self.deflines[..=index]
            .iter()
            .rev()
            .find_map(|defline| defline.taxid)
            .unwrap_or(0);
        Some(DisplayDefline {
            index,
            found: found.is_some(),
            taxid,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:266-304
    // `PutTargetGiFirst` with -1 (the default `this_gi_first`) leaves the set as it is
    // (Blast_def_line_set.cpp:212-237).
    /// `CShowBlastDefline::GetBioseqHandleDeflineAndId` (outfmt 5 `Hit_id` and `Hit_def`):
    /// the id list (`seqid_list_string`) of the first definition line with a title (of the
    /// last one when none has a title), and that title followed by ` >[gi|N|]<fasta> <title>`
    /// for each later definition line with a title.
    pub fn hit_id_and_def(&self, show_gi: bool) -> (Vec<u8>, Vec<u8>) {
        let (mut id, mut title) = (Vec::new(), Vec::new());
        let mut is_first = true;
        for defline in &self.deflines {
            if is_first {
                id.clear();
                seqid_list_string(&defline.ids, show_gi, &mut id);
            }
            let Some(text) = &defline.title else {
                continue;
            };
            if !is_first {
                title.extend_from_slice(b" >");
                let gi = defline.gi();
                if show_gi && gi > 0 {
                    title.extend_from_slice(b"gi|");
                    number(&mut title, gi);
                    title.push(b'|');
                }
                if let Some(best) = defline.display_id() {
                    fasta(best, &mut title);
                }
                title.push(b' ');
            }
            title.extend_from_slice(text);
            is_first = false;
        }
        (id, title)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:165-197
// The full id of an empty list (a definition line without a Seq-id, which makeblastdb never
// writes) is the empty string, which `Unknown` replaces; NCBI takes the label of the null best
// id of an empty list for the accession kinds and stops, so a `sallacc` of such a line is
// refused before the report (`report::tabular::LookupFailure::lineless`). `eGi` prints a
// number: the tabular `sgi` and `sallgi` are `BlastDefline::gi` of the definition lines, as
// `seq_id_list` replaces no GI (`report::db_subject::ParsedSubject::tabular_gi`,
// `all_tabular_ids`; 0 for a line without a Seq-id).
/// The tabular id of `kind` of the id list `ids` (`s_GetSeqIdListString`): `Unknown` for an
/// empty result. The subject fields (`sseqid`, `sacc`, `saccver`) take the ids of the subject
/// Bioseq's definition line (`bioseq_defline`) after `seq_id_list`.
pub fn tabular_id(ids: &[ParsedSeqId], kind: TabularId, out: &mut Vec<u8>) {
    let start = out.len();
    match kind {
        TabularId::Full => seqid_list_string(ids, true, out),
        TabularId::Accession | TabularId::AccessionVersion => {
            if let Some(best) = find_best(ids, text_score) {
                content(best, kind == TabularId::AccessionVersion, out);
            }
        }
    }
    if out.len() == start {
        out.extend_from_slice(b"Unknown");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:212-243
// The tabular formats call it for the subject Bioseq's ids (`SetSubjectId`, tabular.cpp:
// 522-532; its `s_ReplaceLocalId` keeps a local id's own text for a `-db` search, where
// `m_ParseSubjectDefline` is false) and for every definition line (`x_SetSubjectIds`).
/// `CShowBlastDefline::GetSeqIdList`: `ids` with each `general` id whose FASTA form holds
/// `gnl|BL_ORD_ID`, and each id whose FASTA form holds `lcl|Subject_`, replaced by `local str
/// "<title_word>"`; with an empty `title_word` the ids stay. `title_word` is the first word (the
/// bytes before the first space) of the subject Bioseq's generated title, `GenerateDefline` of a
/// `CDeflineGenerator` on the Bioseq handle, which the caller makes: the Bioseq's title is its
/// definition line's (seqdbvol.cpp:1445-1463; `unnamed protein product` for an empty protein title,
/// empty for an empty nucleotide one), and its Seq-ids can add a prefix (`TPA: ` for a `tpg`, `tpe`
/// or `tpd` id) or a generated title (a `patent` or `pdb` id with an empty title).
pub fn seq_id_list<'a>(ids: &'a [ParsedSeqId], title_word: &[u8]) -> Cow<'a, [ParsedSeqId]> {
    if title_word.is_empty() {
        return Cow::Borrowed(ids);
    }
    let mut fasta_form = Vec::new();
    let Some(first) = ids
        .iter()
        .position(|id| title_word_replaces(id, &mut fasta_form))
    else {
        return Cow::Borrowed(ids);
    };
    let word = || ParsedSeqId::Local(ObjectId::Str(title_word.to_vec()));
    let mut list = Vec::with_capacity(ids.len());
    list.extend_from_slice(&ids[..first]);
    list.push(word());
    list.extend(ids[first + 1..].iter().map(|id| {
        if title_word_replaces(id, &mut fasta_form) {
            word()
        } else {
            id.clone()
        }
    }));
    Cow::Owned(list)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:218-232
/// Whether `GetSeqIdList` replaces one of `ids` with the first word of the generated title
/// (`seq_id_list` with a word that is not empty: a `gnl|BL_ORD_ID` or `lcl|Subject_` id).
pub fn replaces_an_id(ids: &[ParsedSeqId]) -> bool {
    let mut fasta_form = Vec::new();
    ids.iter()
        .any(|id| title_word_replaces(id, &mut fasta_form))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:222-225
/// Whether `GetSeqIdList` puts the title's first word in the place of `id`: a `general` id
/// whose FASTA form holds `gnl|BL_ORD_ID`, or an id whose FASTA form holds `lcl|Subject_`.
/// `fasta_form` holds the FASTA form afterwards (its earlier bytes are dropped).
fn title_word_replaces(id: &ParsedSeqId, fasta_form: &mut Vec<u8>) -> bool {
    fasta_form.clear();
    fasta(id, fasta_form);
    (matches!(id, ParsedSeqId::General(_)) && contains(fasta_form, b"gnl|BL_ORD_ID"))
        || contains(fasta_form, b"lcl|Subject_")
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2417-2437
// `seqID` is the `WorstRank`-best id of the definition line, `gi` its first GI, `label`
// `CAlignFormatUtil::GetLabel` of `seqID` with `CSeq_id::eContent` (the enum is the `bool`
// parameter `with_version`: true) (showalign.cpp:2205-2209). `m_UseLongSeqIds` is the
// `[BLAST] LONG_SEQID` registry value, false by default.
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2262-2267, 2308-2345
// A Bioseq without Blast-def-lines (`bdl.empty()`: a `-subject` record, or a query that the
// scope finds in a subject's place, that holds no binary definition lines) is written by its
// own branch, from the `WorstRank`-best id of its Seq-ids and their first GI (filled by
// `x_FillAlnDispParams` from the Bioseq handle, showalign.cpp:2262-2267), whose test is
// `!((A) || B)`: it leaves out an id whose FASTA form holds `gnl|BL_ORD_ID` or `lcl|Subject_`,
// where the database branch's `!(A) || B` (showalign.cpp:2421-2422) writes a `lcl|Subject_`
// label.
/// The id that an outfmt 0 alignment block prints for `defline` (after `>` or ` `, before
/// ` <title>`; `CDisplaySeqalign::x_PrintDefLine`): `gi|N|` and the FASTA form with
/// `-show_gis` and a GI, else the bare id (a local id as its label). `record`: `defline` is the
/// one line of a Bioseq without Blast-def-lines (`ParsedSubject::heading_of_bioseq`: a request
/// Bioseq that holds no binary definition lines), whose id NCBI leaves out where it holds
/// `gnl|BL_ORD_ID` or `lcl|Subject_` (a database sequence's, or a request Bioseq's that holds
/// binary definition lines, only where it holds `gnl|BL_ORD_ID` and not `lcl|Subject_`);
/// `gi|N|` stays.
pub fn alignment_line_id(defline: &BlastDefline, show_gis: bool, record: bool, out: &mut Vec<u8>) {
    let Some(id) = defline.display_id() else {
        return;
    };
    let gi = defline.gi();
    if show_gis && gi > 0 && id.gi().is_none() {
        out.extend_from_slice(b"gi|");
        number(out, gi);
        out.push(b'|');
    }
    let mut fasta_form = Vec::new();
    fasta(id, &mut fasta_form);
    let (ord_id, subject) = (
        contains(&fasta_form, b"gnl|BL_ORD_ID"),
        contains(&fasta_form, b"lcl|Subject_"),
    );
    let shown = if record {
        !(ord_id || subject)
    } else {
        !ord_id || subject
    };
    if shown {
        if fasta_form.starts_with(b"lcl|") {
            format_label(id, true, out);
        } else if show_gis && gi > 0 {
            out.extend_from_slice(&fasta_form);
        } else {
            bare(id, out);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:886-913
// `sdl->id` and `sdl->gi` are the id and GI of `GetDisplayIds` (`display_defline`; the GI
// is 0 unless the definition line holds the Seq-align id).
/// The start of an outfmt 0 description line (`CShowBlastDefline`, text mode): `gi|N|` with
/// `-show_gis` and a GI, then the id (`GetBareId` and a space; the FASTA form with `-show_gis`
/// unless the id is the GI; a local id without `lcl|`). Returns whether `gi|N|` was written:
/// NCBI then puts two spaces before the title.
pub fn description_id(id: &ParsedSeqId, gi: i64, show_gis: bool, out: &mut Vec<u8>) -> bool {
    let wrote_gi = show_gis && gi > 0;
    if wrote_gi {
        out.extend_from_slice(b"gi|");
        number(out, gi);
        out.push(b'|');
    }
    let mut fasta_form = Vec::new();
    fasta(id, &mut fasta_form);
    if !(contains(&fasta_form, b"gnl|BL_ORD_ID") || contains(&fasta_form, b"lcl|Subject_")) {
        let mut id_str = Vec::new();
        if show_gis && id.gi().is_none() {
            id_str.extend_from_slice(&fasta_form);
        } else {
            bare(id, &mut id_str);
            id_str.push(b' ');
        }
        if id_str.starts_with(b"lcl|") {
            out.extend_from_slice(&fasta_form[4..]);
        } else {
            out.extend_from_slice(&id_str);
        }
    }
    wrote_gi
}

fn contains(haystack: &[u8], needle: &[u8]) -> bool {
    haystack
        .windows(needle.len())
        .any(|window| window == needle)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1343
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:2898-2916
// `TruncateSpaces_Unsafe` (`eTrunc_Both`) is `ncbi_str::truncate_spaces`; `SetStrOrId` gives
// an integer tag for a label that reads as one, which `compare` treats as the same tag.
/// The local id of the content label of `target`, by which `GetBioseq` takes a definition line
/// for the target's as well (`DeflineSet::bioseq_defline`).
fn local_form(target: &ParsedSeqId) -> ParsedSeqId {
    let mut label = Vec::new();
    content(target, true, &mut label);
    let acc = crate::ncbi_str::truncate_spaces(&label);
    ParsedSeqId::Local(ObjectId::Str(acc.to_vec()))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1359
/// [`DeflineSet::bioseq_defline`] of the definition lines `deflines` for many targets (every id
/// of a sequence that the data loader registers): the same line as its scan gives, found by the
/// ids' keys ([`MatchIndex`]), so a sequence of many lines is not scanned for each of its ids.
pub(crate) struct BioseqLines<'a> {
    deflines: &'a [BlastDefline],
    /// The lines under the keys of their ids; none for a single line.
    index: Option<MatchIndex>,
    /// Whether a line holds a local id, the only ids that a [`local_form`] matches.
    local: bool,
}

impl<'a> BioseqLines<'a> {
    pub(crate) fn new(deflines: &'a [BlastDefline]) -> Self {
        let index = (deflines.len() > 1).then(|| {
            let mut index = MatchIndex::with_capacity(deflines.len());
            for (line, defline) in deflines.iter().enumerate() {
                for id in &defline.ids {
                    index.add(id, line);
                }
            }
            index
        });
        let local = deflines
            .iter()
            .flat_map(|defline| &defline.ids)
            .any(|id| matches!(id, ParsedSeqId::Local(_)));
        BioseqLines {
            deflines,
            index,
            local,
        }
    }

    /// The first line that holds `id` itself (`s_SeqDB_SeqIdIn`).
    fn holding(&self, id: &ParsedSeqId) -> Option<usize> {
        let holds = |line: usize| seqid_in(&self.deflines[line].ids, id);
        match &self.index {
            Some(index) => index.first(id, holds),
            None => (0..self.deflines.len()).find(|&line| holds(line)),
        }
    }

    /// [`DeflineSet::bioseq_defline`] of `target`.
    pub(crate) fn of(&self, target: &ParsedSeqId) -> Option<usize> {
        let own = self.holding(target);
        if own == Some(0) || !self.local {
            return own;
        }
        let local = self.holding(&local_form(target));
        [own, local].into_iter().flatten().min()
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1031-1052
/// Whether each Seq-id of the definition lines `deflines` is held by its own line alone, so that
/// [`BioseqLines::of`] of it is that line and needs no index: no line has two ids that `compare`
/// may compare (the first of them answers for both, `seqid_in`), every id has its usual form
/// ([`usual_form`]), and no two have one [`scope_keys`] key (`keys`: those of all the ids; asked
/// only where the rest holds). It holds for nearly every sequence of a database; where it does
/// not, a line may still hold its ids alone.
pub(crate) fn held_by_own_lines(
    deflines: &[BlastDefline],
    mut keys: impl Iterator<Item = u64>,
) -> bool {
    for defline in deflines {
        let mut classes = 0u32;
        for id in &defline.ids {
            // Bit 0: the ids compared across alternatives (the alternative 0, a local id, has no
            // usual form).
            let class = match compared_across(id) {
                true => 1,
                false => 1 << id.alternative(),
            };
            if classes & class != 0 || !usual_form(id) {
                return false;
            }
            classes |= class;
        }
    }
    let mut seen = rustc_hash::FxHashSet::default();
    deflines.len() < 2 || keys.all(|key| seen.insert(key))
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Textseq_id.cpp:141-156
// NCBI reference (598d8ae6): c++/src/objects/seqloc/PDB_seq_id.cpp:53-67, 163-184
/// Whether `id` has the form that NCBI's databases give an id of its alternative, in which two ids
/// that `compare` finds the same have one [`scope_keys`] key: an accession with a version, a PIR
/// or PRF name alone, a PDB chain as `SetChainIdentifiers` sets it (`chain` where `chain-id` is
/// one character) without a date, which is also the Seq-id of its handle
/// (`mask_handle::pdb_handle_seq_id`). No local id has it, which the label of an id of another
/// alternative can match ([`local_form`]).
fn usual_form(id: &ParsedSeqId) -> bool {
    match id {
        ParsedSeqId::Local(_) => false,
        ParsedSeqId::Pdb(pdb) => {
            let chain = match pdb.chain_id.as_deref() {
                Some(&[chain]) if chain.is_ascii() => Some(i32::from(chain)),
                Some([_]) | None => return false,
                Some(_) => None,
            };
            pdb.chain == chain && pdb.rel.is_none()
        }
        ParsedSeqId::Pir(text) | ParsedSeqId::Prf(text) => {
            text.accession.is_none() && text.version.is_none() && text.release.is_none()
        }
        _ => id
            .textseq()
            .is_none_or(|text| text.accession.is_some() && text.version.is_some()),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1031-1052
/// `s_SeqDB_SeqIdIn`: whether the first id of `ids` that is comparable with `target` matches.
fn seqid_in(ids: &[ParsedSeqId], target: &ParsedSeqId) -> bool {
    for id in ids {
        match compare(id, target) {
            Sic::Yes => return true,
            Sic::No => return false,
            Sic::Diff => {}
        }
    }
    false
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:392-482
/// `CSeq_id::Compare`.
pub fn compare(a: &ParsedSeqId, b: &ParsedSeqId) -> Sic {
    let yes_no = |matches: bool| if matches { Sic::Yes } else { Sic::No };
    if a.alternative() != b.alternative() {
        if !compared_across(a) || !compared_across(b) {
            return Sic::Diff;
        }
        return yes_no(textseq_match(a.textseq().unwrap(), b.textseq().unwrap()));
    }
    match (a, b) {
        (ParsedSeqId::Local(x), ParsedSeqId::Local(y)) => yes_no(object_id_match(x, y)),
        (ParsedSeqId::Gibbsq(x), ParsedSeqId::Gibbsq(y))
        | (ParsedSeqId::Gibbmt(x), ParsedSeqId::Gibbmt(y)) => yes_no(x == y),
        (ParsedSeqId::Giim(x), ParsedSeqId::Giim(y)) => yes_no(x.id == y.id),
        (ParsedSeqId::Patent(x), ParsedSeqId::Patent(y)) => yes_no(patent_match(x, y)),
        (ParsedSeqId::General(x), ParsedSeqId::General(y)) => {
            if dbtag_match(x, y) {
                Sic::Yes
            } else if !x.db.eq_ignore_ascii_case(&y.db) {
                Sic::Diff
            } else {
                Sic::No
            }
        }
        (ParsedSeqId::Gi(x), ParsedSeqId::Gi(y)) => yes_no(x == y),
        (ParsedSeqId::Pdb(x), ParsedSeqId::Pdb(y)) => yes_no(pdb_match(x, y)),
        _ => yes_no(textseq_match(a.textseq().unwrap(), b.textseq().unwrap())),
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:392-482
/// Whether `compare` compares the text Seq-id `id` with those of other alternatives
/// (`CSeq_id::Compare`'s alternatives whose Textseq-ids `Match` across): of the others, an id is
/// compared with ids of its own alternative alone (`Sic::Diff` across).
#[inline]
fn compared_across(id: &ParsedSeqId) -> bool {
    matches!(
        id,
        ParsedSeqId::Genbank(_)
            | ParsedSeqId::Embl(_)
            | ParsedSeqId::Ddbj(_)
            | ParsedSeqId::Tpg(_)
            | ParsedSeqId::Tpe(_)
            | ParsedSeqId::Tpd(_)
            | ParsedSeqId::Gpipe(_)
            | ParsedSeqId::NamedAnnotTrack(_)
    )
}

// No NCBI counterpart: a necessary condition of `compare`'s `Yes`, to find the sequences of a
// database that can be taken for one where a report joins following hits.
/// Adds to `keys` the keys of `id`: two ids that `compare` finds the same (`Sic::Yes`) share at
/// least one key, so ids that share none never do (ids that share one need not). A text Seq-id
/// has its accession and its name in upper case, whatever its alternative (a superset of the
/// alternatives `compare` compares across); a `pdb` id its molecule; the other alternatives their
/// alternative and their value, an object id as its number or its string in upper case
/// (`object_id_match`). The keys are 64-bit hashes of those values.
pub fn match_keys(id: &ParsedSeqId, keys: &mut Vec<u64>) {
    match_keys_with(id, |key| keys.push(key));
}

/// Calls `emit` for each key of [`match_keys`] without allocating a `Vec`.
fn match_keys_with(id: &ParsedSeqId, mut emit: impl FnMut(u64)) {
    match_key_values(id, |parts, _| emit(parts_key(parts)));
}

/// The key of the values `parts`: the hash of the slice of them (`Hash`, each length before its
/// bytes), which the hasher takes in one write where they fit in a buffer.
fn parts_key(parts: &[&[u8]]) -> u64 {
    use std::hash::{Hash, Hasher};
    const LENGTH: usize = size_of::<usize>();
    let mut hasher = std::hash::DefaultHasher::new();
    let mut buf = [0; 2 * KEY_PART];
    let bytes = parts.iter().map(|part| LENGTH + part.len()).sum::<usize>() + LENGTH;
    match buf.get_mut(..bytes) {
        Some(buf) => {
            let (count, mut rest) = buf.split_at_mut(LENGTH);
            count.copy_from_slice(&parts.len().to_ne_bytes());
            for part in parts {
                let (length, after) = rest.split_at_mut(LENGTH);
                length.copy_from_slice(&part.len().to_ne_bytes());
                let (value, after) = after.split_at_mut(part.len());
                value.copy_from_slice(part);
                rest = after;
            }
            hasher.write(buf);
        }
        None => parts.hash(&mut hasher),
    }
    hasher.finish()
}

/// Calls `emit` for each key of [`match_keys`] as the hasher `H` hashes its values: keys that a
/// caller compares with keys of the same `H` alone can take a hasher faster than
/// [`match_keys`]'s, which other key sets share (`scope_keys`).
pub(crate) fn match_keys_hashed<H: std::hash::Hasher + Default>(
    id: &ParsedSeqId,
    mut emit: impl FnMut(u64),
) {
    use std::hash::Hash;
    match_key_values(id, |parts, _| {
        let mut hasher = H::default();
        parts.hash(&mut hasher);
        emit(hasher.finish());
    });
}

/// What `compare` checks of two ids beyond the values of a [`match_keys`] key that they share
/// ([`match_key_values`]), which [`MatchIndex`] keys as well.
#[derive(Clone, Copy, Default)]
struct KeyFields<'a> {
    /// A value that the two ids have equal (0: none): a text Seq-id's alternative where `compare`
    /// compares it with its own alternative alone (`compared_across`), a patent's kind of number
    /// (`patent_match`).
    exact: u8,
    /// Of a name key: whether its id has an accession (`textseq_match` compares the names where
    /// one of the two ids has none).
    accession: Option<bool>,
    /// The fields that `compare` checks where both ids have them (a text Seq-id's version, a PDB
    /// id's `chain` and `chain-id`; `textseq_match`, `pdb_match`).
    optional: [Option<OptionalField<'a>>; 2],
}

/// A field of [`KeyFields::optional`] as its id has it.
#[derive(Clone, Copy)]
enum OptionalField<'a> {
    Int(Option<i32>),
    Bytes(Option<&'a [u8]>),
}

/// Calls `key` for each key of [`match_keys`] with the values it hashes and the fields of `id`
/// that `compare` checks beyond them ([`KeyFields`]).
fn match_key_values(id: &ParsedSeqId, mut key: impl FnMut(&[&[u8]], KeyFields<'_>)) {
    let (mut first, mut second) = ([0; KEY_PART], [0; KEY_PART]);
    let plain = KeyFields::default();
    match id {
        ParsedSeqId::Local(tag) => key(&[b"local", &tag_part(tag, &mut first)], plain),
        ParsedSeqId::Gibbsq(number) => key(&[b"gibbsq", &number.to_le_bytes()], plain),
        ParsedSeqId::Gibbmt(number) => key(&[b"gibbmt", &number.to_le_bytes()], plain),
        ParsedSeqId::Giim(giim) => key(&[b"giim", &giim.id.to_le_bytes()], plain),
        ParsedSeqId::Patent(patent) => {
            let (number, kind) = match &patent.cit.id {
                PatentNumber::Number(number) => (number, 1),
                PatentNumber::AppNumber(number) => (number, 2),
            };
            key(
                &[
                    b"patent",
                    &patent.seqid.to_le_bytes(),
                    &upper_part(&patent.cit.country, &mut first),
                    &upper_part(number, &mut second),
                ],
                KeyFields {
                    exact: kind,
                    ..plain
                },
            )
        }
        ParsedSeqId::General(dbtag) => key(
            &[
                b"general",
                &upper_part(&dbtag.db, &mut first),
                &tag_part(&dbtag.tag, &mut second),
            ],
            plain,
        ),
        ParsedSeqId::Gi(gi) => key(&[b"gi", &gi.to_le_bytes()], plain),
        ParsedSeqId::Pdb(pdb) => key(
            &[b"pdb", &pdb.mol],
            KeyFields {
                optional: [
                    Some(OptionalField::Int(pdb.chain)),
                    Some(OptionalField::Bytes(pdb.chain_id.as_deref())),
                ],
                ..plain
            },
        ),
        _ => {
            let text = id
                .textseq()
                .expect("the other alternatives are text Seq-ids");
            let fields = KeyFields {
                exact: if compared_across(id) {
                    0
                } else {
                    id.alternative()
                },
                optional: [Some(OptionalField::Int(text.version)), None],
                ..plain
            };
            if let Some(accession) = &text.accession {
                key(&[b"accession", &upper_part(accession, &mut first)], fields);
            }
            if let Some(name) = &text.name {
                let accession = Some(text.accession.is_some());
                let fields = KeyFields {
                    accession,
                    ..fields
                };
                key(&[b"name", &upper_part(name, &mut first)], fields);
            }
        }
    }
}

// No NCBI counterpart: NCBI scans its lists of Seq-ids for the first that `CSeq_id::Match`es an id
// (a scope's Bioseqs, the queries of a report); LOSAT asks the ids of a list that it can match.
/// The entries of a list (by their index in it, added in order) under keys of their Seq-ids, for
/// the first entry whose Seq-id `compare` finds the same as an id (`Sic::Yes`): two ids that
/// `compare` finds the same share a key, so [`MatchIndex::first`] tests the entries of the id's
/// keys alone, each key's in order, and finds the entry that a scan of the whole list in order
/// finds. A key is a [`match_keys`] key with [`KeyFields::exact`] (its base,
/// [`MatchIndex::parts`]): its first entry is kept under it alone (`firsts`), and a lookup tests
/// it (`compare` checks the rest, as a version), so a list of distinct ids is kept and looked up
/// under one key per [`match_keys`] key. The entries after a key's first are kept under the key
/// with what `compare` checks beyond it (`others`, [`PartKeys`]), so a lookup tests those that
/// match the id alone (but for a collision of their tags, [`MatchIndex::tag`]): a field that
/// `compare` checks only where both ids have it (a version, a PDB chain) keys an entry under its
/// value (or none) and under any value, and a looked-up id under its value and none where it has
/// one, else under any value; a name key keys an entry under whether its id has an accession, and
/// an id with an accession looks up the names of entries without one alone. A lookup thus tests,
/// of each of its keys, the first entry and the others that match the id, not every version of
/// an accession or chain of a PDB molecule. An id without a key (a text Seq-id with neither an
/// accession nor a name, which `compare` finds the same as no id) finds none, as the scan does.
#[derive(Default)]
pub(crate) struct MatchIndex {
    /// Each key's first entry, by the tag of the key's base, with [`MatchIndex::MORE`] set where
    /// the key has more entries (`others`).
    firsts: rustc_hash::FxHashMap<u32, u32>,
    /// The entries after the first of each key, under the key with what `compare` checks beyond
    /// its base ([`PartKeys::of`]).
    others: Chains,
}

/// Entries under keys, each key's in the order added ([`MatchIndex`]'s entries after the first of
/// a key).
#[derive(Default)]
struct Chains {
    /// Each key's chain, by the key's tag ([`MatchIndex::tag`]): the key's one entry with
    /// [`Chains::ONE`] set, or its last node (`nodes`) where it has two or more.
    chains: rustc_hash::FxHashMap<u32, u32>,
    /// The entries of the keys of two or more entries, each under one of its keys: the entry and
    /// the key's next node, a ring (after the key's last node its first).
    nodes: Vec<(u32, u32)>,
}

/// What a [`MatchIndex`] key adds of a [`KeyFields`] part beyond the hash of its values
/// ([`MatchIndex::parts`]): a word of each field, made once for both the entry's keys and the
/// lookup's ([`PartKeys::of`]).
#[derive(Clone, Copy)]
struct FieldWords {
    /// Of a name key: whether its id has an accession.
    accession: Option<bool>,
    /// Of each optional field: its value's word ([`FieldWords::ABSENT`]: the id lacks it; 0: not
    /// one of the key's parts).
    optional: [u64; 2],
}

impl FieldWords {
    /// The word of an optional field that its id lacks.
    const ABSENT: u64 = 1;
    /// The word of an optional field of any value (an entry's key for ids that lack the field).
    const ANY: u64 = 2;
    /// The word of a name key's id without an accession (with one: the next word).
    const NO_ACCESSION: u64 = 4;

    /// The words of the fields `fields`: an integer's its value beside a mark, bytes' their hash
    /// with the high bit set (a value's word is neither 0, [`FieldWords::ABSENT`] nor
    /// [`FieldWords::ANY`]; two values of one word are a collision, as two keys of one hash).
    #[inline]
    fn of(fields: &KeyFields<'_>) -> Self {
        use std::hash::{Hash, Hasher};
        let word = |field: Option<OptionalField<'_>>| match field {
            None => 0,
            Some(OptionalField::Int(None) | OptionalField::Bytes(None)) => Self::ABSENT,
            Some(OptionalField::Int(Some(value))) => (3 << 32) | u64::from(value as u32),
            Some(OptionalField::Bytes(Some(bytes))) => {
                let mut hasher = rustc_hash::FxHasher::default();
                bytes.hash(&mut hasher);
                hasher.finish() | (1 << 63)
            }
        };
        FieldWords {
            accession: fields.accession,
            optional: [word(fields.optional[0]), word(fields.optional[1])],
        }
    }

    /// The words that a key takes of the optional field of word `own` as an entry's key (its
    /// value or none, and any value) or a lookup's (`lookup`: its value and none where it has
    /// one, else any value), and their number: none where the field is not one of the key's
    /// parts (`own` 0).
    fn optional_choices(own: u64, lookup: bool) -> ([u64; 2], usize) {
        match (own, lookup) {
            (0, _) => ([0, 0], 0),
            (own, false) => ([own, Self::ANY], 2),
            (Self::ABSENT, true) => ([Self::ANY, 0], 1),
            (own, true) => ([own, Self::ABSENT], 2),
        }
    }

    /// The words that a name key takes of whether its id has an accession, and their number: an
    /// entry's its own; a lookup of an id with one reads the names of ids without one alone (two
    /// accessions are compared where both ids have one), of an id without one both. None for the
    /// other keys.
    fn accession_choices(accession: Option<bool>, lookup: bool) -> ([u64; 2], usize) {
        match (accession, lookup) {
            (None, _) => ([0, 0], 0),
            (Some(has), false) => ([Self::NO_ACCESSION + u64::from(has), 0], 1),
            (Some(true), true) => ([Self::NO_ACCESSION, 0], 1),
            (Some(false), true) => ([Self::NO_ACCESSION, Self::NO_ACCESSION + 1], 2),
        }
    }
}

/// The keys of a part of [`MatchIndex::parts`] as an entry's or as those that a lookup reads:
/// at most four (a name key's two accession choices by its version's two, a PDB id's two choices
/// of each of its two fields; no key has all three fields).
#[derive(Clone, Copy)]
struct PartKeys {
    keys: [u64; 4],
    count: usize,
}

impl PartKeys {
    /// The keys of the part of the hasher `base` and the words `words` as an entry's (`lookup`
    /// false) or as those that a lookup reads ([`MatchIndex`]): `base` with one word of each
    /// field that is one of the key's parts, each of the field's choices
    /// ([`FieldWords::accession_choices`], [`FieldWords::optional_choices`]); `base`'s alone
    /// where no field is one of the key's parts (the key of most kinds of Seq-id).
    #[inline]
    fn of(base: &rustc_hash::FxHasher, words: FieldWords, lookup: bool) -> Self {
        use std::hash::Hasher;
        if words.accession.is_none() && words.optional == [0, 0] {
            return PartKeys {
                keys: [base.finish(), 0, 0, 0],
                count: 1,
            };
        }
        let mut states = [base.clone(), base.clone(), base.clone(), base.clone()];
        let mut count = 1;
        for (choice, choices) in [
            FieldWords::accession_choices(words.accession, lookup),
            FieldWords::optional_choices(words.optional[0], lookup),
            FieldWords::optional_choices(words.optional[1], lookup),
        ] {
            if choices == 2 {
                for at in 0..count {
                    let mut other = states[at].clone();
                    other.write_u64(choice[1]);
                    states[count + at] = other;
                }
            }
            if choices != 0 {
                for state in &mut states[..count] {
                    state.write_u64(choice[0]);
                }
            }
            count *= choices.max(1);
        }
        let mut keys = [0; 4];
        for (key, state) in keys.iter_mut().zip(&states[..count]) {
            *key = state.finish();
        }
        PartKeys { keys, count }
    }

    /// The keys.
    fn keys(&self) -> &[u64] {
        &self.keys[..self.count]
    }
}

impl MatchIndex {
    /// An index for `entries` entries of one key each (more keys grow it; the entries after the
    /// first of a key are kept apart, [`MatchIndex`]'s `others`).
    pub(crate) fn with_capacity(entries: usize) -> Self {
        MatchIndex {
            firsts: rustc_hash::FxHashMap::with_capacity_and_hasher(entries, Default::default()),
            others: Chains::default(),
        }
    }

    /// Calls `part` for each [`match_key_values`] key of `id` with a hasher of its values and of
    /// [`KeyFields::exact`] (the key's base) and the fields that [`PartKeys::of`] keys beyond them
    /// ([`FieldWords::of`]).
    fn parts(id: &ParsedSeqId, mut part: impl FnMut(&rustc_hash::FxHasher, &KeyFields<'_>)) {
        use std::hash::{Hash, Hasher};
        match_key_values(id, |parts, fields| {
            let mut hasher = rustc_hash::FxHasher::default();
            parts.hash(&mut hasher);
            if fields.exact != 0 {
                hasher.write_u8(fields.exact);
            }
            part(&hasher, &fields);
        });
    }

    /// Adds the entry `entry` under the keys of its Seq-id `id`. Entries are added in increasing
    /// order; an entry may be added under several Seq-ids (the ids of one Bioseq), and under a key
    /// that two of them share once.
    pub(crate) fn add(&mut self, id: &ParsedSeqId, entry: usize) {
        let MatchIndex { firsts, others } = self;
        let entry = Self::small(entry);
        Self::parts(id, |base, fields| {
            Self::add_part(firsts, others, base, || FieldWords::of(fields), entry);
        });
    }

    /// Adds the entry `entry` under the key of base `base` whose fields beyond it have the words
    /// that `words` gives ([`MatchIndex::add`]): as the key's first, or after it under the key
    /// with those fields ([`PartKeys::of`]).
    fn add_part(
        firsts: &mut rustc_hash::FxHashMap<u32, u32>,
        others: &mut Chains,
        base: &rustc_hash::FxHasher,
        words: impl FnOnce() -> FieldWords,
        entry: u32,
    ) {
        if Self::take_first(firsts, base, entry).is_some() {
            for &key in PartKeys::of(base, words(), false).keys() {
                others.insert(key, entry);
            }
        }
    }

    /// The 32 bits of the key `key` under which its entries are kept: keys of one tag share a
    /// first entry and a chain (entries added in order, so its ring stays in order), whose entries
    /// `matches` tests, so a collision of two tags tests more entries and finds the same least
    /// entry.
    fn tag(key: u64) -> u32 {
        (key ^ (key >> 32)) as u32
    }

    /// The mark of a key's first entry ([`MatchIndex::firsts`]) where the key has more.
    const MORE: u32 = 1 << 31;

    /// Takes the entry `entry` as the first of the key of base `base` where the key has none, and
    /// gives the key's first entry where it is another entry, which `entry` comes after
    /// ([`MatchIndex::MORE`] set): `None` where `entry` is the key's first (taken now, or under
    /// another Seq-id of its entry before).
    fn take_first(
        firsts: &mut rustc_hash::FxHashMap<u32, u32>,
        base: &rustc_hash::FxHasher,
        entry: u32,
    ) -> Option<usize> {
        use std::hash::Hasher;
        match firsts.entry(Self::tag(base.finish())) {
            std::collections::hash_map::Entry::Vacant(first) => {
                first.insert(entry);
                None
            }
            std::collections::hash_map::Entry::Occupied(mut first) => {
                let first = first.get_mut();
                if *first & !Self::MORE == entry {
                    return None;
                }
                debug_assert!(*first & !Self::MORE < entry, "entries are added in order");
                *first |= Self::MORE;
                Some((*first & !Self::MORE) as usize)
            }
        }
    }

    /// An entry or a node as a `u32` below 2^31 ([`MatchIndex::MORE`], [`Chains::ONE`]): entry
    /// 2^31 is in a list of over 2^31 items that the caller holds (8 bytes or more each, so over
    /// 16 GiB, past wasm32's 4 GiB memory), and 2^31 nodes are 16 GiB made from 2^29 Seq-ids or
    /// more (an id has at most four keys, a node per key added).
    fn small(n: usize) -> u32 {
        u32::try_from(n)
            .ok()
            .filter(|&n| n < Self::MORE)
            .expect("a MatchIndex holds fewer than 2^31 entries and nodes")
    }

    /// The least entry for which `matches` holds, where `matches` holds only for entries whose
    /// Seq-id `compare` finds the same as `id` (the test of a scan of the list for the first such
    /// entry, with any condition of its own): of each of `id`'s keys, its first entry is tested,
    /// then where it does not match, the others that can match, in order up to the first that
    /// matches or one not below the least found.
    pub(crate) fn first(
        &self,
        id: &ParsedSeqId,
        mut matches: impl FnMut(usize) -> bool,
    ) -> Option<usize> {
        // No entry: none, as a scan of an empty list finds (`id`'s keys are not hashed).
        if self.firsts.is_empty() {
            return None;
        }
        let mut least: Option<usize> = None;
        Self::parts(id, |base, fields| {
            self.first_under(base, || FieldWords::of(fields), &mut least, &mut matches);
        });
        least
    }

    /// Tests the entries of the key of base `base` whose fields beyond it have the words that
    /// `words` gives ([`MatchIndex::first`]): its first entry where it is below `least`, and where
    /// that does not match and the key has more, the entries of the keys with those fields that
    /// a lookup reads ([`PartKeys::of`]) up to the first that matches, which becomes `least`, or
    /// one not below `least`.
    fn first_under(
        &self,
        base: &rustc_hash::FxHasher,
        words: impl FnOnce() -> FieldWords,
        least: &mut Option<usize>,
        matches: &mut impl FnMut(usize) -> bool,
    ) {
        use std::hash::Hasher;
        let Some(&first) = self.firsts.get(&Self::tag(base.finish())) else {
            return;
        };
        let entry = (first & !Self::MORE) as usize;
        // The key's other entries come after its first.
        if least.is_some_and(|least| least <= entry) {
            return;
        }
        if matches(entry) {
            *least = Some(entry);
        } else if first & Self::MORE != 0 {
            for &key in PartKeys::of(base, words(), true).keys() {
                self.others.walk(key, least, matches);
            }
        }
    }

    /// [`MatchIndex::add`] of the entry `entry` under `id`, then [`MatchIndex::first`] of `id`
    /// while `entry` is the last entry, where `matches` holds for `entry` (a list whose entry
    /// looks its own Seq-id up, which `compare` finds the same as itself): the least entry before
    /// `entry` for which `matches` holds, else `entry` where `id` has a key, else `None` (an id
    /// without a key, which `compare` finds the same as no id). One pass over `id`'s keys: their
    /// values are hashed once for both; a key without entries takes `entry` as its first, with
    /// none to test; a key with entries has its first tested and keeps `entry` after it, where a
    /// key with fields that the lookup reads and the entry takes is probed once (its entries
    /// tested, then `entry` added: the order of the keys does not change the least entry, and
    /// `entry` matches).
    pub(crate) fn add_first(
        &mut self,
        id: &ParsedSeqId,
        entry: usize,
        mut matches: impl FnMut(usize) -> bool,
    ) -> Option<usize> {
        let MatchIndex { firsts, others } = self;
        let mut least: Option<usize> = None;
        let mut keyed = false;
        let small = Self::small(entry);
        Self::parts(id, |base, fields| {
            keyed = true;
            let Some(first) = Self::take_first(firsts, base, small) else {
                return;
            };
            if least.is_none_or(|least| first < least) && matches(first) {
                least = Some(first);
            }
            let words = FieldWords::of(fields);
            let (lookup, own) = (
                PartKeys::of(base, words, true),
                PartKeys::of(base, words, false),
            );
            for &key in lookup.keys() {
                if !own.keys().contains(&key) {
                    others.walk(key, &mut least, &mut matches);
                }
            }
            for &key in own.keys() {
                let walk = lookup.keys().contains(&key);
                others.walk_then_insert(key, small, walk, &mut least, &mut matches);
            }
        });
        least.or(keyed.then_some(entry))
    }

    /// [`MatchIndex::first`] of `id`, and where it finds none, [`MatchIndex::add`] of the entry
    /// `entry` (above every entry added) under `id`: one pass over `id`'s keys, whose values are
    /// hashed once for both.
    pub(crate) fn first_or_add(
        &mut self,
        id: &ParsedSeqId,
        entry: usize,
        mut matches: impl FnMut(usize) -> bool,
    ) -> Option<usize> {
        let mut least: Option<usize> = None;
        // An id's keys ([`match_key_values`]): a text Seq-id's of its accession and its name, one
        // of the others.
        let mut parts: [Option<(rustc_hash::FxHasher, FieldWords)>; 2] = [None, None];
        let mut count = 0;
        Self::parts(id, |base, fields| {
            let words = FieldWords::of(fields);
            self.first_under(base, || words, &mut least, &mut matches);
            parts[count] = Some((base.clone(), words));
            count += 1;
        });
        if least.is_none() {
            let MatchIndex { firsts, others } = self;
            let entry = Self::small(entry);
            for (base, words) in parts.iter().flatten() {
                Self::add_part(firsts, others, base, || *words, entry);
            }
        }
        least
    }
}

impl Chains {
    /// The mark of a chain ([`Chains::chains`]) that is its key's one entry.
    const ONE: u32 = 1 << 31;

    /// Adds the entry `entry` under the key `key`.
    fn insert(&mut self, key: u64, entry: u32) {
        self.walk_then_insert(key, entry, false, &mut None, &mut |_| false);
    }

    /// Adds the entry `entry` under the key `key`, where `walk` holds after testing the key's
    /// entries as [`Chains::walk`] does: one probe of the key for both.
    fn walk_then_insert(
        &mut self,
        key: u64,
        entry: u32,
        walk: bool,
        least: &mut Option<usize>,
        matches: &mut impl FnMut(usize) -> bool,
    ) {
        let Chains { chains, nodes } = self;
        match chains.entry(MatchIndex::tag(key)) {
            std::collections::hash_map::Entry::Vacant(chain) => {
                chain.insert(entry | Self::ONE);
            }
            std::collections::hash_map::Entry::Occupied(mut chain) => {
                let chain = chain.get_mut();
                if walk {
                    Self::walk_chain(nodes, *chain, least, matches);
                }
                let node = MatchIndex::small(nodes.len() + 1) - 1;
                if *chain & Self::ONE != 0 {
                    // The key's one entry and `entry`: a ring of two nodes, `entry`'s the last.
                    let first = *chain & !Self::ONE;
                    if first == entry {
                        return;
                    }
                    debug_assert!(first < entry, "entries are added in order");
                    nodes.extend([(first, node + 1), (entry, node)]);
                    *chain = node + 1;
                } else {
                    let at = *chain as usize;
                    if nodes[at].0 == entry {
                        return;
                    }
                    debug_assert!(nodes[at].0 < entry, "entries are added in order");
                    nodes.push((entry, nodes[at].1));
                    nodes[at].1 = node;
                    *chain = node;
                }
            }
        }
    }

    /// Tests the entries of the key `key` in order up to the first for which `matches` holds,
    /// which becomes `least`, or one not below `least` ([`MatchIndex::first`]).
    fn walk(&self, key: u64, least: &mut Option<usize>, matches: &mut impl FnMut(usize) -> bool) {
        if let Some(&chain) = self.chains.get(&MatchIndex::tag(key)) {
            Self::walk_chain(&self.nodes, chain, least, matches);
        }
    }

    /// [`Chains::walk`] of the key whose chain is `chain` ([`Chains::chains`]).
    fn walk_chain(
        nodes: &[(u32, u32)],
        chain: u32,
        least: &mut Option<usize>,
        matches: &mut impl FnMut(usize) -> bool,
    ) {
        if chain & Self::ONE != 0 {
            let entry = (chain & !Self::ONE) as usize;
            if least.is_none_or(|least| entry < least) && matches(entry) {
                *least = Some(entry);
            }
            return;
        }
        let last = chain;
        let mut node = nodes[last as usize].1;
        loop {
            let (entry, next) = nodes[node as usize];
            let entry = entry as usize;
            if least.is_some_and(|least| entry >= least) {
                break;
            }
            if matches(entry) {
                *least = Some(entry);
                break;
            }
            if node == last {
                break;
            }
            node = next;
        }
    }
}

/// The bytes of a key part that [`upper_part`] and [`tag_part`] make on the stack.
pub(crate) const KEY_PART: usize = 128;

/// `bytes` in upper case (`to_ascii_uppercase`) in `buf` where they fit, else on the heap: the
/// same bytes for the hashes of the keys that read them (`match_keys`, `scope_keys`,
/// `relation::version_keys`), without an allocation of their own for an id of common length.
pub(crate) fn upper_part<'b>(bytes: &[u8], buf: &'b mut [u8; KEY_PART]) -> Cow<'b, [u8]> {
    match buf.get_mut(..bytes.len()) {
        Some(upper) => {
            upper.copy_from_slice(bytes);
            upper.make_ascii_uppercase();
            Cow::Borrowed(upper)
        }
        None => Cow::Owned(bytes.to_ascii_uppercase()),
    }
}

/// The key part of an object id as `match_keys` takes it (`object_id_match`): `n` and its number,
/// or `s` and its string in upper case, in `buf` where it fits ([`upper_part`]).
fn tag_part<'b>(tag: &ObjectId, buf: &'b mut [u8; KEY_PART]) -> Cow<'b, [u8]> {
    use std::io::Write as _;
    if let Some(number) = object_id_number(tag) {
        let mut rest: &mut [u8] = &mut buf[..];
        write!(rest, "n{number}").expect("an i64 fits in a key part");
        let len = KEY_PART - rest.len();
        return Cow::Borrowed(&buf[..len]);
    }
    let ObjectId::Str(text) = tag else {
        unreachable!("an integer tag is a number")
    };
    match buf.get_mut(..text.len() + 1) {
        Some(part) => {
            part[0] = b's';
            part[1..].copy_from_slice(text);
            part[1..].make_ascii_uppercase();
            Cow::Borrowed(part)
        }
        None => Cow::Owned([b"s".as_slice(), &text.to_ascii_uppercase()].concat()),
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1502
// The handle of a text Seq-id with an accession is its accession and version in any alternative,
// in any case (probe of the DI-7 review: `NM_1.1` and `NM_1.2`, `NM_1` and `NM_1.1`, `pdb|1ABC|A`
// and `|B` are two sequences to NCBI's scope; `gb|X.1|` and `emb|X.1|`, `abc` and `ABC` are one). A
// PDB id is its handle (`mask_handle_key`: the normalized id, in which `chain` 321 is `chain` 65
// and `chain-id` "A"; RG-KB item 12).
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1064-1095 (`x_Equals`) and
// 1099-1130 (`x_FindStrInfo`)
// A name alone is found by its exact handle (`mask_handle_key`): its alternative (the same choice
// of the Seq-id), its name in any case and its version and release as set: `sp||NAMEA` (release
// "reviewed"), `tr||NAMEA` ("unreviewed") and `gb||NAMEA` (no release) are three handles (probe of
// line RG-X item X7-1w, relations R4nrel and R4ngb: NCBI BLAST+ 2.17.0 writes the database
// sequence's own record for each).
/// Adds to `keys` the keys of `id` as NCBI's scope finds a sequence by it: two ids that the scope
/// finds as one share a key. Other than `match_keys`, a version and a PDB chain tell ids apart, and
/// a name alone keeps its alternative, version and release.
pub fn scope_keys(id: &ParsedSeqId, keys: &mut Vec<u64>) {
    scope_keys_with(id, |key| keys.push(key));
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1502
/// Calls `emit` for each key of [`scope_keys`] without allocating a `Vec` (at most one key).
pub(crate) fn scope_keys_with(id: &ParsedSeqId, mut emit: impl FnMut(u64)) {
    let mut key = |parts: &[&[u8]]| emit(parts_key(parts));
    if let ParsedSeqId::Pdb(_) = id {
        crate::seqid::mask_handle::with_handle_key(id, |handle| key(&[b"pdb", handle]));
    } else if let Some(text) = id.textseq() {
        let version = text.version.map(i32::to_le_bytes);
        let version: &[u8] = version.as_ref().map_or(&[], |bytes| bytes);
        let mut buf = [0; KEY_PART];
        match (&text.accession, &text.name) {
            (Some(accession), _) => {
                key(&[b"accession", &upper_part(accession, &mut buf), version]);
            }
            // The exact handle of `mask_handle_key` (`x_FindStrInfo`, the plain key).
            (None, Some(_)) => {
                crate::seqid::mask_handle::with_handle_key(id, |handle| key(&[b"name", handle]));
            }
            (None, None) => {}
        }
    } else {
        match_keys_with(id, emit);
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1064-1095
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1713-1719
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1141-1148 (`FindInfo`; the
// packed key of an accession, `ParseAcc` at 825-880, holds its prefix without case, its digits
// and its version, not the alternative)
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.hpp:767-768 (`CSeq_id_Local_Tree`),
// 920-925 (`CSeq_id_General_Tree`) and 999-1008 (`CSeq_id_Patent_Tree`)
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3467-3481 (the PDB tree's key;
// `CSeq_id_PDB_Info::Normalize` upper-cases the molecule after its first letter and sets
// `chain_id` from `chain`, then the tree compares the normalized ids, `Equals`)
// No NCBI counterpart: LOSAT's sets of `CSeq_id_Handle` (psiblast's inclusion sets and the rows
// of its PSSM, `algorithm::psiblast::rounds::SetKey`) take two ids for one where they are equal
// (`ParsedSeqId`'s `Eq`, which the handle of each id follows, but for a `giim` id, which those
// sets refuse) and refuse two other ids that share this key, where the handles can be one or two.
/// Adds to `out` the key of `id` that every id which NCBI's `CSeq_id_Handle` takes for the same
/// sequence shares: a text Seq-id's accession and name in upper case, its version and release,
/// with GenBank, EMBL and DDBJ as one alternative (their tree; an accession that packs is one
/// handle in the three); a local id's tag and a `general` id's database and tag as `match_keys`
/// takes them (a number, or a string in upper case); a patent's country, number (or application
/// number, as one) in upper case and the sequence's number; a PDB id's molecule in upper case and
/// its chain as written (`chain_id`, else `chain`, read as its default); the others' values. Ids
/// that NCBI keeps apart can share it (`gb|ABC1.1|` and `emb|abc1.1|`).
pub fn handle_superset_key(id: &ParsedSeqId, out: &mut Vec<u8>) {
    let mut part = |bytes: &[u8]| {
        out.extend_from_slice(&(bytes.len() as u32).to_le_bytes());
        out.extend_from_slice(bytes);
    };
    let tag_key = |tag: &ObjectId| -> Vec<u8> {
        match object_id_number(tag) {
            Some(number) => format!("n{number}").into_bytes(),
            None => match tag {
                ObjectId::Str(text) => [b"s".as_slice(), &text.to_ascii_uppercase()].concat(),
                ObjectId::Id(_) => unreachable!("an integer tag is a number"),
            },
        }
    };
    let option = |value: Option<&[u8]>| -> Vec<u8> {
        value.map_or(b"-".to_vec(), |value| [b"+".as_slice(), value].concat())
    };
    match id {
        ParsedSeqId::Local(tag) => {
            part(b"local");
            part(&tag_key(tag));
        }
        ParsedSeqId::Gibbsq(number) => {
            part(b"gibbsq");
            part(&number.to_le_bytes());
        }
        ParsedSeqId::Gibbmt(number) => {
            part(b"gibbmt");
            part(&number.to_le_bytes());
        }
        ParsedSeqId::Giim(giim) => {
            part(b"giim");
            part(&giim.id.to_le_bytes());
        }
        ParsedSeqId::Patent(patent) => {
            let number = match &patent.cit.id {
                PatentNumber::Number(number) | PatentNumber::AppNumber(number) => number,
            };
            part(b"patent");
            part(&patent.cit.country.to_ascii_uppercase());
            part(&number.to_ascii_uppercase());
            part(&patent.seqid.to_le_bytes());
        }
        ParsedSeqId::General(dbtag) => {
            part(b"general");
            part(&dbtag.db.to_ascii_uppercase());
            part(&tag_key(&dbtag.tag));
        }
        ParsedSeqId::Gi(gi) => {
            part(b"gi");
            part(&gi.to_le_bytes());
        }
        ParsedSeqId::Pdb(pdb) => {
            let chain = match &pdb.chain_id {
                Some(chain_id) => chain_id.clone(),
                None => vec![pdb.chain_or_default() as u8],
            };
            part(b"pdb");
            part(&pdb.mol.to_ascii_uppercase());
            part(&chain);
        }
        _ => {
            let text = id
                .textseq()
                .expect("the other alternatives are text Seq-ids");
            let alternative = match id {
                ParsedSeqId::Genbank(_) | ParsedSeqId::Embl(_) | ParsedSeqId::Ddbj(_) => "gb",
                _ => id.alternative_name(),
            };
            part(alternative.as_bytes());
            part(&option(
                text.accession
                    .as_ref()
                    .map(|accession| accession.to_ascii_uppercase())
                    .as_deref(),
            ));
            part(&option(
                text.name
                    .as_ref()
                    .map(|name| name.to_ascii_uppercase())
                    .as_deref(),
            ));
            part(&option(
                text.version
                    .map(|version| version.to_le_bytes())
                    .as_ref()
                    .map(|bytes| bytes.as_slice()),
            ));
            part(&option(text.release.as_deref()));
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Patent_seq_id.cpp:53-56
// NCBI reference (598d8ae6): c++/src/objects/biblio/Id_pat.cpp:55-79
// `doc-type` takes no part.
fn patent_match(a: &PatentSeqId, b: &PatentSeqId) -> bool {
    a.seqid == b.seqid
        && a.cit.country.eq_ignore_ascii_case(&b.cit.country)
        && match (&a.cit.id, &b.cit.id) {
            (PatentNumber::Number(x), PatentNumber::Number(y))
            | (PatentNumber::AppNumber(x), PatentNumber::AppNumber(y)) => x.eq_ignore_ascii_case(y),
            _ => false,
        }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Textseq_id.cpp:143-174
fn textseq_match(a: &TextseqId, b: &TextseqId) -> bool {
    let versions = || match (a.version, b.version) {
        (Some(x), Some(y)) => x == y,
        _ => true,
    };
    if let (Some(x), Some(y)) = (&a.accession, &b.accession) {
        return x.eq_ignore_ascii_case(y) && versions();
    }
    if let (Some(x), Some(y)) = (&a.name, &b.name) {
        return x.eq_ignore_ascii_case(y) && versions();
    }
    false
}

// NCBI reference (598d8ae6): c++/src/objects/general/Dbtag.cpp:158-163
fn dbtag_match(a: &Dbtag, b: &Dbtag) -> bool {
    dbtag_parts_match(&a.db, || ObjectKey::of(&a.tag), b)
}

/// `CDbtag::Match` of the Dbtag of the database `db` and the tag `tag` (asked only where the
/// databases match) with `b` (`dbtag_match`, `general_id_match`).
fn dbtag_parts_match<'a>(db: &[u8], tag: impl FnOnce() -> ObjectKey<'a>, b: &Dbtag) -> bool {
    db.eq_ignore_ascii_case(&b.db) && tag().matches(ObjectKey::of(&b.tag))
}

// NCBI reference (598d8ae6): c++/src/objects/general/Object_id.cpp:93-161
fn object_id_match(a: &ObjectId, b: &ObjectId) -> bool {
    ObjectKey::of(a).matches(ObjectKey::of(b))
}

/// An Object-id as `CObject_id::Match` compares it (`object_id_match`): the integer that
/// `GetIdType` reads (`object_id_number`), else its string. It borrows the string, so that the
/// generated ids of reported sequences (`report::seqid::SeqId`) are compared without building
/// their Seq-ids (`local_str_match`, `general_id_match`, `object_str_match`).
#[derive(Clone, Copy)]
enum ObjectKey<'a> {
    Number(i64),
    Str(&'a [u8]),
}

impl<'a> ObjectKey<'a> {
    fn of(tag: &'a ObjectId) -> Self {
        match tag {
            ObjectId::Id(id) => Self::Number(i64::from(*id)),
            ObjectId::Str(text) => Self::of_str(text),
        }
    }

    /// The `str` Object-id `text`.
    fn of_str(text: &'a [u8]) -> Self {
        str_number(text).map_or(Self::Str(text), Self::Number)
    }

    /// `CObject_id::Match`: two integers by value, two strings in any letter case, an integer and
    /// a string never.
    fn matches(self, other: ObjectKey<'_>) -> bool {
        match (self, other) {
            (Self::Number(x), ObjectKey::Number(y)) => x == y,
            (Self::Str(x), ObjectKey::Str(y)) => x.eq_ignore_ascii_case(y),
            _ => false,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:392-482
/// `compare(a, b) == Sic::Yes` for `a` the `local` id of the string `text`, without building that
/// Seq-id (`seqid::relation::row_matches`): a `local` id is no text Seq-id, so `Compare` gives
/// `e_DIFF` against every other alternative, and `CObject_id::Match` against a `local` id
/// (`compare`'s arm, `object_id_match`).
pub(crate) fn local_str_match(text: &[u8], b: &ParsedSeqId) -> bool {
    match b {
        ParsedSeqId::Local(tag) => ObjectKey::of_str(text).matches(ObjectKey::of(tag)),
        _ => false,
    }
}

/// `compare(a, b) == Sic::Yes` for `a` the `general` id of the database `db` and the integer tag
/// `tag`, without building that Seq-id (`seqid::relation::row_matches`): `e_DIFF` against every
/// other alternative, `CDbtag::Match` against a `general` id (`compare`'s arm, `dbtag_match`).
pub(crate) fn general_id_match(db: &[u8], tag: i32, b: &ParsedSeqId) -> bool {
    match b {
        ParsedSeqId::General(dbtag) => {
            dbtag_parts_match(db, || ObjectKey::Number(i64::from(tag)), dbtag)
        }
        _ => false,
    }
}

/// `compare(a, b) == Sic::Yes` for the `local` ids of the strings `a` and `b`
/// (`CObject_id::Match`, `object_id_match`), without building them.
pub(crate) fn object_str_match(a: &[u8], b: &[u8]) -> bool {
    ObjectKey::of_str(a).matches(ObjectKey::of_str(b))
}

/// The value of an Object-id that `GetIdType` reads as an integer: an `id`, or a `str` that
/// `NStr::StringToInt8` with `fConvErr_NoThrow` and `fConvErr_NoErrMessage` reads
/// (`ncbi_str::string_to_int8` with no flags: no spaces, and the string ends at a 0 byte;
/// `NoThrow` gives 0 with `errno` set for an error, which is `e_Str`), without a `+` or leading
/// zeros; a 0 only as the whole string.
pub(crate) fn object_id_number(tag: &ObjectId) -> Option<i64> {
    match tag {
        ObjectId::Id(id) => Some(i64::from(*id)),
        ObjectId::Str(text) => str_number(text),
    }
}

/// The integer that `GetIdType` reads of the `str` Object-id `text` (`object_id_number`).
fn str_number(text: &[u8]) -> Option<i64> {
    // `StringToInt8` with no flags fails at a first byte other than a digit or a sign (no
    // spaces): such a text is `e_Str` without the conversion and its exception.
    if !text
        .first()
        .is_some_and(|&c| c.is_ascii_digit() || c == b'+' || c == b'-')
    {
        return None;
    }
    match crate::ncbi_str::string_to_int8(text, 0).ok()? {
        0 => (text.len() == 1).then_some(0),
        value if value > 0 => (!matches!(text[0], b'0' | b'+')).then_some(value),
        value => (text[1] != b'0').then_some(value),
    }
}

trait OrderedKeySink {
    fn push_byte(&mut self, byte: u8);
    fn push_slice(&mut self, bytes: &[u8]);
    fn push_lower(&mut self, bytes: &[u8]);
}

impl OrderedKeySink for usize {
    #[inline]
    fn push_byte(&mut self, _byte: u8) {
        *self += 1;
    }

    #[inline]
    fn push_slice(&mut self, bytes: &[u8]) {
        *self += bytes.len();
    }

    #[inline]
    fn push_lower(&mut self, bytes: &[u8]) {
        *self += bytes.len();
    }
}

impl OrderedKeySink for Vec<u8> {
    #[inline]
    fn push_byte(&mut self, byte: u8) {
        self.push(byte);
    }

    #[inline]
    fn push_slice(&mut self, bytes: &[u8]) {
        self.extend_from_slice(bytes);
    }

    #[inline]
    fn push_lower(&mut self, bytes: &[u8]) {
        self.extend(bytes.iter().map(u8::to_ascii_lowercase));
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:486-522
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Textseq_id.cpp:178-224
// NCBI reference (598d8ae6): c++/src/objects/general/Object_id.cpp:145-161
// NCBI reference (598d8ae6): c++/src/objects/general/Dbtag.cpp:176-183
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Patent_seq_id.cpp:60-67
// NCBI reference (598d8ae6): c++/src/objects/biblio/Id_pat.cpp:55-79
// NCBI reference (598d8ae6): c++/src/objects/seqloc/PDB_seq_id.cpp:70-91
fn write_ordered_key<S: OrderedKeySink>(id: &ParsedSeqId, key: &mut S) {
    fn text<S: OrderedKeySink>(key: &mut S, bytes: &[u8], nocase: bool) {
        key.push_slice(&(bytes.len() as u64).to_le_bytes());
        if nocase {
            key.push_lower(bytes);
        } else {
            key.push_slice(bytes);
        }
    }
    fn set_text<S: OrderedKeySink>(key: &mut S, bytes: Option<&Vec<u8>>) {
        match bytes {
            Some(bytes) => {
                key.push_byte(1);
                text(key, bytes, true);
            }
            None => key.push_byte(0),
        }
    }
    fn tag<S: OrderedKeySink>(key: &mut S, tag: &ObjectId) {
        match (object_id_number(tag), tag) {
            (Some(value), _) => {
                key.push_byte(0);
                key.push_slice(&value.to_le_bytes());
            }
            (None, ObjectId::Str(string)) => {
                key.push_byte(1);
                text(key, string, true);
            }
            // `object_id_number` reads every `id` as its integer.
            (None, ObjectId::Id(value)) => {
                key.push_byte(0);
                key.push_slice(&i64::from(*value).to_le_bytes());
            }
        }
    }
    key.push_byte(id.alternative());
    match id {
        ParsedSeqId::Local(local) => tag(key, local),
        ParsedSeqId::Gibbsq(value) | ParsedSeqId::Gibbmt(value) => {
            key.push_slice(&value.to_le_bytes())
        }
        ParsedSeqId::Giim(giim) => key.push_slice(&giim.id.to_le_bytes()),
        ParsedSeqId::Gi(gi) => key.push_slice(&gi.to_le_bytes()),
        ParsedSeqId::General(dbtag) => {
            text(key, &dbtag.db, true);
            tag(key, &dbtag.tag);
        }
        ParsedSeqId::Patent(patent) => {
            key.push_slice(&patent.seqid.to_le_bytes());
            text(key, &patent.cit.country, true);
            match &patent.cit.id {
                PatentNumber::Number(number) => {
                    key.push_byte(0);
                    text(key, number, true);
                }
                PatentNumber::AppNumber(number) => {
                    key.push_byte(1);
                    text(key, number, true);
                }
            }
        }
        ParsedSeqId::Pdb(pdb) => {
            text(key, &pdb.mol, true);
            text(key, effective_chain(pdb, &chain_letter(pdb)), false);
        }
        _ => {
            if let Some(textseq) = id.textseq() {
                set_text(key, textseq.accession.as_ref());
                match textseq.version {
                    Some(version) => {
                        key.push_byte(1);
                        key.push_slice(&version.to_le_bytes());
                    }
                    None => key.push_byte(0),
                }
                if textseq.accession.is_none() || textseq.version.is_none() {
                    set_text(key, textseq.name.as_ref());
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:486-522
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Textseq_id.cpp:178-224
// NCBI reference (598d8ae6): c++/src/objects/general/Object_id.cpp:145-161
// NCBI reference (598d8ae6): c++/src/objects/general/Dbtag.cpp:176-183
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Patent_seq_id.cpp:60-67
// NCBI reference (598d8ae6): c++/src/objects/biblio/Id_pat.cpp:55-79
// NCBI reference (598d8ae6): c++/src/objects/seqloc/PDB_seq_id.cpp:70-91
/// A key of `id` that two Seq-ids share exactly when `CSeq_id::CompareOrdered` finds them equal,
/// as a map keyed by Seq-ids does (`SSeqIdKey`): the alternative, then its members as the
/// comparison reads them. Letters compared with `PNocase` go in lower case. A Textseq-id is its
/// accession and version where it has both (its name is not read then), else its accession,
/// version and name as far as each is set; an Object-id is its integer where `GetIdType` reads
/// one (`object_id_number`), else its string; a `general` id its database and tag; a `patent` id
/// its sequence number, country and number (`CId_pat::Match`; the document type is not read); a
/// `pdb` id its molecule and its chain id, or the chain's letter (case kept); a `giim` id its id.
pub(crate) fn ordered_key(id: &ParsedSeqId) -> Vec<u8> {
    let mut len = 0usize;
    write_ordered_key(id, &mut len);
    let mut key = Vec::with_capacity(len);
    write_ordered_key(id, &mut key);
    debug_assert_eq!(key.len(), len);
    key
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:486-522
// NCBI reference (598d8ae6): c++/include/objects/seqloc/Seq_id.hpp:588-592
// NCBI reference (598d8ae6): c++/src/objects/seqloc/seqloc.asn:24-45
// NCBI reference (598d8ae6): c++/src/objects/general/Dbtag.cpp:176-183
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Patent_seq_id.cpp:60-67
// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:160-216
/// `CSeq_id::CompareOrdered` (`*a < *b`): the order of two Seq-ids in NCBI's
/// `CConstRefCSeqId_LessThan` map (used by `s_ExtractSeqidsAndRanges` and preserved by
/// `CScope_Impl::GetBioseqHandles` via `RestoreOrder`). Returns `None` only when NCBI falls back
/// to object pointer addresses (two non-matching `patent` ids with the same `seqid`).
pub(crate) fn compare_ordered(a: &ParsedSeqId, b: &ParsedSeqId) -> Option<std::cmp::Ordering> {
    use std::cmp::Ordering;
    let choice = a.alternative().cmp(&b.alternative());
    if choice != Ordering::Equal {
        return Some(choice);
    }
    match (a, b) {
        (ParsedSeqId::Local(x), ParsedSeqId::Local(y)) => Some(cmp_object_id_ordered(x, y)),
        (ParsedSeqId::Gibbsq(x), ParsedSeqId::Gibbsq(y))
        | (ParsedSeqId::Gibbmt(x), ParsedSeqId::Gibbmt(y)) => Some(x.cmp(y)),
        (ParsedSeqId::Giim(x), ParsedSeqId::Giim(y)) => Some(x.id.cmp(&y.id)),
        (ParsedSeqId::Gi(x), ParsedSeqId::Gi(y)) => Some(x.cmp(y)),
        (ParsedSeqId::General(x), ParsedSeqId::General(y)) => {
            Some(cmp_nocase(&x.db, &y.db).then_with(|| cmp_object_id_ordered(&x.tag, &y.tag)))
        }
        (ParsedSeqId::Pdb(x), ParsedSeqId::Pdb(y)) => Some(cmp_pdb_ordered(x, y)),
        (ParsedSeqId::Patent(x), ParsedSeqId::Patent(y)) => match x.seqid.cmp(&y.seqid) {
            Ordering::Equal => patent_match(x, y).then_some(Ordering::Equal),
            ord => Some(ord),
        },
        _ => match (a.textseq(), b.textseq()) {
            (Some(x), Some(y)) => Some(cmp_textseq_ordered(x, y)),
            _ => Some(Ordering::Equal),
        },
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/seq_id_sort.cpp:46-140
// NCBI reference (598d8ae6): c++/include/objmgr/impl/seq_id_sort.hpp:66-103
/// `CSortableSeq_id`'s order (`operator<`), by which `CScope_Impl::GetBioseqHandles` sorts the
/// ids of a prefetch of more than 200 before it loads them in pieces
/// (`report::db_subject::ScopeWalk::bulk`): two `general` ids by the parts of their database and
/// tag ([`sortable_parts`]); any other pair as [`compare_ordered`] (`None` where that falls to
/// addresses).
pub(crate) fn compare_sortable(a: &ParsedSeqId, b: &ParsedSeqId) -> Option<std::cmp::Ordering> {
    match (a, b) {
        (ParsedSeqId::General(x), ParsedSeqId::General(y)) => {
            Some(sortable_parts(x).cmp(sortable_parts(y)))
        }
        _ => compare_ordered(a, b),
    }
}

/// A part of a `general` id in `CSortableSeq_id` (`SIdPart`): a number (a text of digits only,
/// also an empty one, as NCBI reads it into an unsigned 64-bit number) sorts before a text; numbers
/// by value, texts by their bytes.
#[derive(Debug, PartialEq, Eq, PartialOrd, Ord)]
enum SortablePart<'a> {
    Number(u64),
    Text(&'a [u8]),
}

impl<'a> SortablePart<'a> {
    fn of(text: &'a [u8]) -> Self {
        if text.iter().all(u8::is_ascii_digit) {
            SortablePart::Number(text.iter().fold(0u64, |value, &digit| {
                value.wrapping_mul(10).wrapping_add(u64::from(digit - b'0'))
            }))
        } else {
            SortablePart::Text(text)
        }
    }
}

/// The parts of a `general` id in `CSortableSeq_id`: its database, then its tag, a number (an
/// `int` tag as an unsigned 64-bit number) or the texts between its dots (empty ones dropped); a
/// list that is a start of another sorts first.
fn sortable_parts(tag: &Dbtag) -> impl Iterator<Item = SortablePart<'_>> {
    let (number, text): (Option<SortablePart<'_>>, &[u8]) = match &tag.tag {
        ObjectId::Id(id) => (Some(SortablePart::Number(i64::from(*id) as u64)), &[]),
        ObjectId::Str(text) => (None, text),
    };
    std::iter::once(SortablePart::of(&tag.db))
        .chain(number)
        .chain(
            text.split(|&byte| byte == b'.')
                .filter(|part| !part.is_empty())
                .map(SortablePart::of),
        )
}

/// The first 16 bytes of a Seq-id written so that their order is the ids' ([`sortable_prefix`]);
/// zeros after the end.
struct SortableStart {
    bytes: [u8; 16],
    len: usize,
}

impl SortableStart {
    fn full(&self) -> bool {
        self.len == self.bytes.len()
    }

    fn byte(&mut self, byte: u8) {
        if let Some(place) = self.bytes.get_mut(self.len) {
            *place = byte;
            self.len += 1;
        }
    }

    fn unsigned(&mut self, value: u64) {
        value.to_be_bytes().into_iter().for_each(|b| self.byte(b));
    }

    /// `value` by its order among signed numbers.
    fn signed(&mut self, value: i64) {
        self.unsigned((value as u64) ^ (1 << 63));
    }

    /// `text`, its letters in lower case where `nocase`, and a zero, after which the next member
    /// may follow: a text that ends sorts before a longer one. A zero in the text looks like its
    /// end, so nothing of the id after one is told: the start ends there with the highest bytes,
    /// after every text that does end there.
    fn text(&mut self, text: &[u8], nocase: bool) {
        for &byte in text {
            if self.full() {
                return;
            }
            self.byte(if nocase {
                byte.to_ascii_lowercase()
            } else {
                byte
            });
            if byte == 0 {
                self.bytes[self.len..].fill(u8::MAX);
                self.len = self.bytes.len();
            }
        }
        self.byte(0);
    }

    /// A text that may be missing, before every text then.
    fn optional_text(&mut self, text: Option<&Vec<u8>>) {
        self.byte(u8::from(text.is_some()));
        if let Some(text) = text {
            self.text(text, true);
        }
    }

    /// An Object-id: numbers before texts ([`cmp_object_id_ordered`]).
    fn object_id(&mut self, tag: &ObjectId) {
        match (object_id_number(tag), tag) {
            (None, ObjectId::Str(text)) => {
                self.byte(1);
                self.text(text, true);
            }
            (number, _) => {
                self.byte(0);
                self.signed(number.unwrap_or(0));
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/seq_id_sort.cpp:46-140
/// The start of the place of `id` in [`compare_sortable`]'s order, as one number: of two ids with
/// different numbers the one with the lower number comes first; equal numbers tell nothing (the
/// ids are equal, or differ after the members' first bytes). A sort of a prefetch's ids compares
/// the numbers first. The members in the order in which that comparison reads them: the
/// alternative, then the numbers, texts and parts of each.
pub(crate) fn sortable_prefix(id: &ParsedSeqId) -> u128 {
    let mut start = SortableStart {
        bytes: [0; 16],
        len: 0,
    };
    start.byte(id.alternative());
    match id {
        ParsedSeqId::Local(tag) => start.object_id(tag),
        ParsedSeqId::Gibbsq(value) | ParsedSeqId::Gibbmt(value) => start.signed(i64::from(*value)),
        ParsedSeqId::Giim(giim) => start.signed(i64::from(giim.id)),
        ParsedSeqId::Gi(gi) => start.signed(*gi),
        ParsedSeqId::General(tag) => {
            for part in sortable_parts(tag) {
                match part {
                    SortablePart::Number(value) => {
                        start.byte(1);
                        start.unsigned(value);
                    }
                    SortablePart::Text(text) => {
                        start.byte(2);
                        start.text(text, false);
                    }
                }
            }
        }
        ParsedSeqId::Pdb(pdb) => {
            start.text(&pdb.mol, true);
            start.text(effective_chain(pdb, &chain_letter(pdb)), false);
        }
        ParsedSeqId::Patent(patent) => start.signed(i64::from(patent.seqid)),
        _ => {
            if let Some(text) = id.textseq() {
                start.optional_text(text.accession.as_ref());
                start.byte(u8::from(text.version.is_some()));
                if let Some(version) = text.version {
                    start.signed(i64::from(version));
                }
                if text.accession.is_none() || text.version.is_none() {
                    start.optional_text(text.name.as_ref());
                }
            }
        }
    }
    u128::from_be_bytes(start.bytes)
}

/// The bytes A to Z of `word` in lower case, all eight at once, every other byte as it is
/// (`u8::to_ascii_lowercase`).
#[inline(always)]
fn lower_word(word: u64) -> u64 {
    const ONES: u64 = u64::from_ne_bytes([1; 8]);
    let low = word & (0x7f * ONES);
    // The high bit of each byte tells: at least `A`, past `Z`; a byte past ASCII is neither.
    let from_a = low + (0x80 - u64::from(b'A')) * ONES;
    let past_z = low + (0x7f - u64::from(b'Z')) * ONES;
    let upper = (from_a ^ past_z) & !word & (0x80 * ONES);
    word | (upper >> 2)
}

/// The first eight bytes of `text` as one big-endian number, whose order is theirs; zeros after
/// the end of a shorter text.
#[inline(always)]
fn first_word(text: &[u8]) -> u64 {
    match text.first_chunk::<8>() {
        Some(bytes) => u64::from_be_bytes(*bytes),
        None => {
            let word = (text.iter()).fold(0, |word, &byte| word << 8 | u64::from(byte));
            match text.len() {
                0 => 0,
                len => word << (64 - 8 * len),
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:198-216
/// ASCII case-insensitive byte comparison (`NStr::CompareNocase`): only A to Z in either case are
/// the same letter, a text that starts another comes first. Eight bytes at a time, inlined: a
/// prefetch sorts its batch's accessions by it ([`compare_sortable`]), many of which are that
/// short.
#[inline]
pub(crate) fn cmp_nocase(a: &[u8], b: &[u8]) -> std::cmp::Ordering {
    let (mut a, mut b) = (a, b);
    loop {
        let (x, y) = (lower_word(first_word(a)), lower_word(first_word(b)));
        if x != y {
            return x.cmp(&y);
        }
        // Equal so far: the shorter text, whose end the zeros hide, comes first.
        if a.len() <= 8 || b.len() <= 8 {
            return a.len().cmp(&b.len());
        }
        (a, b) = (&a[8..], &b[8..]);
    }
}

/// Optional ASCII case-insensitive byte comparison (`None` before `Some`).
#[inline]
fn cmp_opt_nocase(a: Option<&Vec<u8>>, b: Option<&Vec<u8>>) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    match (a, b) {
        (None, None) => Ordering::Equal,
        (None, Some(_)) => Ordering::Less,
        (Some(_), None) => Ordering::Greater,
        (Some(x), Some(y)) => cmp_nocase(x, y),
    }
}

// NCBI reference (598d8ae6): c++/src/objects/general/Object_id.cpp:145-161
// NCBI reference (598d8ae6): c++/src/objects/general/general.asn:78-80
/// `CObject_id::Compare`: integer tags (`e_Id`) sort before string tags (`e_Str`).
fn cmp_object_id_ordered(a: &ObjectId, b: &ObjectId) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    match (object_id_number(a), object_id_number(b)) {
        (Some(x), Some(y)) => x.cmp(&y),
        (Some(_), None) => Ordering::Less,
        (None, Some(_)) => Ordering::Greater,
        (None, None) => match (a, b) {
            (ObjectId::Str(x), ObjectId::Str(y)) => cmp_nocase(x, y),
            _ => Ordering::Equal,
        },
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Textseq_id.cpp:178-225
/// `CTextseq_id::Compare`: accession, then version (stopping when both are set), then name.
#[inline]
fn cmp_textseq_ordered(a: &TextseqId, b: &TextseqId) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    let acc = cmp_opt_nocase(a.accession.as_ref(), b.accession.as_ref());
    if acc != Ordering::Equal {
        return acc;
    }
    let ver = a.version.cmp(&b.version);
    if ver != Ordering::Equal {
        return ver;
    }
    if a.accession.is_some() && a.version.is_some() {
        return Ordering::Equal;
    }
    cmp_opt_nocase(a.name.as_ref(), b.name.as_ref())
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/PDB_seq_id.cpp:70-91
/// `CPDB_seq_id::Compare`: case-insensitive molecule, then case-sensitive effective chain id.
fn cmp_pdb_ordered(a: &PdbSeqId, b: &PdbSeqId) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    let mol = cmp_nocase(&a.mol, &b.mol);
    if mol != Ordering::Equal {
        return mol;
    }
    effective_chain(a, &chain_letter(a)).cmp(effective_chain(b, &chain_letter(b)))
}

/// The chain of `pdb` as one letter ([`effective_chain`]).
fn chain_letter(pdb: &PdbSeqId) -> Option<[u8; 1]> {
    pdb.chain.map(|chain| [chain as u8])
}

/// `s_GetEffectiveChain_id`: the chain id, else the chain as one letter (`letter`), else nothing.
fn effective_chain<'a>(pdb: &'a PdbSeqId, letter: &'a Option<[u8; 1]>) -> &'a [u8] {
    match (&pdb.chain_id, letter) {
        (Some(id), _) => id,
        (None, Some(letter)) => letter,
        (None, None) => &[],
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/PDB_seq_id.cpp:53-67
fn pdb_match(a: &PdbSeqId, b: &PdbSeqId) -> bool {
    if let (Some(x), Some(y)) = (a.chain, b.chain) {
        if x != y {
            return false;
        }
    }
    if let (Some(x), Some(y)) = (&a.chain_id, &b.chain_id) {
        if x != y {
            return false;
        }
    }
    a.mol == b.mol
}

/// The positive taxids of a sequence's definition lines in the order of NCBI's lookups
/// (`DeflineSet::taxonomy_order`): the line `front` first, then the others in their stored order.
/// A plain loop over the lines (no iterator adapters: the readers ask its first item of every
/// sequence they read).
#[derive(Clone)]
pub(crate) struct TaxonomyOrder<'a> {
    deflines: &'a [BlastDefline],
    front: Option<usize>,
    front_given: bool,
    next: usize,
}

impl Iterator for TaxonomyOrder<'_> {
    type Item = i32;

    fn next(&mut self) -> Option<i32> {
        if !self.front_given {
            self.front_given = true;
            if let Some(taxid) = self
                .front
                .and_then(|index| self.deflines[index].taxid)
                .filter(|&taxid| taxid > 0)
            {
                return Some(taxid);
            }
        }
        while let Some(defline) = self.deflines.get(self.next) {
            let index = self.next;
            self.next += 1;
            if Some(index) == self.front {
                continue;
            }
            if let Some(taxid) = defline.taxid.filter(|&taxid| taxid > 0) {
                return Some(taxid);
            }
        }
        None
    }
}

#[cfg(test)]
#[path = "defline_set_tests.rs"]
mod tests;
