//! `CAutoDefFeatureClause` and all concrete clause subclasses plus `FeatureClauseFactory`.
//!
//! NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:56-2432
//! NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:133-204,1547-1706,2000-2017

use crate::ncbi_str::replace_in_place;
use crate::report::defline::flags::mol_info;
use crate::report::defline::html::{contains_bytes, contains_nocase, find_bytes_from, is_c_space};

use super::truncate_spaces_both;

use super::clause_base::{
    get_feature_clause_phrases, get_misc_rna_elements, get_rna_misc_word, get_rna_misc_word_type,
    get_trna_intergenic_spacer_clause_phrases, RnaMiscWord,
};
use super::feature_label::{feat_subtype, feature_content_label};
use super::loc::{AutoDefLoc, LocCompare, STRAND_MINUS};
use super::mod_combo::{is_blank, starts_with_nocase};
use super::options::{AutoDefOptions, MiscFeatRule};
use super::{AutoDefContext, AutoDefError, AutoDefFeature, AutoDefGeneRef};

pub(crate) type ClauseId = usize;

/// Arena owning all clauses for one Bioseq's `x_GetFeatureClauses` run.
#[derive(Default)]
pub(crate) struct ClauseArena {
    clauses: Vec<Clause>,
}

impl ClauseArena {
    pub(crate) fn push(&mut self, clause: Clause) -> ClauseId {
        let id = self.clauses.len();
        self.clauses.push(clause);
        id
    }

    pub(crate) fn get(&self, id: ClauseId) -> &Clause {
        &self.clauses[id]
    }

    pub(crate) fn get_mut(&mut self, id: ClauseId) -> &mut Clause {
        &mut self.clauses[id]
    }
}

/// Discriminator for every `CAutoDefFeatureClause_Base` subclass in NCBI.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum ClauseKind {
    Root,
    UnknownGeneList,
    ExonList { suppress_final_and: bool },
    Standard,
    Gene,
    NcRNA,
    MobileElement,
    Satellite,
    Promoter,
    Parsed,
    ParsedTRNA,
    ParsedIntergenicSpacer,
    GeneCluster,
    MiscComment,
    ParsedRegion,
    FakePromoter,
    PromoterAnd5UTR,
}

/// One node in the `CAutoDef` clause tree.
#[derive(Clone, Debug)]
pub(crate) struct Clause {
    pub(crate) kind: ClauseKind,
    pub(crate) feat_idx: Option<usize>,
    pub(crate) location: Option<AutoDefLoc>,
    pub(crate) biomol: i32,
    pub(crate) subclauses: Vec<Option<ClauseId>>,

    pub(crate) gene_name: Vec<u8>,
    pub(crate) allele_name: Vec<u8>,
    pub(crate) gene_is_pseudo: bool,
    pub(crate) interval: Vec<u8>,
    pub(crate) is_alt_spliced: bool,
    pub(crate) has_mrna: bool,
    pub(crate) has_gene: bool,
    pub(crate) make_plural: bool,
    pub(crate) is_unknown: bool,
    pub(crate) clause_info_only: bool,
    pub(crate) pluralizable: bool,
    pub(crate) show_typeword_first: bool,
    pub(crate) typeword: Vec<u8>,
    pub(crate) typeword_chosen: bool,
    pub(crate) description: Vec<u8>,
    pub(crate) description_chosen: bool,
    pub(crate) product_name: Vec<u8>,
    pub(crate) product_name_chosen: bool,
    pub(crate) suppress_subfeatures: bool,
    pub(crate) delete_me: bool,
}

impl Clause {
    pub(crate) fn new_root() -> Self {
        Self {
            kind: ClauseKind::Root,
            feat_idx: None,
            location: None,
            biomol: mol_info::BIOMOL_GENOMIC,
            subclauses: Vec::new(),
            gene_name: Vec::new(),
            allele_name: Vec::new(),
            gene_is_pseudo: false,
            interval: Vec::new(),
            is_alt_spliced: false,
            has_mrna: false,
            has_gene: false,
            make_plural: false,
            is_unknown: false,
            clause_info_only: false,
            pluralizable: false,
            show_typeword_first: false,
            typeword: Vec::new(),
            typeword_chosen: false,
            description: Vec::new(),
            description_chosen: false,
            product_name: Vec::new(),
            product_name_chosen: false,
            suppress_subfeatures: false,
            delete_me: false,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1547-1555
    pub(crate) fn new_unknown_gene_list() -> Self {
        let mut c = Self::new_root();
        c.kind = ClauseKind::UnknownGeneList;
        c.description = b"unknown".to_vec();
        c.description_chosen = true;
        c.typeword = b"gene".to_vec();
        c.typeword_chosen = true;
        c.show_typeword_first = false;
        c
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1573-1583
    pub(crate) fn new_exon_list() -> Self {
        let mut c = Self::new_root();
        c.kind = ClauseKind::ExonList {
            suppress_final_and: false,
        };
        c.typeword = b"exon".to_vec();
        c.typeword_chosen = true;
        c.show_typeword_first = true;
        c.location = Some(AutoDefLoc::default());
        c
    }

    pub(crate) fn is_feature_clause(&self) -> bool {
        !matches!(
            self.kind,
            ClauseKind::Root | ClauseKind::UnknownGeneList | ClauseKind::ExonList { .. }
        )
    }

    /// `CAutoDefFeatureClause_Base::DisplayAlleleName`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:189-204
    pub(crate) fn display_allele_name(&self) -> bool {
        if is_blank(&self.allele_name) {
            return false;
        }
        matches!(
            self.typeword.as_slice(),
            b"gene"
                | b"pseudogene"
                | b"mRNA"
                | b"pseudogene mRNA"
                | b"precursor RNA"
                | b"pseudogene precursor RNA"
        )
    }

    /// `CAutoDefFeatureClause_Base::PrintClause`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:133-186
    pub(crate) fn print_clause(&self, print_typeword: bool, typeword_is_plural: bool) -> Vec<u8> {
        let comma_between = !is_blank(&self.description)
            && !self.show_typeword_first
            && print_typeword
            && !is_blank(&self.typeword)
            && ((self.typeword.starts_with(b"precursor") && !self.description.ends_with(b")"))
                || self.description.ends_with(b"precursor"));

        let mut text = Vec::new();
        if self.show_typeword_first && print_typeword && !is_blank(&self.typeword) {
            text.extend_from_slice(&self.typeword);
            if typeword_is_plural {
                text.push(b's');
            }
            if !is_blank(&self.description) {
                text.push(b' ');
            }
        }
        if !is_blank(&self.description) {
            text.extend_from_slice(&self.description);
            if comma_between {
                text.push(b',');
            }
        }
        if !self.show_typeword_first && print_typeword && !is_blank(&self.typeword) {
            if !is_blank(&self.description) {
                text.push(b' ');
            }
            text.extend_from_slice(&self.typeword);
            if typeword_is_plural {
                text.push(b's');
            }
            if self.display_allele_name() {
                text.extend_from_slice(b", ");
                text.extend_from_slice(&self.allele_name);
                text.extend_from_slice(b" allele");
            }
        }
        text
    }

    /// `CAutoDefFeatureClause::DoesmRNAProductNameMatch`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1139-1151
    fn does_mrna_product_name_match(&self, mrna_product: &[u8]) -> bool {
        if !self.product_name_chosen {
            return false;
        }
        if self.product_name == mrna_product {
            return true;
        }
        self.product_name.starts_with(mrna_product)
            && self.product_name.get(mrna_product.len()) == Some(&b',')
            && self.product_name.ends_with(b" region,")
    }
}

/// `CAutoDefFeatureClause::IsPseudo`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:234-248
pub(crate) fn is_pseudo_feat(f: &AutoDefFeature) -> bool {
    if f.pseudo_is_set {
        return true;
    }
    f.quals
        .iter()
        .any(|(k, _)| k.eq_ignore_ascii_case(b"pseudogene"))
}

/// `CAutoDefFeatureClause::IsLTR`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:910-926
pub(crate) fn is_ltr_feat(f: &AutoDefFeature) -> bool {
    if f.subtype == feat_subtype::LTR {
        return true;
    }
    if f.subtype != feat_subtype::REPEAT_REGION {
        return false;
    }
    f.quals.iter().any(|(k, v)| {
        k.eq_ignore_ascii_case(b"rpt_type") && contains_nocase(v, b"long_terminal_repeat")
    })
}

/// `CAutoDefFeatureClause::IsPromoter`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:897-907
pub(crate) fn is_promoter_feat(f: &AutoDefFeature) -> bool {
    f.subtype == feat_subtype::PROMOTER
        || (f.subtype == feat_subtype::REGULATORY
            && f.named_qual(b"regulatory_class") == b"promoter")
}

/// `CAutoDefFeatureClause::IsSatellite`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:875-882
pub(crate) fn is_satellite_feat(f: &AutoDefFeature) -> bool {
    f.subtype == feat_subtype::REPEAT_REGION && !is_blank(f.named_qual(b"satellite"))
}

fn misc_feature_comment(f: &AutoDefFeature) -> Option<&[u8]> {
    if f.subtype == feat_subtype::MISC_FEATURE {
        f.comment.as_deref()
    } else {
        None
    }
}

/// `CAutoDefFeatureClause::IsGeneCluster`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:167-181
pub(crate) fn is_gene_cluster_feat(f: &AutoDefFeature) -> bool {
    let Some(comment) = misc_feature_comment(f) else {
        return false;
    };
    contains_bytes(comment, b"gene cluster") || contains_bytes(comment, b"gene locus")
}

/// `CAutoDefFeatureClause::IsControlRegion`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:128-137
pub(crate) fn is_control_region_feat(f: &AutoDefFeature) -> bool {
    f.subtype == feat_subtype::MISC_FEATURE
        && f.comment
            .as_deref()
            .is_some_and(|c| c.starts_with(b"control region"))
}

/// `CAutoDefPromoterAnd5UTRClause::IsPromoterAnd5UTR`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:2196-2202
pub(crate) fn is_promoter_and_5utr_feat(f: &AutoDefFeature) -> bool {
    f.subtype == feat_subtype::MISC_FEATURE
        && f.comment.as_deref() == Some(b"contains promoter and 5' UTR")
}

/// `CAutoDefFeatureClause::IsInsertionSequence`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:117-125
pub(crate) fn is_insertion_sequence_feat(f: &AutoDefFeature) -> bool {
    f.subtype == feat_subtype::REPEAT_REGION && !is_blank(f.named_qual(b"insertion_seq"))
}

/// `CAutoDefFeatureClause::IsEndogenousVirusSourceFeature`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:146-158
pub(crate) fn is_endogenous_virus_source_feat(f: &AutoDefFeature) -> bool {
    f.subtype == feat_subtype::BIOSRC && f.biosrc_endogenous_virus_names.is_some()
}

/// `CAutoDefFeatureClause::x_FindNoncodingFeatureKeywordProduct`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:419-453
fn find_noncoding_keyword_product(comment: &[u8], keyword: &[u8]) -> Option<Vec<u8>> {
    if is_blank(comment) || is_blank(keyword) {
        return None;
    }
    let mut start_pos = 0usize;
    while let Some(found) = find_bytes_from(comment, keyword, start_pos) {
        let possible = truncate_spaces_both(&comment[found + keyword.len()..]);
        if !possible.starts_with(b"GenBank Accession Number") {
            let mut prod = possible;
            if let Some(end) = prod.iter().position(|&b| b == b';') {
                prod = &prod[..end];
            }
            if let Some(stripped) = prod.strip_suffix(b" sequence") {
                prod = stripped;
            }
            let mut out = prod.to_vec();
            if !out.ends_with(b"-like") {
                out.extend_from_slice(b"-like");
            }
            return Some(out);
        }
        start_pos = found + keyword.len();
    }
    None
}

/// `CAutoDefFeatureClause::x_GetNoncodingProductFeatProduct`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:456-478
pub(crate) fn noncoding_product_feat_product(f: &AutoDefFeature) -> Option<Vec<u8>> {
    let subtype = if is_ltr_feat(f) {
        feat_subtype::LTR
    } else {
        f.subtype
    };
    if subtype != feat_subtype::MISC_FEATURE {
        return None;
    }
    let comment = f.comment.as_deref()?;
    if let Some(start_pos) = find_bytes_from(comment, b"nonfunctional ", 0) {
        if let Some(sep_pos) = find_bytes_from(comment, b" due to ", start_pos) {
            return Some(comment[start_pos..sep_pos].to_vec());
        }
    }
    find_noncoding_keyword_product(comment, b"similar to ")
        .or_else(|| find_noncoding_keyword_product(comment, b"contains "))
}

/// `CAutoDefFeatureClause::x_GetGeneName`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:607-620
pub(crate) fn gene_name_from_ref(gref: &AutoDefGeneRef, suppress_locus_tag: bool) -> Vec<u8> {
    if gref.is_suppressed() {
        return Vec::new();
    }
    if let Some(locus) = gref.locus.as_deref() {
        if !is_blank(locus) {
            return locus.to_vec();
        }
    }
    if !suppress_locus_tag {
        if let Some(tag) = gref.locus_tag.as_deref() {
            if !is_blank(tag) {
                return tag.to_vec();
            }
        }
    }
    if let Some(desc) = gref.desc.as_deref() {
        if !is_blank(desc) {
            return desc.to_vec();
        }
    }
    Vec::new()
}

/// `CAutoDefParsedtRNAClause::ParseString`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:534-592
pub(crate) fn parse_trna_string(raw: &[u8]) -> Option<(Vec<u8>, Vec<u8>)> {
    let mut comment = truncate_spaces_both(raw);
    if let Some(rest) = comment.strip_suffix(b" gene") {
        comment = rest;
    } else if let Some(rest) = comment.strip_suffix(b" genes") {
        comment = rest;
    }
    let (gene_name, prod_slice) = if let Some(pos) = comment.iter().position(|&b| b == b'(') {
        let p = &comment[..pos];
        let rest = &comment[pos + 1..];
        let close = rest.iter().position(|&b| b == b')')?;
        (truncate_spaces_both(&rest[..close]).to_vec(), p)
    } else if comment.starts_with(b"tRNA-") {
        (Vec::new(), comment)
    } else {
        return None;
    };
    let product_name = truncate_spaces_both(prod_slice).to_vec();
    if product_name.starts_with(b"tRNA-") {
        if product_name.len() < 8
            || !product_name[5].is_ascii_uppercase()
            || !product_name[6].is_ascii_lowercase()
            || !product_name[7].is_ascii_lowercase()
        {
            return None;
        }
        if !is_blank(&gene_name)
            && (gene_name.len() < 4
                || !gene_name.starts_with(b"trn")
                || !gene_name[3].is_ascii_uppercase())
        {
            return None;
        }
    }
    if is_blank(&product_name) {
        return None;
    }
    Some((gene_name, product_name))
}

/// `mobile_element_keywords`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1596-1608
const MOBILE_ELEMENT_KEYWORDS: &[&[u8]] = &[
    b"insertion sequence",
    b"retrotransposon",
    b"non-LTR retrotransposon",
    b"transposon",
    b"P-element",
    b"transposable element",
    b"integron",
    b"superintegron",
    b"SINE",
    b"MITE",
    b"LINE",
];

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:397-416
fn show_typeword_first(typeword: &[u8]) -> bool {
    if typeword.is_empty() {
        return false;
    }
    typeword.eq_ignore_ascii_case(b"exon")
        || typeword.eq_ignore_ascii_case(b"intron")
        || typeword.eq_ignore_ascii_case(b"transposon")
        || typeword.eq_ignore_ascii_case(b"insertion sequence")
        || typeword.eq_ignore_ascii_case(b"endogenous virus")
        || typeword.eq_ignore_ascii_case(b"retrotransposon")
        || typeword.eq_ignore_ascii_case(b"P-element")
        || typeword.eq_ignore_ascii_case(b"transposable element")
        || typeword.eq_ignore_ascii_case(b"integron")
        || typeword.eq_ignore_ascii_case(b"superintegron")
        || typeword.eq_ignore_ascii_case(b"MITE")
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:257-267
fn typeword_from_sequence(biomol: i32) -> Vec<u8> {
    if biomol == mol_info::BIOMOL_GENOMIC {
        b"genomic sequence".to_vec()
    } else if biomol == mol_info::BIOMOL_MRNA {
        b"mRNA sequence".to_vec()
    } else {
        b"sequence".to_vec()
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:623-632
fn comment_before_semicolon(f: &AutoDefFeature) -> Vec<u8> {
    let Some(c) = f.comment.as_deref() else {
        return Vec::new();
    };
    match c.iter().position(|&b| b == b';') {
        Some(pos) => c[..pos].to_vec(),
        None => c.to_vec(),
    }
}

/// Constructs a base `CAutoDefFeatureClause`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:56-90
fn make_base_feature_clause(
    kind: ClauseKind,
    feat_idx: Option<usize>,
    loc: AutoDefLoc,
    ctx: &AutoDefContext<'_>,
) -> Clause {
    let mut c = Clause::new_root();
    c.kind = kind;
    c.feat_idx = feat_idx;
    c.biomol = ctx.biomol;
    c.location = Some(loc);

    if let Some(fi) = feat_idx {
        let f = &ctx.feats[fi];
        let (tw, chosen) = compute_feature_typeword(f, c.biomol, false, false);
        c.typeword = tw;
        c.typeword_chosen = chosen;
        c.show_typeword_first = show_typeword_first(&c.typeword);
        if f.subtype == feat_subtype::OPERON || is_gene_cluster_feat(f) {
            c.suppress_subfeatures = true;
        }
        if f.comment
            .as_deref()
            .is_some_and(|cm| contains_bytes(cm, b"alternatively spliced"))
            && (f.subtype == feat_subtype::CDREGION
                || f.subtype == feat_subtype::EXON
                || noncoding_product_feat_product(f).is_some())
        {
            c.is_alt_spliced = true;
        }
    }
    c
}

/// `CAutoDefFeatureClause::x_GetFeatureTypeWord`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:270-394
fn compute_feature_typeword(
    f: &AutoDefFeature,
    biomol: i32,
    gene_is_pseudo: bool,
    is_gene_clause: bool,
) -> (Vec<u8>, bool) {
    if is_ltr_feat(f) {
        return (b"LTR repeat region".to_vec(), true);
    }
    match f.subtype {
        feat_subtype::EXON => return (b"exon".to_vec(), true),
        feat_subtype::INTRON => return (b"intron".to_vec(), true),
        feat_subtype::D_LOOP => return (b"D-loop".to_vec(), true),
        feat_subtype::UTR_3 => return (b"3' UTR".to_vec(), true),
        feat_subtype::UTR_5 => return (b"5' UTR".to_vec(), true),
        feat_subtype::OPERON => return (b"operon".to_vec(), true),
        feat_subtype::REPEAT_REGION => {
            if is_insertion_sequence_feat(f) {
                return (b"insertion sequence".to_vec(), true);
            }
            if !is_blank(f.named_qual(b"endogenous_virus")) {
                return (b"endogenous virus".to_vec(), true);
            }
            return (b"repeat region".to_vec(), true);
        }
        feat_subtype::MISC_FEATURE => {
            if f.comment
                .as_deref()
                .is_some_and(|cm| starts_with_nocase(cm, b"control region"))
            {
                return (b"control region".to_vec(), true);
            }
        }
        feat_subtype::MISC_RECOMB => return (typeword_from_sequence(biomol), true),
        feat_subtype::BIOSRC => {
            if is_endogenous_virus_source_feat(f) {
                return (b"endogenous virus".to_vec(), true);
            }
        }
        feat_subtype::REGULATORY => {
            for (k, v) in &f.quals {
                if k == b"regulatory_class" && !is_blank(v) {
                    return (v.clone(), true);
                }
            }
        }
        _ => {}
    }

    let is_pseudo = gene_is_pseudo
        || is_pseudo_feat(f)
        || (is_gene_clause && f.gene.as_ref().is_some_and(|g| g.pseudo_is_set));

    if biomol == mol_info::BIOMOL_GENOMIC || biomol == mol_info::BIOMOL_CRNA {
        let tw = if is_pseudo {
            &b"pseudogene"[..]
        } else {
            b"gene"
        };
        return (tw.to_vec(), true);
    }
    if matches!(
        f.subtype,
        feat_subtype::RRNA | feat_subtype::SNORNA | feat_subtype::SNRNA | feat_subtype::NCRNA
    ) {
        return (Vec::new(), false);
    }
    if f.subtype == feat_subtype::PRECURSOR_RNA {
        return (b"precursor RNA".to_vec(), true);
    }
    if biomol == mol_info::BIOMOL_MRNA {
        let tw = if is_pseudo {
            &b"pseudogene mRNA"[..]
        } else {
            b"mRNA"
        };
        return (tw.to_vec(), true);
    }
    if biomol == mol_info::BIOMOL_PRE_RNA {
        let tw = if is_pseudo {
            &b"pseudogene precursor RNA"[..]
        } else {
            b"precursor RNA"
        };
        return (tw.to_vec(), true);
    }
    if biomol == mol_info::BIOMOL_OTHER_GENETIC {
        return (b"gene".to_vec(), true);
    }
    (Vec::new(), true)
}

/// `CAutoDefFakePromoterClause` constructor.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:2110-2129
pub(crate) fn make_fake_promoter_clause(
    bio_key: u32,
    bio_len: u32,
    ctx: &AutoDefContext<'_>,
) -> Clause {
    let loc = AutoDefLoc::single(bio_key, 0, bio_len.wrapping_sub(1), 0);
    let mut c = make_base_feature_clause(ClauseKind::FakePromoter, None, loc, ctx);
    c.description.clear();
    c.description_chosen = true;
    c.typeword = b"promoter region".to_vec();
    c.typeword_chosen = true;
    c.show_typeword_first = false;
    c.interval.clear();
    c
}

/// `FeatureClauseFactory`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:2342-2428
pub(crate) fn feature_clause_factory(
    feat_idx: usize,
    ctx: &AutoDefContext<'_>,
    opts: &AutoDefOptions,
    is_single_misc_feat: bool,
) -> Result<Vec<Clause>, AutoDefError> {
    let f = &ctx.feats[feat_idx];
    let subtype = f.subtype;
    if opts.is_feature_suppressed(subtype) {
        return Ok(Vec::new());
    }
    let mapped_loc = f.mapped_loc.clone();

    if subtype == feat_subtype::GENE {
        Ok(vec![make_gene_clause(feat_idx, mapped_loc, ctx, opts)])
    } else if subtype == feat_subtype::NCRNA {
        Ok(vec![make_base_feature_clause(
            ClauseKind::NcRNA,
            Some(feat_idx),
            mapped_loc,
            ctx,
        )])
    } else if subtype == feat_subtype::MOBILE_ELEMENT {
        Ok(vec![make_mobile_element_clause(feat_idx, mapped_loc, ctx)])
    } else if is_satellite_feat(f) {
        Ok(vec![make_satellite_clause(feat_idx, mapped_loc, ctx)])
    } else if matches!(
        subtype,
        feat_subtype::OTHER_RNA | feat_subtype::MISC_RNA | feat_subtype::RRNA
    ) {
        let misc = add_misc_rna_features(feat_idx, &mapped_loc, ctx, opts)?;
        if misc.is_empty() {
            Ok(vec![make_base_feature_clause(
                ClauseKind::Standard,
                Some(feat_idx),
                mapped_loc,
                ctx,
            )])
        } else {
            Ok(misc)
        }
    } else if is_promoter_feat(f) {
        Ok(vec![make_promoter_clause(feat_idx, mapped_loc, ctx)])
    } else if is_gene_cluster_feat(f) {
        Ok(vec![make_gene_cluster_clause(feat_idx, mapped_loc, ctx)])
    } else if is_control_region_feat(f) {
        Ok(vec![make_base_feature_clause(
            ClauseKind::Standard,
            Some(feat_idx),
            mapped_loc,
            ctx,
        )])
    } else if subtype == feat_subtype::MISC_FEATURE
        && is_single_misc_feat
        && is_promoter_and_5utr_feat(f)
    {
        Ok(vec![make_promoter_and_5utr_clause(feat_idx, ctx)])
    } else if subtype == feat_subtype::MISC_FEATURE {
        let mut misc = add_misc_rna_features(feat_idx, &mapped_loc, ctx, opts)?;
        if misc.is_empty() {
            misc = add_trna_and_other(feat_idx, &mapped_loc, ctx)?;
        }
        if misc.is_empty() {
            let new_clause = make_base_feature_clause(
                ClauseKind::Standard,
                Some(feat_idx),
                mapped_loc.clone(),
                ctx,
            );
            let is_noncoding = noncoding_product_feat_product(f).is_some();
            if !is_single_misc_feat
                && (opts.misc_feat_rule == MiscFeatRule::Delete
                    || (opts.misc_feat_rule == MiscFeatRule::NoncodingProductFeat && !is_noncoding))
            {
                // discard
            } else if opts.misc_feat_rule == MiscFeatRule::CommentFeat {
                if f.comment.as_deref().is_some_and(|cm| !is_blank(cm)) {
                    misc.push(make_misc_comment_clause(feat_idx, mapped_loc, ctx));
                }
            } else {
                misc.push(new_clause);
            }
        }
        Ok(misc)
    } else {
        Ok(vec![make_base_feature_clause(
            ClauseKind::Standard,
            Some(feat_idx),
            mapped_loc,
            ctx,
        )])
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:486-501
fn make_gene_clause(
    feat_idx: usize,
    loc: AutoDefLoc,
    ctx: &AutoDefContext<'_>,
    opts: &AutoDefOptions,
) -> Clause {
    let f = &ctx.feats[feat_idx];
    let mut c = make_base_feature_clause(ClauseKind::Gene, Some(feat_idx), loc, ctx);
    if let Some(gref) = f.gene.as_ref() {
        c.gene_name = gene_name_from_ref(gref, opts.suppress_locus_tags);
        if let Some(allele) = gref.allele.as_deref() {
            let mut a = allele.to_vec();
            if !starts_with_nocase(&a, &c.gene_name) {
                if !a.starts_with(b"-") {
                    let mut tmp = Vec::with_capacity(1 + a.len());
                    tmp.push(b'-');
                    tmp.extend_from_slice(&a);
                    a = tmp;
                }
                let mut tmp = Vec::with_capacity(c.gene_name.len() + a.len());
                tmp.extend_from_slice(&c.gene_name);
                tmp.extend_from_slice(&a);
                a = tmp;
            }
            c.allele_name = a;
        }
    }
    c.gene_is_pseudo = is_pseudo_feat(f);
    c.has_gene = true;
    c
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1611-1683
fn make_mobile_element_clause(
    feat_idx: usize,
    loc: AutoDefLoc,
    ctx: &AutoDefContext<'_>,
) -> Clause {
    let f = &ctx.feats[feat_idx];
    let mut c = make_base_feature_clause(ClauseKind::MobileElement, Some(feat_idx), loc, ctx);
    let mut name = f.named_qual(b"mobile_element_type");
    if let Some(rest) = name.strip_prefix(b"other:") {
        name = rest;
    }
    c.pluralizable = true;
    if is_blank(name) {
        c.description.clear();
        c.show_typeword_first = false;
        c.typeword = b"mobile element".to_vec();
    } else {
        let mut found_keyword = false;
        for &kw in MOBILE_ELEMENT_KEYWORDS {
            if found_keyword {
                break;
            }
            if name.starts_with(kw) {
                c.typeword = kw.to_vec();
                if name == kw {
                    c.show_typeword_first = false;
                    c.description.clear();
                } else {
                    c.show_typeword_first = true;
                    c.description = truncate_spaces_both(&name[kw.len()..]).to_vec();
                }
                if name.get(kw.len()) == Some(&b'-') {
                    c.pluralizable = false;
                }
                found_keyword = true;
            } else if name.ends_with(kw) {
                c.typeword = kw.to_vec();
                c.show_typeword_first = false;
                c.description = truncate_spaces_both(&name[..name.len() - kw.len()]).to_vec();
                found_keyword = true;
            } else if let Some(pos) = find_bytes_from(name, kw, 0) {
                if is_c_space(name[pos]) {
                    c.typeword.clear();
                    c.show_typeword_first = false;
                    c.description = name[pos..].to_vec();
                    c.pluralizable = false;
                }
            }
        }
        if !found_keyword {
            c.typeword = b"mobile element".to_vec();
            c.description = name.to_vec();
        }
    }
    if c.typeword.eq_ignore_ascii_case(b"integron") {
        c.show_typeword_first = false;
    }
    c.description_chosen = true;
    c.typeword_chosen = true;
    c.product_name.clear();
    c.product_name_chosen = true;
    c.description = truncate_spaces_both(&c.description).to_vec();
    if let Some(rest) = c.description.strip_prefix(b":") {
        c.description = truncate_spaces_both(rest).to_vec();
    }
    if c.description == b"unnamed" {
        c.description.clear();
    }
    c
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1715-1745
fn make_satellite_clause(feat_idx: usize, loc: AutoDefLoc, ctx: &AutoDefContext<'_>) -> Clause {
    let f = &ctx.feats[feat_idx];
    let mut c = make_base_feature_clause(ClauseKind::Satellite, Some(feat_idx), loc, ctx);
    let mut comment = f.named_qual(b"satellite");
    if let Some(pos) = comment.iter().position(|&b| b == b';') {
        comment = &comment[..pos];
    }
    let mut out = comment.to_vec();
    let len = if out.starts_with(b"minisatellite") {
        13
    } else if out.starts_with(b"microsatellite") {
        14
    } else if out.starts_with(b"satellite") {
        9
    } else {
        let mut prefixed = Vec::with_capacity(10 + out.len());
        prefixed.extend_from_slice(b"satellite ");
        prefixed.extend_from_slice(&out);
        out = prefixed;
        0
    };
    if len > 0 && out.get(len) == Some(&b':') {
        out[len] = b' ';
    }
    c.description = out;
    c.description_chosen = true;
    c.typeword = b"sequence".to_vec();
    c.typeword_chosen = true;
    c
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1760-1768
fn make_promoter_clause(feat_idx: usize, loc: AutoDefLoc, ctx: &AutoDefContext<'_>) -> Clause {
    let mut c = make_base_feature_clause(ClauseKind::Promoter, Some(feat_idx), loc, ctx);
    c.description.clear();
    c.description_chosen = true;
    c.typeword = b"promoter region".to_vec();
    c.typeword_chosen = true;
    c.interval.clear();
    c
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:2000-2024
fn make_gene_cluster_clause(feat_idx: usize, loc: AutoDefLoc, ctx: &AutoDefContext<'_>) -> Clause {
    let f = &ctx.feats[feat_idx];
    let mut c = make_base_feature_clause(ClauseKind::GeneCluster, Some(feat_idx), loc, ctx);
    c.pluralizable = false;
    c.show_typeword_first = false;
    let comment = f.comment.as_deref().unwrap_or(b"");
    let (pos, tw) = if let Some(p) = find_bytes_from(comment, b"gene cluster", 0) {
        (Some(p), &b"gene cluster"[..])
    } else {
        (
            find_bytes_from(comment, b"gene locus", 0),
            &b"gene locus"[..],
        )
    };
    c.typeword = tw.to_vec();
    c.typeword_chosen = true;
    let slice = match pos {
        Some(p) => &comment[..p],
        None => comment,
    };
    c.description = truncate_spaces_both(slice).to_vec();
    c.description_chosen = true;
    c.suppress_subfeatures = true;
    c
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:2039-2058
fn make_misc_comment_clause(feat_idx: usize, loc: AutoDefLoc, ctx: &AutoDefContext<'_>) -> Clause {
    let f = &ctx.feats[feat_idx];
    let mut c = make_base_feature_clause(ClauseKind::MiscComment, Some(feat_idx), loc, ctx);
    if f.comment.is_some() {
        c.description = comment_before_semicolon(f);
        c.description_chosen = true;
    }
    if let Some(stripped) = c.description.strip_suffix(b" sequence") {
        c.description = stripped.to_vec();
        c.typeword = b"sequence".to_vec();
        c.typeword_chosen = true;
    } else {
        c.typeword = typeword_from_sequence(c.biomol);
        c.typeword_chosen = true;
    }
    c.interval.clear();
    c
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:2174-2193
fn make_promoter_and_5utr_clause(feat_idx: usize, ctx: &AutoDefContext<'_>) -> Clause {
    let loc = AutoDefLoc::single(ctx.bio_key, 0, ctx.bio_len.wrapping_sub(1), 0);
    let mut c = make_base_feature_clause(ClauseKind::PromoterAnd5UTR, Some(feat_idx), loc, ctx);
    c.description = b"promoter region and 5' UTR".to_vec();
    c.description_chosen = true;
    c.typeword.clear();
    c.typeword_chosen = true;
    c.show_typeword_first = false;
    c.interval = b"genomic sequence".to_vec();
    c
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:2072-2098
fn make_parsed_region_clause(
    feat_idx: usize,
    loc: AutoDefLoc,
    product: &[u8],
    ctx: &AutoDefContext<'_>,
) -> Clause {
    let mut c = make_base_feature_clause(ClauseKind::ParsedRegion, Some(feat_idx), loc, ctx);
    let elements = get_misc_rna_elements(product);
    if elements.is_empty() {
        c.description = product.to_vec();
    } else {
        let last = elements.last().cloned().unwrap_or_default();
        let mut desc = Vec::new();
        for el in &elements {
            if !is_blank(&desc) {
                desc.extend_from_slice(b", ");
                if *el == last {
                    desc.extend_from_slice(b"and ");
                }
            }
            desc.extend_from_slice(el);
            if contains_bytes(el, b"RNA") && !el.ends_with(b"gene") && !el.ends_with(b"genes") {
                desc.extend_from_slice(b" gene");
            }
        }
        c.description = desc;
    }
    c.description_chosen = true;
    c.typeword.clear();
    c.typeword_chosen = true;
    c.interval = b"region".to_vec();
    c
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1919-1981
fn make_parsed_clause(
    feat_idx: usize,
    mut loc: AutoDefLoc,
    is_first: bool,
    is_last: bool,
    ctx: &AutoDefContext<'_>,
) -> Clause {
    loc.partial5 = loc.partial5 && is_first;
    loc.partial3 = loc.partial3 && is_last;
    make_base_feature_clause(ClauseKind::Parsed, Some(feat_idx), loc, ctx)
}

fn set_misc_rna_word(c: &mut Clause, phrase: &[u8]) {
    let word_type = get_rna_misc_word_type(phrase);
    match word_type {
        RnaMiscWord::InternalSpacer
        | RnaMiscWord::ExternalSpacer
        | RnaMiscWord::RnaIntergenicSpacer
        | RnaMiscWord::IntergenicSpacer => {
            let item = get_rna_misc_word(word_type);
            if let Some(rest) = phrase.strip_prefix(item) {
                c.show_typeword_first = true;
                c.description = rest.to_vec();
            } else {
                c.show_typeword_first = false;
                let pos = find_bytes_from(phrase, item, 0).unwrap_or(phrase.len());
                c.description = phrase[..pos].to_vec();
            }
            if phrase.ends_with(b" region")
                && (!c.show_typeword_first || c.description != b" region")
            {
                let mut tw = item.to_vec();
                tw.extend_from_slice(b" region");
                c.typeword = tw;
            } else {
                c.typeword = item.to_vec();
            }
            c.typeword_chosen = true;
        }
        RnaMiscWord::Rna => {
            c.description = phrase.strip_suffix(b" gene").unwrap_or(phrase).to_vec();
            c.typeword = b"gene".to_vec();
            c.typeword_chosen = true;
            c.show_typeword_first = false;
        }
        RnaMiscWord::Trna => {
            if let Some((gene_name, prod_name)) = parse_trna_string(phrase) {
                c.typeword_chosen = true;
                c.gene_name = gene_name;
                if !is_blank(&c.gene_name) {
                    c.has_gene = true;
                }
                c.product_name = prod_name;
                c.product_name_chosen = true;
                c.description = format_gene_and_product(&c.gene_name, &c.product_name);
            } else {
                c.description = phrase.to_vec();
            }
            c.typeword = b"gene".to_vec();
            c.typeword_chosen = true;
            c.show_typeword_first = false;
        }
        RnaMiscWord::Unrecognized => {}
    }
    c.description = truncate_spaces_both(&c.description).to_vec();
    c.description_chosen = true;
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:595-604,1984-1997
fn make_parsed_trna_clause(
    feat_idx: usize,
    loc: AutoDefLoc,
    comment: &[u8],
    is_first: bool,
    is_last: bool,
    ctx: &AutoDefContext<'_>,
) -> Option<Clause> {
    let (gene_name, product_name) = parse_trna_string(comment)?;
    let mut c = make_parsed_clause(feat_idx, loc, is_first, is_last, ctx);
    c.kind = ClauseKind::ParsedTRNA;
    c.typeword = b"gene".to_vec();
    c.typeword_chosen = true;
    c.gene_name = gene_name;
    if !is_blank(&c.gene_name) {
        c.has_gene = true;
    }
    c.product_name = product_name;
    c.product_name_chosen = true;
    Some(c)
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1793-1906
fn make_parsed_intergenic_spacer_clause(
    feat_idx: usize,
    loc: AutoDefLoc,
    description: &[u8],
    is_first: bool,
    is_last: bool,
    ctx: &AutoDefContext<'_>,
) -> Clause {
    let f = &ctx.feats[feat_idx];
    let mut c =
        make_base_feature_clause(ClauseKind::ParsedIntergenicSpacer, Some(feat_idx), loc, ctx);
    let init_comment = comment_before_semicolon(f);
    init_intergenic_spacer(&mut c, &init_comment);
    if !is_blank(description) {
        let slice = match find_bytes_from(description, b"intergenic spacer", 0) {
            Some(pos) => truncate_spaces_both(&description[..pos]),
            None => description,
        };
        c.description = slice.to_vec();
        c.description_chosen = true;
    }
    c.typeword = b"intergenic spacer".to_vec();
    c.typeword_chosen = true;
    if let Some(l) = c.location.as_mut() {
        l.partial5 = l.partial5 && is_first;
        l.partial3 = l.partial3 && is_last;
    }
    c.interval = simple_partial_interval(c.location.as_ref().is_some_and(AutoDefLoc::is_partial));
    if description.ends_with(b" region") && !c.typeword.ends_with(b"region") {
        c.typeword.extend_from_slice(b" region");
    }
    c
}

fn init_intergenic_spacer(c: &mut Clause, comment: &[u8]) {
    c.typeword = b"intergenic spacer".to_vec();
    c.typeword_chosen = true;
    c.show_typeword_first = false;
    c.pluralizable = false;
    if let Some(rest) = comment.strip_prefix(b"may contain ") {
        c.description = rest.to_vec();
        c.description_chosen = true;
        c.typeword.clear();
        c.typeword_chosen = true;
        c.interval = b"region".to_vec();
    } else {
        let mut s = comment.strip_prefix(b"contains ").unwrap_or(comment);
        if let Some(rest) = s.strip_prefix(b"intergenic spacer") {
            s = rest;
            if is_blank(s) {
                c.show_typeword_first = false;
                c.description.clear();
                c.description_chosen = true;
            } else {
                s = truncate_spaces_both(s);
                if s.starts_with(b"and ") {
                    c.description.clear();
                    c.description_chosen = true;
                    c.show_typeword_first = false;
                } else {
                    c.description = s.to_vec();
                    c.description_chosen = true;
                    c.show_typeword_first = true;
                }
            }
        } else if let Some(pos) = find_bytes_from(s, b"intergenic spacer", 0) {
            c.description = truncate_spaces_both(&s[..pos]).to_vec();
            c.description_chosen = true;
            c.show_typeword_first = false;
        }
        c.interval =
            simple_partial_interval(c.location.as_ref().is_some_and(AutoDefLoc::is_partial));
    }
}

fn simple_partial_interval(is_partial: bool) -> Vec<u8> {
    if is_partial {
        b"partial sequence".to_vec()
    } else {
        b"complete sequence".to_vec()
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:2227-2313
fn add_misc_rna_features(
    feat_idx: usize,
    mapped_loc: &AutoDefLoc,
    ctx: &AutoDefContext<'_>,
    _opts: &AutoDefOptions,
) -> Result<Vec<Clause>, AutoDefError> {
    let f = &ctx.feats[feat_idx];
    let mut comment: Vec<u8> = Vec::new();
    if f.is_rna {
        let q = f.named_qual(b"product");
        if !is_blank(q) {
            comment = q.to_vec();
        } else if let Some(name) = f.rna_ext_name.as_deref() {
            comment = name.to_vec();
        } else if let Some(prod) = f.rna_gen_product.as_deref() {
            comment = prod.to_vec();
        }
    }
    if (comment == b"misc_RNA" || is_blank(&comment)) && f.comment.is_some() {
        comment = f.comment.clone().unwrap_or_default();
    }
    if is_blank(&comment) || !contains_bytes(&comment, b"spacer") {
        return Ok(Vec::new());
    }
    let mut is_region = false;
    let mut slice = comment.as_slice();
    if let Some(rest) = slice.strip_prefix(b"contains ") {
        slice = rest;
    }
    if let Some(rest) = slice.strip_prefix(b"may contain ") {
        slice = rest;
        is_region = true;
    }
    if let Some(pos) = slice.iter().position(|&b| b == b';') {
        slice = &slice[..pos];
    }

    let mut out = Vec::new();
    if is_region {
        out.push(make_parsed_region_clause(
            feat_idx,
            mapped_loc.clone(),
            slice,
            ctx,
        ));
    } else {
        let elements = get_misc_rna_elements(slice);
        if !elements.is_empty() {
            let front = elements.first().cloned().unwrap_or_default();
            let back = elements.last().cloned().unwrap_or_default();
            for s in elements {
                let mut cl =
                    make_parsed_clause(feat_idx, mapped_loc.clone(), s == front, s == back, ctx);
                set_misc_rna_word(&mut cl, &s);
                out.push(cl);
            }
        } else {
            let elements = get_trna_intergenic_spacer_clause_phrases(slice);
            if !elements.is_empty() {
                let front = elements.first().cloned().unwrap_or_default();
                let back = elements.last().cloned().unwrap_or_default();
                for s in elements {
                    if contains_bytes(&s, b"intergenic spacer") {
                        out.push(make_parsed_intergenic_spacer_clause(
                            feat_idx,
                            mapped_loc.clone(),
                            &s,
                            s == front,
                            s == back,
                            ctx,
                        ));
                    } else if let Some(trna) = make_parsed_trna_clause(
                        feat_idx,
                        mapped_loc.clone(),
                        &s,
                        s == front,
                        s == back,
                        ctx,
                    ) {
                        out.push(trna);
                    }
                }
            } else {
                out.push(make_parsed_intergenic_spacer_clause(
                    feat_idx,
                    mapped_loc.clone(),
                    slice,
                    true,
                    true,
                    ctx,
                ));
            }
        }
    }
    Ok(out)
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:2316-2339
// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:2000-2017
fn add_trna_and_other(
    feat_idx: usize,
    mapped_loc: &AutoDefLoc,
    ctx: &AutoDefContext<'_>,
) -> Result<Vec<Clause>, AutoDefError> {
    let f = &ctx.feats[feat_idx];
    let Some(comment) = misc_feature_comment(f) else {
        return Ok(Vec::new());
    };
    let mut phrases = get_feature_clause_phrases(comment);
    if phrases.len() < 2 {
        return Ok(Vec::new());
    }
    let last = phrases.pop().unwrap();
    let mut out = Vec::new();
    let mut first = true;
    for phrase in phrases {
        if let Some(cl) = clause_from_phrase(&phrase, feat_idx, mapped_loc, first, false, ctx) {
            out.push(cl);
        }
        first = false;
    }
    if let Some(cl) = clause_from_phrase(&last, feat_idx, mapped_loc, first, true, ctx) {
        out.push(cl);
    }
    Ok(out)
}

fn clause_from_phrase(
    phrase: &[u8],
    feat_idx: usize,
    mapped_loc: &AutoDefLoc,
    first: bool,
    last: bool,
    ctx: &AutoDefContext<'_>,
) -> Option<Clause> {
    if phrase == b"control region" || phrase == b"D-loop" {
        let mut c = make_parsed_clause(feat_idx, mapped_loc.clone(), first, last, ctx);
        c.typeword = phrase.to_vec();
        c.typeword_chosen = true;
        c.show_typeword_first = false;
        Some(c)
    } else if get_rna_misc_word_type(phrase) != RnaMiscWord::Unrecognized {
        let mut c = make_parsed_clause(feat_idx, mapped_loc.clone(), first, last, ctx);
        set_misc_rna_word(&mut c, phrase);
        Some(c)
    } else {
        make_parsed_trna_clause(feat_idx, mapped_loc.clone(), phrase, first, last, ctx)
    }
}

fn format_gene_and_product(gene: &[u8], product: &[u8]) -> Vec<u8> {
    if !is_blank(gene) && !is_blank(product) {
        let mut out = Vec::with_capacity(product.len() + gene.len() + 3);
        out.extend_from_slice(product);
        out.extend_from_slice(b" (");
        out.extend_from_slice(gene);
        out.push(b')');
        out
    } else if !is_blank(gene) {
        gene.to_vec()
    } else if !is_blank(product) {
        product.to_vec()
    } else {
        Vec::new()
    }
}

impl ClauseArena {
    /// `CAutoDefFeatureClause::IsRecognizedFeature` and subclass overrides.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:184-219
    pub(crate) fn is_recognized_feature(&self, id: ClauseId, feats: &[AutoDefFeature]) -> bool {
        let c = self.get(id);
        match c.kind {
            ClauseKind::Parsed
            | ClauseKind::ParsedTRNA
            | ClauseKind::MiscComment
            | ClauseKind::ParsedRegion
            | ClauseKind::PromoterAnd5UTR
            | ClauseKind::UnknownGeneList
            | ClauseKind::ExonList { .. } => return true,
            ClauseKind::FakePromoter | ClauseKind::Root => return false,
            _ => {}
        }
        let Some(fi) = c.feat_idx else {
            return false;
        };
        let f = &feats[fi];
        let st = f.subtype;
        matches!(
            st,
            feat_subtype::UTR_3
                | feat_subtype::UTR_5
                | feat_subtype::CDREGION
                | feat_subtype::GENE
                | feat_subtype::MRNA
                | feat_subtype::OPERON
                | feat_subtype::EXON
                | feat_subtype::INTRON
                | feat_subtype::RRNA
                | feat_subtype::TRNA
                | feat_subtype::OTHER_RNA
                | feat_subtype::MISC_RNA
                | feat_subtype::NCRNA
                | feat_subtype::PRE_RNA
                | feat_subtype::TMRNA
                | feat_subtype::D_LOOP
                | feat_subtype::REGULATORY
                | feat_subtype::MISC_RECOMB
        ) || is_ltr_feat(f)
            || noncoding_product_feat_product(f).is_some()
            || self.is_mobile_element(id, feats)
            || self.is_insertion_sequence(id, feats)
            || is_control_region_feat(f)
            || is_endogenous_virus_source_feat(f)
            || is_satellite_feat(f)
            || self.is_promoter(id, feats)
            || is_gene_cluster_feat(f)
            || (self.main_feature_subtype(id, feats) == feat_subtype::REPEAT_REGION
                && !is_blank(f.named_qual(b"endogenous_virus")))
    }

    pub(crate) fn is_mobile_element(&self, id: ClauseId, feats: &[AutoDefFeature]) -> bool {
        let c = self.get(id);
        match c.kind {
            ClauseKind::MobileElement => true,
            ClauseKind::FakePromoter
            | ClauseKind::Root
            | ClauseKind::UnknownGeneList
            | ClauseKind::ExonList { .. } => false,
            _ => c
                .feat_idx
                .is_some_and(|fi| feats[fi].subtype == feat_subtype::MOBILE_ELEMENT),
        }
    }

    pub(crate) fn is_insertion_sequence(&self, id: ClauseId, feats: &[AutoDefFeature]) -> bool {
        let c = self.get(id);
        if matches!(
            c.kind,
            ClauseKind::FakePromoter
                | ClauseKind::Root
                | ClauseKind::UnknownGeneList
                | ClauseKind::ExonList { .. }
        ) {
            return false;
        }
        c.feat_idx
            .is_some_and(|fi| is_insertion_sequence_feat(&feats[fi]))
    }

    pub(crate) fn is_endogenous_virus_source(
        &self,
        id: ClauseId,
        feats: &[AutoDefFeature],
    ) -> bool {
        let c = self.get(id);
        if matches!(
            c.kind,
            ClauseKind::FakePromoter
                | ClauseKind::Root
                | ClauseKind::UnknownGeneList
                | ClauseKind::ExonList { .. }
        ) {
            return false;
        }
        c.feat_idx
            .is_some_and(|fi| is_endogenous_virus_source_feat(&feats[fi]))
    }

    pub(crate) fn is_gene_cluster(&self, id: ClauseId, feats: &[AutoDefFeature]) -> bool {
        let c = self.get(id);
        match c.kind {
            ClauseKind::GeneCluster => true,
            ClauseKind::FakePromoter
            | ClauseKind::Root
            | ClauseKind::UnknownGeneList
            | ClauseKind::ExonList { .. } => false,
            _ => c
                .feat_idx
                .is_some_and(|fi| is_gene_cluster_feat(&feats[fi])),
        }
    }

    pub(crate) fn is_noncoding_product(&self, id: ClauseId, feats: &[AutoDefFeature]) -> bool {
        let c = self.get(id);
        if matches!(
            c.kind,
            ClauseKind::FakePromoter
                | ClauseKind::Root
                | ClauseKind::UnknownGeneList
                | ClauseKind::ExonList { .. }
        ) {
            return false;
        }
        c.feat_idx
            .is_some_and(|fi| noncoding_product_feat_product(&feats[fi]).is_some())
    }

    pub(crate) fn is_satellite(&self, id: ClauseId, feats: &[AutoDefFeature]) -> bool {
        let c = self.get(id);
        match c.kind {
            ClauseKind::Satellite => true,
            ClauseKind::FakePromoter
            | ClauseKind::Root
            | ClauseKind::UnknownGeneList
            | ClauseKind::ExonList { .. } => false,
            _ => c.feat_idx.is_some_and(|fi| is_satellite_feat(&feats[fi])),
        }
    }

    pub(crate) fn is_promoter(&self, id: ClauseId, feats: &[AutoDefFeature]) -> bool {
        let c = self.get(id);
        match c.kind {
            ClauseKind::Promoter | ClauseKind::FakePromoter | ClauseKind::PromoterAnd5UTR => true,
            ClauseKind::Root | ClauseKind::UnknownGeneList | ClauseKind::ExonList { .. } => false,
            _ => c.feat_idx.is_some_and(|fi| is_promoter_feat(&feats[fi])),
        }
    }

    pub(crate) fn is_partial(&self, id: ClauseId) -> bool {
        let c = self.get(id);
        if !c.is_feature_clause() {
            return false;
        }
        c.location.as_ref().is_some_and(AutoDefLoc::is_partial)
    }

    pub(crate) fn compare_clause_loc(&self, id: ClauseId, loc: &AutoDefLoc) -> LocCompare {
        let c = self.get(id);
        if !c.is_feature_clause() {
            return LocCompare::NoOverlap;
        }
        c.location
            .as_ref()
            .map_or(LocCompare::NoOverlap, |own| own.compare_overlapping(loc))
    }

    pub(crate) fn same_strand_clause(&self, id: ClauseId, loc: &AutoDefLoc) -> bool {
        let c = self.get(id);
        if !c.is_feature_clause() {
            return false;
        }
        c.location.as_ref().is_some_and(|own| own.same_strand(loc))
    }

    pub(crate) fn add_to_location(
        &mut self,
        id: ClauseId,
        loc: &AutoDefLoc,
        also_set_partials: bool,
    ) {
        if !self.get(id).is_feature_clause() {
            return;
        }
        if let Some(own) = self.get_mut(id).location.as_mut() {
            own.add_to_location(loc, also_set_partials, false);
        }
    }

    /// `CAutoDefFeatureClause::ShouldRemoveExons` & `IsExonWithNumber`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1472-1511
    pub(crate) fn should_remove_exons(&self, id: ClauseId, feats: &[AutoDefFeature]) -> bool {
        if !self.get(id).is_feature_clause() {
            return false;
        }
        let st = self.main_feature_subtype(id, feats);
        if st == feat_subtype::MRNA {
            false
        } else if st == feat_subtype::CDREGION {
            if self.is_partial(id) {
                for &opt in &self.get(id).subclauses {
                    if let Some(sub) = opt {
                        if self.is_exon_with_number(sub, feats) {
                            return false;
                        }
                    }
                }
                true
            } else {
                true
            }
        } else {
            true
        }
    }

    fn is_exon_with_number(&self, id: ClauseId, feats: &[AutoDefFeature]) -> bool {
        let c = self.get(id);
        if !c.is_feature_clause() {
            return false;
        }
        let Some(fi) = c.feat_idx else {
            return false;
        };
        let f = &feats[fi];
        f.subtype == feat_subtype::EXON
            && f.quals.iter().any(|(k, v)| k == b"number" && !is_blank(v))
    }

    /// `Label` dispatch across all clause subclasses.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1060-1076
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:260-265,1563-1570,1646-1662
    pub(crate) fn label_clause(
        &mut self,
        id: ClauseId,
        ctx: &AutoDefContext<'_>,
        opts: &AutoDefOptions,
        suppress_allele: bool,
    ) -> Result<(), AutoDefError> {
        let kind = self.get(id).kind.clone();
        match kind {
            ClauseKind::Root => {
                let subs: Vec<ClauseId> =
                    self.get(id).subclauses.iter().flatten().copied().collect();
                for sub in subs {
                    self.label_clause(sub, ctx, opts, suppress_allele)?;
                }
            }
            ClauseKind::UnknownGeneList => {
                let c = self.get_mut(id);
                if c.subclauses.len() > 1 {
                    c.make_plural = true;
                }
                c.description = b"unknown".to_vec();
                c.description_chosen = true;
            }
            ClauseKind::ExonList { suppress_final_and } => {
                let subs: Vec<ClauseId> =
                    self.get(id).subclauses.iter().flatten().copied().collect();
                let desc = if subs.len() > 2 {
                    let first = self.get(subs[0]).description.as_slice();
                    let last = self.get(*subs.last().unwrap()).description.as_slice();
                    let mut d = Vec::with_capacity(first.len() + 9 + last.len());
                    d.extend_from_slice(first);
                    d.extend_from_slice(b" through ");
                    d.extend_from_slice(last);
                    d
                } else {
                    let listed = self.list_clauses(id, false, suppress_final_and, ctx.feats)?;
                    let slice = listed
                        .strip_prefix(b"exons")
                        .or_else(|| listed.strip_prefix(b"exon"))
                        .unwrap_or(&listed);
                    truncate_spaces_both(slice).to_vec()
                };
                let c = self.get_mut(id);
                c.description = desc;
                if !is_blank(&c.description) {
                    c.description_chosen = true;
                }
            }
            ClauseKind::MobileElement | ClauseKind::Satellite | ClauseKind::GeneCluster => {
                self.get_mut(id).description_chosen = true;
                let iv = self.get_generic_interval(id, ctx, opts, suppress_allele)?;
                self.get_mut(id).interval = iv;
            }
            ClauseKind::Promoter | ClauseKind::ParsedIntergenicSpacer | ClauseKind::MiscComment => {
                self.get_mut(id).description_chosen = true;
            }
            ClauseKind::ParsedRegion | ClauseKind::FakePromoter | ClauseKind::PromoterAnd5UTR => {}
            ClauseKind::Standard
            | ClauseKind::Gene
            | ClauseKind::NcRNA
            | ClauseKind::Parsed
            | ClauseKind::ParsedTRNA => {
                let Some(fi) = self.get(id).feat_idx else {
                    return Ok(());
                };
                let f = &ctx.feats[fi];
                let is_gene = matches!(kind, ClauseKind::Gene);
                if !self.get(id).typeword_chosen {
                    let (tw, chosen) = compute_feature_typeword(
                        f,
                        self.get(id).biomol,
                        self.get(id).gene_is_pseudo,
                        is_gene,
                    );
                    let c = self.get_mut(id);
                    c.typeword = tw;
                    c.typeword_chosen = chosen;
                    c.show_typeword_first = show_typeword_first(&c.typeword);
                    c.pluralizable = true;
                }
                if !self.get(id).product_name_chosen {
                    let (prod, chosen) = self.compute_product_name(id, f, opts);
                    let c = self.get_mut(id);
                    c.product_name = prod;
                    c.product_name_chosen = chosen;
                }
                if !self.get(id).description_chosen {
                    let (desc, chosen) = self.compute_description(id, f, opts);
                    let c = self.get_mut(id);
                    c.description = desc;
                    c.description_chosen = chosen;
                }
                let iv = self.get_generic_interval(id, ctx, opts, suppress_allele)?;
                self.get_mut(id).interval = iv;
            }
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:521-531,651-754,1536-1593
    fn compute_product_name(
        &self,
        id: ClauseId,
        f: &AutoDefFeature,
        opts: &AutoDefOptions,
    ) -> (Vec<u8>, bool) {
        let c = self.get(id);
        match c.kind {
            ClauseKind::Gene => {
                if let Some(desc) = f.gene.as_ref().and_then(|g| g.desc.as_deref()) {
                    if desc != c.gene_name.as_slice() {
                        return (desc.to_vec(), true);
                    }
                }
                return (c.product_name.clone(), false);
            }
            ClauseKind::NcRNA => {
                let mut prod = Vec::new();
                let mut class = Vec::new();
                if let Some(name) = f.rna_ext_name.as_deref() {
                    if !name.eq_ignore_ascii_case(b"ncRNA") {
                        prod = name.to_vec();
                    }
                } else {
                    if let Some(p) = f.rna_gen_product.as_deref() {
                        prod = p.to_vec();
                    }
                    if let Some(cl) = f.rna_gen_class.as_deref() {
                        class = cl.to_vec();
                    }
                }
                if is_blank(&prod) {
                    prod = f.named_qual(b"product").to_vec();
                }
                if is_blank(&class) {
                    class = f.named_qual(b"ncRNA_class").to_vec();
                }
                if class.eq_ignore_ascii_case(b"other") {
                    class.clear();
                }
                replace_in_place(&mut class, b"_", b" ");
                let ncrna_comment = comment_before_semicolon(f);
                let out = if !is_blank(&prod) {
                    if !is_blank(&class) {
                        let mut v = Vec::with_capacity(prod.len() + 1 + class.len());
                        v.extend_from_slice(&prod);
                        v.push(b' ');
                        v.extend_from_slice(&class);
                        v
                    } else {
                        prod
                    }
                } else if !is_blank(&class) {
                    class
                } else if opts.use_ncrna_comment && !is_blank(&ncrna_comment) {
                    ncrna_comment
                } else {
                    b"non-coding RNA".to_vec()
                };
                return (out, true);
            }
            _ => {}
        }

        let st = f.subtype;
        if st == feat_subtype::MISC_FEATURE {
            if let Some(p) = noncoding_product_feat_product(f) {
                return (p, true);
            }
        }
        // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:657-670
        if st == feat_subtype::CDREGION && f.pseudo_is_set && f.comment.is_some() {
            let cm = f.comment.as_deref().unwrap_or(b"");
            if !is_blank(cm) {
                return (comment_before_semicolon(f), true);
            }
            return (Vec::new(), false);
        }
        if st == feat_subtype::TMRNA {
            return (b"tmRNA".to_vec(), true);
        }
        if f.is_rna {
            let mut p = f.rna_product_name.clone();
            if is_blank(&p) {
                if let Some(cm) = f.comment.as_deref() {
                    p = cm.to_vec();
                }
            }
            return (p, true);
        }
        if st == feat_subtype::REGULATORY {
            return (c.product_name.clone(), true);
        }
        if st == feat_subtype::MISC_RECOMB {
            for (k, v) in &f.quals {
                if k == b"recombination_class" && !is_blank(v) {
                    return (v.clone(), true);
                }
            }
            return (comment_before_semicolon(f), true);
        }
        if st == feat_subtype::EXON || st == feat_subtype::INTRON {
            return exon_description(f);
        }

        let mut label = Vec::new();
        if st == feat_subtype::CDREGION && !opts.is_feature_suppressed(feat_subtype::MAT_PEPTIDE_AA)
        {
            if let Some(prot_lbl) = f.cds_prot_label.as_deref() {
                label = prot_lbl.to_vec();
                if f.partial {
                    if let Some(mat_name) = f.cds_single_mat_peptide_no_sig.as_deref() {
                        if !mat_name.is_empty() {
                            if label.is_empty() {
                                label = mat_name.to_vec();
                            } else {
                                label.extend_from_slice(b", ");
                                label.extend_from_slice(mat_name);
                                label.extend_from_slice(b" region,");
                            }
                        }
                    }
                }
            }
        }
        if is_blank(&label) {
            label = feature_content_label(f);
        }
        if (st == feat_subtype::CDREGION && label == b"CDS")
            || (st == feat_subtype::MRNA && label == b"mRNA")
        {
            label.clear();
        }
        if st == feat_subtype::MRNA {
            if let Some(rest) = label.strip_prefix(b"mRNA-") {
                label = rest.to_vec();
            }
        } else if st == feat_subtype::RRNA {
            if let Some(rest) = label.strip_prefix(b"rRNA-") {
                label = rest.to_vec();
            }
        }
        if !is_blank(&label) {
            (label, true)
        } else {
            (Vec::new(), false)
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:773-866
    fn compute_description(
        &mut self,
        id: ClauseId,
        f: &AutoDefFeature,
        opts: &AutoDefOptions,
    ) -> (Vec<u8>, bool) {
        let st = f.subtype;
        if st == feat_subtype::EXON || st == feat_subtype::INTRON {
            return exon_description(f);
        }
        let tw = self.get(id).typeword.clone();
        if tw == b"insertion sequence" {
            let desc = f.named_qual(b"insertion_seq");
            return if desc == b"unnamed" || is_blank(desc) {
                (Vec::new(), false)
            } else {
                (desc.to_vec(), true)
            };
        }
        if st == feat_subtype::REPEAT_REGION {
            if tw == b"endogenous virus" {
                let desc = f.named_qual(b"endogenous_virus");
                return if desc == b"unnamed" || is_blank(desc) {
                    (Vec::new(), false)
                } else {
                    (desc.to_vec(), true)
                };
            }
            let mut desc = f.named_qual(b"rpt_family").to_vec();
            if is_blank(&desc) {
                if let Some(cm) = f.comment.as_deref() {
                    desc = if is_ltr_feat(f) {
                        cm.strip_suffix(b" LTR").unwrap_or(cm).to_vec()
                    } else {
                        cm.to_vec()
                    };
                }
            }
            return (desc, true);
        }
        if st == feat_subtype::BIOSRC && tw == b"endogenous virus" {
            if let Some(names) = f.biosrc_endogenous_virus_names.as_deref() {
                for name in names {
                    if name != b"unnamed" && !is_blank(name) {
                        return (name.clone(), true);
                    }
                }
            }
            return (Vec::new(), false);
        }
        if tw == b"control region"
            || tw == b"D-loop"
            || st == feat_subtype::UTR_3
            || st == feat_subtype::UTR_5
        {
            return (Vec::new(), false);
        }
        if is_ltr_feat(f) {
            let mut desc = Vec::new();
            if let Some(cm) = f.comment.as_deref() {
                let s = cm
                    .strip_prefix(b"LTR ")
                    .or_else(|| cm.strip_suffix(b" LTR"))
                    .unwrap_or(cm);
                desc = s.to_vec();
            }
            return if is_blank(&desc) {
                (Vec::new(), false)
            } else {
                (desc, true)
            };
        }
        if st == feat_subtype::OPERON {
            return (f.named_qual(b"operon").to_vec(), true);
        }

        if !self.get(id).product_name_chosen {
            let (prod, chosen) = self.compute_product_name(id, f, opts);
            let c = self.get_mut(id);
            c.product_name = prod;
            c.product_name_chosen = chosen;
        }
        let c = self.get(id);
        let desc = format_gene_and_product(&c.gene_name, &c.product_name);
        let ok = !is_blank(&desc);
        (desc, ok)
    }

    /// `CAutoDefFeatureClause::x_GetGenericInterval`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:929-1057
    fn get_generic_interval(
        &mut self,
        id: ClauseId,
        ctx: &AutoDefContext<'_>,
        opts: &AutoDefOptions,
        suppress_allele: bool,
    ) -> Result<Vec<u8>, AutoDefError> {
        if self.get(id).is_unknown {
            return Ok(Vec::new());
        }
        let subtype = self.main_feature_subtype(id, ctx.feats);
        if subtype == feat_subtype::EXON && self.get(id).is_alt_spliced {
            return Ok(b"alternatively spliced".to_vec());
        }
        if self.is_satellite(id, ctx.feats)
            || self.is_promoter(id, ctx.feats)
            || matches!(
                subtype,
                feat_subtype::REGULATORY
                    | feat_subtype::EXON
                    | feat_subtype::INTRON
                    | feat_subtype::UTR_5
                    | feat_subtype::UTR_3
                    | feat_subtype::MISC_RECOMB
                    | feat_subtype::LTR
            )
            || (subtype == feat_subtype::REPEAT_REGION
                && self.get(id).typeword != b"endogenous virus")
        {
            return Ok(Vec::new());
        }

        let mut interval = Vec::new();
        let mut utr3: Option<ClauseId> = None;

        if subtype == feat_subtype::OPERON {
            let has_prom = self
                .get(id)
                .subclauses
                .iter()
                .flatten()
                .any(|&sub| self.is_promoter(sub, ctx.feats));
            if has_prom {
                interval.extend_from_slice(b", promoter region, ");
            }
        } else if !self.get(id).suppress_subfeatures {
            let subs = std::mem::take(&mut self.get_mut(id).subclauses);
            let mut kept = Vec::with_capacity(subs.len());
            for opt in subs {
                let Some(sub) = opt else {
                    continue;
                };
                self.label_clause(sub, ctx, opts, suppress_allele)?;
                if self.main_feature_subtype(sub, ctx.feats) == feat_subtype::UTR_3
                    && subtype == feat_subtype::CDREGION
                {
                    utr3 = Some(sub);
                } else {
                    kept.push(Some(sub));
                }
            }
            self.get_mut(id).subclauses = kept;

            let n_sub = self.get(id).subclauses.len();
            if n_sub > 0 {
                let suppress_final =
                    subtype == feat_subtype::CDREGION && !self.get(id).clause_info_only;
                let listed = self.list_clauses(id, false, suppress_final, ctx.feats)?;
                interval.extend_from_slice(&listed);
                if subtype == feat_subtype::CDREGION && !self.get(id).clause_info_only {
                    if utr3.is_some() {
                        interval.extend_from_slice(b", ");
                    } else if n_sub == 1 {
                        interval.extend_from_slice(b" and ");
                    } else {
                        interval.extend_from_slice(b", and ");
                    }
                } else {
                    return Ok(interval);
                }
            }
        }

        if self.is_partial(id) {
            interval.extend_from_slice(b"partial ");
        } else {
            interval.extend_from_slice(b"complete ");
        }
        let is_pseudo = self.is_clause_pseudo(id, ctx.feats);
        if subtype == feat_subtype::CDREGION && !is_pseudo {
            interval.extend_from_slice(b"cds");
            if self.get(id).is_alt_spliced {
                interval.extend_from_slice(b", alternatively spliced");
            }
        } else {
            interval.extend_from_slice(b"sequence");
            if self.get(id).is_alt_spliced && self.is_noncoding_product(id, ctx.feats) {
                interval.extend_from_slice(b", alternatively spliced");
            }
        }
        if let Some(u3) = utr3 {
            if self.get(id).subclauses.is_empty() {
                interval.extend_from_slice(b" and 3' UTR");
            } else {
                interval.extend_from_slice(b", and 3' UTR");
            }
            self.get_mut(id).subclauses.push(Some(u3));
        }
        Ok(interval)
    }

    fn is_clause_pseudo(&self, id: ClauseId, feats: &[AutoDefFeature]) -> bool {
        let c = self.get(id);
        if c.gene_is_pseudo {
            return true;
        }
        let Some(fi) = c.feat_idx else {
            return false;
        };
        let f = &feats[fi];
        if is_pseudo_feat(f) {
            return true;
        }
        matches!(c.kind, ClauseKind::Gene) && f.gene.as_ref().is_some_and(|g| g.pseudo_is_set)
    }

    /// `CAutoDefFeatureClause::AddmRNA`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1162-1202
    pub(crate) fn add_mrna(
        &mut self,
        target: ClauseId,
        mrna: ClauseId,
        feats: &[AutoDefFeature],
    ) -> bool {
        if !self.get(target).is_feature_clause() {
            let subs: Vec<ClauseId> = self
                .get(target)
                .subclauses
                .iter()
                .flatten()
                .copied()
                .collect();
            let mut rv = false;
            for sub in subs {
                rv |= self.add_mrna(sub, mrna, feats);
            }
            return rv;
        }
        let Some(t_loc) = self.get(target).location.clone() else {
            return false;
        };
        if !self.same_strand_clause(mrna, &t_loc) {
            return false;
        }
        let Some(fi) = self.get(target).feat_idx else {
            return false;
        };
        let st = feats[fi].subtype;
        let loc_cmp = self.compare_clause_loc(mrna, &t_loc);
        let adjust_partials = st != feat_subtype::CDREGION;
        let mrna_prod = self.get(mrna).product_name.clone();
        let mrna_loc = self.get(mrna).location.clone();
        let mrna_alt = self.get(mrna).is_alt_spliced;

        let mut used = false;
        if st == feat_subtype::CDREGION
            && self.get(target).does_mrna_product_name_match(&mrna_prod)
            && matches!(loc_cmp, LocCompare::Contained | LocCompare::Same)
        {
            self.get_mut(target).has_mrna = true;
            if let Some(ml) = mrna_loc.as_ref() {
                self.add_to_location(target, ml, adjust_partials);
            }
            used = true;
        } else if (st == feat_subtype::CDREGION || st == feat_subtype::GENE)
            && !self.get(target).product_name_chosen
            && matches!(
                loc_cmp,
                LocCompare::Contained | LocCompare::Contains | LocCompare::Same
            )
        {
            self.get_mut(target).has_mrna = true;
            if let Some(ml) = mrna_loc.as_ref() {
                self.add_to_location(target, ml, adjust_partials);
            }
            let t = self.get_mut(target);
            t.product_name = mrna_prod;
            t.product_name_chosen = true;
            used = true;
        }
        if used && mrna_alt {
            self.get_mut(target).is_alt_spliced = true;
        }
        used
    }

    /// `CAutoDefFeatureClause::AddGene`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1212-1271
    pub(crate) fn add_gene(
        &mut self,
        target: ClauseId,
        gene: ClauseId,
        ctx: &AutoDefContext<'_>,
        opts: &AutoDefOptions,
        suppress_allele: bool,
    ) -> Result<bool, AutoDefError> {
        if !self.get(target).is_feature_clause() {
            let subs: Vec<ClauseId> = self
                .get(target)
                .subclauses
                .iter()
                .flatten()
                .copied()
                .collect();
            let mut rv = false;
            for sub in subs {
                rv |= self.add_gene(sub, gene, ctx, opts, suppress_allele)?;
            }
            return Ok(rv);
        }
        if self.main_feature_subtype(gene, ctx.feats) != feat_subtype::GENE {
            return Ok(false);
        }
        let st = self.main_feature_subtype(target, ctx.feats);
        let eligible = matches!(
            st,
            feat_subtype::CDREGION
                | feat_subtype::MRNA
                | feat_subtype::RRNA
                | feat_subtype::TRNA
                | feat_subtype::MISC_RNA
                | feat_subtype::OTHER_RNA
                | feat_subtype::NCRNA
                | feat_subtype::PRECURSOR_RNA
                | feat_subtype::PRE_RNA
                | feat_subtype::TMRNA
                | feat_subtype::INTRON
                | feat_subtype::EXON
        ) || self.is_noncoding_product(target, ctx.feats);
        if !eligible {
            return Ok(false);
        }

        let mut used = false;
        if !self.get(target).has_gene {
            let suppress_locus_tag =
                matches!(self.get(gene).kind, ClauseKind::Gene) && opts.suppress_locus_tags;
            if let Some(fi) = self.get(target).feat_idx {
                if let Some(gene_for_feat) = ctx.feats[fi].gene_for_feature.as_ref() {
                    let gname = gene_name_from_ref(gene_for_feat, suppress_locus_tag);
                    if gname == self.get(gene).gene_name {
                        let gn = self.get(gene).gene_name.clone();
                        let al = self.get(gene).allele_name.clone();
                        let ps = self.get(gene).gene_is_pseudo;
                        let is_gene_kind = matches!(self.get(target).kind, ClauseKind::Gene);
                        let (tw, chosen) = compute_feature_typeword(
                            &ctx.feats[fi],
                            self.get(target).biomol,
                            ps,
                            is_gene_kind,
                        );
                        let t = self.get_mut(target);
                        t.has_gene = true;
                        t.gene_name = gn;
                        t.allele_name = al;
                        t.gene_is_pseudo = ps;
                        t.typeword = tw;
                        t.typeword_chosen = chosen;
                        used = true;
                    }
                }
            }
        }
        if used && !self.get(target).product_name_chosen {
            self.label_clause(target, ctx, opts, suppress_allele)?;
            if !self.get(target).product_name_chosen {
                let prod = self.get(gene).product_name.clone();
                let t = self.get_mut(target);
                t.product_name = prod;
                t.product_name_chosen = true;
            }
        }
        if used {
            self.get_mut(target).description_chosen = false;
            self.label_clause(target, ctx, opts, suppress_allele)?;
        }
        Ok(used)
    }

    /// `OkToGroupUnderByType`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1274-1344,2152-2171
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1685-1705
    pub(crate) fn ok_to_group_under_by_type(
        &self,
        sub: ClauseId,
        parent: ClauseId,
        feats: &[AutoDefFeature],
    ) -> bool {
        let p_st = self.main_feature_subtype(parent, feats);
        match self.get(sub).kind {
            ClauseKind::ExonList { .. } => {
                matches!(
                    p_st,
                    feat_subtype::CDREGION
                        | feat_subtype::D_LOOP
                        | feat_subtype::MRNA
                        | feat_subtype::GENE
                        | feat_subtype::OPERON
                ) || self.is_noncoding_product(parent, feats)
                    || self.is_endogenous_virus_source(parent, feats)
                    || self.is_gene_cluster(parent, feats)
            }
            ClauseKind::FakePromoter => {
                matches!(
                    p_st,
                    feat_subtype::CDREGION
                        | feat_subtype::MRNA
                        | feat_subtype::GENE
                        | feat_subtype::OPERON
                ) || self.is_endogenous_virus_source(parent, feats)
                    || self.is_gene_cluster(parent, feats)
            }
            ClauseKind::Root | ClauseKind::UnknownGeneList => false,
            _ => {
                if p_st == feat_subtype::MOBILE_ELEMENT {
                    return true;
                }
                let Some(fi) = self.get(sub).feat_idx else {
                    return false;
                };
                let f = &feats[fi];
                let st = f.subtype;
                if st == feat_subtype::EXON || st == feat_subtype::INTRON {
                    matches!(
                        p_st,
                        feat_subtype::CDREGION
                            | feat_subtype::D_LOOP
                            | feat_subtype::MRNA
                            | feat_subtype::GENE
                            | feat_subtype::OPERON
                    ) || self.is_noncoding_product(parent, feats)
                        || self.is_endogenous_virus_source(parent, feats)
                        || self.is_gene_cluster(parent, feats)
                } else if self.is_promoter(sub, feats) || st == feat_subtype::REGULATORY {
                    matches!(
                        p_st,
                        feat_subtype::CDREGION
                            | feat_subtype::MRNA
                            | feat_subtype::GENE
                            | feat_subtype::OPERON
                    ) || self.is_endogenous_virus_source(parent, feats)
                        || self.is_gene_cluster(parent, feats)
                } else if st == feat_subtype::CDREGION {
                    matches!(p_st, feat_subtype::MRNA | feat_subtype::OPERON)
                        || self.is_insertion_sequence(parent, feats)
                        || self.is_mobile_element(parent, feats)
                        || self.is_endogenous_virus_source(parent, feats)
                        || self.is_gene_cluster(parent, feats)
                } else if self.is_insertion_sequence(sub, feats)
                    || st == feat_subtype::GENE
                    || self.is_mobile_element(sub, feats)
                    || self.is_noncoding_product(sub, feats)
                    || st == feat_subtype::OPERON
                    || self.is_gene_cluster(sub, feats)
                {
                    self.is_mobile_element(parent, feats)
                        || self.is_insertion_sequence(parent, feats)
                        || self.is_endogenous_virus_source(parent, feats)
                        || p_st == feat_subtype::OPERON
                        || self.is_gene_cluster(parent, feats)
                } else if st == feat_subtype::UTR_3 || st == feat_subtype::UTR_5 || is_ltr_feat(f) {
                    matches!(
                        p_st,
                        feat_subtype::CDREGION
                            | feat_subtype::MRNA
                            | feat_subtype::GENE
                            | feat_subtype::OPERON
                    ) || self.is_endogenous_virus_source(parent, feats)
                        || self.is_gene_cluster(parent, feats)
                } else {
                    false
                }
            }
        }
    }

    /// `OkToGroupUnderByLocation`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1359-1429,2142-2149
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1668-1682
    pub(crate) fn ok_to_group_under_by_location(
        &self,
        sub: ClauseId,
        parent: ClauseId,
        ctx: &AutoDefContext<'_>,
        gene_cluster_opp_strand: bool,
    ) -> bool {
        let sc = self.get(sub);
        match sc.kind {
            ClauseKind::FakePromoter => return true,
            ClauseKind::ExonList { .. } => {
                let Some(sloc) = sc.location.as_ref() else {
                    return false;
                };
                let cmp = self.compare_clause_loc(parent, sloc);
                return matches!(cmp, LocCompare::Contained | LocCompare::Same)
                    && self.same_strand_clause(parent, sloc);
            }
            ClauseKind::Root | ClauseKind::UnknownGeneList => return false,
            _ => {}
        }

        if sc.has_gene
            && self.main_feature_subtype(parent, ctx.feats) == feat_subtype::GENE
            && sc.gene_name != self.get(parent).gene_name
        {
            return false;
        }
        if sc.biomol == mol_info::BIOMOL_MRNA {
            return true;
        }
        let Some(sloc) = sc.location.as_ref() else {
            return false;
        };
        let loc_cmp = self.compare_clause_loc(parent, sloc);
        if matches!(loc_cmp, LocCompare::Contained | LocCompare::Same) {
            if self.same_strand_clause(parent, sloc)
                || self.is_mobile_element(parent, ctx.feats)
                || self.is_insertion_sequence(parent, ctx.feats)
                || self.is_endogenous_virus_source(parent, ctx.feats)
                || (self.is_gene_cluster(parent, ctx.feats) && gene_cluster_opp_strand)
            {
                return true;
            }
        } else if self.is_promoter(sub, ctx.feats) && self.same_strand_clause(parent, sloc) {
            if let (Some(p_stop), Some(par_start)) = (
                sloc.bio_stop(),
                self.get(parent)
                    .location
                    .as_ref()
                    .and_then(AutoDefLoc::bio_start),
            ) {
                if sloc.strand() == STRAND_MINUS {
                    if p_stop == par_start.wrapping_add(1) {
                        return true;
                    }
                } else if p_stop.wrapping_add(1) == par_start {
                    return true;
                }
            }
        } else if sc
            .feat_idx
            .is_some_and(|fi| ctx.feats[fi].subtype == feat_subtype::INTRON)
            && self.main_feature_subtype(parent, ctx.feats) == feat_subtype::CDREGION
            && self.same_strand_clause(parent, sloc)
        {
            if let Some(ploc) = self.get(parent).location.as_ref() {
                if let (Some(first_iv), Some(i_start), Some(i_stop)) =
                    (ploc.intervals.first(), sloc.bio_start(), sloc.bio_stop())
                {
                    let i_start = i_start as i64;
                    let i_stop = i_stop as i64;
                    let mut prev_start = i64::from(first_iv.from);
                    let mut prev_stop = i64::from(first_iv.to);
                    for iv in ploc.intervals.iter().skip(1) {
                        let cds_start = i64::from(iv.from);
                        let cds_stop = i64::from(iv.to);
                        if (i_start == prev_stop + 1 && i_stop == cds_start - 1)
                            || (i_start == cds_stop + 1 && i_stop == prev_start - 1)
                        {
                            return true;
                        }
                        prev_start = cds_start;
                        prev_stop = cds_stop;
                    }
                    if (i_start > prev_stop && i_start - 1 == prev_stop)
                        || (prev_start > i_stop && prev_start - 1 == i_stop)
                    {
                        return true;
                    }
                }
            }
        }
        false
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:757-770
fn exon_description(f: &AutoDefFeature) -> (Vec<u8>, bool) {
    for (k, v) in &f.quals {
        if k.eq_ignore_ascii_case(b"number") {
            return (v.clone(), true);
        }
    }
    (Vec::new(), false)
}
