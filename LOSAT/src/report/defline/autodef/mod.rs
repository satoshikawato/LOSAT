//! NCBI `CAutoDef::GetOneDefLine` for title-less nucleotide entries carrying an
//! `AutodefOptions` `User-object` descriptor.
//!
//! NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3974-3991
//! NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:319-1402

pub(crate) mod clause;
pub(crate) mod clause_base;
pub(crate) mod feature_label;
pub(crate) mod loc;
pub(crate) mod mod_combo;
pub(crate) mod options;

use crate::report::defline::flags::{genome, mol_info};
use crate::report::defline::html::{contains_bytes, find_bytes_from, is_c_space};

/// Trims ASCII C-whitespace (`is_c_space`) from both ends of a byte slice.
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:1780-1820
pub(crate) fn truncate_spaces_both(s: &[u8]) -> &[u8] {
    let start = s.iter().position(|&b| !is_c_space(b)).unwrap_or(s.len());
    let end = s[start..]
        .iter()
        .rposition(|&b| !is_c_space(b))
        .map_or(start, |p| start + p + 1);
    &s[start..end]
}

use clause::{
    feature_clause_factory, is_promoter_feat, make_fake_promoter_clause, Clause, ClauseArena,
};
use feature_label::{biomol_name, feat_subtype};
use loc::AutoDefLoc;
use mod_combo::{is_blank, subsrc, AutoDefModifierCombo};
use options::{AutoDefOptions, FeatureListType};

/// Errors that NCBI's `CAutoDef` throws directly while processing an `AutodefOptions` descriptor.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum AutoDefError {
    /// `CObject_id::GetStr()` called on an integer `Object-id` (`Object_id_.cpp:96`).
    ObjectIdNotStr,
    /// `CObject_id::GetStr()` called on an unset `Object-id`.
    ObjectIdUnset,
    /// `std::out_of_range` in `PluralizeInterval` when `"gene"` sits at the very end of the
    /// interval (`autodef_feature_clause_base.cpp:665`).
    OutOfRange { pos: usize, size: usize },
    /// `COrg_ref::GetTaxname()` called on a `BioSource` whose `Org-ref.taxname` is unset
    /// (`autodef_mod_combo.cpp:791`).
    TaxnameUnset,
    /// External feature lookup callback aborted after recording its own exception on the caller.
    Aborted,
}

/// Label of an ASN.1 `User-field`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum UserFieldLabel {
    Str(Vec<u8>),
    Id,
    Unset,
}

/// Typed `User-field.data` subset read by `CAutoDefOptions` and HumanSTR comments.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum AutoDefUserData {
    Bool(bool),
    Int(i32),
    Str(Vec<u8>),
    Strs(Vec<Vec<u8>>),
    Fields(Vec<AutoDefUserField>),
    Other,
}

/// One `User-field` inside a `User-object`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct AutoDefUserField {
    pub(crate) label: UserFieldLabel,
    pub(crate) data: AutoDefUserData,
}

/// One `User-object` descriptor (`AutodefOptions` or `StructuredComment`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct AutoDefUserObject {
    pub(crate) type_str: Vec<u8>,
    pub(crate) fields: Vec<AutoDefUserField>,
}

/// Full `BioSource` view needed by `CAutoDefModifierCombo` and `CAutoDef`.
#[derive(Clone, Debug, Default)]
pub(crate) struct AutoDefBioSource {
    pub(crate) has_taxname: bool,
    pub(crate) taxname: Vec<u8>,
    pub(crate) division: Option<Vec<u8>>,
    pub(crate) genome: Option<i32>,
    pub(crate) origin: Option<i32>,
    pub(crate) subsources: Vec<(i32, Vec<u8>)>,
    pub(crate) orgmods: Vec<(i32, Vec<u8>)>,
}

impl AutoDefBioSource {
    pub(crate) fn has_subsrc(&self, subtype: i32) -> bool {
        self.subsources.iter().any(|&(st, _)| st == subtype)
    }

    pub(crate) fn has_orgmod(&self, subtype: i32) -> bool {
        self.orgmods.iter().any(|&(st, _)| st == subtype)
    }
}

/// `CGene_ref` fields used by `CAutoDefGeneClause` and `AddGene`.
#[derive(Clone, Debug, Default)]
pub(crate) struct AutoDefGeneRef {
    pub(crate) locus: Option<Vec<u8>>,
    pub(crate) desc: Option<Vec<u8>>,
    pub(crate) locus_tag: Option<Vec<u8>>,
    pub(crate) allele: Option<Vec<u8>>,
    pub(crate) has_syn: bool,
    pub(crate) has_db: bool,
    pub(crate) has_maploc: bool,
    pub(crate) pseudo_is_set: bool,
}

impl AutoDefGeneRef {
    /// `CGene_ref::IsSuppressed`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Gene_ref.cpp:75-87
    pub(crate) fn is_suppressed(&self) -> bool {
        let non_empty = |opt: &Option<Vec<u8>>| opt.as_ref().is_some_and(|v| !v.is_empty());
        !(non_empty(&self.locus)
            || non_empty(&self.desc)
            || self.has_syn
            || non_empty(&self.locus_tag)
            || self.has_db
            || non_empty(&self.allele)
            || self.has_maploc)
    }
}

/// One feature visible on `master_bh` (or `bh`) in `CFeat_CI` order for `CAutoDef`.
#[derive(Clone, Debug, Default)]
pub(crate) struct AutoDefFeature {
    pub(crate) subtype: u8,
    pub(crate) is_rna: bool,
    pub(crate) partial: bool,
    pub(crate) pseudo_is_set: bool,
    pub(crate) mapped_loc: AutoDefLoc,
    pub(crate) comment: Option<Vec<u8>>,
    pub(crate) quals: Vec<(Vec<u8>, Vec<u8>)>,
    pub(crate) gene: Option<AutoDefGeneRef>,
    /// Precomputed `CRNA_ref::GetRnaProductName()`.
    pub(crate) rna_product_name: Vec<u8>,
    pub(crate) rna_ext_name: Option<Vec<u8>>,
    pub(crate) rna_gen_product: Option<Vec<u8>>,
    pub(crate) rna_gen_class: Option<Vec<u8>>,
    /// For `eSubtype_biosrc`: endogenous-virus subsource names, if any.
    pub(crate) biosrc_endogenous_virus_names: Option<Vec<Vec<u8>>>,
    /// For `eSubtype_cdregion`: first `eSubtype_prot` content label on the product Bioseq.
    pub(crate) cds_prot_label: Option<Vec<u8>>,
    /// For `eSubtype_cdregion`: best overlapping `e_Prot` content label (used by
    /// `s_GetProductFlagFromCDSProductNames`).
    pub(crate) cds_best_prot_label: Option<Vec<u8>>,
    /// For partial `eSubtype_cdregion` without `sig_peptide_aa` and with exactly one
    /// `mat_peptide_aa` having a name: its first name.
    pub(crate) cds_single_mat_peptide_no_sig: Option<Vec<u8>>,
    /// Precomputed `feature::GetLabel` content portion (before type-label fallback).
    pub(crate) content_label: Vec<u8>,
    /// Precomputed `s_GetTypeLabel` fallback when `content_label` is empty.
    pub(crate) type_label: Vec<u8>,
    /// Index into `AutoDefTseData::feats` for lazy `sequence::GetGeneForFeature` lookup.
    pub(crate) raw_feat_idx: usize,
    /// `sequence::GetGeneForFeature` gene ref, used by unit tests without a live TSE index.
    #[cfg(test)]
    pub(crate) gene_for_feature: Option<AutoDefGeneRef>,
    /// `dbSNP` dbxref tags for `eSubtype_variation` (used by `x_GetHumanSTRFeatureClauses`).
    pub(crate) dbsnp_tags: Vec<Vec<u8>>,
}

impl AutoDefFeature {
    /// `CSeq_feat::GetNamedQual` (exact-case qualifier name match).
    ///
    /// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Seq_feat.cpp:429-440
    pub(crate) fn named_qual(&self, name: &[u8]) -> &[u8] {
        for (k, v) in &self.quals {
            if k == name {
                return v.as_slice();
            }
        }
        b""
    }
}

/// Complete Bioseq context passed into `generate_autodef_title`.
#[derive(Clone, Debug, Default)]
pub(crate) struct AutoDefBioseqInput {
    pub(crate) bio_key: u32,
    pub(crate) bio_len: u32,
    pub(crate) is_refseq: bool,
    pub(crate) is_segment: bool,
    pub(crate) is_in_gen_prod_set: bool,
    pub(crate) options_user: AutoDefUserObject,
    /// First `BioSource` descriptor on `bh` or ancestors (`CSeqdesc_CI` for `e_Source`).
    pub(crate) first_source: Option<AutoDefBioSource>,
    /// All `MolInfo` biomol values (set ones) in `CSeqdesc_CI` order for `e_Molinfo`.
    pub(crate) molinfo_biomols: Vec<i32>,
    /// First `MolInfo` biomol (if set) on the first `MolInfo` descriptor.
    pub(crate) first_molinfo_biomol: Option<i32>,
    /// First `MolInfo` tech (if set) on the first `MolInfo` descriptor.
    pub(crate) first_molinfo_tech: Option<i32>,
    /// First `GB-block` descriptor's keywords, if any `GB-block` exists.
    pub(crate) first_gb_keywords: Option<Vec<Vec<u8>>>,
    /// All `User-object` descriptors in `CSeqdesc_CI` order for `e_User` (HumanSTR lookup).
    pub(crate) user_objects: Vec<AutoDefUserObject>,
    /// Total count of genes and CDS features across `CSeq_annot_CI` (for the RW-1578 bypass).
    pub(crate) annot_genes_plus_cdss: usize,
    /// Features on `bh` itself (for `s_HasPromoter`, `s_GetProductFlagFromCDSProductNames`,
    /// HumanSTR `variation`).
    pub(crate) own_feats: Vec<AutoDefFeature>,
    /// Features on `master_bh` (equals `own_feats` unless `is_segment` with a segset master).
    pub(crate) master_feats: Vec<AutoDefFeature>,
}

/// Borrowed context passed through clause creation and labeling.
pub(crate) struct AutoDefContext<'a> {
    pub(crate) bio_key: u32,
    pub(crate) bio_len: u32,
    pub(crate) biomol: i32,
    pub(crate) feats: &'a [AutoDefFeature],
    pub(crate) resolve_gene:
        &'a dyn Fn(&AutoDefFeature) -> Result<Option<AutoDefGeneRef>, AutoDefError>,
}

/// Runs `CAutoDef::GetOneDefLine` as invoked by `CDeflineGenerator::GenerateDefline`, using each
/// feature's pre-populated `gene_for_feature` field.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3981-3990
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:1095-1143
#[cfg(test)]
pub(crate) fn generate_autodef_title(input: &AutoDefBioseqInput) -> Result<Vec<u8>, AutoDefError> {
    generate_autodef_title_with(input, &|f| Ok(f.gene_for_feature.clone()))
}

/// Runs `CAutoDef::GetOneDefLine` with a lazy `sequence::GetGeneForFeature` resolver invoked only
/// when `CAutoDefFeatureClause::AddGene` requests a feature's associated gene.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3981-3990
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:1095-1143
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1244-1255
pub(crate) fn generate_autodef_title_with(
    input: &AutoDefBioseqInput,
    resolve_gene: &dyn Fn(&AutoDefFeature) -> Result<Option<AutoDefGeneRef>, AutoDefError>,
) -> Result<Vec<u8>, AutoDefError> {
    let opts = AutoDefOptions::init_from_user_object(&input.options_user)?;
    let mod_combo = AutoDefModifierCombo::from_options(&opts);

    let mut org_desc = b"Unknown organism".to_vec();
    let mut genome_val = 0i32;
    if let Some(bsrc) = input.first_source.as_ref() {
        org_desc = mod_combo.get_source_description_string(bsrc)?;
        if let Some(g) = bsrc.genome {
            genome_val = g;
        }
    }

    let feature_clauses = get_one_feature_clause_list(input, &opts, genome_val, resolve_gene)?;

    if let Some(first) = org_desc.first_mut() {
        if first.is_ascii_alphabetic() {
            first.make_ascii_uppercase();
        }
    }

    let keyword = get_keyword_prefix(input);

    if !is_blank(&feature_clauses) {
        let fc_trimmed = truncate_spaces_both(&feature_clauses);
        let mut out = Vec::with_capacity(keyword.len() + org_desc.len() + fc_trimmed.len() + 2);
        out.extend_from_slice(keyword);
        out.extend_from_slice(&org_desc);
        if fc_trimmed.starts_with(b",") {
            out.extend_from_slice(fc_trimmed);
            return Ok(out);
        }
        if genome_val == genome::CHROMOSOME
            && is_bioseq_genomic(input)
            && input.is_refseq
            && !is_blank(&opts.custom_feature_clause)
        {
            out.extend_from_slice(b", ");
            out.extend_from_slice(fc_trimmed);
            return Ok(out);
        }
        out.push(b' ');
        out.extend_from_slice(fc_trimmed);
        return Ok(out);
    }

    let mut out = Vec::with_capacity(keyword.len() + org_desc.len());
    out.extend_from_slice(keyword);
    out.extend_from_slice(&org_desc);
    Ok(out)
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:1075-1083
fn is_bioseq_genomic(input: &AutoDefBioseqInput) -> bool {
    input.molinfo_biomols.contains(&mol_info::BIOMOL_GENOMIC)
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:909-919
fn is_bioseq_mrna(input: &AutoDefBioseqInput) -> bool {
    input.molinfo_biomols.contains(&mol_info::BIOMOL_MRNA)
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:1033-1057
fn get_keyword_prefix(input: &AutoDefBioseqInput) -> &'static [u8] {
    if let Some(keywords) = input.first_gb_keywords.as_deref() {
        for kw in keywords {
            if kw.eq_ignore_ascii_case(b"TPA:inferential") {
                return b"TPA_inf: ";
            }
            if kw.eq_ignore_ascii_case(b"TPA:experimental") {
                return b"TPA_exp: ";
            }
        }
        b""
    } else if input.first_molinfo_tech == Some(mol_info::TECH_TSA) {
        b"TSA: "
    } else {
        b""
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:706-748
fn organelle_by_genome(genome_val: i32) -> &'static [u8] {
    match genome_val {
        genome::MACRONUCLEAR => b"macronuclear",
        genome::NUCLEOMORPH => b"nucleomorph",
        genome::MITOCHONDRION => b"mitochondrion",
        genome::APICOPLAST => b"apicoplast",
        genome::CHLOROPLAST => b"chloroplast",
        genome::CHROMOPLAST => b"chromoplast",
        genome::KINETOPLAST => b"kinetoplast",
        genome::PLASTID => b"plastid",
        genome::CYANELLE => b"cyanelle",
        genome::LEUCOPLAST => b"leucoplast",
        genome::PROPLASTID => b"proplastid",
        genome::HYDROGENOSOME => b"hydrogenosome",
        _ => b"",
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:878-906
fn get_non_feature_list_ending(list_type: FeatureListType) -> &'static [u8] {
    match list_type {
        FeatureListType::CompleteSequence => b", complete sequence.",
        FeatureListType::CompleteGenome => b", complete genome.",
        FeatureListType::PartialSequence => b", partial sequence.",
        FeatureListType::PartialGenome => b", partial genome.",
        FeatureListType::Sequence | FeatureListType::ListAllFeatures => b" sequence.",
        FeatureListType::WholeGenomeShotgunSequence => b", whole genome shotgun sequence.",
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:935-968
fn get_one_non_feature_clause(
    input: &AutoDefBioseqInput,
    opts: &AutoDefOptions,
    genome_val: i32,
) -> Vec<u8> {
    let mut clauses = Vec::new();
    let organelle = if opts.feature_list_type != FeatureListType::Sequence
        || matches!(
            genome_val,
            genome::APICOPLAST
                | genome::CHLOROPLAST
                | genome::KINETOPLAST
                | genome::LEUCOPLAST
                | genome::MITOCHONDRION
                | genome::PLASTID
        ) {
        organelle_by_genome(genome_val)
    } else {
        b""
    };
    if !is_blank(organelle) {
        clauses.push(b' ');
        clauses.extend_from_slice(organelle);
    } else if opts.feature_list_type == FeatureListType::Sequence {
        if let Some(first_bm) = input.first_molinfo_biomol {
            let bm = if first_bm == mol_info::BIOMOL_MRNA {
                &b"mRNA"[..]
            } else {
                biomol_name(first_bm)
            };
            if !is_blank(bm) {
                clauses.push(b' ');
                clauses.extend_from_slice(bm);
            }
        }
    }
    clauses.extend_from_slice(get_non_feature_list_ending(opts.feature_list_type));
    clauses
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:971-1030
fn get_one_feature_clause_list(
    input: &AutoDefBioseqInput,
    opts: &AutoDefOptions,
    genome_val: i32,
    resolve_gene: &dyn Fn(&AutoDefFeature) -> Result<Option<AutoDefGeneRef>, AutoDefError>,
) -> Result<Vec<u8>, AutoDefError> {
    let list_all = opts.feature_list_type == FeatureListType::ListAllFeatures;
    if list_all && input.annot_genes_plus_cdss > 100 {
        if !is_blank(&opts.custom_feature_clause) {
            return Ok(opts.custom_feature_clause.clone());
        }
        return Ok(get_one_non_feature_clause(input, opts, genome_val));
    }
    if list_all || (is_bioseq_mrna(input) && input.is_in_gen_prod_set) {
        let clauses = get_feature_clauses(input, opts, resolve_gene)?;
        if is_blank(&clauses) {
            Ok(get_one_non_feature_clause(input, opts, genome_val))
        } else {
            let mut out = Vec::with_capacity(clauses.len() + 64);
            out.push(b' ');
            out.extend_from_slice(&clauses);
            let mut ending = get_feature_clause_product_ending(&out, input, opts);
            if opts.alt_splice_flag {
                if is_blank(&ending) {
                    ending = b"; alternatively spliced".to_vec();
                } else {
                    ending.extend_from_slice(b", alternatively spliced");
                }
            }
            out.extend_from_slice(&ending);
            if is_blank(&out) {
                Ok(b".".to_vec())
            } else {
                out.push(b'.');
                Ok(out)
            }
        }
    } else {
        Ok(get_one_non_feature_clause(input, opts, genome_val))
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:751-794
fn product_flag_from_cds_product_names(input: &AutoDefBioseqInput) -> i32 {
    for f in &input.own_feats {
        if f.subtype != feat_subtype::CDREGION {
            continue;
        }
        let Some(label) = f.cds_best_prot_label.as_deref() else {
            continue;
        };
        if contains_bytes(label, b"mitochondrion") || contains_bytes(label, b"mitochondrial") {
            return genome::MITOCHONDRION;
        }
        if contains_bytes(label, b"apicoplast") {
            return genome::APICOPLAST;
        }
        if contains_bytes(label, b"chloroplast") {
            return genome::CHLOROPLAST;
        }
        if contains_bytes(label, b"chromoplast") {
            return genome::CHROMOPLAST;
        }
        if contains_bytes(label, b"kinetoplast") {
            return genome::KINETOPLAST;
        }
        if contains_bytes(label, b"proplastid") {
            return genome::PROPLASTID;
        }
        if let Some(pos) = find_bytes_from(label, b"plastid", 0) {
            // NCBI tests whether position is zero or whitespace at the matched offset itself.
            if pos == 0 || is_c_space(label[pos]) {
                return genome::PLASTID;
            }
        }
        if contains_bytes(label, b"cyanelle") {
            return genome::CYANELLE;
        }
        if contains_bytes(label, b"leucoplast") {
            return genome::LEUCOPLAST;
        }
    }
    0
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:797-875
fn get_feature_clause_product_ending(
    feature_clauses: &[u8],
    input: &AutoDefBioseqInput,
    opts: &AutoDefOptions,
) -> Vec<u8> {
    let (product_flag_to_use, nuclear_copy_flag) = if opts.specify_nuclear_product {
        (product_flag_from_cds_product_names(input), 0)
    } else {
        (opts.product_flag, opts.nuclear_copy_flag)
    };
    let pluralize = if contains_bytes(feature_clauses, b"genes") {
        true
    } else if let Some(pos) = find_bytes_from(feature_clauses, b"gene", 0) {
        find_bytes_from(feature_clauses, b"gene", pos + 4).is_some()
    } else {
        false
    };

    let mut genome_val = 0i32;
    let mut genome_from_mods: &[u8] = b"";
    if let Some(bsrc) = input.first_source.as_ref() {
        if let Some(g) = bsrc.genome {
            genome_val = g;
        }
        for &(st, ref note) in &bsrc.subsources {
            if st == subsrc::OTHER && (note == b"macronuclear" || note == b"micronuclear") {
                genome_from_mods = note.as_slice();
            }
        }
    }

    let mut ending = organelle_by_genome(genome_val);
    if ending == b"mitochondrion" {
        ending = b"mitochondrial";
    }
    if !is_blank(ending) {
        let mut out = Vec::with_capacity(2 + ending.len());
        out.extend_from_slice(b"; ");
        out.extend_from_slice(ending);
        return out;
    }
    if product_flag_to_use != 0 {
        let mut org = organelle_by_genome(product_flag_to_use);
        if is_blank(org) {
            if !is_blank(genome_from_mods) {
                let mut out = Vec::with_capacity(2 + genome_from_mods.len());
                out.extend_from_slice(b"; ");
                out.extend_from_slice(genome_from_mods);
                return out;
            }
        } else {
            if org == b"mitochondrion" {
                org = b"mitochondrial";
            }
            let mut out = Vec::new();
            if pluralize {
                out.extend_from_slice(b"; nuclear genes for ");
                out.extend_from_slice(org);
                out.extend_from_slice(b" products");
            } else {
                out.extend_from_slice(b"; nuclear gene for ");
                out.extend_from_slice(org);
                out.extend_from_slice(b" product");
            }
            return out;
        }
    } else if nuclear_copy_flag != 0 {
        let mut org = organelle_by_genome(nuclear_copy_flag);
        if !is_blank(org) {
            if org == b"mitochondrion" {
                org = b"mitochondrial";
            }
            let mut out = Vec::new();
            out.extend_from_slice(b"; nuclear copy of ");
            out.extend_from_slice(org);
            out.extend_from_slice(b" gene");
            return out;
        }
    }
    Vec::new()
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:481-551
fn is_5s_list(feats: &[AutoDefFeature]) -> bool {
    if feats.is_empty() {
        return false;
    }
    let is_single = feats.len() == 1;
    let mut found_single = false;
    for f in feats {
        if f.subtype == feat_subtype::RRNA {
            if f.rna_ext_name.as_deref() != Some(b"5S ribosomal RNA") {
                return false;
            }
        } else if f.subtype == feat_subtype::MISC_FEATURE {
            let Some(cm) = f.comment.as_deref() else {
                return false;
            };
            if cm == b"contains 5S ribosomal RNA and nontranscribed spacer" {
                found_single = true;
            } else if cm != b"nontranscribed spacer" {
                return false;
            }
        } else {
            return false;
        }
    }
    !is_single || found_single
}

fn is_single_misc_feat(feats: &[AutoDefFeature]) -> bool {
    feats.len() == 1 && feats[0].subtype == feat_subtype::MISC_FEATURE && feats[0].comment.is_some()
}

fn has_promoter(feats: &[AutoDefFeature]) -> bool {
    feats
        .iter()
        .any(|f| f.subtype == feat_subtype::REGULATORY && is_promoter_feat(f))
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:1287-1402
fn is_human_str(uo: &AutoDefUserObject) -> bool {
    if !uo.type_str.eq_ignore_ascii_case(b"StructuredComment") {
        return false;
    }
    for f in &uo.fields {
        if let (UserFieldLabel::Str(lbl), AutoDefUserData::Str(val)) = (&f.label, &f.data) {
            if lbl.eq_ignore_ascii_case(b"StructuredCommentPrefix") {
                return val.eq_ignore_ascii_case(b"##HumanSTR-START##");
            }
        }
    }
    false
}

fn user_object_has_field_exact(uo: &AutoDefUserObject, name: &[u8]) -> bool {
    uo.fields
        .iter()
        .any(|f| matches!(&f.label, UserFieldLabel::Str(s) if s == name))
}

fn human_str_feature_clauses(input: &AutoDefBioseqInput, comment: &AutoDefUserObject) -> Vec<u8> {
    let mut locus_name: &[u8] = b"";
    let mut allele: &[u8] = b"";
    let mut repeat: &[u8] = b"";
    let mut flanking: &[u8] = b"";
    let mut assay: &[u8] = b"";
    for f in &comment.fields {
        if let (UserFieldLabel::Str(lbl), AutoDefUserData::Str(val)) = (&f.label, &f.data) {
            if lbl.eq_ignore_ascii_case(b"STR locus name") {
                locus_name = val;
            } else if lbl.eq_ignore_ascii_case(b"Length-based allele") {
                allele = val;
            } else if lbl.eq_ignore_ascii_case(b"Bracketed repeat") {
                repeat = val;
            } else if lbl.eq_ignore_ascii_case(b"Flanking region") {
                flanking = val;
            } else if lbl.eq_ignore_ascii_case(b"Sequencing assay code") {
                assay = val;
            }
        }
    }
    let mut clause = Vec::new();
    clause.extend_from_slice(b"microsatellite ");
    clause.extend_from_slice(locus_name);
    clause.push(b' ');
    clause.extend_from_slice(allele);
    clause.push(b' ');
    clause.extend_from_slice(repeat);
    for f in &input.own_feats {
        if f.subtype == feat_subtype::VARIATION {
            for tag in &f.dbsnp_tags {
                clause.push(b' ');
                clause.extend_from_slice(tag);
            }
        }
    }
    if !flanking.is_empty() {
        clause.push(b' ');
        clause.extend_from_slice(flanking);
    }
    if !assay.is_empty() {
        clause.push(b' ');
        clause.extend_from_slice(assay);
    }
    clause.extend_from_slice(b" sequence");
    clause
}

fn human_str_v2_feature_clauses(comment: &AutoDefUserObject) -> Vec<u8> {
    let mut locus_name: &[u8] = b"";
    let mut allele: &[u8] = b"";
    let mut bracketed: &[u8] = b"";
    let mut assay: &[u8] = b"";
    for f in &comment.fields {
        if let (UserFieldLabel::Str(lbl), AutoDefUserData::Str(val)) = (&f.label, &f.data) {
            if lbl.eq_ignore_ascii_case(b"STR locus name") {
                locus_name = val;
            } else if lbl.eq_ignore_ascii_case(b"Length-based allele") {
                allele = val;
            } else if lbl.eq_ignore_ascii_case(b"Bracketed record seq.") {
                bracketed = val;
            } else if lbl.eq_ignore_ascii_case(b"Sequencing assay code") {
                assay = val;
            }
        }
    }
    let mut clause = Vec::new();
    clause.extend_from_slice(b"microsatellite ");
    clause.extend_from_slice(locus_name);
    clause.push(b' ');
    clause.extend_from_slice(allele);
    clause.push(b' ');
    clause.extend_from_slice(bracketed);
    if !assay.is_empty() {
        clause.push(b' ');
        clause.extend_from_slice(assay);
    }
    clause.extend_from_slice(b" sequence");
    clause
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:319-399
fn remove_optional_features(
    arena: &mut ClauseArena,
    root: usize,
    input: &AutoDefBioseqInput,
    opts: &AutoDefOptions,
    feats: &[AutoDefFeature],
) {
    if !opts.keep_5utrs && !arena.is_feature_type_lonely(root, feat_subtype::UTR_5, feats) {
        arena.remove_features_by_type(root, feat_subtype::UTR_5, false, feats);
    }
    if !opts.keep_3utrs && !arena.is_feature_type_lonely(root, feat_subtype::UTR_3, feats) {
        arena.remove_features_by_type(root, feat_subtype::UTR_3, false, feats);
    }
    if !opts.keep_ltrs
        && !opts.keep_repeat_region
        && !arena.is_feature_type_lonely(root, feat_subtype::LTR, feats)
    {
        arena.remove_features_by_type(root, feat_subtype::LTR, false, feats);
    }
    if !opts.keep_regulatory_features {
        if opts.use_fake_promoters {
            arena.remove_features_by_type(root, feat_subtype::REGULATORY, true, feats);
        } else if arena.is_feature_type_lonely(root, feat_subtype::REGULATORY, feats) {
            arena.remove_features_in_mrnas_by_type(root, feat_subtype::REGULATORY, false, feats);
            arena.remove_features_by_type(root, feat_subtype::REGULATORY, true, feats);
        } else {
            arena.remove_features_by_type(root, feat_subtype::REGULATORY, false, feats);
        }
    }
    if !opts.keep_introns {
        if !arena.is_feature_type_lonely(root, feat_subtype::INTRON, feats) {
            arena.remove_features_by_type(root, feat_subtype::INTRON, false, feats);
        } else {
            arena.remove_features_in_mrnas_by_type(root, feat_subtype::INTRON, false, feats);
        }
    }
    if !opts.keep_exons
        && !input.is_segment
        && arena.main_feature_subtype(root, feats) != feat_subtype::EXON
    {
        arena.remove_unwanted_exons(root, feats);
    }
    if !arena.is_bioseq_precursor_rna(root, feats) && !opts.keep_precursor_rna {
        arena.remove_bioseq_precursor_rnas(root, feats);
    }
    if !opts.keep_uorfs && arena.get(root).subclauses.len() > 1 {
        arena.remove_uorfs(root, feats);
    }
    if !opts.keep_mobile_elements && arena.get(root).subclauses.len() > 1 {
        arena.remove_optional_mobile_elements(root);
    }
    if !opts.keep_misc_recomb {
        arena.remove_features_by_type(root, feat_subtype::MISC_RECOMB, false, feats);
    }
    arena.remove_deleted_subclauses(root);
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:554-703
fn get_feature_clauses(
    input: &AutoDefBioseqInput,
    opts: &AutoDefOptions,
    resolve_gene: &dyn Fn(&AutoDefFeature) -> Result<Option<AutoDefGeneRef>, AutoDefError>,
) -> Result<Vec<u8>, AutoDefError> {
    if !is_blank(&opts.custom_feature_clause) {
        return Ok(opts.custom_feature_clause.clone());
    }
    for uo in &input.user_objects {
        if is_human_str(uo) {
            return Ok(
                if user_object_has_field_exact(uo, b"Bracketed record seq.") {
                    human_str_v2_feature_clauses(uo)
                } else {
                    human_str_feature_clauses(input, uo)
                },
            );
        }
    }

    let feats = if input.is_segment {
        input.master_feats.as_slice()
    } else {
        input.own_feats.as_slice()
    };

    if is_5s_list(feats) {
        return Ok(b"5S ribosomal RNA gene region".to_vec());
    }

    let biomol = input
        .molinfo_biomols
        .last()
        .copied()
        .unwrap_or(mol_info::BIOMOL_GENOMIC);
    let ctx = AutoDefContext {
        bio_key: input.bio_key,
        bio_len: input.bio_len,
        biomol,
        feats,
        resolve_gene,
    };

    let mut arena = ClauseArena::default();
    let root = arena.push(Clause::new_root());

    if opts.use_fake_promoters && !has_promoter(&input.own_feats) {
        let fake = arena.push(make_fake_promoter_clause(
            input.bio_key,
            input.bio_len,
            &ctx,
        ));
        arena.add_subclause(root, fake);
    }

    let single_misc = is_single_misc_feat(feats);
    for feat_idx in 0..feats.len() {
        let built = feature_clause_factory(feat_idx, &ctx, opts, single_misc)?;
        for cl in built {
            let cid = arena.push(cl);
            let st = arena.main_feature_subtype(cid, feats);
            let keep = arena.is_recognized_feature(cid, feats)
                || (opts.keep_repeat_region
                    && (st == feat_subtype::REPEAT_REGION || st == feat_subtype::LTR));
            if keep {
                if st == feat_subtype::EXON || st == feat_subtype::INTRON {
                    arena.label_clause(cid, &ctx, opts, opts.suppress_alleles)?;
                }
                arena.add_subclause(root, cid);
            }
        }
    }

    if opts.suppress_misc_feature_subfeatures {
        arena.remove_features_under_type(root, feat_subtype::MISC_FEATURE, feats);
    }

    arena.group_alt_spliced_exons(root, feats);
    arena.remove_deleted_subclauses(root);

    arena.group_mrnas(root, &ctx, opts)?;
    arena.remove_deleted_subclauses(root);

    arena.group_genes(root, &ctx, opts)?;

    arena.group_segmented_cdss(root, &ctx, opts)?;
    arena.remove_deleted_subclauses(root);

    arena.group_clauses(root, &ctx, opts.gene_cluster_opp_strand);
    arena.remove_deleted_subclauses(root);

    arena.expand_exon_lists(root);

    arena.assign_gene_product_names(root, &ctx, opts)?;

    arena.reverse_cds_clause_lists(root, feats);

    arena.label_clause(root, &ctx, opts, opts.suppress_alleles)?;
    arena.count_unknown_genes(root);
    arena.remove_deleted_subclauses(root);

    remove_optional_features(&mut arena, root, input, opts, feats);

    arena.remove_genes_mentioned_elsewhere(root, feats);
    arena.remove_deleted_subclauses(root);

    if opts.suppress_mobile_element_subfeatures {
        arena.suppress_mobile_element_subfeatures(root, feats);
    }

    arena.label_clause(root, &ctx, opts, opts.suppress_alleles)?;

    if !opts.suppress_feature_alt_splice {
        let is_virus = input
            .first_source
            .as_ref()
            .and_then(|s| s.division.as_deref())
            .is_some_and(|d| d.eq_ignore_ascii_case(b"VRL"));
        if !is_virus {
            arena.find_alt_splices(root, &ctx, opts)?;
            arena.remove_deleted_subclauses(root);
        }
    }

    arena.consolidate_repeated_clauses(root, &ctx, opts)?;
    arena.remove_deleted_subclauses(root);

    arena.group_consecutive_exons(root, &ctx, opts)?;
    arena.remove_deleted_subclauses(root);

    arena.label_clause(root, &ctx, opts, opts.suppress_alleles)?;

    arena.list_clauses(root, true, false, feats)
}

#[cfg(test)]
#[path = "autodef_tests.rs"]
mod tests;
