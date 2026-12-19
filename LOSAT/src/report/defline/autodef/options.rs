//! `CAutoDefOptions`: parsing `AutodefOptions` `User-object` descriptors and option lookup tables.
//!
//! NCBI reference (598d8ae6): c++/include/objmgr/util/autodef_options.hpp:44-292
//! NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_options.cpp:44-525
//! NCBI reference (598d8ae6): c++/src/objects/seqfeat/BioSource.cpp:128-213
//! NCBI reference (598d8ae6): c++/src/objects/seqfeat/OrgMod.cpp:62-124
//! NCBI reference (598d8ae6): c++/src/objects/seqfeat/SubSource.cpp:126-202

use super::truncate_spaces_both;
use crate::report::defline::flags::genome;

use super::feature_label::{feat_subtype, subtype_name_to_value};
use super::{AutoDefError, AutoDefUserData, AutoDefUserField, AutoDefUserObject};

/// `CAutoDefOptions::EFeatureListType`.
///
/// NCBI reference (598d8ae6): c++/include/objmgr/util/autodef_options.hpp:97-105
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FeatureListType {
    ListAllFeatures,
    CompleteSequence,
    CompleteGenome,
    Sequence,
    WholeGenomeShotgunSequence,
    PartialSequence,
    PartialGenome,
}

/// `CAutoDefOptions::EMiscFeatRule`.
///
/// NCBI reference (598d8ae6): c++/include/objmgr/util/autodef_options.hpp:107-111
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum MiscFeatRule {
    Delete,
    NoncodingProductFeat,
    CommentFeat,
}

/// `CAutoDefOptions::EHIVCloneIsolateRule`.
///
/// NCBI reference (598d8ae6): c++/include/objmgr/util/autodef_options.hpp:113-117
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum HivRule {
    PreferClone,
    PreferIsolate,
    WantBoth,
}

/// Parsed `CAutoDefOptions` state populated by `InitFromUserObject`.
///
/// NCBI reference (598d8ae6): c++/include/objmgr/util/autodef_options.hpp:47-292
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct AutoDefOptions {
    pub(crate) use_labels: bool,
    pub(crate) max_mods: i32,
    pub(crate) allow_mod_at_end_of_taxname: bool,
    pub(crate) include_country_text: bool,
    pub(crate) do_not_apply_to_sp: bool,
    pub(crate) do_not_apply_to_cf: bool,
    pub(crate) do_not_apply_to_nr: bool,
    pub(crate) do_not_apply_to_aff: bool,
    pub(crate) leave_parenthetical: bool,
    pub(crate) keep_after_semicolon: bool,
    pub(crate) hiv_rule: HivRule,
    pub(crate) feature_list_type: FeatureListType,
    pub(crate) misc_feat_rule: MiscFeatRule,
    pub(crate) product_flag: i32,
    pub(crate) nuclear_copy_flag: i32,
    pub(crate) specify_nuclear_product: bool,
    pub(crate) alt_splice_flag: bool,
    pub(crate) suppress_locus_tags: bool,
    pub(crate) suppress_alleles: bool,
    pub(crate) gene_cluster_opp_strand: bool,
    pub(crate) suppress_feature_alt_splice: bool,
    pub(crate) suppress_mobile_element_subfeatures: bool,
    pub(crate) suppress_misc_feature_subfeatures: bool,
    pub(crate) keep_exons: bool,
    pub(crate) keep_introns: bool,
    pub(crate) keep_regulatory_features: bool,
    pub(crate) keep_ltrs: bool,
    pub(crate) keep_3utrs: bool,
    pub(crate) keep_5utrs: bool,
    pub(crate) keep_uorfs: bool,
    pub(crate) keep_mobile_elements: bool,
    pub(crate) keep_precursor_rna: bool,
    pub(crate) keep_repeat_region: bool,
    pub(crate) keep_misc_recomb: bool,
    pub(crate) use_ncrna_comment: bool,
    pub(crate) use_fake_promoters: bool,
    pub(crate) suppressed_features: Vec<u8>,
    pub(crate) subsources: Vec<i32>,
    pub(crate) orgmods: Vec<i32>,
    pub(crate) targeted_locus_name: Vec<u8>,
    pub(crate) custom_feature_clause: Vec<u8>,
}

impl Default for AutoDefOptions {
    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_options.cpp:148-164
    fn default() -> Self {
        Self {
            use_labels: false,
            max_mods: -99,
            allow_mod_at_end_of_taxname: false,
            include_country_text: false,
            do_not_apply_to_sp: false,
            do_not_apply_to_cf: false,
            do_not_apply_to_nr: false,
            do_not_apply_to_aff: false,
            leave_parenthetical: false,
            keep_after_semicolon: false,
            hiv_rule: HivRule::WantBoth,
            feature_list_type: FeatureListType::ListAllFeatures,
            misc_feat_rule: MiscFeatRule::NoncodingProductFeat,
            product_flag: 0,
            nuclear_copy_flag: 0,
            specify_nuclear_product: true,
            alt_splice_flag: false,
            suppress_locus_tags: false,
            suppress_alleles: false,
            gene_cluster_opp_strand: false,
            suppress_feature_alt_splice: false,
            suppress_mobile_element_subfeatures: false,
            suppress_misc_feature_subfeatures: false,
            keep_exons: false,
            keep_introns: false,
            keep_regulatory_features: false,
            keep_ltrs: false,
            keep_3utrs: false,
            keep_5utrs: false,
            keep_uorfs: false,
            keep_mobile_elements: false,
            keep_precursor_rna: false,
            keep_repeat_region: false,
            keep_misc_recomb: false,
            use_ncrna_comment: false,
            use_fake_promoters: false,
            suppressed_features: Vec::new(),
            subsources: Vec::new(),
            orgmods: Vec::new(),
            targeted_locus_name: Vec::new(),
            custom_feature_clause: Vec::new(),
        }
    }
}

impl AutoDefOptions {
    /// `CAutoDefOptions::InitFromUserObject`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_options.cpp:92-145
    pub(crate) fn init_from_user_object(obj: &AutoDefUserObject) -> Result<Self, AutoDefError> {
        let mut opts = Self {
            specify_nuclear_product: false,
            ..Self::default()
        };
        for field in &obj.fields {
            // NCBI's loop tests label-is-string with an empty body and unconditionally calls
            // `GetLabel().GetStr()`, throwing `CInvalidChoiceSelection` for an integer label.
            let label = match &field.label {
                super::UserFieldLabel::Str(s) => s.as_slice(),
                super::UserFieldLabel::Id => {
                    return Err(AutoDefError::ObjectIdNotStr);
                }
                super::UserFieldLabel::Unset => {
                    return Err(AutoDefError::ObjectIdUnset);
                }
            };
            opts.apply_field(label, field);
        }
        Ok(opts)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_options.cpp:98-144,168-209
    fn apply_field(&mut self, label: &[u8], field: &AutoDefUserField) {
        let lower: Vec<u8> = label.iter().map(u8::to_ascii_lowercase).collect();
        let bool_true = matches!(field.data, AutoDefUserData::Bool(true));
        match lower.as_slice() {
            b"allowmodatendoftaxname" if bool_true => self.allow_mod_at_end_of_taxname = true,
            b"altspliceflag" if bool_true => self.alt_splice_flag = true,
            b"donotapplytoaff" if bool_true => self.do_not_apply_to_aff = true,
            b"donotapplytocf" if bool_true => self.do_not_apply_to_cf = true,
            b"donotapplytonr" if bool_true => self.do_not_apply_to_nr = true,
            b"donotapplytosp" if bool_true => self.do_not_apply_to_sp = true,
            b"geneclusteroppstrand" if bool_true => self.gene_cluster_opp_strand = true,
            b"includecountrytext" if bool_true => self.include_country_text = true,
            b"keep3utrs" if bool_true => self.keep_3utrs = true,
            b"keep5utrs" if bool_true => self.keep_5utrs = true,
            b"keepaftersemicolon" if bool_true => self.keep_after_semicolon = true,
            b"keepexons" if bool_true => self.keep_exons = true,
            b"keepintrons" if bool_true => self.keep_introns = true,
            b"keepltrs" if bool_true => self.keep_ltrs = true,
            b"keepmiscrecomb" if bool_true => self.keep_misc_recomb = true,
            b"keepmobileelements" if bool_true => self.keep_mobile_elements = true,
            b"keepprecursorrna" if bool_true => self.keep_precursor_rna = true,
            b"keepregulatoryfeatures" | b"keeppromoters" if bool_true => {
                self.keep_regulatory_features = true
            }
            b"keeprepeatregion" if bool_true => self.keep_repeat_region = true,
            b"keepuorfs" if bool_true => self.keep_uorfs = true,
            b"leaveparenthetical" if bool_true => self.leave_parenthetical = true,
            b"specifynuclearproduct" if bool_true => self.specify_nuclear_product = true,
            b"suppressalleles" if bool_true => self.suppress_alleles = true,
            b"suppressfeaturealtsplice" if bool_true => self.suppress_feature_alt_splice = true,
            b"suppresslocustags" if bool_true => self.suppress_locus_tags = true,
            b"suppressmiscfeaturesubfeatures" if bool_true => {
                self.suppress_misc_feature_subfeatures = true
            }
            b"suppressmobileelementsubfeatures" if bool_true => {
                self.suppress_mobile_element_subfeatures = true
            }
            b"usefakepromoters" if bool_true => self.use_fake_promoters = true,
            b"uselabels" if bool_true => self.use_labels = true,
            b"usencrnacomment" if bool_true => self.use_ncrna_comment = true,
            b"productflag" => {
                if let AutoDefUserData::Str(s) = &field.data {
                    self.product_flag = genome_by_organelle(s);
                    self.nuclear_copy_flag = 0;
                    self.specify_nuclear_product = false;
                }
            }
            b"nuclearcopyflag" => {
                if let AutoDefUserData::Str(s) = &field.data {
                    self.nuclear_copy_flag = genome_by_organelle(s);
                    self.product_flag = 0;
                    self.specify_nuclear_product = false;
                }
            }
            b"featurelisttype" => {
                if let AutoDefUserData::Str(s) = &field.data {
                    self.feature_list_type = parse_feature_list_type(s);
                }
            }
            b"miscfeatrule" => {
                if let AutoDefUserData::Str(s) = &field.data {
                    self.misc_feat_rule = parse_misc_feat_rule(s);
                }
            }
            b"hivrule" => {
                if let AutoDefUserData::Str(s) = &field.data {
                    self.hiv_rule = parse_hiv_rule(s);
                }
            }
            b"suppressedfeatures" => self.set_suppressed_features(field),
            b"maxmods" => {
                if let AutoDefUserData::Int(v) = field.data {
                    self.max_mods = v;
                }
            }
            b"modifierlist" => self.set_modifier_list(field),
            b"targeted locus name" => {
                if let AutoDefUserData::Str(s) = &field.data {
                    self.targeted_locus_name = s.clone();
                }
            }
            b"customfeatureclause" => {
                if let AutoDefUserData::Str(s) = &field.data {
                    self.custom_feature_clause = s.clone();
                }
            }
            _ => {}
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_options.cpp:375-397
    fn set_suppressed_features(&mut self, field: &AutoDefUserField) {
        self.suppressed_features.clear();
        match &field.data {
            AutoDefUserData::Str(s) if s.eq_ignore_ascii_case(b"All") => {
                self.suppressed_features.push(feat_subtype::ANY);
            }
            AutoDefUserData::Strs(list) => {
                for name in list {
                    let val = subtype_name_to_value(name);
                    if val != feat_subtype::BAD {
                        self.suppressed_features.push(val);
                    }
                }
            }
            _ => {}
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_options.cpp:468-495
    fn set_modifier_list(&mut self, field: &AutoDefUserField) {
        self.orgmods.clear();
        self.subsources.clear();
        let AutoDefUserData::Fields(subfields) = &field.data else {
            return;
        };
        for sub in subfields {
            let super::UserFieldLabel::Str(label) = &sub.label else {
                continue;
            };
            let AutoDefUserData::Strs(list) = &sub.data else {
                continue;
            };
            if label.eq_ignore_ascii_case(b"SubSources") {
                for s in list {
                    // NCBI throws inside `GetSubtypeValue` on an unknown name and catches it,
                    // stopping the outer loop over `ModifierList` fields.
                    let Some(val) = subsource_subtype_value(s) else {
                        return;
                    };
                    self.subsources.push(val);
                }
            } else if label.eq_ignore_ascii_case(b"OrgMods") {
                for s in list {
                    let Some(val) = orgmod_subtype_value(s) else {
                        return;
                    };
                    self.orgmods.push(val);
                }
            }
        }
    }

    /// `CAutoDefOptions::IsFeatureSuppressed`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_options.cpp:333-341
    pub(crate) fn is_feature_suppressed(&self, subtype: u8) -> bool {
        self.suppressed_features
            .iter()
            .any(|&s| s == subtype || s == feat_subtype::ANY)
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_options.cpp:214-223,263
fn parse_feature_list_type(val: &[u8]) -> FeatureListType {
    if val.eq_ignore_ascii_case(b"Complete Genome") {
        FeatureListType::CompleteGenome
    } else if val.eq_ignore_ascii_case(b"Complete Sequence") {
        FeatureListType::CompleteSequence
    } else if val.eq_ignore_ascii_case(b"List All Features") {
        FeatureListType::ListAllFeatures
    } else if val.eq_ignore_ascii_case(b"Partial Genome") {
        FeatureListType::PartialGenome
    } else if val.eq_ignore_ascii_case(b"Partial Sequence") {
        FeatureListType::PartialSequence
    } else if val.eq_ignore_ascii_case(b"Sequence") {
        FeatureListType::Sequence
    } else if val.eq_ignore_ascii_case(b"Whole Genome Shotgun Sequence") {
        FeatureListType::WholeGenomeShotgunSequence
    } else {
        FeatureListType::ListAllFeatures
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_options.cpp:225-230,264
fn parse_misc_feat_rule(val: &[u8]) -> MiscFeatRule {
    if val.eq_ignore_ascii_case(b"CommentFeat") {
        MiscFeatRule::CommentFeat
    } else if val.eq_ignore_ascii_case(b"Delete") {
        MiscFeatRule::Delete
    } else {
        MiscFeatRule::NoncodingProductFeat
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_options.cpp:232-237,265
fn parse_hiv_rule(val: &[u8]) -> HivRule {
    if val.eq_ignore_ascii_case(b"PreferClone") {
        HivRule::PreferClone
    } else if val.eq_ignore_ascii_case(b"PreferIsolate") {
        HivRule::PreferIsolate
    } else {
        HivRule::WantBoth
    }
}

/// Organelle string lookup (`CBioSource::GetGenomeByOrganelle`).
///
/// Note that `sm_GenomeKeys` uses case-insensitive lookup while the fallback check for
/// `"mitochondrial"` is exact-case.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/BioSource.cpp:128-180
pub(crate) fn genome_by_organelle(organelle: &[u8]) -> i32 {
    let lower: Vec<u8> = organelle.iter().map(u8::to_ascii_lowercase).collect();
    match lower.as_slice() {
        b"apicoplast" | b"plastid:apicoplast" => genome::APICOPLAST,
        b"chloroplast" | b"plastid:chloroplast" => genome::CHLOROPLAST,
        b"chromatophore" | b"plastid:chromatophore" => genome::CHROMATOPHORE,
        b"chromoplast" | b"plastid:chromoplast" => genome::CHROMOPLAST,
        b"chromosome" => genome::CHROMOSOME,
        b"cyanelle" | b"plastid:cyanelle" => genome::CYANELLE,
        b"endogenous virus" | b"endogenous_virus" => genome::ENDOGENOUS_VIRUS,
        b"extrachrom" | b"extrachromosomal" => genome::EXTRACHROM,
        b"genomic" => 1,
        b"hydrogenosome" => genome::HYDROGENOSOME,
        b"insertion_seq" => 11,
        b"kinetoplast" | b"mitochondrion:kinetoplast" => genome::KINETOPLAST,
        b"leucoplast" | b"plastid:leucoplast" => genome::LEUCOPLAST,
        b"macronuclear" => genome::MACRONUCLEAR,
        b"mitochondrion" => genome::MITOCHONDRION,
        b"nucleomorph" => genome::NUCLEOMORPH,
        b"plasmid" => genome::PLASMID,
        b"plastid" => genome::PLASTID,
        b"proplastid" | b"plastid:proplastid" => genome::PROPLASTID,
        b"proviral" => genome::PROVIRAL,
        b"transposon" => 10,
        b"unknown" => 0,
        b"virion" => genome::VIRION,
        _ => {
            if organelle == b"mitochondrial" {
                genome::MITOCHONDRION
            } else {
                0
            }
        }
    }
}

fn normalize_modifier_name(raw: &[u8]) -> Vec<u8> {
    let trimmed = truncate_spaces_both(raw);
    trimmed
        .iter()
        .map(|&b| match b {
            b'_' | b' ' => b'-',
            other => other.to_ascii_lowercase(),
        })
        .collect()
}

/// SubSource subtype lookup by raw name (`CSubSource::GetSubtypeValue`).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/SubSource.cpp:126-152
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/seqfeat.asn:1232-1284
pub(crate) fn subsource_subtype_value(raw: &[u8]) -> Option<i32> {
    let name = normalize_modifier_name(raw);
    let val = match name.as_slice() {
        b"note" | b"subsource-note" | b"subsrc-note" | b"note-subsource" | b"other" => 255,
        b"chromosome" => 1,
        b"map" => 2,
        b"clone" => 3,
        b"subclone" => 4,
        b"haplotype" => 5,
        b"genotype" => 6,
        b"sex" => 7,
        b"cell-line" => 8,
        b"cell-type" => 9,
        b"tissue-type" => 10,
        b"clone-lib" => 11,
        b"dev-stage" => 12,
        b"frequency" => 13,
        b"germline" => 14,
        b"rearranged" => 15,
        b"lab-host" => 16,
        b"pop-variant" => 17,
        b"tissue-lib" => 18,
        b"plasmid-name" => 19,
        b"transposon-name" => 20,
        b"insertion-seq-name" => 21,
        b"plastid-name" => 22,
        b"country" => 23,
        b"segment" => 24,
        b"endogenous-virus-name" => 25,
        b"transgenic" => 26,
        b"environmental-sample" => 27,
        b"isolation-source" => 28,
        b"lat-lon" => 29,
        b"collection-date" => 30,
        b"collected-by" => 31,
        b"identified-by" => 32,
        b"fwd-primer-seq" => 33,
        b"rev-primer-seq" => 34,
        b"fwd-primer-name" => 35,
        b"rev-primer-name" => 36,
        b"metagenomic" => 37,
        b"mating-type" => 38,
        b"linkage-group" => 39,
        b"haplogroup" => 40,
        b"whole-replicon" => 41,
        b"phenotype" => 42,
        b"altitude" => 43,
        _ => return None,
    };
    Some(val)
}

/// OrgMod subtype lookup by raw name (`COrgMod::GetSubtypeValue`).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/OrgMod.cpp:62-83
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/seqfeat.asn:1085-1135
pub(crate) fn orgmod_subtype_value(raw: &[u8]) -> Option<i32> {
    let name = normalize_modifier_name(raw);
    let val = match name.as_slice() {
        b"note" | b"orgmod-note" | b"note-orgmod" | b"other" => 255,
        b"strain" => 2,
        b"substrain" => 3,
        b"type" => 4,
        b"subtype" => 5,
        b"variety" => 6,
        b"serotype" => 7,
        b"serogroup" => 8,
        b"serovar" => 9,
        b"cultivar" => 10,
        b"pathovar" => 11,
        b"chemovar" => 12,
        b"biovar" => 13,
        b"biotype" => 14,
        b"group" => 15,
        b"subgroup" => 16,
        b"isolate" => 17,
        b"common" => 18,
        b"acronym" => 19,
        b"dosage" => 20,
        b"nat-host" => 21,
        b"sub-species" => 22,
        b"specimen-voucher" => 23,
        b"authority" => 24,
        b"forma" => 25,
        b"forma-specialis" => 26,
        b"ecotype" => 27,
        b"synonym" => 28,
        b"anamorph" => 29,
        b"teleomorph" => 30,
        b"breed" => 31,
        b"gb-acronym" => 32,
        b"gb-anamorph" => 33,
        b"gb-synonym" => 34,
        b"culture-collection" => 35,
        b"bio-material" => 36,
        b"metagenome-source" => 37,
        b"type-material" => 38,
        b"nomenclature" => 39,
        b"old-lineage" => 253,
        b"old-name" => 254,
        _ => return None,
    };
    Some(val)
}

/// OrgMod raw subtype name (`COrgMod::GetSubtypeName`).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/OrgMod.cpp:108-124
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/seqfeat.asn:1085-1135
pub(crate) fn orgmod_subtype_name(stype: i32) -> &'static [u8] {
    match stype {
        2 => b"strain",
        3 => b"substrain",
        4 => b"type",
        5 => b"subtype",
        6 => b"variety",
        7 => b"serotype",
        8 => b"serogroup",
        9 => b"serovar",
        10 => b"cultivar",
        11 => b"pathovar",
        12 => b"chemovar",
        13 => b"biovar",
        14 => b"biotype",
        15 => b"group",
        16 => b"subgroup",
        17 => b"isolate",
        18 => b"common",
        19 => b"acronym",
        20 => b"dosage",
        21 => b"nat-host",
        22 => b"sub-species",
        23 => b"specimen-voucher",
        24 => b"authority",
        25 => b"forma",
        26 => b"forma-specialis",
        27 => b"ecotype",
        28 => b"synonym",
        29 => b"anamorph",
        30 => b"teleomorph",
        31 => b"breed",
        32 => b"gb-acronym",
        33 => b"gb-anamorph",
        34 => b"gb-synonym",
        35 => b"culture-collection",
        36 => b"bio-material",
        37 => b"metagenome-source",
        38 => b"type-material",
        39 => b"nomenclature",
        253 => b"old-lineage",
        254 => b"old-name",
        255 => b"note",
        _ => b"",
    }
}
