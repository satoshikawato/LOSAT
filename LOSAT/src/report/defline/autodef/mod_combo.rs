//! `CAutoDefModifierCombo` and `CAutoDefAvailableModifier` label formatting for `CAutoDef`.
//!
//! NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:51-951
//! NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_available_modifier.cpp:243-387

use std::collections::BTreeSet;

use crate::report::defline::html::{contains_bytes, contains_nocase, find_bytes_from, is_c_space};

use super::truncate_spaces_both;

use super::options::{orgmod_subtype_name, AutoDefOptions, HivRule};
use super::{AutoDefBioSource, AutoDefError};

/// `CBioSource::eOrigin_mut`.
const ORIGIN_MUT: i32 = 3;

/// `CSubSource::ESubtype` constants used by `CAutoDefModifierCombo`.
pub(crate) mod subsrc {
    pub(crate) const CHROMOSOME: i32 = 1;
    pub(crate) const MAP: i32 = 2;
    pub(crate) const CLONE: i32 = 3;
    pub(crate) const SUBCLONE: i32 = 4;
    pub(crate) const HAPLOTYPE: i32 = 5;
    pub(crate) const GENOTYPE: i32 = 6;
    pub(crate) const SEX: i32 = 7;
    pub(crate) const CELL_LINE: i32 = 8;
    pub(crate) const CELL_TYPE: i32 = 9;
    pub(crate) const TISSUE_TYPE: i32 = 10;
    pub(crate) const CLONE_LIB: i32 = 11;
    pub(crate) const DEV_STAGE: i32 = 12;
    pub(crate) const FREQUENCY: i32 = 13;
    pub(crate) const GERMLINE: i32 = 14;
    pub(crate) const LAB_HOST: i32 = 16;
    pub(crate) const POP_VARIANT: i32 = 17;
    pub(crate) const TISSUE_LIB: i32 = 18;
    pub(crate) const PLASMID_NAME: i32 = 19;
    pub(crate) const TRANSPOSON_NAME: i32 = 20;
    pub(crate) const INSERTION_SEQ_NAME: i32 = 21;
    pub(crate) const PLASTID_NAME: i32 = 22;
    pub(crate) const COUNTRY: i32 = 23;
    pub(crate) const SEGMENT: i32 = 24;
    pub(crate) const ENDOGENOUS_VIRUS_NAME: i32 = 25;
    pub(crate) const TRANSGENIC: i32 = 26;
    pub(crate) const ISOLATION_SOURCE: i32 = 28;
    pub(crate) const LAT_LON: i32 = 29;
    pub(crate) const COLLECTION_DATE: i32 = 30;
    pub(crate) const COLLECTED_BY: i32 = 31;
    pub(crate) const IDENTIFIED_BY: i32 = 32;
    pub(crate) const LINKAGE_GROUP: i32 = 39;
    pub(crate) const HAPLOGROUP: i32 = 40;
    pub(crate) const ALTITUDE: i32 = 43;
    pub(crate) const OTHER: i32 = 255;
}

/// `COrgMod::ESubtype` constants used by `CAutoDefModifierCombo`.
pub(crate) mod omod {
    pub(crate) const STRAIN: i32 = 2;
    pub(crate) const SUBSTRAIN: i32 = 3;
    pub(crate) const VARIETY: i32 = 6;
    pub(crate) const SEROTYPE: i32 = 7;
    pub(crate) const SEROGROUP: i32 = 8;
    pub(crate) const SEROVAR: i32 = 9;
    pub(crate) const CULTIVAR: i32 = 10;
    pub(crate) const PATHOVAR: i32 = 11;
    pub(crate) const CHEMOVAR: i32 = 12;
    pub(crate) const BIOVAR: i32 = 13;
    pub(crate) const BIOTYPE: i32 = 14;
    pub(crate) const ISOLATE: i32 = 17;
    pub(crate) const COMMON: i32 = 18;
    pub(crate) const NAT_HOST: i32 = 21;
    pub(crate) const SUB_SPECIES: i32 = 22;
    pub(crate) const SPECIMEN_VOUCHER: i32 = 23;
    pub(crate) const FORMA: i32 = 25;
    pub(crate) const FORMA_SPECIALIS: i32 = 26;
    pub(crate) const ECOTYPE: i32 = 27;
    pub(crate) const BREED: i32 = 31;
    pub(crate) const GB_ACRONYM: i32 = 32;
    pub(crate) const GB_ANAMORPH: i32 = 33;
    pub(crate) const GB_SYNONYM: i32 = 34;
    pub(crate) const CULTURE_COLLECTION: i32 = 35;
    pub(crate) const BIO_MATERIAL: i32 = 36;
    pub(crate) const OTHER: i32 = 255;
}

/// `s_PreferredList`: output ordering of `OrgMod` and `SubSource` modifiers in source descriptions.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:675-714
const PREFERRED_LIST: &[(i32, bool)] = &[
    (subsrc::TRANSGENIC, false),
    (omod::CULTURE_COLLECTION, true),
    (omod::STRAIN, true),
    (omod::ISOLATE, true),
    (omod::CULTIVAR, true),
    (omod::SPECIMEN_VOUCHER, true),
    (omod::ECOTYPE, true),
    (omod::SEROTYPE, true),
    (omod::BREED, true),
    (omod::BIO_MATERIAL, true),
    (omod::BIOTYPE, true),
    (omod::BIOVAR, true),
    (omod::CHEMOVAR, true),
    (omod::PATHOVAR, true),
    (omod::SEROGROUP, true),
    (omod::SEROVAR, true),
    (omod::SUBSTRAIN, true),
    (subsrc::PLASMID_NAME, false),
    (subsrc::ENDOGENOUS_VIRUS_NAME, false),
    (subsrc::CLONE, false),
    (subsrc::HAPLOTYPE, false),
    (subsrc::CELL_LINE, false),
    (subsrc::CHROMOSOME, false),
    (subsrc::COUNTRY, false),
    (subsrc::DEV_STAGE, false),
    (subsrc::GENOTYPE, false),
    (subsrc::HAPLOGROUP, false),
    (subsrc::LINKAGE_GROUP, false),
    (subsrc::MAP, false),
    (subsrc::POP_VARIANT, false),
    (subsrc::SEGMENT, false),
    (subsrc::SUBCLONE, false),
    (subsrc::OTHER, false),
    (omod::OTHER, true),
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum InfluenzaType {
    NotInfluenza,
    InfluenzaA,
    InfluenzaB,
    InfluenzaC,
    InfluenzaD,
}

/// `CAutoDefModifierCombo` configured from `CAutoDefOptions`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:51-164
#[derive(Clone, Debug)]
pub(crate) struct AutoDefModifierCombo {
    use_modifier_labels: bool,
    allow_mod_at_end_of_taxname: bool,
    keep_country_text: bool,
    exclude_sp_orgs: bool,
    exclude_cf_orgs: bool,
    exclude_nr_orgs: bool,
    exclude_aff_orgs: bool,
    keep_paren: bool,
    keep_after_semicolon: bool,
    hiv_rule: HivRule,
    subsources: Vec<i32>,
    orgmods: Vec<i32>,
}

impl AutoDefModifierCombo {
    /// `CAutoDefModifierCombo::SetOptions` / `InitFromOptions`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:116-138
    pub(crate) fn from_options(opts: &AutoDefOptions) -> Self {
        Self {
            use_modifier_labels: opts.use_labels,
            allow_mod_at_end_of_taxname: opts.allow_mod_at_end_of_taxname,
            keep_country_text: opts.include_country_text,
            exclude_sp_orgs: opts.do_not_apply_to_sp,
            exclude_cf_orgs: opts.do_not_apply_to_cf,
            exclude_nr_orgs: opts.do_not_apply_to_nr,
            exclude_aff_orgs: opts.do_not_apply_to_aff,
            keep_paren: opts.leave_parenthetical,
            keep_after_semicolon: opts.keep_after_semicolon,
            hiv_rule: opts.hiv_rule,
            subsources: opts.subsources.clone(),
            orgmods: opts.orgmods.clone(),
        }
    }

    /// `CAutoDefModifierCombo::GetSourceDescriptionString`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:782-910
    pub(crate) fn get_source_description_string(
        &self,
        bsrc: &AutoDefBioSource,
    ) -> Result<Vec<u8>, AutoDefError> {
        if !bsrc.has_taxname {
            return Err(AutoDefError::TaxnameUnset);
        }
        let mut desc = bsrc.taxname.clone();
        self.clean_up_tax_name(&mut desc);

        let influenza_type = get_influenza_type(&desc);

        let mut orgmods = BTreeSet::new();
        let mut subsrcs = BTreeSet::new();

        add_required_subsource_modifiers(&mut subsrcs, bsrc);
        self.add_hiv_modifiers(&mut orgmods, &mut subsrcs, bsrc);
        add_influenza_modifiers(&mut orgmods, &mut subsrcs, influenza_type);
        add_type_strain_modifiers(&mut orgmods, bsrc);

        let mut no_extras = false;
        if self.exclude_sp_orgs {
            if let Some(pos) = find_bytes_from(&desc, b" sp. ", 0) {
                if pos < 2 || !desc[pos - 2..].starts_with(b"f.") {
                    no_extras = true;
                    subsrcs.insert(subsrc::PLASMID_NAME);
                }
            }
        }
        if self.exclude_cf_orgs && contains_bytes(&desc, b" cf. ") {
            no_extras = true;
        }
        if self.exclude_nr_orgs && contains_bytes(&desc, b" nr. ") {
            no_extras = true;
        }
        if self.exclude_aff_orgs && contains_bytes(&desc, b" aff. ") {
            no_extras = true;
        }

        if !no_extras {
            if bsrc.origin == Some(ORIGIN_MUT) {
                let mut prefixed = Vec::with_capacity(7 + desc.len());
                prefixed.extend_from_slice(b"Mutant ");
                prefixed.extend_from_slice(&desc);
                desc = prefixed;
            }
            for &om in &self.orgmods {
                orgmods.insert(om);
            }
            for &ss in &self.subsources {
                subsrcs.insert(ss);
            }
        }

        if influenza_type != InfluenzaType::NotInfluenza {
            if bsrc.has_orgmod(omod::STRAIN)
                || (influenza_type == InfluenzaType::InfluenzaA && bsrc.has_orgmod(omod::SEROTYPE))
            {
                let mut paren = Vec::from(&b" ("[..]);
                for &(st, ref val) in &bsrc.orgmods {
                    if st == omod::STRAIN && !is_blank(val) {
                        paren.extend_from_slice(val);
                        break;
                    }
                }
                if influenza_type == InfluenzaType::InfluenzaA {
                    let mut serotype: Option<&[u8]> = None;
                    for &(st, ref val) in &bsrc.orgmods {
                        if st == omod::SEROTYPE && !is_blank(val) {
                            serotype = Some(val.as_slice());
                            break;
                        }
                    }
                    if let Some(s) = serotype {
                        paren.push(b'(');
                        paren.extend_from_slice(s);
                        paren.push(b')');
                    }
                }
                paren.push(b')');
                if !desc.ends_with(&paren) {
                    desc.extend_from_slice(&paren);
                }
            }
            if bsrc.has_subsrc(subsrc::CLONE) && !self.use_modifier_labels {
                desc.extend_from_slice(b" clone");
            }
            self.add_subsource_string(&mut desc, bsrc, subsrc::CLONE);
            self.add_subsource_string(&mut desc, bsrc, subsrc::SEGMENT);
        }

        for &(st, is_orgmod) in PREFERRED_LIST {
            if is_orgmod {
                if orgmods.contains(&st)
                    && !special_handling_for_influenza_orgmod(influenza_type, st)
                {
                    self.add_orgmod_string(&mut desc, bsrc, st);
                }
            } else if subsrcs.contains(&st)
                && !special_handling_for_influenza_subsrc(influenza_type, st)
            {
                self.add_subsource_string(&mut desc, bsrc, st);
            }
        }

        add_minicircle(&mut desc, bsrc);
        Ok(desc)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:295-310
    fn clean_up_tax_name(&self, tax_name: &mut Vec<u8>) {
        if tax_name.eq_ignore_ascii_case(b"Human immunodeficiency virus type 1")
            || tax_name.eq_ignore_ascii_case(b"Human immunodeficiency virus 1")
        {
            tax_name.clear();
            tax_name.extend_from_slice(b"HIV-1");
        } else if tax_name.eq_ignore_ascii_case(b"Human immunodeficiency virus type 2")
            || tax_name.eq_ignore_ascii_case(b"Human immunodeficiency virus 2")
        {
            tax_name.clear();
            tax_name.extend_from_slice(b"HIV-2");
        } else if !self.keep_paren {
            if let Some(pos) = tax_name.iter().position(|&b| b == b'(') {
                tax_name.truncate(pos);
                let trimmed = truncate_spaces_both(tax_name).to_vec();
                *tax_name = trimmed;
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:254-274
    fn subsource_label(&self, st: i32) -> &'static [u8] {
        if st == subsrc::ENDOGENOUS_VIRUS_NAME {
            b"endogenous virus"
        } else if st == subsrc::TRANSGENIC {
            b"transgenic"
        } else if st == subsrc::PLASMID_NAME {
            b"plasmid"
        } else if st == subsrc::COUNTRY {
            b"from"
        } else if st == subsrc::SEGMENT {
            b"segment"
        } else if self.use_modifier_labels {
            available_subsource_label(st)
        } else {
            b""
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:277-289
    fn orgmod_label(&self, st: i32) -> &'static [u8] {
        if st == omod::NAT_HOST {
            b"from"
        } else if self.use_modifier_labels {
            available_orgmod_label(st)
        } else {
            b""
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:341-378
    fn add_subsource_string(&self, desc: &mut Vec<u8>, bsrc: &AutoDefBioSource, st: i32) -> bool {
        let mut used = false;
        for &(sub_st, ref name) in &bsrc.subsources {
            if sub_st != st {
                continue;
            }
            let lbl = self.subsource_label(st);
            if !is_blank(lbl) {
                desc.push(b' ');
                desc.extend_from_slice(lbl);
            }
            let mut val = name.as_slice();
            if !self.keep_after_semicolon {
                if let Some(pos) = val.iter().position(|&b| b == b';') {
                    val = &val[..pos];
                }
            }
            if st == subsrc::COUNTRY && !self.keep_country_text {
                if let Some(pos) = val.iter().position(|&b| b == b':') {
                    val = &val[..pos];
                }
            } else if st == subsrc::PLASMID_NAME && val.eq_ignore_ascii_case(b"unnamed") {
                val = b"";
            }
            if !is_blank(val) {
                desc.push(b' ');
                desc.extend_from_slice(val);
            }
            used = true;
        }
        used
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:415-461
    fn add_orgmod_string(&self, desc: &mut Vec<u8>, bsrc: &AutoDefBioSource, st: i32) -> bool {
        let mut used = false;
        for &(mod_st, ref subname) in &bsrc.orgmods {
            if mod_st != st {
                continue;
            }
            let mut val = subname.as_slice();
            if !self.keep_after_semicolon {
                if let Some(pos) = val.iter().position(|&b| b == b';') {
                    val = &val[..pos];
                }
            }
            if st == omod::SPECIMEN_VOUCHER && val.starts_with(b"personal:") {
                val = &val[9..];
            }
            let check_in_taxname = matches!(
                st,
                omod::STRAIN
                    | omod::VARIETY
                    | omod::SUB_SPECIES
                    | omod::FORMA
                    | omod::FORMA_SPECIALIS
                    | omod::PATHOVAR
                    | omod::SPECIMEN_VOUCHER
                    | omod::ISOLATE
            );
            if check_in_taxname
                && is_modifier_in_string(val, &bsrc.taxname, self.allow_mod_at_end_of_taxname)
            {
                continue;
            }
            let lbl = self.orgmod_label(st);
            if !is_blank(lbl) {
                desc.push(b' ');
                desc.extend_from_slice(lbl);
            }
            desc.push(b' ');
            desc.extend_from_slice(val);
            used = true;
            break;
        }
        used
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:475-529
    fn add_hiv_modifiers(
        &self,
        extra_orgmods: &mut BTreeSet<i32>,
        extra_subsrcs: &mut BTreeSet<i32>,
        bsrc: &AutoDefBioSource,
    ) {
        if !bsrc.has_taxname {
            return;
        }
        let mut clean = bsrc.taxname.clone();
        self.clean_up_tax_name(&mut clean);
        if clean != b"HIV-1" && clean != b"HIV-2" {
            return;
        }
        extra_subsrcs.insert(subsrc::COUNTRY);

        let src_has_clone = bsrc.has_subsrc(subsrc::CLONE);
        let src_has_isolate = bsrc.has_orgmod(omod::ISOLATE);
        let src_has_strain = bsrc.has_orgmod(omod::STRAIN);

        let has_clone = self.subsources.contains(&subsrc::CLONE);
        let has_isolate = self.orgmods.contains(&omod::ISOLATE);
        let has_strain = self.orgmods.contains(&omod::STRAIN);

        if (has_clone && src_has_clone)
            || (has_isolate && src_has_isolate)
            || (has_strain && src_has_strain)
        {
            return;
        }
        let mut use_isolate = false;
        if !has_isolate
            && src_has_isolate
            && (matches!(self.hiv_rule, HivRule::PreferIsolate | HivRule::WantBoth)
                || !src_has_clone)
            && extra_orgmods.insert(omod::ISOLATE)
        {
            use_isolate = true;
        }
        if !has_strain && src_has_strain && !use_isolate {
            extra_orgmods.insert(omod::STRAIN);
        }
        if !has_clone
            && src_has_clone
            && (matches!(self.hiv_rule, HivRule::PreferClone | HivRule::WantBoth)
                || (!src_has_isolate && !src_has_strain))
        {
            extra_subsrcs.insert(subsrc::CLONE);
        }
    }
}

/// `CAutoDefModifierCombo::IsModifierInString`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:380-412
pub(crate) fn is_modifier_in_string(
    find_this: &[u8],
    mut find_in: &[u8],
    ignore_at_end: bool,
) -> bool {
    loop {
        // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:382-412
        let pos = if find_this.is_empty() {
            0
        } else {
            let Some(p) = find_bytes_from(find_in, find_this, 0) else {
                return false;
            };
            p
        };
        let end = pos + find_this.len();
        let before_ok = pos == 0 || matches!(find_in[pos - 1], b'(' | b' ');
        let after_ok = end == find_in.len() || matches!(find_in[end], b')' | b' ' | 0);
        let at_end = pos == find_in.len() - find_this.len();
        if !before_ok || !after_ok {
            if at_end {
                return false;
            }
            find_in = &find_in[pos + 1..];
            continue;
        }
        return !(at_end && ignore_at_end);
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:532-545
fn get_influenza_type(taxname: &[u8]) -> InfluenzaType {
    if starts_with_nocase(taxname, b"Influenza A virus") {
        InfluenzaType::InfluenzaA
    } else if starts_with_nocase(taxname, b"Influenza B virus") {
        InfluenzaType::InfluenzaB
    } else if starts_with_nocase(taxname, b"Influenza C virus") {
        InfluenzaType::InfluenzaC
    } else if starts_with_nocase(taxname, b"Influenza D virus") {
        InfluenzaType::InfluenzaD
    } else {
        InfluenzaType::NotInfluenza
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:548-572
fn special_handling_for_influenza_subsrc(t: InfluenzaType, st: i32) -> bool {
    t != InfluenzaType::NotInfluenza && matches!(st, subsrc::CLONE | subsrc::SEGMENT)
}

fn special_handling_for_influenza_orgmod(t: InfluenzaType, st: i32) -> bool {
    match t {
        InfluenzaType::NotInfluenza => false,
        InfluenzaType::InfluenzaA => matches!(st, omod::STRAIN | omod::SEROTYPE),
        _ => st == omod::STRAIN,
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:575-608
fn add_influenza_modifiers(
    extra_orgmods: &mut BTreeSet<i32>,
    extra_subsrcs: &mut BTreeSet<i32>,
    t: InfluenzaType,
) {
    match t {
        InfluenzaType::InfluenzaA => {
            extra_orgmods.insert(omod::STRAIN);
            extra_orgmods.insert(omod::SEROTYPE);
            extra_subsrcs.insert(subsrc::CLONE);
            extra_subsrcs.insert(subsrc::SEGMENT);
        }
        InfluenzaType::InfluenzaB | InfluenzaType::InfluenzaC | InfluenzaType::InfluenzaD => {
            extra_orgmods.insert(omod::STRAIN);
            extra_subsrcs.insert(subsrc::CLONE);
            extra_subsrcs.insert(subsrc::SEGMENT);
        }
        InfluenzaType::NotInfluenza => {}
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:623-641
fn add_required_subsource_modifiers(extra_subsrcs: &mut BTreeSet<i32>, bsrc: &AutoDefBioSource) {
    extra_subsrcs.insert(subsrc::TRANSGENIC);
    extra_subsrcs.insert(subsrc::PLASMID_NAME);
    extra_subsrcs.insert(subsrc::ENDOGENOUS_VIRUS_NAME);
    if bsrc.has_taxname && bsrc.taxname.starts_with(b"Influenza ") {
        extra_subsrcs.insert(subsrc::SEGMENT);
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:644-667
fn add_type_strain_modifiers(extra_orgmods: &mut BTreeSet<i32>, bsrc: &AutoDefBioSource) {
    for &(st, ref subname) in &bsrc.orgmods {
        if st == omod::OTHER && contains_nocase(subname, b"type strain of") {
            extra_orgmods.insert(omod::STRAIN);
            break;
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_mod_combo.cpp:913-951
fn add_minicircle_note(desc: &mut Vec<u8>, note: &[u8]) {
    for tok in note.split(|&b| b == b';') {
        if tok.is_empty() {
            continue;
        }
        if contains_bytes(tok, b"maxicircle") || contains_bytes(tok, b"minicircle") {
            let trimmed = truncate_spaces_both(tok);
            desc.push(b' ');
            desc.extend_from_slice(trimmed);
        }
    }
}

fn add_minicircle(desc: &mut Vec<u8>, bsrc: &AutoDefBioSource) {
    for &(st, ref name) in &bsrc.subsources {
        if st == subsrc::OTHER {
            add_minicircle_note(desc, name);
        }
    }
    for &(st, ref subname) in &bsrc.orgmods {
        if st == omod::OTHER {
            add_minicircle_note(desc, subname);
        }
    }
}

/// `CAutoDefAvailableModifier::GetSubSourceLabel`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_available_modifier.cpp:243-348
fn available_subsource_label(st: i32) -> &'static [u8] {
    match st {
        subsrc::ENDOGENOUS_VIRUS_NAME => b"endogenous virus",
        subsrc::TRANSGENIC => b"transgenic",
        subsrc::PLASMID_NAME => b"plasmid",
        subsrc::COUNTRY => b"country",
        subsrc::CHROMOSOME => b"chromosome",
        subsrc::CLONE => b"clone",
        subsrc::SUBCLONE => b"subclone",
        subsrc::HAPLOTYPE => b"haplotype",
        subsrc::HAPLOGROUP => b"haplogroup",
        subsrc::GENOTYPE => b"genotype",
        subsrc::SEX => b"sex",
        subsrc::CELL_LINE => b"cell line",
        subsrc::CELL_TYPE => b"cell type",
        subsrc::TISSUE_TYPE => b"tissue type",
        subsrc::CLONE_LIB => b"clone lib",
        subsrc::DEV_STAGE => b"dev stage",
        subsrc::FREQUENCY => b"frequency",
        subsrc::GERMLINE => b"germline",
        subsrc::LAB_HOST => b"lab host",
        subsrc::POP_VARIANT => b"pop variant",
        subsrc::TISSUE_LIB => b"tissue lib",
        subsrc::TRANSPOSON_NAME => b"transposon",
        subsrc::INSERTION_SEQ_NAME => b"insertion sequence",
        subsrc::PLASTID_NAME => b"plastid",
        subsrc::SEGMENT => b"segment",
        subsrc::ISOLATION_SOURCE => b"isolation source",
        subsrc::LAT_LON => b"lat lon",
        subsrc::ALTITUDE => b"altitude",
        subsrc::COLLECTION_DATE => b"collection date",
        subsrc::COLLECTED_BY => b"collected by",
        subsrc::IDENTIFIED_BY => b"identified by",
        subsrc::LINKAGE_GROUP => b"linkage group",
        _ => b"",
    }
}

/// `CAutoDefAvailableModifier::GetOrgModLabel`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_available_modifier.cpp:351-387
fn available_orgmod_label(st: i32) -> &'static [u8] {
    match st {
        omod::NAT_HOST => b"specific host",
        omod::CULTURE_COLLECTION => b"culture",
        omod::COMMON => b"common name",
        omod::SUB_SPECIES => b"subspecies",
        omod::SPECIMEN_VOUCHER => b"voucher",
        omod::FORMA_SPECIALIS => b"forma specialis",
        omod::GB_ACRONYM => b"acronym",
        omod::GB_ANAMORPH => b"anamorph",
        omod::GB_SYNONYM => b"synonym",
        _ => orgmod_subtype_name(st),
    }
}

pub(crate) fn is_blank(s: &[u8]) -> bool {
    s.iter().all(|&b| is_c_space(b))
}

pub(crate) fn starts_with_nocase(haystack: &[u8], needle: &[u8]) -> bool {
    haystack.len() >= needle.len() && haystack[..needle.len()].eq_ignore_ascii_case(needle)
}
