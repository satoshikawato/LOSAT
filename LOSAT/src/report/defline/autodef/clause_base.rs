//! `CAutoDefFeatureClause_Base`, `CAutoDefUnknownGeneList`, and `CAutoDefExonListClause`
//! tree operations, grouping passes, clause listing, and phrase parsers.
//!
//! NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:54-2021

use crate::report::defline::html::{contains_bytes, find_bytes_from, is_c_space};

use super::truncate_spaces_both;

use super::clause::{parse_trna_string, Clause, ClauseArena, ClauseId, ClauseKind};
use super::feature_label::feat_subtype;
use super::loc::{merge_sorted_locs, seq_loc_intersect, share_interval, AutoDefLoc, LocCompare};
use super::mod_combo::is_blank;
use super::options::AutoDefOptions;
use super::{AutoDefContext, AutoDefError, AutoDefFeature};

/// `CAutoDefFeatureClause_Base::IsuORF`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:84-97
pub(crate) fn is_uorf(product: &[u8]) -> bool {
    if let Some(pos) = find_bytes_from(product, b"uORF", 0) {
        let before_ok = pos == 0 || is_c_space(product[pos - 1]);
        let after_ok = pos + 4 == product.len() || is_c_space(product[pos + 4]);
        if before_ok && after_ok {
            return true;
        }
    }
    product.ends_with(b"leader peptide")
}

/// `unwanted_words` stripped from alternatively spliced product names.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:838
const UNWANTED_SPLICE_WORDS: &[&[u8]] =
    &[b"splice variant", b"splice product", b"variant", b"isoform"];

/// `kRNAMiscWords` recognized inside `misc_RNA` / `misc_feature` comments.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1711-1718
pub(crate) const RNA_MISC_WORDS: &[&[u8]] = &[
    b"internal transcribed spacer",
    b"external transcribed spacer",
    b"ribosomal RNA intergenic spacer",
    b"ribosomal RNA",
    b"intergenic spacer",
    b"tRNA-",
];

/// `CAutoDefFeatureClause_Base::ERnaMiscWord`.
///
/// NCBI reference (598d8ae6): c++/include/objmgr/util/autodef_feature_clause_base.hpp:204-212
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RnaMiscWord {
    InternalSpacer = 0,
    ExternalSpacer = 1,
    RnaIntergenicSpacer = 2,
    Rna = 3,
    IntergenicSpacer = 4,
    Trna = 5,
    Unrecognized = 6,
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1720-1738
pub(crate) fn get_rna_misc_word_type(phrase: &[u8]) -> RnaMiscWord {
    for (i, word) in RNA_MISC_WORDS.iter().enumerate() {
        if contains_bytes(phrase, word) {
            return match i {
                0 => RnaMiscWord::InternalSpacer,
                1 => RnaMiscWord::ExternalSpacer,
                2 => RnaMiscWord::RnaIntergenicSpacer,
                3 => RnaMiscWord::Rna,
                4 => RnaMiscWord::IntergenicSpacer,
                5 => RnaMiscWord::Trna,
                _ => RnaMiscWord::Unrecognized,
            };
        }
    }
    RnaMiscWord::Unrecognized
}

pub(crate) fn get_rna_misc_word(word_type: RnaMiscWord) -> &'static [u8] {
    let idx = word_type as usize;
    RNA_MISC_WORDS.get(idx).copied().unwrap_or(b"")
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1741-1782
pub(crate) fn get_misc_rna_elements(comment: &[u8]) -> Vec<Vec<u8>> {
    let mut elements = Vec::new();
    let parts = split_merge_delimiters(comment, b',');
    if parts.is_empty() {
        return elements;
    }
    for part in parts {
        if let Some(pos) = find_bytes_from(part, b" and ", 0) {
            if pos > 0 && !add_one_misc_word_element(&part[..pos], &mut elements) {
                break;
            }
            if !add_one_misc_word_element(&part[pos + 5..], &mut elements) {
                break;
            }
        } else if !add_one_misc_word_element(part, &mut elements) {
            break;
        }
    }
    elements
}

fn add_one_misc_word_element(phrase: &[u8], elements: &mut Vec<Vec<u8>>) -> bool {
    let val = truncate_spaces_both(phrase);
    if get_rna_misc_word_type(val) == RnaMiscWord::Unrecognized {
        elements.clear();
        false
    } else {
        elements.push(val.to_vec());
        true
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum TrnaSpacerType {
    Gene,
    Spacer,
    Unrecognized,
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1785-1861
fn trna_intergenic_spacer_type(phrase: &[u8]) -> TrnaSpacerType {
    if phrase.ends_with(b" intergenic spacer") {
        TrnaSpacerType::Spacer
    } else if parse_trna_string(phrase).is_some() {
        TrnaSpacerType::Gene
    } else {
        TrnaSpacerType::Unrecognized
    }
}

fn trna_gene_from_product(label: &[u8]) -> &'static [u8] {
    if !label.starts_with(b"tRNA-") {
        return b"";
    }
    let prod = &label[5..];
    if prod.eq_ignore_ascii_case(b"Ala") {
        b"trnA"
    } else if prod.eq_ignore_ascii_case(b"Asx") {
        b"trnB"
    } else if prod.eq_ignore_ascii_case(b"Cys") {
        b"trnC"
    } else if prod.eq_ignore_ascii_case(b"Asp") {
        b"trnD"
    } else if prod.eq_ignore_ascii_case(b"Glu") {
        b"trnE"
    } else if prod.eq_ignore_ascii_case(b"Phe") {
        b"trnF"
    } else if prod.eq_ignore_ascii_case(b"Gly") {
        b"trnG"
    } else if prod.eq_ignore_ascii_case(b"His") {
        b"trnH"
    } else if prod.eq_ignore_ascii_case(b"Ile") {
        b"trnI"
    } else if prod.eq_ignore_ascii_case(b"Xle") {
        b"trnJ"
    } else if prod.eq_ignore_ascii_case(b"Lys") {
        b"trnK"
    } else if prod.eq_ignore_ascii_case(b"Leu") {
        b"trnL"
    } else if prod.eq_ignore_ascii_case(b"Met") {
        b"trnM"
    } else if prod.eq_ignore_ascii_case(b"Asn") {
        b"trnN"
    } else if prod.eq_ignore_ascii_case(b"Pyl") {
        b"trnO"
    } else if prod.eq_ignore_ascii_case(b"Pro") {
        b"trnP"
    } else if prod.eq_ignore_ascii_case(b"Gln") {
        b"trnQ"
    } else if prod.eq_ignore_ascii_case(b"Arg") {
        b"trnR"
    } else if prod.eq_ignore_ascii_case(b"Ser") {
        b"trnS"
    } else if prod.eq_ignore_ascii_case(b"Thr") {
        b"trnT"
    } else if prod.eq_ignore_ascii_case(b"Sec") {
        b"trnU"
    } else if prod.eq_ignore_ascii_case(b"Val") {
        b"trnV"
    } else if prod.eq_ignore_ascii_case(b"Trp") {
        b"trnW"
    } else if prod.eq_ignore_ascii_case(b"OTHER") {
        b"trnX"
    } else if prod.eq_ignore_ascii_case(b"Tyr") {
        b"trnY"
    } else if prod.eq_ignore_ascii_case(b"Glx") {
        b"trnZ"
    } else {
        b""
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1864-1937
pub(crate) fn get_trna_intergenic_spacer_clause_phrases(comment: &[u8]) -> Vec<Vec<u8>> {
    let mut elements = Vec::new();
    let parts = split_merge_delimiters(comment, b',');
    if parts.is_empty() {
        return elements;
    }
    for part in parts {
        if let Some(pos) = find_bytes_from(part, b" and ", 0) {
            if pos > 0 && !add_one_trna_spacer_element(&part[..pos], &mut elements) {
                break;
            }
            if !add_one_trna_spacer_element(&part[pos + 5..], &mut elements) {
                break;
            }
        } else {
            add_one_trna_spacer_element(part, &mut elements);
        }
    }
    elements
}

fn add_one_trna_spacer_element(phrase: &[u8], elements: &mut Vec<Vec<u8>>) -> bool {
    let val = truncate_spaces_both(phrase);
    let word_type = trna_intergenic_spacer_type(val);
    if word_type == TrnaSpacerType::Unrecognized {
        elements.clear();
        return false;
    }
    if let Some(prev) = elements.last() {
        let prev_type = trna_intergenic_spacer_type(prev);
        if word_type == prev_type {
            elements.clear();
            return false;
        }
        if word_type == TrnaSpacerType::Gene {
            let (mut gene_name, prod_name) = parse_trna_string(val).unwrap_or_default();
            if is_blank(&gene_name) {
                gene_name = trna_gene_from_product(&prod_name).to_vec();
            }
            let mut suffix = Vec::with_capacity(1 + gene_name.len() + 18);
            suffix.push(b'-');
            suffix.extend_from_slice(&gene_name);
            suffix.extend_from_slice(b" intergenic spacer");
            if !prev.ends_with(&suffix) {
                elements.clear();
                return false;
            }
        } else {
            let (mut gene_name, prod_name) = parse_trna_string(prev).unwrap_or_default();
            if is_blank(&gene_name) {
                gene_name = trna_gene_from_product(&prod_name).to_vec();
            }
            let mut prefix = Vec::with_capacity(gene_name.len() + 1);
            prefix.extend_from_slice(&gene_name);
            prefix.push(b'-');
            if !val.starts_with(&prefix) {
                elements.clear();
                return false;
            }
        }
    }
    elements.push(val.to_vec());
    true
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1940-1997
pub(crate) fn is_valid_feature_clause_phrase(phrase: &[u8]) -> bool {
    phrase == b"control region"
        || phrase == b"D-loop"
        || parse_trna_string(phrase).is_some()
        || get_rna_misc_word_type(phrase) != RnaMiscWord::Unrecognized
}

pub(crate) fn get_feature_clause_phrases(mut comment: &[u8]) -> Vec<Vec<u8>> {
    let mut phrases = Vec::new();
    if let Some(rest) = comment.strip_prefix(b"contains ") {
        comment = rest;
    }
    let mut fail = false;
    for part in split_keep_empty(comment, b',') {
        let mut phrase = truncate_spaces_both(part);
        if let Some(rest) = phrase.strip_prefix(b"and ") {
            phrase = rest;
        }
        if let Some(pos) = find_bytes_from(phrase, b" and ", 0) {
            let one = &phrase[..pos];
            let two = &phrase[pos + 5..];
            if is_valid_feature_clause_phrase(one) && is_valid_feature_clause_phrase(two) {
                phrases.push(one.to_vec());
                phrases.push(two.to_vec());
            } else {
                fail = true;
                break;
            }
        } else if is_valid_feature_clause_phrase(phrase) {
            phrases.push(phrase.to_vec());
        } else {
            fail = true;
            break;
        }
    }
    if fail {
        phrases.clear();
    }
    phrases
}

/// Splits by delimiter omitting empty tokens (as `NStr::Split` with `fSplit_MergeDelimiters`).
fn split_merge_delimiters(s: &[u8], delim: u8) -> Vec<&[u8]> {
    s.split(|&b| b == delim).filter(|p| !p.is_empty()).collect()
}

/// Splits by delimiter preserving empty tokens (as `NStr::Split` with default flags: empty input
/// produces 0 tokens).
fn split_keep_empty(s: &[u8], delim: u8) -> Vec<&[u8]> {
    if s.is_empty() {
        return Vec::new();
    }
    s.split(|&b| b == delim).collect()
}

impl ClauseArena {
    /// `CAutoDefFeatureClause_Base::AddSubclause` (and `CAutoDefExonListClause::AddSubclause`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:100-108,1626-1643
    pub(crate) fn add_subclause(&mut self, parent: ClauseId, sub: ClauseId) {
        let sub_alt = self.get(sub).is_alt_spliced;
        let parent_is_exon_list = matches!(self.get(parent).kind, ClauseKind::ExonList { .. });
        self.get_mut(parent).subclauses.push(Some(sub));
        if sub_alt {
            self.get_mut(parent).is_alt_spliced = true;
        }
        if parent_is_exon_list {
            let sub_loc = self.get(sub).location.clone();
            let sub_gene = self.get(sub).gene_name.clone();
            let sub_allele = self.get(sub).allele_name.clone();
            let sub_pseudo = self.get(sub).gene_is_pseudo;
            let n = self.get(parent).subclauses.len();
            let p = self.get_mut(parent);
            if n == 1 {
                if let Some(sl) = sub_loc {
                    let cur = p.location.clone().unwrap_or_default();
                    p.location = Some(merge_sorted_locs(&cur, &sl, true));
                }
            } else if let (Some(cur), Some(sl)) = (p.location.as_ref(), sub_loc.as_ref()) {
                p.location = Some(seq_loc_intersect(cur, sl));
            }
            if is_blank(&p.gene_name) {
                p.gene_name = sub_gene;
            }
            if is_blank(&p.allele_name) {
                p.allele_name = sub_allele;
            }
            p.gene_is_pseudo |= sub_pseudo;
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:111-121
    pub(crate) fn transfer_subclauses(&mut self, from: ClauseId) -> Vec<ClauseId> {
        let taken = std::mem::take(&mut self.get_mut(from).subclauses);
        taken.into_iter().flatten().collect()
    }

    /// `CAutoDefFeatureClause_Base::RemoveDeletedSubclauses`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:679-690
    pub(crate) fn remove_deleted_subclauses(&mut self, id: ClauseId) {
        let mut kept = Vec::new();
        let subs = std::mem::take(&mut self.get_mut(id).subclauses);
        for sub_id in subs.into_iter().flatten() {
            if !self.get(sub_id).delete_me {
                self.remove_deleted_subclauses(sub_id);
                kept.push(Some(sub_id));
            }
        }
        self.get_mut(id).subclauses = kept;
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:779-789
    pub(crate) fn remove_null_clauses(&mut self, id: ClauseId) {
        self.get_mut(id).subclauses.retain(Option::is_some);
    }

    /// `CAutoDefFeatureClause_Base::GetMainFeatureSubtype`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:74-81,1586-1589
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:98-104
    pub(crate) fn main_feature_subtype(&self, id: ClauseId, feats: &[AutoDefFeature]) -> u8 {
        let c = self.get(id);
        match c.kind {
            ClauseKind::Root | ClauseKind::UnknownGeneList => {
                if c.subclauses.len() == 1 {
                    if let Some(sub) = c.subclauses[0] {
                        return self.main_feature_subtype(sub, feats);
                    }
                }
                feat_subtype::BAD
            }
            ClauseKind::ExonList { .. } => feat_subtype::EXON,
            ClauseKind::ParsedTRNA => feat_subtype::TRNA,
            ClauseKind::FakePromoter | ClauseKind::PromoterAnd5UTR => feat_subtype::PROMOTER,
            _ => {
                if let Some(fi) = c.feat_idx {
                    let f = &feats[fi];
                    if super::clause::is_ltr_feat(f) {
                        return feat_subtype::LTR;
                    }
                    f.subtype
                } else {
                    feat_subtype::BAD
                }
            }
        }
    }

    /// `CAutoDefFeatureClause_Base::IsGeneMentioned`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:207-222
    pub(crate) fn is_gene_mentioned(
        &self,
        id: ClauseId,
        gene_id: ClauseId,
        feats: &[AutoDefFeature],
    ) -> bool {
        if self.main_feature_subtype(gene_id, feats) != feat_subtype::GENE {
            return false;
        }
        let g = self.get(gene_id);
        let c = self.get(id);
        if g.gene_name == c.gene_name && g.allele_name == c.allele_name {
            return true;
        }
        for &opt in &c.subclauses {
            if let Some(sub) = opt {
                if self.is_gene_mentioned(sub, gene_id, feats) {
                    return true;
                }
            }
        }
        false
    }

    /// `CAutoDefFeatureClause_Base::IsUnattachedGene`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:225-237
    pub(crate) fn is_unattached_gene(&self, id: ClauseId, feats: &[AutoDefFeature]) -> bool {
        if self.main_feature_subtype(id, feats) != feat_subtype::GENE {
            return false;
        }
        for &opt in &self.get(id).subclauses {
            if let Some(sub) = opt {
                if !self.get(sub).delete_me {
                    return false;
                }
            }
        }
        true
    }

    /// `CAutoDefFeatureClause_Base::GroupAltSplicedExons`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1176-1220
    pub(crate) fn group_alt_spliced_exons(&mut self, root: ClauseId, feats: &[AutoDefFeature]) {
        let len = self.get(root).subclauses.len();
        if len == 0 {
            return;
        }
        for k in 0..len - 1 {
            let Some(ck) = self.get(root).subclauses[k] else {
                continue;
            };
            if self.get(ck).delete_me
                || self.main_feature_subtype(ck, feats) != feat_subtype::EXON
                || !self.get(ck).is_alt_spliced
            {
                continue;
            }
            let Some(loc_k) = self.get(ck).location.clone() else {
                continue;
            };
            let mut found_j = None;
            for j in (k + 1)..len {
                let Some(cj) = self.get(root).subclauses[j] else {
                    continue;
                };
                if !self.get(cj).delete_me
                    && self.main_feature_subtype(cj, feats) == feat_subtype::EXON
                    && self.get(cj).is_alt_spliced
                    && self.compare_clause_loc(cj, &loc_k) != LocCompare::NoOverlap
                {
                    found_j = Some((j, cj));
                    break;
                }
            }
            let Some((mut j, cj)) = found_j else {
                continue;
            };
            let new_id = self.push(Clause::new_exon_list());
            self.add_subclause(new_id, ck);
            self.add_subclause(new_id, cj);
            self.get_mut(root).subclauses[j] = None;
            j += 1;
            while j < len {
                if let Some(cm) = self.get(root).subclauses[j] {
                    if !self.get(cm).delete_me
                        && self.main_feature_subtype(cm, feats) == feat_subtype::EXON
                        && self.get(cm).is_alt_spliced
                        && self.compare_clause_loc(cm, &loc_k) == LocCompare::Overlap
                    {
                        self.add_subclause(new_id, cm);
                        self.get_mut(root).subclauses[j] = None;
                    }
                }
                j += 1;
            }
            self.get_mut(root).subclauses[k] = Some(new_id);
        }
    }

    /// `CAutoDefFeatureClause_Base::GroupmRNAs`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:268-294
    pub(crate) fn group_mrnas(
        &mut self,
        root: ClauseId,
        ctx: &AutoDefContext<'_>,
        opts: &AutoDefOptions,
    ) -> Result<(), AutoDefError> {
        let len = self.get(root).subclauses.len();
        for k in 0..len {
            let Some(ck) = self.get(root).subclauses[k] else {
                continue;
            };
            if self.get(ck).delete_me
                || self.main_feature_subtype(ck, ctx.feats) != feat_subtype::MRNA
            {
                continue;
            }
            self.label_clause(ck, ctx, opts, opts.suppress_alleles)?;
            let mut used = false;
            for j in 0..len {
                if used {
                    break;
                }
                let Some(cj) = self.get(root).subclauses[j] else {
                    continue;
                };
                if self.get(cj).delete_me
                    || j == k
                    || self.main_feature_subtype(cj, ctx.feats) != feat_subtype::CDREGION
                {
                    continue;
                }
                self.label_clause(cj, ctx, opts, opts.suppress_alleles)?;
                used |= self.add_mrna(cj, ck, ctx.feats);
            }
            if used {
                self.get_mut(ck).delete_me = true;
            }
        }
        Ok(())
    }

    /// `CAutoDefFeatureClause_Base::GroupGenes`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:297-316
    pub(crate) fn group_genes(
        &mut self,
        root: ClauseId,
        ctx: &AutoDefContext<'_>,
        opts: &AutoDefOptions,
    ) -> Result<(), AutoDefError> {
        let len = self.get(root).subclauses.len();
        if len < 2 {
            return Ok(());
        }
        for k in 0..len {
            let Some(ck) = self.get(root).subclauses[k] else {
                continue;
            };
            if self.main_feature_subtype(ck, ctx.feats) != feat_subtype::GENE {
                continue;
            }
            for j in 0..len {
                if j == k {
                    continue;
                }
                let Some(cj) = self.get(root).subclauses[j] else {
                    continue;
                };
                if self.main_feature_subtype(cj, ctx.feats) == feat_subtype::GENE {
                    continue;
                }
                self.add_gene(cj, ck, ctx, opts, opts.suppress_alleles)?;
            }
        }
        Ok(())
    }

    /// `CAutoDefFeatureClause_Base::GroupSegmentedCDSs`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1369-1417
    pub(crate) fn group_segmented_cdss(
        &mut self,
        node: ClauseId,
        ctx: &AutoDefContext<'_>,
        opts: &AutoDefOptions,
    ) -> Result<(), AutoDefError> {
        let len = self.get(node).subclauses.len();
        if len > 1 {
            for k in 0..len - 1 {
                let Some(ck) = self.get(node).subclauses[k] else {
                    continue;
                };
                if self.get(ck).delete_me
                    || self.main_feature_subtype(ck, ctx.feats) != feat_subtype::CDREGION
                {
                    continue;
                }
                self.label_clause(ck, ctx, opts, opts.suppress_alleles)?;
                for j in (k + 1)..len {
                    let Some(cj) = self.get(node).subclauses[j] else {
                        continue;
                    };
                    if self.get(cj).delete_me
                        || self.main_feature_subtype(cj, ctx.feats) != feat_subtype::CDREGION
                    {
                        continue;
                    }
                    self.label_clause(cj, ctx, opts, opts.suppress_alleles)?;
                    let matches = {
                        let a = self.get(ck);
                        let b = self.get(cj);
                        a.product_name == b.product_name
                            && !is_blank(&a.gene_name)
                            && a.gene_name == b.gene_name
                            && a.allele_name == b.allele_name
                    };
                    if matches {
                        let moved = self.transfer_subclauses(cj);
                        for m in moved {
                            self.add_subclause(ck, m);
                        }
                        if let Some(loc_j) = self.get(cj).location.clone() {
                            self.add_to_location(ck, &loc_j, true);
                        }
                        self.get_mut(cj).delete_me = true;
                    }
                }
            }
        }
        let subs: Vec<ClauseId> = self
            .get(node)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        for sub in subs {
            if !self.get(sub).delete_me {
                self.group_segmented_cdss(sub, ctx, opts)?;
            }
        }
        Ok(())
    }

    /// `CAutoDefFeatureClause_Base::GroupClauses`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1061-1080
    pub(crate) fn group_clauses(
        &mut self,
        node: ClauseId,
        ctx: &AutoDefContext<'_>,
        gene_cluster_opp_strand: bool,
    ) {
        let len = self.get(node).subclauses.len();
        for k in 0..len {
            let Some(ck) = self.get(node).subclauses[k] else {
                continue;
            };
            let best_parent = self.find_best_parent_clause(node, ck, ctx, gene_cluster_opp_strand);
            if let Some(bp) = best_parent {
                if bp != node {
                    self.add_subclause(bp, ck);
                    self.get_mut(node).subclauses[k] = None;
                }
            }
        }
        let subs: Vec<ClauseId> = self
            .get(node)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        for sub in subs {
            self.group_clauses(sub, ctx, gene_cluster_opp_strand);
        }
    }

    /// `CAutoDefFeatureClause_Base::FindBestParentClause` and `CAutoDefFeatureClause::FindBestParentClause`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1020-1058
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1432-1455
    pub(crate) fn find_best_parent_clause(
        &self,
        this_id: ClauseId,
        sub_id: ClauseId,
        ctx: &AutoDefContext<'_>,
        gene_cluster_opp_strand: bool,
    ) -> Option<ClauseId> {
        if sub_id == this_id {
            return None;
        }
        let is_feature_clause = self.get(this_id).is_feature_clause();
        if is_feature_clause {
            let sg = &self.get(sub_id).gene_name;
            let tg = &self.get(this_id).gene_name;
            if !is_blank(sg) && !is_blank(tg) && sg != tg {
                return None;
            }
        }

        let mut best_parent: Option<ClauseId> = None;
        for &opt in &self.get(this_id).subclauses {
            let Some(child) = opt else {
                continue;
            };
            let cand = self.find_best_parent_clause(child, sub_id, ctx, gene_cluster_opp_strand);
            if let Some(cand_id) = cand {
                if self.get(cand_id).location.is_some() {
                    if let Some(bp_id) = best_parent {
                        let cand_loc = self.get(cand_id).location.as_ref().unwrap();
                        let loc_cmp = self.compare_clause_loc(bp_id, cand_loc);
                        if loc_cmp == LocCompare::Contained {
                            best_parent = Some(cand_id);
                        } else if loc_cmp == LocCompare::Same {
                            let best_st = self.main_feature_subtype(bp_id, ctx.feats);
                            let new_st = self.main_feature_subtype(cand_id, ctx.feats);
                            if best_st == feat_subtype::GENE
                                || (best_st == feat_subtype::MRNA
                                    && new_st == feat_subtype::CDREGION)
                            {
                                best_parent = Some(cand_id);
                            }
                        }
                    } else {
                        best_parent = Some(cand_id);
                    }
                }
            }
        }

        if is_feature_clause
            && self.ok_to_group_under_by_location(sub_id, this_id, ctx, gene_cluster_opp_strand)
            && self.ok_to_group_under_by_type(sub_id, this_id, ctx.feats)
        {
            let replace = match best_parent {
                None => true,
                Some(bp_id) => self.get(this_id).location.as_ref().is_some_and(|loc| {
                    self.compare_clause_loc(bp_id, loc) == LocCompare::Contained
                }),
            };
            if replace {
                best_parent = Some(this_id);
            }
        }

        best_parent
    }

    /// `CAutoDefFeatureClause_Base::ExpandExonLists`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1223-1262
    pub(crate) fn expand_exon_lists(&mut self, node: ClauseId) {
        let mut k = 0usize;
        while k < self.get(node).subclauses.len() {
            let Some(ck) = self.get(node).subclauses[k] else {
                k += 1;
                continue;
            };
            if matches!(self.get(ck).kind, ClauseKind::ExonList { .. }) {
                let remaining: Vec<Option<ClauseId>> =
                    self.get_mut(node).subclauses.split_off(k + 1);
                let subclauses = self.transfer_subclauses(ck);
                let n_sub = subclauses.len();
                self.get_mut(node).subclauses.truncate(k);
                for s in subclauses {
                    self.get_mut(node).subclauses.push(Some(s));
                }
                for r in remaining {
                    self.get_mut(node).subclauses.push(r);
                }
                k += n_sub;
            } else {
                self.expand_exon_lists(ck);
                k += 1;
            }
        }
    }

    /// `CAutoDefFeatureClause_Base::FindGeneProductName`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1083-1114
    pub(crate) fn find_gene_product_name(
        &self,
        node: ClauseId,
        target: ClauseId,
        feats: &[AutoDefFeature],
    ) -> Vec<u8> {
        let look_name = &self.get(target).gene_name;
        let look_allele = &self.get(target).allele_name;
        if is_blank(look_name) {
            return Vec::new();
        }
        let mut product = Vec::new();
        for &opt in &self.get(node).subclauses {
            if !is_blank(&product) {
                break;
            }
            let Some(sub) = opt else {
                continue;
            };
            if sub == target {
                continue;
            }
            let st = self.main_feature_subtype(sub, feats);
            if st == feat_subtype::EXON || st == feat_subtype::INTRON {
                continue;
            }
            let sc = self.get(sub);
            if sc.gene_name == *look_name && sc.allele_name == *look_allele {
                product = sc.product_name.clone();
            }
            if is_blank(&product) {
                product = self.find_gene_product_name(sub, target, feats);
            }
        }
        product
    }

    /// `CAutoDefFeatureClause_Base::AssignGeneProductNames`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1117-1131
    pub(crate) fn assign_gene_product_names(
        &mut self,
        root: ClauseId,
        ctx: &AutoDefContext<'_>,
        opts: &AutoDefOptions,
    ) -> Result<(), AutoDefError> {
        let subs: Vec<ClauseId> = self
            .get(root)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        for sub in subs {
            if is_blank(&self.get(sub).product_name) {
                let prod = self.find_gene_product_name(root, sub, ctx.feats);
                if !is_blank(&prod) {
                    let s = self.get_mut(sub);
                    s.product_name = prod;
                    s.product_name_chosen = true;
                    s.description_chosen = false;
                    self.label_clause(sub, ctx, opts, opts.suppress_alleles)?;
                }
            }
        }
        Ok(())
    }

    /// `CAutoDefFeatureClause_Base::ReverseCDSClauseLists` & `CAutoDefFeatureClause::ReverseCDSClauseLists`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1265-1270
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1457-1468
    pub(crate) fn reverse_cds_clause_lists(&mut self, node: ClauseId, feats: &[AutoDefFeature]) {
        if self.get(node).is_feature_clause() {
            let is_minus = self
                .get(node)
                .location
                .as_ref()
                .is_some_and(|l| l.strand() == super::loc::STRAND_MINUS);
            if is_minus && self.main_feature_subtype(node, feats) == feat_subtype::CDREGION {
                self.get_mut(node).subclauses.reverse();
            }
        }
        let subs: Vec<ClauseId> = self
            .get(node)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        for sub in subs {
            self.reverse_cds_clause_lists(sub, feats);
        }
    }

    /// `CAutoDefFeatureClause_Base::CountUnknownGenes`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1141-1160
    pub(crate) fn count_unknown_genes(&mut self, node: ClauseId) {
        let unknown_id = self.push(Clause::new_unknown_gene_list());
        let mut any_found = false;
        let len = self.get(node).subclauses.len();
        for k in 0..len {
            let Some(ck) = self.get(node).subclauses[k] else {
                continue;
            };
            if self.get(ck).typeword == b"gene" && self.get(ck).description == b"unknown" {
                any_found = true;
                self.add_subclause(unknown_id, ck);
                self.get_mut(node).subclauses[k] = None;
            } else {
                self.count_unknown_genes(ck);
            }
        }
        if any_found {
            self.add_subclause(node, unknown_id);
        }
    }

    /// `CAutoDefFeatureClause_Base::RemoveGenesMentionedElsewhere`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:319-339
    pub(crate) fn remove_genes_mentioned_elsewhere(
        &mut self,
        node: ClauseId,
        feats: &[AutoDefFeature],
    ) {
        let len = self.get(node).subclauses.len();
        for k in 0..len {
            let Some(ck) = self.get(node).subclauses[k] else {
                continue;
            };
            if self.main_feature_subtype(ck, feats) == feat_subtype::GENE {
                if self.is_unattached_gene(ck, feats) {
                    for j in 0..len {
                        if self.get(ck).delete_me {
                            break;
                        }
                        if j == k {
                            continue;
                        }
                        let Some(cj) = self.get(node).subclauses[j] else {
                            continue;
                        };
                        if !self.get(cj).delete_me && self.is_gene_mentioned(cj, ck, feats) {
                            self.get_mut(ck).delete_me = true;
                        }
                    }
                }
            } else {
                self.remove_genes_mentioned_elsewhere(ck, feats);
            }
        }
    }

    /// `CAutoDefFeatureClause_Base::SuppressMobileElementAndInsertionSequenceSubfeatures`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1163-1172
    pub(crate) fn suppress_mobile_element_subfeatures(
        &mut self,
        node: ClauseId,
        feats: &[AutoDefFeature],
    ) {
        let subs: Vec<ClauseId> = self
            .get(node)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        for sub in subs {
            if self.is_mobile_element(sub, feats) || self.is_insertion_sequence(sub, feats) {
                self.get_mut(sub).suppress_subfeatures = true;
            } else {
                self.suppress_mobile_element_subfeatures(sub, feats);
            }
        }
    }

    /// `CAutoDefFeatureClause_Base::FindAltSplices`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:862-1017
    pub(crate) fn find_alt_splices(
        &mut self,
        node: ClauseId,
        ctx: &AutoDefContext<'_>,
        opts: &AutoDefOptions,
    ) -> Result<(), AutoDefError> {
        let len = self.get(node).subclauses.len();
        let mut last_cds: Option<ClauseId> = None;
        for k in 0..len {
            let Some(ck) = self.get(node).subclauses[k] else {
                continue;
            };
            if self.get(ck).delete_me {
                continue;
            }
            self.find_alt_splices(ck, ctx, opts)?;
            if self.main_feature_subtype(ck, ctx.feats) == feat_subtype::CDREGION {
                if let Some(prev) = last_cds {
                    if let Some(splice_name) = self.meet_alt_splice_rules(prev, ck, ctx.feats) {
                        let p = self.get_mut(prev);
                        p.is_alt_spliced = true;
                        p.product_name_chosen = true;
                        p.product_name = splice_name;
                        p.description_chosen = false;

                        let moved = self.transfer_subclauses(ck);
                        for m in moved {
                            self.add_subclause(prev, m);
                        }
                        self.get_mut(ck).delete_me = true;
                        self.label_clause(prev, ctx, opts, opts.suppress_alleles)?;
                        continue;
                    }
                }
                last_cds = Some(ck);
            }
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:862-979
    fn meet_alt_splice_rules(
        &self,
        c1: ClauseId,
        c2: ClauseId,
        feats: &[AutoDefFeature],
    ) -> Option<Vec<u8>> {
        if self.main_feature_subtype(c1, feats) != feat_subtype::CDREGION
            || self.main_feature_subtype(c2, feats) != feat_subtype::CDREGION
        {
            return None;
        }
        let loc1 = self.get(c1).location.as_ref()?;
        let loc2 = self.get(c2).location.as_ref()?;
        if !share_interval(loc1, loc2) {
            return None;
        }
        let a = self.get(c1);
        let b = self.get(c2);
        if a.gene_name != b.gene_name || a.allele_name != b.allele_name {
            return None;
        }
        let p1 = a.product_name.as_slice();
        let p2 = b.product_name.as_slice();
        if is_blank(p1) || is_blank(p2) {
            return None;
        }
        if p1 == p2 {
            return Some(p1.to_vec());
        }

        let len1 = p1.len();
        let len2 = p2.len();
        let mut match_left_len = 1usize;
        let mut match_left_token = 0usize;
        while match_left_len < len1
            && match_left_len < len2
            && p1[..match_left_len] == p2[..match_left_len]
        {
            let ch = p1[match_left_len];
            if ch == b','
                || ch == b'-'
                || (is_c_space(ch) && match_left_token != match_left_len - 1)
            {
                match_left_token = match_left_len;
            }
            match_left_len += 1;
        }
        if match_left_len <= len1
            && match_left_len <= len2
            && p1[..match_left_len] != p2[..match_left_len]
            && match_left_len > 0
        {
            match_left_len -= 1;
        }
        if !(match_left_len == len1 && a.is_alt_spliced) {
            match_left_len = match_left_token;
        }

        let mut match_right_len = 0usize;
        let mut match_right_token = 0usize;
        while match_right_len < len1
            && match_right_len < len2
            && p1[len1 - match_right_len - 1..] == p2[len2 - match_right_len - 1..]
        {
            let ch = p1[len1 - match_right_len - 1];
            if ch == b',' || ch == b'-' || is_c_space(ch) {
                match_right_token = match_right_len;
            }
            match_right_len += 1;
        }
        if !(match_right_len == len1 && a.is_alt_spliced) {
            match_right_len = match_right_token;
        }

        if match_left_len == 0 && match_right_len == 0 {
            return None;
        }
        let mut splice_name = Vec::new();
        if match_left_len > 0 {
            splice_name.extend_from_slice(&p1[..match_left_len]);
        }
        if match_right_len > 0 {
            if match_left_len > 0 {
                splice_name.push(b' ');
            }
            splice_name.extend_from_slice(&p1[len1 - match_right_len..]);
        }
        for &word in UNWANTED_SPLICE_WORDS {
            while let Some(pos) = find_bytes_from(&splice_name, word, 0) {
                let mut temp = Vec::with_capacity(splice_name.len());
                if pos > 0 {
                    temp.extend_from_slice(&splice_name[..pos]);
                }
                if pos + word.len() <= splice_name.len() {
                    temp.extend_from_slice(&splice_name[pos + word.len()..]);
                }
                splice_name = temp;
            }
        }
        Some(truncate_spaces_both(&splice_name).to_vec())
    }

    /// `CAutoDefFeatureClause_Base::ConsolidateRepeatedClauses`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:709-830
    pub(crate) fn consolidate_repeated_clauses(
        &mut self,
        node: ClauseId,
        ctx: &AutoDefContext<'_>,
        opts: &AutoDefOptions,
    ) -> Result<(), AutoDefError> {
        let len = self.get(node).subclauses.len();
        if len < 2 {
            return Ok(());
        }
        for k in 0..len {
            let Some(ck) = self.get(node).subclauses[k] else {
                continue;
            };
            if self.get(ck).delete_me {
                continue;
            }
            self.consolidate_repeated_clauses(ck, ctx, opts)?;
            for n in (k + 1)..len {
                let Some(cn) = self.get(node).subclauses[n] else {
                    continue;
                };
                if self.get(cn).delete_me {
                    continue;
                }
                if self.ok_to_consolidate(ck, cn, ctx.feats) {
                    let st_k = self.main_feature_subtype(ck, ctx.feats);
                    let st_n = self.main_feature_subtype(cn, ctx.feats);
                    if st_k == feat_subtype::GENE {
                        self.consolidate(cn, ck, ctx, opts)?;
                    } else if st_n == feat_subtype::GENE {
                        self.consolidate(ck, cn, ctx, opts)?;
                    } else {
                        self.add_subclause(ck, cn);
                        self.get_mut(ck).suppress_subfeatures = true;
                        self.get_mut(ck).make_plural = true;
                        self.get_mut(node).subclauses[n] = None;
                    }
                } else {
                    break;
                }
            }
        }
        self.remove_null_clauses(node);
        self.label_clause(node, ctx, opts, opts.suppress_alleles)?;
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:709-735
    fn ok_to_consolidate(&self, c1: ClauseId, c2: ClauseId, feats: &[AutoDefFeature]) -> bool {
        let a = self.get(c1);
        let b = self.get(c2);
        if a.delete_me
            || b.delete_me
            || self.is_partial(c1) != self.is_partial(c2)
            || a.description != b.description
            || a.is_alt_spliced != b.is_alt_spliced
            || a.typeword != b.typeword
        {
            return false;
        }
        let st1 = self.main_feature_subtype(c1, feats);
        let st2 = self.main_feature_subtype(c2, feats);
        if (st1 == feat_subtype::CDREGION
            && st2 != feat_subtype::CDREGION
            && st2 != feat_subtype::GENE)
            || (st1 != feat_subtype::CDREGION
                && st1 != feat_subtype::GENE
                && st2 == feat_subtype::CDREGION)
        {
            return false;
        }
        true
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:751-776
    fn consolidate(
        &mut self,
        target: ClauseId,
        other: ClauseId,
        ctx: &AutoDefContext<'_>,
        opts: &AutoDefOptions,
    ) -> Result<(), AutoDefError> {
        let moved = self.transfer_subclauses(other);
        for m in moved {
            self.add_subclause(target, m);
        }
        if let Some(loc_o) = self.get(other).location.clone() {
            self.add_to_location(target, &loc_o, true);
        }
        if self.get(target).interval == self.get(other).interval {
            self.get_mut(target).make_plural = true;
        }
        self.label_clause(target, ctx, opts, opts.suppress_alleles)?;
        self.get_mut(other).delete_me = true;
        Ok(())
    }

    /// `CAutoDefFeatureClause_Base::GroupConsecutiveExons`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1273-1364
    pub(crate) fn group_consecutive_exons(
        &mut self,
        node: ClauseId,
        ctx: &AutoDefContext<'_>,
        opts: &AutoDefOptions,
    ) -> Result<(), AutoDefError> {
        let len = self.get(node).subclauses.len();
        if len > 1 {
            let mut last_new_clause: Option<(ClauseId, usize)> = None;
            for k in 0..len - 1 {
                let Some(ck) = self.get(node).subclauses[k] else {
                    continue;
                };
                if self.get(ck).delete_me
                    || self.main_feature_subtype(ck, ctx.feats) != feat_subtype::EXON
                {
                    continue;
                }
                self.label_clause(ck, ctx, opts, false)?;
                let Some(mut seq_num) = parse_ncbi_uint(&self.get(ck).description) else {
                    continue;
                };
                let mut new_clause: Option<ClauseId> = None;
                let mut j = k + 1;
                while j < len {
                    if let Some(cj) = self.get(node).subclauses[j] {
                        if !self.get(cj).delete_me {
                            if self.main_feature_subtype(cj, ctx.feats) == feat_subtype::EXON {
                                self.label_clause(cj, ctx, opts, false)?;
                                let next_num = parse_ncbi_uint(&self.get(cj).description);
                                if next_num == Some(seq_num.wrapping_add(1)) {
                                    let nc = match new_clause {
                                        Some(id) => id,
                                        None => {
                                            let id = self.push(Clause::new_exon_list());
                                            self.add_subclause(id, ck);
                                            new_clause = Some(id);
                                            last_new_clause = Some((id, k));
                                            id
                                        }
                                    };
                                    self.add_subclause(nc, cj);
                                    self.get_mut(node).subclauses[j] = None;
                                    seq_num = seq_num.wrapping_add(1);
                                } else {
                                    if let Some(nc) = new_clause {
                                        if self.get(cj).is_alt_spliced
                                            == self.get(ck).is_alt_spliced
                                        {
                                            if let ClauseKind::ExonList { suppress_final_and } =
                                                &mut self.get_mut(nc).kind
                                            {
                                                *suppress_final_and = true;
                                            }
                                        }
                                    }
                                    break;
                                }
                            } else {
                                break;
                            }
                        } else {
                            j += 1;
                        }
                    } else {
                        j += 1;
                    }
                }
                if let Some(nc) = new_clause {
                    self.get_mut(node).subclauses[k] = Some(nc);
                    self.label_clause(nc, ctx, opts, false)?;
                }
            }
            if let Some((last_id, last_pos)) = last_new_clause {
                let mut is_last = true;
                for j in (last_pos + 1)..len {
                    if let Some(cj) = self.get(node).subclauses[j] {
                        if !self.get(cj).delete_me
                            && self.main_feature_subtype(cj, ctx.feats) == feat_subtype::EXON
                        {
                            is_last = false;
                            break;
                        }
                    }
                }
                if is_last {
                    if let ClauseKind::ExonList { suppress_final_and } =
                        &mut self.get_mut(last_id).kind
                    {
                        *suppress_final_and = false;
                    }
                }
            }
        }
        let subs: Vec<ClauseId> = self
            .get(node)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        for sub in subs {
            if !self.get(sub).delete_me
                && self.main_feature_subtype(sub, ctx.feats) != feat_subtype::EXON
            {
                self.group_consecutive_exons(sub, ctx, opts)?;
            }
        }
        Ok(())
    }

    /// `CAutoDefFeatureClause_Base::RemoveFeaturesByType`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1420-1429
    pub(crate) fn remove_features_by_type(
        &mut self,
        node: ClauseId,
        feature_type: u8,
        except_promoters: bool,
        feats: &[AutoDefFeature],
    ) {
        let subs: Vec<ClauseId> = self
            .get(node)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        for sub in subs {
            if self.main_feature_subtype(sub, feats) == feature_type
                && (!except_promoters || !self.is_promoter(sub, feats))
            {
                self.get_mut(sub).delete_me = true;
            } else if !self.get(sub).delete_me {
                self.remove_features_by_type(sub, feature_type, except_promoters, feats);
            }
        }
    }

    /// `CAutoDefFeatureClause_Base::RemoveFeaturesUnderType` & `RemoveFeaturesInLocation`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1432-1451
    pub(crate) fn remove_features_under_type(
        &mut self,
        node: ClauseId,
        feature_type: u8,
        feats: &[AutoDefFeature],
    ) {
        let subs: Vec<ClauseId> = self
            .get(node)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        for sub in subs {
            if self.main_feature_subtype(sub, feats) == feature_type {
                if let Some(loc) = self.get(sub).location.clone() {
                    self.remove_features_in_location(node, &loc);
                }
            }
        }
    }

    fn remove_features_in_location(&mut self, node: ClauseId, loc: &AutoDefLoc) {
        let subs: Vec<ClauseId> = self
            .get(node)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        for sub in subs {
            if self.compare_clause_loc(sub, loc) == LocCompare::Contains {
                self.get_mut(sub).delete_me = true;
            } else {
                self.remove_features_in_location(sub, loc);
            }
        }
    }

    /// `CAutoDefFeatureClause_Base::IsFeatureTypeLonely`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1454-1471
    pub(crate) fn is_feature_type_lonely(
        &self,
        node: ClauseId,
        feature_type: u8,
        feats: &[AutoDefFeature],
    ) -> bool {
        let mut is_lonely = true;
        for &opt in &self.get(node).subclauses {
            if !is_lonely {
                break;
            }
            let Some(sub) = opt else {
                continue;
            };
            let st = self.main_feature_subtype(sub, feats);
            if st == feature_type {
                // lonely so far
            } else if st == feat_subtype::GENE || st == feat_subtype::MRNA {
                is_lonely = self.is_feature_type_lonely(sub, feature_type, feats);
            } else {
                is_lonely = false;
            }
        }
        is_lonely
    }

    /// `CAutoDefFeatureClause_Base::RemoveFeaturesInmRNAsByType`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1474-1482
    pub(crate) fn remove_features_in_mrnas_by_type(
        &mut self,
        node: ClauseId,
        feature_type: u8,
        except_promoters: bool,
        feats: &[AutoDefFeature],
    ) {
        let subs: Vec<ClauseId> = self
            .get(node)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        for sub in subs {
            if self.get(sub).has_mrna || self.main_feature_subtype(sub, feats) == feat_subtype::MRNA
            {
                self.remove_features_by_type(sub, feature_type, except_promoters, feats);
            }
        }
    }

    /// `CAutoDefFeatureClause_Base::RemoveUnwantedExons`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1485-1496
    pub(crate) fn remove_unwanted_exons(&mut self, node: ClauseId, feats: &[AutoDefFeature]) {
        let subs: Vec<ClauseId> = self
            .get(node)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        for sub in subs {
            if self.should_remove_exons(sub, feats) {
                self.remove_features_by_type(sub, feat_subtype::EXON, false, feats);
            } else if self.main_feature_subtype(sub, feats) == feat_subtype::EXON {
                self.get_mut(sub).delete_me = true;
            } else {
                self.remove_unwanted_exons(sub, feats);
            }
        }
    }

    /// `CAutoDefFeatureClause_Base::IsBioseqPrecursorRNA` & `RemoveBioseqPrecursorRNAs`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1499-1518
    pub(crate) fn is_bioseq_precursor_rna(&self, node: ClauseId, feats: &[AutoDefFeature]) -> bool {
        let c = self.get(node);
        if c.is_feature_clause() {
            return c.biomol == crate::report::defline::flags::mol_info::BIOMOL_PRE_RNA
                && self.main_feature_subtype(node, feats) == feat_subtype::PRE_RNA;
        }
        if c.subclauses.len() == 1 {
            if let Some(sub) = c.subclauses[0] {
                return self.is_bioseq_precursor_rna(sub, feats);
            }
        }
        false
    }

    pub(crate) fn remove_bioseq_precursor_rnas(
        &mut self,
        node: ClauseId,
        feats: &[AutoDefFeature],
    ) {
        let subs: Vec<ClauseId> = self
            .get(node)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        for sub in subs {
            if self.is_bioseq_precursor_rna(sub, feats) {
                self.get_mut(sub).delete_me = true;
            }
        }
    }

    /// `CAutoDefFeatureClause_Base::RemoveuORFs`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1521-1532
    pub(crate) fn remove_uorfs(&mut self, node: ClauseId, feats: &[AutoDefFeature]) {
        let subs: Vec<ClauseId> = self
            .get(node)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        for sub in subs {
            if self.main_feature_subtype(sub, feats) == feat_subtype::CDREGION
                && is_uorf(&self.get(sub).product_name)
            {
                self.get_mut(sub).delete_me = true;
            } else {
                self.remove_uorfs(sub, feats);
            }
        }
    }

    /// `CAutoDefFeatureClause_Base::RemoveOptionalMobileElements`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1534-1544
    pub(crate) fn remove_optional_mobile_elements(&mut self, node: ClauseId) {
        let subs: Vec<ClauseId> = self
            .get(node)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        for sub in subs {
            let is_opt_mob = matches!(self.get(sub).kind, ClauseKind::MobileElement)
                && matches!(
                    self.get(sub).typeword.as_slice(),
                    b"SINE" | b"LINE" | b"MITE"
                );
            if is_opt_mob {
                self.get_mut(sub).delete_me = true;
            } else {
                self.remove_optional_mobile_elements(sub);
            }
        }
    }

    /// `CAutoDefFeatureClause_Base::ListClauses`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:342-676
    pub(crate) fn list_clauses(
        &mut self,
        node: ClauseId,
        allow_semicolons: bool,
        suppress_final_and: bool,
        feats: &[AutoDefFeature],
    ) -> Result<Vec<u8>, AutoDefError> {
        let subs: Vec<ClauseId> = self
            .get(node)
            .subclauses
            .iter()
            .flatten()
            .copied()
            .collect();
        if subs.is_empty() {
            return Ok(Vec::new());
        }
        let n = subs.len();
        let last_iv_change = self.last_interval_change_before_end(&subs);
        let mut full = Vec::new();

        for k in 0..n {
            let ck = subs[k];
            let is_last = k == n - 1;
            let is_second_to_last = !is_last && n > 1 && k == n - 2;
            let two_more = !is_last && n > 2 && k < n - 2;

            let mut before_iv = false;
            let mut before_tw = false;
            let mut before_detail = false;
            if k > 0 {
                let prev = self.get(subs[k - 1]);
                let cur = self.get(ck);
                if prev.interval != cur.interval || prev.is_alt_spliced != cur.is_alt_spliced {
                    before_iv = true;
                }
                if prev.typeword != cur.typeword {
                    before_tw = true;
                }
                if before_tw || before_iv || has_allele_change(prev, cur) {
                    before_detail = true;
                }
            }

            let mut after_iv = false;
            let mut after_tw = false;
            let mut after_detail = false;
            if !is_last {
                let cur = self.get(ck);
                let next = self.get(subs[k + 1]);
                if cur.interval != next.interval || cur.is_alt_spliced != next.is_alt_spliced {
                    after_iv = true;
                }
                if cur.typeword != next.typeword {
                    after_tw = true;
                }
                if after_tw || after_iv || has_allele_change(cur, next) {
                    after_detail = true;
                }
            }

            let mut print_typeword = false;
            let mut typeword_is_plural = false;
            if self.get(ck).show_typeword_first {
                if k == 0 || before_detail {
                    print_typeword = true;
                    if (!is_last && !after_detail)
                        || (contains_bytes(&self.get(ck).description, b" through ")
                            && self.get(ck).typeword == b"exon")
                    {
                        typeword_is_plural = true;
                    }
                }
            } else if is_last || after_detail {
                print_typeword = true;
                if k > 0 && !before_detail {
                    typeword_is_plural = true;
                }
            }

            let mut print_and = false;
            if k > 0 {
                if is_last
                    || k == last_iv_change
                    || (!before_detail && after_detail)
                    || (!before_iv && after_iv)
                {
                    print_and = true;
                }
                if suppress_final_and && is_last {
                    print_and = false;
                }
            }

            let mut print_comma = suppress_final_and && is_second_to_last;

            let print_semicolon = !is_last
                && after_iv
                && (self.get(ck).typeword != b"exon" || self.get(subs[k + 1]).typeword != b"exon");

            let cur_tw = self.get(ck).typeword.clone();
            let cur_iv = self.get(ck).interval.clone();
            let cur_has_allele = self.get(ck).display_allele_name();

            if (k > 0 && !is_last && !before_detail && !after_detail)
                || (k > 0 && !is_last && !before_iv && !after_iv && before_tw && after_tw)
                || (two_more
                    && !after_detail
                    && cur_tw == self.get(subs[k + 2]).typeword
                    && cur_iv == self.get(subs[k + 2]).interval)
                || (two_more
                    && after_tw
                    && self.get(subs[k + 1]).typeword == self.get(subs[k + 2]).typeword
                    && self.get(subs[k + 1]).interval == self.get(subs[k + 2]).interval
                    && !print_and)
                || (((after_iv || is_last) && !is_blank(&cur_iv))
                    || (after_iv && !is_last && !print_semicolon))
                || (two_more
                    && !after_iv
                    && cur_iv == self.get(subs[k + 2]).interval
                    && after_tw
                    && cur_tw == self.get(subs[k + 2]).typeword)
                || (k > 0
                    && two_more
                    && !after_iv
                    && !before_iv
                    && cur_iv == self.get(subs[k + 2]).interval
                    && after_tw)
                || (k > 0
                    && two_more
                    && after_tw
                    && self.get(subs[k + 1]).typeword != self.get(subs[k + 2]).typeword
                    && !after_iv
                    && self.get(subs[k + 1]).interval == self.get(subs[k + 2]).interval)
                || (two_more
                    && !after_iv
                    && cur_iv == self.get(subs[k + 2]).interval
                    && self.get(subs[k + 1]).display_allele_name()
                    && cur_has_allele)
                || (k > 0
                    && !is_last
                    && !after_iv
                    && !before_iv
                    && (self.get(subs[k + 1]).display_allele_name() || cur_has_allele))
            {
                print_comma = true;
            }

            if !is_blank(&cur_iv)
                && !cur_iv.starts_with(b"partial")
                && !cur_iv.starts_with(b"complete")
                && (self.is_mobile_element(ck, feats)
                    || (self.main_feature_subtype(ck, feats) == feat_subtype::BIOSRC
                        && cur_tw == b"endogenous virus"))
            {
                print_comma = false;
            }

            if k > 0 && !before_iv && (is_last || after_iv) {
                self.pluralize_interval(ck)?;
            }

            if matches!(self.get(ck).kind, ClauseKind::ExonList { .. }) {
                typeword_is_plural = true;
            } else if self.get(ck).make_plural {
                if (k > 0 && !before_detail) || (!is_last && !after_detail) {
                    let c = self.get_mut(ck);
                    if !is_blank(&c.description) && is_blank(&c.typeword) {
                        c.description.push(b's');
                    }
                } else {
                    typeword_is_plural = true;
                }
            }

            let clause_text = self
                .get(ck)
                .print_clause(print_typeword, typeword_is_plural);
            if !is_blank(&clause_text) {
                if !is_blank(&full) {
                    full.push(b' ');
                }
                if print_and {
                    full.extend_from_slice(b"and ");
                }
                full.extend_from_slice(&clause_text);
                if print_comma {
                    full.push(b',');
                }
            }

            if is_last || after_iv {
                let this_iv = self.get(ck).interval.as_slice();
                if !is_blank(this_iv) {
                    full.push(b' ');
                    full.extend_from_slice(this_iv);
                }
                if print_semicolon && (is_blank(this_iv) || !this_iv.ends_with(b";")) {
                    full.push(if allow_semicolons { b';' } else { b',' });
                }
            }
        }
        Ok(full)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:602-623
    fn last_interval_change_before_end(&self, subs: &[ClauseId]) -> usize {
        if subs.len() < 2 {
            return 0;
        }
        let last_iv = &self.get(*subs.last().unwrap()).interval;
        for k in (1..=subs.len() - 2).rev() {
            let ck = self.get(subs[k]);
            let next = self.get(subs[k + 1]);
            if ck.interval != *last_iv || ck.is_alt_spliced != next.is_alt_spliced {
                return k + 1;
            }
        }
        let c0 = self.get(subs[0]);
        let c1 = self.get(subs[1]);
        if c0.interval == *last_iv && c0.is_alt_spliced == c1.is_alt_spliced {
            subs.len()
        } else {
            1
        }
    }

    /// `CAutoDefFeatureClause_Base::PluralizeInterval`.
    ///
    /// Reproduces NCBI's exact assignment typo where the slice before `"gene"` is discarded and
    /// replaced with `"s"` plus the bytes starting at `pos + 5` (throwing `std::out_of_range`
    /// when `pos + 5 > len`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:656-667
    fn pluralize_interval(&mut self, id: ClauseId) -> Result<(), AutoDefError> {
        let iv = &mut self.get_mut(id).interval;
        if is_blank(iv) {
            return Ok(());
        }
        if let Some(pos) = find_bytes_from(iv, b"gene", 0) {
            if iv.len() == pos + 4 || iv[pos + 4] != b's' {
                if pos + 5 > iv.len() {
                    return Err(AutoDefError::OutOfRange {
                        pos: pos + 5,
                        size: iv.len(),
                    });
                }
                let mut replaced = Vec::with_capacity(1 + (iv.len() - (pos + 5)));
                replaced.push(b's');
                replaced.extend_from_slice(&iv[pos + 5..]);
                *iv = replaced;
            }
        }
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:342-353
fn has_allele_change(c1: &Clause, c2: &Clause) -> bool {
    c1.display_allele_name() || c2.display_allele_name()
}

/// Unsigned decimal integer parsing matching `NStr::StringToUInt` (digits fitting in `u32`).
fn parse_ncbi_uint(s: &[u8]) -> Option<u32> {
    if s.is_empty() {
        return None;
    }
    let digits = s.strip_prefix(b"+").unwrap_or(s);
    if digits.is_empty() || !digits.iter().all(u8::is_ascii_digit) {
        return None;
    }
    std::str::from_utf8(digits).ok()?.parse::<u32>().ok()
}
