//! ASN.1 `Seq-entry` / `Bioseq` extraction and `TseFeatureIndex` adapter for `CAutoDef`.
//!
//! Only populated when an entry contains at least one `AutodefOptions` `User-object` descriptor,
//! so non-AutoDef ASN.1 inputs incur zero extra memory or CPU cost.
//!
//! NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3974-3991
//! NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:424-635,922-1094
//! NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:104-776
//! NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1462-1569

use std::collections::HashMap;

use super::asn_defline::{
    as_choice, as_list, compare_sub_loc, extract_loc, for_each_packed_point, idx_u32,
    is_autodef_options_user, is_reverse_strand, local_feat_id, obj_id_str, reverse_strand,
    seq_loc_strand, CompactLoc, FeatObjId, IdRef, LocThrow, SegMapping, SeqIdInterner, Thrown,
    TseFeatureIndex,
};
use crate::report::defline::autodef::feature_label::{
    feat_subtype, gene_ref_label, imp_key_to_subtype, prot_ref_label, trna_aa_product,
};
use crate::report::defline::autodef::loc::{
    AutoDefInterval, AutoDefLoc, EmbeddingInt, EmbeddingLoc, LocFuzz,
};
use crate::report::defline::autodef::{
    AutoDefBioSource, AutoDefBioseqInput, AutoDefFeature, AutoDefGeneRef, AutoDefUserData,
    AutoDefUserField, AutoDefUserObject, UserFieldLabel,
};
use crate::report::defline::flags::seq_repr;
use crate::report::serial::asn_types::table::member;
use crate::report::serial::asn_types::Value;
use crate::seqid::label;
use crate::seqid::model::ParsedSeqId;

fn contains_bytes(haystack: &[u8], needle: &[u8]) -> bool {
    !needle.is_empty() && haystack.windows(needle.len()).any(|w| w == needle)
}

fn value_to_seq_id(val: &Value) -> Option<&ParsedSeqId> {
    match val {
        Value::SeqId(id) => Some(id.as_ref()),
        _ => None,
    }
}

/// `CBioseq_set::EClass` constants used by `CAutoDef`.
const CLASS_SEGSET: i32 = 2;
const CLASS_PARTS: i32 = 4;
const CLASS_GEN_PROD_SET: i32 = 17;

/// `CSubSource::eSubtype_endogenous_virus_name`.
const SUBSRC_ENDOGENOUS_VIRUS_NAME: i32 = 25;

/// Per-Bioseq metadata stored only for entries containing an `AutodefOptions` descriptor.
#[derive(Clone, Debug, Default)]
pub(super) struct AutoDefBioMeta {
    pub(super) parent_set: Option<usize>,
    pub(super) repr: i32,
    pub(super) bio_len: u64,
    pub(super) own_annot_genes_cdss: usize,
}

/// One interval of a raw `Seq-loc` prior to resolving `IdRef` -> Bioseq key.
#[derive(Clone, Debug)]
struct RawLocInterval {
    id: Option<IdRef>,
    from: u32,
    to: u32,
    is_whole: bool,
    strand: i32,
    fuzz_from: Option<LocFuzz>,
    fuzz_to: Option<LocFuzz>,
}

/// One raw embedding `CSeq_loc` prior to resolving `IdRef` -> Bioseq key (`ShareInterval`).
#[derive(Clone, Debug)]
enum RawEmbeddingLoc {
    Whole {
        id: Option<IdRef>,
    },
    Int(RawLocInterval),
    Pnt {
        id: Option<IdRef>,
        point: u32,
        strand: i32,
        fuzz: Option<LocFuzz>,
    },
    PackedInt(Vec<RawLocInterval>),
    PackedPnt {
        id: Option<IdRef>,
        points: Vec<u32>,
        strand: i32,
        fuzz: Option<LocFuzz>,
    },
}

/// Raw `Seq-loc` capturing `Int-fuzz` partialness and embedding locations for `CAutoDef`.
#[derive(Clone, Debug, Default)]
struct RawAutoDefLoc {
    intervals: Vec<RawLocInterval>,
    embeddings: Vec<RawEmbeddingLoc>,
    partial5: bool,
    partial3: bool,
    is_null: bool,
}

/// One `SeqFeatXref` retained for `sequence::GetGeneForFeature`.
#[derive(Clone, Debug)]
struct RawFeatXref {
    local_id: Option<FeatObjId>,
    is_gene_data: bool,
    has_other_data: bool,
    gene_ref: Option<AutoDefGeneRef>,
}

/// Compact representation of any `Seq-feat` in an AutoDef TSE.
#[derive(Clone, Debug)]
struct RawAutoDefFeat {
    order: usize,
    subtype: u8,
    is_rna: bool,
    partial: bool,
    pseudo_is_set: bool,
    is_trans_spliced: bool,
    cds_frame: i32,
    loc: CompactLoc,
    /// `CSeq_loc::GetStrand` of the feature's location (`sequence.cpp:1373`).
    loc_strand: Result<i32, LocThrow>,
    raw_loc: RawAutoDefLoc,
    product: Option<CompactLoc>,
    has_product: bool,
    product_sort_id: Option<Vec<u8>>,
    comment: Option<Vec<u8>>,
    quals: Vec<(Vec<u8>, Vec<u8>)>,
    gene: Option<AutoDefGeneRef>,
    rna_product_name: Vec<u8>,
    rna_ext_name: Option<Vec<u8>>,
    rna_gen_product: Option<Vec<u8>>,
    rna_gen_class: Option<Vec<u8>>,
    biosrc_endogenous_virus_names: Option<Vec<Vec<u8>>>,
    content_label: Vec<u8>,
    type_label: Vec<u8>,
    dbsnp_tags: Vec<Vec<u8>>,
    xrefs: Vec<RawFeatXref>,
    feat_id_local: Option<FeatObjId>,
    prot_names: Vec<Vec<u8>>,
    prot_label: Vec<u8>,
}

/// TSE-wide AutoDef feature & hierarchy index (allocated only when `has_autodef == true`).
#[derive(Default)]
pub(super) struct AutoDefTseData {
    set_classes: Vec<(Option<usize>, i32)>,
    set_annot_genes_cdss: Vec<usize>,
    bio_meta: Vec<AutoDefBioMeta>,
    feats: Vec<RawAutoDefFeat>,
    /// Index in `feats` for each `GeneFeature` in `TseFeatureIndex::genes` (1-to-1 order).
    gene_feat_indices: Vec<usize>,
    feats_by_bioseq: HashMap<usize, Vec<usize>>,
    prots_by_bioseq: HashMap<usize, Vec<usize>>,
    gene_by_feat_id: HashMap<FeatObjId, Vec<usize>>,
    next_order: usize,
}

impl AutoDefTseData {
    pub(super) fn record_set(&mut self, parent: Option<usize>, class: i32) -> usize {
        let idx = self.set_classes.len();
        self.set_classes.push((parent, class));
        self.set_annot_genes_cdss.push(0);
        idx
    }

    pub(super) fn record_bioseq(
        &mut self,
        bio_idx: usize,
        parent_set: Option<usize>,
        repr: i32,
        bio_len: u64,
    ) {
        if self.bio_meta.len() <= bio_idx {
            self.bio_meta
                .resize_with(bio_idx + 1, AutoDefBioMeta::default);
        }
        let slot = &mut self.bio_meta[bio_idx];
        slot.parent_set = parent_set;
        slot.repr = repr;
        slot.bio_len = bio_len;
    }

    /// Scans all `ftable` annotations on a Bioseq or Bioseq-set for `CAutoDef`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:976-995
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_annot_ci.cpp:91-95
    pub(super) fn scan_annots(
        &mut self,
        annot_val: &Value,
        owner_bio: Option<usize>,
        owner_set: Option<usize>,
        interner: &mut SeqIdInterner,
    ) {
        let Some(annots) = as_list(annot_val) else {
            return;
        };
        let mut genes_plus_cdss = 0usize;
        for annot in annots {
            let Some((choice, inner)) = annot
                .member(member::seq_annot::DATA.index())
                .and_then(as_choice)
            else {
                continue;
            };
            if choice != member::seq_annot::data::FTABLE.index() {
                continue;
            }
            let Some(feats) = as_list(inner) else {
                continue;
            };
            for feat in feats {
                if let Some(raw) = extract_autodef_feat(feat, self.next_order, interner) {
                    self.next_order += 1;
                    if matches!(raw.subtype, feat_subtype::GENE | feat_subtype::CDREGION) {
                        genes_plus_cdss += 1;
                    }
                    let fi = self.feats.len();
                    if raw.gene.is_some() {
                        self.gene_feat_indices.push(fi);
                    }
                    self.feats.push(raw);
                }
            }
        }
        if let Some(bi) = owner_bio {
            if self.bio_meta.len() <= bi {
                self.bio_meta.resize_with(bi + 1, AutoDefBioMeta::default);
            }
            self.bio_meta[bi].own_annot_genes_cdss += genes_plus_cdss;
        } else if let Some(si) = owner_set {
            if let Some(cnt) = self.set_annot_genes_cdss.get_mut(si) {
                *cnt += genes_plus_cdss;
            }
        }
    }

    /// Indexes all captured features by target Bioseq and local `Feat-id`.
    pub(super) fn build_indices(&mut self, index: &TseFeatureIndex) {
        for (fi, feat) in self.feats.iter().enumerate() {
            let mut seen_bios = Vec::new();
            for piece in &feat.loc.pieces {
                let Some(id_ref) = piece.id else {
                    continue;
                };
                if let Some(bi) = index.bioseq_of_id_ref(id_ref) {
                    if !seen_bios.contains(&bi) {
                        seen_bios.push(bi);
                        self.feats_by_bioseq.entry(bi).or_default().push(fi);
                        if is_prot_subtype(feat.subtype) {
                            self.prots_by_bioseq.entry(bi).or_default().push(fi);
                        }
                    }
                }
            }
            if feat.subtype == feat_subtype::GENE {
                if let Some(ref fid) = feat.feat_id_local {
                    self.gene_by_feat_id
                        .entry(fid.clone())
                        .or_default()
                        .push(fi);
                }
            }
        }
    }
}

fn is_prot_subtype(st: u8) -> bool {
    matches!(
        st,
        feat_subtype::PROT
            | feat_subtype::PREPROTEIN
            | feat_subtype::MAT_PEPTIDE_AA
            | feat_subtype::SIG_PEPTIDE_AA
            | feat_subtype::TRANSIT_PEPTIDE_AA
            | feat_subtype::PROPEPTIDE_AA
    )
}

/// Finds the first `AutodefOptions` `User-object` in `CSeqdesc_CI` order for `e_User`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3976-3980
pub(super) fn find_autodef_options_user<'a>(
    bio_descr: &'a [Value],
    ancestors: &[&'a [Value]],
) -> Option<&'a Value> {
    for level in std::iter::once(bio_descr).chain(ancestors.iter().copied()) {
        for (c, inner) in level.iter().filter_map(as_choice) {
            if c == member::seqdesc::USER.index() && is_autodef_options_user(inner) {
                return Some(inner);
            }
        }
    }
    None
}

/// Builds a complete `AutoDefBioseqInput` for `bio_idx` using the TSE AutoDef index and
/// descriptors in `CSeqdesc_CI` order.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:424-635,922-1143
pub(super) fn build_autodef_bioseq_input(
    index: &TseFeatureIndex,
    ad: &AutoDefTseData,
    bio_idx: usize,
    bio_descr: &[Value],
    ancestors: &[&[Value]],
    ids: &[ParsedSeqId],
    options_val: &Value,
) -> AutoDefBioseqInput {
    let bio_len_u64 = ad.bio_meta.get(bio_idx).map_or(0, |m| m.bio_len);
    let bio_len = u32::try_from(bio_len_u64).unwrap_or(u32::MAX);
    let bio_key = idx_u32(bio_idx);

    let is_refseq = ids.iter().any(|id| matches!(id, ParsedSeqId::Other(_)));
    let parent_set = ad.bio_meta.get(bio_idx).and_then(|m| m.parent_set);
    let is_segment = parent_set
        .and_then(|si| ad.set_classes.get(si))
        .is_some_and(|&(_, cls)| cls == CLASS_PARTS);

    let mut is_in_gen_prod_set = false;
    let mut annot_genes_plus_cdss = ad
        .bio_meta
        .get(bio_idx)
        .map_or(0, |m| m.own_annot_genes_cdss);
    let mut cur_set = parent_set;
    while let Some(si) = cur_set {
        if let Some(&(p, cls)) = ad.set_classes.get(si) {
            if cls == CLASS_GEN_PROD_SET {
                is_in_gen_prod_set = true;
            }
            if let Some(&cnt) = ad.set_annot_genes_cdss.get(si) {
                annot_genes_plus_cdss += cnt;
            }
            cur_set = p;
        } else {
            break;
        }
    }

    // Extract descriptors in CSeqdesc_CI order (bio_descr then ancestors).
    let mut first_source: Option<AutoDefBioSource> = None;
    let mut molinfo_biomols: Vec<i32> = Vec::new();
    let mut first_molinfo_biomol: Option<i32> = None;
    let mut first_molinfo_tech: Option<i32> = None;
    let mut seen_molinfo = false;
    let mut first_gb_keywords: Option<Vec<Vec<u8>>> = None;
    let mut user_objects: Vec<AutoDefUserObject> = Vec::new();

    for level in std::iter::once(bio_descr).chain(ancestors.iter().copied()) {
        for (c, inner) in level.iter().filter_map(as_choice) {
            if c == member::seqdesc::SOURCE.index() {
                if first_source.is_none() {
                    first_source = Some(extract_biosource(inner));
                }
            } else if c == member::seqdesc::MOLINFO.index() {
                let bm = match inner.member(member::molinfo::BIOMOL.index()) {
                    Some(Value::Enum(bm)) => Some(*bm),
                    _ => None,
                };
                if let Some(bm) = bm {
                    molinfo_biomols.push(bm);
                }
                // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:953-960
                if !seen_molinfo {
                    seen_molinfo = true;
                    first_molinfo_biomol = bm;
                    if let Some(Value::Enum(t)) = inner.member(member::molinfo::TECH.index()) {
                        first_molinfo_tech = Some(*t);
                    }
                }
            } else if c == member::seqdesc::GENBANK.index() {
                if first_gb_keywords.is_none() {
                    let kws = inner
                        .member(member::gb_block::KEYWORDS.index())
                        .and_then(as_list)
                        .map(|list| {
                            list.iter()
                                .filter_map(|v| match v {
                                    Value::Str(s) => Some(s.clone()),
                                    _ => None,
                                })
                                .collect()
                        })
                        .unwrap_or_default();
                    first_gb_keywords = Some(kws);
                }
            } else if c == member::seqdesc::USER.index() {
                user_objects.push(extract_user_object(inner));
            }
        }
    }

    let options_user = extract_user_object(options_val);
    let own_feats = collect_bioseq_feats(index, ad, bio_idx);

    // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:440-478
    let master_idx = find_master_bioseq(ad, bio_idx, parent_set);
    let master_feats = if master_idx == bio_idx {
        own_feats.clone()
    } else {
        collect_bioseq_feats(index, ad, master_idx)
    };

    AutoDefBioseqInput {
        bio_key,
        bio_len,
        is_refseq,
        is_segment,
        is_in_gen_prod_set,
        options_user,
        first_source,
        molinfo_biomols,
        first_molinfo_biomol,
        first_molinfo_tech,
        first_gb_keywords,
        user_objects,
        annot_genes_plus_cdss,
        own_feats,
        master_feats,
    }
}

/// `CAutoDef::GetMasterLocation` master-Bioseq resolution: if `bio_idx` sits in a `parts` set
/// inside a `segset`, returns the `eRepr_seg` Bioseq in that `segset`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:440-478
fn find_master_bioseq(ad: &AutoDefTseData, bio_idx: usize, parent_set: Option<usize>) -> usize {
    let Some(parts_si) = parent_set else {
        return bio_idx;
    };
    let Some(&(Some(seg_si), CLASS_PARTS)) = ad.set_classes.get(parts_si) else {
        return bio_idx;
    };
    if !matches!(ad.set_classes.get(seg_si), Some(&(_, CLASS_SEGSET))) {
        return bio_idx;
    }
    let mut master = bio_idx;
    for (bi, meta) in ad.bio_meta.iter().enumerate() {
        if meta.repr == seq_repr::SEG && is_descendant_of_set(ad, meta.parent_set, seg_si) {
            master = bi;
        }
    }
    master
}

fn is_descendant_of_set(ad: &AutoDefTseData, mut cur: Option<usize>, target_set: usize) -> bool {
    while let Some(si) = cur {
        if si == target_set {
            return true;
        }
        cur = ad.set_classes.get(si).and_then(|&(p, _)| p);
    }
    false
}

/// Collects all features on `bio_idx` in NCBI's `CFeat_CI` order (including features mapped from
/// segment Bioseqs via `TseFeatureIndex::target_bioseqs` and `seg_mappings`) and resolves CDS
/// products and associated genes (`sequence::GetGeneForFeature`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:1031-1183,1360-1383
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:440-478,579-627
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:698-730
fn collect_bioseq_feats(
    index: &TseFeatureIndex,
    ad: &AutoDefTseData,
    bio_idx: usize,
) -> Vec<AutoDefFeature> {
    let targets = index.target_bioseqs(bio_idx);
    let seg_maps = index.seg_mappings(bio_idx);
    let mut feat_indices: Vec<usize> = Vec::new();
    for &tb in &targets {
        if let Some(list) = ad.feats_by_bioseq.get(&tb) {
            for &fi in list {
                if !feat_indices.contains(&fi) {
                    feat_indices.push(fi);
                }
            }
        }
    }
    if feat_indices.is_empty() {
        return Vec::new();
    }

    let mut ranked: Vec<((u64, u64), usize, AutoDefLoc)> = Vec::with_capacity(feat_indices.len());
    for fi in feat_indices {
        let f = &ad.feats[fi];
        let (mapped_loc, on_target, used_seg) =
            resolve_autodef_loc_on(index, ad, &f.raw_loc, bio_idx, &seg_maps);
        if !on_target && !f.raw_loc.is_null {
            continue;
        }
        let range = if used_seg {
            mapped_range_on_bio(&mapped_loc, idx_u32(bio_idx))
        } else {
            index.autodef_range_on(&f.loc, bio_idx)
        };
        ranked.push((range, fi, mapped_loc));
    }
    ranked.sort_by(|(ra, ia, _), (rb, ib, _)| {
        cmp_raw_feats(*ra, &ad.feats[*ia], *rb, &ad.feats[*ib])
    });

    let mut out = Vec::with_capacity(ranked.len());
    for (_, fi, mapped_loc) in ranked {
        let f = &ad.feats[fi];

        let (cds_prot_label, cds_best_prot_label, cds_single_mat_peptide_no_sig) =
            if f.subtype == feat_subtype::CDREGION {
                resolve_cds_product_info(index, ad, f)
            } else {
                (None, None, None)
            };

        out.push(AutoDefFeature {
            subtype: f.subtype,
            is_rna: f.is_rna,
            partial: f.partial,
            pseudo_is_set: f.pseudo_is_set,
            mapped_loc,
            comment: f.comment.clone(),
            quals: f.quals.clone(),
            gene: f.gene.clone(),
            rna_product_name: f.rna_product_name.clone(),
            rna_ext_name: f.rna_ext_name.clone(),
            rna_gen_product: f.rna_gen_product.clone(),
            rna_gen_class: f.rna_gen_class.clone(),
            biosrc_endogenous_virus_names: f.biosrc_endogenous_virus_names.clone(),
            cds_prot_label,
            cds_best_prot_label,
            cds_single_mat_peptide_no_sig,
            content_label: f.content_label.clone(),
            type_label: f.type_label.clone(),
            raw_feat_idx: fi,
            #[cfg(test)]
            gene_for_feature: None,
            dbsnp_tags: f.dbsnp_tags.clone(),
        });
    }
    out
}

/// `CAnnotObjectType_Less::GetTypeOrder` (`CSeq_feat::GetTypeSortingOrder`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:718-728
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Seq_feat.cpp:62-99
fn feat_type_sort_order(f: &RawAutoDefFeat) -> i32 {
    if f.subtype == feat_subtype::OPERON {
        -1
    } else if f.subtype == feat_subtype::GENE {
        0
    } else if f.is_rna {
        1
    } else if f.subtype == feat_subtype::CDREGION {
        2
    } else {
        3
    }
}

/// `CAnnotObject_Less` ordering for AutoDef feature collection (`CFeat_CI`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:820-827,1031-1183,1360-1383
fn cmp_raw_feats(
    ra: (u64, u64),
    a: &RawAutoDefFeat,
    rb: (u64, u64),
    b: &RawAutoDefFeat,
) -> std::cmp::Ordering {
    let circular = |r: (u64, u64)| r.0 >= r.1;
    let minus_a = is_reverse_strand(a.loc.strand_free());
    let minus_b = is_reverse_strand(b.loc.strand_free());
    circular(rb)
        .cmp(&circular(ra))
        .then(ra.0.cmp(&rb.0))
        .then(rb.1.cmp(&ra.1))
        .then_with(|| {
            if a.subtype != b.subtype {
                feat_type_sort_order(a).cmp(&feat_type_sort_order(b))
            } else {
                std::cmp::Ordering::Equal
            }
        })
        .then(minus_a.cmp(&minus_b))
        .then((a.loc.is_complex ^ minus_a).cmp(&(b.loc.is_complex ^ minus_b)))
        .then_with(|| {
            if a.loc.is_complex {
                compare_sub_loc(a.loc.sub_loc_ranges(), b.loc.sub_loc_ranges(), minus_a)
            } else {
                std::cmp::Ordering::Equal
            }
        })
        .then(a.subtype.cmp(&b.subtype))
        .then_with(|| {
            if a.subtype == feat_subtype::CDREGION && b.subtype == feat_subtype::CDREGION {
                let frame_ord = |fr: i32| if fr == 0 { 1 } else { fr };
                frame_ord(a.cds_frame).cmp(&frame_ord(b.cds_frame))
            } else if a.subtype == feat_subtype::GENE && b.subtype == feat_subtype::GENE {
                let (la, da) = a.gene.as_ref().map_or((&[][..], &[][..]), |g| {
                    (
                        g.locus.as_deref().unwrap_or(&[]),
                        g.desc.as_deref().unwrap_or(&[]),
                    )
                });
                let (lb, db) = b.gene.as_ref().map_or((&[][..], &[][..]), |g| {
                    (
                        g.locus.as_deref().unwrap_or(&[]),
                        g.desc.as_deref().unwrap_or(&[]),
                    )
                });
                cmp_nocase(la, lb).then_with(|| cmp_nocase(da, db))
            } else {
                std::cmp::Ordering::Equal
            }
        })
        .then(a.has_product.cmp(&b.has_product))
        .then_with(|| cmp_opt_nocase(a.product_sort_id.as_deref(), b.product_sort_id.as_deref()))
        .then_with(|| {
            // NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:926-970,1153-1164
            let x_has = has_annot_feat_label(a);
            let y_has = has_annot_feat_label(b);
            x_has.cmp(&y_has).then_with(|| {
                if x_has {
                    cmp_nocase(&get_annot_feat_label(a), &get_annot_feat_label(b))
                } else {
                    std::cmp::Ordering::Equal
                }
            })
        })
        .then(a.order.cmp(&b.order))
}

// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:926-970
fn has_annot_feat_label(f: &RawAutoDefFeat) -> bool {
    !f.quals.is_empty() || f.comment.as_deref().is_some_and(|c| !c.is_empty())
}

fn get_annot_feat_label(f: &RawAutoDefFeat) -> Vec<u8> {
    let mut label = Vec::new();
    for (k, v) in &f.quals {
        label.push(if label.is_empty() { b'/' } else { b' ' });
        label.extend_from_slice(k);
        if !v.is_empty() {
            label.push(b'=');
            label.extend_from_slice(v);
        }
    }
    if let Some(cm) = f.comment.as_deref() {
        if !label.is_empty() {
            label.extend_from_slice(b"; ");
        }
        label.extend_from_slice(cm);
    }
    label
}

fn cmp_nocase(a: &[u8], b: &[u8]) -> std::cmp::Ordering {
    for (&x, &y) in a.iter().zip(b.iter()) {
        let c = x.to_ascii_lowercase().cmp(&y.to_ascii_lowercase());
        if c != std::cmp::Ordering::Equal {
            return c;
        }
    }
    a.len().cmp(&b.len())
}

fn cmp_opt_nocase(a: Option<&[u8]>, b: Option<&[u8]>) -> std::cmp::Ordering {
    match (a, b) {
        (None, None) => std::cmp::Ordering::Equal,
        (None, Some(_)) => std::cmp::Ordering::Less,
        (Some(_), None) => std::cmp::Ordering::Greater,
        (Some(x), Some(y)) => cmp_nocase(x, y),
    }
}

/// Resolves a CDS's protein Bioseq product features (`eSubtype_prot`, `sig_peptide_aa`,
/// `mat_peptide_aa`, and best overlapping `e_Prot`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:698-730
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:876-895
fn resolve_cds_product_info(
    index: &TseFeatureIndex,
    ad: &AutoDefTseData,
    cds: &RawAutoDefFeat,
) -> (Option<Vec<u8>>, Option<Vec<u8>>, Option<Vec<u8>>) {
    let Some(prod_loc) = cds.product.as_ref() else {
        return (None, None, None);
    };
    let Some(first_id) = prod_loc.first_id else {
        return (None, None, None);
    };
    let Some(prot_bio) = index.bioseq_of_id_ref(first_id) else {
        return (None, None, None);
    };
    let Some(prot_indices) = ad.prots_by_bioseq.get(&prot_bio) else {
        return (None, None, None);
    };

    let mut ranked: Vec<((u64, u64), usize)> = prot_indices
        .iter()
        .map(|&pi| {
            let pf = &ad.feats[pi];
            (index.autodef_range_on(&pf.loc, prot_bio), pi)
        })
        .collect();
    ranked.sort_by(|&(ra, ia), &(rb, ib)| cmp_raw_feats(ra, &ad.feats[ia], rb, &ad.feats[ib]));

    let mut first_prot: Option<Vec<u8>> = None;
    let mut num_sig = 0usize;
    let mut num_mat = 0usize;
    let mut mat_name: Option<Vec<u8>> = None;
    let mut best_prot_label: Option<Vec<u8>> = None;

    for &(_, pi) in &ranked {
        let pf = &ad.feats[pi];
        if best_prot_label.is_none() {
            best_prot_label = Some(if !pf.content_label.is_empty() {
                pf.content_label.clone()
            } else {
                pf.type_label.clone()
            });
        }
        match pf.subtype {
            feat_subtype::PROT => {
                if first_prot.is_none() {
                    first_prot = Some(pf.prot_label.clone());
                }
            }
            feat_subtype::SIG_PEPTIDE_AA => {
                num_sig += 1;
            }
            feat_subtype::MAT_PEPTIDE_AA => {
                num_mat += 1;
                if let Some(first) = pf.prot_names.first() {
                    if !first.is_empty() {
                        mat_name = Some(first.clone());
                    }
                }
            }
            _ => {}
        }
    }

    let single_mat = if num_sig == 0 && num_mat == 1 {
        mat_name
    } else {
        None
    };

    (first_prot, best_prot_label, single_mat)
}

/// Resolves the associated gene for a feature (`sequence::GetGeneForFeature`), reusing
/// `TseFeatureIndex::get_overlapping_gene_for_autodef`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1366-1425,1462-1569
pub(super) fn resolve_gene_for_feature(
    index: &TseFeatureIndex,
    ad: &AutoDefTseData,
    feat_idx: usize,
) -> Result<Option<AutoDefGeneRef>, Thrown> {
    let feat = &ad.feats[feat_idx];
    if !feat.xrefs.is_empty() {
        let Some(bsh) = index.bioseq_from_seqloc(&feat.loc) else {
            return Ok(None);
        };
        for xr in &feat.xrefs {
            if let Some(ref g) = xr.gene_ref {
                if g.is_suppressed() {
                    return Ok(None);
                }
            }
            if let Some(ref fid) = xr.local_id {
                if !xr.has_other_data {
                    if let Some(gids) = ad.gene_by_feat_id.get(fid) {
                        if let Some(&fi) = gids.first() {
                            return Ok(ad.feats[fi].gene.clone());
                        }
                    }
                    if xr.is_gene_data {
                        return Ok(None);
                    }
                }
            } else if let Some(ref g) = xr.gene_ref {
                // `GetLocalGeneByXref`: try `locus-tag`, then fall through to `locus`.
                if let Some(ref lt) = g.locus_tag {
                    if !lt.is_empty() {
                        for (gi, &fi) in ad.gene_feat_indices.iter().enumerate() {
                            if ad.feats[fi]
                                .gene
                                .as_ref()
                                .and_then(|gg| gg.locus_tag.as_ref())
                                == Some(lt)
                                && index.gene_is_on_bioseq(gi, bsh)
                            {
                                return Ok(ad.feats[fi].gene.clone());
                            }
                        }
                    }
                }
                if let Some(ref loc) = g.locus {
                    if !loc.is_empty() {
                        for (gi, &fi) in ad.gene_feat_indices.iter().enumerate() {
                            if ad.feats[fi].gene.as_ref().and_then(|gg| gg.locus.as_ref())
                                == Some(loc)
                                && index.gene_is_on_bioseq(gi, bsh)
                            {
                                return Ok(ad.feats[fi].gene.clone());
                            }
                        }
                    }
                }
                return Ok(None);
            }
        }
    }

    let Some(gi) = index.get_overlapping_gene_for_autodef(
        &feat.loc,
        feat.loc_strand,
        feat.is_trans_spliced,
    )?
    else {
        return Ok(None);
    };
    let Some(&fi) = ad.gene_feat_indices.get(gi) else {
        return Ok(None);
    };
    Ok(ad.feats[fi].gene.clone())
}

fn resolve_raw_interval_on(
    index: &TseFeatureIndex,
    ad: &AutoDefTseData,
    iv: &RawLocInterval,
    target_bio: usize,
    seg_maps: &[SegMapping],
    out: &mut Vec<AutoDefInterval>,
) -> (bool, bool) {
    let target_key = idx_u32(target_bio);
    let Some(id_ref) = iv.id else {
        out.push(AutoDefInterval {
            bio_key: u32::MAX,
            from: iv.from,
            to: iv.to,
            strand: iv.strand,
            fuzz_from: iv.fuzz_from.clone(),
            fuzz_to: iv.fuzz_to.clone(),
        });
        return (false, false);
    };
    let Some(bi) = index.bioseq_of_id_ref(id_ref) else {
        out.push(AutoDefInterval {
            bio_key: u32::MAX - (id_ref & 0x0FFF_FFFF),
            from: iv.from,
            to: if iv.is_whole { 0 } else { iv.to },
            strand: iv.strand,
            fuzz_from: iv.fuzz_from.clone(),
            fuzz_to: iv.fuzz_to.clone(),
        });
        return (false, false);
    };
    let bio_len = u32::try_from(ad.bio_meta.get(bi).map_or(0, |m| m.bio_len)).unwrap_or(u32::MAX);
    let to = if iv.is_whole {
        bio_len.saturating_sub(1)
    } else {
        iv.to
    };
    if bi == target_bio {
        out.push(AutoDefInterval {
            bio_key: target_key,
            from: iv.from,
            to,
            strand: iv.strand,
            fuzz_from: iv.fuzz_from.clone(),
            fuzz_to: iv.fuzz_to.clone(),
        });
        return (true, false);
    }
    let mut mapped_any = false;
    let iv_from = u64::from(iv.from);
    let iv_to_open = u64::from(to).saturating_add(1);
    for m in seg_maps.iter().filter(|m| m.seg_bio == bi) {
        let ov_from = iv_from.max(m.seg_from);
        let ov_to_open = iv_to_open.min(m.seg_to_open);
        if ov_from < ov_to_open {
            let (m_from, m_to, m_strand, ff, ft) = if m.minus {
                let f = m.master_offset + (m.seg_to_open - ov_to_open);
                let t = m.master_offset + (m.seg_to_open - 1 - ov_from);
                (
                    f,
                    t,
                    reverse_strand(iv.strand),
                    iv.fuzz_to.clone(),
                    iv.fuzz_from.clone(),
                )
            } else {
                let f = m.master_offset + (ov_from - m.seg_from);
                let t = m.master_offset + (ov_to_open - 1 - m.seg_from);
                (f, t, iv.strand, iv.fuzz_from.clone(), iv.fuzz_to.clone())
            };
            out.push(AutoDefInterval {
                bio_key: target_key,
                from: u32::try_from(m_from).unwrap_or(u32::MAX),
                to: u32::try_from(m_to).unwrap_or(u32::MAX),
                strand: m_strand,
                fuzz_from: ff,
                fuzz_to: ft,
            });
            mapped_any = true;
        }
    }
    if mapped_any {
        return (true, true);
    }
    if !seg_maps.iter().any(|m| m.seg_bio == bi) {
        out.push(AutoDefInterval {
            bio_key: idx_u32(bi),
            from: iv.from,
            to,
            strand: iv.strand,
            fuzz_from: iv.fuzz_from.clone(),
            fuzz_to: iv.fuzz_to.clone(),
        });
    }
    (false, false)
}

fn resolve_bio_key(index: &TseFeatureIndex, id: Option<IdRef>) -> u32 {
    match id {
        Some(id_ref) => match index.bioseq_of_id_ref(id_ref) {
            Some(bi) => idx_u32(bi),
            None => u32::MAX - (id_ref & 0x0FFF_FFFF),
        },
        None => u32::MAX,
    }
}

/// Resolves `RawAutoDefLoc` (`IdRef`s -> canonical `bio_key` and `whole` lengths), mapping
/// segment Bioseq intervals into `target_bio` coordinates when `seg_maps` is non-empty.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:440-478,579-612
fn resolve_autodef_loc_on(
    index: &TseFeatureIndex,
    ad: &AutoDefTseData,
    raw: &RawAutoDefLoc,
    target_bio: usize,
    seg_maps: &[SegMapping],
) -> (AutoDefLoc, bool, bool) {
    let mut intervals = Vec::with_capacity(raw.intervals.len());
    let mut on_target = false;
    let mut used_seg = false;
    for iv in &raw.intervals {
        let (hit, seg) =
            resolve_raw_interval_on(index, ad, iv, target_bio, seg_maps, &mut intervals);
        on_target |= hit;
        used_seg |= seg;
    }
    let embeddings = if used_seg {
        intervals
            .iter()
            .map(|iv| {
                EmbeddingLoc::Int(EmbeddingInt {
                    bio_key: iv.bio_key,
                    from: iv.from,
                    to: iv.to,
                    strand: iv.strand,
                    fuzz_from: iv.fuzz_from.clone(),
                    fuzz_to: iv.fuzz_to.clone(),
                })
            })
            .collect()
    } else {
        raw.embeddings
            .iter()
            .map(|emb| match emb {
                RawEmbeddingLoc::Whole { id } => EmbeddingLoc::Whole {
                    bio_key: resolve_bio_key(index, *id),
                },
                RawEmbeddingLoc::Int(iv) => EmbeddingLoc::Int(EmbeddingInt {
                    bio_key: resolve_bio_key(index, iv.id),
                    from: iv.from,
                    to: iv.to,
                    strand: iv.strand,
                    fuzz_from: iv.fuzz_from.clone(),
                    fuzz_to: iv.fuzz_to.clone(),
                }),
                RawEmbeddingLoc::Pnt {
                    id,
                    point,
                    strand,
                    fuzz,
                } => EmbeddingLoc::Pnt {
                    bio_key: resolve_bio_key(index, *id),
                    point: *point,
                    strand: *strand,
                    fuzz: fuzz.clone(),
                },
                RawEmbeddingLoc::PackedInt(ivs) => EmbeddingLoc::PackedInt(
                    ivs.iter()
                        .map(|iv| EmbeddingInt {
                            bio_key: resolve_bio_key(index, iv.id),
                            from: iv.from,
                            to: iv.to,
                            strand: iv.strand,
                            fuzz_from: iv.fuzz_from.clone(),
                            fuzz_to: iv.fuzz_to.clone(),
                        })
                        .collect(),
                ),
                RawEmbeddingLoc::PackedPnt {
                    id,
                    points,
                    strand,
                    fuzz,
                } => EmbeddingLoc::PackedPnt {
                    bio_key: resolve_bio_key(index, *id),
                    points: points.clone(),
                    strand: *strand,
                    fuzz: fuzz.clone(),
                },
            })
            .collect()
    };
    (
        AutoDefLoc {
            intervals,
            embeddings,
            partial5: raw.partial5,
            partial3: raw.partial3,
        },
        on_target,
        used_seg,
    )
}

fn mapped_range_on_bio(loc: &AutoDefLoc, target_key: u32) -> (u64, u64) {
    let mut min_from = u64::MAX;
    let mut max_to_open = 0u64;
    for iv in &loc.intervals {
        if iv.bio_key == target_key {
            let f = u64::from(iv.from);
            let t = u64::from(iv.to).saturating_add(1);
            if f < min_from {
                min_from = f;
            }
            if t > max_to_open {
                max_to_open = t;
            }
        }
    }
    if min_from == u64::MAX {
        (u64::MAX, u64::MAX)
    } else {
        (min_from, max_to_open)
    }
}

// =========================================================================
// ASN.1 Value extraction helpers
// =========================================================================

fn extract_user_object(val: &Value) -> AutoDefUserObject {
    let type_str = val
        .member(member::user_object::TYPE.index())
        .and_then(obj_id_str)
        .map(Vec::from)
        .unwrap_or_default();
    let fields = val
        .member(member::user_object::DATA.index())
        .and_then(as_list)
        .map(|list| {
            list.iter()
                .map(|field| extract_user_field(field, true))
                .collect()
        })
        .unwrap_or_default();
    AutoDefUserObject { type_str, fields }
}

/// A `User-field` of a `User-object` as `CAutoDefOptions` and the HumanSTR comments read it
/// (`AutoDefUserData`), with the fields of its `fields` data (`with_fields`), whose own `fields`
/// data no reader reads (`CAutoDefOptions` reads the strings of the fields of `ModifierList`).
/// The fields of a user object nest to any depth that the reader reads, in makeblastdb's ASN.1
/// input as in the queries of a search strategy, so that deeper `fields` data is kept as `Other`
/// and not read as deep as it nests.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_options.cpp:468-495
fn extract_user_field(val: &Value, with_fields: bool) -> AutoDefUserField {
    let label = match val
        .member(member::user_field::LABEL.index())
        .and_then(as_choice)
    {
        Some((c, Value::Str(s))) if c == member::object_id::STR.index() => {
            UserFieldLabel::Str(s.clone())
        }
        Some((c, _)) if c == member::object_id::ID.index() => UserFieldLabel::Id,
        _ => UserFieldLabel::Unset,
    };
    let data = match val
        .member(member::user_field::DATA.index())
        .and_then(as_choice)
    {
        Some((c, Value::Bool(b))) if c == member::user_field::data::BOOL.index() => {
            AutoDefUserData::Bool(*b)
        }
        Some((c, Value::Int(n))) if c == member::user_field::data::INT.index() => {
            AutoDefUserData::Int(i32::try_from(*n).unwrap_or(0))
        }
        Some((c, Value::Str(s))) if c == member::user_field::data::STR.index() => {
            AutoDefUserData::Str(s.clone())
        }
        Some((c, Value::List(items))) if c == member::user_field::data::STRS.index() => {
            AutoDefUserData::Strs(
                items
                    .iter()
                    .filter_map(|v| match v {
                        Value::Str(s) => Some(s.clone()),
                        _ => None,
                    })
                    .collect(),
            )
        }
        Some((c, Value::List(items)))
            if with_fields && c == member::user_field::data::FIELDS.index() =>
        {
            AutoDefUserData::Fields(
                items
                    .iter()
                    .map(|field| extract_user_field(field, false))
                    .collect(),
            )
        }
        _ => AutoDefUserData::Other,
    };
    AutoDefUserField { label, data }
}

fn extract_biosource(val: &Value) -> AutoDefBioSource {
    let mut out = AutoDefBioSource::default();
    if let Some(Value::Enum(g)) = val.member(member::biosource::GENOME.index()) {
        out.genome = Some(*g);
    }
    if let Some(Value::Enum(o)) = val.member(member::biosource::ORIGIN.index()) {
        out.origin = Some(*o);
    }
    if let Some(subs) = val
        .member(member::biosource::SUBTYPE.index())
        .and_then(as_list)
    {
        for ss in subs {
            let st = match ss.member(member::subsource::SUBTYPE.index()) {
                Some(Value::Enum(v)) => *v,
                Some(Value::Int(v)) => i32::try_from(*v).unwrap_or(0),
                _ => 0,
            };
            let name = match ss.member(member::subsource::NAME.index()) {
                Some(Value::Str(s)) => s.clone(),
                _ => Vec::new(),
            };
            out.subsources.push((st, name));
        }
    }
    if let Some(org) = val.member(member::biosource::ORG.index()) {
        if let Some(Value::Str(t)) = org.member(member::org_ref::TAXNAME.index()) {
            out.has_taxname = true;
            out.taxname = t.clone();
        }
        if let Some(on) = org.member(member::org_ref::ORGNAME.index()) {
            if let Some(Value::Str(d)) = on.member(member::orgname::DIV.index()) {
                out.division = Some(d.clone());
            }
            if let Some(mods) = on.member(member::orgname::MOD.index()).and_then(as_list) {
                for om in mods {
                    let st = match om.member(member::orgmod::SUBTYPE.index()) {
                        Some(Value::Enum(v)) => *v,
                        Some(Value::Int(v)) => i32::try_from(*v).unwrap_or(0),
                        _ => 0,
                    };
                    let name = match om.member(member::orgmod::SUBNAME.index()) {
                        Some(Value::Str(s)) => s.clone(),
                        _ => Vec::new(),
                    };
                    out.orgmods.push((st, name));
                }
            }
        }
    }
    out
}

fn extract_autodef_gene_ref(val: &Value) -> AutoDefGeneRef {
    let get_str = |m: usize| match val.member(m) {
        Some(Value::Str(s)) => Some(s.clone()),
        _ => None,
    };
    let has_syn = val
        .member(member::gene_ref::SYN.index())
        .and_then(as_list)
        .is_some_and(|l| !l.is_empty());
    let has_db = val
        .member(member::gene_ref::DB.index())
        .and_then(as_list)
        .is_some_and(|l| !l.is_empty());
    let has_maploc = get_str(member::gene_ref::MAPLOC.index()).is_some_and(|s| !s.is_empty());
    let pseudo_is_set = val.member(member::gene_ref::PSEUDO.index()).is_some();
    AutoDefGeneRef {
        locus: get_str(member::gene_ref::LOCUS.index()),
        desc: get_str(member::gene_ref::DESC.index()),
        locus_tag: get_str(member::gene_ref::LOCUS_TAG.index()),
        allele: get_str(member::gene_ref::ALLELE.index()),
        has_syn,
        has_db,
        has_maploc,
        pseudo_is_set,
    }
}

fn extract_autodef_feat(
    feat: &Value,
    order: usize,
    interner: &mut SeqIdInterner,
) -> Option<RawAutoDefFeat> {
    let (fchoice, fval) = feat
        .member(member::seq_feat::DATA.index())
        .and_then(as_choice)?;
    let loc_val = feat.member(member::seq_feat::LOCATION.index())?;
    let loc = extract_loc(loc_val, interner);
    let loc_strand = seq_loc_strand(loc_val, false);
    let raw_loc = extract_raw_autodef_loc(loc_val, interner);

    let partial = matches!(
        feat.member(member::seq_feat::PARTIAL.index()),
        Some(Value::Bool(true))
    );
    let pseudo_is_set = feat.member(member::seq_feat::PSEUDO.index()).is_some();
    // NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1415-1425
    let loc_is_int = matches!(
        as_choice(loc_val),
        Some((c, _)) if c == member::seq_loc::INT.index()
    );
    let is_trans_spliced = !loc_is_int
        && match feat.member(member::seq_feat::EXCEPT_TEXT.index()) {
            Some(Value::Str(s)) => contains_bytes(s, b"trans-splicing"),
            _ => false,
        };
    let comment = match feat.member(member::seq_feat::COMMENT.index()) {
        Some(Value::Str(s)) => Some(s.clone()),
        _ => None,
    };
    let quals: Vec<(Vec<u8>, Vec<u8>)> = feat
        .member(member::seq_feat::QUAL.index())
        .and_then(as_list)
        .map(|list| {
            list.iter()
                .map(|q| {
                    let k = match q.member(member::gb_qual::QUAL.index()) {
                        Some(Value::Str(s)) => s.clone(),
                        _ => Vec::new(),
                    };
                    let v = match q.member(member::gb_qual::VAL.index()) {
                        Some(Value::Str(s)) => s.clone(),
                        _ => Vec::new(),
                    };
                    (k, v)
                })
                .collect()
        })
        .unwrap_or_default();

    let (subtype, is_rna, type_label) = classify_feat_data(fchoice, fval, comment.is_some());

    let mut cds_frame = 0i32;
    let mut gene = None;
    let mut rna_product_name = Vec::new();
    let mut rna_ext_name = None;
    let mut rna_gen_product = None;
    let mut rna_gen_class = None;
    let mut biosrc_endogenous_virus_names = None;
    let mut prot_names = Vec::new();
    let mut prot_label = Vec::new();

    if fchoice == member::seqfeatdata::GENE.index() {
        gene = Some(extract_autodef_gene_ref(fval));
    } else if fchoice == member::seqfeatdata::CDREGION.index() {
        if let Some(Value::Enum(fr)) = fval.member(member::cdregion::FRAME.index()) {
            cds_frame = *fr;
        }
    } else if fchoice == member::seqfeatdata::RNA.index() {
        extract_rna_fields(
            fval,
            &mut rna_product_name,
            &mut rna_ext_name,
            &mut rna_gen_product,
            &mut rna_gen_class,
        );
    } else if fchoice == member::seqfeatdata::BIOSRC.index() {
        let mut evs = Vec::new();
        if let Some(subs) = fval
            .member(member::biosource::SUBTYPE.index())
            .and_then(as_list)
        {
            for ss in subs {
                let st = match ss.member(member::subsource::SUBTYPE.index()) {
                    Some(Value::Enum(v)) => *v,
                    Some(Value::Int(v)) => i32::try_from(*v).unwrap_or(0),
                    _ => 0,
                };
                if st == SUBSRC_ENDOGENOUS_VIRUS_NAME {
                    if let Some(Value::Str(name)) = ss.member(member::subsource::NAME.index()) {
                        evs.push(name.clone());
                    }
                }
            }
        }
        if !evs.is_empty() {
            biosrc_endogenous_virus_names = Some(evs);
        }
    } else if fchoice == member::seqfeatdata::PROT.index() {
        if let Some(names) = fval
            .member(member::prot_ref::NAME.index())
            .and_then(as_list)
        {
            for n in names {
                if let Value::Str(s) = n {
                    prot_names.push(s.clone());
                }
            }
        }
        prot_label = compute_prot_ref_label(fval);
    }

    let product_member = feat.member(member::seq_feat::PRODUCT.index());
    let has_product = product_member.is_some();
    let product = if fchoice == member::seqfeatdata::CDREGION.index() {
        product_member.map(|p| extract_loc(p, interner))
    } else {
        None
    };
    let product_sort_id = product_member.and_then(first_loc_id_fasta);

    let xrefs = extract_xrefs(feat);
    let feat_id_local = feat
        .member(member::seq_feat::ID.index())
        .and_then(local_feat_id)
        .or_else(|| {
            feat.member(member::seq_feat::IDS.index())
                .and_then(as_list)
                .and_then(|ids| ids.iter().find_map(local_feat_id))
        });

    let dbsnp_tags = extract_dbsnp_tags(feat);
    let content_label = compute_feat_content_label(
        feat,
        fchoice,
        fval,
        subtype,
        &type_label,
        &quals,
        comment.as_deref(),
        &loc,
    );

    Some(RawAutoDefFeat {
        order,
        subtype,
        is_rna,
        partial,
        pseudo_is_set,
        is_trans_spliced,
        cds_frame,
        loc,
        loc_strand,
        raw_loc,
        product,
        has_product,
        product_sort_id,
        comment,
        quals,
        gene,
        rna_product_name,
        rna_ext_name,
        rna_gen_product,
        rna_gen_class,
        biosrc_endogenous_virus_names,
        content_label,
        type_label,
        dbsnp_tags,
        xrefs,
        feat_id_local,
        prot_names,
        prot_label,
    })
}

/// Classifies `SeqFeatData` into `(ESubtype, is_rna, s_GetTypeLabel)`.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/SeqFeatData.cpp:158-358
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:104-134
fn classify_feat_data(fchoice: usize, fval: &Value, has_comment: bool) -> (u8, bool, Vec<u8>) {
    use feat_subtype as fs;
    if fchoice == member::seqfeatdata::GENE.index() {
        (fs::GENE, false, b"Gene".to_vec())
    } else if fchoice == member::seqfeatdata::ORG.index() {
        (fs::ORG, false, b"Org".to_vec())
    } else if fchoice == member::seqfeatdata::CDREGION.index() {
        (fs::CDREGION, false, b"CDS".to_vec())
    } else if fchoice == member::seqfeatdata::PROT.index() {
        let proc = match fval.member(member::prot_ref::PROCESSED.index()) {
            Some(Value::Enum(v)) => *v,
            _ => 0,
        };
        match proc {
            1 => (fs::PREPROTEIN, false, b"proprotein".to_vec()),
            2 => (fs::MAT_PEPTIDE_AA, false, b"mat_peptide".to_vec()),
            3 => (fs::SIG_PEPTIDE_AA, false, b"sig_peptide".to_vec()),
            4 => (fs::TRANSIT_PEPTIDE_AA, false, b"transit_peptide".to_vec()),
            5 => (fs::PROPEPTIDE_AA, false, b"propeptide".to_vec()),
            _ => (fs::PROT, false, b"Prot".to_vec()),
        }
    } else if fchoice == member::seqfeatdata::RNA.index() {
        // NCBI reference (598d8ae6): c++/src/objects/seqfeat/SeqFeatData.cpp:282-309
        let rtype = match fval.member(member::rna_ref::TYPE.index()) {
            Some(Value::Enum(v)) => *v,
            _ => 0,
        };
        match rtype {
            1 => (fs::PRE_RNA, true, b"precursor_RNA".to_vec()),
            2 => (fs::MRNA, true, b"mRNA".to_vec()),
            3 => (fs::TRNA, true, b"tRNA".to_vec()),
            4 => (fs::RRNA, true, b"rRNA".to_vec()),
            5 => (fs::SNRNA, true, b"snRNA".to_vec()),
            6 => (fs::SCRNA, true, b"scRNA".to_vec()),
            7 => (fs::SNORNA, true, b"snoRNA".to_vec()),
            8 => (fs::NCRNA, true, b"ncRNA".to_vec()),
            9 => (fs::TMRNA, true, b"tmRNA".to_vec()),
            _ => {
                let ext_name = fval
                    .member(member::rna_ref::EXT.index())
                    .and_then(as_choice)
                    .and_then(|(ec, ev)| {
                        if ec == member::rna_ref::ext::NAME.index() {
                            match ev {
                                Value::Str(s) => Some(s.as_slice()),
                                _ => None,
                            }
                        } else {
                            None
                        }
                    })
                    .unwrap_or(b"");
                if ext_name == b"ncRNA" {
                    (fs::NCRNA, true, b"ncRNA".to_vec())
                } else if ext_name == b"tmRNA" {
                    (fs::TMRNA, true, b"tmRNA".to_vec())
                } else if rtype == 255 {
                    (fs::OTHER_RNA, true, b"RNA".to_vec())
                } else {
                    (fs::OTHER_RNA, true, b"misc_RNA".to_vec())
                }
            }
        }
    } else if fchoice == member::seqfeatdata::PUB.index() {
        (fs::PUB, false, b"Cit".to_vec())
    } else if fchoice == member::seqfeatdata::SEQ.index() {
        (fs::SEQ, false, b"Xref".to_vec())
    } else if fchoice == member::seqfeatdata::IMP.index() {
        let key = match fval.member(member::imp_feat::KEY.index()) {
            Some(Value::Str(s)) => s.as_slice(),
            _ => b"",
        };
        let st = imp_key_to_subtype(key);
        let tlabel = if key == b"variation" {
            b"Variation".to_vec()
        } else if key == b"CDS" {
            b"CDS".to_vec()
        } else {
            let mut out = Vec::with_capacity(key.len() + 2);
            out.push(b'[');
            out.extend_from_slice(key);
            out.push(b']');
            out
        };
        (st, false, tlabel)
    } else if fchoice == member::seqfeatdata::REGION.index() {
        let tlabel = match fval {
            Value::Str(s) if s == b"Domain" && has_comment => b"Domain".to_vec(),
            _ => b"Region".to_vec(),
        };
        (fs::REGION, false, tlabel)
    } else if fchoice == member::seqfeatdata::COMMENT.index() {
        (fs::COMMENT, false, b"Comment".to_vec())
    } else if fchoice == member::seqfeatdata::BOND.index() {
        (fs::BOND, false, b"Bond".to_vec())
    } else if fchoice == member::seqfeatdata::SITE.index() {
        (fs::SITE, false, b"Site".to_vec())
    } else if fchoice == member::seqfeatdata::RSITE.index() {
        (fs::RSITE, false, b"Rsite".to_vec())
    } else if fchoice == member::seqfeatdata::USER.index() {
        (fs::USER, false, b"User".to_vec())
    } else if fchoice == member::seqfeatdata::TXINIT.index() {
        (fs::TXINIT, false, b"TxInit".to_vec())
    } else if fchoice == member::seqfeatdata::NUM.index() {
        (fs::NUM, false, b"Num".to_vec())
    } else if fchoice == member::seqfeatdata::PSEC_STR.index() {
        (fs::PSEC_STR, false, b"SecStr".to_vec())
    } else if fchoice == member::seqfeatdata::NON_STD_RESIDUE.index() {
        (fs::NON_STD_RESIDUE, false, b"NonStdRes".to_vec())
    } else if fchoice == member::seqfeatdata::HET.index() {
        (fs::HET, false, b"Het".to_vec())
    } else if fchoice == member::seqfeatdata::BIOSRC.index() {
        (fs::BIOSRC, false, b"Src".to_vec())
    } else if fchoice == member::seqfeatdata::CLONE.index() {
        (fs::CLONE, false, b"CloneRef".to_vec())
    } else if fchoice == member::seqfeatdata::VARIATION.index() {
        (fs::VARIATION_REF, false, b"Variation".to_vec())
    } else {
        (fs::BAD, false, b"Unknown=0".to_vec())
    }
}

fn extract_rna_fields(
    rna: &Value,
    product_name: &mut Vec<u8>,
    ext_name: &mut Option<Vec<u8>>,
    gen_product: &mut Option<Vec<u8>>,
    gen_class: &mut Option<Vec<u8>>,
) {
    let Some((ec, ev)) = rna.member(member::rna_ref::EXT.index()).and_then(as_choice) else {
        return;
    };
    if ec == member::rna_ref::ext::NAME.index() {
        if let Value::Str(s) = ev {
            *ext_name = Some(s.clone());
            *product_name = s.clone();
        }
    } else if ec == member::rna_ref::ext::GEN.index() {
        if let Some(Value::Str(p)) = ev.member(member::rna_gen::PRODUCT.index()) {
            *gen_product = Some(p.clone());
            *product_name = p.clone();
        }
        if let Some(Value::Str(c)) = ev.member(member::rna_gen::CLASS.index()) {
            *gen_class = Some(c.clone());
        }
    } else if ec == member::rna_ref::ext::TRNA.index() {
        if let Some((ac, Value::Int(aa))) =
            ev.member(member::trna_ext::AA.index()).and_then(as_choice)
        {
            if ac == member::trna_ext::aa::NCBIEAA.index()
                || ac == member::trna_ext::aa::IUPACAA.index()
            {
                let aa_i32 = i32::try_from(*aa).unwrap_or(0);
                *product_name = trna_aa_product(aa_i32).to_vec();
            }
        }
    }
}

fn compute_prot_ref_label(prot: &Value) -> Vec<u8> {
    let names: Vec<Vec<u8>> = prot
        .member(member::prot_ref::NAME.index())
        .and_then(as_list)
        .map(|l| {
            l.iter()
                .filter_map(|v| match v {
                    Value::Str(s) => Some(s.clone()),
                    _ => None,
                })
                .collect()
        })
        .unwrap_or_default();
    let desc = match prot.member(member::prot_ref::DESC.index()) {
        Some(Value::Str(s)) => Some(s.as_slice()),
        _ => None,
    };
    let first_ec = prot
        .member(member::prot_ref::EC.index())
        .and_then(as_list)
        .and_then(|l| l.first())
        .and_then(|v| match v {
            Value::Str(s) => Some(s.as_slice()),
            _ => None,
        });
    let first_act = prot
        .member(member::prot_ref::ACTIVITY.index())
        .and_then(as_list)
        .and_then(|l| l.first())
        .and_then(|v| match v {
            Value::Str(s) => Some(s.as_slice()),
            _ => None,
        });
    let first_db = prot
        .member(member::prot_ref::DB.index())
        .and_then(as_list)
        .and_then(|l| l.first())
        .map(dbtag_label);
    prot_ref_label(&names, desc, first_ec, first_act, first_db.as_deref())
}

fn compute_gene_ref_label(gene: &Value) -> Vec<u8> {
    let get = |m: usize| match gene.member(m) {
        Some(Value::Str(s)) => Some(s.as_slice()),
        _ => None,
    };
    let first_syn = gene
        .member(member::gene_ref::SYN.index())
        .and_then(as_list)
        .and_then(|l| l.first())
        .and_then(|v| match v {
            Value::Str(s) => Some(s.as_slice()),
            _ => None,
        });
    let first_db = gene
        .member(member::gene_ref::DB.index())
        .and_then(as_list)
        .and_then(|l| l.first())
        .map(dbtag_label);
    gene_ref_label(
        get(member::gene_ref::LOCUS.index()),
        get(member::gene_ref::DESC.index()),
        get(member::gene_ref::LOCUS_TAG.index()),
        first_syn,
        first_db.as_deref(),
        get(member::gene_ref::MAPLOC.index()),
    )
}

fn dbtag_label(tag: &Value) -> Vec<u8> {
    let db = match tag.member(member::dbtag::DB.index()) {
        Some(Value::Str(s)) => s.as_slice(),
        _ => b"",
    };
    let mut out = db.to_vec();
    out.push(b':');
    match tag.member(member::dbtag::TAG.index()).and_then(as_choice) {
        Some((c, Value::Str(s))) if c == member::object_id::STR.index() => {
            out.extend_from_slice(s);
        }
        Some((c, Value::Int(n))) if c == member::object_id::ID.index() => {
            out.extend_from_slice(n.to_string().as_bytes());
        }
        _ => {}
    }
    out
}

fn extract_dbsnp_tags(feat: &Value) -> Vec<Vec<u8>> {
    let mut out = Vec::new();
    let Some(dbs) = feat
        .member(member::seq_feat::DBXREF.index())
        .and_then(as_list)
    else {
        return out;
    };
    for dbtag in dbs {
        let Some(Value::Str(db)) = dbtag.member(member::dbtag::DB.index()) else {
            continue;
        };
        if !db.eq_ignore_ascii_case(b"dbSNP") {
            continue;
        }
        match dbtag.member(member::dbtag::TAG.index()).and_then(as_choice) {
            Some((c, Value::Str(s))) if c == member::object_id::STR.index() => {
                out.push(s.clone());
            }
            Some((c, Value::Int(n))) if c == member::object_id::ID.index() => {
                out.push(n.to_string().into_bytes());
            }
            _ => {}
        }
    }
    out
}

fn extract_xrefs(feat: &Value) -> Vec<RawFeatXref> {
    let mut out = Vec::new();
    let Some(xrefs) = feat
        .member(member::seq_feat::XREF.index())
        .and_then(as_list)
    else {
        return out;
    };
    for xr in xrefs {
        let local_id = xr
            .member(member::seqfeatxref::ID.index())
            .and_then(local_feat_id);
        let (is_gene_data, has_other_data, gene_ref) = match xr
            .member(member::seqfeatxref::DATA.index())
            .and_then(as_choice)
        {
            Some((c, gv)) if c == member::seqfeatdata::GENE.index() => {
                (true, false, Some(extract_autodef_gene_ref(gv)))
            }
            Some(_) => (false, true, None),
            None => (false, false, None),
        };
        out.push(RawFeatXref {
            local_id,
            is_gene_data,
            has_other_data,
            gene_ref,
        });
    }
    out
}

/// Content label computation (`s_GetContentLabel` with `fFGL_Content` and no scope).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:139-776
#[allow(clippy::too_many_arguments)]
fn compute_feat_content_label(
    feat: &Value,
    fchoice: usize,
    fval: &Value,
    subtype: u8,
    type_label: &[u8],
    quals: &[(Vec<u8>, Vec<u8>)],
    comment: Option<&[u8]>,
    loc: &CompactLoc,
) -> Vec<u8> {
    let mut tlabel = Vec::new();

    if fchoice == member::seqfeatdata::GENE.index() {
        tlabel = compute_gene_ref_label(fval);
    } else if fchoice == member::seqfeatdata::ORG.index() {
        if let Some(Value::Str(t)) = fval.member(member::org_ref::TAXNAME.index()) {
            tlabel = t.clone();
        }
    } else if fchoice == member::seqfeatdata::CDREGION.index() {
        // `s_GetCdregionLabel` without scope: last `e_Prot` xref wins; else last `e_Gene`
        // xref; plus ORF string if `orf == true`.
        let mut pref_val: Option<&Value> = None;
        let mut gref_val: Option<&Value> = None;
        if let Some(xrefs) = feat
            .member(member::seq_feat::XREF.index())
            .and_then(as_list)
        {
            for xr in xrefs {
                if let Some((xc, xv)) = xr
                    .member(member::seqfeatxref::DATA.index())
                    .and_then(as_choice)
                {
                    if xc == member::seqfeatdata::PROT.index() {
                        pref_val = Some(xv);
                    } else if xc == member::seqfeatdata::GENE.index() {
                        gref_val = Some(xv);
                    }
                }
            }
        }
        if let Some(pv) = pref_val {
            tlabel = compute_prot_ref_label(pv);
        } else {
            if let Some(gv) = gref_val {
                tlabel = compute_gene_ref_label(gv);
            }
            if matches!(
                fval.member(member::cdregion::ORF.index()),
                Some(Value::Bool(true))
            ) {
                tlabel.extend_from_slice(b"open reading frame: ");
                let frame = match fval.member(member::cdregion::FRAME.index()) {
                    Some(Value::Enum(fr)) => *fr,
                    _ => 0,
                };
                match frame {
                    1 => tlabel.extend_from_slice(b"frame 1; "),
                    2 => tlabel.extend_from_slice(b"frame 2; "),
                    3 => tlabel.extend_from_slice(b"frame 3; "),
                    _ => tlabel.extend_from_slice(b"frame not set; "),
                }
                match loc.strand_free() {
                    1 => tlabel.extend_from_slice(b"positive strand"),
                    2 => tlabel.extend_from_slice(b"negative strand"),
                    3 => tlabel.extend_from_slice(b"both strands"),
                    4 => tlabel.extend_from_slice(b"both strands (reverse)"),
                    _ => tlabel.extend_from_slice(b"strand unknown"),
                }
            }
        }
    } else if fchoice == member::seqfeatdata::PROT.index() {
        tlabel = compute_prot_ref_label(fval);
    } else if fchoice == member::seqfeatdata::RNA.index() {
        tlabel = compute_rna_content_label(fval, type_label, quals, comment);
    } else if fchoice == member::seqfeatdata::IMP.index() {
        if let Some(imp_label) = compute_imp_content_label(subtype, type_label, quals, comment) {
            tlabel = imp_label;
        }
    } else if fchoice == member::seqfeatdata::REGION.index() {
        if let Value::Str(reg) = fval {
            if contains_bytes(reg, b"Domain") {
                if let Some(c) = comment {
                    tlabel = c.to_vec();
                } else {
                    tlabel = reg.clone();
                }
            } else {
                tlabel = reg.clone();
            }
        }
    } else if fchoice == member::seqfeatdata::COMMENT.index() {
        if let Some(c) = comment {
            tlabel = c.to_vec();
        }
    } else if fchoice == member::seqfeatdata::BIOSRC.index() {
        if let Some(org) = fval.member(member::biosource::ORG.index()) {
            if let Some(Value::Str(t)) = org.member(member::org_ref::TAXNAME.index()) {
                tlabel = t.clone();
            }
        }
    } else if fchoice == member::seqfeatdata::NON_STD_RESIDUE.index()
        || fchoice == member::seqfeatdata::HET.index()
    {
        if let Value::Str(s) = fval {
            tlabel = s.clone();
        }
    } else if fchoice == member::seqfeatdata::USER.index() {
        if let Some(Value::Str(c)) = fval.member(member::user_object::CLASS.index()) {
            tlabel = c.clone();
        } else if let Some(s) = fval
            .member(member::user_object::TYPE.index())
            .and_then(obj_id_str)
        {
            tlabel = s.to_vec();
        }
    }

    if !tlabel.is_empty() {
        return tlabel;
    }

    // Fallback: quals, then comment (`feature.cpp:717-736`).
    if !quals.is_empty() {
        let mut prefix: &[u8] = b"/";
        for (k, v) in quals {
            tlabel.extend_from_slice(prefix);
            tlabel.extend_from_slice(k);
            prefix = b" /";
            if !v.is_empty() {
                tlabel.push(b'=');
                tlabel.extend_from_slice(v);
            }
        }
    }
    if let Some(c) = comment {
        if tlabel.is_empty() {
            tlabel.extend_from_slice(c);
        } else {
            tlabel.extend_from_slice(b"; ");
            tlabel.extend_from_slice(c);
        }
    }
    tlabel
}

/// `s_GetRnaRefLabel` for `fFGL_Content`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:251-403
fn compute_rna_content_label(
    rna: &Value,
    type_label: &[u8],
    quals: &[(Vec<u8>, Vec<u8>)],
    comment: Option<&[u8]>,
) -> Vec<u8> {
    let from_comment = || -> Vec<u8> {
        if let Some(c) = comment {
            if !c.is_empty() {
                return c.to_vec();
            }
        }
        type_label.to_vec()
    };

    let Some((ec, ev)) = rna.member(member::rna_ref::EXT.index()).and_then(as_choice) else {
        return from_comment();
    };
    if ec == member::rna_ref::ext::NAME.index() {
        let mut tmp = match ev {
            Value::Str(s) => s.clone(),
            _ => Vec::new(),
        };
        if matches!(tmp.as_slice(), b"ncRNA" | b"tmRNA" | b"misc_RNA") {
            if let Some((_, v)) = quals.iter().find(|(k, _)| k == b"product") {
                tmp = v.clone();
            }
        }
        if !tmp.is_empty() && !type_label.is_empty() && !contains_bytes(&tmp, type_label) {
            let mut out = Vec::with_capacity(type_label.len() + 1 + tmp.len());
            out.extend_from_slice(type_label);
            out.push(b'-');
            out.extend_from_slice(&tmp);
            out
        } else if !tmp.is_empty() {
            tmp
        } else {
            type_label.to_vec()
        }
    } else if ec == member::rna_ref::ext::TRNA.index() {
        let Some((ac, Value::Int(aa))) =
            ev.member(member::trna_ext::AA.index()).and_then(as_choice)
        else {
            return from_comment();
        };
        let aa_i32 = i32::try_from(*aa).unwrap_or(0);
        let prod = if ac == member::trna_ext::aa::NCBIEAA.index()
            || ac == member::trna_ext::aa::IUPACAA.index()
        {
            trna_aa_product(aa_i32)
        } else {
            b""
        };
        let three = prod.strip_prefix(b"tRNA-").unwrap_or(prod);
        if three.is_empty() {
            from_comment()
        } else {
            let mut out = Vec::with_capacity(type_label.len() + 1 + three.len());
            out.extend_from_slice(type_label);
            out.push(b'-');
            out.extend_from_slice(three);
            out
        }
    } else if ec == member::rna_ref::ext::GEN.index() {
        if let Some(Value::Str(p)) = ev.member(member::rna_gen::PRODUCT.index()) {
            p.clone()
        } else if let Some(Value::Str(c)) = ev.member(member::rna_gen::CLASS.index()) {
            c.clone()
        } else {
            from_comment()
        }
    } else {
        from_comment()
    }
}

/// `s_GetImpLabel` for `fFGL_Content`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:429-558
fn compute_imp_content_label(
    subtype: u8,
    type_label: &[u8],
    quals: &[(Vec<u8>, Vec<u8>)],
    comment: Option<&[u8]>,
) -> Option<Vec<u8>> {
    use feat_subtype as fs;
    if subtype == fs::IMP_CDS {
        return Some(b"[CDS]".to_vec());
    }
    if matches!(subtype, fs::REPEAT_UNIT | fs::REPEAT_REGION) {
        if let Some((_, v)) = quals
            .iter()
            .find(|(k, _)| k.eq_ignore_ascii_case(b"rpt_family"))
        {
            return Some(v.clone());
        }
        return Some(type_label.to_vec());
    }
    if subtype == fs::STS {
        if let Some((_, v)) = quals
            .iter()
            .find(|(k, _)| k.eq_ignore_ascii_case(b"standard_name"))
        {
            return Some(v.clone());
        }
        if let Some(c) = comment {
            let end = c.iter().position(|&b| b == b';').unwrap_or(c.len());
            return Some(c[..end].to_vec());
        }
        return Some(type_label.to_vec());
    }
    if subtype != fs::MISC_FEATURE
        && subtype != fs::VARIATION
        && subtype != fs::SITE_REF
        && !quals.is_empty()
    {
        let mut std_name: Option<&[u8]> = None;
        let mut func: Option<&[u8]> = None;
        let mut num: Option<&[u8]> = None;
        let mut other: Option<&[u8]> = None;
        for (k, v) in quals {
            if other.is_none() && !v.is_empty() {
                other = Some(v.as_slice());
            }
            if std_name.is_none() && k.eq_ignore_ascii_case(b"standard_name") {
                std_name = Some(v.as_slice());
                break;
            }
            if func.is_none() && k.eq_ignore_ascii_case(b"function") {
                func = Some(v.as_slice());
            }
            if num.is_none() && k.eq_ignore_ascii_case(b"number") {
                num = Some(v.as_slice());
            }
        }
        for v in [std_name, func, num, other].into_iter().flatten() {
            if !v.is_empty() {
                return Some(v.to_vec());
            }
        }
        return Some(type_label.to_vec());
    }
    None
}

fn first_loc_id_fasta(loc: &Value) -> Option<Vec<u8>> {
    let (c, inner) = as_choice(loc)?;
    let id_val = if c == member::seq_loc::WHOLE.index() || c == member::seq_loc::EMPTY.index() {
        Some(inner)
    } else if c == member::seq_loc::INT.index() {
        inner.member(member::seq_interval::ID.index())
    } else if c == member::seq_loc::PNT.index() {
        inner.member(member::seq_point::ID.index())
    } else if c == member::seq_loc::PACKED_PNT.index() {
        inner.member(member::packed_seqpnt::ID.index())
    } else if c == member::seq_loc::PACKED_INT.index() {
        as_list(inner)
            .and_then(|l| l.first())
            .and_then(|iv| iv.member(member::seq_interval::ID.index()))
    } else if c == member::seq_loc::MIX.index() || c == member::seq_loc::EQUIV.index() {
        return as_list(inner)?.iter().find_map(first_loc_id_fasta);
    } else if c == member::seq_loc::BOND.index() {
        inner
            .member(member::seq_bond::A.index())
            .and_then(|a| a.member(member::seq_point::ID.index()))
    } else {
        None
    }?;
    let parsed = value_to_seq_id(id_val)?;
    let mut out = Vec::new();
    label::fasta(parsed, &mut out);
    Some(out)
}

/// Extracts `RawAutoDefLoc` with exact `Int-fuzz` partialness (`eLim_lt` and `eLim_gt`) and
/// biological 5'/3' partial flags.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_interval.cpp:62-97
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc_mix.cpp:133-147
fn extract_raw_autodef_loc(loc: &Value, interner: &mut SeqIdInterner) -> RawAutoDefLoc {
    let mut out = RawAutoDefLoc::default();
    let Some((top_c, _)) = as_choice(loc) else {
        out.is_null = true;
        return out;
    };
    if top_c == member::seq_loc::NULL.index() {
        // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:3222-3277
        out.is_null = true;
        out.partial5 = true;
        out.partial3 = true;
        return out;
    }
    collect_raw_loc_intervals(loc, interner, &mut out.intervals, &mut out.embeddings);
    out.partial5 = loc_is_partial_start_bio(loc);
    out.partial3 = loc_is_partial_stop_bio(loc);
    out
}

fn fuzz_is_lim(fuzz: Option<&Value>, target: i32) -> bool {
    matches!(
        fuzz.and_then(as_choice),
        Some((c, Value::Enum(lim))) if c == member::int_fuzz::LIM.index() && *lim == target
    )
}

fn loc_is_partial_start_bio(loc: &Value) -> bool {
    const LIM_GT: i32 = 1;
    const LIM_LT: i32 = 2;
    let Some((c, inner)) = as_choice(loc) else {
        return false;
    };
    // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:3222-3248
    // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc_mix.cpp:133-139
    // NCBI reference (598d8ae6): c++/src/objects/seqloc/Packed_seqpnt.cpp:65-71
    if c == member::seq_loc::NULL.index() {
        true
    } else if c == member::seq_loc::INT.index() {
        let strand = match inner.member(member::seq_interval::STRAND.index()) {
            Some(Value::Enum(s)) => *s,
            _ => 0,
        };
        if is_reverse_strand(strand) {
            fuzz_is_lim(inner.member(member::seq_interval::FUZZ_TO.index()), LIM_GT)
        } else {
            fuzz_is_lim(
                inner.member(member::seq_interval::FUZZ_FROM.index()),
                LIM_LT,
            )
        }
    } else if c == member::seq_loc::PNT.index() {
        let strand = match inner.member(member::seq_point::STRAND.index()) {
            Some(Value::Enum(s)) => *s,
            _ => 0,
        };
        let target = if is_reverse_strand(strand) {
            LIM_GT
        } else {
            LIM_LT
        };
        fuzz_is_lim(inner.member(member::seq_point::FUZZ.index()), target)
    } else if c == member::seq_loc::PACKED_INT.index() {
        as_list(inner).and_then(|l| l.first()).is_some_and(|iv| {
            let strand = match iv.member(member::seq_interval::STRAND.index()) {
                Some(Value::Enum(s)) => *s,
                _ => 0,
            };
            if is_reverse_strand(strand) {
                fuzz_is_lim(iv.member(member::seq_interval::FUZZ_TO.index()), LIM_GT)
            } else {
                fuzz_is_lim(iv.member(member::seq_interval::FUZZ_FROM.index()), LIM_LT)
            }
        })
    } else if c == member::seq_loc::PACKED_PNT.index() {
        let strand = match inner.member(member::packed_seqpnt::STRAND.index()) {
            Some(Value::Enum(s)) => *s,
            _ => 0,
        };
        let target = if is_reverse_strand(strand) {
            LIM_GT
        } else {
            LIM_LT
        };
        fuzz_is_lim(inner.member(member::packed_seqpnt::FUZZ.index()), target)
    } else if c == member::seq_loc::MIX.index() {
        as_list(inner)
            .and_then(|l| l.first())
            .is_some_and(loc_is_partial_start_bio)
    } else {
        false
    }
}

fn loc_is_partial_stop_bio(loc: &Value) -> bool {
    const LIM_GT: i32 = 1;
    const LIM_LT: i32 = 2;
    let Some((c, inner)) = as_choice(loc) else {
        return false;
    };
    // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:3251-3277
    // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc_mix.cpp:141-147
    // NCBI reference (598d8ae6): c++/src/objects/seqloc/Packed_seqpnt.cpp:73-79
    if c == member::seq_loc::NULL.index() {
        true
    } else if c == member::seq_loc::INT.index() {
        let strand = match inner.member(member::seq_interval::STRAND.index()) {
            Some(Value::Enum(s)) => *s,
            _ => 0,
        };
        if is_reverse_strand(strand) {
            fuzz_is_lim(
                inner.member(member::seq_interval::FUZZ_FROM.index()),
                LIM_LT,
            )
        } else {
            fuzz_is_lim(inner.member(member::seq_interval::FUZZ_TO.index()), LIM_GT)
        }
    } else if c == member::seq_loc::PNT.index() {
        let strand = match inner.member(member::seq_point::STRAND.index()) {
            Some(Value::Enum(s)) => *s,
            _ => 0,
        };
        let target = if is_reverse_strand(strand) {
            LIM_LT
        } else {
            LIM_GT
        };
        fuzz_is_lim(inner.member(member::seq_point::FUZZ.index()), target)
    } else if c == member::seq_loc::PACKED_INT.index() {
        as_list(inner).and_then(|l| l.last()).is_some_and(|iv| {
            let strand = match iv.member(member::seq_interval::STRAND.index()) {
                Some(Value::Enum(s)) => *s,
                _ => 0,
            };
            if is_reverse_strand(strand) {
                fuzz_is_lim(iv.member(member::seq_interval::FUZZ_FROM.index()), LIM_LT)
            } else {
                fuzz_is_lim(iv.member(member::seq_interval::FUZZ_TO.index()), LIM_GT)
            }
        })
    } else if c == member::seq_loc::PACKED_PNT.index() {
        let strand = match inner.member(member::packed_seqpnt::STRAND.index()) {
            Some(Value::Enum(s)) => *s,
            _ => 0,
        };
        let target = if is_reverse_strand(strand) {
            LIM_LT
        } else {
            LIM_GT
        };
        fuzz_is_lim(inner.member(member::packed_seqpnt::FUZZ.index()), target)
    } else if c == member::seq_loc::MIX.index() {
        as_list(inner)
            .and_then(|l| l.last())
            .is_some_and(loc_is_partial_stop_bio)
    } else {
        false
    }
}

fn extract_loc_fuzz(val: Option<&Value>) -> Option<LocFuzz> {
    let (c, inner) = val.and_then(as_choice)?;
    if c == member::int_fuzz::P_M.index() {
        match inner {
            Value::Int(n) => Some(LocFuzz::Pm(*n)),
            _ => None,
        }
    } else if c == member::int_fuzz::RANGE.index() {
        let max = match inner.member(member::int_fuzz::range::MAX.index()) {
            Some(Value::Int(n)) => *n,
            _ => 0,
        };
        let min = match inner.member(member::int_fuzz::range::MIN.index()) {
            Some(Value::Int(n)) => *n,
            _ => 0,
        };
        Some(LocFuzz::Range { max, min })
    } else if c == member::int_fuzz::PCT.index() {
        match inner {
            Value::Int(n) => Some(LocFuzz::Pct(*n)),
            _ => None,
        }
    } else if c == member::int_fuzz::LIM.index() {
        match inner {
            Value::Enum(v) => Some(LocFuzz::Lim(*v)),
            _ => None,
        }
    } else if c == member::int_fuzz::ALT.index() {
        let mut list = Vec::new();
        for_each_packed_point(inner, |n| list.push(n));
        Some(LocFuzz::Alt(list))
    } else {
        None
    }
}

fn member_u32(val: &Value, idx: usize) -> u32 {
    match val.member(idx) {
        Some(Value::Int(n)) => u32::try_from(*n).unwrap_or(0),
        _ => 0,
    }
}

fn extract_raw_seq_interval(iv: &Value, interner: &mut SeqIdInterner) -> RawLocInterval {
    let from = member_u32(iv, member::seq_interval::FROM.index());
    let to = member_u32(iv, member::seq_interval::TO.index());
    let strand = match iv.member(member::seq_interval::STRAND.index()) {
        Some(Value::Enum(s)) => *s,
        _ => 0,
    };
    let id = iv
        .member(member::seq_interval::ID.index())
        .and_then(value_to_seq_id)
        .map(|sid| interner.intern(sid));
    let fuzz_from = extract_loc_fuzz(iv.member(member::seq_interval::FUZZ_FROM.index()));
    let fuzz_to = extract_loc_fuzz(iv.member(member::seq_interval::FUZZ_TO.index()));
    RawLocInterval {
        id,
        from,
        to,
        is_whole: false,
        strand,
        fuzz_from,
        fuzz_to,
    }
}

fn collect_raw_loc_intervals(
    loc: &Value,
    interner: &mut SeqIdInterner,
    out: &mut Vec<RawLocInterval>,
    embeddings: &mut Vec<RawEmbeddingLoc>,
) {
    let Some((c, inner)) = as_choice(loc) else {
        return;
    };
    // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:1464-1525
    if c == member::seq_loc::WHOLE.index() {
        let id = value_to_seq_id(inner).map(|sid| interner.intern(sid));
        out.push(RawLocInterval {
            id,
            from: 0,
            to: 0,
            is_whole: true,
            strand: 0,
            fuzz_from: None,
            fuzz_to: None,
        });
        embeddings.push(RawEmbeddingLoc::Whole { id });
    } else if c == member::seq_loc::INT.index() {
        let raw_iv = extract_raw_seq_interval(inner, interner);
        embeddings.push(RawEmbeddingLoc::Int(raw_iv.clone()));
        out.push(raw_iv);
    } else if c == member::seq_loc::PACKED_INT.index() {
        if let Some(ivs) = as_list(inner) {
            let mut packed = Vec::with_capacity(ivs.len());
            for iv in ivs {
                let raw_iv = extract_raw_seq_interval(iv, interner);
                packed.push(raw_iv.clone());
                out.push(raw_iv);
            }
            if !packed.is_empty() {
                embeddings.push(RawEmbeddingLoc::PackedInt(packed));
            }
        }
    } else if c == member::seq_loc::PNT.index() {
        let p = match inner.member(member::seq_point::POINT.index()) {
            Some(Value::Int(n)) => u32::try_from(*n).unwrap_or(0),
            _ => 0,
        };
        let strand = match inner.member(member::seq_point::STRAND.index()) {
            Some(Value::Enum(s)) => *s,
            _ => 0,
        };
        let id = inner
            .member(member::seq_point::ID.index())
            .and_then(value_to_seq_id)
            .map(|sid| interner.intern(sid));
        let fuzz = extract_loc_fuzz(inner.member(member::seq_point::FUZZ.index()));
        out.push(RawLocInterval {
            id,
            from: p,
            to: p,
            is_whole: false,
            strand,
            fuzz_from: fuzz.clone(),
            fuzz_to: fuzz.clone(),
        });
        embeddings.push(RawEmbeddingLoc::Pnt {
            id,
            point: p,
            strand,
            fuzz,
        });
    } else if c == member::seq_loc::PACKED_PNT.index() {
        let strand = match inner.member(member::packed_seqpnt::STRAND.index()) {
            Some(Value::Enum(s)) => *s,
            _ => 0,
        };
        let id = inner
            .member(member::packed_seqpnt::ID.index())
            .and_then(value_to_seq_id)
            .map(|sid| interner.intern(sid));
        let fuzz = extract_loc_fuzz(inner.member(member::packed_seqpnt::FUZZ.index()));
        if let Some(pts) = inner.member(member::packed_seqpnt::POINTS.index()) {
            let mut points = Vec::new();
            for_each_packed_point(pts, |n| {
                let p = u32::try_from(n).unwrap_or(0);
                points.push(p);
                out.push(RawLocInterval {
                    id,
                    from: p,
                    to: p,
                    is_whole: false,
                    strand,
                    fuzz_from: fuzz.clone(),
                    fuzz_to: fuzz.clone(),
                });
            });
            if !points.is_empty() {
                embeddings.push(RawEmbeddingLoc::PackedPnt {
                    id,
                    points,
                    strand,
                    fuzz,
                });
            }
        }
    } else if c == member::seq_loc::MIX.index() || c == member::seq_loc::EQUIV.index() {
        if let Some(items) = as_list(inner) {
            for item in items {
                collect_raw_loc_intervals(item, interner, out, embeddings);
            }
        }
    } else if c == member::seq_loc::BOND.index() {
        for m in [member::seq_bond::A.index(), member::seq_bond::B.index()] {
            if let Some(pt) = inner.member(m) {
                let p = match pt.member(member::seq_point::POINT.index()) {
                    Some(Value::Int(n)) => u32::try_from(*n).unwrap_or(0),
                    _ => 0,
                };
                let strand = match pt.member(member::seq_point::STRAND.index()) {
                    Some(Value::Enum(s)) => *s,
                    _ => 0,
                };
                let id = pt
                    .member(member::seq_point::ID.index())
                    .and_then(value_to_seq_id)
                    .map(|sid| interner.intern(sid));
                let fuzz = extract_loc_fuzz(pt.member(member::seq_point::FUZZ.index()));
                out.push(RawLocInterval {
                    id,
                    from: p,
                    to: p,
                    is_whole: false,
                    strand,
                    fuzz_from: fuzz.clone(),
                    fuzz_to: fuzz.clone(),
                });
                embeddings.push(RawEmbeddingLoc::Pnt {
                    id,
                    point: p,
                    strand,
                    fuzz,
                });
            }
        }
    }
}
