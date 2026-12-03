//! Feature subtype mappings, RNA product names, biomol names, and content labels for `CAutoDef`.
//!
//! NCBI reference (598d8ae6): c++/include/objects/seqfeat/SeqFeatData.hpp:128-239
//! NCBI reference (598d8ae6): c++/src/objects/seqfeat/SeqFeatData.cpp:76-520
//! NCBI reference (598d8ae6): c++/src/objects/seqfeat/RNA_ref.cpp:83-160
//! NCBI reference (598d8ae6): c++/src/objects/seq/MolInfo.cpp:92-128
//! NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:150-776

use crate::report::defline::flags::mol_info;

use super::AutoDefFeature;

/// NCBI `CSeqFeatData::ESubtype` values used by `CAutoDef` and `CAutoDefOptions`.
///
/// NCBI reference (598d8ae6): c++/include/objects/seqfeat/SeqFeatData.hpp:128-239
pub(crate) mod feat_subtype {
    pub(crate) const BAD: u8 = 0;
    pub(crate) const GENE: u8 = 1;
    pub(crate) const ORG: u8 = 2;
    pub(crate) const CDREGION: u8 = 3;
    pub(crate) const PROT: u8 = 4;
    pub(crate) const PREPROTEIN: u8 = 5;
    pub(crate) const MAT_PEPTIDE_AA: u8 = 6;
    pub(crate) const SIG_PEPTIDE_AA: u8 = 7;
    pub(crate) const TRANSIT_PEPTIDE_AA: u8 = 8;
    pub(crate) const PRE_RNA: u8 = 9;
    pub(crate) const MRNA: u8 = 10;
    pub(crate) const TRNA: u8 = 11;
    pub(crate) const RRNA: u8 = 12;
    pub(crate) const SNRNA: u8 = 13;
    pub(crate) const SCRNA: u8 = 14;
    pub(crate) const SNORNA: u8 = 15;
    pub(crate) const OTHER_RNA: u8 = 16;
    pub(crate) const PUB: u8 = 17;
    pub(crate) const SEQ: u8 = 18;
    pub(crate) const IMP: u8 = 19;
    pub(crate) const ALLELE: u8 = 20;
    pub(crate) const ATTENUATOR: u8 = 21;
    pub(crate) const C_REGION: u8 = 22;
    pub(crate) const CAAT_SIGNAL: u8 = 23;
    pub(crate) const IMP_CDS: u8 = 24;
    pub(crate) const CONFLICT: u8 = 25;
    pub(crate) const D_LOOP: u8 = 26;
    pub(crate) const D_SEGMENT: u8 = 27;
    pub(crate) const ENHANCER: u8 = 28;
    pub(crate) const EXON: u8 = 29;
    pub(crate) const GC_SIGNAL: u8 = 31;
    pub(crate) const IDNA: u8 = 32;
    pub(crate) const INTRON: u8 = 33;
    pub(crate) const J_SEGMENT: u8 = 34;
    pub(crate) const LTR: u8 = 35;
    pub(crate) const MAT_PEPTIDE: u8 = 36;
    pub(crate) const MISC_BINDING: u8 = 37;
    pub(crate) const MISC_DIFFERENCE: u8 = 38;
    pub(crate) const MISC_FEATURE: u8 = 39;
    pub(crate) const MISC_RECOMB: u8 = 40;
    pub(crate) const MISC_RNA: u8 = 41;
    pub(crate) const MISC_SIGNAL: u8 = 42;
    pub(crate) const MISC_STRUCTURE: u8 = 43;
    pub(crate) const MODIFIED_BASE: u8 = 44;
    pub(crate) const MUTATION: u8 = 45;
    pub(crate) const N_REGION: u8 = 46;
    pub(crate) const OLD_SEQUENCE: u8 = 47;
    pub(crate) const POLYA_SIGNAL: u8 = 48;
    pub(crate) const POLYA_SITE: u8 = 49;
    pub(crate) const PRECURSOR_RNA: u8 = 50;
    pub(crate) const PRIM_TRANSCRIPT: u8 = 51;
    pub(crate) const PRIMER_BIND: u8 = 52;
    pub(crate) const PROMOTER: u8 = 53;
    pub(crate) const PROTEIN_BIND: u8 = 54;
    pub(crate) const RBS: u8 = 55;
    pub(crate) const REPEAT_REGION: u8 = 56;
    pub(crate) const REPEAT_UNIT: u8 = 57;
    pub(crate) const REP_ORIGIN: u8 = 58;
    pub(crate) const S_REGION: u8 = 59;
    pub(crate) const SATELLITE: u8 = 60;
    pub(crate) const SIG_PEPTIDE: u8 = 61;
    pub(crate) const SOURCE: u8 = 62;
    pub(crate) const STEM_LOOP: u8 = 63;
    pub(crate) const STS: u8 = 64;
    pub(crate) const TATA_SIGNAL: u8 = 65;
    pub(crate) const TERMINATOR: u8 = 66;
    pub(crate) const TRANSIT_PEPTIDE: u8 = 67;
    pub(crate) const UNSURE: u8 = 68;
    pub(crate) const V_REGION: u8 = 69;
    pub(crate) const V_SEGMENT: u8 = 70;
    pub(crate) const VARIATION: u8 = 71;
    pub(crate) const VIRION: u8 = 72;
    pub(crate) const CLIP_3: u8 = 73;
    pub(crate) const UTR_3: u8 = 74;
    pub(crate) const CLIP_5: u8 = 75;
    pub(crate) const UTR_5: u8 = 76;
    pub(crate) const SIGNAL_10: u8 = 77;
    pub(crate) const SIGNAL_35: u8 = 78;
    pub(crate) const GAP: u8 = 79;
    pub(crate) const OPERON: u8 = 80;
    pub(crate) const ORI_T: u8 = 81;
    pub(crate) const SITE_REF: u8 = 82;
    pub(crate) const REGION: u8 = 83;
    pub(crate) const COMMENT: u8 = 84;
    pub(crate) const BOND: u8 = 85;
    pub(crate) const SITE: u8 = 86;
    pub(crate) const RSITE: u8 = 87;
    pub(crate) const USER: u8 = 88;
    pub(crate) const TXINIT: u8 = 89;
    pub(crate) const NUM: u8 = 90;
    pub(crate) const PSEC_STR: u8 = 91;
    pub(crate) const NON_STD_RESIDUE: u8 = 92;
    pub(crate) const HET: u8 = 93;
    pub(crate) const BIOSRC: u8 = 94;
    pub(crate) const NCRNA: u8 = 95;
    pub(crate) const TMRNA: u8 = 96;
    pub(crate) const CLONE: u8 = 97;
    pub(crate) const VARIATION_REF: u8 = 98;
    pub(crate) const MOBILE_ELEMENT: u8 = 99;
    pub(crate) const CENTROMERE: u8 = 100;
    pub(crate) const TELOMERE: u8 = 101;
    pub(crate) const ASSEMBLY_GAP: u8 = 102;
    pub(crate) const REGULATORY: u8 = 103;
    pub(crate) const PROPEPTIDE_NT: u8 = 104;
    pub(crate) const PROPEPTIDE_AA: u8 = 105;
    pub(crate) const ANY: u8 = 255;
}

/// Maps an import feature key string (exact case) to its `CSeqFeatData::ESubtype`.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/SeqFeatData.cpp:76-146,311-327
pub(crate) fn imp_key_to_subtype(key: &[u8]) -> u8 {
    use feat_subtype::*;
    match key {
        b"-10_signal" => SIGNAL_10,
        b"-35_signal" => SIGNAL_35,
        b"3'UTR" => UTR_3,
        b"3'clip" => CLIP_3,
        b"5'UTR" => UTR_5,
        b"5'clip" => CLIP_5,
        b"CAAT_signal" => CAAT_SIGNAL,
        b"C_region" => C_REGION,
        b"D-loop" => D_LOOP,
        b"D_segment" => D_SEGMENT,
        b"GC_signal" => GC_SIGNAL,
        b"Imp_CDS" => IMP_CDS,
        b"J_segment" => J_SEGMENT,
        b"LTR" => LTR,
        b"N_region" => N_REGION,
        b"RBS" => RBS,
        b"STS" => STS,
        b"S_region" => S_REGION,
        b"TATA_signal" => TATA_SIGNAL,
        b"V_region" => V_REGION,
        b"V_segment" => V_SEGMENT,
        b"allele" => ALLELE,
        b"assembly_gap" => ASSEMBLY_GAP,
        b"attenuator" => ATTENUATOR,
        b"centromere" => CENTROMERE,
        b"conflict" => CONFLICT,
        b"enhancer" => ENHANCER,
        b"exon" => EXON,
        b"gap" => GAP,
        b"iDNA" => IDNA,
        b"import" => IMP,
        b"intron" => INTRON,
        b"mat_peptide" => MAT_PEPTIDE,
        b"misc_RNA" => MISC_RNA,
        b"misc_binding" => MISC_BINDING,
        b"misc_difference" => MISC_DIFFERENCE,
        b"misc_feature" => MISC_FEATURE,
        b"misc_recomb" => MISC_RECOMB,
        b"misc_signal" => MISC_SIGNAL,
        b"misc_structure" => MISC_STRUCTURE,
        b"mobile_element" => MOBILE_ELEMENT,
        b"modified_base" => MODIFIED_BASE,
        b"mutation" => MUTATION,
        b"old_sequence" => OLD_SEQUENCE,
        b"operon" => OPERON,
        b"oriT" => ORI_T,
        b"polyA_signal" => POLYA_SIGNAL,
        b"polyA_site" => POLYA_SITE,
        b"precursor_RNA" => PRECURSOR_RNA,
        b"prim_transcript" => PRIM_TRANSCRIPT,
        b"primer_bind" => PRIMER_BIND,
        b"promoter" => PROMOTER,
        b"propeptide" => PROPEPTIDE_NT,
        b"protein_bind" => PROTEIN_BIND,
        b"regulatory" => REGULATORY,
        b"rep_origin" => REP_ORIGIN,
        b"repeat_region" => REPEAT_REGION,
        b"repeat_unit" => REPEAT_UNIT,
        b"satellite" => SATELLITE,
        b"sig_peptide" => SIG_PEPTIDE,
        b"site_ref" => SITE_REF,
        b"source" => SOURCE,
        b"stem_loop" => STEM_LOOP,
        b"telomere" => TELOMERE,
        b"terminator" => TERMINATOR,
        b"transit_peptide" => TRANSIT_PEPTIDE,
        b"unsure" => UNSURE,
        b"variation" => VARIATION,
        b"virion" => VIRION,
        _ => IMP,
    }
}

/// Maps a feature subtype name (case-insensitive) to `CSeqFeatData::ESubtype`.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/SeqFeatData.cpp:399-511
pub(crate) fn subtype_name_to_value(name: &[u8]) -> u8 {
    use feat_subtype::*;
    let lower: Vec<u8> = name.iter().map(u8::to_ascii_lowercase).collect();
    match lower.as_slice() {
        b"-10_signal" => SIGNAL_10,
        b"-35_signal" => SIGNAL_35,
        b"3'utr" => UTR_3,
        b"3'clip" => CLIP_3,
        b"5'utr" => UTR_5,
        b"5'clip" => CLIP_5,
        b"bond" => BOND,
        b"caat_signal" => CAAT_SIGNAL,
        b"cds" => CDREGION,
        b"c_region" => C_REGION,
        b"cit" | b"reference" => PUB,
        b"cloneref" => CLONE,
        b"comment" => COMMENT,
        b"d-loop" => D_LOOP,
        b"d_segment" => D_SEGMENT,
        b"gc_signal" => GC_SIGNAL,
        b"het" => HET,
        b"j_segment" => J_SEGMENT,
        b"ltr" => LTR,
        b"n_region" => N_REGION,
        b"nonstdres" => NON_STD_RESIDUE,
        b"num" => NUM,
        b"protein" => PROT,
        b"rbs" => RBS,
        b"region" => REGION,
        b"rsite" => RSITE,
        b"sts" => STS,
        b"s_region" => S_REGION,
        b"secstr" => PSEC_STR,
        b"site" => SITE,
        b"site-ref" => SITE_REF,
        b"src" | b"source" => BIOSRC,
        b"tata_signal" => TATA_SIGNAL,
        b"txinit" => TXINIT,
        b"user" => USER,
        b"v_region" => V_REGION,
        b"v_segment" => V_SEGMENT,
        b"variationref" => VARIATION_REF,
        b"xref" => SEQ,
        b"assembly_gap" => ASSEMBLY_GAP,
        b"attenuator" => ATTENUATOR,
        b"centromere" => CENTROMERE,
        b"conflict" => CONFLICT,
        b"enhancer" => ENHANCER,
        b"exon" => EXON,
        b"gap" => GAP,
        b"gene" => GENE,
        b"idna" => IDNA,
        b"intron" => INTRON,
        b"mrna" => MRNA,
        b"mat_peptide" => MAT_PEPTIDE_AA,
        b"mat_peptide_nt" => MAT_PEPTIDE,
        b"misc_rna" => OTHER_RNA,
        b"misc_binding" => MISC_BINDING,
        b"misc_difference" => MISC_DIFFERENCE,
        b"misc_feature" => MISC_FEATURE,
        b"misc_recomb" => MISC_RECOMB,
        b"misc_signal" => MISC_SIGNAL,
        b"misc_structure" => MISC_STRUCTURE,
        b"mobile_element" => MOBILE_ELEMENT,
        b"modified_base" => MODIFIED_BASE,
        b"ncrna" => NCRNA,
        b"old_sequence" => OLD_SEQUENCE,
        b"operon" => OPERON,
        b"orit" => ORI_T,
        b"polya_signal" => POLYA_SIGNAL,
        b"polya_site" => POLYA_SITE,
        b"precursor_rna" => PRE_RNA,
        b"prim_transcript" => PRIM_TRANSCRIPT,
        b"primer_bind" => PRIMER_BIND,
        b"promoter" => PROMOTER,
        b"propeptide" => PROPEPTIDE_AA,
        b"propeptide_nt" => PROPEPTIDE_NT,
        b"proprotein" => PREPROTEIN,
        b"protein_bind" => PROTEIN_BIND,
        b"rrna" => RRNA,
        b"regulatory" => REGULATORY,
        b"rep_origin" => REP_ORIGIN,
        b"repeat_region" => REPEAT_REGION,
        b"repeat_unit" => REPEAT_UNIT,
        b"satellite" => SATELLITE,
        b"scrna" => SCRNA,
        b"sig_peptide" => SIG_PEPTIDE_AA,
        b"sig_peptide_nt" => SIG_PEPTIDE,
        b"snrna" => SNRNA,
        b"snorna" => SNORNA,
        b"stem_loop" => STEM_LOOP,
        b"trna" => TRNA,
        b"telomere" => TELOMERE,
        b"terminator" => TERMINATOR,
        b"tmrna" => TMRNA,
        b"transit_peptide" => TRANSIT_PEPTIDE_AA,
        b"transit_peptide_nt" => TRANSIT_PEPTIDE,
        b"unsure" => UNSURE,
        b"variation" => VARIATION,
        b"virion" => VIRION,
        _ => BAD,
    }
}

/// `CMolInfo::GetBiomolName`: maps `CMolInfo::TBiomol` to NCBI's display name.
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/MolInfo.cpp:92-128
pub(crate) fn biomol_name(biomol: i32) -> &'static [u8] {
    match biomol {
        0 => b" ",
        mol_info::BIOMOL_GENOMIC => b"genomic",
        mol_info::BIOMOL_PRE_RNA => b"precursor RNA",
        mol_info::BIOMOL_MRNA => b"mRNA [cDNA]",
        mol_info::BIOMOL_RRNA => b"rRNA",
        mol_info::BIOMOL_TRNA => b"tRNA",
        mol_info::BIOMOL_SNRNA => b"snRNA",
        mol_info::BIOMOL_SCRNA => b"scRNA",
        8 => b"peptide",
        mol_info::BIOMOL_OTHER_GENETIC => b"other-genetic",
        10 => b"genomic mRNA",
        mol_info::BIOMOL_CRNA => b"cRNA",
        mol_info::BIOMOL_SNORNA => b"snoRNA",
        mol_info::BIOMOL_TRANSCRIBED_RNA => b"transcribed RNA",
        mol_info::BIOMOL_NCRNA => b"ncRNA",
        mol_info::BIOMOL_TMRNA => b"tmRNA",
        255 => b"other",
        _ => b"",
    }
}

/// Three-letter tRNA product names indexed by `aa - 64` (and index 27 for `'*'`).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/RNA_ref.cpp:83-128
const TRNA_LIST: [&[u8]; 28] = [
    b"tRNA-Gap",
    b"tRNA-Ala",
    b"tRNA-Asx",
    b"tRNA-Cys",
    b"tRNA-Asp",
    b"tRNA-Glu",
    b"tRNA-Phe",
    b"tRNA-Gly",
    b"tRNA-His",
    b"tRNA-Ile",
    b"tRNA-Xle",
    b"tRNA-Lys",
    b"tRNA-Leu",
    b"tRNA-Met",
    b"tRNA-Asn",
    b"tRNA-Pyl",
    b"tRNA-Pro",
    b"tRNA-Gln",
    b"tRNA-Arg",
    b"tRNA-Ser",
    b"tRNA-Thr",
    b"tRNA-Sec",
    b"tRNA-Val",
    b"tRNA-Trp",
    b"tRNA-OTHER",
    b"tRNA-Tyr",
    b"tRNA-Glx",
    b"tRNA-TERM",
];

/// `s_AaName` for `CRNA_ref::GetRnaProductName` (`ncbieaa` or `iupacaa` integer code).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/RNA_ref.cpp:114-143
pub(crate) fn trna_aa_product(aa: i32) -> &'static [u8] {
    let idx = if aa == i32::from(b'*') { 27 } else { aa - 64 };
    if idx > 0 && (idx as usize) < TRNA_LIST.len() {
        TRNA_LIST[idx as usize]
    } else {
        b""
    }
}

/// `CProt_ref::GetLabel` (first name, else desc, else first EC, else first activity, else dbtag).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Prot_ref.cpp:64-87
pub(crate) fn prot_ref_label(
    names: &[Vec<u8>],
    desc: Option<&[u8]>,
    first_ec: Option<&[u8]>,
    first_activity: Option<&[u8]>,
    first_db_label: Option<&[u8]>,
) -> Vec<u8> {
    if let Some(first) = names.first() {
        return first.clone();
    }
    if let Some(d) = desc {
        return d.to_vec();
    }
    if let Some(ec) = first_ec {
        return ec.to_vec();
    }
    if let Some(act) = first_activity {
        return act.to_vec();
    }
    if let Some(db) = first_db_label {
        return db.to_vec();
    }
    Vec::new()
}

/// `CGene_ref::GetLabel`.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Gene_ref.cpp:57-72
pub(crate) fn gene_ref_label(
    locus: Option<&[u8]>,
    desc: Option<&[u8]>,
    locus_tag: Option<&[u8]>,
    first_syn: Option<&[u8]>,
    first_db_label: Option<&[u8]>,
    maploc: Option<&[u8]>,
) -> Vec<u8> {
    if let Some(v) = locus {
        return v.to_vec();
    }
    if let Some(v) = desc {
        return v.to_vec();
    }
    if let Some(v) = locus_tag {
        return v.to_vec();
    }
    if let Some(v) = first_syn {
        return v.to_vec();
    }
    if let Some(v) = first_db_label {
        return v.to_vec();
    }
    if let Some(v) = maploc {
        return v.to_vec();
    }
    Vec::new()
}

/// Content label for a feature (`feature::GetLabel` with `fFGL_Content` and no scope).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:150-776
pub(crate) fn feature_content_label(feat: &AutoDefFeature) -> Vec<u8> {
    if !feat.content_label.is_empty() {
        return feat.content_label.clone();
    }
    // Fallback to the feature's type label when content label was empty (`GetLabel` line 773).
    feat.type_label.clone()
}
