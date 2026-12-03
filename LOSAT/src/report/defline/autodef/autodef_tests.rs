//! Unit tests for `report::defline::autodef`.
//!
//! NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:319-1402

use super::clause_base::{get_misc_rna_elements, get_trna_intergenic_spacer_clause_phrases};
use super::feature_label::{feat_subtype, trna_aa_product};
use super::loc::{
    compare_seq_locs, merge_sorted_locs, share_interval, AutoDefInterval, AutoDefLoc, EmbeddingInt,
    EmbeddingLoc, LocCompare, LocFuzz, FUZZ_LIM_LT, STRAND_MINUS, STRAND_PLUS, STRAND_UNKNOWN,
};
use super::mod_combo::{omod, subsrc, AutoDefModifierCombo};
use super::options::{AutoDefOptions, FeatureListType, HivRule, MiscFeatRule};
use super::{
    generate_autodef_title, AutoDefBioSource, AutoDefBioseqInput, AutoDefError, AutoDefFeature,
    AutoDefGeneRef, AutoDefUserData, AutoDefUserField, AutoDefUserObject, UserFieldLabel,
};
use crate::report::defline::flags::{genome, mol_info};

fn str_field(label: &[u8], val: &[u8]) -> AutoDefUserField {
    AutoDefUserField {
        label: UserFieldLabel::Str(label.to_vec()),
        data: AutoDefUserData::Str(val.to_vec()),
    }
}

fn bool_field(label: &[u8], val: bool) -> AutoDefUserField {
    AutoDefUserField {
        label: UserFieldLabel::Str(label.to_vec()),
        data: AutoDefUserData::Bool(val),
    }
}

fn strs_field(label: &[u8], vals: &[&[u8]]) -> AutoDefUserField {
    AutoDefUserField {
        label: UserFieldLabel::Str(label.to_vec()),
        data: AutoDefUserData::Strs(vals.iter().map(|v| v.to_vec()).collect()),
    }
}

fn fields_field(label: &[u8], fields: Vec<AutoDefUserField>) -> AutoDefUserField {
    AutoDefUserField {
        label: UserFieldLabel::Str(label.to_vec()),
        data: AutoDefUserData::Fields(fields),
    }
}

fn single_loc(from: u32, to: u32, minus: bool, p5: bool, p3: bool) -> AutoDefLoc {
    let mut loc = AutoDefLoc::single(0, from, to, if minus { 2 } else { 1 });
    loc.partial5 = p5;
    loc.partial3 = p3;
    loc
}

fn make_base_input(
    taxname: &[u8],
    bio_len: u32,
    opt_fields: Vec<AutoDefUserField>,
) -> AutoDefBioseqInput {
    AutoDefBioseqInput {
        bio_key: 0,
        bio_len,
        options_user: AutoDefUserObject {
            type_str: b"AutodefOptions".to_vec(),
            fields: opt_fields,
        },
        first_source: Some(AutoDefBioSource {
            has_taxname: true,
            taxname: taxname.to_vec(),
            ..AutoDefBioSource::default()
        }),
        ..AutoDefBioseqInput::default()
    }
}

#[test]
fn options_parses_all_core_flags_and_aliases() {
    let uo = AutoDefUserObject {
        type_str: b"AutodefOptions".to_vec(),
        fields: vec![
            str_field(b"FeatureListType", b"Complete Genome"),
            str_field(b"MiscFeatRule", b"Delete"),
            str_field(b"HIVRule", b"PreferClone"),
            bool_field(b"UseLabels", true),
            bool_field(b"KeepPromoters", true),
            bool_field(b"KeepExons", true),
            bool_field(b"KeepIntrons", true),
            fields_field(
                b"ModifierList",
                vec![
                    strs_field(b"SubSources", &[b"clone"]),
                    strs_field(b"OrgMods", &[b"strain"]),
                ],
            ),
        ],
    };
    let opts = AutoDefOptions::init_from_user_object(&uo).unwrap();
    assert_eq!(opts.feature_list_type, FeatureListType::CompleteGenome);
    assert_eq!(opts.misc_feat_rule, MiscFeatRule::Delete);
    assert_eq!(opts.hiv_rule, HivRule::PreferClone);
    assert!(opts.use_labels);
    assert!(opts.keep_regulatory_features);
    assert!(opts.keep_exons);
    assert!(opts.keep_introns);
    assert!(opts.subsources.contains(&subsrc::CLONE));
    assert!(opts.orgmods.contains(&omod::STRAIN));
}

#[test]
fn options_rejects_integer_field_label_like_ncbi() {
    let uo = AutoDefUserObject {
        type_str: b"AutodefOptions".to_vec(),
        fields: vec![AutoDefUserField {
            label: UserFieldLabel::Id,
            data: AutoDefUserData::Bool(true),
        }],
    };
    assert_eq!(
        AutoDefOptions::init_from_user_object(&uo),
        Err(AutoDefError::ObjectIdNotStr)
    );
}

#[test]
fn mod_combo_hiv_and_influenza_and_modifiers() {
    let opts = AutoDefOptions {
        hiv_rule: HivRule::PreferClone,
        use_labels: true,
        ..AutoDefOptions::default()
    };
    let combo = AutoDefModifierCombo::from_options(&opts);
    let hiv = AutoDefBioSource {
        has_taxname: true,
        taxname: b"Human immunodeficiency virus 1".to_vec(),
        subsources: vec![
            (subsrc::CLONE, b"c1".to_vec()),
            (subsrc::COUNTRY, b"USA".to_vec()),
        ],
        orgmods: vec![(omod::ISOLATE, b"iso9".to_vec())],
        ..AutoDefBioSource::default()
    };
    assert_eq!(
        combo.get_source_description_string(&hiv).unwrap(),
        b"HIV-1 clone c1 from USA"
    );

    let flu = AutoDefBioSource {
        has_taxname: true,
        taxname: b"Influenza A virus (A/WSN/1933(H1N1))".to_vec(),
        subsources: vec![(subsrc::SEGMENT, b"4".to_vec())],
        ..AutoDefBioSource::default()
    };
    let flu_combo = AutoDefModifierCombo::from_options(&AutoDefOptions::default());
    assert_eq!(
        flu_combo.get_source_description_string(&flu).unwrap(),
        b"Influenza A virus segment 4"
    );
}

#[test]
fn generate_complete_genome_and_cds_clauses() {
    let mut inp = make_base_input(
        b"Escherichia coli",
        1000,
        vec![str_field(b"FeatureListType", b"Complete Genome")],
    );
    inp.first_source.as_mut().unwrap().genome = Some(genome::MITOCHONDRION);
    assert_eq!(
        generate_autodef_title(&inp).unwrap(),
        b"Escherichia coli mitochondrion, complete genome."
    );

    let mut cds_inp = make_base_input(b"Escherichia coli", 600, Vec::new());
    let gene = AutoDefFeature {
        subtype: feat_subtype::GENE,
        mapped_loc: single_loc(0, 599, false, false, false),
        gene: Some(AutoDefGeneRef {
            locus: Some(b"lacZ".to_vec()),
            ..AutoDefGeneRef::default()
        }),
        content_label: b"lacZ".to_vec(),
        type_label: b"Gene".to_vec(),
        ..AutoDefFeature::default()
    };
    let cds = AutoDefFeature {
        subtype: feat_subtype::CDREGION,
        mapped_loc: single_loc(0, 599, false, false, false),
        cds_prot_label: Some(b"beta-galactosidase".to_vec()),
        cds_best_prot_label: Some(b"beta-galactosidase".to_vec()),
        content_label: b"beta-galactosidase".to_vec(),
        type_label: b"CDS".to_vec(),
        gene_for_feature: gene.gene.clone(),
        ..AutoDefFeature::default()
    };
    cds_inp.own_feats = vec![gene.clone(), cds.clone()];
    cds_inp.master_feats = vec![gene, cds];
    assert_eq!(
        generate_autodef_title(&cds_inp).unwrap(),
        b"Escherichia coli beta-galactosidase (lacZ) gene, complete cds."
    );
}

#[test]
fn generate_empty_taxname_and_biomol_sequence() {
    let mut inp = make_base_input(b"", 300, vec![str_field(b"FeatureListType", b"Sequence")]);
    inp.molinfo_biomols = vec![mol_info::BIOMOL_MRNA];
    inp.first_molinfo_biomol = Some(mol_info::BIOMOL_MRNA);
    assert_eq!(generate_autodef_title(&inp).unwrap(), b" mRNA sequence.");
}

#[test]
fn pluralize_interval_matches_ncbi_typo() {
    let mut inp = make_base_input(
        b"Escherichia coli",
        500,
        vec![bool_field(b"KeepMobileElements", true)],
    );
    let mob1 = AutoDefFeature {
        subtype: feat_subtype::MOBILE_ELEMENT,
        mapped_loc: single_loc(0, 49, false, false, false),
        quals: vec![(b"mobile_element_type".to_vec(), b"transposon:Tn1".to_vec())],
        type_label: b"[mobile_element]".to_vec(),
        ..AutoDefFeature::default()
    };
    let gene1 = AutoDefFeature {
        subtype: feat_subtype::GENE,
        mapped_loc: single_loc(10, 39, false, false, false),
        gene: Some(AutoDefGeneRef {
            locus: Some(b"g1".to_vec()),
            ..AutoDefGeneRef::default()
        }),
        content_label: b"g1".to_vec(),
        type_label: b"Gene".to_vec(),
        ..AutoDefFeature::default()
    };
    let mob2 = AutoDefFeature {
        subtype: feat_subtype::MOBILE_ELEMENT,
        mapped_loc: single_loc(60, 109, false, false, false),
        quals: vec![(b"mobile_element_type".to_vec(), b"transposon:Tn2".to_vec())],
        type_label: b"[mobile_element]".to_vec(),
        ..AutoDefFeature::default()
    };
    let gene2 = AutoDefFeature {
        subtype: feat_subtype::GENE,
        mapped_loc: single_loc(70, 99, false, false, false),
        gene: Some(AutoDefGeneRef {
            locus: Some(b"g1".to_vec()),
            ..AutoDefGeneRef::default()
        }),
        content_label: b"g1".to_vec(),
        type_label: b"Gene".to_vec(),
        ..AutoDefFeature::default()
    };
    inp.own_feats = vec![mob1.clone(), gene1.clone(), mob2.clone(), gene2.clone()];
    inp.master_feats = vec![mob1, gene1, mob2, gene2];
    assert_eq!(
        generate_autodef_title(&inp).unwrap(),
        b"Escherichia coli transposons Tn1 and Tn2 s complete sequence."
    );
}

#[test]
fn loc_comparison_and_misc_rna_helpers() {
    let a = single_loc(10, 100, false, false, false);
    let b = single_loc(20, 80, false, false, false);
    assert_eq!(compare_seq_locs(&a, &b), LocCompare::Contains);
    assert_eq!(compare_seq_locs(&b, &a), LocCompare::Contained);
    assert_eq!(compare_seq_locs(&a, &a), LocCompare::Same);

    assert_eq!(trna_aa_product(i32::from(b'A')), b"tRNA-Ala");
    assert_eq!(trna_aa_product(i32::from(b'*')), b"tRNA-TERM");

    let elems = get_misc_rna_elements(b"internal transcribed spacer 1 and 5.8S ribosomal RNA");
    assert_eq!(elems.len(), 2);
    assert_eq!(elems[0], b"internal transcribed spacer 1");
    assert_eq!(elems[1], b"5.8S ribosomal RNA");

    let phrases = get_trna_intergenic_spacer_clause_phrases(b"tRNA-Leu-tRNA-Phe intergenic spacer");
    assert_eq!(
        phrases,
        vec![b"tRNA-Leu-tRNA-Phe intergenic spacer".to_vec()]
    );
}

#[test]
fn share_interval_checks_embedding_seq_loc_equality() {
    let mut plain = single_loc(10, 50, false, false, false);
    let mut with_fuzz = single_loc(10, 50, false, true, false);
    with_fuzz.intervals[0].fuzz_from = Some(LocFuzz::Lim(FUZZ_LIM_LT));
    with_fuzz.embeddings = vec![EmbeddingLoc::Int(EmbeddingInt {
        bio_key: 0,
        from: 10,
        to: 50,
        strand: STRAND_PLUS,
        fuzz_from: Some(LocFuzz::Lim(FUZZ_LIM_LT)),
        fuzz_to: None,
    })];
    assert!(!share_interval(&plain, &with_fuzz));

    let packed = AutoDefLoc {
        intervals: vec![
            AutoDefInterval {
                bio_key: 0,
                from: 10,
                to: 50,
                strand: STRAND_PLUS,
                fuzz_from: None,
                fuzz_to: None,
            },
            AutoDefInterval {
                bio_key: 0,
                from: 60,
                to: 80,
                strand: STRAND_PLUS,
                fuzz_from: None,
                fuzz_to: None,
            },
        ],
        embeddings: vec![EmbeddingLoc::PackedInt(vec![
            EmbeddingInt {
                bio_key: 0,
                from: 10,
                to: 50,
                strand: STRAND_PLUS,
                fuzz_from: None,
                fuzz_to: None,
            },
            EmbeddingInt {
                bio_key: 0,
                from: 60,
                to: 80,
                strand: STRAND_PLUS,
                fuzz_from: None,
                fuzz_to: None,
            },
        ])],
        partial5: false,
        partial3: false,
    };
    assert!(!share_interval(&plain, &packed));
    plain.embeddings = packed.embeddings.clone();
    assert!(share_interval(&plain, &packed));
}

#[test]
fn merge_sorted_locs_groups_by_reverse_and_keeps_len1_point() {
    let plus = AutoDefLoc::single(0, 20, 20, STRAND_UNKNOWN);
    let minus = AutoDefLoc::single(0, 5, 15, STRAND_MINUS);
    let merged = merge_sorted_locs(&[minus, plus], false, false);
    assert_eq!(merged.intervals.len(), 2);
    assert_eq!(merged.intervals[0].from, 20);
    assert_eq!(merged.intervals[0].to, 20);
    assert_eq!(merged.intervals[0].strand, STRAND_UNKNOWN);
    assert!(matches!(
        merged.embeddings[0],
        EmbeddingLoc::Pnt { point: 20, .. }
    ));
    assert_eq!(merged.intervals[1].from, 5);
    assert_eq!(merged.intervals[1].to, 15);
    assert_eq!(merged.intervals[1].strand, STRAND_MINUS);
}

#[test]
fn source_without_taxname_and_empty_modifier_and_first_biomol() {
    let combo = AutoDefModifierCombo::from_options(&AutoDefOptions {
        subsources: vec![subsrc::CLONE],
        ..AutoDefOptions::default()
    });
    let no_tax = AutoDefBioSource::default();
    assert_eq!(
        combo.get_source_description_string(&no_tax),
        Err(AutoDefError::TaxnameUnset)
    );

    let empty_mod = AutoDefBioSource {
        has_taxname: true,
        taxname: b"Homo sapiens".to_vec(),
        subsources: vec![(subsrc::CLONE, Vec::new())],
        ..AutoDefBioSource::default()
    };
    assert_eq!(
        combo.get_source_description_string(&empty_mod).unwrap(),
        b"Homo sapiens"
    );

    let mut inp = make_base_input(
        b"Homo sapiens",
        300,
        vec![str_field(b"FeatureListType", b"Sequence")],
    );
    inp.molinfo_biomols = vec![mol_info::BIOMOL_GENOMIC, mol_info::BIOMOL_MRNA];
    inp.first_molinfo_biomol = Some(mol_info::BIOMOL_GENOMIC);
    assert_eq!(
        generate_autodef_title(&inp).unwrap(),
        b"Homo sapiens genomic sequence."
    );
}

#[test]
fn pseudo_cds_blank_comment_and_pluralize_out_of_range() {
    let mut inp = make_base_input(b"Escherichia coli", 300, Vec::new());
    let cds = AutoDefFeature {
        subtype: feat_subtype::CDREGION,
        mapped_loc: single_loc(0, 299, false, false, false),
        pseudo: true,
        comment: Some(b"   ".to_vec()),
        cds_prot_label: Some(b"ignored".to_vec()),
        cds_best_prot_label: Some(b"ignored".to_vec()),
        type_label: b"CDS".to_vec(),
        ..AutoDefFeature::default()
    };
    inp.own_feats = vec![cds.clone()];
    inp.master_feats = vec![cds];
    assert_eq!(
        generate_autodef_title(&inp).unwrap(),
        b"Escherichia coli pseudogene, complete sequence."
    );

    let mut oor = make_base_input(
        b"Escherichia coli",
        500,
        vec![
            bool_field(b"KeepMobileElements", true),
            bool_field(b"KeepExons", true),
        ],
    );
    let make_feat =
        |subtype: u8, from: u32, to: u32, key: &[u8], val: &[u8], label: &[u8]| AutoDefFeature {
            subtype,
            mapped_loc: single_loc(from, to, false, false, false),
            quals: vec![(key.to_vec(), val.to_vec())],
            type_label: label.to_vec(),
            ..AutoDefFeature::default()
        };
    let feats = vec![
        make_feat(
            feat_subtype::MOBILE_ELEMENT,
            0,
            49,
            b"mobile_element_type",
            b"transposon:Tn1",
            b"[mobile_element]",
        ),
        make_feat(feat_subtype::EXON, 10, 39, b"number", b"gene", b"exon"),
        make_feat(
            feat_subtype::MOBILE_ELEMENT,
            60,
            109,
            b"mobile_element_type",
            b"transposon:Tn2",
            b"[mobile_element]",
        ),
        make_feat(feat_subtype::EXON, 70, 99, b"number", b"gene", b"exon"),
    ];
    oor.own_feats = feats.clone();
    oor.master_feats = feats;
    assert_eq!(
        generate_autodef_title(&oor),
        Err(AutoDefError::OutOfRange { pos: 10, size: 9 })
    );
}
