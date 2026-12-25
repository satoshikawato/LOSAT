use super::*;
use crate::report::serial::asn_input::Utf8TagOnce;

fn read_all_bioseqs(
    input: &[u8],
    format: AsnFormat,
    skip_unver: bool,
) -> Result<Vec<AsnBioseq>, WriteDbError> {
    let mut cursor = std::io::Cursor::new(input);
    let mut stream = AsnStream::new(
        &mut cursor,
        format,
        crate::report::serial::asn_types::read::Built::starting(Names::BIOSEQ.start),
    );
    let mut utf8_once = Utf8TagOnce::default();
    let mut warn = |_: &[u8]| {};
    let mut out = Vec::new();
    while let Some(mut src) = stream.next_source(skip_unver, &mut warn, &mut utf8_once)? {
        while let Some(bio) = src.next_bioseq(&mut warn)? {
            out.push(bio);
        }
    }
    Ok(out)
}

fn read_text_ok(input: &[u8]) -> Vec<AsnBioseq> {
    read_all_bioseqs(input, AsnFormat::Text, false).expect("read")
}

fn read_text_err(input: &[u8]) -> WriteDbError {
    read_all_bioseqs(input, AsnFormat::Text, false).unwrap_err()
}

fn unwrap_ncbi_exception(err: WriteDbError) -> NcbiException {
    let WriteDbError::Exception(e) = err else {
        panic!("expected NcbiException, got {err:?}");
    };
    e
}

fn read_text_ncbi_what(input: &[u8]) -> String {
    let e = unwrap_ncbi_exception(read_text_err(input));
    String::from_utf8_lossy(&e.ncbi_what()).into_owned()
}

fn expect_delta_err_what(input: &[u8]) -> String {
    let mut bioseqs = read_text_ok(input);
    let e = unwrap_ncbi_exception(fix_asn_delta(&mut bioseqs[0]).unwrap_err());
    String::from_utf8_lossy(&e.what()).into_owned()
}

#[test]
fn seq_entry_and_bioseq_set_text_yield_bioseqs_in_order() {
    let input = b"\
Seq-entry ::= seq {
  id { local str \"s1\" },
  descr { title \"first\" },
  inst { repr raw, mol dna, length 4, seq-data iupacna \"ACGT\" }
}
Bioseq-set ::= {
  seq-set {
    seq {
      id { local str \"s2\" },
      descr { title \"second\" },
      inst { repr raw, mol dna, length 4, seq-data iupacna \"TGCA\" }
    }
  }
}
";
    let bioseqs = read_text_ok(input);
    assert_eq!(bioseqs.len(), 2);
    assert_eq!(bioseqs[0].first_id_fasta(), "lcl|s1");
    assert_eq!(bioseqs[0].title, b"first");
    assert_eq!(
        bioseqs[0].seq_data,
        Some(SeqData::Iupacna(b"ACGT".to_vec()))
    );
    assert_eq!(bioseqs[1].first_id_fasta(), "lcl|s2");
    assert_eq!(bioseqs[1].title, b"second");
    assert_eq!(
        bioseqs[1].seq_data,
        Some(SeqData::Iupacna(b"TGCA".to_vec()))
    );
}

#[test]
fn unverified_nuc_prot_and_bioseq_are_skipped_when_flag_enabled() {
    let input = b"\
Seq-entry ::= set {
  class nuc-prot,
  descr { user { type str \"Unverified\", data { } } },
  seq-set {
    seq {
      id { local str \"np1\" },
      descr { title \"u1\" },
      inst { repr raw, mol dna, length 4, seq-data iupacna \"CGTA\" }
    }
  }
}
Seq-entry ::= seq {
  id { local str \"ok1\" },
  descr { title \"good\" },
  inst { repr raw, mol dna, length 4, seq-data iupacna \"AAAA\" }
}
";
    let skipped = read_all_bioseqs(input, AsnFormat::Text, true).expect("skip");
    assert_eq!(skipped.len(), 1);
    assert_eq!(skipped[0].first_id_fasta(), "lcl|ok1");

    // Without skip_unver, Unverified title prefix is prepended by CDeflineGenerator (D3c-5).
    let kept = read_text_ok(input);
    assert_eq!(kept.len(), 2);
    assert_eq!(kept[0].title, b"UNVERIFIED: u1");
    assert_eq!(kept[1].title, b"good");
}

#[test]
fn autodef_generates_title_when_entered_and_bypasses_tls_and_refseq_contig() {
    let autodef_nucl = b"\
Seq-entry ::= seq {
  id { other { accession \"NZ_000001\" } },
  descr {
    source { org { taxname \"Escherichia coli\" } },
    user { type str \"AutodefOptions\", data { } }
  },
  inst { repr raw, mol dna, length 4, seq-data iupacna \"ACGT\" }
}
";
    let generated = read_text_ok(autodef_nucl);
    assert_eq!(generated.len(), 1);
    assert_eq!(generated[0].title, b"Escherichia coli sequence");

    // NT_ (refseq contig -> m_IsNZ) and tech targeted (m_IsTLS) bypass AutoDef in NCBI.
    let bypassed = b"\
Seq-entry ::= seq {
  id { other { accession \"NT_000001\" } },
  descr {
    source { org { taxname \"Homo sapiens\" } },
    user { type str \"AutodefOptions\", data { } }
  },
  inst { repr raw, mol dna, length 4, seq-data iupacna \"ACGT\" }
}
Seq-entry ::= seq {
  id { genbank { accession \"KAAA01000001\" } },
  descr {
    source { org { taxname \"Escherichia coli\" } },
    molinfo { tech targeted },
    user {
      type str \"AutodefOptions\",
      data { { label str \"Targeted Locus Name\", data str \"16S ribosomal RNA\" } }
    }
  },
  inst { repr raw, mol dna, length 4, seq-data iupacna \"ACGT\" }
}
";
    let bioseqs = read_text_ok(bypassed);
    assert_eq!(bioseqs.len(), 2);
    assert_eq!(bioseqs[0].title, b"Homo sapiens");
    assert_eq!(
        bioseqs[1].title,
        b"TLS: Escherichia coli 16S ribosomal RNA, sequence"
    );
}

#[test]
fn duplicate_seq_id_in_same_object_throws_objmgr_exception() {
    let input = b"\
Seq-entry ::= seq {
  id { local str \"Ab\", local str \"ab\" },
  descr { title \"dup\" },
  inst { repr raw, mol dna, length 4, seq-data iupacna \"GGCC\" }
}
";
    let dup_what = read_text_ncbi_what(input);
    assert!(
        dup_what.contains("CObjMgrException::eAddDataError"),
        "{dup_what}"
    );
    assert!(
        dup_what.contains("duplicate Bioseq id lcl|ab present in"),
        "{dup_what}"
    );
    assert!(dup_what.contains("seq1: lcl|Ab | lcl|ab"), "{dup_what}");
    assert!(dup_what.contains("seq2: lcl|Ab | lcl|ab"), "{dup_what}");
}

#[test]
fn missing_inst_length_throws_unassigned_member() {
    let input = b"\
Seq-entry ::= seq {
  id { local str \"nolen\" },
  inst { repr raw, mol dna, seq-data iupacna \"ACGT\" }
}
";
    let nolen_what = read_text_ncbi_what(input);
    assert!(
        nolen_what.contains("CUnassignedMember::eGet"),
        "{nolen_what}"
    );
    assert!(
        nolen_what.contains("CSeq_inst::GetLength()"),
        "{nolen_what}"
    );
}

#[test]
fn parent_set_taxid_and_source_taxname_propagate_to_bioseq() {
    let input = b"\
Seq-entry ::= set {
  class nuc-prot,
  descr {
    source { org { taxname \"Homo sapiens\", db { { db \"taxon\", tag id 9606 } } } }
  },
  seq-set {
    seq {
      id { local str \"p1\" },
      inst { repr raw, mol aa, length 4, seq-data ncbieaa \"MKTW\" }
    }
  }
}
";
    let bioseqs = read_text_ok(input);
    assert_eq!(bioseqs.len(), 1);
    assert_eq!(bioseqs[0].title, b"unnamed protein product [Homo sapiens]");
    assert_eq!(bioseqs[0].descr_taxids, vec![9606]);
}

fn read_fixed_delta(input: &[u8]) -> AsnBioseq {
    let mut bioseqs = read_text_ok(input);
    assert_eq!(bioseqs.len(), 1);
    fix_asn_delta(&mut bioseqs[0]).expect("fix delta");
    bioseqs.remove(0)
}

#[test]
fn fix_asn_delta_packs_ncbi2na_ncbi4na_gap_and_loc_null() {
    let input = b"\
Seq-entry ::= seq {
  id { local str \"d1\" },
  descr { title \"delta\" },
  inst {
    repr delta,
    mol dna,
    length 9,
    ext delta {
      literal { length 4, seq-data ncbi2na '1B'H },
      loc null NULL,
      literal { length 2, seq-data gap { type unknown } },
      literal { length 2, seq-data ncbi4na '12'H }
    }
  }
}
";
    let bio = read_fixed_delta(input);
    assert_eq!(bio.length, 9);
    // 0x1B = 00 01 10 11 = A C G T -> 4na: 0x12, 0x48; then 3 N's (0xFF, 0xF?), then 0x12 -> 0xF1, 0x20
    assert_eq!(
        bio.seq_data,
        Some(SeqData::Ncbi4na(vec![0x12, 0x48, 0xff, 0xf1, 0x20]))
    );
}

#[test]
fn fix_asn_delta_does_not_over_reserve_huge_declared_length() {
    let input = b"\
Seq-entry ::= seq {
  id { local str \"d_huge\" },
  descr { title \"huge declared length\" },
  inst {
    repr delta,
    mol dna,
    length 2147483647,
    ext delta {
      literal { length 4, seq-data ncbi2na '1B'H }
    }
  }
}
";
    let bio = read_fixed_delta(input);
    assert_eq!(bio.length, 4);
    assert_eq!(bio.seq_data, Some(SeqData::Ncbi4na(vec![0x12, 0x48])));
}

#[test]
fn fix_asn_delta_rejects_protein_and_iupacna_with_exact_ncbi_errors() {
    let prot_delta = b"\
Seq-entry ::= seq {
  id { local str \"dp\" },
  descr { title \"p\" },
  inst { repr delta, mol aa, length 2, ext delta { literal { length 2 } } }
}
";
    let what = expect_delta_err_what(prot_delta);
    assert!(
        what.contains("lcl|dp: Protein delta sequences are not supported."),
        "{what}"
    );

    let iupac_delta = b"\
Seq-entry ::= seq {
  id { local str \"di\" },
  descr { title \"i\" },
  inst {
    repr delta,
    mol dna,
    length 4,
    ext delta { literal { length 4, seq-data iupacna \"ACGT\" } }
  }
}
";
    let what = expect_delta_err_what(iupac_delta);
    assert!(
        what.contains("Unhandled type of sequence data encountered."),
        "{what}"
    );
}

#[test]
fn entry_needs_feature_index_skips_only_entries_that_cannot_query_features() {
    let parse_root = |input: &[u8]| -> (Value, bool) {
        let mut cursor = std::io::Cursor::new(input);
        let src = StreamSource::new(&mut cursor, &[]);
        let mut stream = ObjectStream::text(src, Names::BIOSEQ);
        let first = stream.skip_raw_spaces_and_peek().expect("first byte");
        let is_set = matches!(first, b'B' | b'0');
        let root = if is_set {
            named::BIOSEQ_SET
        } else {
            named::SEQ_ENTRY
        };
        let (res, _) = stream.read_object(root);
        (res.expect("parse"), is_set)
    };

    // Titled raw DNA + protein without source (even with ftable annotations): index unnecessary.
    let titled_with_feats = b"\
Bioseq-set ::= {
  class genbank,
  seq-set {
    set {
      class nuc-prot,
      seq-set {
        seq {
          id { local str \"n0\" },
          descr { title \"Gene 0 DNA\" },
          inst { repr raw, mol dna, length 4, seq-data iupacna \"ACGT\" },
          annot { { data ftable {
            { data gene { locus \"g0\" }, location int { from 0, to 3, id local str \"n0\" } }
          } } }
        },
        seq {
          id { local str \"p0\" },
          descr { title \"protein 0\" },
          inst { repr raw, mol aa, length 4, seq-data ncbieaa \"MKTW\" }
        }
      }
    }
  }
}
";
    let (root, is_set) = parse_root(titled_with_feats);
    assert!(!entry_needs_feature_index(&root, is_set));

    // Cases that may query TseFeatureIndex, and the cheap superset's titles of only `.,;~ `
    // (kept as they are, so they read no feature), must return true.
    let need_true: &[(&str, &[u8])] = &[
        (
            "untitled_dna",
            b"Seq-entry ::= seq { id { local str \"s1\" }, inst { repr raw, mol dna, length 4, seq-data iupacna \"ACGT\" } }\n",
        ),
        (
            "punct_only_title_superset",
            b"Seq-entry ::= seq { id { local str \"s1\" }, descr { title \"...\" }, inst { repr raw, mol dna, length 4, seq-data iupacna \"ACGT\" } }\n",
        ),
        (
            "protein_with_ancestor_source",
            b"Seq-entry ::= set { class nuc-prot, descr { source { org { taxname \"Homo sapiens\" } } }, seq-set { seq { id { local str \"p1\" }, descr { title \"prot\" }, inst { repr raw, mol aa, length 4, seq-data ncbieaa \"MKTW\" } } } }\n",
        ),
        (
            "htgs_0_reconstruct",
            b"Seq-entry ::= seq { id { local str \"s1\" }, descr { title \"t\", molinfo { tech htgs-0 } }, inst { repr raw, mol dna, length 4, seq-data iupacna \"ACGT\" } }\n",
        ),
        (
            "htgs_1_reconstruct",
            b"Seq-entry ::= seq { id { local str \"s1\" }, descr { title \"t\", molinfo { tech htgs-1 } }, inst { repr raw, mol dna, length 4, seq-data iupacna \"ACGT\" } }\n",
        ),
        (
            "htgs_2_reconstruct",
            b"Seq-entry ::= seq { id { local str \"s1\" }, descr { title \"t\", molinfo { tech htgs-2 } }, inst { repr raw, mol dna, length 4, seq-data iupacna \"ACGT\" } }\n",
        ),
        (
            "delta_ext",
            b"Seq-entry ::= seq { id { local str \"d1\" }, descr { title \"t\" }, inst { repr delta, mol dna, length 4, ext delta { literal { length 4, seq-data ncbi2na '1B'H } } } }\n",
        ),
        (
            "segset",
            b"Seq-entry ::= set { class segset, seq-set { seq { id { local str \"s1\" }, descr { title \"t\" }, inst { repr raw, mol dna, length 4, seq-data iupacna \"ACGT\" } } } }\n",
        ),
    ];
    for (name, input) in need_true {
        let (root, is_set) = parse_root(input);
        assert!(
            entry_needs_feature_index(&root, is_set),
            "{name} must require feature index"
        );
    }
}

/// AutoDef `GetOverlappingGene` propagates `CSeq_loc::GetStrand()` throws (`equiv`, `mix` with
/// `equiv`) instead of swallowing `Thrown`, and resolves multi-Bioseq gene overlaps cleanly.
#[test]
fn autodef_equiv_cds_throws_get_strand_unsupported() {
    let dna = "ATGAAACGCATTAGCACCACCATTACCACCACCATCACCATTACCACAGGTAACGGTGCGGGCTGACGCGTACAGGAAACACAGAAAAAAGCCCGCACCTGACAGTGCGGGCTTTTTTTT";
    let gene =
        r#"{ data gene { locus "TP53" }, location int { from 0, to 119, id local str "s1" } }"#;
    let prot = r#"xref { { data prot { name { "tumor protein p53" } } } }"#;
    let make_entry = |cds_feat: &str| {
        format!(
            r#"Seq-entry ::= seq {{
  id {{ local str "s1" }},
  descr {{
    source {{ org {{ taxname "Escherichia coli" }} }},
    user {{ type str "AutodefOptions", data {{}} }}
  }},
  inst {{ repr raw, mol dna, length 120, seq-data iupacna "{dna}" }},
  annot {{ {{ data ftable {{
    {gene},
    {cds_feat}
  }} }} }}
}}
"#
        )
    };
    let i1 = r#"int { from 10, to 109, id local str "s1" }"#;
    let equiv_cases = [
        (
            "equiv1",
            format!(r#"{{ data cdregion {{}}, location equiv {{ {i1} }}, {prot} }}"#),
        ),
        (
            "equiv2",
            format!(r#"{{ data cdregion {{}}, location equiv {{ {i1}, {i1} }}, {prot} }}"#),
        ),
        (
            "mix_equiv",
            format!(
                r#"{{ data cdregion {{}}, location mix {{ int {{ from 10, to 49, id local str "s1" }}, equiv {{ int {{ from 60, to 109, id local str "s1" }} }} }}, {prot} }}"#
            ),
        ),
        (
            "equiv_noprot",
            format!(r#"{{ data cdregion {{}}, location equiv {{ {i1}, {i1} }} }}"#),
        ),
    ];
    for (name, cds_feat) in &equiv_cases {
        let input = make_entry(cds_feat);
        let msg = read_text_ncbi_what(input.as_bytes());
        assert!(
            msg.contains("CSeq_loc::GetStrand(): unsupported location typeequiv"),
            "{name}: expected GetStrand equiv exception, got: {msg}"
        );
    }

    // Plain interval baseline matches NCBI title.
    let base = make_entry(&format!(
        r#"{{ data cdregion {{}}, location {i1}, {prot} }}"#
    ));
    let bios = read_text_ok(base.as_bytes());
    assert_eq!(bios.len(), 1);
    assert_eq!(
        String::from_utf8_lossy(&bios[0].title),
        "Escherichia coli tumor protein p53 (TP53) gene, complete cds"
    );

    // Multi-Bioseq gene & CDS overlap (both orderings) resolves through unified
    // `best_contained_gene_idx`.
    let set_input = format!(
        r#"Seq-entry ::= set {{
  class genbank,
  descr {{
    source {{ org {{ taxname "Escherichia coli" }} }},
    user {{ type str "AutodefOptions", data {{}} }}
  }},
  seq-set {{
    seq {{ id {{ local str "s1" }}, inst {{ repr raw, mol dna, length 120, seq-data iupacna "{dna}" }} }},
    seq {{ id {{ local str "s2" }}, inst {{ repr raw, mol dna, length 120, seq-data iupacna "{dna}" }} }}
  }},
  annot {{ {{ data ftable {{
    {{ data gene {{ locus "TP53" }}, location mix {{ int {{ from 0, to 119, id local str "s1" }}, int {{ from 0, to 119, id local str "s2" }} }} }},
    {{ data cdregion {{}}, location mix {{ int {{ from 0, to 49, id local str "s2" }}, int {{ from 10, to 59, id local str "s1" }} }}, {prot} }}
  }} }} }}
}}
"#
    );
    let bios = read_text_ok(set_input.as_bytes());
    assert_eq!(bios.len(), 2);
    for (bio, expected_id) in bios.iter().zip(["lcl|s1", "lcl|s2"]) {
        assert_eq!(bio.first_id_fasta(), expected_id);
        assert_eq!(
            String::from_utf8_lossy(&bio.title),
            "Escherichia coli tumor protein p53 (TP53) gene, complete cds"
        );
    }
}

/// Lazy AutoDef initialization triggered only on a later Bioseq (after an earlier Bioseq has
/// already been yielded) resolves newly interned AutoDef-only features and versionless accessions.
#[test]
fn lazy_autodef_on_later_bioseq_resolves_features_and_versionless_ids() {
    let dna = "ATGAAACGCATTAGCACCACCATTACCACCACCATCACCATTACCACAGGTAACGGTGCGGGCTGACGCGTACAGGAAACACAGAAAAAAGCCCGCACCTGACAGTGCGGGCTTTTTTTT";
    let input = format!(
        r#"Seq-entry ::= set {{
  class nuc-prot,
  descr {{
    source {{ org {{ taxname "Escherichia coli" }} }}
  }},
  seq-set {{
    seq {{
      id {{ genbank {{ accession "AAF12345", version 1 }} }},
      descr {{ molinfo {{ biomol peptide }} }},
      inst {{ repr raw, mol aa, length 10, seq-data ncbieaa "MKRISTTITT" }},
      annot {{ {{ data ftable {{
        {{ data prot {{ name {{ "lazy resolved protein" }} }}, location int {{ from 0, to 9, id genbank {{ accession "AAF12345" }} }} }}
      }} }} }}
    }},
    seq {{
      id {{ genbank {{ accession "AF123457", version 1 }} }},
      descr {{
        user {{ type str "AutodefOptions", data {{}} }}
      }},
      inst {{ repr raw, mol dna, length 120, seq-data iupacna "{dna}" }},
      annot {{ {{ data ftable {{
        {{ data cdregion {{}}, product whole genbank {{ accession "AAF12345" }}, location int {{ from 0, to 29, id genbank {{ accession "AF123457" }} }} }},
        {{ data rna {{ type rRNA, ext name "16S ribosomal RNA" }}, location int {{ from 40, to 119, id genbank {{ accession "AF123457" }} }} }}
      }} }} }}
    }}
  }}
}}
"#
    );
    let bios = read_text_ok(input.as_bytes());
    assert_eq!(bios.len(), 2);
    assert_eq!(
        String::from_utf8_lossy(&bios[0].title),
        "lazy resolved protein [Escherichia coli]"
    );
    assert_eq!(
        String::from_utf8_lossy(&bios[1].title),
        "Escherichia coli lazy resolved protein gene, complete cds; and 16S ribosomal RNA gene, complete sequence"
    );
}

/// The gene an automatic title looks up for a feature over the origin of a circular Bioseq
/// (NCBI BLAST+ 2.17.0 makeblastdb, probes s2_* of the D3c-5 wording PR): the search that
/// ignores strands keeps the location's strand in its two ranges, so on minus they do not go
/// back and the gene NCBI picks is named (on minus, with strands ignored, both genes hold the
/// feature alike and NCBI's order of the genes decides), also with a third gene beside them and
/// for an RNA feature. On `both-rev` the two ranges go back in NCBI too, which LOSAT does not
/// model (`FEAT_CIRCULAR`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1034-1062,1366-1412
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_types_ci.cpp:148-150
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:2696-2740
#[test]
fn autodef_gene_over_the_origin_keeps_the_strand_of_the_location() {
    let seq = "ACGT".repeat(30);
    let entry = |feats: &[String]| {
        format!(
            r#"Seq-entry ::= seq {{
  id {{ local str "c1" }},
  descr {{ source {{ org {{ taxname "Escherichia coli" }} }}, user {{ type str "AutodefOptions", data {{}} }} }},
  inst {{ repr raw, mol dna, length 120, topology circular, seq-data iupacna "{seq}" }},
  annot {{ {{ data ftable {{ {} }} }} }}
}}
"#,
            feats.join(", ")
        )
    };
    let iv = |from: u32, to: u32, strand: &str| {
        format!(r#"int {{ from {from}, to {to}, strand {strand}, id local str "c1" }}"#)
    };
    // Two pieces over the origin, in the order of the strand.
    let over = |a: u32, b: u32, c: u32, d: u32, strand: &str| {
        if strand == "plus" {
            format!("mix {{ {}, {} }}", iv(c, d, strand), iv(a, b, strand))
        } else {
            format!("mix {{ {}, {} }}", iv(a, b, strand), iv(c, d, strand))
        }
    };
    let gene = |locus: &str, loc: String| {
        format!(r#"{{ data gene {{ locus "{locus}" }}, location {loc} }}"#)
    };
    let cds = |loc: String| {
        format!(
            r#"{{ data cdregion {{}}, location {loc}, xref {{ {{ data prot {{ name {{ "myprot" }} }} }} }} }}"#
        )
    };
    let rrna = |loc: String| {
        format!(r#"{{ data rna {{ type rRNA, ext name "16S ribosomal RNA" }}, location {loc} }}"#)
    };
    let one_two = |s: &str, tight: &str, wide: &str, feat: &dyn Fn(String) -> String| {
        vec![
            gene(tight, over(0, 29, 90, 119, s)),
            gene(wide, over(0, 39, 80, 119, s)),
            feat(over(0, 19, 100, 119, s)),
        ]
    };
    let pair = |a: &str, b: &str| {
        format!("Escherichia coli {a} gene, complete sequence; and myprot ({b}) gene, complete cds")
    };
    let mut gc = one_two("minus", "gA", "gB", &cds);
    gc.push(gene("gC", iv(40, 59, "minus")));
    let mg1 = "Escherichia coli gA gene, complete sequence; myprot (gB) gene, complete cds; and \
               gC gene, complete sequence";
    let cases: Vec<(&str, Vec<String>, String)> = vec![
        ("s2_m", one_two("minus", "gA", "gB", &cds), pair("gA", "gB")),
        (
            "s2_m_w",
            one_two("minus", "gB", "gA", &cds),
            pair("gB", "gA"),
        ),
        (
            "s2_m_r",
            vec![
                gene("gB", over(0, 39, 80, 119, "minus")),
                gene("gA", over(0, 29, 90, 119, "minus")),
                cds(over(0, 19, 100, 119, "minus")),
            ],
            pair("gA", "gB"),
        ),
        (
            "s2_m_eq",
            vec![
                gene("gB", over(0, 29, 90, 119, "minus")),
                gene("gA", over(0, 29, 90, 119, "minus")),
                cds(over(0, 19, 100, 119, "minus")),
            ],
            pair("gB", "gA"),
        ),
        (
            "s2_m1",
            vec![
                gene("gB", over(0, 39, 80, 119, "minus")),
                cds(over(0, 19, 100, 119, "minus")),
            ],
            "Escherichia coli myprot (gB) gene, complete cds".into(),
        ),
        ("s2_mg1", gc, mg1.into()),
        ("s2_p", one_two("plus", "gA", "gB", &cds), pair("gB", "gA")),
        (
            "s2_p_w",
            one_two("plus", "gB", "gA", &cds),
            pair("gA", "gB"),
        ),
        (
            "s2_rm",
            one_two("minus", "gA", "gB", &rrna),
            "Escherichia coli gA and 16S ribosomal RNA (gB) genes, complete sequence".into(),
        ),
        (
            "s2_rm_w",
            one_two("minus", "gB", "gA", &rrna),
            "Escherichia coli gB and 16S ribosomal RNA (gA) genes, complete sequence".into(),
        ),
    ];
    for (name, feats, title) in &cases {
        let bios = read_text_ok(entry(feats).as_bytes());
        assert_eq!(bios.len(), 1, "{name}");
        assert_eq!(String::from_utf8_lossy(&bios[0].title), *title, "{name}");
    }
    // makeblastdb refuses where it keeps the title: the reader gives both titles and the code.
    let mut br = one_two("minus", "gA", "gB", &cds);
    br[2] = cds(over(0, 19, 100, 119, "both-rev"));
    let both_rev = read_text_ok(entry(&br).as_bytes());
    assert_eq!(both_rev[0].title_alternatives.len(), 1, "s2_br");
    let code = both_rev[0].title_pick_order.unwrap_or_default();
    assert!(code.contains("circular range"), "s2_br: {code}");
}

/// The copy of a query entry that its feature index is made of (`entry_without_letters`, through
/// sets at any depth) is the entry without the letters of any `seq-data`: of a Bioseq and of each
/// literal of a `delta` ext, each keeping its choice (a literal's gap, which `record_bioseq` reads,
/// stays).
#[test]
fn the_copy_of_a_query_entry_holds_no_letters() {
    use crate::report::serial::asn_types::read_document;
    let entry = |aa: &str, na: &str, packed: &str| {
        format!(
            "Seq-entry ::= set {{ seq-set {{ seq {{ id {{ local str \"Q1\" }}, inst {{ repr delta, \
             mol dna, length 30, ext delta {{ literal {{ length 11, seq-data iupacna \"{na}\" }}, \
             literal {{ length 8, seq-data gap {{ type unknown }} }}, literal {{ length 11, \
             seq-data ncbi2na '{packed}'H }} }} }} }}, set {{ seq-set {{ seq {{ id {{ local str \
             \"Q2\" }}, inst {{ repr raw, mol aa, length 4, seq-data ncbieaa \"{aa}\" }} }} }} }} }} }}"
        )
    };
    let read = |text: String| {
        let (entry, posts) = read_document(text.as_bytes(), named::SEQ_ENTRY, Names::TEST);
        assert!(posts.is_empty(), "{text}: {posts:?}");
        entry.unwrap_or_else(|error| panic!("{text}: {error:?}"))
    };
    let copy = entry_without_letters(&read(entry("ACDE", "ACGTACGTACG", "1B1B1B")));
    assert!(copy == read(entry("", "", "")), "{copy:?}");
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3952-3991
// A request Bioseq of its letters whose annotations hold no feature that the TSE feature index
// records (a comment feature table, a graph: `BioseqReads::features`) takes its titles without the
// index, and they are those that the index makes of it (`lone_index_titles`): no title query of
// the index reads what those annotations add to it. One with a gene takes the index.
#[test]
fn titles_of_annotations_without_recorded_features_are_the_index_s() {
    use crate::report::serial::asn_types::read_document;
    let comment =
        ", annot { { data ftable { { data comment NULL, location whole local str \"s1\" } } } }";
    let graph = ", annot { { data graph { { loc whole local str \"s1\", numval 4, graph int { max \
                 1, min 0, axis 0, values { 0, 1, 0, 1 } } } } } }";
    let gene = ", annot { { data ftable { { data gene { locus \"g1\" }, location whole local str \
                \"s1\" } } } }";
    let src = ", descr { source { org { taxname \"Homo sapiens\" } } }";
    let nuc = "repr raw, mol dna, length 4, seq-data iupacna \"ACGT\"";
    let aa = "repr raw, mol aa, length 4, seq-data ncbieaa \"MKLV\"";
    let ids = [ParsedSeqId::Local(crate::seqid::model::ObjectId::Str(
        b"s1".to_vec(),
    ))];
    for (descr, inst) in [
        ("", nuc),
        (src, nuc),
        ("", aa),
        (src, aa),
        (", descr { title \", ,\" }", aa),
    ] {
        for (annot, features) in [(comment, false), (graph, false), (gene, true)] {
            let text = format!(
                "Bioseq ::= {{ id {{ local str \"s1\" }}{descr}, inst {{ {inst} }}{annot} }}"
            );
            let (bio, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
            assert!(posts.is_empty(), "{text}: {posts:?}");
            let bio = bio.expect("a Bioseq");
            let lone = BioseqReads::of(&bio);
            assert_eq!(lone.features, features, "{text}");
            assert!(bioseq_needs_feature_index(&bio, false), "{text}");
            assert_eq!(lone.index_answers(&bio, false), features, "{text}");
            assert_eq!(
                lone_bioseq_titles(&bio, &ids),
                lone_index_titles(&bio, lone.shape),
                "{text}"
            );
        }
    }
}

// Line DBID item seqrank-env (review 2 B2): the read of a Bioseq's `Seq-hist` before its
// `GetNonLocalId` (`deflines::non_local_id`) ranks its ids with the run's settled rank, which
// reads nothing: the run's first read of an unreadable rank stays for that call.
#[test]
fn the_hist_read_leaves_the_run_rank_unread() {
    use crate::seqid::rank::{enter, may_fail, read, GiRank, RunRank};
    let _run = enter(RunRank::new(GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err(),
        GiRank::Last,
    )));
    // `s_BestNonLocalRank` ranks the `gi` before the local id: no id of the hist is read.
    let local = ParsedSeqId::Local(crate::seqid::model::ObjectId::Str(b"x".to_vec()));
    assert_eq!(
        extract_hist_old_id(&Value::Null, &[local, ParsedSeqId::Gi(111)]),
        None
    );
    assert!(may_fail());
    assert!(read().is_err());
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3952-3991
// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:3365-3370
/// A query entry of `-import_search_strategy` takes the TSE feature index that makeblastdb builds
/// (`QueryEntryRule::index`) only where the index can answer a title of one of its Bioseqs
/// otherwise than no index does (`QueryEntryRule::answers`), read as the import's walk reads the
/// entry (`entry_rule`); the rule's part of whether makeblastdb builds the index is
/// `entry_needs_feature_index`'s. Where it takes none, each title made with the index that
/// makeblastdb builds of the copy without letters is the title made without an index: the text,
/// the other texts, the tie, the posts, whether `CAutoDef` ran and whether a title descriptor
/// gave the title.
#[test]
fn a_query_entry_takes_the_feature_index_only_where_it_answers_a_title() {
    use crate::report::serial::asn_types::read_document;
    const NUC: &str = "inst { repr raw, mol dna, length 4, seq-data iupacna \"ACGT\" }";
    const AA: &str = "inst { repr raw, mol aa, length 4, seq-data ncbieaa \"MKLV\" }";
    const SRC: &str = "source { org { taxname \"Homo sapiens\" } }";
    const AUTODEF: &str =
        "user { type str \"AutodefOptions\", data { { label str \"x\", data int 1 } } }";
    const GENE: &str = "annot { { data ftable { { data gene { locus \"g1\" }, location whole \
                        local str \"Q1\" } } } }";
    let seq = |id: &str, descr: &str, inst: &str| match descr {
        "" => format!("seq {{ id {{ local str \"{id}\" }}, {inst} }}"),
        _ => format!("seq {{ id {{ local str \"{id}\" }}, descr {{ {descr} }}, {inst} }}"),
    };
    let none: Vec<(&str, String)> = vec![
        ("untitled nucleotide", seq("Q1", "", NUC)),
        ("titled nucleotide", seq("Q1", "title \"a title\"", NUC)),
        ("untitled protein", seq("Q1", "", AA)),
        ("protein with a source", seq("Q1", SRC, AA)),
        (
            "HTGS-1 nucleotide",
            seq("Q1", "molinfo { biomol genomic, tech htgs-1 }", NUC),
        ),
        (
            "Unverified nucleotide",
            seq(
                "Q1",
                "user { type str \"Unverified\", data { { label str \"Type\", data str \
                 \"Features\" } } }",
                NUC,
            ),
        ),
        (
            "titled nucleotide with AutodefOptions",
            seq("Q1", &format!("title \"a title\", {AUTODEF}"), NUC),
        ),
        (
            "protein under a set with a source",
            format!(
                "set {{ descr {{ {SRC} }}, seq-set {{ {}, {} }} }}",
                seq("Q1", "", AA),
                seq("Q2", "", NUC)
            ),
        ),
        (
            "nuc-prot set",
            format!(
                "set {{ class nuc-prot, descr {{ {SRC} }}, seq-set {{ {}, {} }} }}",
                seq("Q1", "molinfo { biomol genomic }", NUC),
                seq("Q2", "", AA)
            ),
        ),
        (
            "nested sets",
            format!(
                "set {{ seq-set {{ set {{ descr {{ {SRC} }}, seq-set {{ {} }} }}, {} }} }}",
                seq("Q1", "", AA),
                seq("Q2", "", NUC)
            ),
        ),
    ];
    let some: Vec<(&str, String)> =
        vec![
        ("AutodefOptions on the Bioseq", seq("Q1", AUTODEF, NUC)),
        (
            "AutodefOptions on a set",
            format!(
                "set {{ seq-set {{ set {{ descr {{ {AUTODEF} }}, seq-set {{ {} }} }} }} }}",
                seq("Q1", "", NUC)
            ),
        ),
        (
            "delta",
            seq(
                "Q1",
                "",
                "inst { repr delta, mol dna, length 8, ext delta { literal { length 4, seq-data \
                 iupacna \"ACGT\" }, literal { length 4 } } }",
            ),
        ),
        (
            "ref",
            format!(
                "set {{ seq-set {{ {}, {} }} }}",
                seq(
                    "Q1",
                    "",
                    "inst { repr ref, mol dna, length 4, ext ref whole local str \"Q2\" }"
                ),
                seq("Q2", "", NUC)
            ),
        ),
        (
            "segset",
            format!("set {{ class segset, seq-set {{ {} }} }}", seq("Q1", "", NUC)),
        ),
        ("virtual", seq("Q1", "", "inst { repr virtual, mol dna, length 4 }")),
        (
            "a feature on the Bioseq",
            format!(
                "seq {{ id {{ local str \"Q1\" }}, {NUC}, {GENE} }}"
            ),
        ),
        (
            "a feature on a set",
            format!("set {{ seq-set {{ {} }}, {GENE} }}", seq("Q1", "", NUC)),
        ),
    ];
    let read = |text: &str| {
        let text = format!("Seq-entry ::= {text}");
        let (entry, posts) = read_document(text.as_bytes(), named::SEQ_ENTRY, Names::TEST);
        assert!(posts.is_empty(), "{text}: {posts:?}");
        entry.unwrap_or_else(|error| panic!("{text}: {error:?}"))
    };
    for (case, text) in &some {
        let entry = read(text);
        let rule = entry_rule(&entry);
        assert!(rule.answers, "{case}");
        assert_eq!(
            rule.builds,
            entry_needs_feature_index(&entry, false),
            "{case}"
        );
        let index = rule
            .index(&entry)
            .unwrap_or_else(|e| panic!("{case}: {e:?}"));
        assert!(index.is_some(), "{case}");
    }
    let int = |value: Option<&Value>| match value {
        Some(Value::Enum(v)) => *v,
        Some(Value::Int(v)) => i32::try_from(*v).expect("a small value"),
        _ => 0,
    };
    let mut compared = 0;
    for (case, text) in &none {
        let entry = read(text);
        let rule = entry_rule(&entry);
        assert_eq!(
            rule.builds,
            entry_needs_feature_index(&entry, false),
            "{case}"
        );
        assert!(rule.index(&entry).expect(case).is_none(), "{case}");
        // The index that makeblastdb builds of the copy, where it builds one.
        let mut quiet = |_: &[u8]| {};
        let source = SeqEntrySource::from_root(
            entry_without_letters(&entry),
            false,
            false,
            true,
            &mut quiet,
        )
        .expect(case);
        let Some(index) = source.features.as_deref() else {
            assert!(!entry_needs_feature_index(&entry, false), "{case}");
            continue;
        };
        compared += 1;
        for (at, slot) in source.bioseqs.as_slice().iter().enumerate() {
            let ancestors = source.ancestor_descrs(slot.parent_set);
            let inst = &slot.inst;
            let shape = BioseqShape::of_parts(
                int(inst.member(member::seq_inst::MOL.index())),
                int(inst.member(member::seq_inst::REPR.index())),
                u64::try_from(int(inst.member(member::seq_inst::LENGTH.index()))).unwrap(),
            );
            let made = |index: Option<&TseFeatureIndex>| {
                let mut quiet = |_: &[u8]| {};
                match make_asn_bioseq_title(
                    at,
                    &TitleBioseq {
                        ids: &slot.ids,
                        bio_descr: &slot.descr,
                        ancestors: &ancestors,
                        inst,
                        shape,
                        refs: &no_ref_chain,
                        flags: TitleFlags {
                            leave_prefix_suffix: false,
                            fasta_format: true,
                        },
                    },
                    index,
                    &mut quiet,
                ) {
                    Ok(made) => format!(
                        "{:?} {:?} {:?} {:?} {} {}",
                        made.defline,
                        made.alternatives,
                        made.pick_order,
                        made.posts,
                        made.autodef,
                        made.titled
                    ),
                    Err(error) => format!("{error:?}"),
                }
            };
            assert_eq!(made(Some(index)), made(None), "{case}, Bioseq {at}");
        }
    }
    assert_eq!(
        compared,
        none.len() - 2,
        "the titled entries build no index"
    );
}

/// The rule of the query entry `entry` (`QueryEntryRule`) read as the import's walk reads it
/// (`report::archive::read::request::walk_entries`): each set before its entries, depth first,
/// with the number of sets above it.
fn entry_rule(entry: &Value) -> QueryEntryRule {
    fn walk(entry: &Value, depth: usize, rule: &mut QueryEntryRule) {
        match as_choice(entry) {
            Some((choice, bio)) if choice == member::seq_entry::SEQ.index() => {
                rule.bioseq(bio, depth);
            }
            Some((_, set)) => {
                rule.set(set, depth);
                let entries = set
                    .member(member::bioseq_set::SEQ_SET.index())
                    .and_then(as_list)
                    .unwrap_or_default();
                for entry in entries {
                    walk(entry, depth + 1, rule);
                }
            }
            None => {}
        }
    }
    let mut rule = QueryEntryRule::default();
    walk(entry, 0, &mut rule);
    rule
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3952-3961
/// A query entry's rule (`QueryEntryRule`) reads each set and Bioseq as the walk gives it, with
/// the number of sets above it: a set's source reaches a protein in it at any depth (makeblastdb
/// builds the index: `bioseq_needs_feature_index`), and none after the set ends, at its depth or
/// above; what a Bioseq's title reads of it is `BioseqReads::of`'s.
#[test]
fn a_query_entry_rule_reads_a_set_s_source_for_the_bioseqs_in_it_alone() {
    use crate::report::serial::asn_types::read_document;
    let read = |text: &str, ty| {
        let (value, posts) = read_document(text.as_bytes(), ty, Names::TEST);
        assert!(posts.is_empty(), "{text}: {posts:?}");
        value.unwrap_or_else(|error| panic!("{text}: {error:?}"))
    };
    let bioseq = |inst: &str| {
        read(
            &format!(
                "Bioseq ::= {{ id {{ local str \"Q\" }}, descr {{ title \"a title\" }}, \
                 inst {{ {inst} }} }}"
            ),
            named::BIOSEQ,
        )
    };
    let protein = bioseq("repr raw, mol aa, length 4, seq-data ncbieaa \"MKLV\"");
    let nucleotide = bioseq("repr raw, mol dna, length 3, seq-data iupacna \"ACG\"");
    let source = read(
        "Bioseq-set ::= { descr { source { org { taxname \"Homo sapiens\" } } }, seq-set { } }",
        named::BIOSEQ_SET,
    );
    let plain = read("Bioseq-set ::= { seq-set { } }", named::BIOSEQ_SET);
    enum Node<'a> {
        Set(&'a Value),
        Bioseq(&'a Value),
    }
    use Node::{Bioseq, Set};
    let cases: [(&str, Vec<(Node, usize)>, bool); 5] = [
        (
            "a protein in a set with a source",
            vec![(Set(&source), 0), (Bioseq(&protein), 1)],
            true,
        ),
        (
            "a protein two sets below a source",
            vec![(Set(&source), 0), (Set(&plain), 1), (Bioseq(&protein), 2)],
            true,
        ),
        (
            "a protein after the set with a source",
            vec![
                (Set(&plain), 0),
                (Set(&source), 1),
                (Bioseq(&nucleotide), 2),
                (Bioseq(&protein), 1),
            ],
            false,
        ),
        (
            "a protein in a set after a set with a source",
            vec![
                (Set(&plain), 0),
                (Set(&source), 1),
                (Set(&plain), 1),
                (Bioseq(&protein), 2),
            ],
            false,
        ),
        (
            "a nucleotide in a set with a source",
            vec![(Set(&source), 0), (Bioseq(&nucleotide), 1)],
            false,
        ),
    ];
    for (case, nodes, builds) in cases {
        let mut rule = QueryEntryRule::default();
        for (node, depth) in nodes {
            match node {
                Set(set) => rule.set(set, depth),
                Bioseq(bio) => {
                    let reads = rule.bioseq(bio, depth);
                    let own = BioseqReads::of(bio);
                    assert!(std::ptr::eq(reads.descr, own.descr), "{case}");
                    assert!(std::ptr::eq(reads.inst, own.inst), "{case}");
                    assert_eq!(
                        (
                            reads.shape.is_aa,
                            reads.shape.is_na,
                            reads.shape.repr,
                            reads.shape.length
                        ),
                        (
                            own.shape.is_aa,
                            own.shape.is_na,
                            own.shape.repr,
                            own.shape.length
                        ),
                        "{case}"
                    );
                    assert_eq!(reads.length, own.length, "{case}");
                }
            }
        }
        assert_eq!(rule.builds, builds, "{case}");
        // Titled Bioseqs of their letters, no AutodefOptions: no answer of the index.
        assert!(!rule.answers, "{case}");
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:855-1009
// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_options.cpp:468-495
/// makeblastdb's ASN.1 input reads feature locations and user fields nested to any depth (the
/// reader reads any depth; NCBI's recursion overflows its stack there, approved exception 15 of
/// PD-LOSAT-NCBI-DEFECTS): an untitled Bioseq with a gene whose location is a `mix` 100,000
/// levels deep around an `int` (read by the TSE feature index, `extract_loc`), and an untitled
/// Bioseq whose `AutodefOptions` user object has fields 100,000 levels deep (read by its AutoDef
/// title, `extract_user_field`), get the records they get one level deep, on a thread of the
/// test harness's default stack (2 MiB).
#[test]
#[cfg_attr(
    all(target_os = "wasi", not(target_feature = "atomics")),
    ignore = "needs threads: wasm32-wasip1 has none"
)]
fn makeblastdb_reads_locations_and_user_fields_nested_to_any_depth() {
    const NEST: usize = 100_000;
    const NUC: &str =
        "inst { repr raw, mol dna, length 22, seq-data iupacna \"ACGTACGTACGTACGTACGTAC\" }";
    let gene = |depth: usize| {
        format!(
            "Seq-entry ::= seq {{ id {{ local str \"s1\" }}, {NUC}, annot {{ {{ data ftable {{ {{ \
             data gene {{ locus \"g1\" }}, location {}int {{ from 0, to 9, id local str \"s1\" \
             }}{} }} }} }} }} }}",
            "mix { ".repeat(depth),
            " }".repeat(depth)
        )
    };
    let user = |depth: usize| {
        format!(
            "Seq-entry ::= seq {{ id {{ local str \"s1\" }}, descr {{ user {{ type str \
             \"AutodefOptions\", data {{ {}{{ label str \"x\", data int 1 }}{} }} }} }}, {NUC} }}",
            "{ label str \"x\", data fields { ".repeat(depth),
            " } }".repeat(depth)
        )
    };
    let cases: [(&str, &dyn Fn(usize) -> String); 2] =
        [("gene mix", &gene), ("user fields", &user)];
    for (case, text) in cases {
        let records = |depth: usize| {
            let text = text(depth);
            std::thread::Builder::new()
                .stack_size(2 << 20)
                .spawn(move || {
                    read_all_bioseqs(text.as_bytes(), AsnFormat::Text, false)
                        .map(|bioseqs| {
                            bioseqs
                                .into_iter()
                                .map(|b| (b.title, b.title_alternatives, b.length))
                                .collect::<Vec<_>>()
                        })
                        .map_err(|error| format!("{error:?}"))
                })
                .unwrap()
                .join()
                .expect("makeblastdb does not overflow its stack")
        };
        let one = records(1);
        assert!(
            one.as_ref().is_ok_and(|one| one.len() == 1),
            "{case}: {one:?}"
        );
        assert_eq!(records(NEST), one, "{case}");
    }
}
