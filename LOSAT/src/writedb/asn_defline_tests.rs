//! Unit tests of the TSE feature index of `asn_defline`: the Seq-id interner's chains of entries
//! with one hash, the picks NCBI's scope may take among candidate Bioseqs, and titles whose
//! feature lookups walk sequence maps.

use super::*;

/// Two Local Seq-ids whose FxHashes are equal (rustc-hash 2.1.3): the interner keeps each once and
/// finds both again through the chain of entries with that hash.
#[test]
fn interner_keeps_seq_ids_with_one_hash_apart() {
    let a = ParsedSeqId::Local(ObjectId::Str(b"probe-local-id-1".to_vec()));
    let b = ParsedSeqId::Local(ObjectId::Str(vec![
        0xf4, 0x1a, 0xbf, 0xab, 0xcf, 0x84, 0x0b, 0x06, 0xe7, 0x09, 0xbc, 0xe4, 0xc3, 0xcd, 0x4a,
        0x58,
    ]));
    let hash = |id: &ParsedSeqId| {
        let mut hasher = FxHasher::default();
        id.hash(&mut hasher);
        hasher.finish()
    };
    assert_eq!(
        hash(&a),
        hash(&b),
        "the pair no longer collides: pick another"
    );
    assert_ne!(a, b);
    let mut interner = SeqIdInterner::default();
    let ra = interner.intern(&a);
    let rb = interner.intern(&b);
    assert_ne!(ra, rb);
    assert_eq!(
        interner.same_hash[rb as usize], ra,
        "b's chain goes on to a"
    );
    assert_eq!(interner.same_hash[ra as usize], NO_ID);
    // Found again past the last entry, at the head of the chain and further down it.
    for (id, r) in [(&a, ra), (&b, rb), (&a, ra), (&a, ra), (&b, rb)] {
        assert_eq!(interner.intern(id), r);
    }
    assert_eq!(interner.ids.len(), 2, "each Seq-id is held once");
    assert_eq!(interner.id(ra), &a);
    assert_eq!(interner.id(rb), &b);
}

fn cand(bio: u32, tree: u8, version: Option<i32>) -> Candidate {
    Candidate { bio, tree, version }
}

fn picks(found: Found) -> Vec<Option<u32>> {
    found_picks(found).into_vec()
}

/// PDB Seq-ids have no better version (`IsBetterVersion` is false): two Bioseqs of one tree whose
/// PDB Seq-ids the scope finds alike are both picks; text Seq-ids of one tree keep the best
/// version; candidates of two trees are all picks.
#[test]
fn picks_follow_the_scope_match_loop() {
    assert_eq!(picks(pick_candidate(&[])), vec![None]);
    assert_eq!(picks(pick_candidate(&[cand(3, 7, None)])), vec![Some(3)]);
    assert_eq!(
        picks(pick_candidate(&[cand(1, 7, None), cand(2, 7, None)])),
        vec![Some(1), Some(2)]
    );
    assert_eq!(
        picks(pick_candidate(&[cand(1, 2, Some(1)), cand(2, 2, Some(2))])),
        vec![Some(2)]
    );
    assert_eq!(
        picks(pick_candidate(&[cand(1, 2, Some(1)), cand(2, 3, Some(2))])),
        vec![Some(1), Some(2)]
    );
    // The same Bioseq twice is one pick.
    assert_eq!(
        picks(pick_candidate(&[cand(4, 2, Some(1)), cand(4, 3, None)])),
        vec![Some(4)]
    );
}

/// Name matches that NCBI may or may not take (`accession_name_match`) add the picks of every
/// subset of their trees: none (here no Bioseq) and each.
#[test]
fn unsure_name_matches_add_both_outcomes() {
    assert_eq!(
        picks(pick_candidate_unsure(&[], &[cand(5, 9, None)])),
        vec![None, Some(5)]
    );
    assert_eq!(
        picks(pick_candidate_unsure(
            &[cand(1, 2, Some(1))],
            &[cand(5, 9, None)]
        )),
        vec![Some(1), Some(5)]
    );
    // Without unsure matches it is `pick_candidate`.
    assert_eq!(
        picks(pick_candidate_unsure(&[cand(1, 2, None)], &[])),
        vec![Some(1)]
    );
}

/// A `seg` ext whose piece is points of three points: the reader keeps the points as numbers of
/// their own, and the sequence map gets one reference of length 1 for each point, in order, after
/// the interval (`CSeqMap` adds each point); points without any point give no reference the
/// walks step into.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:1328-1336
#[test]
fn packed_points_make_one_reference_each() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let text = "Seq-inst ::= { repr seg, mol aa, length 6, ext seg { int { from 2, to 4, id \
                local str \"a\" }, packed-pnt { strand minus, id local str \"b\", points { 9, \
                3, 7 } }, packed-pnt { id local str \"c\", points { } } } }";
    let (inst, posts) = read_document(text.as_bytes(), named::SEQ_INST, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let inst = inst.unwrap();
    let mut index = TseFeatureIndex::default();
    index.record_bioseq(0, Some(6), &inst);
    let pieces: Vec<(u64, Option<u64>, bool, bool)> = index.map_pieces[&0]
        .iter()
        .map(|p| (p.start, p.len, p.minus, p.empty))
        .collect();
    assert_eq!(
        pieces,
        [
            (2, Some(3), false, false),
            (9, Some(1), true, false),
            (3, Some(1), true, false),
            (7, Some(1), true, false),
            (0, Some(0), false, true),
        ]
    );
    let map = &index.map_pieces[&0];
    assert!(map[1..4].iter().all(|p| p.id == map[1].id) && map[1].id != map[0].id);
    let Some(SegExt::Seg(ids)) = index.seg_ext.get(&0) else {
        panic!("a seg ext");
    };
    // Every Seq-id but that of points without any point.
    assert_eq!(ids.len(), 2);
}

/// The titles of every Bioseq of ASN.1 text `input` in the order makeblastdb's reader gives them
/// (stored or not), or the error that ended the reading.
fn titles_of(input: &str) -> Result<Vec<String>, WriteDbError> {
    Ok(title_picks_of(input)?.into_iter().map(|t| t.text).collect())
}

/// A title of `title_picks_of`: the text at the first pick of every tie, the other texts the
/// picks give, and the code of the order tie that gave them (`AsnTitle`).
#[derive(Debug)]
struct TitlePicks {
    text: String,
    alternatives: Vec<String>,
    pick_order: Option<&'static str>,
}

impl TitlePicks {
    /// Whether the picks give `want` (the text or one of the others).
    fn gives(&self, want: &str) -> bool {
        self.text == want || self.alternatives.iter().any(|a| a == want)
    }
}

/// `titles_of` with what the picks of order ties give (`TitlePicks`).
fn title_picks_of(input: &str) -> Result<Vec<TitlePicks>, WriteDbError> {
    use crate::report::serial::asn_input::Utf8TagOnce;
    use crate::writedb::asn_source::{AsnFormat, AsnStream};
    let mut cursor = std::io::Cursor::new(input.as_bytes());
    let mut stream = AsnStream::new(&mut cursor, AsnFormat::Text);
    let mut utf8_once = Utf8TagOnce::default();
    let mut warn = |_: &[u8]| {};
    let mut titles = Vec::new();
    let text = |t: &[u8]| String::from_utf8_lossy(t).into_owned();
    while let Some(mut src) = stream.next_source(false, &mut warn, &mut utf8_once)? {
        while let Some(bio) = src.next_bioseq(&mut warn)? {
            titles.push(TitlePicks {
                text: text(&bio.title),
                alternatives: bio.title_alternatives.iter().map(|a| text(a)).collect(),
                pick_order: bio.title_pick_order,
            });
        }
    }
    Ok(titles)
}

/// A protein whose CDS lies on a seg Bioseq with a `whole` piece no Bioseq resolves: the source
/// lookup through the CDS walks the map, the walk throws, and the lookup catches it and finds no
/// source feature, so the title takes the descriptor's taxname and the run goes on (NCBI
/// BLAST+ 2.17.0: rc 0, `lcl|P|hypothetical protein [Homo sapiens]`, then `lcl|D`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1063-1201
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2044-2096
#[test]
fn a_source_lookup_through_a_cds_catches_the_walk_that_throws() {
    let input = r#"Bioseq-set ::= {
  seq-set {
    seq {
      id { local str "C" },
      descr { title "control protein" },
      inst { repr raw, mol aa, length 8, seq-data iupacaa "MKVLAAGG" }
    },
    set {
      class nuc-prot,
      descr { source { org { taxname "Homo sapiens" } } },
      seq-set {
        seq {
          id { local str "N" },
          descr { title "nuc N", molinfo { biomol genomic } },
          inst { repr seg, mol dna, length 30, ext seg { whole local str "X" } },
          annot { { data ftable {
            { data cdregion { frame one }, product whole local str "P", location int { from 0, to 17, id local str "N" } }
          } } }
        },
        seq {
          id { local str "P" },
          descr { molinfo { biomol peptide } },
          inst { repr raw, mol aa, length 6, seq-data iupacaa "MHASEH" },
          annot { { data ftable {
            { data prot { name { "hypothetical protein" } }, location whole local str "P" }
          } } }
        }
      }
    },
    seq {
      id { local str "D" },
      descr { title "after protein" },
      inst { repr raw, mol aa, length 6, seq-data iupacaa "MKVLAA" }
    }
  }
}
"#;
    let titles = titles_of(input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 4, "{titles:?}");
    assert_eq!(titles[0], "control protein");
    assert_eq!(titles[2], "hypothetical protein [Homo sapiens]");
    assert_eq!(titles[3], "after protein");
}

/// A delta Bioseq's `whole` piece names a PRF Seq-id by accession: the first title (the PRF
/// Bioseq's own) resolves and keeps the piece's length, and a later Bioseq (`Z`) then stops the
/// scope from finding that Seq-id. The NM title's CDS label walks the delta's map again and
/// uses the length kept in the map, with no new lookup (NCBI BLAST+ 2.17.0: rc 0,
/// `ref|NM_000500.1||Homo sapiens CDS (GENE500), mRNA`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:343-369
#[test]
fn a_kept_dynamic_name_length_is_used_after_the_scope_loses_it() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq {
      id { prf { name "PRF1119" } },
      descr { title "prf dna", molinfo { biomol genomic } },
      inst { repr raw, mol dna, length 30, seq-data iupacna "CGCACGCTTCAGAGCATGCCTCATGAGCGG" }
    },
    seq {
      id { genbank { accession "AB009400", version 1 } },
      descr { title "unordered delta", molinfo { biomol genomic, tech standard }, genbank { keywords { "UNORDERED" } } },
      inst { repr delta, mol dna, length 50, ext delta { loc whole prf { accession "PRF1119" }, literal { length 10 }, literal { length 10, seq-data iupacna "ACGTACGTAC" } } }
    },
    seq {
      id { local str "Z" },
      descr { title "z", molinfo { biomol genomic } },
      inst { repr ref, mol dna, length 10, ext ref int { from 0, to 9, id prf { name "OTHERPRF", accession "PRF2000" } } }
    },
    seq {
      id { other { accession "NM_000500", version 1 } },
      descr { molinfo { biomol mRNA }, source { org { taxname "Homo sapiens" } } },
      inst { repr raw, mol rna, length 30, seq-data iupacna "CGCACGCTTCAGAGCATGCCTCATGAGCGG" },
      annot { { data ftable {
        { data gene { locus "GENE500" }, location int { from 0, to 29, id other { accession "NM_000500", version 1 } } },
        { data cdregion { frame one }, product whole genbank { accession "AB009400", version 1 }, location int { from 0, to 29, id other { accession "NM_000500", version 1 } } }
      } } }
    },
    seq {
      id { local str "D" },
      descr { title "after dna" },
      inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" }
    }
  }
}
"#;
    let titles = titles_of(input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 5, "{titles:?}");
    assert_eq!(titles[0], "prf dna");
    assert_eq!(titles[3], "Homo sapiens CDS (GENE500), mRNA");
    assert_eq!(titles[4], "after dna");
}

/// An HTGS pooled-multiclone delta Bioseq whose `whole` piece is a Bioseq with a clone source
/// feature: the clone check of its title walks onto that Bioseq. The delta Bioseq has no
/// Seq-data, so makeblastdb never stores it and that title is never written; the title is made
/// with no refusal and the run stores the other Bioseq (NCBI BLAST+ 2.17.0: rc 0,
/// `gb|AB009300.1||raw dna`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:1407-1433
/// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:871-875
#[test]
fn a_clone_check_through_a_map_of_an_unstored_bioseq_is_not_refused() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq {
      id { genbank { accession "AB009300", version 1 } },
      descr { title "raw dna", molinfo { biomol genomic } },
      inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" },
      annot { { data ftable {
        { data biosrc { org { taxname "Homo sapiens" }, subtype { { subtype clone, name "CL1" } } }, location whole genbank { accession "AB009300", version 1 } }
      } } }
    },
    seq {
      id { genbank { accession "AB009400", version 1 } },
      descr { molinfo { biomol genomic, tech htgs-1 }, source { org { taxname "Homo sapiens" } }, genbank { keywords { "HTGS_POOLED_MULTICLONE" } } },
      inst { repr delta, mol dna, length 30, ext delta { loc whole genbank { accession "AB009300", version 1 }, literal { length 10 }, literal { length 10, seq-data iupacna "ACGTACGTAC" } } }
    }
  }
}
"#;
    let titles = titles_of(input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 2, "{titles:?}");
    assert_eq!(titles[0], "raw dna");
}

/// The `CompactLoc` of a `Seq-loc` in ASN.1 text, its Seq-ids interned in `interner`.
fn loc_of(text: &str, interner: &mut SeqIdInterner) -> CompactLoc {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let (loc, posts) = read_document(text.as_bytes(), named::SEQ_LOC, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    extract_loc(&loc.unwrap(), interner)
}

/// The handles that `CHandleRangeMap::AddLocation` makes of the Seq-loc text `text`: per
/// handle the union of its ranges and its flags (before, after, single, first minus, circular),
/// or `None` for a location under one handle that is not circular.
fn handles_of(text: &str) -> Option<Vec<(u64, u64, [bool; 5])>> {
    let more = loc_of(text, &mut SeqIdInterner::default()).more?;
    Some(
        more.handles
            .iter()
            .map(|h| {
                (
                    h.from,
                    h.to_open,
                    [h.before, h.after, h.single, h.first_minus, h.circular],
                )
            })
            .collect(),
    )
}

/// `MoreBefore` / `MoreAfter` come from switches of handle between consecutive ranges (`empty`
/// and `whole` ones included, none across the locations of an `equiv`); single strand needs every
/// range of the handle on the first one's strand (an `empty` range has none); a range that goes
/// back on the first strand makes the handle circular.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:94-182,246-279
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:115-209
#[test]
fn handle_ranges_record_switches_strands_and_circular_handles() {
    const M: u64 = WHOLE_TO_OPEN;
    let int = |from: u32, to: u32, strand: &str, id: &str| {
        format!("int {{ from {from}, to {to},{strand} id local str \"{id}\" }}")
    };
    let mix = |parts: &[String]| format!("Seq-loc ::= mix {{ {} }}", parts.join(", "));
    let (p, m) = (" strand plus,", " strand minus,");
    // N then B: N has MoreAfter, B MoreBefore.
    assert_eq!(
        handles_of(&mix(&[int(0, 9, p, "N"), int(0, 29, p, "B")])),
        Some(vec![
            (0, 10, [false, true, true, false, false]),
            (0, 30, [true, false, true, false, false]),
        ])
    );
    // B, N, B: both flags on both handles.
    assert_eq!(
        handles_of(&mix(&[
            int(0, 4, p, "B"),
            int(10, 24, p, "N"),
            int(5, 9, p, "B")
        ])),
        Some(vec![
            (0, 10, [true, true, true, false, false]),
            (10, 25, [true, true, true, false, false]),
        ])
    );
    // Minus first strand.
    assert_eq!(
        handles_of(&mix(&[int(15, 29, m, "B"), int(0, 14, m, "N")])),
        Some(vec![
            (15, 30, [false, true, true, true, false]),
            (0, 15, [true, false, true, true, false]),
        ])
    );
    // Another strand on N, or unknown before plus: not single strand.
    let mixed = handles_of(&mix(&[
        int(0, 9, p, "N"),
        int(0, 29, p, "B"),
        int(12, 14, m, "N"),
    ]));
    assert_eq!(
        mixed.unwrap()[0],
        (0, 15, [true, true, false, false, false])
    );
    let unknown = handles_of(&mix(&[
        int(0, 9, "", "N"),
        int(12, 14, p, "N"),
        int(0, 29, p, "B"),
    ]));
    assert_eq!(
        unknown.unwrap()[0],
        (0, 15, [false, true, false, false, false])
    );
    // An `empty` location is an empty range of unknown strand that still switches handle.
    assert_eq!(
        handles_of(
            "Seq-loc ::= mix { empty local str \"N\", int { from 0, to 29, id local str \"B\" } }"
        ),
        Some(vec![
            (M, M, [false, true, true, false, false]),
            (0, 30, [true, false, true, false, false]),
        ])
    );
    // `whole` is 0..2^32-1.
    assert_eq!(
        handles_of(
            "Seq-loc ::= mix { whole local str \"N\", int { from 0, to 29, id local str \"B\" } }"
        ),
        Some(vec![
            (0, M, [false, true, true, false, false]),
            (0, 30, [true, false, true, false, false]),
        ])
    );
    // No switch across the locations of an `equiv`.
    assert_eq!(
        handles_of(&format!(
            "Seq-loc ::= equiv {{ {}, {} }}",
            int(0, 9, p, "N"),
            int(0, 29, p, "B")
        )),
        Some(vec![
            (0, 10, [false, false, true, false, false]),
            (0, 30, [false, false, true, false, false]),
        ])
    );
    // Circular on one handle, plus and minus; going forward is not.
    assert_eq!(
        handles_of(&mix(&[int(20, 29, p, "N"), int(0, 9, p, "N")])),
        Some(vec![(0, 30, [false, false, true, false, true])])
    );
    assert_eq!(
        handles_of(&mix(&[int(0, 9, m, "N"), int(20, 29, m, "N")])),
        Some(vec![(0, 30, [false, false, true, true, true])])
    );
    assert_eq!(
        handles_of(&mix(&[int(0, 9, p, "N"), int(20, 29, p, "N")])),
        None
    );
}

/// The except text that turns the index's `MoreBefore` / `MoreAfter` off (substring,
/// case-sensitive; trans-splicing is looked for first).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_object.cpp:432-441
#[test]
fn except_text_modes_are_substrings() {
    assert_eq!(ExceptMode::of(None), ExceptMode::None);
    assert_eq!(
        ExceptMode::of(Some(b"a trans-splicing b")),
        ExceptMode::TransSplicing
    );
    assert_eq!(
        ExceptMode::of(Some(b"circular RNA; trans-splicing")),
        ExceptMode::TransSplicing
    );
    assert_eq!(
        ExceptMode::of(Some(b"circular RNA")),
        ExceptMode::CircularRna
    );
    assert_eq!(ExceptMode::of(Some(b"Circular RNA")), ExceptMode::None);
}

/// A nucleotide `N` with the feature table `ftable`, between `B` and the CDS product `P`, then a
/// protein `D` (the probes of the tie order, impl/fix7/tie/gen of PR #1675's records).
fn tie_probe(ftable: &str) -> String {
    tie_probe_in(false, ftable)
}

/// `tie_probe` with `N` declared before `B` when `n_first` (`nb` in impl/fix7/tie4/gen).
fn tie_probe_in(n_first: bool, ftable: &str) -> String {
    let raw = "inst { repr raw, mol dna, length 30, seq-data iupacna \
               \"ACGTACGTACGTACGTACGTACGTACGTAC\" }";
    let b = format!(
        "seq {{ id {{ local str \"B\" }}, descr {{ title \"b\", molinfo {{ biomol genomic }} }}, \
         {raw} }},\n"
    );
    let n = format!(
        "seq {{ id {{ local str \"N\" }}, descr {{ title \"n\", molinfo {{ biomol genomic }} }}, \
         {raw}, annot {{ {{ data ftable {ftable} }} }} }},\n"
    );
    let (first, second) = if n_first { (n, b) } else { (b, n) };
    format!("Bioseq-set ::= {{ class genbank, seq-set {{\n{first}{second}{PD_SEQS} }} }}\n")
}

/// The CDS product `P` and the protein `D` after it, which close the seq-set of every probe.
const PD_SEQS: &str =
    "seq { id { local str \"P\" }, descr { molinfo { biomol peptide } }, inst { repr \
     raw, mol aa, length 5, seq-data ncbieaa \"MKLVA\" } },\n\
     seq { id { local str \"D\" }, descr { title \"after prot\" }, inst { repr raw, mol aa, \
     length 5, seq-data ncbieaa \"MKLVA\" } }";

/// A nucleotide `N` (circular when `circular`) with the feature table `ftable`, then the CDS
/// product `P` and a protein `D` (the probes of impl/fix7/tie4/gen of PR #1675's records with no
/// `B`).
fn npd_probe(circular: bool, ftable: &str) -> String {
    let topology = if circular { ", topology circular" } else { "" };
    format!(
        "Bioseq-set ::= {{ class genbank, seq-set {{\n\
         seq {{ id {{ local str \"N\" }}, descr {{ title \"n\", molinfo {{ biomol genomic }} }}, \
         inst {{ repr raw, mol dna, length 30{topology}, seq-data iupacna \
         \"ACGTACGTACGTACGTACGTACGTACGTAC\" }}, annot {{ {{ data ftable {ftable} }} }} }},\n\
         {PD_SEQS} }} }}\n"
    )
}

/// The feature a CDS finds among features with equal scores follows the index keys: a handle
/// with `MoreBefore` / `MoreAfter` reaches the start / end of the sequence (minus: the other way
/// round), `whole` is 0..2^32-1, the except text turns the extension off in the index, and an
/// xref'd gene is collected by its extended key (NCBI BLAST+ 2.17.0, P's title of each probe).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:331-374
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:3352-3392
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1716-1759,1810-1821
#[test]
fn equal_score_features_follow_the_handle_range_keys() {
    let probes: [(&str, &str, &str); 18] = [
        (
            "t2_bx_bfirst_mid",
            r#"{ { data biosrc { org { taxname "Nsrc" } }, location int { from 5, to 24, strand plus, id local str "N" } },
            { data biosrc { org { taxname "Xsrc" } }, location mix { int { from 0, to 4, strand plus, id local str "B" }, int { from 10, to 24, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 10, to 19, strand plus, id local str "N" } } }"#,
            "unnamed protein product [Xsrc]",
        ),
        (
            "t3_bx_both_sides",
            r#"{ { data biosrc { org { taxname "Nsrc" } }, location int { from 0, to 19, strand plus, id local str "N" } },
            { data biosrc { org { taxname "Xsrc" } }, location mix { int { from 0, to 4, strand plus, id local str "B" }, int { from 10, to 19, strand plus, id local str "N" }, int { from 5, to 9, strand plus, id local str "B" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 10, to 19, strand plus, id local str "N" } } }"#,
            "unnamed protein product [Xsrc]",
        ),
        (
            "t4_bx_two_multi",
            r#"{ { data biosrc { org { taxname "Xb" } }, location mix { int { from 15, to 29, strand plus, id local str "B" }, int { from 0, to 14, strand plus, id local str "N" } } },
            { data biosrc { org { taxname "Xa" } }, location mix { int { from 0, to 14, strand plus, id local str "N" }, int { from 15, to 29, strand plus, id local str "B" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 0, to 14, strand plus, id local str "N" } } }"#,
            "unnamed protein product [Xa]",
        ),
        (
            "t4b_bx_two_multi_swap",
            r#"{ { data biosrc { org { taxname "Xa" } }, location mix { int { from 0, to 14, strand plus, id local str "N" }, int { from 15, to 29, strand plus, id local str "B" } } },
            { data biosrc { org { taxname "Xb" } }, location mix { int { from 15, to 29, strand plus, id local str "B" }, int { from 0, to 14, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 0, to 14, strand plus, id local str "N" } } }"#,
            "unnamed protein product [Xa]",
        ),
        (
            "t5_bx_minus_bfirst",
            r#"{ { data biosrc { org { taxname "Nsrc" } }, location int { from 0, to 29, strand minus, id local str "N" } },
            { data biosrc { org { taxname "Xsrc" } }, location mix { int { from 15, to 29, strand minus, id local str "B" }, int { from 0, to 14, strand minus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 0, to 14, strand minus, id local str "N" } } }"#,
            "unnamed protein product [Xsrc]",
        ),
        (
            "t6_bx_minus_nfirst",
            r#"{ { data biosrc { org { taxname "Nsrc" } }, location int { from 5, to 24, strand minus, id local str "N" } },
            { data biosrc { org { taxname "Xsrc" } }, location mix { int { from 10, to 24, strand minus, id local str "N" }, int { from 0, to 4, strand minus, id local str "B" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 10, to 19, strand minus, id local str "N" } } }"#,
            "unnamed protein product [Xsrc]",
        ),
        (
            "t7_bx_transsplice",
            r#"{ { data biosrc { org { taxname "Nsrc" } }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data biosrc { org { taxname "Xsrc" } }, except TRUE, location mix { int { from 0, to 14, strand plus, id local str "N" }, int { from 15, to 29, strand plus, id local str "B" } }, except-text "trans-splicing" },
            { data cdregion { frame one }, product whole local str "P", location int { from 0, to 14, strand plus, id local str "N" } } }"#,
            "unnamed protein product [Nsrc]",
        ),
        (
            "t7b_bx_circrna",
            r#"{ { data biosrc { org { taxname "Nsrc" } }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data biosrc { org { taxname "Xsrc" } }, except TRUE, location mix { int { from 0, to 14, strand plus, id local str "N" }, int { from 15, to 29, strand plus, id local str "B" } }, except-text "circular RNA" },
            { data cdregion { frame one }, product whole local str "P", location int { from 0, to 14, strand plus, id local str "N" } } }"#,
            "unnamed protein product [Nsrc]",
        ),
        (
            "t8_gt_nfirst",
            r#"{ { data gene { locus "G1" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G2" }, location mix { int { from 0, to 14, strand plus, id local str "N" }, int { from 15, to 29, strand plus, id local str "B" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 0, to 14, strand plus, id local str "N" } } }"#,
            "G1 gene product",
        ),
        (
            "t9_gt_bfirst_mid",
            r#"{ { data gene { locus "G1" }, location int { from 5, to 24, strand plus, id local str "N" } },
            { data gene { locus "G2" }, location mix { int { from 0, to 4, strand plus, id local str "B" }, int { from 10, to 24, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 10, to 19, strand plus, id local str "N" } } }"#,
            "G2 gene product",
        ),
        (
            "t10_bx_whole_vs_int",
            r#"{ { data biosrc { org { taxname "Isrc" } }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data biosrc { org { taxname "Wsrc" } }, location whole local str "N" },
            { data cdregion { frame one }, product whole local str "P", location int { from 0, to 14, strand plus, id local str "N" } } }"#,
            "unnamed protein product [Wsrc]",
        ),
        (
            "t10b_bx_whole_first",
            r#"{ { data biosrc { org { taxname "Wsrc" } }, location whole local str "N" },
            { data biosrc { org { taxname "Isrc" } }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location int { from 0, to 14, strand plus, id local str "N" } } }"#,
            "unnamed protein product [Wsrc]",
        ),
        (
            "t11_gt_whole_first",
            r#"{ { data gene { locus "Ga" }, location whole local str "N" },
            { data gene { locus "Gz" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location int { from 0, to 14, strand plus, id local str "N" } } }"#,
            "Gz gene product",
        ),
        (
            "t11b_gt_int_first",
            r#"{ { data gene { locus "Gz" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "Ga" }, location whole local str "N" },
            { data cdregion { frame one }, product whole local str "P", location int { from 0, to 14, strand plus, id local str "N" } } }"#,
            "Gz gene product",
        ),
        (
            "x1_xref_nfirst",
            r#"{ { id local id 1, data gene { locus "G" }, location mix { int { from 0, to 9, strand plus, id local str "N" }, int { from 0, to 29, strand plus, id local str "B" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 20, to 29, strand plus, id local str "N" }, xref { { id local id 1 } } } }"#,
            "G gene product",
        ),
        (
            "x2_xref_bfirst",
            r#"{ { id local id 1, data gene { locus "G" }, location mix { int { from 0, to 29, strand plus, id local str "B" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 20, to 29, strand plus, id local str "N" }, xref { { id local id 1 } } } }"#,
            "unnamed protein product",
        ),
        (
            "x3_xref_nfirst_minus",
            r#"{ { id local id 1, data gene { locus "G" }, location mix { int { from 0, to 9, strand minus, id local str "N" }, int { from 0, to 29, strand minus, id local str "B" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 20, to 29, strand minus, id local str "N" }, xref { { id local id 1 } } } }"#,
            "unnamed protein product",
        ),
        (
            "x4_xref_nfirst_mixed_strand",
            r#"{ { id local id 1, data gene { locus "G" }, location mix { int { from 0, to 9, strand plus, id local str "N" }, int { from 0, to 29, strand plus, id local str "B" }, int { from 12, to 14, strand minus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 20, to 29, strand plus, id local str "N" }, xref { { id local id 1 } } } }"#,
            "unnamed protein product",
        ),
    ];
    for (name, ftable, want) in probes {
        let titles = titles_of(&tie_probe(ftable)).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(titles.len(), 4, "{name}: {titles:?}");
        assert_eq!(titles[2], want, "{name}");
    }
}

/// Features NCBI orders by a range LOSAT does not model make an order tie: a source with pieces
/// under two Seq-ids of `N` among two (NCBI BLAST+ 2.17.0 names `Csrc` and `Nsrc`); a circular
/// source is modelled, and gets its title alone. The title is made with each first; the texts differ alone, so the
/// title carries the others with the tie's code (`AsnTitle`), which makeblastdb refuses where it
/// keeps the title. A source whose piece under the CDS's Seq-id does not hold the CDS is no
/// candidate (NCBI names it neither alone nor beside `Nsrc`), so no tie.
#[test]
fn equal_score_features_of_unmodeled_ranges_are_order_ties() {
    let order_tie = |input: &str, code: &str, ncbi: &str| {
        let titles = title_picks_of(input).unwrap();
        let p = &titles[2];
        assert_eq!(p.pick_order, Some(code), "{p:?}");
        assert!(!p.alternatives.is_empty() && p.gives(ncbi), "{p:?}");
    };
    let circular = r#"{ { data biosrc { org { taxname "Nsrc" } }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data biosrc { org { taxname "Csrc" } }, location mix { int { from 20, to 29, strand plus, id local str "N" }, int { from 0, to 19, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 10, to 19, strand plus, id local str "N" } } }"#;
    // The circular source is modelled (it goes first by the range NCBI gives it).
    let p = &title_picks_of(&tie_probe(circular)).unwrap()[2];
    assert_eq!(p.text, "unnamed protein product [Csrc]", "{p:?}");
    assert!(p.alternatives.is_empty() && p.pick_order.is_none(), "{p:?}");
    let two_ids = |hsrc: &str| {
        tie_probe(&format!(
            r#"{{ {{ data biosrc {{ org {{ taxname "Nsrc" }} }}, location int {{ from 0, to 29, strand plus, id local str "N" }} }},
            {{ data biosrc {{ org {{ taxname "Hsrc" }} }}, location mix {{ {hsrc} }} }},
            {{ data cdregion {{ frame one }}, product whole local str "P", location int {{ from 10, to 19, strand plus, id local str "N" }} }} }}"#
        ))
        .replace(
            "id { local str \"N\" }",
            "id { local str \"N\", genbank { accession \"AB000001\", version 1 } }",
        )
    };
    let gb = "id genbank { accession \"AB000001\", version 1 }";
    let holds_cds = format!(
        "int {{ from 10, to 19, strand plus, id local str \"N\" }}, int {{ from 0, to 19, strand plus, {gb} }}"
    );
    order_tie(
        &two_ids(&holds_cds),
        FEAT_MULTI_HANDLE,
        "unnamed protein product [Nsrc]",
    );
    let misses_cds = format!(
        "int {{ from 0, to 14, strand plus, id local str \"N\" }}, int {{ from 15, to 29, strand plus, {gb} }}"
    );
    let titles = title_picks_of(&two_ids(&misses_cds)).unwrap();
    assert_eq!(titles[2].text, "unnamed protein product [Nsrc]");
    assert!(titles[2].alternatives.is_empty(), "{:?}", titles[2]);
}

/// NCBI's sort of the genes that hold a CDS (`best_contained_gene`) decides by label only
/// between genes of the same intervals: two of one location and other labels beside a gene of
/// another location and the same diff make it no strict weak order, and each gene may be first
/// (`FEAT_LABEL_SORT`). A gene whose place LOSAT does not model may have any diff; genes of the
/// same label, or all of one location, leave the order strict weak.
#[test]
fn genes_of_one_location_and_other_labels_beside_another_make_a_sort_tie() {
    let c = |diff: u64, odd: bool| (diff, (0, 0), 0, odd.then_some(FEAT_CIRCULAR));
    let labels = |l: &[&str]| l.iter().map(|s| s.as_bytes().to_vec()).collect::<Vec<_>>();
    let tie = (Some(FEAT_LABEL_SORT), vec![true; 3]);
    let zmb = labels(&["z", "m", "b"]);
    let same = [c(5, false), c(5, false), c(5, false)];
    assert_eq!(label_sort_odd(&same, &[0, 0, 1], &zmb), tie);
    let other_diff = [c(5, false), c(5, false), c(7, false)];
    assert_eq!(
        label_sort_odd(&other_diff, &[0, 0, 1], &zmb),
        (None, vec![false; 3])
    );
    let odd_other = [c(5, false), c(5, false), c(7, true)];
    assert_eq!(label_sort_odd(&odd_other, &[0, 0, 1], &zmb), tie);
    let one_label = [c(5, false), c(5, true), c(5, false)];
    assert_eq!(
        label_sort_odd(&one_label, &[0, 0, 1], &labels(&["m", "m", "b"])),
        (Some(FEAT_CIRCULAR), vec![false, true, false])
    );
    assert_eq!(
        label_sort_odd(&same[..2], &[0, 0], &labels(&["z", "m"])),
        (None, vec![false; 2])
    );
}

/// A piece `from`..`to` on the plus strand of Bioseq `id`, as an ASN.1 `int`.
fn plus_int(from: u32, to: u32, id: &str) -> String {
    format!("int {{ from {from}, to {to}, strand plus, id local str \"{id}\" }}")
}

/// A CDS on `N` and `B` (`cnb`: N 10-19 then B 0-4; `cbn`: the other way round) held alike by
/// features on both Bioseqs (`a`: N then B; `b`: B then N), with `B` or `N` declared first.
/// NCBI searches first the Bioseq whose Seq-id handle comes first in memory. A gene has to pass
/// `CFeatTree`'s fast check on that Bioseq: the four gene probes name the same gene either way
/// (NCBI BLAST+ 2.17.0), while one gene that passes on one of the Bioseqs only is the gene in one
/// declaration order and no gene in the other (`cnb`: `Gb` with B first, none with N first;
/// `cbn`: none with B first, `Ga` with N first). Two sources are ordered by their ranges on that
/// Bioseq (NCBI: `Xb` with B first, `Xa` with N first). LOSAT makes the title with each first
/// Bioseq: picks that change it make an order tie (`FEAT_HANDLE_ORDER`, refused where makeblastdb
/// keeps the title), and one that every first Bioseq gives is the title (impl/fix7/tie4/gen `m_*`
/// and `t5b_*` of PR #1675's records).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:2924-2925,3352-3366,3432-3442
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1810-1821,2488-2491,2613-2632
#[test]
fn a_cds_on_two_bioseqs_takes_the_pick_of_either_first_bioseq() {
    let two =
        |a: &str, b: &str| format!("mix {{ {}, {} }}", plus_int(0, 29, a), plus_int(0, 29, b));
    let cds = |loc: String| {
        format!(
            "{{ data cdregion {{ frame one }}, product whole local str \"P\", location {loc} }}"
        )
    };
    let cnb = cds(format!(
        "mix {{ {}, {} }}",
        plus_int(10, 19, "N"),
        plus_int(0, 4, "B")
    ));
    let cbn = cds(format!(
        "mix {{ {}, {} }}",
        plus_int(0, 4, "B"),
        plus_int(10, 19, "N")
    ));
    let gene = |locus: &str, loc: String| {
        format!("{{ data gene {{ locus \"{locus}\" }}, location {loc} }}")
    };
    let src = |name: &str, loc: String| {
        format!("{{ data biosrc {{ org {{ taxname \"{name}\" }} }}, location {loc} }}")
    };
    let (ga, gb) = (gene("Ga", two("N", "B")), gene("Gb", two("B", "N")));
    let (xa, xb) = (src("Xa", two("N", "B")), src("Xb", two("B", "N")));
    let xa_short = src(
        "Xa",
        format!(
            "mix {{ {}, {} }}",
            plus_int(0, 29, "N"),
            plus_int(0, 20, "B")
        ),
    );
    // NCBI's title of P: the one title of every first Bioseq (`One`), or one of the order tie's
    // (`Tie`, `FEAT_HANDLE_ORDER`).
    enum Want {
        One(&'static str),
        Tie(&'static str),
    }
    use Want::{One, Tie};
    let probes: [(&str, bool, Vec<&String>, &String, Want); 15] = [
        (
            "m_gene_bn_cnb",
            false,
            vec![&gb, &ga],
            &cnb,
            One("Ga gene product"),
        ),
        (
            "m_gene_bn_cbn",
            false,
            vec![&gb, &ga],
            &cbn,
            One("Gb gene product"),
        ),
        (
            "m_gene_nb_cnb",
            true,
            vec![&gb, &ga],
            &cnb,
            One("Ga gene product"),
        ),
        (
            "m_gene_nb_cbn",
            true,
            vec![&gb, &ga],
            &cbn,
            One("Gb gene product"),
        ),
        (
            "m_gene_bn_cnb_one",
            false,
            vec![&gb],
            &cnb,
            Tie("Gb gene product"),
        ),
        (
            "t5b_gene_nb_cnb_one",
            true,
            vec![&gb],
            &cnb,
            Tie("unnamed protein product"),
        ),
        (
            "t5b_gene_bn_cbn_one",
            false,
            vec![&ga],
            &cbn,
            Tie("unnamed protein product"),
        ),
        (
            "t5b_gene_nb_cbn_one",
            true,
            vec![&ga],
            &cbn,
            Tie("Ga gene product"),
        ),
        (
            "m_src_bn_cnb",
            false,
            vec![&xb, &xa],
            &cnb,
            Tie("unnamed protein product [Xb]"),
        ),
        (
            "m_src_bn_cbn",
            false,
            vec![&xb, &xa],
            &cbn,
            Tie("unnamed protein product [Xb]"),
        ),
        (
            "m_src_nb_cnb",
            true,
            vec![&xb, &xa],
            &cnb,
            Tie("unnamed protein product [Xa]"),
        ),
        (
            "m_src_nb_cbn",
            true,
            vec![&xb, &xa],
            &cbn,
            Tie("unnamed protein product [Xa]"),
        ),
        (
            "m_src_bn_cnb_one",
            false,
            vec![&xa],
            &cnb,
            One("unnamed protein product [Xa]"),
        ),
        (
            "m_src_bn_cnb_nodiff",
            false,
            vec![&xb, &xa_short],
            &cnb,
            One("unnamed protein product [Xa]"),
        ),
        (
            "t5b_src_nb_cnb_one",
            true,
            vec![&xa],
            &cnb,
            One("unnamed protein product [Xa]"),
        ),
    ];
    for (name, n_first, feats, cds, want) in probes {
        let mut table: Vec<&str> = feats.iter().map(|f| f.as_str()).collect();
        table.push(cds);
        let input = tie_probe_in(n_first, &format!("{{ {} }}", table.join(", ")));
        let titles = title_picks_of(&input).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let p = &titles[2];
        match want {
            One(want) => {
                assert_eq!(p.text, want, "{name}");
                assert!(p.alternatives.is_empty(), "{name}: {p:?}");
            }
            Tie(ncbi) => {
                assert_eq!(p.pick_order, Some(FEAT_HANDLE_ORDER), "{name}: {p:?}");
                assert!(!p.alternatives.is_empty() && p.gives(ncbi), "{name}: {p:?}");
            }
        }
    }
}

/// `CFeatTree`'s fast check holds for a CDS under one Seq-id too: a `whole` CDS (0..2^32-1) is
/// no subrange of a gene over the whole sequence, so NCBI names no gene, while a `whole` gene
/// holds a CDS. The strand retry of a trans-splicing CDS of mixed strands skips a gene under more
/// than one Seq-id, even one with the smaller diff (NCBI BLAST+ 2.17.0; impl/fix7/tie4/gen
/// `t5b_*` of PR #1675's records).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1706-1727,2488-2491,2627-2632,2659-2662
#[test]
fn the_fast_check_and_the_strand_retry_follow_cfeattree() {
    let cds = |loc: &str| {
        format!(
            "{{ data cdregion {{ frame one }}, product whole local str \"P\", location {loc} }}"
        )
    };
    let ts = format!(
        "{{ data cdregion {{ frame one }}, except TRUE, product whole local str \"P\", location \
         mix {{ {}, int {{ from 15, to 19, strand minus, id local str \"N\" }} }}, except-text \
         \"trans-splicing\" }}",
        plus_int(10, 14, "N")
    );
    let g_multi = format!(
        "{{ data gene {{ locus \"Ga\" }}, location mix {{ {}, {} }} }}",
        plus_int(0, 29, "N"),
        plus_int(0, 29, "B")
    );
    let g_multi_short = format!(
        "{{ data gene {{ locus \"Ga\" }}, location mix {{ {}, {} }} }}",
        plus_int(8, 21, "N"),
        plus_int(0, 0, "B")
    );
    let g_single = format!(
        "{{ data gene {{ locus \"Gs\" }}, location {} }}",
        plus_int(0, 29, "N")
    );
    let probes: [(&str, String, &str); 5] = [
        (
            "t5b_w_cds_whole",
            format!(
                "{{ {{ data gene {{ locus \"G\" }}, location {} }}, {} }}",
                plus_int(0, 29, "N"),
                cds("whole local str \"N\"")
            ),
            "unnamed protein product",
        ),
        (
            "t5b_w_gene_whole",
            format!(
                "{{ {{ data gene {{ locus \"GW\" }}, location whole local str \"N\" }}, {} }}",
                cds(&plus_int(10, 19, "N"))
            ),
            "GW gene product",
        ),
        (
            "t5b_ts_gene_multi",
            format!("{{ {g_multi}, {ts} }}"),
            "unnamed protein product",
        ),
        (
            "t5b_ts_gene_single",
            format!("{{ {g_single}, {ts} }}"),
            "Gs gene product",
        ),
        (
            "t5b_ts_gene_both",
            format!("{{ {g_single}, {g_multi_short}, {ts} }}"),
            "Gs gene product",
        ),
    ];
    for (name, ftable, want) in probes {
        let titles = titles_of(&tie_probe(&ftable)).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(titles[2], want, "{name}");
    }
}

/// The ends `CFeatTree` reads of a location (`CSeq_loc::GetStrand`, then `GetStart` and `GetStop`
/// with `eExtreme_Biological`) and the total ranges of its sub-locations (`CompareSubLoc`): a
/// `mix` starts at its first sub-location that is not `null`, a minus `int` or `packed-int` at a
/// `to`; `GetStrand` gives `other` for a sub-location with no Seq-id or with another strand and
/// throws for an `equiv`; a nested sub-location with an inverted `int` or under another Seq-id
/// has an empty total range, a flat inverted `int` its own.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:429-530,688-858,882-1008
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc_mix.cpp:57-117,219-273
#[test]
fn locations_give_biological_ends_and_sub_location_ranges() {
    const M: u32 = u32::MAX;
    const E: (u64, u64) = EMPTY_RANGE;
    let iv = |from: u32, to: u32, strand: &str, id: &str| {
        format!("{{ from {from}, to {to},{strand} id local str \"{id}\" }}")
    };
    let int = |from: u32, to: u32, strand: &str| format!("int {}", iv(from, to, strand, "N"));
    let (p, m) = (" strand plus,", " strand minus,");
    let ends = |start: u32, stop: u32, reverse: bool| BioEnds::Ends {
        start,
        stop,
        reverse,
    };
    let of = |text: String| {
        let loc = loc_of(
            &format!("Seq-loc ::= {text}"),
            &mut SeqIdInterner::default(),
        );
        let stored = loc.sub_ranges.is_some();
        (
            loc.bio_ends,
            loc.sub_loc_ranges().collect::<Vec<_>>(),
            stored,
        )
    };
    assert_eq!(
        of(format!(
            "mix {{ null NULL, {}, {} }}",
            int(5, 9, p),
            int(20, 29, "")
        )),
        (ends(5, 29, false), vec![E, (5, 10), (20, 30)], true)
    );
    assert_eq!(
        of(format!("mix {{ {}, {} }}", int(0, 9, p), int(20, 29, p))),
        (ends(0, 29, false), vec![(0, 10), (20, 30)], false)
    );
    assert_eq!(
        of(format!(
            "packed-int {{ {}, {} }}",
            iv(20, 29, m, "N"),
            iv(0, 9, m, "N")
        )),
        (ends(29, 0, true), vec![(20, 30), (0, 10)], false)
    );
    assert_eq!(of(int(3, 7, m)), (ends(7, 3, true), Vec::new(), false));
    assert_eq!(
        of("whole local str \"N\"".to_string()),
        (ends(0, M - 1, false), Vec::new(), false)
    );
    assert_eq!(
        of(format!("mix {{ empty local str \"N\", {} }}", int(5, 9, p))),
        (ends(M, 9, false), vec![E, (5, 10)], true)
    );
    assert_eq!(
        of(format!("mix {{ {}, mix {{ null NULL }} }}", int(0, 9, p))),
        (BioEnds::Other, vec![(0, 10), E], true)
    );
    assert_eq!(
        of(format!("mix {{ {}, {} }}", int(0, 9, p), int(20, 29, m))),
        (BioEnds::Other, vec![(0, 10), (20, 30)], false)
    );
    assert_eq!(
        of(format!(
            "mix {{ {}, equiv {{ {} }} }}",
            int(0, 9, p),
            int(20, 29, p)
        )),
        (BioEnds::Throws, vec![(0, 10), (20, 30)], false)
    );
    assert_eq!(
        of(format!("equiv {{ {} }}", int(20, 29, p))).0,
        BioEnds::Throws
    );
    assert_eq!(
        of(format!(
            "mix {{ {}, mix {{ {} }} }}",
            int(15, 12, p),
            int(15, 12, p)
        )),
        (ends(15, 12, false), vec![(15, 13), E], true)
    );
    assert_eq!(
        of(format!(
            "mix {{ {}, mix {{ {}, int {} }} }}",
            int(0, 9, p),
            int(20, 29, p),
            iv(0, 4, p, "B")
        ))
        .1,
        vec![(0, 10), E]
    );
}

/// `CFeatTree` splits a location under one Seq-id that starts after it stops on its strand at the
/// origin of a circular Bioseq (`G2` of impl/fix7/tie4/gen/c_split_circular.asn, and on the minus
/// strand), and not on a linear one or when it starts before it stops. A location whose
/// `GetStrand` throws is not split (`best_gene_for_cds` names no gene for it). LOSAT refuses a
/// split on a circular Bioseq of unset length.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1290-1305,1762-1806
#[test]
fn cfeat_tree_splits_locations_over_the_origin_of_circular_bioseqs() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let entries = |loc: &str, circular: bool, length: Option<u64>| {
        let mut index = TseFeatureIndex::default();
        let loc = loc_of(&format!("Seq-loc ::= {loc}"), &mut index.interner);
        let key = index.interner.keys[loc.first_id.unwrap() as usize].clone();
        index.id_to_bioseq.insert(key.unwrap(), 0);
        let topology = if circular { ", topology circular" } else { "" };
        let text = format!("Seq-inst ::= {{ repr raw, mol dna{topology} }}");
        let (inst, posts) = read_document(text.as_bytes(), named::SEQ_INST, Names::STRATEGY);
        assert!(posts.is_empty(), "{posts:?}");
        index.record_bioseq(0, length, &inst.unwrap());
        let n = ParsedSeqId::Local(ObjectId::Str(b"N".to_vec()));
        index.build_indices(&[std::slice::from_ref(&n)]);
        index
            .cfeat_tree_entries(&loc, 0)
            .map(|e| e.ranges().to_vec())
    };
    let int = |from: u32, to: u32, strand: &str| {
        format!("int {{ from {from}, to {to},{strand} id local str \"N\" }}")
    };
    let (p, m) = (" strand plus,", " strand minus,");
    let g2 = format!("mix {{ {}, {} }}", int(20, 29, ""), int(0, 9, p));
    assert_eq!(entries(&g2, true, Some(30)), Ok(vec![(0, 10), (20, 30)]));
    assert_eq!(entries(&g2, false, Some(30)), Ok(vec![(0, 30)]));
    let minus = format!("mix {{ {}, {} }}", int(0, 9, m), int(20, 29, m));
    assert_eq!(entries(&minus, true, Some(30)), Ok(vec![(0, 10), (20, 30)]));
    assert_eq!(entries(&int(5, 24, p), true, Some(30)), Ok(vec![(5, 25)]));
    let refused = Err(Thrown::Unmodeled(FEAT_CIRCULAR));
    assert_eq!(entries(&g2, true, None), refused);
    assert_eq!(entries(&int(5, 24, p), true, None), Ok(vec![(5, 25)]));
    let equiv = format!("equiv {{ {} }}", int(5, 24, p));
    assert_eq!(entries(&equiv, true, Some(30)), Ok(vec![(5, 25)]));
    assert_eq!(entries(&equiv, false, Some(30)), Ok(vec![(5, 25)]));
}

/// The gene of a CDS follows `CFeatTree`'s scan on the CDS's first Bioseq (NCBI BLAST+ 2.17.0,
/// P's title of each probe of impl/fix7/tie4/gen of PR #1675's records): every gene takes its
/// best pair of a CDS range and a gene range, a gene over the origin of a circular `N` has a
/// range on each side of it, the best pair of all wins and equal pairs follow the `CFeat_CI`
/// order (16 equal genes in `t5a_sort16`). No gene is named when the CDS, or a gene that the
/// CDS collects, has a location under one Seq-id whose `GetStrand` throws (an `equiv`, also
/// inside a `mix`); a gene apart from the CDS is not collected (`t6d_eqg_apart`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1647-1663,1741-1759,1762-1806
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1850-1877,2488-2491,2531-2700
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:3171-3209,3250-3256
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2025-2033
#[test]
fn the_gene_of_a_cds_follows_the_cfeattree_scan() {
    let probes: [(&str, bool, &str, &str); 29] = [
        (
            "c_split_circular",
            true,
            r#"{ { data gene { locus "G1" }, location int { from 5, to 24, strand plus, id local str "N" } },
            { data gene { locus "G2" }, location mix { int { from 20, to 29, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" } } }"#,
            "G2 gene product",
        ),
        (
            "c_split_circular_g2first",
            true,
            r#"{ { data gene { locus "G2" }, location mix { int { from 20, to 29, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data gene { locus "G1" }, location int { from 5, to 24, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" } } }"#,
            "G2 gene product",
        ),
        (
            "c_split_circular_plus",
            true,
            r#"{ { data gene { locus "G1" }, location int { from 5, to 24, strand plus, id local str "N" } },
            { data gene { locus "G2" }, location mix { int { from 20, to 29, strand plus, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" } } }"#,
            "G2 gene product",
        ),
        (
            "c_split_circular_minus",
            true,
            r#"{ { data gene { locus "G1" }, location int { from 5, to 24, strand minus, id local str "N" } },
            { data gene { locus "G2" }, location mix { int { from 0, to 9, strand minus, id local str "N" }, int { from 20, to 29, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand minus, id local str "N" } } }"#,
            "G1 gene product",
        ),
        (
            "c_split_circular_one",
            true,
            r#"{ { data gene { locus "G2" }, location mix { int { from 20, to 29, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" } } }"#,
            "G2 gene product",
        ),
        (
            "c_split_linear",
            false,
            r#"{ { data gene { locus "G1" }, location int { from 5, to 24, strand plus, id local str "N" } },
            { data gene { locus "G2" }, location mix { int { from 20, to 29, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" } } }"#,
            "G1 gene product",
        ),
        (
            "c_split_linear_g2first",
            false,
            r#"{ { data gene { locus "G2" }, location mix { int { from 20, to 29, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data gene { locus "G1" }, location int { from 5, to 24, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" } } }"#,
            "G1 gene product",
        ),
        (
            "c_split_linear_plus",
            false,
            r#"{ { data gene { locus "G1" }, location int { from 5, to 24, strand plus, id local str "N" } },
            { data gene { locus "G2" }, location mix { int { from 20, to 29, strand plus, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" } } }"#,
            "G1 gene product",
        ),
        (
            "c_cdsx_circular",
            true,
            r#"{ { data gene { locus "Ga" }, location mix { int { from 25, to 29, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data gene { locus "Gb" }, location mix { int { from 20, to 29, id local str "N" }, int { from 0, to 4, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location mix { int { from 25, to 29, id local str "N" }, int { from 0, to 4, strand plus, id local str "N" } } } }"#,
            "Gb gene product",
        ),
        (
            "c_cdsx_linear",
            false,
            r#"{ { data gene { locus "Ga" }, location mix { int { from 25, to 29, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data gene { locus "Gb" }, location mix { int { from 20, to 29, id local str "N" }, int { from 0, to 4, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location mix { int { from 25, to 29, id local str "N" }, int { from 0, to 4, strand plus, id local str "N" } } } }"#,
            "Gb gene product",
        ),
        (
            "t5a_key_circular",
            true,
            r#"{ { data gene { locus "Ga" }, location mix { int { from 25, to 29, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data gene { locus "Gb" }, location mix { int { from 24, to 28, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 2, to 6, strand plus, id local str "N" } } }"#,
            "Ga gene product",
        ),
        (
            "t5a_key_linear",
            false,
            r#"{ { data gene { locus "Ga" }, location mix { int { from 25, to 29, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data gene { locus "Gb" }, location mix { int { from 24, to 28, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location int { from 2, to 6, strand plus, id local str "N" } } }"#,
            "Gb gene product",
        ),
        (
            "t5a_hz_circular",
            true,
            r#"{ { data gene { locus "G" }, location mix { int { from 20, to 29, strand plus, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location mix { int { from 5, to 9, strand plus, id local str "N" }, int { from 22, to 27, strand plus, id local str "N" } } } }"#,
            "unnamed protein product",
        ),
        (
            "t5a_hz_circular_unset",
            true,
            r#"{ { data gene { locus "G" }, location mix { int { from 20, to 29, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location mix { int { from 5, to 9, strand plus, id local str "N" }, int { from 22, to 27, strand plus, id local str "N" } } } }"#,
            "unnamed protein product",
        ),
        (
            "t5a_hz_linear",
            false,
            r#"{ { data gene { locus "G" }, location mix { int { from 20, to 29, strand plus, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location mix { int { from 5, to 9, strand plus, id local str "N" }, int { from 22, to 27, strand plus, id local str "N" } } } }"#,
            "G gene product",
        ),
        (
            "t5a_hz_linear_unset",
            false,
            r#"{ { data gene { locus "G" }, location mix { int { from 20, to 29, id local str "N" }, int { from 0, to 9, strand plus, id local str "N" } } },
            { data cdregion { frame one }, product whole local str "P", location mix { int { from 5, to 9, strand plus, id local str "N" }, int { from 22, to 27, strand plus, id local str "N" } } } }"#,
            "G gene product",
        ),
        (
            "t5a_ord_circular",
            true,
            r#"{ { data gene { locus "Ga" }, location mix { int { from 22, to 29, id local str "N" }, int { from 0, to 3, strand plus, id local str "N" } } },
            { data gene { locus "Gb" }, location int { from 18, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location int { from 22, to 27, strand plus, id local str "N" } } }"#,
            "Gb gene product",
        ),
        (
            "t5a_ord_circular_plus",
            true,
            r#"{ { data gene { locus "Ga" }, location mix { int { from 22, to 29, strand plus, id local str "N" }, int { from 0, to 3, strand plus, id local str "N" } } },
            { data gene { locus "Gb" }, location int { from 18, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location int { from 22, to 27, strand plus, id local str "N" } } }"#,
            "Gb gene product",
        ),
        (
            "t5a_ord_linear",
            false,
            r#"{ { data gene { locus "Ga" }, location mix { int { from 22, to 29, id local str "N" }, int { from 0, to 3, strand plus, id local str "N" } } },
            { data gene { locus "Gb" }, location int { from 18, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location int { from 22, to 27, strand plus, id local str "N" } } }"#,
            "Ga gene product",
        ),
        (
            "t5a_ord_linear_plus",
            false,
            r#"{ { data gene { locus "Ga" }, location mix { int { from 22, to 29, strand plus, id local str "N" }, int { from 0, to 3, strand plus, id local str "N" } } },
            { data gene { locus "Gb" }, location int { from 18, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location int { from 22, to 27, strand plus, id local str "N" } } }"#,
            "Ga gene product",
        ),
        (
            "t5a_one_cdsx_circular",
            true,
            r#"{ { data gene { locus "G" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location mix { int { from 25, to 29, strand plus, id local str "N" }, int { from 0, to 4, strand plus, id local str "N" } } } }"#,
            "G gene product",
        ),
        (
            "t5a_one_cdsxu_circular",
            true,
            r#"{ { data gene { locus "G" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location mix { int { from 25, to 29, id local str "N" }, int { from 0, to 4, strand plus, id local str "N" } } } }"#,
            "G gene product",
        ),
        (
            "t5a_sort16",
            false,
            r#"{ { data gene { locus "G01" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G02" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G03" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G04" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G05" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G06" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G07" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G08" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G09" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G10" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G11" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G12" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G13" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G14" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G15" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data gene { locus "G16" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location int { from 10, to 19, strand plus, id local str "N" } } }"#,
            "G01 gene product",
        ),
        (
            "t6d_eqg_linear",
            false,
            r#"{ { data gene { locus "G1" }, location equiv { int { from 5, to 24, strand plus, id local str "N" } } },
            { data gene { locus "G2" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location int { from 10, to 19, strand plus, id local str "N" } } }"#,
            "unnamed protein product",
        ),
        (
            "t6d_eqg_circular",
            true,
            r#"{ { data gene { locus "G1" }, location equiv { int { from 5, to 24, strand plus, id local str "N" } } },
            { data gene { locus "G2" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location int { from 10, to 19, strand plus, id local str "N" } } }"#,
            "unnamed protein product",
        ),
        (
            "t6d_eqg_far",
            false,
            r#"{ { data gene { locus "Gx" }, location equiv { int { from 15, to 29, strand plus, id local str "N" } } },
            { data gene { locus "G" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location int { from 10, to 19, strand plus, id local str "N" } } }"#,
            "unnamed protein product",
        ),
        (
            "t6d_eqg_apart",
            false,
            r#"{ { data gene { locus "Gx" }, location equiv { int { from 25, to 29, strand plus, id local str "N" } } },
            { data gene { locus "G" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location int { from 10, to 19, strand plus, id local str "N" } } }"#,
            "G gene product",
        ),
        (
            "t6d_eqm_linear",
            false,
            r#"{ { data gene { locus "G1" }, location mix { int { from 0, to 4, strand plus, id local str "N" }, equiv { int { from 5, to 24, strand plus, id local str "N" } } } },
            { data gene { locus "G2" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location int { from 10, to 19, strand plus, id local str "N" } } }"#,
            "unnamed protein product",
        ),
        (
            "t6d_eqc_linear",
            false,
            r#"{ { data gene { locus "G" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location equiv { int { from 10, to 19, strand plus, id local str "N" } } } }"#,
            "unnamed protein product",
        ),
    ];
    for (name, circular, ftable, want) in probes {
        let titles =
            titles_of(&npd_probe(circular, ftable)).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(titles, ["n", want, "after prot"], "{name}");
    }
}

/// Genes that hold a CDS alike out of more than 16 gene ranges make an order tie
/// (`FEAT_SORT_ORDER`: NCBI BLAST+ 2.17.0 names `G09` of the 17 equal genes of
/// impl/fix7/tie4/gen/t5a_sort17.asn, as its sort orders them): the title is made with each gene
/// first, and makeblastdb refuses it where it keeps the title. Two equal genes split over the
/// origin of a circular `N` are no tie (`t7_cg_ab`: `Ga`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1762-1806,2531-2700
#[test]
fn equal_gene_pairs_of_unmodeled_orders_are_order_ties() {
    let order_tie = |input: &str, code: &str, picks: &[&str]| {
        let titles = title_picks_of(input).unwrap();
        let p = &titles[1];
        assert_eq!(p.pick_order, Some(code), "{p:?}");
        assert_eq!(p.alternatives.len() + 1, picks.len(), "{p:?}");
        assert!(picks.iter().all(|t| p.gives(t)), "{p:?}");
    };
    let gene =
        |locus: &str, loc: &str| format!("{{ data gene {{ locus \"{locus}\" }}, location {loc} }}");
    let cds = |loc: &str| {
        format!(
            "{{ data cdregion {{ frame one }}, product whole local str \"P\", location {loc} }}"
        )
    };
    let genes: Vec<String> = (1..=17)
        .map(|i| gene(&format!("G{i:02}"), &plus_int(0, 29, "N")))
        .collect();
    let sort17 = format!(
        "{{ {}, {} }}",
        genes.join(", "),
        cds(&plus_int(10, 19, "N"))
    );
    let sort17_picks: Vec<String> = (1..=17).map(|i| format!("G{i:02} gene product")).collect();
    let sort17_picks: Vec<&str> = sort17_picks.iter().map(String::as_str).collect();
    order_tie(&npd_probe(false, &sort17), FEAT_SORT_ORDER, &sort17_picks);
    let over = format!(
        "mix {{ {}, {} }}",
        plus_int(20, 29, "N"),
        plus_int(0, 9, "N")
    );
    let split = format!(
        "{{ {}, {}, {} }}",
        gene("Ga", &over),
        gene("Gb", &over),
        cds(&plus_int(5, 9, "N"))
    );
    // A split gene twice on a circular `N` is modelled: both genes have the range of the wrap
    // and the order of equal features names `Ga` (impl/fix7/tie4/gen `t7_cg_ab`).
    let titles = title_picks_of(&npd_probe(true, &split)).unwrap();
    assert_eq!(titles[1].text, "Ga gene product", "{:?}", titles[1]);
    assert!(
        titles[1].alternatives.is_empty() && titles[1].pick_order.is_none(),
        "{:?}",
        titles[1]
    );
}

/// A circular or split gene or source is ordered by the range `CFeat_CI` gives it: on a circular
/// Bioseq a location that goes back over the origin has the range from its left end of the
/// pieces after the wrap to the right end of the pieces before it (the first piece's strand
/// decides which two ends), on a linear one the range of all pieces. The order of features of
/// equal range follows it, so the pick is one title with no order tie (NCBI BLAST+ 2.17.0, P's
/// title of impl/fix7/tie4/gen `t7_cg_*` and `t7_co_*` of PR #1675's records).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:1366-1383,3343-3384
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:115-209,299-327
#[test]
fn circular_and_split_features_order_by_the_range_cfeat_ci_gives() {
    let at = |parts: &[(u32, u32)], strand: &str| {
        let ints: Vec<String> = parts
            .iter()
            .map(|&(a, b)| {
                format!("int {{ from {a}, to {b}, strand {strand}, id local str \"N\" }}")
            })
            .collect();
        format!("mix {{ {} }}", ints.join(", "))
    };
    let gene =
        |locus: &str, loc: &str| format!("{{ data gene {{ locus \"{locus}\" }}, location {loc} }}");
    let src = |name: &str, loc: &str| {
        format!("{{ data biosrc {{ org {{ taxname \"{name}\" }} }}, location {loc} }}")
    };
    let cds = |strand: &str| {
        format!(
            "{{ data cdregion {{ frame one }}, product whole local str \"P\", location int {{ \
             from 5, to 9, strand {strand}, id local str \"N\" }} }}"
        )
    };
    // (circular, strand, first feature's pieces, second feature's pieces, the pick)
    type Case<'a> = (bool, &'a str, &'a [(u32, u32)], &'a [(u32, u32)], &'a str);
    let cases: [(&str, Case); 12] = [
        (
            "t7_co_glin_ab",
            (
                false,
                "plus",
                &[(25, 29), (0, 14)],
                &[(20, 29), (0, 9)],
                "Gb",
            ),
        ),
        (
            "t7_co_glin_ba",
            (
                false,
                "plus",
                &[(20, 29), (0, 9)],
                &[(25, 29), (0, 14)],
                "Ga",
            ),
        ),
        (
            "t7_co_gcir_ab",
            (true, "plus", &[(25, 29), (0, 9)], &[(15, 19), (0, 9)], "Gb"),
        ),
        (
            "t7_co_gcir_ba",
            (true, "plus", &[(15, 19), (0, 9)], &[(25, 29), (0, 9)], "Ga"),
        ),
        (
            "t7_co_glin_mab",
            (
                false,
                "minus",
                &[(0, 14), (25, 29)],
                &[(0, 9), (20, 29)],
                "Gb",
            ),
        ),
        (
            "t7_co_glin_mba",
            (
                false,
                "minus",
                &[(0, 9), (20, 29)],
                &[(0, 14), (25, 29)],
                "Ga",
            ),
        ),
        (
            "t7_co_scir_ab",
            (
                true,
                "plus",
                &[(25, 29), (0, 14)],
                &[(20, 29), (0, 9)],
                "Sb",
            ),
        ),
        (
            "t7_co_scir_ba",
            (
                true,
                "plus",
                &[(20, 29), (0, 9)],
                &[(25, 29), (0, 14)],
                "Sa",
            ),
        ),
        (
            "t7_co_slin_ab",
            (
                false,
                "plus",
                &[(25, 29), (0, 14)],
                &[(20, 29), (0, 9)],
                "Sb",
            ),
        ),
        (
            "t7_co_slin_ba",
            (
                false,
                "plus",
                &[(20, 29), (0, 9)],
                &[(25, 29), (0, 14)],
                "Sa",
            ),
        ),
        (
            "t7_co_slin_mab",
            (
                false,
                "minus",
                &[(0, 14), (25, 29)],
                &[(0, 9), (20, 29)],
                "Sb",
            ),
        ),
        (
            "t7_co_slin_mba",
            (
                false,
                "minus",
                &[(0, 9), (20, 29)],
                &[(0, 14), (25, 29)],
                "Sa",
            ),
        ),
    ];
    for (name, (circular, strand, first, second, pick)) in cases {
        let is_gene = pick.starts_with('G');
        let (a, b) = if is_gene { ("Ga", "Gb") } else { ("Sa", "Sb") };
        let make = |label: &str, parts: &[(u32, u32)]| {
            if is_gene {
                gene(label, &at(parts, strand))
            } else {
                src(label, &at(parts, strand))
            }
        };
        let ftable = format!(
            "{{ {}, {}, {} }}",
            make(a, first),
            make(b, second),
            cds(strand)
        );
        let titles = title_picks_of(&npd_probe(circular, &ftable)).unwrap();
        let want = if is_gene {
            format!("{pick} gene product")
        } else {
            format!("unnamed protein product [{pick}]")
        };
        assert_eq!(titles[1].text, want, "{name}: {:?}", titles[1]);
        assert!(
            titles[1].alternatives.is_empty() && titles[1].pick_order.is_none(),
            "{name}: {:?}",
            titles[1]
        );
    }
    // Equal genes of the wrap: the first declared in the order of the labels (`t7_cg_*`).
    let wrap = at(&[(20, 29), (0, 9)], "plus");
    for (circular, first, second, pick) in [
        (true, "Ga", "Gb", "Ga"),
        (true, "Gb", "Ga", "Ga"),
        (false, "Gb", "Ga", "Ga"),
        (true, "b", "A", "A"),
    ] {
        let ftable = format!(
            "{{ {}, {}, {} }}",
            gene(first, &wrap),
            gene(second, &wrap),
            cds("plus")
        );
        let titles = title_picks_of(&npd_probe(circular, &ftable)).unwrap();
        assert_eq!(
            titles[1].text,
            format!("{pick} gene product"),
            "{first} {second}"
        );
        assert!(titles[1].alternatives.is_empty(), "{:?}", titles[1]);
    }
}

/// Features with equal ranges follow the order of `CFeat_CI` (`AnnotView::cfeat_ci_cmp`): of two
/// `mix` locations, `CompareSubLoc` puts first the one whose first sub-location is longer (0-19
/// before 0-4, in either declaration order), and a minus location goes after a plus one. So
/// orders the gene and the source of a CDS, the first gene of an `NR_` title and the longest
/// protein of a protein title (NCBI BLAST+ 2.17.0, the titles of impl/fix7/tie4/gen `t5a_csl_*`
/// and `t5c_*` of PR #1675's records).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:1054-1086,1360-1383
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:722-858
#[test]
fn equal_range_features_follow_the_cfeat_ci_order() {
    let int = |from: u32, to: u32, strand: &str, id: &str| {
        format!("int {{ from {from}, to {to}, strand {strand}, id {id} }}")
    };
    let mix = |a: (u32, u32), b: (u32, u32), id: &str| {
        format!(
            "mix {{ {}, {} }}",
            int(a.0, a.1, "plus", id),
            int(b.0, b.1, "plus", id)
        )
    };
    let gene =
        |name: &str, loc: &str| format!("{{ data gene {{ locus \"{name}\" }}, location {loc} }}");

    let n = "local str \"N\"";
    let (n_a, n_b) = (mix((0, 4), (10, 29), n), mix((0, 19), (25, 29), n));
    let src = |name: &str, loc: &str| {
        format!("{{ data biosrc {{ org {{ taxname \"{name}\" }} }}, location {loc} }}")
    };
    let cds = format!(
        "{{ data cdregion {{ frame one }}, product whole local str \"P\", location {} }}",
        int(10, 14, "plus", n)
    );
    let cds_probes = [
        (
            "t5a_csl_gene",
            gene("Ga", &n_a),
            gene("Gb", &n_b),
            "Gb gene product",
        ),
        (
            "t5a_csl_gene_ctl",
            gene("Gb", &n_a),
            gene("Ga", &n_b),
            "Ga gene product",
        ),
        (
            "t5a_csl_src",
            src("Xa", &n_a),
            src("Xb", &n_b),
            "unnamed protein product [Xb]",
        ),
        (
            "t5a_csl_src_ctl",
            src("Xb", &n_b),
            src("Xa", &n_a),
            "unnamed protein product [Xb]",
        ),
    ];
    for (name, first, second, want) in cds_probes {
        let input = tie_probe_in(true, &format!("{{ {first}, {second}, {cds} }}"));
        let titles = titles_of(&input).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(titles.len(), 4, "{name}: {titles:?}");
        assert_eq!(titles[2], want, "{name}");
    }

    let then_d = |first: &str, d: &str| {
        format!("Bioseq-set ::= {{ class genbank, seq-set {{\n{first},\n{d} }} }}\n")
    };
    let nr = "other { accession \"NR_000001\", version 1 }";
    let nr_probe = |genes: &str| {
        then_d(
            &format!(
                "seq {{ id {{ {nr} }}, descr {{ source {{ org {{ taxname \"Tx\" }} }}, molinfo {{ \
                 biomol ncRNA }} }}, inst {{ repr raw, mol rna, length 30, seq-data iupacna \
                 \"ACGTACGTACGTACGTACGTACGTACGTAC\" }}, annot {{ {{ data ftable {{ {genes} }} }} }} }}"
            ),
            "seq { id { local str \"D\" }, descr { title \"after dna\" }, inst { repr raw, mol dna, \
             length 10, seq-data iupacna \"ACGTACGTAC\" } }",
        )
    };
    let (nr_a, nr_b) = (mix((0, 4), (10, 29), nr), mix((0, 19), (25, 29), nr));
    let (nr_plus, nr_minus) = (int(0, 29, "plus", nr), int(0, 29, "minus", nr));
    let nr_probes = [
        (
            "t5c_nr_csl_ab",
            gene("Ga", &nr_a),
            gene("Gb", &nr_b),
            "Tx Gb, ncRNA",
        ),
        (
            "t5c_nr_csl_ba",
            gene("Gb", &nr_b),
            gene("Ga", &nr_a),
            "Tx Gb, ncRNA",
        ),
        (
            "t5c_nr_strand_ab",
            gene("Ga", &nr_plus),
            gene("Gb", &nr_minus),
            "Tx Ga, ncRNA",
        ),
        (
            "t5c_nr_strand_ba",
            gene("Gb", &nr_minus),
            gene("Ga", &nr_plus),
            "Tx Ga, ncRNA",
        ),
    ];
    for (name, first, second, want) in nr_probes {
        let titles = titles_of(&nr_probe(&format!("{first}, {second}")))
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(titles, [want, "after dna"], "{name}");
    }

    let p = "local str \"P\"";
    let pr_probe = |prots: &str| {
        then_d(
            &format!(
                "seq {{ id {{ {p} }}, descr {{ molinfo {{ biomol peptide }} }}, inst {{ repr raw, \
                 mol aa, length 5, seq-data ncbieaa \"MKLVA\" }}, annot {{ {{ data ftable {{ \
                 {prots} }} }} }} }}"
            ),
            "seq { id { local str \"D\" }, descr { title \"after prot\" }, inst { repr raw, mol aa, \
             length 5, seq-data ncbieaa \"MKLVA\" } }",
        )
    };
    let prot = |name: &str, loc: &str| {
        format!("{{ data prot {{ name {{ \"{name}\" }} }}, location {loc} }}")
    };
    let (p_a, p_b) = (mix((0, 0), (2, 4), p), mix((0, 1), (3, 4), p));
    let (p_plus, p_minus) = (int(0, 4, "plus", p), int(0, 4, "minus", p));
    let pr_probes = [
        ("t5c_pr_csl_ab", prot("pa", &p_a), prot("pb", &p_b), "pb"),
        ("t5c_pr_csl_ba", prot("pb", &p_b), prot("pa", &p_a), "pb"),
        (
            "t5c_pr_strand_ab",
            prot("pa", &p_plus),
            prot("pb", &p_minus),
            "pa",
        ),
        (
            "t5c_pr_strand_ba",
            prot("pb", &p_minus),
            prot("pa", &p_plus),
            "pa",
        ),
    ];
    for (name, first, second, want) in pr_probes {
        let titles = titles_of(&pr_probe(&format!("{first}, {second}")))
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(titles, [want, "after prot"], "{name}");
    }
}

/// Features beside the ones a gene pick reads: an `mRNA` that overlaps the CDS leaves the gene
/// as it is; a CDS that names an `mRNA` by Feat-id gets the gene of that mRNA in NCBI BLAST+
/// 2.17.0 (`Ga` here, not `Gb`), which LOSAT follows (the pick of the mRNA's own overlap is
/// `the_gene_of_a_cds_follows_the_overlap_pick_of_its_mrna`); no other feature is followed; a
/// nested `mix` with an `empty` of another Seq-id has the empty total range of `CompareSubLoc`
/// (`t7_ne_*`), and a `mix` with a `feat` piece an order of its own that LOSAT does not model
/// (`FEAT_LOC_REF`: both genes are picks; `t7_fs_a`..`t7_fs_d`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:2106-2232,3127-3143
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:688-697,722-858
#[test]
fn mrna_references_empty_sub_mixes_and_feat_pieces_of_gene_picks() {
    let int = |a: u32, b: u32| plus_int(a, b, "N");
    let gene = |locus: &str, id: u32, loc: &str| {
        format!("{{ id local id {id}, data gene {{ locus \"{locus}\" }}, location {loc} }}")
    };
    let mrna = |loc: &str, xref: &str| {
        format!("{{ id local id 2, data rna {{ type mRNA }}, location {loc}{xref} }}")
    };
    let cds = |xref: &str| {
        format!(
            "{{ data cdregion {{ frame one }}, product whole local str \"P\", location {}{xref} }}",
            int(5, 9)
        )
    };
    let x = |id: u32| format!(", xref {{ {{ id local id {id} }} }}");
    let p_title = |ftable: String| {
        title_picks_of(&npd_probe(false, &ftable))
            .unwrap()
            .remove(1)
    };

    let (ga, gb) = (gene("Ga", 1, &int(0, 29)), gene("Gb", 3, &int(5, 9)));
    let by_overlap = format!("{{ {ga}, {gb}, {}, {} }}", mrna(&int(0, 14), ""), cds(""));
    assert_eq!(p_title(by_overlap).text, "Gb gene product");
    let gene_of_mrna = format!(
        "{{ {ga}, {gb}, {}, {} }}",
        mrna(&int(0, 29), &x(1)),
        cds("")
    );
    assert_eq!(p_title(gene_of_mrna).text, "Gb gene product");
    // The gene of the mRNA a CDS names (`t7_mx_a`, `t7_mm_a`..`t7_mm_k`).
    let gc = gene("Gc", 4, &int(20, 29));
    let chain = |genes: &str, m: String, c: String| p_title(format!("{{ {genes}, {m}, {c} }}"));
    let both = format!("{ga}, {gb}");
    assert_eq!(
        chain(&both, mrna(&int(0, 29), &x(1)), cds(&x(2))).text,
        "Ga gene product"
    );
    assert_eq!(
        chain(&both, mrna(&int(5, 9), &x(1)), cds(&x(2))).text,
        "Ga gene product"
    );
    assert_eq!(
        chain(&both, mrna(&int(0, 29), &x(3)), cds(&x(2))).text,
        "Gb gene product"
    );
    // The mRNA comes ahead of a gene the CDS names itself (`t7_mm_j`, `t7_mm_k`).
    for refs in [
        ", xref { { id local id 2 }, { id local id 3 } }",
        ", xref { { id local id 3 }, { id local id 2 } }",
    ] {
        assert_eq!(
            chain(&both, mrna(&int(5, 9), &x(1)), cds(refs)).text,
            "Ga gene product"
        );
    }
    // An mRNA with the range of the CDS and no gene of its own, or a gene that is missing or
    // does not touch it, gives the gene of the overlap.
    let with_gc = format!("{both}, {gc}");
    for (genes, xref) in [(&both, String::new()), (&both, x(99)), (&with_gc, x(4))] {
        assert_eq!(
            chain(genes, mrna(&int(5, 9), &xref), cds(&x(2))).text,
            "Gb gene product"
        );
    }
    // A longer mRNA with no gene of its own has the gene of its own overlap, the one that holds
    // it (`t7_mm_b`, `t7_mm_d`), not the one that is the CDS's own.
    for m in [int(0, 29), int(0, 14)] {
        let ftable = format!("{{ {both}, {}, {} }}", mrna(&m, ""), cds(&x(2)));
        assert_eq!(p_title(ftable).text, "Ga gene product");
    }
    // ... and with one gene, it is that gene.
    assert_eq!(
        chain(&ga, mrna(&int(0, 14), ""), cds(&x(2))).text,
        "Ga gene product"
    );
    // A gene that holds the CDS but not the mRNA is no gene of the CDS (`t7_mm_n`).
    assert_eq!(
        chain(&gb, mrna(&int(0, 14), ""), cds(&x(2))).text,
        "unnamed protein product"
    );
    // NCBI follows only an RNA feature of type mRNA (`t7_mx_d`..`t7_mx_l`): another RNA type or an
    // imported feature named by the CDS leaves the gene to the overlap.
    for kind in [
        "data imp { key \"misc_feature\" }",
        "data imp { key \"mRNA\" }",
        "data rna { type tRNA }",
        "data rna { type premsg }",
        "data rna { type unknown }",
    ] {
        let other = format!(
            "{{ id local id 2, {kind}, location {}{} }}",
            int(0, 29),
            x(1)
        );
        let ftable = format!("{{ {ga}, {gb}, {other}, {} }}", cds(&x(2)));
        assert_eq!(p_title(ftable).text, "Gb gene product", "{kind}");
    }

    let plain = format!("mix {{ {}, {} }}", int(0, 9), int(20, 29));
    let nested = |empty_id: &str| {
        format!(
            "mix {{ mix {{ {}, empty local str \"{empty_id}\" }}, {} }}",
            int(0, 9),
            int(20, 29)
        )
    };
    for (empty_id, nested_first, want) in [
        ("B", true, "Gb"),
        ("B", false, "Ga"),
        ("N", true, "Ga"),
        ("N", false, "Ga"),
    ] {
        let (first, second) = if nested_first {
            (nested(empty_id), plain.clone())
        } else {
            (plain.clone(), nested(empty_id))
        };
        let genes = format!("{}, {}", gene("Ga", 1, &first), gene("Gb", 3, &second));
        let p = p_title(format!("{{ {genes}, {} }}", cds("")));
        assert_eq!(
            p.text,
            format!("{want} gene product"),
            "{empty_id} {nested_first}"
        );
        assert!(p.alternatives.is_empty(), "{p:?}");
    }

    let with_feat = format!("mix {{ {}, feat local id 7 }}", int(0, 9));
    for (first, second, ncbi) in [(&with_feat, &plain, "Gb"), (&plain, &with_feat, "Ga")] {
        let genes = format!("{}, {}", gene("Ga", 1, first), gene("Gb", 3, second));
        let p = p_title(format!("{{ {genes}, {} }}", cds("")));
        assert_eq!(p.pick_order, Some(FEAT_LOC_REF), "{p:?}");
        assert!(p.gives(&format!("{ncbi} gene product")), "{p:?}");
        assert!(
            p.gives("Ga gene product") && p.gives("Gb gene product"),
            "{p:?}"
        );
    }
    let with_feat_all = format!("mix {{ {}, feat local id 7, {} }}", int(0, 9), int(20, 29));
    let genes = format!(
        "{}, {}",
        gene("Ga", 1, &with_feat_all),
        gene("Gb", 3, &plain)
    );
    let p = p_title(format!("{{ {genes}, {} }}", cds("")));
    assert_eq!(p.pick_order, Some(FEAT_LOC_REF), "{p:?}");
}

/// The gene of a CDS that names an mRNA is the gene of the mRNA's own pick (NCBI BLAST+ 2.17.0,
/// impl/fix7/tie4/gen `t7e_*`, P's title of each): the least overlap of the genes that hold the
/// mRNA on its strand (a gene nested in an intron, or one on the other strand, is no pick), the
/// gene a Gene-ref of the mRNA names among the genes of the tree (none: no gene), ahead of a gene
/// the CDS names itself. LOSAT refuses a Gene-ref that names two genes of the tree and an mRNA
/// on another strand than the CDS (`FEAT_MRNA_REF`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1493-1560,2106-2232,2488-2700
/// NCBI reference (598d8ae6): c++/src/objmgr/tse_handle.cpp:890-948
#[test]
fn the_gene_of_a_cds_follows_the_overlap_pick_of_its_mrna() {
    let seg = |from: u32, to: u32, strand: &str| {
        format!("int {{ from {from}, to {to}, strand {strand}, id local str \"N\" }}")
    };
    let loc = |parts: &[(u32, u32)], strand: &str| {
        let segs: Vec<String> = parts.iter().map(|p| seg(p.0, p.1, strand)).collect();
        if let [one] = &segs[..] {
            one.clone()
        } else {
            format!("mix {{ {} }}", segs.join(", "))
        }
    };
    let gene = |locus: &str, id: u32, parts: &[(u32, u32)], strand: &str| {
        format!(
            "{{ id local id {id}, data gene {{ locus \"{locus}\" }}, location {} }}",
            loc(parts, strand)
        )
    };
    let x = |ids: &[u32]| {
        let refs: Vec<String> = ids
            .iter()
            .map(|i| format!("{{ id local id {i} }}"))
            .collect();
        format!(", xref {{ {} }}", refs.join(", "))
    };
    let gref = |locus: &str| format!(", xref {{ {{ data gene {{ locus \"{locus}\" }} }} }}");
    let mrna = |parts: &[(u32, u32)], strand: &str, xref: &str| {
        format!(
            "{{ id local id 2, data rna {{ type mRNA }}, location {}{xref} }}",
            loc(parts, strand)
        )
    };
    let cds = |parts: &[(u32, u32)], strand: &str, xref: &str| {
        format!(
            "{{ data cdregion {{ frame one }}, product whole local str \"P\", location {}{xref} }}",
            loc(parts, strand)
        )
    };
    let title = |feats: Vec<String>| {
        let ftable = format!("{{ {} }}", feats.join(", "));
        let p = title_picks_of(&npd_probe(false, &ftable))
            .map(|mut t| t.remove(1))
            .unwrap_or_else(|e| panic!("{e:?}"));
        assert!(p.alternatives.is_empty(), "{p:?}");
        p.text
    };
    let refused = |feats: Vec<String>| {
        let ftable = format!("{{ {} }}", feats.join(", "));
        let err = title_picks_of(&npd_probe(false, &ftable)).unwrap_err();
        assert!(
            format!("{err:?}").contains("gives a CDS a gene through a feature"),
            "{err:?}"
        );
    };
    let (ga, gb, none) = (
        "Ga gene product",
        "Gb gene product",
        "unnamed protein product",
    );
    let (all, one, exons) = ([(0, 29)], [(5, 9)], [(0, 9), (20, 29)]);
    let mrna_xref = x(&[2]);

    // A gene nested in an intron of the mRNA (`t7e_in_*`, `t7e_inr_*`, `t7e_sp_*`).
    for strand in ["plus", "minus"] {
        let (a, b) = (
            gene("Ga", 1, &all, strand),
            gene("Gb", 3, &[(5, 22)], strand),
        );
        let m = mrna(&exons, strand, "");
        let c = cds(&one, strand, &mrna_xref);
        assert_eq!(title(vec![a.clone(), b.clone(), m.clone(), c.clone()]), ga);
        assert_eq!(title(vec![b, a, m, c]), ga);
        let b = gene("Gb", 3, &[(10, 19)], strand);
        let spliced = cds(&[(5, 9), (20, 24)], strand, &mrna_xref);
        let m = mrna(&exons, strand, "");
        assert_eq!(title(vec![gene("Ga", 1, &all, strand), b, m, spliced]), ga);
    }

    let (a, b) = (gene("Ga", 1, &all, "plus"), gene("Gb", 3, &one, "plus"));
    let (m, c) = (mrna(&[(0, 14)], "plus", ""), cds(&one, "plus", &mrna_xref));
    // A gene the mRNA names that does not touch the CDS is not in the tree (`t7e_xt_*`).
    let gc = gene("Gc", 4, &[(0, 3)], "plus");
    let m_gc = mrna(&[(0, 14)], "plus", &x(&[4]));
    assert_eq!(title(vec![a.clone(), b.clone(), gc, m_gc, c.clone()]), ga);
    // The strand of the gene decides (`t7e_so_*`).
    let minus = |name, id| gene(name, id, &all, "minus");
    assert_eq!(
        title(vec![a.clone(), minus("Gb", 3), m.clone(), c.clone()]),
        ga
    );
    assert_eq!(
        title(vec![minus("Gb", 3), a.clone(), m.clone(), c.clone()]),
        ga
    );
    assert_eq!(
        title(vec![minus("Ga", 1), minus("Gb", 3), m.clone(), c.clone()]),
        none
    );
    assert_eq!(
        title(vec![minus("Ga", 1), b.clone(), m.clone(), c.clone()]),
        none
    );
    // The least overlap of the genes that hold the mRNA, and the order of equal ones
    // (`t7e_sm_*`); a gene that holds the CDS only is none.
    let gb20 = gene("Gb", 3, &[(0, 20)], "plus");
    assert_eq!(
        title(vec![a.clone(), gb20.clone(), m.clone(), c.clone()]),
        gb
    );
    assert_eq!(
        title(vec![gb20.clone(), a.clone(), m.clone(), c.clone()]),
        gb
    );
    let gb_all = gene("Gb", 3, &all, "plus");
    assert_eq!(
        title(vec![a.clone(), gb_all.clone(), m.clone(), c.clone()]),
        ga
    );
    assert_eq!(title(vec![gb_all, a.clone(), m.clone(), c.clone()]), ga);
    let (gc, gd) = (
        gene("Gc", 5, &[(2, 12)], "plus"),
        gene("Gd", 6, &one, "plus"),
    );
    assert_eq!(
        title(vec![a.clone(), gb20, gc, gd, m.clone(), c.clone()]),
        gb
    );
    let gb_hold = gene("Gb", 3, &[(3, 12)], "plus");
    assert_eq!(title(vec![a.clone(), gb_hold, m.clone(), c.clone()]), ga);
    // The mRNA ahead of a gene the CDS names itself (`t7e_cn_*`).
    for ids in [[2, 3], [3, 2], [1, 2]] {
        let c = cds(&one, "plus", &x(&ids));
        assert_eq!(title(vec![a.clone(), b.clone(), m.clone(), c]), ga);
    }
    // A Gene-ref of the mRNA names the gene among those of the tree, none if no gene does
    // (`t7e_gr_*`); two genes of the tree with the locus are refused.
    let by = |locus: &str, genes: Vec<String>| {
        let mut feats = genes;
        feats.push(mrna(&[(0, 14)], "plus", &gref(locus)));
        feats.push(c.clone());
        feats
    };
    assert_eq!(title(by("Gb", vec![a.clone(), b.clone()])), gb);
    assert_eq!(title(by("Ga", vec![a.clone(), b.clone()])), ga);
    assert_eq!(title(by("Zz", vec![a.clone(), b.clone()])), none);
    assert_eq!(title(by("Zz", vec![a.clone()])), none);
    let far = gene("Gc", 4, &[(20, 29)], "plus");
    assert_eq!(title(by("Gc", vec![a.clone(), b.clone(), far])), none);
    refused(by(
        "Gb",
        vec![a.clone(), b.clone(), gene("Gb", 4, &[(0, 14)], "plus")],
    ));
    // An mRNA on another strand than the CDS is not scanned (`t7e_ms_a`: NCBI gives `Gb`).
    refused(vec![a, b, mrna(&[(0, 14)], "minus", ""), c]);
}

/// The first gene of the title of a segmented `NR_` Bioseq whose genes are on the raw Bioseqs it
/// is made of: NCBI orders them by the range it maps onto the segmented Bioseq (`Ga` on `A`
/// 5-9 before `Gb` on `B` 0-4, as `A` comes first in the map), LOSAT does not map and makes the
/// title with each gene (`FEAT_MAPPED`; impl/fix7/tie4/gen `t7_mp_nr_c`: the segmented title is
/// not kept, so makeblastdb goes on).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_loc_cvt.cpp:1266-1316,1382-1412
#[test]
fn genes_mapped_from_the_parts_of_a_sequence_map_are_an_order_tie() {
    let seq = "ACGTACGTACGTACGTACGTACGTACGTAC";
    let part = |id: &str, locus: &str, from: u32, to: u32| {
        format!(
            "seq {{ id {{ local str \"{id}\" }}, descr {{ title \"{id}\", molinfo {{ biomol \
             genomic }} }}, inst {{ repr raw, mol dna, length 30, seq-data iupacna \"{seq}\" }}, \
             annot {{ {{ data ftable {{ {{ data gene {{ locus \"{locus}\" }}, location {} }} }} \
             }} }} }},\n",
            plus_int(from, to, id)
        )
    };
    let input = format!(
        "Bioseq-set ::= {{ class genbank, seq-set {{\n{}{}\
         seq {{ id {{ other {{ accession \"NR_000001\", version 1 }} }}, descr {{ source {{ org \
         {{ taxname \"Org\" }} }}, molinfo {{ biomol transcribed-RNA }} }}, inst {{ repr seg, mol rna, length 60, ext seg {{ \
         int {{ from 0, to 29, id local str \"A\" }}, int {{ from 0, to 29, id local str \
         \"B\" }} }} }} }} }} }}\n",
        part("A", "Ga", 5, 9),
        part("B", "Gb", 0, 4),
    );
    let titles = title_picks_of(&input).unwrap();
    let nr = &titles[2];
    assert_eq!(nr.pick_order, Some(FEAT_MAPPED), "{nr:?}");
    assert_eq!(nr.alternatives.len(), 1, "{nr:?}");
}
