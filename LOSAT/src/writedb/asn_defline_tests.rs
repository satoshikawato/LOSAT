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

/// Features NCBI orders by a range LOSAT does not model make an order tie: a circular source
/// among two, and a source with pieces under two Seq-ids of `N` among two (NCBI BLAST+ 2.17.0
/// names `Csrc` and `Nsrc`). The title is made with each first; the texts differ alone, so the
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
    order_tie(
        &tie_probe(circular),
        FEAT_CIRCULAR,
        "unnamed protein product [Csrc]",
    );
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
/// impl/fix7/tie4/gen/t5a_sort17.asn, as its sort orders them), and so do genes that hold a CDS
/// alike when one of them has a circular handle on the CDS's Bioseq (`FEAT_CIRCULAR`, a split
/// gene twice on a circular `N`; no NCBI probe): the title is made with each gene first, and
/// makeblastdb refuses it where it keeps the title.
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
    order_tie(
        &npd_probe(true, &split),
        FEAT_CIRCULAR,
        &["Ga gene product", "Gb gene product"],
    );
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
