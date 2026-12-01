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
/// the interval (`CSeqMap` adds each point); points without any point give no piece.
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
    let (titles, end) = titles_and_end(input);
    end.map(|()| titles)
}

/// The titles of the Bioseqs of ASN.1 text `input` up to the error that ended the reading, and
/// that error.
fn titles_and_end(input: &str) -> (Vec<String>, Result<(), WriteDbError>) {
    use crate::report::serial::asn_input::Utf8TagOnce;
    use crate::writedb::asn_source::{AsnFormat, AsnStream};
    let mut cursor = std::io::Cursor::new(input.as_bytes());
    let mut stream = AsnStream::new(&mut cursor, AsnFormat::Text);
    let mut utf8_once = Utf8TagOnce::default();
    let mut warn = |_: &[u8]| {};
    let mut titles = Vec::new();
    let mut read = || -> Result<(), WriteDbError> {
        while let Some(mut src) = stream.next_source(false, &mut warn, &mut utf8_once)? {
            while let Some(bio) = src.next_bioseq(&mut warn)? {
                titles.push(String::from_utf8_lossy(&bio.title).into_owned());
            }
        }
        Ok(())
    };
    let end = read();
    (titles, end)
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

/// An untitled delta Bioseq `M` has a reference of length zero (an interval that ends before it
/// starts) strictly inside its range, to the delta `AB009400` of the TSE: the second level of
/// `M`'s walk pushes it, resolving the length of `AB009400`'s `whole` piece, after which the NM
/// title's CDS label resolves it as NCBI does (NCBI BLAST+ 2.17.0: rc 0, four titles, NM's
/// `ref|NM_000500.1||Homo sapiens CDS (GENE500), mRNA`).
///
/// NCBI reference (598d8ae6): c++/include/objmgr/seq_map_ci.hpp:574-579
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:482-539
#[test]
fn a_walk_into_a_reference_of_length_zero_resolves_the_piece_there() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "L1" }, descr { title "l1", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } },
    seq { id { prf { name "PRF1119" } }, descr { title "prf dna", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 30, seq-data iupacna "CGCACGCTTCAGAGCATGCCTCATGAGCGG" } },
    seq { id { genbank { accession "AB009400", version 1 } }, descr { title "ordered delta", molinfo { biomol genomic, tech standard } }, inst { repr delta, mol dna, length 50, ext delta { loc whole prf { accession "PRF1119" }, literal { length 10 }, literal { length 10, seq-data iupacna "ACGTACGTAC" } } } },
    seq { id { local str "M" }, descr { molinfo { biomol genomic } }, inst { repr delta, mol dna, length 10, ext delta { loc int { from 0, to 4, id local str "L1" }, loc int { from 5, to 4, id genbank { accession "AB009400", version 1 } }, loc int { from 5, to 9, id local str "L1" } } } },
    seq { id { local str "Z" }, descr { title "z", molinfo { biomol genomic } }, inst { repr ref, mol dna, length 10, ext ref int { from 0, to 9, id prf { name "OTHERPRF", accession "PRF2000" } } } },
    seq { id { other { accession "NM_000500", version 1 } }, descr { molinfo { biomol mRNA }, source { org { taxname "Homo sapiens" } } }, inst { repr raw, mol rna, length 30, seq-data iupacna "CGCACGCTTCAGAGCATGCCTCATGAGCGG" }, annot { { data ftable { { data gene { locus "GENE500" }, location int { from 0, to 29, id other { accession "NM_000500", version 1 } } }, { data cdregion { frame one }, product whole genbank { accession "AB009400", version 1 }, location int { from 0, to 29, id other { accession "NM_000500", version 1 } } } } } } },
    seq { id { local str "D" }, descr { title "after dna" }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } }
  }
}
"#;
    let titles = titles_of(input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 7, "{titles:?}");
    assert_eq!(titles[5], "Homo sapiens CDS (GENE500), mRNA");
}

/// The entry of `a_walk_ends_its_map_after_a_reference_of_length_zero` with the inst `inst` of
/// `AB009400`: `L1`, `AB009400` {L1 0..9, a reference of length zero to `prf` accession `PRF1119`
/// at 5}, the `ref` Bioseq `AB009101` on `prf` name `OTHERPRF` accession `PRF2000`, and the
/// nuc-prot set of `PRF1119` (by name) with its CDS (on the accession) for `BAA00119`.
fn int54_entry(inst: &str) -> String {
    r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "L1" }, descr { title "local one", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } },
    seq { id { genbank { accession "AB009400", version 1 } }, descr { molinfo { biomol genomic } }, @INST },
    seq { id { genbank { accession "AB009101", version 1 } }, descr { molinfo { biomol genomic } }, inst { repr ref, mol dna, length 10, ext ref int { from 0, to 9, id prf { name "OTHERPRF", accession "PRF2000" } } } },
    set { class nuc-prot, seq-set {
      seq { id { prf { name "PRF1119" } }, descr { title "nuc 119", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 30, seq-data iupacna "CGCACGCTTCAGAGCATGCCTCATGAGCGG" }, annot { { data ftable { { data cdregion { frame one }, product whole genbank { accession "BAA00119", version 1 }, location int { from 2, to 20, id prf { accession "PRF1119" } } }, { data biosrc { org { taxname "Escherichia coli" } }, location int { from 0, to 29, id prf { name "PRF1119" } } } } } } },
      seq { id { genbank { accession "BAA00119", version 1 } }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 10, seq-data ncbieaa "MKKKKKKKKK" }, annot { { data ftable { { data prot { name { "probe protein 119" } }, location whole genbank { accession "BAA00119", version 1 } } } } } }
    } }
  }
}
"#
    .replace("@INST", inst)
}

/// An untitled seg Bioseq `AB009400` of `inst` length 20 ends its pieces with a reference of
/// length zero at 10 to a raw Bioseq of length 30 at 5: the second level of its walk pushes it,
/// NCBI's position then lags 25 behind, and the walk ends at the map's end at 10 without a throw
/// (NCBI BLAST+ 2.17.0: rc 0, `gb|BAA00119.1||probe protein 119 [Escherichia coli]`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:106-120,482-539,557-569
#[test]
fn a_walk_ends_its_map_after_a_reference_of_length_zero() {
    let input = int54_entry(
        r#"inst { repr seg, mol dna, length 20, ext seg { int { from 0, to 9, id local str "L1" }, int { from 5, to 4, id prf { accession "PRF1119" } } } }"#,
    );
    let titles = titles_of(&input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 5, "{titles:?}");
    assert_eq!(titles[4], "probe protein 119 [Escherichia coli]");
}

/// The delta form of `a_walk_ends_its_map_after_a_reference_of_length_zero`: no seg-CDS lookup
/// reads `prf` accession `PRF1119`, and the walk of `AB009400` meets it only in the TSE (the
/// feature search of its empty range looks nothing up with the scope), so no title before the
/// reference of `AB009101`, whose handle stops the name match, has the scope keep `PRF1119` for
/// it, and `BAA00119` finds no CDS (NCBI BLAST+ 2.17.0: rc 0,
/// `gb|BAA00119.1||probe protein 119`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:3794-3829
/// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1829-1854
#[test]
fn a_reference_of_length_zero_found_by_a_walk_is_not_kept_by_the_scope() {
    let input = int54_entry(
        r#"inst { repr delta, mol dna, length 20, ext delta { loc int { from 0, to 9, id local str "L1" }, loc int { from 5, to 4, id prf { accession "PRF1119" } } } }"#,
    );
    let titles = titles_of(&input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 5, "{titles:?}");
    assert_eq!(titles[4], "probe protein 119");
}

/// A protein seg `M` {A 0..4, a reference of length zero to the seg `S` {A 0..29} at 5, A 0..18,
/// W 0..4}: the push into `S` stands on `S`'s end, so NCBI's position lags 25 behind and wraps
/// at `W` (true position 24), which ends the walk before it pushes `W`, whose `whole lcl|U`
/// piece cannot be resolved (NCBI BLAST+ 2.17.0: rc 0).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:592-603,683-689,724-730
#[test]
fn a_walk_ends_where_its_lagging_position_wraps() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "A" }, descr { title "a prot" }, inst { repr raw, mol aa, length 30, seq-data ncbieaa "MKLVAGHTREMKLVAGHTREMKLVAGHTRE" } },
    seq { id { local str "S" }, descr { title "s" }, inst { repr seg, mol aa, length 30, ext seg { int { from 0, to 29, id local str "A" } } } },
    seq { id { local str "W" }, descr { title "w" }, inst { repr seg, mol aa, length 10, ext seg { whole local str "U" } } },
    seq { id { local str "M" }, inst { repr seg, mol aa, length 29, ext seg { int { from 0, to 4, id local str "A" }, int { from 5, to 4, id local str "S" }, int { from 0, to 18, id local str "A" }, int { from 0, to 4, id local str "W" } } } },
    seq { id { local str "D" }, descr { title "after prot" }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" } }
  }
}
"#;
    let titles = titles_of(input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 5, "{titles:?}");
    assert_eq!(titles[4], "after prot");
}

/// A titled seg Bioseq `M` of `inst` length 5 has a `whole` piece past that length, on a Bioseq
/// of the TSE whose own map no Bioseq resolves. The NM title's CDS label walks `M` up to its
/// length, resolving only that piece's length, so it never walks into it (NCBI BLAST+ 2.17.0:
/// rc 0, `ref|NM_000500.1||Homo sapiens CDS (GENE500), mRNA`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:106-120,237-262
#[test]
fn a_walk_ends_at_the_length_of_its_start() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "L1" }, descr { title "l1", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } },
    seq { id { local str "Zw" }, descr { title "zw", molinfo { biomol genomic } }, inst { repr seg, mol dna, length 10, ext seg { whole local str "U" } } },
    seq { id { local str "M" }, descr { title "m", molinfo { biomol genomic } }, inst { repr seg, mol dna, length 5, ext seg { int { from 0, to 4, id local str "L1" }, whole local str "Zw" } } },
    seq { id { other { accession "NM_000500", version 1 } }, descr { molinfo { biomol mRNA }, source { org { taxname "Homo sapiens" } } }, inst { repr raw, mol rna, length 30, seq-data iupacna "CGCACGCTTCAGAGCATGCCTCATGAGCGG" }, annot { { data ftable { { data gene { locus "GENE500" }, location int { from 0, to 29, id other { accession "NM_000500", version 1 } } }, { data cdregion { frame one }, product whole local str "M", location int { from 0, to 29, id other { accession "NM_000500", version 1 } } } } } } },
    seq { id { local str "D" }, descr { title "after dna" }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } }
  }
}
"#;
    let titles = titles_of(input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 5, "{titles:?}");
    assert_eq!(titles[0], "l1");
    assert_eq!(titles[3], "Homo sapiens CDS (GENE500), mRNA");
    assert_eq!(titles[4], "after dna");
}

/// The error that ended the reading of `input`: NCBI's exception, with its message.
fn exception_text(input: &str) -> String {
    match titles_of(input) {
        Err(WriteDbError::Exception(e)) => String::from_utf8_lossy(&e.text()).into_owned(),
        other => panic!("{:?}", other.map_err(|e| format!("{e:?}"))),
    }
}

/// The caught source lookup of `P`'s title walks its CDS on `N`, a seg Bioseq of unset length:
/// the walk asks `N`'s map for its length, which throws at `whole lcl|U`. The map stays with `N`,
/// so `N`'s own turn asks it for the length without a scope (NCBI BLAST+ 2.17.0: rc 255, `lcl|P`
/// stored, `Cannot resolve lcl|U: null scope pointer`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:676-685
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:319-332
#[test]
fn a_map_built_by_an_earlier_title_gives_the_length_without_a_scope() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "L1" }, descr { title "l1", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } },
    seq { id { local str "P" }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 3, seq-data ncbieaa "MKL" }, annot { { data ftable { { data cdregion { frame one }, product whole local str "P", location int { from 0, to 8, id local str "N" } } } } } },
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr seg, mol dna, ext seg { int { from 0, to 9, id local str "L1" }, int { from 0, to 9, id local str "L1" }, whole local str "U" } } },
    seq { id { local str "D" }, descr { title "after prot" }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" } }
  }
}
"#;
    assert_eq!(
        exception_text(input),
        "Cannot resolve lcl|U: null scope pointer"
    );
}

/// The NM title's CDS label walks the product `M`, whose `seg` ext has a `bond`: `M`'s map
/// cannot be built (NCBI BLAST+ 2.17.0: rc 255 with this message, only `lcl|L1` stored).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:1380-1418
#[test]
fn a_walk_into_a_map_with_a_bond_throws() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "L1" }, descr { title "l1", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } },
    seq { id { other { accession "NM_000500", version 1 } }, descr { molinfo { biomol mRNA }, source { org { taxname "Homo sapiens" } } }, inst { repr raw, mol rna, length 30, seq-data iupacna "CGCACGCTTCAGAGCATGCCTCATGAGCGG" }, annot { { data ftable { { data gene { locus "GENE500" }, location int { from 0, to 29, id other { accession "NM_000500", version 1 } } }, { data cdregion { frame one }, product whole local str "M", location int { from 0, to 29, id other { accession "NM_000500", version 1 } } } } } } },
    seq { id { local str "M" }, descr { title "m", molinfo { biomol genomic } }, inst { repr seg, mol dna, length 6, ext seg { int { from 0, to 4, id local str "L1" }, bond { a { point 2, id local str "L1" } } } } },
    seq { id { local str "D" }, descr { title "after dna" }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } }
  }
}
"#;
    assert_eq!(
        exception_text(input),
        "e_Bond is not allowed as a reference type"
    );
}

/// The caught source lookup of `P`'s title walks its CDS on `N` into `R`, a raw Bioseq of length
/// zero without data, whose map cannot be built: the lookup catches the throw and finds no source
/// feature (NCBI BLAST+ 2.17.0: rc 0, `lcl|P|unnamed protein product`, then `lcl|D`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:276-290
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:456-458
#[test]
fn a_caught_walk_into_a_map_that_cannot_be_built_finds_no_source() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "L1" }, descr { title "l1", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } },
    seq { id { local str "R" }, descr { title "r", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 0 } },
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr seg, mol dna, length 15, ext seg { int { from 0, to 9, id local str "L1" }, int { from 0, to 4, id local str "R" } } },
      annot { { data ftable { { data biosrc { org { taxname "Homo sapiens" } }, location int { from 0, to 14, id local str "N" } }, { data cdregion { frame one }, product whole local str "P", location int { from 0, to 14, id local str "N" } } } } } },
    seq { id { local str "P" }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" } },
    seq { id { local str "D" }, descr { title "after prot" }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" } }
  }
}
"#;
    let titles = titles_of(input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 5, "{titles:?}");
    assert_eq!(titles[3], "unnamed protein product");
    assert_eq!(titles[4], "after prot");
}

/// The title of `P`, an untitled protein whose CDS lies on `N` over `from..=to`, under a Biosrc
/// feature (Homo sapiens) over the same span: the caught source lookup through the CDS walks
/// `N`'s map, and the title takes the taxname only when that walk ends without a throw. `seqs`
/// are the Bioseqs between `L1` (raw, length 10) and `N`, and `n_inst` is `N`'s `inst`; the
/// title of `D`, after `P`, is checked too.
fn source_title(seqs: &str, n_inst: &str, from: u32, to: u32) -> String {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "L1" }, descr { title "l1", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } },
    @SEQS@
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst @INST@,
      annot { { data ftable { { data biosrc { org { taxname "Homo sapiens" } }, location int { from @FROM@, to @TO@, id local str "N" } }, { data cdregion { frame one }, product whole local str "P", location int { from @FROM@, to @TO@, id local str "N" } } } } } },
    seq { id { local str "P" }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" } },
    seq { id { local str "D" }, descr { title "after prot" }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" } }
  }
}
"#
    .replace("@SEQS@", seqs)
    .replace("@INST@", n_inst)
    .replace("@FROM@", &from.to_string())
    .replace("@TO@", &to.to_string());
    let titles = titles_of(&input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(
        titles.last().map(String::as_str),
        Some("after prot"),
        "{titles:?}"
    );
    titles[titles.len() - 2].clone()
}

/// `N`'s second piece is `S` 0..9 on the minus strand, and `S` (length 5) is one piece `T` 0..4
/// on the minus strand, `T` being `whole lcl|U`, which no Bioseq resolves. The walk into `S`
/// runs forward from position 9, past `S`'s pieces, so nothing is pushed and the lookup finds
/// the source (NCBI BLAST+ 2.17.0: rc 0, `lcl|P|unnamed protein product [Homo sapiens]`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:499-505
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:403-438
#[test]
fn a_backward_frame_past_its_maps_pieces_pushes_nothing() {
    let seqs = r#"seq { id { local str "T" }, descr { title "t", molinfo { biomol genomic } }, inst { repr seg, mol dna, length 5, ext seg { whole local str "U" } } },
    seq { id { local str "S" }, descr { title "s", molinfo { biomol genomic } }, inst { repr seg, mol dna, length 5, ext seg { int { from 0, to 4, strand minus, id local str "T" } } } },"#;
    let inst = r#"{ repr seg, mol dna, length 20, ext seg { int { from 0, to 9, id local str "L1" }, int { from 0, to 9, strand minus, id local str "S" } } }"#;
    assert_eq!(
        source_title(seqs, inst, 0, 19),
        "unnamed protein product [Homo sapiens]"
    );
}

/// `N` (length 10) has a second piece `W` 0..4 past its length, `W` being `whole lcl|U`: the
/// CDS range 0..14 is walked up to `N`'s length only, so the walk never goes into `W` (NCBI
/// BLAST+ 2.17.0: rc 0, `lcl|P|unnamed protein product [Homo sapiens]`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:237-262
#[test]
fn a_range_walk_stops_at_the_length_of_its_start() {
    let seqs = r#"seq { id { local str "W" }, descr { title "w", molinfo { biomol genomic } }, inst { repr seg, mol dna, length 5, ext seg { whole local str "U" } } },"#;
    let inst = r#"{ repr seg, mol dna, length 10, ext seg { int { from 0, to 9, id local str "L1" }, int { from 0, to 4, id local str "W" } } }"#;
    assert_eq!(
        source_title(seqs, inst, 0, 14),
        "unnamed protein product [Homo sapiens]"
    );
}

/// `N` has length 0 and the pieces `L1` 0..4 and `whole lcl|U`: the walk stops at `L1`, a
/// reference standing at the length, and never resolves `U` (NCBI BLAST+ 2.17.0: rc 0,
/// `lcl|P|unnamed protein product [Homo sapiens]`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:248-262,499-533,627-640
#[test]
fn a_reference_at_the_length_of_a_map_of_length_zero_stops_the_walk() {
    let inst = r#"{ repr delta, mol dna, length 0, ext delta { loc int { from 0, to 4, id local str "L1" }, loc whole local str "U" } }"#;
    assert_eq!(
        source_title("", inst, 0, 4),
        "unnamed protein product [Homo sapiens]"
    );
}

/// `N` has length 0 and the pieces a gap of length 3 and `whole lcl|U`: the walk moves on from
/// the gap, resolving `U`'s length, which throws; the lookup catches it and finds no source
/// (NCBI BLAST+ 2.17.0: rc 0, `lcl|P|unnamed protein product`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:106-115,248-262,685-692
#[test]
fn a_gap_at_the_length_of_a_map_of_length_zero_moves_the_walk_on() {
    let inst = r#"{ repr delta, mol dna, length 0, ext delta { literal { length 3 }, loc whole local str "U" } }"#;
    assert_eq!(source_title("", inst, 0, 4), "unnamed protein product");
}

/// `N` (length 10) has the pieces `L1` 0..9, a gap of length 3 and `whole lcl|U`, and the CDS
/// range 10..14 starts at the length: the walk stands on the gap at the length, moves on from
/// it and resolves `U`'s length, which throws; the lookup catches it and finds no source (NCBI
/// BLAST+ 2.17.0: rc 0, `lcl|P|unnamed protein product`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:106-115,248-262,499-533
#[test]
fn a_range_from_the_length_moves_on_from_a_gap_there() {
    let inst = r#"{ repr delta, mol dna, length 10, ext delta { loc int { from 0, to 9, id local str "L1" }, literal { length 3 }, loc whole local str "U" } }"#;
    assert_eq!(source_title("", inst, 10, 14), "unnamed protein product");
}

/// The HTGS-1 delta `X` (length 5) has the pieces `L1` 0..4 twice and `whole lcl|U`, which no
/// Bioseq resolves: the suffix's walk steps onto the second piece, at the length, and stops, so
/// it never resolves `U` (NCBI BLAST+ 2.17.0: rc 0, `lcl|L1` and `lcl|D` stored).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:106-120,724-730
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2903-2911,3029-3039
#[test]
fn the_suffix_walk_stops_on_the_piece_at_the_length() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "L1" }, descr { title "l1", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } },
    seq { id { local str "X" }, descr { molinfo { biomol genomic, tech htgs-1 }, source { org { taxname "Homo sapiens" } } }, inst { repr delta, mol dna, length 5, ext delta { loc int { from 0, to 4, id local str "L1" }, loc int { from 0, to 4, id local str "L1" }, loc whole local str "U" } } },
    seq { id { local str "D" }, descr { title "after dna" }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } }
  }
}
"#;
    let titles = titles_of(input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 3, "{titles:?}");
    assert_eq!(titles[0], "l1");
    assert_eq!(titles[2], "after dna");
}

/// The HTGS-1 delta `X` (length 5) has data of length 5 and then a gap of length 3, at the
/// length: the suffix's walk finds no gap before the length, so the title has no pieces (NCBI
/// BLAST+ 2.17.0: rc 0, `lcl|X|Homo sapiens, *** SEQUENCING IN PROGRESS ***`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:106-120,724-730
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2903-2911,3029-3039
#[test]
fn the_suffix_counts_no_gap_at_the_length() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "L1" }, descr { title "l1", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } },
    seq { id { local str "X" }, descr { molinfo { biomol genomic, tech htgs-1 }, source { org { taxname "Homo sapiens" } } }, inst { repr delta, mol dna, length 5, ext delta { literal { length 5, seq-data ncbi4na '124810'H }, literal { length 3 } } } },
    seq { id { local str "D" }, descr { title "after dna" }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } }
  }
}
"#;
    let titles = titles_of(input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 3, "{titles:?}");
    assert_eq!(titles[1], "Homo sapiens, *** SEQUENCING IN PROGRESS ***");
}

/// The seg protein `M` (length 10) has the pieces `A` 0..9, a `null` location and `whole
/// lcl|U`, which no Bioseq resolves: `CSeqMap` makes the `null` location a gap of length zero,
/// at the length, so the walk of `M`'s title steps onto it and stops, never resolving `U` (NCBI
/// BLAST+ 2.17.0: rc 0, `lcl|A` and `lcl|D` stored).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:1380-1387
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:106-120
#[test]
fn a_null_location_at_the_length_ends_the_walk() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "A" }, descr { title "a prot" }, inst { repr raw, mol aa, length 10, seq-data ncbieaa "MKLVAGHTRE" } },
    seq { id { local str "M" }, inst { repr seg, mol aa, length 10, ext seg { int { from 0, to 9, id local str "A" }, null NULL, whole local str "U" } } },
    seq { id { local str "D" }, descr { title "after prot" }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" } }
  }
}
"#;
    let titles = titles_of(input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 3, "{titles:?}");
    assert_eq!(titles[0], "a prot");
    assert_eq!(titles[2], "after prot");
}

/// As `a_null_location_at_the_length_ends_the_walk`, with points without any point in place of
/// the `null` location: `CSeqMap` makes no segment of them, so the walk steps onto `whole
/// lcl|U` and resolves it, which throws (NCBI BLAST+ 2.17.0: rc 255 with this message, only
/// `lcl|A` stored).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:319-372,1328-1336
#[test]
fn points_without_any_point_make_no_piece_to_stop_on() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "A" }, descr { title "a prot" }, inst { repr raw, mol aa, length 10, seq-data ncbieaa "MKLVAGHTRE" } },
    seq { id { local str "M" }, inst { repr seg, mol aa, length 10, ext seg { int { from 0, to 9, id local str "A" }, packed-pnt { id local str "A", points { } }, whole local str "U" } } },
    seq { id { local str "D" }, descr { title "after prot" }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" } }
  }
}
"#;
    assert_eq!(exception_text(input), "Cannot resolve lcl|U: unknown");
}

/// The untitled seg `X` has the pieces `N` 7..3 (an interval that ends before it starts) and
/// `N` 0..1; `N` (length 10) is `A` 0..1 twice and `whole lcl|U`, which no Bioseq resolves. The
/// walk of `X`'s title on its pieces' locations walks `N` over 0..1 only (the empty range adds
/// nothing), so it stops on `N`'s second piece and never resolves `U` (NCBI BLAST+ 2.17.0: rc 0,
/// `lcl|A` and `lcl|D` stored).
///
/// NCBI reference (598d8ae6): c++/include/util/range.hpp:147-150,344-357
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:329-347
#[test]
fn an_interval_that_ends_before_it_starts_adds_no_range_to_the_walk() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "A" }, descr { title "a", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } },
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr seg, mol dna, length 10, ext seg { int { from 0, to 1, id local str "A" }, int { from 0, to 1, id local str "A" }, whole local str "U" } } },
    seq { id { local str "X" }, descr { molinfo { biomol genomic } }, inst { repr seg, mol dna, length 2, ext seg { int { from 7, to 3, id local str "N" }, int { from 0, to 1, id local str "N" } } } },
    seq { id { local str "D" }, descr { title "after dna" }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } }
  }
}
"#;
    let titles = titles_of(input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 4, "{titles:?}");
    assert_eq!(titles[0], "a");
    assert_eq!(titles[3], "after dna");
}

/// The untitled seg `X` is `empty lcl|N` and `L1` 0..9; `N` (length 15) is `L1` 0..9 and `whole
/// lcl|U`, which no Bioseq resolves, and has a CDS. The walk of `X`'s title on its pieces'
/// locations gives `N` the empty range: it starts past `N`'s length, resolves the lengths of
/// `N`'s pieces up to there and throws at `U`, which the title does not catch (NCBI BLAST+
/// 2.17.0: rc 255 with this message, only `lcl|L1` stored). With `L1` 0..4 in place of `U` the
/// walk ends at `N`'s length and finds no CDS (NCBI: rc 0, `lcl|L1` and `lcl|D` stored).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:100-105
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:2378-2400
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2578-2593
#[test]
fn an_empty_location_of_a_seg_walks_its_bioseq_from_past_its_length() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "L1" }, descr { title "l1", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } },
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr seg, mol dna, length 15, ext seg { int { from 0, to 9, id local str "L1" }, whole local str "U" } }, annot { { data ftable { { data cdregion { frame one }, product whole local str "P", location int { from 0, to 9, id local str "N" } } } } } },
    seq { id { local str "P" }, descr { title "p" }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" } },
    seq { id { local str "X" }, descr { molinfo { biomol genomic } }, inst { repr seg, mol dna, length 10, ext seg { empty local str "N", int { from 0, to 9, id local str "L1" } } } },
    seq { id { local str "D" }, descr { title "after dna" }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } }
  }
}
"#;
    let (titles, end) = titles_and_end(input);
    assert_eq!(titles, ["l1", "n", "p"]);
    match end {
        Err(WriteDbError::Exception(e)) => assert_eq!(
            String::from_utf8_lossy(&e.text()),
            "Cannot resolve lcl|U: unknown"
        ),
        other => panic!("{:?}", other.map_err(|e| format!("{e:?}"))),
    }
    let control = input.replace(
        r#"whole local str "U""#,
        r#"int { from 0, to 4, id local str "L1" }"#,
    );
    let titles = titles_of(&control).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 5, "{titles:?}");
    assert_eq!(titles[4], "after dna");
}

/// `P`'s CDS on the raw `N` is `N` 0..9 and `empty lcl|Z`, a seg of `L1` 0..9 and `whole
/// lcl|U`, which no Bioseq resolves. The source lookup through the CDS walks `Z` too, which
/// throws at `U`; the lookup catches it and finds no source feature (NCBI BLAST+ 2.17.0: rc 0,
/// `lcl|P|unnamed protein product`). With `L1` 0..4 in place of `U` it finds the source on `N`
/// (NCBI: `unnamed protein product [Homo sapiens]`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:100-105
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1085-1097,1198-1201
#[test]
fn an_empty_part_of_a_cds_location_is_walked_by_the_source_lookup() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "L1" }, descr { title "l1", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } },
    seq { id { local str "Z" }, descr { title "z", molinfo { biomol genomic } }, inst { repr seg, mol dna, length 15, ext seg { int { from 0, to 9, id local str "L1" }, whole local str "U" } } },
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" },
      annot { { data ftable { { data biosrc { org { taxname "Homo sapiens" } }, location int { from 0, to 9, id local str "N" } }, { data cdregion { frame one }, product whole local str "P", location mix { int { from 0, to 9, id local str "N" }, empty local str "Z" } } } } } },
    seq { id { local str "P" }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 3, seq-data ncbieaa "MKL" } },
    seq { id { local str "D" }, descr { title "after prot" }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" } }
  }
}
"#;
    let titles = titles_of(input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 5, "{titles:?}");
    assert_eq!(titles[3], "unnamed protein product");
    assert_eq!(titles[4], "after prot");
    let control = input.replace(
        r#"whole local str "U""#,
        r#"int { from 0, to 4, id local str "L1" }"#,
    );
    let titles = titles_of(&control).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles[3], "unnamed protein product [Homo sapiens]");
}

/// `N` (length 15) as a seg of `S` 0..4 and `L1` 0..9: `S`, a seg of `whole lcl|U`, which no
/// Bioseq resolves, lies at `N` 0..4.
const N_SEG_S_FIRST: &str = r#"repr seg, mol dna, length 15, ext seg { int { from 0, to 4, id local str "S" }, int { from 0, to 9, id local str "L1" } }"#;
/// `N` (length 15) as a seg of `L1` 0..9 and `S` 0..4: `S` lies at `N` 10..14.
const N_SEG_S_LAST: &str = r#"repr seg, mol dna, length 15, ext seg { int { from 0, to 9, id local str "L1" }, int { from 0, to 4, id local str "S" } }"#;
/// `N` (length 15) as a delta of `S` 0..4 and 10 bases, so that `X`'s own walk backward
/// through `N` passes one reference only.
const N_DELTA_S_FIRST: &str = r#"repr delta, mol dna, length 15, ext delta { loc int { from 0, to 4, id local str "S" }, literal { length 10, seq-data iupacna "ACGTACGTAC" } }"#;

/// A `Seq-interval` of the location of `X`'s ext (`strand` empty: not set).
fn x_int(from: u32, to: u32, id: &str, strand: &str) -> String {
    let strand = if strand.is_empty() {
        String::new()
    } else {
        format!(", strand {strand}")
    };
    format!(r#"int {{ from {from}, to {to}{strand}, id local str "{id}" }}"#)
}

/// The end of reading `L1` (raw, length 10), `S`, `N` (`n_inst`), the untitled seg `X` of
/// length `x_len` whose ext is `x_items`, and `D`: `Ok` when every title is made, else the text
/// of the exception that `X`'s title throws after the titles of `L1`, `S` and `N`. `X`'s title
/// walks the map of each Bioseq its ext is on over the range of its handle (`loc_walk`).
fn x_walk_end(n_inst: &str, x_len: u32, x_items: &[String]) -> Result<(), String> {
    let input = format!(
        r#"Bioseq-set ::= {{
  class genbank,
  seq-set {{
    seq {{ id {{ local str "L1" }}, descr {{ title "l1", molinfo {{ biomol genomic }} }}, inst {{ repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" }} }},
    seq {{ id {{ local str "S" }}, descr {{ title "s", molinfo {{ biomol genomic }} }}, inst {{ repr seg, mol dna, length 5, ext seg {{ whole local str "U" }} }} }},
    seq {{ id {{ local str "N" }}, descr {{ title "n", molinfo {{ biomol genomic }} }}, inst {{ {n_inst} }} }},
    seq {{ id {{ local str "X" }}, descr {{ molinfo {{ biomol genomic }} }}, inst {{ repr seg, mol dna, length {x_len}, ext seg {{ {} }} }} }},
    seq {{ id {{ local str "D" }}, descr {{ title "after dna" }}, inst {{ repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" }} }}
  }}
}}
"#,
        x_items.join(", ")
    );
    match titles_and_end(&input) {
        (titles, Ok(())) => {
            assert_eq!(titles.len(), 5, "{titles:?}");
            assert_eq!(titles[4], "after dna");
            Ok(())
        }
        (titles, Err(WriteDbError::Exception(e))) => {
            assert_eq!(titles, ["l1", "s", "n"]);
            Err(String::from_utf8_lossy(&e.text()).into_owned())
        }
        (_, Err(e)) => panic!("{e:?}"),
    }
}

const U_UNKNOWN: &str = "Cannot resolve lcl|U: unknown";

/// `X`'s ext goes from `L1` to `N` 5..14, or from `N` 0..4 to `L1`: `N`'s handle comes from (goes
/// on to) another Seq-id, so its walk reaches back to `N`'s start (on to its end), where `S`
/// throws at `U` (NCBI BLAST+ 2.17.0, e22_mb, e22_ma, e23_plus_b: rc 255 with this message, only
/// `lcl|L1` stored). On `N` alone the walk stays in the ext's range (e22_mb_c, e22_ma_c: rc 0).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:246-281
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:330-374
#[test]
fn a_location_from_or_to_another_seq_id_walks_on_to_the_maps_start_or_end() {
    let l1 = x_int(0, 9, "L1", "");
    let n = x_int(5, 14, "N", "");
    let end = x_walk_end(N_SEG_S_FIRST, 20, &[l1.clone(), n.clone()]);
    assert_eq!(end.unwrap_err(), U_UNKNOWN);
    let plus = x_int(5, 14, "N", "plus");
    let end = x_walk_end(N_SEG_S_FIRST, 20, &[l1.clone(), plus]);
    assert_eq!(end.unwrap_err(), U_UNKNOWN);
    assert_eq!(x_walk_end(N_SEG_S_FIRST, 10, &[n]), Ok(()));
    let n = x_int(0, 4, "N", "");
    let end = x_walk_end(N_SEG_S_LAST, 15, &[n.clone(), l1]);
    assert_eq!(end.unwrap_err(), U_UNKNOWN);
    assert_eq!(x_walk_end(N_SEG_S_LAST, 5, &[n]), Ok(()));
}

/// On the minus strand the walk reaches back to `N`'s start where `N` goes on to another
/// Seq-id, and on to its end where it comes from one: `N` 5..14 minus then `L1` throws at `U`
/// at `N` 0..4 (NCBI BLAST+ 2.17.0, e23d_minus_a: rc 255), `L1` then `N` 5..14 minus does not
/// (e23d_minus_b: rc 0). `both` is walked as plus (e23d_both_b: rc 255).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:330-374
#[test]
fn on_the_minus_strand_the_walk_reaches_the_other_way() {
    let l1 = x_int(0, 9, "L1", "");
    let minus = x_int(5, 14, "N", "minus");
    let end = x_walk_end(N_DELTA_S_FIRST, 20, &[minus.clone(), l1.clone()]);
    assert_eq!(end.unwrap_err(), U_UNKNOWN);
    assert_eq!(
        x_walk_end(N_DELTA_S_FIRST, 20, &[l1.clone(), minus]),
        Ok(())
    );
    let both = x_int(5, 14, "N", "both");
    let end = x_walk_end(N_DELTA_S_FIRST, 20, &[l1, both]);
    assert_eq!(end.unwrap_err(), U_UNKNOWN);
}

/// `N` from `L1` on two strands (plus and minus, or not set and plus) is not walked past the
/// ext's range (NCBI BLAST+ 2.17.0, e23d_two, e23_two_up: rc 0).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:115-140,330-374
#[test]
fn a_location_on_two_strands_of_a_seq_id_is_walked_over_its_range() {
    let l1 = x_int(0, 9, "L1", "");
    let items = [
        l1.clone(),
        x_int(5, 9, "N", "plus"),
        x_int(10, 14, "N", "minus"),
    ];
    assert_eq!(x_walk_end(N_DELTA_S_FIRST, 20, &items), Ok(()));
    let items = [l1, x_int(5, 9, "N", ""), x_int(10, 14, "N", "plus")];
    assert_eq!(x_walk_end(N_SEG_S_FIRST, 20, &items), Ok(()));
}

/// `N` 5..6 then `N` 0..1 turns back on the plus strand (`N` 0..1 minus then 12..13 minus on
/// minus): the walk covers all of `N` and throws at `U` (NCBI BLAST+ 2.17.0, e23_circ,
/// e23d_circ_m: rc 255). In the other order it stays in the ext's range (e23_circ_c,
/// e23d_circ_mc: rc 0).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:141-175,330-341
#[test]
fn a_location_that_turns_back_on_its_strand_walks_the_whole_map() {
    let (a, b) = (x_int(5, 6, "N", ""), x_int(0, 1, "N", ""));
    let end = x_walk_end(N_SEG_S_LAST, 4, &[a.clone(), b.clone()]);
    assert_eq!(end.unwrap_err(), U_UNKNOWN);
    assert_eq!(x_walk_end(N_SEG_S_LAST, 4, &[b, a]), Ok(()));
    let (a, b) = (x_int(10, 11, "N", "minus"), x_int(12, 13, "N", "minus"));
    let end = x_walk_end(N_DELTA_S_FIRST, 4, &[a.clone(), b.clone()]);
    assert_eq!(end.unwrap_err(), U_UNKNOWN);
    assert_eq!(x_walk_end(N_DELTA_S_FIRST, 4, &[b, a]), Ok(()));
}

/// An `equiv` member after the first does not come from the Seq-id before it: `equiv { L1 0..9,
/// N 5..14 }` stays in `N` 5..14 (NCBI BLAST+ 2.17.0, e23_equiv: rc 0), while `N` 5..14 after
/// an `equiv` that ends on `L1` comes from it and throws at `U` (e23_equiv_after: rc 255).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:166-181
#[test]
fn an_equiv_member_does_not_come_from_the_seq_id_before_it() {
    let (l1, n) = (x_int(0, 9, "L1", ""), x_int(5, 14, "N", ""));
    let equiv = format!("equiv {{ {l1}, {n} }}");
    assert_eq!(x_walk_end(N_SEG_S_FIRST, 20, &[equiv]), Ok(()));
    let equiv = format!("equiv {{ {l1}, {} }}", x_int(0, 1, "L1", ""));
    let end = x_walk_end(N_SEG_S_FIRST, 22, &[equiv, n]);
    assert_eq!(end.unwrap_err(), U_UNKNOWN);
}

/// `empty lcl|N` after `L1` comes from another Seq-id: its empty range reaches back to `N`'s
/// start, so the walk covers all of `N` and throws at `U` (NCBI BLAST+ 2.17.0, e23_empty_b: rc
/// 255). Before `L1` it goes on to one, which leaves the range empty (e23_empty_a: rc 0).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:100-105,246-281
/// NCBI reference (598d8ae6): c++/include/util/range.hpp:170-182,288-300
#[test]
fn an_empty_location_from_another_seq_id_walks_the_whole_map() {
    let (l1, empty) = (x_int(0, 9, "L1", ""), r#"empty local str "N""#.to_string());
    let end = x_walk_end(N_SEG_S_FIRST, 10, &[l1.clone(), empty.clone()]);
    assert_eq!(end.unwrap_err(), U_UNKNOWN);
    assert_eq!(x_walk_end(N_SEG_S_FIRST, 10, &[empty, l1]), Ok(()));
}

/// `P`'s CDS on the raw `N` is `N` 0..9 then `empty lcl|Z`, `Z` a seg of `S` 0..4 (`S` a seg of
/// `whole lcl|U`) and `L1` 0..9: the source lookup walks all of `Z`, which throws at `U`; the
/// lookup catches it and finds no source (NCBI BLAST+ 2.17.0, e23_fe: rc 0, `lcl|P|unnamed
/// protein product`). With `L1` 0..4 in place of `S` 0..4 it finds the source on `N`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:330-374
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1085-1097,1198-1201
#[test]
fn an_empty_part_of_a_cds_location_from_another_seq_id_walks_the_whole_map() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "L1" }, descr { title "l1", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } },
    seq { id { local str "S" }, descr { title "s", molinfo { biomol genomic } }, inst { repr seg, mol dna, length 5, ext seg { whole local str "U" } } },
    seq { id { local str "Z" }, descr { title "z", molinfo { biomol genomic } }, inst { repr seg, mol dna, length 15, ext seg { int { from 0, to 4, id local str "S" }, int { from 0, to 9, id local str "L1" } } } },
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" },
      annot { { data ftable { { data biosrc { org { taxname "Homo sapiens" } }, location int { from 0, to 9, id local str "N" } }, { data cdregion { frame one }, product whole local str "P", location mix { int { from 0, to 9, id local str "N" }, empty local str "Z" } } } } } },
    seq { id { local str "P" }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 3, seq-data ncbieaa "MKL" } },
    seq { id { local str "D" }, descr { title "after prot" }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" } }
  }
}
"#;
    let titles = titles_of(input).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles.len(), 6, "{titles:?}");
    assert_eq!(titles[4], "unnamed protein product");
    assert_eq!(titles[5], "after prot");
    let control = input.replace(
        r#"int { from 0, to 4, id local str "S" }, int { from 0, to 9, id local str "L1" }"#,
        r#"int { from 0, to 4, id local str "L1" }, int { from 0, to 9, id local str "L1" }"#,
    );
    let titles = titles_of(&control).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(titles[4], "unnamed protein product [Homo sapiens]");
}

/// A raw `N` of length 10 (of circular topology when `circular`) with a `Homo sapiens` source
/// feature at `src` and the CDS of `P` at `cds`, a raw `N2`, then `P` (`ftable` in place of both
/// features when given, `prot` an ftable of `P`).
fn query_entry(ftable: &str, circular: bool, prot: &str) -> String {
    let topology = if circular { ", topology circular" } else { "" };
    format!(
        r#"Bioseq-set ::= {{
  class genbank,
  seq-set {{
    seq {{ id {{ local str "N" }}, descr {{ title "n", molinfo {{ biomol genomic }} }}, inst {{ repr raw, mol dna, length 10{topology}, seq-data iupacna "ACGTACGTAC" }},
      annot {{ {{ data ftable {{ {ftable} }} }} }} }},
    seq {{ id {{ local str "N2" }}, descr {{ title "n2", molinfo {{ biomol genomic }} }}, inst {{ repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" }} }},
    seq {{ id {{ local str "P" }}, descr {{ molinfo {{ biomol peptide }} }}, inst {{ repr raw, mol aa, length 3, seq-data ncbieaa "MKL" }}{prot} }}
  }}
}}
"#
    )
}

/// `query_entry` with the source feature at `src` and `P`'s CDS at `cds`.
fn source_query_entry(cds: &str, src: &str, circular: bool) -> String {
    let ftable = format!(
        r#"{{ data biosrc {{ org {{ taxname "Homo sapiens" }} }}, location {src} }}, {{ data cdregion {{ frame one }}, product whole local str "P", location {cds} }}"#
    );
    query_entry(&ftable, circular, "")
}

/// The title of `P` in `input`, or the error that ended the reading.
fn p_title(input: &str) -> Result<String, WriteDbError> {
    let titles = titles_of(input)?;
    Ok(titles[2].clone())
}

/// `mix` of the locations `parts`.
fn mix(parts: &[String]) -> String {
    format!("mix {{ {} }}", parts.join(", "))
}

/// The source lookup through `P`'s CDS searches the one range from the CDS's start to its stop
/// (each at its positional extreme: the last part's for the start on the minus strand, an
/// `empty` part's past every length) on `N`; one whose stop comes before its start is empty and
/// finds no source, unless `N` is circular (NCBI BLAST+ 2.17.0, probes e24_s_* and e25_s_*,
/// e25_c_*, e25_u_src_mix, e25_q_equiv_far of 2026-11-30: rc 0, these titles).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:979-998,1001-1062,1085-1097
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc_mix.cpp:57-79,105-117,258-273
#[test]
fn the_source_lookup_through_a_cds_searches_from_its_start_to_its_stop() {
    let n = |from, to, strand| x_int(from, to, "N", strand);
    let n09p = n(0, 9, "plus");
    let empty = r#"empty local str "N""#.to_string();
    let whole = r#"whole local str "N""#.to_string();
    let unnamed = "unnamed protein product";
    let human = "unnamed protein product [Homo sapiens]";
    let rows: Vec<(&str, String, String, bool, &str)> = vec![
        (
            "e24_s_far",
            n(1, 3, "plus"),
            mix(&[n(0, 4, "both"), n(6, 9, "plus")]),
            false,
            unnamed,
        ),
        (
            "e24_s_far_c",
            n(1, 3, "plus"),
            mix(&[n(0, 4, "plus"), n(6, 9, "plus")]),
            false,
            human,
        ),
        (
            "e24_s_two",
            mix(&[n(1, 3, "plus"), x_int(1, 3, "N2", "minus")]),
            mix(&[n(0, 9, "both"), x_int(0, 9, "N2", "both-rev")]),
            false,
            unnamed,
        ),
        ("e24_s_whole", whole.clone(), n09p.clone(), false, human),
        (
            "e25_s_mixwhole",
            mix(std::slice::from_ref(&whole)),
            n09p.clone(),
            false,
            unnamed,
        ),
        (
            "e25_s_mixwhole_u",
            mix(std::slice::from_ref(&whole)),
            n(0, 9, ""),
            false,
            human,
        ),
        (
            "e25_s_bad",
            mix(&[n(6, 8, "plus"), n(1, 3, "plus")]),
            n09p.clone(),
            false,
            unnamed,
        ),
        (
            "e25_s_bad_ok",
            mix(&[n(1, 3, "plus"), n(6, 8, "plus")]),
            n09p.clone(),
            false,
            human,
        ),
        (
            "e25_s_minus_bad",
            mix(&[n(1, 3, "minus"), n(6, 8, "minus")]),
            n(0, 9, "minus"),
            false,
            unnamed,
        ),
        (
            "e25_s_empty1",
            mix(&[empty.clone(), n(1, 3, "plus")]),
            n09p.clone(),
            false,
            unnamed,
        ),
        (
            "e25_s_empty2",
            mix(&[n(1, 3, "plus"), empty.clone()]),
            n09p.clone(),
            false,
            unnamed,
        ),
        (
            "e25_s_pint",
            format!(
                "packed-int {{ {}, {} }}",
                &n(1, 2, "")[4..],
                &n(3, 4, "plus")[4..]
            ),
            n09p.clone(),
            false,
            human,
        ),
        (
            "e25_s_unkplus",
            mix(&[n(1, 2, ""), n(3, 4, "plus")]),
            n09p.clone(),
            false,
            human,
        ),
        (
            "e25_s_unk",
            mix(&[n(1, 2, ""), n(3, 4, "")]),
            n09p.clone(),
            false,
            human,
        ),
        (
            "e25_s_wholein",
            mix(&[whole, n(3, 4, "plus")]),
            n09p.clone(),
            false,
            unnamed,
        ),
        (
            "e25_c_cross",
            mix(&[n(7, 9, "plus"), n(0, 1, "plus")]),
            n09p.clone(),
            true,
            human,
        ),
        (
            "e25_c_cross_lin",
            mix(&[n(7, 9, "plus"), n(0, 1, "plus")]),
            n09p.clone(),
            false,
            unnamed,
        ),
        (
            "e25_c_multi_lin",
            n(1, 3, "plus"),
            mix(&[n09p.clone(), x_int(0, 9, "N2", "plus")]),
            false,
            human,
        ),
        ("e25_c_plain", n(1, 3, "plus"), n09p.clone(), true, human),
        (
            "e25_u_src_mix",
            mix(&[n(1, 3, "plus"), x_int(0, 8, "U", "plus")]),
            mix(&[n09p.clone(), x_int(0, 9, "U", "plus")]),
            false,
            human,
        ),
        (
            "e25_c_multi",
            n(1, 3, "plus"),
            mix(&[n09p.clone(), x_int(0, 9, "N2", "plus")]),
            true,
            unnamed,
        ),
        (
            "e25_u_src",
            x_int(0, 8, "U", "plus"),
            x_int(0, 9, "U", "plus"),
            false,
            human,
        ),
        (
            "e27_u_cross_all",
            mix(&[x_int(7, 8, "U", "plus"), x_int(0, 1, "U", "plus")]),
            x_int(0, 9, "U", "plus"),
            false,
            human,
        ),
        (
            "e27_u_cross_mid",
            mix(&[x_int(7, 8, "U", "plus"), x_int(0, 1, "U", "plus")]),
            x_int(3, 5, "U", "plus"),
            false,
            unnamed,
        ),
        (
            "e27_u_mid_lin",
            mix(&[x_int(1, 2, "U", "plus"), x_int(5, 6, "U", "plus")]),
            x_int(3, 4, "U", "plus"),
            false,
            unnamed,
        ),
        (
            "e27_c_mid",
            mix(&[n(7, 9, "plus"), n(0, 1, "plus")]),
            n(3, 5, "plus"),
            true,
            unnamed,
        ),
        (
            "e27_c_minus_in",
            mix(&[n(1, 2, "minus"), n(7, 9, "minus")]),
            n(0, 9, "minus"),
            true,
            human,
        ),
        (
            "e27_q_bond",
            "bond { a { point 1, strand plus, id local str \"N\" }, b { point 3, strand plus, id local str \"N\" } }"
                .to_string(),
            n09p.clone(),
            false,
            human,
        ),
    ];
    for (probe, cds, src, circular, title) in rows {
        let got = p_title(&source_query_entry(&cds, &src, circular));
        assert_eq!(got.as_deref().ok(), Some(title), "{probe}: {got:?}");
    }
}

/// The gene of `P`'s CDS (`xref` to the `LT1` gene at `gene`) names the protein when its
/// lookup through the CDS finds it (NCBI BLAST+ 2.17.0, probes e24_x_* of 2026-11-30: rc 0,
/// these titles).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:979-998,1001-1062,1085-1097
#[test]
fn the_gene_lookup_through_a_cds_searches_from_its_start_to_its_stop() {
    let n = |from, to, strand| x_int(from, to, "N", strand);
    let empty = r#"empty local str "N""#.to_string();
    let prot = r#",
      annot { { data ftable { { data prot { name { "hypothetical protein" } }, location whole local str "P" } } } }"#;
    let plain = "hypothetical protein";
    let named = "hypothetical protein LT1";
    let rows: Vec<(&str, String, String, &str)> = vec![
        (
            "e24_x_circ",
            mix(&[n(7, 9, "plus"), n(0, 1, "plus")]),
            n(3, 5, "plus"),
            plain,
        ),
        (
            "e24_x_circ_c",
            mix(&[n(7, 9, "plus"), n(0, 1, "plus")]),
            n(8, 8, "plus"),
            named,
        ),
        (
            "e24_x_empty",
            n(0, 9, "minus"),
            mix(&[empty.clone(), n(0, 8, "plus")]),
            named,
        ),
        (
            "e24_x_empty_c",
            n(0, 9, "minus"),
            mix(&[n(0, 8, "plus"), empty]),
            plain,
        ),
        (
            "e24_x_gap",
            n(4, 5, "plus"),
            mix(&[n(0, 1, "plus"), n(8, 9, "plus")]),
            plain,
        ),
        (
            "e24_x_two",
            n(0, 9, "minus"),
            mix(&[n(0, 8, "plus"), x_int(0, 8, "N2", "minus")]),
            plain,
        ),
        (
            "e24_x_two_c",
            n(0, 9, "plus"),
            mix(&[n(0, 8, "plus"), x_int(0, 8, "N2", "minus")]),
            named,
        ),
    ];
    for (probe, gene, cds, title) in rows {
        let ftable = format!(
            r#"{{ id local id 1, data gene {{ locus-tag "LT1" }}, location {gene} }}, {{ data cdregion {{ frame one }}, product whole local str "P", location {cds}, xref {{ {{ id local id 1 }} }} }}"#
        );
        let got = p_title(&query_entry(&ftable, false, prot));
        assert_eq!(got.as_deref().ok(), Some(title), "{probe}: {got:?}");
    }
}

/// `P0`'s CDS on the delta `X` (`L1` 0..9, `prf PRF1119` 0..9, `L1` 0..9): the source lookup
/// walks `X` over the one range from the CDS's start to its stop, which keeps the `prf` Seq-id's
/// name for `BAA00119`'s title when the range reaches `X` 10..19, gaps between the CDS's parts
/// included (NCBI BLAST+ 2.17.0, probes e25_k_* of 2026-11-30: rc 0). A range whose stop comes
/// before its start, on a map with a reference, is refused (NCBI, e26_k_emp_out and
/// e26_k_emp_in: rc 0, no organism).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:979-998,1001-1062,1085-1097
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:2236-2285,3794-3829
#[test]
fn the_walk_of_a_source_lookup_through_a_cds_goes_over_one_range() {
    let x = |from, to| x_int(from, to, "X", "");
    let y = x_int(0, 2, "Y", "");
    let input = |cds: &str| {
        format!(
            r#"Bioseq-set ::= {{
  class genbank,
  seq-set {{
    seq {{ id {{ local str "L1" }}, descr {{ title "local one", molinfo {{ biomol genomic }} }}, inst {{ repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" }} }},
    seq {{ id {{ local str "Y" }}, descr {{ title "y", molinfo {{ biomol genomic }} }}, inst {{ repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" }},
      annot {{ {{ data ftable {{ {{ data cdregion {{ frame one }}, product whole local str "P0", location {cds} }} }} }} }} }},
    seq {{ id {{ local str "P0" }}, descr {{ molinfo {{ biomol peptide }} }}, inst {{ repr raw, mol aa, length 3, seq-data ncbieaa "MKL" }} }},
    seq {{ id {{ genbank {{ accession "AB009101", version 1 }} }}, descr {{ molinfo {{ biomol genomic }} }}, inst {{ repr ref, mol dna, length 10, ext ref int {{ from 0, to 9, id prf {{ name "OTHERPRF", accession "PRF2000" }} }} }} }},
    set {{ class nuc-prot, seq-set {{
      seq {{ id {{ prf {{ name "PRF1119" }} }}, descr {{ title "nuc 119", molinfo {{ biomol genomic }} }}, inst {{ repr raw, mol dna, length 30, seq-data iupacna "CGCACGCTTCAGAGCATGCCTCATGAGCGG" }},
        annot {{ {{ data ftable {{
          {{ data cdregion {{ frame one }}, product whole genbank {{ accession "BAA00119", version 1 }}, location int {{ from 2, to 20, id prf {{ accession "PRF1119" }} }} }},
          {{ data biosrc {{ org {{ taxname "Escherichia coli" }} }}, location int {{ from 0, to 29, id prf {{ name "PRF1119" }} }} }} }} }} }} }},
      seq {{ id {{ genbank {{ accession "BAA00119", version 1 }} }}, descr {{ molinfo {{ biomol peptide }} }}, inst {{ repr raw, mol aa, length 10, seq-data ncbieaa "MKKKKKKKKK" }},
        annot {{ {{ data ftable {{ {{ data prot {{ name {{ "probe protein 119" }} }}, location whole genbank {{ accession "BAA00119", version 1 }} }} }} }} }} }} }} }},
    seq {{ id {{ local str "X" }}, descr {{ title "x", molinfo {{ biomol genomic }} }}, inst {{ repr delta, mol dna, length 30, ext delta {{ loc int {{ from 0, to 9, id local str "L1" }}, loc int {{ from 0, to 9, id prf {{ accession "PRF1119" }} }}, loc int {{ from 0, to 9, id local str "L1" }} }} }} }}
  }}
}}
"#
        )
    };
    let plain = "probe protein 119";
    let coli = "probe protein 119 [Escherichia coli]";
    let rows: Vec<(&str, String, &str)> = vec![
        ("e25_k_none", x(0, 4), plain),
        ("e25_k_in", x(0, 14), coli),
        ("e25_k_wide", mix(&[x(0, 4), y.clone()]), plain),
        ("e25_k_wide_in", mix(&[x(0, 14), y.clone()]), coli),
        ("e25_k_gap1", mix(&[x(0, 4), x(25, 29)]), coli),
        ("e25_k_gapm", mix(&[x(0, 4), x(25, 29), y]), plain),
    ];
    for (probe, cds, title) in rows {
        let titles = titles_of(&input(&cds)).unwrap_or_else(|e| panic!("{probe}: {e:?}"));
        assert_eq!(titles[5], title, "{probe}: {titles:?}");
    }
    for cds in [mix(&[x(15, 19), x(0, 4)]), mix(&[x(15, 19), x(0, 11)])] {
        match titles_of(&input(&cds)) {
            Err(WriteDbError::Unsupported(m)) => assert!(m.contains(QUERY_EMPTY_WALK), "{m}"),
            other => panic!("{cds}: {:?}", other.map_err(|e| format!("{e:?}"))),
        }
    }
}

/// The strand and the stop of a CDS location with an `equiv` part throw where the source lookup
/// reads them (NCBI BLAST+ 2.17.0, probes e26_s_mixequiv and e26_s_equivstop of 2026-11-30: rc
/// 255, these messages); one with a `feat` part, which NCBI does not search on one range
/// (e26_s_mixfeat: rc 255, the exception of `GetReverseComplement`), is refused.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:880-908,915-1009
#[test]
fn the_reads_of_a_cds_location_with_an_equiv_part_throw() {
    let n = |from, to| x_int(from, to, "N", "plus");
    let equiv = format!("equiv {{ {} }}", n(5, 6));
    let src = n(0, 9);
    assert_eq!(
        exception_text(&source_query_entry(
            &mix(&[n(1, 3), equiv.clone()]),
            &src,
            false
        )),
        "CSeq_loc::GetStrand(): unsupported location typeequiv"
    );
    let stop = mix(&["mix { }".to_string(), equiv]);
    assert_eq!(
        exception_text(&source_query_entry(&stop, &src, false)),
        "CSeq_loc::GetStop(): unsupported location type: equiv"
    );
    let feat = mix(&[n(1, 3), "feat local id 1".to_string()]);
    match p_title(&source_query_entry(&feat, &src, false)) {
        Err(WriteDbError::Unsupported(m)) => assert!(m.contains(QUERY_THROWS), "{m}"),
        other => panic!("{:?}", other.map_err(|e| format!("{e:?}"))),
    }
}

/// A CDS location that is an `equiv` at its top level makes the source lookup start from a
/// range NCBI BLAST+ 2.17.0 gives no feature for (probes e25_q_equiv, e25_q_equiv_far and
/// e27_q_equiv2 of 2026-11-30: rc 0, no source even where the source covers every part); LOSAT
/// refuses it. A `bond` at the top level is searched (e27_q_bond above).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:979-998,1085-1097
#[test]
fn a_cds_location_that_is_an_equiv_at_its_top_level_is_refused() {
    let n = |from, to| x_int(from, to, "N", "plus");
    let rows = [
        ("e25_q_equiv", format!("equiv {{ {} }}", n(1, 3)), n(0, 9)),
        (
            "e25_q_equiv_far",
            format!("equiv {{ {} }}", n(1, 3)),
            n(5, 9),
        ),
        (
            "e27_q_equiv2",
            format!("equiv {{ {}, {} }}", n(1, 3), n(5, 6)),
            n(0, 9),
        ),
    ];
    for (probe, cds, src) in rows {
        match p_title(&source_query_entry(&cds, &src, false)) {
            Err(WriteDbError::Unsupported(m)) => {
                assert!(m.contains(QUERY_TOP_LEVEL), "{probe}: {m}")
            }
            other => panic!("{probe}: {:?}", other.map_err(|e| format!("{e:?}"))),
        }
    }
}

/// A CDS location that crosses the origin of a circular Bioseq whose length is unset (a `seg`
/// without `length`, after the title of `P` that the lookup is made for) searches the range from its start to the Bioseq's end, which LOSAT does
/// not know: refused.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1001-1062
#[test]
fn a_cds_location_over_the_origin_of_a_circular_bioseq_of_unset_length_is_refused() {
    let input = r#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "L1" }, descr { title "l1", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } },
    seq { id { local str "P" }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 3, seq-data ncbieaa "MKL" } },
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr seg, mol dna, topology circular, ext seg { int { from 0, to 9, id local str "L1" } } },
      annot { { data ftable { { data biosrc { org { taxname "Homo sapiens" } }, location int { from 0, to 9, strand plus, id local str "N" } }, { data cdregion { frame one }, product whole local str "P", location mix { int { from 7, to 8, strand plus, id local str "N" }, int { from 0, to 1, strand plus, id local str "N" } } } } } } }
  }
}
"#;
    match titles_of(input) {
        Err(WriteDbError::Unsupported(m)) => assert!(m.contains(QUERY_CIRCULAR_LEN), "{m}"),
        other => panic!("{:?}", other.map_err(|e| format!("{e:?}"))),
    }
}

/// A part of a location without a Seq-id (`null`) adds no range and keeps the Seq-id before it,
/// so the Seq-ids on its two sides still come from and go on to each other (read from NCBI's
/// source only: no title shows it).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:91-100
#[test]
fn a_null_part_keeps_the_seq_id_before_it() {
    let piece = |id: Option<IdRef>| LocPiece {
        id,
        from: 1,
        to_open: 4,
        is_whole: false,
        strand: 1,
    };
    let loc = CompactLoc {
        pieces: vec![piece(Some(0)), piece(None), piece(Some(1))],
        ..CompactLoc::default()
    };
    let map = handle_range_map(&loc);
    assert_eq!(map.len(), 2);
    assert!(map[0].1.more_after && !map[0].1.more_before);
    assert!(map[1].1.more_before && !map[1].1.more_after);
}
