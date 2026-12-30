//! Unit tests of the TSE feature index of `asn_defline`: the Seq-id interner's chains of entries
//! with one hash, the picks NCBI's scope may take among candidate Bioseqs, and titles whose
//! feature lookups walk sequence maps.

use super::*;
use crate::seqid::model::PdbSeqId;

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

/// The Seq-id of the FASTA id `text`.
fn seq_id(text: &str) -> ParsedSeqId {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
}

fn cand(bio: u32, id: &ParsedSeqId) -> Candidate<'_> {
    Candidate { bio, id }
}

fn picks(found: Found) -> Vec<Option<u32>> {
    found_picks(found).into_vec()
}

/// PDB Seq-ids have no better version (`IsBetterVersion` is false): two Bioseqs whose PDB Seq-ids
/// the scope finds alike are both picks; text Seq-ids of one tree keep the best version; two trees
/// of one packed value are both picks (the order of their handles in memory decides).
#[test]
fn picks_follow_the_scope_match_loop() {
    let pdb = |rel: Option<Date>| {
        ParsedSeqId::Pdb(PdbSeqId {
            mol: b"1ABC".to_vec(),
            chain: Some(i32::from(b'A')),
            rel,
            chain_id: None,
        })
    };
    let (undated, dated) = (pdb(None), pdb(Some(Date::Str(b"2020".to_vec()))));
    let v1 = seq_id("gb|AB000001.1|");
    let v2 = seq_id("gb|AB000001.2|");
    let tpg = seq_id("tpg|AB000001.2|");
    assert_eq!(picks(pick_candidate(&[])), vec![None]);
    assert_eq!(picks(pick_candidate(&[cand(3, &undated)])), vec![Some(3)]);
    assert_eq!(
        picks(pick_candidate(&[cand(1, &undated), cand(2, &dated)])),
        vec![Some(1), Some(2)]
    );
    assert_eq!(
        picks(pick_candidate(&[cand(1, &v1), cand(2, &v2)])),
        vec![Some(2)]
    );
    assert_eq!(
        picks(pick_candidate(&[cand(1, &v1), cand(2, &tpg)])),
        vec![Some(1), Some(2)]
    );
    // The same Bioseq twice is one pick.
    assert_eq!(
        picks(pick_candidate(&[cand(4, &v1), cand(4, &tpg)])),
        vec![Some(4)]
    );
}

/// NCBI's walk takes the packed handles before the unpacked ones (`CSeq_id_Handle::operator<`),
/// so of Bioseqs `gb|AB000001.1|` and `gb|AB000001.1|NAMEB` that a lookup finds alike it ends at
/// the one with the name, in either order of the Bioseqs and in another tree too; a packed handle
/// of a higher version still wins in its tree (item wm-wdb of line RG-KB). The rule before it, the
/// Bioseqs of the best version of one tree or every Bioseq of two trees, gave a tie of both in the
/// first five cases and three picks in the last. NCBI 2.17.0's makeblastdb rows `t_wdb_w1` to
/// `t_wdb_w4` (inputs `wdb_w*.asn`) end at the named Bioseq: the CDS's strand in the NM title says
/// which Bioseq holds its empty part.
#[test]
fn picks_end_at_an_unpacked_handle_after_the_packed_ones() {
    let packed = seq_id("gb|AB000001.1|");
    let named = seq_id("gb|AB000001.1|NAMEB");
    let other_tree = seq_id("tpg|AB000001.1|NAMEB");
    let bare = seq_id("emb|AB000001|");
    let bare_named = seq_id("gb|AB000001|NAMEB");
    let higher = seq_id("gb|AB000001.2|");
    let tpg = seq_id("tpg|AB000001.1|");
    for cands in [
        [cand(1, &packed), cand(2, &named)],
        [cand(2, &named), cand(1, &packed)],
        [cand(1, &packed), cand(2, &other_tree)],
        [cand(1, &bare), cand(2, &bare_named)],
        [cand(1, &tpg), cand(2, &named)],
    ] {
        assert_eq!(picks(pick_candidate(&cands)), vec![Some(2)]);
    }
    assert_eq!(
        picks(pick_candidate(&[cand(1, &higher), cand(2, &named)])),
        vec![Some(1)]
    );
    // The packed handles of two trees: after `tpg`, the named one ends the walk; after the higher
    // version of its own tree, it is skipped.
    assert_eq!(
        picks(pick_candidate(&[
            cand(1, &higher),
            cand(3, &tpg),
            cand(2, &named)
        ])),
        vec![Some(1), Some(2)]
    );
}

/// The walk drops a packed handle that an unpacked one always comes after: a name alone that a
/// name of the location finds (`gb||FOO883` after `tpg|AB000883.1|`, row `t_wdb_w7`) or that a
/// `prf` accession alone finds as a name (`prf||PRF885` after `gb|PRF885.1|`, `t_wdb_w8`) ends
/// it; after the packed handles of two trees (`tpg|AB000879.1|`, `gb|AB000879.2|`, in either
/// order), the named handle of the `gb` tree is skipped where `gb|AB000879.2|` came last and
/// taken where `tpg|AB000879.1|` did, so the walk never ends at the `tpg` one (`t_wdb_w5`); after
/// `gb|AB000881.1|`, either of two named handles of two trees may end it (`t_wdb_w6`). The rule
/// before it gave every Bioseq in each case (item wm-wdb of line RG-KB). In NCBI 2.17.0's rows the
/// NM holds the first Seq-id of each case (Bioseq 0 here, where the walk never ends) and its title
/// reads the CDS's empty part on another Bioseq; in `t_wdb_w5` and `t_wdb_w6` both ends give the
/// same title.
#[test]
fn picks_drop_a_packed_handle_that_an_unpacked_one_follows() {
    let ids = |texts: &[&str]| texts.iter().map(|text| seq_id(text)).collect::<Vec<_>>();
    let found = |ids: &[ParsedSeqId]| {
        let cands: Vec<Candidate<'_>> = (0u32..).zip(ids).map(|(bio, id)| cand(bio, id)).collect();
        picks(pick_candidate(&cands))
    };
    assert_eq!(
        found(&ids(&["tpg|AB000883.1|", "gb||FOO883"])),
        vec![Some(1)]
    );
    assert_eq!(found(&ids(&["gb|PRF885.1|", "prf||PRF885"])), vec![Some(1)]);
    assert_eq!(
        found(&ids(&[
            "tpg|AB000879.1|",
            "gb|AB000879.2|",
            "emb|AB000879.1|ABNAME"
        ])),
        vec![Some(1), Some(2)]
    );
    assert_eq!(
        found(&ids(&[
            "gb|AB000881.1|",
            "emb|AB000881.1|ABNAME",
            "tpg|AB000881.1|ABNAMF"
        ])),
        vec![Some(1), Some(2)]
    );
}

/// Name matches that NCBI may or may not take (`accession_name_match`) add the picks of every
/// subset of their trees: none (here no Bioseq) and each.
#[test]
fn unsure_name_matches_add_both_outcomes() {
    let pir_name = ParsedSeqId::Pir(TextseqId {
        name: Some(b"PIR5".to_vec()),
        ..TextseqId::default()
    });
    let v1 = seq_id("gb|AB000001.1|");
    let bare = seq_id("gb|AB000001|");
    assert_eq!(
        picks(pick_candidate_unsure(&[], &[cand(5, &pir_name)])),
        vec![None, Some(5)]
    );
    assert_eq!(
        picks(pick_candidate_unsure(
            &[cand(1, &v1)],
            &[cand(5, &pir_name)]
        )),
        vec![Some(1), Some(5)]
    );
    // Without unsure matches it is `pick_candidate`.
    assert_eq!(
        picks(pick_candidate_unsure(&[cand(1, &bare)], &[])),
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
    let (picks, end) = title_picks_and_end(input);
    end.map(|()| picks)
}

/// The titles of the Bioseqs of ASN.1 text `input` up to the error that ended the reading, and
/// that error.
fn titles_and_end(input: &str) -> (Vec<String>, Result<(), WriteDbError>) {
    let (picks, end) = title_picks_and_end(input);
    (picks.into_iter().map(|t| t.text).collect(), end)
}

/// The `TitlePicks` of the Bioseqs of ASN.1 text `input` up to the error that ended the reading,
/// and that error.
fn title_picks_and_end(input: &str) -> (Vec<TitlePicks>, Result<(), WriteDbError>) {
    use crate::report::serial::asn_input::Utf8TagOnce;
    use crate::writedb::asn_source::{AsnFormat, AsnStream};
    let mut cursor = std::io::Cursor::new(input.as_bytes());
    let mut stream = AsnStream::new(
        &mut cursor,
        AsnFormat::Text,
        crate::report::serial::asn_types::read::Built::starting(
            crate::report::serial::asn_input::Names::BIOSEQ.start,
        ),
    );
    let mut utf8_once = Utf8TagOnce::default();
    let mut warn = |_: &[u8]| {};
    let mut titles = Vec::new();
    let text = |t: &[u8]| String::from_utf8_lossy(t).into_owned();
    let mut read = || -> Result<(), WriteDbError> {
        while let Some(mut src) = stream.next_source(false, &mut warn, &mut utf8_once)? {
            while let Some(bio) = src.next_bioseq(&mut warn)? {
                titles.push(TitlePicks {
                    text: text(&bio.title),
                    alternatives: bio.title_alternatives.iter().map(|a| text(a)).collect(),
                    pick_order: bio.title_pick_order,
                });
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

/// The `CompactLoc` of a `Seq-loc` in ASN.1 text, its Seq-ids interned in `interner`.
fn loc_of(text: &str, interner: &mut SeqIdInterner) -> CompactLoc {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let (loc, posts) = read_document(text.as_bytes(), named::SEQ_LOC, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    extract_loc(&loc.unwrap(), interner)
}

/// A `mix` and an `equiv` nest to any depth (the reader reads any depth): the reads of a
/// location 100,000 levels deep around a minus-strand `int` (`loc_reads` of the location and of
/// its reverse complement, and what `GetOverlappingFeatures` reads of each) are those of the
/// `int` one level deep, on a thread of the test harness's default stack (2 MiB).
#[test]
#[cfg_attr(
    all(target_os = "wasi", not(target_feature = "atomics")),
    ignore = "needs threads: wasm32-wasip1 has none"
)]
fn the_reads_of_a_location_nested_to_any_depth_are_those_of_one_level() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    const NEST: usize = 100_000;
    for kind in ["mix", "equiv"] {
        let reads_at = |depth: usize| {
            let text = format!(
                "Seq-loc ::= {}{}{}",
                format!("{kind} {{ ").repeat(depth),
                x_int(3, 9, "N", "minus"),
                " }".repeat(depth)
            );
            std::thread::Builder::new()
                .stack_size(2 << 20)
                .spawn(move || {
                    let (loc, posts) =
                        read_document(text.as_bytes(), named::SEQ_LOC, Names::STRATEGY);
                    assert!(posts.is_empty(), "{posts:?}");
                    let loc = loc.unwrap();
                    let reads = [loc_reads(&loc, false), loc_reads(&loc, true)];
                    (reads, reads.map(|reads| query_reads(&loc, &reads)))
                })
                .unwrap()
                .join()
                .expect("the reads do not overflow the stack")
        };
        let (one, deep) = (reads_at(1), reads_at(NEST));
        assert_eq!(deep, one, "{kind}");
        // `GetStrand`: the `int`'s minus strand through a `mix`; an `equiv`'s throws.
        let strand = if kind == "mix" {
            Ok(2)
        } else {
            Err(LocThrow::EquivStrand)
        };
        assert_eq!(one.0[0].strand, strand, "{kind}");
    }
}

/// `loc_reads_both` reads a location and its reverse complement in one walk: on random nests of
/// `mix` and `equiv` over every kind of leaf, its reads are those of a walk of each direction
/// alone (the parts in their order, or in the reverse order for the reverse complement), each
/// folding its parts' reads (`PartReads`) as the location closes.
#[test]
fn one_walk_reads_a_location_and_its_reverse_complement_as_two_walks() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    const STRANDS: [&str; 6] = ["", "plus", "minus", "both", "both-rev", "unknown"];
    // One direction alone, recursing (the nests here are shallow).
    fn walk(loc: &Value, rev: bool) -> LocReads {
        let (mix, equiv) = (member::seq_loc::MIX.index(), member::seq_loc::EQUIV.index());
        match as_choice(loc) {
            Some((choice, inner)) if choice == mix || choice == equiv => {
                let parts = as_list(inner).unwrap_or_default();
                let mut reads = PartReads::default();
                let mut add = |part: &Value| {
                    reads.add(as_choice(part).map(|(c, _)| c), &walk(part, rev));
                };
                if rev {
                    parts.iter().rev().for_each(&mut add);
                } else {
                    parts.iter().for_each(&mut add);
                }
                reads.close(choice == equiv, parts.is_empty(), rev)
            }
            node => leaf_reads(node)[usize::from(rev)],
        }
    }
    // The text of a random location nested at most `depth` levels.
    fn gen(depth: u32, next: &mut dyn FnMut(u64) -> u64) -> String {
        let strand = |next: &mut dyn FnMut(u64) -> u64| match STRANDS[next(6) as usize] {
            "" => String::new(),
            s => format!(" strand {s},"),
        };
        // Half of the locations above the deepest level nest.
        let kind = if depth > 0 && next(2) == 0 {
            next(2)
        } else {
            2 + next(9)
        };
        match kind {
            0 | 1 => {
                let parts: Vec<String> = (0..next(4)).map(|_| gen(depth - 1, next)).collect();
                let name = if kind == 0 { "mix" } else { "equiv" };
                format!("{name} {{ {} }}", parts.join(", "))
            }
            2 => "null NULL".to_string(),
            3 => r#"empty local str "E""#.to_string(),
            4 => r#"whole local str "W""#.to_string(),
            5 => {
                let from = next(20) as u32;
                x_int(from, from + next(5) as u32, "A", STRANDS[next(6) as usize])
            }
            6 => format!(
                r#"pnt {{ point {},{} id local str "P" }}"#,
                next(20),
                strand(next)
            ),
            7 => {
                let ivs: Vec<String> = (0..next(4))
                    .map(|_| {
                        let from = next(20) as u32;
                        x_int(from, from + next(5) as u32, "A", STRANDS[next(6) as usize])[4..]
                            .to_string()
                    })
                    .collect();
                format!("packed-int {{ {} }}", ivs.join(", "))
            }
            8 => {
                let strand = strand(next);
                let points: Vec<String> = (0..next(4)).map(|_| next(20).to_string()).collect();
                format!(
                    r#"packed-pnt {{{strand} id local str "Q", points {{ {} }} }}"#,
                    points.join(", ")
                )
            }
            9 => r#"bond { a { point 2, id local str "B" } }"#.to_string(),
            _ => "feat local id 3".to_string(),
        }
    }
    let mut seed = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = |n: u64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed % n
    };
    let mut nested = 0;
    for _ in 0..3000 {
        let text = format!("Seq-loc ::= {}", gen(3, &mut next));
        let (loc, posts) = read_document(text.as_bytes(), named::SEQ_LOC, Names::STRATEGY);
        assert!(posts.is_empty(), "{text}: {posts:?}");
        let loc = loc.unwrap();
        nested += usize::from(text.matches("mix {").count() + text.matches("equiv {").count() > 1);
        assert_eq!(
            loc_reads_both(&loc),
            [walk(&loc, false), walk(&loc, true)],
            "{text}"
        );
    }
    assert!(nested > 600, "{nested}");
}

/// The handles that `CHandleRangeMap::AddLocation` makes of the Seq-loc text `text`: per
/// handle the union of its ranges and its flags (before, after, single, first minus, circular),
/// or `None` for a location under one handle that is not circular.
fn handles_of(text: &str) -> Option<Vec<(u64, u64, [bool; 5])>> {
    let mut index = TseFeatureIndex::default();
    let loc = loc_of(text, &mut index.interner);
    let map = index.handle_range_map(&loc, false);
    if map.len() < 2 && !map.iter().any(|(_, h)| h.circular) {
        return None;
    }
    Some(
        map.iter()
            .map(|(_, h)| {
                let union = h
                    .ranges
                    .iter()
                    .map(|&(r, _)| r)
                    .fold(RANGE_EMPTY, range_combine);
                let (from, to_open) = if union.1 <= union.0 {
                    (WHOLE_TO_OPEN, WHOLE_TO_OPEN)
                } else {
                    (union.0, union.1.min(WHOLE_TO_OPEN))
                };
                let first_minus = h.ranges.first().is_some_and(|&(_, s)| s == 2);
                (
                    from,
                    to_open,
                    [
                        h.more_before,
                        h.more_after,
                        h.single_strand,
                        first_minus,
                        h.circular,
                    ],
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

/// `GetCDSForProduct` takes the first CDS of a feature iterator by product: of two CDSs that
/// name one protein with the same product range, strand and form, the one of the lower frame (a
/// frame not set is the first), then the one with no label (qualifiers and comment) before one
/// with a label, then the one first in the entry; the source of that CDS names the protein
/// (`review6C3` s21, s21b, s21c, s21d; NCBI BLAST+ 2.17.0, P's title of each probe).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:2558-2585
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:1031-1183
#[test]
fn the_cds_of_a_product_follows_the_by_product_order() {
    let probe = |cds_b: &str, cds_c: &str| {
        format!(
            r#"{{ {{ data biosrc {{ org {{ taxname "Ob" }} }}, location int {{ from 0, to 9, strand plus, id local str "N" }} }},
            {{ data biosrc {{ org {{ taxname "Oc" }} }}, location int {{ from 15, to 24, strand plus, id local str "N" }} }},
            {cds_b}, {cds_c} }}"#
        )
    };
    let cds = |extra: &str, comment: &str, from: u32, to: u32| {
        format!(
            "{{ data cdregion {{ {extra} }}{comment}, product whole local str \"P\", location int {{ from {from}, to {to}, strand plus, id local str \"N\" }} }}"
        )
    };
    let cm = r#", comment "c""#;
    let probes = [
        // file order when nothing separates them (s21c)
        (
            "plain_bc",
            cds("frame one", "", 2, 7),
            cds("frame one", "", 17, 22),
            "Ob",
        ),
        (
            "plain_cb",
            cds("frame one", "", 17, 22),
            cds("frame one", "", 2, 7),
            "Oc",
        ),
        // a frame not set is frame one
        (
            "notset_vs_one",
            cds("", "", 2, 7),
            cds("frame one", "", 17, 22),
            "Ob",
        ),
        // the lower frame first (s21b)
        (
            "frame_two_first",
            cds("frame two", "", 2, 7),
            cds("frame one", "", 17, 22),
            "Oc",
        ),
        (
            "frame_two_second",
            cds("frame one", "", 2, 7),
            cds("frame two", "", 17, 22),
            "Ob",
        ),
        // a label after no label (s21)
        (
            "label_first",
            cds("frame one", cm, 2, 7),
            cds("frame one", "", 17, 22),
            "Oc",
        ),
        (
            "label_second",
            cds("frame one", "", 2, 7),
            cds("frame one", cm, 17, 22),
            "Ob",
        ),
        // the frame before the label
        (
            "frame_over_label",
            cds("frame two", "", 2, 7),
            cds("frame one", cm, 17, 22),
            "Oc",
        ),
    ];
    for (name, b, c, want) in probes {
        let titles =
            titles_of(&tie_probe(&probe(&b, &c))).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(titles.len(), 4, "{name}: {titles:?}");
        assert_eq!(
            titles[2],
            format!("unnamed protein product [{want}]"),
            "{name}"
        );
    }
}

/// The source of a CDS is the one of the least coverage difference that holds it (NCBI BLAST+
/// 2.17.0, P's title of each probe of `review6A2` and the controls): a CDS over the origin of a
/// circular `N` with two sources over it takes the least diff, ties included (`s3_nt_*`,
/// `s2_*`: S1); a source whose location has an `equiv` is no candidate (`eq_src*`: S2); the
/// coverage counts each Seq-id apart, and a negative difference is no candidate (`syn_neg`:
/// S3); a `whole` source on a Seq-id with no Bioseq holds every range (`uw_src`: S4).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:117-247,1535-1589,1874-1909
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1179-1196
#[test]
fn the_source_of_a_cds_follows_the_subset_coverage() {
    let pi = |a: u32, b: u32, strand: &str, id: &str| {
        format!("int {{ from {a}, to {b}, strand {strand}, id {id} }}")
    };
    let n = r#"local str "N""#;
    let src = |tax: &str, loc: &str| {
        format!(r#"{{ data biosrc {{ org {{ taxname "{tax}" }} }}, location {loc} }}"#)
    };
    let cds = |loc: &str| {
        format!(
            r#"{{ data cdregion {{ frame one }}, product whole local str "P", location {loc} }}"#
        )
    };
    let probe = |ids: &str, len: u32, circular: &str, ftable: &[String]| {
        format!(
            "Bioseq-set ::= {{ class genbank, seq-set {{\n\
             seq {{ id {{ {ids} }}, descr {{ title \"n\", molinfo {{ biomol genomic }} }}, \
             inst {{ repr raw, mol dna, length {len}{circular}, seq-data iupacna \"{}\" }}, \
             annot {{ {{ data ftable {{ {} }} }} }} }},\n\
             seq {{ id {{ local str \"P\" }}, descr {{ molinfo {{ biomol peptide }} }}, \
             inst {{ repr raw, mol aa, length 3, seq-data ncbieaa \"MKL\" }} }} }} }}\n",
            "A".repeat(len as usize),
            ftable.join(", ")
        )
    };
    let mix = |parts: &[String]| format!("mix {{ {} }}", parts.join(", "));
    let circ = ", topology circular";
    let (homo, none) = (
        "unnamed protein product [Homo sapiens]",
        "unnamed protein product",
    );
    let mut probes: Vec<(String, String, String)> = Vec::new();
    // S1: s3_nt_ab / s3_nt_ba / s3_nt_m (A the whole, B over the origin), then s2_p_ab (ties).
    let a = src("Alpha", &pi(0, 159, "plus", n));
    let b = src(
        "Beta",
        &mix(&[pi(130, 159, "plus", n), pi(0, 10, "plus", n)]),
    );
    let c = cds(&mix(&[pi(140, 145, "plus", n), pi(0, 5, "plus", n)]));
    let cm = cds(&mix(&[pi(0, 5, "minus", n), pi(140, 145, "minus", n)]));
    for (name, ftable) in [
        ("s3_nt_ab", vec![a.clone(), b.clone(), c.clone()]),
        ("s3_nt_ba", vec![b.clone(), a.clone(), c.clone()]),
        ("s3_nt_m", vec![a, b, cm]),
    ] {
        probes.push((
            name.into(),
            probe(n, 160, circ, &ftable),
            "unnamed protein product [Beta]".into(),
        ));
    }
    let wide = src(
        "Alpha",
        &mix(&[pi(100, 159, "plus", n), pi(0, 90, "plus", n)]),
    );
    let wider = src(
        "Beta",
        &mix(&[pi(120, 159, "plus", n), pi(0, 110, "plus", n)]),
    );
    for (name, ftable) in [
        ("s2_p_ab", vec![wide.clone(), wider.clone(), c.clone()]),
        ("s2_p_ba", vec![wider, wide, c]),
    ] {
        probes.push((
            name.into(),
            probe(n, 160, circ, &ftable),
            "unnamed protein product [Alpha]".into(),
        ));
    }
    // S2: a source location that is or holds an `equiv`.
    let c515 = cds(&pi(5, 15, "plus", n));
    let int29 = pi(0, 29, "plus", n);
    for (name, loc, want) in [
        ("eq_ctl", int29.clone(), homo),
        ("eq_src1", format!("equiv {{ {int29} }}"), none),
        ("eq_src3", format!("equiv {{ {int29}, {int29} }}"), none),
        (
            "eq_src4",
            format!("mix {{ {int29}, equiv {{ {int29} }} }}"),
            none,
        ),
    ] {
        probes.push((
            name.into(),
            probe(n, 30, "", &[src("Homo sapiens", &loc), c515.clone()]),
            want.into(),
        ));
    }
    // S3: the CDS has pieces under two Seq-ids of `N`.
    let ids = r#"local str "N", general { db "TEST", tag str "N" }"#;
    let g = r#"general { db "TEST", tag str "N" }"#;
    for (name, second, want) in [
        ("syn_ctl", pi(5, 15, "plus", n), homo),
        ("syn_neg", pi(5, 15, "plus", g), none),
    ] {
        let loc = mix(&[pi(0, 20, "plus", n), second]);
        probes.push((
            name.into(),
            probe(
                ids,
                30,
                "",
                &[src("Homo sapiens", &pi(0, 20, "plus", n)), cds(&loc)],
            ),
            want.into(),
        ));
    }
    // S4: the Seq-id `U` has no Bioseq.
    let u = r#"local str "U""#;
    for (name, loc) in [
        ("uw_src", format!("whole {u}")),
        ("uw_ctl", pi(0, 29, "plus", u)),
    ] {
        probes.push((
            name.into(),
            probe(
                n,
                30,
                "",
                &[src("Homo sapiens", &loc), cds(&pi(0, 9, "plus", u))],
            ),
            homo.into(),
        ));
    }
    for (name, input, want) in probes {
        let titles = titles_of(&input).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(titles.len(), 2, "{name}: {titles:?}");
        assert_eq!(titles[1], want, "{name}");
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
    let mut index = TseFeatureIndex::default();
    let a = loc_of(
        r#"Seq-loc ::= int { from 1, to 3, strand plus, id local str "A" }"#,
        &mut index.interner,
    );
    let b = loc_of(
        r#"Seq-loc ::= int { from 1, to 3, strand plus, id local str "B" }"#,
        &mut index.interner,
    );
    let (Some(ra), Some(rb)) = (a.pieces[0].id, b.pieces[0].id) else {
        panic!("interned Seq-ids");
    };
    let loc = CompactLoc {
        pieces: vec![piece(Some(ra)), piece(None), piece(Some(rb))],
        ..CompactLoc::default()
    };
    let map = index.handle_range_map(&loc, false);
    assert_eq!(map.len(), 2);
    assert!(map[0].1.more_after && !map[0].1.more_before);
    assert!(map[1].1.more_before && !map[1].1.more_after);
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
    let probes: [(&str, bool, &str, &str); 28] = [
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
    ];
    for (name, circular, ftable, want) in probes {
        let titles =
            titles_of(&npd_probe(circular, ftable)).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(titles, ["n", want, "after prot"], "{name}");
    }
    // `t6d_eqc_linear`: NCBI names no gene for a CDS whose location is an equiv at its top level;
    // LOSAT refuses that crafted shape (`QUERY_TOP_LEVEL`).
    let eqc = r#"{ { data gene { locus "G" }, location int { from 0, to 29, strand plus, id local str "N" } },
            { data cdregion { frame one }, product whole local str "P", location equiv { int { from 10, to 19, strand plus, id local str "N" } } } }"#;
    match titles_of(&npd_probe(false, eqc)) {
        Err(WriteDbError::Unsupported(m)) => assert!(m.contains(QUERY_TOP_LEVEL), "{m}"),
        other => panic!("t6d_eqc_linear: {other:?}"),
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

    // A gene with a piece that is a reference to a feature is no candidate: its coverage throws,
    // and `CFeatTree` skips the pair (`fix10probe` fa_*: NCBI names the other gene, in either
    // order, and none when it is the only one).
    let with_feat = format!("mix {{ {}, feat local id 7 }}", int(0, 9));
    for (first, second, ncbi) in [(&with_feat, &plain, "Gb"), (&plain, &with_feat, "Ga")] {
        let genes = format!("{}, {}", gene("Ga", 1, first), gene("Gb", 3, second));
        let p = p_title(format!("{{ {genes}, {} }}", cds("")));
        assert_eq!(p.text, format!("{ncbi} gene product"), "{p:?}");
        assert!(p.pick_order.is_none() && p.alternatives.is_empty(), "{p:?}");
    }
    let with_feat_all = format!("mix {{ {}, feat local id 7, {} }}", int(0, 9), int(20, 29));
    let genes = format!(
        "{}, {}",
        gene("Ga", 1, &with_feat_all),
        gene("Gb", 3, &plain)
    );
    let p = p_title(format!("{{ {genes}, {} }}", cds("")));
    assert_eq!(p.text, "Gb gene product", "{p:?}");
    assert!(p.pick_order.is_none() && p.alternatives.is_empty(), "{p:?}");
    let p = p_title(format!(
        "{{ {}, {} }}",
        gene("Ga", 1, &with_feat_all),
        cds("")
    ));
    assert_eq!(p.text, "unnamed protein product", "{p:?}");
}

/// The gene of a CDS that names an mRNA is the gene of the mRNA's own pick (NCBI BLAST+ 2.17.0,
/// impl/fix7/tie4/gen `t7e_*`, P's title of each): the least overlap of the genes that hold the
/// mRNA on its strand (a gene nested in an intron, or one on the other strand, is no pick), the
/// gene a Gene-ref of the mRNA names among the genes of the tree (none: no gene), ahead of a gene
/// the CDS names itself. LOSAT refuses a Gene-ref that names two genes of the tree
/// (`FEAT_MRNA_REF`).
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
    // An mRNA that the tree of the CDS does not hold (another strand) is not its parent: the CDS
    // has the gene of its own overlap (`t7e_ms_a`: NCBI gives `Gb`).
    assert_eq!(title(vec![a, b, mrna(&[(0, 14)], "minus", ""), c]), gb);
}

/// Review 6B probes of PR #1675 (impl/fix7/run_f9/probes_*.rs from C/review6B/gen, P's title of
/// each from NCBI BLAST+ 2.17.0): an empty Gene-ref cross-reference on the mRNA a CDS names
/// suppresses its gene (`b1_*`; the controls `b1_k`, `b1_nk`, `b1_nx` have none or no link); an
/// immunoglobulin segment a CDS names is its parent (`b2_*`); trans-splicing flags that differ
/// between the CDS and its mRNA (`b7_*`); a CDS naming two mRNAs, or an mRNA that its tree does not
/// hold, or a trans-spliced mRNA and CDS inside one gene (`b8_*`, `b3_*`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1138-1157,1408-1426,2106-2232
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:2737-2759,3171-3208
#[test]
fn the_parent_a_cds_names_gives_it_its_gene_as_ncbi_does() {
    let genbank: [(&str, &str, &str); 20] = [
        (
            "b1_a",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location int { from 0, to 14, strand plus, id local str "N" }, xref { { data gene {  } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 2 } } } }"#,
            "unnamed protein product",
        ),
        (
            "b1_b",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 3, data gene { locus "Gb" }, location int { from 5, to 9, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location int { from 0, to 14, strand plus, id local str "N" }, xref { { data gene {  } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 2 } } } }"#,
            "unnamed protein product",
        ),
        (
            "b1_c",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location int { from 0, to 14, strand plus, id local str "N" }, xref { { data gene { desc "x" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 2 } } } }"#,
            "unnamed protein product",
        ),
        (
            "b1_k",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location int { from 0, to 14, strand plus, id local str "N" } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 2 } } } }"#,
            "Ga gene product",
        ),
        (
            "b2_a",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 3, data gene { locus "Gb" }, location int { from 5, to 9, strand plus, id local str "N" } }, { id local id 2, data imp { key "C_region" }, location int { from 0, to 14, strand plus, id local str "N" } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 2 } } } }"#,
            "Ga gene product",
        ),
        (
            "b2_b",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 3, data gene { locus "Gb" }, location int { from 5, to 9, strand plus, id local str "N" } }, { id local id 2, data imp { key "V_segment" }, location int { from 0, to 14, strand plus, id local str "N" } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 2 } } } }"#,
            "Ga gene product",
        ),
        (
            "b2_c",
            r#"{ { id local id 3, data gene { locus "Gb" }, location int { from 5, to 9, strand plus, id local str "N" } }, { id local id 2, data imp { key "C_region" }, location int { from 0, to 14, strand plus, id local str "N" } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 2 } } } }"#,
            "unnamed protein product",
        ),
        (
            "b7_a",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location mix { int { from 0, to 9, strand plus, id local str "N" }, int { from 20, to 29, strand minus, id local str "N" } } }, { data cdregion { frame one }, except TRUE, product whole local str "P", location mix { int { from 0, to 9, strand plus, id local str "N" }, int { from 20, to 29, strand minus, id local str "N" } }, xref { { id local id 2 } }, except-text "trans-splicing" } }"#,
            "unnamed protein product",
        ),
        (
            "b7_b",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, except TRUE, location mix { int { from 0, to 9, strand plus, id local str "N" }, int { from 20, to 29, strand minus, id local str "N" } }, except-text "trans-splicing" }, { data cdregion { frame one }, product whole local str "P", location mix { int { from 0, to 9, strand plus, id local str "N" }, int { from 20, to 29, strand minus, id local str "N" } }, xref { { id local id 2 } } } }"#,
            "Ga gene product",
        ),
        (
            "b7_c",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, except TRUE, location mix { int { from 0, to 9, strand plus, id local str "N" }, int { from 20, to 29, strand minus, id local str "N" } }, except-text "trans-splicing" }, { data cdregion { frame one }, except TRUE, product whole local str "P", location mix { int { from 0, to 9, strand plus, id local str "N" }, int { from 20, to 29, strand minus, id local str "N" } }, xref { { id local id 2 } }, except-text "trans-splicing" } }"#,
            "Ga gene product",
        ),
        (
            "b7_k",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location mix { int { from 0, to 9, strand plus, id local str "N" }, int { from 20, to 29, strand minus, id local str "N" } } }, { data cdregion { frame one }, except TRUE, product whole local str "P", location mix { int { from 0, to 9, strand plus, id local str "N" }, int { from 20, to 29, strand minus, id local str "N" } }, except-text "trans-splicing" } }"#,
            "Ga gene product",
        ),
        (
            "b8_a",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location int { from 0, to 14, strand plus, id local str "N" } }, { id local id 5, data rna { type mRNA }, location int { from 2, to 12, strand plus, id local str "N" } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 2 }, { id local id 5 } } } }"#,
            "Ga gene product",
        ),
        (
            "b8_b",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 3, data gene { locus "Gb" }, location int { from 0, to 20, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location int { from 0, to 14, strand plus, id local str "N" }, xref { { data gene { locus "Ga" } } } }, { id local id 5, data rna { type mRNA }, location int { from 0, to 14, strand plus, id local str "N" }, xref { { data gene { locus "Gb" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 2 }, { id local id 5 } } } }"#,
            "Ga gene product",
        ),
        (
            "b8_c",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 3, data gene { locus "Gb" }, location int { from 0, to 20, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location int { from 0, to 14, strand plus, id local str "N" }, xref { { data gene { locus "Ga" } } } }, { id local id 5, data rna { type mRNA }, location int { from 0, to 14, strand plus, id local str "N" }, xref { { data gene { locus "Gb" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 5 }, { id local id 2 } } } }"#,
            "Gb gene product",
        ),
        (
            "b8_d",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location int { from 0, to 14, strand minus, id local str "N" } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 2 }, { id local id 1 } } } }"#,
            "Ga gene product",
        ),
        (
            "b8_e",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, except TRUE, location mix { int { from 0, to 14, strand plus, id local str "N" }, int { from 20, to 29, strand minus, id local str "N" } }, except-text "trans-splicing" }, { data cdregion { frame one }, except TRUE, product whole local str "P", location mix { int { from 5, to 9, strand plus, id local str "N" }, int { from 20, to 24, strand minus, id local str "N" } }, xref { { id local id 2 } }, except-text "trans-splicing" } }"#,
            "Ga gene product",
        ),
        (
            "b3_a",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 3, data gene { locus "Gb" }, location int { from 5, to 9, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location int { from 0, to 14, strand minus, id local str "N" }, xref { { data gene { locus "Ga" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 2 } } } }"#,
            "Gb gene product",
        ),
        (
            "b3_b",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 3, data gene { locus "Gb" }, location int { from 5, to 9, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location int { from 20, to 29, strand plus, id local str "N" }, xref { { data gene { locus "Ga" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 2 } } } }"#,
            "Gb gene product",
        ),
        (
            "b3_c",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 9, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location int { from 0, to 14, strand minus, id local str "N" } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 2 } } } }"#,
            "Ga gene product",
        ),
        (
            "b3_d",
            r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 9, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location int { from 20, to 29, strand plus, id local str "N" } }, { data cdregion { frame one }, product whole local str "P", location int { from 5, to 9, strand plus, id local str "N" }, xref { { id local id 2 } } } }"#,
            "Ga gene product",
        ),
    ];
    for (name, ftable, want) in genbank {
        let p = title_picks_of(&npd_probe(false, ftable))
            .unwrap_or_else(|e| panic!("{name}: {e:?}"))
            .remove(1);
        assert!(p.alternatives.is_empty(), "{name}: {p:?}");
        assert_eq!(p.text, want, "{name}");
    }
    let nuc_prot: [(&str, &str, &str); 6] = [
        (
            "b1_n",
            r#"Bioseq-set ::= {
  class nuc-prot,
  seq-set {
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 30, seq-data iupacna "ACGTACGTACGTACGTACGTACGTACGTAC" }, annot { { data ftable { { id local id 1, data gene { locus-tag "ABC_0001" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA, ext name "hypothetical protein" }, location mix { int { from 0, to 9, strand plus, id local str "N" }, int { from 15, to 29, strand plus, id local str "N" } }, xref { { id local id 3 }, { data gene { } } } } } } } },
    seq { id { local str "P" }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" }, annot { { data ftable { { data prot { name { "hypothetical protein" } }, location whole local str "P" } } } } }
  },
  annot { { data ftable { { id local id 3, data cdregion { frame one }, product whole local str "P", location mix { int { from 3, to 9, strand plus, id local str "N" }, int { from 15, to 23, strand plus, id local str "N" } }, xref { { id local id 2 } } } } } }
}
"#,
            "hypothetical protein",
        ),
        (
            "b1_n1",
            r#"Bioseq-set ::= {
  class nuc-prot,
  seq-set {
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 30, seq-data iupacna "ACGTACGTACGTACGTACGTACGTACGTAC" }, annot { { data ftable { { id local id 1, data gene { locus-tag "ABC_0001" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA, ext name "hypothetical protein" }, location mix { int { from 0, to 9, strand plus, id local str "N" }, int { from 15, to 29, strand plus, id local str "N" } }, xref { { data gene { } } } } } } } },
    seq { id { local str "P" }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" }, annot { { data ftable { { data prot { name { "hypothetical protein" } }, location whole local str "P" } } } } }
  },
  annot { { data ftable { { id local id 3, data cdregion { frame one }, product whole local str "P", location mix { int { from 3, to 9, strand plus, id local str "N" }, int { from 15, to 23, strand plus, id local str "N" } }, xref { { id local id 2 } } } } } }
}
"#,
            "hypothetical protein",
        ),
        (
            "b1_nk",
            r#"Bioseq-set ::= {
  class nuc-prot,
  seq-set {
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 30, seq-data iupacna "ACGTACGTACGTACGTACGTACGTACGTAC" }, annot { { data ftable { { id local id 1, data gene { locus-tag "ABC_0001" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA, ext name "hypothetical protein" }, location mix { int { from 0, to 9, strand plus, id local str "N" }, int { from 15, to 29, strand plus, id local str "N" } }, xref { { id local id 3 } } } } } } },
    seq { id { local str "P" }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" }, annot { { data ftable { { data prot { name { "hypothetical protein" } }, location whole local str "P" } } } } }
  },
  annot { { data ftable { { id local id 3, data cdregion { frame one }, product whole local str "P", location mix { int { from 3, to 9, strand plus, id local str "N" }, int { from 15, to 23, strand plus, id local str "N" } }, xref { { id local id 2 } } } } } }
}
"#,
            "hypothetical protein ABC_0001",
        ),
        (
            "b1_nx",
            r#"Bioseq-set ::= {
  class nuc-prot,
  seq-set {
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 30, seq-data iupacna "ACGTACGTACGTACGTACGTACGTACGTAC" }, annot { { data ftable { { id local id 1, data gene { locus-tag "ABC_0001" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA, ext name "hypothetical protein" }, location mix { int { from 0, to 9, strand plus, id local str "N" }, int { from 15, to 29, strand plus, id local str "N" } }, xref { { id local id 3 }, { data gene { } } } } } } } },
    seq { id { local str "P" }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" }, annot { { data ftable { { data prot { name { "hypothetical protein" } }, location whole local str "P" } } } } }
  },
  annot { { data ftable { { id local id 3, data cdregion { frame one }, product whole local str "P", location mix { int { from 3, to 9, strand plus, id local str "N" }, int { from 15, to 23, strand plus, id local str "N" } } } } } }
}
"#,
            "hypothetical protein ABC_0001",
        ),
        (
            "b8_n",
            r#"Bioseq-set ::= {
  class nuc-prot,
  seq-set {
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 30, seq-data iupacna "ACGTACGTACGTACGTACGTACGTACGTAC" }, annot { { data ftable { { id local id 1, data gene { locus "rps12", locus-tag "ABC_0001" }, location mix { int { from 0, to 14, strand plus, id local str "N" }, int { from 20, to 29, strand minus, id local str "N" } } }, { id local id 2, data rna { type mRNA, ext name "hypothetical protein" }, except TRUE, location mix { int { from 0, to 14, strand plus, id local str "N" }, int { from 20, to 29, strand minus, id local str "N" } }, xref { { id local id 3 } }, except-text "trans-splicing" } } } } },
    seq { id { local str "P" }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" }, annot { { data ftable { { data prot { name { "hypothetical protein" } }, location whole local str "P" } } } } }
  },
  annot { { data ftable { { id local id 3, data cdregion { frame one }, except TRUE, product whole local str "P", location mix { int { from 3, to 9, strand plus, id local str "N" }, int { from 20, to 26, strand minus, id local str "N" } }, xref { { id local id 2 } }, except-text "trans-splicing" } } } }
}
"#,
            "hypothetical protein ABC_0001",
        ),
        (
            "b8_n1",
            r#"Bioseq-set ::= {
  class nuc-prot,
  seq-set {
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 30, seq-data iupacna "ACGTACGTACGTACGTACGTACGTACGTAC" }, annot { { data ftable { { id local id 1, data gene { locus "rps12", locus-tag "ABC_0001" }, location mix { int { from 0, to 14, strand plus, id local str "N" }, int { from 20, to 29, strand minus, id local str "N" } } }, { id local id 2, data rna { type mRNA, ext name "hypothetical protein" }, location mix { int { from 0, to 14, strand plus, id local str "N" }, int { from 20, to 29, strand minus, id local str "N" } }, xref { { id local id 3 } } } } } } },
    seq { id { local str "P" }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" }, annot { { data ftable { { data prot { name { "hypothetical protein" } }, location whole local str "P" } } } } }
  },
  annot { { data ftable { { id local id 3, data cdregion { frame one }, product whole local str "P", location mix { int { from 3, to 9, strand plus, id local str "N" }, int { from 20, to 26, strand minus, id local str "N" } }, xref { { id local id 2 } } } } } }
}
"#,
            "hypothetical protein ABC_0001",
        ),
    ];
    for (name, input, want) in nuc_prot {
        let p = title_picks_of(input)
            .unwrap_or_else(|e| panic!("{name}: {e:?}"))
            .remove(1);
        assert!(p.alternatives.is_empty(), "{name}: {p:?}");
        assert_eq!(p.text, want, "{name}");
    }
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

/// The probe of a segmented set `M` of `A`, `B` and `C` (impl/fix7/edges/gen/h8_*.asn: `ext` is the
/// master's segments, `ftable` its features) with the CDS product `P` after it.
fn master_gap_probe(length: u32, ext: &str, ftable: &str) -> String {
    let part = |id: &str| {
        format!(
            "seq {{ id {{ local str \"{id}\" }}, descr {{ molinfo {{ biomol genomic }} }}, inst {{ repr raw, \
             mol dna, length 10, seq-data iupacna \"ACGTACGTAC\" }} }}"
        )
    };
    format!(
        "Seq-entry ::= set {{ class genbank, seq-set {{ set {{ class segset, descr {{ molinfo {{ biomol \
         genomic }} }}, seq-set {{ seq {{ id {{ local str \"M\" }}, descr {{ molinfo {{ biomol genomic }} }}, \
         inst {{ repr seg, mol dna, length {length}, ext seg {{ {ext} }} }}, annot {{ {{ data ftable \
         {ftable} }} }} }}, set {{ class parts, seq-set {{ {}, {}, {} }} }} }} }}, seq {{ id {{ local str \
         \"P\" }}, descr {{ molinfo {{ biomol peptide }} }}, inst {{ repr raw, mol aa, length 3, seq-data \
         ncbieaa \"MKL\" }} }} }} }}\n",
        part("A"),
        part("B"),
        part("C")
    )
}

/// A feature location that skips a segment of the master of a segmented set gets that segment as an
/// empty range on the location's strand (`more_before` and `more_after` set), which a search of
/// the whole segment finds (NCBI 2.17.0 titles of each probe, `p/h8_*_ncbi`): the gene of a CDS on
/// the skipped segment is found when the strands agree and not when they are opposite, a source
/// on the skipped segment hides the one over it, and no case is refused.
#[test]
fn a_feature_skipping_a_segment_of_the_master_is_found_by_the_search_of_that_segment() {
    let cases: [(&str, u32, &str, &str, &str); 18] = [
        (
            "h8_a",
            30,
            r#"whole local str "A", whole local str "B", whole local str "C""#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { id local id 2, data gene { locus "G2" }, location int { from 1, to 9, strand plus, id local str "B" } }, { id local id 3, data rna { type mRNA }, location int { from 1, to 8, strand plus, id local str "B" }, xref { { data gene { locus "G1" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand plus, id local str "B" }, xref { { id local id 3 } } } }"#,
            "G1 gene product",
        ),
        (
            "h8_b",
            30,
            r#"whole local str "A", whole local str "B", whole local str "C""#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 1, to 5, strand minus, id local str "C" }, int { from 2, to 8, strand minus, id local str "A" } } }, { id local id 2, data gene { locus "G2" }, location int { from 1, to 9, strand plus, id local str "B" } }, { id local id 3, data rna { type mRNA }, location int { from 1, to 8, strand plus, id local str "B" }, xref { { data gene { locus "G1" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand plus, id local str "B" }, xref { { id local id 3 } } } }"#,
            "G1 gene product",
        ),
        (
            "h8_c",
            30,
            r#"whole local str "A", whole local str "B", whole local str "C""#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 1, to 5, strand minus, id local str "C" }, int { from 2, to 8, strand minus, id local str "A" } } }, { id local id 2, data gene { locus "G2" }, location int { from 1, to 9, strand minus, id local str "B" } }, { id local id 3, data rna { type mRNA }, location int { from 1, to 8, strand minus, id local str "B" }, xref { { data gene { locus "G1" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand minus, id local str "B" }, xref { { id local id 3 } } } }"#,
            "unnamed protein product",
        ),
        (
            "h8_d",
            30,
            r#"whole local str "A", whole local str "B", whole local str "C""#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { id local id 2, data gene { locus "G2" }, location int { from 1, to 9, strand minus, id local str "B" } }, { id local id 3, data rna { type mRNA }, location int { from 1, to 8, strand minus, id local str "B" }, xref { { data gene { locus "G1" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand minus, id local str "B" }, xref { { id local id 3 } } } }"#,
            "unnamed protein product",
        ),
        (
            "h8_e",
            30,
            r#"whole local str "A", whole local str "B", whole local str "C""#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { id local id 2, data gene { locus "GB" }, location int { from 0, to 9, strand plus, id local str "B" } }, { data cdregion { frame one }, product whole local str "P", location mix { int { from 3, to 6, strand plus, id local str "A" }, int { from 2, to 4, strand plus, id local str "C" } } } }"#,
            "G1 gene product",
        ),
        (
            "h8_f",
            30,
            r#"whole local str "A", whole local str "B", whole local str "C""#,
            r#"{ { id local id 1, data biosrc { org { taxname "Orgs sp." } }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { id local id 2, data biosrc { org { taxname "Own sp." } }, location int { from 0, to 9, strand plus, id local str "B" } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand plus, id local str "B" } } }"#,
            "unnamed protein product [Own sp.]",
        ),
        (
            "h8_f2",
            30,
            r#"whole local str "A", whole local str "B", whole local str "C""#,
            r#"{ { id local id 1, data biosrc { org { taxname "Orgs sp." } }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand plus, id local str "B" } } }"#,
            "unnamed protein product",
        ),
        (
            "h8_g",
            30,
            r#"whole local str "A", whole local str "B", whole local str "C""#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand plus, id local str "B" } } }"#,
            "unnamed protein product",
        ),
        (
            "h8_h",
            30,
            r#"whole local str "A", whole local str "B", whole local str "C""#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { id local id 2, data gene { locus "GB" }, location int { from 0, to 9, strand plus, id local str "B" } }, { data cdregion { frame one }, product whole local str "P", location mix { int { from 3, to 6, strand plus, id local str "A" }, int { from 2, to 4, strand plus, id local str "B" } } } }"#,
            "unnamed protein product",
        ),
        (
            "h8_i",
            30,
            r#"int { from 0, to 9, strand plus, id local str "A" }, int { from 0, to 9, strand minus, id local str "B" }, int { from 0, to 9, strand plus, id local str "C" }"#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { id local id 2, data gene { locus "G2" }, location int { from 1, to 9, strand plus, id local str "B" } }, { id local id 3, data rna { type mRNA }, location int { from 1, to 8, strand plus, id local str "B" }, xref { { data gene { locus "G1" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand plus, id local str "B" }, xref { { id local id 3 } } } }"#,
            "G1 gene product",
        ),
        (
            "h8_j",
            30,
            r#"int { from 0, to 9, strand minus, id local str "A" }, int { from 0, to 9, strand minus, id local str "B" }, int { from 0, to 9, strand minus, id local str "C" }"#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { id local id 2, data gene { locus "G2" }, location int { from 1, to 9, strand plus, id local str "B" } }, { id local id 3, data rna { type mRNA }, location int { from 1, to 8, strand plus, id local str "B" }, xref { { data gene { locus "G1" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand plus, id local str "B" }, xref { { id local id 3 } } } }"#,
            "unnamed protein product",
        ),
        (
            "h8_k",
            30,
            r#"int { from 0, to 9, strand minus, id local str "A" }, int { from 0, to 9, strand minus, id local str "B" }, int { from 0, to 9, strand minus, id local str "C" }"#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 1, to 5, strand plus, id local str "C" }, int { from 2, to 8, strand plus, id local str "A" } } }, { id local id 2, data gene { locus "G2" }, location int { from 1, to 9, strand plus, id local str "B" } }, { id local id 3, data rna { type mRNA }, location int { from 1, to 8, strand plus, id local str "B" }, xref { { data gene { locus "G1" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand plus, id local str "B" }, xref { { id local id 3 } } } }"#,
            "unnamed protein product",
        ),
        (
            "h8_m",
            30,
            r#"whole local str "A", whole local str "B", whole local str "C", whole local str "A""#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { id local id 2, data gene { locus "G2" }, location int { from 1, to 9, strand plus, id local str "B" } }, { id local id 3, data rna { type mRNA }, location int { from 1, to 8, strand plus, id local str "B" }, xref { { data gene { locus "G1" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand plus, id local str "B" }, xref { { id local id 3 } } } }"#,
            "G1 gene product",
        ),
        (
            "h8_m2",
            40,
            r#"whole local str "A", whole local str "B", whole local str "C", whole local str "A""#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { id local id 2, data gene { locus "G2" }, location int { from 1, to 9, strand plus, id local str "B" } }, { id local id 3, data rna { type mRNA }, location int { from 1, to 8, strand plus, id local str "B" }, xref { { data gene { locus "G1" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand plus, id local str "B" }, xref { { id local id 3 } } } }"#,
            "unnamed protein product",
        ),
        (
            "h8_m3",
            30,
            r#"whole local str "A", whole local str "A", whole local str "B", whole local str "C""#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { id local id 2, data gene { locus "G2" }, location int { from 1, to 9, strand plus, id local str "B" } }, { id local id 3, data rna { type mRNA }, location int { from 1, to 8, strand plus, id local str "B" }, xref { { data gene { locus "G1" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand plus, id local str "B" }, xref { { id local id 3 } } } }"#,
            "unnamed protein product",
        ),
        (
            "h8_m4",
            40,
            r#"whole local str "A", whole local str "A", whole local str "B", whole local str "C""#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { id local id 2, data gene { locus "G2" }, location int { from 1, to 9, strand plus, id local str "B" } }, { id local id 3, data rna { type mRNA }, location int { from 1, to 8, strand plus, id local str "B" }, xref { { data gene { locus "G1" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand plus, id local str "B" }, xref { { id local id 3 } } } }"#,
            "G1 gene product",
        ),
        (
            "h8_n",
            30,
            r#"whole local str "A", whole local str "B", whole local str "C""#,
            r#"{ { id local id 1, data gene { locus "G1" }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { id local id 3, data rna { type mRNA }, location int { from 0, to 8, strand plus, id local str "C" }, xref { { data gene { locus "G1" } } } }, { data cdregion { frame one }, product whole local str "P", location int { from 3, to 6, strand plus, id local str "C" }, xref { { id local id 3 } } } }"#,
            "G1 gene product",
        ),
        (
            "h_f_cdsb",
            30,
            r#"whole local str "A", whole local str "B", whole local str "C""#,
            r#"{ { id local id 1, data gene { locus-tag "LT1" }, location mix { int { from 2, to 8, strand plus, id local str "A" }, int { from 1, to 5, strand plus, id local str "C" } } }, { data cdregion { frame one }, product whole local str "P", location mix { int { from 3, to 6, strand plus, id local str "A" }, int { from 5, to 6, strand plus, id local str "B" }, int { from 2, to 4, strand plus, id local str "C" } } } }"#,
            "unnamed protein product",
        ),
    ];
    for (name, length, ext, ftable, want) in cases {
        let (titles, end) = titles_and_end(&master_gap_probe(length, ext, ftable));
        assert!(end.is_ok(), "{name}: refused");
        assert_eq!(titles.last().map(String::as_str), Some(want), "{name}");
    }
}

/// A gene inside the intron of a CDS of two exons is not among the genes of its tree, though the
/// CDS's total range covers it: NCBI searches each range of the CDS, so an mRNA that names the
/// intron gene gives the CDS no gene (NCBI 2.17.0 titles of impl/fix7/edges/gen/h8_intron.asn and
/// h8_intron_m.asn: both "unnamed protein product").
#[test]
fn a_gene_in_the_intron_of_a_cds_is_not_in_its_tree() {
    for ftable in [
        r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 3, data gene { locus "Gb" }, location int { from 5, to 9, strand plus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location int { from 0, to 20, strand plus, id local str "N" }, xref { { data gene { locus "Gb" } } } }, { data cdregion { frame one }, product whole local str "P", location mix { int { from 0, to 3, strand plus, id local str "N" }, int { from 12, to 20, strand plus, id local str "N" } }, xref { { id local id 2 } } } }"#,
        r#"{ { id local id 1, data gene { locus "Ga" }, location int { from 0, to 29, strand plus, id local str "N" } }, { id local id 3, data gene { locus "Gb" }, location int { from 5, to 9, strand minus, id local str "N" } }, { id local id 2, data rna { type mRNA }, location int { from 0, to 20, strand plus, id local str "N" }, xref { { data gene { locus "Gb" } } } }, { data cdregion { frame one }, product whole local str "P", location mix { int { from 0, to 3, strand minus, id local str "N" }, int { from 12, to 20, strand minus, id local str "N" } }, xref { { id local id 2 } } } }"#,
    ] {
        let (titles, end) = titles_and_end(&npd_probe(false, ftable));
        assert!(end.is_ok());
        assert_eq!(titles[1], "unnamed protein product");
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1138-1157
// `annots_record_features` holds of a Bioseq's annotations where the TSE feature index records a
// feature of them (`extract_feature`): a parent a CDS may name (an mRNA, an imported key of an
// immunoglobulin segment), a Prot-ref, a gene, a CDS, a BioSource; not another RNA or imported
// key, a comment, a graph.
#[test]
fn annots_record_features_is_what_the_index_records() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let ftable = |data: &str| {
        format!("{{ data ftable {{ {{ data {data}, location whole local str \"s1\" }} }} }}")
    };
    let graph = "{ data graph { { loc whole local str \"s1\", numval 1, graph int { max 1, min 0, \
                 axis 0, values { 1 } } } } }"
        .to_string();
    let cases: [(Vec<String>, bool); 12] = [
        (vec![ftable("comment NULL")], false),
        (vec![graph.clone()], false),
        (vec![ftable("rna { type mRNA }")], true),
        (vec![ftable("rna { type tRNA }")], false),
        (vec![ftable("imp { key \"C_region\" }")], true),
        (vec![ftable("imp { key \"J_segment\" }")], true),
        (vec![ftable("imp { key \"misc_feature\" }")], false),
        (vec![ftable("prot { name { \"p1\" } }")], true),
        (vec![ftable("gene { locus \"g1\" }")], true),
        (vec![ftable("cdregion { frame one }")], true),
        (
            vec![ftable("biosrc { org { taxname \"Homo sapiens\" } }")],
            true,
        ),
        (
            vec![
                graph,
                ftable("comment NULL"),
                ftable("gene { locus \"g1\" }"),
            ],
            true,
        ),
    ];
    for (annots, expected) in cases {
        let text = format!(
            "Bioseq ::= {{ id {{ local str \"s1\" }}, inst {{ repr raw, mol dna, length 4 }}, \
             annot {{ {} }} }}",
            annots.join(", ")
        );
        let (bio, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
        assert!(posts.is_empty(), "{text}: {posts:?}");
        let bio = bio.expect("a Bioseq");
        let annot = bio
            .member(member::bioseq::ANNOT.index())
            .expect("annotations");
        let mut index = TseFeatureIndex::default();
        index.scan_annots(annot);
        let recorded = [
            index.mrnas.len(),
            index.prots.len(),
            index.genes.len(),
            index.cds.len(),
            index.biosrcs.len(),
        ]
        .iter()
        .any(|&n| n > 0);
        assert_eq!(recorded, expected, "{text}");
        assert_eq!(
            annots_record_features(as_list(annot).expect("a list")),
            recorded,
            "{text}"
        );
    }
}

/// A `ref` Bioseq with letters whose reference name is a tie of the scope (`DynamicName`: the
/// Bioseq's `prf` name against an accession, held by the blocker AB009101) reads the title of the
/// Bioseq that the pick finds, as NCBI's `CSeqdesc_CI` does (`AB009100.1|nuc 119`). The tie keeps
/// the reference chain out of the pre-pass, so each pass rebuilds the input from its own chain.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seqdesc_ci.cpp:84-96,258-283
#[test]
fn a_reference_whose_name_is_a_tie_gives_its_title_through_the_pass_chain() {
    let input =
        include_str!("../../tests/fixtures/asn1/makeblastdb/in/ref_chain_tie_blocker_title.asn");
    let titles = titles_of(input).unwrap();
    assert_eq!(
        titles.iter().filter(|t| t.as_str() == "nuc 119").count(),
        2,
        "{titles:?}"
    );
}

/// An `AutodefOptions` user object that only the reference chain reaches (on the Bioseq that the
/// `ref` extension names) is read only where `GenerateDefline` runs `CAutoDef`: a titled Bioseq
/// keeps its title (`t1`), an untitled one takes the chain's title (`t2`), and an untitled one
/// that is neither TLS nor NZ with no title on its chain is refused (LOSAT's AutoDef input reads
/// the descriptors of the Bioseq and of its sets only; NCBI BLAST+ 2.17.0 titles it
/// `Homo sapiens sequence`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3974-3991
#[test]
fn autodef_options_on_the_reference_chain_are_refused_only_where_cautodef_runs() {
    let titled =
        include_str!("../../tests/fixtures/asn1/makeblastdb/in/ref_chain_autodef_titled.asn");
    assert_eq!(titles_of(titled).unwrap(), ["t1", "t2"]);
    let by_chain = include_str!(
        "../../tests/fixtures/asn1/makeblastdb/in/ref_chain_autodef_target_titled.asn"
    );
    assert_eq!(titles_of(by_chain).unwrap(), ["t2", "t2"]);
    let untitled = by_chain.replacen("title \"t2\", ", "", 1);
    assert_ne!(untitled, by_chain);
    match titles_of(&untitled) {
        Err(WriteDbError::Unsupported(m)) => {
            assert!(m.contains("only a Bioseq's reference chain reaches"), "{m}");
        }
        other => panic!("{other:?}"),
    }
}

/// A reference chain walked against a chain walked before (`ChainWalk`) is `None` only where it
/// reaches the same Bioseqs in the same order; one that stops early, goes on further or turns
/// elsewhere is copied whole, and a Bioseq reached twice (or the Bioseq it starts from) is a
/// cycle, whether or not it is one of the known chain's.
#[test]
fn a_chain_walk_is_none_only_where_it_reaches_the_known_chain() {
    let walk = |known: &[usize], reached: &[usize]| {
        let mut walk = ChainWalk::new(1, known);
        for &next in reached {
            walk.reach(next)?;
        }
        Ok::<_, RefChainEnd>(walk.end())
    };
    assert_eq!(walk(&[], &[]), Ok(None));
    assert_eq!(walk(&[], &[3, 5]), Ok(Some(vec![3, 5])));
    assert_eq!(walk(&[3, 5], &[3, 5]), Ok(None));
    assert_eq!(walk(&[3, 5], &[]), Ok(Some(vec![])));
    assert_eq!(walk(&[3, 5], &[3]), Ok(Some(vec![3])));
    assert_eq!(walk(&[3, 5], &[3, 5, 6]), Ok(Some(vec![3, 5, 6])));
    assert_eq!(walk(&[3, 5], &[3, 7, 9]), Ok(Some(vec![3, 7, 9])));
    assert_eq!(walk(&[3, 5], &[4]), Ok(Some(vec![4])));
    assert_eq!(walk(&[], &[1]), Err(RefChainEnd::Cycle));
    assert_eq!(walk(&[3, 5], &[3, 3]), Err(RefChainEnd::Cycle));
    assert_eq!(walk(&[3, 5], &[3, 7, 3]), Err(RefChainEnd::Cycle));
    assert_eq!(walk(&[3, 5], &[3, 5, 1]), Err(RefChainEnd::Cycle));
}
