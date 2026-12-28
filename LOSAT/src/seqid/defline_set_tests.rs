use super::*;

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:486-522 (cited at
// `ordered_key`)
// The Seq-ids that a map keyed by Seq-ids holds once: the case of compared letters, an integer
// string tag, a Textseq-id's name beside its accession and version, a pdb chain's letter.
#[test]
fn ordered_keys_are_equal_where_compare_ordered_is() {
    let text = |acc: Option<&str>, version: Option<i32>, name: Option<&str>| TextseqId {
        name: name.map(|name| name.as_bytes().to_vec()),
        accession: acc.map(|acc| acc.as_bytes().to_vec()),
        release: None,
        version,
    };
    let same = |a: &ParsedSeqId, b: &ParsedSeqId| ordered_key(a) == ordered_key(b);
    let local = |s: &str| ParsedSeqId::Local(ObjectId::Str(s.as_bytes().to_vec()));
    assert!(same(&local("p5"), &local("P5")));
    assert!(same(&local("5"), &ParsedSeqId::Local(ObjectId::Id(5))));
    assert!(!same(&local("05"), &ParsedSeqId::Local(ObjectId::Id(5))));
    assert!(!same(&local("p5"), &local("p6")));
    let other = |acc, version, name| ParsedSeqId::Other(text(acc, version, name));
    assert!(same(
        &other(Some("NP_1"), Some(1), Some("a")),
        &other(Some("np_1"), Some(1), Some("b"))
    ));
    assert!(!same(
        &other(Some("NP_1"), Some(1), None),
        &other(Some("NP_1"), Some(2), None)
    ));
    assert!(!same(
        &other(Some("NP_1"), None, Some("a")),
        &other(Some("NP_1"), None, Some("b"))
    ));
    assert!(!same(
        &other(Some("NP_1"), Some(1), None),
        &other(Some("NP_1"), None, None)
    ));
    assert!(!same(
        &other(Some("X"), Some(1), None),
        &ParsedSeqId::Genbank(text(Some("X"), Some(1), None))
    ));
    let general = |db: &str, tag: ObjectId| {
        ParsedSeqId::General(Dbtag {
            db: db.as_bytes().to_vec(),
            tag,
        })
    };
    assert!(same(
        &general("BL_ORD_ID", ObjectId::Id(7)),
        &general("bl_ord_id", ObjectId::Str(b"7".to_vec()))
    ));
    assert!(!same(
        &general("BL_ORD_ID", ObjectId::Id(7)),
        &general("BL_ORD_ID", ObjectId::Id(8))
    ));
    let pdb = |chain: Option<i32>, chain_id: Option<&str>| {
        ParsedSeqId::Pdb(PdbSeqId {
            mol: b"1ABC".to_vec(),
            chain,
            rel: None,
            chain_id: chain_id.map(|id| id.as_bytes().to_vec()),
        })
    };
    assert!(same(&pdb(Some(65), None), &pdb(None, Some("A"))));
    assert!(!same(&pdb(None, Some("a")), &pdb(None, Some("A"))));
    assert!(!same(&ParsedSeqId::Gi(5), &ParsedSeqId::Gibbsq(5)));
}

// `CObject_id::GetIdType` (Object_id.cpp:93-161): the strings that are integers, and those
// that stay strings (an error of `StringToInt8`, a `+`, leading zeros, `-0`). The conversion
// ends at a 0 byte, so `5\0x` is the integer 5 (the string's size is still 3).
#[test]
fn object_id_strings_are_typed_as_ncbis_get_id_type() {
    let number = |text: &[u8]| object_id_number(&ObjectId::Str(text.to_vec()));
    let integers: [(&[u8], i64); 7] = [
        (b"5", 5),
        (b"0", 0),
        (b"-12", -12),
        (b"9223372036854775807", i64::MAX),
        (b"-9223372036854775808", i64::MIN),
        (b"5\x00x", 5),
        (b"-7\x00", -7),
    ];
    for (text, value) in integers {
        assert_eq!(number(text), Some(value), "{text:?}");
    }
    let strings: [&[u8]; 14] = [
        b"",
        b"-",
        b"+5",
        b"05",
        b"-05",
        b"-0",
        b"00",
        b"0\x00",
        b" 5",
        b"5 ",
        b"5x",
        b"9223372036854775808",
        b"abc",
        b"\xff5",
    ];
    for text in strings {
        assert_eq!(number(text), None, "{text:?}");
    }
    assert_eq!(object_id_number(&ObjectId::Id(-3)), Some(-3));
}

// NCBI reference (598d8ae6): c++/src/objmgr/seq_id_sort.cpp:46-140
// Line DBID ord-hold: `CSortableSeq_id` orders `general` ids by the parts of their database and
// tag (numbers first and by value, texts by bytes, a shorter list first), other ids as
// `CompareOrdered`.
#[test]
fn compare_sortable_orders_general_ids_by_parts() {
    use std::cmp::Ordering;
    let general = |db: &str, tag: ObjectId| {
        ParsedSeqId::General(Dbtag {
            db: db.as_bytes().to_vec(),
            tag,
        })
    };
    let text = |s: &str| ObjectId::Str(s.as_bytes().to_vec());
    let cmp = |a: &ParsedSeqId, b: &ParsedSeqId| compare_sortable(a, b);
    // Numbers by value (`CompareOrdered` compares the texts "a.10" and "a.9" by bytes).
    let a9 = general("db", text("a.9"));
    let a10 = general("db", text("a.10"));
    assert_eq!(cmp(&a9, &a10), Some(Ordering::Less));
    assert_eq!(compare_ordered(&a9, &a10), Some(Ordering::Greater));
    // A number before a text; a shorter list first; empty parts dropped.
    assert_eq!(
        cmp(&general("db", ObjectId::Id(7)), &general("db", text("x"))),
        Some(Ordering::Less)
    );
    assert_eq!(
        cmp(&general("db", text("a")), &general("db", text("a.1"))),
        Some(Ordering::Less)
    );
    assert_eq!(
        cmp(&general("db", text("a..1")), &general("db", text("a.1."))),
        Some(Ordering::Equal)
    );
    // "01" and 1 are one part: different ids, one place (a tie of the sort).
    assert_eq!(
        cmp(&general("db", text("01")), &general("db", ObjectId::Id(1))),
        Some(Ordering::Equal)
    );
    // Texts by bytes (case counts); a database of digits is a number.
    assert_eq!(
        cmp(&general("DB", text("x")), &general("db", text("a"))),
        Some(Ordering::Less)
    );
    assert_eq!(
        cmp(&general("10", text("x")), &general("9", text("x"))),
        Some(Ordering::Greater)
    );
    // A negative `int` tag is a large unsigned number.
    assert_eq!(
        cmp(
            &general("db", ObjectId::Id(-1)),
            &general("db", text("x.1"))
        ),
        Some(Ordering::Less)
    );
    assert_eq!(
        cmp(
            &general("db", ObjectId::Id(-1)),
            &general("db", ObjectId::Id(5))
        ),
        Some(Ordering::Greater)
    );
    // Other ids as `CompareOrdered`.
    let gb = |acc: &str| {
        ParsedSeqId::Genbank(TextseqId {
            accession: Some(acc.as_bytes().to_vec()),
            version: Some(1),
            ..TextseqId::default()
        })
    };
    assert_eq!(
        cmp(&gb("ZZ000001"), &gb("AA000900")),
        Some(Ordering::Greater)
    );
    assert_eq!(
        cmp(&gb("AA000001"), &general("db", text("x"))),
        compare_ordered(&gb("AA000001"), &general("db", text("x")))
    );
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:486-522
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Textseq_id.cpp:178-225
// NCBI reference (598d8ae6): c++/src/objects/general/Object_id.cpp:145-161
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Patent_seq_id.cpp:60-67
// NCBI reference (598d8ae6): c++/src/objects/seqloc/PDB_seq_id.cpp:70-91
#[test]
fn compare_ordered_matches_ncbi_seq_id_order() {
    use crate::seqid::model::IdPat;
    use std::cmp::Ordering;

    let text = |acc: Option<&str>, version: Option<i32>, name: Option<&str>| TextseqId {
        name: name.map(|name| name.as_bytes().to_vec()),
        accession: acc.map(|acc| acc.as_bytes().to_vec()),
        release: None,
        version,
    };
    let local_str = |s: &str| ParsedSeqId::Local(ObjectId::Str(s.as_bytes().to_vec()));
    let general = |db: &str, tag: ObjectId| {
        ParsedSeqId::General(Dbtag {
            db: db.as_bytes().to_vec(),
            tag,
        })
    };
    let pdb = |mol: &str, chain: Option<i32>, chain_id: Option<&str>| {
        ParsedSeqId::Pdb(PdbSeqId {
            mol: mol.as_bytes().to_vec(),
            chain,
            rel: None,
            chain_id: chain_id.map(|id| id.as_bytes().to_vec()),
        })
    };
    let patent = |seqid: i32, country: &str, num: &str| {
        ParsedSeqId::Patent(PatentSeqId {
            seqid,
            cit: IdPat {
                country: country.as_bytes().to_vec(),
                id: PatentNumber::Number(num.as_bytes().to_vec()),
                doc_type: None,
            },
        })
    };

    // Alternative tag order: local < gibbsq < genbank < patent < other < general < gi < pdb.
    // Notably `bbs|123` (e_Gibbsq) precedes `gi|1` (e_Gi) even though `gi|1` is packed.
    assert_eq!(
        compare_ordered(&ParsedSeqId::Gibbsq(123), &ParsedSeqId::Gi(1)),
        Some(Ordering::Less)
    );
    assert_eq!(
        compare_ordered(&local_str("z"), &ParsedSeqId::Gibbsq(1)),
        Some(Ordering::Less)
    );
    assert_eq!(
        compare_ordered(
            &ParsedSeqId::Genbank(text(Some("ZZZ"), Some(1), None)),
            &ParsedSeqId::Other(text(Some("AAA"), Some(1), None))
        ),
        Some(Ordering::Less)
    );
    assert_eq!(
        compare_ordered(&general("BL_ORD_ID", ObjectId::Id(0)), &ParsedSeqId::Gi(1)),
        Some(Ordering::Less)
    );
    assert_eq!(
        compare_ordered(&ParsedSeqId::Gi(1), &pdb("1ABC", Some(65), None)),
        Some(Ordering::Less)
    );

    // Local/General Object-id: integer tags precede string tags; string tags are case-insensitive.
    assert_eq!(
        compare_ordered(&ParsedSeqId::Local(ObjectId::Id(99)), &local_str("a")),
        Some(Ordering::Less)
    );
    assert_eq!(
        compare_ordered(&local_str("5"), &ParsedSeqId::Local(ObjectId::Id(6))),
        Some(Ordering::Less)
    );
    assert_eq!(
        compare_ordered(&local_str("5"), &ParsedSeqId::Local(ObjectId::Id(5))),
        Some(Ordering::Equal)
    );
    assert_eq!(
        compare_ordered(&local_str("alpha"), &local_str("BETA")),
        Some(Ordering::Less)
    );
    assert_eq!(
        compare_ordered(
            &general("aa", ObjectId::Id(9)),
            &general("AB", ObjectId::Id(1))
        ),
        Some(Ordering::Less)
    );
    assert_eq!(
        compare_ordered(
            &general("db", ObjectId::Id(10)),
            &general("DB", ObjectId::Str(b"05".to_vec()))
        ),
        Some(Ordering::Less)
    );

    // Textseq-id: accession (None < Some, nocase), version (None < Some), then name unless both
    // accession and version are set.
    let gb = |acc, ver, name| ParsedSeqId::Genbank(text(acc, ver, name));
    assert_eq!(
        compare_ordered(&gb(None, None, Some("z")), &gb(Some("A"), None, None)),
        Some(Ordering::Less)
    );
    assert_eq!(
        compare_ordered(
            &gb(Some("aaa"), Some(1), Some("z")),
            &gb(Some("AAA"), Some(1), Some("a"))
        ),
        Some(Ordering::Equal)
    );
    assert_eq!(
        compare_ordered(
            &gb(Some("AAA"), None, Some("z")),
            &gb(Some("AAA"), Some(1), None)
        ),
        Some(Ordering::Less)
    );
    assert_eq!(
        compare_ordered(
            &gb(Some("AAA"), None, Some("a")),
            &gb(Some("AAA"), None, Some("B"))
        ),
        Some(Ordering::Less)
    );

    // PDB: case-insensitive mol, case-sensitive effective chain id (`'A' < 'a'`).
    assert_eq!(
        compare_ordered(&pdb("1abc", Some(65), None), &pdb("1ABC", None, Some("A"))),
        Some(Ordering::Equal)
    );
    assert_eq!(
        compare_ordered(&pdb("1ABC", None, Some("A")), &pdb("1ABC", None, Some("a"))),
        Some(Ordering::Less)
    );
    assert_eq!(
        compare_ordered(&pdb("1ABC", None, None), &pdb("1ABC", Some(65), None)),
        Some(Ordering::Less)
    );

    // Patent: seqid order, then equal if `CId_pat::Match`, else pointer-dependent (`None`).
    assert_eq!(
        compare_ordered(&patent(1, "US", "100"), &patent(2, "EP", "100")),
        Some(Ordering::Less)
    );
    assert_eq!(
        compare_ordered(&patent(1, "us", "100"), &patent(1, "US", "100")),
        Some(Ordering::Equal)
    );
    assert_eq!(
        compare_ordered(&patent(1, "US", "100"), &patent(1, "EP", "100")),
        None
    );
}

// No NCBI counterpart: `scope_keys`, `match_keys` and `id_scope`'s weak keys hash the upper-case
// bytes of an id from the stack (`upper_part`, `tag_part`; line DBID ord-hold D-13); the hashes
// stay those of the copies they replaced, for parts that fit and parts that do not.
#[test]
fn key_hashes_of_upper_case_parts_are_those_of_their_copies() {
    use crate::seqid::model::IdPat;
    use std::hash::{Hash, Hasher};
    let hash = |parts: &[&[u8]]| {
        let mut hasher = std::hash::DefaultHasher::new();
        parts.hash(&mut hasher);
        hasher.finish()
    };
    let tag = |tag: &ObjectId| match object_id_number(tag) {
        Some(number) => format!("n{number}").into_bytes(),
        None => match tag {
            ObjectId::Str(text) => [b"s".as_slice(), &text.to_ascii_uppercase()].concat(),
            ObjectId::Id(_) => unreachable!(),
        },
    };
    let up = |bytes: &[u8]| bytes.to_ascii_uppercase();
    let long = "aBc".repeat(60);
    let text = |acc: Option<&str>, version: Option<i32>, name: Option<&str>| TextseqId {
        name: name.map(|name| name.as_bytes().to_vec()),
        accession: acc.map(|acc| acc.as_bytes().to_vec()),
        release: None,
        version,
    };
    let str_tag = |s: &str| ObjectId::Str(s.as_bytes().to_vec());
    let ids = [
        ParsedSeqId::Local(str_tag("seq_1a")),
        ParsedSeqId::Local(str_tag(&long)),
        ParsedSeqId::Local(str_tag("-42")),
        ParsedSeqId::Local(ObjectId::Id(7)),
        ParsedSeqId::General(Dbtag {
            db: b"dbX".to_vec(),
            tag: str_tag("t9"),
        }),
        ParsedSeqId::General(Dbtag {
            db: long.as_bytes().to_vec(),
            tag: str_tag(&long),
        }),
        ParsedSeqId::General(Dbtag {
            db: b"db".to_vec(),
            tag: ObjectId::Id(12),
        }),
        ParsedSeqId::Patent(PatentSeqId {
            seqid: 3,
            cit: IdPat {
                country: b"us".to_vec(),
                id: PatentNumber::AppNumber(long.as_bytes().to_vec()),
                doc_type: None,
            },
        }),
        ParsedSeqId::Genbank(text(Some("ab000001"), Some(1), None)),
        ParsedSeqId::Genbank(text(Some("ab000001"), None, Some("locusA"))),
        ParsedSeqId::Embl(text(None, None, Some("nAmE"))),
        ParsedSeqId::Swissprot(TextseqId {
            release: Some(b"reviewed".to_vec()),
            ..text(None, None, Some(&long))
        }),
        ParsedSeqId::Other(text(Some(&long), Some(2), Some(&long))),
        ParsedSeqId::Pir(text(Some("pirA"), None, None)),
        ParsedSeqId::Pdb(PdbSeqId {
            mol: b"1abc".to_vec(),
            chain: None,
            rel: None,
            chain_id: Some(b"B".to_vec()),
        }),
    ];
    for id in &ids {
        let mut want_scope = Vec::new();
        let mut want_match = Vec::new();
        match id {
            ParsedSeqId::Local(t) => want_match.push(hash(&[b"local", &tag(t)])),
            ParsedSeqId::General(dbtag) => {
                want_match.push(hash(&[b"general", &up(&dbtag.db), &tag(&dbtag.tag)]));
            }
            ParsedSeqId::Patent(patent) => {
                let (PatentNumber::Number(number) | PatentNumber::AppNumber(number)) =
                    &patent.cit.id;
                want_match.push(hash(&[
                    b"patent",
                    &patent.seqid.to_le_bytes(),
                    &up(&patent.cit.country),
                    &up(number),
                ]));
            }
            ParsedSeqId::Pdb(pdb) => {
                let handle = crate::seqid::mask_handle::mask_handle_key(id)
                    .unwrap()
                    .unwrap();
                want_scope.push(hash(&[b"pdb", &handle]));
                want_match.push(hash(&[b"pdb", &pdb.mol]));
            }
            _ => {
                let t = id.textseq().unwrap();
                let version = t.version.map_or(Vec::new(), |v| v.to_le_bytes().to_vec());
                if let Some(accession) = &t.accession {
                    want_match.push(hash(&[b"accession", &up(accession)]));
                }
                if let Some(name) = &t.name {
                    want_match.push(hash(&[b"name", &up(name)]));
                }
                match (&t.accession, &t.name) {
                    (Some(accession), _) => {
                        want_scope.push(hash(&[b"accession", &up(accession), &version]));
                    }
                    // A name alone: its exact handle, as a PDB id's.
                    (None, Some(_)) => {
                        let handle = crate::seqid::mask_handle::mask_handle_key(id)
                            .unwrap()
                            .unwrap();
                        want_scope.push(hash(&[b"name", &handle]));
                    }
                    (None, None) => {}
                }
            }
        }
        if !matches!(id, ParsedSeqId::Pdb(_)) && id.textseq().is_none() {
            want_scope = want_match.clone();
        }
        let (mut scope, mut matched) = (Vec::new(), Vec::new());
        scope_keys(id, &mut scope);
        match_keys(id, &mut matched);
        assert_eq!(scope, want_scope, "scope_keys of {id:?}");
        assert_eq!(matched, want_match, "match_keys of {id:?}");
        // `id_scope`'s weak keys: the accession's and the name's kind keys.
        let kind = |label: &[u8], flag: bool, bytes: &[u8]| {
            let mut hasher = std::hash::DefaultHasher::new();
            (label, up(bytes).as_slice(), flag).hash(&mut hasher);
            hasher.finish()
        };
        let label = |l: &'static [u8]| l;
        let t = id.textseq();
        let want_version = t.and_then(|t| {
            let accession = t.accession.as_deref()?;
            let versioned = t.version.is_some();
            Some((
                kind(label(b"version kind"), versioned, accession),
                kind(label(b"version kind"), !versioned, accession),
            ))
        });
        assert_eq!(
            crate::seqid::id_scope::version_keys(id),
            want_version,
            "{id:?}"
        );
        // A name's keys: `name_held_keys` is non-empty iff `name` is set, and
        // `name_other_kind_keys` never intersects `name_held_keys` of the same id.
        let other_names = crate::seqid::id_scope::name_other_kind_keys(id);
        assert_eq!(
            other_names.is_some(),
            t.is_some_and(|t| t.name.is_some()),
            "{id:?}"
        );
        let mut held = Vec::new();
        crate::seqid::relation::name_held_keys(id, &mut held);
        if let Some(other) = other_names {
            assert!(!held.is_empty(), "{id:?}");
            assert!(other.iter().all(|k| !held.contains(k)), "{id:?}");
            // Standard FASTA ids (no release, "reviewed", "unreviewed", or SwissProt without
            // release) hold 1 name key (plus `OnlyName` only for a bare name with no accession,
            // version, or release).
            let t = t.unwrap();
            let bare_name = t.accession.is_none() && t.version.is_none() && t.release.is_none();
            let standard_release = matches!(
                t.release.as_deref(),
                None | Some(b"reviewed") | Some(b"unreviewed")
            );
            if standard_release {
                assert_eq!(held.len(), 1 + usize::from(bare_name), "{id:?}");
            }
        }
        let mut weak = Vec::new();
        crate::seqid::id_scope::weak_keys(id, &mut weak);
        if let ParsedSeqId::Pir(t) = id {
            // A `pir` accession alone finds that text, in any case, as the name of an id with
            // nothing else (`eOnlyName`), here in the `prf` tree (one of its weak keys per tree):
            // the `prf` tree's own key, the one key of that name alone that the GenBank tree's
            // does not hold.
            let name_alone_keys = |tree_id: fn(TextseqId) -> ParsedSeqId| {
                let mut keys = Vec::new();
                crate::seqid::relation::name_held_keys(
                    &tree_id(TextseqId {
                        name: t.accession.as_deref().map(<[u8]>::to_ascii_uppercase),
                        ..TextseqId::default()
                    }),
                    &mut keys,
                );
                keys
            };
            let genbank = name_alone_keys(ParsedSeqId::Genbank);
            let prf_own: Vec<u64> = name_alone_keys(ParsedSeqId::Prf)
                .into_iter()
                .filter(|key| !genbank.contains(key))
                .collect();
            assert_eq!(prf_own.len(), 1, "{id:?}");
            assert!(weak.contains(&prf_own[0]), "{id:?}");
        }
    }
}

/// Seq-ids of every alternative whose pairs `compare` finds the same, different or not
/// comparable, for the tests of what [`MatchIndex`] and [`BioseqLines`] find.
fn assorted_ids() -> Vec<ParsedSeqId> {
    use crate::seqid::model::{GiimportId, IdPat};
    let text = |accession: Option<&str>, name: Option<&str>, version: Option<i32>| TextseqId {
        name: name.map(|s| s.as_bytes().to_vec()),
        accession: accession.map(|s| s.as_bytes().to_vec()),
        release: None,
        version,
    };
    let local = |s: &str| ParsedSeqId::Local(ObjectId::Str(s.as_bytes().to_vec()));
    let general = |db: &str, tag: ObjectId| {
        ParsedSeqId::General(Dbtag {
            db: db.as_bytes().to_vec(),
            tag,
        })
    };
    let pdb = |mol: &str, chain: Option<i32>, chain_id: Option<&str>| {
        ParsedSeqId::Pdb(PdbSeqId {
            mol: mol.as_bytes().to_vec(),
            chain,
            rel: None,
            chain_id: chain_id.map(|id| id.as_bytes().to_vec()),
        })
    };
    let patent = |country: &str, number: &str, seqid: i32| {
        ParsedSeqId::Patent(PatentSeqId {
            seqid,
            cit: IdPat {
                country: country.as_bytes().to_vec(),
                id: PatentNumber::Number(number.as_bytes().to_vec()),
                doc_type: None,
            },
        })
    };
    vec![
        // Versions: `X.1` and `X.2` both match `X`, not each other.
        ParsedSeqId::Genbank(text(Some("AB000015"), None, Some(1))),
        ParsedSeqId::Genbank(text(Some("AB000015"), None, Some(2))),
        ParsedSeqId::Embl(text(Some("ab000015"), None, None)),
        ParsedSeqId::Tpg(text(Some("AB000015"), None, Some(2))),
        // A name alone matches a name of another comparable alternative, not an accession.
        ParsedSeqId::Ddbj(text(Some("AB000016"), Some("LOCUS1"), None)),
        ParsedSeqId::Tpe(text(None, Some("locus1"), Some(3))),
        ParsedSeqId::Tpd(text(None, Some("LOCUS1"), None)),
        ParsedSeqId::Gpipe(text(Some("LOCUS1"), None, None)),
        ParsedSeqId::NamedAnnotTrack(text(Some("ab000016"), None, None)),
        // RefSeq is compared with RefSeq alone (`Sic::Diff` across).
        ParsedSeqId::Other(text(Some("AB000015"), None, Some(1))),
        ParsedSeqId::Other(text(Some("ab000015"), None, None)),
        ParsedSeqId::Swissprot(text(Some("P12345"), Some("NAME_HUMAN"), Some(1))),
        ParsedSeqId::Pir(text(None, Some("name_human"), None)),
        // A text id without accession or name has no key and matches none.
        ParsedSeqId::Genbank(text(None, None, Some(1))),
        // Local ids: a number and its string, but not `05` or `+5`; letter case.
        local("Query_1"),
        local("query_1"),
        local("5"),
        ParsedSeqId::Local(ObjectId::Id(5)),
        local("05"),
        local("+5"),
        local("-5"),
        ParsedSeqId::Local(ObjectId::Id(-5)),
        general("db", ObjectId::Id(1)),
        general("DB", ObjectId::Str(b"1".to_vec())),
        general("Db", ObjectId::Str(b"tag".to_vec())),
        general("other", ObjectId::Id(1)),
        pdb("1ABC", None, None),
        pdb("1ABC", Some(65), Some("AA")),
        pdb("1ABC", Some(66), None),
        patent("us", "123a", 1),
        patent("US", "123A", 1),
        ParsedSeqId::Gi(7),
        ParsedSeqId::Gibbsq(7),
        ParsedSeqId::Giim(GiimportId {
            id: 7,
            db: None,
            release: None,
        }),
        // Chains of one PDB molecule: a chain-id alone, a chain alone, both.
        pdb("1ABC", None, Some("A")),
        pdb("1ABC", None, Some("B")),
        pdb("1ABC", Some(65), None),
        pdb("1ABC", Some(65), Some("B")),
        // Versions and names of one accession; a name with and without an accession.
        ParsedSeqId::Genbank(text(Some("AB000015"), Some("LOCUS1"), Some(3))),
        ParsedSeqId::Ddbj(text(None, Some("locus1"), Some(2))),
        ParsedSeqId::Embl(text(Some("AB000017"), Some("LOCUS1"), None)),
    ]
}

// No NCBI counterpart: `MatchIndex` gives the entry that a scan of the whole list in order gives
// (NCBI's scans of a scope's Bioseqs and of a report's queries with `CSeq_id::Match`), for ids that
// `compare` finds the same across alternatives, versions, letter case and a local id's string and
// number, while entries are added between lookups, with a test of its own beside `compare`
// (`blast_formatter::structured`'s counts), and for entries of several ids (a Bioseq's).
#[test]
fn match_index_finds_the_first_entry_that_a_scan_finds() {
    let ids = assorted_ids();
    let same = |a: &ParsedSeqId, b: &ParsedSeqId| compare(a, b) == Sic::Yes;
    // Entries of one id, added one by one; every id is looked up after each add, with the test
    // alone and with a condition of the caller's.
    let mut index = MatchIndex::default();
    for (added, id) in ids.iter().enumerate() {
        index.add(id, added);
        for probe in &ids {
            let scan = ids[..=added].iter().position(|each| same(each, probe));
            assert_eq!(
                index.first(probe, |at| same(&ids[at], probe)),
                scan,
                "{probe:?}"
            );
            let scan = (0..=added).find(|&at| at % 3 != 0 && same(&ids[at], probe));
            let found = index.first(probe, |at| at % 3 != 0 && same(&ids[at], probe));
            assert_eq!(found, scan, "{probe:?} (a condition)");
        }
    }
    // An entry that looks its own id up as it is added (`add_first`): a scan's answers.
    let mut index = MatchIndex::default();
    for (added, id) in ids.iter().enumerate() {
        let scan = ids[..=added].iter().position(|each| same(each, id));
        let found = index.add_first(id, added, |at| at == added || same(&ids[at], id));
        assert_eq!(found, scan, "{id:?} (add_first)");
        for probe in &ids {
            let scan = ids[..=added].iter().position(|each| same(each, probe));
            assert_eq!(
                index.first(probe, |at| same(&ids[at], probe)),
                scan,
                "{probe:?}"
            );
        }
    }
    // Entries of several ids (each the ids from its index on, up to three), as of a Bioseq.
    let entries: Vec<&[ParsedSeqId]> = (0..ids.len())
        .map(|at| &ids[at..(at + 3).min(ids.len())])
        .collect();
    let mut index = MatchIndex::default();
    for (at, entry) in entries.iter().enumerate() {
        for id in *entry {
            index.add(id, at);
        }
    }
    for probe in &ids {
        let holds = |at: usize| entries[at].iter().any(|each| same(each, probe));
        let scan = (0..entries.len()).find(|&at| holds(at));
        assert_eq!(
            index.first(probe, holds),
            scan,
            "{probe:?} (entries of several ids)"
        );
    }
    // Pairs that `compare` finds the same are among them (versions, alternatives, local strings).
    let pairs = |a: usize, b: usize| same(&ids[a], &ids[b]);
    assert!(pairs(0, 2) && pairs(1, 2) && !pairs(0, 1) && !pairs(0, 9));
    assert!(pairs(4, 5) && pairs(5, 6) && !pairs(4, 7) && pairs(4, 8));
    assert!(pairs(14, 15) && pairs(16, 17) && !pairs(17, 18) && !pairs(17, 19) && pairs(20, 21));
    assert!(ids
        .iter()
        .all(|id| !same(&ids[13], id) && !same(id, &ids[13])));
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1359
// The line of each id's Bioseq by the ids' keys is that of the scan of the lines, also where a
// line before the id's own holds it (a name alone, an accession without a version, the local form
// of its label) and where the first comparable id of its own line is another.
#[test]
fn bioseq_lines_give_the_line_of_a_scan() {
    let mut ids = assorted_ids();
    ids.push(ParsedSeqId::Local(ObjectId::Str(b"AB000015.2".to_vec())));
    ids.push(ParsedSeqId::Local(ObjectId::Id(7)));
    let reversed: Vec<ParsedSeqId> = ids.iter().rev().cloned().collect();
    let mut earlier = 0;
    for ids in [&ids, &reversed] {
        for width in 1..=3 {
            for from in 0..ids.len() {
                let deflines = ids[from..].chunks(width).map(|ids| BlastDefline {
                    ids: ids.to_vec(),
                    ..BlastDefline::default()
                });
                let set = DeflineSet {
                    deflines: deflines.collect(),
                    utf8: false,
                };
                let lines = BioseqLines::new(&set.deflines);
                for (at, id) in ids.iter().enumerate() {
                    let line = lines.of(id);
                    assert_eq!(line, set.bioseq_defline(id), "{id:?} of {set:?}");
                    earlier += usize::from(
                        at >= from && line.is_some_and(|line| line < (at - from) / width),
                    );
                }
            }
        }
    }
    assert!(earlier > 0);
}

// No NCBI counterpart: a `MatchIndex` lookup tests an entry after the first of a key exactly where
// `compare` finds the two Seq-ids the same (`Sic::Yes`), so entries that share a `match_keys` key
// without matching the id (chains of one PDB molecule, versions of one accession, a name of an id
// with an accession against an id with another accession, RefSeq against GenBank, a patent's
// number against its application number) are not walked beyond the key's first.
#[test]
fn match_index_tests_only_entries_that_match() {
    use crate::seqid::model::IdPat;
    let text = |accession: Option<&str>, name: Option<&str>, version: Option<i32>| TextseqId {
        name: name.map(|s| s.as_bytes().to_vec()),
        accession: accession.map(|s| s.as_bytes().to_vec()),
        release: None,
        version,
    };
    let pdb = |mol: &str, chain: Option<i32>, chain_id: Option<&str>| {
        ParsedSeqId::Pdb(PdbSeqId {
            mol: mol.as_bytes().to_vec(),
            chain,
            rel: None,
            chain_id: chain_id.map(|id| id.as_bytes().to_vec()),
        })
    };
    let patent = |number: PatentNumber| {
        ParsedSeqId::Patent(PatentSeqId {
            seqid: 1,
            cit: IdPat {
                country: b"US".to_vec(),
                id: number,
                doc_type: None,
            },
        })
    };
    let mut ids = Vec::new();
    for chain in [None, Some(65), Some(66)] {
        for chain_id in [None, Some("A"), Some("B")] {
            ids.push(pdb("1ABC", chain, chain_id));
        }
    }
    ids.push(pdb("1abc", Some(65), Some("A")));
    for accession in [None, Some("AB000015"), Some("ab000015"), Some("AB000016")] {
        for name in [None, Some("LOCUS1"), Some("locus2")] {
            for version in [None, Some(1), Some(2)] {
                let id = text(accession, name, version);
                ids.push(ParsedSeqId::Genbank(id.clone()));
                ids.push(ParsedSeqId::Tpe(id.clone()));
                ids.push(ParsedSeqId::Other(id.clone()));
                ids.push(ParsedSeqId::Swissprot(id));
            }
        }
    }
    ids.push(patent(PatentNumber::Number(b"123".to_vec())));
    ids.push(patent(PatentNumber::AppNumber(b"123".to_vec())));
    ids.push(patent(PatentNumber::Number(b"124".to_vec())));
    ids.push(ParsedSeqId::Local(ObjectId::Str(b"5".to_vec())));
    ids.push(ParsedSeqId::Local(ObjectId::Id(5)));
    ids.push(ParsedSeqId::Local(ObjectId::Str(b"05".to_vec())));
    ids.push(ParsedSeqId::General(Dbtag {
        db: b"db".to_vec(),
        tag: ObjectId::Str(b"Tag".to_vec()),
    }));
    ids.push(ParsedSeqId::General(Dbtag {
        db: b"DB".to_vec(),
        tag: ObjectId::Str(b"TAG".to_vec()),
    }));
    let mut tested = 0;
    for entry in &ids {
        // The entry under test comes after the first of each of its keys (an entry of the same
        // id), which a lookup of the key tests.
        let mut index = MatchIndex::default();
        index.add(entry, 0);
        index.add(entry, 1);
        for probe in &ids {
            let mut walked = false;
            index.first(probe, |at| {
                walked |= at == 1;
                false
            });
            let same = compare(entry, probe) == Sic::Yes;
            assert_eq!(walked, same, "entry {entry:?}, lookup {probe:?}");
            tested += usize::from(same);
        }
    }
    // Every pair of the same id and more: the lists hold matches of each kind.
    assert!(tested > ids.len());
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:212-243
// `GetSeqIdList` replaces each `general` id whose FASTA form holds `gnl|BL_ORD_ID` and each id
// whose FASTA form holds `lcl|Subject_` (anywhere in it) with the title's first word, and keeps
// the ids where the word is empty; `replaces_an_id` answers whether a word replaces one.
#[test]
fn seq_id_list_replaces_each_ordinal_or_subject_id_and_replaces_an_id_agrees() {
    let parsed = |text: &str| -> Vec<ParsedSeqId> {
        crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
            .unwrap()
            .into_iter()
            .flatten()
            .collect()
    };
    let general = |db: &str, tag: ObjectId| {
        ParsedSeqId::General(Dbtag {
            db: db.as_bytes().to_vec(),
            tag,
        })
    };
    let word = |text: &str| ParsedSeqId::Local(ObjectId::Str(text.as_bytes().to_vec()));
    let cases: Vec<(Vec<ParsedSeqId>, Vec<bool>)> = vec![
        (Vec::new(), Vec::new()),
        (parsed("gi|5"), vec![false]),
        (parsed("lcl|Subject_1"), vec![true]),
        (parsed("lcl|Subject_1|gi|5"), vec![true, false]),
        (parsed("gi|5|lcl|Subject_1"), vec![false, true]),
        (parsed("gnl|BL_ORD_ID|7"), vec![true]),
        (parsed("lcl|Subject_1|gnl|BL_ORD_ID|7"), vec![true, true]),
        (parsed("lcl|BL_ORD_ID"), vec![false]),
        (parsed("lcl|s1|gnl|TESTDB|x1"), vec![false, false]),
        (
            vec![
                ParsedSeqId::Gi(5),
                general("TESTDB", ObjectId::Str(b"lcl|Subject_x".to_vec())),
                general("TESTDB", ObjectId::Str(b"gnl|BL_ORD_ID".to_vec())),
                ParsedSeqId::Local(ObjectId::Str(b"xlcl|Subject_".to_vec())),
                ParsedSeqId::Local(ObjectId::Id(5)),
            ],
            vec![false, true, true, true, false],
        ),
    ];
    for (ids, flags) in &cases {
        assert_eq!(ids.len(), flags.len(), "{ids:?}");
        let replaced = flags.iter().any(|&flag| flag);
        assert_eq!(replaces_an_id(ids), replaced, "{ids:?}");
        assert!(matches!(seq_id_list(ids, b""), Cow::Borrowed(_)), "{ids:?}");
        let listed = seq_id_list(ids, b"w");
        assert_eq!(matches!(listed, Cow::Owned(_)), replaced, "{ids:?}");
        let expected: Vec<_> = ids
            .iter()
            .zip(flags)
            .map(|(id, &flag)| if flag { word("w") } else { id.clone() })
            .collect();
        assert_eq!(listed.as_ref(), expected.as_slice(), "{ids:?}");
    }
}

// The key writer of `handle_superset_key` before it wrote each part straight into `out` (each
// upper-cased or formatted part was a heap value of its own): kept here alone, to show that the
// key bytes are the same.
fn old_handle_superset_key(id: &ParsedSeqId, out: &mut Vec<u8>) {
    let mut part = |bytes: &[u8]| {
        out.extend_from_slice(&(bytes.len() as u32).to_le_bytes());
        out.extend_from_slice(bytes);
    };
    let tag_key = |tag: &ObjectId| -> Vec<u8> {
        match object_id_number(tag) {
            Some(number) => format!("n{number}").into_bytes(),
            None => match tag {
                ObjectId::Str(text) => [b"s".as_slice(), &text.to_ascii_uppercase()].concat(),
                ObjectId::Id(_) => unreachable!("an integer tag is a number"),
            },
        }
    };
    let option = |value: Option<&[u8]>| -> Vec<u8> {
        value.map_or(b"-".to_vec(), |value| [b"+".as_slice(), value].concat())
    };
    match id {
        ParsedSeqId::Local(tag) => {
            part(b"local");
            part(&tag_key(tag));
        }
        ParsedSeqId::Gibbsq(number) => {
            part(b"gibbsq");
            part(&number.to_le_bytes());
        }
        ParsedSeqId::Gibbmt(number) => {
            part(b"gibbmt");
            part(&number.to_le_bytes());
        }
        ParsedSeqId::Giim(giim) => {
            part(b"giim");
            part(&giim.id.to_le_bytes());
        }
        ParsedSeqId::Patent(patent) => {
            let number = match &patent.cit.id {
                PatentNumber::Number(number) | PatentNumber::AppNumber(number) => number,
            };
            part(b"patent");
            part(&patent.cit.country.to_ascii_uppercase());
            part(&number.to_ascii_uppercase());
            part(&patent.seqid.to_le_bytes());
        }
        ParsedSeqId::General(dbtag) => {
            part(b"general");
            part(&dbtag.db.to_ascii_uppercase());
            part(&tag_key(&dbtag.tag));
        }
        ParsedSeqId::Gi(gi) => {
            part(b"gi");
            part(&gi.to_le_bytes());
        }
        ParsedSeqId::Pdb(pdb) => {
            let chain = match &pdb.chain_id {
                Some(chain_id) => chain_id.clone(),
                None => vec![pdb.chain_or_default() as u8],
            };
            part(b"pdb");
            part(&pdb.mol.to_ascii_uppercase());
            part(&chain);
        }
        _ => {
            let text = id
                .textseq()
                .expect("the other alternatives are text Seq-ids");
            let alternative = match id {
                ParsedSeqId::Genbank(_) | ParsedSeqId::Embl(_) | ParsedSeqId::Ddbj(_) => "gb",
                _ => id.alternative_name(),
            };
            part(alternative.as_bytes());
            part(&option(
                text.accession
                    .as_ref()
                    .map(|accession| accession.to_ascii_uppercase())
                    .as_deref(),
            ));
            part(&option(
                text.name
                    .as_ref()
                    .map(|name| name.to_ascii_uppercase())
                    .as_deref(),
            ));
            part(&option(
                text.version
                    .map(|version| version.to_le_bytes())
                    .as_ref()
                    .map(|bytes| bytes.as_slice()),
            ));
            part(&option(text.release.as_deref()));
        }
    }
}

/// `handle_superset_key` writes the bytes of the writer it replaced, after what `out` held, for
/// every Seq-id kind that the parser makes, and for the forms built by hand that it does not (a
/// giim id, PDB chains, the extreme integer tags, a tag and an accession past a stack key part).
#[test]
fn handle_superset_key_writes_the_bytes_of_the_old_writer() {
    let texts = [
        "lcl|abc",
        "lcl|ABC",
        "lcl|123",
        "lcl|007",
        "lcl|-5",
        "lcl|+5",
        "lcl|0",
        "lcl|99999999999999999999",
        "lcl|-9223372036854775808",
        "lcl|9223372036854775807",
        "gi|123",
        "gi|0",
        "gb|AB000011.1|NAME",
        "gb|ab000011|",
        "gb||NAMEA",
        "emb|X1.2|",
        "dbj|AB1|",
        "pir||PIRNAME",
        "prf||prfname",
        "sp|P12345.2|NAME_HUMAN",
        "tr|Q1|N",
        "ref|NM_000001.3|",
        "tpg|BK000001.1|",
        "tpe|BN000001|",
        "tpd|FAA00001.1|",
        "gpp|GPC_000001.1|",
        "nat|NAT_1.1|",
        "gnl|DB|tag",
        "gnl|db|123",
        "gnl|Db|-7",
        "pat|US|123|5",
        "pgp|EP|AB12|3",
        "pdb|1ABC|A",
        "pdb|1abc|AA",
        "pdb|1ABC|",
        "bbs|123",
        "bbm|456",
        "AB000011.1",
        "NP_000001",
        "P12345",
    ];
    let mut ids: Vec<ParsedSeqId> = Vec::new();
    for text in texts {
        let raw = crate::seqid::accguide::parse_flags::RAW_TEXT;
        let parsed = crate::seqid::parse::parse_ids(text.as_bytes(), raw, &mut |_| {})
            .unwrap_or_else(|_| panic!("{text} parses"));
        ids.extend(parsed.into_iter().flatten());
    }
    let textseq =
        |accession: Option<&str>, name: Option<&str>, version, release: Option<&str>| TextseqId {
            accession: accession.map(|a| a.as_bytes().to_vec()),
            name: name.map(|n| n.as_bytes().to_vec()),
            version,
            release: release.map(|r| r.as_bytes().to_vec()),
        };
    ids.extend([
        ParsedSeqId::Local(ObjectId::Id(i32::MIN)),
        ParsedSeqId::Local(ObjectId::Id(i32::MAX)),
        ParsedSeqId::Local(ObjectId::Id(-3)),
        ParsedSeqId::Local(ObjectId::Str(vec![b'q'; 200])),
        ParsedSeqId::Local(ObjectId::Str(Vec::new())),
        ParsedSeqId::General(Dbtag {
            db: b"Trace".to_vec(),
            tag: ObjectId::Id(i32::MIN),
        }),
        ParsedSeqId::Patent(PatentSeqId {
            seqid: 9,
            cit: crate::seqid::model::IdPat {
                country: b"jp".to_vec(),
                id: PatentNumber::AppNumber(b"h10-abc".to_vec()),
                doc_type: Some(b"x".to_vec()),
            },
        }),
        ParsedSeqId::Giim(crate::seqid::model::GiimportId {
            id: 77,
            db: Some(b"d".to_vec()),
            release: None,
        }),
        ParsedSeqId::Gibbsq(-1),
        ParsedSeqId::Gibbmt(i32::MAX),
        ParsedSeqId::Gi(i64::MIN),
        ParsedSeqId::Pdb(PdbSeqId {
            mol: b"1abc".to_vec(),
            chain: Some(321),
            rel: None,
            chain_id: None,
        }),
        ParsedSeqId::Pdb(PdbSeqId {
            mol: b"2XYZ".to_vec(),
            chain: None,
            rel: None,
            chain_id: None,
        }),
        ParsedSeqId::Swissprot(textseq(Some("p1"), Some("n"), Some(-2), Some("reviewed"))),
        ParsedSeqId::Other(textseq(None, None, None, None)),
        ParsedSeqId::Embl(textseq(None, Some("only"), Some(7), Some("r"))),
        ParsedSeqId::NamedAnnotTrack(textseq(Some(&"A".repeat(150)), None, None, None)),
    ]);
    let alternatives: BTreeSet<&str> = ids.iter().map(|id| id.alternative_name()).collect();
    assert_eq!(
        alternatives.len(),
        20,
        "every Seq-id kind: {alternatives:?}"
    );
    for id in &ids {
        let mut old = Vec::new();
        old_handle_superset_key(id, &mut old);
        let mut new = b"prefix".to_vec();
        handle_superset_key(id, &mut new);
        assert_eq!(&new[..6], b"prefix", "{id:?}");
        assert_eq!(&new[6..], old.as_slice(), "{id:?}");
    }
}
