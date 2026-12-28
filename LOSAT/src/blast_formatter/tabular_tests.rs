//! blast_formatter's tabular driver: the formatter's matrix, the options' matrix name, the
//! ids that the rows show for a local id, the GenBank/EMBL/DDBJ families whose ids it refuses and
//! the handles by which a row's query id finds its sequence.

use super::*;

#[test]
fn the_formatter_matrix_is_ncbis_standard_matrix_of_the_name() {
    assert_eq!(formatter_matrix(None), None);
    assert_eq!(formatter_matrix(Some(b"")), None);
    assert_eq!(
        formatter_matrix(Some(b"BLOSUM62")),
        Some(ScoringMatrix::Blosum62)
    );
    assert_eq!(
        formatter_matrix(Some(b"blosum45")),
        Some(ScoringMatrix::Blosum45)
    );
    assert_eq!(formatter_matrix(Some(b"PAM30")), Some(ScoringMatrix::Pam30));
    assert_eq!(
        formatter_matrix(Some(b"pam250")),
        Some(ScoringMatrix::Pam250)
    );
    assert_eq!(formatter_matrix(Some(b"BLOSUM62x")), None);
    assert_eq!(formatter_matrix(Some(b"PAM40")), None);
    assert_eq!(
        formatter_matrix(Some(b"IDENTITYxyz")),
        Some(ScoringMatrix::Identity)
    );
    assert_eq!(formatter_matrix(Some(b"other")), None);
}

#[test]
fn a_local_id_shows_the_first_word_of_the_title() {
    let local = ParsedSeqId::Local(ObjectId::Str(b"Query_1".to_vec()));
    let word = |ids: Vec<ParsedSeqId>| match &ids[0] {
        ParsedSeqId::Local(ObjectId::Str(text)) => String::from_utf8(text.clone()).unwrap(),
        other => panic!("{other:?}"),
    };
    assert_eq!(word(replaced_ids([&local], b"mq1 a query", false)), "mq1");
    assert_eq!(
        word(replaced_ids([&local], b"mq1 a query", true)),
        "Query_1"
    );
    assert_eq!(word(replaced_ids([&local], b"", false)), "Query_1");
    assert_eq!(word(replaced_ids([&local], b" leading", false)), "Query_1");
    let numbered = ParsedSeqId::Local(ObjectId::Id(7));
    assert_eq!(word(replaced_ids([&numbered], b"", false)), "7");
}

#[test]
fn only_the_covered_programs_are_written() {
    for program in [
        EProgram::Blastn,
        EProgram::Megablast,
        EProgram::Blastp,
        EProgram::PsiBlast,
        EProgram::DeltaBlast,
        EProgram::PhiBlastp,
        EProgram::RpsBlast,
        EProgram::Blastx,
        EProgram::Tblastn,
        EProgram::Tblastx,
        EProgram::RpsTblastn,
        EProgram::PsiTblastn,
    ] {
        assert!(covered(program), "{program:?}");
    }
    assert!(!covered(EProgram::PhiBlastn));
}

// A Seq-align of the prefetch (`PrefetchEntry`) keeps dev's 40 bytes with its 64-bit range: the
// subject's index is held one up, so that `Option` takes no tag of its own.
#[test]
fn a_prefetch_entry_keeps_forty_bytes() {
    use std::num::NonZeroUsize;
    assert_eq!(
        std::mem::size_of::<Option<NonZeroUsize>>(),
        std::mem::size_of::<usize>()
    );
    if cfg!(target_pointer_width = "64") {
        assert_eq!(std::mem::size_of::<PrefetchEntry<'static>>(), 40);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1110-1153
// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:986-1117
/// The prefetch's `CanResolveRange` makes the map of each subject it reaches and stops at the
/// first throw; `GetBioseqLength` then reads a made map (probes of agent E3, 2026-11-27: t_huge1,
/// t_huge12, t_stop1, t_far1, t_dlen; probe L1 of agent E3L: t_dlen2).
#[test]
fn the_prefetch_makes_the_maps_up_to_the_first_throw() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    // 0: raw, 4294967295 declared; 1: raw of 8; 2: a delta declaring 4294967295 whose literals
    // hold 8; 3: a delta of 12 whose second literal declares 4294967295.
    let insts = [
        "repr raw, mol na, length 4294967295, seq-data iupacna \"ACGTACGT\"",
        "repr raw, mol na, length 8, seq-data iupacna \"ACGTACGT\"",
        "repr delta, mol na, length 4294967295, ext delta { literal { length 4, seq-data \
         iupacna \"ACGT\" }, literal { length 4, seq-data iupacna \"ACGT\" } }",
        "repr delta, mol na, length 12, ext delta { literal { length 8, seq-data iupacna \
         \"ACGTACGT\" }, literal { length 4294967295, seq-data iupacna \"ACGT\" } }",
    ];
    let seqs: Vec<String> = insts
        .iter()
        .enumerate()
        .map(|(n, inst)| format!("seq {{ id {{ local str \"s{n}\" }}, inst {{ {inst} }} }}"))
        .collect();
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let bioseqs: Vec<Bioseq<'_>> = (0..4)
        .map(|n| {
            Bioseq::of(
                set.field(member::bioseq_set::SEQ_SET)
                    .item(n)
                    .unwrap()
                    .choice()
                    .1,
            )
        })
        .collect();
    let bioseq_of = |key: BioseqKey| match key {
        BioseqKey::Subject(at) => bioseqs[at],
        BioseqKey::Query(_) => unreachable!("subjects only"),
    };
    let made_by = |order: &[usize]| {
        let intervals: Vec<_> = order
            .iter()
            .map(|&at| (Some(BioseqKey::Subject(at)), 0, 3))
            .collect();
        let mut made = MadeMaps::new(0, 4);
        resolve_maps(
            &intervals,
            &bioseq_of,
            &mut made,
            super::super::refusals::TABULAR_FORMATS,
        )
        .unwrap();
        made
    };
    let length = |made: &MadeMaps, at: usize| {
        made.map_length(BioseqKey::Subject(at), bioseqs[at])
            .map(|length| length.map_err(|_| ()))
    };
    // t_huge1: the first subject throws (made), the second is not reached.
    let made = made_by(&[0, 1]);
    assert_eq!(made.subjects, [true, false, false, false]);
    assert_eq!(length(&made, 0), Some(Err(())));
    // t_huge12: the second subject of 4294967295 keeps its declared length.
    let made = made_by(&[0, 0, 2]);
    assert_eq!(made.subjects, [true, false, false, false]);
    assert_eq!(length(&made, 2), None);
    // t_dlen: a delta that resolves gives the length of its literals; the rows after go on.
    let made = made_by(&[2, 1, 0]);
    assert_eq!(made.subjects, [true, true, true, false]);
    assert_eq!(length(&made, 2), Some(Ok(8)));
    assert_eq!(
        length(&made, 1),
        None,
        "a declared length other than 4294967295"
    );
    // t_stop1, t_far1: the move past the range's last segment resolves the next one, of
    // 4294967295 letters, whatever the range: the prefetch stops there.
    let made = made_by(&[3, 0]);
    assert_eq!(made.subjects, [false, false, false, true]);
    assert_eq!(length(&made, 3), None, "12 declared");
    // A row's read makes the map of its Bioseq: a later row reads the map's length.
    let mut made = MadeMaps::new(0, 4);
    assert_eq!(length(&made, 2), None);
    made.make(BioseqKey::Subject(2));
    assert_eq!(length(&made, 2), Some(Ok(8)));
}

#[test]
fn a_shown_id_whose_family_the_run_meets_under_two_types_is_refused() {
    let text = |accession: &[u8], version| crate::seqid::model::TextseqId {
        accession: Some(accession.to_vec()),
        version: Some(version),
        ..Default::default()
    };
    let gb = ParsedSeqId::Genbank(text(b"AB000011", 1));
    let emb = ParsedSeqId::Embl(text(b"AB000011", 1));
    let ddbj = ParsedSeqId::Ddbj(text(b"AB000011", 1));
    // Another accession of the family: the same prefix, number of digits and version.
    let emb_14 = ParsedSeqId::Embl(text(b"AB000014", 1));
    let gb_2 = ParsedSeqId::Genbank(text(b"AB000011", 2));
    let gi = ParsedSeqId::Gi(5);
    assert!(one_handle(&gb, &emb) && one_handle(&emb, &ddbj));
    assert!(!one_handle(&gb, &gb_2) && !one_handle(&emb, &emb_14));
    let refuse =
        |met: &[&ParsedSeqId], order: &[(bool, Vec<&ParsedSeqId>)], shown: &[&ParsedSeqId]| {
            let mut shown_families = rustc_hash::FxHashMap::default();
            for id in shown {
                if let Some(family) = packed_genbank_family(id) {
                    record_family_alternative(&mut shown_families, family, id.alternative());
                }
            }
            let mut met_families = rustc_hash::FxHashMap::default();
            for id in met {
                if let Some(family) = packed_genbank_family(id) {
                    if shown_families.contains_key(&family) {
                        record_family_alternative(&mut met_families, family, id.alternative());
                    }
                }
            }
            decide_mixed_alternatives(&shown_families, &met_families, order).is_err()
        };
    // One alternative of each family: nothing is refused.
    assert!(!refuse(&[&gb, &gb_2, &gi], &[], &[&gb, &gb_2]));
    // Two alternatives and no known first handle.
    assert!(refuse(&[&gb, &emb], &[], &[&gb]));
    assert!(refuse(&[&ddbj, &emb], &[], &[&emb]));
    assert!(refuse(&[&gb, &emb_14], &[], &[&emb_14]));
    // Another version is another family; a shown id outside the family.
    assert!(!refuse(&[&gb_2, &emb], &[], &[&emb, &gb_2]));
    assert!(!refuse(&[&gb, &emb, &gb_2], &[], &[&gi, &gb_2]));
    // The first group that holds the family decides where its ids have one alternative.
    let gb_first = [(true, vec![&gi]), (true, vec![&gb]), (true, vec![&emb])];
    assert!(!refuse(&[&gb, &emb], &gb_first, &[&gb]));
    assert!(refuse(&[&gb, &emb], &gb_first, &[&emb_14]));
    assert!(refuse(&[&gb, &emb], &gb_first, &[&gb, &emb]));
    assert!(refuse(&[&gb, &emb], &[(true, vec![&gb, &emb])], &[&gb]));
    assert!(refuse(
        &[&gb, &emb],
        &[(false, vec![&gb]), (true, vec![&gb])],
        &[&gb]
    ));
}

#[test]
fn a_later_lookup_of_a_registered_id_gives_the_oid_of_the_load_while_the_map_holds_it() {
    // NCBI's `x_GetOid` reads the loader's map (1000 handles, written by every load) before the
    // database's lookup, so the OID of the latest load is the answer, also where the lookup says
    // another one or none, until the map may have dropped the handle.
    let format = super::super::refusals::TABULAR_FORMATS;
    let gi = |n: i64| ParsedSeqId::Gi(n);
    let database: LoaderDatabase = (b"db".to_vec(), false);
    let run = LoaderRun::default();
    let (one, two) = (gi(900011), gi(900012));
    run.note_load_in(&database, 4, [&one]);
    // This object's load is not an earlier one yet: the scope finds the sequences that it holds
    // before the loader is asked, so the lookup decides.
    assert_eq!(
        run.resolve_in(&database, &one, Some(0), format).ok(),
        Some(None)
    );
    run.next_object();
    // The load's OID, where the lookup says another, none, or the same; no load: the lookup.
    for found in [Some(0), None, Some(4)] {
        assert_eq!(
            run.resolve_in(&database, &one, found, format).ok(),
            Some(Some(4))
        );
    }
    assert_eq!(
        run.resolve_in(&database, &two, Some(2), format).ok(),
        Some(None)
    );
    // Another database's loader has its own map.
    let other: LoaderDatabase = (b"db".to_vec(), true);
    assert_eq!(
        run.resolve_in(&other, &one, Some(0), format).ok(),
        Some(None)
    );
    // Two loads of one object: the later one's OID.
    run.note_load_in(&database, 5, [&two]);
    run.note_load_in(&database, 6, [&two]);
    run.next_object();
    assert_eq!(
        run.resolve_in(&database, &two, Some(5), format).ok(),
        Some(Some(6))
    );
    // A later object's load replaces an earlier one's.
    run.note_load_in(&database, 7, [&two]);
    run.next_object();
    assert_eq!(
        run.resolve_in(&database, &two, Some(5), format).ok(),
        Some(Some(7))
    );
    // 1000 handles may have dropped one: the load's OID is kept only where the lookup agrees.
    // (each of another sequence: the scope loads one sequence once, `loaded_oids`)
    for n in 0..MAP_HANDLES as i64 {
        run.note_load_in(&database, 100 + n as u32, [&gi(1_000_000 + n)]);
    }
    run.next_object();
    assert_eq!(
        run.resolve_in(&database, &two, Some(7), format).ok(),
        Some(Some(7))
    );
    assert!(run.resolve_in(&database, &two, Some(5), format).is_err());
    assert!(run.resolve_in(&database, &two, None, format).is_err());
    // An id that no load registered is the lookup's, however many handles the map has held.
    assert_eq!(
        run.resolve_in(&database, &gi(5), Some(3), format).ok(),
        Some(None)
    );
}

#[test]
fn a_row_query_id_finds_what_the_scope_found_for_its_handle() {
    let text = |accession: &[u8], version| crate::seqid::model::TextseqId {
        accession: Some(accession.to_vec()),
        version: Some(version),
        ..Default::default()
    };
    let gb = ScopeHandle::of(&ParsedSeqId::Genbank(text(b"AB000011", 1)));
    // One handle without case, and one for GenBank, EMBL and DDBJ where the accession packs.
    assert!(gb.is_some());
    assert!(gb == ScopeHandle::of(&ParsedSeqId::Genbank(text(b"ab000011", 1))));
    assert!(gb == ScopeHandle::of(&ParsedSeqId::Embl(text(b"AB000011", 1))));
    assert!(gb != ScopeHandle::of(&ParsedSeqId::Genbank(text(b"AB000011", 2))));
    assert!(gb != ScopeHandle::of(&ParsedSeqId::Embl(text(b"AB000014", 1))));
    // No record: a Textseq-id with neither accession nor name gets a new handle on every call.
    let nameless = ParsedSeqId::Genbank(crate::seqid::model::TextseqId::default());
    assert!(ScopeHandle::of(&nameless).is_none());
    // A local tag's number and its string are two handles; a string's case is not told. The key of
    // an id that no place holds takes the two forms for one.
    let number = ParsedSeqId::Local(ObjectId::Id(5));
    let string = |text: &[u8]| ParsedSeqId::Local(ObjectId::Str(text.to_vec()));
    assert!(ScopeHandle::of(&number) != ScopeHandle::of(&string(b"5")));
    assert!(ScopeHandle::of(&string(b"Q5")) == ScopeHandle::of(&string(b"q5")));
    assert!(UnresolvedKey::of(&number).is_some());
    assert!(UnresolvedKey::of(&number) == UnresolvedKey::of(&string(b"5")));
    assert!(UnresolvedKey::of(&nameless).is_none());
}

/// Review round 9 M-5 of line RG-F3 item WKF-L3 (cell `c10`): what the scope found for a row's
/// query id is kept by the id's handle, so of the query Bioseqs `lcl|5` and `lcl|"5"` the rows of
/// each id find its own, whichever a row asked before; and a database loader's map keeps the OID
/// of a load for the handles that it registered alone.
#[test]
fn a_local_number_and_its_string_are_two_handles_of_the_memos() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let seq = |id: &str| {
        format!(
            "seq {{ id {{ local {id} }}, inst {{ repr raw, mol aa, length 3, \
             seq-data ncbieaa \"MKV\" }} }}"
        )
    };
    let text = format!(
        "Bioseq-set ::= {{ seq-set {{ {}, {} }} }}",
        seq("id 5"),
        seq("str \"5\"")
    );
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let queries = [0, 1].map(|at| {
        let bioseq = set
            .field(member::bioseq_set::SEQ_SET)
            .item(at)
            .unwrap()
            .choice()
            .1;
        QueryEntry::new(Bioseq::of(bioseq), true)
    });
    let taxdb = TaxdbRun::default();
    let loaders = LoaderRun::default();
    let format = super::super::refusals::TABULAR_FORMATS;
    let inputs = ScopeInputs {
        database: None,
        taxdb: &taxdb,
        loaders: &loaders,
        believe: true,
        format,
    };
    let number = ParsedSeqId::Local(ObjectId::Id(5));
    let string = ParsedSeqId::Local(ObjectId::Str(b"5".to_vec()));
    let scope = ScopeBioseqs::new(&queries, &[], &loaders, false);
    for (rows, found) in [
        ([&number, &string, &number], [0, 1, 0]),
        ([&string, &number, &string], [1, 0, 1]),
    ] {
        let mut lookups = QueryLookups::new();
        let mut subjects = Subjects::default();
        assert_eq!(
            rows.map(|id| {
                scope
                    .row_query(id, None, &mut lookups, &inputs, &mut subjects)
                    .unwrap()
            }),
            found
        );
    }

    let database: LoaderDatabase = (b"db".to_vec(), false);
    loaders.note_load_in(&database, 4, [&string]);
    loaders.next_object();
    assert_eq!(
        loaders.resolve_in(&database, &string, Some(3), format).ok(),
        Some(Some(4))
    );
    assert_eq!(
        loaders.resolve_in(&database, &number, Some(3), format).ok(),
        Some(None)
    );
}

/// Cells `k_48_min` and `class_k48_a` of review round 10 of line RG-F3 item WKF-L3 (NCBI BLAST+
/// 2.17.0 rc 0, stderr empty, each twice): a row's query id that no query Bioseq holds finds the
/// `-subject` Bioseq that holds it, one row's query for each, whose rows read that Bioseq, and one
/// that nothing holds is refused.
#[test]
fn a_rows_query_id_finds_a_subject_bioseq_after_the_queries() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let seqs = ["q", "s", "t"].map(|id| {
        format!(
            "seq {{ id {{ local str \"{id}\" }}, inst {{ repr raw, mol aa, length 3, \
             seq-data ncbieaa \"MKV\" }} }}"
        )
    });
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let [query, subjects @ ..] = [0, 1, 2].map(|at| {
        let entry = set.field(member::bioseq_set::SEQ_SET).item(at).unwrap();
        Bioseq::of(entry.choice().1)
    });
    let queries = [QueryEntry::new(query, true)];
    let taxdb = TaxdbRun::default();
    let loaders = LoaderRun::default();
    let inputs = ScopeInputs {
        database: None,
        taxdb: &taxdb,
        loaders: &loaders,
        believe: true,
        format: super::super::refusals::TABULAR_FORMATS,
    };
    let scope = ScopeBioseqs::new(&queries, &subjects, &loaders, false);
    let mut lookups = QueryLookups::new();
    let mut found = |id: &str| {
        let id = ParsedSeqId::Local(ObjectId::Str(id.as_bytes().to_vec()));
        scope.row_query(&id, None, &mut lookups, &inputs, &mut Subjects::default())
    };
    let rows = ["t", "q", "s", "t"].map(|id| found(id).unwrap());
    let refusal = found("u").unwrap_err().to_string();
    assert_eq!(rows, [1, 0, 2, 1]);
    assert!(
        refusal.contains("a query id that names none of the request's queries"),
        "unexpected error: {refusal}"
    );
    for (row, subject) in [(1, subjects[1]), (2, subjects[0])] {
        let bioseq = lookups.entry(&queries, row).bioseq().unwrap();
        assert_eq!(bioseq.place(), subject.place());
    }
    // The Bioseqs that the rows read are the scope's: none is a query past its queries.
    let mut made = MadeMaps::new(queries.len(), subjects.len());
    let keys = [
        BioseqKey::Query(0),
        BioseqKey::Subject(1),
        BioseqKey::Subject(0),
    ];
    for (row, key) in keys.into_iter().enumerate() {
        let entry = lookups.entry(&queries, row);
        let row_key = row_keys((row, entry), &SubjectSource::Bioseq(0))[0].unwrap();
        assert_eq!(row_key, key);
        made.make(row_key);
        assert_eq!(
            row_key.bioseq(&scope).place(),
            entry.bioseq().unwrap().place()
        );
    }
}

#[test]
fn resolve_database_oid_refuses_lookup_errors_without_an_earlier_load() {
    let format = super::super::refusals::TABULAR_FORMATS;
    let none = || None;
    assert_eq!(
        resolve_database_oid::<()>(Some(4), Ok(Some(0)), none, format).unwrap(),
        LoaderOid::Found(4, true)
    );
    assert_eq!(
        resolve_database_oid::<()>(Some(4), Ok(None), none, format).unwrap(),
        LoaderOid::Found(4, true)
    );
    assert_eq!(
        resolve_database_oid(Some(4), Err(()), none, format).unwrap(),
        LoaderOid::Found(4, true)
    );
    assert_eq!(
        resolve_database_oid::<()>(None, Ok(Some(2)), none, format).unwrap(),
        LoaderOid::Found(2, false)
    );
    assert_eq!(
        resolve_database_oid::<()>(None, Ok(None), none, format).unwrap(),
        LoaderOid::NotFound
    );
    let err = resolve_database_oid(None, Err(()), none, format).unwrap_err();
    assert!(
        err.to_string().contains(LOOKUP_THROWS),
        "unexpected error: {err}"
    );
    // A lookup that throws on the id itself gives its exception (line DBID pig-bf-throws).
    let exception = crate::ncbi_exception::NcbiException::new(
        crate::ncbi_exception::ThrowSite::generated("CInvalidChoiceSelection::eFail"),
        "CObject_id::GetId(): Invalid choice selection: NCBI-General::Object-id.str",
    );
    assert_eq!(
        resolve_database_oid(None, Err(()), || Some(exception.clone()), format).unwrap(),
        LoaderOid::Throws(Box::new(exception.clone()))
    );
    let err = LoaderOid::Throws(Box::new(exception))
        .taken(format)
        .unwrap_err();
    assert!(err.to_string().contains(LOOKUP_THROWS), "{err}");
}

#[test]
fn an_id_that_nothing_holds_has_the_databases_residue_type_else_is_not_nucleotide() {
    use crate::seqdb::{SearchPath, SeqDb, SeqType};
    use std::path::Path;

    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let search = SearchPath::new(&root, None, None);
    let open = |rel: &str, seqtype| {
        let name = root.join(rel).to_str().unwrap().as_bytes().to_vec();
        SeqDb::open_in(&name, seqtype, &search).unwrap()
    };
    let protein = open("blast_formatter/in/db/bpgb", SeqType::Protein);
    let nucleotide = open("blast_formatter/in/db/6h_n", SeqType::Nucleotide);
    assert!(!unheld_id_nucleotide(None));
    assert!(!unheld_id_nucleotide(Some(&protein)));
    assert!(unheld_id_nucleotide(Some(&nucleotide)));
    // A query location that nothing holds takes the same rule.
    let local = ParsedSeqId::Local(ObjectId::Str(b"q9".to_vec()));
    for (database, expected) in [
        (None, false),
        (Some(&protein), false),
        (Some(&nucleotide), true),
    ] {
        let entry = QueryEntry::unresolved(&local, false, database);
        assert_eq!(entry.nucleotide, expected);
    }
}

#[test]
fn a_local_id_whose_database_lookup_throws_is_refused_in_located_and_row_queries() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    use crate::seqdb::{SearchPath, SeqDb, SeqType};
    use std::path::Path;

    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let search = SearchPath::new(&root, None, None);
    let open = |rel: &str| {
        let path = root.join(rel);
        let name = path.to_str().unwrap().as_bytes().to_vec();
        let db = SeqDb::open_in(&name, SeqType::Protein, &search).unwrap();
        (name, db)
    };
    // `bpgb`: version 5 with an accession table (`seqid_to_oid` returns `Ok(None)` for `q9`).
    let (ok_name, ok_db) = open("blast_formatter/in/db/bpgb");
    // `lda`: version 5 without an accession table (`seqid_to_oid` returns `Err` for `q9`).
    let (err_name, err_db) = open("db_search/multidb/lda");

    let local = ParsedSeqId::Local(ObjectId::Str(b"q9".to_vec()));
    assert!(ok_db
        .seqid_lookup()
        .unwrap()
        .seqid_to_oid(&local)
        .unwrap()
        .is_none());
    assert!(err_db.seqid_lookup().unwrap().seqid_to_oid(&local).is_err());

    let (value, posts) = read_document(
        b"Seq-loc ::= whole local str \"q9\"",
        named::SEQ_LOC,
        Names::STRATEGY,
    );
    assert!(posts.is_empty(), "{posts:?}");
    let queries = Queries::SeqLocList(vec![value.unwrap()]);
    let taxdb = TaxdbRun::default();
    let loaders = LoaderRun::default();
    let format = super::super::refusals::TABULAR_FORMATS;

    let ok_inputs = ScopeInputs {
        database: Some((&ok_name, &ok_db)),
        taxdb: &taxdb,
        loaders: &loaders,
        believe: false,
        format,
    };
    let Located::Found(entries) = located_queries(&ok_inputs, &[], &queries, None).unwrap() else {
        panic!("expected unresolved local query entry on bpgb");
    };
    assert_eq!(entries.len(), 1);
    assert!(!entries[0].found());

    let err_inputs = ScopeInputs {
        database: Some((&err_name, &err_db)),
        taxdb: &taxdb,
        loaders: &loaders,
        believe: false,
        format,
    };
    let Err(err) = located_queries(&err_inputs, &[], &queries, None) else {
        panic!("located_queries should refuse lookup Err");
    };
    assert!(
        err.to_string().contains(LOOKUP_THROWS),
        "located_queries should refuse lookup Err: {err}"
    );

    // `QueryLookups::database`: `Ok(None)` falls back to the unresolved query; `Err` refuses.
    let scope = ScopeBioseqs::new(&entries, &[], &LoaderRun::default(), false);
    let mut ok_lookups = QueryLookups::new();
    let mut ok_subjects = Subjects::default();
    assert_eq!(
        ok_lookups
            .database(
                &scope,
                &local,
                &ok_inputs,
                (&ok_name, &ok_db),
                &mut ok_subjects,
                Lookup::Handle,
            )
            .unwrap(),
        0
    );

    // Of a scope without that location, whose answer the row's query id takes (review 20 M-2).
    let no_location = ScopeBioseqs::new(&[], &[], &LoaderRun::default(), false);
    let mut err_lookups = QueryLookups::new();
    let mut err_subjects = Subjects::default();
    let err = err_lookups
        .database(
            &no_location,
            &local,
            &err_inputs,
            (&err_name, &err_db),
            &mut err_subjects,
            Lookup::Handle,
        )
        .unwrap_err();
    assert!(
        err.to_string().contains(LOOKUP_THROWS),
        "QueryLookups::database should refuse lookup Err: {err}"
    );
}

/// Item WKF-L3 of line RG-F3, review 1 M1: a query location's own Seq-id makes no record before
/// the `-subject` Bioseqs' adds (`x_ExtractQueries` keeps the location; cells `LxU_gp` and
/// `LxU_pg`, NCBI BLAST+ 2.17.0 rc 0, each twice): of the `-subject` Bioseqs `gb||AB12` and
/// `prf||AB12`, both found before by NCBI's prefetch of the Seq-aligns' subjects, `pir|AB12|`
/// finds the last added, also after a location `gb||AB12`. Review 2 H-1:
/// `-outfmt 11` looks each location and then each subject up among the Bioseqs found before
/// first (`archive_located`; cells `Lx_gp`, `LxU_pg` and `LxU_gp` at `-outfmt 11`, NCBI BLAST+
/// 2.17.0 rc 0, each twice): after a location `gb||AB12`, `pir|AB12|` and both subjects take
/// `gb||AB12`; a location `pir|AB12|` alone takes the last added, `prf||AB12`, and so do both
/// subjects. Review 2b M-1 (cell `M1c`): a handle looked up before keeps its Bioseq, so after
/// the locations `gb||AB12`, `prf||AB12` and `ref|XP_000009.1|` the subject {`prf||AB12`,
/// `ref|XP_000009.1|`} takes `gb||AB12`. Review 2b L-a (cell `La2`): of two holders of
/// `gb|AB000001.1|`, the one a location found before is taken, in every format's lookups of the
/// locations (review 6 H-1: one scope per object, `SubjectScope`, whose lookups replay NCBI's
/// prefetch, locations and rows in order: cells `Mm1`, `Qx`, `Pa` and `Pd`).
#[test]
fn a_query_location_id_ranks_no_record_before_the_subject_bioseqs() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let gb = "genbank { name \"AB12\" }";
    let prf = "prf { name \"AB12\" }";
    let pir_loc = "pir { accession \"AB12\" }";
    let located = |ids: &[&str]| {
        let locs = ids.iter().map(|id| {
            let text = format!("Seq-loc ::= whole {id}");
            let (value, posts) = read_document(text.as_bytes(), named::SEQ_LOC, Names::STRATEGY);
            assert!(posts.is_empty(), "{posts:?}");
            value.unwrap()
        });
        Queries::SeqLocList(locs.collect())
    };
    let queries = located(&[gb, pir_loc]);
    let lone_pir = located(&[pir_loc]);
    let pir = queries.seq_locs().nth(1).unwrap().choice().1.seq_id();
    let taxdb = TaxdbRun::default();
    let loaders = LoaderRun::default();
    let inputs = ScopeInputs {
        database: None,
        taxdb: &taxdb,
        loaders: &loaders,
        believe: false,
        format: super::super::refusals::TABULAR_FORMATS,
    };
    let seq = |id: &str, letters: &str| {
        format!(
            "seq {{ id {{ {id} }}, descr {{ title \"t\" }}, inst {{ repr raw, mol aa, \
             length {}, seq-data ncbieaa \"{letters}\" }} }}",
            letters.len()
        )
    };
    let read_set = |a: &str, b: &str| {
        let text = format!(
            "Bioseq-set ::= {{ seq-set {{ {}, {} }} }}",
            seq(a, "MKVL"),
            seq(b, "MKVW")
        );
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
        assert!(posts.is_empty(), "{posts:?}");
        value.unwrap()
    };
    let seq_align = |query: &str, subject: &str| {
        let text = format!(
            "Seq-align ::= {{ type partial, dim 2, segs denseg {{ dim 2, numseg 1, ids {{ \
             {query}, {subject} }}, starts {{ 0, 0 }}, lens {{ 4 }} }} }}"
        );
        let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.unwrap()
    };
    // The Seq-aligns of cells `LxU_gp` and `LxU_pg`, both of the second location's result set
    // (NCBI's prefetch finds both `-subject` Bioseqs before the locations' lookups); the first
    // alone is cell `Mm1`'s and cell `Qx`'s.
    let pir_aligns = [seq_align(pir_loc, gb), seq_align(pir_loc, prf)];
    let lxu = pir_aligns
        .each_ref()
        .map(|value| V::new(named::SEQ_ALIGN, value));
    let lxu_sets = [0..0, 0..2];
    fn two(set: V<'_>) -> Vec<Bioseq<'_>> {
        let item = |n| set.field(member::bioseq_set::SEQ_SET).item(n).unwrap();
        (0..2).map(|n| Bioseq::of(item(n).choice().1)).collect()
    }
    fn archive<'r>(
        inputs: &ScopeInputs<'_>,
        subjects: &[Bioseq<'r>],
        queries: &'r Queries,
    ) -> (Vec<usize>, Vec<usize>) {
        let (Located::Found(entries), Some(written)) =
            archive_located(inputs, subjects, queries).unwrap()
        else {
            panic!("every location names a -subject Bioseq");
        };
        let at = |entry: &QueryEntry<'_>| {
            let place = entry.bioseq().map(Bioseq::place);
            subjects
                .iter()
                .position(|s| place == Some(s.place()))
                .unwrap()
        };
        (entries.iter().map(at).collect(), written)
    }
    for order in [[gb, prf], [prf, gb]] {
        let value = read_set(order[0], order[1]);
        let subjects = two(V::new(named::BIOSEQ_SET, &value));
        let lxu_read = read(&lxu_sets, &lxu);
        let lxu_plan = Some(plan(&lxu_sets, &lxu, lxu_read.as_ref()));
        let Located::Found(entries) =
            located_queries(&inputs, &subjects, &queries, lxu_plan).unwrap()
        else {
            panic!("both locations name a -subject Bioseq ({order:?})");
        };
        let place = |entry: &QueryEntry<'_>| entry.bioseq().map(Bioseq::place);
        let gb_at = usize::from(order[0] != gb);
        assert_eq!(
            place(&entries[0]),
            Some(subjects[gb_at].place()),
            "{order:?}"
        );
        assert_eq!(place(&entries[1]), Some(subjects[1].place()), "{order:?}");
        let scope = ScopeBioseqs::new(&entries, &subjects, &loaders, false);
        assert_eq!(
            scope.subjects_holding(&scope.id_entry(pir), pir),
            Ok(Some(Finds::One(1))),
            "{order:?}"
        );
        let query = entries
            .iter()
            .position(|entry| place(entry) == Some(subjects[1].place()));
        assert_eq!(
            scope.queries_holding(pir),
            Ok(query.map(Finds::One)),
            "{order:?}"
        );
        assert_eq!(
            archive(&inputs, &subjects, &queries),
            (vec![gb_at; 2], vec![gb_at; 2]),
            "{order:?}"
        );
        if order == [gb, prf] {
            assert_eq!(
                archive(&inputs, &subjects, &lone_pir),
                (vec![1], vec![1, 1])
            );
        }
    }
    let refseq = |n: u32| format!("other {{ accession \"XP_00000{n}\", version 1 }}");
    let gb1 = "genbank { accession \"AB000001\", version 1 }";
    let m1 = (
        format!("{prf}, {}", refseq(9)),
        [gb.to_owned(), prf.to_owned(), refseq(9)],
    );
    let value = read_set(gb, &m1.0);
    let subjects = two(V::new(named::BIOSEQ_SET, &value));
    let m1_locations = located(&m1.1.each_ref().map(String::as_str));
    assert_eq!(
        archive(&inputs, &subjects, &m1_locations),
        (vec![0, 0, 1], vec![0, 0])
    );
    let value = read_set(
        &format!("{gb1}, {}", refseq(1)),
        &format!("{gb1}, {}", refseq(2)),
    );
    let subjects = two(V::new(named::BIOSEQ_SET, &value));
    let la2 = located(&[refseq(1).as_str(), gb1]);
    assert_eq!(archive(&inputs, &subjects, &la2), (vec![0, 0], vec![0, 0]));
    // The other formats' lookups of the locations alone (`None`) take the same Bioseqs in the
    // object's scope (review 6 H-1; the build before refused the pair).
    let Ok(Located::Found(entries)) = located_queries(&inputs, &subjects, &la2, None) else {
        panic!("both locations of La2 name a -subject Bioseq");
    };
    let place = |entry: &QueryEntry<'_>| entry.bioseq().map(Bioseq::place);
    assert_eq!(place(&entries[0]), Some(subjects[0].place()));
    assert_eq!(place(&entries[1]), Some(subjects[0].place()));
    // Review 6 H-1, cell `Mm1` (`LxU_gp` without its Seq-align of `prf||AB12`, NCBI BLAST+
    // 2.17.0 rc 0, each twice; the build before refused it): NCBI's prefetch finds S0 alone, so
    // the location `pir|AB12|` takes S0, found before, and so does the rows' query `pir|AB12|`
    // ("Query= AB12 query gb name AB12" twice; qseqid `gb||AB12`).
    let value = read_set(gb, prf);
    let subjects = two(V::new(named::BIOSEQ_SET, &value));
    let mm1_sets = [0..0, 0..1];
    let mm1_read = read(&mm1_sets, &lxu[..1]);
    let mm1_plan = Some(plan(&mm1_sets, &lxu[..1], mm1_read.as_ref()));
    let Ok(Located::Found(entries)) = located_queries(&inputs, &subjects, &queries, mm1_plan)
    else {
        panic!("both locations of Mm1 name a -subject Bioseq");
    };
    assert_eq!(place(&entries[0]), Some(subjects[0].place()));
    assert_eq!(place(&entries[1]), Some(subjects[0].place()));
    let rows = ScopeBioseqs::new(&entries, &subjects, &loaders, false);
    assert_eq!(
        rows.subjects_holding(&rows.id_entry(pir), pir),
        Ok(Some(Finds::One(0)))
    );
    assert_eq!(rows.queries_holding(pir), Ok(Some(Finds::One(0))));
    // Review 6 H-1, cell `Qx` (NCBI BLAST+ 2.17.0 rc 0, each twice; the build before refused it):
    // of S0 {`pir|AB12|`} and S1 {`gb||AB12`}, NCBI's prefetch finds S1, so the location
    // `pir|AB12|` takes S1, found before, which holds it weakly, over S0, the data source's
    // exact holder; the rows' query `pir|AB12|` reads that answer ("Query= AB12 query prf name
    // AB12", S1's title; qseqid `gb||AB12`).
    let value = read_set(pir_loc, gb);
    let subjects = two(V::new(named::BIOSEQ_SET, &value));
    let qx_sets = [0..1];
    let qx_read = read(&qx_sets, &lxu[..1]);
    let qx_plan = Some(plan(&qx_sets, &lxu[..1], qx_read.as_ref()));
    let Ok(Located::Found(entries)) = located_queries(&inputs, &subjects, &lone_pir, qx_plan)
    else {
        panic!("the location of Qx names a -subject Bioseq");
    };
    assert_eq!(place(&entries[0]), Some(subjects[1].place()));
    let rows = ScopeBioseqs::new(&entries, &subjects, &loaders, false);
    assert_eq!(
        rows.subjects_holding(&rows.id_entry(pir), pir),
        Ok(Some(Finds::One(1)))
    );
    assert_eq!(rows.queries_holding(pir), Ok(Some(Finds::One(0))));
    // Review 5 M-m (cells `Mm2` and `Mm3`, NCBI BLAST+ 2.17.0 rc 0, each twice; the build before
    // refused both): after NCBI's prefetch of a Seq-align whose subject is `ref|XP_000002.1|`,
    // the location `gb|AB000001.1|` takes that subject's Bioseq, found before, which holds it
    // exactly (`Mm3`) or by `gb|AB000001.1|NAMEX` (`Mm2`); where the prefetch makes no lookup,
    // the data source's first added holder of its handle, and so the locations alone (`None`, as
    // `-outfmt 11` looks them up; a later XML2/JSON object reads object 1's answer instead,
    // `ScopeIds::obj1_located`, cell `A3_15`; the build before refused it).
    let align = seq_align(gb1, &refseq(2));
    let alignments = [V::new(named::SEQ_ALIGN, &align)];
    let sets = [0..1];
    let lone_gb1 = located(&[gb1]);
    let gb1_named = "genbank { name \"NAMEX\", accession \"AB000001\", version 1 }";
    let named_align = seq_align(gb1_named, &refseq(2));
    let named_alignments = [V::new(named::SEQ_ALIGN, &named_align)];
    let mm2 = read_set(gb1, &format!("{gb1_named}, {}", refseq(2)));
    let mm3 = read_set(
        &format!("{gb1}, {}", refseq(1)),
        &format!("{gb1}, {}", refseq(2)),
    );
    // The prefetch's read of the Seq-aligns of `sets`, as a format's driver makes it.
    fn read<'a>(sets: &[std::ops::Range<usize>], alignments: &[V<'a>]) -> Option<PrefetchRead<'a>> {
        PrefetchRead::of(
            None,
            sets,
            alignments,
            None,
            super::super::refusals::STRUCTURED_FORMATS,
        )
    }
    // The plan of a format whose rows look up the query's and the subject's Seq-ids of every
    // Seq-align, with the prefetch's read or without (`prefetch`).
    fn plan<'p, 'a>(
        sets: &'p [std::ops::Range<usize>],
        alignments: &'p [V<'a>],
        prefetch: Option<&'p PrefetchRead<'a>>,
    ) -> ReplayPlan<'p, 'a> {
        let aligns = PrefetchAligns {
            sets,
            alignments,
            held: &[],
            locations: true,
            rows: RowIds::QuerySubject,
            cut: u32::MAX,
            headers: None,
            kept: None,
            query_bioseqs: None,
            table: None,
            numbered: None,
        };
        (aligns, prefetch)
    }
    // The `-subject` Bioseq that the one location takes. No closure: the plan is invariant in the
    // request's lifetime (`PrefetchAligns::query_bioseqs`), which a closure would take for any.
    fn taken<'r>(
        (inputs, subjects, queries): (&ScopeInputs<'_>, &[Bioseq<'r>], &'r Queries),
        aligns: Option<ReplayPlan<'_, 'r>>,
    ) -> Option<usize> {
        match located_queries(inputs, subjects, queries, aligns) {
            Ok(Located::Found(entries)) => {
                let place = entries[0].bioseq().map(Bioseq::place);
                subjects.iter().position(|s| place == Some(s.place()))
            }
            _ => None,
        }
    }
    for value in [&mm2, &mm3] {
        let subjects = two(V::new(named::BIOSEQ_SET, value));
        let request = (&inputs, subjects.as_slice(), &lone_gb1);
        assert_eq!(
            taken(
                request,
                Some(plan(&sets, &alignments, read(&sets, &alignments).as_ref()))
            ),
            Some(1)
        );
        assert_eq!(
            taken(request, Some(plan(&sets, &alignments, None))),
            Some(0)
        );
        assert_eq!(taken(request, None), Some(0));
        // Its rows read the object's scope (`QueryEntry::subject_scope`): the answers kept for
        // the prefetch's subject id and the location's handle, each S1, the rows' ids among them
        // (the rows' query `gb|AB000001.1|` takes S1, whose letters NCBI's qseq shows, `Mm3_6q`).
        let Ok(Located::Found(entries)) = located_queries(
            &inputs,
            &subjects,
            &lone_gb1,
            Some(plan(&sets, &alignments, read(&sets, &alignments).as_ref())),
        ) else {
            panic!("the prefetch's Bioseq decides the location");
        };
        let scope = entries[0]
            .subject_scope
            .clone()
            .expect("a location's entry reads the object's scope");
        let align_ids = iter_set(&alignments, false).next().unwrap();
        let held = ScopeHeld {
            subjects: &subjects,
            queries: &[],
            queries_hold: None,
            deflines: &RefCell::default(),
        };
        let kept_at =
            |id: &ParsedSeqId| scope.lookup(held, &scope.id_entry(id), id, scope.blockers());
        assert_eq!(
            kept_at(align_ids.seq_id(0).unwrap()),
            Ok(Some(Finds::One(1)))
        );
        assert_eq!(
            kept_at(align_ids.seq_id(1).unwrap()),
            Ok(Some(Finds::One(1)))
        );
        assert_eq!(scope.resolved().count(), 2);
        // A Seq-align whose query is not its location's handle (`gb|AB000001.1|NAMEX`): its
        // row's lookup comes after the location's, which takes S1 as above (the build before
        // refused it).
        assert_eq!(
            taken(
                request,
                Some(plan(
                    &sets,
                    &named_alignments,
                    read(&sets, &named_alignments).as_ref()
                ))
            ),
            Some(1)
        );
    }
    // The rows of cells `Pa` (S0 {`gb|AB000001.1|`}, S1 {`gb|AB000004.1|`, `gb|AB000001.1|`};
    // Seq-aligns of `gb|AB000004.1|` then `gb|AB000001.1|`) and `Pd` (S0 {`gb|AB000004.1|`}, S1
    // {`gb|AB000001.1|`, `gb|AB000004.1|`}; the Seq-aligns' subjects in the other order), NCBI
    // BLAST+ 2.17.0 rc 0, each twice, with the prefetch and with `PRE_FETCH_SEQS_LIMIT=0`; their
    // query is a location here that no `-subject` Bioseq holds. NCBI's prefetch resolves each
    // family's first id by the data source, whatever was found before (`GetBlobs`), so the second
    // row takes S0, its first added holder; without the prefetch the rows' lookups in order take
    // S1, found at the first row. The same where the rows are numbers of the object's table
    // (XML2/JSON, `AlignRows`).
    let q1 = "local str \"Query_1\"";
    let lone_q1 = located(&[q1]);
    let gb4 = "genbank { accession \"AB000004\", version 1 }";
    for (first, second) in [(gb4, gb1), (gb1, gb4)] {
        let value = read_set(second, &format!("{first}, {second}"));
        let subjects = two(V::new(named::BIOSEQ_SET, &value));
        let aligns = [seq_align(q1, first), seq_align(q1, second)];
        let alignments = aligns.each_ref().map(|row| V::new(named::SEQ_ALIGN, row));
        let row_ids: Vec<_> = iter_set(&alignments, false)
            .map(|align| align.seq_id(1).unwrap())
            .collect();
        let sets = [0..2];
        let prefetch_read = read(&sets, &alignments).unwrap();
        for (runs, numbered, second_at) in [
            (true, false, 0),
            (true, true, 0),
            (false, false, 1),
            (false, true, 1),
        ] {
            let mut table = Handles::default();
            let own = AlignRows::of([&alignments[..]].into_iter(), (u32::MAX, false), &mut table);
            let (held_rows, table) = (AlignRows::default(), Cell::new(table));
            let (aligns, asked) = plan(&sets, &alignments, runs.then_some(&prefetch_read));
            let object = PrefetchAligns {
                table: Some(&table),
                numbered: numbered.then_some(NumberedRows {
                    held: &held_rows,
                    own: &own,
                }),
                ..aligns
            };
            let Ok(Located::Found(entries)) =
                located_queries(&inputs, &subjects, &lone_q1, Some((object, asked)))
            else {
                panic!("a location of a local id that none holds is not looked up elsewhere");
            };
            assert!(!entries[0].found());
            let scope = entries[0]
                .subject_scope
                .clone()
                .expect("a location's entry reads the object's scope");
            let held = ScopeHeld {
                subjects: &subjects,
                queries: &[],
                queries_hold: None,
                deflines: &RefCell::default(),
            };
            let kept_at =
                |id: &ParsedSeqId| scope.lookup(held, &scope.id_entry(id), id, scope.blockers());
            assert_eq!(kept_at(row_ids[0]), Ok(Some(Finds::One(1))), "{first}");
            assert_eq!(
                kept_at(row_ids[1]),
                Ok(Some(Finds::One(second_at))),
                "{first}, prefetch {runs}, numbered {numbered}"
            );
        }
    }
}

/// Review 2b M-1 of line RG-F3 item WKF-L3 (cell `M1c`, NCBI BLAST+ 2.17.0 rc 0 at `-outfmt 11`,
/// each twice) in the one `-subject` scope of an object (`SubjectScope`, review 6 H-1): a handle
/// keeps the answer of its first lookup. Of S0 {`gb||AB12`} and S1 {`prf||AB12`,
/// `ref|XP_000009.1|`}, after the location `gb||AB12` (S0) the location `prf||AB12` takes S0,
/// found before, which holds it weakly; the location `ref|XP_000009.1|` then finds S1, which
/// holds `prf||AB12` itself; the lookup of S1's best id (`WriteArchive`) and a reader of the
/// scope still take S0 for `prf||AB12` (NCBI writes S0 for both subjects).
#[test]
fn subject_scope_keeps_a_resolved_handle() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let seq = |ids: &str, letters: &str| {
        format!(
            "seq {{ id {{ {ids} }}, descr {{ title \"t\" }}, inst {{ repr raw, mol aa, length 4, \
             seq-data ncbieaa \"{letters}\" }} }}"
        )
    };
    let text = format!(
        "Bioseq-set ::= {{ seq-set {{ {}, {} }} }}",
        seq("genbank { name \"AB12\" }", "MKVL"),
        seq(
            "prf { name \"AB12\" }, other { accession \"XP_000009\", version 1 }",
            "MKVW"
        )
    );
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let subjects: Vec<Bioseq<'_>> = (0..2)
        .map(|n| {
            Bioseq::of(
                set.field(member::bioseq_set::SEQ_SET)
                    .item(n)
                    .unwrap()
                    .choice()
                    .1,
            )
        })
        .collect();
    let gb = subjects[0].ids().next().unwrap();
    let mut held = subjects[1].ids();
    let (prf, ref9) = (held.next().unwrap(), held.next().unwrap());
    let one = |at| Ok(Some(Finds::One(at)));
    let mut scope = SubjectScope::new(None, &subjects, &[gb, prf, ref9], Handles::default());
    let held = ScopeHeld {
        subjects: &subjects,
        queries: &[],
        queries_hold: None,
        deflines: &RefCell::default(),
    };
    assert_eq!(scope.find(held, gb), one(0));
    assert_eq!(scope.find(held, prf), one(0));
    assert_eq!(scope.find(held, ref9), one(1));
    assert_eq!(scope.found, [true, true]);
    let best = subjects[1].best_id().unwrap();
    assert_eq!(scope.find(held, best), one(0));
    assert_eq!(
        scope.lookup(held, &scope.id_entry(prf), prf, scope.blockers()),
        one(0)
    );
    assert_eq!(
        scope.lookup(held, &scope.id_entry(ref9), ref9, scope.blockers()),
        one(1)
    );
}

#[test]
fn loader_run_defers_indexing_until_next_object_and_tracks_gb_families() {
    let format = super::super::refusals::TABULAR_FORMATS;
    let text = |accession: &[u8], version| crate::seqid::model::TextseqId {
        accession: Some(accession.to_vec()),
        version: Some(version),
        ..Default::default()
    };
    let gb = ParsedSeqId::Genbank(text(b"AB000011", 1));
    let emb = ParsedSeqId::Embl(text(b"ab000014", 1));
    let refseq = ParsedSeqId::Other(text(b"XP_000001", 1));
    let nameless = ParsedSeqId::Genbank(crate::seqid::model::TextseqId::default());

    let fam = packed_genbank_family(&gb).expect("packed gb family");
    assert_eq!(packed_genbank_family(&emb), Some(fam));
    assert!(packed_genbank_family(&refseq).is_none());
    assert!(packed_genbank_family(&nameless).is_none());

    let run = LoaderRun::default();
    let database: LoaderDatabase = (b"db".to_vec(), false);
    run.note_load_in(&database, 10, [&gb]);
    // Duplicate OID in the same object is ignored on flush (scope loads an OID once).
    run.note_load_in(&database, 10, [&refseq]);
    run.note_met_gb(fam, &gb);
    run.note_met_gb(fam, &emb);
    // Before next_object(), earlier maps remain empty and nothing is indexed yet.
    assert!(run.earlier_families().is_empty());
    assert!(run.state.borrow().earlier.iter().all(|m| m.is_empty()));
    assert_eq!(
        run.resolve_in(&database, &nameless, None, format).ok(),
        Some(None)
    );
    assert_eq!(
        run.resolve_in(&database, &gb, Some(0), format).ok(),
        Some(None)
    );
    run.next_object();
    // After next_object(), object 1's loads, unkeyed handle, and met families are materialized.
    assert_eq!(
        run.resolve_in(&database, &gb, Some(0), format).ok(),
        Some(Some(10))
    );
    assert_eq!(
        run.resolve_in(&database, &refseq, Some(9), format).ok(),
        Some(None)
    );
    assert_eq!(run.state.borrow().handles[0].1, 1);
    assert_eq!(run.earlier_families(), vec![gb, emb]);
}

#[test]
fn current_object_loads_count_toward_map_handles_before_next_object() {
    let format = super::super::refusals::TABULAR_FORMATS;
    let gi = |n: i64| ParsedSeqId::Gi(n);
    let database: LoaderDatabase = (b"db".to_vec(), false);
    let other_db: LoaderDatabase = (b"db".to_vec(), true);
    let two = gi(900012);

    // Same-object probe: object 1 registers gi|900012 at OID 7; object 2 loads MAP_HANDLES
    // distinct sequences; a lookup of gi|900012 with a differing database OID in the SAME object
    // (before next_object) must be refused, while an agreeing lookup still succeeds.
    let run = LoaderRun::default();
    run.note_load_in(&database, 7, [&two]);
    run.next_object();
    for n in 0..MAP_HANDLES as i64 {
        run.note_load_in(&database, 100 + n as u32, [&gi(1_000_000 + n)]);
    }
    assert_eq!(
        run.resolve_in(&database, &two, Some(7), format).ok(),
        Some(Some(7))
    );
    assert!(run.resolve_in(&database, &two, Some(5), format).is_err());
    assert!(run.resolve_in(&database, &two, None, format).is_err());

    // Exact boundary: 1 earlier handle + (MAP_HANDLES - 2) new pending handles = 999 (< 1000).
    // Duplicate OID in the same object, already-registered keys, and loads in another database
    // do not inflate the count; one more distinct keyed or unkeyed handle crosses MAP_HANDLES.
    let boundary = LoaderRun::default();
    boundary.note_load_in(&database, 7, [&two]);
    boundary.next_object();
    for n in 0..(MAP_HANDLES as i64 - 2) {
        boundary.note_load_in(&database, 100 + n as u32, [&gi(2_000_000 + n)]);
    }
    // Duplicate OID 100 (ignored by scope), duplicate key `two`, and another database slot.
    boundary.note_load_in(&database, 100, [&gi(8_000_000)]);
    boundary.note_load_in(&database, 5_000, [&two]);
    boundary.note_load_in(&other_db, 1, [&gi(9_000_000)]);
    assert_eq!(
        boundary.resolve_in(&database, &two, Some(5), format).ok(),
        Some(Some(7))
    );
    // One unkeyed handle in a new OID reaches MAP_HANDLES.
    let nameless = ParsedSeqId::Genbank(crate::seqid::model::TextseqId::default());
    boundary.note_load_in(&database, 6_000, [&nameless]);
    assert!(boundary
        .resolve_in(&database, &two, Some(5), format)
        .is_err());
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:150-166, 211-219
/// Probe 2 of line DBID item U1d (2026-12-01, NCBI BLAST+ 2.17.0 blast_formatter of the outfmt 11
/// archives of rpsblast, rpstblastn and deltablast, `-outfmt 0` and `6`, rc 0): a query record
/// repeated exactly is a second query Bioseq equal to the first, for whose ids the scope finds
/// the first (its names and letters are the repeat's own). Of a Bioseq of the same id with other
/// letters the scope finds the first added too (item L2Q of line RG-F3, 2026-12-05: edge archive
/// `l2q_sevn`, NCBI BLAST+ 2.17.0 rc 0 at `-outfmt` 0, 1, 5, 6, 15, 17 and 18, query 1 for every
/// row and block: `x_FindBestTSE` keeps the static TSE of the lowest blob order).
#[test]
fn the_scope_finds_the_first_of_two_equal_query_bioseqs() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let seq = |id: &str, title: &str, letters: &str| {
        format!(
            "seq {{ id {{ local str \"{id}\" }}, descr {{ title \"{title}\" }}, inst {{ repr raw, \
             mol aa, length {}, seq-data ncbieaa \"{letters}\" }} }}",
            letters.len()
        )
    };
    let seqs = [
        seq("a", "same title", "MKVL"),
        seq("b", "other", "MKV"),
        seq("a", "same title", "MKVL"),
        seq("b", "other", "MKW"),
        seq("a", "same title", "MKVL"),
    ];
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let queries: Vec<QueryEntry<'_>> = (0..seqs.len())
        .map(|n| {
            let bioseq = set
                .field(member::bioseq_set::SEQ_SET)
                .item(n)
                .unwrap()
                .choice()
                .1;
            QueryEntry::new(Bioseq::of(bioseq), true)
        })
        .collect();
    let scope = ScopeBioseqs::new(&queries, &[], &LoaderRun::default(), false);
    let id = |q: usize| queries[q].bioseq().unwrap().ids().next().unwrap();
    // The repeats of the first (2 and 4) find it, as it finds itself.
    assert_eq!(scope.queries_holding(id(0)), Ok(Some(Finds::One(0))));
    assert_eq!(
        [0, 2, 4].map(|q| scope.query_bioseq_of(id(q))),
        [Some(0); 3],
        "the repeats find the first"
    );
    // The fourth has the second's id with other letters: the first added of the two.
    assert_eq!(scope.queries_holding(id(1)), Ok(Some(Finds::One(1))));
    assert_eq!([1, 3].map(|q| scope.query_bioseq_of(id(q))), [Some(1); 2]);
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1438-1470
/// Object 1's query data source in the scope of an XML2/JSON object 2..N ([`Obj1Source`], review
/// round 9 H-2 of line RG-F3 item WKF-L3): of two of its Bioseqs that hold one id a lookup finds
/// the first that object 1 added, whatever the order of the later object's queries, and gives
/// the query of that Bioseq (of one Bioseq given as two queries the earlier query); also where
/// the keys find several (`lcl|5` and `lcl|"5"`, two handles of one own key).
#[test]
fn object_1_s_source_finds_the_first_added_whatever_the_queries_order() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let seq = |id: &str, letters: &str| {
        format!(
            "seq {{ id {{ local {id} }}, inst {{ repr raw, mol aa, length {}, \
             seq-data ncbieaa \"{letters}\" }} }}",
            letters.len()
        )
    };
    let seqs = [
        seq("str \"a\"", "MKVL"),
        seq("str \"a\"", "MKV"),
        seq("id 5", "MKL"),
        seq("str \"5\"", "MKW"),
        seq("str \"5\"", "MKA"),
    ];
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    // The queries' Bioseqs by their positions in object 1.
    let queries: Vec<QueryEntry<'_>> = [4, 1, 3, 0, 2, 0]
        .into_iter()
        .map(|at| {
            let bioseq = set
                .field(member::bioseq_set::SEQ_SET)
                .item(at)
                .unwrap()
                .choice()
                .1;
            QueryEntry::new(Bioseq::of(bioseq), true).in_obj1_source(at)
        })
        .collect();
    let scope = ScopeBioseqs::new(&queries, &[], &LoaderRun::default(), false);
    let id = |q: usize| queries[q].bioseq().unwrap().ids().next().unwrap();
    assert_eq!(
        [0, 1, 2, 3, 4, 5].map(|q| scope.query_bioseq_of(id(q))),
        [2, 3, 2, 3, 4, 3].map(Some)
    );
    assert_eq!(
        [0, 1, 2, 3, 4, 5].map(|q| scope.bioseq_found(q, 0)),
        [2, 3, 2, 3, 4, 3].map(Some)
    );
}

/// What `ScopeBioseqs::new` records for each query Bioseq (`bioseq_found`, asked once with the
/// keys that the adds made) is what the scope finds for its Seq-id in NCBI's query vector and for
/// its result's (`query_bioseq_of` of `query_id` and `result_id`), for text and numeric local ids,
/// an accession with and without its version, a Bioseq whose best id is not its first (finding
/// itself or an earlier Bioseq), and repeats.
#[test]
fn the_found_bioseqs_are_what_the_scope_finds_for_each_query() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let seq = |ids: &str, letters: &str| {
        format!(
            "seq {{ id {{ {ids} }}, inst {{ repr raw, mol aa, length {}, seq-data ncbieaa \
             \"{letters}\" }} }}",
            letters.len()
        )
    };
    let seqs = [
        seq("local str \"a\"", "MKVL"),
        seq("local id 9", "MKV"),
        seq("local str \"9\"", "MKW"),
        seq("genbank { accession \"X12345\", version 1 }", "MKVA"),
        seq("genbank { accession \"X12345\" }", "MKVC"),
        seq(
            "local str \"m\", genbank { accession \"Y00001\", version 2 }",
            "MKVD",
        ),
        seq("local str \"a\"", "MKVL"),
        seq("genbank { accession \"Y00001\", version 2 }", "MKVE"),
        seq(
            "local str \"m\", genbank { accession \"Y00001\", version 2 }",
            "MKVD",
        ),
        seq("local str \"a\"", "MKVQ"),
        seq(
            "local str \"z\", genbank { accession \"X12345\", version 1 }",
            "MKVF",
        ),
    ];
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let queries: Vec<QueryEntry<'_>> = (0..seqs.len())
        .map(|n| {
            let bioseq = set
                .field(member::bioseq_set::SEQ_SET)
                .item(n)
                .unwrap()
                .choice()
                .1;
            QueryEntry::new(Bioseq::of(bioseq), true)
        })
        .collect();
    let scope = ScopeBioseqs::new(&queries, &[], &LoaderRun::default(), false);
    for (q, query) in queries.iter().enumerate() {
        let [query_id, result_id] = query.seq_ids();
        assert_eq!(
            scope.bioseq_found(q, 0),
            query_id.and_then(|id| scope.query_bioseq_of(id)),
            "query id of {q}"
        );
        assert_eq!(
            scope.bioseq_found(q, 1),
            result_id.and_then(|id| scope.query_bioseq_of(id)),
            "result id of {q}"
        );
        assert_eq!(scope.shown_bioseq(q), scope.bioseq_found(q, 0).unwrap_or(q));
    }
    // The repeats and the later Bioseq of the first's id find the first; the multi-id Bioseq's first id is its own, its best id the
    // Bioseq that adds it first (itself), which the later Bioseq of that id alone finds too.
    assert_eq!([0, 6, 9].map(|q| scope.bioseq_found(q, 0)), [Some(0); 3]);
    assert_eq!([5, 8].map(|q| scope.bioseq_found(q, 0)), [Some(5); 2]);
    assert_eq!([5, 7, 8].map(|q| scope.bioseq_found(q, 1)), [Some(5); 3]);
    // A Bioseq whose first id and best id find different Bioseqs: its own first id finds itself,
    // its best id the earlier Bioseq of that accession.
    assert_eq!(
        [0, 1].map(|which| scope.bioseq_found(10, which)),
        [Some(10), Some(3)]
    );
    // XML2/JSON's one scope answers the ids that an earlier lookup bound (`bind_queries`): the
    // query vector's id of query 5 shows the bound Bioseq's query, its result's id and the ids of
    // a query past `asked` (8, a repeat of 5) keep their finds.
    let asked: Vec<QueryIds<'_>> = queries[..6].iter().map(|query| query.seq_ids()).collect();
    let mut scope = scope;
    let bound = scope.table.entry(asked[5][0].unwrap()).handle.unwrap();
    let mut binds = QueryBinds::default();
    binds.bind(bound, BindAnswer::Bound(7));
    // The first answer of a handle stays; an id without a number of its own has none.
    binds.bind(bound, BindAnswer::Elsewhere);
    assert_eq!(binds.answer(Some(bound)), Some(BindAnswer::Bound(7)));
    assert!(binds.answer(Some(bound + 1)).is_none() && binds.answer(None).is_none());
    scope.bind_queries(binds, &asked);
    assert_eq!([4, 5, 8].map(|q| scope.shown_bioseq(q)), [4, 7, 5]);
    assert_eq!(scope.bioseq_found(5, 1), Some(5));
}

// Fix round 1 of item L2Q of line RG-F3 (review R-L2Q-1b M-2, M-3; NCBI BLAST+ 2.17.0
// blast_formatter, probes `p1`, `p5` and `p6`, two runs equal): the query that the XML, XML2 and
// JSON reports show for a result is the first of the WHOLE query vector whose first id matches the
// result's best id (blast_format.cpp:710-719): an earlier query, the query itself, or a later one;
// none where no query's first id matches (`p6`: NCBI exits 139 at -outfmt 5, 15 and 16).
#[test]
fn the_shown_query_is_the_first_of_the_whole_vector_that_matches() {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let shown = |pairs: &[(&str, &str)]| {
        let ids: Vec<(ParsedSeqId, ParsedSeqId)> = pairs
            .iter()
            .map(|&(first, best)| (id(first), id(best)))
            .collect();
        shown_of(
            &ids.iter()
                .map(|(first, best)| [Some(first), Some(best)])
                .collect::<Vec<_>>(),
        )
    };
    // An earlier query whose first id matches (gb `AB000011` matches `AB000011.1`).
    assert_eq!(
        shown(&[
            ("gb|AB000011|", "gb|AB000011|"),
            ("gb|AB000011.1|", "gb|AB000011.1|")
        ]),
        [Some(0), Some(0)]
    );
    // A best id that is not the first id: the later query whose first id it is (`p5`).
    assert_eq!(
        shown(&[
            ("lcl|x", "dbj|AB000033.1|"),
            ("dbj|AB000033.1|", "dbj|AB000033.1|")
        ]),
        [Some(1), Some(1)]
    );
    // No query's first id matches the first query's best id (`p6`).
    assert_eq!(
        shown(&[
            ("lcl|x", "gb|AB000011.1|"),
            ("gb|AB000022.1|", "gb|AB000022.1|")
        ]),
        [None, Some(1)]
    );
    // A query without a result id (an earlier object's location resolved it) shows its own, and
    // the others do not take it.
    let local = id("lcl|q");
    assert_eq!(
        shown_of(&[[None, None], [Some(&local), Some(&local)]]),
        [Some(0), Some(1)]
    );
    // Many distinct ids: each its own (the index, not a scan per result).
    let many: Vec<ParsedSeqId> = (0..2000).map(|n| id(&format!("lcl|q{n}"))).collect();
    let all = shown_of(&many.iter().map(|each| [Some(each); 2]).collect::<Vec<_>>());
    assert!(all.iter().enumerate().all(|(q, &s)| s == Some(q)));
}

// Fix round 7 of item L2Q of line RG-F3 (2026-12-06): the prefetch reads each Seq-align's subject
// id once (`prefetch_reads`) and keeps the held ones in one pass (`keep_held`). Against the two
// passes it replaces (every flipped range of an unheld id first, then the held ids), over every
// form of four Seq-aligns: the same ids, the same end at the first flipped unheld id, the same
// first error, and `flipped` asked of the same Seq-aligns up to there. Since the merge of line
// DBID's `-subject -parse_deflines` refusals (#1936, 2026-12-07) `unheld` may fail too
// (`ScopeBioseqs::holds_none`): its error comes in the order of the Seq-aligns, as the first
// pass's.
#[test]
fn the_held_ids_are_those_of_the_two_passes() {
    // 0 held, 1 unheld, 2 unheld and flipped, 3 unheld whose strands do not read, 4 one whose
    // holding is refused.
    let flipped_of = |kind: u8| -> Result<bool> {
        match kind {
            3 => Err(anyhow::anyhow!("unread strands")),
            kind => Ok(kind == 2),
        }
    };
    let outcome = |result: Result<bool>, ids: Vec<u32>| match result {
        Ok(true) => Ok(ids),
        Ok(false) => Err("ends".to_string()),
        Err(error) => Err(error.to_string()),
    };
    for form in 0..5u32.pow(4) {
        let kinds: Vec<u8> = (0..4).map(|n| (form / 5u32.pow(n) % 5) as u8).collect();
        let all: Vec<u32> = (10..14).collect();
        let unheld = |id: u32| -> Result<bool> {
            match kinds[(id - 10) as usize] {
                4 => Err(anyhow::anyhow!("refused holding")),
                kind => Ok(kind != 0),
            }
        };
        // The two passes.
        let mut asked_two = Vec::new();
        let two = (|| -> Result<bool> {
            for (at, &kind) in kinds.iter().enumerate() {
                if unheld(all[at])? {
                    asked_two.push(at);
                    if flipped_of(kind)? {
                        return Ok(false);
                    }
                }
            }
            Ok(true)
        })();
        let two_ids: Vec<u32> = all
            .iter()
            .copied()
            .filter(|&id| matches!(unheld(id), Ok(false)))
            .collect();
        let two = outcome(two, two_ids);
        // One pass.
        let mut ids = all.clone();
        let mut asked_one = Vec::new();
        let one = keep_held(&mut ids, 0..4usize, unheld, |&at| {
            asked_one.push(at);
            flipped_of(kinds[at])
        });
        let one = outcome(one, ids);
        assert_eq!(one, two, "form {kinds:?}");
        assert_eq!(asked_one, asked_two, "form {kinds:?}");
    }
}

// Step C2 of line RG-F3 item WKF-L3 (2026-12-27): where equal Seq-ids are one reference
// (`AlignRows::prefetch_id`), the family firsts are those of the ids read of each Seq-align, over
// every form of five rows of three ids, two of which differ in their name alone.
#[test]
fn the_family_firsts_of_shared_ids_are_those_of_the_rows() {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    let noted = ["gb|AB000011.1|", "gb|AB000011.1|NAMEX", "lcl|a"].map(|text| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    });
    for form in 0..3usize.pow(5) {
        let shared: Vec<(Option<u32>, &ParsedSeqId)> = (0..5)
            .map(|row| form / 3usize.pow(row) % 3)
            .map(|at| (Some(at as u32), &noted[at]))
            .collect();
        let copies: Vec<ParsedSeqId> = shared.iter().map(|&(_, id)| id.clone()).collect();
        let read = copies.iter().map(|id| (None, id));
        let ids = |firsts: Vec<(Option<u32>, &ParsedSeqId)>| -> Vec<ParsedSeqId> {
            firsts.into_iter().map(|(_, id)| id.clone()).collect()
        };
        assert_eq!(
            ids(family_firsts(shared.iter().copied())),
            ids(family_firsts(read)),
            "form {form}"
        );
    }
}

/// The prefetch's read gives equal Seq-ids of two Seq-aligns as one reference, whose address its
/// readers ask, and ids that differ in their name alone as two.
#[test]
fn the_prefetch_reads_equal_ids_as_one_reference() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let gb = "genbank { accession \"AB000011\", version 1 }";
    let gb_named = "genbank { name \"NAMEX\", accession \"AB000011\", version 1 }";
    let values = [gb, gb_named, gb, gb_named].map(|subject| {
        let text = format!(
            "Seq-align ::= {{ type partial, dim 2, segs denseg {{ dim 2, numseg 1, ids {{ \
             local str \"q\", {subject} }}, starts {{ 0, 0 }}, lens {{ 4 }} }} }}"
        );
        let (value, _) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
        value.unwrap()
    });
    let aligns = values.each_ref().map(|v| V::new(named::SEQ_ALIGN, v));
    let format = super::super::refusals::TABULAR_FORMATS;
    let ids = prefetch_reads(&[0..1, 1..4], &aligns, None, format)
        .unwrap()
        .unwrap();
    assert!(std::ptr::eq(ids[0], ids[2]) && std::ptr::eq(ids[1], ids[3]));
    assert_ne!(ids[0], ids[1]);
}

// Fix round 7 of item L2Q of line RG-F3 (2026-12-06): a result whose Seq-id is its query's own
// (the same reference) is answered by one walk over the index; its answer is the one of the same
// bytes in another place (the keys read again). Over every form of six queries (two sharing an id,
// two of ids that match, gb `AB000011` and `AB000011.1`, and others), each result its query's own
// id, a copy of it, another query's id, or none.
#[test]
fn a_result_of_its_query_own_id_shows_what_a_copy_of_the_id_shows() {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let queries: Vec<ParsedSeqId> = [
        "lcl|a",
        "lcl|a",
        "gb|AB000011|",
        "gb|AB000011.1|",
        "lcl|b",
        "dbj|AB000033.1|",
    ]
    .iter()
    .map(|text| id(text))
    .collect();
    let copies = queries.clone();
    let n = queries.len();
    for form in 0..4usize.pow(n as u32) {
        let kinds: Vec<usize> = (0..n).map(|q| form / 4usize.pow(q as u32) % 4).collect();
        // The result of query `q`; its own id is the query's (`copy`: a copy of it).
        let result = |q: usize, copy: bool| match kinds[q] {
            0 if copy => Some(&copies[q]),
            0 => Some(&queries[q]),
            1 => Some(&copies[q]),
            2 => Some(&queries[(q + 2) % n]),
            _ => None,
        };
        let ids = |copy: bool| -> Vec<_> {
            (0..n)
                .map(|q| [Some(&queries[q]), result(q, copy)])
                .collect()
        };
        let own = shown_of(&ids(false));
        let copied = shown_of(&ids(true));
        assert_eq!(own, copied, "form {kinds:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
/// Probe sv.sh of line DBID item s7wk-a11 (2026-12-05, NCBI BLAST+ 2.17.0 blast_formatter of the
/// archives of s_v4 and n_v4, rc 0): the Seq-align of an unversioned subject record carries
/// `gb|LOCUSV|`, which no `-subject` Bioseq holds itself; the scope takes the highest version of
/// those it finds weakly, an equal copy of it being one Bioseq. Two trees, or two Bioseqs of one
/// handle with other letters, stay several.
#[test]
fn a_subject_id_without_a_version_finds_the_highest_version() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    use crate::seqid::parse::seq_id_from_text;
    let seq = |id: &str, letters: &str| {
        format!(
            "seq {{ id {{ {id} }}, inst {{ repr raw, mol aa, length {}, seq-data ncbieaa \
             \"{letters}\" }} }}",
            letters.len()
        )
    };
    let text_id =
        |kind: &str, version: u32| format!("{kind} {{ accession \"LOCUSV\", version {version} }}");
    let seqs = [
        seq(&text_id("genbank", 1), "MKVL"),
        seq(&text_id("genbank", 3), "MKVA"),
        seq(&text_id("genbank", 2), "MKVC"),
        seq(&text_id("genbank", 3), "MKVA"),
        seq(&text_id("tpg", 4), "MKVD"),
        seq(&text_id("embl", 2), "MKVE"),
    ];
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let bioseqs: Vec<Bioseq<'_>> = (0..seqs.len())
        .map(|n| {
            let item = set.field(member::bioseq_set::SEQ_SET).item(n).unwrap();
            Bioseq::of(item.choice().1)
        })
        .collect();
    let id = |text: &str| {
        seq_id_from_text(
            text.as_bytes(),
            crate::seqid::accguide::parse_flags::ANY_RAW,
            &mut |_| {},
        )
        .unwrap()
    };
    let ranks = HandleRanks::default();
    let finds = |subjects: &[Bioseq<'_>], text: &str| {
        let id = id(text);
        subject_finds(
            &scope_index(subjects, OwnKeys::of),
            None,
            (subjects, TiedSubjects::FirstAdded),
            &OwnKeys::of(&id),
            &id,
            NameBlockers::Unknown,
            || &ranks,
        )
    };
    // v1, v3, v2 and the copy of v3: v3.
    assert_eq!(finds(&bioseqs[..4], "gb|LOCUSV|"), Ok(Some(Finds::One(1))));
    assert_eq!(
        finds(&bioseqs[..4], "gb|LOCUSV.2|"),
        Ok(Some(Finds::One(2)))
    );
    // The copy of v3 is the Bioseq v3 again (`repeated_bioseq`): its own key finds v3 alone.
    assert_eq!(
        finds(&bioseqs[..4], "gb|LOCUSV.3|"),
        Ok(Some(Finds::One(1)))
    );
    // tpg v4 is another tree: the order of the handles decides.
    assert_eq!(finds(&bioseqs[..5], "gb|LOCUSV|"), Ok(Some(Finds::Several)));
    // GenBank v2 and EMBL v2 with other letters: neither is the better.
    let other = [bioseqs[0], bioseqs[2], bioseqs[5]];
    assert_eq!(finds(&other, "gb|LOCUSV|"), Ok(Some(Finds::Several)));
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:240-250, 1389-1431
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:920-939
/// Review 3 M-3 of line RG-F3 item WKF-L3 (cells `La3`, `La4`, NCBI BLAST+ 2.17.0 rc 0, each
/// twice): of two `-subject` Bioseqs that are not equal and hold a Seq-id, NCBI's scope takes the
/// first added, among all of them and among those found before in either order
/// (`SubjectScope`); where later ones have no title descriptor, `SubjectMiss::UntitledTie`
/// of the first with those (cell `T1`: NCBI's warning about the later one where it makes that
/// one's title), not where the first has none.
#[test]
fn two_subjects_of_one_id_give_the_first_added() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    use crate::seqid::parse::seq_id_from_text;
    let gb = |n: u32| format!("genbank {{ accession \"AB00000{n}\", version 1 }}");
    let seq = |ids: String, title: &str| {
        format!(
            "seq {{ id {{ {ids} }}, descr {{ {title} }}, inst {{ repr raw, mol aa, length 4, \
             seq-data ncbieaa \"MKVL\" }} }}"
        )
    };
    let seqs = [
        seq(
            format!("{}, other {{ accession \"XP_000001\", version 1 }}", gb(1)),
            "title \"s0\"",
        ),
        seq(format!("{}, {}", gb(2), gb(1)), "title \"s1\""),
        seq(format!("{}, {}", gb(2), gb(1)), "comment \"no title\""),
    ];
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let item = |n: usize| {
        Bioseq::of(
            set.field(member::bioseq_set::SEQ_SET)
                .item(n)
                .unwrap()
                .choice()
                .1,
        )
    };
    let id = seq_id_from_text(
        b"gb|AB000001.1|",
        crate::seqid::accguide::parse_flags::ANY_RAW,
        &mut |_| {},
    )
    .unwrap();
    let ranks = HandleRanks::default();
    let finds = |subjects: &[Bioseq<'_>], found: Option<&[usize]>| {
        // Those found before, in the order found (`SubjectScope::find`), or every one.
        let (index, among) = match found {
            Some(found) => {
                let mut index = ScopeIndex::default();
                let mut among = vec![false; subjects.len()];
                for &at in found {
                    among[at] = true;
                    for id in subjects[at].ids() {
                        index.add(at, id);
                    }
                }
                (index, Some(among))
            }
            None => (scope_index(subjects, OwnKeys::of), None),
        };
        let among = among.as_deref();
        let own = OwnKeys::of(&id);
        subject_finds(
            &index,
            among,
            (subjects, TiedSubjects::FirstAdded),
            &own,
            &id,
            NameBlockers::Unknown,
            || &ranks,
        )
    };
    let one = |at| Ok(Some(Finds::One(at)));
    let (s0, s1, untitled) = (item(0), item(1), item(2));
    assert_eq!(finds(&[s0, s1], None), one(0));
    assert_eq!(finds(&[s1, s0], None), one(0));
    // Found before: the first added, whichever was found first (`La4`).
    assert_eq!(finds(&[s0, s1], Some(&[1, 0])), one(0));
    assert_eq!(finds(&[s0, s1], Some(&[0, 1])), one(0));
    assert_eq!(finds(&[s0, s1], Some(&[1])), one(1));
    // A later holder without a title descriptor is noted; a first one without it is taken.
    let tie = || {
        Err(SubjectMiss::UntitledTie {
            first: 0,
            untitled: vec![1],
        })
    };
    assert_eq!(finds(&[s0, untitled], None), tie());
    assert_eq!(finds(&[s0, untitled], Some(&[1, 0])), tie());
    assert_eq!(finds(&[s0, s1, untitled], None), {
        Err(SubjectMiss::UntitledTie {
            first: 0,
            untitled: vec![2],
        })
    });
    assert_eq!(finds(&[untitled, s0], None), one(0));
    assert_eq!(tie().or_else(SubjectMiss::taken), one(0));
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1437-1468
/// Review 9 H-1 of line RG-F3 item WKF-L3 (cell `own_l`, NCBI BLAST+ 2.17.0 rc 0 at `-outfmt` 0, 6
/// and 15): the only `-subject` Bioseq with the own key of a Seq-id may hold another handle of
/// that key (`gb|A|NAMEY` for `gb|A|`). It is then one of the handles that the Seq-id matches
/// weakly, of which a version is better than none; a general tag below 0 matches no other form.
#[test]
fn the_only_holder_of_a_subject_ids_key_is_not_taken_before_a_better_match() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::model::Dbtag;
    use crate::seqid::parse::seq_id_from_text;
    let seqs = [
        "genbank { name \"NAMEY\", accession \"AB000021\" }",
        "genbank { accession \"AB000021\", version 1 }",
        "general { db \"XDB\", tag id -5 }",
    ]
    .map(|id| {
        format!(
            "seq {{ id {{ {id} }}, descr {{ title \"s\" }}, inst {{ repr raw, mol aa, \
             length 4, seq-data ncbieaa \"MKVL\" }} }}"
        )
    });
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let item = |n: usize| {
        let item = set.field(member::bioseq_set::SEQ_SET).item(n).unwrap();
        Bioseq::of(item.choice().1)
    };
    let ranks = HandleRanks::default();
    let finds = |subjects: &[usize], id: &ParsedSeqId| {
        let bioseqs: Vec<Bioseq<'_>> = subjects.iter().map(|&at| item(at)).collect();
        subject_finds(
            &scope_index(&bioseqs, OwnKeys::of),
            None,
            (&bioseqs, TiedSubjects::FirstAdded),
            &OwnKeys::of(id),
            id,
            NameBlockers::Unknown,
            || &ranks,
        )
    };
    let one = |at| Ok(Some(Finds::One(at)));
    let id =
        |text: &str| seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).unwrap();
    let bare = id("gb|AB000021|");
    assert_eq!(finds(&[0, 1], &bare), one(1));
    assert_eq!(finds(&[1, 0], &bare), one(0));
    // No better match; the Bioseq that holds the id's own handle.
    assert_eq!(finds(&[0], &bare), one(0));
    assert_eq!(finds(&[0, 1], &id("gb|AB000021|NAMEY")), one(0));
    let general = |tag: ObjectId| {
        ParsedSeqId::General(Dbtag {
            db: b"XDB".to_vec(),
            tag,
        })
    };
    assert_eq!(finds(&[0, 2], &general(ObjectId::Id(-5))), one(1));
    let text = general(ObjectId::Str(b"-5".to_vec()));
    assert_eq!(finds(&[0, 2], &text), Ok(None));
}

// NCBI reference (598d8ae6): c++/src/objmgr/priority.cpp:155-168
/// Decision D110-2 of line RG-F3 item WKF-L3: of `-subject` Bioseqs that are not equal and hold a
/// Seq-id, object 1's scope finds the first added; that of an object 2..N, whose order is that of
/// memory addresses, the first added only where nothing tells them apart but their annotations,
/// else several: another second Seq-id, which no report shows, decides what a later lookup finds
/// (decision D111-1; review 9 M-2, cells `c3l` and `c3lb`, whose output at NCBI changes with the
/// allocator's settings).
#[test]
fn a_later_objects_tie_is_the_first_added_only_where_a_report_shows_the_same() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    use crate::seqid::parse::seq_id_from_text;
    let annotated = |second: &str, descr: &str, letters: &str, annot: &str| {
        format!(
            "seq {{ id {{ genbank {{ accession \"AB000001\", version 1 }}{second} }}, \
             descr {{ {descr} }}, inst {{ repr raw, mol aa, length {}, \
             seq-data ncbieaa \"{letters}\" }}{annot} }}",
            letters.len()
        )
    };
    let seq = |second: &str, descr: &str, letters: &str| annotated(second, descr, letters, "");
    let annot =
        ", annot { { data ftable { { data comment NULL, location whole local str \"b\" } } } }";
    let title = "title \"s\"";
    let seqs = [
        seq("", title, "MKVL"),
        seq(", local str \"b\"", title, "MKVL"),
        seq("", "title \"t\"", "MKVL"),
        seq("", title, "MKVLA"),
        seq("", title, "MKVA"),
        seq(", gi 7", title, "MKVL"),
        seq("", "comment \"no title\"", "MKVL"),
        annotated("", title, "MKVL", annot),
        annotated("", "comment \"no title\"", "MKVL", annot),
        seq(", local str \"b\", local str \"c\"", title, "MKVL"),
        seq(", local str \"c\", local str \"b\"", title, "MKVL"),
    ];
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let item = |n: usize| {
        let item = set.field(member::bioseq_set::SEQ_SET).item(n).unwrap();
        Bioseq::of(item.choice().1)
    };
    let id = seq_id_from_text(
        b"gb|AB000001.1|",
        crate::seqid::accguide::parse_flags::ANY_RAW,
        &mut |_| {},
    )
    .unwrap();
    let ranks = HandleRanks::default();
    let finds = |subjects: &[usize], tied: TiedSubjects| {
        let bioseqs: Vec<Bioseq<'_>> = subjects.iter().map(|&at| item(at)).collect();
        subject_finds(
            &scope_index(&bioseqs, OwnKeys::of),
            None,
            (&bioseqs, tied),
            &OwnKeys::of(&id),
            &id,
            NameBlockers::Unknown,
            || &ranks,
        )
    };
    let one = || Ok(Some(Finds::One(0)));
    let untitled = || {
        Err(SubjectMiss::UntitledTie {
            first: 0,
            untitled: vec![1],
        })
    };
    // Another second Seq-id, title, length, letter or GI, or no title descriptor.
    for other in 1..=6 {
        let tie = [0, other];
        let first = if other == 6 { untitled() } else { one() };
        assert_eq!(finds(&tie, TiedSubjects::FirstAdded), first, "{other}");
        let several = Ok(Some(Finds::Several));
        assert_eq!(finds(&tie, TiedSubjects::ByAddress), several, "{other}");
        // One that differs among others that do not.
        let three = [0, 7, other];
        assert_eq!(finds(&three, TiedSubjects::ByAddress), several, "{other}");
    }
    // The same Seq-ids in another order.
    assert_eq!(finds(&[9, 10], TiedSubjects::FirstAdded), one());
    let several = Ok(Some(Finds::Several));
    assert_eq!(finds(&[9, 10], TiedSubjects::ByAddress), several);
    // Other annotations alone; the first added again (an equal Bioseq is no tie).
    for tied in [TiedSubjects::FirstAdded, TiedSubjects::ByAddress] {
        assert_eq!(finds(&[0, 7], tied), one());
        assert_eq!(finds(&[7, 0], tied), one());
        assert_eq!(finds(&[2, 2], tied), one());
        assert_eq!(finds(&[6, 8], tied), untitled());
    }
    // `-outfmt 11` writes the annotations too: only equal Bioseqs are written alike (review 9 M-3,
    // cells `c11l` and `c11m`).
    for tie in [[0, 7], [7, 0], [0, 1], [0, 4], [6, 8]] {
        assert_eq!(finds(&tie, TiedSubjects::ByAddressWhole), several);
    }
    assert_eq!(finds(&[2, 2], TiedSubjects::ByAddressWhole), one());
    // The run's first object, then the one after it.
    let loaders = LoaderRun::default();
    loaders.next_object();
    let tied = || {
        [
            TiedSubjects::of_object(&loaders),
            TiedSubjects::of_archive(&loaders),
        ]
    };
    assert_eq!(tied(), [TiedSubjects::FirstAdded; 2]);
    loaders.next_object();
    assert_eq!(
        tied(),
        [TiedSubjects::ByAddress, TiedSubjects::ByAddressWhole]
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:659-698
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Textseq_id.cpp:178-225
/// Review 4 M-j and review 6 M-r of line RG-F3 item WKF-L3 (cells `N1` to `N3`, `N2t`, `N3t`,
/// `M11a`, `M11b`, `Pa`, NCBI BLAST+ 2.17.0 rc 0, each twice): where `-subject` Bioseqs that are
/// not equal hold one own key of a Seq-id, the data source takes the first added holder of the
/// id's own handle, the holders by another handle aside (another name of an accession.version,
/// `id 7` beside `str "7"`); ids of other accessions stay one each. Which Bioseq a later handle
/// of the family finds is the object's scope's (`SubjectScope`): the answer kept for its handle,
/// else among the Bioseqs that its earlier lookups found, then by the data source, where in a
/// run of query Bioseqs the query data source answers first (`ScopeHeld::queries_hold`).
#[test]
fn a_later_handle_of_a_family_finds_the_bioseq_found_before() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let gb = |acc: &str, name: &str| {
        let name = if name.is_empty() {
            String::new()
        } else {
            format!("name \"{name}\", ")
        };
        format!("genbank {{ {name}accession \"{acc}\", version 1 }}")
    };
    let seq = |ids: String, descr: &str| {
        format!(
            "seq {{ id {{ {ids} }}, descr {{ {descr} }}, inst {{ repr raw, mol aa, length 4, \
             seq-data ncbieaa \"MKVL\" }} }}"
        )
    };
    let seqs = [
        seq(gb("AB000001", ""), "title \"s1\""),
        seq(gb("AB000001", "NAMEX"), "comment \"no title\""),
        seq(gb("AB000002", ""), "comment \"no title\""),
        seq(gb("AB000001", "NAMEX"), "title \"s3\""),
        seq("local id 7".to_string(), "title \"s4\""),
        seq("local str \"7\"".to_string(), "comment \"no title\""),
        seq(
            format!("{}, {}", gb("AB000001", "NAMEX"), gb("AB000001", "")),
            "title \"s6\"",
        ),
        seq(
            format!("{}, {}", gb("AB000001", ""), gb("AB000002", "")),
            "title \"s7\"",
        ),
    ];
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let item = |n: usize| {
        Bioseq::of(
            set.field(member::bioseq_set::SEQ_SET)
                .item(n)
                .unwrap()
                .choice()
                .1,
        )
    };
    let ranks = HandleRanks::default();
    // The data source's lookup of the first id of the Bioseq `of` among `subjects`.
    let finds = |subjects: &[usize], of: usize| {
        let bioseqs: Vec<Bioseq<'_>> = subjects.iter().map(|&at| item(at)).collect();
        let id = item(of).ids().next().unwrap().clone();
        subject_finds(
            &scope_index(&bioseqs, OwnKeys::of),
            None,
            (&bioseqs, TiedSubjects::FirstAdded),
            &OwnKeys::of(&id),
            &id,
            NameBlockers::Unknown,
            || &ranks,
        )
    };
    let one = |at| Ok(Some(Finds::One(at)));
    // `N1c`: another accession.
    assert_eq!(finds(&[0, 2], 0), one(0));
    assert_eq!(finds(&[0, 2], 2), one(1));
    // Two holders of the handle alone: the first added (`La3`), a later untitled one noted.
    assert_eq!(finds(&[1, 3], 1), one(0));
    assert_eq!(
        finds(&[3, 1], 1),
        Err(SubjectMiss::UntitledTie {
            first: 0,
            untitled: vec![1],
        })
    );
    // Both hold `gb|AB000001.1|`, one beside another accession.
    assert_eq!(finds(&[0, 7], 0), one(0));
    assert_eq!(finds(&[7, 0], 0), one(0));
    // `N1` to `N3`, `M11a` to `M11c`, `Lo_m1`: the first added holder of the id's own handle,
    // the holders by another handle aside, whichever is looked up or added first.
    assert_eq!(finds(&[0, 1], 0), one(0));
    assert_eq!(finds(&[0, 1], 1), one(1));
    assert_eq!(finds(&[1, 0], 0), one(1));
    assert_eq!(finds(&[0, 1, 3], 1), one(1));
    assert_eq!(finds(&[1, 3], 1), one(0));
    assert_eq!(finds(&[4, 5], 4), one(0));
    assert_eq!(finds(&[4, 5], 5), one(1));
    assert_eq!(finds(&[0, 6], 0), one(0));
    assert_eq!(finds(&[6, 0], 0), one(0));

    // The object's scope (`Pa`: `gb|AB000001.1|`, then `gb|AB000004.1|` and `gb|AB000001.1|`,
    // then `gb|AB000003.1|`; the rows look `gb|AB000004.1|` up, then `gb|AB000001.1|`).
    let pa = [
        seq(gb("AB000001", ""), "title \"s1\""),
        seq(
            format!("{}, {}", gb("AB000004", ""), gb("AB000001", "")),
            "title \"s2\"",
        ),
        seq(gb("AB000003", ""), "title \"s3\""),
    ];
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", pa.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let subjects: Vec<Bioseq<'_>> = (0..3)
        .map(|n| {
            Bioseq::of(
                set.field(member::bioseq_set::SEQ_SET)
                    .item(n)
                    .unwrap()
                    .choice()
                    .1,
            )
        })
        .collect();
    let (s1, s2) = (
        subjects[0].ids().next().unwrap(),
        subjects[1].ids().next().unwrap(),
    );
    let held = ScopeHeld {
        subjects: &subjects,
        queries: &[],
        queries_hold: None,
        deflines: &RefCell::default(),
    };
    let scope = || {
        let index = scope_index(&subjects, OwnKeys::of);
        SubjectScope::with_handles(None, (index, Handles::default()), subjects.len(), None)
    };
    // Without the prefetch (`Pa_6p0`, `Pa_6p1`): the later row finds the Bioseq found before.
    let mut rows = scope();
    assert_eq!(rows.find(held, s2), one(1));
    assert_eq!(rows.find(held, s1), one(1));
    // With it (`Pa_6`): each family's first resolved by the data source, then kept.
    let mut prefetched = scope();
    assert!(!prefetched.find_by_source(held, s2));
    assert!(!prefetched.find_by_source(held, s1));
    assert_eq!(prefetched.find(held, s2), one(1));
    assert_eq!(prefetched.find(held, s1), one(0));
    // A run of query Bioseqs: an id that the query data source holds binds no `-subject` Bioseq
    // (none kept, none found before), so a later id of its family goes to the data source.
    let s4 = |_: &IdEntry, id: &ParsedSeqId, _: NameBlockers<'_>| {
        std::ptr::eq(id, s2).then_some(Finds::One(0))
    };
    let queried = ScopeHeld {
        queries_hold: Some(&s4),
        ..held
    };
    let mut gated = scope();
    assert_eq!(gated.find_after_queries(queried, s2), Err(Finds::One(0)));
    assert_eq!(gated.find_after_queries(queried, s1), Ok(one(0)));
    assert_eq!(
        gated.lookup(held, &gated.id_entry(s2), s2, NameBlockers::Unknown),
        one(1)
    );
}

/// Review 19 H-2 of line RG-F3 item WKF-L3 (cells `r19_x5_c` and `r19_x5_d`): the XML and JSON
/// reports look up the first subject id of a hit, and those of its other Seq-aligns only where the
/// lookup of the query's id found a Bioseq: `gb|ABCDE1.1|NAMEX` then takes the handle's family.
#[test]
fn a_query_without_a_bioseq_leaves_the_later_subject_ids_of_a_hit_unasked() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let ids = [
        "genbank { accession \"ABCDE1\" }",
        "genbank { name \"NAMEX\", accession \"ABCDE1\", version 1 }",
        "genbank { accession \"ABCDE1\", version 1 }",
    ];
    let seqs = ids.map(|id| {
        format!(
            "seq {{ id {{ {id} }}, descr {{ title \"t\" }}, inst {{ repr raw, mol aa, length 3, \
             seq-data ncbieaa \"MKV\" }} }}"
        )
    });
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value).field(member::bioseq_set::SEQ_SET);
    let subjects = [0, 1, 2].map(|n| Bioseq::of(set.item(n).unwrap().choice().1));
    let [bare, named, last] = [0, 1, 2].map(|n: usize| subjects[n].ids().next().unwrap());
    let query = ParsedSeqId::Local(ObjectId::Str(b"q9".to_vec()));
    let holds = |_: &IdEntry, id: &ParsedSeqId, _: NameBlockers<'_>| {
        std::ptr::eq(id, &query).then_some(Finds::One(0))
    };
    for (held_query, found) in [(false, 2), (true, 1)] {
        let held = ScopeHeld {
            subjects: &subjects,
            queries: &[],
            queries_hold: if held_query { Some(&holds) } else { None },
            deflines: &RefCell::default(),
        };
        let index = scope_index(&subjects, OwnKeys::of);
        let mut scope =
            SubjectScope::with_handles(None, (index, Handles::default()), subjects.len(), None);
        let rows = [bare, named, last].map(|subject| Some([(None, &query), (None, subject)]));
        assert!(scope.hit_rows(held, rows.into_iter()));
        assert_eq!(
            scope.find_after_queries(held, last),
            Ok(Ok(Some(Finds::One(found)))),
            "a query Bioseq: {held_query}"
        );
        // A Seq-align that does not read ends the lookups.
        assert!(!scope.hit_rows(held, [None].into_iter()));
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498, 1588
/// Review 9 M-10 of line RG-F3 item WKF-L3 (cells `f_l83_32_min` and `m10b`, NCBI BLAST+ 2.17.0
/// rc 0, each twice): a description line looks its hit's subject id up, then the display id of
/// the Bioseq found (`SubjectScope::line_lookups`), and the object notes a line whose second
/// lookup gives another Bioseq (`shows_other`): an earlier `-subject` Bioseq that the display id
/// was bound to before, or a query Bioseq. None is noted where the display id is the id looked up
/// or where it finds the Bioseq that the first lookup found.
#[test]
fn a_description_line_looks_its_title_up_by_the_display_id() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let gb = |acc: &str| format!("genbank {{ accession \"{acc}\", version 1 }}");
    let seq = |ids: &[&str], title: &str| {
        let ids: Vec<String> = ids.iter().map(|acc| gb(acc)).collect();
        format!(
            "seq {{ id {{ {} }}, descr {{ title \"{title}\" }}, inst {{ repr raw, mol aa, \
             length 4, seq-data ncbieaa \"MKVL\" }} }}",
            ids.join(", ")
        )
    };
    let seqs = [
        seq(&["AB000051"], "S0"),
        seq(&["AB000051", "AB000021"], "S1"),
        seq(&["AB000051"], "own A"),
    ];
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let item = |n: usize| {
        let item = set.field(member::bioseq_set::SEQ_SET).item(n).unwrap();
        Bioseq::of(item.choice().1)
    };
    let subjects = [item(0), item(1)];
    let queries = [QueryEntry::new(item(2), true)];
    let ids: Vec<&ParsedSeqId> = subjects[1].ids().collect();
    let (best, other) = (ids[0], ids[1]);
    let held = ScopeHeld {
        subjects: &subjects,
        queries: &queries,
        queries_hold: None,
        deflines: &RefCell::default(),
    };
    let scope = || {
        let index = scope_index(&subjects, OwnKeys::of);
        SubjectScope::with_handles(None, (index, Handles::default()), subjects.len(), None)
    };
    let one = |at| Ok(Some(Finds::One(at)));
    // The Bioseqs have no definition lines of their own, so nothing is read of the hit's
    // Seq-align.
    let align = format!(
        "Seq-align ::= {{ type partial, dim 2, segs denseg {{ dim 2, numseg 1, ids {{ {}, {} }}, \
         starts {{ 0, 0 }}, lens {{ 4 }} }} }}",
        gb("AB000090"),
        gb("AB000021")
    );
    let (align, posts) = read_document(align.as_bytes(), named::SEQ_ALIGN, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    let align = align.unwrap();
    let set = [V::new(named::SEQ_ALIGN, &align)];
    let align = &read_set(&set, false)[0];

    // `f_l83_32_min`: a lookup before (a location's) has bound the display id to S0; the hit on
    // S1 by its other id shows S0's title.
    let mut bound = scope();
    assert_eq!(bound.find(held, best), one(0));
    bound.line_lookups(held, other, align);
    assert!(bound.shows_other);
    assert_eq!(bound.find(held, best), one(0));
    assert_eq!(bound.find(held, other), one(1));
    // The same hit alone: the display id finds the Bioseq found before, S1, and is bound to it.
    let mut alone = scope();
    alone.line_lookups(held, other, align);
    assert!(!alone.shows_other);
    let entry = alone.id_entry(best);
    assert!(alone.keeps(&entry));
    assert_eq!(alone.find(held, best), one(1));
    // A hit by its best id: the one lookup.
    let mut by_best = scope();
    by_best.line_lookups(held, best, align);
    assert!(!by_best.shows_other);
    assert_eq!(by_best.find(held, best), one(0));
    // `m10b`: the display id is a query Bioseq's, whose data source answers first.
    let holds =
        |_: &IdEntry, id: &ParsedSeqId, _: NameBlockers<'_>| (id == best).then_some(Finds::One(0));
    let queried = ScopeHeld {
        queries_hold: Some(&holds),
        ..held
    };
    let mut self_hit = scope();
    self_hit.line_lookups(queried, other, align);
    assert!(self_hit.shows_other);
    assert_eq!(
        self_hit.find_after_queries(queried, best),
        Err(Finds::One(0))
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 459-498, 1518-1545
/// Line RG-F3 item WKF-L3, probe `m121` part B (rows `wkfl3_Liq_0`, `wkfl3_Lih_0` and
/// `wkfl3_Lio_0n`, NCBI BLAST+ 2.17.0 rc 0, each eight times): the second lookup of a description
/// line is that of the Seq-id of the definition line that it shows ([`line_id`]), where the Bioseq
/// found has lines of its own, not of the Bioseq's own id. S1 is `gb|ABCDE1.1|`, a line of it has
/// the id `emb|ABCDE1.1|` that S2 holds: two handles, as the accession does not pack.
#[test]
fn a_description_line_looks_its_title_up_by_the_id_of_the_bioseqs_own_line() {
    use crate::report::hit_sort::ReportSort;
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named, Value};
    const GB: &str = "genbank { accession \"ABCDE1\", version 1 }";
    const EMB: &str = "embl { accession \"ABCDE1\", version 1 }";
    // `Blast-def-line-set`s in BER, as the archives hold them, each title "TITLE one": a line of
    // the id EMB; the lines (gi 5, GB) and (gi 7, EMB).
    const ONE_LINE: &str = "\
        30803080A0801A095449544C45206F6E650000A1803080A5803080A1801A064142434445310000A3\
        800201010000000000000000000000000000";
    const TWO_LINES: &str = "\
        30803080A0801A095449544C45206F6E650000A1803080AB800201050000A4803080A1801A064142\
        434445310000A3800201010000000000000000000000003080A0801A095449544C45206F6E650000\
        A1803080AB800201070000A5803080A1801A064142434445310000A3800201010000000000000000\
        000000000000";
    let subjects_of = |lines: Option<&str>| -> Value {
        let own = lines.map_or_else(String::new, |hex| {
            format!(
                "user {{ type str \"ASN1_BlastDefLine\", data {{ {{ label str \
                 \"ASN1_BlastDefLine\", num 1, data oss {{ '{hex}'H }} }} }} }}, "
            )
        });
        let seq = |id: &str, own: &str, title: &str| {
            format!(
                "seq {{ id {{ {id} }}, descr {{ {own}title \"{title}\" }}, inst {{ repr raw, mol \
                 aa, length 4, seq-data ncbieaa \"MKVL\" }} }}"
            )
        };
        let text = format!(
            "Bioseq-set ::= {{ seq-set {{ {}, {} }} }}",
            seq(GB, &own, "TITLE one"),
            seq(EMB, "", "TITLE embl")
        );
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
        assert!(posts.is_empty(), "{posts:?}");
        value.unwrap()
    };
    fn two(set: V<'_>) -> Vec<Bioseq<'_>> {
        let item = |n| set.field(member::bioseq_set::SEQ_SET).item(n).unwrap();
        (0..2).map(|n| Bioseq::of(item(n).choice().1)).collect()
    }
    // A hit on S1 by its own id, with a "use this seqid" list where `list` names one, and with the
    // score that has the description table read it (`seq_hspnum`) where `numbered`.
    let hit = |list: Option<&str>, numbered: bool| -> Value {
        let score = if numbered {
            "score { { id str \"seq_hspnum\", value int 1 } }, "
        } else {
            ""
        };
        let ext = list.map_or_else(String::new, |gi| {
            format!(
                ", ext {{ {{ type str \"use_this_seqid\", data {{ {{ label str \"SEQIDS\", data \
                 strs {{ \"{gi}\" }} }} }} }} }}"
            )
        });
        let text = format!(
            "Seq-align ::= {{ type partial, dim 2, {score}segs denseg {{ dim 2, numseg 1, ids {{ \
             local str \"q1\", {GB} }}, starts {{ 0, 0 }}, lens {{ 4 }} }}{ext} }}"
        );
        let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.unwrap()
    };
    let one = |at| Ok(Some(Finds::One(at)));
    // The lines of S1, the hit's list, whether the table reads it, and whether the description
    // line shows S2's title.
    let cells = [
        (None, None, false, false),                    // g_no
        (Some(ONE_LINE), None, false, true),           // h_q_aft
        (Some(TWO_LINES), None, false, false),         // g_list_none
        (Some(TWO_LINES), Some("gi:7"), false, false), // g_list_emb
        (Some(TWO_LINES), Some("gi:7"), true, true),   // p_hits_n, query 2
        (Some(TWO_LINES), Some("gi:5"), true, false),  // p_hits_n, query 3
    ];
    for (lines, list, numbered, shows_s2) in cells {
        let cell = (lines.map(str::len), list, numbered);
        let (value, align) = (subjects_of(lines), hit(list, numbered));
        let subjects = two(V::new(named::BIOSEQ_SET, &value));
        let set = [V::new(named::SEQ_ALIGN, &align)];
        let aligns = read_set(&set, false);
        let held = ScopeHeld {
            subjects: &subjects,
            queries: &[],
            queries_hold: None,
            deflines: &RefCell::default(),
        };
        let gb = aligns[0].seq_id(1).expect("a subject id");
        let emb = subjects[1].ids().next().expect("an id");
        let scope = || {
            let index = scope_index(&subjects, OwnKeys::of);
            SubjectScope::with_handles(None, (index, Handles::default()), subjects.len(), None)
        };
        let look = |scope: &mut SubjectScope| {
            scope.line_lookups(held, gb, &aligns[0]);
        };
        // After the prefetch, which finds each Bioseq by its own id.
        let prefetched = || {
            let mut scope = scope();
            assert!(!scope.find_by_source(held, emb));
            assert!(!scope.find_by_source(held, gb));
            assert_eq!(scope.find(held, gb), one(0));
            assert_eq!(scope.find(held, emb), one(1));
            scope
        };
        let mut by_line = prefetched();
        look(&mut by_line);
        assert_eq!(by_line.shows_other, shows_s2, "{cell:?}");
        // The report's own walk of the result set.
        let mut by_set = prefetched();
        let order = super::super::pairwise::ReportOrder {
            ungapped: false,
            sort: ReportSort {
                hits: None,
                hsps: None,
            },
            tblastx: false,
        };
        by_set.pairwise_rows(held, &set, order, (500, 250));
        assert_eq!(by_set.shows_other, shows_s2, "{cell:?}");
        // Without a prefetch the id of the line finds S1, found just before, and stays bound to it
        // (`h_q1_aft`): only a line of that id looks it up.
        let mut unprefetched = scope();
        look(&mut unprefetched);
        assert!(!unprefetched.shows_other, "{cell:?}");
        let entry = unprefetched.id_entry(emb);
        assert_eq!(unprefetched.keeps(&entry), shows_s2, "{cell:?}");
        if shows_s2 {
            assert_eq!(unprefetched.find(held, emb), one(0));
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1788-1800, 3138-3205
/// Review 18 H-2 of line RG-F3 item WKF-L3 (cells `r18_z2` and `r18_z5`, NCBI BLAST+ 2.17.0 rc 0,
/// each twice): the title made of a `-subject` Bioseq without one is a risk where the object looks
/// up, before or after it, a Seq-id that the title binds and that gives another Bioseq
/// (`SubjectScope::titles_bind`), not of a Bioseq with a title; the object is refused only where
/// one of its subject ids names several Bioseqs alike, or its hits are joined by ids otherwise than
/// by the Bioseqs found (`ScopeBioseqs::finds_alike`). The lookups are the prefetch's, each by the
/// data source; without it the second one gives the untitled Bioseq by itself, with a title too
/// (cells `a135_ub` and `a135_tb`, NCBI BLAST+ 2.17.0 rc 0, `-outfmt 6`), so the title binds
/// nothing else.
#[test]
fn a_title_that_binds_another_bioseqs_id_is_refused() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    use crate::seqid::parse::seq_id_from_text;
    let read = |ids: &str, title: &str| {
        let text = format!(
            "Bioseq ::= {{ id {{ {ids} }}, descr {{ title \"{title}\" }}, inst {{ repr raw, mol aa, \
             length 4, seq-data ncbieaa \"MKVL\" }} }}"
        );
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.expect("a Bioseq")
    };
    let id = |text: &str| {
        let flags = crate::seqid::accguide::parse_flags::ANY_RAW;
        seq_id_from_text(text.as_bytes(), flags, &mut |_| {}).unwrap()
    };
    // The words of the risk of the lookups `lookups` (the prefetch's or not), each with the title
    // of the Bioseq found, and whether the object is refused where a pairwise report, `sorted` or
    // not, shows them as one query's hits; the Bioseqs are `own` and `other` (ids, title).
    let judge_of =
        |prefetch: bool, own: (&str, &str), other: (&str, &str), lookups: &[&str], sorted: bool| {
            let values = [read(own.0, own.1), read(other.0, other.1)];
            let subjects: Vec<Bioseq<'_>> = (values.iter())
                .map(|value| Bioseq::of(V::new(named::BIOSEQ, value)))
                .collect();
            let deflines = RefCell::default();
            let held = ScopeHeld {
                subjects: &subjects,
                queries: &[],
                queries_hold: None,
                deflines: &deflines,
            };
            let mut scope = SubjectScope::new(None, &subjects, &[], Handles::default());
            for lookup in lookups {
                let missed = if prefetch {
                    scope.find_by_source(held, &id(lookup))
                } else {
                    matches!(scope.find(held, &id(lookup)), Ok(None))
                };
                assert!(!missed, "{lookup}");
            }
            for lookup in lookups {
                scope.hit_title(held, &id(lookup));
            }
            let why = scope.risk_of((&subjects, &[]));
            scope.risk = why.map(|_| TitleRisk {
                why,
                hits: vec![lookups.iter().map(|lookup| id(lookup)).collect()],
                joins: HitJoins::Following { sorted },
            });
            let of = ScopeBioseqs::new(&[], &subjects, &LoaderRun::default(), false);
            // What the Bioseqs' ids alone tell never misses a risk.
            assert!(why.is_none() || of.binds_possible(), "{why:?}");
            assert!(of.subject_scope.set(Arc::new(scope)).is_ok());
            let refused = of.refused_binds();
            assert!(refused.is_none() || refused == why);
            (why, refused.is_some())
        };
    let judge = |own: (&str, &str), other: (&str, &str), lookups: &[&str], sorted: bool| {
        judge_of(true, own, other, lookups, sorted)
    };
    let judged = |own: (&str, &str), other: (&str, &str), lookups: &[&str]| {
        judge(own, other, lookups, false)
    };
    let versioned = "genbank { accession \"ABCDE7\", version 1 }";
    let (bare, named) = (
        "embl { accession \"abcde7\" }",
        "genbank { name \"NAMEX\", accession \"ABCDE7\" }",
    );
    let (first, second) = ("gb|ABCDE7.1|", "emb|abcde7|");
    let binds = |own: (&str, &str), other: &str, lookups: &[&str]| {
        judged(own, (other, "two"), lookups).0 == Some(UNTITLED_BINDS)
    };
    for title in ["", " .;"] {
        let own = (versioned, title);
        assert!(binds(own, bare, &[first, second]));
        assert!(binds(own, bare, &[second, first]));
        assert!(binds(own, named, &[first, "gb|ABCDE7|NAMEX"]));
        assert!(!binds(own, bare, &[first]));
        // Without the prefetch.
        for (lookups, why) in [
            ([first, second], None),
            ([second, first], Some(UNTITLED_BINDS)),
        ] {
            assert_eq!(judge_of(false, own, (bare, "two"), &lookups, false).0, why);
        }
    }
    let own = (versioned, "");
    // The title of a PDB id is made of the id.
    let pdb = format!("{versioned}, pdb {{ mol \"1ABC\", chain 65 }}");
    assert!(!binds((&pdb, ""), bare, &[first, second]));
    // A title of its own, another version, accession or tree, and a name alone.
    assert!(!binds((versioned, "one"), bare, &[first, second]));
    let packed = |version: &str| format!("genbank {{ accession \"AB000007\"{version} }}");
    let one = packed(", version 1");
    for (other, lookup, is_bound) in [
        (packed(""), "gb|AB000007|", true),
        (packed(", version 2"), "gb|AB000007.2|", false),
        (
            "genbank { accession \"AB000008\" }".into(),
            "gb|AB000008|",
            false,
        ),
        (
            "tpg { accession \"AB000007\" }".into(),
            "tpg|AB000007|",
            false,
        ),
    ] {
        let lookups = ["gb|AB000007.1|", lookup];
        assert_eq!(binds((&one, ""), &other, &lookups), is_bound, "{other}");
    }
    // Two hits in one row of ids that match, and the same Bioseqs found by ids that do not
    // (`r18_z2`): only the second is refused.
    assert_eq!(
        judged(own, (bare, "two"), &[first, second]),
        (Some(UNTITLED_BINDS), false)
    );
    let other = format!("{bare}, general {{ db \"Y\", tag str \"a\" }}");
    let hits = [first, second, "gnl|Y|a"];
    assert_eq!(
        judged(own, (&other, "two"), &hits),
        (Some(UNTITLED_BINDS), false)
    );
    // One Bioseq in two hits, which a sort can join.
    assert!(judge(own, (&other, "two"), &hits, true).1);
    // One Seq-id that both hold.
    let both = format!("{versioned}, local str \"L\"");
    let other = (format!("{bare}, local str \"L\""), "two");
    let other = (other.0.as_str(), other.1);
    assert!(judged((&both, ""), other, &[first, second, "lcl|L"]).1);
    // A PDB id without a release date that another Bioseq holds with one.
    let pdb = "pdb { mol \"1ABC\", chain 65";
    let dated = format!("{pdb}, rel str \"x\" }}, local str \"d\"");
    let undated = format!("{pdb} }}, local str \"u\"");
    let dates = |lookups: &[&str]| judged((&dated, "one"), (&undated, "two"), lookups).0;
    assert_eq!(dates(&["lcl|d", "pdb|1ABC|A"]), Some(PDB_DATED));
    assert_eq!(dates(&["pdb|1ABC|A"]), Some(PDB_DATED));
    assert_eq!(dates(&["lcl|d", "lcl|u"]), None);
}

/// A `Bioseq-set` of protein Bioseqs, each of its Seq-ids and its title (`""`: no descriptor).
fn set_of(bioseqs: &[(&str, &str)]) -> crate::report::serial::asn_types::Value {
    let seq = |&(ids, title): &(&str, &str)| {
        let descr = match title {
            "" => String::new(),
            title => format!("descr {{ title \"{title}\" }}, "),
        };
        format!(
            "seq {{ id {{ {ids} }}, {descr}inst {{ repr raw, mol aa, length 4, seq-data ncbieaa \
             \"MKVL\" }} }}"
        )
    };
    let seqs: Vec<String> = bioseqs.iter().map(seq).collect();
    let text = format!("{{ seq-set {{ {} }} }}", seqs.join(", "));
    value(&text, "Bioseq-set", 0)
}

/// The Bioseqs of [`set_of`]'s value.
fn bioseqs_of(set: &crate::report::serial::asn_types::Value) -> Vec<Bioseq<'_>> {
    let set = V::new(
        crate::report::serial::asn_types::table::named::BIOSEQ_SET,
        set,
    );
    (set.field(member::bioseq_set::SEQ_SET).items())
        .map(|item| Bioseq::of(item.choice().1))
        .collect()
}

/// The Seq-id of its text.
fn text_id(text: &str) -> ParsedSeqId {
    let flags = crate::seqid::accguide::parse_flags::ANY_RAW;
    crate::seqid::parse::seq_id_from_text(text.as_bytes(), flags, &mut |_| {}).unwrap()
}

/// What the lookups of the `-subject` Bioseqs `subjects` read, without queries.
fn held_of<'h, 'r>(
    subjects: &'h [Bioseq<'r>],
    deflines: &'h RefCell<DeflinesHeld<'r>>,
) -> ScopeHeld<'h, 'r> {
    ScopeHeld {
        subjects,
        queries: &[],
        queries_hold: None,
        deflines,
    }
}

/// The plan of an object without Seq-aligns whose rows look up `rows`.
fn no_aligns(rows: RowIds<'_>) -> PrefetchAligns<'_, '_> {
    PrefetchAligns {
        sets: &[],
        alignments: &[],
        held: &[],
        locations: true,
        rows,
        cut: u32::MAX,
        headers: None,
        kept: None,
        query_bioseqs: None,
        table: None,
        numbered: None,
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3134-3205
/// The ids that the title of an untitled `-subject` Bioseq binds for the later objects
/// (`SubjectScope::bind_titled`; cells `r21_wa2`, `r21_wk2`, `r21_wk4` and `r21_wl2`, NCBI BLAST+
/// 2.17.0 rc 0): the form of an accession.version without its name and release, and an id that
/// another `-subject` Bioseq holds and that one of its ids matches in reverse; not an id that no
/// `-subject` Bioseq holds, a name alone, another version, or anything of a titled Bioseq.
#[test]
fn a_title_binds_the_form_without_a_name_and_the_reverse_matches_of_the_subjects() {
    const NAMED: &str = "genbank { name \"NAMEX\", accession \"ABCDE7\", version 1 }";
    const PLAIN: &str = "genbank { accession \"ABCDE7\", version 1 }";
    // Whether the title of the first Bioseq, found by `shown`, binds the id `asked`.
    let binds = |first: (&str, &str), second: &str, shown: &str, asked: &ParsedSeqId| {
        let value = set_of(&[first, (second, "two")]);
        let subjects = bioseqs_of(&value);
        let deflines = RefCell::default();
        let held = held_of(&subjects, &deflines);
        let mut scope = SubjectScope::new(None, &subjects, &[], Handles::default());
        scope.shared = true;
        // A Seq-align names the id asked: LOSAT numbers it before any lookup.
        scope.ids.entry(asked);
        assert!(!scope.find_by_source(held, &text_id(shown)));
        scope.hit_title(held, &text_id(shown));
        let mut kept = KeptAnswers::default();
        kept.keep_titled(&scope, 0);
        let bound = kept.subject(&ScopeHandle::of(asked).unwrap());
        assert!(matches!(bound, None | Some(0)), "{asked:?}");
        bound.is_some()
    };
    let named = (NAMED, "");
    let other = "genbank { accession \"EF000003\", version 1 }";
    let shown = "gb|ABCDE7.1|NAMEX";
    let bare = text_id("gb|ABCDE7.1|");
    assert!(binds(named, other, shown, &text_id(shown)));
    assert!(binds(named, other, shown, &bare));
    assert!(binds(named, PLAIN, shown, &bare));
    assert!(!binds((NAMED, "one"), PLAIN, shown, &bare));
    // Of a release and a name, neither: `sp|P12345.1|` as text has the release.
    let released =
        "swissprot { name \"NM_X\", accession \"P12345\", release \"reviewed\", version 1 }";
    let mut bare = text_id("sp|P12345.1|");
    bare.textseq_mut().unwrap().release = None;
    assert!(binds((released, ""), other, "sp|P12345.1|NM_X", &bare));
    let plain = (PLAIN, "");
    let shown = "gb|ABCDE7.1|";
    for (second, asked, bound) in [
        ("embl { accession \"abcde7\" }", "emb|abcde7|", true),
        (
            "embl { name \"N2\", accession \"ABCDE7\", version 1 }",
            "emb|ABCDE7.1|N2",
            true,
        ),
        (other, "emb|abcde7|", false),
        ("genbank { name \"ABCDE7\" }", "gb||ABCDE7", false),
        (
            "genbank { accession \"ABCDE7\", version 2 }",
            "gb|ABCDE7.2|",
            false,
        ),
        ("tpg { accession \"ABCDE7\" }", "tpg|ABCDE7|", false),
    ] {
        assert_eq!(
            binds(plain, second, shown, &text_id(asked)),
            bound,
            "{asked}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1788-1800
/// A handle whose lookup conflicted before the title in an XML2/JSON object 2..N stays unbound
/// (cell `r21_c9`, NCBI BLAST+ 2.17.0 rc 0); asked after the title it is the title's Bioseq.
#[test]
fn a_title_leaves_a_handle_that_conflicted_before_it() {
    let value = set_of(&[
        ("local str \"x\", local str \"zz\"", ""),
        ("local str \"b\"", "two"),
    ]);
    let subjects = bioseqs_of(&value);
    let deflines = RefCell::default();
    let held = held_of(&subjects, &deflines);
    let (shown, asked) = (text_id("lcl|x"), text_id("lcl|zz"));
    let mut found = KeptAnswers::default();
    found.keep(&ScopeHandle::of(&shown).unwrap(), &Ok(Some(Finds::One(0))));
    for conflicted in [true, false] {
        let mut scope = SubjectScope::new(None, &subjects, &[], Handles::default());
        scope.shared = true;
        scope.seed(&found);
        if conflicted {
            let answer = scope.find(held, &asked);
            assert!(matches!(answer, Err(SubjectMiss::Conflict { .. })));
        }
        scope.hit_title(held, &shown);
        let mut kept = KeptAnswers::default();
        kept.keep_from(&scope, 0);
        let bound = kept.subject(&ScopeHandle::of(&asked).unwrap());
        assert_eq!(bound, (!conflicted).then_some(0));
    }
}

/// `SubjectScope::answer_by_ids` of query locations whose `-subject` Bioseqs hold one more id
/// `lcl|h`, which a lookup of the result set `t` bound (cells `r21_Frba0`, `r21_frab1`,
/// `r21_Grabc1` and `r21_o8`, NCBI BLAST+ 2.17.0 rc 0): it gives, of the Bioseqs of the first `t`
/// locations, the first added, and is refused where that is a pick by address; a location that a
/// hit of an earlier result set bound keeps that turn.
#[test]
fn a_handle_of_several_locations_gives_the_first_added_of_those_found_by_its_turn() {
    const TITLES: [&str; 3] = ["t0", "t1", "t2"];
    let answered = |titles: [&str; 3], order: &[usize], turn: u32, tied: TiedSubjects| {
        let ids = [0, 1, 2].map(|at| format!("local str \"s{at}\", local str \"h\""));
        let seqs: Vec<_> = (ids.iter().map(String::as_str)).zip(titles).collect();
        let value = set_of(&seqs);
        let subjects = bioseqs_of(&value);
        let deflines = RefCell::default();
        let held = held_of(&subjects, &deflines);
        let names: Vec<_> = (order.iter())
            .map(|at| text_id(&format!("lcl|s{at}")))
            .collect();
        let locations: Vec<&ParsedSeqId> = names.iter().collect();
        let mut scope = SubjectScope::new(None, &subjects, &locations, Handles::default());
        scope.tied = tied;
        // What the replay kept: the handle at its turn, and the last location at the first.
        let keep = |scope: &mut SubjectScope, id: &ParsedSeqId, answer: (ScopeAnswer, u32)| {
            let handle = scope.ids.entry(id).handle.unwrap();
            scope.state_mut(handle).resolved = Some(answer);
        };
        let asked = text_id("lcl|h");
        keep(&mut scope, &asked, (Ok(Some(Finds::One(0))), turn));
        let last = names.last().unwrap();
        keep(&mut scope, last, (Ok(Some(Finds::One(0))), 1));
        let answers = scope.answer_by_ids(held, &no_aligns(RowIds::QuerySubject), &locations);
        let own: Vec<ScopeAnswer> = (order.iter()).map(|&at| Ok(Some(Finds::One(at)))).collect();
        assert_eq!(answers, own);
        let kept = |id: &ParsedSeqId| {
            let handle = scope.ids.read(id).handle;
            scope.state(handle).unwrap().resolved.clone().unwrap()
        };
        assert_eq!(kept(&names[0]).1, 1);
        assert_eq!(kept(last).1, 1);
        if let [_, second, _] = &names[..] {
            assert_eq!(kept(second).1, 2);
        }
        let (answer, at) = kept(&asked);
        assert_eq!(at, turn);
        answer
    };
    let one = |at| Ok(Some(Finds::One(at)));
    let several = Ok(Some(Finds::Several));
    let (first_added, by_address) = (TiedSubjects::FirstAdded, TiedSubjects::ByAddress);
    for (order, turn, first) in [
        (&[2][..], 1, 2),
        (&[2, 0], 1, 2),
        (&[2, 0], 2, 0),
        (&[0, 2], 2, 0),
        (&[2, 1, 0], 1, 2),
        (&[2, 1, 0], 2, 1),
        (&[2, 1, 0], 3, 0),
    ] {
        let answer = answered(TITLES, order, turn, first_added);
        assert_eq!(answer, one(first), "{order:?} {turn}");
        // By address only where two of them were found by then.
        let picked = if turn == 1 {
            one(first)
        } else {
            several.clone()
        };
        let answer = answered(TITLES, order, turn, by_address);
        assert_eq!(answer, picked, "{order:?} {turn}");
    }
    // The title of an untitled holder that a later location finds is refused.
    let untitled = Err(SubjectMiss::UntitledTie {
        first: 2,
        untitled: vec![0],
    });
    let answer = answered(["", "t1", "t2"], &[2, 0], 1, first_added);
    assert_eq!(answer, untitled);
}

/// The pre-check `ScopeBioseqs::alike_possible` holds where the best ids of two Bioseqs match in
/// two forms (`CSeq_id::Match`: an accession with and without a version, a PDB molecule with and
/// without a chain; cell `r21_t5`), also of a query and a `-subject` Bioseq.
#[test]
fn bioseqs_of_one_id_in_two_forms_can_be_alike() {
    let possible = |one: &str, other: &str| {
        let value = set_of(&[(one, "one"), (other, "two")]);
        let bioseqs = bioseqs_of(&value);
        let queries = [QueryEntry::new(bioseqs[0], false)];
        let loaders = LoaderRun::default();
        [(&[][..], &bioseqs[..]), (&queries[..], &bioseqs[1..])].map(|(queries, subjects)| {
            let scope = ScopeBioseqs::new(queries, subjects, &loaders, false);
            scope.alike_possible(&no_aligns(RowIds::QuerySubject))
        })
    };
    let gb = |fields: &str| format!("genbank {{ accession {fields} }}");
    let (bare, versioned) = (gb("\"ABCDE7\""), gb("\"ABCDE7\", version 1"));
    assert_eq!(possible(&bare, &versioned), [true; 2]);
    assert_eq!(possible(&versioned, &bare), [true; 2]);
    assert_eq!(possible(&bare, &gb("\"ABCDE8\", version 1")), [false; 2]);
    assert_eq!(
        possible(&versioned, &gb("\"ABCDE7\", version 2")),
        [false; 2]
    );
    let pdb = |chain: &str| format!("pdb {{ mol \"1ABC\"{chain} }}");
    let (whole, chain) = (pdb(""), pdb(", chain-id \"A\""));
    assert_eq!(possible(&whole, &chain), [true; 2]);
    assert_eq!(possible(&chain, &pdb(", chain-id \"B\"")), [false; 2]);
}

/// The pre-check `ScopeBioseqs::binds_possible` asks object 1's query Bioseqs too, which an
/// XML2/JSON object 2..N still holds (cell `r21_y8`).
#[test]
fn a_query_of_object_1_can_hold_what_a_title_binds() {
    let value = set_of(&[
        ("local str \"zz\"", "query"),
        ("local str \"yy\"", "query"),
        (
            "other { accession \"AB000007\", version 1 }, local str \"zz\"",
            "",
        ),
    ]);
    let bioseqs = bioseqs_of(&value);
    let loaders = LoaderRun::default();
    let possible = |queries: &[QueryEntry<'_>]| {
        ScopeBioseqs::new(queries, &bioseqs[2..], &loaders, false).binds_possible()
    };
    let obj1 = |at: usize| [QueryEntry::new(bioseqs[at], false).in_obj1_source(0)];
    assert!(!possible(&[]));
    assert!(possible(&obj1(0)));
    assert!(!possible(&obj1(1)));
    assert!(possible(&[QueryEntry::new(bioseqs[0], false)]));
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:477-488
/// `LoaderRun::note_packed_types` over the objects of an `-outfmt 5` document (cells `c138_w1` to
/// `c138_w7`, NCBI BLAST+ 2.17.0 rc 0): the type of a family's record is that of the Seq-id that
/// made it, of object 1 to the end, of a later object while each object after it has the family.
#[test]
fn a_packed_type_lasts_while_an_object_holds_its_record() {
    let value = set_of(&[
        ("local str \"q0\"", "q0"),
        ("embl { accession \"AB000009\", version 1 }", "E"),
        ("genbank { accession \"AB000009\", version 1 }", "B"),
    ]);
    let bioseqs = bioseqs_of(&value);
    let [q0, e, b] = bioseqs[..] else {
        unreachable!("three Bioseqs")
    };
    let family = packed_genbank_family(e.ids().next().unwrap()).unwrap();
    let kind = |bioseq: Bioseq<'_>| bioseq.ids().next().unwrap().alternative();
    let (emb, gb) = (Some(kind(e)), Some(kind(b)));
    let types = |objects: &[Bioseq<'_>]| -> Vec<Option<u8>> {
        let run = LoaderRun::default();
        let each = objects.iter().enumerate().map(|(at, &query)| {
            run.next_object();
            run.note_last(at + 1 == objects.len());
            run.note_packed_types([query].into_iter());
            let types = run.packed_types();
            assert_eq!(types.is_some(), objects.len() > 1);
            types.and_then(|types| types.get(&family).copied())
        });
        each.collect()
    };
    assert_eq!(types(&[e]), [None]);
    assert_eq!(types(&[q0, e, b]), [None, emb, emb]);
    assert_eq!(types(&[q0, e, q0, b]), [None, emb, None, gb]);
    assert_eq!(types(&[e, q0, b]), [emb; 3]);
    assert_eq!(types(&[q0, e, b, q0, b]), [None, emb, emb, None, gb]);
    assert_eq!(types(&[q0, q0, e, b, b]), [None, None, emb, emb, emb]);
    assert_eq!(types(&[e, q0, q0, b]), [emb; 4]);
    assert_eq!(types(&[q0, b, e, q0, e]), [None, gb, gb, None, emb]);
    // The reader: the id of object 2's own type is written with another one.
    let run = LoaderRun::default();
    for (last, query) in [(false, e), (true, b)] {
        run.next_object();
        run.note_last(last);
        run.note_packed_types([query].into_iter());
    }
    let scope = ScopeBioseqs::new(&[], &bioseqs[2..], &run, false);
    assert!(scope.first_of_another_type(b.ids().next().unwrap()));
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2505-2524, 3136-3157
/// Review 3 L-f of line RG-F3 item WKF-L3 (cells `c2_n` at `-max_target_seqs 1` and `T1`, NCBI
/// BLAST+ 2.17.0 rc 0, each twice): a row's subject lookup of a Seq-id that two `-subject` Bioseqs
/// hold that are not equal takes the first added and notes the later one without a title
/// descriptor (`ScopeBioseqs::row_subjects_holding`), whose title is refused where it is made
/// (`ScopeBioseqs::made_titles`, `BioseqRecords::of`): NCBI warns about the Seq-id there. Where
/// that title is not made (`c2_n`: the row of the later Bioseq is not written), nothing is
/// refused; the lookup of an outfmt 7 header's subject keeps the tie (`subjects_holding`).
#[test]
fn a_later_untitled_holder_is_refused_where_its_title_is_made() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    use crate::seqid::parse::seq_id_from_text;
    let values: Vec<_> = [
        ("Subject_1", "descr { title \"s1 subject one\" }, "),
        ("Subject_2", ""),
    ]
    .iter()
    .map(|(id, descr)| {
        let text = format!(
            "Bioseq ::= {{ id {{ local str \"{id}\", local str \"A\" }}, {descr}inst {{ repr \
             raw, mol aa, length 4, seq-data ncbieaa \"MKVL\" }} }}"
        );
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.expect("a Bioseq")
    })
    .collect();
    let subjects: Vec<Bioseq<'_>> = values
        .iter()
        .map(|value| Bioseq::of(V::new(named::BIOSEQ, value)))
        .collect();
    let id = |text: &[u8]| {
        seq_id_from_text(
            text,
            crate::seqid::accguide::parse_flags::ANY_RAW,
            &mut |_| {},
        )
        .unwrap()
    };
    let (shared, own_two) = (id(b"lcl|A"), id(b"lcl|Subject_2"));
    let ids = |at: usize| -> Vec<ParsedSeqId> { subjects[at].ids().cloned().collect() };
    let scope = ScopeBioseqs::new(&[], &subjects, &LoaderRun::default(), false);
    let made = |at: usize, subject: Option<usize>| {
        scope.made_titles(subjects[at], subject, &ids(at)).err()
    };
    let as_made = bioseq_titles(subjects[1], &ids(1)).err();
    assert_eq!(made(1, Some(1)), as_made);
    // The header's lookup keeps the tie; the Bioseq's own id finds it alone.
    let tie = Err(SubjectMiss::UntitledTie {
        first: 0,
        untitled: vec![1],
    });
    assert_eq!(
        scope.subjects_holding(&scope.id_entry(&shared), &shared),
        tie
    );
    assert_eq!(made(1, Some(1)), as_made);
    assert_eq!(
        scope.row_subjects_holding(&scope.id_entry(&own_two), &own_two),
        Ok(Some(Finds::One(1)))
    );
    assert_eq!(made(1, Some(1)), as_made);
    // A row's lookup takes the first added and notes the later one.
    assert_eq!(
        scope.row_subjects_holding(&scope.id_entry(&shared), &shared),
        Ok(Some(Finds::One(0)))
    );
    assert_eq!(made(1, Some(1)), Some(UNTITLED_TIE_TITLE));
    assert_eq!(made(1, None), as_made);
    assert_eq!(made(0, Some(0)), None);
    // Review 4 L-k (cell `Lk`): the scope of a later XML2/JSON object carries the note
    // (`Document::subject_ties`), where NCBI warns as it makes the title; a new one alone does not
    // (`-outfmt 5`, a scope for each object: no warning).
    assert_eq!(scope.untitled_ties(), vec![1]);
    let later = ScopeBioseqs::new(&[], &subjects, &LoaderRun::default(), false);
    let later_made = || later.made_titles(subjects[1], Some(1), &ids(1)).err();
    assert_eq!(later_made(), as_made);
    later.carry_untitled_ties(&scope.untitled_ties());
    later.carry_untitled_ties(&[1]);
    assert_eq!(later_made(), Some(UNTITLED_TIE_TITLE));
    assert_eq!(later.untitled_ties(), vec![1]);
    let records_of = |at: usize| {
        BioseqRecords::of(
            &[SubjectSource::Bioseq(at)],
            &scope,
            false,
            false,
            false,
            super::super::refusals::TABULAR_FORMATS,
            TitlesRead::Every,
        )
        .expect("records")
    };
    // `c2_n`: the first's title alone is made; `T1`: the later one's is refused.
    assert_eq!(records_of(0).title_refusal(0), None);
    assert_eq!(records_of(1).title_refusal(0), Some(UNTITLED_TIE_TITLE));
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1444-1487
/// A Seq-align id that the `-subject` Bioseqs' keys find by a weak key alone finds a Bioseq only
/// where the exact rule of the pair takes one of its ids (`subject_finds`,
/// `seqid::relation::loaded_find`, line RG-KB item 12i-c): `pir|AB12|` finds a Bioseq that holds
/// that name alone (`lcl|AB12 gb||AB12`) or not by the other handles of the run, which LOSAT
/// refuses (`subject_unsure`), with one Bioseq or several that hold it; a `-subject` Bioseq
/// `gb|AB34|NAMEX` decides it (not found, with one Bioseq of the name or several). Its own
/// `lcl|AB12` is found. NCBI's archive carries such an id where its `-subject` run listed the
/// Bioseq of the name in the place of the `pir|AB12` record (`report::db_subject::archive_listed`;
/// probe `blastdb-ids-20261021/R/ad85/s7dl/m2/probe/` n_s1).
#[test]
fn a_subject_found_by_a_weak_key_alone_takes_the_exact_rule_of_the_pair() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    use crate::seqid::parse::seq_id_from_text;
    let ids = [
        "local str \"AB12\", genbank { name \"AB12\" }",
        "local str \"AB13\", genbank { name \"AB12\" }",
        "genbank { name \"NAMEX\", accession \"AB34\" }",
    ];
    let seqs: Vec<String> = ids
        .iter()
        .map(|id| {
            format!(
                "seq {{ id {{ {id} }}, inst {{ repr raw, mol aa, length 4, seq-data ncbieaa \
                 \"MKVL\" }} }}"
            )
        })
        .collect();
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let bioseqs: Vec<Bioseq<'_>> = (0..seqs.len())
        .map(|n| {
            let item = set.field(member::bioseq_set::SEQ_SET).item(n).unwrap();
            Bioseq::of(item.choice().1)
        })
        .collect();
    let id = |text: &str| {
        seq_id_from_text(
            text.as_bytes(),
            crate::seqid::accguide::parse_flags::ANY_RAW,
            &mut |_| {},
        )
        .unwrap()
    };
    let ranks = HandleRanks::default();
    let finds_with = |at: &[usize], text: &str, blockers: NameBlockers<'_>| {
        let subjects: Vec<Bioseq<'_>> = at.iter().map(|&at| bioseqs[at]).collect();
        let id = id(text);
        subject_finds(
            &scope_index(&subjects, OwnKeys::of),
            None,
            (&subjects, TiedSubjects::FirstAdded),
            &OwnKeys::of(&id),
            &id,
            blockers,
            || &ranks,
        )
    };
    let finds = |at: &[usize], text: &str| finds_with(at, text, NameBlockers::Unknown);
    let unsure = Err(SubjectMiss::Unsure);
    assert_eq!(finds(&[0], "pir|AB12|"), unsure);
    assert_eq!(finds(&[0, 1], "pir|AB12|"), unsure);
    assert_eq!(finds(&[0, 2], "pir|AB12|"), Ok(None));
    assert_eq!(finds(&[2, 0, 1], "pir|AB12|"), Ok(None));
    assert_eq!(finds(&[0], "lcl|AB12"), Ok(Some(Finds::One(0))));
    // Where the lookup knows the handles (line RG-F3 item WKF, `ScopeBioseqs::with_blockers`),
    // they decide: with none of the prefix in the name's tree, the Bioseq of the name is found
    // (two that are not equal hold its one handle: the first added, review 3 M-3 of item WKF-L3,
    // here with no title descriptor of the later one, `SubjectMiss::UntitledTie`), and `gb|AB34|`
    // there (another Bioseq's, a query's or a Seq-align's) blocks it.
    let gb = crate::seqid::mask_handle::handle_tree(&id("gb||X"));
    let open = UnpackedAccessions::in_trees(1 << gb, []);
    let mut blocked = UnpackedAccessions::in_trees(1 << gb, []);
    blocked.add_ids([&id("gb|AB34|NAMEX")]);
    let known = |held| NameBlockers::Known(held, held.now());
    assert_eq!(
        finds_with(&[0], "pir|AB12|", known(&open)),
        Ok(Some(Finds::One(0)))
    );
    let tie = || {
        Err(SubjectMiss::UntitledTie {
            first: 0,
            untitled: vec![1],
        })
    };
    assert_eq!(finds_with(&[0, 1], "pir|AB12|", known(&open)), tie());
    assert_eq!(finds_with(&[1, 0], "pir|AB12|", known(&open)), tie());
    assert_eq!(finds_with(&[0], "pir|AB12|", known(&blocked)), Ok(None));
    assert_eq!(finds_with(&[0, 1], "pir|AB12|", known(&blocked)), Ok(None));
    // NCBI's own archive of `blastp -subject` with `-parse_deflines` (probe n_s1 of line DBID item
    // s7dl: records `lcl|AB12|gb||AB12` and `pir|AB12|`) lists the Bioseq of the name twice, the
    // second in the place of `pir|AB12|`; its Seq-aligns name `pir|AB12|` and `gb||AB12`. The run
    // knows every handle there (line RG-KB item 12i-d, decision KB-12id-1): the equal copy is one
    // Bioseq, which both ids find, as NCBI's blast_formatter writes both rows of it (rc 0); a
    // query `gb|AB34|NAMEX` (probe c_s1q) blocks the name, and `pir|AB12|` finds none. Not known,
    // the find is refused, as dev did before line RG-F3 item WKF.
    assert_eq!(
        finds_with(&[0, 0], "pir|AB12|", known(&open)),
        Ok(Some(Finds::One(0)))
    );
    assert_eq!(
        finds_with(&[0, 0], "gb||AB12", known(&open)),
        Ok(Some(Finds::One(0)))
    );
    assert_eq!(finds_with(&[0, 0], "pir|AB12|", known(&blocked)), Ok(None));
    assert_eq!(finds(&[0, 0], "pir|AB12|"), unsure);
}

/// Review 1 of line RG-KB item 12i-c, L2: an unresolved Seq-align id that the loads' keys find by
/// a weak key alone finds a load only where the exact rule of the pair takes it
/// (`QueryLookups::loaded_sequence`, `seqid::relation::loaded_find`): `gb|KCW91010.1|` does not
/// find a loaded `gb|KCW91010|` (the lookup goes on to the database), `gb|KCW91010|` finds a loaded
/// `gb|KCW91010.1|`, and `pir|AB12|` finds a loaded `lcl|AB12 gb||AB12` or not by the other
/// handles of the run, which LOSAT refuses (`UNSURE_FIND`), with one load or several that hold
/// it; a loaded `gb|AB34|NAMEX` decides it (not found).
#[test]
fn a_load_found_by_a_weak_key_alone_takes_the_exact_rule_of_the_pair() {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let scope = ScopeBioseqs::new(&[], &[], &LoaderRun::default(), false);
    let found = |loads: &[&[&str]], asked: &str| {
        let mut lookups = QueryLookups::new();
        for (at, texts) in loads.iter().enumerate() {
            let ids: Vec<ParsedSeqId> = texts.iter().map(|&text| id(text)).collect();
            let mut entry = QueryEntry::unresolved(&ids[0], false, None);
            entry.located_ids.clone_from(&ids);
            lookups.rows.push(entry);
            lookups.load(&ids, ScopeSequence::Bioseq(at), LoadedFrom::Row(at));
        }
        lookups
            .loaded_sequence(&scope, &[], &id(asked))
            .map(|from| {
                from.map(|from| match from {
                    LoadedFrom::Row(at) => at,
                    LoadedFrom::Query(_) | LoadedFrom::Subject(_) => usize::MAX,
                })
            })
            .map_err(|what| what.into_owned())
    };
    assert_eq!(found(&[&["gb|KCW91010|"]], "gb|KCW91010.1|"), Ok(None));
    assert_eq!(found(&[&["gb|KCW91010.1|"]], "gb|KCW91010|"), Ok(Some(0)));
    assert_eq!(found(&[&["gb|KCW91010|"]], "gb|KCW91010|"), Ok(Some(0)));
    let name_alone: &[&str] = &["lcl|AB12", "gb||AB12"];
    let unsure = Err(format!("a query id and a loaded sequence {UNSURE_FIND}"));
    assert_eq!(found(&[name_alone], "pir|AB12|"), unsure);
    assert_eq!(
        found(&[name_alone, &["lcl|AB13", "gb||AB12"]], "pir|AB12|"),
        unsure
    );
    assert_eq!(
        found(&[name_alone, &["gb|AB34|NAMEX"]], "pir|AB12|"),
        Ok(None)
    );
    // Several loads that the keys find, none of which the exact rule takes: not found.
    assert_eq!(
        found(
            &[name_alone, &["lcl|AB13", "gb||AB12"], &["gb|AB34|NAMEX"]],
            "pir|AB12|"
        ),
        Ok(None)
    );
}

/// Review 1 of line RG-KB item 12i-c, L2: a load whose Bioseq holds the load's id only by a name
/// alone (`pir|AB12|` of `lcl|AB12 gb||AB12`, the Bioseq of the local form's line) is refused as
/// one that NCBI's lookup may not give as it is (`load_given`), where nothing but
/// `seqid::relation::loaded_find` decides it: `Unsure` where no handle of the sequence's lines
/// blocks the name, `NotFound` where its line `gb|AB34|NAMEX` does; its own `lcl|AB12` is found.
#[test]
fn a_load_found_by_a_name_alone_is_refused_by_the_scope_s_find() {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    use crate::seqid::{BlastDefline, DeflineSet};
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let line = |texts: &[&str]| BlastDefline {
        ids: texts.iter().map(|&text| id(text)).collect(),
        ..BlastDefline::default()
    };
    let subject_of = |lines: &[&[&str]], asked: &ParsedSeqId| {
        let set = DeflineSet {
            deflines: lines.iter().map(|&texts| line(texts)).collect(),
            utf8: false,
        };
        ParsedSubject::of_seq_align_id(set, Some(asked)).unwrap()
    };
    let find = |subject: &ParsedSubject, asked: &ParsedSeqId| {
        loaded_find(
            &subject.bioseq_defline().ids,
            || subject.deflines().iter().flat_map(|line| line.ids.iter()),
            asked,
            NameBlockers::Unknown,
        )
    };
    let name_alone: &[&str] = &["lcl|AB12", "gb||AB12"];
    let blocker: &[&str] = &["gb|AB34|NAMEX"];
    let pir = id("pir|AB12|");
    for (lines, found) in [
        (&[name_alone][..], LoadedFind::Unsure),
        (&[blocker, name_alone][..], LoadedFind::NotFound),
    ] {
        let loaded = subject_of(lines, &pir);
        // No other condition of the refusal holds: the Bioseq's line is the one the formatters
        // show, the loader keeps it and its load does not throw.
        assert!(loaded.found().is_none());
        assert!(!loaded.unfetchable());
        assert!(!loaded.bioseq_load_throws());
        assert!(!loaded.scope_finds_none());
        assert_eq!(find(&loaded, &pir), found);
        assert_eq!(
            load_given(
                &loaded,
                &pir,
                scope_find(&loaded, &pir, NameBlockers::Unknown)
            ),
            Given::Elsewhere,
            "{lines:?}"
        );
    }
    let own = id("lcl|AB12");
    let loaded = subject_of(&[name_alone], &own);
    assert_eq!(find(&loaded, &own), LoadedFind::Found);
    assert_eq!(
        load_given(
            &loaded,
            &own,
            scope_find(&loaded, &own, NameBlockers::Unknown)
        ),
        Given::AsIs
    );
}

/// Review 1 of line RG-KB item 12i-c, L2: `database_sequence_of` refuses a database sequence that
/// NCBI's lookup may not give as it is (`tests/db_search/kb12ic/aA`, `lcl|AB12 gb||AB12 ^A
/// pir|AB12`): for `pir|AB12|` the loader builds the Bioseq of the local form's line, which holds
/// the id only by a name alone, while the formatters show the line `pir|AB12` (`unfetchable`); its
/// own `lcl|AB12` is not refused.
#[test]
fn a_database_sequence_found_by_a_name_alone_is_refused() {
    use crate::seqdb::{SearchPath, SeqDb, SeqType};
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    use std::path::Path;
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let search = SearchPath::new(&root, None, None);
    let path = root.join("db_search/kb12ic/aA");
    let name = path.to_str().unwrap().as_bytes().to_vec();
    let db = SeqDb::open_in(&name, SeqType::Protein, &search).unwrap();
    let headers = HeaderReader::new(&db, false);
    let format = super::super::refusals::TABULAR_FORMATS;
    let pir = id("pir|AB12|");
    let ReportedHeader::Parsed(subject) =
        read_header_of_id(&headers, 0, &pir, false, PROGRAM).unwrap()
    else {
        panic!("aA has parsed Seq-ids");
    };
    assert!(subject.found().is_none());
    assert!(subject.unfetchable());
    assert_eq!(
        load_given(
            &subject,
            &pir,
            scope_find(&subject, &pir, NameBlockers::Unknown)
        ),
        Given::Elsewhere
    );
    let Err(err) = database_sequence_of(&db, &headers, &pir, (0, false), format, None) else {
        panic!("pir|AB12| of aA is refused");
    };
    assert!(err.to_string().contains(SCOPE_ELSEWHERE), "{err}");
    assert!(database_sequence_of(&db, &headers, &id("lcl|AB12"), (0, false), format, None).is_ok());
}

/// Line RG-KB item 12i-d2 (probe P: NCBI BLAST+ 2.17.0's blast_formatter with `-db
/// tests/db_search/kb12ic/al1` writes `aA`'s Bioseq for the Seq-align id `pir|AB12|`): where the
/// lookup knows the run's handles (`ScopeBioseqs::with_blockers`), they decide the name match of
/// the load of `aA` (`lcl|AB12 gb||AB12 ^A pir|AB12`) for `pir|AB12|`: no unpacked `AB..`
/// accession in the GenBank tree finds it, and its Bioseq is the one the formatters show (not
/// refused, where dev refused it as `unfetchable` and `Unsure`); `gb|AB34|NAMEX` among them skips
/// it (refused, as NCBI asks its servers then). Handles that do not keep that tree decide nothing.
#[test]
fn a_database_sequence_found_by_a_name_alone_takes_the_lookups_handles() {
    use crate::seqdb::{SearchPath, SeqDb, SeqType};
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::mask_handle::{handle_tree, UnpackedAccessions};
    use crate::seqid::parse::seq_id_from_text;
    use std::path::Path;
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let search = SearchPath::new(&root, None, None);
    let path = root.join("db_search/kb12ic/aA");
    let name = path.to_str().unwrap().as_bytes().to_vec();
    let db = SeqDb::open_in(&name, SeqType::Protein, &search).unwrap();
    let headers = HeaderReader::new(&db, false);
    let format = super::super::refusals::TABULAR_FORMATS;
    let pir = id("pir|AB12|");
    let ReportedHeader::Parsed(subject) =
        read_header_of_id(&headers, 0, &pir, false, PROGRAM).unwrap()
    else {
        panic!("aA has parsed Seq-ids");
    };
    let open = UnpackedAccessions::of([]);
    let opened = NameBlockers::Known(&open, open.now());
    assert_eq!(
        load_given(&subject, &pir, scope_find(&subject, &pir, opened)),
        Given::AsIs
    );
    let blocked = UnpackedAccessions::of_ids([&id("gb|AB34|NAMEX")]);
    let blocking = NameBlockers::Known(&blocked, blocked.now());
    assert_eq!(
        load_given(&subject, &pir, scope_find(&subject, &pir, blocking)),
        Given::Elsewhere
    );
    // The load asks the handles of the scope at its lookup (`database_sequence_of`): those of a
    // run whose query locations are `pir|AB12|` alone leave the name open; with `gb|AB34|NAMEX`
    // they skip it.
    let located = |ids: &[&ParsedSeqId]| {
        ids.iter()
            .map(|&id| QueryEntry::unresolved(id, false, None))
            .collect::<Vec<_>>()
    };
    let (alone, with_namex) = (located(&[&pir]), located(&[&pir, &id("gb|AB34|NAMEX")]));
    let scope = ScopeBioseqs::new(&alone, &[], &LoaderRun::default(), true);
    assert!(database_sequence_of(&db, &headers, &pir, (0, false), format, Some(&scope)).is_ok());
    let scope = ScopeBioseqs::new(&with_namex, &[], &LoaderRun::default(), true);
    let Err(err) = database_sequence_of(&db, &headers, &pir, (0, false), format, Some(&scope))
    else {
        panic!("pir|AB12| of aA is skipped where gb|AB34|NAMEX is held");
    };
    assert!(err.to_string().contains(SCOPE_ASKS_SERVERS), "{err}");
    // A handle noted after the lookup's moment is not seen at it.
    let mut later = UnpackedAccessions::of([]);
    let moment = later.now();
    later.add_ids([&id("gb|AB34|NAMEX")]);
    assert_eq!(
        load_given(
            &subject,
            &pir,
            scope_find(&subject, &pir, NameBlockers::Known(&later, moment))
        ),
        Given::AsIs
    );
    let unkept = UnpackedAccessions::in_trees(1 << handle_tree(&pir), []);
    assert_eq!(
        load_given(
            &subject,
            &pir,
            scope_find(&subject, &pir, NameBlockers::Known(&unkept, unkept.now()))
        ),
        Given::Elsewhere
    );
}

/// Line RG-KB item 12i-d2 (rows `kb12id2_al8_*`: NCBI BLAST+ 2.17.0's blast_formatter with `-db
/// tests/db_search/kb12ic/al8` asks its servers for `pir|AB12|` and stops): the lookup of
/// `pir|AB12|` gives `aAo` (`lcl|AB12|gb||AB12`, no `pir` line) by the name `AB12`, which
/// `x_GetOid` does not keep for it (`loader_keeps`: none of its ids compares equal), so LOSAT
/// refuses the load where no place before the loader answers (`kept_or_refused`; a report's load
/// asks them, `ScopeWalk::report_load`) even where the scope's handles leave the name open. `aA`,
/// whose second line is `pir|AB12`, is kept, and `aAo` is for its own `lcl|AB12`.
#[test]
fn a_database_sequence_that_the_loader_does_not_keep_is_refused() {
    use crate::seqdb::{SearchPath, SeqDb, SeqType};
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    use std::path::Path;
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let search = SearchPath::new(&root, None, None);
    let open = |volume: &str| {
        let path = root.join("db_search/kb12ic").join(volume);
        let name = path.to_str().unwrap().as_bytes().to_vec();
        SeqDb::open_in(&name, SeqType::Protein, &search).unwrap()
    };
    let format = super::super::refusals::TABULAR_FORMATS;
    let pir = id("pir|AB12|");
    let kept = |db: &SeqDb| {
        let headers = HeaderReader::new(db, false);
        let ReportedHeader::Parsed(subject) =
            read_header_of_id(&headers, 0, &pir, false, PROGRAM).unwrap()
        else {
            panic!("aA and aAo have parsed Seq-ids");
        };
        loader_keeps(subject.defline_set(), &subject.loader_id())
    };
    let (a_a, a_ao) = (open("aA"), open("aAo"));
    assert!(kept(&a_a));
    assert!(!kept(&a_ao));
    let located = [QueryEntry::unresolved(&pir, false, None)];
    let scope = ScopeBioseqs::new(&located, &[], &LoaderRun::default(), true);
    let headers = HeaderReader::new(&a_ao, false);
    let unkept =
        database_sequence_of(&a_ao, &headers, &pir, (0, false), format, Some(&scope)).unwrap();
    assert!(!unkept.1.kept);
    let Err(err) = kept_or_refused(unkept, format) else {
        panic!("pir|AB12| of aAo is refused");
    };
    assert!(err.to_string().contains(SCOPE_ELSEWHERE), "{err}");
    // The loader's map of ids, which `x_GetOid` answers first, keeps what it gives.
    let mapped =
        database_sequence_of(&a_ao, &headers, &pir, (0, true), format, Some(&scope)).unwrap();
    assert_eq!(mapped.1, LoaderGives::AS_IS);
    let lcl = id("lcl|AB12");
    assert!(
        database_sequence_of(&a_ao, &headers, &lcl, (0, false), format, None)
            .unwrap()
            .1
            .kept
    );
    let headers = HeaderReader::new(&a_a, false);
    assert!(
        database_sequence_of(&a_a, &headers, &pir, (0, false), format, Some(&scope))
            .unwrap()
            .1
            .kept
    );
}

/// Runs `read` with the inputs of an object of the protein database `db_search/sh1_ids/<volume>`
/// and a scope of no query.
fn with_sh1_ids(volume: &str, read: impl for<'a> Fn(&ObjectInputs<'a>, &ScopeBioseqs<'_, '_>)) {
    use crate::report::archive::read::options::SeqRange;
    use crate::seqdb::{SearchPath, SeqDb, SeqType};
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let search = SearchPath::new(&root, None, None);
    let path = root.join("db_search/sh1_ids").join(volume);
    let name = path.to_str().unwrap().as_bytes().to_vec();
    let db = SeqDb::open_in(&name, SeqType::Protein, &search).unwrap();
    let options = BuiltOptions {
        program: EProgram::Blastp,
        setters: Vec::new(),
        entrez_query: None,
        first_db_seq: None,
        final_db_seq: None,
        gi_list: None,
        negative_gi_list: None,
        taxid_list: None,
        negative_taxid_list: None,
        db_filtering_algorithm_id: None,
        db_filtering_algorithm_key: None,
        subject_masking_type: None,
        query_masks: None,
        query_range: SeqRange::EMPTY,
    };
    let loaders = LoaderRun::default();
    let inputs = ObjectInputs {
        settings: &ApplicationSettings::default(),
        options: &options,
        believe: false,
        choice: &FormatChoice {
            number: 0,
            spec: Vec::new(),
            delimiter: Vec::new(),
        },
        formatter: &FormatterOptions::of(&options),
        matrix_name: None,
        hitlist: 500,
        database: Some((name.as_slice(), &db)),
        taxdb: &TaxdbRun::default(),
        loaders: &loaders,
        iteration: Ok(None),
        subject_index: &std::cell::Cell::new(0),
        seq_ids: SeqIdsRead::ANY,
        seq_loc_list: false,
    };
    read(&inputs, &ScopeBioseqs::new(&[], &[], &loaders, false));
}

/// The Seq-id of `text`.
fn sh1_id(text: &str) -> ParsedSeqId {
    use crate::seqid::accguide::parse_flags;
    crate::seqid::parse::seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {})
        .expect("a Seq-id")
}

/// Line WQA item D63-sh1: a hit's description line takes its title from a second lookup, by the
/// display id, not from the Bioseq that the hit's own id found (`Subjects::hit_title`). With the
/// prefetch `gb|AAA00005.1|NAMEA` loads `e`'s sequence by its line `L1` and `gb|AAA00005.1|` by
/// `L2`, whose display id is the first again: NCBI BLAST+ 2.17.0 writes `line L1` for the hit
/// `gb|AAA00005.1|` (row `sh1_ids_namel_sh1`), and `line L2` where no load came before that hit's
/// (`sh1_ids_namel_nphs3`). The other id loads the sequence out of the loader's ids, which the
/// first load registered: its Bioseq is that of the first line that its id matches (`gb||NAMEA`,
/// `L1`), not of the line that holds the id (`ParsedSubject::bioseq_line`). So it is for the hit
/// `gb|AAA00005|`, whose display id is the same (rows `sh1_ids_mix_*`).
#[test]
fn a_hits_title_is_that_of_the_second_lookup() {
    let (named, bare) = (sh1_id("gb|AAA00005.1|NAMEA"), sh1_id("gb|AAA00005.1|"));
    let unversioned = sh1_id("gb|AAA00005|");
    with_sh1_ids("e", |inputs, scope| {
        for bare in [&bare, &unversioned] {
            let mut subjects = Subjects::default();
            subjects.prefetch(inputs, scope, &[&named, bare]).unwrap();
            let loaded = subjects.index_of(inputs, scope, &named).unwrap();
            let index = subjects.index_of(inputs, scope, bare).unwrap();
            assert_ne!(index, loaded);
            assert!(subjects.describes_apart(index, bare));
            let title = subjects.hit_title(inputs, scope, index, bare).unwrap();
            let expected = HitTitle {
                of: TitleOf::Line(0),
                held: Some(loaded),
                loaded: None,
            };
            assert_eq!(title, expected, "{bare:?}");
        }
    });
    with_sh1_ids("e", |inputs, scope| {
        let mut subjects = Subjects::default();
        let index = subjects.index_of(inputs, scope, &bare).unwrap();
        let title = subjects.hit_title(inputs, scope, index, &bare).unwrap();
        assert_eq!((title.of, title.loaded), (TitleOf::Own, None));
    });
}

/// Line WQA item D63-sh1: the first lookup finds the hit's subject by the hit's own id, and the
/// display id is that of the line that holds this id: without the prefetch `gb|AAA00001|` finds
/// the Bioseq that `gb|AAA00001.1|` loaded, `a`'s `line one`, and its display id
/// `gb|AAA00001.2|`, which that Bioseq does not hold, loads `line two` (row `sh1_ids_apart_np`:
/// NCBI BLAST+ 2.17.0 writes `AAA00001.2 line two`).
#[test]
fn a_hits_display_id_is_that_of_the_line_of_its_own_id() {
    let (versioned, bare) = (sh1_id("gb|AAA00001.1|"), sh1_id("gb|AAA00001|"));
    with_sh1_ids("a", |inputs, scope| {
        let mut subjects = Subjects::default();
        let index = subjects.index_of(inputs, scope, &versioned).unwrap();
        assert_eq!(subjects.index_of(inputs, scope, &bare).unwrap(), index);
        assert!(!subjects.describes_apart(index, &versioned));
        assert!(subjects.describes_apart(index, &bare));
        let title = subjects.hit_title(inputs, scope, index, &bare).unwrap();
        let expected = HitTitle {
            of: TitleOf::Line(0),
            held: None,
            loaded: Some(sh1_id("gb|AAA00001.2|")),
        };
        assert_eq!(title, expected);
    });
}

/// Line WQA item D63-sh1, review r7 H1: without the prefetch `gb|AAA00001|` finds, of the two
/// sequences of `b` (`d`: in the other order) that the scope holds, the one of the higher version,
/// not the one loaded first (rows `sh1_ids_weak_np*`: NCBI BLAST+ 2.17.0 writes the letters of
/// `gb|AAA00001.2|`).
#[test]
fn an_unversioned_id_finds_the_highest_version_that_the_scope_holds() {
    let (one, two) = (sh1_id("gb|AAA00001.1|"), sh1_id("gb|AAA00001.2|"));
    let bare = sh1_id("gb|AAA00001|");
    for (volume, order) in [
        ("b", [&one, &two]),
        ("b", [&two, &one]),
        ("d", [&one, &two]),
    ] {
        with_sh1_ids(volume, |inputs, scope| {
            let mut subjects = Subjects::default();
            let loaded = order.map(|id| subjects.index_of(inputs, scope, id).unwrap());
            assert_ne!(loaded[0], loaded[1]);
            let best = loaded[usize::from(order[1] == &two)];
            assert_eq!(subjects.index_of(inputs, scope, &bare).unwrap(), best);
        });
    }
}

/// Line WQA item D63-sh1, review r7 H2: without the prefetch the order of the lookups decides what
/// `gb|AAA00001|` finds after or before `gi|11|`, the GI of `gb|AAA00001.1|`, though the two ids do
/// not `Match` (row `sh1_ids_order_npsh1`: `-sorthits 1` puts `gb|AAA00001|` first, and NCBI
/// BLAST+ 2.17.0 writes `AAA00001.2 line two` for it).
#[test]
fn an_id_finds_the_sequence_that_another_id_of_its_line_loaded() {
    let (gi, bare) = (sh1_id("gi|11|"), sh1_id("gb|AAA00001|"));
    for (first, then, one) in [(&gi, &bare, true), (&bare, &gi, false)] {
        with_sh1_ids("i", |inputs, scope| {
            let mut subjects = Subjects::default();
            let loaded = subjects.index_of(inputs, scope, first).unwrap();
            let found = subjects.index_of(inputs, scope, then).unwrap();
            assert_eq!(found == loaded, one, "{then:?} after {first:?}");
        });
    }
}

/// Line WQA item D63-sh1, review r7 M1: `gb||NAMEA`, which the database's lookup does not find,
/// finds the Bioseq of `gb|AAA00001.2|NAMEA` that the scope holds (rows `sh1_ids_held_np*`);
/// refused as an id that is not in the database where the scope holds none.
#[test]
fn an_id_outside_the_database_finds_the_sequence_that_the_scope_holds() {
    let (named, name) = (sh1_id("gb|AAA00001.2|NAMEA"), sh1_id("gb||NAMEA"));
    with_sh1_ids("j", |inputs, scope| {
        let mut subjects = Subjects::default();
        let loaded = subjects.index_of(inputs, scope, &named).unwrap();
        assert_eq!(subjects.index_of(inputs, scope, &name).unwrap(), loaded);
    });
    with_sh1_ids("j", |inputs, scope| {
        let mut subjects = Subjects::default();
        let other = sh1_id("gb|BBB00002.1|");
        subjects.index_of(inputs, scope, &other).unwrap();
        let missing = subjects.index_of(inputs, scope, &name).unwrap_err();
        assert!(matches!(
            missing.downcast_ref::<Refusal>(),
            Some(Refusal::NotInDatabase { .. })
        ));
    });
}

/// Line WQA item D63-sh1: `gb|AAA00001|` of `f` alone loads the Bioseq of `line two`, while the
/// formatters take `line one Q`, which holds the id too, for it (`LoaderGives::other_line`):
/// refused where the loader is asked for it, the prefetch's lookup among them, but not where the
/// scope holds a Bioseq that the id finds, that of `gb|AAA00001.1|` (rows `sh1_ids_pair_np*`), nor
/// for a hit that NCBI's report never reads.
#[test]
fn a_bioseq_of_another_line_than_the_shown_is_refused_only_where_the_loader_gives_it() {
    let (versioned, bare) = (sh1_id("gb|AAA00001.1|"), sh1_id("gb|AAA00001|"));
    with_sh1_ids("f", |inputs, scope| {
        let mut subjects = Subjects::default();
        let index = subjects.index_of(inputs, scope, &versioned).unwrap();
        assert_eq!(subjects.index_of(inputs, scope, &bare).unwrap(), index);
    });
    let refused = |result: Result<()>| {
        let err = result.unwrap_err().to_string();
        assert!(err.contains(SCOPE_ELSEWHERE), "{err}");
    };
    with_sh1_ids("f", |inputs, scope| {
        let mut subjects = Subjects::default();
        refused(subjects.index_of(inputs, scope, &bare).map(|_| ()));
    });
    with_sh1_ids("f", |inputs, scope| {
        let mut subjects = Subjects::default();
        let ids = [&versioned, &bare];
        refused(subjects.prefetch(inputs, scope, &ids).map(|_| ()));
    });
    with_sh1_ids("f", |inputs, scope| {
        let mut subjects = Subjects::default();
        assert!(subjects.index_unread(inputs, scope, &bare).is_ok());
    });
}

/// Line RG-KB item 12i-d2: the scope keeps every text tree's handles from the start
/// (`ScopeBioseqs::new`'s `load_names`) only where a database is read and an id that the object
/// looks up there is a `pir` or `prf` accession alone that packs; a query location of another id,
/// or no database, keeps today's trees.
#[test]
fn the_handles_of_every_text_tree_are_kept_only_for_a_name_lookup_of_a_database() {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let located = |text: &str| [QueryEntry::unresolved(&id(text), false, None)];
    // (No Seq-align: the reader's fact decides nothing.)
    let names = |database, queries: &[QueryEntry<'_>]| {
        load_names(database, queries, &[], &[], SeqIdsRead::ANY)
    };
    assert!(names(true, &located("pir|AB12|")));
    assert!(names(true, &located("prf|AB12|")));
    assert!(!names(false, &located("pir|AB12|")));
    assert!(!names(true, &located("pir|ABCDE12|")));
    assert!(!names(true, &located("lcl|zzq")));
    assert!(!names(true, &located("gb|AB12|")));
    assert!(!names(true, &[]));
    let queries = located("pir|AB12|");
    let open = ScopeBioseqs::new(&queries, &[], &LoaderRun::default(), true);
    assert!(open.keeps_handles());
    let shut = ScopeBioseqs::new(&queries, &[], &LoaderRun::default(), false);
    assert!(!shut.keeps_handles());
}

/// Line RG-KB item 12i-d2: `load_names` walks the Seq-aligns' ids where the reader saw a `pir` or
/// `prf` Seq-id in their object (`SeqIdsRead`, `ObjectStream::seq_ids_read`): a Seq-align of a
/// subject `pir|AB12|` asks the handles, read alone or after an object without one (whose
/// reader's fact skips the walk, as none of its ids is one), and one of `gb|AB12|` does not.
#[test]
fn load_names_walks_the_seq_aligns_where_the_reader_saw_a_pir_or_prf_id() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_text_reader::SliceSource;
    use crate::report::serial::asn_types::read::ObjectStream;
    use crate::report::serial::asn_types::table::named;
    let align = |subject: &str| {
        format!(
            "Seq-align ::= {{ type partial, dim 2, segs denseg {{ dim 2, numseg 1, \
             ids {{ local str \"Query_1\", {subject} }}, starts {{ 0, 0 }}, lens {{ 10 }} }} }}\n"
        )
    };
    let text = [
        align("genbank { accession \"AB12\" }"),
        align("pir { accession \"AB12\" }"),
        align("prf { accession \"AB12\" }"),
    ]
    .concat();
    let mut stream = ObjectStream::text(SliceSource::new(text.as_bytes()), Names::TEST);
    let mut asks = Vec::new();
    for _ in 0..3 {
        let value = stream.read_object(named::SEQ_ALIGN).0.expect("a Seq-align");
        let seen = stream.seq_ids_read();
        let alignments = [V::new(named::SEQ_ALIGN, &value)];
        let names = load_names(true, &[], &[0..1], &alignments, seen);
        assert_eq!(
            names,
            load_names(true, &[], &[0..1], &alignments, SeqIdsRead::ANY)
        );
        asks.push((seen.pir_or_prf(), names));
    }
    assert_eq!(asks, [(false, false), (true, true), (true, true)]);
}

/// Line DBID item pdbblank: the pdb blank chain `pdb|1ABC|` of `tests/db_search/kb12i/pv4`, whose
/// lookup gives `pdb|1ABC|A` (OID 0) first, leaves NCBI's scope an empty Bioseq handle. In
/// blast_formatter the loaded sequence is OID 0 itself (its header read for the id), not another
/// sequence than the Seq-align's, so the search programs' predicate of that handle
/// (`ParsedSubject::empty_handle`) does not hold: the blank chain is a `scope_find` `NotFound`.
/// blast_formatter's scope then asks NCBI's servers for the id (probe i2/bf: the GetRecords
/// request): refused in those words (`SCOPE_ASKS_SERVERS`), not as a sequence that the lookup may
/// not give as it is; the chain's own `pdb|1ABC|A` is not refused.
#[test]
fn a_pdb_blank_chain_s_empty_handle_is_refused_as_ncbi_s_server_ask() {
    use crate::seqdb::{SearchPath, SeqDb, SeqType};
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    use std::path::Path;
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let search = SearchPath::new(&root, None, None);
    let path = root.join("db_search/kb12i/pv4");
    let name = path.to_str().unwrap().as_bytes().to_vec();
    let db = SeqDb::open_in(&name, SeqType::Protein, &search).unwrap();
    let headers = HeaderReader::new(&db, false);
    let format = super::super::refusals::TABULAR_FORMATS;
    let blank = id("pdb|1ABC|");
    let ReportedHeader::Parsed(subject) =
        read_header_of_id(&headers, 0, &blank, false, PROGRAM).unwrap()
    else {
        panic!("pv4 has parsed Seq-ids");
    };
    assert!(!subject.empty_handle());
    assert_eq!(
        scope_find(&subject, &blank, NameBlockers::Unknown),
        LoadedFind::NotFound
    );
    assert!(empty_handle_asks_servers(
        &subject,
        &blank,
        scope_find(&subject, &blank, NameBlockers::Unknown)
    ));
    let Err(err) = database_sequence_of(&db, &headers, &blank, (0, false), format, None) else {
        panic!("pdb|1ABC| of pv4 is refused");
    };
    assert!(err.to_string().contains(SCOPE_ASKS_SERVERS), "{err}");
    assert!(
        database_sequence_of(&db, &headers, &id("pdb|1ABC|A"), (0, false), format, None).is_ok()
    );
}

// NCBI's formatter adds each query Bioseq to its scope alone (`Queries::bioseqs`), so the taxid
// that `x_SetTaxInfo` reads (`sequence::GetTaxId`) of a subject that the scope finds as a query
// is the query Bioseq's own: a BioSource on the queries' Bioseq-set, or on a set around one
// query, is not read, and the reports are those of the archive without it. One on the query
// Bioseq itself is refused where the rows show its taxid (`staxids`); the organism report reads
// a taxid only from a Blast-def-line (taxFormat.cpp:959-964) and shows the archive's bytes
// without it (the generated title of this titled query is its title).
#[test]
fn a_biosource_on_a_set_of_the_queries_is_not_read() {
    const SOURCE: &str =
        "source { org { taxname \"Homo sapiens\", db { { db \"taxon\", tag id 9606 } } } }";
    let run = |archive: &str, words: &[&str]| {
        let mut line: Vec<std::ffi::OsString> = vec!["-archive".into(), "-".into()];
        line.extend(words.iter().map(std::ffi::OsString::from));
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let status = super::super::run_with(&line, &mut archive.as_bytes(), &mut out, &mut err);
        (status, out, String::from_utf8(err).unwrap())
    };
    // The `-subject` self-hits of `in/self_subj.asn`: each subject is found as its query.
    let plain = String::from_utf8(
        std::fs::read(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/blast_formatter/in/self_subj.asn"
        ))
        .unwrap(),
    )
    .unwrap();
    let queries = "queries bioseq-set {\n        seq-set {\n";
    let first = plain.find(queries).unwrap() + queries.len();
    let first_end =
        first + plain[first..].find("\n          },\n").unwrap() + "\n          }".len();
    let on_set = plain.replacen(
        queries,
        &format!("queries bioseq-set {{\n        descr {{ {SOURCE} }},\n        seq-set {{\n"),
        1,
    );
    let on_inner_set = format!(
        "{}set {{ descr {{ {SOURCE} }}, seq-set {{ {} }} }}{}",
        &plain[..first],
        &plain[first..first_end],
        &plain[first_end..]
    );
    let own_descr = "            descr {\n              user {";
    assert!(plain[first..first_end].contains(own_descr));
    let on_query = plain.replacen(
        own_descr,
        &format!("            descr {{\n              {SOURCE},\n              user {{"),
        1,
    );
    for words in [
        &["-outfmt", "18"][..],
        &["-outfmt", "6 qseqid sseqid staxids"],
    ] {
        let expected = run(&plain, words);
        assert_eq!(expected.0, 0, "{words:?}: {}", expected.2);
        assert_eq!(
            run(&on_set, words),
            expected,
            "{words:?}: on the queries' set"
        );
        assert_eq!(
            run(&on_inner_set, words),
            expected,
            "{words:?}: on a set around a query"
        );
        if words == ["-outfmt", "18"] {
            assert_eq!(run(&on_query, words), expected, "{words:?}: on the query");
            continue;
        }
        let (status, out, err) = run(&on_query, words);
        assert_ne!(status, 0, "{words:?}: {}", String::from_utf8_lossy(&out));
        assert!(
            err.contains(
                "a subject Bioseq with a BioSource or an Org-ref, whose taxid NCBI BLAST+ shows"
            ),
            "{words:?}: {err}"
        );
    }
}

/// `bioseq_titles` of the Bioseq of the ASN.1 text `descr` (descriptors, or none) and `annot`
/// (annotations, or none) of a nucleotide or protein (`protein`) with the id `lcl|s1`.
fn titles_of(
    protein: bool,
    descr: &str,
    annot: &str,
) -> std::result::Result<BioseqTitles, &'static str> {
    let mol = if protein { "aa" } else { "dna" };
    titles_with(descr, &format!("repr raw, mol {mol}, length 4"), annot)
}

/// `bioseq_titles` of the Bioseq of `titles_of` with the `inst` members `inst`.
fn titles_with(
    descr: &str,
    inst: &str,
    annot: &str,
) -> std::result::Result<BioseqTitles, &'static str> {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let text =
        format!("Bioseq ::= {{ id {{ local str \"s1\" }}{descr}, inst {{ {inst} }}{annot} }}");
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.expect("a Bioseq");
    let bioseq = Bioseq::of(V::new(named::BIOSEQ, &value));
    let ids: Vec<ParsedSeqId> = bioseq.ids().cloned().collect();
    bioseq_titles(bioseq, &ids)
}

/// The heading's and the description's titles (`BioseqTitles::get`) as text.
fn shown(titles: &BioseqTitles) -> [String; 2] {
    [false, true]
        .map(|leave| String::from_utf8(titles.get(leave).expect("a title").text).expect("UTF-8"))
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:1545,3963-3970,4030-4040
// The titles of a Bioseq of the request are `GenerateDefline` of the whole Bioseq: an untitled
// one's are made of its BioSource (the organism, its strain, its organelle; a protein's `unnamed
// protein product` with the organism), and a metagenome source puts `MAG: ` before the
// heading's title but not the description's (`fLeavePrefixSuffix`). Each title is NCBI
// BLAST+ 2.17.0's of the probe's archives (`-outfmt 0`, `-outfmt 5`).
#[test]
fn a_request_bioseq_s_titles_are_generated_of_the_whole_bioseq() {
    const ORG: &str = "taxname \"Homo sapiens\", db { { db \"taxon\", tag id 9606 } }";
    let src = format!(", descr {{ source {{ org {{ {ORG} }} }} }}");
    let srcx = format!(
        ", descr {{ source {{ genome mitochondrion, org {{ {ORG}, orgname {{ mod {{ {{ subtype \
         strain, subname \"X1\" }} }} }} }} }} }}"
    );
    let mag = format!(
        ", descr {{ title \"s1 subject one\", source {{ org {{ {ORG}, orgname {{ mod {{ {{ \
         subtype metagenome-source, subname \"human gut metagenome\" }} }} }} }} }} }}"
    );
    let titled = ", descr { title \"s1 subject one\" }";
    let both = |text: &str| [text.to_string(), text.to_string()];
    let cases: [(bool, &str, [String; 2]); 8] = [
        (false, titled, both("s1 subject one")),
        (false, "", both("")),
        (false, &src, both("Homo sapiens")),
        (false, &srcx, both("Homo sapiens strain X1 mitochondrion")),
        (
            false,
            &mag,
            ["MAG: s1 subject one".into(), "s1 subject one".into()],
        ),
        (true, "", both("unnamed protein product")),
        (true, &src, both("unnamed protein product [Homo sapiens]")),
        (
            true,
            &srcx,
            both("unnamed protein product (mitochondrion) [Homo sapiens]"),
        ),
    ];
    for (protein, descr, expected) in cases {
        let titles = titles_of(protein, descr, "").expect("titles");
        assert_eq!(shown(&titles), expected, "{protein} {descr}");
        assert!(!titles.reads_past_end(), "{protein} {descr}");
    }
    // A Bioseq with the title descriptor alone has the titles of a record of that title.
    let record = titles_of(true, titled, "").expect("titles");
    for leave in [false, true] {
        assert_eq!(
            record.get(leave),
            crate::report::defline::generate_defline(b"s1 subject one", true, leave)
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:4092-4095
// A protein title of punctuation is one that NCBI's `x_CleanAndCompress` reads past the end of
// (`reads_past_end`, which the reports refuse), as a record's.
#[test]
fn a_request_bioseq_s_title_of_punctuation_reads_past_the_end() {
    let titles = titles_of(true, ", descr { title \", ,\" }", "").expect("titles");
    assert!(titles.reads_past_end());
    assert_eq!(
        titles.get(false),
        crate::report::defline::generate_defline(b", ,", true, false)
    );
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3952-3991
// A Bioseq's titles read its features through the TSE feature index, as makeblastdb's do: an
// untitled nucleotide's comment feature changes no title (probe R-D59r1b h1_annot: "" in the
// heading and the description, as without the feature), nor does a titled one's.
#[test]
fn a_request_bioseq_s_titles_read_its_features_as_makeblastdb_s() {
    let annot =
        ", annot { { data ftable { { data comment NULL, location whole local str \"s1\" } } } }";
    let untitled = titles_of(false, "", annot).expect("titles");
    assert_eq!(shown(&untitled), [String::new(), String::new()]);
    let titled = titles_of(false, ", descr { title \"s1 subject one\" }", annot).expect("titles");
    assert_eq!(
        shown(&titled),
        ["s1 subject one".to_string(), "s1 subject one".to_string()]
    );
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3974-3991
// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef.cpp:1002-1028
// An untitled nucleotide with an `AutodefOptions` user object takes CAutoDef's title, without
// features too (probe R-D59r1b m1_autodef: "Homo sapiens sequence" in the heading and the
// description).
#[test]
fn a_request_bioseq_s_titles_take_its_autodef_title() {
    let descr = ", descr { source { org { taxname \"Homo sapiens\" } }, \
                 user { type str \"AutodefOptions\", data { } } }";
    let titles = titles_of(false, descr, "").expect("titles");
    assert_eq!(
        shown(&titles),
        [
            "Homo sapiens sequence".to_string(),
            "Homo sapiens sequence".to_string()
        ]
    );
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2886-2911,3029-3039
// An HTGS-1 delta Bioseq's heading counts the gaps of its sequence map (probe R-D59r1b m1_htgs:
// NCBI drops the title descriptor and the description is empty).
#[test]
fn a_request_bioseq_s_heading_counts_the_gaps_of_its_delta() {
    let descr = ", descr { title \"s1 subject one\", molinfo { biomol genomic, tech htgs-1 } }";
    let inst = "repr delta, mol dna, length 20, ext delta { \
                literal { length 8, seq-data iupacna \"GCTGCAGG\" }, literal { length 4 }, \
                literal { length 8, seq-data iupacna \"TTGGCCAA\" } }";
    let titles = titles_with(descr, inst, "").expect("titles");
    assert_eq!(
        shown(&titles),
        [
            ", *** SEQUENCING IN PROGRESS ***, 2 unordered pieces".to_string(),
            String::new()
        ]
    );
}

// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:202-226,262-290
// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2044-2096,2578-2593,2646-2691
// A Bioseq without annotations or an `AutodefOptions` descriptor whose sequence map is not made
// of its letters alone takes the titles that makeblastdb makes with the feature index, which
// reads that map: an untitled protein's organism through its CDS walks the map, which NCBI's
// `CSeqMap` does not build of `seq-data` without the `inst` length, nor without `seq-data` of a
// raw Bioseq of length 0; an untitled segmented Bioseq's title reads its unset `ext`. LOSAT's
// makeblastdb ends at each of them as an entry of its own, so its title is refused (without the
// index, the first and the last would be `unnamed protein product [Homo sapiens]` and the second
// `Unknown`).
#[test]
fn a_request_bioseq_whose_map_is_not_of_its_letters_takes_makeblastdb_s_titles() {
    const REFUSED: &str = "whose title LOSAT's makeblastdb does not make either (it refuses that \
                           Bioseq as an entry of its own, or ends there)";
    let src = ", descr { source { org { taxname \"Homo sapiens\" } } }";
    for (descr, inst) in [
        (src, "repr raw, mol aa, seq-data ncbieaa \"MKLV\""),
        ("", "repr seg, mol dna, length 4, seq-data iupacna \"ACGT\""),
        (src, "repr raw, mol aa, length 0"),
    ] {
        assert_eq!(titles_with(descr, inst, ""), Err(REFUSED), "{inst}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:264,498,1084,1126
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2254,2273
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:383-390
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:219-227
// A Bioseq whose title LOSAT's makeblastdb does not make either (`in/bsrc_k2_two.asn`'s second
// hit Subject_2: genes over the origin of a circular Bioseq and a CDS on both-rev, whose
// automatic title NCBI picks by the order of Seq-id handles in memory, as `asn_source_tests`'s
// s2_br) is refused only where the report makes that title: its description line or alignment
// heading, its XML `Hit`, a row with a field of `SetSubjectId` (sseqid, sgi, sacc, saccver) of
// its `lcl|Subject_` id. Past `-num_descriptions 1 -num_alignments 1`, past `-max_target_seqs 1`,
// in rows without those fields (the `sall` ids read no title: rows bsrc_k2_6s*) and in the
// organism report of a nucleotide it is not (rows bsrc_k2_*: NCBI BLAST+ 2.17.0's bytes), nor in
// rows whose subject id is a local id other than `Subject_`, which reads no title (Subject_2
// renamed s2: NCBI BLAST+ 2.17.0 writes `q1\ts2`, rc 0, probe I-D59o m22), or a genbank id
// alone (NCBI BLAST+ 2.17.0's rows below, probe I-D59q k2gb_6). Where its ids are its
// `Subject_2` and a genbank id, `GetSeqIdList` makes that title though the rows print the
// genbank id (probe I-D59q k2lgb_6): LOSAT refuses it, as it cannot tell whether NCBI's making
// of that title ends.
#[test]
fn a_bioseq_title_that_losat_does_not_make_is_refused_where_it_is_shown() {
    let archive = std::fs::read(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/blast_formatter/in/bsrc_k2_two.asn"
    ))
    .unwrap();
    // `-outfmt` `format` with the options `more` over `archive`: the exit status, the output and
    // the error stream.
    let run_on = |archive: &[u8], format: &str, more: &str| {
        let mut line: Vec<std::ffi::OsString> = vec!["-archive".into(), "-".into()];
        line.extend(["-outfmt", format].into_iter().map(Into::into));
        line.extend(more.split_whitespace().map(Into::into));
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let status = super::super::run_with(&line, &mut &archive[..], &mut out, &mut err);
        (status, out, String::from_utf8(err).unwrap())
    };
    let run = |format: &str, more: &str| {
        let (status, _, err) = run_on(&archive, format, more);
        (status, err)
    };
    const REFUSAL: &str = "a subject Bioseq whose title LOSAT's makeblastdb does not make either";
    for (format, more) in [
        ("0", ""),
        ("0", "-num_descriptions 2 -num_alignments 0"),
        ("0", "-num_descriptions 0 -num_alignments 2"),
        ("5", ""),
        ("6", ""),
    ] {
        let (status, err) = run(format, more);
        assert_ne!(status, 0, "{format} {more}");
        assert!(err.contains(REFUSAL), "{format} {more}: {err}");
    }
    for (format, more) in [
        ("0", "-num_descriptions 1 -num_alignments 1"),
        ("5", "-max_target_seqs 1"),
        ("6 qseqid evalue bitscore", ""),
        ("6 qseqid sallseqid sallacc sallgi", ""),
        ("18", ""),
    ] {
        let (status, err) = run(format, more);
        assert_eq!(status, 0, "{format} {more}: {err}");
    }
    let text = std::str::from_utf8(&archive).unwrap();
    let renamed = text.replace("\"Subject_2\"", "\"s2\"");
    let (status, out, err) = run_on(renamed.as_bytes(), "6 qseqid sseqid", "");
    assert_eq!(status, 0, "{err}");
    assert_eq!(out, b"q1\ts1\nq1\ts2\n");
    const GENBANK: &str = "genbank { accession \"AB000001\", version 1 }";
    let genbank = text.replace("local str \"Subject_2\"", GENBANK);
    let (status, out, err) = run_on(genbank.as_bytes(), "6", "");
    assert_eq!(status, 0, "{err}");
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "q1\ts1\t99.167\t120\t1\t0\t1\t120\t101\t220\t1.82e-61\t217\n\
         q1\tAB000001.1\t50.000\t120\t60\t0\t1\t120\t101\t220\t1.00e-20\t111\n"
    );
    const OWN_IDS: &str = "          id {\n            local str \"Subject_2\"\n          },";
    assert_eq!(text.matches(OWN_IDS).count(), 1);
    let both_ids = OWN_IDS.replace(
        "\"Subject_2\"\n",
        &format!("\"Subject_2\",\n            {GENBANK}\n"),
    );
    let both = text.replace(OWN_IDS, &both_ids);
    let (status, _, err) = run_on(both.as_bytes(), "6", "");
    assert_ne!(status, 0);
    assert!(err.contains(REFUSAL), "{err}");
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:474-532
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:219-227
// `SetSubjectId` makes the title of a Bioseq where its ids after `s_ReplaceLocalId` hold a
// `lcl|Subject_` id: a local id keeps its text with the flag, else takes the first word of the
// title descriptor.
#[test]
fn the_subject_id_reads_the_title_of_its_ids_after_s_replace_local_id() {
    let local = |text: &str| ParsedSeqId::Local(ObjectId::Str(text.as_bytes().to_vec()));
    let genbank = ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
        accession: Some(b"AB000001".to_vec()),
        version: Some(1),
        ..Default::default()
    });
    let s2 = [local("s2"), genbank.clone()];
    assert!(subject_id_reads_title(&s2, b"Subject_9 x", false));
    assert!(!subject_id_reads_title(&s2, b"Subject_9 x", true));
    let subject_2 = [local("Subject_2"), genbank.clone()];
    assert!(!subject_id_reads_title(&subject_2, b"s2 x", false));
    assert!(subject_id_reads_title(&subject_2, b"s2 x", true));
    assert!(subject_id_reads_title(&subject_2, b"", false));
    assert!(!subject_id_reads_title(&[genbank], b"Subject_9 x", false));
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2386-2575,4092-4095
// An untitled protein whose protein feature names it with punctuation alone takes that name as
// its title (`x_SetTitleFromProtein` strips the end only where another byte is left), which
// NCBI's `x_CleanAndCompress` reads past the end of. The pairwise report refuses such a subject
// shown as a record (`check_bioseq_record_title`) by its whole Bioseq's title: its title
// descriptor alone (none) would not be refused (in/bsrc_subj_p_mag.asn's Subject_3, a hit,
// with its title descriptor dropped and that feature added).
#[test]
fn a_record_subject_s_title_of_punctuation_is_its_whole_bioseq_s() {
    let annot = ", annot { { data ftable { { data prot { name { \", ,\" } }, \
                 location whole local str \"s1\" } } } }";
    let titles = titles_of(true, "", annot).expect("titles");
    assert!(titles.reads_past_end());
    assert!(
        !crate::report::defline::generate_defline(b"", true, false)
            .unwrap()
            .reads_past_end
    );
    let text = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/blast_formatter/in/bsrc_subj_p_mag.asn"
    ))
    .unwrap();
    let edit = |text: &str, old: &str, new: &str| {
        assert_eq!(text.matches(old).count(), 1, "{old}");
        text.replacen(old, new, 1)
    };
    let text = edit(&text, "},\n            title \"p3\"\n", "}\n");
    let text = edit(
        &text,
        "seq-data ncbieaa \"NRWEVCSKIKQLLDDGIHVV\"\n          }\n        }\n      },\n      \
         algorithm-options",
        "seq-data ncbieaa \"NRWEVCSKIKQLLDDGIHVV\"\n          },\n          annot { { data \
         ftable { { data prot { name { \", ,\" } }, location whole local str \"Subject_3\" } } \
         } }\n        }\n      },\n      algorithm-options",
    );
    let line: Vec<std::ffi::OsString> = ["-archive", "-", "-outfmt", "0"]
        .into_iter()
        .map(Into::into)
        .collect();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let status = super::super::run_with(&line, &mut text.as_bytes(), &mut out, &mut err);
    let err = String::from_utf8(err).unwrap();
    assert_ne!(status, 0, "{err}");
    assert!(
        err.contains(concat!(
            "a subject Bioseq with a title ",
            crate::report::defline::punctuation_title!("NCBI BLAST+ 2.17.0 crashes in outfmt 0")
        )),
        "{err}"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:926,1033-1035
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1977-1981
// The organism report refuses a protein subject Bioseq whose title LOSAT's makeblastdb does not
// make (`organism::print_object`): NCBI makes that title, whose end only decides whether it
// crashes, though the report drops the Bioseq (no Blast-def-line). in/bsrc_subj_p_mag.asn's
// Subject_3, a hit, untitled and with a protein feature located by an `equiv`: LOSAT's
// makeblastdb ends on that Bioseq (its length is not determined), and NCBI BLAST+ 2.17.0 prints
// the organism report without it and skips its alignment in `-outfmt 0` (probe I-D59m m18 E).
// A nucleotide's title is not refused there (rows bsrc_k2_*).
#[test]
fn the_organism_report_refuses_a_protein_whose_title_losat_does_not_make() {
    let text = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/blast_formatter/in/bsrc_subj_p_mag.asn"
    ))
    .unwrap();
    let edit = |text: &str, old: &str, new: &str| {
        assert_eq!(text.matches(old).count(), 1, "{old}");
        text.replacen(old, new, 1)
    };
    let text = edit(&text, "},\n            title \"p3\"\n", "}\n");
    let text = edit(
        &text,
        "seq-data ncbieaa \"NRWEVCSKIKQLLDDGIHVV\"\n          }\n        }\n      },\n      \
         algorithm-options",
        "seq-data ncbieaa \"NRWEVCSKIKQLLDDGIHVV\"\n          },\n          annot { { data \
         ftable { { data prot { name { \"kinase\" } }, location equiv { whole local str \
         \"Subject_3\" } } } } }\n        }\n      },\n      algorithm-options",
    );
    let line: Vec<std::ffi::OsString> = ["-archive", "-", "-outfmt", "18"]
        .into_iter()
        .map(Into::into)
        .collect();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let status = super::super::run_with(&line, &mut text.as_bytes(), &mut out, &mut err);
    let err = String::from_utf8(err).unwrap();
    assert_ne!(status, 0, "{err}");
    assert!(
        err.contains("a subject Bioseq whose title LOSAT's makeblastdb does not make either"),
        "{err}"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:264,498
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:474-532
// The titles of a request Bioseq are made only where the report may read them
// (`BioseqRecords::of`'s `read`), as NCBI makes a title only where its report reads it: one
// whose titles the report does not read has none, and no refusal where LOSAT does not make them.
#[test]
fn a_bioseq_whose_titles_the_report_does_not_read_has_none() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let refused =
        "descr { source { org { taxname \"Homo sapiens\" } } }, inst { repr raw, mol aa, \
                   length 0 }";
    let titled = "descr { title \"s3 three\" }, inst { repr raw, mol dna, length 4 }";
    let values: Vec<_> = [
        ("s1", refused),
        ("s2", refused),
        ("s3", titled),
        ("s4", titled),
    ]
    .iter()
    .map(|(id, rest)| {
        let text = format!("Bioseq ::= {{ id {{ local str \"{id}\" }}, {rest} }}");
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.expect("a Bioseq")
    })
    .collect();
    let subjects: Vec<Bioseq<'_>> = values
        .iter()
        .map(|value| Bioseq::of(V::new(named::BIOSEQ, value)))
        .collect();
    let scope = ScopeBioseqs::new(&[], &subjects, &LoaderRun::default(), false);
    let sources: Vec<SubjectSource> = (0..4).map(SubjectSource::Bioseq).collect();
    let records_of = |read: TitlesRead<'_>| {
        BioseqRecords::of(
            &sources,
            &scope,
            false,
            false,
            false,
            super::super::refusals::TABULAR_FORMATS,
            read,
        )
        .expect("records")
    };
    let lines = LinesRead {
        heading: true,
        ..LinesRead::default()
    };
    let some = records_of(TitlesRead::Shown {
        shown: &[true, false, true, false],
        reads_lines: true,
        lines: &|_| lines,
        ids: ShownIds {
            links: None,
            show_gis: false,
        },
    });
    let every = records_of(TitlesRead::Every);
    assert!(some.title_refusal(0).is_some() && every.title_refusal(0).is_some());
    assert_eq!(some.title_refusal(1), None);
    assert!(every.title_refusal(1).is_some());
    assert!(some.titles[2].is_some() && every.titles[2].is_some() && every.titles[3].is_some());
    assert!(some.titles[3].is_none());
}

/// A Bioseq with one definition line of its own (`NM_000101`), whose title LOSAT does not make.
const OWN_LINES: &str = "Bioseq ::= { id { local str \"s1\" }, descr { source { org { taxname \
     \"Homo sapiens\" } }, user { type str \"ASN1_BlastDefLine\", data { { label str \
     \"ASN1_BlastDefLine\", num 1, data oss { \
     '30803080A1803080A9803080A1801A094E4D5F3030303130310000A380\
     02010100000000000000000000A280020100000000000000'H } } } } }, \
     inst { repr raw, mol aa, length 0 } }";

/// A Bioseq with definition lines of its own whose title LOSAT does not make is refused for the
/// title where a part of an outfmt 0 to 4 report writes of the lines, and for nothing where only
/// the merged view reads them.
#[test]
fn own_lines_of_a_bioseq_without_a_title_are_refused_for_the_title() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let (value, posts) = read_document(OWN_LINES.as_bytes(), named::BIOSEQ, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.expect("a Bioseq");
    let subjects = [Bioseq::of(V::new(named::BIOSEQ, &value))];
    let scope = ScopeBioseqs::new(&[], &subjects, &LoaderRun::default(), false);
    let why = |lines: LinesRead| {
        let shown = TitlesRead::Shown {
            shown: &[true],
            reads_lines: true,
            lines: &|_| lines,
            ids: ShownIds {
                links: None,
                show_gis: false,
            },
        };
        let formats = super::super::refusals::PAIRWISE_FORMATS;
        let sources = [SubjectSource::Bioseq(0)];
        BioseqRecords::of(&sources, &scope, false, false, false, formats, shown)
            .map(|records| records.title_refusal(0).expect("no title"))
            .map_err(|error| format!("{error:#}"))
    };
    let not = LinesRead::default();
    let what = why(LinesRead {
        merged: true,
        ..not
    })
    .expect("lines of which nothing is written");
    for read in [
        LinesRead {
            heading: true,
            ..not
        },
        LinesRead {
            described: true,
            ..not
        },
    ] {
        let text = why(read).expect_err("a title that LOSAT does not make");
        assert!(text.contains(&format!("a subject Bioseq {what}")), "{text}");
    }
}

/// Where a part of an outfmt 0 to 4 report reads definition lines (`TitlesRead::Shown`'s
/// `reads_lines`), each shown Bioseq is walked for lines of its own, and what the report reads of
/// them is asked of one that has them; where none does, no Bioseq is walked and nothing is asked.
#[test]
fn a_report_that_reads_no_lines_walks_no_bioseq_for_them() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let plain = "Bioseq ::= { id { local str \"s2\" }, inst { repr raw, mol aa, length 0 } }";
    let values = [OWN_LINES, plain, plain].map(|text| {
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.expect("a Bioseq")
    });
    let subjects = values
        .each_ref()
        .map(|value| Bioseq::of(V::new(named::BIOSEQ, value)));
    let sources = [0, 1, 2].map(SubjectSource::Bioseq);
    for reads_lines in [true, false] {
        let scope = ScopeBioseqs::new(&[], &subjects, &LoaderRun::default(), false);
        let asked = RefCell::new(Vec::new());
        let lines = |at: usize| {
            asked.borrow_mut().push(at);
            LinesRead::default()
        };
        let shown = TitlesRead::Shown {
            shown: &[true, true, false],
            reads_lines,
            lines: &lines,
            ids: ShownIds {
                links: None,
                show_gis: false,
            },
        };
        let formats = super::super::refusals::PAIRWISE_FORMATS;
        let records = BioseqRecords::of(&sources, &scope, false, false, false, formats, shown)
            .expect("records");
        assert!(records.own_lines.is_empty());
        let held = scope.deflines_held.borrow();
        let walked: Vec<bool> = held
            .asked
            .iter()
            .map(|&asked| asked != DeflinesHeld::NOT_ASKED)
            .collect();
        let expected = if reads_lines {
            (vec![true, true, false], vec![0])
        } else {
            (Vec::new(), Vec::new())
        };
        assert_eq!((walked, asked.into_inner()), expected);
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:522-532,828-840
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:219-227
// The tabular rows read the generated title of a Bioseq that they print only through its subject
// id (`TitlesRead::SubjectIds`): a `lcl|Subject_` id alone only where they print a field of
// `SetSubjectId`; a `gnl|BL_ORD_ID` id among ids without a local one for every row (its parsed
// subject's `tabular_ids` reads it), refused only where they print such a field. No other title
// is made: not of an `sNNN` local id, an accession, or a Bioseq that the rows do not print.
#[test]
fn the_rows_make_a_title_only_where_their_subject_id_reads_it() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let refused =
        "descr { source { org { taxname \"Homo sapiens\" } } }, inst { repr raw, mol aa, \
                   length 0 }";
    let titled = "descr { title \"x one\" }, inst { repr raw, mol dna, length 4 }";
    let bl_ord = |n: u32| format!("general {{ db \"BL_ORD_ID\", tag id {n} }}");
    let bioseqs = [
        ("local str \"Subject_1\"".to_string(), titled),
        ("local str \"s2\"".to_string(), titled),
        ("local str \"Subject_3\"".to_string(), refused),
        (bl_ord(4), titled),
        (bl_ord(5), refused),
        (
            "genbank { accession \"AB000006\", version 1 }".to_string(),
            titled,
        ),
    ];
    let values: Vec<_> = bioseqs
        .iter()
        .map(|(id, rest)| {
            let text = format!("Bioseq ::= {{ id {{ {id} }}, {rest} }}");
            let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
            assert!(posts.is_empty(), "{posts:?}");
            value.expect("a Bioseq")
        })
        .collect();
    let subjects: Vec<Bioseq<'_>> = values
        .iter()
        .map(|value| Bioseq::of(V::new(named::BIOSEQ, value)))
        .collect();
    let scope = ScopeBioseqs::new(&[], &subjects, &LoaderRun::default(), false);
    let sources: Vec<SubjectSource> = (0..6).map(SubjectSource::Bioseq).collect();
    // Whether each Bioseq has titles, and whether it is refused, by subject index.
    let read = |titles_read: TitlesRead<'_>| {
        let records = BioseqRecords::of(
            &sources,
            &scope,
            true,
            false,
            false,
            super::super::refusals::TABULAR_FORMATS,
            titles_read,
        )
        .expect("records");
        let made: Vec<bool> = (0..6).map(|at| records.titles_of(at).is_some()).collect();
        let refused: Vec<bool> = (0..6)
            .map(|at| records.title_refusal(at).is_some())
            .collect();
        (made, refused)
    };
    let rows = |printed: &[bool], subject_ids| {
        read(TitlesRead::SubjectIds {
            printed,
            subject_ids,
            deflines: true,
        })
    };
    let none = vec![false; 6];
    let refused_ones = vec![false, false, true, false, true, false];
    assert_eq!(
        rows(&[true; 6], true),
        (
            vec![true, false, false, true, false, false],
            refused_ones.clone()
        )
    );
    assert_eq!(
        rows(&[true; 6], false),
        (vec![false, false, false, true, false, false], none.clone())
    );
    assert_eq!(rows(&[false; 6], true), (none.clone(), none));
    // Where the report reads every title, each Bioseq has them or is refused.
    assert_eq!(
        read(TitlesRead::Every),
        (vec![true, true, false, true, false, true], refused_ones)
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:474-505,522-532
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:219-227
// The subject id of a -subject Bioseq with `lcl|Subject_1` among other ids: `s_ReplaceLocalId`
// keeps the local id of an untitled Bioseq, then `GetSeqIdList` puts the first word of the
// Bioseq's generated title in the place of each `lcl|Subject_` or `gnl|BL_ORD_ID` id, which an
// untitled Bioseq's BioSource names (NCBI BLAST+ 2.17.0, `-outfmt "6 sseqid stitle salltitles
// sallseqid"` with and without `-parse_deflines`: `gi|123456|Homo`, `Homo`; a protein's
// `unnamed`). Without a source the generated title is empty and the id stays.
#[test]
fn a_subject_local_id_among_other_ids_takes_the_generated_title_s_first_word() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let source = "descr { source { org { taxname \"Homo sapiens\", db { { db \"taxon\", \
                  tag id 9606 } } } } }, ";
    let ord_id = "general { db \"BL_ORD_ID\", tag id 7 }";
    let cases = [
        ("gi 123456", source, "dna", "gi|123456|Homo"),
        (ord_id, source, "dna", "Homo"),
        (
            "general { db \"TESTDB\", tag str \"x1\" }",
            source,
            "dna",
            "Homo",
        ),
        (ord_id, source, "aa", "unnamed"),
        ("gi 123456", "", "dna", "gi|123456|Subject_1"),
        (
            "genbank { accession \"AB000001\", version 1 }",
            source,
            "dna",
            "gb|AB000001.1|",
        ),
    ];
    let values: Vec<_> = cases
        .iter()
        .map(|(other, descr, mol, _)| {
            let text = format!(
                "Bioseq ::= {{ id {{ local str \"Subject_1\", {other} }}, {descr}\
                 inst {{ repr raw, mol {mol}, length 4 }} }}"
            );
            let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
            assert!(posts.is_empty(), "{posts:?}");
            value.expect("a Bioseq")
        })
        .collect();
    let subjects: Vec<Bioseq<'_>> = values
        .iter()
        .map(|value| Bioseq::of(V::new(named::BIOSEQ, value)))
        .collect();
    let scope = ScopeBioseqs::new(&[], &subjects, &LoaderRun::default(), false);
    let sources: Vec<SubjectSource> = (0..cases.len()).map(SubjectSource::Bioseq).collect();
    let printed = vec![true; cases.len()];
    for believe in [false, true] {
        let records = BioseqRecords::of(
            &sources,
            &scope,
            believe,
            false,
            false,
            super::super::refusals::TABULAR_FORMATS,
            TitlesRead::SubjectIds {
                printed: &printed,
                subject_ids: true,
                deflines: true,
            },
        )
        .expect("records");
        for (at, (other, _, mol, sseqid)) in cases.iter().enumerate() {
            let subject = &records.replaced[at]
                .as_ref()
                .expect("a replaced local id")
                .subject;
            let [id, _, _] = subject
                .tabular_ids(*mol == "aa")
                .expect("ids")
                .expect("found");
            assert_eq!(
                String::from_utf8(id).unwrap(),
                *sseqid,
                "{other} {mol}, -parse_deflines {believe}"
            );
        }
    }
}

/// The handles that a later object starts with (`LoaderRun::earlier_unpacked`): the unpacked
/// accessions of the ids that the earlier objects' loads and found lookups registered, not the
/// current object's, and none of a lookup that NCBI's report does not make (`unregistered`;
/// review R-WKF-1 H1 and H2, archives MG0 and MU).
#[test]
fn earlier_unpacked_holds_the_earlier_objects_registered_ids() {
    let format = super::super::refusals::TABULAR_FORMATS;
    let text = |accession: &[u8], name: Option<&[u8]>| crate::seqid::model::TextseqId {
        accession: Some(accession.to_vec()),
        name: name.map(<[u8]>::to_vec),
        ..Default::default()
    };
    let namex = ParsedSeqId::Genbank(text(b"AB34", Some(b"NAMEX")));
    let namey = ParsedSeqId::Genbank(text(b"ABXY", Some(b"NAMEY")));
    let looked = ParsedSeqId::Pir(text(b"CD99", Some(b"CDNAME")));
    let packed = ParsedSeqId::Genbank(text(b"AB000011", None));
    let tree = |id: &ParsedSeqId| crate::seqid::mask_handle::unpacked_accession(id).unwrap().0;
    let database: LoaderDatabase = (b"db".to_vec(), true);
    let run = LoaderRun::default();
    run.note_load_in(&database, 3, [&namex, &packed]);
    // A lookup that NCBI's report does not make registers nothing; a made one does.
    run.unregistered(|| run.resolve_in(&database, &namey, Some(4), format))
        .unwrap();
    assert!(!run.state.borrow().unread);
    run.resolve_in(&database, &looked, Some(5), format).unwrap();
    assert!(run.earlier_unpacked(u32::MAX).is_empty());
    run.next_object();
    let mut earlier = run.earlier_unpacked(u32::MAX);
    earlier.sort();
    let mut expected = vec![
        (tree(&namex), b"AB34".to_vec().into_boxed_slice()),
        (tree(&looked), b"CD99".to_vec().into_boxed_slice()),
    ];
    expected.sort();
    assert_eq!(earlier, expected);
    // Of the trees asked alone (`UnpackedAccessions::in_trees`).
    assert_eq!(
        run.earlier_unpacked(1 << tree(&looked)),
        [(tree(&looked), b"CD99".to_vec().into_boxed_slice())]
    );
    // Object 2 notes a load: object 3 starts with it too; object 2 itself does not.
    run.note_load_in(&database, 4, [&namey]);
    assert_eq!(run.earlier_unpacked(u32::MAX).len(), 2);
    run.next_object();
    assert_eq!(run.earlier_unpacked(u32::MAX).len(), 3);
}

/// A report's read of a subject builds the classes of definition lines
/// (`SubjectSource::builds_deflines`, noted by `LoaderRun::note_subjects_read`) for a database
/// sequence at any read, and for a query Bioseq or a `-subject` Bioseq only where the read
/// extracts the binary definition lines that the Bioseq holds (`SubjectRead::Extracts`,
/// `writedb::deflines::request_deflines_field`: the first user object of type `ASN1_BlastDefLine`
/// whose first field holds octet strings, as `CSeqDB::ExtractBlastDefline` deserializes them); the
/// loader finds no OID for an id that no Bioseq holds and builds none for it (NCBI 2.17.0, rows
/// `*_bdl_def_line` of tests/blast_formatter/cases.tsv); the note lasts until the next object. The
/// scope walks a Bioseq's descriptors once, at the first ask for that Bioseq alone, and keeps what
/// it finds, a refusal too (`ScopeBioseqs::deflines_field`); a scope whose Bioseqs hold none
/// answers no for each of them.
#[test]
fn a_database_sequence_builds_the_definition_lines_at_every_read_a_bioseq_only_where_extracted() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::parse::seq_id_from_text;
    let id =
        seq_id_from_text(b"gb|X12345.1|", parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id");
    let held = SubjectSource::Database {
        oid: 0,
        ordinal: 0,
        header: ReportedHeader::Parsed(std::sync::Arc::new(
            crate::report::db_subject::ParsedSubject::new(DeflineSet {
                deflines: vec![BlastDefline {
                    ids: vec![id],
                    ..BlastDefline::default()
                }],
                utf8: false,
            })
            .unwrap(),
        )),
    };
    let unheld = SubjectSource::no_bioseq(&ParsedSeqId::Local(ObjectId::Str(b"fill9".to_vec())))
        .expect("a local id, for which NCBI asks no server");
    let seq = |id: &str, descr: &str| {
        format!(
            "seq {{ id {{ local str \"{id}\" }}, descr {{ {descr} }}, inst {{ repr raw, mol aa, \
             length 4, seq-data ncbieaa \"MKVL\" }} }}"
        )
    };
    let user =
        |kind: &str, first: &str| format!("user {{ type str \"{kind}\", data {{ {first} }} }}");
    let octets = |hex: &str| {
        format!("{{ label str \"ASN1_BlastDefLine\", num 1, data oss {{ '{hex}'H }} }}")
    };
    let text = "{ label str \"ASN1_BlastDefLine\", data str \"x\" }";
    let defline_user = |hex: &str| user("ASN1_BlastDefLine", &octets(hex));
    let seqs = [
        seq("q0", "title \"plain\""),
        seq("q1", &defline_user("30")),
        seq("s0", "title \"plain\""),
        // NCBI walks on past a user object of the type whose first field holds no octets.
        seq(
            "s1",
            &format!(
                "{}, {}",
                user("ASN1_BlastDefLine", text),
                defline_user("31")
            ),
        ),
        seq("s2", &user("CFastaReader", &octets("30"))),
        seq("s3", &user("ASN1_BlastDefLine", text)),
        // An object without a field, whose Bioseq LOSAT refuses where a report reads the lines.
        seq("s4", &user("ASN1_BlastDefLine", "")),
    ];
    let set_text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(set_text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let bioseq = |n: usize| {
        Bioseq::of(
            set.field(member::bioseq_set::SEQ_SET)
                .item(n)
                .unwrap()
                .choice()
                .1,
        )
    };
    let queries = [
        QueryEntry::new(bioseq(0), true),
        QueryEntry::new(bioseq(1), true),
    ];
    let subjects: Vec<Bioseq<'_>> = (2..seqs.len()).map(bioseq).collect();
    let scope = ScopeBioseqs::new(&queries, &subjects, &LoaderRun::default(), false);
    let (loads, extracts) = (SubjectRead::Loads, SubjectRead::Extracts(&scope));
    // The Bioseqs walked so far: the two queries', then the `-subject` ones.
    let walked = |scope: &ScopeBioseqs<'_, '_>| -> Vec<bool> {
        let held = scope.deflines_held.borrow();
        held.asked
            .iter()
            .map(|&asked| asked != DeflinesHeld::NOT_ASKED)
            .collect()
    };
    // A load asks the scope nothing; a read that extracts walks the Bioseq that it reads alone.
    assert!(!SubjectSource::Bioseq(1).builds_deflines(loads));
    assert!(walked(&scope).is_empty());
    assert!(SubjectSource::Bioseq(1).builds_deflines(extracts));
    assert_eq!(
        walked(&scope),
        [false, false, false, true, false, false, false]
    );
    let holding = [SubjectSource::Query(1), SubjectSource::Bioseq(1)];
    let others = [
        unheld,
        SubjectSource::Query(0),
        SubjectSource::Bioseq(0),
        SubjectSource::Bioseq(2),
        SubjectSource::Bioseq(3),
    ];
    assert!(held.builds_deflines(loads) && held.builds_deflines(extracts));
    assert!(holding
        .iter()
        .all(|source| source.builds_deflines(extracts)));
    assert!(!holding.iter().any(|source| source.builds_deflines(loads)));
    for how in [loads, extracts] {
        assert!(!others.iter().any(|source| source.builds_deflines(how)));
    }
    let run = LoaderRun::default();
    run.note_subjects_read(&others, extracts);
    run.note_subjects_read(&holding, loads);
    assert!(!run.subjects_read());
    run.note_subjects_read(others.iter().chain([&holding[0]]), extracts);
    assert!(run.subjects_read());
    run.next_object();
    assert!(!run.subjects_read());
    run.note_subject_read(&holding[1], loads);
    assert!(!run.subjects_read());
    run.note_subject_read(&holding[1], extracts);
    assert!(run.subjects_read());
    run.next_object();
    run.note_subject_read(&held, loads);
    assert!(run.subjects_read());
    // What the walk of each Bioseq found, its own octets, and a refusal as a value.
    let field_of = |at: usize| {
        crate::writedb::deflines::request_deflines_field(bioseq(at).value().value)
            .expect("an ASN1_BlastDefLine object")
    };
    for (source, at) in holding.iter().zip([1, 3]) {
        assert!(field_of(at).is_ok());
        assert_eq!(scope.deflines_field(source), Some(field_of(at)));
    }
    assert_ne!(field_of(1), field_of(3));
    for _ in 0..2 {
        assert!(SubjectSource::Bioseq(4).builds_deflines(extracts));
        assert!(field_of(6).is_err());
        assert_eq!(
            scope.deflines_field(&SubjectSource::Bioseq(4)),
            Some(field_of(6))
        );
    }
    assert!(others
        .iter()
        .chain([&held])
        .all(|source| scope.deflines_field(source).is_none()));
    assert_eq!(walked(&scope), [true; 7]);
    assert_eq!(scope.deflines_held.borrow().found.len(), 3);
    // A scope whose Bioseqs hold none: no read of them builds the class.
    let plain_queries = [QueryEntry::new(bioseq(0), true)];
    let plain_subjects = [bioseq(2), bioseq(4), bioseq(5)];
    let plain = ScopeBioseqs::new(
        &plain_queries,
        &plain_subjects,
        &LoaderRun::default(),
        false,
    );
    let sources = [
        SubjectSource::Query(0),
        SubjectSource::Bioseq(0),
        SubjectSource::Bioseq(1),
        SubjectSource::Bioseq(2),
    ];
    assert!(!sources
        .iter()
        .any(|source| source.builds_deflines(SubjectRead::Extracts(&plain))));
    assert_eq!(walked(&plain), [true; 4]);
    assert!(plain.deflines_held.borrow().found.is_empty());
}

/// What a prefetch that a lookup's throw ended leaves for the later objects (line DBID
/// pig-bf-throws; NCBI BLAST+ 2.17.0, rows `pigl_ids_6e` and `pigl_ids_0`): each database sequence
/// that it may have loaded is unsure (`LoaderRun::note_loads_unsure`), and an id of it that the
/// database's lookup answers otherwise is refused, until a report reads the sequence, in the same
/// object (at any of its reads, not the first alone) or a later one.
#[test]
fn a_load_beside_a_prefetch_s_throw_is_unsure_until_a_report_reads_it() {
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    let format = super::super::refusals::TABULAR_FORMATS;
    let database: LoaderDatabase = (b"db".to_vec(), true);
    let id = |oid: u32| ParsedSeqId::Gi(1000 + i64::from(oid));
    let source = |oid: u32| SubjectSource::Database {
        oid,
        ordinal: 0,
        header: ReportedHeader::Parsed(std::sync::Arc::new(
            crate::report::db_subject::ParsedSubject::new(DeflineSet {
                deflines: vec![BlastDefline {
                    ids: vec![id(oid)],
                    ..BlastDefline::default()
                }],
                utf8: false,
            })
            .unwrap(),
        )),
    };
    let sources = [source(1), source(2), source(3)];
    let run = LoaderRun::default();
    // An object whose prefetch throws, over the sequences `oids`.
    let throwing = |oids: std::ops::RangeInclusive<u32>| {
        for oid in oids.clone() {
            run.note_load_in(&database, oid, [&id(oid)]);
        }
        run.note_loads_unsure(oids, Unsure::Prefetch);
    };
    // The OID for the id of `oid` that the database's lookup does not find; `None`: refused.
    let later = |oid: u32| match run.resolve_in(&database, &id(oid), None, format) {
        Ok(given) => Some(given.expect("an id that an earlier load registered")),
        Err(error) => {
            assert!(error.to_string().contains(LOADED_BEFORE_THROW), "{error}");
            None
        }
    };
    throwing(1..=3);
    assert!(run.subjects_read_unsure() && !run.reads_noted());
    // The report of the first query reads sequence 1, that of the second sequence 2.
    run.note_subjects_read(&sources[..1], SubjectRead::Loads);
    assert!(run.subjects_read() && !run.subjects_read_unsure());
    assert!(!run.reads_noted());
    run.note_subjects_read(&sources[1..2], SubjectRead::Loads);
    assert!(!run.reads_noted());
    run.next_object();
    assert_eq!([later(1), later(2), later(3)], [Some(1), Some(2), None]);
    // The database's own answer is the same sequence: loaded or not, NCBI gives it.
    assert_eq!(
        run.resolve_in(&database, &id(3), Some(3), format).ok(),
        Some(Some(3))
    );
    // A second throw over the same sequences changes nothing.
    throwing(1..=3);
    run.next_object();
    assert_eq!([later(1), later(2), later(3)], [Some(1), Some(2), None]);
    // A read of each sequence left leaves nothing to note, and the load is sure from then on.
    throwing(3..=3);
    run.note_subject_read(&sources[2], SubjectRead::Loads);
    assert!(run.reads_noted());
    run.next_object();
    assert!(!run.reads_noted() && !run.subjects_read_unsure());
    assert_eq!([later(1), later(2), later(3)], [Some(1), Some(2), Some(3)]);
    // No prefetch, and rows that load no subject (rows `pigl_unread_*`): the classes of the
    // definition lines are not built, and NCBI's map holds no id of them: the database's lookup
    // decides (`None`), whether it finds another sequence (rows `pigl_dup_*`), none or throws. A
    // sequence that an earlier object loaded for certain stays so.
    run.note_load_in(&database, 3, [&id(3)]);
    run.note_load_in(&database, 4, [&id(4)]);
    run.note_loads_unsure(3..=4, Unsure::Rows);
    assert!(!run.subjects_read() && !run.subjects_read_unsure() && !run.reads_noted());
    run.next_object();
    assert_eq!(later(3), Some(3));
    for found in [None, Some(4), Some(5)] {
        let given = run.resolve_in(&database, &id(4), found, format);
        assert_eq!(given.ok(), Some(None), "{found:?}");
    }
    // The answer for the id of `oid` whose lookup in the database throws; `Err`: refused.
    let thrown = |oid: u32| {
        let name = (database.0.as_slice(), database.1);
        let given = run.resolve(name, &id(oid), &Err(()), format);
        given.map_err(|error| assert!(error.to_string().contains(LOADED_BEFORE_THROW), "{error}"))
    };
    assert_eq!([thrown(3), thrown(4)], [Ok(Some(3)), Ok(None)]);
    // A prefetch's throw over it decides, whichever comes first.
    throwing(4..=4);
    run.next_object();
    assert_eq!((thrown(4), later(4)), (Err(()), None));
    run.note_load_in(&database, 4, [&id(4)]);
    run.note_loads_unsure(4..=4, Unsure::Rows);
    run.next_object();
    assert_eq!((thrown(4), later(4)), (Err(()), None));
}

/// The loads of a table's rows register every id of every definition line of their sequences for a
/// later id whose lookup in the database throws (`PrePass::registered_before`, rows `pigl_ac_*`).
/// An id of two sequences tells none, nor does one that the loader's map of 1000 handles may have
/// dropped.
#[test]
fn a_row_load_registers_every_id_of_its_sequence() {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::parse::seq_id_from_text;
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let key = |text: &str| ScopeHandle::of(&id(text)).expect("a key");
    let subject = |lines: &[&str]| {
        ParsedSubject::new(DeflineSet {
            deflines: lines
                .iter()
                .map(|text| BlastDefline {
                    ids: vec![id(text)],
                    ..BlastDefline::default()
                })
                .collect(),
            utf8: false,
        })
        .unwrap()
    };
    let mut loads = RowLoads::default();
    loads.add(7, &subject(&["gnl|ZZZ|zz", "gnl|PIG|abc"]));
    assert_eq!(loads.ids.get(&key("gnl|PIG|abc")), Some(&Some(7)));
    // The same sequence again, then another one with one of its ids.
    loads.add(7, &subject(&["gnl|PIG|abc", "gnl|ZZZ|zz"]));
    assert_eq!(loads.ids.get(&key("gnl|PIG|abc")), Some(&Some(7)));
    loads.add(8, &subject(&["gnl|AAA|a", "gnl|PIG|abc"]));
    assert_eq!(loads.ids.get(&key("gnl|PIG|abc")), Some(&None));
    assert_eq!(loads.ids.get(&key("gnl|PIG|xyz")), None);
    assert_eq!(loads.holder(&key("gnl|PIG|abc")), Err(SCOPE_ELSEWHERE));
    for tag in loads.ids.len()..MAP_HANDLES {
        assert_eq!(loads.holder(&key("gnl|ZZZ|zz")), Ok(Some(7)));
        let text = format!("gnl|M|m{tag}");
        loads.add(100, &subject(&[text.as_str()]));
    }
    assert_eq!(loads.holder(&key("gnl|ZZZ|zz")), Err(LOADED_BEFORE));
    assert_eq!(loads.holder(&key("gnl|PIG|xyz")), Ok(None));
}

/// An id that the walk's map of 1000 handles dropped is refused where a subject that the report
/// read holds it (`Subjects::registered`): not where no report read the subject.
#[test]
fn a_subject_that_a_report_read_holds_the_ids_of_its_lines() {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    use crate::seqid::{BlastDefline, DeflineSet};
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let subject = ParsedSubject::new(DeflineSet {
        deflines: vec![BlastDefline {
            ids: vec![id("gnl|ZZZ|zz")],
            ..BlastDefline::default()
        }],
        utf8: false,
    });
    let mut subjects = Subjects::default();
    subjects.sources.push(SubjectSource::Database {
        oid: 0,
        ordinal: 0,
        header: ReportedHeader::Parsed(Arc::new(subject.unwrap())),
    });
    let holds = |text: &str| {
        let key = ScopeHandle::of(&id(text));
        subjects.read_holds(|read| ScopeHandle::of(read.alignment_id()) == key)
    };
    assert!(holds("gnl|ZZZ|zz") && !holds("gnl|PIG|abc"));
    subjects.unnoted.insert(0);
    assert!(!subjects.read_holds(|_| true));
}

/// The display id that a hit's "use this seqid" list gives a description line is one of another
/// sequence only where a read of the report found another sequence of the database by it
/// (`Subjects::display_id_elsewhere`): not where no list names another line, where nothing was
/// found by that id, where the same sequence was, nor where no read noted the subject found.
#[test]
fn the_display_id_of_a_list_is_elsewhere_where_it_found_another_sequence() {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    use crate::seqid::{BlastDefline, DeflineSet};
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let parsed = |texts: &[&str]| {
        let line = |text: &&str| BlastDefline {
            ids: vec![id(text)],
            ..BlastDefline::default()
        };
        let deflines = texts.iter().map(line).collect();
        let set = DeflineSet {
            deflines,
            utf8: false,
        };
        Arc::new(ParsedSubject::new(set).expect("a subject"))
    };
    let source = |ordinal, subject: &Arc<ParsedSubject>| SubjectSource::Database {
        oid: ordinal,
        ordinal,
        header: ReportedHeader::Parsed(Arc::clone(subject)),
    };
    let subject = parsed(&["gb|A00001.1|", "gb|A00002.1|"]);
    let mut subjects = Subjects {
        sources: vec![
            source(0, &subject),
            source(1, &parsed(&["gb|A00002.1|"])),
            source(0, &parsed(&["gb|A00002.1|", "gb|A00001.1|"])),
        ],
        ..Default::default()
    };
    let second = subject.under_hit_lists(&[], &[&b"seqid:A00002.1"[..]]);
    let first = subject.under_hit_lists(&[], &[&b"seqid:A00001.1"[..]]);
    let handle = handle_key(&id("gb|A00002.1|")).expect("a handle");
    assert!(!subjects.display_id_elsewhere(0, &second));
    subjects.by_handle.insert(handle, 1);
    assert!(subjects.display_id_elsewhere(0, &second));
    assert!(!subjects.display_id_elsewhere(0, &first));
    assert!(!subjects.display_id_elsewhere(0, &subject));
    subjects.unnoted.insert(1);
    assert!(!subjects.display_id_elsewhere(0, &second));
    // Another subject of the same sequence.
    subjects.by_handle.insert(handle, 2);
    assert!(!subjects.display_id_elsewhere(0, &second));
}

/// A subject's first-look moment (`Subjects::looked_at`) is kept only where a lookup of its
/// display id can ask the handles: a parsed database sequence one of whose definition lines' ids
/// asks them (`display_asks`, `relation::asks_name_blockers`); for the others a lookup sees the
/// same at any moment (line RG-F3 item WKF's cost round: no per-subject moment in archive M1).
#[test]
fn display_asks_only_where_a_definition_line_id_asks_the_handles() {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::parse::seq_id_from_text;
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let source = |lines: &[&[&str]]| SubjectSource::Database {
        oid: 0,
        ordinal: 0,
        header: ReportedHeader::Parsed(std::sync::Arc::new(
            crate::report::db_subject::ParsedSubject::new(DeflineSet {
                deflines: lines
                    .iter()
                    .map(|ids| BlastDefline {
                        ids: ids.iter().map(|text| id(text)).collect(),
                        ..BlastDefline::default()
                    })
                    .collect(),
                utf8: false,
            })
            .unwrap(),
        )),
    };
    assert!(display_asks(&source(&[&["pir|AB12|"]])));
    assert!(display_asks(&source(&[&["gb|X12345.1|"], &["prf|AB12|"]])));
    assert!(!display_asks(&source(&[&["sp|P10001.1|N1_HUMAN"]])));
    assert!(!display_asks(&source(&[
        &["pir||S12345"],
        &["pir|AB12.1|"]
    ])));
    assert!(!display_asks(&SubjectSource::Bioseq(0)));
}

/// The Seq-ids that a tabular row looks up, in order ([`RowLookups`], read by the object's replay
/// and by the row's reads), one field list per class: the id blocks' (query, then subject), the
/// letters' where both blocks found a Bioseq (query, then subject; not for `pident` under
/// BLASTN's `SetNoFetch`; `nident` alone only with identities), then a Std-seg's frames'. A
/// letters' lookup that finds no Bioseq ends the object, as a frame's of a row on the minus
/// strand does (line RG-F3 item WKF-L3, review 7 M-1).
#[test]
fn a_tabular_row_looks_up_its_ids_then_its_letters_then_its_frames() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named, Value};
    let value = |text: &str| {
        let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.unwrap()
    };
    let scores = |num_ident: u32| {
        format!(
            "score {{ {{ id str \"score\", value int 8 }}, {{ id str \"e_value\", value real {{ \
             2, 10, -3 }} }}, {{ id str \"bit_score\", value real {{ 165, 10, -1 }} }}, {{ id str \
             \"num_ident\", value int {num_ident} }} }}"
        )
    };
    let dense = |num_ident| {
        value(&format!(
            "Seq-align ::= {{ type partial, dim 2, {}, segs denseg {{ dim 2, numseg 1, ids {{ \
             local str \"q1\", local str \"s1\" }}, starts {{ 0, 0 }}, lens {{ 4 }} }} }}",
            scores(num_ident)
        ))
    };
    // A blastx Std-seg: its query on the minus strand.
    let std_seg = value(&format!(
        "Seq-align ::= {{ type partial, dim 2, {}, segs std {{ {{ dim 2, loc {{ int {{ from 0, \
         to 8, strand minus, id local str \"q1\" }}, int {{ from 0, to 2, id local str \"s1\" }} \
         }} }} }} }}",
        scores(3)
    ));
    // The rows looked up (0: query, 1: subject) where the n-th lookup finds a Bioseq as
    // `found[n]` says (true past its end), and whether the object's lookups go on.
    let walk = |fields: &str, blastn: bool, align: &Value, found: &[bool]| {
        let spec = TabularSpec::of_formatter(&FormatChoice {
            number: 6,
            spec: fields.as_bytes().to_vec(),
            delimiter: Vec::new(),
        })
        .expect("a tabular format");
        let read = read_set(&[V::new(named::SEQ_ALIGN, align)], false);
        let mut rows = Vec::new();
        let on = RowLookups::of(&spec, blastn, false).walk(&read[0], |row, _| {
            rows.push(row);
            found.get(rows.len() - 1).copied().unwrap_or(true)
        });
        (rows, on)
    };
    let gapped = dense(7);
    // The id blocks alone.
    assert_eq!(
        walk("qseqid sseqid", false, &gapped, &[]),
        (vec![0, 1], true)
    );
    assert_eq!(walk("sseqid length", false, &gapped, &[]), (vec![1], true));
    // The letters after the id blocks, where both found a Bioseq.
    assert_eq!(
        walk("qseqid qseq", false, &gapped, &[]),
        (vec![0, 0, 1], true)
    );
    assert_eq!(
        walk("qseqid sseqid sseq", false, &gapped, &[false]),
        (vec![0, 1], true)
    );
    // `pident` reads the letters but under BLASTN's `SetNoFetch`.
    assert_eq!(
        walk("qseqid pident", false, &gapped, &[]),
        (vec![0, 0, 1], true)
    );
    assert_eq!(walk("qseqid pident", true, &gapped, &[]), (vec![0], true));
    assert_eq!(
        walk("qseqid btop", true, &gapped, &[]),
        (vec![0, 0, 1], true)
    );
    // `nident` alone opens the counts' block only with identities.
    assert_eq!(walk("nident", false, &gapped, &[]), (vec![0, 1], true));
    assert_eq!(walk("nident", false, &dense(0), &[]), (vec![], true));
    assert_eq!(walk("nident", true, &gapped, &[]), (vec![], true));
    // A letters' lookup that finds no Bioseq ends the object.
    assert_eq!(
        walk("sseq", false, &gapped, &[true, false]),
        (vec![0, 1], false)
    );
    // A Std-seg's frames after its letters; `sframe` alone opens no counts' block.
    assert_eq!(
        walk("qseq qframe sframe", false, &std_seg, &[]),
        (vec![0, 1, 0, 1], true)
    );
    assert_eq!(walk("qframe", false, &std_seg, &[]), (vec![0], true));
    assert_eq!(walk("sframe", false, &std_seg, &[]), (vec![], true));
    assert_eq!(walk("qframe sframe", false, &gapped, &[]), (vec![], true));
    // A frame's lookup that finds no Bioseq ends the object on the minus strand only.
    assert_eq!(
        walk("qframe sframe", false, &std_seg, &[false]),
        (vec![0], false)
    );
    assert_eq!(
        walk("qframe sframe", false, &std_seg, &[true, false]),
        (vec![0, 1], true)
    );
}

/// The object's one table ([`Handles`]): a handle's number is by its [`ScopeHandle`], never by
/// the own keys, which Seq-ids of two handles share (`id 5` and `str "5"`, `gb|X.1|` and
/// `gb|X.1|NAME`); a Seq-id's entry is made at its first ask alone.
#[test]
fn a_table_numbers_handles_by_their_key_and_makes_each_entry_once() {
    use crate::seqid::model::{GiimportId, TextseqId};
    let text = |accession: &[u8], name: Option<&[u8]>, version| TextseqId {
        accession: Some(accession.to_vec()),
        name: name.map(<[u8]>::to_vec),
        release: None,
        version,
    };
    let genbank = |accession: &[u8], name, version| {
        ParsedSeqId::Genbank(text(accession, name, Some(version)))
    };
    let named = |text: &[u8]| ParsedSeqId::Local(ObjectId::Str(text.to_vec()));
    let ids = [
        ParsedSeqId::Local(ObjectId::Id(5)),
        named(b"5"),
        named(b"Query_a"),
        named(b"QUERY_A"),
        genbank(b"AB000001", None, 1),
        genbank(b"AB000001", Some(b"NAME"), 1),
        genbank(b"ab000001", None, 1),
        genbank(b"AB000001", None, 2),
        ParsedSeqId::Embl(text(b"AB000001", None, Some(1))),
        ParsedSeqId::Gi(5),
        ParsedSeqId::Gi(i64::from(u32::MAX) + 5),
        named(&[b'L'; 300]),
        // Without a handle: each lookup is made again.
        ParsedSeqId::Giim(GiimportId {
            id: 5,
            db: None,
            release: None,
        }),
    ];
    let keys: Vec<_> = ids.iter().map(ScopeHandle::of).collect();
    let own = |id: &ParsedSeqId| OwnKeys::of(id).keys().to_vec();
    assert_eq!(own(&ids[0]), own(&ids[1]));
    assert_eq!(own(&ids[4]), own(&ids[5]));
    let mut table = Handles::default();
    let mut numbers = Vec::new();
    for (at, id) in ids.iter().enumerate() {
        assert!(table.kept(id).is_none(), "{id:?}");
        // A reader finds the handle that another Seq-id made.
        let earlier = (0..at).find(|&other| keys[other].is_some() && keys[other] == keys[at]);
        let read = table.read(id);
        assert_eq!(
            read.handle,
            earlier.and_then(|other| numbers[other]),
            "{id:?}"
        );
        assert_eq!(read.own.keys(), own(id), "{id:?}");
        let (number, made) = table.number(id);
        assert_eq!((number as usize, made), (at, true), "{id:?}");
        let entry = table.at(number);
        assert_eq!(entry.own.keys(), own(id), "{id:?}");
        assert_eq!(entry.handle.is_some(), keys[at].is_some(), "{id:?}");
        if let (Some(handle), Some(key)) = (entry.handle, &keys[at]) {
            assert_eq!(table.handle_key(handle), key.0.as_slice(), "{id:?}");
        }
        numbers.push(entry.handle);
    }
    for (a, key) in keys.iter().enumerate() {
        for (b, other) in keys.iter().enumerate().filter(|_| key.is_some()) {
            assert_eq!(
                numbers[a] == numbers[b],
                key == other,
                "{:?} {:?}",
                ids[a],
                ids[b]
            );
        }
    }
    assert_ne!(numbers[0], numbers[1]);
    assert_eq!(numbers[2], numbers[3]);
    assert_ne!(numbers[4], numbers[5]);
    assert_eq!(numbers[4], numbers[6]);
    // Asked again, also by a copy: nothing is made.
    assert!(table.note_new(&ids).is_empty());
    for (at, (id, &handle)) in ids.iter().zip(&numbers).enumerate() {
        let (number, made) = table.number(&id.clone());
        assert_eq!((number as usize, made), (at, false), "{id:?}");
        assert_eq!(table.at(number).handle, handle, "{id:?}");
        assert_eq!(table.read(id).own.keys(), own(id), "{id:?}");
    }
    assert_eq!(table.entries.len(), ids.len());
}

/// Two keys of one hash in a [`KeyArena`] keep their own numbers.
#[test]
fn keys_of_one_hash_keep_their_numbers() {
    let mut arena = KeyArena::default();
    for (number, key) in [b"one".as_slice(), b"two", b""].into_iter().enumerate() {
        let slot = arena.find(7, |held| held == key).unwrap_err();
        arena.bytes.extend_from_slice(key);
        assert_eq!(arena.keep(slot), number as u32);
    }
    for (number, key) in [b"one".as_slice(), b"two", b""].into_iter().enumerate() {
        assert_eq!(arena.find(7, |held| held == key), Ok(number as u32));
        assert_eq!(arena.key(number as u32), key);
    }
    assert!(arena.find(8, |held| held == b"one").is_err());
}

/// The `Bioseq-set` (`kind` 0) or `Seq-align` (1) of the ASN.1 text `text`, named `name`.
fn value(text: &str, name: &'static str, kind: usize) -> crate::report::serial::asn_types::Value {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let (names, ty) = if kind == 0 {
        (Names::STRATEGY, named::BIOSEQ_SET)
    } else {
        (Names::TEST, named::SEQ_ALIGN)
    };
    let (value, posts) = read_document(format!("{name} ::= {text}").as_bytes(), ty, names);
    assert!(posts.is_empty(), "{posts:?}");
    value.unwrap()
}

/// `SubjectScope::sam_rows`: without the prefetch, two SAM records of one Seq-id have the names of
/// their moments (cell `mf3_d60_bnu_gall` of review 16, row `wkfl3_Vn_17`): `gb|AB000001|` is
/// itself in the data source's Bioseq, and the lookup of that name binds it to the Bioseq that
/// `gb|AB000001.1|NAMEX` found before, whose accession is the next record's name. A Seq-id that no
/// Bioseq has names itself, an id of a Bioseq that is no accession the Bioseq's accession.
#[test]
fn sam_records_of_one_id_have_the_names_of_their_moments() {
    use crate::report::serial::asn_types::table::named;

    let (named_one, plain, gi, other) = (
        "genbank { name \"NAMEX\", accession \"AB000001\", version 1 }",
        "genbank { accession \"AB000001\" }",
        "gi 6",
        "local str \"none\"",
    );
    let query = "local str \"Query_1\"";
    let seqs = [query, named_one, &format!("{plain}, {gi}")].map(|ids| {
        format!(
            "seq {{ id {{ {ids} }}, inst {{ repr raw, mol na, length 4, \
             seq-data iupacna \"ACGT\" }} }}"
        )
    });
    let set = value(
        &format!("{{ seq-set {{ {} }} }}", seqs.join(", ")),
        "Bioseq-set",
        0,
    );
    let set = V::new(named::BIOSEQ_SET, &set);
    let bioseqs: Vec<Bioseq<'_>> = (0..3)
        .map(|n| {
            let entry = set.field(member::bioseq_set::SEQ_SET).item(n).unwrap();
            Bioseq::of(entry.choice().1)
        })
        .collect();
    let (queries, subjects) = ([QueryEntry::new(bioseqs[0], false)], &bioseqs[1..]);
    let aligns = [gi, named_one, plain, plain, gi, other].map(|subject| {
        let text = format!(
            "{{ type partial, dim 2, score {{ {{ id str \"e_value\", value real {{ 1, 10, -5 }} }} }}, \
             segs denseg {{ dim 2, numseg 1, ids {{ {query}, {subject} }}, starts {{ 0, 0 }}, lens {{ 4 }} }} }}"
        );
        value(&text, "Seq-align", 1)
    });
    let alignments: Vec<V<'_>> = (aligns.iter())
        .map(|align| V::new(named::SEQ_ALIGN, align))
        .collect();
    // The first Seq-align is in no result set; the other five are two sets.
    let sets = [1..3, 3..6];
    let loaders = LoaderRun::default();
    let format = super::super::refusals::TABULAR_FORMATS;
    for subject_reference in [false, true] {
        let plan = PrefetchAligns {
            sets: &sets,
            alignments: &alignments,
            held: &[],
            locations: false,
            rows: RowIds::RefTarget { subject_reference },
            cut: u32::MAX,
            headers: None,
            kept: None,
            query_bioseqs: None,
            table: None,
            numbered: None,
        };
        let mut scope = ScopeBioseqs::new(&queries, subjects, &loaders, false);
        scope.replay_subjects(&plan, None, None, format).unwrap();
        let shown = |at: usize| scope.sam_names(at).unwrap();
        let own = |at: usize, row| {
            let ids = iter_set(&alignments[at..=at], false).next().unwrap();
            Some(ids.seq_id(row).unwrap())
        };
        assert_eq!(shown(0), [None, None], "no result set has it");
        for (at, name_of) in [(1, 1), (2, 2), (3, 1), (4, 2), (5, 5)] {
            assert_eq!(
                shown(at),
                [own(1, 0), own(name_of, 1)],
                "Seq-align {at}, SR {subject_reference}"
            );
        }
        assert!(scope.sam_names(6).is_none());
    }
}

/// The lookups after the prefetch's are made at the first question that they can decide
/// (`ScopeBioseqs::subject_scope`): after every first pair of questions, each Seq-id gets the
/// answer that it has where they are made at once. Over the Seq-aligns of three rows of S0 {`gb|AB000001.1|`} and
/// S1 {`gb|AB000004.1|`, `gb|AB000001.1|NAMEX`}, one of which may not read (its Seq-align has one
/// Seq-id: the lookups end there), with the prefetch and without, cut to one subject or not.
#[test]
fn late_rows_lookups_answer_as_at_once() {
    use crate::report::serial::asn_types::table::named;

    let (q1, gb1, gb1_named, gb4) = (
        "local str \"Query_1\"",
        "genbank { accession \"AB000001\", version 1 }",
        "genbank { name \"NAMEX\", accession \"AB000001\", version 1 }",
        "genbank { accession \"AB000004\", version 1 }",
    );
    let seq = |ids: &str| {
        format!(
            "seq {{ id {{ {ids} }}, descr {{ title \"t\" }}, inst {{ repr raw, mol aa, \
             length 4, seq-data ncbieaa \"MKVL\" }} }}"
        )
    };
    let set = value(
        &format!(
            "{{ seq-set {{ {}, {}, {} }} }}",
            seq(q1),
            seq(gb1),
            seq(&format!("{gb4}, {gb1_named}"))
        ),
        "Bioseq-set",
        0,
    );
    let set = V::new(named::BIOSEQ_SET, &set);
    let bioseqs: Vec<Bioseq<'_>> = (0..3)
        .map(|n| {
            Bioseq::of(
                set.field(member::bioseq_set::SEQ_SET)
                    .item(n)
                    .unwrap()
                    .choice()
                    .1,
            )
        })
        .collect();
    let (queries, subjects) = ([QueryEntry::new(bioseqs[0], false)], &bioseqs[1..]);
    let align = |ids: &str| {
        let text = format!(
            "{{ type partial, dim 2, segs denseg {{ dim 2, numseg 1, ids {{ {ids} }}, \
             starts {{ 0, 0 }}, lens {{ 4 }} }} }}"
        );
        value(&text, "Seq-align", 1)
    };
    let rows = [gb1, gb1_named, gb4].map(|subject| align(&format!("{q1}, {subject}")));
    let subject_query = align(&format!("{gb1_named}, {gb4}"));
    let unread = align(q1);
    let kinds = [&rows[0], &rows[1], &rows[2], &subject_query, &unread];
    let whole = kinds.map(|value| V::new(named::SEQ_ALIGN, value));
    let names_zero = TaxSteps::of_names(&[0]);
    let asked = [whole[0], whole[1], whole[2]];
    let mut ids: Vec<&ParsedSeqId> = (iter_set(&asked, false))
        .map(|align| align.seq_id(1).unwrap())
        .collect();
    ids.push(iter_set(&asked, false).next().unwrap().seq_id(0).unwrap());
    let loaders = LoaderRun::default();
    let format = super::super::refusals::TABULAR_FORMATS;
    let (mut late, mut cases) = (0, 0);
    for form in 0..kinds.len().pow(3) {
        let at = [form % 5, form / 5 % 5, form / 25];
        let alignments = at.map(|at| whole[at]);
        // Two result sets, so that a lookup of the second comes after the first's.
        let sets = [0..2, 2..3];
        let read = PrefetchRead::of(None, &sets, &alignments, None, format);
        for (prefetch, cut, rows) in [
            (true, u32::MAX, RowIds::QuerySubject),
            (true, 1, RowIds::QuerySubject),
            (false, u32::MAX, RowIds::QuerySubject),
            (false, 1, RowIds::QuerySubject),
            (
                true,
                u32::MAX,
                RowIds::RefTarget {
                    subject_reference: false,
                },
            ),
            (
                false,
                u32::MAX,
                RowIds::RefTarget {
                    subject_reference: true,
                },
            ),
            (true, u32::MAX, RowIds::TaxSubjects(&names_zero)),
        ] {
            let plan = PrefetchAligns {
                sets: &sets,
                alignments: &alignments,
                held: &[],
                locations: true,
                rows,
                cut,
                headers: None,
                kept: None,
                query_bioseqs: None,
                table: None,
                numbered: None,
            };
            let begun = || {
                let mut scope = ScopeBioseqs::new(&queries, subjects, &loaders, false);
                let read = read.as_ref().filter(|_| prefetch);
                scope.replay_subjects(&plan, read, None, format).unwrap();
                scope
            };
            let answer = |scope: &ScopeBioseqs<'_, '_>, id: &ParsedSeqId| {
                let entry = scope.id_entry(id);
                let queries = scope.queries_holding_own(&entry, id);
                (queries, scope.subjects_holding(&entry, id))
            };
            let at_once = begun();
            assert!(at_once.subject_scope().is_some());
            let expected: Vec<_> = ids.iter().map(|id| answer(&at_once, id)).collect();
            // Without the prefetch, a row of `gb|AB000001.1|` finds S0 and the next row's
            // `gb|AB000001.1|NAMEX` the Bioseq found before, not S1, which holds it exactly.
            if at[..2] == [0, 1] && !prefetch && cut > 1 && matches!(rows, RowIds::QuerySubject) {
                assert_eq!(expected[1], (Ok(None), Ok(Some(Finds::One(0)))));
            }
            for order in 0..ids.len().pow(2) {
                let scope = begun();
                let (first, second) = (order % ids.len(), order / ids.len());
                for which in [first, second].into_iter().chain(0..ids.len()) {
                    let found = answer(&scope, ids[which]);
                    late += usize::from(scope.subject_scope.get().is_none());
                    cases += 1;
                    assert_eq!(
                        found, expected[which],
                        "form {at:?}, cut {cut}, order {order}"
                    );
                }
            }
        }
    }
    assert!(
        late > 0 && late < cases,
        "{late} of {cases} asked no lookup after the prefetch's"
    );
}

/// `OwnLines` without a "use this seqid" list: outfmt 0 to 4 write the report from the Bioseq where
/// each part that writes of its definition lines writes the Bioseq's bytes: a description line the
/// display id and GI of the line that holds the Seq-align id (else of the last line), outfmt 0's
/// heading the id, GI and title of every line, and the link of a local id a taxid only where the
/// registry's `[LOCAL_ID] TOOL_URL` takes one. They refuse every other set (`UNREAD_DEFLINES`).
#[test]
fn definition_lines_are_refused_only_where_the_report_writes_other_bytes_of_them() {
    use crate::report::defline::generate_defline;
    use crate::report::formatter_registry::InitConfig;
    use crate::report::html_ids::HtmlLinks;
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    use crate::seqid::{BlastDefline, DeflineSet};
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let line = |texts: &[&str]| BlastDefline {
        title: Some(b"subject one".to_vec()),
        ids: texts.iter().map(|text| id(text)).collect(),
        ..BlastDefline::default()
    };
    let titled = |title: Option<&[u8]>, of: BlastDefline| BlastDefline {
        title: title.map(<[u8]>::to_vec),
        ..of
    };
    let taxid = |taxid: i32, of: BlastDefline| BlastDefline {
        taxid: Some(taxid),
        ..of
    };
    let links_of = |file: Option<&[u8]>| {
        Arc::new(HtmlLinks {
            registry: InitConfig::of(None, file.map(|text| (".ncbirc".into(), text.to_vec())))
                .expect("a registry"),
            db_name: Vec::new(),
            nucleotide: false,
            ncbirc: Default::default(),
        })
    };
    let (plain, with_taxid, without) = (
        links_of(None),
        links_of(Some(
            b"[LOCAL_ID]\nTOOL_URL=http://local.example/<@seq_id@>?t=<@taxid@>\n",
        )),
        links_of(Some(
            b"[LOCAL_ID]\nTOOL_URL=http://local.example/<@seq_id@>\n",
        )),
    );
    let ids_of = |links, show_gis| ShownIds { links, show_gis };
    let text = ids_of(None, false);
    let gis = ids_of(None, true);
    let html = ids_of(Some(&plain), false);
    let taxid_url = ids_of(Some(&with_taxid), false);
    let other_url = ids_of(Some(&without), false);
    let titles = BioseqTitles::new(
        generate_defline(b"subject one", false, false),
        generate_defline(b"subject one", false, true),
    );
    let own = |lines: &[BlastDefline], of: &[&str], shown| {
        let (set, bioseq) = (DeflineSet::from(lines.to_vec()), titled(None, line(of)));
        OwnLines::new(0, set, bioseq, (b"subject one", &titles), true, shown)
    };
    let no_list: [&[u8]; 0] = [];
    let describes = |lines: &[BlastDefline], aln_id: &str, of: &[&str], shown| {
        let bytes = own(lines, of, shown).description(&no_list, (&id(aln_id), &id(aln_id)));
        bytes.expect("no string throws").unlisted
    };
    let heads = |lines: &[BlastDefline], of: &[&str], shown| {
        let bytes = own(lines, of, shown).heading(&no_list);
        bytes.expect("no string throws").unlisted
    };

    // The description line: neither the titles nor the other members of the lines.
    let (s1, s2) = (["lcl|s1"], ["lcl|s2"]);
    let full = [BlastDefline {
        memberships: Some(vec![1]),
        links: Some(vec![9606]),
        ..titled(Some(b"another title"), taxid(9606, line(&s1)))
    }];
    for shown in [text, gis, html, other_url] {
        assert!(describes(&full, "lcl|s1", &s1, shown));
    }
    assert!(!describes(&full, "lcl|s1", &s1, taxid_url));
    assert!(describes(&[taxid(0, line(&s1))], "lcl|s1", &s1, taxid_url));
    // The first taxid of the lines enters the link, whichever line is shown.
    let lines = [line(&s1), taxid(9606, line(&s2))];
    assert!(!describes(&lines, "lcl|s1", &s1, taxid_url));
    // The line that holds the Seq-align id, else the last one.
    assert!(describes(&lines, "lcl|s1", &s1, text));
    assert!(describes(&[line(&s2), line(&s1)], "lcl|s1", &s1, text));
    assert!(!describes(&lines, "lcl|s3", &s1, text));
    assert!(describes(&[line(&s2), line(&s1)], "lcl|s3", &s1, text));
    assert!(!describes(&[line(&s2)], "lcl|s1", &s1, text));
    // A line without a Seq-id, anywhere.
    assert!(!describes(&[line(&s1), line(&[])], "lcl|s1", &s1, text));
    // The GI, where the report shows it: 0 of a line without one, and of a line that does not
    // hold the Seq-align id.
    let with_gi = ["gi|7", "ref|NP_000101.1|"];
    let ref_line = [line(&with_gi[1..])];
    assert!(describes(&ref_line, with_gi[1], &with_gi, text));
    assert!(!describes(&ref_line, with_gi[1], &with_gi, gis));
    assert!(!describes(&ref_line, with_gi[1], &with_gi, html));
    let gi_line = [line(&with_gi)];
    assert!(describes(&gi_line, with_gi[1], &with_gi, gis));
    // (LOSAT's line, of the Bioseq's ids, has GI 0 too where the id that it is found by is none
    // of them.)
    assert!(describes(&gi_line, "lcl|s1", &with_gi, gis));
    assert!(!describes(&ref_line, "lcl|s1", &["gi|7", "lcl|s1"], gis));
    let written_by = own(&gi_line, &with_gi, gis);
    let bytes = written_by.description(&no_list, (&id("lcl|s1"), &id(with_gi[1])));
    assert!(!bytes.expect("no string throws").unlisted);
    assert!(bytes.is_some_and(|bytes| !bytes.listed));

    // The heading: one line, of the Bioseq's title or none.
    for shown in [text, gis, html, other_url] {
        assert!(heads(&[taxid(9606, line(&s1))], &s1, shown));
    }
    assert!(!heads(&[taxid(9606, line(&s1))], &s1, taxid_url));
    assert!(heads(&[titled(None, line(&s1))], &s1, text));
    assert!(heads(&[titled(Some(b""), line(&s1))], &s1, text));
    assert!(!heads(
        &[titled(Some(b"another title"), line(&s1))],
        &s1,
        text
    ));
    assert!(!heads(&[line(&s1), line(&s1)], &s1, text));
    assert!(!heads(&[line(&s2)], &s1, text));
    // LOSAT writes the Bioseq in the lines' branch too, with its bytes of a `lcl|Subject_` id
    // (shown), of a `gnl|BL_ORD_ID` id (a bare `>` without a space after it) and of the anchor
    // (with the id's version).
    let subject = ["lcl|Subject_1"];
    assert!(heads(&[line(&subject)], &subject, text));
    assert!(heads(&[line(&subject)], &subject, html));
    assert!(describes(&[line(&subject)], subject[0], &subject, text));
    let ordinal = ["gnl|BL_ORD_ID|1"];
    assert!(heads(&[line(&ordinal)], &ordinal, text));
    assert!(heads(&[line(&ordinal)], &ordinal, html));
    assert!(heads(&ref_line, &with_gi[1..], text));
    assert!(heads(&ref_line, &with_gi[1..], html));
    assert!(heads(&gi_line, &with_gi, html));
    assert!(heads(&ref_line, &with_gi, text));
    assert!(!heads(&ref_line, &with_gi, gis));

    // The id by what is written of it, where it finds the Bioseq: a name is not, a version and
    // the database (with `-show_gis`) are.
    let (named, unnamed) = (["gb|AB000001.1|NM"], ["gb|AB000001.1|"]);
    let other_database = ["emb|AB000001.1|"];
    for shown in [text, html] {
        assert!(describes(&[line(&unnamed)], unnamed[0], &named, shown));
        assert!(heads(&[line(&unnamed)], &named, text));
        assert!(!describes(
            &[line(&["gb|AB000001.2|"])],
            unnamed[0],
            &named,
            shown
        ));
    }
    assert!(!describes(
        &[line(&other_database)],
        other_database[0],
        &unnamed,
        gis
    ));
    assert!(!describes(
        &[line(&["ref|AB000001.1|"])],
        unnamed[0],
        &unnamed,
        text
    ));
}

/// `heads_as_the_bioseq` answers for a line of the Bioseq's own Seq-ids without writing both ids
/// (`-html`: without the links): always as the comparison of what the heading writes of both does
/// (`writes_the_same_id`), over ids of every kind, taxids, `-show_gis` and the registries, one that
/// throws among them.
#[test]
fn a_heading_of_the_bioseqs_ids_is_known_without_its_links() {
    use crate::report::defline::generate_defline;
    use crate::report::formatter_registry::InitConfig;
    use crate::report::html_ids::HtmlLinks;
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    use crate::seqid::BlastDefline;
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let line = |texts: &[&str], taxid: Option<i32>| BlastDefline {
        ids: texts.iter().map(|text| id(text)).collect(),
        taxid,
        ..BlastDefline::default()
    };
    let links_of = |file: Option<&[u8]>| {
        Arc::new(HtmlLinks {
            registry: InitConfig::of(None, file.map(|text| (".ncbirc".into(), text.to_vec())))
                .expect("a registry"),
            db_name: Vec::new(),
            nucleotide: false,
            ncbirc: Default::default(),
        })
    };
    let registries = [
        links_of(None),
        links_of(Some(
            b"[LOCAL_ID]\nTOOL_URL=http://local.example/<@seq_id@>?t=<@taxid@>\n",
        )),
        links_of(Some(b"this line has no equals sign\n")),
    ];
    let throwing = Some(&registries[2]);
    assert!(registries[2].registry.map_protocol(b"").is_err());
    let titles = BioseqTitles::new(
        generate_defline(b"subject one", false, false),
        generate_defline(b"subject one", false, true),
    );
    let kinds: [&[&str]; 9] = [
        &[],
        &["lcl|s1"],
        &["lcl|Subject_1"],
        &["gnl|BL_ORD_ID|1"],
        &["gnl|TI|5"],
        &["ref|NP_000101.1|"],
        &["gi|7", "ref|NP_000101.1|"],
        &["gi|7"],
        &["gi|7", "lcl|Subject_1"],
    ];
    let mut known = [0; 2];
    for links in std::iter::once(None).chain(registries.iter().map(Some)) {
        for show_gis in [false, true] {
            let shown = ShownIds { links, show_gis };
            for (of_line, of_bioseq) in kinds
                .iter()
                .flat_map(|line| kinds.iter().map(move |bioseq| (line, bioseq)))
            {
                for taxid in [None, Some(0), Some(9606)] {
                    let (line, bioseq) = (line(of_line, taxid), line(of_bioseq, None));
                    let same = heads_as_the_bioseq(&line, &bioseq, (&titles, false), shown);
                    assert_eq!(
                        same,
                        writes_the_same_id(&line, &bioseq, shown),
                        "{of_line:?} {of_bioseq:?} {taxid:?} {show_gis} {links:?}"
                    );
                    known[usize::from(same)] += 1;
                }
            }
        }
    }
    assert!(known[0] > 0 && known[1] > 0, "{known:?}");
    // The Bioseq is written in the branch of the lines, where a `lcl|Subject_` id is shown; a
    // registry that throws ends the heading of both.
    let subject = line(&["lcl|Subject_1"], None);
    let other = line(&["lcl|Subject_2"], None);
    for (links, others) in [
        (None, false),
        (Some(&registries[0]), false),
        (throwing, true),
    ] {
        let shown = ShownIds {
            links,
            show_gis: false,
        };
        let titles = (&titles, false);
        assert!(heads_as_the_bioseq(&subject, &subject, titles, shown));
        assert_eq!(heads_as_the_bioseq(&subject, &other, titles, shown), others);
    }
}

/// The own definition lines of a Bioseq that the "use this seqid" lists of a hit's heading and
/// description line keep, against the Bioseq's bytes without and with the lists (`LineBytes`).
#[test]
fn own_lines_under_lists_are_the_bioseqs_or_refused() {
    use crate::report::defline::generate_defline;
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    use crate::seqid::{BlastDefline, DeflineSet};
    let id = |text: &str| {
        seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
    };
    let line = |texts: &[&str]| BlastDefline {
        ids: texts.iter().map(|text| id(text)).collect(),
        ..BlastDefline::default()
    };
    let titles = BioseqTitles::new(
        generate_defline(b"subject one", false, false),
        generate_defline(b"subject one", false, true),
    );
    let (gi, other) = (["gi|42", "ref|NP_000101.1|"], ["gb|AB000009.1|"]);
    let own = |lines: &[&[&str]], of: &[&str], show_gis| {
        let set = DeflineSet::from(lines.iter().map(|ids| line(ids)).collect::<Vec<_>>());
        let shown = ShownIds {
            links: None,
            show_gis,
        };
        OwnLines::new(0, set, line(of), (b"subject one", &titles), true, shown)
    };
    let bytes = |bytes: Option<LineBytes>| bytes.map(|bytes| (bytes.unlisted, bytes.listed));
    let heading = |own: OwnLines, list: &[&str]| bytes(own.heading(list));
    let aln_id = id(gi[1]);
    let described = |own: OwnLines, list: &[&str]| bytes(own.description(list, (&aln_id, &aln_id)));
    let (named, unnamed, throws) = (["seqid:NP_000101.1"], ["seqid:XP_000999.1"], ["gi:abc"]);
    let names_other = ["seqid:AB000009.1"];
    const BOTH: Option<(bool, bool)> = Some((true, true));
    const UNLISTED: Option<(bool, bool)> = Some((true, false));
    const LISTED: Option<(bool, bool)> = Some((false, true));
    const OTHERS: Option<(bool, bool)> = Some((false, false));
    for show_gis in [false, true] {
        for lines in [[&gi[..], &other[..]], [&other[..], &gi[..]]] {
            let own = || own(&lines, &gi, show_gis);
            // The first line that the description line's list names, of several.
            assert_eq!(described(own(), &named), BOTH);
            assert_eq!(described(own(), &names_other), OTHERS);
            // The lines that the heading's list keeps: the Bioseq's alone, by its id or its GI,
            // another alone, both, none, and without a list both.
            assert_eq!(heading(own(), &named), BOTH);
            assert_eq!(heading(own(), &["gi:42"]), BOTH);
            assert_eq!(heading(own(), &names_other), OTHERS);
            assert_eq!(heading(own(), &[named[0], names_other[0]]), OTHERS);
            assert_eq!(heading(own(), &unnamed), LISTED);
            assert_eq!(heading(own(), &[]), OTHERS);
        }
        // One line: the heading's list keeps it or not.
        let one = || own(&[&gi], &gi, show_gis);
        assert_eq!(heading(one(), &named), BOTH);
        assert_eq!(heading(one(), &unnamed), LISTED);
        assert_eq!(heading(one(), &[]), BOTH);
        assert_eq!(
            (heading(one(), &throws), described(one(), &throws)),
            (None, None)
        );
    }
    // A line without a Seq-id beside the Bioseq's: NCBI throws at it, whatever the list keeps.
    let no_ids: &[&str] = &[];
    for lines in [[&gi[..], no_ids], [no_ids, &gi[..]]] {
        for list in [&named[..], &unnamed, &[]] {
            assert_eq!(heading(own(&lines, &gi, false), list), OTHERS, "{list:?}");
        }
    }
    // A list that names no line: the last one's id without a GI.
    let last = |lines: &[&[&str]], show_gis| described(own(lines, &gi, show_gis), &unnamed);
    assert_eq!(last(&[&other, &gi], false), BOTH);
    assert_eq!(last(&[&other, &gi], true), LISTED);
    assert_eq!(last(&[&gi, &other], false), OTHERS);
    // The line's GI is not the Bioseq's, which the heading's list then does not name.
    assert_eq!(described(own(&[&gi], &gi[1..], false), &named), BOTH);
    assert_eq!(described(own(&[&gi], &gi[1..], true), &named), OTHERS);
    assert_eq!(heading(own(&[&gi], &gi[1..], false), &["gi:42"]), UNLISTED);
    // Both parts of a report.
    let (unlisted, listed) = (
        LineBytes {
            unlisted: true,
            listed: false,
        },
        LineBytes {
            unlisted: false,
            listed: true,
        },
    );
    assert_eq!(LineBytes::ANY.and(unlisted), unlisted);
    assert_eq!(
        unlisted.and(listed),
        LineBytes {
            unlisted: false,
            listed: false
        }
    );
}

#[test]
fn a_subject_whose_lookup_throws_on_the_id_throws_at_each_load() {
    // gnl|PIG|abc over a database that makeblastdb made with it (line DBID pig-bf-throws): the
    // lookup throws on the id, and the subject is one that no Bioseq holds, whose loads throw.
    let id = ParsedSeqId::General(crate::seqid::model::Dbtag {
        db: b"PIG".to_vec(),
        tag: ObjectId::Str(b"abc".to_vec()),
    });
    let exception = crate::ncbi_exception::NcbiException::new(
        crate::ncbi_exception::ThrowSite::generated("CInvalidChoiceSelection::eFail"),
        "CObject_id::GetId(): Invalid choice selection: NCBI-General::Object-id.str",
    );
    let thrown = SubjectSource::thrown(&id, exception.clone());
    assert_eq!(thrown.load_throws(), Some(&exception));
    // A row's read of it after the subject block (`PrePass::row`'s `thrown_end`) ends the run as
    // the loop's catch of a serial exception: NCBI's invalid archive, exit status 1.
    let end = super::super::archive::stop_error(Stop::Exception(exception.clone()));
    let native = end
        .downcast_ref::<crate::cli::NativeError>()
        .expect("NCBI's error");
    assert_eq!(native.exit, 1);
    let text = String::from_utf8_lossy(&native.message);
    assert!(
        text.contains("Invalid input format for BLAST Archive."),
        "{text}"
    );
    let SubjectSource::NoBioseq(subject) = &thrown else {
        panic!("a thrown subject is one that no Bioseq holds");
    };
    assert_eq!(subject.lookup_throws().as_ref(), thrown.load_throws());
    let refusal = failed_no_bioseq(subject);
    assert!(
        refusal.contains("gnl|PIG|abc") && refusal.contains("throws on the id itself"),
        "{refusal}"
    );
    // A local id that the database lacks: no Bioseq, no throw.
    let local = ParsedSeqId::Local(ObjectId::Str(b"gone".to_vec()));
    let unheld = SubjectSource::no_bioseq(&local).expect("a local id asks no server");
    assert_eq!(unheld.load_throws(), None);
    assert!(!display_asks(&thrown));
}
