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
fn a_shown_id_whose_family_the_run_meets_under_two_types_prints_the_decided_type_or_is_refused() {
    use HandleGroup::{InOrder, OneAlternative, Unknown};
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
    // The decision: `None` where it refuses, else the alternatives that the rows print.
    let decide = |met: &[&ParsedSeqId],
                  order: &[(HandleGroup, Vec<&ParsedSeqId>)],
                  shown: &[&ParsedSeqId]| {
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
        match decide_mixed_alternatives(&shown_families, &met_families, order) {
            (_, true) => None,
            (printed, false) => Some(printed),
        }
    };
    let refuse = |met: &[&ParsedSeqId],
                  order: &[(HandleGroup, Vec<&ParsedSeqId>)],
                  shown: &[&ParsedSeqId]| decide(met, order, shown).is_none();
    // What the rows print of each shown id where the run is not refused.
    let prints = |met: &[&ParsedSeqId],
                  order: &[(HandleGroup, Vec<&ParsedSeqId>)],
                  shown: &[&ParsedSeqId]| {
        let printed = decide(met, order, shown).expect("not refused");
        let ids: Vec<ParsedSeqId> = shown.iter().map(|&id| id.clone()).collect();
        printed.printed(&ids).unwrap_or(ids)
    };
    let gb_14 = ParsedSeqId::Genbank(text(b"AB000014", 1));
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
    let gb_first = [
        (OneAlternative, vec![&gi]),
        (OneAlternative, vec![&gb]),
        (OneAlternative, vec![&emb]),
    ];
    assert_eq!(
        prints(&[&gb, &emb], &gb_first, &[&gb]),
        std::slice::from_ref(&gb)
    );
    // Every shown id of the family prints the decided type, whatever its own.
    assert_eq!(
        prints(&[&gb, &emb], &gb_first, &[&emb_14, &gi]),
        [gb_14.clone(), gi.clone()]
    );
    assert_eq!(
        prints(&[&gb, &emb], &gb_first, &[&gb, &emb]),
        [gb.clone(), gb.clone()]
    );
    assert!(refuse(
        &[&gb, &emb],
        &[(OneAlternative, vec![&gb, &emb])],
        &[&gb]
    ));
    assert!(refuse(
        &[&gb, &emb],
        &[(Unknown, vec![&gb]), (OneAlternative, vec![&gb])],
        &[&gb]
    ));
    // A group whose handles NCBI makes in the order of its ids (the `-subject` Bioseqs, added
    // one by one): its first id of the family decides, of any accession of the family; a group
    // before it that holds the family (the queries') leaves the family undecided, and one that
    // holds none of it (`gi`) is passed over.
    let (gb, emb, emb_14, gi, gb_14) = (&gb, &emb, &emb_14, &gi, &gb_14);
    let subjects = |ids: Vec<_>| [(Unknown, vec![gi]), (InOrder, ids)];
    assert_eq!(
        prints(&[gb, emb], &subjects(vec![gi, gb, emb]), &[gb]),
        std::slice::from_ref(gb)
    );
    assert_eq!(
        prints(&[gb, emb], &subjects(vec![gi, gb, emb]), &[emb]),
        std::slice::from_ref(gb)
    );
    assert_eq!(
        prints(&[emb, gb], &subjects(vec![emb, gb]), &[emb]),
        std::slice::from_ref(emb)
    );
    assert_eq!(
        prints(&[emb_14, gb], &subjects(vec![emb_14, gb]), &[emb_14]),
        std::slice::from_ref(emb_14)
    );
    // NCBI BLAST+ 2.17.0, row `of6_bl2_mixalt_s1`: `emb|AB000014.1|` after the -subject Bioseq
    // `gb|AB000011.1|` prints as `gb|AB000014.1|`.
    assert_eq!(
        prints(&[emb_14, gb], &subjects(vec![gb, emb_14]), &[emb_14]),
        std::slice::from_ref(gb_14)
    );
    assert_eq!(
        prints(&[gb, emb], &subjects(vec![gb, emb]), &[gb, emb]),
        [gb.clone(), gb.clone()]
    );
    assert!(refuse(
        &[gb, emb],
        &[(Unknown, vec![emb]), (InOrder, vec![gb, emb])],
        &[gb]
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
    let gb = FoundKey::of(&ParsedSeqId::Genbank(text(b"AB000011", 1)));
    // One handle without case, and one for GenBank, EMBL and DDBJ where the accession packs.
    assert!(gb.is_some());
    assert!(gb == FoundKey::of(&ParsedSeqId::Genbank(text(b"ab000011", 1))));
    assert!(gb == FoundKey::of(&ParsedSeqId::Embl(text(b"AB000011", 1))));
    assert!(gb != FoundKey::of(&ParsedSeqId::Genbank(text(b"AB000011", 2))));
    assert!(gb != FoundKey::of(&ParsedSeqId::Embl(text(b"AB000014", 1))));
    // No record: a Textseq-id with neither accession nor name gets a new handle on every call.
    let nameless = ParsedSeqId::Genbank(crate::seqid::model::TextseqId::default());
    assert!(FoundKey::of(&nameless).is_none());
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
    let Located::Found(entries) =
        located_queries(&ok_inputs, &[], &ScopeIndex::default(), &queries).unwrap()
    else {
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
    let Err(err) = located_queries(&err_inputs, &[], &ScopeIndex::default(), &queries) else {
        panic!("located_queries should refuse lookup Err");
    };
    assert!(
        err.to_string().contains(LOOKUP_THROWS),
        "located_queries should refuse lookup Err: {err}"
    );

    // `QueryLookups::database`: `Ok(None)` falls back to the unresolved query; `Err` refuses.
    let scope = ScopeBioseqs::new(
        &entries,
        &[],
        ScopeIndex::default(),
        &LoaderRun::default(),
        false,
    );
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

    let mut err_lookups = QueryLookups::new();
    let mut err_subjects = Subjects::default();
    let err = err_lookups
        .database(
            &scope,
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
    let scope = ScopeBioseqs::new(
        &queries,
        &[],
        ScopeIndex::default(),
        &LoaderRun::default(),
        false,
    );
    let id = |q: usize| queries[q].bioseq().unwrap().ids().next().unwrap();
    // The repeats of the first (2 and 4) find it, as it finds itself.
    assert_eq!(scope.queries_holding(id(0)), Some(Finds::One(0)));
    assert_eq!(
        [0, 2, 4].map(|q| scope.query_bioseq_of(id(q))),
        [Some(0); 3],
        "the repeats find the first"
    );
    // The fourth has the second's id with other letters: the first added of the two.
    assert_eq!(scope.queries_holding(id(1)), Some(Finds::One(1)));
    assert_eq!([1, 3].map(|q| scope.query_bioseq_of(id(q))), [Some(1); 2]);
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
    let scope = ScopeBioseqs::new(
        &queries,
        &[],
        ScopeIndex::default(),
        &LoaderRun::default(),
        false,
    );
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
    let finds = |subjects: &[Bioseq<'_>], text: &str| {
        let id = id(text);
        subject_finds(
            &scope_index(subjects, |_, _, _| {}),
            subjects,
            &OwnHandleFinds::default(),
            &OwnKeys::of(&id),
            &id,
            NameBlockers::Unknown,
        )
    };
    // v1, v3, v2 and the copy of v3: v3.
    assert_eq!(finds(&bioseqs[..4], "gb|LOCUSV|"), Ok(Some(Finds::One(1))));
    assert_eq!(
        finds(&bioseqs[..4], "gb|LOCUSV.2|"),
        Ok(Some(Finds::One(2)))
    );
    // The copy of v3 is the Bioseq v3 again (`ScopeIndex::add_first_unless_repeated`): its own
    // key finds v3 alone.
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

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1444-1487
/// Review 19 of PR #2182, O1: a Seq-id of an accession and a name without a version, which no
/// `-subject` Bioseq holds, finds the Bioseq of the highest version among all that it matches, also
/// where one of them holds the accession alone, the id's own key. A report without the prefetch
/// takes the one of the accession alone where a read before loaded it and not the other.
#[test]
fn an_accession_with_a_name_finds_the_highest_version_beside_the_accession_alone() {
    let named = "genbank { name \"LOCN\", accession \"AB000013\", version 1 }";
    let bare = "genbank { accession \"AB000013\" }";
    let seqs = [
        seq_text(bare, "MKVL"),
        seq_text(named, "MKVA"),
        seq_text("genbank { accession \"AB000013\", version 2 }", "MKVC"),
    ];
    let id = "gb|AB000013|LOCN";
    with_bioseqs(&seqs, |bioseqs| {
        let finds = |subjects: &[Bioseq<'_>], text: &str| {
            let id = seq_id(text);
            subject_finds(
                &scope_index(subjects, |_, _, _| {}),
                subjects,
                &OwnHandleFinds::default(),
                &OwnKeys::of(&id),
                &id,
                NameBlockers::Unknown,
            )
        };
        assert_eq!(finds(&bioseqs[..1], id), Ok(Some(Finds::One(0))));
        assert_eq!(finds(&bioseqs[..2], id), Ok(Some(Finds::One(1))));
        let turned = [bioseqs[1], bioseqs[0]];
        assert_eq!(finds(&turned, id), Ok(Some(Finds::One(0))));
        assert_eq!(finds(bioseqs, id), Ok(Some(Finds::One(2))));
        let bare = "gb|AB000013|";
        assert_eq!(finds(bioseqs, bare), Ok(Some(Finds::One(0))));

        without_prefetch(&bioseqs[..2], false, |inputs, scope| {
            // The `-subject` Bioseq that the last of `ids` finds; `None`: refused.
            let last_when = |ids: &[&str], when: When| {
                let mut subjects = Subjects::default();
                let mut found = None;
                for id in ids {
                    let index = subjects.index_when(inputs, scope, &seq_id(id), when);
                    let index = index.unwrap();
                    found = (0..2).find(|&at| subjects.subject_of_bioseq(scope, at) == Some(index));
                }
                let end = subjects.end_query(inputs.formats(), scope);
                end.ok().and(found)
            };
            let last = |ids: &[&str]| last_when(ids, When::InTurn);
            assert_eq!(last(&[id]), Some(1));
            assert_eq!(last(&[bare, id]), Some(0));
            assert_eq!(last(&[bare, id, id]), Some(0));
            assert_eq!(last(&["gb|AB000013.1|LOCN", id]), Some(1));
            // A sort: the Bioseq of the accession alone where the archive reads it before, and no
            // report where it reads it after.
            assert_eq!(last_when(&[id], When::Sorted), Some(1));
            assert_eq!(last_when(&[bare, id], When::Sorted), Some(0));
            assert_eq!(last_when(&[id, bare], When::Sorted), None);
        });
    });
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-938
/// Line WQA-AR item D75 (2026-12-14, NCBI BLAST+ 2.17.0 blast_formatter, `tests/blast_formatter`
/// rows `d75_*`, rc 0 in every format, each run twice with identical bytes): of two or three
/// `-subject` Bioseqs of one Seq-id that are not equal (another title, other letters), in either
/// order, LOSAT takes the first added (the add order; NCBI's scope takes the copy that lies lower
/// in memory, which is the first added in these archives of 2 or 3 `-subject` Bioseqs and, for
/// some pairs from the 65th Bioseq on, the later one: `PD-LOSAT-NCBI-DEFECTS` exception #2182, rows `d75_heap_*`,
/// `subject_holding_own_handle`), for the id itself, for the same id without its version
/// and for another database's form of it (`gb||LOCUSY` and `emb||LOCUSY`; `gb|AB000011.3|`,
/// `gb|AB000011|` and `emb|AB000011.3|`, one handle), also where the later one holds another id
/// that a lookup finds it by (`lcl|b`). Two that hold two handles of one id that NCBI matches to
/// each other (`lcl id 5` and `lcl str "5"`, `gb|AB000011.3|` and `gb|AB000011.3|LOCUSY`, a
/// general tag in its two forms) are several: NCBI finds the Bioseq of the run's first lookup of
/// either form (probe archives `lnum`, `lnumr`, `accn`, `accnr`, `gnum` of the review of PR #2182),
/// whose order LOSAT does not model (`subject_holding_own_handle`).
#[test]
fn the_scope_finds_the_first_added_of_two_unequal_subject_bioseqs_of_one_id() {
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
    let name = "genbank { name \"LOCUSY\" }";
    let v3 = "genbank { accession \"AB000011\", version 3 }";
    let e3 = "embl { accession \"AB000011\", version 3 }";
    let number = "patent { seqid 1, cit { country \"US\", id number \"5654413\" } }";
    let seqs = [
        seq(name, "MKVL"),
        seq(name, "MKVA"),
        seq(name, "MKVC"),
        seq(v3, "MKVL"),
        seq(v3, "MKVA"),
        seq(e3, "MKVC"),
        seq("local id 5", "MKVL"),
        seq("local str \"5\"", "MKVA"),
        seq(
            "genbank { name \"LOCUSY\", accession \"AB000011\", version 3 }",
            "MKVA",
        ),
        seq("general { db \"XDB\", tag id 7 }", "MKVL"),
        seq("general { db \"XDB\", tag str \"7\" }", "MKVA"),
        seq("genbank { name \"LOCUSY\" }, local str \"b\"", "MKVA"),
        seq(
            "genbank { accession \"AB000011\", version 3 }, genbank { name \"LOCUSY\", \
             accession \"AB000011\", version 3 }",
            "MKVC",
        ),
        seq(number, "MKVL"),
        seq(
            "patent { seqid 1, cit { country \"US\", id app-number \"5654413\" } }",
            "MKVA",
        ),
        seq("general { db \"XDB\", tag id -5 }", "MKVL"),
        seq("general { db \"XDB\", tag str \"-5\" }", "MKVA"),
        seq(number, "MKVC"),
        seq("local str \"99999999999\"", "MKVL"),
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
    let finds_id = |at: &[usize], id: &ParsedSeqId| {
        let subjects: Vec<Bioseq<'_>> = at.iter().map(|&at| bioseqs[at]).collect();
        subject_finds(
            &scope_index(&subjects, |_, _, _| {}),
            &subjects,
            &OwnHandleFinds::default(),
            &OwnKeys::of(id),
            id,
            NameBlockers::Unknown,
        )
    };
    let finds = |at: &[usize], text: &str| {
        let id = seq_id_from_text(
            text.as_bytes(),
            crate::seqid::accguide::parse_flags::ANY_RAW,
            &mut |_| {},
        )
        .unwrap();
        finds_id(at, &id)
    };
    // The first id of the Bioseq `of`, found among the Bioseqs `at`.
    let finds_first_id_of =
        |at: &[usize], of: usize| finds_id(at, bioseqs[of].ids().next().unwrap());
    for id in ["gb||LOCUSY", "emb||LOCUSY"] {
        assert_eq!(finds(&[0, 1], id), Ok(Some(Finds::One(0))), "{id}");
        assert_eq!(finds(&[1, 0], id), Ok(Some(Finds::One(0))), "{id}");
        assert_eq!(finds(&[0, 1, 2], id), Ok(Some(Finds::One(0))), "{id}");
        assert_eq!(finds(&[0, 0, 2], id), Ok(Some(Finds::One(0))), "{id}");
    }
    for id in ["gb|AB000011.3|", "gb|AB000011|", "emb|AB000011.3|"] {
        assert_eq!(finds(&[3, 4], id), Ok(Some(Finds::One(0))), "{id}");
        assert_eq!(finds(&[4, 3], id), Ok(Some(Finds::One(0))), "{id}");
        assert_eq!(finds(&[3, 4, 5], id), Ok(Some(Finds::One(0))), "{id}");
        assert_eq!(finds(&[5, 3], id), Ok(Some(Finds::One(0))), "{id}");
    }
    // A later Bioseq of the handle found first by an id of its own: the handle is still the first
    // added one's (probe archive `xo`).
    assert_eq!(finds(&[0, 11], "lcl|b"), Ok(Some(Finds::One(1))));
    assert_eq!(finds(&[0, 11], "gb||LOCUSY"), Ok(Some(Finds::One(0))));
    // Without the prefetch that later one is the answer where the run asks its own id first
    // (review 13 of PR #2182, H2, archive in/d75_xlr.asn): several, for a weak match too.
    let finds_at_reads = |at: &[usize], id: &str| {
        let subjects: Vec<Bioseq<'_>> = at.iter().map(|&at| bioseqs[at]).collect();
        let id = seq_id_from_text(
            id.as_bytes(),
            crate::seqid::accguide::parse_flags::ANY_RAW,
            &mut |_| {},
        )
        .unwrap();
        let made = OwnHandleFinds {
            at_reads: true,
            ..OwnHandleFinds::default()
        };
        subject_finds(
            &scope_index(&subjects, |_, _, _| {}),
            &subjects,
            &made,
            &OwnKeys::of(&id),
            &id,
            NameBlockers::Unknown,
        )
    };
    for (at, id, found) in [
        (&[0, 11][..], "gb||LOCUSY", Finds::Several),
        (&[0, 11], "lcl|b", Finds::One(1)),
        (&[11, 0], "gb||LOCUSY", Finds::One(0)),
        (&[0, 1, 2], "gb||LOCUSY", Finds::One(0)),
        (&[3, 4], "gb|AB000011|", Finds::One(0)),
        (&[3, 12], "gb|AB000011|", Finds::Several),
    ] {
        assert_eq!(finds_at_reads(at, id), Ok(Some(found)), "{at:?} {id}");
    }
    // One Bioseq of the id: found, as before.
    assert_eq!(finds_first_id_of(&[6], 6), Ok(Some(Finds::One(0))));
    assert_eq!(finds_first_id_of(&[6, 6], 6), Ok(Some(Finds::One(0))));
    // Two handles that NCBI matches to each other, in two Bioseqs: several, in either order.
    for (a, b) in [(6, 7), (3, 8), (9, 10)] {
        for of in [a, b] {
            assert_eq!(
                finds_first_id_of(&[a, b], of),
                Ok(Some(Finds::Several)),
                "{a} {b} {of}"
            );
            assert_eq!(
                finds_first_id_of(&[b, a], of),
                Ok(Some(Finds::Several)),
                "{a} {b} {of}"
            );
        }
    }
    // Two handles of one own key that NCBI does not match to each other
    // (`own_key_joins_unlinked`): each finds its own Bioseq, the first added of several, and none
    // where only the other's are.
    for (a, b) in [(13, 14), (15, 16)] {
        for (at, of, found) in [
            (&[a, b][..], a, Some(0)),
            (&[a, b], b, Some(1)),
            (&[b, a], a, Some(1)),
            (&[a], a, Some(0)),
            (&[a], b, None),
            (&[b], a, None),
        ] {
            assert_eq!(
                finds_first_id_of(at, of),
                Ok(found.map(Finds::One)),
                "{at:?} {of}"
            );
        }
    }
    assert_eq!(
        finds_first_id_of(&[14, 13, 17], 13),
        Ok(Some(Finds::One(1)))
    );
    assert_eq!(finds_first_id_of(&[13, 17], 14), Ok(None));
    assert_eq!(finds_first_id_of(&[18], 18), Ok(Some(Finds::One(0))));
    // One memo for the lookups of one index (`OwnHandleFinds`, review 4 of PR #2182, M-A) gives
    // each id what a lookup of its own gives, in either order and when asked again: two handles of
    // one own key are kept apart (Bioseq 12 holds `gb|AB000011.3|` and `gb|AB000011.3|LOCUSY`,
    // Bioseq 3 the first alone: the first is found in Bioseq 12, the second in several).
    let both = [bioseqs[12], bioseqs[3]];
    let index = scope_index(&both, |_, _, _| {});
    let plain = bioseqs[3].ids().next().unwrap();
    let named = bioseqs[8].ids().next().unwrap();
    assert_eq!(finds_id(&[12, 3], plain), Ok(Some(Finds::One(0))));
    assert_eq!(finds_id(&[12, 3], named), Ok(Some(Finds::Several)));
    for order in [[plain, named], [named, plain]] {
        let made = OwnHandleFinds::default();
        for _ in 0..2 {
            for id in order {
                let found = subject_finds(
                    &index,
                    &both,
                    &made,
                    &OwnKeys::of(id),
                    id,
                    NameBlockers::Unknown,
                );
                assert_eq!(found, finds_id(&[12, 3], id), "{id:?}");
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:180-246
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1074-1086
/// The scope index of an archive's `-subject` Bioseqs is made once and handed to both of their
/// lookups with query locations: the locations' (`located_queries`) and the scope's
/// (`located_loads`, `ScopeBioseqs::new`), which find what an index made for each of them alone
/// finds. A location of an id of two unequal copies is refused (`OwnHandleFinds::locations`); the
/// copies do not touch another id's location. (The places are written as read:
/// `query_locations_leave_each_subject_in_its_own_place_in_outfmt_11`.)
#[test]
fn one_subject_index_serves_the_locations_and_the_scope() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let seq = |id: &str, letters: &str| {
        format!(
            "seq {{ id {{ {id} }}, inst {{ repr raw, mol aa, length {}, seq-data ncbieaa \
             \"{letters}\" }} }}",
            letters.len()
        )
    };
    let seqs = [
        seq("local str \"s1\"", "MKVL"),
        seq("local str \"s1\"", "MKVA"),
        seq("local str \"s2\"", "MKVC"),
        seq("local str \"s3\"", "MKVD"),
    ];
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value);
    let subjects: Vec<Bioseq<'_>> = (0..seqs.len())
        .map(|n| {
            let item = set.field(member::bioseq_set::SEQ_SET).item(n).unwrap();
            Bioseq::of(item.choice().1)
        })
        .collect();
    let located_at = |ids: &[&str]| {
        let locations = ids.iter().map(|id| {
            let text = format!("Seq-loc ::= whole local str \"{id}\"");
            let (value, posts) = read_document(text.as_bytes(), named::SEQ_LOC, Names::STRATEGY);
            assert!(posts.is_empty(), "{posts:?}");
            value.unwrap()
        });
        Queries::SeqLocList(locations.collect())
    };
    let queries = located_at(&["s2", "s3"]);
    let taxdb = TaxdbRun::default();
    let loaders = LoaderRun::default();
    let inputs = ScopeInputs {
        database: None,
        taxdb: &taxdb,
        loaders: &loaders,
        believe: false,
        format: super::super::refusals::ARCHIVE_FORMATS,
    };
    let places = |found: &[Bioseq<'_>]| found.iter().map(|b| b.place()).collect::<Vec<_>>();
    let located_places = |subject_ids: &ScopeIndex| {
        let Located::Found(entries) =
            located_queries(&inputs, &subjects, subject_ids, &queries).unwrap()
        else {
            panic!("every location names a -subject Bioseq");
        };
        let found: Vec<Bioseq<'_>> = entries.iter().map(|q| q.bioseq().unwrap()).collect();
        (entries, places(&found))
    };

    let subject_ids = scope_index(&subjects, |_, _, _| {});
    let (entries, found) = located_places(&subject_ids);
    assert_eq!(found, places(&[subjects[2], subjects[3]]));
    assert_eq!(
        found,
        located_places(&scope_index(&subjects, |_, _, _| {})).1
    );
    let shared = located_at(&["s2", "s1"]);
    let Err(refusal) = located_queries(&inputs, &subjects, &subject_ids, &shared) else {
        panic!("a location of an id of two unequal copies");
    };
    assert!(
        refusal
            .to_string()
            .contains("a query location whose id names several -subject Bioseqs"),
        "{refusal}"
    );

    let (blocks, texts) = located_loads(&inputs, &entries, &subjects, subject_ids).unwrap();
    assert_eq!(blocks, [0, 1]);
    assert!(texts.is_empty());
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:150-166, 205-216
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2156
/// The archive writes in a `-subject` place whose best id a query Bioseq of the request holds that
/// query Bioseq (`ScopeBioseqs::archived_subjects`): the formatter's scope asks the query Bioseqs
/// that blast_formatter added (`AddBioseq`) before the `-subject` Bioseqs' scope, added at a lower
/// priority, in the places of both copies of the id. Another best id finds its own Bioseq.
#[test]
fn an_archive_place_whose_best_id_a_query_holds_is_that_query() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let seq = |id: &str, letters: &str| {
        format!(
            "seq {{ id {{ {id} }}, inst {{ repr raw, mol aa, length {}, seq-data ncbieaa \
             \"{letters}\" }} }}",
            letters.len()
        )
    };
    let set = |seqs: &[String]| {
        let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
        assert!(posts.is_empty(), "{posts:?}");
        value.unwrap()
    };
    let subject_set = set(&[
        seq("local str \"s0\"", "MKVW"),
        seq("local str \"s1\"", "MKVL"),
        seq("local str \"s1\"", "MKVA"),
    ]);
    let subject_set = V::new(named::BIOSEQ_SET, &subject_set);
    let subjects: Vec<Bioseq<'_>> = (0..3)
        .map(|n| {
            let item = subject_set
                .field(member::bioseq_set::SEQ_SET)
                .item(n)
                .unwrap();
            Bioseq::of(item.choice().1)
        })
        .collect();
    let queries = Queries::BioseqSet(set(&[seq("local str \"s1\"", "MKVC")]));
    let query_bioseqs = queries.bioseqs();
    let query = query_bioseqs[0];
    let taxdb = TaxdbRun::default();
    let loaders = LoaderRun::default();
    let inputs = ScopeInputs {
        database: None,
        taxdb: &taxdb,
        loaders: &loaders,
        believe: false,
        format: super::super::refusals::ARCHIVE_FORMATS,
    };
    // The first place's id is no other's: it is left out of the index and not looked up. Each other
    // best id is its Bioseq's first id, whose keys the index made: none is made again.
    let request = query_bioseqs.iter().chain(&subjects);
    let shared = SharedValues::of(request.flat_map(|bioseq| bioseq.ids()));
    let (_, best) = archive_subject_index(&subjects, &shared);
    let made = |(id, kept): &(Option<_>, Option<_>)| (id.is_some(), kept.is_some());
    assert_eq!(
        best.iter().map(made).collect::<Vec<_>>(),
        [(false, false), (true, true), (true, true)]
    );
    let archived = archived_request_subjects(&inputs, &query_bioseqs, subjects.clone()).unwrap();
    let places = |found: &[Bioseq<'_>]| found.iter().map(|b| b.place()).collect::<Vec<_>>();
    assert_eq!(places(&archived), places(&[subjects[0], query, query]));
}

/// The archive's places are the same whether the scope indexes the `-subject` Bioseqs that share an
/// id's value alone (`SharedValues`, `archived_request_subjects`) or all of them: for every query
/// Bioseq and pair of `-subject` Bioseqs of ids that find each other by an own key, weakly, by a
/// name alone or not at all, some of two ids.
#[test]
fn the_archive_places_need_only_the_bioseqs_that_share_a_value() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let ids = [
        "local str \"s1\"",
        "local str \"S1\"",
        "local str \"5\"",
        "local id 5",
        "gi 5",
        "genbank { accession \"AB000011\", version 1 }",
        "embl { accession \"ab000011\", version 2 }",
        "genbank { accession \"AB000011\" }",
        "genbank { name \"NAMEQ\" }",
        "genbank { name \"NAMEQ\", accession \"AB000011\", version 1 }",
        "genbank { name \"AB12\" }",
        "pir { accession \"AB12\" }",
        "patent { seqid 1, cit { country \"US\", id number \"7\" } }",
        "patent { seqid 1, cit { country \"US\", id app-number \"7\" } }",
        "local str \"s1\", genbank { accession \"AB000011\", version 1 }",
        "local str \"s2\", gi 5",
    ];
    let set = |letters: &str| {
        let seqs = ids.map(|id| {
            format!(
                "seq {{ id {{ {id} }}, inst {{ repr raw, mol aa, length 4, seq-data ncbieaa \
                 \"{letters}\" }} }}"
            )
        });
        let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
        assert!(posts.is_empty(), "{posts:?}");
        Queries::BioseqSet(value.unwrap())
    };
    let sets = ["MKVW", "MKVL", "MKVA"].map(set);
    let [queries, first, second] = [0, 1, 2].map(|at: usize| sets[at].bioseqs());
    let taxdb = TaxdbRun::default();
    let loaders = LoaderRun::default();
    let inputs = ScopeInputs {
        database: None,
        taxdb: &taxdb,
        loaders: &loaders,
        believe: false,
        format: super::super::refusals::ARCHIVE_FORMATS,
    };
    let places = |found: Result<Vec<Bioseq<'_>>>| {
        let found = found.map_err(|refusal| refusal.to_string())?;
        Ok::<_, String>(found.iter().map(|b| b.place()).collect::<Vec<_>>())
    };
    let (mut as_read, mut moved, mut refused) = (0, 0, 0);
    for &query in &queries {
        for &one in &first {
            // The copy after it is another Bioseq, or the first one again.
            for &two in second.iter().chain([&one]) {
                let subjects = vec![one, two];
                // Every value twice: no Bioseq is left out.
                let request = [query, one, two, query, one, two];
                let all = SharedValues::of(request.iter().flat_map(|bioseq| bioseq.ids()));
                let (index, best) = archive_subject_index(&subjects, &all);
                assert!(best.iter().all(|(id, _)| id.is_some()));
                let entries = [QueryEntry::in_scope(query, false)];
                let scope = ScopeBioseqs::with_query_ids(
                    &entries,
                    &subjects,
                    index,
                    &loaders,
                    false,
                    |_| [None; 2],
                );
                let whole = places(scope.archived_subjects(best, inputs.format));
                let read = places(Ok(subjects.clone()));
                let found = places(archived_request_subjects(&inputs, &[query], subjects));
                assert_eq!(found, whole);
                match found {
                    Err(_) => refused += 1,
                    found if found == read => as_read += 1,
                    Ok(_) => moved += 1,
                }
            }
        }
    }
    assert!(
        as_read > 100 && moved > 100 && refused > 0,
        "{as_read} {moved} {refused}"
    );
}

/// A query Bioseq of the archive's scope (`QueryEntry::in_scope`, `archived_request_subjects`) is
/// the query of `QueryEntry::new` for everything else (its Bioseq, ids, title, location), without
/// the length and residue type, which the archive's scope of query Bioseqs does not read (line
/// WQA-AR item D75, review r6 M1).
#[test]
fn a_query_of_the_archive_scope_reads_no_length_or_residue_type() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let text =
        "Bioseq-set ::= { seq-set { seq { id { local str \"q1\" }, inst { repr raw, mol na, \
                length 4, seq-data iupacna \"ACGT\" } } } }";
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let queries = Queries::BioseqSet(value.unwrap());
    let bioseq = queries.bioseqs()[0];
    let full = QueryEntry::new(bioseq, false);
    let scoped = QueryEntry::in_scope(bioseq, false);
    assert_eq!((full.length, full.nucleotide), (4, true));
    assert_eq!((scoped.length, scoped.nucleotide), (0, false));
    assert_eq!(
        scoped.bioseq().map(|b| b.place()),
        full.bioseq().map(|b| b.place())
    );
    assert_eq!(scoped.title(), full.title());
    assert_eq!(scoped.located_ids(), full.located_ids());
    assert_eq!(scoped.shown_ids().tabular, full.shown_ids().tabular);
    assert!(scoped.request_bioseq && full.request_bioseq);
    assert!(scoped.location().is_none() && full.location().is_none());
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1444-1487
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:2130-2138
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
    let finds_with = |at: &[usize], text: &str, blockers: NameBlockers<'_>| {
        let subjects: Vec<Bioseq<'_>> = at.iter().map(|&at| bioseqs[at]).collect();
        let id = id(text);
        subject_finds(
            &scope_index(&subjects, |_, _, _| {}),
            &subjects,
            &OwnHandleFinds::default(),
            &OwnKeys::of(&id),
            &id,
            blockers,
        )
    };
    let finds = |at: &[usize], text: &str| finds_with(at, text, NameBlockers::Unknown);
    let unsure = Err(subject_unsure());
    assert_eq!(finds(&[0], "pir|AB12|"), unsure);
    assert_eq!(finds(&[0, 1], "pir|AB12|"), unsure);
    assert_eq!(finds(&[0, 2], "pir|AB12|"), Ok(None));
    assert_eq!(finds(&[2, 0, 1], "pir|AB12|"), Ok(None));
    assert_eq!(finds(&[0], "lcl|AB12"), Ok(Some(Finds::One(0))));
    // Where the lookup knows the handles (line RG-F3 item WKF, `ScopeBioseqs::with_blockers`),
    // they decide: with none of the prefix in the name's tree, the Bioseq of the name is found
    // (two that are not equal hold its one handle: the first added, line WQA-AR item D75,
    // `subject_holding_own_handle`), and `gb|AB34|` there
    // (another Bioseq's, a query's or a Seq-align's) blocks it.
    let gb = crate::seqid::mask_handle::handle_tree(&id("gb||X"));
    let open = UnpackedAccessions::in_trees(1 << gb, []);
    let mut blocked = UnpackedAccessions::in_trees(1 << gb, []);
    blocked.add_ids([&id("gb|AB34|NAMEX")]);
    let known = |held| NameBlockers::Known(held, held.now());
    assert_eq!(
        finds_with(&[0], "pir|AB12|", known(&open)),
        Ok(Some(Finds::One(0)))
    );
    assert_eq!(
        finds_with(&[0, 1], "pir|AB12|", known(&open)),
        Ok(Some(Finds::One(0)))
    );
    assert_eq!(
        finds_with(&[1, 0], "pir|AB12|", known(&open)),
        Ok(Some(Finds::One(0)))
    );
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
    let scope = ScopeBioseqs::new(
        &[],
        &[],
        ScopeIndex::default(),
        &LoaderRun::default(),
        false,
    );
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
    let scope = ScopeBioseqs::new(
        &alone,
        &[],
        ScopeIndex::default(),
        &LoaderRun::default(),
        true,
    );
    assert!(database_sequence_of(&db, &headers, &pir, (0, false), format, Some(&scope)).is_ok());
    let scope = ScopeBioseqs::new(
        &with_namex,
        &[],
        ScopeIndex::default(),
        &LoaderRun::default(),
        true,
    );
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
    let scope = ScopeBioseqs::new(
        &located,
        &[],
        ScopeIndex::default(),
        &LoaderRun::default(),
        true,
    );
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
    read(
        &inputs,
        &ScopeBioseqs::new(&[], &[], ScopeIndex::default(), &loaders, false),
    );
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
    let open = ScopeBioseqs::new(
        &queries,
        &[],
        ScopeIndex::default(),
        &LoaderRun::default(),
        true,
    );
    assert!(open.keeps_handles());
    let shut = ScopeBioseqs::new(
        &queries,
        &[],
        ScopeIndex::default(),
        &LoaderRun::default(),
        false,
    );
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
    let scope = ScopeBioseqs::new(
        &[],
        &subjects,
        scope_index(&subjects, |_, _, _| {}),
        &LoaderRun::default(),
        false,
    );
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
    let subject_ids = scope_index(&subjects, |_, _, _| {});
    let scope = ScopeBioseqs::new(&[], &subjects, subject_ids, &LoaderRun::default(), false);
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
        let subject_ids = scope_index(&subjects, |_, _, _| {});
        let scope = ScopeBioseqs::new(&[], &subjects, subject_ids, &LoaderRun::default(), false);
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
    let scope = ScopeBioseqs::new(
        &[],
        &subjects,
        scope_index(&subjects, |_, _, _| {}),
        &LoaderRun::default(),
        false,
    );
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
    let scope = ScopeBioseqs::new(
        &[],
        &subjects,
        scope_index(&subjects, |_, _, _| {}),
        &LoaderRun::default(),
        false,
    );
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
    let scope = ScopeBioseqs::new(
        &queries,
        &subjects,
        scope_index(&subjects, |_, _, _| {}),
        &LoaderRun::default(),
        false,
    );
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
    // The request's Bioseqs without them: neither a holder, nor a database sequence, nor an id
    // that no Bioseq holds (`others[0]`).
    let without = |source: &SubjectSource| source.is_bioseq_without_deflines(&scope);
    assert!(others[1..].iter().all(without));
    assert!(!holding.iter().chain([&held, &others[0]]).any(without));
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
        scope_index(&plain_subjects, |_, _, _| {}),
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
    let key = |text: &str| FoundKey::of(&id(text)).expect("a key");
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
        let key = FoundKey::of(&id(text));
        subjects.read_holds(|read| FoundKey::of(read.alignment_id()) == key)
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

/// `test` with an object of the `-subject` Bioseqs `bioseqs`, or of the database in/db/d75_lc
/// (`database`), read without the prefetch.
fn without_prefetch(
    bioseqs: &[Bioseq<'_>],
    database: bool,
    test: impl FnOnce(&ObjectInputs<'_>, &ScopeBioseqs<'_, '_>),
) {
    use crate::report::archive::read::options::{BuiltOptions, EProgram, SeqRange};
    use crate::seqdb::{SearchPath, SeqDb, SeqType};

    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/blast_formatter/in/db");
    let name = root.join("d75_lc").to_str().unwrap().as_bytes().to_vec();
    let search = SearchPath::new(&root, None, None);
    let db = SeqDb::open_in(&name, SeqType::Nucleotide, &search).unwrap();
    let options = BuiltOptions {
        program: EProgram::Blastn,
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
    let inputs = ObjectInputs {
        settings: &ApplicationSettings::default(),
        options: &options,
        believe: false,
        choice: &FormatChoice {
            number: 1,
            spec: Vec::new(),
            delimiter: Vec::new(),
        },
        formatter: &FormatterOptions::of(&options),
        matrix_name: None,
        hitlist: 500,
        database: if database { Some((&name, &db)) } else { None },
        taxdb: &TaxdbRun::default(),
        loaders: &LoaderRun::default(),
        iteration: Ok(None),
        subject_index: &std::cell::Cell::new(0),
        seq_ids: SeqIdsRead::ANY,
        seq_loc_list: false,
    };
    let mut scope = ScopeBioseqs::new(
        &[],
        bioseqs,
        scope_index(bioseqs, |_, _, _| {}),
        inputs.loaders,
        false,
    );
    assert!(!prefetches(&mut scope, Some(0), &[]));
    test(&inputs, &scope);
}

/// `test` with the Bioseqs of the texts `seqs` (ASN.1 `Seq-entry`).
fn with_bioseqs(seqs: &[String], test: impl FnOnce(&[Bioseq<'_>])) {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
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
    test(&bioseqs);
}

/// A Bioseq of the ids `ids` (ASN.1) and four letters, for `with_bioseqs`.
fn seq_text(ids: &str, letters: &str) -> String {
    format!(
        "seq {{ id {{ {ids} }}, inst {{ repr raw, mol aa, length {}, seq-data ncbieaa \
         \"{letters}\" }} }}",
        letters.len()
    )
}

/// The Seq-id of the text `text`.
fn seq_id(text: &str) -> ParsedSeqId {
    use crate::seqid::{accguide::parse_flags, parse::seq_id_from_text};
    seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1706-1714
/// Without the prefetch the text of a handle that the report reads first answers for its other
/// texts, held or not (`Subjects::handle_answer`), whatever the archive's order and the ids of
/// the hits that the report does not read (review 14 of PR #2182, H1 and M2, archives
/// in/d75_u1.asn and in/d75_uqn.asn to in/d75_uqj.asn; the database in/db/d75_lc holds
/// `lcl|AbC1`, not `lcl|abc1`).
#[test]
fn the_first_text_that_the_report_reads_answers_for_its_handle() {
    without_prefetch(&[], true, |inputs, scope| {
        let local = |text: &str| ParsedSeqId::Local(ObjectId::Str(text.as_bytes().to_vec()));
        let (absent, held) = (local("abc1"), local("AbC1"));
        for (reads, none) in [([&absent, &held], true), ([&held, &absent], false)] {
            let mut subjects = Subjects::default();
            for id in [&held, &absent] {
                subjects.index_unread(inputs, scope, id).unwrap();
            }
            assert!(subjects.by_handle.is_empty() && subjects.other_texts.is_empty());
            for id in reads {
                subjects.index_of(inputs, scope, id).unwrap();
            }
            let found = reads.map(|id| subjects.finds_no_bioseq(id));
            assert_eq!(found, [none; 2], "{reads:?}");
            assert!(subjects.other_texts.contains(reads[1]));
        }
    });
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2969
/// Review 14 of PR #2182, H4: the `slen` of another text of a held handle is that text's own
/// (row `d75_lc_6sl_np`).
#[test]
fn another_text_of_a_held_handle_has_its_own_length() {
    without_prefetch(&[], true, |inputs, scope| {
        let (held, absent) = (seq_id("lcl|AbC1"), seq_id("lcl|abc1"));
        let mut subjects = Subjects::default();
        let at = subjects.index_of(inputs, scope, &held).unwrap();
        assert_eq!(subjects.index_of(inputs, scope, &absent).unwrap(), at);
        let mut length = |id| subjects.text_length(inputs, scope, at, id).unwrap();
        assert_eq!(length(&absent), Some(4294967295));
        assert_eq!(length(&held), None);
    });
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
/// A row's query id finds, of the database sequences loaded so far, the highest version in either
/// order of the loads, and one by its name alone (`QueryLookups::loaded_sequence`).
#[test]
fn a_query_id_is_asked_of_the_loaded_sequences() {
    let scope = ScopeBioseqs::new(
        &[],
        &[],
        ScopeIndex::default(),
        &LoaderRun::default(),
        false,
    );
    let found = |loads: &[&str], asked: &str| {
        let mut lookups = QueryLookups::new();
        for (at, &text) in loads.iter().enumerate() {
            let entry = QueryEntry::unresolved(&seq_id(text), false, None);
            lookups.load(
                &[seq_id(text)],
                ScopeSequence::Bioseq(at),
                LoadedFrom::Row(at),
            );
            lookups.rows.push(entry);
        }
        match lookups
            .loaded_sequence(&scope, &[], &seq_id(asked))
            .unwrap()
        {
            Some(LoadedFrom::Row(at)) => Some(at),
            None => None,
            Some(_) => unreachable!("only rows are loaded"),
        }
    };
    let (v1, v2) = ("gb|AB000013.1|", "gb|AB000013.2|");
    assert_eq!(found(&[v1, v2], "gb|AB000013|"), Some(1));
    assert_eq!(found(&[v2, v1], "gb|AB000013|"), Some(0));
    assert_eq!(found(&[v1], "gb|AB000013|"), Some(0));
    assert_eq!(found(&[v2, v1], v1), Some(1));
    assert_eq!(found(&["gb|AB000013.1|LOCN"], "gb||LOCN"), Some(0));
    assert_eq!(found(&[v1, v2], "gb|AB000014|"), None);
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882, 919-938
/// Review 14 of PR #2182, H3 without a database: of the `-subject` Bioseqs found so far the
/// highest version, of two copies of it the first added, and none that nothing found (rows
/// `d75_abc_5_np`, `d75_two2_5_np`, `d75_bare_5_np`, `d75_qla_5_np`).
#[test]
fn a_further_id_of_a_hit_is_asked_of_the_found_subject_bioseqs() {
    let accession = |version: &str| format!("genbank {{ accession \"AB000013\"{version} }}");
    let (v1, v2) = (accession(", version 1"), accession(", version 2"));
    let seqs = [
        seq_text(&v1, "MKVL"),
        seq_text(&format!("local str \"one\", {v2}"), "MKVA"),
        seq_text(&format!("local str \"two\", {v2}"), "MKVC"),
        seq_text(&accession(""), "MKVD"),
    ];
    with_bioseqs(&seqs, |bioseqs| {
        let scope = ScopeBioseqs::new(
            &[],
            bioseqs,
            scope_index(bioseqs, |_, _, _| {}),
            &LoaderRun::default(),
            false,
        );
        let found = |at: &[usize], id: &str| {
            found_bioseq(&scope, |each| at.contains(&each), &seq_id(id)).unwrap()
        };
        let bare = "gb|AB000013|";
        assert_eq!(found(&[0], bare), Some(0));
        assert_eq!(found(&[0, 2], bare), Some(2));
        assert_eq!(found(&[2, 1, 0], bare), Some(1));
        assert_eq!(found(&[0, 1, 3], bare), Some(3));
        assert_eq!(found(&[2, 1], "gb|AB000013.2|"), Some(1));
        assert_eq!(found(&[], bare), None);
    });
}

/// Review 15 of PR #2182, M2: of several loaded sequences that a name alone matches the last
/// loaded, where it is the hit's own (rows `d75_nna2_5_np`, `d75_nnb2_5_np`, `d75_nnd_5_np`); an
/// id that one holds itself, one that a single sequence matches and an accession without a
/// version are not asked so.
#[test]
fn a_name_that_several_loaded_sequences_match_takes_the_last_loaded() {
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    let loaders = LoaderRun::default();
    let scope = ScopeBioseqs::new(&[], &[], ScopeIndex::default(), &loaders, false);
    // The hits' subjects for which the last loaded sequence answers.
    let finds = |loads: &[&str], asked: &str| -> Vec<usize> {
        let mut subjects = Subjects::default();
        for (ordinal, &text) in (0..).zip(loads) {
            let subject = ParsedSubject::new(DeflineSet {
                deflines: vec![BlastDefline {
                    ids: vec![seq_id(text)],
                    ..BlastDefline::default()
                }],
                utf8: false,
            });
            subjects.sources.push(SubjectSource::Database {
                oid: ordinal,
                ordinal,
                header: ReportedHeader::Parsed(Arc::new(subject.unwrap())),
            });
        }
        let mut lookups = QueryLookups::new();
        let mut last = |&hit: &usize| lookups.last_by_name(&scope, &subjects, &seq_id(asked), hit);
        (0..loads.len()).filter(|hit| last(hit)).collect()
    };
    let (a, b) = ("gb|AB000013.1|LOCN", "gb|AB000014.1|LOCN");
    assert_eq!(finds(&[a, b], "gb||LOCN"), [1]);
    assert_eq!(finds(&[a, b, "gb|AB000099.1|"], "gb||LOCN"), [1]);
    let none: [usize; 0] = [];
    assert_eq!(finds(&[a], "gb||LOCN"), none);
    assert_eq!(finds(&["gb||LOCN", b], "gb||LOCN"), none);
    let versions = ["gb|AB000013.1|", "gb|AB000013.2|"];
    assert_eq!(finds(&versions, "gb|AB000013|"), none);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
/// Review 15 of PR #2182, H1: the title of a line of the description table is that of the first
/// added of the loaded Bioseqs of the display id, whose first answer stays (rows `d75_two2_0`,
/// `d75_abc_0`, `d75_ttb_0`, `d75_tte_0`), of a protein too; in an order that is not modelled only
/// where nothing depends on it.
#[test]
fn a_display_id_finds_the_first_added_of_the_loaded_bioseqs() {
    let shared = "genbank { accession \"AB000013\", version 2 }";
    let texts = |molecule: &str, data: &str| {
        ["one", "two", "three"].map(|name| {
            format!(
                "seq {{ id {{ local str \"{name}\", {shared} }}, inst {{ repr raw, mol \
                 {molecule}, length 4, seq-data {data} \"ACGT\" }} }}"
            )
        })
    };
    // The answers for the reads `reads` in turn, the Bioseqs `before` loaded by the prefetch.
    let answers = |seqs: &[String], before: &[usize], reads: &[usize], unordered: bool| {
        let mut found = Vec::new();
        with_bioseqs(seqs, |bioseqs| {
            let ids = scope_index(bioseqs, |_, _, _| {});
            let scope = ScopeBioseqs::new(&[], bioseqs, ids, &LoaderRun::default(), false);
            let id = |at: usize| seq_id(["lcl|one", "lcl|two", "lcl|three"][at]);
            let subjects = Subjects {
                sources: (0..3).map(SubjectSource::Bioseq).collect(),
                keys: before.iter().map(|&at| (id(at), at)).collect(),
                ..Subjects::default()
            };
            let mut finds =
                DisplayFinds::of(&scope, &subjects, Answers::Every).expect("shared ids");
            if unordered {
                finds.set_unordered(&scope, &subjects);
            }
            for &at in reads {
                finds.read(&scope, &id(at), &subjects.sources[at]);
                found.push(finds.described(&scope, &subjects.sources[at]).unwrap());
            }
        });
        found
    };
    let by = |at| Described::By(BioseqKey::Subject(at));
    let dna = texts("na", "iupacna");
    assert_eq!(
        answers(&dna, &[0, 1, 2], &[2, 1, 0], false),
        [by(0), by(0), Described::Own]
    );
    // Loaded by the reads: the answer of the first line stays.
    assert_eq!(
        answers(&dna, &[], &[1, 0, 2], false),
        [Described::Own, by(1), by(1)]
    );
    assert_eq!(answers(&dna, &[0, 1, 2], &[2], true), [by(0)]);
    assert!(matches!(
        answers(&dna, &[], &[2], true)[..],
        [Described::Unsure(_)]
    ));
    assert_eq!(
        answers(&texts("aa", "iupacaa"), &[0, 1, 2], &[2], false),
        [by(0)]
    );
}

/// Review 14 of PR #2182, L1 and L2: a table that shows nothing of the subject takes an id that
/// several `-subject` Bioseqs hold, or none, as one without a Bioseq (row `d75_xlr_6q_np`); a read
/// of it is refused.
#[test]
fn an_id_of_which_nothing_is_shown_is_no_refusal() {
    let name = "genbank { name \"LOCUSY\" }";
    let seqs = [
        seq_text(name, "MKVL"),
        seq_text(&format!("{name}, local str \"b\""), "MKVA"),
    ];
    with_bioseqs(&seqs, |bioseqs| {
        without_prefetch(bioseqs, false, |inputs, scope| {
            for text in ["gb||LOCUSY", "gb|AB000099.1|"] {
                let id = seq_id(text);
                let mut subjects = Subjects::default();
                assert!(subjects.index_of(inputs, scope, &id).is_err(), "{text}");
                let at = subjects
                    .index_at(inputs, scope, &id, Asked::Unshown)
                    .unwrap();
                assert!(matches!(subjects.sources[at], SubjectSource::NoBioseq(_)));
                assert_eq!(
                    subjects
                        .index_at(inputs, scope, &id, Asked::Unshown)
                        .unwrap(),
                    at
                );
            }
            let mut subjects = Subjects::default();
            let at = subjects
                .index_at(inputs, scope, &seq_id("lcl|b"), Asked::Unshown)
                .unwrap();
            assert!(matches!(subjects.sources[at], SubjectSource::Bioseq(1)));
        });
    });
}

/// Review 21 of PR #2182, M4, M3 c and L8: a subject that the report drops (`When::Dropped`) may
/// name several `-subject` Bioseqs, none is refused; of the ids of hits that the report does not
/// read, `end_query` asks whether one names none (not a local id, for which NCBI asks no server)
/// and whether one passes the Bioseq of its own key.
#[test]
fn a_dropped_subject_and_an_unread_one_tell_several_bioseqs_from_none() {
    let name = "genbank { name \"LOCUSY\" }";
    let seqs = [
        seq_text(name, "MKVL"),
        seq_text(&format!("{name}, local str \"b\""), "MKVA"),
        seq_text("genbank { accession \"AB000013\" }", "MKVC"),
        seq_text("genbank { accession \"AB000013\", version 2 }", "MKVD"),
    ];
    with_bioseqs(&seqs, |bioseqs| {
        without_prefetch(bioseqs, false, |inputs, scope| {
            let mut subjects = Subjects::default();
            let several = seq_id("gb||LOCUSY");
            let at = subjects
                .index_when(inputs, scope, &several, When::Dropped)
                .unwrap();
            assert!(matches!(subjects.sources[at], SubjectSource::NoBioseq(_)));
            assert!(subjects.sources[at].is_one_of_several(scope));
            let none = seq_id("gb|AB000099.1|");
            let dropped = subjects.index_when(inputs, scope, &none, When::Dropped);
            assert!(dropped.is_err());
            // The prefetch's lookups too: nothing of the subject is shown, so it does not throw.
            let queries = [QueryEntry::new(bioseqs[2], false).at_location(&none)];
            let ids = scope_index(bioseqs, |_, _, _| {});
            let located = ScopeBioseqs::new(&queries, bioseqs, ids, inputs.loaders, false);
            let mut subjects = Subjects::default();
            assert!(subjects.prefetch(inputs, &located, &[&several]).is_err());
            subjects.set_when(When::Dropped);
            let found = subjects.prefetch(inputs, &located, &[&several]).unwrap();
            assert_eq!(found, (false, false));
            for (text, names_none) in [
                ("gb||LOCUSY", false),
                ("gb|AB000099.1|", true),
                ("lcl|absent", false),
                ("lcl|b", false),
                ("gb|AB000013|LOCN", false),
            ] {
                let mut subjects = Subjects::default();
                subjects.index_unread(inputs, scope, &seq_id(text)).unwrap();
                assert_eq!(subjects.unread_names_none(scope), names_none, "{text}");
            }
        });
    });
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
/// Review 21 of PR #2182, M3 b: a query location without a version may find another `-subject`
/// Bioseq than its own where the hits' Bioseqs, loaded before it, hold a match of it and not its
/// own (archive la061), or where a hit that LOSAT gives the location's Bioseq has another match
/// (archive lb004).
#[test]
fn a_location_without_a_version_may_find_a_loaded_bioseq_that_it_matches() {
    let seqs = [
        seq_text("genbank { accession \"AB000013\" }", "MKVL"),
        seq_text(
            "genbank { accession \"AB000013\", version 2 }, local str \"b\"",
            "MKVA",
        ),
        seq_text("genbank { accession \"AB000077\", version 1 }", "MKVC"),
    ];
    with_bioseqs(&seqs, |bioseqs| {
        without_prefetch(bioseqs, false, |inputs, _| {
            let finds = |(location, own): (&str, usize), hits: &[&str], prefetched| {
                let id = seq_id(location);
                let queries = [QueryEntry::new(bioseqs[own], false).at_location(&id)];
                let ids = scope_index(bioseqs, |_, _, _| {});
                let scope = ScopeBioseqs::new(&queries, bioseqs, ids, inputs.loaders, false);
                let mut subjects = Subjects::default();
                for hit in hits {
                    subjects.index_of(inputs, &scope, &seq_id(hit)).unwrap();
                }
                subjects.location_finds_other(&scope, prefetched)
            };
            let bare = ("gb|AB000013|", 0);
            assert!(finds(bare, &["lcl|b"], true));
            assert!(!finds(bare, &["lcl|b"], false));
            assert!(!finds(bare, &["lcl|b", "gb|AB000013|"], true));
            assert!(!finds(bare, &["gb|AB000077.1|"], true));
            assert!(finds(bare, &["gb|AB000013|LOCN"], true));
            assert!(!finds(bare, &["gb|AB000013|LOCN"], false));
            assert!(finds(bare, &["lcl|b", "gb|AB000013|LOCN"], false));
            assert!(!finds(("gb|AB000013.2|", 1), &["gb|AB000013|"], true));
        });
    });
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:188-206, 248-265
/// Review 21 of PR #2182, M2: a `Hit` of a subject without definition lines shows the best id of
/// its Bioseq under the type that the first `-subject` Bioseq of the family gave it (archive
/// kb009), in the archive's order; its other ids and those of a subject without a `Hit` ask
/// nothing.
#[test]
fn a_hit_shows_its_id_under_the_type_that_the_run_met_first() {
    let (gb, embl) = (
        seq_text("genbank { accession \"AB000013\", version 1 }", "MKVL"),
        seq_text(
            "embl { accession \"AB000013\", version 1 }, local str \"b1\"",
            "MKVA",
        ),
    );
    // `first`: the first of `seqs` as the query Bioseq of the document's first object (review 22,
    // L4: its handles come before those of the `-subject` Bioseqs).
    let shown_after = |seqs: &[String], written: bool, first: bool| {
        let mut out = None;
        with_bioseqs(seqs, |bioseqs| {
            without_prefetch(bioseqs, false, |inputs, scope| {
                let mut subjects = Subjects::default();
                subjects.index_of(inputs, scope, &seq_id("lcl|b1")).unwrap();
                let lookups = QueryLookups::new();
                let met = MetIds {
                    loaders: inputs.loaders,
                    first_queries: if first { &bioseqs[..1] } else { &[] },
                    queries: &[],
                    scope,
                    subjects: &subjects,
                    lookups: &lookups,
                    sets: &[],
                    alignments: &[],
                    prefetches: false,
                    prefetched: false,
                    prefetched_subjects: 0,
                };
                let alternatives = hit_alternatives(&met, &[written]).unwrap();
                let id = seq_id("emb|AB000013.1|");
                out = alternatives.printed(&[id]).map(|ids| ids[0].alternative());
            });
        });
        out
    };
    let shown = |seqs: &[String], written| shown_after(seqs, written, false);
    assert_eq!(shown(&[gb.clone(), embl.clone()], true), Some(4));
    assert_eq!(
        shown_after(&[gb.clone(), embl.clone()], true, true),
        Some(4)
    );
    assert_eq!(shown_after(&[embl.clone(), gb.clone()], true, true), None);
    assert_eq!(shown(&[embl.clone(), gb.clone()], true), None);
    assert_eq!(shown(&[gb, embl], false), None);
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
/// Review 16 of PR #2182, H4: without the prefetch NCBI's scope takes a loaded Bioseq that an id
/// matches before the one that holds the id itself and is not loaded: refused where a read loaded
/// one, in either order; not where nothing did, where the Bioseq of the id itself is loaded too,
/// or for a hit that the report does not read.
#[test]
fn an_id_that_a_loaded_subject_bioseq_matches_is_refused() {
    let name = "genbank { name \"LOCN\" }";
    let seqs = [
        seq_text(
            "local str \"a\", genbank { name \"LOCN\", accession \"AB000013\", version 2 }",
            "MKVL",
        ),
        seq_text(name, "MKVA"),
        seq_text("genbank { accession \"AB000099\", version 1 }", "MKVC"),
    ];
    let (own, named, apart) = ("gb|AB000013.2|LOCN", "gb||LOCN", "gb|AB000099.1|");
    with_bioseqs(&seqs, |bioseqs| {
        without_prefetch(bioseqs, false, |inputs, scope| {
            // The Bioseq of the last of the ids `reads`, read in turn (`None`: refused).
            let last = |reads: &[&str]| {
                let mut subjects = Subjects::default();
                let mut found = None;
                for (n, text) in reads.iter().enumerate() {
                    match subjects.index_of(inputs, scope, &seq_id(text)) {
                        Ok(at) => match subjects.sources[at] {
                            SubjectSource::Bioseq(at) => found = Some(at),
                            _ => unreachable!("every id is a Bioseq's"),
                        },
                        Err(_) => {
                            assert_eq!(n + 1, reads.len(), "{reads:?}");
                            found = None;
                        }
                    }
                }
                found
            };
            assert_eq!(last(&[own]), Some(0));
            assert_eq!(last(&[apart, own]), Some(0));
            assert_eq!(last(&[named, apart, own]), None);
            assert_eq!(last(&[own, apart, named]), None);
            assert_eq!(last(&["lcl|a", named]), None);
            assert_eq!(last(&[named, "lcl|a", own]), Some(0));
            let mut subjects = Subjects::default();
            subjects
                .index_unread(inputs, scope, &seq_id(named))
                .unwrap();
            assert!(subjects.index_of(inputs, scope, &seq_id(own)).is_ok());
            assert!(subjects.index_of(inputs, scope, &seq_id(named)).is_err());
        });
    });
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1079-1131
/// Reviews 17 and 18 of PR #2182, M1: the Bioseqs loaded before a read are those that the report
/// read before it, not the archive. The description table reads the first id of each of the
/// query's hits, also of the later ones, before the alignments read a further id of any (rows
/// `d75_na_0_np`, `d75_oa_0_np`); no refusal where a sort or SAM gives the order (row
/// `d75_nb_0sh1_np`), nor for an id that the report never reads, nor at `-outfmt 0` for a further
/// id whose own Bioseq and the loaded one have equal letters (row `d75_cj_0_np`): the loaded one
/// stays its answer.
#[test]
fn a_loaded_subject_bioseq_is_one_that_the_report_read_before() {
    let seqs = [
        seq_text(
            "local str \"a\", genbank { name \"LOCN\", accession \"AB000013\", version 2 }",
            "MKVL",
        ),
        seq_text("genbank { name \"LOCN\" }", "MKVA"),
        seq_text(
            "local str \"b\", genbank { name \"LOCO\", accession \"AB000014\", version 2 }",
            "MKVC",
        ),
        seq_text("genbank { name \"LOCO\" }", "MKVC"),
        seq_text("genbank { name \"LOCP\" }", "MKVD"),
        seq_text(
            "genbank { name \"LOCP\", accession \"AB000015\", version 1 }",
            "MKVD",
        ),
        seq_text(
            "genbank { name \"LOCP\", accession \"AB000016\", version 1 }",
            "MKVD",
        ),
        seq_text(
            "genbank { name \"LOCP\", accession \"AB000017\", version 1 }",
            "MKVE",
        ),
        seq_text("genbank { accession \"AB000018\", version 1 }", "MKVF"),
        seq_text("genbank { accession \"AB000018\", version 2 }", "MKVG"),
        seq_text("genbank { accession \"AB000018\", version 2 }", "MKVH"),
        seq_text("genbank { accession \"AB000018\" }", "MKVI"),
        seq_text("genbank { accession \"AB000019\", version 1 }", "MKVF"),
        seq_text("genbank { accession \"AB000019\" }", "MKVG"),
        seq_text("genbank { accession \"AB000019\" }", "MKVH"),
        seq_text("genbank { accession \"AB000020\" }", "MKVF"),
        seq_text("genbank { accession \"AB000020\", version 2 }", "MKVG"),
        seq_text("genbank { accession \"AB000020\", version 2 }", "MKVG"),
        seq_text("genbank { accession \"AB000020\", version 1 }", "MKVH"),
    ];
    let (own, named) = ("gb|AB000013.2|LOCN", "gb||LOCN");
    let (twin, twin_named) = ("gb|AB000014.2|LOCO", "gb||LOCO");
    with_bioseqs(&seqs, |bioseqs| {
        without_prefetch(bioseqs, false, |inputs, scope| {
            // Whether the ids of `queries`, looked up in turn, all find a Bioseq that LOSAT shows
            // (else the last look-up, or the last query's end, is refused).
            let last = |queries: &[&[(&str, When)]]| {
                let mut subjects = Subjects::default();
                let mut found = true;
                for query in queries {
                    for &(text, when) in *query {
                        assert!(found, "{text}");
                        found = subjects
                            .index_when(inputs, scope, &seq_id(text), when)
                            .is_ok();
                    }
                    found &= subjects.end_query(inputs.formats(), scope).is_ok();
                }
                found
            };
            let (table, alignments) = (When::InTurn, When::Alignments);
            assert!(!last(&[&[(named, table), (own, table)]]));
            assert!(!last(&[&[(named, table), (own, alignments)]]));
            // The table reads the later hit's id first.
            assert!(!last(&[&[(named, alignments), (own, table)]]));
            assert!(last(&[&[
                (named, table),
                (own, alignments),
                ("lcl|a", table)
            ]]));
            assert!(!last(&[&[(named, alignments), (own, alignments)]]));
            assert!(last(&[&[(named, When::Never), (own, alignments)]]));
            assert!(last(&[&[(named, table), (own, When::Never)]]));
            assert!(last(&[&[(named, table), (own, When::Sorted)]]));
            assert!(last(&[&[(named, table), (own, When::Unordered)]]));
            // The alignments of a query come before the next query's table.
            assert!(!last(&[&[(named, alignments)], &[(own, table)]]));
            assert!(last(&[&[(named, When::Never)], &[(own, table)]]));
            // A Bioseq that the alignments loaded, then read by the table too.
            let again = [(named, alignments), (named, table), (own, table)];
            assert!(!last(&[&again]));
            let again = [(own, alignments), (named, table), (own, table)];
            assert!(!last(&[&again]));
            // Only letters are shown: refused where they differ, and for a later read of the id
            // that shows more, also when its own Bioseq is loaded by then.
            let letters = When::Letters;
            assert!(!last(&[&[(named, table), (own, letters)]]));
            assert!(!last(&[&[(twin_named, table), (twin, alignments)]]));
            let shown = [(twin_named, table), (twin, letters)];
            assert!(last(&[&shown]));
            assert!(last(&[&shown, &shown]));
            assert!(last(&[&shown, &[("lcl|b", table), (twin, letters)]]));
            assert!(!last(&[&shown, &[(twin, alignments)]]));
            assert!(!last(&[&shown, &[(twin, table)]]));
            assert!(!last(&[&shown, &[("lcl|b", table), (twin, table)]]));

            // One of two loaded Bioseqs, as memory addresses decide: both have the letters.
            let bare = "gb||LOCP";
            let two = ["gb|AB000015.1|LOCP", "gb|AB000016.1|LOCP"].map(|id| (id, table));
            assert!(last(&[&[two[0], two[1], (bare, letters)]]));
            assert!(!last(&[&[two[0], two[1], (bare, alignments)]]));
            assert!(!last(&[
                &[two[0], two[1], (bare, letters)],
                &[(bare, table)]
            ]));
            assert!(!last(&[&[
                two[0],
                ("gb|AB000017.1|LOCP", table),
                (bare, letters)
            ]]));

            // A sort: refused only beside a read of an id that two Bioseqs hold, in any order.
            let sorted = When::Sorted;
            let (copy, no_version) = (("gb|AB000018.2|", sorted), ("gb|AB000018|", sorted));
            assert!(!last(&[&[copy, no_version]]));
            assert!(!last(&[&[no_version, copy]]));
            assert!(last(&[&[no_version, ("gb|AB000018.1|", sorted)]]));
            assert!(last(&[&[copy], &[copy]]));
            // The id that two hold matches another Bioseq, read in this query or an earlier one.
            let (one, held_twice) = (("gb|AB000019.1|", sorted), ("gb|AB000019|", sorted));
            assert!(!last(&[&[one, held_twice]]));
            assert!(!last(&[&[held_twice, one]]));
            assert!(!last(&[&[one], &[held_twice]]));
            assert!(last(&[&[held_twice, held_twice]]));
            // Two equal Bioseqs are one.
            let (equal, no_version) = (("gb|AB000020.2|", sorted), ("gb|AB000020|", sorted));
            assert!(last(&[&[no_version, equal]]));
            // Review 20 of PR #2182, M3: an id that matches another Bioseq of the report, beside
            // copies of any other id, in this query or a later one (probe `sbd`).
            let (matched, copy) = ([(named, sorted), (own, sorted)], ("gb|AB000018.2|", sorted));
            assert!(last(&[&matched]));
            assert!(!last(&[&[matched[0], matched[1], copy]]));
            assert!(!last(&[&matched, &[copy]]));
            assert!(last(&[&[matched[0], copy], &[("lcl|b", sorted)]]));

            // In NCBI's order over all reads (`When::Ordered`) an id finds the loaded Bioseq, which
            // stays the answer of each text of its handle (row `d75_zb4_0sh3_np`).
            let [all, further] = [false, true].map(|letters| When::Ordered { letters });
            let found = |reads: &[(&str, When)]| {
                let mut subjects = Subjects::default();
                let read = reads.iter().map(|&(text, when)| {
                    let index = subjects.index_when(inputs, scope, &seq_id(text), when);
                    match subjects.sources[index.ok()?] {
                        SubjectSource::Bioseq(at) => Some(at),
                        _ => panic!("{text}"),
                    }
                });
                read.collect::<Vec<_>>()
            };
            assert_eq!(found(&[(own, all), (named, all)])[0], Some(0));
            let lower = "gb|ab000013.2|LOCN";
            assert_eq!(
                found(&[(named, all), (own, all), ("lcl|a", all), (lower, all)]),
                [Some(1), Some(1), Some(0), Some(1)]
            );
            assert_eq!(found(&[(lower, all), (named, all)])[0], Some(0));
            assert_eq!(
                found(&[("gb|AB000020.2|", all), ("gb|AB000020|", all)]),
                [Some(16), Some(16)]
            );
            assert_eq!(found(&[("gb|AB000020|", all)]), [Some(15)]);
            // One of two, as memory addresses decide: with the letters of both, where only those
            // are shown.
            let two = two.map(|(id, _)| (id, all));
            assert_eq!(found(&[two[0], two[1], (bare, all)])[2], None);
            assert_eq!(
                found(&[
                    two[0],
                    two[1],
                    (bare, further),
                    (bare, further),
                    (bare, all)
                ])[2..],
                [Some(5), Some(5), None]
            );
            let apart = ("gb|AB000017.1|LOCP", all);
            assert_eq!(found(&[two[0], apart, (bare, further)])[2], None);

            let mut subjects = Subjects::default();
            for (text, when) in [(two[0].0, table), (two[1].0, table), (bare, letters)] {
                let id = seq_id(text);
                subjects.index_when(inputs, scope, &id, when).unwrap();
            }
            subjects.end_query(inputs.formats(), scope).unwrap();
            let mut finds = DisplayFinds::of(scope, &subjects, Answers::NoneKept).unwrap();
            finds.read_further(scope, &seq_id(bare), &subjects, 2);
            let described = finds.described(scope, &subjects.sources[2]).unwrap();
            let Described::Unsure(holders) = described else {
                panic!("one Bioseq");
            };
            assert_eq!(holders.len(), 2);
            for holder in [BioseqKey::Subject(5), BioseqKey::Subject(6)] {
                assert!(holders.contains(&holder));
            }

            // The scope's answer for the printed id of the Bioseq `b` is the loaded one.
            let mut subjects = Subjects::default();
            for (text, when) in shown {
                let id = seq_id(text);
                subjects.index_when(inputs, scope, &id, when).unwrap();
            }
            subjects.end_query(inputs.formats(), scope).unwrap();
            let mut finds = DisplayFinds::of(scope, &subjects, Answers::NoneKept).unwrap();
            finds.read(scope, &seq_id(twin_named), &subjects.sources[0]);
            finds.read_further(scope, &seq_id(twin), &subjects, 1);
            let described = finds.described(scope, &subjects.sources[1]).unwrap();
            assert_eq!(described, Described::Unsure(vec![BioseqKey::Subject(3)]));
        });
    });
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
/// Without the prefetch, a read finds the Bioseq that a read before it loaded and that the id
/// matches. SAM's reads come in the order of its records (`Subjects::record_read`), whatever the
/// archive's; an id whose own key finds the loaded one takes it (`loaded_by_own_key`),
/// refused where the description table loads the better match before the
/// alignments read the id (`best_match_loaded`).
#[test]
fn a_read_takes_the_match_that_a_record_or_the_table_loaded_before() {
    let seqs = [
        seq_text(
            "local str \"a\", genbank { name \"LOCN\", accession \"AB000013\", version 1 }",
            "MKVL",
        ),
        seq_text("genbank { accession \"AB000013\" }", "MKVA"),
        seq_text("local str \"b\"", "MKVC"),
    ];
    let (best, bare, mixed) = ("lcl|a", "gb|AB000013|", "gb|AB000013|LOCN");
    with_bioseqs(&seqs, |bioseqs| {
        without_prefetch(bioseqs, false, |inputs, scope| {
            // Whether the records that read `ids` in the order `order` are written, and whether a
            // subject is still not read then: `differs`, whether the Bioseqs' letters do, and
            // `renames`, whether a Bioseq kept for an id has another accession.
            let records = |ids: &[&str], order: &[usize], (differs, renames): (bool, bool)| {
                let mut subjects = Subjects::default();
                let when = When::Unordered;
                let ids: Vec<_> = ids.iter().map(|text| seq_id(text)).collect();
                let of = |id| subjects.index_when(inputs, scope, id, when).unwrap();
                let slots: Vec<usize> = ids.iter().map(of).collect();
                subjects.end_query(inputs.formats(), scope).unwrap();
                assert!(!subjects.late.is_empty());
                let written = order.iter().all(|&at| {
                    let (named, formats) = ((&ids[at], &ids[at], slots[at]), inputs.formats());
                    let read =
                        subjects.record_read(formats, scope, named, |_, _| differs, |_| renames);
                    read.is_ok()
                });
                (written, !subjects.late.is_empty())
            };
            let (no, letters, name) = ((false, false), (true, false), (false, true));
            assert_eq!(
                records(&["lcl|b", best], &[1, 0, 1], letters),
                (true, false)
            );
            assert_eq!(records(&[best, bare], &[0], letters), (true, true));
            assert_eq!(records(&[best, bare], &[0, 1], letters), (false, true));
            assert_eq!(records(&[best, bare], &[0, 1], no), (true, true));
            // The Bioseq of an id that no record reads is still not read.
            assert_eq!(
                records(&["lcl|b", best, bare], &[1, 0], letters),
                (true, true)
            );
            // The second record of an id has the name of the Bioseq kept for it (probe `ubd`).
            assert_eq!(records(&[best, bare], &[0, 1], name), (true, true));
            assert_eq!(records(&[best, bare], &[0, 1, 1], name), (false, true));
            assert_eq!(records(&[best, bare], &[0, 1, 1], no), (true, true));
            assert_eq!(records(&[best, bare], &[1, 0, 1], name), (true, false));

            // The order of the records decides only where a name matches another Bioseq.
            let decide = |ids: &[&str]| {
                let mut subjects = Subjects::default();
                let ids: Vec<_> = ids.iter().map(|text| seq_id(text)).collect();
                let of = |id| {
                    let index = subjects.index_when(inputs, scope, id, When::Unordered);
                    (id, index.unwrap())
                };
                let named: Vec<_> = ids.iter().map(of).collect();
                let decide = subjects.records_decide(scope, named.into_iter());
                (decide, subjects.late.len())
            };
            assert_eq!(decide(&["lcl|b", best]), (false, 0));
            assert_eq!(decide(&["lcl|b", best, bare]), (true, 3));

            let own_key = |ids: &[(&str, When)]| {
                let mut subjects = Subjects::default();
                let mut found = Vec::new();
                for &(text, when) in ids {
                    let id = seq_id(text);
                    found.push(subjects.index_when(inputs, scope, &id, when).unwrap());
                }
                let decided = subjects.end_query(inputs.formats(), scope).is_ok();
                (found, decided)
            };
            let (table, alignments) = (When::InTurn, When::Alignments);
            let read = [(bare, table), (mixed, alignments)];
            assert_eq!(own_key(&read), (vec![0, 0], true));
            let read = [(bare, table), (mixed, alignments), (best, table)];
            assert_eq!(own_key(&read), (vec![0, 0, 1], false));
            // Nothing is loaded before: the best of all matches.
            let read = [(mixed, table), (best, table)];
            assert_eq!(own_key(&read), (vec![0, 0], true));

            // A read of `mixed` first in the sort finds the best of all, a later one may not.
            let sorted = When::Sorted;
            assert!(own_key(&[(mixed, sorted), ("lcl|b", sorted)]).1);
            assert!(!own_key(&[(mixed, sorted), (bare, sorted)]).1);
        });
    });
    // Review 20 of PR #2182, M5: the best of all matches is one of two unequal Bioseqs of one
    // handle, but the loaded match is the one of the id's own key (probe `va`).
    let version = "genbank { accession \"AB000013\", version 1 }";
    let seqs = [
        seq_text("genbank { accession \"AB000013\" }", "MKVA"),
        seq_text(version, "MKVL"),
        seq_text(&format!("local str \"b\", {version}"), "MKVC"),
    ];
    with_bioseqs(&seqs, |bioseqs| {
        without_prefetch(bioseqs, false, |inputs, scope| {
            let found = |ids: &[(&str, When)]| {
                let mut subjects = Subjects::default();
                let mut found = Vec::new();
                for &(text, when) in ids {
                    let id = seq_id(text);
                    found.push(subjects.index_when(inputs, scope, &id, when).ok()?);
                }
                subjects.end_query(inputs.formats(), scope).ok()?;
                Some(found)
            };
            let (table, alignments) = (When::InTurn, When::Alignments);
            assert_eq!(found(&[(bare, table), (mixed, table)]), Some(vec![0, 0]));
            assert_eq!(
                found(&[(bare, table), (mixed, alignments)]),
                Some(vec![0, 0])
            );
            assert_eq!(found(&[(mixed, table)]), None);
            let read = [(bare, table), (mixed, alignments), ("lcl|b", table)];
            assert_eq!(found(&read), None);
        });
    });
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690, 760-786
/// Review 16 of PR #2182, M2: an id that no Bioseq holds and that NCBI asks its servers for ends
/// the prefetch before the scope keeps an answer. The object is refused where the order of the
/// reads then decides which Bioseq a Seq-align id finds and the report shows the subject; not
/// without such an id, nor where every id finds one Bioseq in any order (rows `d75_tte_0`,
/// `d75_app1_0`).
#[test]
fn an_id_for_the_servers_refuses_an_id_that_the_order_of_the_reads_decides() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let shared = "genbank { accession \"AB000013\", version 2 }";
    let seqs = [
        seq_text(shared, "MKVL"),
        seq_text(&format!("local str \"one\", {shared}"), "MKVA"),
        seq_text("local str \"two\"", "MKVC"),
        seq_text("genbank { accession \"AB000088\", version 1 }", "MKVD"),
        seq_text("genbank { accession \"AB000088\", version 2 }", "MKVE"),
    ];
    // Matches both of the last two weakly.
    let bare = "genbank { accession \"AB000088\" }";
    let servers = "genbank { accession \"AB000077\", version 1 }";
    let (one, two) = ("local str \"one\"", "local str \"two\"");
    let nowhere = "local str \"nowhere\"";
    with_bioseqs(&seqs, |bioseqs| {
        without_prefetch(bioseqs, false, |inputs, _| {
            // The prefetch of Seq-aligns of the subject ids `ids`, on the query's minus strand
            // where `flipped`: whether it threw (`None`: refused).
            let run = |ids: &[&str], flipped: bool, shown: Shown| {
                let strand = if flipped { "minus" } else { "plus" };
                let values: Vec<_> = ids
                    .iter()
                    .map(|id| {
                        let text = format!(
                            "Seq-align ::= {{ type partial, dim 2, segs denseg {{ dim 2, \
                             numseg 1, ids {{ local str \"q\", {id} }}, starts {{ 0, 0 }}, \
                             lens {{ 4 }}, strands {{ {strand}, plus }} }} }}"
                        );
                        let read = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
                        assert!(read.1.is_empty(), "{:?}", read.1);
                        read.0.unwrap()
                    })
                    .collect();
                let aligns: Vec<_> = values
                    .iter()
                    .map(|value| V::new(named::SEQ_ALIGN, value))
                    .collect();
                let index = scope_index(bioseqs, |_, _, _| {});
                let mut scope = ScopeBioseqs::new(&[], bioseqs, index, inputs.loaders, false);
                let whole = 0..aligns.len();
                let sets = std::slice::from_ref(&whole);
                assert!(prefetches(&mut scope, None, sets));
                let mut subjects = Subjects::default();
                prefetch_object(sets, &aligns, &mut subjects, inputs, &scope, None, shown).ok()
            };
            let threw = |ids: &[&str], flipped: bool, shown: Shown| {
                run(ids, flipped, shown).map(|run| run.threw)
            };
            let subject = Shown::Subject;
            assert_eq!(threw(&[one, shared], false, subject), Some(false));
            assert_eq!(threw(&[one, shared, nowhere], false, subject), Some(false));
            assert_eq!(threw(&[one, shared, servers], false, subject), None);
            assert_eq!(threw(&[servers, one, shared], false, subject), None);
            let nothing = Shown::Nothing;
            assert_eq!(threw(&[one, shared, servers], false, nothing), Some(false));
            assert_eq!(threw(&[one, two, servers], false, subject), Some(false));
            // The lookups come before the length of a flipped range, whose throw ends the pass.
            assert_eq!(threw(&[one, shared, nowhere], true, subject), Some(true));
            let after = [nowhere, one, shared, servers];
            assert_eq!(threw(&after, true, subject), None);
            assert_eq!(threw(&[one, two, servers], true, subject), Some(true));
            // Every Bioseq is loaded by then, but where the lookups come in pieces.
            assert_eq!(threw(&[bare, servers], false, subject), Some(false));
            let others: Vec<String> = (0..200).map(|n| format!("local str \"n{n}\"")).collect();
            let mut many: Vec<&str> = others.iter().map(String::as_str).collect();
            many.push(bare);
            assert_eq!(threw(&many, false, subject), Some(false));
            many.push(servers);
            assert_eq!(threw(&many, false, subject), None);
            assert_eq!(threw(&many[2..], false, subject), Some(false));
            // What the scope keeps for the display ids of the description table.
            let answers = |ids: &[&str], flipped: bool| run(ids, flipped, subject).unwrap().answers;
            assert_eq!(answers(&[one, two, nowhere], false), Answers::Every);
            assert_eq!(answers(&[one, two, servers], false), Answers::NoneKept);
            assert_eq!(answers(&[one, two, servers], true), Answers::NoneKept);
            // NCBI's throw at the null handle's length comes after the lookups of all ids.
            assert_eq!(answers(&[one, two, nowhere], true), Answers::Every);
            assert_eq!(answers(&[nowhere, one, two], true), Answers::Every);
            many[200] = two;
            assert_eq!(answers(&many, false), Answers::Unknown);
        });
    });
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882, 919-938
/// In a request whose queries are locations on its `-subject` Bioseqs, an id that two unequal
/// Bioseqs hold names several (refused by name): the order of all lookups decides there. Without
/// locations it finds the first added. An id of one Bioseq finds it in both.
#[test]
fn a_shared_id_names_several_with_query_locations() {
    let seqs = [
        seq_text("genbank { accession \"AB000013\", version 1 }", "ACGTACGT"),
        seq_text("genbank { accession \"AB000013\", version 1 }", "TTTTACGT"),
        seq_text("genbank { accession \"AB000099\", version 1 }", "GGGGACGT"),
    ];
    with_bioseqs(&seqs, |bioseqs| {
        let index = scope_index(bioseqs, |_, _, _| {});
        let mut scope = ScopeBioseqs::new(&[], bioseqs, index, &LoaderRun::default(), false);
        for locations in [false, true] {
            scope.own_finds = OwnHandleFinds {
                locations,
                ..OwnHandleFinds::default()
            };
            let find = |text: &str| {
                let id = seq_id(text);
                scope.subjects_holding(&OwnKeys::of(&id), &id).unwrap()
            };
            let shared = find("gb|AB000013.1|");
            if locations {
                assert!(matches!(shared, Some(Finds::Several)));
            } else {
                assert!(matches!(shared, Some(Finds::One(0))));
            }
            assert!(matches!(find("gb|AB000099.1|"), Some(Finds::One(2))));
        }
    });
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
