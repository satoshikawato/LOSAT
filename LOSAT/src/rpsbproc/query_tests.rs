use super::*;
use crate::rpsbproc::archive::{DenseSeg, StdAlign, StdLoc, StdPair};
use crate::rpsbproc::data::DataFiles;
use crate::seqid::model::{Dbtag, TextseqId};

/// The data files of the fixtures (`tests/fixtures/rpsbproc/data`).
fn fixture_data() -> CddData {
    let file = |name: &str| {
        format!(
            "{}/tests/fixtures/rpsbproc/data/{name}",
            env!("CARGO_MANIFEST_DIR")
        )
        .into_bytes()
    };
    CddData::load(&DataFiles {
        cddids: file("cddid.tbl"),
        spfeats: file("cddannot.dat"),
        genfeats: file("cddannot_generic.dat"),
        bscores: file("bitscore_specific.txt"),
        cdtrack: file("cdtrack.txt"),
        famlinks: file("family_superfamily_links"),
    })
    .unwrap()
}

// The refusals of a nucleotide query's `Std-seg`s (cdalignproc_biodata.cpp:195-232,
// Seq_align.cpp:339-358 and rpsbproc_main.cpp:1809,1836, cited at `process_cd_query` and
// `query_row_id`): a first segment with fewer than 2 ids is read past its end (PS16c oracle
// `noids1`: segmentation fault in both 0.5.1 builds); a first location of a variant whose
// id LOSAT does not look up. A kept hit whose range starts or ends at 2^31 - 1, whose
// DOMAINS line overflows NCBI's `int` (PS16c review oracle `plusmax`, PS16-Q1 oracle
// `ntplusmax` and its nearby input), is kept whatever the strand, with its range
// (PD-LOSAT-NCBI-DEFECTS exception 12). A hit whose PSSM-ID is 0 is dropped before it is
// classified or printed.
#[test]
fn refusals_of_translated_hits() {
    let data = fixture_data();
    let local = ParsedSeqId::Local(ObjectId::Str(b"Query_1".to_vec()));
    let cdd = |tag: i32| {
        Some(ParsedSeqId::General(Dbtag {
            db: b"CDD".to_vec(),
            tag: ObjectId::Id(tag),
        }))
    };
    // (`process_blast_results` takes the residues out of its queries: a new query each run.)
    let entries = || {
        [SeqEntry::Seq(Query {
            ids: vec![local.clone()],
            mol: 1,
            length: Some(6),
            seq_data: Some(("iupacna", b"ACGTAC".to_vec())),
            ..Query::default()
        })]
    };
    let run =
        |query_id: QueryRowId, hit_id: Option<ParsedSeqId>, from: u32, to: u32, strand: i32| {
            let align = Align {
                segs: Segs::Std(Box::new(StdAlign {
                    query_id,
                    hit_id,
                    null_hit_id: false,
                    segs: vec![StdPair {
                        query: StdLoc::Int {
                            from,
                            to,
                            strand: Some(strand),
                        },
                        hit: StdLoc::Int {
                            from: 0,
                            to: 2,
                            strand: None,
                        },
                    }],
                })),
                score: Some(10),
                e_value: Some(1e-5),
                bit_score: Some(40.5),
                num_ident: None,
                score_problem: None,
            };
            match process_blast_results(&mut entries(), &[align], &data) {
                Ok(queries) => Ok(queries[0]
                    .aligns
                    .iter()
                    .map(|align| (align.from, align.to))
                    .collect::<Vec<_>>()),
                Err(ProcessError::Unsupported(message)) => Err(message),
                Err(other) => panic!("{other:?}"),
            }
        };
    let row = || QueryRowId::Id(local.clone());
    let refused = |message: &str| Err(format!("{message} is not supported by LOSAT's rpsbproc"));
    assert_eq!(
        run(row(), None, 0, 2, 1),
        refused("a Seq-align whose first Std-seg has fewer than 2 ids (NCBI reads past them)")
    );
    assert_eq!(
        run(QueryRowId::Location("packed-int"), cdd(5), 0, 2, 1),
        refused("a Std-seg without ids whose first location is a packed-int")
    );
    let end = 0x7fff_ffff;
    for strand in [0, 1, 3, 255] {
        assert_eq!(
            run(row(), cdd(5), 0, end, strand),
            Ok(vec![(0, i64::from(end))])
        );
    }
    let end = i64::from(end);
    assert_eq!(
        run(row(), cdd(5), 0x7fff_ffff, 0x7fff_ffff, 1),
        Ok(vec![(end, end)])
    );
    assert_eq!(run(row(), cdd(0), 0, 0x7fff_ffff, 1), Ok(vec![]));
}

/// A protein query of `ids` (`Query_1`, or none) for the tests of `process_blast_results`.
fn protein_query(ids: Vec<ParsedSeqId>) -> [SeqEntry; 1] {
    [SeqEntry::Seq(Query {
        ids,
        title: Some(b"q".to_vec()),
        mol: 3,
        length: Some(79),
        seq_data: Some(("ncbieaa", vec![b'A'; 79])),
        ..Query::default()
    })]
}

fn local(name: &str) -> ParsedSeqId {
    ParsedSeqId::Local(ObjectId::Str(name.as_bytes().to_vec()))
}

fn cdd_id(tag: i32) -> ParsedSeqId {
    ParsedSeqId::General(Dbtag {
        db: b"CDD".to_vec(),
        tag: ObjectId::Id(tag),
    })
}

/// A Dense-seg alignment with `ids` (and the index of a `NULL` id among the first two).
fn dense_align(ids: Vec<ParsedSeqId>, null_id: Option<usize>) -> Align {
    Align {
        segs: Segs::Denseg(DenseSeg {
            ids,
            null_id,
            starts: vec![4, 0],
            lens: vec![70],
        }),
        score: Some(337),
        e_value: Some(5e-57),
        bit_score: Some(133.9),
        num_ident: Some(60),
        score_problem: None,
    }
}

/// `process_blast_results` of `entries` and `aligns`: the number of hits of each query, or the
/// class and message of NCBI's exception, or LOSAT's refusal.
fn hits_or_error(
    mut entries: [SeqEntry; 1],
    aligns: &[Align],
) -> Result<Vec<usize>, (&'static str, String)> {
    match process_blast_results(&mut entries, aligns, &fixture_data()) {
        Ok(queries) => Ok(queries.iter().map(|query| query.aligns.len()).collect()),
        Err(ProcessError::Exception(exception)) => Err((
            exception.kind(),
            String::from_utf8(exception.get_msg().to_vec()).unwrap(),
        )),
        Err(ProcessError::Unsupported(message) | ProcessError::Std(message)) => {
            Err(("refused", message))
        }
    }
}

// `CSeq_align::GetSeq_id` of row 0 of a Dense-seg without ids (Dense_seg.cpp:154-162, cited at
// `query_row_id`): NCBI's `CSeqalignException` at each alignment that the query's loop reads, so
// before the refusal of a query without ids and before the scores of the alignments before it
// (read after the loop); an alignment after the first one of another query is not read. A `NULL`
// first id, and a single id (`ParseAlignSegs` reads `ids[1]`), are refused.
#[test]
fn a_dense_seg_without_ids_throws_ncbis_exception() {
    let query = || protein_query(vec![local("Query_1")]);
    let hit = || dense_align(vec![local("Query_1"), cdd_id(488084)], None);
    let no_ids = || dense_align(Vec::new(), None);
    let thrown = Err((
        "CSeqalignException::eInvalidRowNumber",
        "CDense_seg::GetSeq_id(): can not get seq-id for the row requested.".to_string(),
    ));
    assert_eq!(hits_or_error(query(), &[hit()]), Ok(vec![1]));
    assert_eq!(hits_or_error(query(), &[no_ids()]), thrown);
    assert_eq!(hits_or_error(query(), &[hit(), no_ids()]), thrown);
    let mut other_type = hit();
    other_type.score_problem = Some(ScoreProblem::OtherType("score"));
    assert_eq!(hits_or_error(query(), &[other_type, no_ids()]), thrown);
    assert_eq!(
        hits_or_error(protein_query(Vec::new()), &[no_ids()]),
        thrown
    );
    assert_eq!(
        hits_or_error(protein_query(Vec::new()), &[hit()]),
        Err((
            "refused",
            "a query Bioseq without ids (NCBI dereferences its missing id) is not supported by LOSAT's rpsbproc".to_string()
        ))
    );
    let other_query = dense_align(vec![local("Query_2"), cdd_id(488084)], None);
    assert_eq!(
        hits_or_error(query(), &[hit(), other_query, no_ids()]),
        Ok(vec![1])
    );
    assert_eq!(
        hits_or_error(query(), &[dense_align(vec![cdd_id(488084)], Some(0))]),
        Err((
            "refused",
            "a Dense-seg whose first id is NULL (NCBI stops with a NULL pointer stack trace) is not supported by LOSAT's rpsbproc".to_string()
        ))
    );
    assert_eq!(
        hits_or_error(query(), &[dense_align(vec![local("Query_1")], None)]),
        Err((
            "refused",
            "a Dense-seg with fewer than 2 ids or fewer starts than 2 per segment (NCBI reads past them) is not supported by LOSAT's rpsbproc".to_string()
        ))
    );
}

// `ParseAlignScores` (biodata_blast.cpp:214-262, cited at `process_cd_query`): the first of the
// four scores whose value is of the other variant, when it comes before any `NULL` `Score`
// (`archive::Align::score_problem`), throws NCBI's `CInvalidChoiceSelection` (`GetInt` of `score`
// and `num_ident`, `GetReal` of `e_value` and `bit_score`), on a kept hit only: a hit whose
// PSSM-ID is 0 is dropped unread, and a subject id that is not `general` throws first. A `NULL`
// `Score` first is refused.
#[test]
fn a_score_of_the_other_value_type_throws_ncbis_exception() {
    let query = || protein_query(vec![local("Query_1")]);
    let with = |tag: ParsedSeqId, problem: ScoreProblem| {
        let mut align = dense_align(vec![local("Query_1"), tag], None);
        align.score_problem = Some(problem);
        align
    };
    for (name, getter, held) in [
        ("score", "Int", "real"),
        ("num_ident", "Int", "real"),
        ("e_value", "Real", "int"),
        ("bit_score", "Real", "int"),
    ] {
        assert_eq!(
            hits_or_error(query(), &[with(cdd_id(488084), ScoreProblem::OtherType(name))]),
            Err((
                "CInvalidChoiceSelection::eFail",
                format!(
                    "CScore::C_Value::Get{getter}(): Invalid choice selection: NCBI-Seqalign::Score.value.{held}"
                )
            )),
            "{name}"
        );
    }
    assert_eq!(
        hits_or_error(
            query(),
            &[with(cdd_id(0), ScoreProblem::OtherType("score"))]
        ),
        Ok(vec![0])
    );
    assert_eq!(
        hits_or_error(
            query(),
            &[with(local("x"), ScoreProblem::OtherType("score"))]
        ),
        Err((
            "CInvalidChoiceSelection::eFail",
            "CSeq_id::GetGeneral(): Invalid choice selection: NCBI-Seqloc::Seq-id.local"
                .to_string()
        ))
    );
    assert_eq!(
        hits_or_error(query(), &[with(cdd_id(488084), ScoreProblem::Null)]),
        Err((
            "refused",
            "a Seq-align whose score list reaches a NULL Score (NCBI stops with a NULL pointer stack trace) is not supported by LOSAT's rpsbproc".to_string()
        ))
    );
}

// `Get1LetterSeqData` (biodata_core.cpp:199-253, cited at `one_letter_residues`): the
// literals of `ext delta` one after another (NCBIstdaa and NCBI8aa converted), cut to
// `inst.length`; the `seq-data` first when both are set.
#[test]
fn residues_of_delta_literals() {
    let query =
        |seq_data: Option<(&'static str, Vec<u8>)>, delta: Vec<(&'static str, Vec<u8>)>| Query {
            ids: vec![ParsedSeqId::Local(ObjectId::Str(b"Query_1".to_vec()))],
            mol: 3,
            length: Some(5),
            seq_data,
            delta_literals: delta,
            ..Query::default()
        };
    let residues = |mut query: Query| fill_sequence(&mut query).map(|(_, _, _, residues)| residues);
    let delta = vec![
        ("ncbieaa", b"MK".to_vec()),
        ("ncbistdaa", vec![1, 25, 27, 0]),
    ];
    assert_eq!(
        residues(query(None, delta.clone())).ok(),
        Some(b"MKA*J".to_vec())
    );
    assert_eq!(
        residues(query(Some(("iupacaa", b"WW".to_vec())), delta)).ok(),
        Some(b"WW".to_vec())
    );
    assert_eq!(
        residues(query(
            None,
            vec![("ncbieaa", b"MK".to_vec()), ("ncbi8aa", vec![1, 28, 255])],
        ))
        .ok(),
        Some(vec![b'M', b'K', b'A', 0xff, 0xff])
    );
}

// `CStdaaToEaa` (sequtil_tables.cpp:1822-1855, cited at `one_letter`): NCBIstdaa and NCBI8aa
// codes from 28 are the byte 0xff, so a query with them meets NCBI's later errors: the
// unassigned `inst.length`, then a `DefLine` that is not a string.
#[test]
fn ncbistdaa_codes_from_28() {
    let query = |name: &'static str, length: Option<u32>, defline_error| Query {
        ids: vec![ParsedSeqId::Local(ObjectId::Str(b"Query_1".to_vec()))],
        mol: 3,
        length,
        seq_data: Some((name, vec![0, 27, 28, 255])),
        defline_error,
        ..Query::default()
    };
    let message = |result: Result<_, ProcessError>| match result {
        Ok(_) => panic!("an error"),
        Err(ProcessError::Exception(exception)) => {
            String::from_utf8(exception.get_msg().to_vec()).unwrap()
        }
        Err(ProcessError::Unsupported(message) | ProcessError::Std(message)) => {
            panic!("{message}")
        }
    };
    let int = Some(DeflineError::NonString("int"));
    for name in ["ncbistdaa", "ncbi8aa"] {
        assert_eq!(
            fill_sequence(&mut query(name, Some(4), None))
                .map(|(_, _, _, residues)| residues)
                .ok(),
            Some(vec![b'-', b'J', 0xff, 0xff])
        );
        assert_eq!(
            message(fill_sequence(&mut query(name, None, int))),
            "CSeq_inst::GetLength(): Attempt to get unassigned member NCBI-Sequence::Seq-inst.length"
        );
        assert_eq!(
            message(fill_sequence(&mut query(name, Some(4), int))),
            "CUser_field::C_Data::GetStr(): Invalid choice selection: NCBI-General::User-field.data.int"
        );
    }
}

// `SeqDataTo1LtrSeq` of `gap` data (biodata_core.cpp:193-194, cited at `one_letter`): no
// letters and no exception, so NCBI meets its later errors (the unassigned `inst.length`, a
// `DefLine` that is not a string) as for any query, and otherwise goes on with no letters and
// the length of `inst.length`, as for a query without `seq-data`: `ext` is not read when
// `seq-data` is set (`Get1LetterSeqData`, biodata_core.cpp:199-246), and a literal of `gap` data
// in `ext delta` is skipped, so the kind of the letters is that of the first literal with letters.
#[test]
fn gap_data_gives_no_letters() {
    let query = |length: Option<u32>, defline_error| Query {
        ids: vec![local("Query_1")],
        mol: 3,
        length,
        seq_data: Some(("gap", Vec::new())),
        defline_error,
        ..Query::default()
    };
    let message = |result: Result<_, ProcessError>| match result {
        Ok(_) => panic!("an error"),
        Err(ProcessError::Exception(exception)) => {
            String::from_utf8(exception.get_msg().to_vec()).unwrap()
        }
        Err(ProcessError::Unsupported(message) | ProcessError::Std(message)) => message,
    };
    let int = Some(DeflineError::NonString("int"));
    assert_eq!(
        message(fill_sequence(&mut query(None, int))),
        "CSeq_inst::GetLength(): Attempt to get unassigned member NCBI-Sequence::Seq-inst.length"
    );
    assert_eq!(
        message(fill_sequence(&mut query(Some(79), int))),
        "CUser_field::C_Data::GetStr(): Invalid choice selection: NCBI-General::User-field.data.int"
    );
    let filled = |mut query: Query| {
        fill_sequence(&mut query)
            .map(|(accession, _, length, residues)| (accession, length, residues))
            .ok()
    };
    assert_eq!(
        filled(query(Some(79), None)),
        Some((b"Query_1".to_vec(), 79, Vec::new()))
    );
    // With `ext delta`: its letters and a `NULL` `Delta-seq` in it are not read.
    let mut with_delta = query(Some(79), None);
    with_delta.delta_literals = vec![("ncbieaa", b"MK".to_vec())];
    with_delta.delta_null = true;
    assert_eq!(
        filled(with_delta),
        Some((b"Query_1".to_vec(), 79, Vec::new()))
    );
    // Literals of `gap` data in `ext delta`, without `seq-data`: they set no kind, so the first
    // literal with letters sets it, nucleotide or protein.
    let delta = |literals: Vec<(&'static str, Vec<u8>)>| Query {
        ids: vec![local("Query_1")],
        mol: 1,
        length: Some(9),
        delta_literals: literals,
        ..Query::default()
    };
    assert_eq!(
        filled(delta(vec![("gap", Vec::new())])),
        Some((b"Query_1".to_vec(), 9, Vec::new()))
    );
    assert_eq!(
        filled(delta(vec![
            ("gap", Vec::new()),
            ("iupacna", b"AC".to_vec()),
            ("gap", Vec::new()),
            ("ncbieaa", b"MK".to_vec()),
            ("iupacna", b"GT".to_vec()),
        ])),
        Some((b"Query_1".to_vec(), 9, b"ACGT".to_vec()))
    );
    assert_eq!(
        filled(delta(vec![
            ("gap", Vec::new()),
            ("ncbieaa", b"MK".to_vec()),
            ("iupacna", b"AC".to_vec()),
        ])),
        Some((b"Query_1".to_vec(), 9, b"MK".to_vec()))
    );
}

// A query whose `seq-data` is `gap` keeps its hits (`ProcessBlastResults`), with no letters and
// the length of `inst.length`; the sites, which read its letters, are refused where they are
// printed (as for a query without `seq-data`).
#[test]
fn a_gap_query_keeps_its_hits() {
    let mut entries = protein_query(vec![local("Query_1")]);
    let SeqEntry::Seq(query) = &mut entries[0] else {
        unreachable!()
    };
    query.seq_data = Some(("gap", Vec::new()));
    let hit = dense_align(vec![local("Query_1"), cdd_id(488084)], None);
    let queries = process_blast_results(&mut entries, &[hit], &fixture_data()).unwrap();
    assert_eq!(queries.len(), 1);
    assert_eq!(
        (
            queries[0].length,
            queries[0].residues.len(),
            queries[0].aligns.len()
        ),
        (79, 0, 1)
    );
}

// A `NULL` `Seqdesc` (`Query::descr_null`, `Query::defline_error`, cited at `fill_sequence`): one
// that the title or the taxid scan reaches is refused before the title for any query; a later one
// is reached by `ObtainUserDeflineFromBioseq` only, for a local-id query, in document order with
// the failures of the `CFastaReader` objects (an `int` `DefLine` before it throws `GetStr`).
#[test]
fn a_null_seqdesc_is_refused_where_ncbi_reaches_it() {
    let query = |local: bool, descr_null, defline_error| Query {
        ids: vec![if local {
            ParsedSeqId::Local(ObjectId::Str(b"Query_1".to_vec()))
        } else {
            ParsedSeqId::Gi(5)
        }],
        title: Some(b"q".to_vec()),
        mol: 3,
        length: Some(4),
        seq_data: Some(("ncbieaa", b"MKAL".to_vec())),
        descr_null,
        defline_error,
        ..Query::default()
    };
    let outcome = |mut query: Query| match fill_sequence(&mut query) {
        Ok(_) => "processed".to_string(),
        Err(ProcessError::Exception(exception)) => {
            String::from_utf8(exception.get_msg().to_vec()).unwrap()
        }
        Err(ProcessError::Unsupported(message) | ProcessError::Std(message)) => message,
    };
    let refused = "a query Bioseq that reaches a NULL Seqdesc in Bioseq.descr (NCBI stops with a NULL pointer stack trace) is not supported by LOSAT's rpsbproc";
    let int = Some(DeflineError::NonString("int"));
    let null = Some(DeflineError::NullSeqdesc);
    for local in [true, false] {
        assert_eq!(outcome(query(local, Some(true), int)), refused);
    }
    assert_eq!(
        outcome(query(true, Some(false), int)),
        "CUser_field::C_Data::GetStr(): Invalid choice selection: NCBI-General::User-field.data.int"
    );
    assert_eq!(outcome(query(true, Some(false), null)), refused);
    assert_eq!(outcome(query(false, Some(false), null)), "processed");
}

// `SeqDataTo1LtrSeq` of the nucleotide encodings (biodata_core.cpp:149-197 and the
// `CSeqportUtil` tables, cited at `one_letter`): NCBI2na 4 bases per byte from the high
// bits, NCBI4na 2 (code 0 is `N`), NCBI8na 1 (codes from 16 the byte 0xff), IUPACna as it
// is; cut to `inst.length`; the literals of a delta of the kind of the first one only
// (`litType`); NCBIpna throws `CSeqportUtil`'s `runtime_error`.
#[test]
fn residues_of_nucleotide_encodings() {
    let query = |length: u32,
                 seq_data: Option<(&'static str, Vec<u8>)>,
                 delta: Vec<(&'static str, Vec<u8>)>| Query {
        ids: vec![ParsedSeqId::Local(ObjectId::Str(b"Query_1".to_vec()))],
        mol: 1,
        length: Some(length),
        seq_data,
        delta_literals: delta,
        ..Query::default()
    };
    let residues = |mut query: Query| fill_sequence(&mut query).map(|(_, _, _, residues)| residues);
    // 0x1B = 00 01 10 11, 0xE4 = 11 10 01 00.
    assert_eq!(
        residues(query(7, Some(("ncbi2na", vec![0x1b, 0xe4])), vec![])).ok(),
        Some(b"ACGTTGC".to_vec())
    );
    assert_eq!(
        residues(query(4, Some(("ncbi4na", vec![0x01, 0x2f])), vec![])).ok(),
        Some(b"NACN".to_vec())
    );
    assert_eq!(
        residues(query(3, Some(("ncbi8na", vec![4, 15, 16])), vec![])).ok(),
        Some(vec![b'G', b'N', 0xff])
    );
    assert_eq!(
        residues(query(9, Some(("iupacna", b"acgTUx".to_vec())), vec![])).ok(),
        Some(b"acgTUx".to_vec())
    );
    let delta = vec![
        ("iupacna", b"AC".to_vec()),
        ("ncbieaa", b"MK".to_vec()),
        ("ncbi2na", vec![0xff]),
    ];
    assert_eq!(
        residues(query(10, None, delta)).ok(),
        Some(b"ACTTTT".to_vec())
    );
    let Err(ProcessError::Std(what)) = residues(query(4, Some(("ncbipna", vec![0; 5])), vec![]))
    else {
        panic!("NCBIpna throws");
    };
    assert_eq!(what, "Requested conversion not implemented");
}

// serial/exception.cpp:86-150 (cited at `choice_selection`); NCBI's rpsbproc printed the first
// one for a profile database with `lcl|` ids (PS16a probe 2).
#[test]
fn choice_selection_messages() {
    let message = |error| match error {
        ProcessError::Exception(exception) => {
            String::from_utf8(exception.get_msg().to_vec()).unwrap()
        }
        ProcessError::Unsupported(message) | ProcessError::Std(message) => {
            panic!("{message}")
        }
    };
    assert_eq!(
        message(choice_selection(
            "NCBI-Seqloc",
            "Seq-id",
            "general",
            "local"
        )),
        "CSeq_id::GetGeneral(): Invalid choice selection: NCBI-Seqloc::Seq-id.local"
    );
    assert_eq!(
        message(choice_selection("NCBI-Blast4", "Blast4-cutoff", "e-value", "raw-score")),
        "CBlast4_cutoff::GetE_value(): Invalid choice selection: NCBI-Blast4::Blast4-cutoff.raw-score"
    );
    assert_eq!(
        message(choice_selection(
            "NCBI-Seqloc",
            "Seq-loc",
            "packed-int",
            "int"
        )),
        "CSeq_loc::GetPacked_int(): Invalid choice selection: NCBI-Seqloc::Seq-loc.int"
    );
    // The CHOICE type of a member (a `.` in its name), as NCBI's rpsbproc printed it for a
    // `CFastaReader` `DefLine` whose value is not a string.
    assert_eq!(
        message(choice_selection(
            "NCBI-General",
            "User-field.data",
            "str",
            "int"
        )),
        "CUser_field::C_Data::GetStr(): Invalid choice selection: NCBI-General::User-field.data.int"
    );
}

// serialobject.cpp:266-306 (cited at `unassigned_member`); NCBI's rpsbproc printed it for a
// query without `inst.length` (PS16a review oracle O3-9).
#[test]
fn unassigned_member_message() {
    let ProcessError::Exception(exception) =
        unassigned_member("NCBI-Sequence", "Seq-inst", "length")
    else {
        panic!("an exception");
    };
    assert_eq!(exception.site().kind, "CUnassignedMember::eGet");
    assert_eq!(
        exception.get_msg(),
        b"CSeq_inst::GetLength(): Attempt to get unassigned member NCBI-Sequence::Seq-inst.length"
    );
}

// Seq_id.cpp:2292-2326 and biodata_core.cpp:1030-1046 (cited at `query_accession`): the
// label of the best id, after its first `:`, then after its first `|`.
#[test]
fn query_labels() {
    let query = |ids: Vec<ParsedSeqId>| Query {
        ids,
        mol: 3,
        ..Query::default()
    };
    let local = ParsedSeqId::Local(ObjectId::Str(b"Query_1".to_vec()));
    assert_eq!(query_accession(&query(vec![local.clone()])), b"Query_1");
    let general = ParsedSeqId::General(Dbtag {
        db: b"CDD".to_vec(),
        tag: ObjectId::Id(5),
    });
    assert_eq!(query_accession(&query(vec![general])), b"5");
    let refseq = ParsedSeqId::Other(TextseqId {
        accession: Some(b"NP_414783".to_vec()),
        version: Some(1),
        ..TextseqId::default()
    });
    // FastaAARank prefers the RefSeq id to the local one.
    assert_eq!(query_accession(&query(vec![local, refseq])), b"NP_414783.1");
    assert_eq!(query_accession(&query(vec![ParsedSeqId::Gi(123)])), b"123");
    assert_eq!(query_accession(&query(Vec::new())), b"");
}

// `CBioseq::IsNa` (Bioseq.cpp:345-348, Seq_inst.hpp:90-95) and `GetDescrTitleFromBioseq`
// (biodata_core.cpp:297-366, ncbiobj.hpp:1047-1054): `dna` (1), `rna` (2) and `na` (4) are NA
// while `not-set` (0), `aa` (3) and `other` (255) are not; an explicit `title` descriptor (even
// empty) wins over `annot`, else `AnnotTitle::Title` is used, else empty; a `NULL` `Seq-annot` or
// `Seq-feat` reached before a matching feature is refused.
#[test]
fn query_title_and_is_na_mol() {
    assert!(!is_na_mol(0));
    assert!(is_na_mol(1));
    assert!(is_na_mol(2));
    assert!(!is_na_mol(3));
    assert!(is_na_mol(4));
    assert!(!is_na_mol(255));

    let base = |title: Option<Vec<u8>>, annot_title: AnnotTitle| Query {
        ids: vec![ParsedSeqId::Local(ObjectId::Str(b"Query_1".to_vec()))],
        title,
        annot_title,
        mol: 3,
        length: Some(1),
        seq_data: Some(("ncbieaa", b"M".to_vec())),
        ..Query::default()
    };
    let title_of = |mut q: Query| fill_sequence(&mut q).map(|(_, t, _, _)| t);

    assert_eq!(
        title_of(base(
            Some(b"explicit".to_vec()),
            AnnotTitle::Title(b"feat".to_vec())
        ))
        .ok(),
        Some(b"explicit".to_vec())
    );
    assert_eq!(
        title_of(base(Some(Vec::new()), AnnotTitle::Title(b"feat".to_vec()))).ok(),
        Some(Vec::new())
    );
    assert_eq!(
        title_of(base(
            Some(b"ok".to_vec()),
            AnnotTitle::NullElement("a NULL Seq-annot in Bioseq.annot")
        ))
        .ok(),
        Some(b"ok".to_vec())
    );
    assert_eq!(
        title_of(base(None, AnnotTitle::Title(b"from prot".to_vec()))).ok(),
        Some(b"from prot".to_vec())
    );
    assert_eq!(
        title_of(base(None, AnnotTitle::None)).ok(),
        Some(Vec::new())
    );
    let Err(ProcessError::Unsupported(msg)) = title_of(base(
        None,
        AnnotTitle::NullElement("a NULL Seq-annot in Bioseq.annot"),
    )) else {
        panic!("expected refusal for NULL Seq-annot");
    };
    assert!(msg.contains("NULL Seq-annot"), "{msg}");
}
