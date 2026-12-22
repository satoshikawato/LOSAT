use super::*;

// Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
const PROTEIN: &[u8] =
    b">p1 a protein\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n";

#[test]
fn records_carry_the_readers_local_ids_and_titles() {
    let query = read_fasta(Program::Blastp, Role::Query, PROTEIN).unwrap();
    let subject = read_fasta(Program::Blastp, Role::Subject, PROTEIN).unwrap();
    assert_eq!(query.len(), 1);
    assert_eq!(query[0].local_id, "Query_1");
    assert_eq!(subject[0].local_id, "Subject_1");
    assert_eq!(query[0].title(), b"p1 a protein");
    assert_eq!(query[0].seq().len(), 66);
    // An input of white space only has no record; an empty input neither.
    assert!(read_fasta(Program::Blastn, Role::Query, b" \n\t\n")
        .unwrap()
        .is_empty());
    assert!(read_fasta(Program::Blastn, Role::Query, b"")
        .unwrap()
        .is_empty());
}

#[test]
fn the_readers_flags_follow_the_programs_molecules() {
    assert!(!is_protein(Program::Blastn, Role::Query));
    assert!(!is_protein(Program::Blastn, Role::Subject));
    assert!(is_protein(Program::Blastp, Role::Query));
    assert!(is_protein(Program::Blastp, Role::Subject));
    assert!(!is_protein(Program::Blastx, Role::Query));
    assert!(is_protein(Program::Blastx, Role::Subject));
    assert!(is_protein(Program::Tblastn, Role::Query));
    assert!(!is_protein(Program::Tblastn, Role::Subject));
    assert!(!is_protein(Program::Tblastx, Role::Query));
    assert!(!is_protein(Program::Tblastx, Role::Subject));
}

#[test]
fn a_reader_error_is_the_command_lines_message() {
    // A first line that is neither a defline nor plausible data (`!`, `#` and `;` open
    // comment lines): NCBI's CFastaReader error, with the CLI's prefix.
    let error = read_fasta(Program::Blastn, Role::Query, b"xyz{}[]|~`^&*()=+\n");
    match error {
        Err(error @ Error::Input(_)) => {
            let message = error.to_string();
            assert!(
                // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
                message.starts_with(&*crate::wording::losat_text(
                    "LOSAT query error: CFastaReader: Near line 1"
                )),
                "{message}"
            );
            assert!(!message.ends_with('\n'));
        }
        other => panic!("expected a reader error, got {other:?}"),
    }
}

#[test]
fn a_file_reads_as_the_command_line_opens_it() {
    use std::io::Write;
    let directory = crate::utils::test_dir::temp_dir().join(format!(
        "losat-read-input-file-{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&directory).unwrap();
    let plain = directory.join("q.fa");
    std::fs::write(&plain, PROTEIN).unwrap();
    assert_eq!(read_input_file(Role::Query, &plain).unwrap(), PROTEIN);
    let packed = directory.join("q.fa.gz");
    let mut encoder = flate2::write::GzEncoder::new(
        std::fs::File::create(&packed).unwrap(),
        flate2::Compression::default(),
    );
    encoder.write_all(PROTEIN).unwrap();
    encoder.finish().unwrap();
    assert_eq!(read_input_file(Role::Subject, &packed).unwrap(), PROTEIN);
    let missing = directory.join("none.fa");
    let error = read_input_file(Role::Subject, &missing).unwrap_err();
    assert_eq!(
        error,
        Error::Input(
            format!(
                "Command line argument error: Argument \"subject\". File is not accessible:  `{}'",
                missing.display()
            )
            .into()
        )
    );
    // A name that is not UTF-8 keeps its bytes, as on the command line (line LIB-B).
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStrExt;
        let missing = directory.join(std::ffi::OsStr::from_bytes(b"none\xE9.fa"));
        let error = read_input_file(Role::Query, &missing).unwrap_err();
        let expected = [
            b"Command line argument error: Argument \"query\". File is not accessible:  `"
                .as_slice(),
            missing.as_os_str().as_bytes(),
            b"'",
        ]
        .concat();
        assert_eq!(error, Error::Input(expected));
    }
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn inputs_default_names_are_query_and_subject() {
    let records = read_fasta(Program::Blastp, Role::Query, PROTEIN).unwrap();
    let inputs = Inputs::new(&records, &records);
    assert_eq!(
        (inputs.query_name, inputs.subject_name),
        ("query", "subject")
    );
    let named = inputs.named("q.faa", "s.faa");
    assert_eq!((named.query_name, named.subject_name), ("q.faa", "s.faa"));
}

// Line RG-XT item X7-6: a query whose Seq-id a subject record holds with other letters. The
// reading keeps the ids that found it (`InputRecords::id_scope`, which `read_search_inputs` no
// longer refuses); `read_inputs`, whose records leave those ids, refuses it, and so does a search
// of the records without them where their subjects find it (`api::run::check_inputs`), not where
// they do not.
#[test]
fn a_query_found_as_a_subject_keeps_the_ids_of_its_reading() {
    let search = crate::api::validate(Program::Blastp, &["-parse_deflines"]).unwrap();
    let subject: &[u8] = b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n";
    let query: &[u8] =
        b">lcl|k1 q\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n\
          >lcl|k2 q\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAP\n";
    let records = read_input_records(&search, query, subject).unwrap();
    assert!(records
        .id_scope
        .as_deref()
        .is_some_and(crate::seqid::id_scope::IdScope::differs));
    assert_eq!(records.query_end, QueryEnd::Input);
    let refusal = "a query and a subject record have the Seq-id lcl|k1 under -parse_deflines \
                   (NCBI BLAST+ shows them as one sequence); this is not supported by LOSAT's \
                   BLASTP";
    let error = read_inputs(&search, query, subject).unwrap_err();
    assert!(matches!(error, Error::Input(_)), "{error:?}");
    assert_eq!(error.to_string(), refusal);
    // The net: the records without the ids of their reading.
    let check = |inputs: Inputs<'_>| {
        crate::api::run::check_inputs(
            &search,
            inputs,
            &[crate::blastinput::app::output_format::TABULAR],
        )
        .map_err(|(refusal, _)| refusal)
    };
    let lost = check(Inputs::new(&records.query, &records.subject)).unwrap_err();
    assert!(matches!(lost, Error::Input(_)), "{lost:?}");
    assert_eq!(lost.to_string(), refusal);
    assert!(check(records.inputs()).is_ok());
    let (_, others) = read_inputs(&search, b"", b">lcl|k3 s\nMKTAYIAKQR\n").unwrap();
    assert!(check(Inputs::new(&records.query, &others)).is_ok());
    // A query of the subject's defline and letters is one record with it: no find.
    let same = subject;
    let records = read_input_records(&search, same, subject).unwrap();
    assert!(!records
        .id_scope
        .as_deref()
        .is_some_and(crate::seqid::id_scope::IdScope::differs));
    assert!(read_inputs(&search, same, subject).is_ok());
}

// Fix round F2 of #1991 (review R-c2, F2): the queries and the subjects of two readings, one of
// each, carry no ids of one reading. A search of them refuses what `read_inputs` refuses in one
// reading of both, in its words, and runs what it runs: a query found with other letters (own id;
// weakly, a `pir` accession for a query's name), and of two queries with one id the order
// decides (the first one's record is theirs: the subject's own record first is one record with
// it, a record of other letters first is refused); not the subject's own record, nor records of
// generated ids.
#[test]
fn two_readings_refuse_what_one_reading_refuses() {
    let search = crate::api::validate(Program::Blastp, &["-parse_deflines"]).unwrap();
    let subject: &[u8] = b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n";
    let other: &[u8] = b">lcl|k1 q\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAP\n";
    let (same_first, other_first) = ([subject, other].concat(), [other, subject].concat());
    let weak: [&[u8]; 2] = [
        b">pir||KCWEAK q\nMKTAYIAKQRQISFVKSHFSRQ\n",
        b">pir|KCWEAK| s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n",
    ];
    let generated: [&[u8]; 2] = [
        b">\nMKTAYIAKQRQISFVKSHFSRQ\n",
        b">\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n",
    ];
    let cases: [(&[u8], &[u8], bool); 6] = [
        (other, subject, true),
        (subject, subject, false),
        (&same_first, subject, false),
        (&other_first, subject, true),
        (weak[0], weak[1], true),
        (generated[0], generated[1], false),
    ];
    for (query, subject, refused) in cases {
        let context = String::from_utf8_lossy(query);
        let one = read_inputs(&search, query, subject).map(|_| ());
        let (queries, _) = read_inputs(&search, query, b"").unwrap();
        let (_, subjects) = read_inputs(&search, b"", subject).unwrap();
        let two = crate::api::run::check_inputs(
            &search,
            Inputs::new(&queries, &subjects),
            &[crate::blastinput::app::output_format::TABULAR],
        )
        .map_err(|(refusal, _)| refusal);
        assert_eq!(one.is_err(), refused, "{context}: {one:?}");
        assert_eq!(
            two.map_err(|error| error.to_string()),
            one.map_err(|error| error.to_string()),
            "{context}"
        );
    }
}

// The command line reads the subjects before the queries: with records of two readings, the
// refusal of the subjects for the search's format (two records of one weak id family, of the
// reader of a format other than the archive) comes before the refusal of a query that the subjects
// find as a record with other contents. LOSAT's command line with these records and
// `-parse_deflines -outfmt 6`: exit status 1 and the refusal of the subjects.
#[test]
fn a_refusal_of_the_subjects_comes_before_a_query_that_they_find() {
    use crate::blastinput::app::output_format::TABULAR;
    let search = crate::api::validate(Program::Blastp, &["-parse_deflines"]).unwrap();
    let subject = std::fs::read(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/db_search/x7s7/s_v3.fa"
    ))
    .unwrap();
    let query: &[u8] = b">gb|LOCUSV.1| other\nMKVLAAGIVGLLLAAQPALAWWKKRR\n";
    let (queries, _) = read_inputs(&search, query, b"").unwrap();
    let (_, subjects) = read_inputs(&search, b"", &subject).unwrap();
    let (error, role) =
        crate::api::run::check_inputs(&search, Inputs::new(&queries, &subjects), &[TABULAR])
            .unwrap_err();
    assert_eq!(
        error.to_string(),
        "two subject records have the accession of gb|LOCUSV| with and without a version under \
         -parse_deflines (NCBI BLAST+ shows them as one sequence); this is not supported by \
         LOSAT's BLASTP"
    );
    assert_eq!(role, Some(Role::Subject));
}

// Line RG-XT item X7-2h K7: two `-subject` records of one weak id family are each format's refusal
// (`check_subject_id_families`), with the text of that format's run alone (`run::check_inputs` of
// it alone): the archive (outfmt 11) lists them; a format that fails alone (LOSAT Web's besides the
// argv's own `-outfmt 11`) is refused and the others are checked on, where the run wrote them
// before; one that fails the call (the library's) ends the check with the refusal; a format refused
// before keeps its own refusal. Records without such a family refuse nothing.
#[test]
fn each_format_refuses_a_weak_id_family_as_its_run_alone() {
    use crate::api::local_blast::FormatRefusal::{FailsAlone, FailsCall};
    use crate::blastinput::app::output_format::{ARCHIVE_FORMAT, TABULAR};
    let search = crate::api::validate(Program::Blastp, &["-parse_deflines"]).unwrap();
    let subject = std::fs::read(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/db_search/x7s7/s_v3.fa"
    ))
    .unwrap();
    let (_, subjects) = read_inputs(&search, b"", &subject).unwrap();
    let alone = |number: i32| {
        crate::api::run::check_inputs(&search, Inputs::new(&[], &subjects), &[number])
            .map_err(|(refusal, _)| refusal.to_string())
    };
    assert!(alone(ARCHIVE_FORMAT).is_ok());
    let refusal = alone(TABULAR).unwrap_err();
    assert!(refusal.starts_with("two subject records have the accession of gb|LOCUSV| "));
    let text = |refused: &mut FormatRefusal| refused.take_refused().map(|error| error.to_string());
    let numbers = [ARCHIVE_FORMAT, 0, TABULAR, 7];
    // LOSAT Web's run of the argv's own archive: each other format fails alone.
    let mut refusals = [FailsCall, FailsAlone, FailsAlone, FailsAlone];
    check_subject_id_families(
        Program::Blastp,
        &subjects,
        numbers.into_iter().zip(&mut refusals),
    )
    .unwrap();
    assert!(matches!(refusals[0], FailsCall));
    for (number, refused) in numbers.into_iter().zip(&mut refusals).skip(1) {
        assert_eq!(
            alone(number),
            Err(refusal.clone()),
            "-outfmt {number} alone"
        );
        assert_eq!(text(refused), Some(refusal.clone()), "-outfmt {number}");
    }
    // The first format that fails the call ends the check with its refusal.
    let mut refusals = [FailsAlone, FailsCall, FailsAlone, FailsAlone];
    let error = check_subject_id_families(
        Program::Blastp,
        &subjects,
        numbers.into_iter().zip(&mut refusals),
    )
    .unwrap_err();
    assert_eq!(error.to_string(), refusal);
    assert!(refusals.iter().all(|refused| !refused.refused()));
    // A format refused before keeps its refusal; the next is refused.
    let mut refusals = [
        FormatRefusal::Refused(anyhow::anyhow!("an earlier refusal")),
        FailsAlone,
    ];
    check_subject_id_families(
        Program::Blastp,
        &subjects,
        [TABULAR, 7].into_iter().zip(&mut refusals),
    )
    .unwrap();
    assert_eq!(
        text(&mut refusals[0]).as_deref(),
        Some("an earlier refusal")
    );
    assert_eq!(text(&mut refusals[1]), Some(refusal.clone()));
    // The archive alone, and records of no family (two versions of one accession), refuse nothing.
    for (records, numbers) in [
        (&subjects[..], &[ARCHIVE_FORMAT][..]),
        (&subjects[..2], &numbers[..]),
    ] {
        let mut refusals: Vec<FormatRefusal> = numbers.iter().map(|_| FailsAlone).collect();
        check_subject_id_families(
            Program::Blastp,
            records,
            numbers.iter().copied().zip(&mut refusals),
        )
        .unwrap();
        assert!(refusals.iter().all(|refused| !refused.refused()));
    }
}

// The archive's refusal of a record whose first word had a range (`archive_records_refusal`):
// the library's reading keeps the mark (`BelievedIds::ranged`), and a search that writes the
// archive refuses the record, as the command line's reader of `-outfmt 11` refuses it as it reads
// (a subject first, which it reads first); a search that writes another format runs.
#[test]
fn the_archive_refuses_a_record_with_a_range() {
    use crate::blastinput::app::output_format::{ARCHIVE_FORMAT, TABULAR};
    let search = crate::api::validate(Program::Blastn, &["-parse_deflines"]).unwrap();
    let good: &[u8] = b">s1 x\nACGTACGTACGTAAACCCGGGTTT\n";
    let ranged: &[u8] = b">rs:3-20 r\nACGTACGTACGTAAACCCGGGTTT\n";
    for (query, subject, role) in [
        (good, ranged, "subject"),
        (ranged, good, "query"),
        (ranged, ranged, "subject"),
    ] {
        let (queries, subjects) = read_inputs(&search, query, subject).unwrap();
        let inputs = Inputs::new(&queries, &subjects);
        assert!(crate::api::run::check_inputs(&search, inputs, &[TABULAR]).is_ok());
        let (error, _) =
            crate::api::run::check_inputs(&search, inputs, &[ARCHIVE_FORMAT]).unwrap_err();
        assert_eq!(
            error.to_string(),
            format!(
                "a {role} Seq-id with a range under -parse_deflines in the BLAST archive is not \
                 supported by LOSAT's BLASTN"
            )
        );
    }
}

// Fix round F3 of #1991 (review RR-c3, N6): the mark of a record that left its reading is of its
// whole letters (`FastaRecord::archive_letters`), as the reading's: a query cut from the subject's
// own record (`FastaRecord::cut`) runs, and one cut to the letters of a subject of its defline
// that is another record is refused, each as one reading of the whole records does.
#[test]
fn a_cut_record_is_marked_with_its_whole_letters() {
    let search = crate::api::validate(Program::Blastp, &["-parse_deflines"]).unwrap();
    let whole: &[u8] = b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n";
    let short: &[u8] = b">lcl|k1 s\nMKTAYIAKQR\n";
    let (queries, _) = read_inputs(&search, whole, b"").unwrap();
    let cut = [queries[0].cut(0, 10)];
    assert_eq!(cut[0].seq(), b"MKTAYIAKQR");
    for (subject, refused) in [(whole, false), (short, true)] {
        let context = String::from_utf8_lossy(subject);
        let one = read_inputs(&search, whole, subject).map(|_| ());
        let (_, subjects) = read_inputs(&search, b"", subject).unwrap();
        let two = crate::api::run::check_inputs(
            &search,
            Inputs::new(&cut, &subjects),
            &[crate::blastinput::app::output_format::TABULAR],
        )
        .map_err(|(refusal, _)| refusal);
        assert_eq!(one.is_err(), refused, "{context}: {one:?}");
        assert_eq!(
            two.map_err(|error| error.to_string()),
            one.map_err(|error| error.to_string()),
            "{context}"
        );
    }
}
