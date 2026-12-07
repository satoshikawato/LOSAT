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
// longer refuses) and marks the query (`BelievedIds::found_as_other`); `read_inputs`, whose
// records leave those ids, refuses it, and so does a search of the records without them where
// their subjects find it (`api::run::check_inputs`), not where they do not.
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
    let marks: Vec<bool> = records
        .query
        .iter()
        .map(|record| record.believed().unwrap().found_as_other)
        .collect();
    assert_eq!(marks, [true, false]);
    let refusal = "a query and a subject record have the Seq-id lcl|k1 under -parse_deflines \
                   (NCBI BLAST+ shows them as one sequence); this is not supported by LOSAT's \
                   BLASTP";
    let error = read_inputs(&search, query, subject).unwrap_err();
    assert!(matches!(error, Error::Input(_)), "{error:?}");
    assert_eq!(error.to_string(), refusal);
    // The net: the records without the ids of their reading.
    let check = |inputs: Inputs<'_>| crate::api::run::check_inputs(&search, inputs);
    let lost = check(Inputs::new(&records.query, &records.subject)).unwrap_err();
    assert!(matches!(lost, Error::Input(_)), "{lost:?}");
    assert_eq!(lost.to_string(), refusal);
    assert!(check(records.inputs()).is_ok());
    let (_, others) = read_inputs(&search, b"", b">lcl|k3 s\nMKTAYIAKQR\n").unwrap();
    assert!(check(Inputs::new(&records.query, &others)).is_ok());
    // A query of the subject's defline and letters is one record with it: no find, no mark.
    let same = subject;
    let records = read_input_records(&search, same, subject).unwrap();
    assert!(!records
        .id_scope
        .as_deref()
        .is_some_and(crate::seqid::id_scope::IdScope::differs));
    assert!(!records.query[0].believed().unwrap().found_as_other);
    assert!(read_inputs(&search, same, subject).is_ok());
}
