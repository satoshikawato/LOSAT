use super::*;

// Probes E01-E08, F01-F04 of line DI-8 (`search_strategy.cpp:444-498`) and D6 GI/IPG lists.
#[test]
fn the_archive_parameter_follows_the_list_option() {
    use crate::report::archive::fields;
    use crate::report::archive::options::{Param, ParamValue};
    let filter = |taxids: bool, negative: bool| DbFilterArgs {
        taxids: (taxids && !negative).then(|| std::ffi::OsString::from("1")),
        negative_taxids: (taxids && negative).then(|| std::ffi::OsString::from("1")),
        seqidlist: (!taxids && !negative).then(|| std::ffi::OsString::from("f")),
        negative_seqidlist: (!taxids && negative).then(|| std::ffi::OsString::from("f")),
        ..DbFilterArgs::default()
    };
    assert_eq!(
        filter(true, false).archive_parameters(&[], &[9606, 10090]),
        vec![Param::new(
            fields::TAXID_LIST,
            ParamValue::IntegerList(vec![9606, 10090]),
        )]
    );
    // A missing taxonomy file: the list object of NCBI has no id.
    assert_eq!(
        filter(true, false).archive_parameters(&[], &[]),
        vec![Param::new(
            fields::TAXID_LIST,
            ParamValue::IntegerList(Vec::new()),
        )]
    );
    assert_eq!(
        filter(false, true).archive_parameters(&[], &[]),
        vec![Param::new(
            fields::NEGATIVE_TAXID_LIST,
            ParamValue::IntegerList(Vec::new()),
        )]
    );
    assert!(DbFilterArgs::default()
        .archive_parameters(&[], &[])
        .is_empty());

    // Positive and negative GI lists write GiList/NegativeGiList + empty TaxidList/NegativeTaxidList,
    // and a 0-GI file writes only the empty TaxidList/NegativeTaxidList.
    let pos_gi = DbFilterArgs {
        gilist: Some(std::ffi::OsString::from("g.gil")),
        ..DbFilterArgs::default()
    };
    assert_eq!(
        pos_gi.archive_parameters(&[101, 102], &[]),
        vec![
            Param::new(
                fields::GI_LIST_INT8,
                ParamValue::BigIntegerList(vec![101, 102]),
            ),
            Param::new(fields::TAXID_LIST, ParamValue::IntegerList(Vec::new())),
        ]
    );
    assert_eq!(
        pos_gi.archive_parameters(&[], &[]),
        vec![Param::new(
            fields::TAXID_LIST,
            ParamValue::IntegerList(Vec::new()),
        )]
    );
    let neg_gi = DbFilterArgs {
        negative_gilist: Some(std::ffi::OsString::from("g.gil")),
        ..DbFilterArgs::default()
    };
    assert_eq!(
        neg_gi.archive_parameters(&[102, 101], &[]),
        vec![
            Param::new(
                fields::NEGATIVE_GI_LIST_INT8,
                ParamValue::BigIntegerList(vec![102, 101]),
            ),
            Param::new(
                fields::NEGATIVE_TAXID_LIST,
                ParamValue::IntegerList(Vec::new()),
            ),
        ]
    );

    // IPG lists write empty TaxidList / NegativeTaxidList; other lists take precedence over IPG.
    let pos_ipg = DbFilterArgs {
        ipglist: Some(std::ffi::OsString::from("p.ipg")),
        negative_ipglist: Some(std::ffi::OsString::from("n.ipg")),
        ..DbFilterArgs::default()
    };
    assert_eq!(
        pos_ipg.archive_parameters(&[], &[]),
        vec![Param::new(
            fields::TAXID_LIST,
            ParamValue::IntegerList(Vec::new()),
        )]
    );
    let neg_ipg = DbFilterArgs {
        negative_ipglist: Some(std::ffi::OsString::from("n.ipg")),
        ..DbFilterArgs::default()
    };
    assert_eq!(
        neg_ipg.archive_parameters(&[], &[]),
        vec![Param::new(
            fields::NEGATIVE_TAXID_LIST,
            ParamValue::IntegerList(Vec::new()),
        )]
    );
    let gi_and_ipg = DbFilterArgs {
        gilist: Some(std::ffi::OsString::from("g.gil")),
        ipglist: Some(std::ffi::OsString::from("p.ipg")),
        ..DbFilterArgs::default()
    };
    assert_eq!(
        gi_and_ipg.archive_parameters(&[101], &[]),
        vec![
            Param::new(fields::GI_LIST_INT8, ParamValue::BigIntegerList(vec![101])),
            Param::new(fields::TAXID_LIST, ParamValue::IntegerList(Vec::new())),
        ]
    );
}

#[test]
fn lines_end_as_ncbis_stream_reader_ends_them() {
    let lines = |text: &str| -> Vec<String> {
        stream_lines(text.as_bytes())
            .into_iter()
            .map(|line| String::from_utf8(line).unwrap())
            .collect()
    };
    assert_eq!(lines("9606\n10090\n"), ["9606", "10090"]);
    assert_eq!(
        lines("9606\r\n\r\n  10090  \r\n\n"),
        ["9606", "", "  10090  ", ""]
    );
    assert_eq!(lines("9606"), ["9606"]);
    assert_eq!(lines("1\r2"), ["1", "2"]);
    assert!(lines("").is_empty());
}

/// NCBI 2.17.0 (`blastp -taxids 9606 -outfmt 11` with the reads of the taxonomy file failing past
/// its first page; line RG-F3 item O-3, probe M2): the post of the read that fails while the query
/// steps is one error message of the archive, and the list is then an invalid taxid list. The
/// reads fail as the system's do: the file is read through a handle on its first page alone.
#[cfg(target_os = "linux")]
#[test]
fn a_taxonomy_read_that_fails_in_the_query_is_one_error_post() {
    use crate::report::archive::{
        ArchiveEncoding, ArchiveHandle, ArchiveRequest, DiagTee, OptionsHandle,
    };
    let new_handle = || {
        ArchiveHandle::new(
            ArchiveEncoding::Text,
            ArchiveRequest {
                program: "blastp",
                application: "blastp",
                service: "plain",
                algorithm: Vec::new(),
                database: None,
                subjects: None,
                step_number: None,
            },
            OptionsHandle::default(),
        )
    };
    let bytes = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/taxfilter/taxonomy4blast.sqlite3"),
    )
    .unwrap();
    let dir = crate::utils::test_dir::TempDir::unique("db-filter-taxonomy-read");
    let blastdb = crate::utils::test_dir::ncbi_dir(&dir);
    let file = blastdb.join(TAXONOMY_FILE);
    std::fs::write(&file, &bytes).unwrap();
    let first_page = dir.join("first_page");
    std::fs::write(&first_page, &bytes[..4096]).unwrap();
    crate::seqdb::file::refused_reads::refuse(&file, &first_page);
    let settings = ApplicationSettings {
        blastdb: Some(crate::utils::os_bytes::path_bytes(&blastdb).into_owned()),
        ..ApplicationSettings::default()
    };
    let filter = DbFilterArgs {
        taxids: Some(OsString::from("9606")),
        ..DbFilterArgs::default()
    };
    let handle = new_handle();
    let mut seen: Vec<u8> = Vec::new();
    let result = {
        let mut tee = DiagTee::new(&mut seen, handle.clone());
        let mut diagnostics = RunDiagnostics::new(&mut tee, Some(&handle));
        filter.resolve(&settings, "blastp", &mut diagnostics)
    };
    let error = result.expect_err("the failed read ends the list");
    assert!(
        format!("{error:#}").contains("Invalid taxidlist file"),
        "{error:#}"
    );
    let read_error = ReadError::Unreadable(crate::seqdb::SeqDbError::Read {
        path: file.clone(),
        source: std::io::Error::from_raw_os_error(5),
    });
    let post = QueryReadFailure::of(&read_error)
        .expect("a failed read is SQLite's read error")
        .finalize_post("blastp");
    assert_eq!(seen, post);
    // The same message as an error post of the text: one message, of severity ERROR.
    let error_post = new_handle();
    error_post
        .write_post(&mut Vec::new(), ERROR, &post)
        .unwrap();
    let expected = error_post.take_messages();
    assert_eq!(expected.len(), 1);
    assert_eq!(expected[0].0, ERROR);
    assert_eq!(handle.take_messages(), expected);
}

/// NCBI BLAST+ 2.17.0 (`blastn -db tfe_n -taxids 7742` on a taxonomy file whose index key of a text
/// parent has its overflow chain cut: line RL4 probe idxtext, 2026-12-22): SQLite finds the file
/// damaged while the query steps; the statement's destructor posts "[11] database disk image is
/// malformed", and the list is an invalid taxid list (exit status 1 in NCBI's run).
#[test]
fn a_damaged_taxonomy_file_in_the_query_posts_sqlites_corrupt_error() {
    let bytes = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/seqdb/taxsqlite/index_text.sqlite3"),
    )
    .unwrap();
    let dir = crate::utils::test_dir::TempDir::unique("db-filter-taxonomy-corrupt");
    let blastdb = crate::utils::test_dir::ncbi_dir(&dir);
    std::fs::write(blastdb.join(TAXONOMY_FILE), &bytes).unwrap();
    let settings = ApplicationSettings {
        blastdb: Some(crate::utils::os_bytes::path_bytes(&blastdb).into_owned()),
        ..ApplicationSettings::default()
    };
    let filter = DbFilterArgs {
        taxids: Some(OsString::from("7742")),
        ..DbFilterArgs::default()
    };
    let mut seen: Vec<u8> = Vec::new();
    let error = filter
        .resolve(
            &settings,
            "blastn",
            &mut RunDiagnostics::new(&mut seen, None),
        )
        .expect_err("the damaged index ends the list");
    assert!(
        format!("{error:#}").contains("Invalid taxidlist file"),
        "{error:#}"
    );
    let root = crate::ncbi_exception::NCBI_BUILD_ROOT;
    let place = |line: u32, function: &str| {
        format!(
            "    T0 \"{root}/src/db/sqlite/sqlitewrapp.cpp\", line {line}: Error: \
             (CSQLITE_Exception::eStmtFinalize) ncbi::{function}() - "
        )
    };
    let ncbi = format!(
        "Error: (1010.3) [blastn] [Error in x_Finalize()] Exception: NCBI C++ Exception:\n\
         {}Error from sqlite3: [11] database disk image is malformed\n\
         {}Cannot finalize statement\n\n",
        place(193, "s_ProcessErrorCode"),
        place(684, "CSQLITE_Statement::x_Finalize"),
    );
    assert_eq!(
        String::from_utf8(seen).unwrap(),
        crate::wording::losat_text(&ncbi)
    );
}
