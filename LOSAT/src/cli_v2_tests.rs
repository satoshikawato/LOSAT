//! The tests of `cli` that read no program's command line: the programs' entry names, the version
//! request read before the arguments and the native error of an exception. The tests of the
//! grammar, which read the programs' command lines, are `dispatch::core_tests::cli_v2`.

// No NCBI counterpart: the command line's entry makes the application start of the program that
// `argv[1]` names when it is one of `ENTRY_NAMES`, and runs a parsed command with that start
// (`dispatch::main_entry`, which holds the start of every command it parses).
#[test]
fn every_program_is_an_entry_name_on_the_reader() {
    for (name, _) in crate::cli::PROGRAMS {
        assert!(
            crate::cli::ENTRY_NAMES.contains(&name),
            "the program {name} is not one of ENTRY_NAMES"
        );
        assert!(
            crate::cli::reader::tool(name).is_some(),
            "the program {name} is not on the reader"
        );
    }
}

#[test]
fn ncbi_version_request_reads_the_word_before_the_arguments() {
    use crate::cli::ncbi_version_request;
    let version = |words: &[&str]| ncbi_version_request(words.iter().copied());
    // NCBI's version, then LOSAT's name and version (the Owner 2026-12-10 「Q-VERLINE=A」).
    let losat = format!("2.17.0+ compatible (LOSAT {})", env!("CARGO_PKG_VERSION"));
    let text = version(&["losat", "blastn", "-version"]).unwrap();
    assert!(
        text.starts_with(&format!("blastn: {losat}\n Package: LOSAT ")),
        "{text}"
    );
    assert!(
        text.ends_with(", output compatible with blast 2.17.0\n"),
        "{text}"
    );
    assert!(version(&["losat", "makeblastdb", "-x", "-version"])
        .unwrap()
        .starts_with(&format!("makeblastdb: {losat}\n")));
    // Where another option expects its value, and next to invalid arguments.
    assert!(version(&["losat", "blastx", "-out", "-version"]).is_some());
    assert!(version(&["losat", "blastp", "-evalue", "x", "-version", "-bogus"]).is_some());
    // Not a request: after `--`, a longer word, no program, the top level.
    assert!(version(&["losat", "blastn", "--", "-version"]).is_none());
    // The value of `-logfile` or `-conffile` (NCBI logs to a file named `-version`).
    assert!(version(&["losat", "blastn", "-logfile", "-version"]).is_none());
    assert!(version(&["losat", "makeblastdb", "-conffile", "-version"]).is_none());
    assert!(version(&["losat", "blastn", "-logfile=x", "-version"]).is_some());
    assert!(version(&["losat", "blastn", "-version=1"]).is_none());
    assert!(version(&["losat", "blastn", "-version-full=1"]).is_none());
    // The full versions (line RG item E3, `ncbi_version::print`): the first version word is
    // printed.
    let full = version(&[
        "losat",
        "blastn",
        "-evalue",
        "x",
        "-version-full",
        "-version",
    ])
    .unwrap();
    assert!(
        full.starts_with(&format!("blastn: {losat}\n Package: LOSAT "))
            && full.ends_with(
                ", output compatible with blast 2.17.0\n Package-Config:  \n GI-64bit:  TRUE\n"
            ),
        "{full}"
    );
    assert!(version(&["losat", "makeblastdb", "-title", "-version-full-xml"])
        .unwrap()
        .contains(&format!(
            "<appname>makeblastdb</appname>\n<version_info major=\"{}\" minor=\"{}\" patch_level=\"{}\"",
            env!("CARGO_PKG_VERSION_MAJOR"),
            env!("CARGO_PKG_VERSION_MINOR"),
            env!("CARGO_PKG_VERSION_PATCH")
        )));
    assert!(version(&["losat", "rpsbproc", "-version-full-json", "-version"])
        .unwrap()
        .contains(&format!(
            "\"appname\": \"rpsbproc\",\n    \"version_info\": {{\"major\": {}, \"minor\": {}, \"patch_level\": {}",
            env!("CARGO_PKG_VERSION_MAJOR"),
            env!("CARGO_PKG_VERSION_MINOR"),
            env!("CARGO_PKG_VERSION_PATCH")
        )));
    assert!(version(&["losat", "rpstblastn", "-version-full"])
        .unwrap()
        .starts_with(&format!("rpstblastn: {losat}\n")));
    assert!(version(&["losat", "blastn", "--", "-version-full"]).is_none());
    assert!(version(&["losat", "blastn", "-logfile", "-version-full"]).is_none());
    assert!(version(&["losat", "-version"]).is_none());
    assert!(version(&["losat", "--version"]).is_none());
    assert!(version(&["losat", "nosuch", "-version"]).is_none());
    assert!(version(&["losat"]).is_none());
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:248-251
// NCBI reference (598d8ae6): c++/include/corelib/ncbiexpt.hpp:946
#[test]
fn native_error_exception_truncates_what_at_first_nul() {
    let site = crate::ncbi_exception::ThrowSite {
        file: "src/objects/seq/../seqloc/Seq_id.cpp",
        line: 2501,
        kind: "CSeqIdException::eFormat",
        function: Some("ncbi::objects::CSeq_id::Set"),
    };
    let plain = crate::ncbi_exception::NcbiException::new(site, b"Malformatted ID foo".to_vec());
    let plain_err = crate::cli::NativeError::exception(&plain);
    assert_eq!(plain_err.exit, 255);
    assert_eq!(plain_err.message, b"Error: Malformatted ID foo\n\n");

    let with_nul = crate::ncbi_exception::NcbiException::new(
        site,
        b"Malformatted ID \x00=\x00\x00\x00".to_vec(),
    );
    let nul_err = crate::cli::NativeError::exception(&with_nul);
    assert_eq!(nul_err.exit, 255);
    assert_eq!(nul_err.message, b"Error: Malformatted ID \n");
}
