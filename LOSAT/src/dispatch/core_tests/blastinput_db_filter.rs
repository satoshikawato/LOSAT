//! The test of the list options (`blastinput::db_filter`) that reads blastn's command line
//! (`dispatch::try_parse_from`): the exclusion of `-no_taxid_expansion` that NCBI's reader reads.
//! `blastinput/db_filter_tests.rs` keeps the tests of the lists alone.

use crate::blastinput::db_filter::DbFilterArgs;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::cli::NativeError;
use crate::report::archive::RunDiagnostics;

// NCBI BLAST+ 2.17.0, `blastn -window_masker_taxid N` with each taxid list: the list reads
// `-no_taxid_expansion`, which `-window_masker_taxid` excludes, before its own value or file.
#[test]
fn a_taxid_list_beside_an_excluded_no_taxid_expansion_is_ncbis_argument_error() {
    let read = |words: &[&str]| {
        let argv = ["LOSAT", "blastn"].iter().chain(words);
        match crate::dispatch::try_parse_from(argv) {
            Ok(crate::dispatch::Cli {
                command: crate::dispatch::Commands::Blastn(args),
            }) => args.db_filter,
            Ok(other) => panic!("not blastn: {other:?}"),
            Err(error) => panic!("{error}"),
        }
    };
    let resolve = |filter: &DbFilterArgs| {
        let mut seen: Vec<u8> = Vec::new();
        let result = filter.resolve(
            &ApplicationSettings::default(),
            "blastn",
            &mut RunDiagnostics::new(&mut seen, None),
        );
        (result, seen)
    };
    for (option, value) in [
        ("-taxids", "9606"),
        ("-taxids", "abc"),
        ("-taxidlist", "no_such_file"),
        ("-negative_taxids", "9606"),
        ("-negative_taxidlist", "no_such_file"),
    ] {
        for taxid in ["9606", "0", "-1"] {
            let filter = read(&["-db", "d", option, value, "-window_masker_taxid", taxid]);
            let (result, seen) = resolve(&filter);
            let error = result.expect_err("NCBI refuses the list");
            let error = error.downcast_ref::<NativeError>().unwrap();
            assert_eq!(error.exit, 1, "{option} {value} {taxid}");
            assert_eq!(
                String::from_utf8_lossy(&error.message),
                "Command line argument error: Argument \"no_taxid_expansion\". The value is \
                 excluded by other arguments.\n",
                "{option} {value} {taxid}"
            );
            assert!(seen.is_empty(), "{option} {value} {taxid}");
        }
        assert!(!read(&["-db", "d", option, value]).no_taxid_expansion_excluded);
    }
    // Without a list nothing reads the flag; another kind of list has its own error.
    let none = read(&["-db", "d", "-window_masker_taxid", "9606"]);
    assert!(none.no_taxid_expansion_excluded);
    assert!(resolve(&none).0.unwrap().is_none());
    let gis = read(&[
        "-db",
        "d",
        "-gilist",
        "no_such_file",
        "-window_masker_taxid",
        "9606",
    ]);
    let error = resolve(&gis).0.expect_err("the file is not there");
    assert!(
        !format!("{error:#}").contains("no_taxid_expansion"),
        "{error:#}"
    );
}
