//! The test of the `-logfile` check (`dispatch::accepted`) against NCBI's argument reader
//! (`ncbi_app::args`): the check reads a command line as the run reads it. `ncbi_app/args_tests.rs`
//! keeps the tests of the reader alone.

use std::ffi::OsString;

use crate::dispatch::accepted;
use crate::ncbi_app::args::parse;
use crate::report::run_files::OpenFiles;

#[path = "../../../tests/ncbi_args_support/mod.rs"]
mod ncbi_args_support;
use ncbi_args_support::{parse_words, tool};

// The -logfile check reads a command line with the run's reader
// (`accepted`): its verdict (an argument error, `-h` and `-help` end the run before it reads an
// input) and its defaults (blastdbcmd's `-db nr`, which the options of the lists exclude), and it
// makes no file of an `fPreOpen` key.
#[test]
fn the_check_reads_the_arguments_as_the_run_reads_them() {
    for (program, line, accepts) in [
        ("blastdbcmd", &["-entry", "all"][..], true),
        ("blastdbcmd", &["-list", "d"], true),
        ("blastdbcmd", &["-recursive"], true),
        ("blastdbcmd", &["-list", "d", "-db", "x"], false),
        (
            "blastdbcmd",
            &["-list", "d", "-show_blastdb_search_path"],
            false,
        ),
        ("blastdbcmd", &["-entry", "all", "-dbtype", "bogus"], false),
        ("blastdbcmd", &["-entry", "all", "-bogus_option"], false),
        ("blastdbcmd", &["-entry"], false),
        ("blastdbcmd", &["-h"], false),
        ("blastdbcmd", &["-help"], false),
        ("blastdbcheck", &["-dir", "d"], true),
        ("blastdbcheck", &["-dir", "d", "-db", "x"], false),
        ("blastdbcheck", &["-dir", "d", "-dbtype", "bogus"], false),
        ("deltablast", &["-db", "x"], true),
    ] {
        let words: Vec<OsString> = line.iter().map(OsString::from).collect();
        let checked = accepted(program, &words, &OpenFiles::disk());
        let parsed = parse_words(program, line);
        assert_eq!(checked.is_some(), accepts, "{program} {line:?}");
        assert_eq!(parsed.is_ok(), accepts, "{program} {line:?}");
        if let (Some(checked), Ok(parsed)) = (checked, parsed) {
            assert!(
                checked.defaults().eq(parsed.defaults()),
                "{program} {line:?}"
            );
        }
    }
    let db = |line: &[&str]| {
        let words: Vec<OsString> = line.iter().map(OsString::from).collect();
        accepted("blastdbcmd", &words, &OpenFiles::disk())
            .unwrap()
            .defaults()
            .find(|&(name, _)| name == "db")
            .map(|(_, value)| value.to_os_string())
    };
    assert_eq!(db(&["-entry", "all"]), Some(OsString::from("nr")));
    // The discovery options exclude `-db`, which then takes no default.
    assert_eq!(db(&["-recursive"]), None);
    assert_eq!(db(&["-db", "x"]), None);
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-args-accepted-{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let out = dir.join("x.bgl");
    let words: Vec<OsString> = vec![
        "-gi_file_in".into(),
        dir.join("in.txt").into_os_string(),
        "-gi_file_out".into(),
        out.clone().into_os_string(),
    ];
    assert!(accepted("blastdb_aliastool", &words, &OpenFiles::disk()).is_some());
    assert!(!out.exists(), "the check made -gi_file_out");
    // A file that the run's reader cannot open is the run's argument error, which the check's
    // reading gives too (NCBI 2.17.0: rc 1, the usage, nothing read): a
    // missing folder, a file as a folder, a directory, a name ending in `/` (new and a file's; on
    // every platform), the empty name.
    std::fs::write(dir.join("in.txt"), b"1\n").unwrap();
    let kept = dir.join("kept.bgl");
    std::fs::write(&kept, b"kept").unwrap();
    for (out, opens) in [
        (dir.join("nodir").join("x.bgl").into_os_string(), false),
        (dir.join("in.txt").join("x.bgl").into_os_string(), false),
        (dir.clone().into_os_string(), false),
        (OsString::from(format!("{}/new/", dir.display())), false),
        (OsString::from(format!("{}/", kept.display())), false),
        (OsString::new(), false),
        (OsString::from("-"), true),
        (kept.clone().into_os_string(), true),
    ] {
        let words: Vec<OsString> = vec![
            "-gi_file_in".into(),
            dir.join("in.txt").into_os_string(),
            "-gi_file_out".into(),
            out.clone(),
        ];
        let checked = accepted("blastdb_aliastool", &words, &OpenFiles::disk());
        assert_eq!(checked.is_some(), opens, "{out:?}");
        assert_eq!(std::fs::read(&kept).unwrap(), b"kept", "{out:?}");
        assert!(
            !dir.join("nodir").exists() && !dir.join("new").exists(),
            "{out:?}"
        );
        assert_eq!(
            parse(&tool("blastdb_aliastool"), &words).is_ok(),
            opens,
            "{out:?}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}
