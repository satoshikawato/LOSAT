//! `-xmlhelp` (line RG item E2x) against the programs' readers: the arguments that the programs'
//! options read (`names_read`), the refusal of `-xmlhelp` by the library and the Web engine's
//! parser, the runs of the programs on NCBI's reader (`run_with`) and the help that LOSAT Web's
//! ABI v2 prints. The tests of the filter itself are `ncbi_xmlhelp_tests.rs`.

use crate::blastinput::ncbi_environment::DiagTarget;
use crate::cli::{xml_help_refusal, xml_help_text, ArgvError};
use crate::dispatch::try_parse_from;
use crate::ncbi_app::args::{refusal, Refusal};
use crate::ncbi_xmlhelp::ncbi_argument_names;
use std::ffi::OsString;

// The programs of the reader and the test of an argument's element, which `ncbi_xmlhelp`'s tests
// use too.
#[path = "../../../tests/ncbi_xmlhelp_support/mod.rs"]
mod ncbi_xmlhelp_support;
use ncbi_xmlhelp_support::{has_argument, reader_programs};

/// NCBI's arguments that its application start reads before the arguments
/// (`ncbi_environment::preparse`), which the parser of the Web engine (`try_parse_from`: no
/// application start, as in these tests) refuses, and the help flags.
const READ_BEFORE_OR_HELP: [&str; 9] = [
    "version",
    "version-full",
    "version-full-xml",
    "version-full-json",
    "logfile",
    "conffile",
    "dryrun",
    "h",
    "help",
];

// The arguments of NCBI's XML, which NCBI's reader reads (its tables are made from the XML), and
// those that the programs' options read are one table (line RG DECISIONS K4i-2b-2 (2), item
// K4i-3c): each argument of the XML is read into the options under its name, or refused by name
// after the read (`Refusal::Read`, never read); the options read no other argument. Each read is
// of the argument's kind in the tables, a key or a flag as the XML says (the debug check of
// `Args::check_read`, on in the tests). The XML that `-xmlhelp` prints keeps exactly the arguments
// not refused (by name or at the run, `Refusal::Run`).
#[test]
fn the_xml_names_are_the_arguments_that_the_options_read() {
    for program in reader_programs() {
        let xml = xml_help_text(program).unwrap();
        let tool = crate::cli::reader::tool(program).unwrap();
        let read = crate::dispatch::core_tests::cli_options::names_read(tool);
        let names = ncbi_argument_names(program);
        for &(name, _) in &names {
            let kept = has_argument(&xml, name);
            if READ_BEFORE_OR_HELP.contains(&name) || name == "xmlhelp" || name == "help-full" {
                assert!(kept, "{program} -{name}");
                continue;
            }
            let row = refusal(program, name);
            let by_name = matches!(row, Some(Refusal::Read(_)));
            assert_eq!(read.contains(name), !by_name, "{program} -{name}");
            assert_eq!(kept, row.is_none(), "{program} -{name}");
        }
        // The options read nothing that the reader does not read (the hooks of LOSAT Web are no
        // argument).
        for name in read {
            assert!(
                names.iter().any(|&(xml, _)| xml == name),
                "{program} -{name} is no argument of NCBI's XML"
            );
        }
    }
}

// The library API and the Web engine's ABI v1 refuse `-xmlhelp` by name where the reader takes it as
// a flag; as a value it is a value, and after `-h` it is not read. The Web engine's ABI v2 prints the
// XML (`the_web_engine_prints_the_command_lines_help`).
#[test]
fn the_library_refuses_xmlhelp() {
    for program in reader_programs() {
        let error = try_parse_from(["losat", program, "-xmlhelp"]).unwrap_err();
        let shown = crate::cli::reader::tool(program).unwrap().refusal_name;
        assert_eq!(
            error,
            ArgvError::Refused(xml_help_refusal(shown)),
            "{program}"
        );
        // The printed `-h` may name `-xmlhelp` (rpsbproc's synopsis does); it is not refused.
        let short = try_parse_from(["losat", program, "-h", "-xmlhelp"]);
        assert!(
            !matches!(&short, Err(ArgvError::Refused(text)) if text.contains("-xmlhelp")),
            "{program}"
        );
    }
    let value = try_parse_from(["losat", "blastn", "-out", "-xmlhelp"]);
    assert!(!matches!(&value, Err(error) if error.to_string().contains("-xmlhelp")));
    type RunWith = fn(
        &[OsString],
        &mut dyn std::io::Read,
        &mut dyn std::io::Write,
        &mut dyn std::io::Write,
    ) -> i32;
    let readers: [(&str, RunWith); 10] = [
        ("BLASTDBCMD", crate::blastdbcmd::run_with),
        ("DUSTMASKER", crate::dustmasker::run_with),
        ("SEGMASKER", crate::segmasker::run_with),
        ("WINDOWMASKER", crate::windowmasker::run_with),
        ("CONVERT2BLASTMASK", crate::convert2blastmask::run_with),
        ("MAKEMBINDEX", crate::makembindex::run_with),
        ("MAKEPROFILEDB", crate::makeprofiledb::run_with),
        ("BLASTDB_ALIASTOOL", crate::blastdb_aliastool::run_with),
        ("BLASTDBCHECK", crate::blastdbcheck::run_with),
        ("BLAST_FORMATTER", crate::blast_formatter::run_with),
    ];
    for (shown, run_with) in readers {
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let status = run_with(
            &[OsString::from("-xmlhelp")],
            &mut std::io::empty(),
            &mut out,
            &mut err,
        );
        assert_eq!(status, 1, "{shown}");
        assert!(out.is_empty(), "{shown}");
        assert_eq!(
            String::from_utf8(err).unwrap(),
            format!("Error: {}\n", xml_help_refusal(shown)),
        );
    }
}

// The readers of blastdbcmd, dustmasker, segmasker, windowmasker, convert2blastmask,
// makembindex, makeprofiledb, blastdb_aliastool, blastdbcheck and blast_formatter (`ncbi_app`)
// read every argument of NCBI's XML (none is refused by name; their XML is NCBI's whole but for
// blast_formatter's `-rid`, which its run refuses): the argument with a value `1` for a key, then
// `-h`, writes the usage or an error of the value, never NCBI's
// `Unknown argument` or a refusal.
#[test]
fn the_ncbi_readers_read_every_argument_of_the_xml() {
    type RunWith = fn(
        &[OsString],
        &mut dyn std::io::Read,
        &mut dyn std::io::Write,
        &mut dyn std::io::Write,
    ) -> i32;
    let readers: [(&str, RunWith); 10] = [
        ("blastdbcmd", crate::blastdbcmd::run_with),
        ("dustmasker", crate::dustmasker::run_with),
        ("segmasker", crate::segmasker::run_with),
        ("windowmasker", crate::windowmasker::run_with),
        ("convert2blastmask", crate::convert2blastmask::run_with),
        ("makembindex", crate::makembindex::run_with),
        ("makeprofiledb", crate::makeprofiledb::run_with),
        ("blastdb_aliastool", crate::blastdb_aliastool::run_with),
        ("blastdbcheck", crate::blastdbcheck::run_with),
        ("blast_formatter", crate::blast_formatter::run_with),
    ];
    for (program, run_with) in readers {
        for (name, flag) in ncbi_argument_names(program) {
            // blastdb_aliastool's `-gi_file_out` is made as the reader reads it (`fPreOpen`): a
            // file `1` would be left in the test's directory (its reading is the fixture rows' G08,
            // G10 and G15, `tests/blastdb_aliastool_fixtures.rs`).
            if READ_BEFORE_OR_HELP.contains(&name) || name == "gi_file_out" {
                continue;
            }
            let mut words = vec![OsString::from(format!("-{name}"))];
            if !flag {
                words.push("1".into());
            }
            words.push("-h".into());
            let (mut out, mut err) = (Vec::new(), Vec::new());
            run_with(&words, &mut std::io::empty(), &mut out, &mut err);
            let err = String::from_utf8_lossy(&err);
            assert!(
                !err.contains("Unknown argument") && !err.contains("not supported by LOSAT"),
                "{program} -{name}: {err}"
            );
        }
    }
}

// Line WQA's D14 (2026-11-20): the reader of LOSAT Web's ABI v2 stops at the help words as the
// command line's does, `-xmlhelp` included, and the run prints the text that the command line's
// entry prints for them (`ncbi_app::read`, which `dispatch::main_entry` calls): NCBI's help, and
// the XML of `-xmlhelp`. The words before them are read first.
#[test]
fn the_web_engine_prints_the_command_lines_help() {
    use crate::cli::WEB_V2_PROGRAMS;
    use crate::dispatch::try_parse_with_printing_start;
    for program in WEB_V2_PROGRAMS {
        let web = |words: &[&str]| {
            let argv = ["losat", program].into_iter().chain(words.iter().copied());
            try_parse_with_printing_start(argv, &DiagTarget::Stderr, None).map(|_| ())
        };
        let xml = web(&["-evalue", "1", "-xmlhelp", "-bogus"]).unwrap_err();
        assert_eq!(
            xml,
            ArgvError::Printed(xml_help_text(program).unwrap()),
            "{program}"
        );
        let tool = crate::cli::reader::tool(program).unwrap();
        for (word, text) in [
            ("-h", crate::ncbi_app::short_usage(tool)),
            ("-help", crate::ncbi_app::help_text(tool.help).into_owned()),
            (
                "-help-full",
                crate::ncbi_app::help_text(tool.help).into_owned(),
            ),
        ] {
            let help = web(&["-dryrun", word]).unwrap_err();
            assert_eq!(help, ArgvError::Printed(text.clone()), "{program} {word}");
            let command_line = try_parse_from(["losat", program, word]).unwrap_err();
            assert_eq!(command_line, ArgvError::Printed(text), "{program} {word}");
        }
        let refused = web(&["-evalue", "x", "-xmlhelp"]).unwrap_err();
        assert!(matches!(refused, ArgvError::Report(_)), "{program}");
        // The library refuses `-xmlhelp`, naming the places that print it.
        assert!(xml_help_refusal(&program.to_ascii_uppercase())
            .contains("runs on the command line and in LOSAT Web of LOSAT's"));
    }
}
