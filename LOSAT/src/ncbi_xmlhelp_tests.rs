//! `-xmlhelp` (line RG item E2x): NCBI's XML of each program without the arguments that its reader
//! refuses by name, as the filter (`print`) writes it. The tests against the programs' options,
//! command lines and runs are `dispatch::core_tests::ncbi_xmlhelp`.

use super::*;
use crate::cli::{run_refusal, xml_help_text};

// The programs of the reader and the test of an argument's element, which the tests against the
// programs' readers (`dispatch/core_tests/ncbi_xmlhelp.rs`) use too.
#[path = "../tests/ncbi_xmlhelp_support/mod.rs"]
mod ncbi_xmlhelp_support;
use ncbi_xmlhelp_support::{has_argument, reader_programs};

/// The two names of each dependency of `xml` (`<arg1>`, `<arg2>`).
fn dependencies(xml: &str) -> Vec<(String, String)> {
    let lines: Vec<&str> = xml.split_inclusive('\n').collect();
    lines
        .windows(3)
        .filter(|window| {
            matches!(
                window[0],
                "<first_requires_second>\n" | "<first_excludes_second>\n"
            )
        })
        .map(|window| {
            (
                xml_line_value(window[1]).unwrap().1.to_string(),
                xml_line_value(window[2]).unwrap().1.to_string(),
            )
        })
        .collect()
}

// The run refusals' texts (`run_refusal`), which the checks of the runs write.
#[test]
fn run_refusals_name_the_argument_and_the_program() {
    assert_eq!(
        run_refusal("RPSTBLASTN", "ungapped"),
        "-ungapped (NCBI BLAST+ 2.17.0's rpstblastn crashes after an ungapped search) is not \
         supported by LOSAT's RPSTBLASTN"
    );
}

// The XML is NCBI's lines (in LOSAT's words) in NCBI's order, of which only whole elements of the arguments refused
// and the dependencies that name one are missing.
#[test]
fn the_xml_is_ncbis_without_the_refused_arguments() {
    for program in reader_programs() {
        // NCBI's XML in LOSAT's words (the program's description names LOSAT's version).
        let ncbi = crate::wording::losat_text(ncbi_xml(program).unwrap()).into_owned();
        let xml = xml_help_text(program).unwrap();
        let gone: Vec<&str> = ncbi_argument_names(program)
            .into_iter()
            .map(|(name, _)| name)
            .filter(|name| !has_argument(&xml, name))
            .collect();
        assert_eq!(
            xml,
            print(program, |name| gone.contains(&name)).unwrap(),
            "{program}"
        );
        // NCBI's lines, in order.
        let mut ncbi_lines = ncbi.split_inclusive('\n');
        for line in xml.split_inclusive('\n') {
            assert!(
                ncbi_lines.any(|ncbi_line| ncbi_line == line),
                "{program}: {line:?}"
            );
        }
        // The dependencies kept are NCBI's of two names kept.
        let expected: Vec<(String, String)> = dependencies(&ncbi)
            .into_iter()
            .filter(|(a, b)| !gone.contains(&a.as_str()) && !gone.contains(&b.as_str()))
            .collect();
        assert_eq!(dependencies(&xml), expected, "{program}");
        assert!(
            !xml.contains("<dependencies>\n</dependencies>\n"),
            "{program}"
        );
        assert!(
            xml.ends_with("</arguments>\n</ncbi_application>\n"),
            "{program}"
        );
    }
}

// Without a refusal the XML is NCBI's bytes in LOSAT's words, for every program; with every argument refused, what
// is left is the program's part and an empty argument list (NCBI writes no `<dependencies>`
// without one).
#[test]
fn the_filter_leaves_whole_elements() {
    for program in programs() {
        // NCBI's XML in LOSAT's words (the program's description names LOSAT's version).
        let ncbi = crate::wording::losat_text(ncbi_xml(program).unwrap()).into_owned();
        assert_eq!(print(program, |_| false).unwrap(), ncbi, "{program}");
        let none = print(program, |_| true).unwrap();
        let head = &ncbi[..ncbi.find("<arguments>\n").unwrap()];
        assert_eq!(
            none,
            format!("{head}<arguments>\n</arguments>\n</ncbi_application>\n"),
            "{program}"
        );
    }
}

// One refused name: its element and the dependencies naming it go, the rest stays (NCBI blastn:
// `-remote` has no element of its own besides its flag, and excludes or is required by others).
#[test]
fn a_refused_name_takes_its_dependencies() {
    let ncbi = ncbi_xml("blastn").unwrap();
    let xml = print("blastn", |name| name == "remote").unwrap();
    assert!(!has_argument(&xml, "remote"));
    assert!(!xml.contains("<arg1>remote</arg1>") && !xml.contains("<arg2>remote</arg2>"));
    let named = dependencies(ncbi)
        .iter()
        .filter(|(a, b)| a == "remote" || b == "remote")
        .count();
    assert!(named > 0);
    assert_eq!(dependencies(&xml).len(), dependencies(ncbi).len() - named);
    assert_eq!(
        ncbi_argument_names("blastn").len() - 1,
        xml.split_inclusive('\n').filter_map(argument_start).count()
    );
}
