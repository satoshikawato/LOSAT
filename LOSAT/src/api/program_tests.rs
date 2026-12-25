use super::*;

#[test]
fn names_round_trip_and_the_tools_are_named() {
    for program in Program::ALL {
        assert_eq!(Program::parse(program.name()), Ok(program));
        assert_eq!(program.to_string(), program.name());
        assert_eq!(program.name().parse::<Program>(), Ok(program));
    }
    for tool in ["makeblastdb", "makedb", "blastdbcmd"] {
        let error = Program::parse(tool).unwrap_err();
        assert!(
            error.to_string().contains("not a search program"),
            "{error}"
        );
    }
    // rpsblast and rpstblastn run on the command line only (line PS, PS11a, PS12a).
    for program in ["rpsblast", "rpstblastn"] {
        let error = Program::parse(program).unwrap_err();
        assert!(
            error.to_string().contains(&format!(
                "{program} is not available through the library API"
            )),
            "{error}"
        );
    }
    assert_eq!(
        Program::parse("nosuch"),
        Err(Error::Argv("unknown program 'nosuch'".into()))
    );
}

// The command line's list of the library's search programs (`cli::LIBRARY_SEARCH_PROGRAMS`, which
// its refusals and `Program::name` read) is `Program::ALL`'s names, in its order: a program name
// that the command line runs is on it exactly where `Program::parse` takes the name.
#[test]
fn the_command_lines_search_programs_are_program_all() {
    // `Program::name` reads the list by the program's place in `ALL` (both are six long by their
    // types), so a reorder of either would rename the programs: each name is pinned to its
    // variant's own spelling.
    for program in Program::ALL {
        assert_eq!(program.name(), format!("{program:?}").to_ascii_lowercase());
    }
    for name in crate::cli::ENTRY_NAMES {
        assert_eq!(
            crate::cli::LIBRARY_SEARCH_PROGRAMS.contains(&name),
            Program::parse(name).is_ok(),
            "{name}"
        );
    }
}
