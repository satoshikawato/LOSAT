//! The database that a search will use (`losat::api::resolve_database`, line LIB-CALLS item
//! db-resolve, docs/losat_library_surface_plan.md §18.2 row 5): its values are those of `losat
//! blastdbcmd` of the same commit and NCBI BLAST+ 2.17.0's frozen bytes, its errors and warnings
//! those of the search, in the library and on the command line.

use std::ffi::OsString;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

use losat::api::{
    read_input_records, resolve_database, run, validate, Error, Inputs, Molecule, Program,
    ResolvedDatabase,
};

/// Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
const PROTEIN: &str = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";

/// Nucleotides that code for `PROTEIN`.
const CODING: &str = "ATGAAAACCGCTTATATTGCTAAACAGCGTCAGATTAGCTTTGTGAAAAGCCATTTTAGCCGTCAGCTGGAAGAACGTCTGGGTCTGATTGAAGTGCAGGCTCCGATTCTGAGCCGTGTGGGTGATGGTACCCAGGATAATCTGAGCGGTGCTGAAAAAGCTGTGCAGGTGAAAGTGAAAGCTCTGCCGGATGCTCAG";

/// The variable of a test's child process (`in_child`).
const CHILD: &str = "LOSAT_LIBRARY_RESOLVE_CHILD";

fn tests_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests")
}

/// A command without LOSAT's own variables and the settings of NCBI's that change a search or its
/// database (`BLASTDB`, the registry's).
fn command(program: &Path) -> Command {
    let mut command = Command::new(program);
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && text != "LOSAT_BLASTX_WORKER_LOG")
            || text.starts_with("NCBI")
            || matches!(&*text, "BATCH_SIZE" | "BLASTDB")
        {
            command.env_remove(&name);
        }
    }
    // No `.ncbirc` of the user's.
    command.env("NCBI_CONFIG_PATH", tests_dir().join("blastdbcmd/in"));
    command
}

/// Whether this process is the child of the test `test`, which runs its body; else runs the test
/// in a child process with the variables of `command` and `BLASTDB` where `blastdb` has a value.
fn in_child(test: &str, blastdb: Option<&str>) -> bool {
    if std::env::var_os(CHILD).is_some() {
        return true;
    }
    let mut child = command(&std::env::current_exe().unwrap());
    if let Some(blastdb) = blastdb {
        child.env("BLASTDB", blastdb);
    }
    let test = format!("library_resolve::{test}");
    let output = child
        .env(CHILD, "1")
        .args([&*test, "--exact", "--nocapture", "--test-threads", "1"])
        .output()
        .unwrap();
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(
        output.status.success() && stdout.contains("1 passed"),
        "{stdout}\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    false
}

/// The command line in the environment of this process, a child of `in_child`.
fn losat(words: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_losat"))
        .args(words)
        .env_remove(CHILD)
        .output()
        .unwrap()
}

/// A directory of its own for one test, removed when dropped.
struct Directory(PathBuf);

impl Directory {
    fn new(name: &str) -> Self {
        static CALLS: AtomicUsize = AtomicUsize::new(0);
        let path = std::env::temp_dir().join(format!(
            "losat_library_resolve_{}_{}_{name}",
            std::process::id(),
            CALLS.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&path).unwrap();
        Directory(path)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).to_str().unwrap().to_string()
    }

    fn write(&self, name: &str, text: &str) -> String {
        std::fs::write(self.0.join(name), text).unwrap();
        self.path(name)
    }
}

impl Drop for Directory {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// The text of the member `name` of a `-metadata` document, a string or a number.
fn member(document: &str, name: &str) -> String {
    let start = format!("  \"{name}\": ");
    let value = document
        .lines()
        .find_map(|line| line.strip_prefix(&*start))
        .unwrap_or_else(|| panic!("{name} in {document}"))
        .trim_end_matches(',');
    match value.strip_prefix('"') {
        Some(text) => unquoted(text.strip_suffix('"').unwrap()),
        None => value.to_string(),
    }
}

fn unquoted(text: &str) -> String {
    text.replace("\\\"", "\"").replace("\\\\", "\\")
}

/// The values of `database` as `-metadata` prints them: `dbname` (each piece of the name without
/// its directory, as `GetDBMetaData` cuts it), `dbtype`, `number-of-volumes` and `files`.
fn printed(database: &ResolvedDatabase) -> (String, String, String, Vec<String>) {
    let separator = if cfg!(windows) { '\\' } else { '/' };
    let name = database.name.to_str().unwrap();
    let pieces: Vec<&str> = name
        .split(' ')
        .filter(|piece| !piece.is_empty())
        .map(|piece| piece.rsplit(separator).next().unwrap())
        .collect();
    let molecule = match database.molecule {
        Molecule::Nucleotide => "Nucleotide",
        Molecule::Protein => "Protein",
        other => panic!("{other:?}"),
    };
    (
        pieces.join(" "),
        molecule.to_string(),
        database.volumes.len().to_string(),
        database
            .files
            .iter()
            .map(|file| file.to_str().unwrap().to_string())
            .collect(),
    )
}

/// The same values of a `-metadata` document.
fn of_document(document: &str) -> (String, String, String, Vec<String>) {
    let files = document
        .lines()
        .skip_while(|line| *line != "  \"files\": [")
        .skip(1)
        .take_while(|line| *line != "  ]")
        .map(|line| {
            let line = line.trim_start().trim_end_matches(',');
            unquoted(line.strip_prefix('"').unwrap().strip_suffix('"').unwrap())
        })
        .collect();
    (
        member(document, "dbname"),
        member(document, "dbtype"),
        member(document, "number-of-volumes"),
        files,
    )
}

fn resolved(program: Program, database: &str) -> Result<ResolvedDatabase, Error> {
    let search = validate(program, &[]).unwrap();
    resolve_database(&search, Inputs::database(&[], database), &mut Vec::new())
}

fn metadata(name: &str, protein: bool) -> std::process::Output {
    let kind = if protein { "prot" } else { "nucl" };
    losat(&["blastdbcmd", "-db", name, "-dbtype", kind, "-metadata"])
}

/// Checks the values of `database` against `losat blastdbcmd`'s, and that its volumes and alias
/// files are there and are those of `files`.
fn check_values(database: &ResolvedDatabase, name: &str, protein: bool) {
    let output = metadata(name, protein);
    assert!(output.status.success(), "{name}: {output:?}");
    let document = String::from_utf8(output.stdout).unwrap();
    assert_eq!(printed(database), of_document(&document), "{name}");
    let output = losat(&["blastdbcmd", "-show_blastdb_search_path"]);
    let search_path = String::from_utf8(output.stdout).unwrap();
    assert_eq!(
        database.search_path.to_str(),
        search_path.lines().next(),
        "{name}"
    );
    let index = if protein { "pin" } else { "nin" };
    let volumes = database.volumes.iter().map(|volume| {
        let mut path = volume.clone().into_os_string();
        path.push(".");
        path.push(index);
        PathBuf::from(path)
    });
    for path in volumes.chain(database.alias_files.iter().cloned()) {
        assert!(path.is_file(), "{name}: {path:?}");
        let file = OsString::from(path.file_name().unwrap());
        assert!(database.files.contains(&file), "{name}: {file:?}");
    }
}

/// The databases of `tests/blastdbcmd` whose `-metadata` NCBI's blastdbcmd 2.17.0 wrote
/// (`expected/<case>.stdout`, `tests/blastdbcmd/README.md`): several names, quoted names, several
/// volumes, alias files that name alias files and volumes in other directories, ranges and id
/// lists of alias files, version 4 and 5.
const FROZEN: &[(&str, &str)] = &[
    ("J180", "j/lst/p4"),
    ("J184", "j/lst/p5n"),
    ("J185", "j/jd/am12"),
    ("J192", "j/lst/dv4"),
    ("J197", "j/lst/p5"),
    ("J198", "j/lst/pal"),
    ("A03", "db/ak/j_nseq"),
    ("A29", "db/ak/j_range"),
    ("A73", "db/ak/or/A_lo3g_a"),
    ("A161", "db/ak/or/B_ao_re_a db/ak/or/o"),
    ("A176", "db/ak/or/r2_re_a db/ak/or/tfp"),
    ("A201", "db/ak/ol/p_k"),
    ("A452", "../db_search/idlist/g_sq"),
    ("A476", "../db_search/idlist/g_tx"),
    ("N2001", "j/lst/p5 j/lst/p5n"),
    ("N2013", "\"j/lst/p5\" \"j/lst/p5n\""),
];

#[test]
fn the_values_are_ncbis_frozen_bytes() {
    if !in_child("the_values_are_ncbis_frozen_bytes", None) {
        return;
    }
    let directory = tests_dir().join("blastdbcmd");
    let frozen = |case: &str| {
        std::fs::read_to_string(directory.join("expected").join(format!("{case}.stdout"))).unwrap()
    };
    // Each name of the probe's runs (in `tests/blastdbcmd`) with its directory.
    let placed = |names: &str| {
        // Of its parts: `-metadata` cuts a name at the system's own separator.
        let path = |name: &str| {
            let parts = name.split('/');
            let path = parts.fold(directory.clone(), |path, part| path.join(part));
            path.display().to_string()
        };
        let place = |name: &str| match name.strip_prefix('"') {
            Some(name) => format!("\"{}", path(name)),
            None => path(name),
        };
        let names: Vec<String> = names.split(' ').map(place).collect();
        names.join(" ")
    };
    for &(case, names) in FROZEN {
        let name = placed(names);
        let database = resolved(Program::Blastp, &name)
            .unwrap_or_else(|error| panic!("{case} {name}: {error}"));
        assert_eq!(printed(&database), of_document(&frozen(case)), "{case}");
        check_values(&database, &name, true);
    }
    // `-show_blastdb_search_path` without `BLASTDB`, in the directory `{R}` (`;` on Windows).
    if cfg!(unix) {
        let database = resolved(Program::Blastp, &placed("j/lst/p5")).unwrap();
        let here = std::env::current_dir().unwrap().canonicalize().unwrap();
        assert_eq!(
            database.search_path.to_str().unwrap(),
            frozen("L07")
                .trim_end()
                .replace("{R}", here.to_str().unwrap())
        );
    }
}

#[test]
fn the_values_of_names_on_the_search_path_are_blastdbcmds() {
    let lists = ["blastdbcmd/j/lst", "blastdbcmd/j/jd", "db_search/idlist"]
        .map(|name| tests_dir().join(name).display().to_string());
    let separator = if cfg!(windows) { ";" } else { ":" };
    let test = "the_values_of_names_on_the_search_path_are_blastdbcmds";
    if !in_child(test, Some(&lists.join(separator))) {
        return;
    }
    let mut checked = 0;
    for (names, protein) in [
        ("n4", false),
        ("n5", false),
        // Two directories of the search path.
        ("n5 n n5", false),
        ("p5", true),
        ("pal", true),
        ("pal p5", true),
        ("am12 p4", true),
        ("dv4 am12", true),
    ] {
        let programs = match protein {
            false => [Program::Blastn, Program::Tblastn, Program::Tblastx],
            true => [Program::Blastp, Program::Blastx, Program::Psiblast],
        };
        for program in programs {
            let database = resolved(program, names).unwrap();
            assert_eq!(database.name, OsString::from(names));
            check_values(&database, names, protein);
            checked += 1;
        }
    }
    assert_eq!(checked, 24);
    // Every alias file of the id lists. Where the alias file gives its counts (`late`), a list
    // that is missing or damaged is an error of a search at its first request of sequences, after
    // its opening, and of `-metadata`, and none of the resolution.
    let mut resolutions = [0, 0];
    let mut late = Vec::new();
    let mut names: Vec<String> = std::fs::read_dir(tests_dir().join("db_search/idlist"))
        .unwrap()
        .filter_map(|file| {
            let name = file.unwrap().file_name().into_string().unwrap();
            name.strip_suffix(".pal").map(str::to_string)
        })
        .collect();
    names.sort();
    for name in &names {
        let search = validate(Program::Blastp, &[]).unwrap();
        let mut lines = Vec::new();
        let result = resolve_database(&search, Inputs::database(&[], name), &mut lines);
        let (searched, written) = searched(Program::Blastp, &[], name);
        match result {
            Ok(database) => {
                assert!(written.starts_with(&lines), "{name}");
                if metadata(name, true).status.success() {
                    check_values(&database, name, true);
                    resolutions[0] += 1;
                } else {
                    assert!(searched.is_err(), "{name}");
                    late.push(&**name);
                }
            }
            Err(error) => {
                assert_eq!((Err(error), lines), (searched, written), "{name}");
                resolutions[1] += 1;
            }
        }
    }
    assert!(
        resolutions[0] > 20 && resolutions[1] > 5,
        "{resolutions:?} of {}",
        names.len()
    );
    assert_eq!(
        late,
        ["g_hashl", "g_missl", "g_sqml", "g_til", "g_txel", "g_txml", "gu_gil"]
    );
    // The same of an OID list file (`OIDLIST`).
    for (program, name) in [(Program::Blastp, "p_missl"), (Program::Blastn, "n_missl")] {
        let name = tests_dir().join("db_search/oidlist").join(name);
        let name = name.to_str().unwrap();
        assert!(resolved(program, name).is_ok(), "{name}");
        assert!(searched(program, &[], name).0.is_err(), "{name}");
    }
    // With a list of the search's own the error is the opening's.
    let list = tests_dir().join("db_search/idlist/gi_101.txt");
    let options = ["-gilist", list.to_str().unwrap()];
    let search = validate(Program::Blastp, &options).unwrap();
    for name in ["g_missl", "g_hashl"] {
        let mut lines = Vec::new();
        let result = resolve_database(&search, Inputs::database(&[], name), &mut lines);
        assert!(result.is_err(), "{name}");
        let result = result.map(|_| ());
        assert_eq!((result, lines), searched(Program::Blastp, &options, name));
    }
}

/// The FASTA text of one valid query of `program`.
fn query(program: Program) -> String {
    let letters = match program {
        Program::Blastp | Program::Psiblast | Program::Tblastn => PROTEIN,
        _ => CODING,
    };
    format!(">q\n{letters}\n")
}

/// The search of `query` against `database` in the library: its end and its diagnostics.
fn searched(program: Program, options: &[&str], database: &str) -> (Result<(), Error>, Vec<u8>) {
    let search = validate(program, options).unwrap();
    let records = read_input_records(&search, query(program).as_bytes(), b"").unwrap();
    let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
    let result = run(
        &search,
        records.database(database),
        &mut [("6", &mut report)],
        &mut diagnostics,
    );
    (result, diagnostics)
}

/// The standard error of a command line that ends with `error` after `diagnostics` (the rules of
/// `Error`: NCBI's message as its bytes, LOSAT's own refusal after `Error: `).
fn standard_error(diagnostics: &[u8], error: &Error) -> [Vec<u8>; 2] {
    [
        [diagnostics, error.message()].concat(),
        [diagnostics, b"Error: ", error.message(), b"\n"].concat(),
    ]
}

/// What becomes of the database of a case (`CASES`) before it is resolved.
enum Change {
    None,
    /// The file with this ending after `n` or `p` is deleted.
    Without(&'static str),
    /// The database is one without parsed ids.
    Plain,
    /// The database is an alias file that names no database.
    Alias,
    /// There is none of the name.
    Absent,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2403-2459
/// The cases: the change, the options, and a text of the error, or nothing where the database
/// resolves. `{L}` stands for a list with the database's first id, `{F}` for the name of the
/// deleted file.
///
/// Without NCBI's taxonomy file, which these databases do not have, a taxid list is a warning
/// and no list, so nothing reads the database's taxid files; with
/// `-no_taxid_expansion` it is a list.
const CASES: &[(Change, &[&str], Option<&str>)] = &[
    (Change::Absent, &[], Some("No alias or index file found")),
    (Change::Alias, &[], Some("Could not find volume or alias")),
    (Change::Without("db"), &[], Some("")),
    (
        Change::Without("tf"),
        &["-taxids", "9606", "-no_taxid_expansion"],
        Some("{F}"),
    ),
    (
        Change::Without("to"),
        &["-taxids", "9606", "-no_taxid_expansion"],
        Some("{F}"),
    ),
    (
        Change::Without("ot"),
        &["-negative_taxids", "9606", "-no_taxid_expansion"],
        Some("{F}"),
    ),
    (Change::Without("tf"), &["-taxids", "9606"], None),
    (
        Change::Without("os"),
        &["-negative_seqidlist", "{L}"],
        Some("{F}"),
    ),
    (Change::Plain, &["-seqidlist", "{L}"], Some("")),
    (
        Change::None,
        &["-taxids", "1", "-no_taxid_expansion"],
        Some("Taxonomy ID(s) not found in the"),
    ),
    (
        Change::None,
        &["-db_soft_mask", "30"],
        Some("Masking algorithm ID 30 is not supported in"),
    ),
    (Change::None, &["-taxids", "9606"], None),
    (
        Change::None,
        &["-taxids", "9606", "-no_taxid_expansion"],
        None,
    ),
    (Change::None, &["-seqidlist", "{L}"], None),
];

#[test]
fn a_failure_is_the_searchs_and_the_command_lines() {
    if !in_child("a_failure_is_the_searchs_and_the_command_lines", None) {
        return;
    }
    let directory = Directory::new("failures");
    let list = directory.write("list.txt", "AB000001.1\nNP_000001.1\n");
    let mut failed = Vec::new();
    let mut warned = 0;
    // (rpsblast and rpstblastn have no option of a list or a mask, and their searches need a
    // database of profiles: their resolution is a test of `src/api/resolve_tests.rs`.)
    let programs = Program::ALL.iter().copied();
    let programs: Vec<Program> = programs
        .filter(|program| ![Program::Rpsblast, Program::Rpstblastn].contains(program))
        .collect();
    for &program in &programs {
        let protein = matches!(
            program,
            Program::Blastp | Program::Blastx | Program::Psiblast
        );
        let (letter, kind, id, letters) = match protein {
            true => ("p", "prot", "ref|NP_000001.1|", PROTEIN),
            false => ("n", "nucl", "gb|AB000001.1|", CODING),
        };
        let fasta = directory.write("in.fasta", &format!(">{id} a title\n{letters}\n"));
        let queries = directory.write("query.fasta", &query(program));
        for (at, (change, options, text)) in CASES.iter().enumerate() {
            if program == Program::Psiblast && options.contains(&"-db_soft_mask") {
                continue;
            }
            let database = directory.path(&format!("{program}{at}"));
            let mut make = vec![
                "makeblastdb",
                "-in",
                &fasta,
                "-dbtype",
                kind,
                "-out",
                &database,
                "-taxid",
                "9606",
            ];
            if !matches!(change, Change::Plain) {
                make.push("-parse_seqids");
            }
            match change {
                Change::Absent => {}
                Change::Alias => {
                    let text = "TITLE an alias\nDBLIST no_such_volume\n";
                    std::fs::write(format!("{database}.{letter}al"), text).unwrap();
                }
                Change::None | Change::Plain | Change::Without(_) => {
                    assert!(losat(&make).status.success());
                }
            }
            let mut deleted = String::new();
            if let Change::Without(ending) = change {
                deleted = format!("{program}{at}.{letter}{ending}");
                std::fs::remove_file(directory.path(&deleted)).unwrap();
            }
            let options: Vec<&str> = options
                .iter()
                .map(|word| if *word == "{L}" { &*list } else { *word })
                .collect();
            let search = validate(program, &options).unwrap();
            let mut diagnostics = Vec::new();
            let inputs = Inputs::database(&[], &database);
            let result = resolve_database(&search, inputs, &mut diagnostics).map(drop);
            let (run_result, run_diagnostics) = searched(program, &options, &database);
            let mut words = vec![program.name(), "-query", &queries, "-db", &database];
            words.extend(["-outfmt", "6"]);
            words.extend(&options);
            let output = losat(&words);
            let expected = match (&result, text) {
                (Err(error), Some(text)) => {
                    error.to_string().contains(&text.replace("{F}", &deleted))
                        && standard_error(&diagnostics, error).contains(&output.stderr)
                }
                (Ok(()), None) => {
                    warned += usize::from(!diagnostics.is_empty());
                    output.stderr == diagnostics && output.status.success()
                }
                _ => false,
            };
            if !expected || (&result, &diagnostics) != (&run_result, &run_diagnostics) {
                failed.push(format!(
                    "{program} {options:?} case {at}:\n  {result:?} {:?}\n  {run_result:?} {:?}\n  {:?}",
                    String::from_utf8_lossy(&diagnostics),
                    String::from_utf8_lossy(&run_diagnostics),
                    String::from_utf8_lossy(&output.stderr)
                ));
            }
        }
    }
    assert!(
        failed.is_empty(),
        "{} differ:\n{}",
        failed.len(),
        failed.join("\n")
    );
    // The two cases of a taxid list without the taxonomy file, and the text list of Seq-ids: a
    // warning, and the database resolves.
    assert_eq!(warned, 3 * programs.len());
}

/// A search strategy's database resolves as the one of its name, with the running program's names
/// in its messages, also where the strategy is another program's.
#[test]
fn a_strategys_database_resolves() {
    if !in_child("a_strategys_database_resolves", None) {
        return;
    }
    let directory = Directory::new("strategy");
    let fasta = directory.write("in.fasta", &format!(">s a title\n{CODING}\n"));
    let database = directory.path("db");
    let made = losat(&[
        "makeblastdb",
        "-in",
        &fasta,
        "-dbtype",
        "nucl",
        "-out",
        &database,
    ]);
    assert!(made.status.success());
    let strategy = directory.path("strategy.asn");
    let queries = directory.write("query.fasta", &query(Program::Blastn));
    let mut words = vec!["blastn", "-task", "blastn", "-query", &queries];
    words.extend(["-db", &database, "-export_search_strategy", &strategy]);
    assert!(losat(&words).status.success());
    let bytes = std::fs::read(&strategy).unwrap();
    for program in [Program::Blastn, Program::Tblastx] {
        let search = validate(program, &[]).unwrap();
        let read = search.read_strategy(&bytes).unwrap();
        let mut diagnostics = Vec::new();
        let result = resolve_database(&search, Inputs::strategy(&read), &mut diagnostics);
        assert_eq!(result, resolved(program, &database), "{program}");
        assert_eq!(diagnostics, b"", "{program}");
    }
    std::fs::remove_file(format!("{database}.nin")).unwrap();
    for program in [Program::Blastn, Program::Tblastx] {
        let search = validate(program, &[]).unwrap();
        let read = search.read_strategy(&bytes).unwrap();
        let error =
            resolve_database(&search, Inputs::strategy(&read), &mut Vec::new()).unwrap_err();
        let output = losat(&[program.name(), "-import_search_strategy", &strategy]);
        assert!(
            output.stderr.ends_with(error.message()),
            "{program}: {error} {}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
}
