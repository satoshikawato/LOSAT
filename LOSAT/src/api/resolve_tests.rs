use std::ffi::OsStr;
use std::path::{Path, PathBuf};

use super::{resolve_database, Molecule, ResolvedDatabase};
use crate::api::session::profile_files_tests::profile_database;
use crate::api::{
    read_fasta, run, run_makeblastdb, validate, Error, FastaRecord, Inputs, Program, Role,
};
use crate::lib_child_support::in_child;
use crate::utils::test_dir::{ncbi_dir, TempDir};

/// Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
const PROTEIN: &str = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";

/// Nucleotides that code for `PROTEIN`.
fn coding() -> String {
    let codon = |residue| match residue {
        'A' => "GCT",
        'D' => "GAT",
        'E' => "GAA",
        'F' => "TTT",
        'G' => "GGT",
        'H' => "CAT",
        'I' => "ATT",
        'K' => "AAA",
        'L' => "CTG",
        'M' => "ATG",
        'N' => "AAT",
        'P' => "CCG",
        'Q' => "CAG",
        'R' => "CGT",
        'S' => "AGC",
        'T' => "ACC",
        'V' => "GTG",
        _ => "TAT",
    };
    PROTEIN.chars().map(codon).collect()
}

/// Whether `program` searches protein databases.
fn protein(program: Program) -> bool {
    matches!(
        program,
        Program::Blastp
            | Program::Blastx
            | Program::Psiblast
            | Program::Deltablast
            | Program::Rpsblast
            | Program::Rpstblastn
    )
}

/// The programs that search databases of sequences: all but `PROFILE_PROGRAMS`.
fn sequence_programs() -> impl Iterator<Item = Program> {
    let programs = Program::ALL.iter().copied();
    programs.filter(|program| !PROFILE_PROGRAMS.contains(program))
}

/// The programs that have no option of a list or a mask and whose search needs a database of
/// profiles (`the_resolution_of_a_profile_database_does_not_read_the_profile_files`).
const PROFILE_PROGRAMS: [Program; 2] = [Program::Rpsblast, Program::Rpstblastn];

/// A domain database of deltablast's `-rpsdb`.
const DOMAINS: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/db_search/delta/deltatest"
);

/// One valid query of `program`.
fn query(program: Program) -> Vec<FastaRecord> {
    let letters = match program {
        Program::Blastp
        | Program::Psiblast
        | Program::Deltablast
        | Program::Rpsblast
        | Program::Tblastn => PROTEIN.to_string(),
        _ => coding(),
    };
    read_fasta(program, Role::Query, format!(">q\n{letters}\n").as_bytes()).unwrap()
}

/// The files of the tests in a directory of their own.
struct Files(TempDir);

impl Files {
    /// The databases `one`, `two`, `far` (version 5, with parsed ids and taxid 9606) and `old`
    /// (version 4, with GIs) of each molecule.
    fn new() -> Self {
        let files = Self(TempDir::unique("resolve"));
        for protein in [false, true] {
            let ids = match protein {
                false => ["gi|11|gb|AB000001.1|", "gi|12|gb|AB000002.1|"],
                true => ["gi|21|ref|NP_000001.1|", "gi|22|ref|NP_000002.1|"],
            };
            files.make(protein, "one", &ids[..1], &["-taxid", "9606"]);
            files.make(protein, "two", &ids[1..], &["-taxid", "9606"]);
            files.make(protein, "far", &["lcl|far"], &["-taxid", "9606"]);
            files.make(protein, "old", &ids, &["-blastdb_version", "4"]);
        }
        files
    }

    /// Makes the database `name` of a record of each of `ids`.
    fn make(&self, protein: bool, name: &str, ids: &[&str], options: &[&str]) {
        let letters = match protein {
            false => coding(),
            true => PROTEIN.to_string(),
        };
        let records: Vec<String> = ids
            .iter()
            .map(|id| format!(">{id} a title\n{letters}\n"))
            .collect();
        let input = self.write(&format!("{name}.fasta"), &records.concat());
        let out = self.name(protein, name);
        let kind = if protein { "prot" } else { "nucl" };
        let argv = [
            "-in",
            &input,
            "-dbtype",
            kind,
            "-parse_seqids",
            "-out",
            &out,
        ];
        run_makeblastdb(
            &[&argv, options].concat(),
            &mut std::io::empty(),
            &mut Vec::new(),
            &mut Vec::new(),
        )
        .unwrap();
    }

    /// The path of the database `name` of the molecule.
    fn name(&self, protein: bool, name: &str) -> String {
        let kind = if protein { "p" } else { "n" };
        self.path(&format!("{kind}_{name}"))
    }

    /// The path of `name`, as a resolution gives it: behind no link (macOS' temporary directory is).
    fn path(&self, name: &str) -> String {
        let path = ncbi_dir(&self.0).join(name);
        path.to_str().unwrap().to_string()
    }

    /// Writes `text` to the file `name` and gives its path.
    fn write(&self, name: &str, text: &str) -> String {
        std::fs::write(self.0.join(name), text).unwrap();
        self.path(name)
    }

    /// Writes the alias file of the database `name` with `lines` and gives the database's path.
    fn alias(&self, protein: bool, name: &str, lines: &str) -> String {
        let database = self.name(protein, name);
        let extension = if protein { "pal" } else { "nal" };
        std::fs::write(
            format!("{database}.{extension}"),
            format!("TITLE {name}\n{lines}\n"),
        )
        .unwrap();
        database
    }
}

/// The resolution of `database` for `program` with `options`, and what it wrote.
fn resolved(
    program: Program,
    options: &[&str],
    database: &str,
) -> (Result<ResolvedDatabase, Error>, String) {
    let search = validate(program, options).unwrap();
    let mut diagnostics = Vec::new();
    let result = resolve_database(&search, Inputs::database(&[], database), &mut diagnostics);
    (result, String::from_utf8_lossy(&diagnostics).into_owned())
}

/// The search of one valid query against `database`: its end, and what it wrote.
fn searched(program: Program, options: &[&str], database: &str) -> (Result<(), Error>, String) {
    let mut options = options.to_vec();
    if program == Program::Deltablast {
        // The domain database of its default, `cdd_delta`, is not the tests'.
        options.extend(["-rpsdb", DOMAINS]);
    }
    let search = validate(program, &options).unwrap();
    let records = query(program);
    let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
    let inputs = Inputs::database(&records, database);
    let result = run(&search, inputs, &mut [("6", &mut report)], &mut diagnostics);
    (result, String::from_utf8_lossy(&diagnostics).into_owned())
}

fn names(paths: &[PathBuf]) -> Vec<&str> {
    paths
        .iter()
        .map(|path| path.file_name().unwrap().to_str().unwrap())
        .collect()
}

#[test]
fn each_program_resolves_the_database_that_it_searches() {
    let files = Files::new();
    for &program in Program::ALL {
        let protein = protein(program);
        let kind = if protein { "p" } else { "n" };
        let one = files.name(protein, "one");
        let (result, diagnostics) = resolved(program, &[], &format!(" {one}\t"));
        let database = result.unwrap();
        assert_eq!(diagnostics, "", "{program}");
        assert_eq!(database.name, OsStr::new(&one), "{program}");
        let molecule = match protein {
            true => Molecule::Protein,
            false => Molecule::Nucleotide,
        };
        assert_eq!(database.molecule, molecule, "{program}");
        assert_eq!(database.volumes, [Path::new(&one)], "{program}");
        assert_eq!(database.alias_files, [] as [PathBuf; 0], "{program}");
        let sequences = format!("{kind}_one.{kind}sq");
        assert!(
            database.files.contains(&sequences.clone().into()),
            "{program}"
        );
        // Several names, each volume once and in the order of the paths.
        let two = files.name(protein, "two");
        let both = format!("{two} {one} {two}");
        let database = resolved(program, &[], &both).0.unwrap();
        assert_eq!(database.name, OsStr::new(&both), "{program}");
        assert_eq!(database.volumes, [Path::new(&one), Path::new(&two)]);
        // An alias file that names an alias file.
        files.alias(protein, "inner", &format!("DBLIST {kind}_one {kind}_two"));
        let outer = files.alias(
            protein,
            "outer",
            &format!("DBLIST {kind}_inner {kind}_far\nFIRST_OID 1\nLAST_OID 2"),
        );
        let database = resolved(program, &[], &outer).0.unwrap();
        assert_eq!(
            names(&database.volumes),
            ["far", "one", "two"].map(|name| format!("{kind}_{name}"))
        );
        assert_eq!(
            names(&database.alias_files),
            ["inner", "outer"].map(|name| format!("{kind}_{name}.{kind}al"))
        );
        // A file that a search opens at its first sequence: no error here, and no such file in
        // `files`.
        files.make(protein, "bare", &["lcl|a"], &[]);
        let bare = files.name(protein, "bare");
        std::fs::remove_file(format!("{bare}.{kind}sq")).unwrap();
        std::fs::remove_file(format!("{bare}.{kind}hr")).unwrap();
        let database = resolved(program, &[], &bare).0.unwrap();
        let bare_files = |ending: &str| {
            let name = format!("{kind}_bare.{kind}{ending}");
            database.files.contains(&name.into())
        };
        assert_eq!(["in", "sq", "hr"].map(bare_files), [true, false, false]);
        assert!(searched(program, &[], &bare).0.is_err(), "{program}");
    }
}

/// The errors and the warnings of a resolution are the search's, for each option and each kind of
/// database that the opening reads; where the resolution succeeds, the search writes the same
/// first.
#[test]
fn the_errors_and_warnings_are_the_searchs() {
    let files = Files::new();
    let list = files.write("ids.txt", "AB000001.1\nNP_000001.1\n");
    let gis = files.write("gis.txt", "11\n21\n");
    let empty = files.write("empty.txt", "\n");
    let bad = files.write("bad.txt", "11\nx y\n");
    let absent = files.path("absent.txt");
    let options: &[&[&str]] = &[
        &[],
        // Without NCBI's taxonomy file a taxid list is a warning and no list; with
        // `-no_taxid_expansion` it is a list.
        &["-taxids", "9606"],
        &["-taxids", "9606", "-no_taxid_expansion"],
        &["-taxids", "1", "-no_taxid_expansion"],
        &["-taxids", "x"],
        &["-taxidlist", &absent],
        &["-negative_taxids", "9606", "-no_taxid_expansion"],
        &["-seqidlist", &list],
        &["-seqidlist", &empty],
        &["-seqidlist", &absent],
        &["-negative_seqidlist", &list],
        &["-gilist", &gis],
        &["-gilist", &bad],
        &["-negative_gilist", &gis],
        &["-ipglist", &gis],
        &["-negative_ipglist", &gis],
        &["-db_soft_mask", "30"],
        &["-db_hard_mask", "dust"],
        &["-db_soft_mask", "11"],
    ];
    let (mut errors, mut warned, mut fine) = (Vec::new(), 0, 0);
    let mut failed = Vec::new();
    for program in sequence_programs() {
        let protein = protein(program);
        let kind = if protein { "p" } else { "n" };
        let alias = |name: &str, lines: &str| {
            files.alias(
                protein,
                name,
                &lines.replace("DBLIST ", &format!("DBLIST {kind}_")),
            )
        };
        let one = files.name(protein, "one");
        let masked = format!("{}/tests/blastdbcmd/db/nm5", env!("CARGO_MANIFEST_DIR"));
        let databases = [
            one.clone(),
            files.name(protein, "old"),
            format!("{one} {}", files.name(protein, "two")),
            format!("{one} {}", files.name(protein, "old")),
            alias("range", "DBLIST old\nFIRST_OID 2\nLAST_OID 2"),
            alias("ids", "DBLIST one\nSEQIDLIST ids.txt"),
            alias("gis", "DBLIST old\nGILIST gis.txt"),
            alias("counted", "DBLIST old\nGILIST gis.txt\nNSEQ 1\nLENGTH 60"),
            alias("no_list", "DBLIST old\nGILIST absent.txt"),
            alias("no_volume", "DBLIST absent"),
            alias("bad_count", "DBLIST one\nNSEQ x"),
            alias("masked", "DBLIST one\nMASKLIST 7"),
            files.path("absent"),
            files.name(!protein, "one"),
            masked,
            String::new(),
        ];
        for database in &databases {
            for options in options {
                let has = |text: &str| options.iter().any(|word| word.contains(text));
                // The options that the program does not have.
                let delta = program == Program::Deltablast;
                let rounds = delta || program == Program::Psiblast;
                if rounds && has("mask") || (delta || !protein) && has("ipglist") {
                    continue;
                }
                let resolution = resolved(program, options, database);
                let search = searched(program, options, database);
                let same = match &resolution.0 {
                    Err(error) => {
                        errors.push(error.to_string());
                        search == (Err(error.clone()), resolution.1.clone())
                    }
                    Ok(_) => {
                        warned += usize::from(!resolution.1.is_empty());
                        fine += 1;
                        search.0.is_ok() && search.1.starts_with(&resolution.1)
                    }
                };
                if !same {
                    failed.push(format!(
                        "{program} {options:?} {database}\n  {resolution:?}\n  {search:?}"
                    ));
                }
            }
        }
    }
    assert!(
        failed.is_empty(),
        "{} differ:\n{}",
        failed.len(),
        failed.join("\n")
    );
    assert!(warned > 0 && fine > 100, "{warned} {fine}");
    for text in [
        "No alias or index file found",
        "Masking algorithm ID 30 is not supported in",
        "Taxonomy ID(s) not found in the",
    ] {
        assert!(
            errors.iter().any(|error| error.contains(text)),
            "{text} in {errors:#?}"
        );
    }
}

/// A database of profiles resolves without its profile files, which its search needs; the errors
/// of the database itself are the search's, but for the text of an rpsblast search that looks for
/// the `.freq` files first (`rps_hooks::check_freq_ratio_file`, with composition-based statistics).
#[test]
fn the_resolution_of_a_profile_database_does_not_read_the_profile_files() {
    for program in PROFILE_PROGRAMS {
        check_profile_database(program);
    }
}

/// The test above of `program`.
fn check_profile_database(program: Program) {
    let dir = profile_database("rps_mini3v");
    let path = dir.join("rps_mini3v");
    let name = path.to_str().unwrap();
    let (result, diagnostics) = resolved(program, &[], name);
    let database = result.unwrap();
    assert_eq!(diagnostics, "");
    assert_eq!(database.molecule, Molecule::Protein);
    let volumes = ["rps_mini3v.00", "rps_mini3v.01", "rps_mini3v.02"];
    assert_eq!(names(&database.volumes), volumes);
    assert_eq!(names(&database.alias_files), ["rps_mini3v.pal"]);
    assert_eq!(searched(program, &[], name), (Ok(()), String::new()));

    std::fs::remove_file(dir.join("rps_mini3v.01.aux")).unwrap();
    assert_eq!(resolved(program, &[], name), (Ok(database), String::new()));
    assert!(searched(program, &[], name).0.is_err());

    std::fs::remove_file(dir.join("rps_mini3v.02.pin")).unwrap();
    for name in [name, "absent"] {
        let (result, diagnostics) = resolved(program, &[], name);
        let error = result.unwrap_err();
        let no_composition = ["-comp_based_stats", "0"];
        let expected = (Err(error), diagnostics);
        assert_eq!(searched(program, &no_composition, name), expected);
        let found = searched(program, &[], name);
        if program == Program::Rpsblast {
            let text = found.0.unwrap_err().to_string();
            assert!(
                text.contains("Cannot retrieve path to RPS database"),
                "{text}"
            );
        } else {
            assert_eq!(found, expected);
        }
    }
}

/// A first header that ends before NCBI's read enters its elements ends the search with exit
/// status 0 and no message, where a report reads it; no step of a resolution meets it.
#[test]
fn a_header_that_ends_a_search_without_a_message_is_no_error() {
    let files = Files::new();
    for program in sequence_programs() {
        let protein = protein(program);
        let kind = if protein { "p" } else { "n" };
        files.make(protein, "cut", &["lcl|cut"], &["-blastdb_version", "4"]);
        let database = files.name(protein, "cut");
        let index = format!("{database}.{kind}in");
        let mut bytes = std::fs::read(&index).unwrap();
        let length = std::fs::metadata(format!("{database}.{kind}hr"))
            .unwrap()
            .len() as u32;
        let offsets = [[0; 4], length.to_be_bytes()].concat();
        let at = bytes.windows(8).position(|bytes| bytes == offsets).unwrap();
        bytes[at + 4..at + 8].copy_from_slice(&1u32.to_be_bytes());
        std::fs::write(&index, bytes).unwrap();
        let (result, diagnostics) = resolved(program, &[], &database);
        assert_eq!(
            names(&result.unwrap().volumes),
            [format!("{kind}_cut")],
            "{program}"
        );
        assert_eq!(diagnostics, "");
        assert_eq!(
            searched(program, &[], &database),
            (Ok(()), String::new()),
            "{program}"
        );
    }
}

#[test]
fn subject_records_have_no_database() {
    let search = validate(Program::Blastp, &[]).unwrap();
    let records = query(Program::Blastp);
    let error = resolve_database(&search, Inputs::new(&records, &records), &mut Vec::new());
    assert!(
        matches!(&error, Err(Error::Argv(text)) if text.starts_with(b"the inputs have subject")),
        "{error:?}"
    );
    // The argv's options are those of a search of a database.
    let search = validate(Program::Blastp, &["-subject_loc", "1-10"]).unwrap();
    let inputs = Inputs::database(&[], "absent");
    let error = resolve_database(&search, inputs, &mut Vec::new());
    assert!(matches!(&error, Err(Error::Argv(_))), "{error:?}");
}

#[test]
fn a_name_alone_resolves_for_the_options_of_an_alignment_query() {
    let files = Files::new();
    let one = files.name(true, "one");
    let plain = resolved(Program::Psiblast, &[], &one);
    assert!(plain.0.is_ok());
    for options in [&["-msa_master_idx", "2"][..], &["-ignore_msa_master"]] {
        assert_eq!(resolved(Program::Psiblast, options, &one), plain);
        // With query records the options are the search's error.
        let search = validate(Program::Psiblast, options).unwrap();
        let records = query(Program::Psiblast);
        let inputs = Inputs::database(&records, &one);
        let error = resolve_database(&search, inputs, &mut Vec::new());
        assert!(matches!(&error, Err(Error::Argv(_))), "{error:?}");
        assert_eq!(
            error.err(),
            searched(Program::Psiblast, options, &one).0.err()
        );
    }
}

#[test]
fn a_file_with_the_name_of_an_alignment_option_is_a_file() {
    let files = Files::new();
    let one = files.name(true, "one");
    for name in ["-ignore_msa_master", "-msa_master_idx"] {
        let options = ["-seqidlist", name];
        let (result, diagnostics) = resolved(Program::Blastp, &options, &one);
        let error = result.expect_err("no such file");
        assert!(!matches!(error, Error::Argv(_)), "{error:?}");
        let search = searched(Program::Blastp, &options, &one);
        assert_eq!((Err(error), diagnostics), search);
    }
}

#[test]
fn a_dry_run_resolves_and_a_logfile_gets_the_searchs_lines() {
    let files = Files::new();
    let one = files.name(false, "one");
    let plain = resolved(Program::Blastn, &[], &one);
    assert_eq!(resolved(Program::Blastn, &["-dryrun"], &one), plain);
    // tblastx writes its errors to the file of `-logfile`, and the error comes back too.
    let mut logs = Vec::new();
    for call in [
        &(|options: &[&str]| resolved(Program::Tblastx, options, "absent").0.err())
            as &dyn Fn(&[&str]) -> Option<Error>,
        &|options| searched(Program::Tblastx, options, "absent").0.err(),
    ] {
        let log = files.path("log.txt");
        let error = call(&["-logfile", &log]).unwrap();
        logs.push((error, std::fs::read(&log).unwrap()));
        std::fs::remove_file(&log).unwrap();
    }
    assert_eq!(logs[0], logs[1]);
    assert!(!logs[0].1.is_empty());
}

#[test]
fn a_resolution_opens_its_database_once_on_the_search_path() {
    let test = "a_resolution_opens_its_database_once_on_the_search_path";
    let directory = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/blastdbcmd/j/lst");
    if !in_child(module_path!(), test, &[("BLASTDB", directory)]) {
        return;
    }
    use std::sync::atomic::Ordering::Relaxed;
    let openings = &crate::algorithm::common::database::SEARCH_OPENINGS;
    let directory = Path::new(directory).canonicalize().unwrap();
    for &program in Program::ALL {
        let volumes = match protein(program) {
            true => ["p5", "p5n"],
            false => ["n5", "n5"],
        };
        let before = openings.load(Relaxed);
        let name = volumes.join(" ");
        let options: &[&str] = match program {
            Program::Rpsblast | Program::Rpstblastn => &[],
            _ => &["-taxids", "9606"],
        };
        let database = resolved(program, options, &name).0.unwrap();
        assert_eq!(openings.load(Relaxed) - before, 1, "{program}");
        assert_eq!(database.name, OsStr::new(&name));
        assert_eq!(names(&database.volumes)[0], volumes[0]);
        for volume in &database.volumes {
            let parent = volume.parent().unwrap().canonicalize().unwrap();
            assert_eq!(parent, directory, "{program}");
        }
        let search_path = database.search_path.to_str().unwrap();
        let separator = if cfg!(windows) { ';' } else { ':' };
        assert!(
            search_path
                .split(separator)
                .any(|part| Path::new(part).canonicalize().ok().as_ref() == Some(&directory)),
            "{search_path}"
        );
    }
}
