//! `-taxids` with a `taxonomy4blast.sqlite3` that is damaged or not in the form in which NCBI
//! distributes it: `blastdbcmd` and a search end in one error that names the file, exit status 1 and
//! no output (`PD-LOSAT-NCBI-DEFECTS #@PR@`, Owner 2026-12-31). A missing file keeps NCBI's warning,
//! and `-no_taxid_expansion` does not read the file. The forms and the damage one by one are unit
//! tests of `seqdb::tax_sqlite`.

use std::fs;
use std::path::Path;
use std::process::{Command, Output};

mod temp_support;
use temp_support::{empty_home, unique_dir};

const WARNING: &str = "The -taxids command line option requires additional data files. Please see \
     the section 'Taxonomic filtering for BLAST databases' in \
     https://www.ncbi.nlm.nih.gov/books/NBK569839/ for details.\n";

/// The taxonomy file of `tests/db_search/taxfilter`, which has NCBI's form.
fn taxfilter() -> Vec<u8> {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    fs::read(tests.join("db_search/taxfilter/taxonomy4blast.sqlite3")).unwrap()
}

/// `losat` with `words` in a directory that holds the database `tfe_n` and `taxonomy` as its
/// `taxonomy4blast.sqlite3`, and the path of that file.
fn losat_with(taxonomy: Option<&[u8]>, words: &[&str]) -> (Output, String) {
    let dir = unique_dir("losat-dbcmd-taxdamaged");
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/taxfilter");
    for ext in "ndb nhr nin nog nos not nsq ntf nto".split(' ') {
        let name = format!("tfe_n.{ext}");
        fs::copy(source.join(&name), dir.join(&name)).unwrap();
    }
    fs::copy(source.join("q.fna"), dir.join("q.fna")).unwrap();
    let file = dir.join("taxonomy4blast.sqlite3");
    if let Some(taxonomy) = taxonomy {
        fs::write(&file, taxonomy).unwrap();
    }
    let home = dir.join("home");
    fs::create_dir(&home).unwrap();
    // No NCBI, BLAST or LOSAT variable but `BLASTDB`, which names the run's directory as it did
    // for NCBI, and a home without files.
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") || text.starts_with("NCBI") || text.starts_with("BLAST") {
            command.env_remove(&name);
        }
    }
    empty_home(&mut command, &home);
    let output = command
        .current_dir(&dir)
        .env("BLASTDB", &*dir)
        .args(words)
        .output()
        .unwrap();
    (output, file.to_str().unwrap().to_string())
}

const DBCMD: &[&str] = &["blastdbcmd", "-db", "tfe_n", "-outfmt", "%a %T"];
const SEARCH: &[&str] = &[
    "blastn",
    "-db",
    "tfe_n",
    "-query",
    "q.fna",
    "-outfmt",
    "6 qseqid sseqid staxid",
];

#[test]
fn a_taxonomy_file_not_of_ncbis_form_ends_the_run() {
    let intact = taxfilter();
    let mut other_schema = intact.clone();
    let text = b"(parent,taxid)";
    let at = intact.windows(text.len()).position(|w| w == text).unwrap();
    other_schema[at..at + text.len()].copy_from_slice(b"(taxid,parent)");
    // Damage that only the query reaches: the last page, a leaf of the index, holds zeros.
    let mut damaged_index = intact.clone();
    let last = intact.len() - 4096;
    assert_eq!(intact[last], 10);
    damaged_index[last..].fill(0);
    for (name, file) in [
        ("empty", &b""[..]),
        ("no database", b"taxid\tparent\n"),
        ("cut short", &intact[..last]),
        ("another schema", &other_schema),
        ("a damaged index", &damaged_index),
    ] {
        for (command, option) in [
            (DBCMD, "-taxids"),
            (SEARCH, "-taxids"),
            (SEARCH, "-negative_taxids"),
        ] {
            let (output, path) = losat_with(Some(file), &[command, &[option, "7742"]].concat());
            let name = format!("{name}: {} {option}", command[0]);
            assert_eq!(String::from_utf8_lossy(&output.stdout), "", "{name}");
            assert_eq!(
                String::from_utf8_lossy(&output.stderr),
                format!(
                    "Error: {path}: this file is damaged, or it is not taxonomy4blast.sqlite3 as \
                     NCBI distributes it; replace it with the one in \
                     https://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz\n"
                ),
                "{name}"
            );
            assert_eq!(output.status.code(), Some(1), "{name}");
        }
    }
}

#[test]
fn a_run_that_reads_no_taxonomy_file_is_as_before() {
    let hits = |output: Output, stderr: &str| {
        assert_eq!(String::from_utf8_lossy(&output.stderr), stderr);
        assert_eq!(output.status.code(), Some(0));
        assert!(!output.stdout.is_empty());
        output.stdout
    };
    let search = |taxonomy, more: &[&str]| losat_with(taxonomy, &[SEARCH, more].concat()).0;
    // Without the file NCBI warns and filters nothing.
    let whole = hits(search(None, &[]), "");
    assert_eq!(hits(search(None, &["-taxids", "7742"]), WARNING), whole);
    let alone = ["-taxids", "9606", "-no_taxid_expansion"];
    let without = hits(search(None, &alone), "");
    assert_eq!(hits(search(Some(b"no database"), &alone), ""), without);
}
