//! NCBI BLAST+ 2.17.0's formatter (`CBlastFormat`, made by a search program after `Query is
//! Empty!`, BLASTN's megablast index and deltablast's `-show_domain_hits` database, before the
//! check of the XInclude formats) resolves the database masking and opens each name of `-db`
//! again, alone, without the list (`GetBlastDbInfo`). After a list (`-seqidlist`), the walks of
//! the alias files' counts that the list skipped (`NSEQ`, `LENGTH` that are not numbers) fail
//! there, not where the database opens: an empty query ends at `Query is Empty!` (exit status
//! 0), and a search with a query ends at NCBI's exception (exit status 255, nothing on standard
//! output) before the XInclude error of `-outfmt 13` without `-out` (probe P-D35E1-C9). The
//! warning of a `-db_soft_mask` / `-db_hard_mask` name that the database lacks comes before that
//! exception, and none after `Query is Empty!`; a numeric id that the database lacks is an
//! options error where the database opens, before both (probe P-D35E1-MASK). Without the list
//! the open itself fails, the empty query too. The seven programs that take `-seqidlist`
//! (rpsblast and rpstblastn take none), each over the aliases `alx` (`NSEQ n1`) and `alxl`
//! (`LENGTH l1`) of a database with parsed Seq-ids (`tests/db_search/ids/nucl_v5`, `prot_v5`)
//! and the `-db` value `"<db> alx"`. Before step 3b of line D35-E1, LOSAT opened each name again
//! where the database opens (`restrict_database`): the empty query ended at the exception, and
//! the mask's warning came after it, or never.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:140-153

mod temp_support;

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use temp_support::{home_and_worker_log, unique_dir, Finished, TempPath};

/// The source root of NCBI BLAST+ 2.17.0's release build, in the place of a throw (as in
/// `tests/makeblastdb_ncbi_exceptions.rs`).
const ROOT: &str = "/home/coremake/release_build/build/PrepareRelease_Linux64-Alma_JSID_01_170042_130.14.18.128_9008__PrepareRelease_Linux64-Alma_1751374548/c++/compilers/unix/../..";
/// NCBI's exception of the walk of `NSEQ n1` (probe P-D35E1-C9, "DB (alx)").
const NSEQ_ERROR: &str = "Error: NCBI C++ Exception:\n    T0 \"{ROOT}/src/corelib/ncbistr.cpp\", \
     line 861: Error: (CStringException::eConvert) ncbi::NStr::StringToInt8() - Cannot convert \
     string 'n1' to Int8 (m_Pos = 0)\n\n";
/// The same of `LENGTH l1` (probe P-D35E1-C9, "DB (alxl)").
const LENGTH_ERROR: &str =
    "Error: NCBI C++ Exception:\n    T0 \"{ROOT}/src/corelib/ncbistr.cpp\", \
     line 908: Error: (CStringException::eConvert) ncbi::NStr::StringToUInt8() - Cannot convert \
     string 'l1' to Uint8 (m_Pos = 0)\n\n";

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/db_search")
        .join(name)
}

/// A directory with the databases `nucl_v5` and `prot_v5` of `tests/db_search/ids`, for each the
/// alias `alx` (`NSEQ n1`) and the alias `alxl` (`LENGTH l1`), the lists `sln.txt` and `slp.txt`
/// of the first Seq-id of each (`NM_000001.1`, `XP_000001.1`) and the empty query `empty.fa`.
fn corpus(label: &str) -> TempPath {
    let dir = unique_dir(label);
    for entry in std::fs::read_dir(fixture("ids")).expect("read the fixtures") {
        let path = entry.expect("fixture entry").path();
        let name = path
            .file_name()
            .and_then(|name| name.to_str())
            .expect("fixture name is UTF-8")
            .to_string();
        if name.starts_with("nucl_v5.") || name.starts_with("prot_v5.") {
            std::fs::copy(&path, dir.join(&name)).expect("copy the database");
        }
    }
    for (extension, base) in [("nal", "nucl_v5"), ("pal", "prot_v5")] {
        std::fs::write(
            dir.join(format!("alx.{extension}")),
            format!("TITLE t\nDBLIST {base}\nNSEQ n1\n"),
        )
        .expect("write the NSEQ alias");
        std::fs::write(
            dir.join(format!("alxl.{extension}")),
            format!("TITLE t\nDBLIST {base}\nLENGTH l1\n"),
        )
        .expect("write the LENGTH alias");
    }
    std::fs::write(dir.join("sln.txt"), "NM_000001.1\n").expect("write the nucleotide list");
    std::fs::write(dir.join("slp.txt"), "XP_000001.1\n").expect("write the protein list");
    std::fs::write(dir.join("empty.fa"), b"").expect("write the empty query");
    dir
}

/// A program of the test: its name, its query, its database and list, its other arguments.
struct Program {
    name: &'static str,
    query: String,
    base: &'static str,
    list: &'static str,
    extra: Vec<String>,
}

fn path_text(path: PathBuf) -> String {
    path.to_str().expect("fixture path is UTF-8").to_string()
}

/// The seven programs that take `-seqidlist`.
fn programs() -> Vec<Program> {
    let protein = path_text(fixture("ids/ids_q.faa"));
    let nucleotide = path_text(fixture("ids/ids_q.fna"));
    let program = |name, query: &String, nucleotide_db: bool, extra: Vec<String>| Program {
        name,
        query: query.clone(),
        base: if nucleotide_db { "nucl_v5" } else { "prot_v5" },
        list: if nucleotide_db { "sln.txt" } else { "slp.txt" },
        extra,
    };
    vec![
        program("blastn", &nucleotide, true, vec![]),
        program("blastp", &protein, false, vec![]),
        program("blastx", &nucleotide, false, vec![]),
        program("tblastn", &protein, true, vec![]),
        program("tblastx", &nucleotide, true, vec![]),
        program("psiblast", &protein, false, vec![]),
        program(
            "deltablast",
            &protein,
            false,
            vec!["-rpsdb".to_string(), path_text(fixture("delta/deltatest"))],
        ),
    ]
}

impl Program {
    /// The command line of a search of `db` (with the list where `list`) for `query`, `-outfmt
    /// outfmt` and the arguments `more`.
    fn args(&self, query: &str, db: &str, list: bool, outfmt: &str, more: &[&str]) -> Vec<String> {
        let mut args: Vec<String> = [self.name, "-query", query, "-db", db, "-outfmt", outfmt]
            .iter()
            .map(|arg| arg.to_string())
            .collect();
        if list {
            args.extend(["-seqidlist".to_string(), self.list.to_string()]);
        }
        args.extend(self.extra.iter().cloned());
        args.extend(more.iter().map(|arg| arg.to_string()));
        args
    }

    /// The `-db` values of the alias files that fail after the list, with the error of each.
    fn failing_dbs(&self) -> [(String, &'static str); 3] {
        [
            ("alx".to_string(), NSEQ_ERROR),
            ("alxl".to_string(), LENGTH_ERROR),
            (format!("{} alx", self.base), NSEQ_ERROR),
        ]
    }

    /// The standard error of the empty query over the database itself with the list: the list's
    /// warning, then `Query is Empty!`, exit status 0. Returns that standard error and its part
    /// before `Query is Empty!` (the list's warning).
    fn plain_empty_run(&self, dir: &Path) -> (String, String) {
        let output = run(dir, &self.args("empty.fa", self.base, true, "6", &[]));
        let stderr = String::from_utf8_lossy(&output.stderr).to_string();
        assert_eq!(output.status.code(), Some(0), "{}: {stderr}", self.name);
        assert!(output.stdout.is_empty(), "{}: standard output", self.name);
        let empty = format!("Warning: [{}] Query is Empty!\n", self.name);
        let list_warning = stderr
            .strip_suffix(&empty)
            .unwrap_or_else(|| panic!("{}: {stderr}", self.name))
            .to_string();
        assert!(
            list_warning.starts_with(&format!(
                "Warning: [{}] To obtain better run time performance",
                self.name
            )),
            "{}: {stderr}",
            self.name
        );
        (stderr, list_warning)
    }
}

/// LOSAT in `dir` with an empty home and a worker log, no `LOSAT_`, `NCBI`, `SEQ_ID_` or batch
/// variable of the test's environment, `BLASTDB` unset.
fn run(dir: &Path, args: &[String]) -> Finished<Output> {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") || text.starts_with("NCBI") || text.starts_with("SEQ_ID_") {
            command.env_remove(name);
        }
    }
    for name in ["BATCH_SIZE", "CHUNK_SIZE", "BLASTDB"] {
        command.env_remove(name);
    }
    let files = home_and_worker_log(&mut command, "losat_formatter_reopening");
    let output = command
        .current_dir(dir)
        .args(args)
        .output()
        .expect("run LOSAT");
    Finished::new(output, files)
}

/// Exit status 255, nothing on standard output, and a standard error of `before`, then NCBI's
/// exception `error` in LOSAT's words (`losat::wording::losat_text`), and nothing after it:
/// neither `Query is Empty!` nor the XInclude error.
fn assert_exception(output: &Finished<Output>, before: &str, error: &str, label: &str) {
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(255), "{label}: {stderr}");
    assert!(output.stdout.is_empty(), "{label}: standard output");
    let error = losat::wording::losat_text(&error.replace("{ROOT}", ROOT)).into_owned();
    assert_eq!(stderr.as_ref(), format!("{before}{error}"), "{label}");
}

/// (i), (iv) An empty query with the list ends at `Query is Empty!` (exit status 0) as the same
/// run over the database itself: the aliases `alx`, `alxl` and the `-db` value `"<db> alx"`.
/// Before step 3b: NCBI's exception, exit status 255.
#[test]
fn an_empty_query_with_a_list_ends_before_the_reopening() {
    let dir = corpus("losat_reopening_empty");
    for program in programs() {
        let (plain, _) = program.plain_empty_run(&dir);
        for (db, _) in program.failing_dbs() {
            let output = run(&dir, &program.args("empty.fa", &db, true, "6", &[]));
            let label = format!("{} -db '{db}'", program.name);
            assert_eq!(
                (
                    output.status.code(),
                    String::from_utf8_lossy(&output.stderr).as_ref()
                ),
                (Some(0), plain.as_str()),
                "{label}"
            );
            assert!(output.stdout.is_empty(), "{label}: standard output");
        }
    }
}

/// (ii), (iii) A query with the list: the list's warning, then NCBI's exception at the
/// reopening, before the XInclude error of `-outfmt 13` and before any byte of `-outfmt 6`.
#[test]
fn a_query_with_a_list_ends_at_the_reopening_before_the_xinclude_error() {
    let dir = corpus("losat_reopening_query");
    for program in programs() {
        let (_, list_warning) = program.plain_empty_run(&dir);
        for outfmt in ["13", "6"] {
            for (db, error) in program.failing_dbs() {
                let output = run(&dir, &program.args(&program.query, &db, true, outfmt, &[]));
                assert_exception(
                    &output,
                    &list_warning,
                    error,
                    &format!("{} -db '{db}' -outfmt {outfmt}", program.name),
                );
            }
        }
    }
}

/// (vi) Without the list the open fails, the empty query too: NCBI's exception alone, exit
/// status 255.
#[test]
fn without_a_list_the_open_fails_before_query_is_empty() {
    let dir = corpus("losat_reopening_nolist");
    for program in programs() {
        for (query, outfmt) in [("empty.fa", "6"), (program.query.as_str(), "13")] {
            let output = run(&dir, &program.args(query, "alx", false, outfmt, &[]));
            assert_exception(
                &output,
                "",
                NSEQ_ERROR,
                &format!("{} without the list, -outfmt {outfmt}", program.name),
            );
        }
    }
}

/// The two programs of probe P-D35E1-MASK, which take both database masks.
fn masked_programs() -> Vec<Program> {
    programs()
        .into_iter()
        .filter(|program| matches!(program.name, "blastn" | "blastp"))
        .collect()
}

/// A mask name that the database lacks: with a query, the list's warning, then the mask's
/// warning, then NCBI's exception at the reopening (exit status 255); with an empty query,
/// `Query is Empty!` alone after the list's warning (exit status 0). Before step 3b: the
/// exception came before the mask's warning, which never came, and the empty query ended at it.
#[test]
fn the_mask_warning_comes_between_query_is_empty_and_the_reopening() {
    let dir = corpus("losat_reopening_mask_name");
    for program in masked_programs() {
        let (plain, list_warning) = program.plain_empty_run(&dir);
        let mask_warning = format!(
            "Warning: [{}] Subject mask not found in alx, proceeding without subject masking.\n",
            program.name
        );
        for mask in ["-db_soft_mask", "-db_hard_mask"] {
            let label = format!("{} {mask} nomask", program.name);
            let output = run(
                &dir,
                &program.args(&program.query, "alx", true, "6", &[mask, "nomask"]),
            );
            assert_exception(
                &output,
                &format!("{list_warning}{mask_warning}"),
                NSEQ_ERROR,
                &label,
            );
            let output = run(
                &dir,
                &program.args("empty.fa", "alx", true, "6", &[mask, "nomask"]),
            );
            assert_eq!(
                (
                    output.status.code(),
                    String::from_utf8_lossy(&output.stderr).as_ref()
                ),
                (Some(0), plain.as_str()),
                "{label}, empty query"
            );
            assert!(output.stdout.is_empty(), "{label}: standard output");
        }
    }
}

/// A numeric mask id that the database lacks: the options error where the database opens, after
/// the list's warning and before `Query is Empty!` and the reopening (exit status 1), with an
/// empty query too (the same before step 3b).
#[test]
fn a_mask_id_the_database_lacks_ends_at_the_open() {
    let dir = corpus("losat_reopening_mask_id");
    for program in masked_programs() {
        let (_, list_warning) = program.plain_empty_run(&dir);
        let kind = if program.base == "nucl_v5" {
            "nucleotide"
        } else {
            "protein"
        };
        let error = format!(
            "LOSAT options error: Masking algorithm ID 99 is not supported in {kind} 'alx' BLAST database\n"
        );
        for mask in ["-db_soft_mask", "-db_hard_mask"] {
            for query in [program.query.as_str(), "empty.fa"] {
                let label = format!("{} {mask} 99, query {query}", program.name);
                let output = run(&dir, &program.args(query, "alx", true, "6", &[mask, "99"]));
                assert_eq!(
                    (
                        output.status.code(),
                        String::from_utf8_lossy(&output.stderr).as_ref()
                    ),
                    (Some(1), format!("{list_warning}{error}").as_str()),
                    "{label}"
                );
                assert!(output.stdout.is_empty(), "{label}: standard output");
            }
        }
    }
}
