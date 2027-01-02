//! BLASTX through the library API with `-db`: a run that a later query batch stops (a refusal of
//! LOSAT's, or an error of NCBI's) leaves what the command line leaves, the reports and side files of
//! the batches before (line NP, series SM; line OWN-BX, OBX-1). A taxonomy name with a
//! byte >= 0x80 is no refusal (NCBI's JSON stream copies it and its XML stream stops at it): the
//! library writes what the command line writes.
//!
//! The library runs are `examples/library_command_line` (the command line's arguments through
//! `losat::api::run` and `run_to_file`; a failure ends with status 1), each next to the command
//! line's run of the same arguments, and `losat::api::run` with several formats in one call.
//! `BATCH_SIZE=1` makes a query batch of each record; a first record without a hit makes the
//! refusal one of a later batch.
//!
//! No NCBI counterpart for the refusals (LOSAT's own); what a run writes when nothing is refused
//! is NCBI BLAST+ 2.17.0's output (`tests/fixtures/outfmt16/mixtax_blastx_badname_*`, `taxbad_blastx_db_*`).

use std::path::{Path, PathBuf};
use std::process::Command;

use crate::library_examples::example_binary;
use crate::support::dbfiles::listing;
use crate::support::reports::in_losat_words;
use crate::support::temp::empty_home;
use crate::support::{clean, crate_dir, losat, scratch, LosatCommand};

/// A temporary directory of one test, with the empty directory `home` in it.
fn test_dir(tag: &str) -> crate::support::TempPath {
    let dir = scratch(&format!("blastx-library-db-stop-{tag}"));
    std::fs::create_dir_all(dir.join("home")).expect("create the temporary directory");
    dir
}

/// Without the caller's variables; `HOME` is an empty directory: no `.ncbirc` names a taxonomy
/// database.
fn example_command(home: &Path) -> Command {
    let mut command = Command::new(example_binary("library_command_line"));
    clean(&mut command);
    empty_home(&mut command, home);
    command
}

struct Run {
    run: crate::support::Run,
    /// The files that the run left in its directory, by name, with their bytes: the master file
    /// of outfmt 13 and 14 (`o.json`, `o.xml`) and their side files (`o_<n>.json`, `o_<n>.xml`).
    files: Vec<(String, Vec<u8>)>,
}

impl std::ops::Deref for Run {
    type Target = crate::support::Run;

    fn deref(&self) -> &Self::Target {
        &self.run
    }
}

impl Run {
    fn side_files(&self) -> Vec<&str> {
        self.files
            .iter()
            .map(|(name, _)| name.as_str())
            .filter(|name| name.starts_with("o_"))
            .collect()
    }

    /// Nothing but the empty `-out` file that both runs create before the search.
    fn wrote_nothing(&self) -> bool {
        self.stdout.is_empty()
            && self
                .files
                .iter()
                .all(|(name, bytes)| name.starts_with("o.") && bytes.is_empty())
    }
}

/// One BLASTX search of `query` against the database `db` (from `LOSAT/`), by the command line
/// (`library` false) or the library example, with `-outfmt outfmt` (13 and 14 write to `o.json`
/// and `o.xml` in a directory of the run's own) at one thread.
fn search(
    dir: &Path,
    library: bool,
    db: &str,
    query: &Path,
    outfmt: &str,
    env: &[(&str, &str)],
    more: &[&str],
) -> Run {
    let home = dir.join("home");
    let mut command = if library {
        example_command(&home)
    } else {
        let mut command = losat();
        empty_home(&mut command, &home);
        command
    };
    let out = dir.join(if library { "library" } else { "cli" });
    let _ = std::fs::remove_dir_all(&out);
    std::fs::create_dir_all(&out).expect("the run's directory");
    command
        .current_dir(crate_dir())
        .arg("blastx")
        .arg("-query")
        .arg(query)
        .args(["-db", db, "-num_threads", "1", "-outfmt", outfmt])
        .args(more);
    match outfmt {
        "13" => command.arg("-out").arg(out.join("o.json")),
        "14" => command.arg("-out").arg(out.join("o.xml")),
        _ => &mut command,
    };
    for (name, value) in env {
        command.env(name, value);
    }
    let run = command.run();
    let files = listing(&out).into_iter().collect();
    Run { run, files }
}

/// The message that starts NCBI's exception of a taxonomy name with a byte >= 0x80 in an XML2 or
/// JSON document (`CUtf8::SymbolToChar`). LOSAT's words leave out the header of NCBI's report
/// (`NCBI C++ Exception:`, `losat::wording`), so the exception is known by its message.
const NCBI_EXCEPTION_MESSAGE: &str = "Failed to convert symbol to requested encoding";

/// The library's run ends as the command line's run of the same arguments: the same bytes on
/// standard output and in the files, and the command line's message (the example writes LOSAT's
/// own error without the `Error: ` before it, NCBI's exception text and posts with it, and ends
/// every failure with status 1).
fn same_as_command_line(what: &str, library: &Run, cli: &Run) {
    assert_eq!(
        library.code == Some(0),
        cli.code == Some(0),
        "{what}: status {:?}, the command line's {:?}; stderr {}",
        library.code,
        cli.code,
        library.stderr
    );
    assert_eq!(
        String::from_utf8_lossy(&library.stdout),
        String::from_utf8_lossy(&cli.stdout),
        "{what}: standard output"
    );
    assert_eq!(
        library.files.len(),
        cli.files.len(),
        "{what}: files {:?}, the command line's {:?}",
        library
            .files
            .iter()
            .map(|(name, _)| name)
            .collect::<Vec<_>>(),
        cli.files.iter().map(|(name, _)| name).collect::<Vec<_>>()
    );
    for ((name, bytes), (cli_name, cli_bytes)) in library.files.iter().zip(&cli.files) {
        assert_eq!(name, cli_name, "{what}: file names");
        assert_eq!(
            String::from_utf8_lossy(bytes),
            String::from_utf8_lossy(cli_bytes),
            "{what}: {name}"
        );
    }
    let cli_message: String = cli
        .stderr
        .lines()
        .map(|line| match line.strip_prefix("Error: ") {
            // NCBI's own exception text and its posts keep the `Error: `; LOSAT's own errors lose it.
            Some(own)
                if !own.starts_with("[blastx]") && !own.starts_with(NCBI_EXCEPTION_MESSAGE) =>
            {
                own
            }
            _ => line,
        })
        .collect::<Vec<_>>()
        .join("\n");
    assert_eq!(
        library.stderr.trim_end(),
        cli_message.trim_end(),
        "{what}: standard error"
    );
}

/// 300 bases that hit nothing in the fixtures' databases: the first query batch of a run whose
/// refusal comes in a later batch.
const NO_HIT: &str =
    "GATTACAGGCTTCAGTCCATAGCGTAACTGGACCTTGAGCATCGGATACTTGCAGCTAAGTCCGATAGGCTTACCGATAGC\
TTAGGCATCAGTCGATACGGATTCAGCTAGGACTTCAGATCGGCATTACGGATACCTGATCGGATTACAGCTAGGTCCATA\
GCTAGGATTCAGCATACGGTTACCAGATCGGTACATTGCAGGCTAACTGGATCAGTCCGATTAGGCATACCGTTAGGCATC\
AGGCTTACAGTCGGATACCTAGGATTCAGGCATACTGGATCAGGCTAACCGTTAGCATCGG";

/// `>blhfill0 no hit` (`NO_HIT`) before the records of the query file `name` (from `LOSAT/`),
/// and `last` after them.
fn after_no_hit(dir: &Path, name: &str, last: &str) -> PathBuf {
    let records = std::fs::read_to_string(crate_dir().join(name)).expect("the query fixture");
    let stem = Path::new(name).file_name().unwrap().to_string_lossy();
    let path = dir.join(format!("f.{stem}"));
    std::fs::write(
        &path,
        format!(">blhfill0 no hit\n{NO_HIT}\n{}\n{last}", records.trim_end()),
    )
    .expect("write an input");
    path
}

/// The title that LOSAT refuses (`tests/outfmt16_blastx.rs`), and the refusal.
const PUNCTUATION: &str = ", ,";
const TITLE_REFUSAL: &str = "a query title with punctuation that NCBI BLAST+ 2.17.0 crashes on";
const EACH: (&str, &str) = ("BATCH_SIZE", "1");

/// A scientific name of the taxonomy database with a byte >= 0x80 (`tests/seqdb/taxdb/high_bytes_utf8`:
/// taxid 9606), of a sequence that the second query batch is the first to report (`db/sprot_tax`,
/// `qnx_late.fna`: two batches of 10,003 bases), is no refusal: the command line writes what NCBI BLAST+
/// 2.17.0 writes (`tests/outfmt16_blastx.rs`, `tests/fixtures/outfmt16/taxbad_blastx_db_{15,16}.out`: the XML2
/// document cut at the name, the JSON one with its bytes; the frozen run names the database `db/sprot_tax`
/// from the fixtures' directory, this one by its path from `LOSAT/`), and the library, with its side files,
/// writes the command line's bytes and the command line's message. Outfmt 5 asks no scientific name and writes both batches.
#[test]
fn a_taxonomy_name_of_a_later_batch_is_written_by_the_library_as_by_the_command_line() {
    let dir = test_dir("taxdb");
    let taxdb = crate_dir().join("tests/seqdb/taxdb/high_bytes_utf8");
    let env = [("BLASTDB", taxdb.to_str().unwrap())];
    let db = "tests/fixtures/outfmt16/db/sprot_tax";
    let query = crate_dir().join("tests/fixtures/outfmt16/qnx_late.fna");
    for outfmt in ["13", "14", "15", "16"] {
        let what = format!("outfmt {outfmt}");
        let library = search(&dir, true, db, &query, outfmt, &env, &[]);
        let cli = search(&dir, false, db, &query, outfmt, &env, &[]);
        same_as_command_line(&what, &library, &cli);
    }
    let library = search(&dir, true, db, &query, "5", &env, &[]);
    assert_eq!(library.code, Some(0), "outfmt 5: {}", library.stderr);
    assert_eq!(
        String::from_utf8_lossy(&library.stdout)
            .matches("<Iteration>")
            .count(),
        2
    );
    let cli = search(&dir, false, db, &query, "5", &env, &[]);
    same_as_command_line("outfmt 5", &library, &cli);
}

/// `db/sprot_mixtax` has a sequence, never hit, with the taxid whose name has bytes >= 0x80: the run
/// writes what NCBI BLAST+ 2.17.0 writes (`mixtax_blastx_badname_{15,16}`; NCBI never looks that taxid
/// up), through the library too.
#[test]
fn a_library_run_with_an_unreported_taxonomy_name_writes_ncbis_bytes() {
    let dir = test_dir("mixtax");
    let taxdb = crate_dir().join("tests/seqdb/taxdb/high_bytes_utf8");
    let env = [("BLASTDB", taxdb.to_str().unwrap())];
    let fixtures = crate_dir().join("tests/fixtures/outfmt16");
    for outfmt in ["15", "16"] {
        // NCBI's bytes in LOSAT's words (`losat::wording`).
        let frozen = in_losat_words(&fixtures.join(format!("mixtax_blastx_badname_{outfmt}.out")));
        // The frozen run names the database as it was given from the fixtures' directory.
        let output = example_command(&dir.join("home"))
            .current_dir(&fixtures)
            .args(["blastx", "-query", "qnx_late.fna", "-db", "db/sprot_mixtax"])
            .args(["-num_threads", "1", "-outfmt", outfmt])
            .env(env[0].0, env[0].1)
            .run();
        assert_eq!(output.code, Some(0), "outfmt {outfmt}: {}", output.stderr);
        assert_eq!(
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&frozen),
            "outfmt {outfmt}"
        );
    }
    // Outfmt 13 and 14: the side files and the master file are the command line's.
    let db = "tests/fixtures/outfmt16/db/sprot_mixtax";
    let query = fixtures.join("qnx_late.fna");
    for outfmt in ["13", "14"] {
        let what = format!("outfmt {outfmt}");
        let library = search(&dir, true, db, &query, outfmt, &env, &[]);
        assert_eq!(library.code, Some(0), "{what}: {}", library.stderr);
        assert_eq!(library.side_files().len(), 2, "{what}: a file per query");
        let cli = search(&dir, false, db, &query, outfmt, &env, &[]);
        same_as_command_line(&what, &library, &cli);
    }
}

/// The query `z1` of `tests/db_search/tchar/tc_qv5z.fna`, whose first frame is the only sequence of
/// `tchar/tc_v5z_p`: a database made with parsed Seq-ids, whose `lcl|` id holds the byte 0xE9.
fn parsed_refused_record() -> String {
    let records = std::fs::read_to_string(crate_dir().join("tests/db_search/tchar/tc_qv5z.fna"))
        .expect("the query fixture");
    records[records.find(">qz ").expect("the query z1")..].to_owned()
}

/// A reported sequence whose stored Seq-id LOSAT refuses (`ParsedRefusal`; NCBI BLAST+ 2.17.0 writes the
/// byte as `#`). In the second query batch: the library leaves the first batch's report or its side
/// file, and no file of the refused one, as the refusal comes before the first report of its batch.
/// In the first batch: no byte. Both as the command line.
#[test]
fn a_refused_stored_seqid_leaves_the_batches_before() {
    let dir = test_dir("parsed");
    let db = "tests/db_search/tchar/tc_v5z_p";
    let refused = parsed_refused_record();
    let (later, first) = (dir.join("later.fna"), dir.join("first.fna"));
    std::fs::write(&later, format!(">q1 no hit\n{NO_HIT}\n{refused}")).expect("write an input");
    std::fs::write(&first, &refused).expect("write an input");
    for outfmt in ["5", "13", "14", "15", "16"] {
        for (query, batch) in [(&later, "second"), (&first, "first")] {
            let what = format!("outfmt {outfmt}, refused in the {batch} batch");
            let more = ["-evalue", "1e-20"];
            let library = search(&dir, true, db, query, outfmt, &[EACH], &more);
            assert_eq!(library.code, Some(1), "{what}: {}", library.stderr);
            assert!(
                library
                    .stderr
                    .contains("has a stored Seq-id with a byte outside"),
                "{what}: {}",
                library.stderr
            );
            let stdout = String::from_utf8_lossy(&library.stdout);
            match outfmt {
                _ if batch == "first" => assert!(library.wrote_nothing(), "{what}: {stdout}"),
                "13" | "14" => {
                    let side_files = library.side_files();
                    assert_eq!(side_files.len(), 1, "{what}: {side_files:?}");
                }
                "5" => assert_eq!(stdout.matches("<Iteration>").count(), 1, "{what}"),
                "15" => assert_eq!(stdout.matches("\"report\": {").count(), 1, "{what}"),
                _ => assert_eq!(stdout.matches("\n<BlastOutput2>").count(), 1, "{what}"),
            }
            let cli = search(&dir, false, db, query, outfmt, &[EACH], &more);
            same_as_command_line(&what, &library, &cli);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:360-367
// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6493
/// Where the report and the messages go to one place, the start of an XML2 or JSON document comes
/// before the first warning, as NCBI writes it (its post flushes standard output) and as the
/// command line does. A first report that LOSAT refuses leaves the start and the warning before
/// it, or without a warning the message alone.
#[test]
fn the_start_of_a_document_comes_before_the_first_warning() {
    const WARNING: &str = "FASTA-Reader: Ignoring invalid residues";
    let dir = test_dir("merged");
    let merged = |library: bool, query: &Path, outfmt: &str| {
        let mut command = if library {
            example_command(&dir.join("home"))
        } else {
            let mut command = losat();
            empty_home(&mut command, dir.join("home"));
            command
        };
        let path = dir.join("merged.txt");
        let file = std::fs::File::create(&path).expect("the file of both streams");
        command
            .current_dir(crate_dir())
            .args(["blastx", "-db", "tests/db_search/ids/prot_v5"])
            .args(["-evalue", "1e-20", "-num_threads", "1", "-outfmt", outfmt])
            .arg("-query")
            .arg(query)
            .stdout(file.try_clone().expect("the file's second handle"))
            .stderr(file)
            .status()
            .expect("run the search");
        let text = std::fs::read(&path).expect("what the run wrote");
        String::from_utf8_lossy(&text).replace("Error: ", "")
    };
    let query = |name: &str, records: &str| {
        let path = dir.join(name);
        std::fs::write(&path, records).expect("write an input");
        path
    };
    // A `J` is no nucleotide letter: the reader drops it with a warning.
    let written = query("written.fna", &format!(">q1\n{NO_HIT}J\n>q2\n{NO_HIT}\n"));
    let warned = query("warned.fna", &format!(">{PUNCTUATION}\n{NO_HIT}J\n"));
    let refused = query("refused.fna", &format!(">{PUNCTUATION}\n{NO_HIT}\n"));
    for (outfmt, start) in [("15", "{\n\"BlastOutput2\": ["), ("16", "<?xml version=")] {
        for (name, query) in [
            ("written", &written),
            ("warned", &warned),
            ("refused", &refused),
        ] {
            let what = format!("outfmt {outfmt}, {name}");
            let library = merged(true, query, outfmt);
            if name == "refused" {
                assert!(library.starts_with(TITLE_REFUSAL), "{what}: {library}");
            } else {
                assert!(library.starts_with(start), "{what}: {library}");
                let (before, after) = library.split_once(WARNING).expect("the warning");
                let report = if outfmt == "15" {
                    "\"report\""
                } else {
                    "<report>"
                };
                assert!(!before.contains(report), "{what}: {library}");
                assert_eq!(
                    (after.contains(report), after.contains(TITLE_REFUSAL)),
                    (name == "written", name == "warned"),
                    "{what}: {library}"
                );
            }
            assert_eq!(library, merged(false, query, outfmt), "{what}");
        }
    }
}

/// A `-subject` document holds its first report until the next query's: where LOSAT refuses that
/// report, in a batch of its own, the batch writes nothing and the refusal comes with the next
/// batch. The document's start, which waits over the first batch's end, is lost then, in the
/// library as on the command line.
#[test]
fn a_refused_report_that_a_subject_document_holds_leaves_no_start() {
    let dir = test_dir("held");
    let subject = dir.join("subject.faa");
    std::fs::write(&subject, ">s1\nMKVLAAGIVGLCAKAYWDERNQPSTHFMKLI\n").expect("write an input");
    let query = dir.join("held.fna");
    std::fs::write(
        &query,
        format!(">{PUNCTUATION}\n{NO_HIT}\n>q2 no hit\n{NO_HIT}\n"),
    )
    .expect("write an input");
    for outfmt in ["15", "16"] {
        for library in [true, false] {
            let mut command = if library {
                example_command(&dir.join("home"))
            } else {
                let mut command = losat();
                empty_home(&mut command, dir.join("home"));
                command
            };
            let run = command
                .args(["blastx", "-num_threads", "1", "-outfmt", outfmt])
                .arg("-query")
                .arg(&query)
                .arg("-subject")
                .arg(&subject)
                .env(EACH.0, EACH.1)
                .run();
            let what = format!("outfmt {outfmt}, library {library}");
            assert!(run.stderr.contains(TITLE_REFUSAL), "{what}: {}", run.stderr);
            assert_eq!(String::from_utf8_lossy(&run.stdout), "", "{what}");
        }
    }
}

/// A query title that LOSAT refuses in the second query batch: the library leaves the first batch's
/// report, or its side file (and the refused report's, which NCBI opens first, empty), as the command
/// line does.
#[test]
fn a_refusal_of_a_later_batch_leaves_the_reports_before_as_the_command_line() {
    let dir = test_dir("refused");
    let db = "tests/db_search/ids/prot_v5";
    let query = dir.join("refused.fna");
    std::fs::write(
        &query,
        format!(">q1 no hit\n{NO_HIT}\n>{PUNCTUATION}\n{NO_HIT}\n"),
    )
    .expect("write an input");
    for outfmt in ["5", "13", "14", "15", "16"] {
        let what = format!("outfmt {outfmt}");
        let more = ["-evalue", "1e-20"];
        let library = search(&dir, true, db, &query, outfmt, &[EACH], &more);
        assert_eq!(library.code, Some(1), "{what}: {}", library.stderr);
        assert!(
            library.stderr.contains(TITLE_REFUSAL),
            "{what}: {}",
            library.stderr
        );
        let stdout = String::from_utf8_lossy(&library.stdout);
        match outfmt {
            "13" | "14" => {
                let empty: Vec<bool> = library
                    .files
                    .iter()
                    .filter(|(name, _)| name.starts_with("o_"))
                    .map(|(_, bytes)| bytes.is_empty())
                    .collect();
                assert_eq!(empty, [false, true], "{what}: the side files");
            }
            "5" => assert_eq!(stdout.matches("<Iteration>").count(), 1, "{what}"),
            "15" => assert_eq!(stdout.matches("\"report\": {").count(), 1, "{what}"),
            _ => assert_eq!(stdout.matches("\n<BlastOutput2>").count(), 1, "{what}"),
        }
        let cli = search(&dir, false, db, &query, outfmt, &[EACH], &more);
        same_as_command_line(&what, &library, &cli);
    }
}

/// A run that one of NCBI's own errors stops writes what NCBI wrote before it: the reports
/// of the batches before (a last batch without letters fails NCBI's set-up), and with
/// `BATCH_SIZE=0` the prolog's bytes before `Empty CBlastQueryVector`.
#[test]
fn a_library_run_that_ncbis_error_stops_writes_the_batches_before() {
    let dir = test_dir("ncbi-error");
    let db = "tests/db_search/ids/prot_v5";
    let query = after_no_hit(
        &dir,
        "tests/db_search/ids/ids_q.fna",
        ">blhlast9 no letters\n",
    );
    for outfmt in ["5", "13", "14", "15", "16"] {
        let what = format!("no letters, outfmt {outfmt}");
        let library = search(&dir, true, db, &query, outfmt, &[EACH], &[]);
        assert!(
            library.stderr.contains("Sequence contains no data"),
            "{what}: {}",
            library.stderr
        );
        assert!(!library.wrote_nothing(), "{what}: the batches before");
        if matches!(outfmt, "13" | "14") {
            assert!(!library.side_files().is_empty(), "{what}: side files");
        }
        let cli = search(&dir, false, db, &query, outfmt, &[EACH], &[]);
        assert_eq!(cli.code, Some(3), "{what}: {}", cli.stderr);
        same_as_command_line(&what, &library, &cli);

        let what = format!("BATCH_SIZE=0, outfmt {outfmt}");
        let zero = [("BATCH_SIZE", "0")];
        let library = search(&dir, true, db, &query, outfmt, &zero, &[]);
        assert!(
            library.stderr.contains("Empty sequence list"),
            "{what}: {}",
            library.stderr
        );
        let cli = search(&dir, false, db, &query, outfmt, &zero, &[]);
        assert_eq!(cli.code, Some(3), "{what}: {}", cli.stderr);
        same_as_command_line(&what, &library, &cli);
        // NCBI writes the start of an XML2 or JSON document in its prolog, and that of BLAST XML
        // with the first query's report, which this run never reaches.
        assert_eq!(
            !library.stdout.is_empty(),
            matches!(outfmt, "15" | "16"),
            "{what}: the start of the document"
        );
    }
}

/// One call of `losat::api::run` with several formats, whose second query batch has a title that the
/// XML and JSON documents refuse: the call fails with the refusal, the document holds the bytes of
/// its run alone (the first batch's report), and the table a start of its run alone with the rows
/// of the first batch, whichever format comes first. The first query (more than 10,002 bases) is a
/// batch of its own under the default batch size.
#[test]
fn a_refused_title_of_a_later_batch_beside_a_table_leaves_the_batch_before() {
    use losat::api::{read_inputs, run, validate, Inputs, Program};
    // The call runs in this process: with one of the variables that the other tests clear for
    // their runs, its batches or its database's taxonomy are not those of this test, so it then
    // runs in a child process without them (until 2026-12-27 it passed without a run).
    let set: Vec<_> = std::env::vars_os()
        .map(|(name, _)| name)
        .filter(|name| {
            let name = name.to_string_lossy();
            name.starts_with("NCBI")
                || matches!(&*name, "BATCH_SIZE" | "BLASTDB" | "PRE_FETCH_SEQS_LIMIT")
        })
        .collect();
    if !set.is_empty() {
        let mut child = std::process::Command::new(std::env::current_exe().unwrap());
        for name in &set {
            child.env_remove(name);
        }
        let test = "a_refused_title_of_a_later_batch_beside_a_table_leaves_the_batch_before";
        let child = child.arg(test).output().unwrap();
        let stdout = String::from_utf8_lossy(&child.stdout);
        assert!(
            child.status.success() && stdout.contains("1 passed"),
            "{stdout}\n{}",
            String::from_utf8_lossy(&child.stderr)
        );
        return;
    }
    let record = std::fs::read_to_string(crate_dir().join("tests/db_search/ids/refuse_disp.fna"))
        .expect("the query fixture");
    let hits: String = record.lines().skip(1).collect();
    let mut first = hits.clone();
    while first.len() < 10_003 {
        first.push_str(NO_HIT);
    }
    let query = format!(">q1 hits\n{first}\n>{PUNCTUATION}\n{hits}\n");
    let db = crate_dir().join("tests/db_search/ids/refuse_v5");
    let search = validate(Program::Blastx, &["-evalue", "1e-20"]).expect("blastx");
    let (queries, _) = read_inputs(&search, query.as_bytes(), b"").expect("the records");
    let call = |formats: &[&str]| {
        let mut sinks: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
        let mut diagnostics = Vec::new();
        let result = {
            let mut reports: Vec<(&str, &mut (dyn std::io::Write + Send))> = formats
                .iter()
                .zip(sinks.iter_mut())
                .map(|(&format, sink)| (format, sink as &mut (dyn std::io::Write + Send)))
                .collect();
            run(
                &search,
                Inputs::database(&queries, db.to_str().unwrap()),
                &mut reports,
                &mut diagnostics,
            )
        };
        (result.map_err(|error| error.to_string()), sinks)
    };
    for formats in [["6", "16"], ["16", "6"], ["5", "7"]] {
        let (result, sinks) = call(&formats);
        let message = result.map(|_| ()).expect_err("the refusal");
        assert!(message.contains(TITLE_REFUSAL), "{formats:?}: {message}");
        for (format, sink) in formats.iter().zip(&sinks) {
            let (result, alone) = call(&[format]);
            let (written, alone) = (
                String::from_utf8_lossy(sink),
                String::from_utf8_lossy(&alone[0]),
            );
            if matches!(*format, "5" | "16") {
                assert!(result.is_err(), "{formats:?}: {format} alone");
                let reports = alone.matches("<Hit>").count();
                assert!(reports > 0, "{formats:?}: {format} alone: {alone}");
                assert_eq!(written, alone, "{formats:?}: {format}");
            } else {
                assert!(result.is_ok(), "{formats:?}: {format} alone");
                assert!(written.contains("\t"), "{formats:?}: {format}: {written}");
                assert!(alone.starts_with(&*written), "{formats:?}: {format}");
            }
        }
    }
}
