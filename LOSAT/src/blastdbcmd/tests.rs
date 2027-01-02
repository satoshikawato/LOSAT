use std::ffi::OsString;

use super::*;

#[test]
fn commas_group_three_digits() {
    assert_eq!(with_commas(0), "0");
    assert_eq!(with_commas(999), "999");
    assert_eq!(with_commas(1_000), "1,000");
    assert_eq!(with_commas(186_063_409), "186,063,409");
}

// help.txt is NCBI's frozen `-help` text and is not edited or split: this keeps the version
// that it names (which LOSAT's output maps to its own, `crate::wording`) from drifting apart
// from NCBI's version that LOSAT's sources name elsewhere.
#[test]
fn the_frozen_help_names_the_version_that_losat_writes() {
    assert!(HELP.contains(&format!(
        "   BLAST database client, version {}\n",
        crate::NCBI_BLAST_VERSION
    )));
}

#[test]
fn the_short_usage_is_the_head_of_the_help() {
    let usage = crate::ncbi_app::short_usage(&TOOL);
    // NCBI's `2.17.0+` is LOSAT's `LOSAT <version>` (`crate::wording`), four bytes longer
    // than the 780 of NCBI's.
    assert_eq!(usage.len(), 784);
    assert!(usage.starts_with("USAGE\n  blastdbcmd [-h] [-help] [-db dbname]"));
    assert!(usage.ends_with(&format!(
        "   BLAST database client, version LOSAT {}\n\nUse '-help' to print detailed \
         descriptions of command line arguments\n",
        env!("CARGO_PKG_VERSION")
    )));
    assert_eq!(HELP.len(), 9450);
}

/// An output whose every write fails (a full disk).
struct FullDisk;

impl Write for FullDisk {
    fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
        Err(std::io::Error::other("no space left"))
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Err(std::io::Error::other("no space left"))
    }
}

/// A pipe whose reader has closed.
struct ClosedPipe;

impl Write for ClosedPipe {
    fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
        Err(std::io::Error::from(std::io::ErrorKind::BrokenPipe))
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// The exit status and the diagnostics of `words` run with `input` as the standard input
/// and `out` as the standard output.
fn run_on(words: &[&str], input: &str, out: &mut dyn Write) -> (i32, String) {
    let words: Vec<OsString> = words.iter().map(OsString::from).collect();
    let mut err = Vec::new();
    let status = APP.run_with(&words, &mut input.as_bytes(), out, &mut err);
    (status, String::from_utf8(err).unwrap())
}

fn fixture_db(name: &str) -> String {
    format!("{}/tests/{name}", env!("CARGO_MANIFEST_DIR"))
}

// NCBI 2.17.0 with `-out /dev/full` (review 2 of line RG item K1, F3): a failed write leaves
// the retrieval going on, so an id that is not found after it is reported as without the
// failure (`Skipped NOSUCHID`, exit status 1). The batch is the standard input (`-`).
#[test]
fn a_failed_write_leaves_the_later_entries_of_a_batch_and_their_errors() {
    let db = fixture_db("blastdbcmd/db/p5");
    let words = ["-db", db.as_str(), "-entry_batch", "-"];
    let batch = "XP_000001.1\nnosuchid\nP99999.2\n";
    let mut written = Vec::new();
    let expected = run_on(&words, batch, &mut written);
    assert_eq!(
        expected,
        (1, "Error: [blastdbcmd] Skipped NOSUCHID\n".to_string())
    );
    assert!(written.starts_with(b">"));
    assert_eq!(run_on(&words, batch, &mut FullDisk), expected);
    // A closed pipe ends NCBI's process by SIGPIPE (exit status 141) outside Windows before
    // the `Skipped` line, as `cerr`'s tie flushes the output first: the retrieval ends there,
    // with LOSAT's text of a failed write and exit status 6 (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES
    // exception 10, the Owner's answer 「Q-RGT-PIPE=A」 of 2026-12-04). On Windows it is a failed
    // write like the others.
    let closed = if cfg!(windows) {
        expected
    } else {
        (6, "BLAST failed to write output\n".to_string())
    };
    assert_eq!(run_on(&words, batch, &mut ClosedPipe), closed);
}

/// Standard output and standard error into one file (`2>&1`).
#[derive(Clone)]
struct Merged(std::rc::Rc<std::cell::RefCell<Vec<u8>>>);

impl Write for Merged {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0.borrow_mut().extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

// `cerr` is tied to `cout`: NCBI flushes the output before each diagnostic, so with `2>&1`
// the sequences of the entries before a missing id come before its `Skipped` line, and an
// unfinished line before an `-outfmt` error (review of line RG item K1b, R2-F1).
#[test]
fn diagnostics_come_after_the_output_written_before_them() {
    let db = fixture_db("blastdbcmd/db/p5");
    for (words, batch, error) in [
        (
            vec!["-db", db.as_str(), "-entry_batch", "-", "-outfmt", "%a"],
            "XP_000001.1\nnosuchid\n",
            "Error: [blastdbcmd] Skipped NOSUCHID\n",
        ),
        (
            vec![
                "-db",
                db.as_str(),
                "-entry",
                "XP_000001.1",
                "-outfmt",
                "%a %Z",
            ],
            "",
            "Error: [blastdbcmd] Unrecognized format specification: '%Z'\n",
        ),
    ] {
        let mut alone = Vec::new();
        let (status, err) = run_on(&words, batch, &mut alone);
        assert_eq!(err, error, "{words:?}");
        let merged = Merged(Default::default());
        let words: Vec<OsString> = words.iter().map(OsString::from).collect();
        let status_merged = APP.run_with(
            &words,
            &mut batch.as_bytes(),
            &mut merged.clone(),
            &mut merged.clone(),
        );
        assert_eq!(status_merged, status);
        let mut expected = alone;
        expected.extend_from_slice(error.as_bytes());
        assert_eq!(*merged.0.borrow(), expected, "{words:?}");
    }
    // A bad mask algorithm id of a batch line, between the outputs of its neighbours
    // (NCBI 2.17.0 `-ipg_batch - -outfmt "%a %g" 2>&1`, review of K1b, R3-F1).
    let db = fixture_db("blastdbcmd/db/m/pmg");
    let words: Vec<OsString> = ["-db", db.as_str(), "-ipg_batch", "-", "-outfmt", "%a %g"]
        .iter()
        .map(OsString::from)
        .collect();
    let merged = Merged(Default::default());
    let status = APP.run_with(
        &words,
        &mut &b"1001 21\n1002 99\n1003 21\n"[..],
        &mut merged.clone(),
        &mut merged.clone(),
    );
    assert_eq!(status, 1);
    assert_eq!(
        String::from_utf8(merged.0.borrow().clone()).unwrap(),
        "XP_1001.1 1001\nError: [blastdbcmd] Invalid filtering algorithm ID: 99\nError: \
             [blastdbcmd] Skipped IPG : 1002\nXP_1003.1 1003\n"
    );
}

// NCBI 2.17.0 writing `-metadata` to a full standard output (line RG KC-11b-1): a document
// that its serializer holds whole fails at the flush of `json_out->Flush()`, which `CATCH_ALL`
// reports, exit status 6. On a terminal `crate::cli::NcbiBuffer` writes each line, so the
// serializer's write of the document fails first and its destructor posts that, exit status 0:
// the model's result (no NCBI run had a terminal whose writes fail), which LOSAT ends with its
// text of a failed write and exit status 6 (line RG's RGCUT-1, Owner 2026-12-04 Q-RGCUT=A). The
// `-out` file and the documents longer than the buffers are
// `tests/blastdbcmd_metadata_failures.rs`.
#[test]
fn a_failed_write_of_the_metadata_is_ncbi_s_report() {
    let db = fixture_db("dustmasker/db/basic");
    let words = ["-db", db.as_str(), "-metadata"];
    let mut written = Vec::new();
    assert_eq!(run_on(&words, "", &mut written), (0, String::new()));
    assert!(written.ends_with(b"}\n"));
    let expected = if std::io::IsTerminal::is_terminal(&std::io::stdout()) {
        let at = written.len() - 1;
        (
            6,
            // NCBI's text in LOSAT's words (`crate::wording::losat_text`), then LOSAT's end.
            crate::wording::losat_text(&format!(
                "Error: (802.5) [blastdbcmd] CObjectOStream: error at byte {at}: stack is empty: \
                 write fault\n"
            ))
            .into_owned()
                + "BLAST failed to write output\n",
        )
    } else {
        (
            6,
            // NCBI's `COStreamBuffer::Flush: failed` in LOSAT's words (`wording::INTERNAL_NAMES`).
            "BLAST failed to write output: Output buffer: flush failed\n".to_string(),
        )
    };
    assert_eq!(run_on(&words, "", &mut FullDisk), expected);
    // A closed pipe, where SIGPIPE ends NCBI's program outside Windows, ends LOSAT's with its
    // text of a failed write and exit status 6 (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10,
    // the Owner's answer 「Q-RGT-PIPE=A」 of 2026-12-04).
    if !cfg!(windows) {
        assert_eq!(
            run_on(&words, "", &mut ClosedPipe),
            (6, "BLAST failed to write output\n".to_string())
        );
    }
}

/// A `-out` that LOSAT Web does not write is refused in the other programs' words (windowmasker,
/// makeprofiledb), not as a database (`output_refusal`, `OutputFile::Refused`).
#[test]
fn a_refused_output_reads_as_the_other_programs_refusal() {
    let reason = "an output file 'x' that is the standard error, a device or a file of procfs \
                  (LOSAT Web writes no such file)";
    assert_eq!(
        output_refusal(reason),
        "an output file 'x' that is the standard error, a device or a file of procfs (LOSAT Web \
         writes no such file) is not supported by LOSAT's BLASTDBCMD"
    );
    assert_eq!(
        output_refusal(reason),
        crate::seqmasks_io::run::unsupported(reason, PROGRAM)
    );
}
