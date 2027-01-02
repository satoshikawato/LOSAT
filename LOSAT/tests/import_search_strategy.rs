//! `-import_search_strategy FILE` of blastn, blastp, blastx, tblastn and tblastx (line RG, item
//! F2-2) against the bytes that NCBI BLAST+ 2.17.0 `-num_threads 1` writes: the standard output,
//! the standard error and the exit status of each row of
//! `tests/fixtures/strategy/import/import_cases.tsv` (its header says what the columns mean; the
//! strategy files are NCBI's own exports, `ss/`, and each output is stored once, `bytes/`). The rows are the RG-F2 probes of these programs
//! whose LOSAT result equals NCBI's: imports with `-db` and `-subject` strategies, the command
//! line's overrides (`-query`, `-db`, `-subject`, the formatting options), the warnings of the
//! options a strategy ignores, the strategies' query ranges and filters, the archive (outfmt 11)
//! of an imported run, the reader's errors, another program's strategy with options of the
//! command line (`C.*.from.*`), the parameters that the setters take (`S1.*`: best hits, database
//! masks, the repeat filter, the MegaBLAST index), the command line's index and database mask
//! over a strategy's (`B.*`), and the formatting options that a strategy's hit list size above
//! 500 leaves unread in the pairwise formats (`Y.*`), and the values of hand-edited strategies
//! outside the command line's ranges (`S3.*`: a negative window, the HSP filtering check, the
//! audit of the setters of F2's fix 3). The SAM documents (`-outfmt 17`) of a TBLASTX strategy that
//! blastn runs are compared without the CL tag of their `@PG` line, which holds the program's
//! own command line (NCBI's is removed from the frozen bytes, `F/f2/tools/freeze_b3.py`).
//! The rows of a strategy with a query range (`I.*.qloc.alone`, `.f5`, `.f11`) hold NCBI's run with
//! that range as `-query_loc` beside the strategy (a note in the table says why).
//! A row with `{out}` (`O.*.out*`) writes its report to a file of `-out` and compares that file:
//! whether an error leaves it, and what it holds. A row with `{log}` (`E.*.log`) writes the run's
//! messages to a file of `-logfile` and compares that file in place of the standard error, which
//! stays empty.
//!
//! A strategy's subjects are searched once whatever `-num_threads` says (Owner 2026-11-20 F2-Q1
//! "Q1=C"; NCBI prints every alignment once per thread or aborts): the runs at 2, 4 and 8 threads
//! write the frozen `-num_threads 1` bytes.

use crate::support::reports::{in_losat_words, without_sam_cl};
use crate::support::{crate_dir, losat, makeblastdb, scratch};
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

fn fixtures() -> PathBuf {
    crate_dir().join("tests/fixtures/strategy/import")
}

struct Case {
    name: String,
    program: String,
    args: Vec<String>,
    rc: i32,
    out: String,
    err: String,
}

fn cases() -> Vec<Case> {
    let table =
        std::fs::read_to_string(fixtures().join("import_cases.tsv")).expect("import_cases.tsv");
    table
        .lines()
        .filter(|line| !(line.starts_with('#') || line.starts_with("name\t") || line.is_empty()))
        .map(|line| {
            let cells: Vec<&str> = line.split('\t').collect();
            assert_eq!(cells.len(), 6, "import_cases.tsv row: {line}");
            Case {
                name: cells[0].to_string(),
                program: cells[1].to_string(),
                args: cells[2]
                    .split(' ')
                    .map(|arg| arg.replace("%20", " "))
                    .collect(),
                rc: cells[3].parse().expect("rc"),
                out: cells[4].to_string(),
                err: cells[5].to_string(),
            }
        })
        .collect()
}

/// NCBI's bytes of the file `name` of `bytes/` (`-`: none; `absent`: a row with `{out}` whose run
/// makes no file) in LOSAT's words.
fn frozen(name: &str) -> Vec<u8> {
    if matches!(name, "-" | "absent") {
        return Vec::new();
    }
    in_losat_words(&fixtures().join("bytes").join(name))
}

/// One run of the case from `LOSAT/`; standard input is empty. `files` is the directory of the
/// files of `-out` and `-logfile` of a row that names one.
fn run(case: &Case, threads: Option<&str>, files: Option<&Path>) -> Output {
    command(case, threads, files).output().expect("run losat")
}

/// The file of `-out` of a row that names it (`{out}`), in the directory `files`.
fn out_file(case: &Case, files: Option<&Path>) -> Option<PathBuf> {
    row_file(case, files, "{out}", "out")
}

/// The file of `-logfile` of a row that names it (`{log}`), in the directory `files`.
fn log_file(case: &Case, files: Option<&Path>) -> Option<PathBuf> {
    row_file(case, files, "{log}", "log")
}

/// The file that the word `word` of a row stands for, named with `kind`.
fn row_file(case: &Case, files: Option<&Path>, word: &str, kind: &str) -> Option<PathBuf> {
    case.args.iter().any(|arg| arg == word).then(|| {
        let name = format!("losat_import_{}.{kind}", case.name);
        files.expect("a directory for the row's file").join(name)
    })
}

/// The command of [`run`].
fn command(case: &Case, threads: Option<&str>, files: Option<&Path>) -> Command {
    let ss = fixtures().join("ss");
    let ss = ss.to_str().expect("UTF-8 path");
    let mut command = losat();
    command
        .current_dir(crate_dir())
        .arg(&case.program)
        .args(case.args.iter().map(|arg| match arg.as_str() {
            "{out}" => out_file(case, files).expect("the file of {out}").into(),
            "{log}" => log_file(case, files).expect("the file of {log}").into(),
            _ => std::ffi::OsString::from(arg.replace("{ss}", ss)),
        }))
        .stdin(Stdio::null());
    if let Some(threads) = threads {
        command.args(["-num_threads", threads]);
    }
    command
}

fn check(case: &Case, threads: Option<&str>) {
    let files = scratch("losat_import_row");
    let mut output = run(case, threads, Some(&files));
    if let Some(path) = out_file(case, Some(&files)) {
        assert!(output.stdout.is_empty(), "{}: standard output", case.name);
        let written = std::fs::read(&path).ok();
        assert_eq!(
            written.is_some(),
            case.out != "absent",
            "{}: whether the file of -out exists",
            case.name
        );
        output.stdout = written.unwrap_or_default();
    }
    if let Some(path) = log_file(case, Some(&files)) {
        assert!(output.stderr.is_empty(), "{}: standard error", case.name);
        output.stderr = std::fs::read(&path).expect("the file of -logfile");
    }
    let sam = case
        .args
        .iter()
        .position(|arg| arg == "-outfmt")
        .and_then(|at| case.args.get(at + 1))
        .is_some_and(|format| format.starts_with("17"));
    if sam {
        output.stdout = without_sam_cl(&output.stdout);
    }
    let label = format!("{} threads {threads:?}", case.name);
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert_eq!(
        output.status.code(),
        Some(case.rc),
        "{label}: exit status; stderr: {stderr}"
    );
    let want_out = frozen(&case.out);
    assert!(
        output.stdout == want_out,
        "{label}: stdout differs ({} bytes, NCBI wrote {}): {}",
        output.stdout.len(),
        want_out.len(),
        crate::outfmt11_blastx::first_difference(&output.stdout, &want_out)
    );
    let stderr = stderr.replace(fixtures().join("ss").to_str().unwrap(), "{SS}");
    assert_eq!(
        stderr,
        String::from_utf8_lossy(&frozen(&case.err)),
        "{label}: stderr"
    );
}

#[test]
fn imports_equal_ncbis() {
    let cases = cases();
    assert!(cases.len() >= 100, "import_cases.tsv rows");
    let failed: Vec<&str> = cases
        .iter()
        .filter(|case| std::panic::catch_unwind(|| check(case, None)).is_err())
        .map(|case| case.name.as_str())
        .collect();
    assert!(failed.is_empty(), "rows that differ: {failed:?}");
}

/// F2-Q1 (Owner 2026-11-20 "Q1=C"): with the strategy's subjects, `-num_threads` 2, 4 and 8
/// write NCBI's `-num_threads 1` bytes in each program (NCBI prints each alignment once per
/// thread, or aborts), also where the subjects have ids of their own (`sub_ids`) and where blastn
/// runs a TBLASTX strategy.
#[test]
fn a_strategys_subjects_are_searched_once_at_any_thread_count() {
    let cases = cases();
    let names = ["blastn", "blastp", "blastx", "tblastn", "tblastx"]
        .map(|program| ["sub", "sub_ids"].map(|stem| format!("I.{program}.{stem}.alone")));
    for name in names
        .iter()
        .flatten()
        .map(String::as_str)
        .chain(["C.blastn.from.tblastx.sub"])
    {
        let case = cases
            .iter()
            .find(|case| case.name == name)
            .unwrap_or_else(|| panic!("row {name}"));
        for threads in ["2", "4", "8"] {
            check(case, Some(threads));
        }
    }
}

/// A strategy's subject named like the run's query in other letter case (`query_1`, which NCBI's
/// scope takes for the query's id `Query_1` too) is listed as itself, as one named `Query_1` is (the
/// rows `I.<program>.sub_query_id.*`, `PD-LOSAT-NCBI-DEFECTS.d/2767.md`).
#[test]
fn a_strategys_subject_named_like_the_query_in_other_case_is_listed_as_itself() {
    let files = scratch("losat_import_query_case");
    for program in ["blastn", "blastp", "blastx", "tblastn", "tblastx"] {
        let mut case = cases()
            .into_iter()
            .find(|case| case.name == format!("I.{program}.sub_query_id.alone"))
            .expect("the row");
        let strategy = fixtures().join(format!("ss/{program}.sub_query_id.ss"));
        let text = std::fs::read_to_string(strategy).expect("the strategy");
        let (head, subjects) = text.split_at(text.find("subject sequences").expect("subjects"));
        assert_eq!(
            subjects.matches("Query_1").count(),
            2,
            "the id and the line"
        );
        let edited = files.join(format!("{program}.ss"));
        let subjects = subjects.replace("Query_1", "query_1");
        std::fs::write(&edited, format!("{head}{subjects}")).expect("the edited strategy");
        let named = format!("{{ss}}/{program}.sub_query_id.ss");
        for arg in case.args.iter_mut().filter(|arg| **arg == named) {
            *arg = edited.to_str().expect("UTF-8 path").to_string();
        }
        let output = run(&case, None, None);
        assert_eq!(
            output.status.code(),
            Some(0),
            "{program}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let expected = String::from_utf8(frozen(&case.out)).expect("UTF-8");
        assert!(
            expected.contains("\n>Query_1 subject"),
            "{program}: {expected}"
        );
        assert_eq!(
            String::from_utf8_lossy(&output.stdout),
            expected.replace("Query_1", "query_1"),
            "{program}"
        );
    }
}

/// Two subjects of a strategy whose ids match without being the same (`gb|X|` and `gb|X.1|`), one
/// after the other in the hit list, are two hits, with and without `-parse_deflines`
/// (`PD-LOSAT-NCBI-DEFECTS.d/2767.md`): the reports are those of the same strategy with an id that
/// matches no other, put back.
#[test]
fn a_strategys_subjects_of_matching_ids_are_two_hits() {
    let files = scratch("losat_import_matching_ids");
    for (program, next) in [
        ("blastn", "AB000002"),
        ("blastp", "AB000002"),
        ("blastx", "AB000002"),
        ("tblastn", "AB000001"),
        ("tblastx", "AB000001"),
    ] {
        let strategy = fixtures().join(format!("ss/{program}.sub_ids.ss"));
        let text = std::fs::read_to_string(strategy).expect("the strategy");
        assert_eq!(text.matches("local str \"s1\"").count(), 1, "{program}");
        // A hit of a record with a GI has the GI as its id, which matches no accession.
        assert_eq!(text.matches("gi 12,").count(), 1, "{program}");
        let text = text.replace("gi 12,", "");
        for (option, outfmt) in [("", "0"), ("", "5"), (" -parse_deflines", "0")] {
            let report = |accession: &str| {
                let edited = files.join(format!("{program}.{accession}.ss"));
                let id = format!("genbank {{ accession \"{accession}\" }}");
                std::fs::write(&edited, text.replace("local str \"s1\"", &id))
                    .expect("the edited strategy");
                let edited = edited.to_str().expect("UTF-8 path");
                let args = format!("-import_search_strategy {edited} -outfmt {outfmt}{option}");
                let case = Case {
                    name: format!("{program}.{accession}"),
                    program: program.to_string(),
                    args: args.split(' ').map(str::to_string).collect(),
                    rc: 0,
                    out: "-".to_string(),
                    err: "-".to_string(),
                };
                let output = run(&case, None, None);
                let error = String::from_utf8_lossy(&output.stderr);
                assert_eq!(output.status.code(), Some(0), "{args}: {error}");
                String::from_utf8(output.stdout).expect("UTF-8")
            };
            let (matching, distinct) = (report(next), report("AB000009"));
            let named = match outfmt {
                "0" => "\n>AB000009 subject alpha",
                _ => "<Hit_accession>AB000009</Hit_accession>",
            };
            assert!(distinct.contains(named), "{program} {outfmt}: {distinct}");
            assert_eq!(
                matching,
                distinct.replace("AB000009", next),
                "{program} -outfmt {outfmt}{option}"
            );
        }
    }
}

/// The archive of a run whose strategy's subject is named like the query (the rows
/// `I.<program>.sub_query_id.f11`) holds the record of each, and `blast_formatter` writes the
/// search's table of it, with the subject's ids, title, length and identity
/// (`PD-LOSAT-NCBI-DEFECTS.d/2577.md`, `2767.md`): LOSAT Web makes its formats from that archive.
#[test]
fn the_archive_of_a_strategys_subject_named_like_the_query_shows_the_subject() {
    let files = scratch("losat_import_query_archive");
    let cases = cases();
    let mut failed = Vec::new();
    for program in ["blastn", "blastp", "blastx", "tblastn", "tblastx"] {
        let row = |kind: &str| {
            let name = format!("I.{program}.sub_query_id.{kind}");
            cases.iter().find(|case| case.name == name).expect("a row")
        };
        let archive = files.join(format!("{program}.asn"));
        std::fs::write(&archive, frozen(&row("f11").out)).expect("the archive");
        let case = row("f6ids");
        // After `-import_search_strategy FILE`.
        let output = losat()
            .arg("blast_formatter")
            .arg("-archive")
            .arg(&archive)
            .args(&case.args[2..])
            .stdin(Stdio::null())
            .output()
            .expect("run losat");
        let stderr = String::from_utf8_lossy(&output.stderr);
        let want = frozen(&case.out);
        if output.status.code() != Some(0) || output.stdout != want {
            let at = crate::outfmt11_blastx::first_difference(&output.stdout, &want);
            failed.push(format!("{}: {:?} {stderr} {at}", case.name, output.status));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// F2 fix 3 (R3-B2): the values of a hand-edited strategy outside the command line's ranges that
/// LOSAT does not run where NCBI crashes (a genetic code without a table, composition-based
/// statistics 4, a greedy extension with dynamic programming's traceback) or runs a search that
/// LOSAT does not have (a word size of 1, unified P-values in TBLASTN, composition mode -1, the
/// refusals of the command line's values): LOSAT's refusal in its words, exit status 1, never a
/// panic (`docs/manual/src/refusals.md`). Refusals checked where the search starts (BLASTP
/// `-word_size 1`, BLASTP/TBLASTN infinite `-evalue`) follow NCBI's outfmt 0 prolog written before
/// the first query batch (T4b-f, `I.blastp.db.alone` / `I.tblastn.db.alone`). The strategies are
/// those of the audit, `ss/s3a.*`.
#[test]
fn a_strategy_value_that_losat_does_not_run_is_refused_in_losat_words() {
    let bp_prolog = Some("39de21324836dfef");
    let tn_prolog = Some("19f948e973ed7555");
    let refusals: &[(&str, &str, &str, Option<&str>)] = &[
        ("blastx", "blastx_QueryGeneticCode_0", "a search strategy with this query genetic code is not supported by LOSAT's BLASTX", None),
        ("blastx", "blastx_QueryGeneticCode_7", "a search strategy with this query genetic code is not supported by LOSAT's BLASTX", None),
        ("blastx", "blastx_QueryGeneticCode_256", "a search strategy with this query genetic code is not supported by LOSAT's BLASTX", None),
        ("tblastn", "tblastn_DbGeneticCode_0", "a search strategy with this database genetic code is not supported by LOSAT's TBLASTN", None),
        ("tblastn", "tblastn_DbGeneticCode_7", "a search strategy with this database genetic code is not supported by LOSAT's TBLASTN", None),
        ("tblastn", "tblastn_DbGeneticCode_-1", "a search strategy with this database genetic code is not supported by LOSAT's TBLASTN", None),
        ("tblastx", "tblastx_QueryGeneticCode_7", "a search strategy with this query genetic code is not supported by LOSAT's TBLASTX", None),
        ("tblastx", "tblastx_QueryGeneticCode_-1", "a search strategy with this query genetic code is not supported by LOSAT's TBLASTX", None),
        ("tblastx", "tblastx_DbGeneticCode_7", "a search strategy with this database genetic code is not supported by LOSAT's TBLASTX", None),
        ("blastp", "blastp_CompositionBasedStats_4", "a search strategy with composition-based statistics 4 (unified P 0) is not supported by LOSAT's BLASTP", None),
        ("blastp", "blastp_CompositionBasedStats_neg1", "a search strategy with composition-based statistics -1 (unified P 0) is not supported by LOSAT's BLASTP", None),
        ("tblastn", "tblastn_CompositionBasedStats_4", "a search strategy with composition-based statistics 4 (unified P 0) is not supported by LOSAT's TBLASTN", None),
        ("tblastn", "tblastn_UnifiedP_2", "a search strategy with composition-based statistics 2 (unified P 2) is not supported by LOSAT's TBLASTN", None),
        ("blastp", "blastp_WordSize_1", "-word_size 1 (the lookup table) is not supported by LOSAT's BLASTP", bp_prolog),
        ("blastx", "blastx_WordSize_1", "-word_size 1 (the lookup table) is not supported by LOSAT's BLASTX", None),
        ("tblastn", "tblastn_WordSize_1", "the matrix BLOSUM62 with word size 1 is not supported by LOSAT's TBLASTN", None),
        ("blastn", "blastn_GapExtnAlgorithm_0_1", "a search strategy with this pair of gapped extension algorithms is not supported by LOSAT's BLASTN", None),
        ("blastn", "blastn_MatchReward_0", "is not supported by LOSAT's BLASTN", None),
        ("blastp", "blastp_EvalueThreshold_inf", "is not supported by LOSAT's BLASTP", bp_prolog),
        ("tblastn", "tblastn_EvalueThreshold_inf", "is not supported by LOSAT's TBLASTN", tn_prolog),
        ("blastx", "blastx_EvalueThreshold_inf", "is not supported by LOSAT's BLASTX", None),
    ];
    let mut failed = Vec::new();
    for (program, strategy, words, expected_prolog) in refusals {
        let case = Case {
            name: format!("refusal {program} {strategy}"),
            program: program.to_string(),
            args: vec![
                "-import_search_strategy".to_string(),
                format!("{{ss}}/s3a.{strategy}.ss"),
            ],
            rc: 1,
            out: "-".to_string(),
            err: "-".to_string(),
        };
        let output = run(&case, None, None);
        let stderr = String::from_utf8_lossy(&output.stderr);
        let expected_stdout = match expected_prolog {
            Some(name) => {
                // The prolog: the bytes of NCBI's run before its first query's report.
                let bytes = frozen(name);
                let end = bytes
                    .windows(8)
                    .position(|window| window == b"\n\nQuery=")
                    .expect("the first query's report");
                bytes[..end].to_vec()
            }
            None => Vec::new(),
        };
        if output.status.code() != Some(1)
            || !stderr.contains(words)
            || output.stdout != expected_stdout
        {
            failed.push(format!(
                "{}: exit {:?}, stdout_len {} (expected {}), stderr {stderr:?}",
                case.name,
                output.status.code(),
                output.stdout.len(),
                expected_stdout.len(),
            ));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// Line RG-F item F2f: where a program runs another program's strategy, LOSAT's refusal of a row
/// that NCBI BLAST+ 2.17.0 stops at with its null pointer exception (`sacc` of a subject whose
/// title NCBI makes a `Subject_` id from: `report::tabular::RowStop`) names the running
/// application, as NCBI's warnings before it do (`[blastn]`: NCBI's standard error up to
/// its exception, frozen in `bytes/`). The pairs reach the callers of three engines: TBLASTX's
/// under blastn and blastx, BLASTN's and BLASTX's under tblastx. NCBI writes the row's first field
/// (`nq1\t`) and exits 255; LOSAT writes the same bytes, then refuses the row and exits 1
/// (`report::tabular::row_stop_end`).
#[test]
fn a_refusal_of_another_programs_strategy_names_the_running_application() {
    let pairs = [
        (
            "blastn",
            "tblastx.db.ss",
            "lone.fna",
            "c4e6b2aa79f91175",
            "BLASTN",
        ),
        (
            "blastx",
            "tblastx.db.ss",
            "lone.fna",
            "856c01cfcde931db",
            "BLASTX",
        ),
        (
            "tblastx",
            "blastn.db.ss",
            "lone.fna",
            "205753664ce9e28d",
            "TBLASTX",
        ),
        (
            "tblastx",
            "blastx.db.ss",
            "lone.faa",
            "205753664ce9e28d",
            "TBLASTX",
        ),
    ];
    let mut failed = Vec::new();
    for (program, strategy, subject, warnings, app) in pairs {
        let case = Case {
            name: format!("{program} running {strategy}"),
            program: program.to_string(),
            args: [
                "-import_search_strategy",
                &format!("{{ss}}/{strategy}"),
                "-query",
                "tests/db_search/t7/nq.fna",
                "-subject",
                &format!("tests/db_search/t7/{subject}"),
                "-outfmt",
                "6 qseqid sacc sscinames",
            ]
            .map(str::to_string)
            .to_vec(),
            rc: 1,
            out: "-".to_string(),
            err: warnings.to_string(),
        };
        let output = run(&case, None, None);
        let stderr = String::from_utf8_lossy(&output.stderr);
        let want = String::from_utf8(frozen(&case.err)).expect("UTF-8 warnings");
        let refusal = stderr.strip_prefix(want.as_str());
        let named = refusal.is_some_and(|line| {
            line.starts_with("Error: subject record 1 (Subject_9) has a title")
                && line.ends_with(&format!("which is not supported by LOSAT's {app}\n"))
                && line.matches('\n').count() == 1
        });
        if output.status.code() != Some(case.rc) || output.stdout != b"nq1\t" || !named {
            failed.push(format!(
                "{}: exit {:?}, stdout {} bytes, stderr {stderr:?}",
                case.name,
                output.status.code(),
                output.stdout.len()
            ));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// Line RG-F item F2f (review1 N5): LOSAT's other refusals of a run of another program's strategy
/// name the running application too, never the engine that runs the search. The strategy's values
/// that LOSAT does not run (the setters of the import, `ss/s3a.*`) and an environment that LOSAT
/// does not reproduce (`BL2SEQ_LEGACY` with `-subject`, the engines' `check_search_environment`)
/// are refused in each engine that another application reaches: TBLASTX's under blastn and blastx,
/// BLASTN's and BLASTX's under tblastx. NCBI never writes these texts; LOSAT exits 1 with nothing
/// on standard output. Review 2 S2: the BLASTX engine's refusals of `-ungapped -window_size 0`'s
/// alignments of length 0, which name the program at their start (`Error: BLASTX -ungapped ...`),
/// name the running application too: tblastx running the strategies that NCBI's blastx exported
/// for the rows `db.x2g.bx.f1144.subj.6` (`-subject`, an alignment at the subject's first letter),
/// `db.x2g.bx.s1d.subj.6i` (every alignment of a subject of length 0; in the archive too) and
/// `db.x2g.bx.of.p0127.nd0.1` (`-outfmt 1`, the query-anchored merge), with blastx's own runs of
/// them as the control, which keep `BLASTX`.
#[test]
fn other_refusals_of_another_programs_strategy_name_the_running_application() {
    const BL2SEQ: &str = "the environment variable BL2SEQ_LEGACY, which makes NCBI BLAST+ search each subject on its own and write its legacy bl2seq report, is not supported by LOSAT's";
    const QUERY_CODE: &str =
        "a search strategy with this query genetic code is not supported by LOSAT's";
    let runs: &[(&str, &str, Option<&str>, &str, &str)] = &[
        ("blastn", "s3a.tblastx_QueryGeneticCode_7", None, QUERY_CODE, "TBLASTX"),
        ("blastx", "s3a.tblastx_QueryGeneticCode_7", None, QUERY_CODE, "TBLASTX"),
        ("blastn", "s3a.tblastx_DbGeneticCode_7", None, "a search strategy with this database genetic code is not supported by LOSAT's", "TBLASTX"),
        ("tblastx", "s3a.blastx_QueryGeneticCode_7", None, QUERY_CODE, "BLASTX"),
        ("tblastx", "s3a.blastx_WordSize_1", None, "-word_size 1 (the lookup table) is not supported by LOSAT's", "BLASTX"),
        ("tblastx", "s3a.blastx_EvalueThreshold_inf", None, "is not supported by LOSAT's", "BLASTX"),
        ("tblastx", "s3a.blastn_GapExtnAlgorithm_0_1", None, "a search strategy with this pair of gapped extension algorithms is not supported by LOSAT's", "BLASTN"),
        ("tblastx", "s3a.blastn_MatchReward_0", None, "is not supported by LOSAT's", "BLASTN"),
        ("blastn", "tblastx.db", Some("lone.fna"), BL2SEQ, "TBLASTX"),
        ("blastx", "tblastx.db", Some("lone.fna"), BL2SEQ, "TBLASTX"),
        ("tblastx", "blastn.db", Some("lone.fna"), BL2SEQ, "BLASTN"),
        ("tblastx", "blastx.db", Some("lone.faa"), BL2SEQ, "BLASTX"),
    ];
    let mut failed = Vec::new();
    for (program, strategy, subject, words, engine) in runs {
        let mut args = vec![
            "-import_search_strategy".to_string(),
            format!("{{ss}}/{strategy}.ss"),
        ];
        if let Some(subject) = subject {
            args.extend(
                [
                    "-query",
                    "tests/db_search/t7/nq.fna",
                    "-subject",
                    &format!("tests/db_search/t7/{subject}"),
                ]
                .map(str::to_string),
            );
        }
        let case = Case {
            name: format!("{program} running {strategy}"),
            program: program.to_string(),
            args,
            rc: 1,
            out: "-".to_string(),
            err: "-".to_string(),
        };
        let mut command = command(&case, None, None);
        if subject.is_some() {
            command.env("BL2SEQ_LEGACY", "1");
        }
        let output = command.output().expect("run losat");
        let stderr = String::from_utf8_lossy(&output.stderr);
        let app = program.to_ascii_uppercase();
        // The refusal names the running application, at the line's end or before more words
        // (`...; reward 0 needs penalty 0`).
        let named = stderr.lines().any(|line| {
            line.split_once(&format!("{words} {app}"))
                .is_some_and(|(_, after)| !after.starts_with(|c: char| c.is_alphanumeric()))
        });
        if output.status.code() != Some(case.rc)
            || !output.stdout.is_empty()
            || !named
            || stderr.contains(&format!("LOSAT's {engine}"))
        {
            failed.push(format!(
                "{}: exit {:?}, stdout {} bytes, stderr {stderr:?}",
                case.name,
                output.status.code(),
                output.stdout.len()
            ));
        }
    }
    let x2g: &[(&str, &[&str], &str)] = &[
        (
            "x2g.blastx_f1144",
            &["-outfmt", "6"],
            "-ungapped -window_size 0 with -subject: a one-hit ungapped alignment of length 0 at the first letter",
        ),
        (
            "x2g.blastx_s1d",
            &["-outfmt", "6 qseqid sseqid"],
            "-ungapped -window_size 0 with -subject: a subject among the hits to report whose every one-hit ungapped alignment has length 0",
        ),
        (
            "x2g.blastx_s1d",
            &["-outfmt", "11"],
            "-ungapped -window_size 0 with -subject: a subject among the hits to report whose every one-hit ungapped alignment has length 0",
        ),
        (
            "x2g.blastx_p0127.db",
            &["-outfmt", "1", "-num_descriptions", "0"],
            "-ungapped -window_size 0 with -outfmt 1 to 4: a one-hit ungapped alignment of length 0",
        ),
    ];
    for (strategy, more, words) in x2g {
        for (program, other) in [("tblastx", "BLASTX"), ("blastx", "TBLASTX")] {
            let mut args = vec![
                "-import_search_strategy".to_string(),
                format!("{{ss}}/{strategy}.ss"),
            ];
            args.extend(more.iter().map(|arg| arg.to_string()));
            let case = Case {
                name: format!("{program} running {strategy} {more:?}"),
                program: program.to_string(),
                args,
                rc: 1,
                out: "-".to_string(),
                err: "-".to_string(),
            };
            let output = run(&case, None, None);
            let stderr = String::from_utf8_lossy(&output.stderr);
            let app = program.to_ascii_uppercase();
            let refusal = |name: &str| format!("Error: {name} {words}");
            if output.status.code() != Some(case.rc)
                || !stderr.lines().any(|line| line.starts_with(&refusal(&app)))
                || stderr.contains(&refusal(other))
            {
                failed.push(format!(
                    "{}: exit {:?}, stderr {stderr:?}",
                    case.name,
                    output.status.code()
                ));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// Line RG-F item F2f (review 2 S1): NCBI's posts of the report stream where it fails, here an
/// archive (`-outfmt 11`) to `/dev/full` (the archive's close and the error archive after it,
/// `report::ostream`'s `[app]` prefix), carry the running application's prefix where it runs
/// another program's strategy, as `SetDiagPostPrefix` gives every post of the application:
/// blastn and tblastx, each running its own strategy and the other's, against NCBI BLAST+
/// 2.17.0's standard error (`bytes/`, probe of 2026-11-28; exit status 6, nothing on standard
/// output; a program's runs of the two strategies write the same bytes). Every byte is compared,
/// the `error at byte N` count too: the size of the error archive, which holds the `803.7` post of
/// the replaced title byte that NCBI saves into it when the archive's write throws (line RG-T5
/// item T8f, `report::archive::writer`; line RG-F item F2g).
#[cfg(target_os = "linux")]
#[test]
fn ncbis_posts_of_a_failed_report_name_the_running_application() {
    let mut failed = Vec::new();
    for (program, strategy, err) in [
        ("blastn", "tblastx.sub.ss", "75de90ce490a4f45"),
        ("blastn", "blastn.sub.ss", "75de90ce490a4f45"),
        ("tblastx", "blastn.sub.ss", "13763efe5c88a89a"),
        ("tblastx", "tblastx.sub.ss", "13763efe5c88a89a"),
    ] {
        let case = Case {
            name: format!("{program} running {strategy}"),
            program: program.to_string(),
            args: [
                "-import_search_strategy",
                &format!("{{ss}}/{strategy}"),
                "-query",
                "tests/db_search/t7/nq.fna",
                "-subject",
                "tests/db_search/t7/lone.fna",
                "-outfmt",
                "11",
                "-out",
                "/dev/full",
            ]
            .map(str::to_string)
            .to_vec(),
            rc: 6,
            out: "-".to_string(),
            err: err.to_string(),
        };
        let output = command(&case, None, None)
            .env_remove("LOSAT_BLASTX_WORKER_LOG")
            .output()
            .expect("run losat");
        let want = frozen(&case.err);
        // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
        assert!(
            String::from_utf8_lossy(&want).contains(&*losat::wording::losat_text(&format!(
                "[{program}] CObjectOStream: error at byte "
            )))
        );
        if output.status.code() != Some(case.rc)
            || !output.stdout.is_empty()
            || output.stderr != want
        {
            failed.push(format!(
                "{}: exit {:?}, stdout {} bytes, stderr {:?}",
                case.name,
                output.status.code(),
                output.stdout.len(),
                String::from_utf8_lossy(&output.stderr)
            ));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The strategy file `file` of `ss/` with the positions `start` and `end` (counted from 0, the last
/// letter's) for its `RequiredStart` and `RequiredEnd`, each left out where it is `None`.
fn with_query_range(file: &str, start: Option<i32>, end: Option<i32>) -> String {
    let text = std::fs::read_to_string(fixtures().join("ss").join(file)).expect("a strategy file");
    let (head, options) = text
        .rsplit_once("program-options {")
        .expect("the program options");
    let field = |name: &str, value: i32| {
        format!("{{\n        name \"{name}\",\n        value integer {value}\n      }}")
    };
    let (first, last) = (
        options.find("{\n        name \"RequiredStart\"").unwrap(),
        options.find("name \"RequiredEnd\"").unwrap(),
    );
    let last = last + options[last..].find('}').unwrap() + 1;
    let range: Vec<String> = [("RequiredStart", start), ("RequiredEnd", end)]
        .into_iter()
        .filter_map(|(name, value)| value.map(|value| field(name, value)))
        .collect();
    format!(
        "{head}program-options {{{}{}{}",
        &options[..first],
        range.join(",\n      "),
        &options[last..]
    )
}

/// A saved query range is searched as it was saved, from its first letter to its last
/// (`PD-LOSAT-NCBI-DEFECTS` exception #2626; NCBI leaves the last letter out, and searches the
/// whole query for a range of 1-2): the reports of a strategy with a range are those of the same
/// strategy with that range as `-query_loc`, whose bytes the rows `I.*.qloc.*` hold as NCBI's.
#[test]
fn a_saved_query_range_is_searched_to_its_last_letter() {
    let dir = scratch("losat_import_search_strategy_range");
    let strategy = dir.path().join("strategy.ss");
    let strategy = strategy.to_str().expect("UTF-8 path");
    let import = |file: &str, more: &[&str]| {
        let program = file.split('.').next().unwrap();
        let case = Case {
            name: "range".to_string(),
            program: program.to_string(),
            args: [&["-import_search_strategy", strategy][..], more]
                .concat()
                .iter()
                .map(|arg| arg.to_string())
                .collect(),
            rc: 0,
            out: "-".to_string(),
            err: "-".to_string(),
        };
        run(&case, None, None)
    };
    let write = |file: &str, start, end| {
        std::fs::write(strategy, with_query_range(file, start, end)).expect("write the strategy")
    };
    // The queries have 480 and 90 letters (blastn), 140 and 45 (blastp, tblastn). BLASTX and
    // TBLASTX get the first two ranges; the code is the same for all.
    for file in [
        "blastn.sub_qloc.ss",
        "blastp.qloc.ss",
        "tblastn.qloc.ss",
        "blastx.qloc.ss",
        "tblastx.qloc.ss",
    ] {
        let translated = file.starts_with("blastx") || file.starts_with("tblastx");
        let ranges = [
            (Some(9), Some(99), "10-100"),
            (None, Some(99), "1-100"),
            (Some(0), Some(1), "1-2"),
            (Some(9), Some(10), "10-11"),
            (Some(9), Some(479), "10-480"),
            (Some(9), Some(5999), "10-6000"),
            (Some(9), None, "10-480"),
        ];
        for &(start, end, query_loc) in &ranges[..if translated { 2 } else { ranges.len() }] {
            write(file, start, end);
            // `qlen`, the range's length, where the range has both ends.
            let table = (start.is_some() && end.is_some()).then_some("6 std qlen");
            for outfmt in ["0", "5"].into_iter().chain(table) {
                let own = import(file, &["-outfmt", outfmt]);
                let given = import(file, &["-outfmt", outfmt, "-query_loc", query_loc]);
                let context = format!("{file} {start:?} {end:?} -outfmt {outfmt}");
                assert_eq!(own.status.code(), Some(0), "{context}: {own:?}");
                assert_eq!(own, given, "{context}");
            }
        }
        // One letter or none: a run of `-query_loc 100-200` (101-200) whose first query has 100
        // letters saves 99 and 99 (100 and 99), and its longer queries were searched to 200.
        for (start, end) in [
            (Some(99), Some(99)),
            (Some(100), Some(99)),
            (Some(0), Some(0)),
            (None, Some(0)),
            (Some(49), Some(19)),
            (Some(9), Some(1)),
            (Some(9), Some(0)),
            (None, Some(-1)),
        ] {
            write(file, start, end);
            let own = import(file, &[]);
            assert_eq!(
                own.status.code(),
                Some(1),
                "{file} {start:?} {end:?}: {own:?}"
            );
            assert!(
                String::from_utf8_lossy(&own.stderr).contains(
                    "a search strategy whose saved query range has fewer than two letters"
                ),
                "{file} {start:?} {end:?}: {own:?}"
            );
        }
    }
}

/// PR #1640 review 4 (5.B1): BLASTN with a negative `WindowSize` on a database containing subjects
/// shorter than the word size (`dbA`: s1, ten 5-base subjects, s3; `dbB`: s1, s3). Each non-empty
/// short subject must still exit the carried diagonal table (moving its offset by length plus
/// window), blocking s3 in `dbA` (1 row) while `dbB` reports both s3 and s1 (2 rows), matching
/// NCBI BLAST+ 2.17.0.
#[test]
fn blastn_negative_window_short_subjects_in_database_match_ncbi() {
    let dir = scratch("losat_import_search_strategy_bn_short_subj");
    let ss = fixtures().join("ss/s4.blastn.short_subj.ss");
    let want_a = frozen(
        cases()
            .iter()
            .find(|c| c.name == "S4.blastn.short_subj_A")
            .expect("S4.blastn.short_subj_A")
            .out
            .as_str(),
    );
    let want_b = frozen(
        cases()
            .iter()
            .find(|c| c.name == "S4.blastn.short_subj_B")
            .expect("S4.blastn.short_subj_B")
            .out
            .as_str(),
    );
    assert_ne!(want_a, want_b, "A must block s3 while B reports s3 and s1");
    for (label, fasta, want) in [
        ("dbA", "short_subj_A.fna", &want_a),
        ("dbB", "short_subj_B.fna", &want_b),
    ] {
        let db = dir.path().join(label);
        let mk = losat()
            .current_dir(crate_dir())
            .args([
                "makeblastdb",
                "-in",
                &format!("tests/fixtures/strategy/import/in/{fasta}"),
                "-dbtype",
                "nucl",
                "-out",
                db.to_str().expect("utf8"),
            ])
            .stdin(Stdio::null())
            .output()
            .expect("makeblastdb");
        assert!(mk.status.success(), "{label} makeblastdb: {mk:?}");
        for threads in ["1", "4"] {
            let out = losat()
                .current_dir(crate_dir())
                .args([
                    "blastn",
                    "-import_search_strategy",
                    ss.to_str().expect("utf8"),
                    "-db",
                    db.to_str().expect("utf8"),
                    "-outfmt",
                    "6",
                    "-num_threads",
                    threads,
                ])
                .stdin(Stdio::null())
                .output()
                .expect("blastn");
            assert_eq!(out.status.code(), Some(0), "{label} t={threads}: {out:?}");
            assert_eq!(
                out.stdout, *want,
                "{label} t={threads}: stdout differs from NCBI 2.17.0"
            );
        }
    }
}

/// PR #1640 review 4 (5.S1): BLASTP with a negative `WindowSize` (-40) over a subject longer than
/// `MAX_DBSEQ_LEN` (5,000,500 residues, with motifs in chunk 0, across the 4,999,900..5,000,000
/// overlap, and in chunk 1, followed by a second subject `s2`) matches NCBI BLAST+ 2.17.0 bytes
/// for both `-subject` and `-db` at 1 and 4 threads.
#[test]
fn blastp_negative_window_searches_subject_over_5m_residues_as_ncbi() {
    let dir = scratch("losat_import_search_strategy_bp_long5m");
    let motif = b"MWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPCNLWICWIPKEMATPGWWNTDTLHMSEMGLWMHKYPKCMCVMVRPTDQSLRHWKIMHDANFEKLKIFHYMVGHGRTASEG";
    let mut seq = vec![b'A'; 5_000_500];
    for pos in [100usize, 4_999_880, 5_000_200] {
        seq[pos..pos + motif.len()].copy_from_slice(motif);
    }
    let fasta = dir.path().join("long5m.faa");
    {
        use std::io::Write;
        let mut f = std::fs::File::create(&fasta).expect("create long5m.faa");
        f.write_all(b">long1 5000500 aa\n").expect("write");
        f.write_all(&seq).expect("write");
        f.write_all(b"\n>s2 short after long\n").expect("write");
        f.write_all(motif).expect("write");
        f.write_all(b"\n").expect("write");
    }
    let db = dir.path().join("long5m");
    makeblastdb(&fasta, "prot", &db, &[]);

    // Frozen NCBI BLAST+ 2.17.0 `-num_threads 1` bytes (identical for `-subject` and `-db`).
    let want_out = concat!(
        "lcl|Query_1\tlong1\t100.000\t140\t0\t0\t1\t140\t101\t240\t3.92e-109\t338\n",
        "lcl|Query_1\tlong1\t100.000\t140\t0\t0\t1\t140\t4999881\t5000020\t3.92e-109\t338\n",
        "lcl|Query_1\tlong1\t100.000\t140\t0\t0\t1\t140\t5000201\t5000340\t3.92e-109\t338\n",
        "lcl|Query_1\ts2\t100.000\t140\t0\t0\t1\t140\t1\t140\t1.53e-104\t293\n",
    );
    let want_err = concat!(
        "Warning: [blastp] Overriding database/subject in saved strategy\n",
        "Warning: [blastp] mt_mode cannot be overridden when using a search strategy\n",
    );
    let ss = fixtures().join("ss/s3.blastp.window_neg40.ss");
    for (flag, target) in [
        ("-subject", fasta.to_str().expect("utf8")),
        ("-db", db.to_str().expect("utf8")),
    ] {
        for threads in ["1", "4"] {
            let out = losat()
                .current_dir(crate_dir())
                .args([
                    "blastp",
                    "-import_search_strategy",
                    ss.to_str().expect("utf8"),
                    flag,
                    target,
                    "-outfmt",
                    "6",
                    "-num_threads",
                    threads,
                ])
                .stdin(Stdio::null())
                .output()
                .expect("blastp");
            assert_eq!(out.status.code(), Some(0), "{flag} t={threads}: {out:?}");
            assert_eq!(
                String::from_utf8_lossy(&out.stdout),
                want_out,
                "{flag} t={threads} stdout"
            );
            assert_eq!(
                String::from_utf8_lossy(&out.stderr),
                want_err,
                "{flag} t={threads} stderr"
            );
        }
    }
}

/// PR #1640 R2 blocker: TBLASTN `-db_hard_mask 11` over a database containing an unmasked
/// 15,600,003-bp nucleotide sequence (translated frame > 5,000,000 residues, with a 140-aa query
/// encoded across frame +1's 4,999,900..5,000,000 chunk overlap) and a dust-masked record must
/// merge the long frame's chunks as NCBI BLAST+ 2.17.0 at 1 and 4 threads rather than refusing it
/// as an overlapping-mask merge.
#[test]
fn tblastn_db_hard_mask_merges_frame_over_5m_residues_as_ncbi() {
    // MT19937 seeded with 1640 matching Python's choice over ACGT.
    struct Mt19937 {
        mt: [u32; 624],
        idx: usize,
    }
    impl Mt19937 {
        fn seed(key: u32) -> Self {
            let mut mt = [0u32; 624];
            mt[0] = 19_650_218;
            for mti in 1..624 {
                mt[mti] = 1_812_433_253u32
                    .wrapping_mul(mt[mti - 1] ^ (mt[mti - 1] >> 30))
                    .wrapping_add(mti as u32);
            }
            let (mut i, mut j) = (1usize, 0usize);
            for _ in 0..624 {
                mt[i] = (mt[i] ^ ((mt[i - 1] ^ (mt[i - 1] >> 30)).wrapping_mul(1_664_525)))
                    .wrapping_add(key)
                    .wrapping_add(j as u32);
                i += 1;
                j += 1;
                if i >= 624 {
                    mt[0] = mt[623];
                    i = 1;
                }
                if j >= 1 {
                    j = 0;
                }
            }
            for _ in 0..623 {
                mt[i] = (mt[i] ^ ((mt[i - 1] ^ (mt[i - 1] >> 30)).wrapping_mul(1_566_083_941)))
                    .wrapping_sub(i as u32);
                i += 1;
                if i >= 624 {
                    mt[0] = mt[623];
                    i = 1;
                }
            }
            mt[0] = 0x8000_0000;
            Self { mt, idx: 624 }
        }

        fn next_u32(&mut self) -> u32 {
            if self.idx >= 624 {
                for kk in 0..624 {
                    let y = (self.mt[kk] & 0x8000_0000) | (self.mt[(kk + 1) % 624] & 0x7fff_ffff);
                    let mag = if (y & 1) != 0 { 0x9908_b0df } else { 0 };
                    self.mt[kk] = self.mt[(kk + 397) % 624] ^ (y >> 1) ^ mag;
                }
                self.idx = 0;
            }
            let mut y = self.mt[self.idx];
            self.idx += 1;
            y ^= y >> 11;
            y ^= (y << 7) & 0x9d2c_5680;
            y ^= (y << 15) & 0xefc6_0000;
            y ^= y >> 18;
            y
        }

        fn next_base(&mut self) -> u8 {
            loop {
                let v = (self.next_u32() >> 29) as usize;
                if v < 4 {
                    return b"ACGT"[v];
                }
            }
        }
    }

    let motif = "MWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPCNLWICWIPKEMATPGWWNTDTLHMSEMGLWMHKYPKCMCVMVRPTDQSLRHWKIMHDANFEKLKIFHYMVGHGRTASEG";
    let codon = |aa: u8| -> &'static [u8; 3] {
        match aa {
            b'A' => b"GCT",
            b'R' => b"CGT",
            b'N' => b"AAT",
            b'D' => b"GAT",
            b'C' => b"TGT",
            b'Q' => b"CAA",
            b'E' => b"GAA",
            b'G' => b"GGT",
            b'H' => b"CAT",
            b'I' => b"ATT",
            b'L' => b"CTG",
            b'K' => b"AAA",
            b'M' => b"ATG",
            b'F' => b"TTT",
            b'P' => b"CCT",
            b'S' => b"TCT",
            b'T' => b"ACT",
            b'W' => b"TGG",
            b'Y' => b"TAT",
            b'V' => b"GTT",
            _ => unreachable!("unexpected amino acid"),
        }
    };

    let dir = scratch("losat_import_search_strategy_tbn_hard_long5m");
    let mut rng = Mt19937::seed(1640);
    let mut seq: Vec<u8> = (0..15_600_003).map(|_| rng.next_base()).collect();
    let mut nt = Vec::with_capacity(motif.len() * 3);
    for &aa in motif.as_bytes() {
        nt.extend_from_slice(codon(aa));
    }
    let pos = 4_999_880 * 3;
    seq[pos..pos + nt.len()].copy_from_slice(&nt);

    let mut lc = Vec::with_capacity(800);
    lc.extend((0..300).map(|_| rng.next_base()));
    lc.extend(std::iter::repeat_n(b'A', 200));
    lc.extend((0..300).map(|_| rng.next_base()));

    let long_fna = dir.path().join("long.fna");
    let lc_fna = dir.path().join("lc.fna");
    let q_faa = dir.path().join("q.faa");
    let lc_asnb = dir.path().join("lc.asnb");
    let db_dir = dir.path().join("db");
    std::fs::create_dir_all(&db_dir).expect("mkdir db");
    let db = db_dir.join("long");
    {
        use std::io::Write;
        let mut f = std::fs::File::create(&long_fna).expect("create long.fna");
        f.write_all(b">long1\n").expect("write");
        f.write_all(&seq).expect("write");
        f.write_all(b"\n>lc1\n").expect("write");
        f.write_all(&lc).expect("write");
        f.write_all(b"\n").expect("write");
        let mut f = std::fs::File::create(&lc_fna).expect("create lc.fna");
        f.write_all(b">lc1\n").expect("write");
        f.write_all(&lc).expect("write");
        f.write_all(b"\n").expect("write");
        std::fs::write(&q_faa, format!(">q1\n{motif}\n")).expect("write q.faa");
    }

    let dust = losat()
        .current_dir(crate_dir())
        .args([
            "dustmasker",
            "-in",
            lc_fna.to_str().expect("utf8"),
            "-infmt",
            "fasta",
            "-parse_seqids",
            "-outfmt",
            "maskinfo_asn1_bin",
            "-out",
            lc_asnb.to_str().expect("utf8"),
        ])
        .stdin(Stdio::null())
        .output()
        .expect("dustmasker");
    assert!(dust.status.success(), "dustmasker: {dust:?}");

    let mask_data = lc_asnb.to_str().expect("utf8");
    makeblastdb(
        &long_fna,
        "nucl",
        &db,
        &["-parse_seqids", "-mask_data", mask_data],
    );

    // Frozen NCBI BLAST+ 2.17.0 bytes (`tblastn -query q.faa -db db/long -db_hard_mask 11 -outfmt 6`).
    let want_out = concat!(
        "q1\tlong1\t100.000\t140\t0\t0\t1\t140\t14999641\t15000060\t3.78e-93\t293\n",
        "q1\tlong1\t24.194\t62\t43\t1\t12\t69\t11606142\t11606327\t1.3\t27.7\n",
        "q1\tlong1\t42.308\t26\t15\t0\t114\t139\t12996911\t12996834\t6.6\t25.8\n",
        "q1\tlc1\t33.333\t27\t18\t0\t22\t48\t51\t131\t4.6\t25.8\n",
    );
    for threads in ["1", "4"] {
        let out = losat()
            .current_dir(crate_dir())
            .args([
                "tblastn",
                "-query",
                q_faa.to_str().expect("utf8"),
                "-db",
                db.to_str().expect("utf8"),
                "-db_hard_mask",
                "11",
                "-outfmt",
                "6",
                "-num_threads",
                threads,
            ])
            .stdin(Stdio::null())
            .output()
            .expect("tblastn");
        assert_eq!(out.status.code(), Some(0), "tblastn t={threads}: {out:?}");
        assert!(
            out.stderr.is_empty(),
            "tblastn t={threads} stderr: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(
            String::from_utf8_lossy(&out.stdout),
            want_out,
            "tblastn t={threads} stdout differs from NCBI 2.17.0"
        );
    }
}
