//! Where the organism report (outfmt 18) reaches its stream (line RG T2, review 3 D1): NCBI's
//! buffer of the stream writes at the end of an insertion of NCBI's (`operator<<`), the
//! `-out` file's `basic_filebuf` at the insertion that reaches its 8,191st byte, `cout`'s glibc
//! buffer in whole blocks, so the insertions decide where the taxonomy database's texts on
//! standard error come between the report's bytes, and which write fails on a full file. The
//! `Query=` block's insertions are `"Query"`, `"= "`, each wrapped line and `"\n"`, `"\nLength="`,
//! the length and `"\n"`.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:729
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:743-744
//!
//! The cases (NCBI BLAST+ 2.17.0, review 3's probe B, `tests/fixtures/tax_report_streams`): blastp
//! of `ids/txr_p` with the taxonomy database `offset_last_past_end`, whose lookup of B's taxid
//! writes the offset error after each `Length=` (two queries: `txr_q.faa`'s sequence twice, one
//! with a title of "abcdefg" words). `length`: q2's title puts the `"\nLength="` of q2 at byte
//! 8,190 of the report, so the `-out` file's buffer writes 8,198 bytes there, the error text
//! after `Length=`; `query`: q1's title puts q2's `"Query"` at byte 8,186, so the buffer writes
//! at its `"= "`. Under `prlimit --fsize` (SIGXFSZ ignored) the `-out` file takes 8,195 bytes
//! (`length`: the write of 8,198 fails, "BLAST failed to write output", exit 6) or 8,192
//! (`query`: the write at `"= "` is the end of a later block, NCBI's exit 0, the failure
//! unreported; LOSAT's run ends with "BLAST failed to write output", exit 6, Owner decision
//! RGCUT-1, 2026-12-04, Q-RGCUT=A: a run that failed always ends non-zero). And a query without
//! warnings writes nothing to `cerr` (NCBI posts none), so it does not flush `cout` (fix 3's
//! `T/t2/fix3/probe_tie.sh`, `blastx_tie.stdout.txt`), and a blastx run that holds its output for
//! `-export_search_strategy` writes the same bytes (review 4 D1, `blastx_strategy.*`), also when it
//! ends in NCBI's error or a failed write (review 5 D1, `blastx_hold_error.*`). A query batch that
//! NCBI does not search stops NCBI's report after its `Length=` line, where LOSAT refuses (review 5
//! D2, `unsearched.*`).

use std::path::{Path, PathBuf};
use std::process::Command;
#[cfg(target_os = "linux")]
use std::process::Stdio;

use crate::support::reports::short_btd::expected_short_btd;
use crate::support::reports::{in_losat_words, merged_on_pipe};
use crate::support::temp::empty_home;
use crate::support::{fixture, scratch, test_file, TempPath};

/// The taxonomy database's text of B's lookup (`offset_last_past_end`).
#[cfg(unix)]
const OFFSET_ERROR: &str = "Error: [blastp] Error: Offset error at end of taxdb file.\n";

/// A case: its name, whether the second query (else the first) has the title, the title's
/// length, and (Linux, `prlimit`) its `-out` file under `prlimit --fsize`.
struct Case {
    name: &'static str,
    second_titled: bool,
    title: usize,
    #[cfg(target_os = "linux")]
    fsize: Fsize,
}

/// The `-out` file of a case under `prlimit --fsize`: its room, and LOSAT's exit status and
/// standard error (NCBI's but where NCBI's failure is unreported, RGCUT-1).
#[cfg(target_os = "linux")]
struct Fsize {
    room: u64,
    exit: i32,
    stderr: &'static [&'static str],
}

const CASES: &[Case] = &[
    Case {
        name: "length",
        second_titled: true,
        title: 7441,
        #[cfg(target_os = "linux")]
        fsize: Fsize {
            room: 8195,
            exit: 6,
            stderr: &[OFFSET_ERROR, OFFSET_ERROR, "BLAST failed to write output\n"],
        },
    },
    Case {
        name: "query",
        second_titled: false,
        title: 7447,
        #[cfg(target_os = "linux")]
        // NCBI: exit status 0 and the three texts alone.
        fsize: Fsize {
            room: 8192,
            exit: 6,
            stderr: &[
                OFFSET_ERROR,
                OFFSET_ERROR,
                OFFSET_ERROR,
                "BLAST failed to write output\n",
            ],
        },
    },
];

/// A fresh directory of the target's temporary space.
fn run_dir(name: &str) -> TempPath {
    scratch(&format!("losat-tax-report-streams-{name}"))
}

/// A query file in `dir` of two queries, q1 and q2, each the sequence of the record `record`
/// (under `tests/db_search/ids`), the first (`second_titled`: the second) with a title of
/// `title` bytes of "abcdefg" words.
fn titled_query(record: &str, title: usize, second_titled: bool, dir: &Path) -> PathBuf {
    let record = std::fs::read_to_string(test_file("db_search/ids").join(record)).unwrap();
    let sequence = record.split_once('\n').unwrap().1.trim_end();
    let words = "abcdefg ".repeat(title / 8 + 1);
    let title = words[..title].trim_end();
    let (first, second) = match second_titled {
        true => (String::new(), format!(" {title}")),
        false => (format!(" {title}"), String::new()),
    };
    let path = dir.join("query.fa");
    std::fs::write(
        &path,
        format!(">q1{first}\n{sequence}\n>q2{second}\n{sequence}\n"),
    )
    .unwrap();
    path
}

/// The command of `program` at `threads` threads, in `tests/db_search` (which holds the
/// databases), with the home `dir`.
fn losat(program: &str, dir: &Path, threads: &str) -> Command {
    let mut command = crate::support::losat();
    // `prlimit --fsize` and a full device limit what the run writes: no worker log.
    command.env_remove("LOSAT_BLASTX_WORKER_LOG");
    command
        .current_dir(test_file("db_search"))
        .args([program, "-num_threads", threads]);
    empty_home(&mut command, dir);
    command
}

/// The command of `program`'s organism report of the database `ids/<db>` and the query file
/// `query`, with the taxonomy database `taxdb` (under `tests/seqdb/taxdb`), in `dir`, at
/// `threads` threads, with `options`.
fn search(
    program: &str,
    db: &str,
    query: &Path,
    taxdb: &str,
    dir: &Path,
    threads: &str,
    options: &[&str],
) -> Command {
    let mut command = losat(program, dir, threads);
    command
        .args(["-db", &format!("ids/{db}"), "-outfmt", "18"])
        .arg("-query")
        .arg(query)
        .args(options)
        .env("BLASTDB", format!("../seqdb/taxdb/{taxdb}"));
    command
}

/// The command of a case's run in `dir` at `threads` threads, with `options`.
fn command(case: &Case, dir: &Path, threads: &str, options: &[&str]) -> Command {
    let query = titled_query("txr_q.faa", case.title, case.second_titled, dir);
    search(
        "blastp",
        "txr_p",
        &query,
        "offset_last_past_end",
        dir,
        threads,
        options,
    )
}

/// `command` run where a file takes `room` bytes (`prlimit --fsize`, SIGXFSZ ignored, so the
/// write that passes it fails), with standard output to `stdout`; its standard error and exit
/// status.
#[cfg(target_os = "linux")]
fn under_fsize(command: &Command, room: u64, stdout: Stdio) -> std::process::Output {
    let mut limited = Command::new("sh");
    limited
        .args(["-c", "trap '' XFSZ; exec prlimit --fsize=\"$0\" \"$@\""])
        .arg(room.to_string())
        .arg(command.get_program())
        .args(command.get_args())
        .current_dir(command.get_current_dir().unwrap())
        .stdout(stdout);
    for (variable, value) in command.get_envs() {
        match value {
            Some(value) => limited.env(variable, value),
            None => limited.env_remove(variable),
        };
    }
    let mut output = limited.output().expect("run LOSAT CLI under prlimit");
    // The same limit refuses an instrumented build's profile: not compared.
    output.stderr = crate::llvm_profile::without_profile_errors(&output.stderr);
    output
}

/// NCBI's frozen bytes of the fixture `name` in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
fn ncbi_fixture(name: &str) -> Vec<u8> {
    in_losat_words(&fixture("tax_report_streams").join(name))
}

/// NCBI's bytes of the `-out /dev/stdout` fixture `name` (`ncbi_fixture`, NCBI's run on Linux) on
/// this host, whose texts on standard error are `error`, with the one warning of `losat`, the run's
/// output, for them (`expected_short_btd`). NCBI's macOS build: the `-out` file's
/// buffer (libc++'s over a C `FILE` of the pipe's `st_blksize`, 16,384 bytes) writes nothing before
/// the report's 16,385th byte (`mac_file_buffer`), which these reports (8,712 to 8,718 bytes) do
/// not reach, so every text on standard error comes first, in its order, and the report at the
/// exit.
#[cfg(unix)]
fn ncbi_out_fixture(name: &str, error: &str, losat: &[u8]) -> Vec<u8> {
    let linux = ncbi_fixture(name);
    if !cfg!(target_os = "macos") {
        return expected_short_btd(&linux, losat);
    }
    let linux = String::from_utf8(linux).unwrap();
    let report = linux.replace(error, "");
    let blksize = crate::mac_file_buffer::pipe_blksize();
    assert_eq!(
        crate::mac_file_buffer::written(report.len(), blksize),
        0,
        "{name}: the report reaches a write of the -out buffer on a pipe of {blksize}-byte blocks"
    );
    let mac = [error.repeat(linux.matches(error).count()), report].concat();
    expected_short_btd(mac.as_bytes(), losat)
}

/// `-out /dev/stdout` with standard error in the same pipe: the `-out` file's buffer is not
/// written before a write to standard error (`cerr` is tied to `cout` only), so the texts come
/// where its writes leave them (`ncbi_out_fixture`).
#[cfg(unix)]
#[test]
fn the_out_files_buffer_writes_at_the_end_of_ncbis_insertions() {
    for case in CASES {
        for threads in ["1", "4"] {
            let dir = run_dir(&format!("{}-out-{threads}", case.name));
            let (exit, bytes) =
                merged_on_pipe(command(case, &dir, threads, &["-out", "/dev/stdout"]));
            assert_eq!(exit, Some(0), "{}", case.name);
            assert!(
                bytes == ncbi_out_fixture(&format!("{}.out.txt", case.name), OFFSET_ERROR, &bytes),
                "{} at {threads} threads:\n{}",
                case.name,
                String::from_utf8_lossy(&bytes)
            );
        }
    }
}

/// Standard output with standard error in the same pipe: the texts come after every byte inserted
/// before them (the tie).
#[test]
fn the_standard_outputs_texts_come_after_the_report_before_them() {
    for case in CASES {
        for threads in ["1", "4"] {
            let dir = run_dir(&format!("{}-stdout-{threads}", case.name));
            let (exit, bytes) = merged_on_pipe(command(case, &dir, threads, &[]));
            assert_eq!(exit, Some(0), "{}", case.name);
            assert!(
                bytes
                    == expected_short_btd(
                        &ncbi_fixture(&format!("{}.stdout.txt", case.name)),
                        &bytes
                    ),
                "{} at {threads} threads:\n{}",
                case.name,
                String::from_utf8_lossy(&bytes)
            );
        }
    }
}

/// `-out F` that takes `room` bytes (`prlimit --fsize`, SIGXFSZ ignored, so the write that
/// passes it fails): NCBI's exit status says whether NCBI's buffer wrote past it during the run (6)
/// or only at the end (0, the failure unreported, where LOSAT's run ends with "BLAST failed to
/// write output", exit 6: RGCUT-1).
#[cfg(target_os = "linux")]
#[test]
fn a_full_out_file_fails_where_ncbis_buffer_writes() {
    for case in CASES {
        let dir = run_dir(&format!("{}-fsize", case.name));
        let out = dir.join("report.out");
        let report = command(case, &dir, "1", &["-out", out.to_str().unwrap()]);
        let output = under_fsize(&report, case.fsize.room, Stdio::null());
        let written = std::fs::read(&out).unwrap();
        assert_eq!(
            (
                output.status.code(),
                String::from_utf8_lossy(&output.stderr)
            ),
            (
                Some(case.fsize.exit),
                String::from_utf8_lossy(&expected_short_btd(
                    case.fsize.stderr.concat().as_bytes(),
                    &output.stderr
                ))
            ),
            "{}",
            case.name
        );
        // The file holds the report's first `room` bytes (the report: NCBI's `-out` stream without
        // the texts on standard error).
        let report = String::from_utf8(ncbi_fixture(&format!("{}.out.txt", case.name)))
            .unwrap()
            .replace(OFFSET_ERROR, "");
        assert!(
            written == report.as_bytes()[..case.fsize.room as usize],
            "{}",
            case.name
        );
    }
}

/// A query without warnings writes nothing to standard error (NCBI posts none), so standard
/// output keeps what glibc's buffer holds: NCBI BLAST+ 2.17.0 (fix 3's `probe_tie.sh`), blastx of
/// two queries (q1's report 4,682 bytes) with the taxonomy database `good`, standard output a file
/// that takes 4,200 bytes: glibc writes the first block of 4,096 bytes while it writes q1's report,
/// the rest at the exit, whose failure NCBI does not report (exit 0); LOSAT's run writes the same
/// bytes and ends with "BLAST failed to write output", exit 6 (Owner decision RGCUT-1, 2026-12-04,
/// Q-RGCUT=A).
#[cfg(target_os = "linux")]
#[test]
fn a_query_without_warnings_leaves_standard_output_held() {
    let dir = run_dir("blastx-tie");
    let query = titled_query("txr_q.fna", 3800, false, &dir);
    let out = dir.join("stdout");
    let run = search("blastx", "txr_p", &query, "good", &dir, "1", &[]);
    let output = under_fsize(
        &run,
        4200,
        Stdio::from(std::fs::File::create(&out).unwrap()),
    );
    let written = std::fs::read(&out).unwrap();
    assert_eq!(
        (
            output.status.code(),
            String::from_utf8_lossy(&output.stderr)
        ),
        (Some(6), "BLAST failed to write output\n".into())
    );
    assert!(written == ncbi_fixture("blastx_tie.stdout.txt")[..4200]);
}

/// blastx with `-export_search_strategy`, whose run held its output while a later batch's title
/// could still be refused until line RG K4b (which writes such a title as NCBI does): the report
/// goes through NCBI's buffer and the texts come where its tie puts them, so the merged stream is
/// the run's without the option. NCBI BLAST+ 2.17.0
/// (line RG T2 review 4, `T/t2/review4/probe_strategy.sh`; fix 4, `T/t2/fix4/
/// probe_strategy_stdout.sh`), the `length` case of blastx (q2's title of 7,441 bytes): with
/// `-out /dev/stdout` the first three texts come before the report, which the file's buffer still
/// holds, and the fourth inside q2's `Length=`; on standard output each comes after the report
/// written before it (the tie). 9,002 bytes, exit 0 both. (NCBI's macOS build: `-out` as
/// `ncbi_out_fixture` says, all five texts before the report.)
#[cfg(unix)]
#[test]
fn a_blastx_strategy_report_is_written_where_ncbis_buffer_writes_it() {
    for (name, options) in [
        ("blastx_strategy.out.txt", &["-out", "/dev/stdout"][..]),
        ("blastx_strategy.stdout.txt", &[][..]),
    ] {
        for threads in ["1", "4"] {
            let dir = run_dir(&format!("blastx-strategy-{}-{threads}", options.len()));
            let query = titled_query("txr_q.fna", 7441, true, &dir);
            let strategy = dir.join("search.strategy");
            let mut run = search(
                "blastx",
                "txr_p",
                &query,
                "offset_last_past_end",
                &dir,
                threads,
                options,
            );
            run.arg("-export_search_strategy").arg(&strategy);
            let (exit, bytes) = merged_on_pipe(run);
            assert_eq!(exit, Some(0), "{name}");
            let want = match options.is_empty() {
                true => expected_short_btd(&ncbi_fixture(name), &bytes),
                false => ncbi_out_fixture(name, &OFFSET_ERROR.replace("blastp", "blastx"), &bytes),
            };
            assert!(
                bytes == want,
                "{name} at {threads} threads:\n{}",
                String::from_utf8_lossy(&bytes)
            );
        }
    }
}

/// The query file of review 5's probe (`T/t2/review5/probe_hold2.sh`, `in2/q_hold.fna`): q1 encodes
/// A (the first volume of `vol2_nophr`), q2 encodes B (the second volume, whose header file is
/// missing) and has a hyphen, q3's title is `q3 café` (`replaced`), whose `é` the search
/// strategy writes as `#` with NCBI's `Bad char` posts at q3's batch (line RG K4b; before it LOSAT
/// held the run's output for that title from the start), or `q3 cafe`; written into `dir`.
#[cfg(unix)]
fn hold_error_query(dir: &Path, replaced: bool) -> PathBuf {
    let query =
        std::fs::read_to_string(fixture("tax_report_streams/blastx_hold_error.fna")).unwrap();
    let path = dir.join("query.fna");
    std::fs::write(
        &path,
        match replaced {
            true => query,
            false => query.replace("q3 café", "q3 cafe"),
        },
    )
    .unwrap();
    path
}

/// Review 5's probe: blastx `-outfmt 18 -max_target_seqs 1 -export_search_strategy` of
/// `hold_error_query` against `vol2_nophr` with `BATCH_SIZE=1`, in `dir`, at `threads` threads.
#[cfg(unix)]
fn hold_error_run(dir: &Path, threads: &str, replaced: bool) -> Command {
    let query = hold_error_query(dir, replaced);
    let mut run = losat("blastx", dir, threads);
    run.args([
        "-db",
        "vol2_nophr",
        "-outfmt",
        "18",
        "-max_target_seqs",
        "1",
    ])
    .arg("-query")
    .arg(query)
    .arg("-export_search_strategy")
    .arg(dir.join("search.strategy"))
    .env("BATCH_SIZE", "1");
    run
}

/// A blastx run with `-export_search_strategy` and a later title whose byte the strategy replaces,
/// which ends in one of NCBI's errors: NCBI BLAST+ 2.17.0 (line RG T2 review 5, D1,
/// `T/t2/review5/probe_hold2.sh`, `out2/ncbi.txt`, 603 bytes, exit status 2) writes q1's report,
/// the reader's text of batch 2 after it (`cerr`'s tie) and the database error, and nothing of q3
/// (its batch is never read). The run with `q3 café` writes the bytes of the run with `q3 cafe`
/// and NCBI's (line RG T2 held this run's output for the title; K4b writes the title as NCBI
/// does, so nothing is held).
#[cfg(unix)]
#[test]
fn a_blastx_strategy_run_that_ends_in_ncbis_error_writes_ncbis_order() {
    let db = std::fs::canonicalize(test_file("db_search")).unwrap();
    let expected = String::from_utf8(ncbi_fixture("blastx_hold_error.txt"))
        .unwrap()
        .replace("{DB}", db.to_str().unwrap());
    // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
    let expected = losat::wording::losat_text(&expected).into_owned();
    for replaced in [true, false] {
        for threads in ["1", "4"] {
            let dir = run_dir(&format!("blastx-hold-error-{replaced}-{threads}"));
            let (exit, bytes) = merged_on_pipe(hold_error_run(&dir, threads, replaced));
            assert_eq!(exit, Some(2), "replaced {replaced} at {threads} threads");
            assert!(
                bytes == expected.as_bytes(),
                "replaced {replaced} at {threads} threads:\n{}",
                String::from_utf8_lossy(&bytes)
            );
        }
    }
}

/// The run of `a_blastx_strategy_run_that_ends_in_ncbis_error_writes_ncbis_order` with standard
/// output a full device: NCBI BLAST+ 2.17.0 aborts where `cerr`'s tie writes q1's report (exit
/// status 134, `terminate called after throwing an instance of 'std::__ios_failure'`, review 5's
/// `out2/ncbi.full.err`), after the warning of `-max_target_seqs 1`. LOSAT aborts there as NCBI does
/// (`report::ostream::ReportStream`: the tie of a failed `cout` while the formatter lives; line RG
/// T6a) and writes nothing after it, with `q3 café` as with `q3 cafe` (no hold since line RG K4b;
/// line RG T2's held run stopped at the release's write, "BLAST failed to write output", exit
/// status 6).
#[cfg(target_os = "linux")]
#[test]
fn a_blastx_strategy_run_on_a_full_standard_output_reports_the_failed_write() {
    const WARNING: &str = "Warning: [blastx] Examining 5 or more matches is recommended\n";
    const FAILURE: &str = "terminate called after throwing an instance of 'std::__ios_failure'\n  what():  basic_ios::clear: iostream error\n";
    for replaced in [true, false] {
        let dir = run_dir(&format!("blastx-hold-full-{replaced}"));
        let output = hold_error_run(&dir, "1", replaced)
            .stdout(
                std::fs::OpenOptions::new()
                    .write(true)
                    .open("/dev/full")
                    .unwrap(),
            )
            .output()
            .expect("run LOSAT CLI");
        assert_eq!(
            (
                std::os::unix::process::ExitStatusExt::signal(&output.status),
                String::from_utf8_lossy(&output.stderr)
            ),
            (
                Some(6),
                losat::wording::losat_text(&format!("{WARNING}{FAILURE}"))
                    .into_owned()
                    .into()
            ),
            "replaced {replaced}"
        );
    }
}

/// LOSAT's refusal of a query whose batch is not searched (`TaxReport::write_query`) in `program`.
#[cfg(unix)]
fn unsearched_refusal(program: &str) -> String {
    format!(
        "Error: the organism report (outfmt 18) of a query that is not searched (no query of its batch has a valid context: \"Could not calculate ungapped Karlin-Altschul parameters due to an invalid query sequence or its translation. Please verify the query sequence(s) and/or filtering options\"), where NCBI BLAST+ stops with a null pointer exception; this is not supported by LOSAT's {program}\n"
    )
}

/// A query batch that NCBI does not search (no query of it has a valid context: 60 N, or 60 X for
/// a protein query) has a null Seq-align-set, which NCBI's organism report dereferences after the
/// query's `Length=` line (`x_PrintTaxReport`): NCBI BLAST+ 2.17.0 then writes its null pointer
/// exception with a stack trace of its build and exits with status 255 (line RG T2 fix 5,
/// `T/t2/fix5/probe_d2.sh`, n1; the fixtures `unsearched.*` hold NCBI's bytes before the
/// exception). LOSAT writes those bytes and refuses (exit status 1), in all five programs: with
/// `-subject`, and blastx with `-db` after a searched batch (`BATCH_SIZE=1`). A query without a
/// valid context in a batch that NCBI searches (`unsearched.*mix.txt`, NCBI's whole output, exit
/// status 0) gets the headers of a query without hits.
#[cfg(unix)]
#[test]
fn a_query_batch_that_ncbi_does_not_search_is_refused_after_its_length_line() {
    let ids = test_file("db_search/ids");
    let invalid = |dir: &Path, letter: char| {
        let path = dir.join(format!("{letter}.fa"));
        let name = match letter {
            'N' => "xn all N",
            _ => "xp all X",
        };
        std::fs::write(
            &path,
            format!(">{name}\n{}\n", letter.to_string().repeat(60)),
        )
        .unwrap();
        path
    };
    // q1 (`ids/txr_q.fna`, which blastx's search finds in `ids/txr_p`), then 60 N.
    let searched_then_invalid = |dir: &Path| {
        let record = std::fs::read_to_string(ids.join("txr_q.fna")).unwrap();
        let path = dir.join("q_bx.fna");
        std::fs::write(
            &path,
            format!(
                "{}>xn all N\n{}\n",
                record.replacen(">qn\n", ">q1 searched\n", 1),
                "N".repeat(60)
            ),
        )
        .unwrap();
        path
    };
    for (name, program, refused) in [
        ("bn", "blastn", true),
        ("bp", "blastp", true),
        ("tbn", "tblastn", true),
        ("tbx", "tblastx", true),
        ("bx", "blastx", true),
        ("bnmix", "blastn", false),
        ("bxmix", "blastx", false),
    ] {
        for threads in ["1", "4"] {
            let dir = run_dir(&format!("unsearched-{name}-{threads}"));
            let (query, subject) = match name {
                "bn" | "tbx" => (invalid(&dir, 'N'), Some("txr_q.fna")),
                "bp" => (invalid(&dir, 'X'), Some("txr_q.faa")),
                "tbn" => (invalid(&dir, 'X'), Some("txr_q.fna")),
                "bnmix" => (searched_then_invalid(&dir), Some("txr_q.fna")),
                _ => (searched_then_invalid(&dir), None),
            };
            let mut run = losat(program, &dir, threads);
            run.args(["-outfmt", "18", "-query"])
                .arg(&query)
                .env("BLASTDB", "../seqdb/taxdb/good");
            match subject {
                Some(subject) => run.arg("-subject").arg(ids.join(subject)),
                None => run.args(["-db", "ids/txr_p"]),
            };
            if name == "bx" {
                run.env("BATCH_SIZE", "1");
            }
            let (exit, bytes) = merged_on_pipe(run);
            let mut expected = ncbi_fixture(&format!("unsearched.{name}.txt"));
            if refused {
                expected.extend_from_slice(unsearched_refusal(&program.to_uppercase()).as_bytes());
            }
            assert_eq!(exit, Some(if refused { 1 } else { 0 }), "{name}");
            assert!(
                bytes == expected,
                "{name} at {threads} threads:\n{}",
                String::from_utf8_lossy(&bytes)
            );
        }
    }
}
