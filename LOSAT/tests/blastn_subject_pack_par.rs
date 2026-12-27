//! BLASTN subject sets whose records keep their letters: their records packed on the threads of
//! the run's search pool (`LOSAT_X_BNPACKPAR`, `src/algorithm/blastn/x_subject_store.rs`
//! `x_pack_records`). The CLI reads such a set with `-subject_loc`, with `-outfmt 11` and with
//! `LOSAT_X_BNSTORE=0`; the library entry `run_local` (LOSAT Web's) always does.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:513-520
//! NCBI packs each subject from its own letters, its ambiguous letters resolved with a generator
//! of its own, so the thread that packs a subject and the order of the subjects change no byte.
//! The switch (of the strict set: on unless it is `0`) must change nothing a user sees, so the
//! tests compare the report with the bytes NCBI BLAST+ 2.17.0 wrote (`tests/fixtures/outfmt0`,
//! rows of `tests/outfmt0_manifest.tsv`) and the report and the messages with those of a run with
//! `LOSAT_X_BNPACKPAR=0`, at one and four threads, and read the `[X_STATS] BNPACKPAR` line to
//! check where the records were packed.

mod run_local_support;
mod temp_support;

use std::path::PathBuf;
use std::process::Command;

use losat::api::Program;

fn engine() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

/// A row of `tests/outfmt0_manifest.tsv` whose subject set keeps its letters: its name, its
/// options (paths from `LOSAT/`) and the variables that make the CLI keep the letters.
struct Case {
    name: &'static str,
    args: &'static [&'static str],
    variables: &'static [(&'static str, &'static str)],
}

const CASES: &[Case] = &[
    // The BLAST archive: several queries, 8 subjects, an empty record among them (its message).
    Case {
        name: "sa.arch.bn.multi.11",
        args: &[
            "-query",
            "tests/fasta/outfmt11/arch_multi_q.fna",
            "-subject",
            "tests/fasta/outfmt11/arch_multi_s.fna",
            "-outfmt",
            "11",
        ],
        variables: &[],
    },
    // One subject range for each of 5 subject records (megablast).
    Case {
        name: "e2d.blastn.sloc_multi.0",
        args: &[
            "-query",
            "tests/fasta/outfmt0/e2d_n_qn.fa",
            "-subject",
            "tests/fasta/outfmt0/e2d_n_sub_multi_t.fa",
            "-subject_loc",
            "1001-2500",
        ],
        variables: &[],
    },
    // 3 queries x 6 subjects, `-task blastn`, the subjects' letters kept by `LOSAT_X_BNSTORE=0`.
    Case {
        name: "bh.blastn.multi.0",
        args: &[
            "-task",
            "blastn",
            "-query",
            "tests/fasta/outfmt0/multi_query.fasta",
            "-subject",
            "tests/fasta/outfmt0/multi_subject.fasta",
            "-best_hit_overhang",
            "0.2",
        ],
        variables: &[("LOSAT_X_BNSTORE", "0")],
    },
];

/// The frozen NCBI file `<name>.<ext>` in LOSAT's words (empty when there is none).
fn frozen(name: &str, ext: &str) -> Vec<u8> {
    temp_support::expected_losat_bytes(
        std::fs::read(
            engine()
                .join("tests/fixtures/outfmt0")
                .join(format!("{name}.{ext}")),
        )
        .unwrap_or_default(),
    )
}

/// One BLASTN run from `LOSAT/` with `args`, `-num_threads threads`, and `variables` and
/// `LOSAT_X_STATS` as its only `LOSAT_*` variables, except `LOSAT_BLASTX_WORKER_LOG` (a build
/// with the worker probe writes to that file as soon as a pool starts, so the caller's value is
/// kept, or a file of the tests is named). Returns the report, the standard error without the
/// `[X_STATS]` lines, and the `[X_STATS] BNPACKPAR` line.
fn blastn(args: &[&str], threads: usize, variables: &[(&str, &str)]) -> (Vec<u8>, Vec<u8>, String) {
    const WORKER_LOG: &str = "LOSAT_BLASTX_WORKER_LOG";
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let name_text = name.to_string_lossy();
        if name_text.starts_with("LOSAT_") && name_text != WORKER_LOG {
            command.env_remove(name);
        }
    }
    command.env_remove("BATCH_SIZE").env_remove("OLD_FSC");
    if std::env::var_os(WORKER_LOG).is_none() {
        command.env(
            WORKER_LOG,
            run_local_support::temp_path("blastn_subject_pack_par_worker.log"),
        );
    }
    let output = command
        .current_dir(engine())
        .arg("blastn")
        .args(args)
        .arg("-num_threads")
        .arg(threads.to_string())
        .env("LOSAT_X_STATS", "1")
        .envs(variables.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success(),
        "{args:?} {threads} {variables:?}: {stderr}"
    );
    let messages: String = stderr
        .lines()
        .filter(|line| !line.starts_with("[X_STATS]"))
        .map(|line| format!("{line}\n"))
        .collect();
    let stats: Vec<_> = stderr
        .lines()
        .filter(|line| line.starts_with("[X_STATS] BNPACKPAR"))
        .collect();
    assert_eq!(stats.len(), 1, "one BNPACKPAR line:\n{stderr}");
    (output.stdout, messages.into_bytes(), stats[0].to_string())
}

/// The number after `field=` in a `[X_STATS]` line.
fn counter(line: &str, field: &str) -> u64 {
    line.split_whitespace()
        .find_map(|word| word.strip_prefix(field)?.strip_prefix('='))
        .unwrap_or_else(|| panic!("no {field} in {line}"))
        .parse()
        .expect("a number")
}

const SERIAL: (&str, &str) = ("LOSAT_X_BNPACKPAR", "0");

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:513-520
// Each case gives NCBI's report at one and four threads with the switch on (the default) and off,
// and the same messages either way (NCBI's at one thread). With the switch on, at four threads
// every record is packed on the pool and none on the caller; at one thread, and at four with the
// switch off, every record on the caller.
#[test]
fn records_packed_on_the_pool_give_ncbi_reports() {
    for case in CASES {
        let want = frozen(case.name, "out");
        assert!(!want.is_empty(), "{}: frozen report", case.name);
        let mut serial_variables = case.variables.to_vec();
        serial_variables.push(SERIAL);
        for threads in [1, 4] {
            let label = format!("{} threads {threads}", case.name);
            let (report, messages, stats) = blastn(case.args, threads, case.variables);
            let (serial_report, serial_messages, serial_stats) =
                blastn(case.args, threads, &serial_variables);
            assert!(report == want, "{label}: report differs from NCBI's");
            assert!(
                serial_report == want,
                "{label} =0: report differs from NCBI's"
            );
            assert_eq!(
                String::from_utf8_lossy(&messages),
                String::from_utf8_lossy(&serial_messages),
                "{label}: messages"
            );
            if threads == 1 {
                assert_eq!(
                    String::from_utf8_lossy(&messages),
                    String::from_utf8_lossy(&frozen(case.name, "err")),
                    "{label}: messages differ from NCBI's"
                );
            }
            let packed = counter(&serial_stats, "serial_records");
            assert!(packed > 0, "{label}: {serial_stats}");
            assert_eq!(counter(&serial_stats, "pool_records"), 0, "{label}");
            if threads == 1 {
                assert_eq!(counter(&stats, "pool_records"), 0, "{label}: {stats}");
                assert_eq!(counter(&stats, "serial_records"), packed, "{label}");
            } else {
                assert_eq!(counter(&stats, "pool_records"), packed, "{label}: {stats}");
                assert_eq!(counter(&stats, "serial_records"), 0, "{label}");
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:513-520
// The library entry `run_local` (LOSAT Web's), at three threads, keeps the letters of the caller's
// records, so its run packs them as the CLI's runs above do (this test compares reports only; the
// counters are read above and the threads in the lib tests of `x_subject_store`): its report is
// NCBI's and the report of the CLI with the switch off.
#[test]
fn run_local_of_records_with_letters_gives_ncbi_report() {
    let case = &CASES[2];
    let engine = engine();
    let query = engine.join(case.args[3]);
    let subject = engine.join(case.args[5]);
    // The report names the files as the command line gives them (paths from `LOSAT/`, as NCBI's run).
    let files = run_local_support::Files {
        names: Some((case.args[3], case.args[5])),
        ..run_local_support::Files::new(Program::Blastn, &query, &subject)
    };
    let mut run = files.collect(
        &["0"],
        &[
            "-task",
            "blastn",
            "-best_hit_overhang",
            "0.2",
            "-num_threads",
            "3",
        ],
    );
    let report = run.reports.remove(0).bytes;
    assert!(
        report == frozen(case.name, "out"),
        "run_local: report differs from NCBI's"
    );
    let mut serial_variables = case.variables.to_vec();
    serial_variables.push(SERIAL);
    let (cli, _, _) = blastn(case.args, 3, &serial_variables);
    assert!(
        report == cli,
        "run_local: report differs from the CLI's with the switch off"
    );
}
