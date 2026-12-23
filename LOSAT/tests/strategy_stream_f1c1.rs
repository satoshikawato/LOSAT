//! Integration tests for `-export_search_strategy` stream modeling, write-failure handling,
//! shared/aliased non-`-` file sinks, and `2>&1` merged diagnostics (`ostream::StrategyStream`).
//!
//! - Cross-platform: shared `-out`/strategy files (`same` and `./F` aliases) and
//!   `-export_search_strategy -` (NCBI's `cout`, line RG item F1c-2) across 1, 4, and 8 threads.
//! - Linux, item F1c-2 (`tests/fixtures/strategy/f1c2_cases.tsv` and `tests/fixtures/strategy/f1c2/`,
//!   frozen with the official NCBI BLAST+ 2.17.0 at one thread): `-export_search_strategy -` with the
//!   report on the same `cout` (`dash`, every program and format), in `-out F` (`dasho`), in
//!   `-out /dev/stdout` (`revp` on a pipe, `rev` on a file), with `2>&1` and the `803.7` posts before
//!   and after the first piece (4,016 B: the 4,096 B `COStreamBuffer` less the 80 B it keeps back;
//!   `dashm`, `dashom`), standard output on `/dev/full` (`dashfull`:
//!   exit 6 for outfmt 0, SIGABRT for the formats whose request write throws), and `>>` (`dashapp`,
//!   `PRE\n` kept); psiblast's `-in_pssm` and `-in_msa` with rounds (the prolog before the request,
//!   also with `-html`, `-out_pssm`, `2>&1` and `/dev/stdout`; before the failure of a strategy
//!   file on `/dev/full`; and with `2>&1` before the `803.7` post of a request whose database name
//!   has the byte 0xE9: setup `e9`, the run's folder as the working folder with `tests` and `d\xe9`
//!   linked in it); a strategy file with `-out /dev/full` (empty, as NCBI's prolog fails first); a
//!   report that cannot be written (`outfull`: `-out /dev/full`; `outfsz`: `-out F` at its size
//!   limit), whose run ends with the requests up to the batch whose report failed (`-`,
//!   `/dev/stdout` and a file); NCBI's exceptions after a batch's request (`subst`: blastp
//!   `-subject` whose mapped alignment starts at the subject's first letter, exit 255, also after
//!   an earlier batch's report, with reader messages and `2>&1`; `cbs`: rpstblastn outfmt 5, 15
//!   and 16 on a database without frequency ratios, `{rps:rps_mini-freq}`, exit 3); SAM's
//!   `@PG CL:` tag (the program's path) is left out on both sides.
//! - Linux, item F1c-1 (`tests/fixtures/strategy/f1c1_cases.tsv` and `tests/fixtures/strategy/f1c1/`):
//!   byte-for-byte comparison against frozen official NCBI BLAST+ 2.17.0 outputs (mapped via
//!   `losat::wording::losat_output_bytes`) at 1 and 4 threads across all 8 programs, covering:
//!   - `2>&1` (`merged`) strategy write failures (`/dev/full` and `RLIMIT_FSIZE=3000`) for
//!     `blastp`, `tblastn`, `psiblast`, `rpsblast` outfmt `0..=4` and all programs across formats;
//!   - `/dev/full` and `RLIMIT_FSIZE` (`100`, `3000`, `5000`, `10000`) strategy failures, including
//!     4-line `Close` failure chains, subsequent-batch `write fault`, `-outfmt 11` error archives,
//!     and large single-batch requests (> 8,191 B) faulting at `byte 12128` (`ncbieaa`) or
//!     `line N: <stack>: write fault` (`ncbi2na` `~ByteBlock()` unwind);
//!   - pipe shared sinks (`/dev/stdout`, `-out /dev/stdout -export_search_strategy /dev/stdout`,
//!     `/dev/stdout -out F`, and `blastx`/`rpstblastn` held `outfmt 5/15/16` interleaving);
//!   - regular-file, `./F`, symlink (`L -> F`), `/dev/stdout` file, and `>>` append (`dsoapp` /
//!     `bothapp`, where `/dev/stdout` opens `O_TRUNC` and erases pre-existing `PRE\n`, matching
//!     NCBI's output starting with `Blast4-request ::= {`);
//!   - `803.7` replaced-byte title interleaving on `2>&1` (both before and after the end of the
//!     first `COStreamBuffer` piece, its 4,096 B buffer less the 80 B it keeps back);
//!   - stdout redirected to `/dev/full` with `-export_search_strategy /dev/stdout` (`dsofull`:
//!     exit 6 for outfmt 0, SIGABRT with Close failure chain + `std::__ios_failure` for tabular /
//!     XML / archive / organism reports);
//!   - blastn `-subject` XML2 and JSON documents (outfmt 16, 15) of three batches (`later`): the
//!     document's start before a later batch's strategy write faults on `2>&1` (`fsz3072m`: the
//!     second batch's `Close` failure chain, the third batch's `write fault`), and between the
//!     first and second requests on `-export_search_strategy /dev/stdout` when the second
//!     request's `803.7` post makes standard output write it (`dsp`).
//! - Linux, both tables: where NCBI posts the strategy's failed write and ends with exit status
//!   0, LOSAT's run ends with exit status 6 and "BLAST failed to write output"
//!   (`WRITE_FAILURE_ROWS`, `failed_write_form`); the other bytes are NCBI's. Without a row:
//!   `-export_search_strategy -` with `-out F` on a standard output on `/dev/full` or a closed
//!   pipe ends the same way in every program, `F` the written run's report or its start.

#[cfg(target_os = "linux")]
use std::path::Path;
use std::path::PathBuf;
use std::process::{Command, Stdio};

mod temp_support;
#[cfg(target_os = "linux")]
use temp_support::empty_home;
use temp_support::NULL_DEVICE;

const BIN: &str = env!("CARGO_BIN_EXE_losat");

const BATCHES: [(&str, &str, &str, &str); 5] = [
    (
        "blastn",
        "tests/fasta/outfmt11/arch_batches.fna",
        "tests/fasta/outfmt11/arch_s.fna",
        "500",
    ),
    (
        "blastp",
        "tests/fasta/outfmt11/arch_bp_batches.faa",
        "tests/fasta/outfmt11/arch_bp_s.faa",
        "150",
    ),
    (
        "blastx",
        "tests/fasta/outfmt11/arch_bx_batches.fna",
        "tests/fasta/outfmt11/arch_bx_s.faa",
        "200",
    ),
    (
        "tblastn",
        "tests/fasta/outfmt11/arch_tbn_batches.faa",
        "tests/fasta/outfmt11/arch_tbn_s.fna",
        "150",
    ),
    (
        "tblastx",
        "tests/fasta/outfmt11/arch_tbx_batches.fna",
        "tests/fasta/outfmt11/arch_tbx_s.fna",
        "200",
    ),
];

fn engine() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn clean_env(cmd: &mut Command) {
    cmd.env("BLAST_USAGE_REPORT", "false")
        .env("LOSAT_BLASTX_WORKER_LOG", NULL_DEVICE);
    for (name, _) in std::env::vars() {
        if name.starts_with("LOSAT_X_")
            || name.starts_with("NCBI")
            || matches!(
                name.as_str(),
                "ARCHIVE_FORMAT" | "BATCH_SIZE" | "CHUNK_SIZE" | "BLASTDB" | "PRE_FETCH_SEQS_LIMIT"
            )
        {
            cmd.env_remove(name);
        }
    }
}

fn clean_command(program: &str) -> Command {
    let mut cmd = Command::new(BIN);
    cmd.current_dir(engine()).arg(program).stdin(Stdio::null());
    clean_env(&mut cmd);
    cmd
}

fn temp_run_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "losat_f1c1_{tag}_{}_{:?}",
        std::process::id(),
        std::thread::current().id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// Shared file sinks (`-out F -export_search_strategy F` and `./F`) produce identical bytes at
/// 1, 4, and 8 threads across platforms.
#[test]
fn same_file_and_dot_alias_match_across_threads() {
    let dir = temp_run_dir("same_dot");
    for (prog, q, s, bsz) in BATCHES {
        let mut baseline: Option<Vec<u8>> = None;
        for threads in ["1", "4", "8"] {
            let f = dir.join(format!("{prog}_t{threads}.out"));
            let out = clean_command(prog)
                .env("BATCH_SIZE", bsz)
                .args(["-query", q, "-subject", s, "-outfmt", "6"])
                .args(["-num_threads", threads])
                .arg("-out")
                .arg(&f)
                .arg("-export_search_strategy")
                .arg(&f)
                .output()
                .expect("run losat");
            assert_eq!(
                out.status.code(),
                Some(0),
                "{prog} t={threads} stderr={}",
                String::from_utf8_lossy(&out.stderr)
            );
            assert!(out.stdout.is_empty());
            assert!(out.stderr.is_empty());
            let bytes = std::fs::read(&f).unwrap();
            assert!(!bytes.is_empty());
            match &baseline {
                None => baseline = Some(bytes),
                Some(want) => assert_eq!(&bytes, want, "{prog} t={threads} differed from t=1"),
            }
        }
        let dot_f = dir.join(format!("{prog}_dot.out"));
        let dot_alias = dir.join(".").join(format!("{prog}_dot.out"));
        let out = clean_command(prog)
            .env("BATCH_SIZE", bsz)
            .args([
                "-query",
                q,
                "-subject",
                s,
                "-outfmt",
                "6",
                "-num_threads",
                "1",
            ])
            .arg("-out")
            .arg(&dot_f)
            .arg("-export_search_strategy")
            .arg(&dot_alias)
            .output()
            .expect("run losat dot");
        assert_eq!(out.status.code(), Some(0));
        assert_eq!(
            std::fs::read(&dot_f).unwrap(),
            baseline.as_deref().unwrap(),
            "{prog} ./ alias differed"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// `-export_search_strategy -` writes the requests into the report's own standard output (NCBI's
/// `cout`), with the same bytes at 1, 4, and 8 threads across platforms.
#[test]
fn dash_standard_output_matches_across_threads() {
    for (prog, q, s, bsz) in BATCHES {
        let mut baseline: Option<Vec<u8>> = None;
        for threads in ["1", "4", "8"] {
            let out = clean_command(prog)
                .env("BATCH_SIZE", bsz)
                .args(["-query", q, "-subject", s, "-outfmt", "6"])
                .args(["-num_threads", threads])
                .args(["-export_search_strategy", "-"])
                .output()
                .expect("run losat");
            assert_eq!(
                out.status.code(),
                Some(0),
                "{prog} t={threads} stderr={}",
                String::from_utf8_lossy(&out.stderr)
            );
            assert!(out.stderr.is_empty());
            assert!(
                out.stdout.starts_with(b"Blast4-request ::= {"),
                "{prog} t={threads}: the first request comes first"
            );
            match &baseline {
                None => baseline = Some(out.stdout),
                Some(want) => assert_eq!(&out.stdout, want, "{prog} t={threads} differed from t=1"),
            }
        }
    }
}

/// `-export_search_strategy -` with the report in `-out F`, on a standard output that fails
/// (`/dev/full`; a pipe whose reader is closed, where NCBI BLAST+ 2.17.0 dies of `SIGPIPE`), in
/// every program: the run ends with exit status 6 and "BLAST failed to write output" once, after
/// NCBI's posts of the strategy's failed write, and `F` holds the report of the run whose standard
/// output is written, or the start of it (Owner decision RGCUT-1, 2026-12-04).
#[cfg(target_os = "linux")]
#[test]
fn a_strategy_on_a_failing_standard_output_ends_with_an_error() {
    let dir = temp_run_dir("dash_fail");
    for (prog, q, s, bsz) in BATCHES {
        let run = |stdout: Stdio, out: &Path| {
            clean_command(prog)
                .env("BATCH_SIZE", bsz)
                .args(["-query", q, "-subject", s, "-outfmt", "6"])
                .arg("-out")
                .arg(out)
                .args(["-export_search_strategy", "-"])
                .stdout(stdout)
                .stderr(Stdio::piped())
                .output()
                .expect("run losat")
        };
        let written = dir.join(format!("{prog}.ok.o6"));
        let ok = run(Stdio::piped(), &written);
        assert_eq!(ok.status.code(), Some(0), "{prog}: the written run");
        let report = std::fs::read(&written).unwrap();
        let sinks: [(&str, &str, fn() -> Stdio); 2] = [
            ("/dev/full", "full", || {
                std::fs::OpenOptions::new()
                    .write(true)
                    .open("/dev/full")
                    .unwrap()
                    .into()
            }),
            ("closed pipe", "pipe", crate::closed_pipe::closed_pipe),
        ];
        for (sink, tag, stdout) in sinks {
            let out = dir.join(format!("{prog}.{tag}.o6"));
            let failed = run(stdout(), &out);
            let stderr = String::from_utf8_lossy(&failed.stderr);
            assert_eq!(failed.status.code(), Some(6), "{prog} {sink}: {stderr}");
            let posts = stderr
                .strip_suffix("BLAST failed to write output\n")
                .unwrap_or_else(|| panic!("{prog} {sink}: {stderr}"));
            assert!(
                posts.contains("(802.") && !posts.contains("BLAST failed to write output"),
                "{prog} {sink}: NCBI's posts of the failed write, then LOSAT's end once: {stderr}"
            );
            let got = std::fs::read(&out).unwrap_or_default();
            assert!(
                report.starts_with(&got),
                "{prog} {sink}: the report ({} B) is the written run's ({} B) or its start",
                got.len(),
                report.len()
            );
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[cfg(target_os = "linux")]
mod ncbi_frozen {
    use super::*;
    use std::io::Read;
    use std::os::unix::fs::MetadataExt;
    use std::os::unix::process::ExitStatusExt;

    struct Case {
        name: String,
        program: String,
        env: Vec<(String, String)>,
        stdout: String,
        fsize: Option<String>,
        setup: String,
        args: Vec<String>,
        rc: String,
    }

    /// A table of frozen cases: `<table>_cases.tsv` and the gzipped bytes in `<table>/`.
    #[derive(Clone, Copy)]
    struct Table(&'static str);

    /// The text with which LOSAT ends a run whose output it failed to write
    /// (`cli::NativeError::write_failure`).
    const WRITE_FAILURE_TEXT: &[u8] = b"BLAST failed to write output\n";

    /// Whether row `name` of `table` is one whose search strategy fails to reach its file or
    /// stream where NCBI BLAST+ 2.17.0 ends with exit status 0 (`WRITE_FAILURE_ROWS`).
    fn write_failure_row(table: Table, name: &str) -> bool {
        WRITE_FAILURE_ROWS.contains(&(table.0, name))
    }

    /// The rows whose search strategy fails to reach its file or stream (`/dev/full`, a file at
    /// its size limit, `-` on a standard output that fails) where NCBI BLAST+ 2.17.0 posts the
    /// failure and ends with exit status 0: LOSAT's run ends with exit status 6 and "BLAST failed
    /// to write output" after NCBI's standard error, on standard output where the row merges the
    /// two (`cli::NativeError::write_failure`; Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A);
    /// its other bytes are NCBI's.
    const WRITE_FAILURE_ROWS: &[(&str, &str)] = &[
        ("f1c1", "big.blastn.f11.fsz10000"),
        ("f1c1", "big.blastn.f11.full"),
        ("f1c1", "big.blastn.f6.fsz10000"),
        ("f1c1", "big.blastn.f6.full"),
        ("f1c1", "big.blastp.f0.fsz10000"),
        ("f1c1", "big.blastp.f0.fsz3000"),
        ("f1c1", "big.blastp.f0.full"),
        ("f1c1", "big.blastp.f11.fsz10000"),
        ("f1c1", "big.blastp.f11.fsz3000"),
        ("f1c1", "big.blastp.f11.full"),
        ("f1c1", "big.blastp.f6.fsz10000"),
        ("f1c1", "big.blastp.f6.fsz3000"),
        ("f1c1", "big.blastp.f6.full"),
        ("f1c1", "big.blastx.f11.fsz10000"),
        ("f1c1", "big.blastx.f11.full"),
        ("f1c1", "big.blastx.f6.fsz10000"),
        ("f1c1", "big.blastx.f6.full"),
        ("f1c1", "big.rpsblast.f11.fsz10000"),
        ("f1c1", "big.rpsblast.f11.full"),
        ("f1c1", "big.rpsblast.f6.fsz10000"),
        ("f1c1", "big.rpsblast.f6.full"),
        ("f1c1", "big.tblastn.f0.fsz10000"),
        ("f1c1", "big.tblastn.f0.fsz3000"),
        ("f1c1", "big.tblastn.f0.full"),
        ("f1c1", "big.tblastn.f11.fsz10000"),
        ("f1c1", "big.tblastn.f11.fsz3000"),
        ("f1c1", "big.tblastn.f11.full"),
        ("f1c1", "big.tblastn.f6.fsz10000"),
        ("f1c1", "big.tblastn.f6.fsz3000"),
        ("f1c1", "big.tblastn.f6.full"),
        ("f1c1", "fail.blastn.f0.fsz100"),
        ("f1c1", "fail.blastn.f0.full"),
        ("f1c1", "fail.blastn.f11.fsz100"),
        ("f1c1", "fail.blastn.f11.full"),
        ("f1c1", "fail.blastn.f18.full"),
        ("f1c1", "fail.blastn.f5.full"),
        ("f1c1", "fail.blastn.f6.fsz100"),
        ("f1c1", "fail.blastn.f6.full"),
        ("f1c1", "fail.blastn.f7.full"),
        ("f1c1", "fail.blastp.f0.fsz100"),
        ("f1c1", "fail.blastp.f0.full"),
        ("f1c1", "fail.blastp.f11.fsz100"),
        ("f1c1", "fail.blastp.f11.full"),
        ("f1c1", "fail.blastp.f18.full"),
        ("f1c1", "fail.blastp.f5.full"),
        ("f1c1", "fail.blastp.f6.fsz100"),
        ("f1c1", "fail.blastp.f6.full"),
        ("f1c1", "fail.blastp.f7.full"),
        ("f1c1", "fail.blastx.f0.full"),
        ("f1c1", "fail.blastx.f11.full"),
        ("f1c1", "fail.blastx.f6.full"),
        ("f1c1", "fail.psiblast.f0.fsz100"),
        ("f1c1", "fail.psiblast.f0.fsz5000"),
        ("f1c1", "fail.psiblast.f0.full"),
        ("f1c1", "fail.psiblast.f11.fsz100"),
        ("f1c1", "fail.psiblast.f11.fsz5000"),
        ("f1c1", "fail.psiblast.f11.full"),
        ("f1c1", "fail.psiblast.f5.full"),
        ("f1c1", "fail.psiblast.f6.fsz100"),
        ("f1c1", "fail.psiblast.f6.fsz5000"),
        ("f1c1", "fail.psiblast.f6.full"),
        ("f1c1", "fail.psiblast.f7.full"),
        ("f1c1", "fail.rpsblast.f0.full"),
        ("f1c1", "fail.rpsblast.f11.full"),
        ("f1c1", "fail.rpsblast.f6.full"),
        ("f1c1", "fail.rpstblastn.f0.full"),
        ("f1c1", "fail.rpstblastn.f11.full"),
        ("f1c1", "fail.rpstblastn.f6.full"),
        ("f1c1", "fail.tblastn.f0.fsz100"),
        ("f1c1", "fail.tblastn.f0.full"),
        ("f1c1", "fail.tblastn.f11.fsz100"),
        ("f1c1", "fail.tblastn.f11.full"),
        ("f1c1", "fail.tblastn.f18.full"),
        ("f1c1", "fail.tblastn.f5.full"),
        ("f1c1", "fail.tblastn.f6.fsz100"),
        ("f1c1", "fail.tblastn.f6.full"),
        ("f1c1", "fail.tblastn.f7.full"),
        ("f1c1", "fail.tblastx.f0.full"),
        ("f1c1", "fail.tblastx.f11.full"),
        ("f1c1", "fail.tblastx.f6.full"),
        ("f1c1", "held.blastx.f5.full"),
        ("f1c1", "held.rpstblastn.f5.full"),
        ("f1c1", "later.blastn.f15.fsz3072m"),
        ("f1c1", "later.blastn.f16.fsz3072m"),
        ("f1c1", "m.blastn.f0.fsz3000m"),
        ("f1c1", "m.blastn.f0.fullm"),
        ("f1c1", "m.blastn.f11.fullm"),
        ("f1c1", "m.blastn.f5.fullm"),
        ("f1c1", "m.blastn.f6.fsz3000m"),
        ("f1c1", "m.blastn.f6.fullm"),
        ("f1c1", "m.blastp.f0.fsz3000m"),
        ("f1c1", "m.blastp.f0.fullm"),
        ("f1c1", "m.blastp.f1.fsz3000m"),
        ("f1c1", "m.blastp.f1.fullm"),
        ("f1c1", "m.blastp.f11.fullm"),
        ("f1c1", "m.blastp.f2.fsz3000m"),
        ("f1c1", "m.blastp.f2.fullm"),
        ("f1c1", "m.blastp.f3.fsz3000m"),
        ("f1c1", "m.blastp.f3.fullm"),
        ("f1c1", "m.blastp.f4.fsz3000m"),
        ("f1c1", "m.blastp.f4.fullm"),
        ("f1c1", "m.blastp.f5.fullm"),
        ("f1c1", "m.blastp.f6.fullm"),
        ("f1c1", "m.blastp.f7.fullm"),
        ("f1c1", "m.blastx.f0.fsz3000m"),
        ("f1c1", "m.blastx.f0.fullm"),
        ("f1c1", "m.blastx.f11.fullm"),
        ("f1c1", "m.blastx.f5.fullm"),
        ("f1c1", "m.blastx.f6.fsz3000m"),
        ("f1c1", "m.blastx.f6.fullm"),
        ("f1c1", "m.psiblast.f0.fsz3000m"),
        ("f1c1", "m.psiblast.f0.fullm"),
        ("f1c1", "m.psiblast.f11.fullm"),
        ("f1c1", "m.psiblast.f5.fullm"),
        ("f1c1", "m.psiblast.f6.fullm"),
        ("f1c1", "m.psiblast.f7.fullm"),
        ("f1c1", "m.rpsblast.f0.fsz3000m"),
        ("f1c1", "m.rpsblast.f0.fullm"),
        ("f1c1", "m.rpsblast.f1.fsz3000m"),
        ("f1c1", "m.rpsblast.f1.fullm"),
        ("f1c1", "m.rpsblast.f11.fullm"),
        ("f1c1", "m.rpsblast.f2.fsz3000m"),
        ("f1c1", "m.rpsblast.f2.fullm"),
        ("f1c1", "m.rpsblast.f3.fsz3000m"),
        ("f1c1", "m.rpsblast.f3.fullm"),
        ("f1c1", "m.rpsblast.f4.fsz3000m"),
        ("f1c1", "m.rpsblast.f4.fullm"),
        ("f1c1", "m.rpsblast.f5.fullm"),
        ("f1c1", "m.rpsblast.f6.fullm"),
        ("f1c1", "m.rpsblast.f7.fullm"),
        ("f1c1", "m.rpstblastn.f0.fsz3000m"),
        ("f1c1", "m.rpstblastn.f0.fullm"),
        ("f1c1", "m.rpstblastn.f11.fullm"),
        ("f1c1", "m.rpstblastn.f5.fullm"),
        ("f1c1", "m.rpstblastn.f6.fsz3000m"),
        ("f1c1", "m.rpstblastn.f6.fullm"),
        ("f1c1", "m.tblastn.f0.fsz3000m"),
        ("f1c1", "m.tblastn.f0.fullm"),
        ("f1c1", "m.tblastn.f1.fsz3000m"),
        ("f1c1", "m.tblastn.f1.fullm"),
        ("f1c1", "m.tblastn.f11.fullm"),
        ("f1c1", "m.tblastn.f2.fsz3000m"),
        ("f1c1", "m.tblastn.f2.fullm"),
        ("f1c1", "m.tblastn.f3.fsz3000m"),
        ("f1c1", "m.tblastn.f3.fullm"),
        ("f1c1", "m.tblastn.f4.fsz3000m"),
        ("f1c1", "m.tblastn.f4.fullm"),
        ("f1c1", "m.tblastn.f5.fullm"),
        ("f1c1", "m.tblastn.f6.fullm"),
        ("f1c1", "m.tblastn.f7.fullm"),
        ("f1c1", "m.tblastx.f0.fsz3000m"),
        ("f1c1", "m.tblastx.f0.fullm"),
        ("f1c1", "m.tblastx.f11.fullm"),
        ("f1c1", "m.tblastx.f5.fullm"),
        ("f1c1", "m.tblastx.f6.fsz3000m"),
        ("f1c1", "m.tblastx.f6.fullm"),
        ("f1c1", "postpiece.blastp.f0.fullm"),
        ("f1c1", "postpiece.blastp.f6.fullm"),
        ("f1c2", "stratfull.psiblast.pssm2.f0"),
        ("f1c2", "stratfullm.psiblast.pssm2.f0"),
    ];

    /// The start of a `-outfmt 11` archive.
    const ARCHIVE_START: &[u8] = b"Blast4-archive ::= {\n";

    /// The end of the messages of an error archive and of the archive.
    const ARCHIVE_MESSAGES_END: &[u8] = b"    }\n  }\n}\n";

    /// The message of LOSAT's failed write in an archive.
    const ARCHIVE_FAILED_WRITE_MESSAGE: &[u8] =
        b"    },\n    {\n      code 2,\n      message \"BLAST failed to write output\"\n";

    /// The error archive of that message alone.
    const FAILED_WRITE_ARCHIVE: &[u8] = b"Blast4-archive ::= {\n  request {\n    body get-request-info {\n      request-id \"Error\"\n    }\n  },\n  results {\n  },\n  messages {\n    {\n      code 2,\n      message \"BLAST failed to write output\"\n    }\n  }\n}\n";

    /// LOSAT's bytes of stream `ncbi` (NCBI's standard output or file `F`) in a write-failure
    /// row (`WRITE_FAILURE_ROWS`), its standard error on it where `merged`: the stream's last
    /// `-outfmt 11` archive, where it is NCBI's error archive of the failure, gains the message
    /// "BLAST failed to write output", which the run posts before it (`error_lines`); where it
    /// is a whole archive (the failure posted at the strategy's close, the run gone on), the
    /// post and the error archive of that message alone follow it; a stream without an archive
    /// ends with the post.
    fn failed_write_form(ncbi: &[u8], merged: bool) -> Vec<u8> {
        let post: &[u8] = if merged { WRITE_FAILURE_TEXT } else { b"" };
        let last_archive = ncbi
            .windows(ARCHIVE_START.len())
            .rposition(|window| window == ARCHIVE_START);
        let Some(at) = last_archive else {
            return [ncbi, post].concat();
        };
        let archive = &ncbi[at..];
        let error_archive = archive
            .windows(b"request-id \"Error\"".len())
            .any(|window| window == b"request-id \"Error\"");
        if error_archive && archive.ends_with(ARCHIVE_MESSAGES_END) {
            let messages_end = ncbi.len() - ARCHIVE_MESSAGES_END.len();
            [
                &ncbi[..at],
                post,
                &ncbi[at..messages_end],
                ARCHIVE_FAILED_WRITE_MESSAGE,
                ARCHIVE_MESSAGES_END,
            ]
            .concat()
        } else {
            [ncbi, post, FAILED_WRITE_ARCHIVE].concat()
        }
    }

    fn fixtures_dir() -> PathBuf {
        engine().join("tests/fixtures/strategy")
    }

    fn parse_cases(table: Table) -> Vec<Case> {
        let file = format!("{}_cases.tsv", table.0);
        let text = std::fs::read_to_string(fixtures_dir().join(&file)).expect(&file);
        let mut out = Vec::new();
        for line in text.lines() {
            if line.is_empty() || line.starts_with('#') || line.starts_with("name\t") {
                continue;
            }
            let cells: Vec<&str> = line.split('\t').collect();
            assert_eq!(cells.len(), 8, "bad {file} row: {line}");
            let env = if cells[2] == "-" {
                Vec::new()
            } else {
                cells[2]
                    .split(',')
                    .map(|item| {
                        let (k, v) = item.split_once('=').expect("KEY=VAL");
                        (k.to_string(), v.to_string())
                    })
                    .collect()
            };
            out.push(Case {
                name: cells[0].to_string(),
                program: cells[1].to_string(),
                env,
                stdout: cells[3].to_string(),
                fsize: (cells[4] != "-").then(|| cells[4].to_string()),
                setup: cells[5].to_string(),
                args: cells[6].split(' ').map(str::to_string).collect(),
                rc: cells[7].to_string(),
            });
        }
        out
    }

    fn inflate_rps(spec: &str, dir: &Path) -> PathBuf {
        // `NAMES-EXT`: the databases without their files of extension EXT (`rps_mini-freq`: no
        // frequency ratios), as `export_search_strategy.rs` reads it.
        let (spec, drop) = match spec.split_once('-') {
            Some((names, extension)) => (names, Some(format!(".{extension}"))),
            None => (spec, None),
        };
        let target = dir.join("rpsdb");
        std::fs::create_dir_all(&target).unwrap();
        let src = engine().join("tests/db_search/rps");
        for entry in std::fs::read_dir(&src).unwrap() {
            let file = entry.unwrap().file_name().to_string_lossy().into_owned();
            let Some(stem) = file.strip_suffix(".gz") else {
                continue;
            };
            if !spec
                .split('+')
                .any(|name| stem.starts_with(&format!("{name}.")))
                || drop
                    .as_deref()
                    .is_some_and(|extension| stem.ends_with(extension))
            {
                continue;
            }
            let mut bytes = Vec::new();
            flate2::read::GzDecoder::new(std::fs::File::open(src.join(&file)).unwrap())
                .read_to_end(&mut bytes)
                .unwrap();
            std::fs::write(target.join(stem), bytes).unwrap();
        }
        target
    }

    fn frozen(table: Table, name: &str, ext: &str) -> Option<Vec<u8>> {
        let path = fixtures_dir()
            .join(table.0)
            .join(format!("{name}.{ext}.gz"));
        let file = std::fs::File::open(path).ok()?;
        let mut bytes = Vec::new();
        flate2::read::GzDecoder::new(file)
            .read_to_end(&mut bytes)
            .expect("inflate frozen fixture");
        Some(bytes)
    }

    /// The bytes without SAM's `@PG` CL tag (the program's path and arguments): from the `\tCL:`
    /// after `\n@PG\tID:0\tVN:` up to the line's `\tPN:` (`import_search_strategy.rs`'s rule).
    fn without_sam_cl(document: &[u8]) -> Vec<u8> {
        let find = |needle: &[u8], from: usize| {
            document
                .get(from..)?
                .windows(needle.len())
                .position(|window| window == needle)
                .map(|at| at + from)
        };
        let Some(pg) = find(b"\n@PG\tID:0\tVN:", 0) else {
            return document.to_vec();
        };
        let line_end = find(b"\n", pg + 1).unwrap_or(document.len());
        let Some(cl) = find(b"\tCL:", pg + 1).filter(|&at| at < line_end) else {
            return document.to_vec();
        };
        let Some(pn) = find(b"\tPN:", cl).filter(|&at| at < line_end) else {
            return document.to_vec();
        };
        [&document[..cl], &document[pn..]].concat()
    }

    fn map_ncbi(bytes: Vec<u8>) -> Vec<u8> {
        crate::outfmt11_blastx::expected_losat_bytes(bytes)
    }

    /// The folder name of setup `e9` (`d` and the byte 0xE9, not UTF-8), which `{e9}` in an
    /// argument stands for.
    const E9_FOLDER: &[u8] = b"d\xe9";

    /// An argument of a row: `{e9}` becomes `E9_FOLDER`.
    fn os_arg(text: &str) -> std::ffi::OsString {
        use std::os::unix::ffi::OsStringExt;
        let parts: Vec<&[u8]> = text.split("{e9}").map(str::as_bytes).collect();
        std::ffi::OsString::from_vec(parts.join(E9_FOLDER))
    }

    fn run_case(table: Table, case: &Case, threads: &str, root: &Path, rps_shared: &Path) {
        let dir = root.join(format!("{}_t{threads}", case.name));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let f_path = dir.join("F");
        let dot_path = format!("{}/./F", dir.display());
        let lnk_path = dir.join("L");
        if case.setup == "symlink" {
            std::fs::write(&f_path, b"").unwrap();
            std::os::unix::fs::symlink("F", &lnk_path).unwrap();
        }
        // Setup `e9`: the run's folder is the working folder, with the engine's `tests` and a
        // link `d\xe9` to its `tests/db_search` in it, so that `-db {e9}/paja` names a database
        // whose name NCBI posts (`803.7`) where it writes the request; the post shows the name
        // as given, the same on every machine.
        let e9 = case.setup == "e9";
        if e9 {
            use std::os::unix::ffi::OsStrExt;
            std::os::unix::fs::symlink(engine().join("tests"), dir.join("tests")).unwrap();
            std::os::unix::fs::symlink(
                engine().join("tests/db_search"),
                dir.join(std::ffi::OsStr::from_bytes(E9_FOLDER)),
            )
            .unwrap();
        }

        let uses_f = case
            .args
            .iter()
            .any(|a| a.contains("{f}") || a.contains("{dot}") || a.contains("{lnk}"));
        let mut argv: Vec<std::ffi::OsString> = Vec::with_capacity(case.args.len() + 3);
        argv.push(case.program.clone().into());
        for a in &case.args {
            argv.push(os_arg(
                &a.replace("{f}", f_path.to_str().unwrap())
                    .replace("{dot}", &dot_path)
                    .replace("{lnk}", lnk_path.to_str().unwrap()),
            ));
        }
        argv.push("-num_threads".into());
        argv.push(threads.into());

        let mut cmd = match (case.stdout.as_str(), case.fsize.as_deref()) {
            ("merged", Some(limit)) => {
                let mut c = Command::new("sh");
                c.arg("-c")
                    .arg(r#"trap '' XFSZ; l=$1; shift; exec prlimit --fsize="$l" -- "$@" 2>&1"#)
                    .arg("sh")
                    .arg(limit)
                    .arg(BIN)
                    .args(&argv);
                c
            }
            ("merged", None) => {
                let mut c = Command::new("sh");
                c.arg("-c")
                    .arg(r#"exec "$@" 2>&1"#)
                    .arg("sh")
                    .arg(BIN)
                    .args(&argv);
                c
            }
            ("pipe", Some(limit)) => {
                let mut c = Command::new("sh");
                c.arg("-c")
                    .arg(r#"trap '' XFSZ; l=$1; shift; exec prlimit --fsize="$l" -- "$@""#)
                    .arg("sh")
                    .arg(limit)
                    .arg(BIN)
                    .args(&argv);
                c
            }
            (_, None) => {
                let mut c = Command::new(BIN);
                c.args(&argv);
                c
            }
            (other, Some(limit)) => panic!("unsupported stdout={other} with fsize={limit}"),
        };
        cmd.current_dir(if e9 { dir.clone() } else { engine() })
            .stdin(Stdio::null());
        clean_env(&mut cmd);
        empty_home(&mut cmd, &dir);
        for (k, v) in &case.env {
            let val = if let Some(spec) = v.strip_prefix("{rps:").and_then(|s| s.strip_suffix('}'))
            {
                if spec == "rps_mini" {
                    rps_shared.to_str().unwrap().to_string()
                } else {
                    inflate_rps(spec, &dir).to_str().unwrap().to_string()
                }
            } else {
                v.clone()
            };
            cmd.env(k, val);
        }

        let so_path = dir.join("stdout.out");
        let out_file = match case.stdout.as_str() {
            "pipe" | "merged" => None,
            "file" => Some(std::fs::File::create(&so_path).unwrap()),
            "append" => {
                std::fs::write(&so_path, b"PRE\n").unwrap();
                Some(
                    std::fs::OpenOptions::new()
                        .append(true)
                        .open(&so_path)
                        .unwrap(),
                )
            }
            "full" => Some(
                std::fs::OpenOptions::new()
                    .write(true)
                    .open("/dev/full")
                    .unwrap(),
            ),
            other => panic!("unknown stdout mode: {other}"),
        };
        if let Some(f) = out_file {
            cmd.stdout(Stdio::from(f));
        }
        let output = cmd.output().expect("run losat");

        let label = format!("{} (threads={threads})", case.name);
        let got_rc = match output.status.code() {
            Some(code) => code.to_string(),
            None => format!("sig:{}", output.status.signal().unwrap_or(0)),
        };
        let mut got_out = match case.stdout.as_str() {
            "file" | "append" => std::fs::read(&so_path).unwrap(),
            "full" => Vec::new(),
            _ => output.stdout,
        };
        let mut got_err = output.stderr;
        if case.fsize.is_some() {
            if case.stdout == "merged" {
                got_out = crate::llvm_profile::without_profile_errors(&got_out);
            } else {
                got_err = crate::llvm_profile::without_profile_errors(&got_err);
            }
        }

        let failed_write = write_failure_row(table, &case.name);
        let want_rc = if failed_write {
            assert_eq!(
                case.rc, "0",
                "{label}: NCBI's exit status of a write-failure row"
            );
            "6"
        } else {
            case.rc.as_str()
        };
        assert_eq!(
            got_rc,
            want_rc,
            "{label}: exit status; stderr={}",
            String::from_utf8_lossy(&got_err)
        );
        let merged = case.stdout == "merged";

        let sam = case
            .args
            .windows(2)
            .any(|pair| pair[0] == "-outfmt" && pair[1] == "17");
        let sam_form = |bytes: Vec<u8>| if sam { without_sam_cl(&bytes) } else { bytes };
        let got_out = sam_form(got_out);
        let mut want_out = sam_form(map_ncbi(
            frozen(table, &case.name, "out").unwrap_or_default(),
        ));
        if failed_write {
            want_out = failed_write_form(&want_out, merged);
        }
        assert!(
            got_out == want_out,
            "{label}: stdout differs ({} B vs NCBI {} B): {}",
            got_out.len(),
            want_out.len(),
            crate::outfmt11_blastx::first_difference(&got_out, &want_out)
        );

        let mut want_err = map_ncbi(frozen(table, &case.name, "err").unwrap_or_default());
        if failed_write && !merged {
            want_err.extend_from_slice(WRITE_FAILURE_TEXT);
        }
        assert!(
            got_err == want_err,
            "{label}: stderr differs ({} B vs NCBI {} B): {}",
            got_err.len(),
            want_err.len(),
            crate::outfmt11_blastx::first_difference(&got_err, &want_err)
        );

        if uses_f {
            let got_file = std::fs::read(&f_path).ok().map(sam_form);
            let want_file = frozen(table, &case.name, "file")
                .map(map_ncbi)
                .map(sam_form)
                .map(|file| {
                    if failed_write {
                        failed_write_form(&file, false)
                    } else {
                        file
                    }
                });
            assert_eq!(
                got_file.is_some(),
                want_file.is_some(),
                "{label}: file presence mismatch"
            );
            if let (Some(got), Some(want)) = (&got_file, &want_file) {
                assert!(
                    got == want,
                    "{label}: file F differs ({} B vs NCBI {} B): {}",
                    got.len(),
                    want.len(),
                    crate::outfmt11_blastx::first_difference(got, want)
                );
            }
        }

        // Explicitly confirm `dsoapp`/`bothapp` matches NCBI's `/dev/stdout` O_TRUNC behavior
        // (erasing pre-existing `PRE\n`; for `dsoapp`, `cout` appends after the strategy so output
        // begins with `Blast4-request ::= {`, whereas `bothapp` also opens `-out /dev/stdout` at 0);
        // `dashapp` (`-`, `cout` alone) keeps `PRE\n` and appends.
        if case.stdout == "append" && case.name.starts_with("dashapp.") {
            assert!(
                got_out.starts_with(b"PRE\nBlast4-request ::= {"),
                "{label}: expected cout to append after PRE\\n"
            );
        } else if case.stdout == "append" {
            assert!(
                !got_out.starts_with(b"PRE\n"),
                "{label}: expected /dev/stdout O_TRUNC to erase PRE\\n"
            );
            if case.name.starts_with("dsoapp.") {
                assert!(
                    got_out.starts_with(b"Blast4-request ::= {"),
                    "{label}: expected dsoapp output to begin with Blast4-request ::= {{"
                );
            }
        }

        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Every case of `table` at 1 and 4 threads (at least `min` cases).
    fn frozen_cases_match_ncbi(table: Table, min: usize) {
        let cases = parse_cases(table);
        assert!(
            cases.len() >= min,
            "expected the full {} frozen matrix",
            table.0
        );
        let root = temp_run_dir(&format!("frozen_ncbi_{}", table.0));
        assert_eq!(
            std::fs::metadata(&root).unwrap().blksize(),
            4096,
            "file/append rows require a temporary directory with 4096-byte blocks"
        );
        let rps_shared = inflate_rps("rps_mini", &root);
        let work: Vec<(&Case, &str)> = cases
            .iter()
            .flat_map(|case| [(case, "1"), (case, "4")])
            .collect();
        let next = std::sync::atomic::AtomicUsize::new(0);
        let workers = std::thread::available_parallelism().map_or(4, |n| n.get().clamp(1, 4));
        std::thread::scope(|scope| {
            for _ in 0..workers {
                scope.spawn(|| loop {
                    let idx = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let Some(&(case, threads)) = work.get(idx) else {
                        break;
                    };
                    run_case(table, case, threads, &root, &rps_shared);
                });
            }
        });
        let _ = std::fs::remove_dir_all(&root);
    }

    #[test]
    fn f1c1_frozen_cases_match_ncbi_at_1_and_4_threads() {
        frozen_cases_match_ncbi(Table("f1c1"), 250);
    }

    #[test]
    fn f1c2_frozen_cases_match_ncbi_at_1_and_4_threads() {
        frozen_cases_match_ncbi(Table("f1c2"), 250);
    }
}
