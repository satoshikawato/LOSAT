//! The score-only extension kernel of blastn's preliminary gapped stage (`LOSAT_X_DPNTSO`, in the
//! strict set; `src/utils/x_xdrop_ntso.rs`) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3033-3194
//! The switch chooses between two vector forms of `s_BlastAlignPackedNucl` on aarch64 and on x86-64
//! CPUs with SSSE3 and SSE4.1; other targets run `xdrop_align` either way. So the report must not
//! depend on it, and with `LOSAT_X_STATS` the `[X_STATS] DPNTSO calls= declined=` line shows that
//! the kernel ran (the unit tests compare single extensions with the scalar port).

use std::path::Path;
use std::process::Command;

mod temp_support;
use temp_support::worker_log_if_unset;

const OFF: (&str, &str) = ("LOSAT_X_DPNTSO", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");
const LINE: &str = "[X_STATS] DPNTSO calls=";

/// One search of two related viruses with `variables` as its only `LOSAT_*` variables, except the
/// worker log a build with the worker probe needs. Returns the report and the standard error.
fn blastn(options: &[&str], variables: &[(&str, &str)]) -> (Vec<u8>, String) {
    let fasta = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta");
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG")
            || matches!(&*text, "BATCH_SIZE" | "CHUNK_SIZE" | "OVERLAP_CHUNK_SIZE")
        {
            command.env_remove(name);
        }
    }
    let _log = worker_log_if_unset(&mut command, "blastn_dp_ntso_worker");
    let output = command
        .arg("blastn")
        .args(options)
        .arg("-query")
        .arg(fasta.join("LvMJNV.fasta"))
        .arg("-subject")
        .arg(fasta.join("MeenMJNV.fasta"))
        .args(["-outfmt", "6"])
        .envs(variables.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success(),
        "{options:?} {variables:?}: {stderr}"
    );
    (output.stdout, stderr)
}

/// The calls the kernel ran, from the `[X_STATS] DPNTSO` line; `None` without it.
fn calls(stderr: &str) -> Option<u64> {
    let rest = stderr.lines().find_map(|line| line.strip_prefix(LINE))?;
    let number = rest.split_whitespace().next().expect("a count");
    Some(number.parse().expect("a number"))
}

/// Whether this CPU runs the kernel by default.
fn runs_here() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        std::is_x86_feature_detected!("ssse3") && std::is_x86_feature_detected!("sse4.1")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        cfg!(target_arch = "aarch64")
    }
}

#[test]
fn the_report_is_the_same_with_and_without_the_kernel() {
    for options in [
        &["-task", "blastn"][..],
        &["-task", "rmblastn", "-num_threads", "2"],
    ] {
        let (report, stderr) = blastn(options, &[STATS]);
        assert!(!report.is_empty(), "{options:?}: no hit");
        let ran = calls(&stderr);
        if runs_here() {
            assert!(
                ran > Some(0),
                "{options:?}: the kernel did not run\n{stderr}"
            );
        } else {
            assert_eq!(ran, None, "{options:?}: {stderr}");
        }
        let (old, stderr) = blastn(options, &[OFF, STATS]);
        assert_eq!(calls(&stderr), None, "{options:?} with =0: {stderr}");
        assert!(report == old, "{options:?}: the report differs with =0");
    }
}
