//! What the files of the NCBI C++ Toolkit's options (`ncbi_toolkit_dryrun.rs`,
//! `ncbi_toolkit_file_options.rs`) share: a directory with the inputs of the programs' searches,
//! and a run in the environment of NCBI's probes (`env -i PATH HOME`).

use std::path::Path;
use std::process::Output;

use super::{bare, fasta, scratch, TempPath};

/// A new directory (`scratch(label)`) with the inputs of the programs' runs in the probes, copied
/// from `tests/fasta/outfmt11`.
pub fn inputs_dir(label: &str) -> TempPath {
    let dir = scratch(label);
    for name in [
        "arch_bp_q.faa",
        "arch_bp_s.faa",
        "arch_bx_q.fna",
        "arch_bx_s.faa",
        "arch_tbn_q.faa",
        "arch_tbn_s.fna",
        "arch_tbx_q.fna",
        "arch_tbx_s.fna",
    ] {
        std::fs::copy(fasta("outfmt11").join(name), dir.join(name)).unwrap();
    }
    dir
}

/// `losat <words>` in `dir` with an environment of NCBI's probes (`env -i PATH HOME`) and `envs`.
pub fn run_in(dir: &Path, words: &[&str], envs: &[(&str, &str)]) -> Output {
    run_binary_in(Path::new(env!("CARGO_BIN_EXE_losat")), dir, words, envs)
}

/// `run_in` of `binary` (the command line, or the library's example).
pub fn run_binary_in(binary: &Path, dir: &Path, words: &[&str], envs: &[(&str, &str)]) -> Output {
    let mut command = bare(binary, dir);
    command.envs(envs.iter().copied()).args(words);
    // An instrumented build (cargo llvm-cov, the nightly coverage jobs) writes its profile where
    // this names it, in the target directory; without it the profile is a `default_*.profraw` in
    // `dir`, a file the run would seem to have made.
    if let Some(profile) = std::env::var_os("LLVM_PROFILE_FILE") {
        command.env("LLVM_PROFILE_FILE", profile);
    }
    command.output().unwrap()
}
