//! What LOSAT's sources need from a build script on Linux (../build.rs): the argument tables, and
//! LOSAT's directory where they ask for their package's; and `cfg(losat_fuzz)`, which compiles
//! `fuzz_entry` and makes lib.rs the root of a program.
use std::{env, path::PathBuf};

#[path = "../build/ncbi_args.rs"]
mod ncbi_args;

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-changed=../build/ncbi_args.rs");
    let fuzz = PathBuf::from(env::var_os("CARGO_MANIFEST_DIR").unwrap());
    let losat = fuzz.parent().unwrap();
    ncbi_args::write_tables(losat, &PathBuf::from(env::var_os("OUT_DIR").unwrap()));
    println!("cargo:rustc-cfg=losat_fuzz");
    println!("cargo:rustc-env=CARGO_MANIFEST_DIR={}", losat.display());
}
