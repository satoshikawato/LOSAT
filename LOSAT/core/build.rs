use std::{env, path::PathBuf};

// The argument tables of `ncbi_app::args`, from the embedded `-xmlhelp` XML (line RG DECISIONS
// K4i-1).
#[path = "build/ncbi_args.rs"]
mod ncbi_args;

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-changed=build/ncbi_args.rs");
    let manifest_dir =
        PathBuf::from(env::var_os("CARGO_MANIFEST_DIR").expect("Cargo CARGO_MANIFEST_DIR"));
    let out_dir = PathBuf::from(env::var_os("OUT_DIR").expect("Cargo OUT_DIR"));
    ncbi_args::write_tables(&manifest_dir, &out_dir);
    let target = env::var("TARGET").expect("Cargo TARGET");
    // cfg losat_wasi_threads: the same lines in LOSAT/build.rs and LOSAT/core/build.rs
    // (each crate sets the cfgs that its own code reads).
    println!("cargo:rustc-check-cfg=cfg(losat_wasi_threads)");
    if target == "wasm32-wasip1-threads" {
        println!("cargo:rustc-cfg=losat_wasi_threads");
    }
    // cfg losat_web_abi_v1: the same lines in LOSAT/build.rs and LOSAT/core/build.rs
    // (each crate sets the cfgs that its own code reads).
    // LOSAT Web's ABI v1 (`web_api`, `web_v1_argv`, and what only they call): every wasm32 build
    // but one with the feature `no-web-abi-v1` (Cargo.toml), which the WASI command line selects so
    // that it links neither v1's exports nor clap (line RG item K4i-3d). One cfg for every such item.
    println!("cargo:rustc-check-cfg=cfg(losat_web_abi_v1)");
    if env::var("CARGO_CFG_TARGET_ARCH").as_deref() == Ok("wasm32")
        && env::var_os("CARGO_FEATURE_NO_WEB_ABI_V1").is_none()
    {
        println!("cargo:rustc-cfg=losat_web_abi_v1");
    }
}
