//! The process id: a part of the names of the files that LOSAT makes, and what tells a process from
//! one forked from it: the one that started the threads of a held pool
//! (`utils::threading::PoolThread`, which no Wasm build starts), and the one that opened the file of
//! psiblast's ASCII PSSM (`algorithm::psiblast::pssm_save::AsciiFile`). The files are the inflated copy of a compressed input
//! (`blastinput::input_files`), the staging file of psiblast's ASN.1 PSSM
//! (`algorithm::psiblast::pssm`), and the records of the diagnostics `LOSAT_X_REACH` and
//! `LOSAT_X_DPCAPTURE`.
//!
//! No NCBI counterpart: the files' names are LOSAT's own; each maker opens its file with
//! `create_new` and tries the next name when one is taken, so the id only keeps the names of two
//! processes apart.

/// `std::process::id()`.
#[cfg(not(target_family = "wasm"))]
pub(crate) fn process_id() -> u32 {
    #[allow(clippy::disallowed_methods)] // the product's own call, off the Wasm targets
    std::process::id()
}

/// 0 on the Wasm targets, which have no process id: Rust's `std::process::id()` panics there
/// ("unsupported" on `wasm32-wasip1` and `wasm32-wasip1-threads`,
/// Rust 1.92: library/std/src/sys/pal/wasip1/os.rs:131). A Wasm command is one process in its host,
/// and the makers' other parts of the name (a time stamp, a counter) and `create_new` keep its
/// names apart.
#[cfg(target_family = "wasm")]
pub(crate) fn process_id() -> u32 {
    0
}
