//! The command `losat`. Its body is the library's `main_entry` (`src/cli/main_entry.rs`), which
//! cites NCBI's application entries (`blastn_app.cpp`'s `NcbiSys_main` -> `AppMain`).

// No NCBI counterpart: LOSAT maps its large blocks itself (`utils/x_alloc.rs`).
#[global_allocator]
static ALLOC: losat::api::LosatAlloc = losat::api::LosatAlloc;

fn main() -> anyhow::Result<()> {
    losat::main_entry()
}
