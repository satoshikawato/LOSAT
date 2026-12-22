//! The command `losat`. Its body is the library's `main_entry` (`src/cli/main_entry.rs`), which
//! cites NCBI's application entries (`blastn_app.cpp`'s `NcbiSys_main` -> `AppMain`).

// PROTOTYPE (TBS-FIX-1): LOSAT maps its large blocks itself (`utils/x_alloc.rs`).
#[global_allocator]
static ALLOC: losat::LosatAlloc = losat::LosatAlloc;

fn main() -> anyhow::Result<()> {
    losat::main_entry()
}
