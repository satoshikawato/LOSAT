//! The command `losat`. Its body is the library's `main_entry` (`src/dispatch/main_entry.rs`),
//! which cites NCBI's application entries (`blastn_app.cpp`'s `NcbiSys_main` -> `AppMain`).

fn main() -> anyhow::Result<()> {
    losat::main_entry()
}
