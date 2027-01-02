//! `losat blastdbcheck`: NCBI BLAST+ 2.17.0 blastdbcheck (`CBlastDbCheckApplication`,
//! c++/src/app/blastdb/blastdbcheck.cpp), the check of the databases that `-db` names or that a
//! directory holds (`-dir`, `-recursive`): each volume's metadata, the sequences that `-full`,
//! `-stride`, `-random` or `-ends` choose (their definition lines, sequence, Bioseq, taxid with
//! `-must_have_taxids` and the lookup of each Seq-id unless `-no_isam`), and each alias file's
//! lines, reported at the `-verbosity` asked. Its command line is NCBI's (`ncbi_app`); the
//! databases are read by LOSAT's reader (`seqdb`). The work of its `Run` is in `work`, the tests
//! of a volume in `volume`, the test of an alias file in `alias`.

mod alias;
mod log;
mod path;
mod volume;
mod work;

use crate::ncbi_app::{App, Tool};

/// The name in LOSAT's refusals.
const PROGRAM: &str = "BLASTDBCHECK";

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcheck.cpp:142-252
/// The text of `blastdbcheck -help` (NCBI 2.17.0's, frozen): `-logfile`, `-conffile`,
/// `-version-full`, `-xmlhelp` and `-dryrun` are hidden (the program's own `-logfile` too, which
/// has the standard argument's name). Its part before `OPTIONAL ARGUMENTS` is the usage that `-h`
/// and the argument errors print.
const HELP: &str = include_str!("help.txt");

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcheck.cpp:1380-1386
// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcheck.cpp:1546-1559
/// blastdbcheck as NCBI's application runs it (`ncbi_app`): the arguments
/// of its XML (`ncbi_xmlhelp/blastdbcheck.xml`) and the prefix `blastdbcheck` on the diagnostics
/// of its `Run` (`SetDiagPostPrefix`).
pub(crate) static TOOL: Tool = Tool {
    program: "blastdbcheck",
    refusal_name: PROGRAM,
    help: HELP,
    post_prefix: Some("blastdbcheck"),
    ncbi_version: crate::wording::NCBI_VERSION,
    components: &[],
    help_full: None,
    short_description: None,
    dry_run: None,
    closed_pipe_ends_run: true,
};

/// blastdbcheck with its `Run`.
pub(crate) static APP: App = App {
    tool: &TOOL,
    body: work::run,
};

/// `APP.run_with` whose `Run` draws its random sample with the seed `seed` (the clock's seconds that
/// NCBI's sample test takes): the tests of the sampled rows.
#[cfg(test)]
pub(crate) fn run_seeded(
    words: &[std::ffi::OsString],
    seed: u32,
    out: &mut dyn std::io::Write,
    err: &mut dyn std::io::Write,
) -> i32 {
    work::SEED.with(|cell| cell.set(Some(seed)));
    let status = APP.run_with(words, &mut std::io::empty(), out, err);
    work::SEED.with(|cell| cell.set(None));
    status
}

#[cfg(test)]
#[path = "tests.rs"]
mod tests;
