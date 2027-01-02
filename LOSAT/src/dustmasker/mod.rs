//! `losat dustmasker`: NCBI BLAST+ 2.17.0 dustmasker 1.0.0 (`CDustMaskApplication`), the masker
//! of low-complexity regions of nucleotide sequences by the symmetric DUST algorithm. Its
//! command line is NCBI's (`ncbi_app`, NCBI's application and argument reader): `main` hands it
//! the words after `dustmasker`. The work of its `Run` is in `app`.

mod app;
mod fasta;
mod masker;
mod work;

use std::ffi::OsStr;

use crate::ncbi_app::{App, Body, Tool};

/// The name in LOSAT's refusals.
const PROGRAM: &str = "DUSTMASKER";

// NCBI reference (598d8ae6): c++/src/app/dustmasker/dust_mask_app.cpp:76-85
/// The text of `dustmasker -help` (NCBI 2.17.0's, `CArgDescriptions::PrintUsage` of the
/// descriptions of `CDustMaskApplication::Init`, dust_mask_app.cpp:86-117, after `HideStdArgs`:
/// `-logfile`, `-conffile`, `-version` and `-dryrun` are not shown). Its part before
/// `OPTIONAL ARGUMENTS` is the usage that `-h` and the argument errors print.
const HELP: &str = include_str!("help.txt");

// NCBI reference (598d8ae6): c++/src/app/dustmasker/dust_mask_app.hpp:51-55
/// dustmasker as NCBI's application runs it (`ncbi_app`): LOSAT's version where NCBI's states its
/// own (`ncbi_version::print`), the arguments of its XML (`ncbi_xmlhelp/dustmasker.xml`) and no
/// prefix on its diagnostics.
pub(crate) static TOOL: Tool = Tool {
    program: "dustmasker",
    refusal_name: PROGRAM,
    help: HELP,
    post_prefix: None,
    // NCBI reference (598d8ae6): c++/src/app/dustmasker/dust_mask_app.hpp:52-54
    ncbi_version: "1.0.0",
    components: &[],
    help_full: None,
    short_description: None,
    dry_run: None,
    closed_pipe_ends_run: true,
};

// NCBI reference (598d8ae6): c++/src/app/dustmasker/main.cpp:39-42
/// dustmasker with its `Run`.
pub(crate) static APP: App = App {
    tool: &TOOL,
    body: app::run,
};

/// The body of `APP.check_in` (`web_adapter::check_dustmasker`): `Run` up to where it reads its
/// input past the start: `-out` opened, the writer made, `-in` opened and its reader made.
pub(crate) const CHECK: Body = app::check;

// No NCBI counterpart: LOSAT Web reads `-logfile` and `-out` against the input names the run
// opens for reading, so a write name equal to a missing input is refused instead of diverging
// from the command line, which makes the file and then reads it (line WQA D19; line NP WW4c).
/// The input file names that a `dustmasker` run with `words` opens for reading: `(for_logfile,
/// for_out)` (`log_inputs::masker_read_parts`: `-in`, or the files that reading the database of
/// `-infmt blastdb` checks or opens, `log_inputs::tool_read_files`).
pub(crate) fn read_files<S: AsRef<OsStr> + Clone>(words: &[S]) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    crate::report::log_inputs::tool_read_files(
        TOOL.program,
        crate::seqdb::SeqType::Nucleotide,
        words,
        crate::report::log_inputs::masker_read_parts(TOOL.program, words),
    )
}

#[cfg(test)]
#[path = "tests.rs"]
mod tests;
