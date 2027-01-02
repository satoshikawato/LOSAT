//! `losat segmasker`: NCBI BLAST+ 2.17.0 segmasker 1.0.0 (`SegMaskerApplication`,
//! c++/src/app/segmasker/segmasker.cpp), the masker of low-complexity regions of protein
//! sequences by the SEG algorithm. Its command line is NCBI's (`ncbi_app`), as dustmasker's;
//! its input and output are the masking programs' (`seqmasks_io`), and its SEG is BLAST's
//! (`utils::seg::SegMasker`, without merging overlapping segments). The work of its `Run` is in
//! `work`.

mod work;

use std::ffi::OsStr;

use crate::ncbi_app::{App, Body, Tool};

/// The name in LOSAT's refusals.
const PROGRAM: &str = "SEGMASKER";

// NCBI reference (598d8ae6): c++/src/app/segmasker/segmasker.cpp:96-104
/// The text of `segmasker -help` (NCBI 2.17.0's, frozen): `-logfile`, `-conffile`, `-version`
/// and `-dryrun` are hidden. Its part before `OPTIONAL ARGUMENTS` is the usage that `-h` and the
/// argument errors print.
const HELP: &str = include_str!("help.txt");

// NCBI reference (598d8ae6): c++/src/app/segmasker/segmasker.cpp:69-74
/// segmasker as NCBI's application runs it (`ncbi_app`): LOSAT's version where NCBI's states its
/// own (`ncbi_version::print`), the arguments of its XML (`ncbi_xmlhelp/segmasker.xml`) and no
/// prefix on its diagnostics.
pub(crate) static TOOL: Tool = Tool {
    program: "segmasker",
    refusal_name: PROGRAM,
    help: HELP,
    post_prefix: None,
    // NCBI reference (598d8ae6): c++/src/app/segmasker/segmasker.cpp:71-73
    ncbi_version: "1.0.0",
    components: &[],
    help_full: None,
    short_description: None,
    dry_run: None,
    closed_pipe_ends_run: true,
};

// NCBI reference (598d8ae6): c++/src/app/segmasker/segmasker.cpp:265-272
/// segmasker with its `Run`.
pub(crate) static APP: App = App {
    tool: &TOOL,
    body: work::run,
};

/// The body of `APP.check_in` (`web_adapter::check_segmasker`): `Run` up to its opening of
/// `-out`.
pub(crate) const CHECK: Body = work::check;

// No NCBI counterpart: LOSAT Web reads `-logfile` and `-out` against the input names the run
// opens for reading, so a write name equal to a missing input is refused instead of diverging
// from the command line, which makes the file and then reads it (line WQA D19; line NP WW4c).
/// The input file names that a `segmasker` run with `words` opens for reading: `(for_logfile,
/// for_out)` (`log_inputs::masker_read_parts`: `-in`, or the files that reading the database of
/// `-infmt blastdb` checks or opens, `log_inputs::tool_read_files`).
pub(crate) fn read_files<S: AsRef<OsStr> + Clone>(words: &[S]) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    crate::report::log_inputs::tool_read_files(
        TOOL.program,
        crate::seqdb::SeqType::Protein,
        words,
        crate::report::log_inputs::masker_read_parts(TOOL.program, words),
    )
}

#[cfg(test)]
#[path = "tests.rs"]
mod tests;
