//! The library API's runs of tools on this reader. `api::tools` names the tool here and not the
//! tool's module: the references between the crate's top-level modules do not grow
//! (`tests/check_module_edges.py`), and this module names every tool already (`super::TOOLS`).
//! A `match` and not a column of that table, whose function pointers would keep the runs in
//! every build that reads the table (LOSAT Web's).

use std::ffi::OsString;
use std::io::{Read, Write};

/// A tool that the library API runs through this module.
#[derive(Clone, Copy)]
pub(crate) enum LibraryTool {
    Makeprofiledb,
    BlastdbAliastool,
    Blastdbcheck,
}

impl LibraryTool {
    /// The tool's `run_with`: the run of the command line `words` with the caller's reader as its
    /// standard input and the caller's writers as its standard streams; the exit status.
    pub(crate) fn run(
        self,
        words: &[OsString],
        input: &mut dyn Read,
        out: &mut dyn Write,
        err: &mut dyn Write,
    ) -> i32 {
        match self {
            Self::Makeprofiledb => crate::makeprofiledb::run_with(words, input, out, err),
            Self::BlastdbAliastool => crate::blastdb_aliastool::run_with(words, input, out, err),
            Self::Blastdbcheck => crate::blastdbcheck::run_with(words, input, out, err),
        }
    }
}
