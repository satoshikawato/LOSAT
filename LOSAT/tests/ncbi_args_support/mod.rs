//! A program as the tests of NCBI's argument reader read its command line, and a command line read
//! by it: the helpers of the reader's tests (`ncbi_app/args_tests.rs`) and of the test of the
//! `-logfile` check against the reader (`dispatch/core_tests/ncbi_app_args.rs`), read by both
//! through `#[path]`: one copy, outside the source directory of either crate once the shared layer
//! and the programs are two crates.
//!
//! No NCBI counterpart: test plumbing.
#![expect(
    clippy::duplicate_mod,
    reason = "the shared layer's tests and the programs' tests both load it through #[path]: twice in the one crate until the crate split, once in each crate after it (the split drops this)"
)]

use std::ffi::OsString;

use crate::ncbi_app::args::{parse, Args, ArgsError};
use crate::ncbi_app::Tool;

/// `program` as these tests read its command line. The synopsis of its usage (`Tool::help`),
/// which orders the errors of `x_PostCheck`, is that of the programs on this reader
/// (`ON_THE_READER` of `ncbi_app/args_tests.rs`); the others' have no two such errors in these
/// tests.
pub(crate) fn tool(program: &'static str) -> Tool {
    let help = match program {
        "blastdbcmd" => crate::ncbi_app::BLASTDBCMD_HELP,
        "dustmasker" => crate::ncbi_app::DUSTMASKER_HELP,
        "segmasker" => crate::ncbi_app::SEGMASKER_HELP,
        "convert2blastmask" => crate::ncbi_app::CONVERT2BLASTMASK_HELP,
        "makembindex" => crate::ncbi_app::MAKEMBINDEX_HELP,
        "windowmasker" => crate::ncbi_app::WINDOWMASKER_HELP,
        "makeprofiledb" => crate::ncbi_app::MAKEPROFILEDB_HELP,
        "blastdb_aliastool" => crate::ncbi_app::BLASTDB_ALIASTOOL_HELP,
        "blastdbcheck" => crate::ncbi_app::BLASTDBCHECK_HELP,
        "blast_formatter" => crate::cli::BLAST_FORMATTER_HELP,
        _ => "",
    };
    Tool {
        program,
        refusal_name: "T",
        help,
        post_prefix: None,
        ncbi_version: crate::wording::NCBI_VERSION,
        components: &[],
        help_full: None,
        short_description: None,
        dry_run: None,
        closed_pipe_ends_run: false,
    }
}

pub(crate) fn parse_words(program: &'static str, line: &[&str]) -> Result<Args, ArgsError> {
    let words: Vec<OsString> = line.iter().map(OsString::from).collect();
    parse(&tool(program), &words)
}
