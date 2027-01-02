//! `losat makeprofiledb`: NCBI BLAST+ 2.17.0 makeprofiledb (`CMakeProfileDBApp`,
//! c++/src/app/blastdb/makeprofiledb.cpp) with `-dbtype rps` and `-dbtype delta`, which writes the
//! database of profiles that rpsblast, rpstblastn and deltablast search: the PSSMs (`.rps`), their
//! frequency ratios (`.freq`), the table of their words (`.loo`), their statistics (`.aux`), the
//! protein BLAST database of their queries (`crate::writedb`), and for `-dbtype delta` the
//! weighted residue frequencies (`.wcounts`) and effective observations (`.obsr`). Its command
//! line is NCBI's (`ncbi_app`); the work of its `Run` is in `work`, the files of a volume in
//! `rps_files` and `delta`, the checks and the statistics of a profile in `profile`, the profiles
//! that a run opens, for the check of its `-logfile`, in `read_set`.

mod delta;
mod profile;
mod read_set;
mod rps_files;
mod work;

use crate::ncbi_app::{App, Tool};

pub(crate) use read_set::ProfileList;

/// makeprofiledb's name in LOSAT's refusals (`<what> is not supported by LOSAT's
/// MAKEPROFILEDB`, `crate::seqmasks_io::run::unsupported`).
const PROGRAM: &str = "MAKEPROFILEDB";

/// The text of `makeprofiledb -help` (NCBI 2.17.0's, frozen). Its part before `REQUIRED
/// ARGUMENTS` is the usage that `-h` and the argument errors print.
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:379-484
const HELP: &str = include_str!("help.txt");

/// makeprofiledb as NCBI's application runs it (`ncbi_app`): no prefix on its diagnostics; its
/// `Init` reads its parameters (`work::dry_run` with `-dryrun`).
pub(crate) static TOOL: Tool = Tool {
    program: "makeprofiledb",
    refusal_name: PROGRAM,
    help: HELP,
    post_prefix: None,
    ncbi_version: crate::wording::NCBI_VERSION,
    components: &[],
    help_full: None,
    short_description: None,
    dry_run: Some(work::dry_run),
    closed_pipe_ends_run: true,
};

/// makeprofiledb with its `Run`.
pub(crate) static APP: App = App {
    tool: &TOOL,
    body: work::run,
};
