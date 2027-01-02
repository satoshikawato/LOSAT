//! `losat makembindex`: NCBI BLAST+ 2.17.0 makembindex (`CMkIndexApplication`,
//! c++/src/algo/blast/dbindex/makeindex/mkindex_app.cpp), which writes the megablast index of a
//! BLAST database (`.NN.idx` volumes and the `.shd` super header of each database volume) or,
//! with `-old_style_index true`, of a FASTA file or a database. Its command line is NCBI's
//! (`ncbi_app`); the index is `crate::dbindex`'s. The work of its `Run` is in `work`.

mod work;

use crate::ncbi_app::{App, Tool};

/// The text of `makembindex -help` (NCBI 2.17.0's, frozen). Its part before `OPTIONAL
/// ARGUMENTS` is the usage that `-h` and the argument errors print.
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/makeindex/mkindex_app.cpp:61-69
const HELP: &str = include_str!("help.txt");

/// makembindex as NCBI's application runs it (`ncbi_app`): LOSAT's version where NCBI's prints
/// the toolkit's release of the BLAST package (`2.17.0`; makembindex sets no version of its own),
/// the arguments of its XML (`ncbi_xmlhelp/makembindex.xml`, those of
/// `CMkIndexApplication::Init` and its `SetDependency` calls, mkindex_app.cpp:65-147) and no
/// prefix on its diagnostics.
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/makeindex/main.cpp:51-54
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/makeindex/mkindex_app.hpp:41-56
pub(crate) static TOOL: Tool = Tool {
    program: "makembindex",
    refusal_name: crate::dbindex::PROGRAM,
    help: HELP,
    post_prefix: None,
    // NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:178-182 (makembindex sets no
    // version: its application's is the package's, `2.17.0`)
    ncbi_version: crate::NCBI_BLAST_RELEASE,
    components: &[],
    help_full: None,
    short_description: None,
    dry_run: None,
    closed_pipe_ends_run: true,
};

/// makembindex with its `Run`.
pub(crate) static APP: App = App {
    tool: &TOOL,
    body: work::run,
};

#[cfg(test)]
mod tests;
