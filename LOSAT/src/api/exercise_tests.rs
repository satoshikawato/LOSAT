//! The reading of a search strategy that the damaged-input tests
//! (`report/serial/asn_types/damaged_asn_tests.rs`) and the fuzz targets (`LOSAT/fuzz`, through
//! `crate::fuzz_entry`) share. Compiled for tests and under `cfg(losat_fuzz)`, never in a build of
//! the product. No NCBI counterpart: test plumbing.

use super::{validate, Program};
use crate::seqdb::exercise_tests::Trace;

/// The programs that import a strategy, by number.
pub(crate) const PROGRAMS: [(Program, &str); 5] = [
    (Program::Blastn, "blastn"),
    (Program::Blastp, "blastp"),
    (Program::Blastx, "blastx"),
    (Program::Tblastn, "tblastn"),
    (Program::Tblastx, "tblastx"),
];

/// Reads `bytes` as the search strategy of a search of the program of this number with its default
/// options: the import of the options and the reading of the queries and subjects.
pub(crate) fn read_strategy_file(program: u8, bytes: &[u8], trace: &mut Trace) {
    let (program, _) = PROGRAMS[usize::from(program) % PROGRAMS.len()];
    let search = validate(program, &[]).expect("the default options are valid");
    match search.read_strategy(bytes) {
        Ok(strategy) => {
            trace.opened += 1;
            trace.note(&strategy.queries());
            trace.note(&strategy.query_end());
            trace.note(&strategy.subjects());
            trace.note(&strategy.database());
            // The arguments, with the options that the strategy set.
            let command = strategy.command(&search);
            trace.note(&command.map_err(|error| error.to_string()));
        }
        Err(error) => trace.note(&error.to_string()),
    }
}
