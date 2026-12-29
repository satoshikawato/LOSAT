//! The formatting of a BLAST archive that the damaged-input tests
//! (`report/serial/asn_types/damaged_asn_tests.rs`) and the fuzz targets (`LOSAT/fuzz`, through
//! `crate::fuzz_entry`) share. Compiled for tests and under `cfg(losat_fuzz)`, never in a build of
//! the product. No NCBI counterpart: test plumbing.

use crate::seqdb::exercise_tests::Trace;

/// The formats that an archive is written in, by number: a report, XML, a table, the archive, JSON
/// and SAM.
pub(crate) const FORMATS: [&str; 6] = ["0", "5", "6", "11", "15", "17"];

/// `blast_formatter -archive - -outfmt <format>` with `archive` as its standard input. Opened: a run
/// that ends with exit status 0.
pub(crate) fn format_archive_as(format: u8, archive: &[u8], trace: &mut Trace) {
    let format = FORMATS[usize::from(format) % FORMATS.len()];
    let words = ["-archive", "-", "-outfmt", format].map(Into::into);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let status = super::run_with(&words, &mut &archive[..], &mut out, &mut err);
    trace.opened += usize::from(status == 0);
    trace.note(&status);
    trace.note_bytes(&out);
    trace.note_bytes(&err);
}
