//! The reading of the archives of rpsbproc that the damaged-input tests
//! (`report/serial/asn_types/damaged_asn_tests.rs`) and the fuzz targets (`LOSAT/fuzz`, through
//! `crate::fuzz_entry`) share. Compiled for tests and under `cfg(losat_fuzz)`, never in a build of
//! the product. No NCBI counterpart: test plumbing.

use super::archive::ArchiveStream;
use crate::seqdb::exercise_tests::Trace;

/// Reads the archives of `text` as rpsbproc reads its input: from the first byte that is no white
/// space, one object after another, to the end or the first refusal (after which the stream has
/// ended).
pub(crate) fn read_archives(text: &[u8], trace: &mut Trace) {
    let Some(start) = text.iter().position(|&b| (b as i8) > b' ' as i8) else {
        return;
    };
    let mut stream = ArchiveStream::new(&text[start + 1..], &text[start..=start], Vec::new());
    loop {
        let read = stream.next_archive();
        for post in std::mem::take(stream.posts()) {
            trace.note(&post.line(None));
        }
        match read {
            Ok(Some(archive)) => {
                trace.opened += 1;
                trace.note(&archive);
            }
            Ok(None) => return,
            Err(error) => trace.note(&error),
        }
    }
}
