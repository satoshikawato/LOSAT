//! The reading of the archives and the BLAST XML of rpsbproc that the damaged-input tests
//! (`report/serial/asn_types/damaged_asn_tests.rs`) and the fuzz targets (`LOSAT/fuzz`, through
//! `crate::fuzz_entry`) share. Compiled for tests and under `cfg(losat_fuzz)`, never in a build of
//! the product. No NCBI counterpart: test plumbing.

use super::archive::ArchiveStream;
use super::blastxml::XmlStream;
use super::data::CddData;
use crate::seqdb::exercise_tests::Trace;

/// The default of rpsbproc's `-e`.
const EVALUE: f64 = 0.01;

/// Reads the archives of `text` as rpsbproc reads its input: from the first byte that is no white
/// space, one object after another, to the end or the first refusal (after which the stream has
/// ended). An input that starts with `<` is BLAST's XML.
pub(crate) fn read_archives(text: &[u8], trace: &mut Trace) {
    let Some(start) = text.iter().position(|&b| (b as i8) > b' ' as i8) else {
        return;
    };
    let (first, rest) = (&text[start..=start], &text[start + 1..]);
    if first == b"<" {
        return read_xml(first, rest, trace);
    }
    let mut stream = ArchiveStream::new(rest, first, Vec::new());
    loop {
        let read = stream.next_archive();
        for post in std::mem::take(stream.posts()) {
            trace.note_bytes(&post.line(None));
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

/// Reads the documents of an XML input, with their queries for the default E-value and no domain
/// data, to the one at which rpsbproc's run ends (`run_xml_sessions`).
fn read_xml(first: &[u8], rest: &[u8], trace: &mut Trace) {
    let mut stream = XmlStream::new(rest, first);
    let data = CddData::default();
    loop {
        match stream.next_document(EVALUE, &data) {
            Ok(Some(mut document)) => {
                trace.opened += 1;
                // The residues have the length that the document states: as bytes, not as text.
                for query in document.queries.iter_mut().flatten() {
                    trace.note_bytes(&std::mem::take(&mut query.residues));
                    for frame in query
                        .translated
                        .iter_mut()
                        .flat_map(|frames| frames.iter_mut())
                    {
                        trace.note_bytes(&std::mem::take(frame));
                    }
                }
                trace.note(&document);
                if document.matrix.is_none() || document.queries.iter().any(Result::is_err) {
                    return;
                }
            }
            Ok(None) => return,
            Err(refusal) => return trace.note(&refusal),
        }
    }
}
