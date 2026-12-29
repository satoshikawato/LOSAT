//! The reading of an ASN.1 or XML document as a value of a named type that the damaged-input tests
//! (`report/serial/asn_types/damaged_asn_tests.rs`) and the fuzz targets (`LOSAT/fuzz`, through
//! `crate::fuzz_entry`) share. Compiled for tests and under `cfg(losat_fuzz)`, never in a build of
//! the product. No NCBI counterpart: test plumbing.

use super::read::{Built, Classes, ObjectStream, Post};
use super::read_xml::XmlStyle;
use super::table::named;
use super::write::write_document;
use crate::report::serial::asn_ber::AsnBinaryEncoder;
use crate::report::serial::asn_input::{Input, Names};
use crate::report::serial::asn_text::AsnTextEncoder;
use crate::report::serial::asn_text_reader::SliceSource;
use crate::seqdb::exercise_tests::Trace;

/// The forms of a document, by number (the names that the fuzz targets print).
#[cfg(losat_fuzz)]
pub(crate) const FORMS: [&str; 3] = ["text", "binary", "XML"];

/// The root types, by number: those of the files that the programs read, and two that such files
/// hold (Seq-annot, Bioseq). The two of a search strategy are read by `api::exercise_tests`, BLAST's
/// XML output by `rpsbproc::exercise_tests`.
pub(crate) const ROOTS: [u16; 9] = [
    named::PSSMWITHPARAMETERS,
    named::BLAST4_ARCHIVE,
    named::SEQ_ENTRY,
    named::BIOSEQ_SET,
    named::BLAST_DEF_LINE_SET,
    named::BLAST_DB_MASK_INFO,
    named::BLAST_MASK_LIST,
    named::SEQ_ANNOT,
    named::BIOSEQ,
];

/// The most objects read of one input.
const MAX_OBJECTS: usize = 8;

/// Reads the objects of `bytes` in the form and as the root type of these numbers (modulo their
/// count), with the registry of classes of blast_formatter. Each value is printed, cloned, written
/// in ASN.1 text and binary (which reads its delayed members) and dropped.
pub(crate) fn read_values(form: u8, root: u8, bytes: &[u8], trace: &mut Trace) {
    let root = ROOTS[usize::from(root) % ROOTS.len()];
    let names = Names::BLAST_ARCHIVE;
    let (src, built) = (SliceSource::new(bytes), Built::starting(names.start));
    match form % 3 {
        0 => read_objects(ObjectStream::text_with(src, names, built), root, trace),
        1 => read_objects(ObjectStream::binary_with(src, names, built), root, trace),
        _ => read_objects(
            ObjectStream::xml_with(src, XmlStyle::Asn, names, built),
            root,
            trace,
        ),
    }
}

fn read_objects<I: Input, C: Classes>(
    mut stream: ObjectStream<I, Vec<Post>, C>,
    root: u16,
    trace: &mut Trace,
) {
    for _ in 0..MAX_OBJECTS {
        let (result, posts) = stream.read_object(root);
        for post in &posts {
            trace.note_bytes(&post.line(None));
        }
        let value = match result {
            Ok(value) => value,
            Err(error) => return trace.note(&error),
        };
        trace.opened += 1;
        trace.note(&value.clone());
        let mut out = Vec::new();
        write_document(&mut AsnTextEncoder::new(&mut out), root, &value);
        trace.note_bytes(&out);
        out.clear();
        write_document(&mut AsnBinaryEncoder::new(&mut out), root, &value);
        trace.note_bytes(&out);
    }
}
