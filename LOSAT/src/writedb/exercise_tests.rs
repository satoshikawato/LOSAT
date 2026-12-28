//! The reading of makeblastdb's ASN.1 inputs that the damaged-input tests
//! (`report/serial/asn_types/damaged_asn_tests.rs`) and the fuzz targets (`LOSAT/fuzz`, through
//! `crate::fuzz_entry`) share. Compiled for tests and under `cfg(losat_fuzz)`, never in a build of
//! the product. No NCBI counterpart: test plumbing.

use std::path::Path;

use super::asn_source::{AsnFormat, AsnStream};
use super::mask_info::MaskFileReader;
use crate::ncbi_exception::MainDiag;
use crate::report::serial::asn_input::{Names, Utf8TagOnce};
use crate::report::serial::asn_types::read::Built;
use crate::seqdb::exercise_tests::Trace;

/// The inputs of makeblastdb, by number (the names that the fuzz targets print).
#[cfg(losat_fuzz)]
pub(crate) const KINDS: [&str; 3] = ["-input_type asn1_txt", "-input_type asn1_bin", "-mask_data"];

/// The most objects read of one mask file, and the most Bioseqs of one input.
const MAX_OBJECTS: usize = 256;

/// Reads `bytes` as the input of makeblastdb of this number: the Bioseqs of its entries with their
/// titles, or the objects of a mask file.
pub(crate) fn read_makeblastdb_input(kind: u8, bytes: &[u8], trace: &mut Trace) {
    // Each input is a run with a diagnostic stream of its own, as in `makeblastdb::run_in`: an
    // entry may leave the stream failed, which changes how the entries after it are read.
    let _diag = MainDiag::enter(Some(std::sync::Arc::new(MainDiag::new())));
    match kind % 3 {
        0 => read_entries(AsnFormat::Text, bytes, trace),
        1 => read_entries(AsnFormat::Binary, bytes, trace),
        _ => read_masks(bytes, trace),
    }
}

fn read_entries(format: AsnFormat, bytes: &[u8], trace: &mut Trace) {
    let mut input = bytes;
    let mut stream = AsnStream::new(&mut input, format, Built::starting(Names::BIOSEQ.start));
    let mut utf8_once = Utf8TagOnce::default();
    let mut lines: Vec<Vec<u8>> = Vec::new();
    let mut count = 0;
    let error = loop {
        let warn = &mut |line: &[u8]| lines.push(line.to_vec());
        let mut source = match stream.next_source(false, warn, &mut utf8_once) {
            Ok(Some(source)) => source,
            Ok(None) => break None,
            Err(error) => break Some(error),
        };
        trace.opened += 1;
        let error = loop {
            match source.next_bioseq(warn) {
                Ok(Some(bioseq)) => {
                    trace.note(&bioseq);
                    trace.note(&bioseq.first_id_fasta());
                }
                Ok(None) => break None,
                Err(error) => break Some(error),
            }
            count += 1;
            if count == MAX_OBJECTS {
                return;
            }
        };
        if error.is_some() {
            break error;
        }
    };
    trace.note(&error);
    trace.note(&lines);
}

fn read_masks(bytes: &[u8], trace: &mut Trace) {
    let mut reader = match MaskFileReader::from_bytes(Path::new("masks"), bytes.to_vec()) {
        Ok(reader) => reader,
        Err(error) => return trace.note(&error),
    };
    // Whether the last object says that a list follows it.
    let mut more = false;
    for _ in 0..MAX_OBJECTS {
        let read = if more {
            reader.next_list().map(|list| {
                more = list.more;
                trace.note(&list);
                true
            })
        } else {
            reader.next_info().map(|info| {
                info.is_some_and(|info| {
                    more = info.masks.more;
                    trace.note(&info);
                    true
                })
            })
        };
        for post in reader.take_posts() {
            trace.note(&post.line(None));
        }
        match read {
            Ok(true) => trace.opened += 1,
            Ok(false) => return,
            Err(error) => return trace.note(&error),
        }
    }
}
