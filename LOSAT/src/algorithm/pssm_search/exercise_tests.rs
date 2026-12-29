//! The reading of a PSSM file that the damaged-input tests
//! (`report/serial/asn_types/damaged_asn_tests.rs`) and the fuzz targets (`LOSAT/fuzz`, through
//! `crate::fuzz_entry`) share. Compiled for tests and under `cfg(losat_fuzz)`, never in a build of
//! the product. No NCBI counterpart: test plumbing.

use std::path::Path;

use super::in_pssm::{read_in_pssm_bytes, PssmReader};
use crate::blastinput::pssm_text::read_profile;
use crate::seqdb::exercise_tests::Trace;

/// Reads `bytes` as psiblast reads `-in_pssm`, then as makeprofiledb reads a profile.
#[cfg(losat_fuzz)]
pub(crate) fn read_pssm_file(bytes: &[u8], trace: &mut Trace) {
    read_in_pssm_file(bytes, trace);
    read_profile_file(bytes, trace);
}

/// Reads `bytes` as psiblast reads `-in_pssm`, from the guess of the format to the search's query,
/// rows and values.
pub(crate) fn read_in_pssm_file(bytes: &[u8], trace: &mut Trace) {
    let mut posts = Vec::new();
    let read = read_in_pssm_bytes(bytes, Path::new("pssm"), PssmReader::PSIBLAST, &mut posts);
    trace.note_bytes(&posts);
    match read {
        Ok((mut search, file)) => {
            trace.opened += 1;
            let posts = std::mem::take(&mut search.annot.posts);
            trace.note_bytes(&posts.text());
            trace.note(&search);
            trace.note(&file.object);
            trace.note(&(file.computed, file.valid, &file.ascii_refusal));
        }
        Err(error) => trace.note(&format!("{error:#}")),
    }
}

/// Reads `bytes` as makeprofiledb reads a profile, in text and with `-binary`.
pub(crate) fn read_profile_file(bytes: &[u8], trace: &mut Trace) {
    for binary in [false, true] {
        let read = read_profile(bytes, binary);
        trace.opened += usize::from(read.result.is_ok());
        trace.note(&read.result);
        for post in &read.posts {
            trace.note_bytes(&post.line(None));
        }
    }
}
