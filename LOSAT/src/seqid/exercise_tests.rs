//! The decoding of a binary definition line that the damaged-input tests
//! (`report/serial/asn_types/damaged_asn_tests.rs`) and the fuzz targets (`LOSAT/fuzz`, through
//! `crate::fuzz_entry`) share. Compiled for tests and under `cfg(losat_fuzz)`, never in a build of
//! the product. No NCBI counterpart: test plumbing.

use super::ber;
use crate::seqdb::exercise_tests::Trace;

/// Decodes `record` as the header of a database's sequence, with the characters replaced in it and
/// the place of its first UTF8String, and as one Seq-id.
pub(crate) fn read_deflines(record: &[u8], trace: &mut Trace) {
    let set = ber::decode_full_set(record);
    trace.opened += usize::from(set.is_ok());
    if let Err(error) = &set {
        trace.note(&error.to_string());
    }
    trace.note(&set);
    for posts in [
        ber::replaced_char_posts(record),
        ber::title_replaced_chars(record),
    ] {
        trace.note(&posts.len());
        for post in &posts {
            trace.note_bytes(&post.post(None));
        }
    }
    trace.note(&ber::utf8_string_path(record));
    let mut strings = ber::IdStrings::default();
    let id = ber::decode_seq_id(&mut ber::Reader::new(record), &mut strings);
    trace.opened += usize::from(id.is_ok());
    trace.note(&id);
}
