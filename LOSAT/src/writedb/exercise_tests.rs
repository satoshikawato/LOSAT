//! The reading of makeblastdb's ASN.1 inputs that the damaged-input tests
//! (`report/serial/asn_types/damaged_asn_tests.rs`) and the fuzz targets (`LOSAT/fuzz`, through
//! `crate::fuzz_entry`) share. Compiled for tests and under `cfg(losat_fuzz)`, never in a build of
//! the product. No NCBI counterpart: test plumbing.

use std::path::Path;

use super::asn_source::{
    fix_asn_delta, null_pointer, unset_inst_length, write_serial_posts, AsnBioseq, AsnDeltaItem,
    AsnFormat, AsnStream,
};
use super::bioseq::SeqData;
use super::deflines;
use super::fasta_source::Warn;
use super::mask_info::MaskFileReader;
use super::WriteDbError;
use crate::ncbi_exception::{main_diag_failbit, MainDiag};
use crate::report::serial::asn_input::{Names, Utf8TagOnce};
use crate::report::serial::asn_types::read::{Built, ClassSet};
use crate::seqdb::exercise_tests::Trace;

/// The inputs of makeblastdb, by number (the names that the fuzz targets print).
#[cfg(losat_fuzz)]
pub(crate) const KINDS: [&str; 3] = ["-input_type asn1_txt", "-input_type asn1_bin", "-mask_data"];

/// The most objects read of one mask file, and the most Bioseqs of one input.
const MAX_OBJECTS: usize = 256;

/// The most letters that the literals of a delta sequence may state for it to be expanded.
const MAX_DELTA_LETTERS: u64 = 1 << 26;

/// Reads `bytes` as the input of makeblastdb of this number: the Bioseqs of its entries with their
/// titles, binary definition lines and expanded deltas, or the objects of a mask file.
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
    // `found` of `BuildDatabase::add_seq_entries` for a nucleotide and a protein database: the
    // Bioseqs of the objects after one that gave a sequence are not read.
    let mut found = [false; 2];
    let error = loop {
        let warn = &mut |line: &[u8]| lines.push(line.to_vec());
        let mut source = match stream.next_source(false, warn, &mut utf8_once) {
            Ok(Some(source)) => source,
            Ok(None) => break None,
            Err(error) => break Some(error),
        };
        trace.opened += 1;
        let before = found;
        if before == [true; 2] {
            continue;
        }
        let error = loop {
            match source.next_bioseq(warn) {
                Ok(Some(mut bioseq)) => {
                    trace.note(&bioseq);
                    trace.note(&bioseq.first_id_fasta());
                    let kind = usize::from(bioseq.is_aa);
                    if !before[kind] {
                        let built = stream.classes();
                        match read_sequence(&mut bioseq, built, warn, &mut utf8_once, trace) {
                            Ok(added) => found[kind] |= added,
                            Err(error) => break Some(error),
                        }
                    }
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

/// What `BuildDatabase::add_asn_bioseqs` reads of a Bioseq of the database's type, behind the same
/// conditions: its binary definition lines and its delta sequence. Whether it has a sequence to
/// add, or the error that ends the run.
fn read_sequence(
    bioseq: &mut AsnBioseq,
    built: &mut Built,
    warn: Warn<'_>,
    utf8_once: &mut Utf8TagOnce,
    trace: &mut Trace,
) -> Result<bool, WriteDbError> {
    if deflines::large_gi_to_skip(&bioseq.ids, &mut *warn).is_some() {
        return Ok(false);
    }
    deflines::localize_other_molecule(&mut bioseq.ids, bioseq.is_aa, &mut *warn);
    if bioseq.unset_length {
        return Err(unset_inst_length());
    }
    if bioseq.length > 0x7fff_ffff {
        return Err(WriteDbError::Creation("the sequence is too long".into()));
    }
    if bioseq.length == 0 {
        return Ok(false);
    }
    built.note_set(&ClassSet::DEFLINES);
    if let Some(header) = bioseq.binary_header.take() {
        let (read, posts) =
            deflines::decode_binary_deflines_with_names(&header, Names::DEFLINE_HEADER, built);
        write_serial_posts(posts, &mut *warn, utf8_once);
        let read = read.map_err(|error| WriteDbError::Other(format!("{error:?}")))?;
        trace.note(&read.set);
        trace.note(&(read.null_defline, &read.null_seqids));
        if read.null_defline || !read.null_seqids.is_empty() {
            return Err(null_pointer(main_diag_failbit()));
        }
    }
    if bioseq.seq_data.is_none() {
        // makeblastdb allocates what the literals state, as NCBI does: a few bytes of input may
        // ask for gigabytes, which is no finding. Such a sequence is not expanded here.
        if stated_letters(bioseq) > MAX_DELTA_LETTERS {
            return Ok(true);
        }
        fix_asn_delta(bioseq)?;
        trace.note(&bioseq.length);
        if let Some(SeqData::Ncbi4na(letters)) = &bioseq.seq_data {
            trace.note_bytes(letters);
        }
    }
    Ok(bioseq.seq_data.is_some())
}

/// The sum of the lengths that the literals of the Bioseq's delta sequence state.
fn stated_letters(bioseq: &AsnBioseq) -> u64 {
    let items = bioseq.delta.iter().flatten();
    items
        .map(|item| match item {
            AsnDeltaItem::LiteralNoData(length)
            | AsnDeltaItem::LiteralNcbi2na { length, .. }
            | AsnDeltaItem::LiteralNcbi4na { length, .. }
            | AsnDeltaItem::LiteralGap { length } => u64::from(length.unwrap_or(0)),
            _ => 0,
        })
        .sum()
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
