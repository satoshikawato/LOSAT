//! The MegaBLAST indexes that the damaged-input test (`damaged_tests.rs`) and the fuzz targets
//! (`LOSAT/fuzz`, through `crate::fuzz_entry`) damage, and their reading. No index is committed: they
//! are made here by LOSAT's writer. Compiled for tests and under `cfg(losat_fuzz)`, never in a build
//! of the product. No NCBI counterpart: test plumbing.

use std::path::Path;

use super::format::{volume_oids, SuperHeader};
use super::search::{search, SearchOptions};
use super::volume::{IndexVolume, Unread};
use super::{test_letters, test_volume, Options};
use crate::ncbi_app::files::LineEnds;
use crate::read_trace_tests::{ErrorText, Trace};
use crate::utils::os_bytes::path_bytes;
use crate::utils::threading::SearchPool;

impl ErrorText for Unread {
    fn text(&self) -> String {
        format!("{self:?}")
    }
}

/// The name of the index and its number of sequences: those of the database `nucl_v4` of
/// `tests/seqdb/db`, so that the search finds the index of that database.
pub(crate) const STEM: &str = "nucl_v4";
const SEQUENCES: u32 = 12;
/// The word size of the searches, `blastn`'s default for MegaBLAST.
const WORD_SIZE: u64 = 28;

fn sequences() -> [String; SEQUENCES as usize] {
    std::array::from_fn(|number| match number {
        0 => test_letters(300, 7),
        1 => test_letters(120, 11),
        2 => test_letters(2000, 13),
        _ => test_letters(60, 17 + 2 * number as u64),
    })
}

/// The super header and the index volume of three indexes, by the index's name: of version 5, of
/// version 6 with another stride, and of version 5 with sequences of several chunks. The Nmer length
/// is the least that `makembindex` takes, for a hash table of 256 KB.
pub(crate) fn index_files() -> Vec<(&'static str, Vec<(String, Vec<u8>)>)> {
    let small = Options {
        hkey_width: 8,
        ..Options::default_options()
    };
    let version_6 = Options {
        legacy: false,
        stride: 3,
        ws_hint: 16,
        ..small.clone()
    };
    let chunks = Options {
        chunk_size: 400,
        chunk_overlap: 100,
        ..small.clone()
    };
    let fasta: String = sequences()
        .iter()
        .enumerate()
        .map(|(number, letters)| format!(">s{number}\n{letters}\n"))
        .collect();
    [("v5", small), ("v6", version_6), ("chunks", chunks)]
        .into_iter()
        .map(|(name, options)| {
            let (dir, index) = test_volume(STEM, &fasta, &options);
            let header = dir.join(format!("{STEM}.shd"));
            let _ = SuperHeader {
                num_seq: SEQUENCES,
                num_vol: 1,
            }
            .save(&path_bytes(&header), LineEnds::HOST);
            let files = [(".00.idx", index), (".shd", header)]
                .map(|(end, path)| (format!("{STEM}{end}"), std::fs::read(path).unwrap()));
            (name, files.into())
        })
        .collect()
}

/// Reads the super header and the index volume of `STEM` in `dir`, searches the volume as `blastn`
/// does, and reads the seeds of its sequences.
///
/// `blastn` compares its word size with the least one of the first volume's header only
/// (`check_min_word_size`), so the volume is searched whatever its header says.
pub(crate) fn read_index(dir: &Path, trace: &mut Trace) {
    let path = dir.join(format!("{STEM}.00.idx"));
    let header = SuperHeader::load(&dir.join(format!("{STEM}.shd")), LineEnds::HOST);
    trace.note(&header);
    trace.note(&volume_oids(&path, LineEnds::HOST));
    let Some(volume) = trace.open(IndexVolume::open(&path)) else {
        return;
    };
    trace.note(&(volume.hkey_width, volume.stride, volume.ws_hint));
    trace.note(&(volume.start, volume.stop, volume.offset_bits));
    trace.note(&(volume.min_offset(), volume.seq_store_padding()));
    for section in [
        volume.hash_table(),
        volume.offsets(),
        volume.lid_map(),
        volume.subjects(),
        volume.chunks(),
    ] {
        let sum = section
            .iter()
            .fold(0u32, |sum, &word| sum.wrapping_add(word));
        trace.note(&(section.len(), sum));
    }
    trace.note_bytes(volume.seq_store());

    // Pieces of the first and the longest sequence, the second over the ends of several chunks.
    let [first, _, longest, ..] = sequences();
    let query: Vec<u8> = [&first[50..250], &longest[300..900]]
        .concat()
        .bytes()
        .map(|letter| match letter {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            _ => 3,
        })
        .collect();
    let segments = [(0, 200), (200, query.len() as u32)];
    let masked = [(0, vec![(60, 90)]), (2, vec![(400, 500), (700, 720)])];
    for two_hits in [0, 40] {
        for masks in [&[][..], &masked] {
            let options = SearchOptions {
                word_size: WORD_SIZE,
                two_hits,
            };
            let pool = SearchPool::x_serial(crate::utils::stop::Stop::NONE);
            let Ok(seeds) = search(&volume, &query, &segments, options, masks, &pool) else {
                trace.note("corrupt");
                continue;
            };
            // The sequences and chunks of the database, which the index may not have.
            for subject in 0..SEQUENCES {
                trace.note(&seeds.has_seeds(subject));
                for chunk in 0..8 {
                    if !seeds.chunk_of_a_later_sequence(subject, chunk) {
                        trace.note(&seeds.seeds(subject, chunk));
                    }
                }
            }
        }
    }
}
