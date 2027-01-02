//! The preliminary stage's reads of a database (`x_read_block`, `StageBlock`,
//! `SubjectPacked`, `StageWindow`): a long sequence's stored bytes stay in the file and are read
//! where the kernel needs them. The loops give the kernel the bytes that the whole read of
//! each block gives (`SeqDb::read_nucleotide_search_block`), at one thread, in the rounds and in
//! the window, and a failed read of a deferred sequence's bytes is its block's error, at that
//! block's place in ordinal order.

use std::ffi::OsString;
use std::path::Path;
#[cfg(target_os = "linux")]
use std::path::PathBuf;
use std::sync::atomic::AtomicU64;
use std::sync::{Mutex, OnceLock};

use super::*;
#[cfg(target_os = "linux")]
use crate::seqdb::file::{failing_ranges, refused_reads};
use crate::utils::random_tests::Random;
use crate::utils::test_dir::TempDir;

/// The lengths of the long sequences of the test database (each a block of its own): below one
/// chunk, one chunk, the longest sequences that the block holds whole (5,000,001 to 5,000,003
/// letters: 1,250,001 stored bytes at most), the first deferred one, and three chunks.
const LONG: [usize; 6] = [
    4_500_000, 5_000_000, 5_000_001, 5_000_003, 5_000_004, 10_000_000,
];

/// The number of short sequences before and after the long ones.
const SHORT_BEFORE: usize = 300;
const SHORT_AFTER: usize = 40;

/// The ordinal of the long sequence of `LONG[i]` letters.
fn long_ordinal(i: usize) -> u32 {
    (SHORT_BEFORE + i) as u32
}

/// Letters from a fixed generator, with a run of `N` and an `R` (ambiguity data).
fn letters(seed: u64, len: usize) -> Vec<u8> {
    let mut random = Random::splitmix(seed);
    let mut out = random.picks(b"ACGT", len);
    if len > 2_000 {
        out[len - 1_500..len - 1_490].copy_from_slice(b"NNNNNNNNNN");
        out[len / 3] = b'R';
    }
    out
}

/// The FASTA text of the test database.
fn fasta() -> Vec<u8> {
    let lengths = (0..SHORT_BEFORE)
        .map(|i| 500 + (i * 37) % 1_000)
        .chain(LONG)
        .chain((0..SHORT_AFTER).map(|i| 700 + i * 11));
    let mut text = Vec::new();
    for (i, len) in lengths.enumerate() {
        text.extend(format!(">seq{i} test sequence {len}\n").bytes());
        for line in letters(i as u64 + 1, len).chunks(80) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    text
}

/// `run_makeblastdb` with `args` (its input files are the caller's).
fn makeblastdb(args: &[&str]) {
    let (mut output, mut diagnostics) = (Vec::new(), Vec::new());
    crate::api::run_makeblastdb(args, &mut std::io::empty(), &mut output, &mut diagnostics)
        .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
}

/// The name of the database `base` in `dir`: on Linux with the path that its files are opened by,
/// which `failing_ranges` and `refused_reads` compare.
fn name_in(dir: &TempDir, base: &str) -> String {
    let dir = if cfg!(target_os = "linux") {
        dir.canonicalize().unwrap()
    } else {
        dir.to_path_buf()
    };
    dir.join(base).to_str().unwrap().to_string()
}

/// The files of the test database, made once by `run_makeblastdb` in volumes of at most 3 MB
/// (several volumes; the deferred sequences in later ones), 9 MB kept in memory: no directory
/// outlives its test.
fn made() -> &'static Vec<(OsString, Vec<u8>)> {
    static MADE: OnceLock<Vec<(OsString, Vec<u8>)>> = OnceLock::new();
    MADE.get_or_init(|| {
        let dir = TempDir::unique("bnread-stage-made");
        let input = dir.join("stage.fna");
        std::fs::write(&input, fasta()).unwrap();
        makeblastdb(&[
            "-in",
            input.to_str().unwrap(),
            "-dbtype",
            "nucl",
            "-max_file_sz",
            "3MB",
            "-out",
            &name_in(&dir, "stage"),
        ]);
        std::fs::remove_file(&input).unwrap();
        std::fs::read_dir(&*dir)
            .unwrap()
            .map(|entry| {
                let entry = entry.unwrap();
                (entry.file_name(), std::fs::read(entry.path()).unwrap())
            })
            .collect()
    })
}

/// The test database in a directory of the test's own, removed when the test ends, and its name.
fn copied(tag: &str) -> (TempDir, String) {
    let dir = TempDir::unique(&format!("bnread-stage-{tag}"));
    for (file, bytes) in made() {
        std::fs::write(dir.join(file), bytes).unwrap();
    }
    let name = name_in(&dir, "stage");
    (dir, name)
}

fn open(name: &str) -> BlastnDatabase {
    BlastnDatabase::open(name, &ApplicationSettings::default())
        .unwrap_or_else(|error| panic!("{name}: {error:#}"))
}

/// What the kernel saw of one subject: its ordinal, length and whole stored bytes.
type Seen = (u32, usize, Vec<u8>);

/// The loops of the preliminary stage.
#[derive(Clone, Copy, Debug)]
enum Loop {
    OneThread,
    #[cfg(feature = "parallel")]
    Rounds,
    #[cfg(feature = "parallel")]
    Window,
}

fn loops() -> Vec<Loop> {
    vec![
        Loop::OneThread,
        #[cfg(feature = "parallel")]
        Loop::Rounds,
        #[cfg(feature = "parallel")]
        Loop::Window,
    ]
}

/// The stored bytes of `subject` as the preliminary stage reads them (`StageWindow`): each
/// chunk of its split (`SubjectSplitState`, NCBI's overlap of 100 letters) reads the bytes of
/// `SubjectChunk::packed_range` through `SubjectPacked::bytes`, into one window for all the
/// chunks, the search of the subject stopping at a failed read.
/// The chunks' bytes put together, each overlap checked equal to the bytes put there before, or
/// `None` after a failed read. Also the number of chunks.
fn chunk_read(subject: &BlastnSubjectRef<'_>) -> Option<(Vec<u8>, usize)> {
    let stored = subject.packed.stored_len();
    let mut out = vec![None::<u8>; stored];
    let mut split = super::super::SubjectSplitState::new(subject.length, Vec::new());
    let (mut window, mut chunks) = (None, 0);
    loop {
        let chunk = match split.next_chunk(false, crate::core::subject_split::DBSEQ_CHUNK_OVERLAP) {
            super::super::SubjectChunkStatus::Ok(chunk) => chunk,
            super::super::SubjectChunkStatus::NoRange => continue,
            super::super::SubjectChunkStatus::Done => break,
        };
        chunks += 1;
        let (from, to) = chunk.packed_range(stored);
        let bytes = subject.packed.bytes(from, to, &mut window);
        for (place, &byte) in out[from..to].iter_mut().zip(bytes?) {
            assert!(
                place.is_none_or(|kept| kept == byte),
                "overlap at {from}..{to}"
            );
            *place = Some(byte);
        }
    }
    let out = out.into_iter().collect::<Option<Vec<u8>>>();
    Some((out.expect("the chunks cover the stored bytes"), chunks))
}

/// How the test's kernel reads a subject's bytes.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Read {
    /// `SubjectPacked::whole` (the cold whole read that B2 removed from `prelim_subject`).
    Whole,
    /// Chunk by chunk, as `prelim_chunk_hits` (`chunk_read`).
    Chunks,
}

/// The search of `database` by `how` with a kernel that reads each subject's stored bytes by
/// `read` (no list after a failed read): what it saw in ordinal order, or the search's error.
fn run_by(
    database: &BlastnDatabase,
    how: Loop,
    read: Read,
) -> std::result::Result<Vec<Seen>, String> {
    run_until(database, how, read, u32::MAX)
}

/// `run_by` for a search that ends at the ordinal id `end` (`BlockCut::end`).
fn run_until(
    database: &BlastnDatabase,
    how: Loop,
    read: Read,
    end: u32,
) -> std::result::Result<Vec<Seen>, String> {
    let bytes = BLOCK_BYTES;
    let cut = BlockCut { bytes, end };
    let seen = Mutex::new(Vec::new());
    let kernel = |_: &mut u32, ordinal: u32, subject: BlastnSubjectRef<'_>| {
        let bytes = match read {
            Read::Whole => subject.packed.whole(&mut None)?.to_vec(),
            Read::Chunks => chunk_read(&subject)?.0,
        };
        assert_eq!(bytes.len(), subject.packed.stored_len());
        seen.lock().unwrap().push((ordinal, subject.length, bytes));
        Some(ordinal)
    };
    let mut merged = Vec::new();
    let mut merge = |ordinal: u32, kept: u32| {
        assert_eq!(ordinal, kept);
        merged.push(ordinal);
    };
    let threads = match how {
        Loop::OneThread => 1,
        #[cfg(feature = "parallel")]
        _ => 16,
    };
    crate::utils::threading::with_search_pool(threads, "blastn", |pool| match how {
        Loop::OneThread => search_blocks_of(
            database,
            pool,
            false,
            cut,
            2,
            &|_| 0u32,
            &kernel,
            &mut merge,
        ),
        #[cfg(feature = "parallel")]
        Loop::Rounds => search_rounds(database, pool, cut, 2, &|_| 0u32, &kernel, &mut merge),
        #[cfg(feature = "parallel")]
        Loop::Window => {
            x_db_stream::x_search_blocks_stream(database, pool, cut, &|_| 0u32, &kernel, &mut merge)
        }
    })
    .map_err(|error| format!("{error:#}"))?;
    let mut seen = seen.into_inner().unwrap();
    seen.sort_by_key(|entry| entry.0);
    assert_eq!(merged, seen.iter().map(|entry| entry.0).collect::<Vec<_>>());
    Ok(seen)
}

/// What the whole read of each block gives (`SeqDb::read_nucleotide_search_block`, the reader
/// before BNREAD): the sequences with letters, in ordinal order.
fn whole_read(database: &BlastnDatabase) -> Vec<Seen> {
    let db = &database.db;
    let (mut out, mut next) = (Vec::new(), 0);
    while let Some(range) = db.next_block(next, BLOCK_BYTES) {
        let block = db.read_nucleotide_search_block(range).unwrap();
        for i in 0..block.len() {
            let (packed, length) = block.nucleotide_packed_len(i).unwrap();
            if length > 0 {
                out.push((range.first_ordinal + i as u32, length, packed.to_vec()));
            }
        }
        next = range.end_ordinal();
    }
    out
}

/// The block of the sequence `ordinal` (a block of its own).
fn block_of(db: &crate::seqdb::SeqDb, ordinal: u32) -> crate::seqdb::BlockRange {
    let mut next = 0;
    while let Some(range) = db.next_block(next, BLOCK_BYTES) {
        if range.first_ordinal <= ordinal && ordinal < range.end_ordinal() {
            return range;
        }
        next = range.end_ordinal();
    }
    panic!("no block holds {ordinal}")
}

/// The sequence file of the volume of `range` and the offset of the stored bytes of the
/// (deferred) sequence `ordinal`, with their number.
#[cfg(target_os = "linux")]
fn stored_at(database: &BlastnDatabase, name: &str, ordinal: u32) -> (PathBuf, u64, usize) {
    let db = &database.db;
    let range = block_of(db, ordinal);
    let read = db
        .x_read_nucleotide_stage_block(range, Some((JOB_BYTES, || true)), None)
        .unwrap();
    let deferred = read.deferred().expect("a deferred sequence");
    // A database of one volume has no volume number in its files' names.
    let path = [
        format!("{name}.{:02}.nsq", range.volume),
        format!("{name}.nsq"),
    ]
    .into_iter()
    .map(PathBuf::from)
    .find(|path| path.exists())
    .expect("the volume's sequence file");
    (path, deferred.start, deferred.stored)
}

/// The bound of one job's bytes (`JOB_BYTES`): a sequence of up to 5,000,003 letters (1,250,001
/// stored bytes) is held whole by its block, read in one read; one of 5,000,004 letters or more
/// is deferred, its block reading its last byte only, not into the worker's buffer, and its bytes
/// read where the kernel reads them. A block of several short sequences is read in one read, as
/// the whole read of it.
#[cfg(target_os = "linux")]
#[test]
fn a_block_holds_a_sequence_whole_up_to_one_jobs_bytes() {
    let (_dir, name) = copied("forms");
    let database = open(&name);
    let db = &database.db;
    for (i, &len) in LONG.iter().enumerate() {
        let range = block_of(db, long_ordinal(i));
        assert_eq!(
            range.end_ordinal() - range.first_ordinal,
            1,
            "{len} letters"
        );
        let path = PathBuf::from(format!("{name}.{:02}.nsq", range.volume));
        // The whole read first: the first read of a volume's sequence file opens it, which reads
        // its first byte (`DbFile::open`), and the reads counted below are the block's own.
        let whole = db.read_nucleotide_search_block(range).unwrap();
        failing_ranges::watch(&path);
        let mut kept = vec![7u8; 100];
        let read = db
            .x_read_nucleotide_stage_block(range, Some((JOB_BYTES, || true)), Some(&mut kept))
            .unwrap();
        let deferred = len > 5_000_003;
        assert_eq!(read.is_deferred(0), deferred, "{len} letters");
        assert_eq!(failing_ranges::reads(&path), 1, "{len} letters");
        if deferred {
            assert_eq!(read.deferred_len().unwrap(), len);
            let (packed, _) = whole.nucleotide_packed_len(0).unwrap();
            assert_eq!(read.deferred().unwrap().stored, packed.len());
            read.x_into_kept(&mut kept);
            assert_eq!(kept, [7u8; 100]);
        } else {
            assert_eq!(
                read.nucleotide_packed_len(0).unwrap(),
                whole.nucleotide_packed_len(0).unwrap()
            );
            assert_eq!(read.nucleotide_packed_len(0).unwrap().1, len);
        }
    }
    // The short sequences' first block: one read, as the whole read.
    let range = db.next_block(0, BLOCK_BYTES).unwrap();
    assert!(range.end_ordinal() > 100);
    let path = PathBuf::from(format!("{name}.00.nsq"));
    failing_ranges::watch(&path);
    let whole = db.read_nucleotide_search_block(range).unwrap();
    let whole_reads = failing_ranges::reads(&path);
    failing_ranges::watch(&path);
    let read = db
        .x_read_nucleotide_stage_block(range, Some((JOB_BYTES, || true)), None)
        .unwrap();
    assert_eq!(failing_ranges::reads(&path), whole_reads);
    assert_eq!(read.len(), whole.len());
    for i in 0..whole.len() {
        assert!(!read.is_deferred(i));
        assert_eq!(
            read.nucleotide_packed_len(i).unwrap(),
            whole.nucleotide_packed_len(i).unwrap()
        );
    }
}

/// A window's buffer (`StageWindow`) has room for one job's bytes and holds only those of its longest
/// read: a short last chunk, searched as a job of its own, touches no more. A longer read after it
/// gives the bytes of the file too.
#[test]
fn a_window_holds_no_more_than_it_reads() {
    let (_dir, name) = copied("window");
    let database = open(&name);
    let db = &database.db;
    let range = block_of(db, long_ordinal(LONG.len() - 1));
    let whole = db.read_nucleotide_search_block(range).unwrap();
    let packed = whole.nucleotide_packed(0);
    let extensions = AtomicU64::new(0);
    let block = x_read_block(db, range, &mut Vec::new(), &extensions).unwrap();
    let mut window = block.x_window();
    let (stored, job) = (packed.len(), JOB_BYTES as usize);
    for (from, to, read) in [
        (stored - 1_000, stored - 10, 1_000),
        (0, 10, job),
        (stored - 2_000, stored, job),
    ] {
        let letters = window.x_held(from, to).unwrap();
        assert_eq!(letters.packed, &packed[from..stored.min(from + job)]);
        assert_eq!(window.bytes.len(), read, "{from}..{to}");
        assert!(window.bytes.capacity() >= job);
    }
}

/// The letters of an `-ungapped` search's re-evaluation (`BlastnDatabase::with_blastna`) are those
/// of the whole read of the sequence, with its ambiguity codes, whole and in ranges: of a sequence that its block holds,
/// of one whose stored bytes the block holds without the ambiguity data (5,000,000 to 5,000,003
/// letters), and of a deferred one.
#[test]
fn re_evaluated_letters_are_those_of_the_whole_read() {
    let (_dir, name) = copied("letters");
    let database = open(&name);
    let db = &database.db;
    // Sequences by what their block holds: all, the stored bytes alone, the last byte alone.
    let mut held = [0usize; 3];
    let mut next = 0;
    while let Some(range) = db.next_block(next, BLOCK_BYTES) {
        let whole = db.read_nucleotide_search_block(range).unwrap();
        let read = db
            .x_read_nucleotide_stage_block(range, Some((JOB_BYTES, || true)), None)
            .unwrap();
        let extensions = AtomicU64::new(0);
        let block = StageBlock {
            db,
            range,
            read,
            extensions: &extensions,
            error: Mutex::new(None),
        };
        for i in 0..block.len() {
            let ordinal = range.first_ordinal + i as u32;
            let case = match (block.read.x_holding(i), block.read.is_deferred(i)) {
                (Some(_), false) => 0,
                (None, false) => 1,
                (None, true) => 2,
                (Some(_), true) => panic!("ordinal {ordinal}: deferred and held"),
            };
            held[case] += 1;
            let expected = whole.nucleotide_blastna(i).unwrap();
            let masks = &mut MaskBlock::default();
            let same = database
                .with_blastna(&block, ordinal, None, masks, |letters| {
                    let expected = &expected[1..expected.len() - 1];
                    let length = letters.length();
                    assert_eq!(length, expected.len());
                    // The whole, ranges at every place in a stored byte with the `R` at a third
                    // and the run of `N` near the end across their ends, and the last letter.
                    let (third, run) = (length / 3, length.saturating_sub(1_495));
                    let mut ranges = vec![(0, length), (length - 1, length), (third, third)];
                    for at in 0..5 {
                        ranges.push((third.saturating_sub(at), (third + 2 * at).min(length)));
                        ranges.push((third + 1, (third + 9 + at).min(length)));
                        ranges.push((run.min(third + at), (run + at).min(length)));
                        ranges.push((run + at, length));
                    }
                    let mut same = true;
                    for (from, to) in ranges {
                        // (what the buffer held does not stay)
                        let mut out = vec![0xee; to - from];
                        letters.read(from, to, &mut out)?;
                        same &= out == expected[from..to];
                    }
                    Ok(same)
                })
                .unwrap();
            assert!(same, "ordinal {ordinal}");
        }
        next = range.end_ordinal();
    }
    assert_eq!(held, [SHORT_BEFORE + SHORT_AFTER + 1, 3, 2]);
}

/// A nucleotide of `length` bases for the re-evaluation: its packed bases, its ambiguity runs (one
/// in every 5,000 bases of any NCBI4na code, and one over each end of a stretch of 5,000,000, the
/// sequence's own end too), hard masks laid alike, and its BLASTNA letters without the masks, made
/// here base by base.
struct Nucleotide {
    packed: Vec<u8>,
    runs: Vec<crate::seqdb::AmbiguityRun>,
    masks: Vec<(u32, u32)>,
    letters: Vec<u8>,
}

impl Nucleotide {
    fn new(length: usize, random: &mut Random) -> Self {
        let mut letters: Vec<u8> = (0..length).map(|_| random.below(4) as u8).collect();
        let packed = (letters.chunks(4))
            .map(|four| (0..4).fold(0, |byte, i| (byte << 2) | four.get(i).copied().unwrap_or(0)))
            .collect();
        let (mut runs, mut masks) = (Vec::new(), Vec::new());
        for start in (0..length).step_by(5_000) {
            let at = start + 100 + random.below(3_000);
            runs.push((at, 1 + random.below(20), random.below(16) as u8));
            if start.is_multiple_of(20_000) {
                masks.push((at + 30, at + 90));
            }
            if (start + 5_000).is_multiple_of(5_000_000) {
                runs.push((start + 4_995, 17, 15));
                masks.push((start + 4_950, start + 5_040));
            }
        }
        for &(at, run, code) in &runs {
            let letter = encode_iupac(b"-ACMGRSVTWYHKDBN"[usize::from(code)]);
            letters[at.min(length)..(at + run).min(length)].fill(letter);
        }
        let ends = |from: usize, to: usize| (from.min(length) as u32, to.min(length) as u32);
        Self {
            packed,
            runs: (runs.iter().filter(|run| run.0 < length))
                .map(|&(offset, run, ncbi4na)| crate::seqdb::AmbiguityRun {
                    offset: offset as u32,
                    length: run as u32,
                    ncbi4na,
                })
                .collect(),
            masks: (masks.iter().map(|&(from, to)| ends(from, to)))
                .filter(|mask| mask.0 < mask.1)
                .collect(),
            letters,
        }
    }
}

/// The BLASTNA code of an IUPAC letter.
fn encode_iupac(letter: u8) -> u8 {
    crate::core::blast_encoding::encode_iupac_to_blastna(&[letter])[0]
}

/// The re-evaluation of a list by units of the sequence (`ungapped_subject_stage`), on the threads
/// of a pool and one after another, gives the list of a walk over the whole sequence's letters, made
/// here: a sequence of exactly one unit and one of three, with HSPs at its first and last base, past
/// its end, over the ends of units and over a whole unit, with ambiguity runs and hard masks over
/// those ends, and HSPs that the cutoff, the identity and the e-value drop. Each run of HSPs of a unit
/// less than 1,024 letters apart is unpacked once, nothing else is, and the error of several units is
/// that of the first by place.
#[test]
fn units_of_a_sequence_give_the_list_of_the_whole_sequence() {
    use super::super::{
        sort_prelim_hits_by_score, ungapped, ungapped_subject_stage, PrelimHit, PrelimReap,
    };
    use crate::utils::threading::{with_search_pool, SearchPool};

    const CUTOFF: i32 = 50;
    const IDENTITY: f64 = 80.0;
    let random = &mut Random::xorshift(0x1234_5678_9abc_def1);
    let matrix: [i32; 256] = std::array::from_fn(|at| match (at / 16, at % 16) {
        (query, subject) if query == subject && query < 4 => 2,
        (15, _) | (_, 15) => -40,
        _ => -1,
    });
    let evalue_of = |hit: &PrelimHit| 700.0 / f64::from(hit.prelim_score);
    for (length, units) in [(5_000_000usize, 1usize), (10_000_137, 3)] {
        let subject = Nucleotide::new(length, random);
        let mut spans = vec![
            (0, 100),
            (0, 1),
            (length - 100, 100),
            (length - 1, 1),
            (length - 60, 66),
            (4_999_930, 140),
            (4_999_999, 120),
            (5_000_000, 90),
            (9_999_900, 200),
            (9_999_999, 138),
            (10_000_000, 137),
            (4_999_000, 5_002_000),
        ];
        spans.extend((0..600).map(|_| (random.below(length - 400), 20 + random.below(300))));
        spans.retain(|span| span.0 < length);
        // The queries one after another: the sequence's letters with some drawn again.
        let mut query = Vec::new();
        let mut hits = Vec::new();
        for (i, &(from, letters)) in spans.iter().enumerate() {
            let drawn = match i {
                0..12 => 0,
                _ if i % 3 == 2 => 35,
                _ => 5,
            };
            let at = query.len() as i32;
            query.extend((from..from + letters).map(|place| {
                let letter = subject.letters.get(place).copied().unwrap_or(0);
                match letter {
                    0..=3 if random.below(100) >= drawn => letter,
                    _ => random.below(4) as u8,
                }
            }));
            let mut hit = PrelimHit {
                context_idx: 0,
                query_idx: 0,
                query_frame: 1,
                query_context_offset: 0,
                prelim_qs: at,
                prelim_qe: at + letters as i32,
                prelim_ss: from,
                prelim_se: from + letters,
                prelim_score: 60 + random.below(400),
                seed_qs: at,
                seed_ss: from,
                prelim_evalue: 0.0,
            };
            hit.prelim_evalue = evalue_of(&hit);
            hits.push(hit);
        }
        let mut masked_query = query.clone();
        for _ in 0..200 {
            let at = random.below(query.len());
            masked_query[at] = 14;
        }
        let values = |hits: &[PrelimHit]| -> Vec<_> {
            (hits.iter())
                .map(|hit| {
                    let places = (hit.prelim_qs, hit.prelim_qe, hit.prelim_ss, hit.prelim_se);
                    (places, hit.prelim_score, hit.prelim_evalue.to_bits())
                })
                .collect()
        };
        for masks in [&[][..], &subject.masks] {
            // The whole sequence's letters, and the list re-evaluated on them.
            let mut whole = subject.letters.clone();
            for &(from, to) in masks {
                whole[from as usize..to as usize].fill(HARD_MASK_BLASTNA);
            }
            let mut expected = hits.clone();
            let (mut by_cutoff, mut by_identity) = (0, 0);
            expected.retain_mut(|hit| {
                let Some(found) = ungapped::reevaluate_with_ambiguities_ungapped(
                    &masked_query,
                    &whole,
                    hit.prelim_qs as usize,
                    hit.prelim_ss,
                    (hit.prelim_qe - hit.prelim_qs) as usize,
                    CUTOFF,
                    &matrix,
                ) else {
                    by_cutoff += 1;
                    return false;
                };
                let same = (query[found.q_offset..found.q_end].iter())
                    .zip(&whole[found.s_offset..found.s_end])
                    .filter(|(query, subject)| query == subject)
                    .count();
                if (same as f64) * 100.0 < IDENTITY * (found.q_end - found.q_offset) as f64 {
                    by_identity += 1;
                    return false;
                }
                hit.prelim_score = found.score;
                (hit.prelim_qs, hit.prelim_qe) = (found.q_offset as i32, found.q_end as i32);
                (hit.prelim_ss, hit.prelim_se) = (found.s_offset, found.s_end);
                hit.prelim_evalue = evalue_of(hit);
                true
            });
            sort_prelim_hits_by_score(&mut expected);
            let kept = expected.len();
            expected.retain(|hit| hit.prelim_evalue <= 10.0);
            assert!(by_cutoff > 10 && by_identity > 20 && kept > expected.len());
            assert!(expected.len() > 100 && expected.iter().any(|hit| hit.prelim_ss == 0));
            // (the run of ambiguity letters at the end, or a mask there, is not in an HSP)
            assert!(!masks.is_empty() || expected.iter().any(|hit| hit.prelim_se + 40 >= length));

            let letters = ReevaluationLetters {
                stored: crate::seqdb::XStoredLetters::held(&subject.packed, length, &subject.runs),
                hard_masks: masks,
                program: "blastn",
            };
            let check = |pool: &SearchPool<'_>, threads: usize| {
                let stage = |found: &mut Vec<PrelimHit>,
                             read: &(dyn Fn(usize, usize, &mut [u8]) -> Result<()> + Sync)| {
                    ungapped_subject_stage(
                        found,
                        length,
                        &read,
                        pool,
                        &masked_query,
                        &query,
                        &matrix,
                        &[CUTOFF],
                        IDENTITY,
                        evalue_of,
                        PrelimReap::Evalue(10.0),
                    )
                };
                let reads = Mutex::new(Vec::new());
                let mut found = hits.clone();
                stage(&mut found, &|from, to, out| {
                    reads.lock().unwrap().push((from, to));
                    letters.read(from, to, out)
                })
                .unwrap();
                assert!(
                    values(&found) == values(&expected),
                    "{length} letters, {} masks, {threads} threads",
                    masks.len()
                );
                let mut reads = reads.into_inner().unwrap();
                reads.sort_unstable();
                // The runs, by a walk over the HSPs in the order of their places.
                let mut places: Vec<(usize, usize)> = (hits.iter())
                    .map(|hit| (hit.prelim_ss, hit.prelim_se.min(length)))
                    .collect();
                places.sort_unstable();
                let mut runs: Vec<(usize, usize)> = Vec::new();
                for (from, to) in places {
                    match runs.last_mut() {
                        Some(run)
                            if run.0 / 5_000_000 == from / 5_000_000 && from <= run.1 + 1024 =>
                        {
                            run.1 = run.1.max(to);
                        }
                        _ => runs.push((from, to)),
                    }
                }
                runs.sort_unstable();
                assert!(runs.len() > 50 * units);
                assert_eq!(reads, runs);
                let error = stage(&mut hits.clone(), &|from, _, _| match from {
                    ..5_000_000 if units > 1 => Ok(()),
                    _ => Err(anyhow::anyhow!("no letters from {from}")),
                });
                let failing = |read: &&(usize, usize)| units == 1 || read.0 >= 5_000_000;
                let first = reads.iter().find(failing).unwrap().0;
                assert_eq!(
                    error.unwrap_err().to_string(),
                    format!("no letters from {first}")
                );
            };
            check(&SearchPool::x_serial(), 1);
            with_search_pool(4, "blastn", |pool| {
                check(pool, 4);
                Ok(())
            })
            .unwrap();
        }
    }
}

/// Every loop gives the kernel the bytes of the whole read, every sequence once, in several
/// volumes, with a list of OIDs too, and the fixtures' databases.
#[test]
fn the_loops_give_the_bytes_of_the_whole_read() {
    let (_dir, name) = copied("loops");
    let mut listed = open(&name);
    listed.db.x_keep_oids(|oid| oid % 3 != 1);
    for database in [open(&name), listed] {
        let reference = whole_read(&database);
        assert!(reference.iter().any(|entry| entry.1 == 10_000_000));
        for how in loops() {
            for read in [Read::Whole, Read::Chunks] {
                let seen = run_by(&database, how, read).unwrap();
                assert!(seen == reference, "{how:?} {read:?}");
            }
        }
    }
    for fixture in ["nucl_mv", "nucl_v4"] {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/seqdb/db")
            .join(fixture);
        let database = open(path.to_str().unwrap());
        let reference = whole_read(&database);
        for how in loops() {
            for read in [Read::Whole, Read::Chunks] {
                let seen = run_by(&database, how, read).unwrap();
                assert!(seen == reference, "{fixture} {how:?} {read:?}");
            }
        }
    }
}

/// The search's error text for a failed read of `path` (`search_read_error`).
#[cfg(target_os = "linux")]
fn read_error(database: &BlastnDatabase, path: &Path, source: std::io::Error) -> String {
    let error = crate::seqdb::SeqDbError::Read {
        path: path.to_path_buf(),
        source,
    };
    format!("{:#}", search_read_error(error, database.program))
}

/// A deferred sequence's last stored byte is read with its block: a sequence file that the
/// system gives only up to it fails each loop at that block as the whole read fails it.
#[cfg(target_os = "linux")]
#[test]
fn a_deferred_sequences_unreadable_last_byte_fails_its_block_as_the_whole_read() {
    let (dir, name) = copied("last-byte");
    let (path, start, stored) = stored_at(&open(&name), &name, long_ordinal(5));
    let short = dir.join("short");
    let bytes = std::fs::read(&path).unwrap();
    std::fs::write(&short, &bytes[..(start as usize + stored - 1)]).unwrap();
    refused_reads::refuse(&path, &short);
    let database = open(&name);
    let range = block_of(&database.db, long_ordinal(5));
    let whole = database.db.read_nucleotide_search_block(range).unwrap_err();
    let expected = format!("{:#}", search_read_error(whole, database.program));
    for how in loops() {
        for read in [Read::Whole, Read::Chunks] {
            let error = run_by(&database, how, read).unwrap_err();
            assert_eq!(error, expected, "{how:?} {read:?}");
        }
    }
    // The one-thread order that a cut search returns (`x_one_thread_error`) meets it at the
    // block's read, whatever the cut's error.
    #[cfg(feature = "parallel")]
    assert_eq!(
        format!(
            "{:#}",
            x_db_cut::x_one_thread_error(&database, u32::MAX, anyhow::anyhow!("another error"))
        ),
        expected
    );
}

/// A failed read of a deferred sequence's bytes past its first chunk (a middle range of a file
/// whose later bytes read) is its block's error: each loop returns it before a later block's
/// read error; the one-thread order that a cut search returns (`x_one_thread_error`) is the same.
#[cfg(target_os = "linux")]
#[test]
fn a_deferred_sequences_failed_read_is_its_blocks_error_in_ordinal_order() {
    let (_dir, name) = copied("middle");
    let database = open(&name);
    let (path, start, _) = stored_at(&database, &name, long_ordinal(5));
    let low = start + 2_000_000;
    failing_ranges::fail(&path, low, low + 8);
    // A later block's read: the last byte of the last sequence (no ambiguity data), the end
    // of its volume's sequence file.
    let last = (SHORT_BEFORE + LONG.len() + SHORT_AFTER - 1) as u32;
    let later = block_of(&database.db, last);
    assert!(later.first_ordinal > long_ordinal(5));
    let later_path = PathBuf::from(format!("{name}.{:02}.nsq", later.volume));
    let end = std::fs::metadata(&later_path).unwrap().len();
    failing_ranges::fail(&later_path, end - 1, end);
    let expected = read_error(
        &database,
        &path,
        std::io::Error::other(format!("the test's failing range {low}..{}", low + 8)),
    );
    // Under `parallel` only: the cut search below.
    #[cfg(feature = "parallel")]
    let later_error = read_error(
        &database,
        &later_path,
        std::io::Error::other(format!("the test's failing range {}..{end}", end - 1)),
    );
    for how in loops() {
        for read in [Read::Whole, Read::Chunks] {
            let error = run_by(&database, how, read).unwrap_err();
            assert_eq!(error, expected, "{how:?} {read:?}");
        }
    }
    // A search that ends at the deferred sequence reads none of its bytes; one that ends after it
    // returns its error.
    let deferred = long_ordinal(5);
    for how in loops() {
        let seen = run_until(&database, how, Read::Chunks, deferred).unwrap();
        assert!(!seen.is_empty(), "{how:?}");
        assert!(seen.iter().all(|entry| entry.0 < deferred), "{how:?}");
        let error = run_until(&database, how, Read::Chunks, deferred + 1).unwrap_err();
        assert_eq!(error, expected, "{how:?}");
    }
    #[cfg(feature = "parallel")]
    {
        // The cut search's error is the deferred read's: the one-thread order returns it.
        let cut = anyhow::anyhow!("{expected}");
        assert_eq!(
            format!(
                "{:#}",
                x_db_cut::x_one_thread_error(&database, u32::MAX, cut)
            ),
            expected
        );
        // Another one: the search did not read the deferred bytes; the later block's error.
        let other = anyhow::anyhow!("another error");
        assert_eq!(
            format!(
                "{:#}",
                x_db_cut::x_one_thread_error(&database, u32::MAX, other)
            ),
            later_error
        );
        // A search that ends at the later block does not read it: its own error stands.
        let other = anyhow::anyhow!("another error");
        let end = later.first_ordinal;
        assert_eq!(
            format!("{:#}", x_db_cut::x_one_thread_error(&database, end, other)),
            "another error"
        );
    }
}

/// The number of chunks of a subject of `length` letters (`SubjectSplitState`, no mask).
#[cfg(target_os = "linux")]
fn chunks_of(length: usize) -> usize {
    let mut split = super::super::SubjectSplitState::new(length, Vec::new());
    let mut chunks = 0;
    while let super::super::SubjectChunkStatus::Ok(_) =
        split.next_chunk(false, crate::core::subject_split::DBSEQ_CHUNK_OVERLAP)
    {
        chunks += 1;
    }
    chunks
}

/// `SubjectPacked::bytes` gives the whole read's bytes at any range of a subject: random ranges
/// and the edges of one job's bytes in a deferred sequence, the first and last stored bytes (the
/// last one holds the count of letters in it).
#[test]
fn a_subjects_bytes_at_any_range_are_the_whole_reads() {
    let (_dir, name) = copied("ranges");
    let database = open(&name);
    let reference: std::collections::HashMap<u32, Vec<u8>> = whole_read(&database)
        .into_iter()
        .map(|(ordinal, _, bytes)| (ordinal, bytes))
        .collect();
    let deferred = std::sync::atomic::AtomicUsize::new(0);
    let kernel = |_: &mut u32, ordinal: u32, subject: BlastnSubjectRef<'_>| {
        let whole = &reference[&ordinal];
        let stored = subject.packed.stored_len();
        assert_eq!(stored, whole.len());
        let mut pairs = vec![(0, stored), (stored - 1, stored), (0, 1)];
        if let SubjectPacked::Deferred(_) = subject.packed {
            deferred.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let first = JOB_BYTES as usize;
            pairs.extend([
                (first - 1, first),
                (first - 1, first + 1),
                (first, first + 1),
                (first, stored),
                (1, stored - 1),
            ]);
        }
        let mut random = Random::splitmix(u64::from(ordinal));
        for _ in 0..32 {
            let mut next = || random.below(stored);
            let (a, b) = (next(), next());
            pairs.push((a.min(b), a.max(b) + 1));
        }
        let mut window = None;
        for (from, to) in pairs {
            let bytes = subject.packed.bytes(from, to, &mut window).unwrap();
            assert!(bytes == &whole[from..to], "{ordinal} {from}..{to}");
        }
        Some(ordinal)
    };
    crate::utils::threading::with_search_pool(1, "blastn", |pool| {
        search_blocks_of(
            &database,
            pool,
            false,
            BlockCut::all(BLOCK_BYTES),
            2,
            &|_| 0u32,
            &kernel,
            &mut |_, _| {},
        )
    })
    .unwrap();
    // 5,000,004 and 10,000,000 letters.
    assert_eq!(deferred.into_inner(), 2);
}

/// The reads of the sequence files: a deferred sequence of `k` chunks is read in `k + 1` reads
/// (its last byte with its block, then its chunks, each in one read)
/// where the whole read of its block was one; the other blocks read what the whole read reads.
#[cfg(target_os = "linux")]
#[test]
fn a_deferred_sequence_is_read_once_per_chunk() {
    let (_dir, name) = copied("preads");
    let database = open(&name);
    let db = &database.db;
    let mut volumes = std::collections::BTreeMap::<usize, usize>::new();
    let mut next = 0;
    while let Some(range) = db.next_block(next, BLOCK_BYTES) {
        // The whole read of every block opens its volume's sequence file (`DbFile::open` reads
        // its first byte), so that the reads counted below are the blocks' own.
        db.read_nucleotide_search_block(range).unwrap();
        volumes.entry(range.volume).or_default();
        next = range.end_ordinal();
    }
    let path = |volume: usize| PathBuf::from(format!("{name}.{volume:02}.nsq"));
    for &volume in volumes.keys() {
        failing_ranges::watch(&path(volume));
    }
    whole_read(&database);
    for (&volume, reads) in volumes.iter_mut() {
        *reads = failing_ranges::reads(&path(volume));
        failing_ranges::watch(&path(volume));
    }
    let seen = run_by(&database, Loop::OneThread, Read::Chunks).unwrap();
    let mut expected = volumes.clone();
    for (i, &len) in LONG.iter().enumerate() {
        if len > 5_000_003 {
            let range = block_of(db, long_ordinal(i));
            *expected.get_mut(&range.volume).unwrap() += chunks_of(len);
        }
    }
    assert!(chunks_of(10_000_000) >= 3);
    for &volume in volumes.keys() {
        assert_eq!(
            failing_ranges::reads(&path(volume)),
            expected[&volume],
            "volume {volume}"
        );
    }
    assert_eq!(seen.len(), SHORT_BEFORE + LONG.len() + SHORT_AFTER);
}

/// Every loop's error is that of the test's failing `range` of `path`.
#[cfg(target_os = "linux")]
fn fails_with(database: &BlastnDatabase, path: &Path, range: std::ops::Range<u64>) {
    let expected = read_error(
        database,
        path,
        std::io::Error::other(format!(
            "the test's failing range {}..{}",
            range.start, range.end
        )),
    );
    for how in loops() {
        for read in [Read::Whole, Read::Chunks] {
            let error = run_by(database, how, read).unwrap_err();
            assert_eq!(error, expected, "{how:?} {read:?}");
        }
    }
}

/// A failed read of a deferred sequence's bytes in its first chunk or in its last one only (before
/// its last byte, which the block reads) is its block's error in each loop, the other chunks'
/// bytes readable; where its last byte cannot be read either, that is the error: the block reads it
/// first.
#[cfg(target_os = "linux")]
#[test]
fn a_failed_read_of_one_chunk_is_its_blocks_error() {
    let (_dir, name) = copied("one-chunk");
    let database = open(&name);
    let (path, start, stored) = stored_at(&database, &name, long_ordinal(5));
    let last = start + stored as u64 - 1;
    // Each range is added to those before it; a read names the lowest one that it meets.
    for range in [last - 15..last - 7, start + 16..start + 24, last..last + 1] {
        failing_ranges::fail(&path, range.start, range.end);
        fails_with(&database, &path, range);
    }
}

/// `StageBlock::record` keeps the failed read at the lowest byte, in either order of two (the
/// chunks of a batch on the pool end in any order).
#[test]
fn a_block_keeps_the_error_of_its_lowest_failed_read() {
    let (_dir, name) = copied("record");
    let database = open(&name);
    let range = database.db.next_block(0, BLOCK_BYTES).unwrap();
    for order in [[10, 20], [20, 10]] {
        let extensions = AtomicU64::new(0);
        let block = x_read_block(&database.db, range, &mut Vec::new(), &extensions).unwrap();
        assert!(!block.x_failed());
        for at in order {
            block.record(
                at,
                crate::seqdb::SeqDbError::Read {
                    path: name.clone().into(),
                    source: std::io::Error::other(format!("byte {at}")),
                },
            );
        }
        assert!(block.x_failed());
        let error = x_done_kept_block(block, &mut Vec::new()).unwrap_err();
        assert!(error.to_string().contains("byte 10"), "{error}");
    }
}

/// A search with `-db_hard_mask` through the kernel's own chunk loop (`collect_subject_prelim`):
/// a failing page in a masked gap, which the read of one job's bytes for the chunk before it
/// meets, fails nothing (that chunk's own bytes are read alone), and one in a chunk's letters is
/// the search's error, at one thread and on the pool; without the mask the gap's is too. With a hit
/// that ends at the gap, a failing page in the gap's first bases, which only the traceback decodes
/// (each HSP's range reaches 1,024 bases past it), is the search's error (`x_blastna_from_file`).
#[cfg(target_os = "linux")]
#[test]
fn a_failing_page_in_a_hard_masked_gap_fails_no_search() {
    let dir = TempDir::unique("bnread-stage-gap");
    let (input, masks) = (dir.join("gap.fna"), dir.join("gap.asnt"));
    let mut text = b">gap one sequence\n".to_vec();
    for line in letters(77, 8_000_000).chunks(80) {
        text.extend_from_slice(line);
        text.push(b'\n');
    }
    std::fs::write(&input, text).unwrap();
    // Hard ranges 0-6,499,999 (two chunks) and 7,000,000-7,999,999 (one).
    std::fs::write(
        &masks,
        "Blast-db-mask-info ::= {\n  algo-id 2,\n  algo-program dust,\n  algo-options \"gap\",\n  \
         masks {\n    masks {\n      packed-int {\n        {\n          from 6500000,\n          \
         to 6999999,\n          id local id 1\n        }\n      }\n    },\n    more FALSE\n  }\n}\n",
    )
    .unwrap();
    let args = ["-in", input.to_str().unwrap(), "-dbtype", "nucl"];
    let mask_args = ["-mask_data", masks.to_str().unwrap()];
    // With no hit the traceback, which reads a hit's letters, does not run.
    let query_of = |letters: &[u8]| [b">q\n".as_slice(), letters, b"\n".as_slice()].concat();
    let no_hit = query_of(&letters(78, 1_000));
    let hit = query_of(&letters(77, 8_000_000)[6_499_000..6_500_000]);
    let (gap, letter, past_hit) = (1_700_000, 1_800_000, 1_625_100);
    for (base, at, masked, query, fails) in [
        ("gap", gap, true, &no_hit, false),
        ("letters", letter, true, &no_hit, true),
        ("unmasked", gap, false, &no_hit, true),
        ("past", past_hit, true, &no_hit, false),
        ("traced", past_hit, true, &hit, true),
    ] {
        let name = name_in(&dir, base);
        makeblastdb(&[&args[..], &mask_args[..], &["-out", name.as_str()][..]].concat());
        let (path, start, _) = stored_at(&open(&name), &name, 0);
        failing_ranges::fail(&path, start + at, start + at + 8);
        for threads in ["1", "4"] {
            let mut options = vec!["-num_threads", threads];
            if masked {
                options.extend(["-db_hard_mask", "11"]);
            }
            let search = crate::api::validate(crate::api::Program::Blastn, &options).unwrap();
            let (records, _) = crate::api::read_inputs(&search, query, b"").unwrap();
            let inputs = crate::api::Inputs::database(&records, &name);
            let result = crate::api::run_collect(&search, inputs, &["6"]);
            match result {
                Ok(outcome) => {
                    assert!(!fails, "{base} at {threads} threads: no error");
                    assert!(outcome.reports[0].bytes.is_empty());
                }
                Err(error) => {
                    let text = error.to_string();
                    let range = format!("the test's failing range {}..", start + at);
                    assert!(
                        fails && text.contains(&range),
                        "{base} at {threads} threads: {text}"
                    );
                }
            }
        }
    }
}

/// Two long sequences after a short one, searched on the one-hit diagonal hash (a query of more than
/// 8,000 letters): the pool searches their chunks without the one-thread table's history, and keeps
/// what they find for the sequence's hand-over (`HandOver::Apart`). A chunk whose letters cannot be
/// read is the search's error at every thread count: the later sequence's when only that fails, the
/// earlier one's when both do.
#[cfg(target_os = "linux")]
#[test]
fn a_failed_read_of_a_chunk_kept_for_the_hand_over_is_the_searchs_error() {
    let dir = TempDir::unique("bnread-stage-apart");
    let input = dir.join("apart.fna");
    let mut text = Vec::new();
    for (seed, length) in [(81, 200), (82, 10_400_000), (83, 5_400_000)] {
        text.extend_from_slice(format!(">{seed}\n").as_bytes());
        for line in letters(seed, length).chunks(80) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    std::fs::write(&input, text).unwrap();
    let name = name_in(&dir, "apart");
    makeblastdb(&[
        "-in",
        input.to_str().unwrap(),
        "-dbtype",
        "nucl",
        "-out",
        &name,
    ]);
    // Its first 100 letters are the second sequence's, in the chunk after the one that fails.
    let query = [&letters(82, 6_000_100)[6_000_000..], &letters(84, 9_000)].concat();
    let query = [b">q\n".as_slice(), &query, b"\n".as_slice()].concat();
    let search_at = |threads: &str| {
        let options = ["-num_threads", threads, "-dust", "no"];
        let search = crate::api::validate(crate::api::Program::Blastn, &options).unwrap();
        let (records, _) = crate::api::read_inputs(&search, &query, b"").unwrap();
        let inputs = crate::api::Inputs::database(&records, &name);
        crate::api::run_collect(&search, inputs, &["6"])
            .map(|outcome| outcome.reports[0].bytes.clone())
            .map_err(|error| error.to_string())
    };
    let whole = search_at("1").unwrap();
    assert!(!whole.is_empty());
    for threads in ["2", "4", "16"] {
        assert_eq!(search_at(threads).unwrap(), whole, "{threads} threads");
    }
    for ordinal in [2, 1] {
        let (path, start, _) = stored_at(&open(&name), &name, ordinal);
        let at = start + 700_000;
        failing_ranges::fail(&path, at, at + 8);
        for threads in ["1", "2", "4", "16"] {
            let error = search_at(threads).unwrap_err();
            assert!(
                error.contains(&format!("the test's failing range {at}..")),
                "sequence {ordinal} at {threads} threads: {error}"
            );
        }
    }
}
