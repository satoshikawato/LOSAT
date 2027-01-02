//! The memory that `register` takes for long records and long lines: a record's letters have one block,
//! which the input's length bounds, and the reader keeps what it does not fill for the next one, whatever
//! records are between, so that a record of 2^30 letters and more, and many long records, fit in the 4 GiB
//! of a wasm32 module (docs/web/abi_v2.md §3). The runs that gap lines stand for have their place in it.
//! The index scan's list of the records takes blocks up to one length, however many records there are.
//! What `register` keeps has less than a page (64 KiB) of room beyond the entries of each of its lists, and
//! a run makes no list of its subjects' Bioseqs.
//! The holes between blocks are the allocator's: tests/v_abi.js looks at the module's own size.
//!
//! No NCBI counterpart: the memory of LOSAT Web's engine.

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
use std::io::Read;
use std::mem::size_of;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

use losat::web_adapter::{read_all, BytesReader, FastaInputSource, ReaderConfig, ToTheEnd};
use losat_web_adapter::input::{double, HostInput, Input};
use losat_web_adapter::run::{self, Program};
use losat_web_adapter::scan::{read_scanned, RecordList, ScanRecord, WithDeflines};
use losat_web_adapter::store;

/// The bytes held, the most held at a time and the longest block.
static HELD: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);
static LONGEST: AtomicUsize = AtomicUsize::new(0);
/// How many blocks longer than `BOUND` were taken.
static OVER: AtomicUsize = AtomicUsize::new(0);
static BOUND: AtomicUsize = AtomicUsize::new(usize::MAX);
/// The bytes that the last long block gave back, while nothing was taken since.
static BACK: AtomicUsize = AtomicUsize::new(0);
/// The blocks of `MIB` or more that were taken, but for those that took what `BACK` had: each of them can
/// make the memory grow, which in a wasm module never shrinks.
static NEW: AtomicUsize = AtomicUsize::new(0);
/// The longest block that there is memory for.
static LIMIT: AtomicUsize = AtomicUsize::new(usize::MAX);

struct Counted;

fn taken(size: usize) {
    PEAK.fetch_max(HELD.fetch_add(size, Relaxed) + size, Relaxed);
    LONGEST.fetch_max(size, Relaxed);
    if size > BOUND.load(Relaxed) {
        OVER.fetch_add(1, Relaxed);
    }
    if size > BACK.swap(0, Relaxed) && size >= MIB {
        NEW.fetch_add(1, Relaxed);
    }
}

// SAFETY: every call goes to `System` as it came.
unsafe impl GlobalAlloc for Counted {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        if layout.size() > LIMIT.load(Relaxed) {
            LONGEST.fetch_max(layout.size(), Relaxed);
            return std::ptr::null_mut();
        }
        taken(layout.size());
        System.alloc(layout)
    }

    unsafe fn dealloc(&self, block: *mut u8, layout: Layout) {
        HELD.fetch_sub(layout.size(), Relaxed);
        System.dealloc(block, layout)
    }

    /// A block that grows may move: the old one and the new one count together.
    unsafe fn realloc(&self, block: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        if size > LIMIT.load(Relaxed) {
            LONGEST.fetch_max(size, Relaxed);
            return std::ptr::null_mut();
        }
        if size > layout.size() {
            taken(size);
            HELD.fetch_sub(layout.size(), Relaxed);
        } else {
            let back = layout.size() - size;
            HELD.fetch_sub(back, Relaxed);
            if layout.size() >= MIB {
                BACK.store(back, Relaxed);
            }
        }
        System.realloc(block, layout, size)
    }
}

#[global_allocator]
static ALLOCATOR: Counted = Counted;

const MIB: usize = 1 << 20;
/// The width of `lines` with every letter on one line.
const ONE_LINE: usize = usize::MAX;

/// The memory of one `register` of `text`: the most held at a time, the longest block, and what stays.
fn registered(program: &str, role: u32, text: Vec<u8>, case: &str) -> (usize, usize, usize) {
    let input = text.len();
    double::set(double::Host {
        inputs: vec![text],
        window: MIB,
        ..Default::default()
    });
    let before = HELD.load(Relaxed);
    PEAK.store(before, Relaxed);
    LONGEST.store(0, Relaxed);
    BACK.store(0, Relaxed);
    NEW.store(0, Relaxed);
    let failed = Cell::new(false);
    let host = HostInput::new(0, input, &failed);
    let (handle, _) = store::register(program, role, true, false, &host).expect(case);
    drop(host);
    let (peak, longest) = (PEAK.load(Relaxed) - before, LONGEST.load(Relaxed));
    let kept = HELD.load(Relaxed) - before;
    store::release(handle).unwrap();
    (peak, longest, kept)
}

/// A handle for `text`, read as an input of `role` of `program`.
fn handle(program: &str, role: u32, text: Vec<u8>) -> u32 {
    let input = text.len();
    double::set(double::Host {
        inputs: vec![text],
        window: MIB,
        ..Default::default()
    });
    let failed = Cell::new(false);
    let host = HostInput::new(0, input, &failed);
    store::register(program, role, true, false, &host)
        .unwrap()
        .0
}

/// How many blocks longer than `bound` a run of `program` with every output takes for `subjects` subjects
/// `letters`, which the query does not hit.
fn long_blocks_of_a_run(program: &str, letters: &str, subjects: usize, bound: usize) -> usize {
    let subjects = format!(">s\n{letters}\n").repeat(subjects);
    let letters = lines(600, ONE_LINE, "\n", false);
    let query = handle(program, 0, [b">q\n", &letters[..]].concat());
    let subject = handle(program, 1, subjects.into_bytes());
    let words = [program, "-query", "q", "-subject", "s", "-num_threads", "1"];
    OVER.store(0, Relaxed);
    BOUND.store(bound, Relaxed);
    store::with_inputs(
        Program::parse(program).unwrap(),
        query,
        subject,
        &words,
        Some(true),
        |queries, end, subjects, _| run::run(&words, queries, end, subjects),
    )
    .unwrap()
    .unwrap();
    BOUND.store(usize::MAX, Relaxed);
    store::release(query).unwrap();
    store::release(subject).unwrap();
    OVER.load(Relaxed)
}

/// `letters` letters in lines of `width`, each with its end of line; runs of 300 upper-case and 200
/// lower-case letters in turn when `masked`.
fn lines(letters: usize, width: usize, end: &str, masked: bool) -> Vec<u8> {
    let mut text = Vec::with_capacity(letters + (letters / width + 1) * end.len());
    for at in 0..letters {
        let letter = b"ACGTTGCAAC"[at % 10];
        text.push(if masked && at % 500 >= 300 {
            letter.to_ascii_lowercase()
        } else {
            letter
        });
        if (at + 1) % width == 0 || at + 1 == letters {
            text.extend_from_slice(end.as_bytes());
        }
    }
    text
}

/// An input whose reader is told that `more` bytes follow those it has.
struct Longer<'a>(&'a [u8], usize);

impl Read for Longer<'_> {
    fn read(&mut self, into: &mut [u8]) -> std::io::Result<usize> {
        self.0.read(into)
    }
}

impl BytesReader for Longer<'_> {
    type Growth = ToTheEnd;

    fn left(&self) -> usize {
        self.0.len() + self.1
    }
}

/// One test: the counts are those of the whole process.
#[test]
fn a_record_takes_one_block_that_its_input_bounds() {
    /// The window, the buffers of a line (2 MiB) and of letters, and the lists of masked letters.
    const SMALL: usize = 6 * MIB;
    const ONE: usize = ONE_LINE;
    // What a block has beyond the input's end (`to_the_end` of the reader's stream).
    let slack = |input: usize| input / 32_768;
    // `long` records with 15 short ones behind each.
    let between = |long: usize, letters: usize, width: usize| {
        let mut records = Vec::new();
        for _ in 0..long {
            records.push((letters, width));
            records.extend([(2_000, width); 15]);
        }
        records
    };
    let (wrapped, on_one) = (between(10, 1_500_000, 80), between(10, 1_500_000, ONE));
    let mut then_short = vec![(1_500_000, 80)];
    then_short.extend([(200_000, 80); 60]);
    let shapes: [(&str, &[(usize, usize)]); 16] = [
        ("lines of 80", &[(12_000_000, 80)]),
        ("3 in lines of 60", &[(4_000_000, 60); 3]),
        ("one line", &[(12_000_000, ONE)]),
        ("3 on one line each", &[(4_000_000, ONE); 3]),
        (
            "rising lines",
            &[(1_500_000, ONE), (3_200_000, ONE), (7_000_000, ONE)],
        ),
        (
            "falling lines",
            &[(7_000_000, ONE), (3_200_000, ONE), (1_500_000, ONE)],
        ),
        (
            "one line, then wrapped",
            &[(5_000_000, ONE), (7_000_000, 80)],
        ),
        ("two long lines", &[(12_000_000, 6_000_000)]),
        ("lines of 1.2 million", &[(12_000_000, 1_200_000)]),
        ("12 just long enough", &[(1_050_000, ONE); 12]),
        ("8 of 1.5 million in lines of 80", &[(1_500_000, 80); 8]),
        ("8 of 1.1 million in lines of 80", &[(1_100_000, 80); 8]),
        (
            "long and short in turn",
            &[
                (3_000_000, 80),
                (600_000, ONE),
                (3_000_000, ONE),
                (1_000_000, 80),
                (3_000_000, 80),
            ],
        ),
        ("short ones between, in lines of 80", &wrapped),
        ("short ones between, one line each", &on_one),
        ("one long, then short ones", &then_short),
    ];
    let forms = [("\n", false), ("\r\n", true), ("\r", false)];
    let programs = [("blastn", 1), ("blastn", 0), ("tblastn", 1), ("blastp", 1)];
    for (at, (program, role)) in programs.into_iter().enumerate() {
        for (shape_at, (shape, records)) in shapes.into_iter().enumerate() {
            let (end, masked) = forms[(at + shape_at) % 3];
            let case = format!("{program} {role}: {shape}, {end:?}, masked {masked}");
            let mut text = Vec::new();
            for &(letters, width) in records {
                text.extend_from_slice(format!(">r{end}").as_bytes());
                text.append(&mut lines(letters, width, end, masked));
            }
            let letters = records.iter().map(|&(letters, _)| letters).sum::<usize>();
            let input = text.len();
            let (peak, longest, kept) = registered(program, role, text, &case);
            assert!(
                longest <= input + slack(input),
                "{case}: a block of {longest} for {input}"
            );
            // The window, the doubling buffers of a line (two) and of letters, and one block for all.
            let new = NEW.load(Relaxed);
            assert!(new <= 5, "{case}: {new} new blocks");
            assert!(peak <= input + SMALL, "{case}: {peak} for {input}");
            assert!(
                (letters..letters + MIB).contains(&kept),
                "{case}: {kept} kept"
            );
        }
    }

    // Whatever the record holds, no block for all that follows it stays behind for the records that are
    // too short to have one of their own.
    let short = [b">s\n", &lines(900_000, 80, "\n", false)[..]]
        .concat()
        .repeat(12);
    let long = lines(3_000_000, ONE, "\n", false);
    let blank = [b"ACGT", &vec![b' '; 3_000_000][..], b"\n"].concat();
    // Letters enough that a second block beside one for the whole input is over the bound.
    let gap = [&lines(9_000_000, 80, "\n", false)[..], b">?100\nACGT\n"].concat();
    for (shape, parts) in [
        ("short first line", [&b">a\nACGT\n"[..], &long]),
        ("few letters", [b">a\n", &blank]),
        ("gap line", [b">a\n", &gap]),
    ] {
        let text = [parts[0], parts[1], &short].concat();
        let input = text.len();
        let (peak, longest, _) = registered("blastn", 1, text, shape);
        assert!(
            longest <= input + slack(input),
            "{shape}: a block of {longest} for {input}"
        );
        assert!(peak <= input + SMALL, "{shape}: {peak} for {input}");
    }

    // The scan of `register`, alone: its list of many short records behind a long one has no block
    // longer than the others, where a list in one piece would take megabytes.
    const SHORT: usize = 50_000;
    let short = b">s\nACGT\n".repeat(SHORT);
    let text = [b">a\n", &lines(3_000_000, 80, "\n", false)[..], &short].concat();
    let config = ReaderConfig::subject("BLASTN", false, true);
    let sink = WithDeflines::of(&config);
    LONGEST.store(0, Relaxed);
    let scanned = read_scanned(Input::from(&text), config, sink, |_| ());
    let longest = LONGEST.load(Relaxed);
    assert_eq!(scanned.unwrap().unwrap().0.records.len(), 1 + SHORT);
    let block = RecordList::BLOCK * size_of::<ScanRecord>();
    assert_eq!(longest, block, "the longest block of the scan");

    // The records kept, behind a number of them that the doubling list has just room for and behind one
    // that leaves much of it empty. Each defline ends in a space, so that the store keeps it too.
    let kept_each = |records: usize| {
        let text = b">s \nACGT\n".repeat(records);
        registered("blastn", 1, text, "short records").2 / records
    };
    let (full, part) = (kept_each(65_536), kept_each(40_000));
    assert!(
        part <= full + 1,
        "{part} bytes a record, {full} in a full list"
    );

    // A run's longest list with one entry a subject is BLASTP's of its coded subjects (a `Vec` and a
    // length each); an entry with each subject's Bioseq would be several times as long. The blocks
    // that a run takes whatever its subjects are (BLASTP's lookup table, whose regions are padded so that
    // glibc maps them) are those of a run with one subject.
    const SUBJECTS: usize = 200_000;
    for (program, letters) in [
        ("blastn", "ACGTTGCAACACGTTGCAAC"),
        ("blastp", "MKVLWWERKHYFPQNDIMKE"),
    ] {
        let bound = SUBJECTS * size_of::<[usize; 4]>();
        let [one, many] =
            [1, SUBJECTS].map(|subjects| long_blocks_of_a_run(program, letters, subjects, bound));
        assert_eq!(many, one, "{program}: blocks over {bound} bytes");
    }

    // More bytes to come than a block can hold: the request is bounded, and where there is no memory for
    // it the letters grow as they can.
    const MORE: usize = 5_000_000_000;
    for width in [80, ONE] {
        let text = [b">a\n", &lines(3_000_000, width, "\n", false)[..]].concat();
        LONGEST.store(0, Relaxed);
        LIMIT.store(64 * MIB, Relaxed);
        let mut source = FastaInputSource::from_reader(Longer(&text, MORE), config);
        let records = read_all(&mut source, &mut |_| Ok(()));
        LIMIT.store(usize::MAX, Relaxed);
        assert_eq!(records.unwrap()[0].sequence.len(), 3_000_000);
        let longest = LONGEST.load(Relaxed);
        assert!(
            (64 * MIB..=i32::MAX as usize).contains(&longest),
            "{longest} asked"
        );
    }
}
