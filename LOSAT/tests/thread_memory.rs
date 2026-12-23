//! The shape of BLASTN's memory over threads: what a `-subject` search of four threads holds
//! beyond the same search of one thread (the extra) must not grow with the input, and must stay
//! below a constant per added thread.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3224-3236
//! No NCBI counterpart for the property: NCBI searches a `-subject` on one thread whatever
//! `-num_threads` says, and LOSAT honors `-num_threads` there (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`),
//! so the extra is LOSAT's own. A workspace made per piece of work instead of per thread, kept at the
//! size of the largest piece it has seen, or holding a whole stage's results gives an extra that
//! grows with the input; workspaces of a constant size per thread do not.
//!
//! What is measured. The global allocator of this binary counts the bytes of the live blocks and
//! their most at once (`HELD`); a search runs through the library API (`losat::api::run`, outfmt 6)
//! on a thread of its own, and its peak is the most bytes held during the call beyond those held
//! before it.
//!
//! The inputs (`inputs`), one query and one subject (the pair path of one chunk), are units of
//! 25,000 random letters each (fixed seed): in each unit a 6,000-letter piece of the query is planted
//! in the subject with 6 % substitutions and 0.6 % indels (a long gapped alignment), eight pieces of
//! 150-599 letters with 4-15 % substitutions (every second one reverse-complemented), and one
//! 300-letter element is planted six times in each sequence with 3 % substitutions (dense seeds and
//! 36 HSPs). A larger input has more units of the same kind, never longer alignments, so a
//! workspace of a constant size per thread gives the same extra at every size. Sizes 4, 16 and 64
//! units (100 kb, 400 kb, 1.6 Mb): blastn grows mainly from 16 to 64 units, dc-megablast from 4 to
//! 16, so one step of four would miss one of them.
//!
//! The checks (`check`), on 64-bit x86 Linux with glibc, where the table below was measured
//! (`MEASURED_HERE`; elsewhere the checks print the table only): the extra of the next size is at
//! most `GROWTH` times that of the size before plus `SLACK` (it does not grow with the input), and
//! at every size at most `PER_THREAD` per added thread. Everywhere: the four-thread reports equal the
//! one-thread report byte for byte and have at least `ROWS_PER_UNIT` rows per unit, so the inputs
//! reach the parallel stages and the searches find what was planted. The one-thread peak was the
//! same to the byte in every repetition measured (one search allocates the same blocks in the same
//! order); the four-thread peak depends on which thread takes which piece of work, so it is the
//! median of `REPEATS` searches. A search of each task at the first size runs first, unmeasured,
//! so that the process's one-time tables are not in a measured peak.
//!
//! `TASKS` holds the shape of each task (`Grows`: the extra grows with the input). A change that
//! gives a task's workspaces a constant size per thread turns its row to `Flat`, and from then on
//! the row guards it; the test fails when a row no longer holds, either way.
//!
//! Measured on 33ded26e31 (test profile, default features; peaks in KiB; extra = T4 - T1;
//! growth = this extra / the previous size's):
//!
//! | task | units | T1 | T4 (median of 3) | extra | extra / 3 | growth |
//! |---|---|---|---|---|---|---|
//! | blastn | 4 | 22,195 | 26,969 | 4,773 | 1,591 | - |
//! | blastn | 16 | 23,184 | 28,065 | 4,881 | 1,627 | 1.02 |
//! | blastn | 64 | 36,013 | 41,982 | 5,969 | 1,989 | 1.22 |
//! | dc-megablast | 4 | 17,838 | 22,539 | 4,701 | 1,567 | - |
//! | dc-megablast | 16 | 21,122 | 25,874 | 4,752 | 1,584 | 1.01 |
//! | dc-megablast | 64 | 34,154 | 39,971 | 5,817 | 1,939 | 1.22 |
//! | megablast | 4 | 22,266 | 27,056 | 4,789 | 1,596 | - |
//! | megablast | 16 | 53,457 | 58,302 | 4,845 | 1,615 | 1.01 |
//! | megablast | 64 | 65,230 | 70,242 | 5,012 | 1,670 | 1.03 |
//!
//! Every task is flat: its largest step is from 16 to 64 units, blastn 4,881 -> 5,969 (at most
//! 1.25 x 4,881 + 1,024 = 7,125), dc-megablast 4,752 -> 5,817 (at most 6,964) and megablast 4,845
//! -> 5,012 (at most 7,080). On dev 8a5656f7f blastn and dc-megablast grew (extra at 64 units 5,407
//! and 5,225 KiB) while the table left out the blocks of 32 MiB and one page (lookup fill lines per
//! worker, one-thread ungapped hits) that LOSAT no longer makes; the vectors that replace them are
//! counted at the size used, so the extras at 4 units rose (blastn 525 -> 4,773 KiB, megablast 255
//! -> 4,789): counted bytes, not resident pages. With `--all-features` (as CI) the verdicts are the
//! same and every extra is within 4 KiB of these. No size is above 2.0 MiB per added thread. The
//! binary took 6-10 s on the workstation during a 16-CPU booking at high load.
//!
//! The file is built with the `parallel` feature only: without it `-num_threads 4` is rejected
//! (`threading.rs:121-130`).

#![cfg(feature = "parallel")]

use std::alloc::{GlobalAlloc, Layout, System};
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use losat::api::{read_fasta, run, validate, FastaRecord, Inputs, Program, Role};

// ---------------------------------------------------------------------------------------------
// The counting allocator
// ---------------------------------------------------------------------------------------------

/// No NCBI counterpart: bytes of live blocks and the most of them at once since `start`.
struct Counter {
    live: AtomicUsize,
    peak: AtomicUsize,
}

impl Counter {
    const fn new() -> Self {
        Self {
            live: AtomicUsize::new(0),
            peak: AtomicUsize::new(0),
        }
    }

    fn add(&self, bytes: usize) {
        let live = self.live.fetch_add(bytes, Ordering::Relaxed) + bytes;
        self.peak.fetch_max(live, Ordering::Relaxed);
    }

    fn sub(&self, bytes: usize) {
        self.live.fetch_sub(bytes, Ordering::Relaxed);
    }

    /// Starts a window: the peak becomes the bytes live now, which it returns.
    fn start(&self) -> usize {
        let live = self.live.load(Ordering::Relaxed);
        self.peak.store(live, Ordering::Relaxed);
        live
    }

    /// The most bytes live at once since `start` returned `live`, beyond `live`.
    fn peak_since(&self, live: usize) -> usize {
        self.peak.load(Ordering::Relaxed).saturating_sub(live)
    }
}

/// No NCBI counterpart: every live block.
static HELD: Counter = Counter::new();

/// No NCBI counterpart: the system allocator, counting (`HELD`).
struct Counting;

// SAFETY: every call goes to `System` with the caller's arguments unchanged; the counters are
// atomics and allocate nothing.
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        // SAFETY: the caller's contract for `alloc` is `System.alloc`'s.
        let block = unsafe { System.alloc(layout) };
        if !block.is_null() {
            HELD.add(layout.size());
        }
        block
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        // SAFETY: as `alloc`.
        let block = unsafe { System.alloc_zeroed(layout) };
        if !block.is_null() {
            HELD.add(layout.size());
        }
        block
    }

    unsafe fn dealloc(&self, block: *mut u8, layout: Layout) {
        // SAFETY: `block` came from this allocator, so from `System`, with `layout`.
        unsafe { System.dealloc(block, layout) };
        HELD.sub(layout.size());
    }

    unsafe fn realloc(&self, block: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        // SAFETY: as `dealloc`, and `new_size` is the caller's.
        let moved = unsafe { System.realloc(block, layout, new_size) };
        if !moved.is_null() {
            HELD.sub(layout.size());
            HELD.add(new_size);
        }
        moved
    }
}

#[global_allocator]
static COUNTING: Counting = Counting;

/// No NCBI counterpart: the tests of this binary measure one at a time (`cargo test` runs them on
/// threads of one process; nextest runs each in a process of its own).
static ONE_AT_A_TIME: Mutex<()> = Mutex::new(());

// ---------------------------------------------------------------------------------------------
// The inputs
// ---------------------------------------------------------------------------------------------

/// No NCBI counterpart: splitmix64, so that the inputs are the same on every machine.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    fn base(&mut self) -> u8 {
        b"ACGT"[(self.next() >> 62) as usize]
    }

    fn letters(&mut self, len: usize) -> Vec<u8> {
        (0..len).map(|_| self.base()).collect()
    }
}

/// A copy of `source` with `substitutions` and `indels` per thousand letters (half deletions,
/// half insertions).
fn mutated(rng: &mut Rng, source: &[u8], substitutions: usize, indels: usize) -> Vec<u8> {
    let mut copy = Vec::with_capacity(source.len() + source.len() / 50);
    for &letter in source {
        let roll = rng.below(1000);
        if roll < indels / 2 {
            continue;
        }
        if roll < indels {
            copy.push(rng.base());
            copy.push(letter);
        } else if roll < indels + substitutions {
            let at = b"ACGT".iter().position(|&b| b == letter).unwrap_or(0);
            copy.push(b"ACGT"[(at + 1 + rng.below(3)) % 4]);
        } else {
            copy.push(letter);
        }
    }
    copy
}

fn reverse_complement(source: &[u8]) -> Vec<u8> {
    source
        .iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

/// Writes `piece` over `target` from `at`, as far as `target` goes.
fn plant(target: &mut [u8], at: usize, piece: &[u8]) {
    let end = (at + piece.len()).min(target.len());
    target[at..end].copy_from_slice(&piece[..end - at]);
}

/// The letters of a unit of the query and of the subject.
const UNIT: usize = 25_000;
/// The query piece planted in the subject whole (the long alignment).
const LONG: usize = 6_000;

/// One unit (module header), appended to `query` and `subject`.
fn unit(rng: &mut Rng, query: &mut Vec<u8>, subject: &mut Vec<u8>) {
    let mut q = rng.letters(UNIT);
    let mut s = rng.letters(UNIT);
    let from = rng.below(UNIT - LONG);
    let long = mutated(rng, &q[from..from + LONG], 60, 6);
    plant(&mut s, rng.below(UNIT - LONG), &long);
    for k in 0..8 {
        let len = 150 + rng.below(450);
        let from = rng.below(UNIT - len);
        let divergence = 40 + rng.below(110);
        let mut piece = mutated(rng, &q[from..from + len], divergence, 4);
        if k % 2 == 1 {
            piece = reverse_complement(&piece);
        }
        plant(&mut s, rng.below(UNIT - len), &piece);
    }
    let element = rng.letters(300);
    for _ in 0..6 {
        let copy = mutated(rng, &element, 30, 2);
        plant(&mut q, rng.below(UNIT - 300), &copy);
        let copy = mutated(rng, &element, 30, 2);
        plant(&mut s, rng.below(UNIT - 300), &copy);
    }
    query.extend_from_slice(&q);
    subject.extend_from_slice(&s);
}

fn fasta(name: &str, letters: &[u8]) -> Vec<u8> {
    let mut text = format!(">{name}\n").into_bytes();
    for line in letters.chunks(80) {
        text.extend_from_slice(line);
        text.push(b'\n');
    }
    text
}

/// The query and subject records of `units` units; a larger input starts with a smaller one.
fn inputs(units: usize) -> (Vec<FastaRecord>, Vec<FastaRecord>) {
    let mut rng = Rng(0x005E_ED0F_6E0E);
    let (mut query, mut subject) = (Vec::new(), Vec::new());
    for _ in 0..units {
        unit(&mut rng, &mut query, &mut subject);
    }
    (
        read_fasta(Program::Blastn, Role::Query, &fasta("q", &query)).expect("query records"),
        read_fasta(Program::Blastn, Role::Subject, &fasta("s", &subject)).expect("subject records"),
    )
}

// ---------------------------------------------------------------------------------------------
// The searches and the checks
// ---------------------------------------------------------------------------------------------

/// The sizes, in units.
const SIZES: [usize; 3] = [4, 16, 64];
/// Four-thread searches per size (the median is taken).
const REPEATS: usize = 3;
/// The extra of the next size may be this many times that of the size before, plus `SLACK`.
const GROWTH: f64 = 1.25;
const SLACK: i64 = 1 << 20;
/// The extra per added thread, at every size.
const PER_THREAD: i64 = 4 << 20;
/// The rows of a report, at least, per unit (each unit plants about 45 HSPs).
const ROWS_PER_UNIT: usize = 20;
/// Where `TASKS` was measured: the checks of the shape run only there.
const MEASURED_HERE: bool = cfg!(all(
    target_os = "linux",
    target_env = "gnu",
    target_arch = "x86_64"
));

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Shape {
    /// The extra stays within `GROWTH` and `SLACK` from each size to the next.
    Flat,
    /// The extra grows with the input.
    Grows,
}

/// The shape of each task (module header). A `Grows` row guards only the cap per added thread
/// (`PER_THREAD`): the test passes while the extra grows. A change of memory per thread should read
/// the printed table, not only pass or fail.
const TASKS: [(&str, Shape); 3] = [
    ("blastn", Shape::Flat),
    ("dc-megablast", Shape::Flat),
    ("megablast", Shape::Flat),
];

/// One search: its peak (`HELD`) and its report.
struct Searched {
    peak: usize,
    report: Vec<u8>,
}

fn search(task: &str, threads: usize, query: &[FastaRecord], subject: &[FastaRecord]) -> Searched {
    let threads = threads.to_string();
    let search =
        validate(Program::Blastn, &["-task", task, "-num_threads", &threads]).expect("the options");
    // On a new thread, so that every search starts without the thread-local caches of the last.
    std::thread::scope(|scope| {
        scope
            .spawn(|| {
                let mut report: Vec<u8> = Vec::new();
                let mut diagnostics: Vec<u8> = Vec::new();
                let held = HELD.start();
                {
                    let mut reports: [(&str, &mut (dyn Write + Send)); 1] = [("6", &mut report)];
                    run(
                        &search,
                        Inputs::new(query, subject),
                        &mut reports,
                        &mut diagnostics,
                    )
                    .expect("the search");
                }
                let peak = HELD.peak_since(held);
                assert!(
                    diagnostics.is_empty(),
                    "{}",
                    String::from_utf8_lossy(&diagnostics)
                );
                Searched { peak, report }
            })
            .join()
            .expect("the search thread")
    })
}

/// One size: the one-thread peak and the median four-thread peak.
struct Row {
    units: usize,
    one: usize,
    four: usize,
}

impl Row {
    fn extra(&self) -> i64 {
        self.four as i64 - self.one as i64
    }
}

fn kib(bytes: i64) -> i64 {
    bytes / 1024
}

fn table(task: &str, rows: &[Row]) -> String {
    let mut text = format!(
        "{task}: peaks in KiB, extra = T4 - T1\n\
         units  T1  T4(median of {REPEATS})  extra  extra/3  growth\n"
    );
    for (i, row) in rows.iter().enumerate() {
        let growth = match i {
            0 => "-".to_string(),
            _ => format!("{:.2}", row.extra() as f64 / rows[i - 1].extra() as f64),
        };
        text.push_str(&format!(
            "{}  {}  {}  {}  {}  {growth}\n",
            row.units,
            kib(row.one as i64),
            kib(row.four as i64),
            kib(row.extra()),
            kib(row.extra() / 3),
        ));
    }
    text
}

fn check(task: &str, expected: Shape) {
    let _one = ONE_AT_A_TIME
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    let (query, subject) = inputs(SIZES[0]);
    search(task, 1, &query, &subject);
    let mut rows = Vec::new();
    for units in SIZES {
        let (query, subject) = inputs(units);
        let one = search(task, 1, &query, &subject);
        let rows_found = one.report.iter().filter(|&&b| b == b'\n').count();
        assert!(
            rows_found >= ROWS_PER_UNIT * units,
            "{task}, {units} units: {rows_found} rows, fewer than {ROWS_PER_UNIT} per unit"
        );
        let mut fours: Vec<Searched> = (0..REPEATS)
            .map(|_| search(task, 4, &query, &subject))
            .collect();
        for four in &fours {
            assert!(
                four.report == one.report,
                "{task}, {units} units: the four-thread report differs from the one-thread report"
            );
        }
        fours.sort_by_key(|four| four.peak);
        let median = &fours[REPEATS / 2];
        rows.push(Row {
            units,
            one: one.peak,
            four: median.peak,
        });
    }
    let table = table(task, &rows);
    println!("{table}");
    if !MEASURED_HERE {
        return;
    }
    for row in &rows {
        assert!(
            row.extra() <= 3 * PER_THREAD,
            "{task}, {} units: {} KiB per added thread, more than {} KiB\n{table}",
            row.units,
            kib(row.extra() / 3),
            kib(PER_THREAD)
        );
    }
    let grows = rows
        .windows(2)
        .any(|pair| pair[1].extra() as f64 > GROWTH * pair[0].extra() as f64 + SLACK as f64);
    let measured = if grows { Shape::Grows } else { Shape::Flat };
    match (expected, measured) {
        (Shape::Flat, Shape::Grows) => panic!(
            "{task}: a regression of memory per thread: the extra, flat on dev, now grows with the \
             input. Do not edit the row of TASKS; find the change that made the extra grow.\n{table}"
        ),
        (Shape::Grows, Shape::Flat) => panic!(
            "{task}: the extra no longer grows with the input. Set the task's row in TASKS to \
             `Flat`, and update the table and the prose of the module header with the new \
             numbers.\n{table}"
        ),
        _ => {}
    }
}

fn expected(task: &str) -> Shape {
    TASKS
        .iter()
        .find(|(name, _)| *name == task)
        .map(|(_, shape)| *shape)
        .expect("a task of TASKS")
}

#[test]
fn blastn_extra_per_thread() {
    check("blastn", expected("blastn"));
}

#[test]
fn dc_megablast_extra_per_thread() {
    check("dc-megablast", expected("dc-megablast"));
}

#[test]
fn megablast_extra_per_thread() {
    check("megablast", expected("megablast"));
}
