//! The memory that `register` takes for long records and long lines: no block is longer than the
//! input, and no two blocks of one record's letters are held at a time, so that a record of 2^30
//! letters and more fits in the 4 GiB of a wasm32 module (docs/web/abi_v2.md §4).
//!
//! No NCBI counterpart: the memory of LOSAT Web's engine.

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

use losat_web_adapter::input::{double, HostInput};
use losat_web_adapter::store;

/// The bytes held, the most held at a time and the longest block.
static HELD: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);
static LONGEST: AtomicUsize = AtomicUsize::new(0);

struct Counted;

fn taken(size: usize) {
    PEAK.fetch_max(HELD.fetch_add(size, Relaxed) + size, Relaxed);
    LONGEST.fetch_max(size, Relaxed);
}

// SAFETY: every call goes to `System` as it came.
unsafe impl GlobalAlloc for Counted {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        taken(layout.size());
        System.alloc(layout)
    }

    unsafe fn dealloc(&self, block: *mut u8, layout: Layout) {
        HELD.fetch_sub(layout.size(), Relaxed);
        System.dealloc(block, layout)
    }

    /// A block that grows may move: the old one and the new one count together.
    unsafe fn realloc(&self, block: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        if size > layout.size() {
            taken(size);
            HELD.fetch_sub(layout.size(), Relaxed);
        } else {
            HELD.fetch_sub(layout.size() - size, Relaxed);
        }
        System.realloc(block, layout, size)
    }
}

#[global_allocator]
static ALLOCATOR: Counted = Counted;

const MIB: usize = 1 << 20;

/// `records` records of `letters` letters each, in lines of `width` letters that end with `end`.
fn fasta(records: usize, letters: usize, width: usize, end: &str) -> Vec<u8> {
    let line = "ACGTTGCAAC".repeat(width / 10);
    let mut text = Vec::new();
    for record in 0..records {
        text.extend_from_slice(format!(">r{record}{end}").as_bytes());
        for _ in 0..letters / width {
            text.extend_from_slice(line.as_bytes());
            text.extend_from_slice(end.as_bytes());
        }
    }
    text
}

/// One test: the counts are those of the whole process.
#[test]
fn a_record_takes_one_block_that_its_input_bounds() {
    const LETTERS: usize = 12_000_000;
    for (program, role) in [("blastn", 1), ("blastn", 0), ("tblastn", 1), ("blastp", 1)] {
        for (records, width, end) in [
            (1, 80, "\n"),
            (1, 60, "\r\n"),
            (3, 80, "\n"),
            (1, LETTERS, "\n"),
            (1, LETTERS, "\r"),
            (3, LETTERS / 3, "\n"),
        ] {
            let case = format!("{program} {role}: {records} records in lines of {width}, {end:?}");
            let text = fasta(records, LETTERS / records, width, end);
            let input = text.len();
            double::set(double::Host {
                inputs: vec![text],
                window: MIB,
                ..Default::default()
            });
            let before = HELD.load(Relaxed);
            PEAK.store(before, Relaxed);
            LONGEST.store(0, Relaxed);
            let failed = Cell::new(false);
            let host = HostInput::new(0, input, &failed);
            let (handle, _) = store::register(program, role, true, false, &host).unwrap();
            drop(host);
            let (peak, longest) = (PEAK.load(Relaxed) - before, LONGEST.load(Relaxed));
            let kept = HELD.load(Relaxed) - before;
            // The window, and a buffer below the length at which a record keeps it.
            let small = 4 * MIB;
            // The block of a long line, which stays for the next one.
            let line = if width > MIB { input.min(2 * width) } else { 0 };
            assert!(longest <= input, "{case}: a block of {longest} for {input}");
            assert!(peak <= input + line + small, "{case}: {peak} for {input}");
            assert!(
                (LETTERS..LETTERS + MIB).contains(&kept),
                "{case}: {kept} kept"
            );
            store::release(handle).unwrap();
        }
    }
}
