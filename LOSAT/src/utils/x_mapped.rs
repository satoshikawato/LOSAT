//! Large per-thread buffers that glibc maps and returns when they are dropped, and a pool that
//! hands them from one thread to the next (`X_BYTES`, whose comment names the reads that use it).
//!
//! No NCBI counterpart: these choose only the capacity of LOSAT buffers and when they are freed;
//! no value NCBI computes changes.
//!
//! glibc maps an allocation of at least its mmap threshold, but it raises the threshold to the
//! size of each mapped block that is freed (up to 32 MiB on 64-bit), so after a few frees the
//! large buffers of the worker threads come from their arenas, and the space they leave stays
//! resident there (`tblastn/x_subject_translate.rs` has the same case for TBLASTN's frames). A
//! buffer of at least `X_MAPPED_FROM` bytes is given a capacity above that ceiling, so that it
//! is mapped and returned when dropped (unless an arena has a free chunk that large); the pages
//! beyond its length are not resident until they are touched (a buffer lent by a pool may have
//! touched more than it holds: the pool counts that). Other allocators return large blocks on
//! their own, and 32-bit glibc's ceiling is 512 KiB, so elsewhere the capacity is what `Vec`
//! would give.
//!
//! A mapped block that is freed and mapped again is touched again: every page faults, and with
//! many threads the faults wait for each other (BLASTN of 1,500 cDNAs x the D. melanogaster
//! genome at 16 threads: 590,000 more minor faults, x1.04 wall). So a buffer that is done goes
//! to an `XPool` of its element type instead, shared by all threads, and the next buffer that
//! must grow past `X_MAPPED_FROM` takes one from there, its pages already resident. A thread's
//! arena keeps its free space for that thread only; the pool lends it to any thread, so the
//! resident buffers are those in use at the busiest moment, plus at most the pool's idle bound
//! of idle ones. Only buffers that are done after every subject use a pool: BLASTN's database
//! reads and BLASTNA letters (`X_BYTES`, idle bound `x_pool_idle_bytes`), megablast's one-byte copy
//! of a chunk on its first fenced greedy call, done when the chunk's gapped stage ends
//! (`blastn/alignment/x_greedy_prelim.rs` `XPrelimChunkCopy`, `X_BYTES` too), BLASTP's database blocks
//! of `X_MAPPED_FROM` bytes or more (`X_BYTES` too), the reads of one sequence of that size after
//! the preliminary stage (`SeqDb::x_read_sequence_pooled`: the composition-based redo, the
//! traceback and the reports' reads again; `X_BYTES` too; BLASTP's reports keep a subject's
//! letters in an idle buffer that has touched their bytes already until they are done,
//! `XPool::x_take_resident`, `XShownEncoded`) and the range of such a sequence in the redo of a
//! PSSM search (`pssm_search/redo1.rs`, `X_BYTES` too), TBLASTN's and TBLASTX's `-db` reads
//! and, while a `-db` stream is open, TBLASTN's large frames (`X_BYTES` too,
//! `tblastn/x_db_stream.rs`),
//! the scratch of the ungapped hits' sort (`blastn` `X_SORT`, its own bound), the
//! arrays of TBLASTX's linking (`x_block.rs`, a group's; `tblastx/x_link_sort.rs` `X_INDICES`; each
//! freed when the sort or the step of the linking call that lends them is done) and its lists of
//! final HSPs (`tblastx/hit_collector.rs` `X_HIT_LISTS`, its own bound, freed after the last
//! batch), and the arenas of
//! BLASTX's bucket fill, done after each build (`tblastx/lookup/x_clut_direct.rs` `X_BX_ARENAS`,
//! its own pool with the bound of `X_BYTES`), and the lists of the joint builder of 4-letter
//! lookup tables, done after each range of a build's step 2 and freed when its lists are made
//! (`tblastx/lookup/x_pair_lut_wide.rs` `X_WIDE_LISTS`, that bound; `LOSAT_X_WIDEPOOL`),
//! TBLASTX's frames of that size (`X_BYTES` too, `tblastx/translation.rs` `x_keep_frames`; each is
//! lent at its length, `x_zeros_or_lent`, and the idle ones are freed when the subject loop of a
//! query batch ends); a
//! buffer that its thread keeps from one subject to the next (the ungapped hits) is mapped but
//! not pooled, since idle copies of it would only add to those in use. A worker that keeps its
//! own buffer below `X_MAPPED_FROM` from one read to the next (the database blocks of BLASTN and
//! BLASTP, `x_filled_kept`) takes a buffer of the pool for a longer read only and gives it back
//! after (`x_keep`), so that it does not keep an outlier's room.

/// No NCBI counterpart: the buffers from which a buffer is mapped (Linux with glibc).
pub(crate) const X_MAPPED_FROM: usize = 1 << 20;

/// No NCBI counterpart: glibc's largest dynamic mmap threshold (DEFAULT_MMAP_THRESHOLD_MAX on
/// 64-bit), and one page more.
pub(crate) const X_MAPPED_BYTES: usize = (32 << 20) + 4096;

/// No NCBI counterpart: whether the allocator is 64-bit glibc's (the only one that keeps large
/// freed blocks this way; on 32 bits its ceiling is 512 KiB and a padded capacity would only
/// spend address space).
pub(crate) const X_MAPPED_ALLOCATOR: bool = cfg!(all(
    target_os = "linux",
    target_env = "gnu",
    target_pointer_width = "64"
));

/// No NCBI counterpart: raises glibc's mmap threshold from its first value, 128 KiB, to
/// `X_MAPPED_FROM`, once in a process: glibc raises it to the size of a mapped block that is freed,
/// so one untouched block of that size is made and freed. A program whose large buffers are all
/// mapped above glibc's ceiling raises it nowhere else, and its buffers between the two sizes would
/// be mapped, faulted and unmapped anew each time (TBLASTX with batches of short queries); with this
/// they come from the heap, and those of `X_MAPPED_FROM` bytes or more are mapped, as this module
/// takes it. Where the heap has room for the block already, or the threshold is higher or fixed,
/// nothing changes.
pub(crate) fn x_raise_threshold() {
    static RAISED: std::sync::Once = std::sync::Once::new();
    if X_MAPPED_ALLOCATOR {
        // A page less than `X_MAPPED_FROM`: glibc adds its header and rounds up to pages.
        RAISED.call_once(|| {
            drop(std::hint::black_box(Vec::<u8>::with_capacity(
                X_MAPPED_FROM - 4096,
            )));
        });
    }
}

/// No NCBI counterpart: whether a buffer of `bytes` is mapped (`x_mapped_capacity`).
pub(crate) fn x_is_mapped(bytes: usize) -> bool {
    X_MAPPED_ALLOCATOR && bytes >= X_MAPPED_FROM
}

/// No NCBI counterpart: the capacity, in elements of `size` bytes, of a buffer that must hold
/// `elements`: above glibc's ceiling once it reaches `X_MAPPED_FROM` bytes.
pub(crate) fn x_mapped_capacity(elements: usize, size: usize) -> usize {
    let size = size.max(1);
    if X_MAPPED_ALLOCATOR && elements.saturating_mul(size) >= X_MAPPED_FROM {
        elements.max(X_MAPPED_BYTES.div_ceil(size))
    } else {
        elements
    }
}

/// No NCBI counterpart: `items` collected into a vector of `x_mapped_capacity`.
pub(crate) fn x_mapped_from<T>(items: impl ExactSizeIterator<Item = T>) -> Vec<T> {
    let mut v = Vec::with_capacity(x_mapped_capacity(items.len(), std::mem::size_of::<T>()));
    v.extend(items);
    v
}

/// No NCBI counterpart: an empty vector with room for `n` elements and no more, for a buffer kept so
/// long that many may live at a time (the padded capacity of each would add up in the address space):
/// from `X_MAPPED_FROM` bytes on it is mapped above glibc's ceiling and then cut to its size in place.
/// `x_free_exact` frees it. Where the system refuses the larger mapping (a limit on the address space),
/// the vector is made at its size at once.
pub(crate) fn x_exact_room<T>(n: usize) -> Vec<T> {
    let mut v = Vec::new();
    match v.try_reserve_exact(x_mapped_capacity(n, std::mem::size_of::<T>())) {
        Ok(()) => v.shrink_to(n),
        Err(_) => v.reserve_exact(n),
    }
    v
}

/// No NCBI counterpart: empties `v`, a vector about to be freed or given to a pool, whose capacity was
/// not made by `x_mapped_capacity` (one of `x_exact_room`, or one that `push` or `append` grew). The free
/// of a mapped block of 1 to 32 MiB would raise glibc's mmap threshold to its size, and the next buffers
/// up to that size would come from the heap and stay there; so such a block is first grown past the
/// ceiling: in place with `mremap` (address space only, no page is touched), or, where it lies on the
/// heap because the threshold was above it, copied into a mapping. Where the system refuses the address
/// space, `v` keeps its block and its free raises the threshold.
pub(crate) fn x_past_ceiling<T>(v: &mut Vec<T>) {
    let size = std::mem::size_of::<T>().max(1);
    let bytes = v.capacity().saturating_mul(size);
    v.clear();
    if x_is_mapped(bytes) && bytes < X_MAPPED_BYTES {
        let _ = v.try_reserve_exact(X_MAPPED_BYTES.div_ceil(size));
    }
}

/// No NCBI counterpart: frees `v` (left empty) without raising glibc's mmap threshold
/// (`x_past_ceiling`).
pub(crate) fn x_free_exact<T>(v: &mut Vec<T>) {
    let mut v = std::mem::take(v);
    x_past_ceiling(&mut v);
}

/// No NCBI counterpart: `length` zeros, from `X_MAPPED_FROM` bytes on in a block of the mapped
/// capacity (`x_mapped_capacity`). The allocator gives the zeros of a mapped block as pages that
/// nobody has touched, so the threads that write them fault them (`x_fill_new` faults them all on
/// this thread); the pages beyond `length` stay untouched, and are kept off the huge page that would
/// hold the last bytes. Where glibc has a free piece of the whole capacity in its heap it takes that
/// one and clears all of it.
pub(crate) fn x_mapped_zeros(length: usize) -> Vec<u8> {
    let mut zeros = vec![0; x_mapped_capacity(length, 1)];
    zeros.truncate(length);
    let beyond = zeros.spare_capacity_mut();
    x_advise_no_huge_pages(beyond.as_ptr().cast(), beyond.len());
    zeros
}

/// No NCBI counterpart: a buffer that its thread keeps for its next subject: freed here when it
/// has `below` bytes or more, on every allocator, so that a thread keeps little.
pub(crate) fn x_keep_small<T>(v: &mut Vec<T>, below: usize) {
    if v.capacity() * std::mem::size_of::<T>() >= below {
        *v = Vec::new();
    }
}

/// No NCBI counterpart (LOSAT_X_BPDBKEEP; LOSAT_X_TBNLUTLEAN, TBLASTN's lookup tables): the
/// capacity, in elements of `size` bytes, of a buffer
/// of `elements` that glibc maps whatever its size and whose free leaves the mmap threshold as it
/// is (above glibc's ceiling; `elements` elsewhere). Its pages beyond those touched are not
/// resident.
pub(crate) fn x_unthresholded_capacity(elements: usize, size: usize) -> usize {
    if X_MAPPED_ALLOCATOR {
        elements.max(X_MAPPED_BYTES.div_ceil(size.max(1)))
    } else {
        elements
    }
}

/// No NCBI counterpart: the pages that lie whole inside the `bytes` bytes at `base`, as the start
/// and length of a page advice's range (none when no page lies whole inside).
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn x_whole_pages(base: *const u8, bytes: usize) -> Option<(*mut std::ffi::c_void, usize)> {
    let page = rustix::param::page_size();
    let start = base.addr().next_multiple_of(page);
    let end = (base.addr() + bytes) / page * page;
    (end > start).then(|| (base.with_addr(start).cast_mut().cast(), end - start))
}

/// No NCBI counterpart: asks the system to fault the pages that lie whole inside the `bytes` bytes
/// at `base`, part of a block glibc maps (`x_is_mapped`; the caller checks), one by one and not as
/// transparent huge pages of 2 MiB; elsewhere nothing is asked. Where the kernel gives anonymous
/// mappings huge pages by default (`/sys/kernel/mm/transparent_hugepage/enabled` `[always]`:
/// WSL2's kernel, the RHEL family's default), the first write in a 2 MiB page of a mapped block
/// faults all of it, so a block written only in part holds up to 2 MiB that nothing uses
/// (TBLASTX's record blocks, `x_clut_direct.rs` `x_no_huge_pages`; the unused tails of its lookup
/// tables' regions, `x_return_unused`). The advice changes how the pages are faulted, never what
/// they hold, and it is a system call that takes the process's `mmap_lock` for writing.
pub(crate) fn x_advise_no_huge_pages(base: *const u8, bytes: usize) {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    if let Some((start, len)) = x_whole_pages(base, bytes) {
        // SAFETY: the range lies inside the caller's block, an allocation of this process; the
        // advice only stops the system from backing its pages with huge pages, and changes no
        // value.
        let _ = unsafe { rustix::mm::madvise(start, len, rustix::mm::Advice::LinuxNoHugepage) };
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    let _ = (base, bytes);
}

/// No NCBI counterpart: `x_advise_no_huge_pages` on a whole block of `bytes` bytes at `base` that
/// glibc maps (`x_is_mapped`; the caller checks), and on the rest of its mapping: from the page
/// that holds glibc's header just before `base` to the page that holds the block's last byte,
/// which is the mapping's end where `bytes` is a whole number of pages (every block given it).
/// Advice on a range inside the mapping would split it in two, and glibc's `realloc` grows a
/// mapped block by `mremap` only where its mapping is one (Linux's `mremap` takes no range across
/// two mappings): on a split one it maps a new block, copies the old into it and unmaps the old,
/// so each growth would fault and write the block's bytes again (the records of the bucket fills,
/// `x_clut_direct.rs` `x_no_huge_pages`). A mapping moved or grown by `mremap` keeps the advice.
/// glibc serves a block of this size from a heap's free room where the arena of the calling thread
/// has that much (its mmap threshold risen by earlier frees): there the first and
/// the last page may also hold bytes of the blocks beside it, and the advice reaches them too; it
/// changes no byte of them either.
pub(crate) fn x_advise_block_no_huge_pages(base: *const u8, bytes: usize) {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        let page = rustix::param::page_size();
        let start = base.addr() / page * page;
        let end = (base.addr() + bytes).next_multiple_of(page);
        if bytes > 0 {
            // SAFETY: the range lies inside the memory that holds the caller's block, an
            // allocation of this process: the mapping glibc makes for it alone (its header and the
            // block, up to the mapping's page end), or a heap of glibc's, whose pages are whole;
            // the advice only stops the system from backing its pages with huge pages, and
            // changes no value.
            let _ = unsafe {
                rustix::mm::madvise(
                    base.with_addr(start).cast_mut().cast(),
                    end - start,
                    rustix::mm::Advice::LinuxNoHugepage,
                )
            };
        }
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    let _ = (base, bytes);
}

/// No NCBI counterpart: makes `buffer`, a new empty one with room for them, `length` bytes that the
/// caller writes next, every one of them. The pages that lie whole inside are asked for in one call
/// instead of a fault for each, and are not cleared a second time: the system gives them as zeros
/// (a system that takes the first advice and does nothing, as old versions of qemu-user do, leaves
/// what the room held). All of them are written next, so no more memory is resident than without
/// it. A kernel before Linux 5.14 refuses the second advice, and the writes then fault as before;
/// where the first is refused (locked pages) and elsewhere the bytes are cleared one by one.
pub(crate) fn x_fill_new(buffer: &mut Vec<u8>, length: usize) {
    debug_assert!(buffer.is_empty() && buffer.capacity() >= length);
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        use rustix::mm::{madvise, Advice};
        let room = &mut buffer.spare_capacity_mut()[..length];
        let base: *const u8 = room.as_mut_ptr().cast();
        if let Some((start, len)) = x_whole_pages(base, length) {
            // SAFETY: the range lies inside the buffer's room, which holds no element, in private
            // anonymous memory of this process: MADV_DONTNEED drops its pages, which then read as
            // zeros; where it does nothing they keep their bytes.
            if unsafe { madvise(start, len, Advice::LinuxDontNeed) }.is_ok() {
                // SAFETY: the same range; the advice makes its pages resident as a write to each
                // would, and changes no byte.
                let _ = unsafe { madvise(start, len, Advice::LinuxPopulateWrite) };
                let from = start.addr() - base.addr();
                let to = from + len;
                room[..from].fill(std::mem::MaybeUninit::new(0));
                room[to..].fill(std::mem::MaybeUninit::new(0));
                // SAFETY: `length` is within the capacity (the slice above). The bytes below it are
                // the system's, which the first advice gave as zeros or left as they were, and the
                // zeros written here.
                unsafe { buffer.set_len(length) };
                return;
            }
        }
    }
    buffer.resize(length, 0);
}

/// No NCBI counterpart: returns to the system the pages that lie whole inside the `bytes` bytes at
/// `base`, part of a block glibc maps (`x_is_mapped`; the caller checks) that is never read or
/// written there again, and keeps them off transparent huge pages (`x_advise_no_huge_pages`).
/// Where the kernel backed the bytes before `base` with a huge page that reaches past it (the last
/// block written before the unused part), the huge page is split and its pages from `base` on are
/// returned; the advice keeps the kernel's merging of pages (khugepaged) from making it whole
/// again. Elsewhere nothing is returned.
pub(crate) fn x_return_unused(base: *const u8, bytes: usize) {
    x_advise_no_huge_pages(base, bytes);
    x_return_pages(base, bytes);
}

/// No NCBI counterpart: returns to the system the pages that lie whole inside the `bytes` bytes at
/// `base`, part of a block glibc maps (`x_is_mapped`; the caller checks) whose bytes there are not
/// read before they are written again (they would read as zeros); elsewhere nothing is returned.
pub(crate) fn x_return_pages(base: *const u8, bytes: usize) {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    if let Some((start, len)) = x_whole_pages(base, bytes) {
        // SAFETY: the range lies inside the caller's block, an allocation of this process whose
        // bytes there nothing reads before it writes them again; MADV_DONTNEED on private
        // anonymous memory only drops its pages, which read as zeros if they are touched again.
        let _ = unsafe { rustix::mm::madvise(start, len, rustix::mm::Advice::LinuxDontNeed) };
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    let _ = (base, bytes);
}

/// No NCBI counterpart: the flags (`VmFlags` of `/proc/self/smaps`; `nh` = no huge pages) of the
/// mapping that holds `address` (the unit tests of the callers of `x_advise_no_huge_pages` and
/// `x_return_unused`).
#[cfg(all(test, target_os = "linux", target_env = "gnu"))]
pub(crate) fn x_vm_flags_at(address: usize) -> Vec<String> {
    let smaps = std::fs::read_to_string("/proc/self/smaps").expect("smaps");
    let mut inside = false;
    for line in smaps.lines() {
        let range = line
            .split_once(' ')
            .and_then(|(range, _)| range.split_once('-'));
        if let Some((lo, hi)) = range {
            if let (Ok(lo), Ok(hi)) = (usize::from_str_radix(lo, 16), usize::from_str_radix(hi, 16))
            {
                inside = lo <= address && address < hi;
                continue;
            }
        }
        if let Some(flags) = line.strip_prefix("VmFlags:").filter(|_| inside) {
            return flags.split_whitespace().map(str::to_owned).collect();
        }
    }
    panic!("no mapping holds {address:#x}");
}

/// No NCBI counterpart: the addresses of the mapping that holds `address` (`/proc/self/maps`; the
/// unit tests of the callers of `x_advise_block_no_huge_pages`).
#[cfg(all(test, target_os = "linux", target_env = "gnu"))]
pub(crate) fn x_mapping_at(address: usize) -> std::ops::Range<usize> {
    let maps = std::fs::read_to_string("/proc/self/maps").expect("maps");
    for line in maps.lines() {
        let range = line
            .split_once(' ')
            .and_then(|(range, _)| range.split_once('-'));
        if let Some((lo, hi)) = range {
            if let (Ok(lo), Ok(hi)) = (usize::from_str_radix(lo, 16), usize::from_str_radix(hi, 16))
            {
                if lo <= address && address < hi {
                    return lo..hi;
                }
            }
        }
    }
    panic!("no mapping holds {address:#x}");
}

/// No NCBI counterpart: whether the process holds the page that holds `address`, as the unit tests
/// of `x_fill_new` and of `x_return_unused`'s callers ask (a page written and not returned): its
/// entry in `/proc/self/pagemap`, which the kernel shows to the process itself, has bit 63 (present) or bit
/// 62 (swapped). A page the kernel migrates (compaction, NUMA balancing) reads as swapped while it
/// moves, and one that reclaim swaps out stays so; a returned page (`MADV_DONTNEED`, `munmap`) or
/// one never touched reads neither. Bit 63 alone read 2 of 65 written pages as returned in a full
/// lib run on a host that migrated about 80,000 pages a second (line RG-X, 2026-12-25).
#[cfg(all(test, target_os = "linux", target_env = "gnu"))]
pub(crate) fn x_page_held(address: usize) -> bool {
    use std::io::{Read, Seek, SeekFrom};
    let mut pagemap = std::fs::File::open("/proc/self/pagemap").expect("pagemap");
    let entry = (address / rustix::param::page_size()) as u64 * 8;
    pagemap.seek(SeekFrom::Start(entry)).expect("pagemap seek");
    let mut bytes = [0u8; 8];
    pagemap.read_exact(&mut bytes).expect("pagemap entry");
    u64::from_ne_bytes(bytes) >> 62 != 0
}

/// No NCBI counterpart: `Vec::reserve(additional)` (the same doubling), with the capacity of
/// `x_mapped_capacity` once the buffer reaches `X_MAPPED_FROM` bytes.
pub(crate) fn x_reserve_mapped<T>(v: &mut Vec<T>, additional: usize) {
    let more = x_mapped_growth(v, additional);
    v.reserve_exact(more);
}

/// No NCBI counterpart: the entries past `v`'s length that `x_reserve_mapped(v, additional)`
/// reserves (`reserve_exact`'s argument), 0 where `v` has the room; a caller that meets the
/// allocator's refusal reserves them with `try_reserve_exact` (`XBxChunkStore::cut`).
pub(crate) fn x_mapped_growth<T>(v: &Vec<T>, additional: usize) -> usize {
    let need = v.len().saturating_add(additional);
    if v.capacity() >= need {
        return 0;
    }
    let grown = need.max(v.capacity().saturating_mul(2));
    x_mapped_capacity(grown, std::mem::size_of::<T>()) - v.len()
}

/// No NCBI counterpart: the built-in bound of `x_pool_idle_bytes`, in MiB (BLASTN of 1,500 cDNAs
/// x the D. melanogaster genome at 16 threads, max RSS: 273 MiB with 0, 317-331 with 64, 346-367
/// with 256; with 0 every reuse faults again, x1.04 wall).
const X_POOL_IDLE_MIB: usize = 64;

/// No NCBI counterpart: the idle buffers of `X_BYTES`, and those of each other pool made with this
/// bound (TBLASTX's linking blocks and index arrays among them), may hold this many touched bytes
/// (`LOSAT_X_POOLIDLE` MiB, a tuning variable; built-in `X_POOL_IDLE_MIB`); the oldest ones
/// beyond it are freed.
pub(crate) fn x_pool_idle_bytes() -> usize {
    static IDLE: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *IDLE.get_or_init(|| x_idle_bytes("LOSAT_X_POOLIDLE", X_POOL_IDLE_MIB))
}

/// No NCBI counterpart: the idle bound of a pool in bytes from the tuning variable `var`, in MiB
/// (0 to 65,536; unset or any other value gives `builtin_mib`).
pub(crate) fn x_idle_bytes(var: &str, builtin_mib: usize) -> usize {
    std::env::var(var)
        .ok()
        .and_then(|v| v.trim().parse::<usize>().ok())
        .filter(|v| *v <= 65_536)
        .unwrap_or(builtin_mib)
        .saturating_mul(1 << 20)
}

/// No NCBI counterpart: idle buffers of at least `X_MAPPED_FROM` bytes, shared by all threads
/// (see the module header). Each idle buffer is kept with the bytes it may have touched (the
/// most it held while lent out, as far as the pool saw it).
pub(crate) struct XPool<T> {
    state: std::sync::Mutex<XPoolState<T>>,
    // the bound of the idle buffers' touched bytes
    idle_bytes: fn() -> usize,
}

/// No NCBI counterpart: idle buffers of a pool, oldest first, each with the bytes it may hold
/// resident: which one a take lends and which ones a give frees (`XPool`'s buffers and the arenas
/// of BLASTX's bucket fill, `x_clut_direct.rs` `XBxArena`).
pub(crate) struct XIdle<V> {
    buffers: Vec<(V, usize)>,
    /// The sum of the buffers' bytes.
    touched: usize,
}

impl<V> XIdle<V> {
    pub(crate) const fn new() -> Self {
        Self {
            buffers: Vec::new(),
            touched: 0,
        }
    }

    /// Of the buffers that `fits`, the one that touched the fewest bytes among those that touched
    /// `bytes` already, else (not with `RESIDENT`) the one that touched the most; with its bytes.
    pub(crate) fn take<const RESIDENT: bool>(
        &mut self,
        bytes: usize,
        fits: impl Fn(&V, usize) -> bool,
    ) -> Option<(V, usize)> {
        let fits = |(_, (v, touched)): &(usize, &(V, usize))| fits(v, *touched);
        let pick = self
            .buffers
            .iter()
            .enumerate()
            .filter(fits)
            .filter(|(_, (_, touched))| *touched >= bytes)
            .min_by_key(|(_, (_, touched))| *touched)
            .or_else(|| {
                if RESIDENT {
                    return None;
                }
                self.buffers
                    .iter()
                    .enumerate()
                    .filter(fits)
                    .max_by_key(|(_, (_, touched))| *touched)
            })
            .map(|(i, _)| i)?;
        Some(self.remove(pick))
    }

    // `remove`, not `swap_remove`: `give` frees the oldest idle buffers first.
    fn remove(&mut self, i: usize) -> (V, usize) {
        let (v, touched) = self.buffers.remove(i);
        self.touched -= touched;
        (v, touched)
    }

    /// Keeps `v`, which touched `touched` bytes, within `cap` bytes in all, the oldest buffers
    /// freed first; a buffer that alone touched more is not kept. Returns whether `v` was kept,
    /// and what the caller frees once it holds no lock.
    pub(crate) fn give(&mut self, v: V, touched: usize, cap: usize) -> (bool, Vec<V>) {
        let mut freed = Vec::new();
        let kept = touched <= cap;
        if kept {
            self.touched += touched;
            self.buffers.push((v, touched));
        } else {
            freed.push(v);
        }
        // A kept `v`, alone within the bound, is never freed here.
        while self.touched > cap && !self.buffers.is_empty() {
            freed.push(self.remove(0).0);
        }
        (kept, freed)
    }

    /// Before a `give` of buffers that touched `touched` bytes, in order, within `cap` bytes: takes
    /// out the idle buffers that those gives would free, for the caller to free once it holds no
    /// lock, and tells which of the given ones they would leave here. The gives of only those then
    /// end as all of them would have (they are `give`'s own, on a copy of the counts).
    pub(crate) fn make_room(&mut self, touched: &[usize], cap: usize) -> (Vec<bool>, Vec<V>) {
        let idle = self.buffers.len();
        let counts = self.buffers.iter().map(|&(_, bytes)| bytes).enumerate();
        let mut after = XIdle {
            buffers: counts.collect(),
            touched: self.touched,
        };
        for (i, &bytes) in touched.iter().enumerate() {
            after.give(idle + i, bytes, cap);
        }
        let mut stays = vec![false; idle + touched.len()];
        for (i, _) in after.buffers {
            stays[i] = true;
        }
        let kept = stays.split_off(idle);
        let mut freed = Vec::new();
        for i in (0..idle).rev().filter(|&i| !stays[i]) {
            freed.push(self.remove(i).0);
        }
        (kept, freed)
    }
}

struct XPoolState<T> {
    idle: XIdle<Vec<T>>,
    // address -> touched bytes of the buffers lent out
    lent: Vec<(usize, usize)>,
}

impl<T> XPoolState<T> {
    // Records `v`, lent out, with its `touched` bytes at its address. A buffer lent before at
    // this address and never given back (dropped on an error path, or kept by its user without
    // `x_disown`) left its entry; this one replaces it.
    fn lend(&mut self, v: &[T], touched: usize) {
        let addr = v.as_ptr() as usize;
        self.lent.retain(|&(a, _)| a != addr);
        self.lent.push((addr, touched));
    }
}

impl<T> XPool<T> {
    /// A pool whose idle buffers may hold `idle_bytes()` touched bytes.
    pub(crate) const fn new(idle_bytes: fn() -> usize) -> Self {
        Self {
            state: std::sync::Mutex::new(XPoolState {
                idle: XIdle::new(),
                lent: Vec::new(),
            }),
            idle_bytes,
        }
    }

    /// An empty idle buffer with room for `need` elements, if there is one: of those that have
    /// touched enough bytes already, the one that touched the fewest, else the one that touched
    /// the most (all are mapped, so capacity says nothing about the resident pages). Only a
    /// buffer that holds `need` is lent, so that it is not moved before it is given back (its
    /// touched bytes are kept by its address).
    pub(crate) fn take(&self, need: usize) -> Option<Vec<T>> {
        self.take_touched::<false>(need, need, usize::MAX)
            .map(|mut v| {
                v.clear();
                v
            })
    }

    /// No NCBI counterpart: an idle buffer that has touched `need` elements' bytes already (of
    /// those, the one that touched the fewest), so that `need` elements in it add no resident
    /// page; `None` where there is none, and below `X_MAPPED_FROM` bytes, where the pool lends
    /// none (`x_filled`). It keeps the elements its last user left in it, as `x_filled`'s does;
    /// it goes back with `give`.
    pub(crate) fn x_take_resident(&self, need: usize) -> Option<Vec<T>> {
        if need.saturating_mul(std::mem::size_of::<T>().max(1)) < X_MAPPED_FROM {
            return None;
        }
        self.take_touched::<true>(need, need, usize::MAX)
    }

    /// `reserve` of an empty buffer for `len` elements, then the buffer filled to `len` elements:
    /// a buffer taken from the pool keeps the elements its last user left in it (`give` keeps
    /// them), so only the elements past those are set to `fill`, as `resize` sets only the
    /// elements past a buffer's length. For a reader that then writes all `len` elements (the
    /// database's block reads, `seqdb::file`), which need not have them zeroed first.
    pub(crate) fn x_filled(&self, len: usize, fill: T) -> Vec<T>
    where
        T: Copy,
    {
        self.x_filled_room(len, len, fill)
    }

    /// `x_filled(len, fill)` of a buffer with room for `room` elements (`len` or more), of which
    /// only the first `len` are touched: a short read of a reader whose reads are up to `room` long
    /// takes a buffer of the pool and touches no more bytes than it reads.
    pub(crate) fn x_filled_room(&self, len: usize, room: usize, fill: T) -> Vec<T>
    where
        T: Copy,
    {
        debug_assert!(len <= room);
        let mut v = Vec::new();
        if room.saturating_mul(std::mem::size_of::<T>().max(1)) >= X_MAPPED_FROM {
            if let Some(pooled) = self.take_touched::<false>(len, room, usize::MAX) {
                v = pooled;
                v.truncate(len);
            }
        }
        let additional = room - v.len();
        x_reserve_mapped(&mut v, additional);
        v.resize(len, fill);
        v
    }

    /// No NCBI counterpart: `x_filled(len, fill)` for a worker that keeps `kept`, its own buffer,
    /// from one read to the next (a worker's database blocks, `seqdb::file`; `x_keep` gives the
    /// buffer back). Below `X_MAPPED_FROM` bytes the buffer is `kept`, taken, with the elements its
    /// last read left in it, grown to exactly `len` if it is shorter; only the elements past its
    /// length are set to `fill`. From `X_MAPPED_FROM` bytes on, when `kept` does not hold `len`
    /// (it never does after `x_keep`), it is `x_filled`'s buffer of the pool, and `kept` stays as
    /// it is, so that the worker does not keep an outlier's room for its next reads.
    pub(crate) fn x_filled_kept(&self, kept: &mut Vec<T>, len: usize, fill: T) -> Vec<T>
    where
        T: Copy,
    {
        let size = std::mem::size_of::<T>().max(1);
        if len.saturating_mul(size) >= X_MAPPED_FROM && kept.capacity() < len {
            return self.x_filled(len, fill);
        }
        let mut v = std::mem::take(kept);
        if v.capacity() < len {
            v.reserve_exact(len - v.len());
        }
        v.resize(len, fill);
        v
    }

    /// No NCBI counterpart: gives back a buffer of `x_filled_kept`: one of `X_MAPPED_FROM` bytes
    /// or more to the pool (`give`; freed where the pool keeps none), a smaller one to `kept`, so
    /// that a worker keeps only a buffer below `X_MAPPED_FROM` bytes.
    pub(crate) fn x_keep(&self, kept: &mut Vec<T>, mut v: Vec<T>) {
        if v.capacity().saturating_mul(std::mem::size_of::<T>().max(1)) >= X_MAPPED_FROM {
            self.give(&mut v);
        } else {
            *kept = v;
        }
    }

    /// `take` among the idle buffers that touched at most twice the bytes of `need`: a buffer lent
    /// for as long as it is used (a TBLASTN plan's residues) holds its touched pages, which the
    /// pool's idle bound no longer counts.
    pub(crate) fn x_take_near(&self, need: usize) -> Option<Vec<T>> {
        let bytes = need.saturating_mul(std::mem::size_of::<T>().max(1));
        self.take_touched::<false>(need, need, bytes.saturating_mul(2))
            .map(|mut v| {
                v.clear();
                v
            })
    }

    /// The idle buffer `take` lends for `need` elements among those with room for `room` elements
    /// that touched at most `most` bytes, with the elements its last user left in it (`give`); with
    /// `RESIDENT` only one that touched `need` elements' bytes already (a constant, so that the
    /// other callers' code has no test of it).
    fn take_touched<const RESIDENT: bool>(
        &self,
        need: usize,
        room: usize,
        most: usize,
    ) -> Option<Vec<T>> {
        if !X_MAPPED_ALLOCATOR {
            return None;
        }
        let bytes = need.saturating_mul(std::mem::size_of::<T>().max(1));
        let mut st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        let (v, touched) = st
            .idle
            .take::<RESIDENT>(bytes, |v, touched| v.capacity() >= room && touched <= most)?;
        st.lend(&v, touched);
        Some(v)
    }

    /// `x_reserve_mapped(v, additional)`; when `v` then needs `X_MAPPED_FROM` bytes or more for
    /// the first time, its contents move into an idle buffer of the pool first, if there is one.
    pub(crate) fn reserve(&self, v: &mut Vec<T>, additional: usize)
    where
        T: Copy,
    {
        let size = std::mem::size_of::<T>().max(1);
        let need = v.len().saturating_add(additional);
        if v.capacity() >= need {
            return;
        }
        if v.capacity().saturating_mul(size) < X_MAPPED_FROM
            && need.saturating_mul(size) >= X_MAPPED_FROM
        {
            if let Some(mut pooled) = self.take(need) {
                pooled.extend_from_slice(v);
                *v = pooled;
            }
        }
        x_reserve_mapped(v, additional);
    }

    /// Forgets the buffer at `v`, lent by `take` and freed by its user, never given back
    /// (a TBLASTN store made of a read buffer, TBLASTX frames before the linking), or about to be
    /// moved by it (a joint build's targets, `x_pair_lut_wide.rs`), so that a buffer mapped later at
    /// the same address does not inherit its touched bytes.
    pub(crate) fn x_disown(&self, v: &[T]) {
        let addr = v.as_ptr() as usize;
        let mut st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        st.lent.retain(|&(a, _)| a != addr);
    }

    /// Frees every idle buffer (the last `-db` stream of TBLASTN or TBLASTX in the process is
    /// closed, or the subject loop of a TBLASTX batch has ended, and their buffers would stay
    /// resident until the next search; a joint build's lists are made, `x_pair_lut_wide.rs` `X_WIDE_LISTS`;
    /// a TBLASTX sort, linking step or last batch is done with its arrays).
    pub(crate) fn x_clear_idle(&self) {
        let freed = {
            let mut st = self.state.lock().unwrap_or_else(|e| e.into_inner());
            std::mem::replace(&mut st.idle, XIdle::new())
        };
        drop(freed);
    }

    /// No NCBI counterpart: the idle buffer of the largest capacity, emptied and grown or shrunk
    /// in place to a capacity of `cap` elements, never below (`reserve_exact` / `shrink_to`: glibc
    /// moves a mapped block with `mremap`, and a shrunk block's tail is unmapped), for a full
    /// table's overflow (`x_pair_lut_wide.rs` `XWideBlocks::x_overflow`) and for `x_with_room`;
    /// `None` when there is none. It is recorded as lent at its address after that, with the bytes
    /// it touched up to its new capacity (those still resident), so that `give` counts them and not
    /// only the elements it then holds.
    pub(crate) fn x_take_largest(&self, cap: usize) -> Option<Vec<T>> {
        let (mut v, touched) = {
            let mut st = self.state.lock().unwrap_or_else(|e| e.into_inner());
            let i = (0..st.idle.buffers.len()).max_by_key(|&i| st.idle.buffers[i].0.capacity())?;
            st.idle.remove(i)
        };
        v.clear();
        if v.capacity() < cap {
            v.reserve_exact(cap);
        } else if v.capacity() > cap {
            v.shrink_to(cap);
        }
        let held = touched.min(v.capacity().saturating_mul(std::mem::size_of::<T>().max(1)));
        let mut st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        st.lend(&v, held);
        Some(v)
    }

    /// No NCBI counterpart: an empty buffer with room for `n` elements: from `X_MAPPED_FROM` bytes on
    /// an idle buffer of the pool (`take`); where none has the room, the largest one grown in place
    /// (`x_take_largest`), which would otherwise stay resident beside the new one; else a new mapped
    /// one (`x_mapped_capacity`).
    pub(crate) fn x_with_room(&self, n: usize) -> Vec<T> {
        let size = std::mem::size_of::<T>();
        x_is_mapped(n.saturating_mul(size))
            .then(|| {
                self.take(n)
                    .or_else(|| self.x_take_largest(x_mapped_capacity(n, size)))
            })
            .flatten()
            .unwrap_or_else(|| Vec::with_capacity(x_mapped_capacity(n, size)))
    }

    /// No NCBI counterpart: `items` collected into a buffer of `x_with_room` (`x_mapped_from` with
    /// the pool's buffers).
    pub(crate) fn x_collect(&self, items: impl ExactSizeIterator<Item = T>) -> Vec<T> {
        let mut v = self.x_with_room(items.len());
        v.extend(items);
        v
    }

    /// Puts `v` into the pool when its capacity is at least `X_MAPPED_FROM` bytes (`v` becomes a
    /// new empty `Vec`); a smaller `v` stays as it is. The pool keeps its elements,
    /// which `x_filled` does not write again; `take` empties it (elements that are not `Copy` are
    /// dropped there or with the buffer; the callers that hold such elements move them out first).
    /// Idle buffers beyond the pool's bound of touched bytes are freed, the oldest first; a buffer
    /// that alone touched more is freed at once. Returns whether the pool kept `v`: `false` where
    /// `v` stays as it is (a smaller one, or any elsewhere than glibc) or is freed at once.
    pub(crate) fn give(&self, v: &mut Vec<T>) -> bool {
        let used = v.len();
        self.x_give_touched(v, used)
    }

    /// No NCBI counterpart: `give` for a buffer whose user wrote its first `used` elements or their
    /// bytes, more than the elements it still holds (moved out, or written as spare room).
    pub(crate) fn x_give_touched(&self, v: &mut Vec<T>, used: usize) -> bool {
        let size = std::mem::size_of::<T>().max(1);
        if !X_MAPPED_ALLOCATOR || v.capacity().saturating_mul(size) < X_MAPPED_FROM {
            return false;
        }
        let v = std::mem::take(v);
        let used = used * size;
        let (kept, freed) = {
            let mut st = self.state.lock().unwrap_or_else(|e| e.into_inner());
            let addr = v.as_ptr() as usize;
            let before = match st.lent.iter().position(|&(a, _)| a == addr) {
                Some(i) => st.lent.swap_remove(i).1,
                None => 0,
            };
            let touched = used.max(before);
            st.idle.give(v, touched, (self.idle_bytes)())
        };
        drop(freed);
        kept
    }

    /// Whether an idle buffer with backing pointer `addr` is currently held by the pool.
    #[cfg(test)]
    pub(crate) fn contains_idle(&self, addr: usize) -> bool {
        let st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        st.idle
            .buffers
            .iter()
            .any(|(v, _)| v.as_ptr() as usize == addr)
    }

    /// The idle buffers: (address, capacity, touched bytes), ascending.
    #[cfg(test)]
    pub(crate) fn x_idle(&self) -> Vec<(usize, usize, usize)> {
        let st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        let mut idle: Vec<(usize, usize, usize)> = st
            .idle
            .buffers
            .iter()
            .map(|(v, touched)| (v.as_ptr() as usize, v.capacity(), *touched))
            .collect();
        idle.sort_unstable();
        idle
    }

    /// The buffers lent out whose address the pool still holds (`take` lends; `give` and
    /// `x_disown` forget): 0 once every buffer a user took went back or was forgotten.
    #[cfg(test)]
    pub(crate) fn x_lent_count(&self) -> usize {
        let st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        st.lent.len()
    }

    /// The number of idle buffers the pool holds.
    #[cfg(test)]
    pub(crate) fn x_idle_count(&self) -> usize {
        let st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        st.idle.buffers.len()
    }
}

impl XPool<u8> {
    /// `len` bytes that the caller overwrites (TBLASTX's frames): from `X_MAPPED_FROM` bytes on an
    /// idle buffer of the pool, if there is one, with the bytes its last user left in it and zeros
    /// past those, else `x_mapped_zeros`, whose pages the threads that write them fault (`x_filled`
    /// writes a new buffer on this thread). The pages that a longer user touched past `len` are
    /// returned: the buffers of a search would else all grow to its longest subject and hold that
    /// beside the lists of every other one.
    pub(crate) fn x_zeros_or_lent(&self, len: usize) -> Vec<u8> {
        if len >= X_MAPPED_FROM {
            if let Some(mut lent) = self.take_touched::<false>(len, len, usize::MAX) {
                lent.resize(len, 0);
                let beyond = lent.spare_capacity_mut();
                x_return_pages(beyond.as_ptr().cast(), beyond.len());
                let mut st = self.state.lock().unwrap_or_else(|e| e.into_inner());
                st.lend(&lent, len);
                return lent;
            }
        }
        x_mapped_zeros(len)
    }
}

/// No NCBI counterpart: the pool of byte buffers: BLASTN's database reads and BLASTNA letters
/// (LOSAT_X_BNMAPPED; the preliminary stage's blocks from `X_MAPPED_FROM` bytes on) and
/// megablast's one-byte copy of a fenced chunk (LOSAT_X_BNMAPPED,
/// `blastn/alignment/x_greedy_prelim.rs` `XPrelimChunkCopy`), BLASTP's
/// database blocks from `X_MAPPED_FROM` bytes on (LOSAT_X_BPDBKEEP, a protein of a million
/// residues or more; the pool keeps its idle buffers to the end of the process, as BLASTN's), the
/// reads of one such sequence after the preliminary stage (`SeqDb::x_read_sequence_pooled`) and its
/// range in the redo of a PSSM search, TBLASTN's and TBLASTX's `-db` reads and large frames
/// (TBLASTX's idle ones are freed when the subject loop of a query batch ends).
pub(crate) static X_BYTES: XPool<u8> = XPool::new(x_pool_idle_bytes);

/// No NCBI counterpart: the elements sorted at a time with `sort_by` before they are merged in
/// `x_sort_by_mapped` (its scratch stays below glibc's first mmap threshold).
const X_SORT_RUN_BYTES: usize = 64 << 10;

/// No NCBI counterpart: `v.sort_by(cmp)` (a stable sort: the same order as `sort_by` for a
/// comparator that is a total order) whose scratch, when it would need `X_MAPPED_FROM` bytes or
/// more with glibc, is a mapped buffer as long as `v` from `pool` (given back after the sort):
/// runs of `X_SORT_RUN_BYTES` sorted with `sort_by`, then merged pairwise from `v` into the
/// buffer and back (the left run first among equal elements). A scratch of half of `v`, the left
/// run copied out before each merge, held no less at the peak (Sakai x EDL933 `-subject` blastn,
/// whose largest lists hold 11.4 MiB of hits, and the D. melanogaster genome `-db`).
pub(crate) fn x_sort_by_mapped<T: Copy, F: FnMut(&T, &T) -> std::cmp::Ordering>(
    v: &mut [T],
    mut cmp: F,
    pool: &XPool<T>,
) {
    let size = std::mem::size_of::<T>().max(1);
    let n = v.len();
    if !X_MAPPED_ALLOCATOR || n.saturating_mul(size) < X_MAPPED_FROM {
        v.sort_by(cmp);
        return;
    }
    let run = (X_SORT_RUN_BYTES / size).max(1);
    for chunk in v.chunks_mut(run) {
        chunk.sort_by(&mut cmp);
    }
    x_merge_runs(v, &mut cmp, run, pool);
}

/// No NCBI counterpart: the merges of `x_sort_by_mapped`, `v` being sorted in runs of `run`
/// elements.
fn x_merge_runs<T: Copy, F: FnMut(&T, &T) -> std::cmp::Ordering>(
    v: &mut [T],
    cmp: &mut F,
    run: usize,
    pool: &XPool<T>,
) {
    let n = v.len();
    let mut buf: Vec<T> = Vec::new();
    pool.reserve(&mut buf, n);
    buf.extend_from_slice(v);
    let mut width = run;
    let mut in_v = true;
    while width < n {
        let (src, dst): (&[T], &mut [T]) = if in_v {
            (&*v, &mut buf[..])
        } else {
            (&buf[..], &mut *v)
        };
        let mut start = 0;
        while start < n {
            let mid = (start + width).min(n);
            let end = (start + 2 * width).min(n);
            let (mut i, mut j, mut k) = (start, mid, start);
            while i < mid && j < end {
                if cmp(&src[j], &src[i]) == std::cmp::Ordering::Less {
                    dst[k] = src[j];
                    j += 1;
                } else {
                    dst[k] = src[i];
                    i += 1;
                }
                k += 1;
            }
            dst[k..k + (mid - i)].copy_from_slice(&src[i..mid]);
            k += mid - i;
            dst[k..k + (end - j)].copy_from_slice(&src[j..end]);
            start = end;
        }
        width *= 2;
        in_v = !in_v;
    }
    if !in_v {
        v.copy_from_slice(&buf);
    }
    pool.give(&mut buf);
}

#[cfg(test)]
#[path = "x_mapped_tests.rs"]
mod tests;
