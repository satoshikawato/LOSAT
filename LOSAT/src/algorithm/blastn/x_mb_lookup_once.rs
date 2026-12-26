//! EXPERIMENT (LOSAT_X_MBLUTONCE; in the strict set since 2026-10-18: on unless it is `0`)
//! : PAIRPAR's pool fill of the megablast lookup table of
//! `build_mb_lookup` (`x_mb_lookup_par.rs`) with each query position read once. In the fill of
//! `x_mb_lookup_par` every worker reads every word of the query and applies those of its own
//! cells, so each worker pays the whole read (0.65 s of each worker's time at 16 threads for
//! megablast of 31,168 D. melanogaster cDNAs on the workstation). Here the words are read by spans
//! and handed to the owners of their cells, as LOSAT_X_DISCLUTPAR does for the discontiguous
//! tables (`x_disc_lookup_par.rs`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:1032-1033,1043-1045,1081-1091
//!
//! The plan. The cells are cut into blocks of `2^block_shift` cells dealt round robin to P owners
//! (`x_mb_lookup_par::plan`, the same plan as the fill there); P is the size of the search pool.
//! The positions the loop reads, all positions of the unmasked ranges of all queries in the loop's
//! order (`segments`: the loop's `build_unmasked_ranges` per query, without the queries shorter
//! than `lut_word_length` and the ranges shorter than `word_length`, which the loop skips), form
//! one stream, cut into chunks of `chunk_positions(P)` positions; each chunk is cut into P spans of
//! equal length in stream order, one per reader. Per chunk:
//! - A (read, job = reader `a`): reader `a` reads the words that end in its span with the loop's
//!   statements (the words of `x_range_words`, with the same ambiguity resets and k-mer, and
//!   query offset `q_off_1`), entering a range up to `lut_word_length - 1` positions before its
//!   span (never before the range's start). It writes each word `(q_off_1, cell)` to its scratch
//!   region in reading order, counting the words per owner, and then copies them, stably, into its
//!   sorted region grouped by owner: sub-range `(a, o)` holds the words of owner `o`'s cells in
//!   reading order, and reader `a`'s row of the arena holds the sub-ranges' bounds.
//! - B (update, job = owner `o`): owner `o` takes the sub-ranges `(0, o)`, `(1, o)`, ...,
//!   `(P-1, o)` and makes the loop's update for each word: `head = hashtable[cell]`; the presence
//!   bit in its private copy of `pv_array` when `head == 0`, otherwise a saturating `+1` of the
//!   cell's counter in its private copy of `helper_array` (the copies of
//!   `x_mb_lookup_par::Copies`, zeroed by the owner in its first job); then `hashtable[cell] =
//!   q_off_1`. It keeps `head` in the entry. On x86_64 it prefetches the cell 16 entries ahead.
//! - C (link, job = reader `a`): reader `a` writes `next_pos[q_off_1] = head` for the entries of
//!   its sorted region.
//!
//! C of one chunk and A of the next run in the same job (reader `a` links its region, then reads
//! the next chunk into it), so a chunk takes two `rayon::scope`s; the last scope links the last
//! chunk and has job `o` add owner `o`'s copies into `helper_array` and `pv_array` for its own
//! blocks (`x_mb_lookup_par::flush_private`). `longest_chain` is then computed by the original
//! code.
//!
//! One broadcast (EXPERIMENT LOSAT_X_MBONCEBAR; in the strict set: on unless it is `0`). On a pool
//! of exactly P threads the whole fill is one `rayon::broadcast` (`x_dc_csr::barrier_broadcast`,
//! the form of the CSR builds, `csr` below): thread `i` runs job `i` of every phase above, in the
//! same order (per chunk A with the C before it, the prefault round where it runs, B; then the
//! last links and the flush), and passes an `x_dc_csr::SpinBarrier` of the P threads wherever
//! the scopes join: after each A, after the round, after each B. A scope starts its last job late
//! each time (rayon wakes its sleeping workers; about 0.19 ms per scope on the workstation for
//! megablast of SISTR's alleles at 16 threads, 950 scopes in 26 builds: 0.157 s of their 0.40 s
//! pool fill); the broadcast starts once per fill and its threads spin at the barrier. The OR of
//! the readers' marks, which the calling thread makes between two scopes, is made by the P threads
//! in shares of its words, between two barriers, into the same one row. With `=0`, off a pool (the
//! unit tests' one-after-another jobs), or on a pool of another size than P (more than 255
//! threads), the scopes run. The barrier waits for every thread of the pool, so the pool must be
//! free while the table is filled: `build_mb_lookup` fills it on the search thread before its batch
//! is scanned (`build_lookup_tables`, called by `search_query_batch`; the place of the CSR builds),
//! with nothing else queued on its pool; a pool thread that waits in a join takes its broadcast job
//! before it steals (rayon), and no job of the broadcast waits for anything but the barrier (no
//! lock, no rayon call, no nested pool job). A job that panics poisons the barrier, so the others
//! panic at it instead of waiting, and the broadcast hands the panic to the caller (unwinding
//! builds only: the release profile aborts).
//!
//! Why the tables are the loop's. The words of a span are the loop's words ending there, with the
//! loop's cell and offset: the k-mer of a position depends only on the last `lut_word_length` bases
//! (the mask), and a word is taken iff its last `lut_word_length` positions lie in the range and
//! are unambiguous; a reader that starts `lut_word_length - 1` positions before its span (or at the
//! range's start) sees those positions, so `x_range_words` gives it a word at the same positions
//! of the span as the loop's. Each word is read by the one reader whose span holds its
//! last position. A block holds whole counters and whole presence-vector words (`2^block_shift` is
//! a multiple of 2048 and of `2^pv_array_bts`), so owner `o` is the only job that touches the cells
//! of its blocks, their counters and their presence-vector words. B takes the chunks in order, the
//! readers in order (their spans follow each other in the stream) and each sub-range in reading
//! order, and the copy into the sorted region is stable, so every cell receives the loop's words in
//! the loop's order. That fixes the cell's final head, each word's head before its update (exactly
//! the value the loop writes to `next_pos[q_off_1]`, which C writes once per word: the offsets are
//! unique), and the increments of each counter and the bits of each presence-vector word, which the
//! copies hold starting from 0; the flush gives `min(s + n, u32::MAX)` and `s | bits` from the
//! start values `s`, the loop's saturating increments and ORed bits (0 in every build;
//! `x_mb_lookup_par`'s "Why the counters and presence bits are the loop's"). So `hashtable`,
//! `next_pos`, `pv_array` and `helper_array`, and with them `longest_chain`, equal the loop's. Each
//! job of a phase touches only its own elements (the table above in the design note
//! `DESIGN_mbreadonce.md`: cells and copies by owner, `next_pos` and the regions by reader, the
//! kept heads of sub-range `(a, o)` by owner `o`); the phases are separated by the joins of
//! `rayon::scope`, or with the broadcast (below) by the barrier that every thread passes between
//! two phases, whose arrival (`AcqRel`) and wait (`Acquire` of the generation the last arrival
//! releases) order every write of a phase before every read and write of the next phase, as the
//! join does. No job takes a lock or sleeps; with the scopes no job waits, with the broadcast a
//! job waits only at the barrier, spinning (then yielding the CPU, on native targets), for the
//! other jobs of its fill. The phases' jobs, their order and what each touches are the same in
//! both forms. No floating-point operation is involved, and the number of workers changes the
//! running time only.
//!
//! `ascending_cells` (the blastn task): the loop builds that table by applying the same update to
//! the words in reverse reading order (its re-threading, blast_lookup.c:74-76), so the chunks run
//! last to first, and B takes the readers `P-1 .. 0` and each sub-range back to front (with a
//! backward prefetch); A and C are unchanged. Each cell then receives its words in reverse reading
//! order, the order of the loop's re-threading, so the chains and heads are the loop's; the
//! counters and presence bits do not depend on the direction (a cell with n words gives its
//! counter n - 1 saturating increments and sets its presence bit either way). No per-word list is
//! kept for the re-threading.
//!
//! Memory. One arena per fill, of the calling thread, not zeroed (every element is written before
//! it is read): P reader regions of `2 x ceil(ceil(c / P) / 8)` lines of 64 bytes (scratch and
//! sorted, 8-byte entries), with `c` the smaller of the chunk (`chunk_positions`: `min(2^19, P <<
//! 15)` positions) and the positions the loop reads, and P rows of `ceil((P + 1) / 16)` lines (the
//! sub-range bounds), each region and row on lines of its own: at most `16 x (c + 8 P)` bytes of
//! regions, about P x 0.5 MiB up to 16 threads (2.0 MiB at 4, 8.0 MiB at 16) and 8.0 MiB at 16 to
//! 64 threads (8.3 MiB with the rows at 255) for a query of 2^19 positions or more; it does not
//! grow. That is per fill, not per process: fills that run at the same time each hold their own
//! arena. Until 2026-10-18 the chunk was 2^19 positions at every P, and the k query-batch slots of
//! LOSAT_X_QBATCHPAR (removed on 2026-10-28) held about k x 8 MiB: megablast of three E. coli
//! genomes (15.9 Mb) against LC738868 at 16 threads, 3 slots of 5 threads, max RSS +25 MiB against
//! the loop's fill (v4-D session 4, ws window w1). On Linux with
//! glibc its capacity is at least 32 MiB + 4 KiB (`x_mb_lookup_par::lines_capacity`, the rule of
//! `x_frame_capacity` in `tblastn/x_subject_translate.rs`), so glibc maps it and unmaps it when it
//! is freed at the end of the fill without moving its mmap threshold, and only the touched part is
//! resident; elsewhere (and on wasm32, whose linear memory never shrinks) it has its exact size and
//! is freed at the end of the fill. The ranges of the stream (`segments`) are a `Vec` of the
//! calling thread with one `Segment` (48 bytes on 64-bit targets) per unmasked range read (0.1-0.3
//! MB for the megablast tables of 31,168 cDNAs; a query masked into tens of thousands of ranges
//! takes more), freed at the end of the fill. The private copies are those of
//! `x_mb_lookup_par::Copies` (kept from fill to fill on glibc), one set per worker of each fill.
//! The per-range list of the loop's re-threading of `ascending_cells` (8 bytes a word) is not
//! needed.
//!
//! The pool. As PAIRPAR's fill (`x_mb_lookup_par::parts`): a LOSAT search pool of two
//! threads or more, no `BLEMIR_DEBUG`. Also a table with the database word counts of
//! `limit_lookup` (`WordCounts`, library only), which PAIRPAR's own fill leaves to the loop: the
//! readers leave out a word whose count reaches the limit before they write or mark it, as the
//! loop leaves it out (`Fill::read`, `COUNTS`), so its cell, counters and link are untouched as
//! there. Without the `parallel`
//! feature, or on wasm32 without `wasm-threads`, the loop runs; with `wasm-threads` the broadcast
//! (or the scopes) runs on the search pool, which this module never builds (memory
//! losat-wasm-threads-main-only).
//!
//! Timing: with LOSAT_TIMING `[TIMING] x_mb_lookup_build` counts `once=<n>` (the builds this fill
//! made) and `[TIMING] x_mb_lookup_once: fills= chunks= read_wall= read_max= read_sum= read_late=
//! update_... last_... prefault_... arena= prefault_rounds= prefault_touches= prefault_advised=`
//! gives, per phase summed over the chunks of the search's fills: the calling worker's wall time
//! from before
//! the phase's first job to the return of its last, the longest job, the jobs' summed time and the
//! latest start of a job; `read` is the scope of A (with C of the chunk before), `update` that of B,
//! `last` the scope that links the last chunk and flushes the copies and `prefault` the marking of
//! the later chunks and the prefault round (below); `arena` the largest arena of one fill (MiB);
//! `prefault_rounds` the fills that ran the round, `prefault_touches` the zeros those rounds wrote
//! and `prefault_advised` the 2 MiB regions they advised first (0 where nothing is advised). With
//! the broadcast a phase starts when the phase before it ended (the barrier opens at
//! its last arrival), the first at the broadcast's start, and each thread's part of a phase is a
//! job (`StepClock`); there the marking, the ORs of the marks, the advice and the round are one
//! step, whose jobs' times count from the end of phase A and include the waits at its barriers
//! (the scopes time each marking and the round as a phase, and the calling thread makes the ORs
//! and the advice outside them).
//!
//! EXPERIMENT (LOSAT_X_MBLUTPREFAULT; in the strict set since 2026-10-19: on unless it is `0`,
//! which turns this fill off anyway): the prefault round (scheduling only), the form of
//! LOSAT_X_DISCLUTPAR's round (`x_disc_lookup_par.rs`, "The prefault round") for the one array
//! here, on the marks of the whole fill. Where `hashtable` holds a whole region of 512 pages (2 MiB
//! by address, `PREFAULT_RULE`; a table of 4 MiB or more always does, so every table of 4^11 or
//! 4^12 cells), the readers mark in phase A of the first chunk (in processing order) the page of
//! every word's cell, in bits of their own (`PageBits`); before the first phase B their marks are
//! ORed, and while a region within `hashtable` has a page not marked and a chunk is left, the
//! readers mark the pages of the next chunk's words the same way (`Fill::mark`: phase A's
//! statements without its writes) and the marks are ORed again. The round touches every marked
//! page. By region (by address, the regions at the table's ends too, each judged on the table's own
//! pages in it; `select_advice`), one of whose pages in the table fewer than half are marked and at
//! least one (marked below half) is first advised not to be backed by transparent huge pages
//! (`x_advise_no_huge_pages`, MADV_NOHUGEPAGE, on its pages that lie whole inside the table; one
//! call per run of adjacent advised regions, made between two phases while no job runs, since the
//! advice takes the process's `mmap_lock` for writing and splits the table's mapping), where glibc
//! maps the table's block whatever its mmap threshold (`advice_reaches`: 32 MiB and a page or more,
//! so every table of 4^12 cells; a smaller block can come from an arena's free space, where the
//! advice would outlive the table, so a table of 4^11 cells, which is a CSR without chains to fill
//! by default, `x_bn_csr.rs`, is not advised) and no later build of the batch loop may take the
//! table (`Kept`, below); elsewhere (wasm32, macOS, Windows,
//! 32-bit Linux, and 64-bit Linux with a libc other than glibc, such as a user's own musl build:
//! LOSAT ships none) nothing is advised, so on such a Linux, and in a smaller table on glibc, under
//! transparent huge pages a region written in part can map its whole 2 MiB, as before this rule. A
//! region with half of its pages in
//! the table marked or more is not advised (one whose pages there are all marked included), nor is
//! one with no marked page (the round does not touch it). Then a set of P jobs writes 0 to the
//! middle element of each marked page: toucher `j` to the pages whose middle element lies in a
//! block of owner `j` (one job per page). Phase B writes the cell of every word,
//! so a marked page is a page the fill writes; and before the first phase B every element of
//! `hashtable` still holds the 0 it was allocated with (NCBI's `calloc`: `build_mb_lookup`
//! allocates the table zeroed), so the round writes 0 over 0 and every array is what it is without
//! it. Why: phase B reads a cell before it writes it (`head = hashtable[cell]`), so on a page the
//! process has not touched yet the read maps the kernel's shared zero page and the write then
//! replaces it with a page of the process's own: a second fault, and a copy-on-write that flushes
//! the page's entry from the TLBs of every other CPU that runs the search. Written first, the page
//! takes one fault and no flush. The saving rests on Linux's zero page and copy-on-write, and the
//! timing evidence is Linux only; where memory comes zeroed and mapped (wasm32's linear memory) the
//! round only costs: its writes, and the second reading of the later chunks it marks. On the
//! workstation (Linux 6.8, THP `madvise`; line R's R5,
//! `v4-R/REPORT_R5.md` §2-5) the 7 tables of megablast of 65 records of three E. coli genomes
//! against LC738868 at 64 threads made 102,000 such copies, which sent 6.4 million TLB shootdowns
//! (to 63 CPUs each); a probe round that wrote every page of the table before the fill removed them
//! and took whole runs to 0.73-0.94 of the read-once fill's time; the round's first form (below)
//! took whole runs to 0.61-0.93 of the time without it at 4-32 threads on an i9 (WSL2, 2026-10-19;
//! `docs/agents/diagnostics.md`). `next_pos` is not touched: phase C writes it without reading it
//! (no zero page, no flush), and touching it did not pay there (0.97-1.04). Pages and max RSS: the
//! round touches only pages the fill writes, and on Linux with glibc, in a table it may advise
//! (`advice_reaches`), it touches a 2 MiB region it does not advise only when the fill writes at
//! least half of the table's pages in it, so a huge
//! page it maps holds no more pages the fill does not write than pages it writes (at most twice
//! the region's pages that `=0` maps) and, in a region at an end of the table, pages beyond it
//! (another allocation's, where the table's mapping and its neighbour's are one: at most two
//! regions; the round's first form touched those regions so too, and its max RSS was within 0.5 MiB
//! of `=0`'s for random letters, LC738868 and three E. coli genomes at 4 threads with glibc
//! hugetlb=1 on the workstation, 2026-12-25); in a table that a later build of the batch loop may
//! take it touches the regions written below half too, unadvised, and a later build of no fewer
//! cells makes the table resident whole (below). Under transparent huge pages (`enabled=always`, or
//! `madvise` with glibc's `glibc.malloc.hugetlb=1`) the round's write is a page's first access and
//! can map its whole 2 MiB region, where without the round phase B's first read maps the huge zero
//! page and its writes then map their 4 KiB pages; so a region the fill writes below half is
//! advised before the round writes its pages, which then come in at 4 KiB as phase B's would (the
//! advice also keeps the kernel's merging of pages, khugepaged, from making the region one huge
//! page later), and in a region it writes at half or more the round's first write maps the whole 2
//! MiB, as the round's first form did: the huge page keeps that form's speed for at most as many
//! pages the fill does not write as pages it writes. Why half: on the workstation's A/B pfab3 (node
//! 1, glibc hugetlb=1, medians of 10 runs, every report identical; 2026-12-25, line PAUD, D1b) the
//! form that advised every region written in part brought max RSS back to `=0`'s where the fill
//! writes 34 % of a region's pages (300 kb of a 60 bp unit: 31.5 MiB against the first form's 63.4
//! at 4 threads, 34.7 against 69.8 at 16) but was slower than the first form where it writes 77 %
//! (300 kb of a 2 kb unit: 24.4 against 20.7 ms at 4 threads, +17.6 %; +8.9 % at 16) and 99.9 %
//! (LC738868 at 4 threads, +6.3 %), whose huge pages cost the first form at most 26 % more max RSS
//! than `=0` (2 kb unit at 16 threads: 68.4 against 54.1 MiB); half is where a huge page at most
//! doubles the region's resident pages. Not a read of one element of each such region before the
//! round instead of the advice (it maps the huge zero page there, so the round's writes then come
//! in at 4 KiB as `=0`'s): after that read each page's first write is a copy-on-write of the zero
//! page with a TLB flush, `=0`'s own cost, where after the advice it is a plain fault. A
//! microbenchmark of that paging (a fresh 48 MiB mapping, its 2 MiB regions written at 34, 77 and
//! 99 % of their pages in random cells; WSL 5.15, THP `always`, one thread, 21 rounds, 2026-12-25;
//! line PAUD, D1b-PFGATE) took 1.3-1.6 times as long with the read as with the advice (minimum and
//! median), as long as without the round, for the same pages and RSS. Repeat-rich queries leave
//! most of a region unwritten (300 kb of a 60 bp unit: 4,690 of the 12,289 pages of a 4^12 table of
//! 3-byte cells). The first form of the round (2026-10-19 to 2026-12-23) ran when the first chunk
//! had at least 8 positions per 1,024 cells and touched every page of that chunk's words; on that
//! query at 4 threads under THP `always` it raised max RSS from 33.3 to 65.0 MiB (WSL, 6 of 6
//! rounds; line PAUD, D1b). A form without the advice, which touched the regions written in full
//! only, faulted fewer of the written pages before phase B and was slower than the first form in 21
//! of 22 cells of its A/B, by up to 60 %, on the workstation (2026-12-24,
//! `docs/agents/diagnostics.md`). Unlike LOSAT_X_DISCLUTPAR's round it takes the marks of the whole
//! fill, not of the first chunk, and has no first-chunk gate: three E. coli genomes complete no 2
//! MiB region of a 4^12 table in a first chunk of 163,840 positions (6 of 32 in one of 2^19), while
//! they write nearly every page in the whole fill. The marking of the later chunks reads their
//! positions a second time until every region within the table is fully marked: a query whose words
//! cover every page stops after one chunk or a few, a sparse one marks them all (the reads of phase
//! A without its writes), and so does a fill that leaves one page of a region unwritten (a cDNA
//! query, 1 of 12,288 pages: about 3.7 ms more at 8 threads; LC738868, three E. coli genomes and
//! 300 kb of a 2 kb unit 0.3-1 ms; on the workstation, 2026-12-25). No exact rule stops it sooner:
//! whether a later chunk writes a page is known only by reading its words. A region at an end of
//! the table is judged on the marks taken when the marking stops, so a later chunk that would
//! complete it, or take it to half, leaves it touched in part, and advised where its marks are
//! below half (phase B then maps its other written pages at 4 KiB, as without the round). The round
//! decides from the pages the fill writes only, not from how the table's memory was mapped (fresh,
//! reused or advised pages: its writes are zeros over zeros in each case). A fresh table that
//! LOSAT_X_MBLUTKEEP may take back for a later build of the batch loop (every build of the loop but
//! its last, known before the build: `BatchStage::x_last_tables` in `run.rs`; `Kept::Later`) is not
//! advised: the round touches its marked pages as where there is no advice. A later build of no
//! fewer cells takes it and zeroes every cell of it (and runs no round), so the table is resident
//! whole from that build on whatever the advice, and a region the first fill advised would stay at
//! 4 KiB pages there, where without the advice khugepaged may merge it later: on pfab3 the form
//! that advised such tables was slower than the round's first form on a row of three batches whose
//! first is repeat-rich (62.0 against 57.0 ms at 4 threads, +8.9 %; +3.0 % at 16) for at most 2.9 %
//! less max RSS (67.2 against 67.7 MiB at 4 threads). The test is whether a later build may take
//! the table, not whether one does (the next build's table, its cells and kind, is chosen from the
//! next batch's queries, read after this build): a later build of fewer cells takes the table too
//! but zeroes only its own cells, and a table no later build takes stays as its fill mapped it, so
//! there the regions written below half can hold whole 2 MiB pages under transparent huge pages, as
//! with the round's first form (never more; how often real inputs meet this is not measured). A
//! fresh table of the loop's last build, or of a build outside the loop, is advised as above.
//! Memory: with the round, the readers' marks, one bit per page per reader on whole cache lines
//! (576 bytes per reader at 4^11 cells and 2,112 at 4^12 for a table that starts 16 bytes into a
//! page, as glibc's mapped blocks do, 512 and 2,048 for a page-aligned one: 33 KiB at P = 16, 526
//! KiB at 255), freed at the end of the fill, and their OR (one row), freed after the round; in
//! every fill, P counters of the zeros written.
//!
//! EXPERIMENT (LOSAT_X_MB24): a table of 3-byte elements (`Tables::x_h24`, `x_mb_narrow.rs`) runs
//! its own instances of phases B and C, of the marking and of the prefault round (`H24`): phase B
//! reads and writes each head as exactly its 3 bytes (the next cell may be another owner's) and
//! phase C each link (the next offset may be another reader's, or linked already); the marks are
//! the pages of the words that hold a cell's first and last byte, and a page's toucher is the
//! owner of the cell of its middle word's first byte (the round's jobs write different words, so a
//! word with bytes of two owners' cells is still written by one job). The plan, the phases and the
//! order of the updates are the same, so the tables are the same.

use super::x_disc_lookup_par::{
    each_region, middle, page_offset, pages_of, touch, PageBits, SharedBits, TouchLog, HASHTABLE,
    PAGE_BYTES, PAGE_ELEMS_SHIFT, PREFAULT_MIN_WORDS_PER_PAGE, PREFAULT_RULE,
};
use super::x_mb_lookup_par::{
    flush_private, lines_capacity, plan, timing_on, Copies, Line, Private, Shared, SharedTables,
    Tables, Unready, WordCounts, Words, K_COMPRESSION_FACTOR_SHIFT,
};
use super::{build_unmasked_ranges, x_range_words, PvArrayType, PV_ARRAY_MASK};
use std::cell::UnsafeCell;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::OnceLock;

/// No NCBI counterpart (scheduling only): the most stream positions per chunk (each chunk is
/// read, updated and linked before the next; the arena holds the words of one chunk), as
/// LOSAT_X_DISCLUTPAR.
const CHUNK_POSITIONS: usize = 1 << 19;

/// No NCBI counterpart (scheduling only): the stream positions per chunk for each worker of the
/// fill, up to `CHUNK_POSITIONS` (`chunk_positions`).
const CHUNK_POSITIONS_PER_PART: usize = 1 << 15;

/// No NCBI counterpart (scheduling only): the positions per chunk of a fill of `parts` workers,
/// `min(2^19, parts << 15)`: the arena (16 bytes a position) is about `parts x 0.5 MiB` up to 16
/// workers and stops at 8 MiB beyond (the size was chosen for the query-batch slots of
/// LOSAT_X_QBATCHPAR, removed on 2026-10-28, whose fills ran at the same time). The chunk size
/// changes no element of the tables (the module documentation).
fn chunk_positions(parts: usize) -> usize {
    CHUNK_POSITIONS.min(parts.clamp(1, 255) * CHUNK_POSITIONS_PER_PART)
}

/// No NCBI counterpart (scheduling only): how far ahead phase B prefetches the cells of a
/// sub-range on x86_64 (as `x_mb_lookup_par`'s fill and LOSAT_X_DISCLUTPAR's phase B).
#[cfg(target_arch = "x86_64")]
const X_AHEAD: usize = 16;

/// No NCBI counterpart (LOSAT_TIMING only): one phase's times, summed over the chunks of the
/// search's fills, in ns (see the module documentation).
struct PhaseTimes {
    wall: AtomicU64,
    max: AtomicU64,
    sum: AtomicU64,
    late: AtomicU64,
}

impl PhaseTimes {
    const fn new() -> Self {
        Self {
            wall: AtomicU64::new(0),
            max: AtomicU64::new(0),
            sum: AtomicU64::new(0),
            late: AtomicU64::new(0),
        }
    }
}

// No NCBI counterpart (LOSAT_TIMING only): the phases' split (the prefault round last,
// `PREFAULT_PHASE`), the fills and chunks of the search's read-once fills, the largest arena of one
// fill (bytes), and the prefault rounds, their page touches (the zeros written) and the 2 MiB
// regions they advised (`advise_partial`).
static PHASE_TIMES: [PhaseTimes; 4] = [const { PhaseTimes::new() }; 4];
const PHASE_NAMES: [&str; 4] = ["read", "update", "last", "prefault"];
/// The index of the prefault round in `PHASE_TIMES`.
const PREFAULT_PHASE: usize = 3;
static FILLS: AtomicU64 = AtomicU64::new(0);
static CHUNKS: AtomicU64 = AtomicU64::new(0);
static ARENA_PEAK_BYTES: AtomicU64 = AtomicU64::new(0);
static PREFAULT_ROUNDS: AtomicU64 = AtomicU64::new(0);
static PREFAULT_TOUCHES: AtomicU64 = AtomicU64::new(0);
static PREFAULT_ADVISED: AtomicU64 = AtomicU64::new(0);

/// No NCBI counterpart (scheduling only): LOSAT_X_MBLUTPREFAULT, the prefault round (module
/// documentation), read once.
fn prefault_on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_MBLUTPREFAULT"))
}

/// No NCBI counterpart (scheduling only): LOSAT_X_MBONCEBAR, the phases of a fill on the pool as
/// one broadcast (module documentation, "One broadcast"), read once.
pub(super) fn bar_on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_MBONCEBAR"))
}

/// No NCBI counterpart: with LOSAT_TIMING, when a read-once fill of the search ran, the `[TIMING]
/// x_mb_lookup_once` line (module documentation), printed at exit after `x_mb_lookup_par`'s lines.
/// It prints counters and changes no value NCBI computes.
pub(super) fn print_timing() {
    let load = |c: &AtomicU64| c.load(Ordering::Relaxed);
    if !timing_on() || load(&FILLS) == 0 {
        return;
    }
    let s = |c: &AtomicU64| load(c) as f64 / 1e9;
    let mut line = format!(
        "[TIMING] x_mb_lookup_once: fills={} chunks={}",
        load(&FILLS),
        load(&CHUNKS)
    );
    for (name, t) in PHASE_NAMES.iter().zip(&PHASE_TIMES) {
        line.push_str(&format!(
            " {name}_wall={:.4}s {name}_max={:.4}s {name}_sum={:.4}s {name}_late={:.4}s",
            s(&t.wall),
            s(&t.max),
            s(&t.sum),
            s(&t.late)
        ));
    }
    line.push_str(&format!(
        " arena={:.1}MiB prefault_rounds={} prefault_touches={} prefault_advised={}",
        load(&ARENA_PEAK_BYTES) as f64 / 1048576.0,
        load(&PREFAULT_ROUNDS),
        load(&PREFAULT_TOUCHES),
        load(&PREFAULT_ADVISED)
    ));
    crate::report::ostream::diag_line!("{line}");
}

/// No NCBI counterpart (scheduling only): one unmasked range of one query that the loop of
/// `build_mb_lookup` reads, and the offset of its first position in the stream of all positions the
/// loop reads, in reading order.
struct Segment<'a> {
    seq: &'a [u8],
    start: usize,
    end: usize,
    query_offset: usize,
    stream: usize,
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:1019-1022
/// The ranges the loop of `build_mb_lookup` reads, in its order (the same `build_unmasked_ranges`
/// per query; the queries shorter than `lut_word_length` and the ranges shorter than `word_length`
/// skipped as there), and the number of positions it reads. In debug builds it checks the premise
/// of phase C that each query offset belongs to one word (`distinct_query_offsets`).
fn segments<'a>(words: &Words<'a>) -> (Vec<Segment<'a>>, usize) {
    debug_assert!(
        distinct_query_offsets(words),
        "the query intervals [offset, offset + length) of a megablast table overlap"
    );
    let mut segments = Vec::new();
    let mut stream = 0usize;
    for (q_idx, seq) in words.queries_blastna.iter().enumerate() {
        let seq: &'a [u8] = seq;
        if seq.len() < words.lut_word_length {
            continue;
        }
        let masks = words
            .query_masks
            .get(q_idx)
            .map(|v| v.as_slice())
            .unwrap_or(&[]);
        let query_offset = words.query_offsets[q_idx].max(0) as usize;
        for (start, end) in build_unmasked_ranges(seq.len(), masks) {
            let range_len = end.saturating_sub(start);
            if words.word_length > range_len || range_len == 0 {
                continue;
            }
            segments.push(Segment {
                seq,
                start,
                end,
                query_offset,
                stream,
            });
            stream += range_len;
        }
    }
    (segments, stream)
}

/// No NCBI counterpart (debug builds only): whether the intervals `[offset, offset + length)` of
/// the queries that the loop reads (those of `lut_word_length` letters or more) are disjoint. The
/// words of a query have the 1-based offsets
/// `offset + 1 ..= offset + length - lut_word_length + 1`, inside that interval, so disjoint
/// intervals give every word its own offset and every `next_pos` element one writer in phase C.
/// The callers place the queries one after another with a separator (`offset + length + 1`),
/// which is disjoint.
fn distinct_query_offsets(words: &Words<'_>) -> bool {
    let mut spans: Vec<(usize, usize)> = words
        .queries_blastna
        .iter()
        .zip(words.query_offsets)
        .filter(|(seq, _)| seq.len() >= words.lut_word_length)
        .map(|(seq, &offset)| (offset.max(0) as usize, seq.len()))
        .collect();
    spans.sort_unstable();
    spans.windows(2).all(|w| w[0].0 + w[0].1 <= w[1].0)
}

/// No NCBI counterpart (scheduling only): a word in the arena: its 1-based query offset `index`
/// and, until phase B updates it, its cell; after that, the cell's head before the word's update,
/// the value of `next_pos[index]`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(C)]
struct Entry {
    index: u32,
    value: u32,
}

const ENTRY_BYTES: usize = std::mem::size_of::<Entry>();
const LINE_BYTES: usize = std::mem::size_of::<Line>();
const _: () = assert!(ENTRY_BYTES == 8 && LINE_BYTES.is_multiple_of(ENTRY_BYTES));
/// Entries per 64-byte line.
const LINE_ENTRIES: usize = LINE_BYTES / ENTRY_BYTES;
/// Row values (u32) per 64-byte line.
const LINE_WORDS: usize = LINE_BYTES / std::mem::size_of::<u32>();

/// No NCBI counterpart (scheduling only): the layout of one fill's arena, in 64-byte lines: P
/// reader regions of `region_lines` lines (scratch, then sorted, `half` entries each), then P rows
/// of `row_lines` lines (the bounds of a reader's sub-ranges: P + 1 values).
#[derive(Clone, Copy, Debug)]
struct Shape {
    parts: usize,
    half: usize,
    region_lines: usize,
    row_lines: usize,
}

impl Shape {
    /// The layout for chunks of `chunk` positions and `parts` readers: a reader's span has at most
    /// `ceil(chunk / parts)` positions, so at most that many words.
    fn new(chunk: usize, parts: usize) -> Self {
        let half = chunk.div_ceil(parts).div_ceil(LINE_ENTRIES) * LINE_ENTRIES;
        Self {
            parts,
            half,
            region_lines: 2 * half / LINE_ENTRIES,
            row_lines: (parts + 1).div_ceil(LINE_WORDS),
        }
    }

    /// The lines of the arena.
    fn lines(&self) -> usize {
        self.parts * (self.region_lines + self.row_lines)
    }
}

/// No NCBI counterpart (scheduling only): the arena of one fill, shared by the jobs of a phase,
/// each of which uses only its own parts: phase A's job `a` reader `a`'s region and row, phase
/// B's job `o` the sub-ranges `(*, o)` (and reads every row), phase C's job `a` reader `a`'s
/// region (and row); the phases are separated by joins (or the broadcast's barrier).
#[derive(Clone, Copy)]
struct SharedArena {
    base: *mut Line,
    shape: Shape,
}

// SAFETY: the jobs of a phase use disjoint parts of the arena (see `SharedArena`), the phases are
// separated by joins (or the broadcast's barrier), and the arena outlives the phases.
unsafe impl Send for SharedArena {}
// SAFETY: as above.
unsafe impl Sync for SharedArena {}

impl SharedArena {
    /// Reader `a`'s scratch region (`shape.half` entries). Nothing is dereferenced here.
    #[inline(always)]
    fn scratch(self, a: usize) -> *mut Entry {
        debug_assert!(a < self.shape.parts);
        self.base.wrapping_add(a * self.shape.region_lines) as *mut Entry
    }

    /// Reader `a`'s sorted region (`shape.half` entries).
    #[inline(always)]
    fn sorted(self, a: usize) -> *mut Entry {
        self.scratch(a).wrapping_add(self.shape.half)
    }

    /// Reader `a`'s row: the start of each owner's sub-range, then the number of words.
    #[inline(always)]
    fn row(self, a: usize) -> *mut u32 {
        debug_assert!(a < self.shape.parts);
        self.base
            .wrapping_add(self.shape.parts * self.shape.region_lines + a * self.shape.row_lines)
            as *mut u32
    }
}

/// No NCBI counterpart (scheduling only): one owner's private copies of `helper_array` and
/// `pv_array`, zeroed by the owner in its first phase-B job.
struct OwnerCopies<'c> {
    unready: Option<Unready<'c>>,
    private: Option<Private<'c>>,
}

impl<'c> OwnerCopies<'c> {
    /// The copies, zeroed (on the calling thread) the first time.
    fn private(&mut self) -> &mut Private<'c> {
        let unready = &mut self.unready;
        self.private
            .get_or_insert_with(|| unready.take().expect("every owner has its copies").zeroed())
    }
}

/// No NCBI counterpart (scheduling only): one value per job, used only by that job.
struct Slots<T>(Vec<UnsafeCell<T>>);

// SAFETY: job `i` of a phase uses only slot `i` (`Slots::at`), and the phases are separated by
// joins (or the broadcast's barrier).
unsafe impl<T: Send> Sync for Slots<T> {}

impl<T> Slots<T> {
    /// SAFETY: no other job of the current phase uses slot `i`.
    #[allow(clippy::mut_from_ref)]
    #[inline(always)]
    unsafe fn at(&self, i: usize) -> &mut T {
        // SAFETY: the caller's guarantee.
        unsafe { &mut *self.0[i].get() }
    }
}

/// No NCBI counterpart (scheduling only, tests only): what the fill checked on its way.
#[cfg(test)]
#[derive(Default)]
struct Checks {
    owners_with_values: std::sync::atomic::AtomicUsize,
    subranges: std::sync::atomic::AtomicUsize,
    subranges_in_order: std::sync::atomic::AtomicUsize,
}

/// No NCBI counterpart (scheduling only): the prefault round's state of one fill (module
/// documentation): the page offset (`page_offset`) of `hashtable`, the readers' marks of the
/// pages of their words' cells (one row per reader; no rows without the round), and each job's
/// count of the zeros it wrote (in tests also its log of them).
#[derive(Clone, Copy)]
struct Faults<'a> {
    offset: usize,
    marks: SharedBits,
    touched: &'a Slots<(usize, TouchLog)>,
}

/// No NCBI counterpart (scheduling only): the plan and the shared state of one fill.
struct Fill<'a, 'w, 'c> {
    words: &'a Words<'w>,
    /// The database word counts of `limit_lookup` (`read::<_, _, true>` leaves out the words the
    /// loop leaves out), or none.
    counts: Option<WordCounts<'a>>,
    segments: &'a [Segment<'w>],
    owner: &'a [u8],
    block_shift: usize,
    parts: usize,
    tables: SharedTables,
    arena: SharedArena,
    copies: &'a Slots<OwnerCopies<'c>>,
    faults: Faults<'a>,
    #[cfg(test)]
    checks: &'a Checks,
}

impl Fill<'_, '_, '_> {
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:1032-1045
    /// Phase A, reader `a`: the words that end at the stream positions `[s0, s1)`
    /// (`Fill::for_each_word`), into its scratch region in reading order, then copied stably into
    /// its sorted region grouped by the owner of the cell; its row gets the start of each owner's
    /// sub-range and the number of words. With `MARK` (the first chunk, when the prefault round
    /// runs) it also marks in its own bits (`Faults::marks`), after clearing them, the page of
    /// `hashtable` of each word's cell (`Fill::mark_cell`); the later chunks' pages are marked by
    /// `Fill::mark` before the first phase B, and their phase A runs without the marking code. `H24`
    /// (LOSAT_X_MB24, with `MARK`): the cells are 3-byte elements, and the pages marked those of the
    /// words that hold the first and the last byte of the cell's element. `COUNTS` (a table with
    /// the database word counts of `limit_lookup`, `Fill::counts`): a word whose count reaches the
    /// limit is left out before it is written or marked, as the loop leaves it out (it adds no hit
    /// for it, blast_nalookup.c:1047-1059), so it gets no entry, no cell update and no link.
    ///
    /// SAFETY: `a < parts`, no other job of the phase uses reader `a`'s region, row or marks, and
    /// the span has at most `shape.half` positions (`s1 - s0 <= half`): each caller's `span` cuts a
    /// chunk of `L <= chunk.min(total)` positions into `parts` spans of at most `ceil(L / parts)`
    /// positions (`floor(L(a+1)/P) - floor(La/P) <= ceil(L/P)`), and the `half` of
    /// `Shape::new(chunk.min(total), parts)` is `ceil(chunk.min(total) / parts)` rounded up.
    unsafe fn read<const MARK: bool, const H24: bool, const COUNTS: bool>(
        &self,
        a: usize,
        s0: usize,
        s1: usize,
    ) {
        if MARK {
            // SAFETY: reader `a`'s marks are this job's.
            unsafe { self.faults.marks.clear(a) };
        }
        let scratch = self.arena.scratch(a);
        let mut counts = [0u32; 256];
        let mut n = 0usize;
        self.for_each_word::<COUNTS>(s0, s1, |cell, q_off_1| {
            debug_assert!(n < self.arena.shape.half);
            // SAFETY: `n < half`, the entries of reader `a`'s scratch region: a word is written
            // only at a stream position of `[s0, s1)` (the segments' stream ranges follow each
            // other without overlap, `segments`), one at most per position, and `s1 - s0 <= half`
            // (this function's contract).
            unsafe {
                scratch.add(n).write(Entry {
                    index: q_off_1,
                    value: cell as u32,
                })
            };
            n += 1;
            counts[self.owner[cell >> self.block_shift] as usize] += 1;
            if MARK {
                // SAFETY: reader `a`'s bits; `cell` < the table's cells.
                unsafe { self.mark_cell::<H24>(a, cell) };
            }
        });
        let row = self.arena.row(a);
        let mut at = [0u32; 256];
        let mut sum = 0u32;
        for o in 0..self.parts {
            at[o] = sum;
            // SAFETY: reader `a`'s row has `parts + 1` values.
            unsafe { row.add(o).write(sum) };
            sum += counts[o];
        }
        // SAFETY: as above.
        unsafe { row.add(self.parts).write(sum) };
        // SAFETY: the first `n` entries of the scratch region were written above.
        let read = unsafe { std::slice::from_raw_parts(scratch, n) };
        let sorted = self.arena.sorted(a);
        for e in read {
            let o = self.owner[(e.value as usize) >> self.block_shift] as usize;
            // SAFETY: `at[o]` < the end of owner `o`'s sub-range <= `n` <= `half`.
            unsafe { sorted.add(at[o] as usize).write(*e) };
            at[o] += 1;
        }
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:1032-1045
    /// The words that end at the stream positions `[s0, s1)`, in reading order, read with the
    /// statements of `build_mb_lookup`'s loop (the same resets, k-mer and offsets): `f(cell,
    /// q_off_1)` for each, with its cell and its 1-based query offset. A range is entered up to
    /// `lut_word_length - 1` positions before `s0` (not before its start), so that the k-mer and the
    /// words (`x_range_words`) at the positions from `s0` on are the loop's. `COUNTS`
    /// (`Fill::counts`): a word whose database count reaches the limit is left out, as the loop
    /// leaves it out. (`Fill::read`, `Fill::mark`.)
    #[inline(always)]
    fn for_each_word<const COUNTS: bool>(
        &self,
        s0: usize,
        s1: usize,
        mut f: impl FnMut(usize, u32),
    ) {
        let words = self.words;
        let word_counts = if COUNTS { self.counts } else { None };
        let lut_word_length = words.lut_word_length;
        let mut g = self
            .segments
            .partition_point(|seg| seg.stream + (seg.end - seg.start) <= s0);
        while s0 < s1 && g < self.segments.len() && self.segments[g].stream < s1 {
            let seg = &self.segments[g];
            let len = seg.end - seg.start;
            let first_pos = seg.start + (s0.max(seg.stream) - seg.stream);
            let end_pos = seg.start + (s1.min(seg.stream + len) - seg.stream);
            let warm_start = seg.start.max(first_pos.saturating_sub(lut_word_length - 1));
            x_range_words(
                &seg.seq[warm_start..end_pos],
                lut_word_length,
                words.kmer_mask,
                || {},
                |current_kmer, i| {
                    let pos = warm_start + i;
                    // A word ends `lut_word_length - 1` letters or more after `warm_start`, so at
                    // or after `first_pos` (`warm_start` is at most that many letters before it).
                    debug_assert!(pos >= first_pos);
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:1047-1059
                    if word_counts.is_some_and(|counts| counts.skips(current_kmer)) {
                        return;
                    }
                    let q_off_1 = (seg.query_offset + (pos + 1 - lut_word_length) + 1) as u32;
                    f(current_kmer as usize, q_off_1);
                },
            );
            g += 1;
        }
    }

    /// No NCBI counterpart (scheduling only): marks in reader `a`'s bits (`Faults::marks`) the page
    /// of `hashtable` that holds cell `cell`; `H24` (LOSAT_X_MB24): the pages of the words that hold
    /// the first and the last byte of the cell's 3-byte element (both lie in its words).
    ///
    /// SAFETY: no other job uses reader `a`'s bits; `cell` < the table's cells, so the pages are
    /// `hashtable`'s.
    #[inline(always)]
    unsafe fn mark_cell<const H24: bool>(&self, a: usize, cell: usize) {
        let (marks, cells) = (self.faults.marks, self.faults.offset);
        // SAFETY: the caller's.
        unsafe {
            if H24 {
                marks.mark(a, (cells + ((3 * cell) >> 2)) >> PAGE_ELEMS_SHIFT);
                marks.mark(a, (cells + ((3 * cell + 2) >> 2)) >> PAGE_ELEMS_SHIFT);
            } else {
                marks.mark(a, (cells + cell) >> PAGE_ELEMS_SHIFT);
            }
        }
    }

    /// No NCBI counterpart (scheduling only): the marking of a later chunk before the first phase B
    /// (module documentation, the prefault round), reader `a`: marks in its own bits, after those
    /// of the chunks before (they are not cleared), the page of `hashtable` of the cell of each word
    /// that ends at the stream positions `[s0, s1)`, as `read::<true, H24, COUNTS>` marks them
    /// (`Fill::for_each_word`, `Fill::mark_cell`), and writes nothing else.
    ///
    /// SAFETY: `a < parts`, and no other job of the phase uses reader `a`'s marks.
    unsafe fn mark<const H24: bool, const COUNTS: bool>(&self, a: usize, s0: usize, s1: usize) {
        self.for_each_word::<COUNTS>(s0, s1, |cell, _| {
            // SAFETY: the caller's; `cell` < the table's cells.
            unsafe { self.mark_cell::<H24>(a, cell) }
        });
    }

    /// The prefault round (module documentation; before the first phase B, after the marks and the
    /// advice of the regions marked below half, `fill_chunked`), toucher `j`: writes 0 to the
    /// middle element of each page of `hashtable` set in `marked` (the OR of the readers' marks,
    /// or for a table that a later build may take the marks `later_pages` keeps) that lies in a
    /// block of owner `j`, so that phase B
    /// finds the page mapped. A marked page holds the cell of a word of the fill, which phase B
    /// writes; no phase B has run, so the element holds the 0 it was allocated with, and each page
    /// has one toucher: the round writes 0 over 0 and changes no value (no NCBI counterpart;
    /// scheduling only).
    /// `H24` (LOSAT_X_MB24): `hashtable` holds 3-byte cells in its words, and the middle word goes
    /// to the owner of the cell of its first byte (the jobs of the round write different words, so
    /// a word that holds bytes of two owners' cells is still written by one job only).
    ///
    /// SAFETY: no other job of the phase uses slot `j` of `Faults::touched`; the round runs before
    /// the first phase B, on a table allocated zeroed; `marked` holds marked pages of `hashtable`
    /// only.
    unsafe fn prefault<const H24: bool>(&self, j: usize, marked: &[u64]) {
        let (offset, len) = (self.faults.offset, self.tables.hashtable.len);
        // SAFETY: slot `j` is this job's.
        let (touches, log) = unsafe { self.faults.touched.at(j) };
        for (w, &bits) in marked.iter().enumerate() {
            let mut bits = bits;
            while bits != 0 {
                let page = (w << 6) | bits.trailing_zeros() as usize;
                bits &= bits - 1;
                let m = middle(offset, len, page);
                let cell = if H24 {
                    (4 * m / 3).min((self.owner.len() << self.block_shift) - 1)
                } else {
                    m
                };
                if self.owner[cell >> self.block_shift] as usize == j {
                    // SAFETY: as above: element `m` of a page of this job, before the first phase B.
                    unsafe { touch(self.tables.hashtable, m, HASHTABLE, log) };
                    *touches += 1;
                }
            }
        }
    }

    /// Phase B, owner `o`: the updates of the words of its cells, reader by reader, each sub-range
    /// in reading order (both reversed for `ascending_cells`), counting into its own copies; each
    /// entry keeps the cell's head before the update. `H24` (LOSAT_X_MB24): on 3-byte cells.
    ///
    /// SAFETY: no other job of the phase uses the sub-ranges `(*, o)`, the cells of `o`'s blocks or
    /// `o`'s copies.
    unsafe fn update<const H24: bool>(&self, o: usize) {
        // SAFETY: slot `o` is this job's.
        let x = unsafe { self.copies.at(o) }.private();
        let ascending = self.words.ascending_cells;
        for k in 0..self.parts {
            let a = if ascending { self.parts - 1 - k } else { k };
            let row = self.arena.row(a);
            // SAFETY: reader `a` wrote its row in phase A (before the join or barrier); nothing writes it now.
            let (lo, hi) = unsafe { (row.add(o).read() as usize, row.add(o + 1).read() as usize) };
            // SAFETY: sub-range `(a, o)` was written in phase A and is this job's alone.
            let entries =
                unsafe { std::slice::from_raw_parts_mut(self.arena.sorted(a).add(lo), hi - lo) };
            #[cfg(test)]
            if !entries.is_empty() {
                self.checks.subranges.fetch_add(1, Ordering::Relaxed);
                if entries.windows(2).all(|w| w[0].index < w[1].index) {
                    self.checks
                        .subranges_in_order
                        .fetch_add(1, Ordering::Relaxed);
                }
            }
            // SAFETY: the cells of the entries lie in `o`'s blocks; `x` is `o`'s.
            unsafe {
                if ascending {
                    update_backward::<H24>(self.tables, x, entries);
                } else {
                    update_forward::<H24>(self.tables, x, entries);
                }
            }
        }
    }

    /// Phase C, reader `a`: `next_pos[index]` of the words it read, from their kept heads. `H24`
    /// (LOSAT_X_MB24): as 3-byte elements, each written as exactly its 3 bytes (the next element may
    /// be another reader's, or written already).
    ///
    /// SAFETY: no other job of the phase uses reader `a`'s region; the indices are the words' own.
    unsafe fn link<const H24: bool>(&self, a: usize) {
        // SAFETY: reader `a` wrote its row in phase A.
        let n = unsafe { self.arena.row(a).add(self.parts).read() } as usize;
        // SAFETY: the first `n` entries of the sorted region were written in phase A.
        let entries = unsafe { std::slice::from_raw_parts(self.arena.sorted(a), n) };
        for e in entries {
            // SAFETY: each index is written once, by the reader of its word.
            unsafe {
                if H24 {
                    let next_pos = self.tables.next_pos;
                    debug_assert!(3 * e.index as usize + 3 <= 4 * next_pos.len);
                    super::x_mb_narrow::store_exact(next_pos.ptr, e.index as usize, e.value);
                } else {
                    self.tables.next_pos.set(e.index as usize, e.value)
                }
            };
        }
    }

    /// `link` for a table of 3-byte cells (`h24`, LOSAT_X_MB24) or not.
    ///
    /// SAFETY: as `link`'s.
    #[inline(always)]
    unsafe fn link_any(&self, h24: bool, a: usize) {
        // SAFETY: the caller's.
        unsafe {
            if h24 {
                self.link::<true>(a)
            } else {
                self.link::<false>(a)
            }
        }
    }

    /// `read` with the marks (`mark`, the first chunk when the prefault round runs) or not, for a
    /// table of 3-byte cells (`h24`, LOSAT_X_MB24) or not, with the database word counts
    /// (`Fill::counts`) where the fill has them.
    ///
    /// SAFETY: as `read`'s.
    #[inline(always)]
    unsafe fn read_any(&self, mark: bool, h24: bool, a: usize, s0: usize, s1: usize) {
        // SAFETY: the caller's.
        unsafe {
            match (mark, h24, self.counts.is_some()) {
                (true, true, false) => self.read::<true, true, false>(a, s0, s1),
                (true, false, false) => self.read::<true, false, false>(a, s0, s1),
                // (the words are read alike; only the marks depend on the cells' width)
                (false, _, false) => self.read::<false, false, false>(a, s0, s1),
                (true, true, true) => self.read::<true, true, true>(a, s0, s1),
                (true, false, true) => self.read::<true, false, true>(a, s0, s1),
                (false, _, true) => self.read::<false, false, true>(a, s0, s1),
            }
        }
    }

    /// `mark` for a table of 3-byte cells (`h24`, LOSAT_X_MB24) or not, with the database word
    /// counts (`Fill::counts`) where the fill has them.
    ///
    /// SAFETY: as `mark`'s.
    #[inline(always)]
    unsafe fn mark_any(&self, h24: bool, a: usize, s0: usize, s1: usize) {
        // SAFETY: the caller's.
        unsafe {
            match (h24, self.counts.is_some()) {
                (true, false) => self.mark::<true, false>(a, s0, s1),
                (false, false) => self.mark::<false, false>(a, s0, s1),
                (true, true) => self.mark::<true, true>(a, s0, s1),
                (false, true) => self.mark::<false, true>(a, s0, s1),
            }
        }
    }

    /// `prefault` for a table of 3-byte cells (`h24`, LOSAT_X_MB24) or not.
    ///
    /// SAFETY: as `prefault`'s.
    #[inline(always)]
    unsafe fn prefault_any(&self, h24: bool, j: usize, marked: &[u64]) {
        // SAFETY: the caller's.
        unsafe {
            if h24 {
                self.prefault::<true>(j, marked)
            } else {
                self.prefault::<false>(j, marked)
            }
        }
    }

    /// `update` for a table of 3-byte cells (`h24`, LOSAT_X_MB24) or not.
    ///
    /// SAFETY: as `update`'s.
    #[inline(always)]
    unsafe fn update_any(&self, h24: bool, o: usize) {
        // SAFETY: the caller's.
        unsafe {
            if h24 {
                self.update::<true>(o)
            } else {
                self.update::<false>(o)
            }
        }
    }

    /// Between two phases: the OR of the readers' marks (`Faults::marks`) for the words `w0 .. w1`
    /// of `marked`, each the OR of word `w` of every reader's row.
    ///
    /// SAFETY: no job writes the marks; no other job writes `marked[w0 .. w1]`, which lies in it.
    #[inline(always)]
    unsafe fn or_marks(&self, marked: Shared<u64>, w0: usize, w1: usize) {
        for w in w0..w1 {
            // SAFETY: no job writes the marks; `w` < the rows' stride.
            let bits =
                (0..self.parts).fold(0, |bits, r| bits | unsafe { self.faults.marks.word(r, w) });
            // SAFETY: the caller's.
            unsafe { marked.set(w, bits) };
        }
    }

    /// After the last phase B, owner `o`: its copies added into `helper_array` and ORed into
    /// `pv_array` for its own blocks (`x_mb_lookup_par::flush_private`).
    ///
    /// SAFETY: no other job of the phase uses `o`'s copies or the counters and presence-vector
    /// words of `o`'s blocks.
    unsafe fn flush(&self, o: usize) {
        // SAFETY: slot `o` is this job's.
        let slot = unsafe { self.copies.at(o) };
        if let Some(x) = slot.private.as_ref() {
            #[cfg(test)]
            if x.has_values() {
                self.checks
                    .owners_with_values
                    .fetch_add(1, Ordering::Relaxed);
            }
            flush_private(o as u8, self.owner, self.block_shift, self.tables, x);
        }
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:1081-1091
/// The update of one word, as in the loop of `build_mb_lookup`, with the counter and the presence
/// bit in the owner's private copies; `next_pos[index]` is written in phase C from the head kept in
/// the entry. `H24` (LOSAT_X_MB24): on a 3-byte cell, read and written as exactly its 3 bytes (the
/// next cell may be another owner's).
///
/// SAFETY: the cell lies in a block of the calling owner, and `x` is its copies.
#[inline(always)]
unsafe fn update_one<const H24: bool>(t: SharedTables, x: &mut Private<'_>, e: &mut Entry) {
    let cell = e.value as usize;
    // SAFETY: the caller's guarantee (the cell < the table size: a masked k-mer).
    unsafe {
        let head = if H24 {
            debug_assert!(3 * cell + 3 <= 4 * t.hashtable.len);
            super::x_mb_narrow::load_exact(t.hashtable.ptr, cell)
        } else {
            t.hashtable.get(cell)
        };
        if head == 0 {
            let w = cell >> t.pv_array_bts;
            if w < t.pv_array.len {
                *x.pv.slot(w) |= (1 as PvArrayType) << (cell & PV_ARRAY_MASK);
            }
        } else {
            let c = x.counters.slot(cell >> K_COMPRESSION_FACTOR_SHIFT);
            *c = c.saturating_add(1);
        }
        if H24 {
            super::x_mb_narrow::store_exact(t.hashtable.ptr, cell, e.index);
        } else {
            t.hashtable.set(cell, e.index);
        }
        e.value = head;
    }
}

/// The updates of a sub-range's entries in order (phase B of a descending table).
///
/// SAFETY: as `update_one`, for every entry.
#[inline]
unsafe fn update_forward<const H24: bool>(
    t: SharedTables,
    x: &mut Private<'_>,
    entries: &mut [Entry],
) {
    for j in 0..entries.len() {
        #[cfg(target_arch = "x86_64")]
        if let Some(ahead) = entries.get(j + X_AHEAD) {
            prefetch::<H24>(t.hashtable, ahead.value as usize);
        }
        // SAFETY: the caller's guarantee.
        unsafe { update_one::<H24>(t, x, &mut entries[j]) };
    }
}

/// The updates of a sub-range's entries back to front (phase B of `ascending_cells`).
///
/// SAFETY: as `update_one`, for every entry.
#[inline]
unsafe fn update_backward<const H24: bool>(
    t: SharedTables,
    x: &mut Private<'_>,
    entries: &mut [Entry],
) {
    for j in (0..entries.len()).rev() {
        #[cfg(target_arch = "x86_64")]
        if j >= X_AHEAD {
            prefetch::<H24>(t.hashtable, entries[j - X_AHEAD].value as usize);
        }
        // SAFETY: the caller's guarantee.
        unsafe { update_one::<H24>(t, x, &mut entries[j]) };
    }
}

/// A prefetch of cell `cell` of `hashtable` (x86_64); `H24`: of its 3-byte element.
#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn prefetch<const H24: bool>(hashtable: Shared<u32>, cell: usize) {
    debug_assert!(H24 || cell < hashtable.len);
    // SAFETY: a cell index < the table size; a prefetch does not fault.
    unsafe {
        core::arch::x86_64::_mm_prefetch(
            if H24 {
                super::x_mb_narrow::at(hashtable.ptr, cell)
            } else {
                hashtable.ptr.add(cell) as *const i8
            },
            core::arch::x86_64::_MM_HINT_T0,
        );
    }
}

/// No NCBI counterpart (scheduling only): `job(0)`, ..., `job(parts - 1)`, on the pool of the
/// calling worker (`in_pool`) or one after another; returns when all have returned. The jobs never
/// wait for anything. (A copy of LOSAT_X_DISCLUTPAR's `run_jobs` in `x_disc_lookup_par.rs`, kept
/// here until that module's functions are shared.)
fn run_jobs<F: Fn(usize) + Sync>(parts: usize, in_pool: bool, job: F) {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if in_pool && parts > 1 {
        // The scope runs on the pool of the calling worker; outside a pool it would start
        // rayon's global pool, which `x_mb_lookup_par::parts` never asks for.
        debug_assert!(rayon::current_thread_index().is_some());
        let job = &job;
        rayon::scope(|scope| {
            for i in 1..parts {
                scope.spawn(move |_| job(i));
            }
            job(0);
        });
        return;
    }
    let _ = in_pool;
    for i in 0..parts {
        job(i);
    }
}

/// No NCBI counterpart (LOSAT_TIMING only): when each job of the current phase started and ended,
/// in ns after the phase began (a copy of LOSAT_X_DISCLUTPAR's `JobClock`).
struct JobClock {
    begun: std::time::Instant,
    start: Vec<AtomicU64>,
    end: Vec<AtomicU64>,
}

impl JobClock {
    fn new(parts: usize) -> Self {
        Self {
            begun: std::time::Instant::now(),
            start: (0..parts).map(|_| AtomicU64::new(0)).collect(),
            end: (0..parts).map(|_| AtomicU64::new(0)).collect(),
        }
    }
}

/// No NCBI counterpart (scheduling only): one phase, `run_jobs`; with a clock (LOSAT_TIMING, the
/// search's fills only) each job's start and end are taken and the phase's wall time, longest job,
/// summed job time and latest start are added to `PHASE_TIMES[phase]`. The jobs are the same
/// either way. (A copy of LOSAT_X_DISCLUTPAR's `run_phase`.)
fn run_phase<F: Fn(usize) + Sync>(
    clock: &mut Option<JobClock>,
    phase: usize,
    parts: usize,
    in_pool: bool,
    job: F,
) {
    let Some(clock) = clock.as_mut() else {
        run_jobs(parts, in_pool, job);
        return;
    };
    clock.begun = std::time::Instant::now();
    let c = &*clock;
    let ns = |at: std::time::Instant| at.saturating_duration_since(c.begun).as_nanos() as u64;
    run_jobs(parts, in_pool, |i| {
        let start = ns(std::time::Instant::now());
        job(i);
        let end = ns(std::time::Instant::now());
        c.start[i].store(start, Ordering::Relaxed);
        c.end[i].store(end, Ordering::Relaxed);
    });
    let wall = ns(std::time::Instant::now());
    add_phase(
        phase,
        wall,
        (0..parts).map(|i| {
            (
                c.start[i].load(Ordering::Relaxed),
                c.end[i].load(Ordering::Relaxed),
            )
        }),
    );
}

/// No NCBI counterpart (LOSAT_TIMING only): adds one phase's times to `PHASE_TIMES[phase]`:
/// `wall` (ns from the phase's start to its end), and from each job's start and end (ns after the
/// phase's start) the longest job, the jobs' summed time and the latest start.
fn add_phase(phase: usize, wall: u64, jobs: impl Iterator<Item = (u64, u64)>) {
    let (mut max, mut sum, mut late) = (0u64, 0u64, 0u64);
    for (start, end) in jobs {
        let took = end.saturating_sub(start);
        max = max.max(took);
        sum += took;
        late = late.max(start);
    }
    let t = &PHASE_TIMES[phase];
    t.wall.fetch_add(wall, Ordering::Relaxed);
    t.max.fetch_add(max, Ordering::Relaxed);
    t.sum.fetch_add(sum, Ordering::Relaxed);
    t.late.fetch_add(late, Ordering::Relaxed);
}

/// No NCBI counterpart (LOSAT_TIMING only): the phases of a fill run as one broadcast
/// (LOSAT_X_MBONCEBAR), in their order (`phases[step]`, an index of `PHASE_TIMES`), and when each
/// job started and ended each of them, in ns after the broadcast began.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct StepClock {
    begun: std::time::Instant,
    parts: usize,
    phases: Vec<usize>,
    ns: Vec<AtomicU64>,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl StepClock {
    fn new(parts: usize, phases: Vec<usize>) -> Self {
        Self {
            begun: std::time::Instant::now(),
            parts,
            ns: (0..2 * parts * phases.len())
                .map(|_| AtomicU64::new(0))
                .collect(),
            phases,
        }
    }

    /// Job `i`'s part of phase `step`: `run`, with its start and end kept.
    fn time(&self, step: usize, i: usize, run: impl FnOnce()) {
        let ns = || {
            std::time::Instant::now()
                .saturating_duration_since(self.begun)
                .as_nanos() as u64
        };
        let start = ns();
        run();
        let end = ns();
        let at = 2 * (step * self.parts + i);
        self.ns[at].store(start, Ordering::Relaxed);
        self.ns[at + 1].store(end, Ordering::Relaxed);
    }

    /// After the broadcast: each phase's times into `PHASE_TIMES` (`add_phase`). A phase starts
    /// when the one before it ended (the barrier between them opens when its last job arrives,
    /// right after that job's end), the first when the broadcast began; so a phase's latest start
    /// is the latest job's start after that barrier (the prefault round's step begins with the OR
    /// of the marks, so the ORs, the marking, the advice and the barriers between them count in its
    /// jobs' times).
    fn add(&self) {
        let mut begun = 0u64;
        for (step, &phase) in self.phases.iter().enumerate() {
            let at = |i: usize, k: usize| {
                self.ns[2 * (step * self.parts + i) + k].load(Ordering::Relaxed)
            };
            let ended = (0..self.parts)
                .map(|i| at(i, 1))
                .max()
                .unwrap_or(begun)
                .max(begun);
            add_phase(
                phase,
                ended - begun,
                (0..self.parts).map(|i| {
                    (
                        at(i, 0).saturating_sub(begun),
                        at(i, 1).saturating_sub(begun),
                    )
                }),
            );
            begun = ended;
        }
    }
}

/// No NCBI counterpart (scheduling only): the words of a row of marks (one bit per page) that hold
/// the pages `p0 .. p1`, each with the mask of those pages' bits in it.
fn page_masks(p0: usize, p1: usize) -> impl Iterator<Item = (usize, u64)> {
    ((p0 >> 6)..p1.div_ceil(64)).map(move |w| {
        let from = if w == p0 >> 6 { !0u64 << (p0 & 63) } else { !0 };
        // (`p1` ends inside word `p1 >> 6` where the range holds that word)
        let to = if w == p1 >> 6 {
            !(!0u64 << (p1 & 63))
        } else {
            !0
        };
        (w, from & to)
    })
}

/// No NCBI counterpart (scheduling only): of the pages `p0 .. p1` of `hashtable` (its pages in one
/// region), how many are set in `marked`, and whether they are half of them or more: the prefault
/// round's one test of a region (`every_region_at_half`, `select_advice`, `later_pages`).
fn marked_share(marked: &[u64], p0: usize, p1: usize) -> (usize, bool) {
    let set: usize = page_masks(p0, p1)
        .map(|(w, mask)| (marked[w] & mask).count_ones() as usize)
        .sum();
    (set, set >= (p1 - p0) - set)
}

/// No NCBI counterpart (scheduling only): whether every region of `PREFAULT_RULE` that holds a page
/// of `hashtable` (`pages` pages, the first at the address's page `base`; the regions at its ends
/// too) has half of the table's pages in it or more set in `marked` (`marked_share`). Then no later
/// chunk changes what the prefault round does with a region: marks are only added, so a region at
/// the half stays there.
fn every_region_at_half(marked: &[u64], pages: usize, base: usize) -> bool {
    let mut all = true;
    each_region(pages, base, PREFAULT_RULE.region_shift, |p0, p1, _| {
        all = all && marked_share(marked, p0, p1).1;
    });
    all
}

/// No NCBI counterpart (scheduling only): whether a first chunk of `first` positions has at least
/// `PREFAULT_MIN_WORDS_PER_PAGE` positions per 4 KiB of a `hashtable` of `words` 4-byte words
/// (98,304 for 4^12 cells of 3 bytes, the first chunk of 3 workers, `chunk_positions`), counted on
/// the table's size, not on the pages it spans. Until #2290 the prefault round ran only then; now
/// it decides the regions below the half of a table that a later build may take (`later_pages`).
fn prefault_gate(first: usize, words: usize) -> bool {
    first > 0
        && first >= PREFAULT_MIN_WORDS_PER_PAGE.saturating_mul((words >> PAGE_ELEMS_SHIFT).max(1))
}

/// No NCBI counterpart (scheduling only; memory only): the pages the prefault round touches in a
/// fresh table that a later build of the loop may take (`Kept::Later`, never advised), one bit per
/// page as `marked`: of a region at the half (`marked_share`) all its marks; of a region below it
/// the marks of the first chunk (`first`) where `gate` (`prefault_gate`) holds, else none, so that
/// under transparent huge pages the round maps no region there that it did not map before #2290.
/// The table has `len` elements from page offset `offset`, its first page is the address's page
/// `base`.
fn later_pages(
    marked: &[u64],
    first: &[u64],
    gate: bool,
    offset: usize,
    len: usize,
    base: usize,
) -> Vec<u64> {
    let mut pages = marked.to_vec();
    each_region(
        pages_of(offset, len),
        base,
        PREFAULT_RULE.region_shift,
        |p0, p1, _| {
            if marked_share(marked, p0, p1).1 {
                return;
            }
            for (w, mask) in page_masks(p0, p1) {
                let kept = if gate { first[w] & mask } else { 0 };
                pages[w] = (pages[w] & !mask) | kept;
            }
        },
    );
    pages
}

/// No NCBI counterpart (scheduling only; memory only): the ranges the prefault round advises
/// (module documentation), from `marked`, the OR of the readers' marks (one bit per page of
/// `hashtable`, an array of `len` 4-byte elements from page offset `offset` whose first page is
/// the address's page `base`; the round touches every marked page, `Fill::prefault`), by region of
/// `PREFAULT_RULE` (`each_region`: by address, the regions at the table's ends too, each judged on
/// the table's own pages in it): the pages lying whole inside the table of each region of which
/// fewer than half of the table's pages are marked and at least one is (`w` marked of the table's
/// `n` pages in the region, `0 < w < n - w`; `marked_share`), as the start address and the bytes of
/// `x_advise_no_huge_pages`'s calls (`advise_partial`), in rising order, each run of adjacent such
/// regions one range. A region with half of its pages in the table marked or more is not advised
/// (the round's first write there may map its whole 2 MiB, which then holds no more pages the fill
/// does not write than pages it writes, and at an end of the table pages beyond it too), nor is
/// one with no marked page (the round does not touch it). Every advised region holds a page whole
/// inside the table: it holds three of the table's pages or more (`n > 2w > 0`), and of the
/// table's pages only its first and last can lie in part outside it.
fn select_advice(marked: &[u64], offset: usize, len: usize, base: usize) -> Vec<(usize, usize)> {
    // The pages that lie whole inside the table: from its first page where it starts on a page
    // boundary, else from its second, up to the last page that ends inside it.
    let whole = usize::from(offset != 0)..((offset + len) >> PAGE_ELEMS_SHIFT);
    let mut ranges: Vec<(usize, usize)> = Vec::new();
    each_region(
        pages_of(offset, len),
        base,
        PREFAULT_RULE.region_shift,
        |p0, p1, _| {
            // The round's one choice per region: one marked below half, with a mark, is advised;
            // one at half or more is not (under transparent huge pages the round's first write
            // there maps the whole 2 MiB, as the round's first form did).
            let (marks, half) = marked_share(marked, p0, p1);
            if marks == 0 || half {
                return;
            }
            let (q0, q1) = (p0.max(whole.start), p1.min(whole.end));
            debug_assert!(
                q0 < q1,
                "an advised region holds a page whole inside the table"
            );
            let (start, bytes) = ((base + q0) * PAGE_BYTES, (q1 - q0) * PAGE_BYTES);
            match ranges.last_mut() {
                Some(last) if last.0 + last.1 == start => last.1 += bytes,
                _ => ranges.push((start, bytes)),
            }
        },
    );
    ranges
}

/// No NCBI counterpart (memory only): whether the prefault round may advise a `hashtable` of
/// `words` 4-byte words: on 64-bit Linux with glibc, a block of at least `X_MAPPED_BYTES`, which
/// glibc maps whatever its dynamic mmap threshold, unless an arena has a free chunk that large
/// (every table of 4^12 cells, of 3 or 4 bytes). A smaller block (`x_is_mapped` asks for 1 MiB
/// only) can come from an arena's free space once a larger mapped block has been freed, and the
/// advice would stay on those pages after the table is freed.
fn advice_reaches(words: usize) -> bool {
    use crate::utils::x_mapped::{X_MAPPED_ALLOCATOR, X_MAPPED_BYTES};
    X_MAPPED_ALLOCATOR && words.saturating_mul(4) >= X_MAPPED_BYTES
}

/// No NCBI counterpart (scheduling only; memory only): the prefault round's advice (module
/// documentation): asks the system not to back the pages of each of `ranges` (`select_advice`:
/// a start address and bytes, whole pages of `hashtable`) with transparent huge pages
/// (`x_advise_no_huge_pages`; nothing is asked off Linux with glibc). Called between two phases,
/// while no job of the fill runs and before the round touches a page: the advice takes the
/// process's `mmap_lock` for writing. Returns the regions of `PREFAULT_RULE` the ranges lie in
/// (each region lies in one range at most): the regions advised, `prefault_advised=` of `[TIMING]
/// x_mb_lookup_once`.
fn advise_partial(hashtable: Shared<u32>, ranges: &[(usize, usize)]) -> usize {
    let ptr = hashtable.ptr.cast::<u8>().cast_const();
    let region = |address: usize| (address / PAGE_BYTES) >> PREFAULT_RULE.region_shift;
    let mut regions = 0;
    for &(start, bytes) in ranges {
        crate::utils::x_mapped::x_advise_no_huge_pages(ptr.with_addr(start), bytes);
        regions += region(start + bytes - 1) - region(start) + 1;
    }
    regions
}

/// No NCBI counterpart (scheduling only): what one fill did: its chunks, the lines of its arena,
/// its prefault rounds (0 or 1), the zeros they wrote and the 2 MiB regions they advised; in tests
/// also the owners whose copies
/// held a value before the flush, the non-empty sub-ranges phase B took and how many of them were
/// in increasing query offset (reading) order, the prefault round's writes (`Touch`), the ranges
/// it advised (`advised`: `select_advice`'s start addresses and bytes) and the chunks whose words
/// its marks took (`marked_chunks`: the first, then the later ones up to the one after which every
/// region was marked at half or more, or all of them; 0 without the round).
#[derive(Clone, Debug, Default)]
pub(super) struct OnceStats {
    pub(super) chunks: usize,
    pub(super) arena_lines: usize,
    pub(super) prefault_rounds: usize,
    pub(super) touches: usize,
    advised_regions: usize,
    #[cfg(test)]
    pub(super) owners_with_values: usize,
    #[cfg(test)]
    subranges: usize,
    #[cfg(test)]
    subranges_in_order: usize,
    #[cfg(test)]
    touch_log: TouchLog,
    #[cfg(test)]
    advised: Vec<(usize, usize)>,
    #[cfg(test)]
    marked_chunks: usize,
    /// The phases ran as one broadcast (LOSAT_X_MBONCEBAR), not as scopes or the loop.
    #[cfg(test)]
    broadcast: bool,
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:1032-1033,1081-1091
/// Fills the tables as the word loop of `build_mb_lookup` does (with its re-threading for
/// `ascending_cells`), each query position read once, with `parts` workers on the search pool (or
/// one after another, `in_pool == false`, where the unit tests run it without a pool); the module
/// documentation gives the phases and why every element of the four arrays is the loop's. `timed`:
/// a build of the search (LOSAT_TIMING's `[TIMING] x_mb_lookup_once` counts it). `hashtable`
/// must be zeroed (as `build_mb_lookup` allocates it, NCBI's `calloc`): the loop's
/// empty cells, and the premise of the prefault round (LOSAT_X_MBLUTPREFAULT), which LOSAT_X_REACH
/// counts on its own side where it wrote a page and on the other where it wrote none. `kept`: what
/// LOSAT_X_MBLUTKEEP does with the table (`Kept`). `counts`: the database word counts of
/// `limit_lookup`, whose words over the limit the readers leave out as the loop does
/// (`Fill::read`).
pub(super) fn fill(
    parts: usize,
    words: &Words<'_>,
    counts: Option<WordCounts<'_>>,
    tables: Tables<'_>,
    in_pool: bool,
    timed: bool,
    kept: Kept,
) -> OnceStats {
    if kept == Kept::Resident && prefault_on() {
        crate::utils::xreach::x_reach!("LOSAT_X_MBLUTPREFAULT", false);
    }
    fill_chunked(
        parts,
        words,
        counts,
        tables,
        in_pool,
        timed,
        chunk_positions(parts),
        prefault_on() && kept != Kept::Resident,
        kept == Kept::Later,
        bar_on(),
    )
}

/// No NCBI counterpart: what LOSAT_X_MBLUTKEEP does with the table a build fills (`fill`), which
/// decides the prefault round (LOSAT_X_MBLUTPREFAULT; `x_mb_lut_keep.rs`, "The prefault round").
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Kept {
    /// A fresh table that no later build of the batch loop may take (no keep, or the loop's last
    /// build): the round with the advice of the regions marked below half (`select_advice`).
    No,
    /// A fresh table that the keep may give a later build of the loop (any build of the loop but
    /// its last), which zeroes every cell of its table and so, with no fewer cells, makes it
    /// resident whole: the round without the advice (a region it would advise stays mergeable into
    /// huge pages, as without the round), which touches in a region marked below half only what the
    /// round touched there before #2290 (`later_pages`; the module documentation, EXPERIMENT
    /// (LOSAT_X_MBLUTPREFAULT)).
    Later,
    /// A table kept by LOSAT_X_MBLUTKEEP and zeroed, whose pages are mapped: no round.
    Resident,
}

/// `fill` with the chunk size, LOSAT_X_MBLUTPREFAULT (`prefault`) and LOSAT_X_MBONCEBAR (`bar`)
/// given (the tests take others). `kept_later`: `kept == Kept::Later` (no advice, `later_pages`).
#[allow(clippy::too_many_arguments)]
fn fill_chunked(
    parts: usize,
    words: &Words<'_>,
    counts: Option<WordCounts<'_>>,
    tables: Tables<'_>,
    in_pool: bool,
    timed: bool,
    chunk: usize,
    prefault: bool,
    kept_later: bool,
    bar: bool,
) -> OnceStats {
    // LOSAT_X_MB24: a table of 3-byte cells (`x_mb_narrow.rs`) has `kmer_mask + 1` cells in fewer
    // words; its phases run their own instances (`H24`).
    let h24 = tables.x_h24;
    let table_size = if h24 {
        words.kmer_mask as usize + 1
    } else {
        tables.hashtable.len()
    };
    let (block_shift, owner) = plan(table_size, tables.pv_array_bts, parts);
    debug_assert!(
        block_shift >= K_COMPRESSION_FACTOR_SHIFT && block_shift >= tables.pv_array_bts,
        "a block must own whole counters and presence-vector words"
    );
    debug_assert!(!(h24 && words.ascending_cells));
    let parts = parts.clamp(1, 255);
    let chunk = chunk.max(1);
    let (segments, total) = segments(words);
    let mut stats = OnceStats::default();
    if total == 0 {
        // No position: the loop reads nothing either.
        return stats;
    }
    let shared = SharedTables {
        hashtable: Shared::new(tables.hashtable),
        next_pos: Shared::new(tables.next_pos),
        pv_array: Shared::new(tables.pv_array),
        pv_array_bts: tables.pv_array_bts,
        helper_array: Shared::new(tables.helper_array),
    };
    let mut copies = Copies::new(parts, shared.helper_array.len, shared.pv_array.len);
    let slots = Slots(
        copies
            .parts()
            .map(|unready| {
                UnsafeCell::new(OwnerCopies {
                    unready: Some(unready),
                    private: None,
                })
            })
            .collect(),
    );
    // A chunk holds at most `min(chunk, total)` positions: a small query gets a small arena.
    let shape = Shape::new(chunk.min(total), parts);
    let mut arena: Vec<Line> = Vec::with_capacity(lines_capacity(shape.lines()));
    let chunks = total.div_ceil(chunk);
    // Chunk `k` of the processing order: the chunks in stream order, last to first for
    // `ascending_cells`.
    let bounds = |k: usize| {
        let c = if words.ascending_cells {
            chunks - 1 - k
        } else {
            k
        };
        (c * chunk, total.min((c + 1) * chunk))
    };
    // The prefault round (module documentation) runs where `hashtable` holds a whole region of
    // `PREFAULT_RULE`'s pages (by address; a table of 4 MiB or more always does), before the first
    // phase B and after the marks (phase A of the first chunk of the processing order, then
    // `Fill::mark` on the later chunks until every region is marked at half or more,
    // `every_region_at_half`) and the choice they give (`choose`). Without it the readers' marks
    // have no rows.
    // (The words of `hashtable`: its cells, or with LOSAT_X_MB24 the words that hold them.)
    let offset = page_offset(shared.hashtable.ptr);
    let pages = pages_of(offset, shared.hashtable.len);
    let base = shared.hashtable.ptr as usize / PAGE_BYTES;
    let region_shift = PREFAULT_RULE.region_shift;
    let regions = ((base + pages) >> region_shift).saturating_sub(base.div_ceil(1 << region_shift));
    let round_on = prefault && regions > 0;
    // Whether the regions marked below half are advised (`select_advice`): the table's block is one
    // glibc maps whatever its mmap threshold (`advice_reaches`) and no later build of the loop may
    // take the table (`Kept::Later`); elsewhere there is no advice.
    let advise = !kept_later && advice_reaches(shared.hashtable.len);
    // With `Kept::Later`: whether the first chunk is dense enough for the round's touches below the
    // half (`prefault_gate`), and the pages the round touches (`later_pages`).
    let (first_start, first_end) = bounds(0);
    let gate = prefault_gate(first_end - first_start, shared.hashtable.len);
    let later: OnceLock<Vec<u64>> = OnceLock::new();
    let mut marks = PageBits::new(if round_on { pages } else { 0 }, parts);
    let touched = Slots(
        (0..parts)
            .map(|_| UnsafeCell::new((0usize, TouchLog::default())))
            .collect(),
    );
    #[cfg(test)]
    let checks = Checks::default();
    // The regions advised (`advise_partial`), written by one thread, read after the phases.
    let advised_regions = AtomicUsize::new(0);
    #[cfg(test)]
    let advised = std::sync::Mutex::new(Vec::new());
    // Between two phases, on one thread, while no job touches the table: from the marks when the
    // marking stopped and those of the first chunk, the pages to touch in a table that a later
    // build may take (`later_pages`), or the advice of the regions marked below half
    // (`select_advice`, `advise_partial`), or nothing where neither applies.
    let choose = |marked: &[u64], first: &[u64]| {
        let len = shared.hashtable.len;
        if kept_later {
            let _ = later.set(later_pages(marked, first, gate, offset, len, base));
        } else if advise {
            let ranges = select_advice(marked, offset, len, base);
            let regions = advise_partial(shared.hashtable, &ranges);
            advised_regions.store(regions, Ordering::Relaxed);
            #[cfg(test)]
            advised.lock().unwrap().extend(ranges);
        }
    };
    let fill = Fill {
        words,
        counts,
        segments: &segments,
        owner: &owner,
        block_shift,
        parts,
        tables: shared,
        arena: SharedArena {
            base: arena.spare_capacity_mut().as_mut_ptr() as *mut Line,
            shape,
        },
        copies: &slots,
        faults: Faults {
            offset,
            marks: marks.shared(),
            touched: &touched,
        },
        #[cfg(test)]
        checks: &checks,
    };
    let span = |(start, end): (usize, usize), a: usize| {
        (
            start + (end - start) * a / parts,
            start + (end - start) * (a + 1) / parts,
        )
    };
    let mut clock = (timed && in_pool && timing_on()).then(|| JobClock::new(parts));
    // EXPERIMENT (LOSAT_X_MBONCEBAR): on a pool of `parts` threads the phases run as one broadcast
    // (module documentation, "One broadcast"); with `=0`, off a pool (the unit tests) or on a pool
    // of another size than `parts`, as `rayon::scope`s (`run_phase`).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    let broadcast = bar && in_pool && parts > 1 && {
        let fits = super::x_dc_csr::on_pool_of(parts);
        crate::utils::xreach::x_reach!("LOSAT_X_MBONCEBAR", fits);
        fits
    };
    #[cfg(not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )))]
    let broadcast = {
        let _ = bar;
        false
    };
    #[cfg(test)]
    {
        stats.broadcast = broadcast;
    }
    // SAFETY (all phases): job `i` of a phase uses only reader `i`'s region, row and marks, owner
    // `i`'s sub-ranges, cells and copies, the `next_pos` entries of reader `i`'s words, and toucher
    // `i`'s pages, slot of `touched` and share of `marked` (see `SharedArena`, `Fill::read`,
    // `Fill::mark`, `Fill::prefault`, `Fill::update`, `Fill::link`, `Fill::flush`,
    // `Fill::or_marks`); a phase starts after every job of the phase before it has returned:
    // `run_jobs` returns after every job of the phase has returned, and in the broadcast every job
    // passes the barrier between two phases (the barrier's `AcqRel` arrival and `Acquire` wait
    // order each job's writes before any job's next phase, as the join of a scope does).
    if broadcast {
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        {
            // The OR of the readers' marks: one row, whose words the touchers write in shares and
            // whose pages the round touches (or those `later_pages` keeps of them).
            let mut marked = vec![0u64; if round_on { pages.div_ceil(64) } else { 0 }];
            let marked = Shared::new(&mut marked);
            // With LOSAT_TIMING the phases in their order (as the scopes below take them).
            let steps = clock.is_some().then(|| {
                let mut phases = Vec::with_capacity(2 * chunks + 2);
                for k in 0..chunks {
                    phases.push(0);
                    if round_on && k == 0 {
                        phases.push(PREFAULT_PHASE);
                    }
                    phases.push(1);
                }
                phases.push(2);
                StepClock::new(parts, phases)
            });
            #[cfg(test)]
            let marked_chunks = std::sync::atomic::AtomicUsize::new(0);
            let (fill, steps, bounds, span, choose, later) =
                (&fill, steps.as_ref(), &bounds, &span, &choose, &later);
            #[cfg(test)]
            let marked_chunks = &marked_chunks;
            super::x_dc_csr::barrier_broadcast(parts, |i, bar| {
                // Job `i`'s part of the next phase (timed with LOSAT_TIMING).
                let mut step = 0;
                let mut phase = |run: &mut dyn FnMut()| {
                    match steps {
                        Some(steps) => steps.time(step, i, run),
                        None => run(),
                    }
                    step += 1;
                };
                for k in 0..chunks {
                    let current = bounds(k);
                    // In the first chunk (with `round_on`) the readers mark their words' pages,
                    // then those of the later chunks until every region is marked at half or more,
                    // and the prefault round runs before phase B; the later chunks' phases run
                    // neither.
                    let mark = round_on && k == 0;
                    // SAFETY: phase C of the chunk before and phase A of reader `i < parts` (all
                    // phases; the span fits `shape.half`, `read`).
                    phase(&mut || unsafe {
                        if k > 0 {
                            fill.link_any(h24, i);
                        }
                        let (s0, s1) = span(current, i);
                        fill.read_any(mark, h24, i, s0, s1);
                    });
                    bar.wait();
                    if mark {
                        // One step: the ORs of the marks, the marking of the later chunks, the
                        // choice (`choose`: job 0, while the others wait at the barrier) and the
                        // round.
                        // Every job reads the same `marked` after a barrier, so all take the same
                        // branch; the next OR writes `marked` only after the barrier that follows
                        // every job's check of it.
                        // SAFETY: every reader has marked (the barrier); toucher `i` writes its
                        // share of `marked` only, and reads it whole only after the barrier that
                        // follows every share's write; reader `i < parts` marks its own bits only
                        // (`Fill::mark`), after every job's OR (the barrier) and before the next
                        // OR (the barrier); after the last OR no job writes `marked` (`choose` only
                        // reads it), and every toucher writes, and reads `later`, after the barrier
                        // that follows `choose`; toucher `i < parts` alone uses slot `i` of
                        // `touched`, the round runs before the first phase B, on the zeroed
                        // `hashtable`, and `marked` and `later` hold marked pages of `hashtable`
                        // only.
                        phase(&mut || unsafe {
                            let row = marked.len;
                            let mut next = 1;
                            // Job 0's copy of the first chunk's marks, for `later_pages`.
                            let mut first = Vec::new();
                            let all = loop {
                                fill.or_marks(marked, row * i / parts, row * (i + 1) / parts);
                                bar.wait();
                                let all = std::slice::from_raw_parts(marked.ptr, row);
                                if kept_later && next == 1 && i == 0 {
                                    first = all.to_vec();
                                }
                                if next == chunks || every_region_at_half(all, pages, base) {
                                    break all;
                                }
                                let (s0, s1) = span(bounds(next), i);
                                fill.mark_any(h24, i, s0, s1);
                                bar.wait();
                                next += 1;
                            };
                            #[cfg(test)]
                            if i == 0 {
                                marked_chunks.store(next, Ordering::Relaxed);
                            }
                            if advise || kept_later {
                                if i == 0 {
                                    choose(all, &first);
                                }
                                bar.wait();
                            }
                            fill.prefault_any(h24, i, later.get().map_or(all, Vec::as_slice));
                        });
                        bar.wait();
                    }
                    // SAFETY: phase B of owner `i < parts` (all phases); every reader of the chunk
                    // (and every toucher of the round) has passed the barrier.
                    phase(&mut || unsafe { fill.update_any(h24, i) });
                    bar.wait();
                }
                // SAFETY: after the last phase B (the barrier), job `i < parts` links reader `i`'s
                // words and flushes owner `i`'s copies into its own blocks (all phases).
                phase(&mut || unsafe {
                    fill.link_any(h24, i);
                    fill.flush(i);
                });
            });
            if let Some(steps) = steps {
                steps.add();
            }
            stats.prefault_rounds = usize::from(round_on);
            #[cfg(test)]
            {
                stats.marked_chunks = marked_chunks.load(Ordering::Relaxed);
            }
        }
    } else {
        for k in 0..chunks {
            let current = bounds(k);
            // In the first chunk (with `round_on`) the readers mark their words' pages, then those
            // of the later chunks until every region is marked at half or more (`Fill::mark`), and
            // the prefault round runs before phase B (`Fill::prefault`); the later chunks' phases
            // run neither.
            let mark = round_on && k == 0;
            run_phase(&mut clock, 0, parts, in_pool, |a| {
                if k > 0 {
                    // C of the chunk before.
                    // SAFETY: phase C of job `a < parts` links reader `a`'s words only (all
                    // phases).
                    unsafe { fill.link_any(h24, a) };
                }
                let (s0, s1) = span(current, a);
                // Reader `a < parts` reads its span of chunk `current` (at most
                // `chunk.min(total)`).
                // SAFETY: the reader is this job's (all phases); the span fits `shape.half`
                // (`read`).
                unsafe { fill.read_any(mark, h24, a, s0, s1) };
            });
            if mark {
                // Between two phases: the OR of the readers' marks; while a region of `hashtable`
                // is marked below half and a chunk is left, the readers mark the pages of the next
                // chunk's words and their marks are ORed again.
                let mut marked = vec![0u64; pages.div_ceil(64)];
                let mut next = 1;
                // The first chunk's marks, for `later_pages`.
                let mut first = Vec::new();
                loop {
                    // SAFETY: no job is running; `marked` is this thread's.
                    unsafe { fill.or_marks(Shared::new(&mut marked), 0, marked.len()) };
                    if kept_later && next == 1 {
                        first = marked.clone();
                    }
                    if next == chunks || every_region_at_half(&marked, pages, base) {
                        break;
                    }
                    let next_chunk = bounds(next);
                    run_phase(&mut clock, PREFAULT_PHASE, parts, in_pool, |a| {
                        let (s0, s1) = span(next_chunk, a);
                        // SAFETY: reader `a < parts` marks its own bits only (all phases).
                        unsafe { fill.mark_any(h24, a, s0, s1) };
                    });
                    next += 1;
                }
                #[cfg(test)]
                {
                    stats.marked_chunks = next;
                }
                choose(&marked, &first);
                let touch = later.get().unwrap_or(&marked);
                // SAFETY: toucher `j < parts` alone uses slot `j` of `touched` (all phases); the
                // round runs between phase A and the first phase B, on the zeroed `hashtable`, and
                // `touch` holds marked pages of `hashtable` only (`Fill::prefault`).
                run_phase(&mut clock, PREFAULT_PHASE, parts, in_pool, |j| unsafe {
                    fill.prefault_any(h24, j, touch)
                });
                stats.prefault_rounds += 1;
            }
            // SAFETY: phase B of owner `o < parts` uses only the sub-ranges `(*, o)`, the cells of
            // `o`'s blocks and `o`'s copies (all phases); every reader of the chunk has returned.
            run_phase(&mut clock, 1, parts, in_pool, |o| unsafe {
                fill.update_any(h24, o)
            });
        }
        // SAFETY: after the last phase B, job `i < parts` links reader `i`'s words and flushes
        // owner `i`'s copies into its own blocks' counters and presence words (all phases).
        run_phase(&mut clock, 2, parts, in_pool, |i| unsafe {
            fill.link_any(h24, i);
            fill.flush(i);
        });
    }
    stats.chunks = chunks;
    stats.arena_lines = shape.lines();
    let mut touched = touched.0;
    stats.touches = touched.iter_mut().map(|slot| slot.get_mut().0).sum();
    stats.advised_regions = advised_regions.into_inner();
    if prefault {
        // One side where the round wrote a page, the other where it wrote none or did not run.
        crate::utils::xreach::x_reach!("LOSAT_X_MBLUTPREFAULT", stats.touches > 0);
    }
    #[cfg(test)]
    {
        stats.owners_with_values = checks.owners_with_values.into_inner();
        stats.subranges = checks.subranges.into_inner();
        stats.subranges_in_order = checks.subranges_in_order.into_inner();
        stats.touch_log = touched
            .iter_mut()
            .flat_map(|slot| slot.get_mut().1.drain(..))
            .collect();
        stats.advised = advised.into_inner().unwrap();
    }
    if clock.is_some() {
        FILLS.fetch_add(1, Ordering::Relaxed);
        CHUNKS.fetch_add(chunks as u64, Ordering::Relaxed);
        ARENA_PEAK_BYTES.fetch_max((shape.lines() * LINE_BYTES) as u64, Ordering::Relaxed);
        PREFAULT_ROUNDS.fetch_add(stats.prefault_rounds as u64, Ordering::Relaxed);
        PREFAULT_TOUCHES.fetch_add(stats.touches as u64, Ordering::Relaxed);
        PREFAULT_ADVISED.fetch_add(stats.advised_regions as u64, Ordering::Relaxed);
    }
    stats
}

impl Fill<'_, '_, '_> {
    /// Sub-range `(a, o)` of the arena: the words reader `a` read in its span (`Fill::read`) whose
    /// cells lie in owner `o`'s blocks, in reading order (LOSAT_X_BNCSR's pool build, `csr`).
    ///
    /// SAFETY: reader `a` wrote its row and region in a phase that has ended, and no job writes
    /// them until the slice is dropped.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    #[inline(always)]
    unsafe fn subrange(&self, a: usize, o: usize) -> &[Entry] {
        let row = self.arena.row(a);
        // SAFETY: the caller's; a row has `parts + 1` values and `o < parts`.
        unsafe {
            let (lo, hi) = (row.add(o).read() as usize, row.add(o + 1).read() as usize);
            std::slice::from_raw_parts(self.arena.sorted(a).add(lo), hi - lo)
        }
    }
}

/// EXPERIMENT (LOSAT_X_BNCSR, `x_bn_csr.rs`): the CSR of a contiguous table built from its words
/// on the search pool of `parts` threads instead of the chains (`fill`), with the presence bits and
/// helper counters into `pv_array` and `helper_array` (zeroed, of the fill's lengths); returns it
/// and whether the pool built it (otherwise `x_bn_csr::serial` did, on this thread: no pool of
/// `parts` threads around it, or a build without threads).
///
/// The words are read by this module's readers (`Fill::read::<false, false, false>`, which touches no table,
/// copy or prefault state; chunks of `chunk_positions(parts)` positions, each cut into the
/// readers' spans in stream order) into the arena, once to count and once to place. Owner `o`
/// holds a contiguous run of the cell blocks (block `b` goes to owner `b * parts / blocks`, so the
/// owners' cells follow each other in cell order, as in LOSAT_X_DCCSR's `x_disc_lookup_par::csr`)
/// and makes every write to its cells' counts and cursors (`x_bn_csr.rs`: the count of `cell` is
/// `offsets[cell + count_shift]`):
/// - it zeroes its cells' counts; per chunk, after the readers, for `a` in `0..parts`, for each
///   entry of sub-range `(a, o)` in order: the cell's count + 1 (the count of the entry 16 ahead
///   prefetched), adding up its entries;
/// - after the last chunk, its base is the number of entries of the owners before it, and it runs
///   the sum pass (`x_dc_csr::sum_cells`) over its cells' counts from that base, with the
///   presence-vector words and counters of its blocks (a block owns whole ones);
/// - per chunk, after the readers, for `a` in `0..parts`, for each entry of sub-range `(a, o)` in
///   order, the place of `x_bn_csr::serial`: `qs[--offsets[cell]] = index` (newest first) or
///   `qs[offsets[cell + 1]++] = index` (`ascending_cells`).
///
/// A cell gets its words in the loop's order (chunks in order, the readers' spans in stream order,
/// a sub-range in reading order), so the counts, sums and runs are those of `x_bn_csr::serial`.
/// With `ascending_cells` the cursor of an owner's first cell, `offsets[c0 + 1]`, is the running
/// sum of the cell before it, which the owner before writes in its sum pass; every thread runs its
/// sum pass before it reads the first chunk of the place pass and waits at the barrier after that
/// reading, so no cursor is used before its sum is written, and the owners' cursors
/// (`offsets[c0 + 1 .. c1 + 1]`) are disjoint. The whole build is one `rayon::broadcast` (one job on
/// each of the pool's `parts` threads) whose threads pass an `x_dc_csr::SpinBarrier` after each
/// chunk's reading and after each chunk's owner work (one `rayon::scope` per phase and chunk, as
/// `fill` runs them with `LOSAT_X_MBONCEBAR=0`, started its last job about 0.15 ms late each time
/// on the workstation for the discontiguous tables; v4-R R16; `fill` takes the same form by
/// default, "One broadcast" in the module documentation). The barrier waits for every thread of the pool, so it needs
/// them free while the table is built: `build_mb_lookup` runs on the search thread before its
/// batch is scanned (`build_lookup_tables`, called by `search_query_batch`), with nothing else
/// queued on its pool, and the broadcast's jobs wait for nothing but each other.
///
/// Memory: the arena of `fill` (16 bytes a position of one chunk, `Shape`), not one list of the
/// whole query's words (8 bytes a word: 15 MiB more than the chains' fill at 8 threads for the
/// first form, v4-A15 s10).
pub(super) fn csr(
    parts: usize,
    words: &Words<'_>,
    cells: usize,
    pv_array: &mut [PvArrayType],
    pv_array_bts: usize,
    helper_array: &mut [u32],
    x_offsets: Vec<u32>,
) -> (super::x_dc_csr::Csr, bool) {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if super::x_dc_csr::on_pool_of(parts) {
        let csr = csr_on_pool(
            parts,
            words,
            cells,
            pv_array,
            pv_array_bts,
            helper_array,
            chunk_positions(parts),
            x_offsets,
        );
        return (csr, true);
    }
    let _ = parts;
    let csr = super::x_bn_csr::serial(
        words,
        cells,
        pv_array,
        pv_array_bts,
        helper_array,
        x_offsets,
    );
    (csr, false)
}

/// `csr` on the calling worker's pool of `parts` threads (see there), in chunks of `chunk`
/// positions (`chunk_positions`; the tests take others).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn csr_on_pool(
    parts: usize,
    words: &Words<'_>,
    cells: usize,
    pv_array: &mut [PvArrayType],
    pv_array_bts: usize,
    helper_array: &mut [u32],
    chunk: usize,
    x_offsets: Vec<u32>,
) -> super::x_dc_csr::Csr {
    use super::x_dc_csr::{assemble, barrier_broadcast, prefetch, sum_cells};
    let chunk = chunk.max(1);
    let (block_shift, mut owner) = plan(cells, pv_array_bts, parts);
    debug_assert!(
        block_shift >= K_COMPRESSION_FACTOR_SHIFT && block_shift >= pv_array_bts,
        "a block must own whole counters and presence-vector words"
    );
    let blocks = owner.len();
    for (b, o) in owner.iter_mut().enumerate() {
        *o = (b * parts / blocks) as u8;
    }
    // Owner `o`'s cells `own[o].0 .. own[o].1` (empty when it has no block).
    let mut own = vec![(0usize, 0usize); parts];
    for (b, &o) in owner.iter().enumerate().rev() {
        let r = (b << block_shift)..((b + 1) << block_shift).min(cells);
        let e = &mut own[o as usize];
        *e = (r.start, if e.1 == 0 { r.end } else { e.1 });
    }
    // Once per table: the owners' cells cover the table (every count is written), and the
    // positions, which bound the words, fit the `u32` offsets.
    assert_eq!(own.iter().map(|&(c0, c1)| c1 - c0).sum::<usize>(), cells);
    assert!(cells.is_multiple_of(2048) && pv_array_bts >= 5 && helper_array.len() == cells >> 11);
    let (segments, total) = segments(words);
    assert!(
        total <= u32::MAX as usize,
        "BNCSR: more positions than u32 offsets"
    );
    // The reading-only `Fill`: `read::<false, false, false>` and `subrange` use only the words, the segments,
    // the owners and the arena.
    let shape = Shape::new(chunk.min(total), parts);
    let mut arena: Vec<Line> = Vec::with_capacity(lines_capacity(shape.lines()));
    let copies = Slots(Vec::new());
    let touched = Slots(Vec::new());
    let mut marks = PageBits::new(0, parts);
    #[cfg(test)]
    let checks = Checks::default();
    let fill = Fill {
        words,
        counts: None,
        segments: &segments,
        owner: &owner,
        block_shift,
        parts,
        tables: SharedTables {
            hashtable: Shared::new(&mut []),
            next_pos: Shared::new(&mut []),
            pv_array: Shared::new(&mut []),
            pv_array_bts,
            helper_array: Shared::new(&mut []),
        },
        arena: SharedArena {
            base: arena.spare_capacity_mut().as_mut_ptr() as *mut Line,
            shape,
        },
        copies: &copies,
        faults: Faults {
            offset: 0,
            marks: marks.shared(),
            touched: &touched,
        },
        #[cfg(test)]
        checks: &checks,
    };
    // EXPERIMENT (LOSAT_X_BNCSRPACK): a packed head (`x_bn_csr::x_serial_packed`) on the pool, with
    // the two phases of the chunks' readings below. Owner `o` counts the words of its cells into
    // their bytes (`x_count8`; the words past 255 in its own map), then sets the presence bits of
    // its blocks (they own whole words of `bits`) and publishes its number of non-empty cells;
    // after a barrier it writes the ranks of its blocks from the number of the owners before it and
    // its cells' counts by rank (`x_rank_counts8`), and after another the sum and place phases
    // below run on the counts of its ranks instead of its cells.
    if super::x_bn_csr::x_packed(words.ascending_cells) {
        use super::x_dc_csr::{
            x_assemble_packed, x_count8, x_presence8, x_rank, x_rank_counts8, x_sum_packed, XPop,
        };
        // EXPERIMENT (LOSAT_X_BNPOPCNT): the form of the bit counts, read once per build.
        let pop = XPop::get();
        let blocks = cells >> 6;
        let mut bits = vec![0u64; 2 * blocks];
        // The non-empty cells are at most the cells and the words (bounded by the positions).
        let cap = cells.min(total) + 1;
        // EXPERIMENT (LOSAT_X_MBLUTKEEP): `x_offsets` is the batch loop's kept table or an empty vector.
        let mut starts = super::x_dc_csr::x_offsets_buffer(x_offsets, cap);
        // The counts take the first `cells` bytes of `qs`'s capacity (each owner zeroes its cells'
        // bytes first, and the place phase writes `qs` only after the barrier that follows the last
        // read of a count), so the build frees nothing in the middle of a batch (a freed block
        // there is trimmed and faulted in again, each trim interrupting every thread of the
        // process).
        let mut qs: Vec<u32> = Vec::with_capacity(total.max(cells.div_ceil(4)));
        let bb = Shared {
            ptr: bits.as_mut_ptr(),
            len: 2 * blocks,
        };
        let cb = Shared {
            ptr: qs.as_mut_ptr() as *mut u8,
            len: cells,
        };
        let sb = Shared {
            ptr: starts.as_mut_ptr(),
            len: cap,
        };
        let qb = Shared {
            ptr: qs.as_mut_ptr(),
            len: total,
        };
        let pv = Shared::new(pv_array);
        let helper = Shared::new(helper_array);
        let mut own_words = vec![0u64; parts];
        let own_w = Shared::new(&mut own_words);
        let mut own_present = vec![0u64; parts];
        let own_p = Shared::new(&mut own_present);
        let chunks = total.div_ceil(chunk);
        let span = |c: usize, a: usize| {
            let start = c * chunk;
            let end = total.min(start + chunk);
            (
                start + (end - start) * a / parts,
                start + (end - start) * (a + 1) / parts,
            )
        };
        let (fill, own) = (&fill, &own);
        barrier_broadcast(parts, |o, bar| {
            let (bb, cb, sb, qb, pv, helper, own_w, own_p) =
                (bb, cb, sb, qb, pv, helper, own_w, own_p);
            let (c0, c1) = own[o];
            let (b0, b1) = (c0 >> 6, c1 >> 6);
            let mut more = std::collections::HashMap::new();
            // SAFETY (all of the job's accesses): as in the unpacked build below; owner `o` alone
            // writes its cells' bytes of the counts (before the barrier after which the place phase
            // writes `qs`), the words of its blocks in `bits` (presence, then
            // ranks, before the barrier after which every thread only reads `bits`), the counts of
            // its ranks (`starts[p0 .. p0 + its non-empty cells]`, disjoint from the other owners'),
            // its entries of the owners' words and non-empty cells (read by the later owners after a
            // barrier) and `qs` at its places.
            // SAFETY (`o`, `read`): `o < parts` (`barrier_broadcast`'s thread index on the pool of
            // `parts` threads), and `span(c, o)` has at most `shape.half` positions (`read`).
            unsafe {
                std::ptr::write_bytes(cb.ptr.add(c0), 0, c1 - c0);
                let mut got = 0u64;
                for c in 0..chunks {
                    let (s0, s1) = span(c, o);
                    fill.read::<false, false, false>(o, s0, s1);
                    bar.wait();
                    for a in 0..parts {
                        let es = fill.subrange(a, o);
                        got += es.len() as u64;
                        for j in 0..es.len() {
                            if let Some(ahead) = es.get(j + 16) {
                                prefetch(cb.ptr.wrapping_add(ahead.value as usize));
                            }
                            x_count8(cb.ptr, &mut more, es[j].value as usize);
                        }
                    }
                    if c + 1 == chunks {
                        own_w.set(o, got);
                    }
                    bar.wait();
                }
                let mine = x_presence8(bb.ptr, cb.ptr, b0, b1, pop);
                own_p.set(o, mine as u64);
                bar.wait();
                let p0: u64 = (0..o).map(|p| own_p.get(p)).sum();
                let ranked = x_rank_counts8(bb.ptr, cb.ptr, &more, sb.ptr, b0, b1, p0 as usize);
                debug_assert_eq!(ranked, p0 as usize + mine);
                drop(more);
                bar.wait();
                let bits_r: &[u64] = std::slice::from_raw_parts(bb.ptr as *const u64, bb.len);
                let rank = |cell: u32| {
                    x_rank(bits_r, cell as usize, pop).expect("BNCSRPACK: a word of an empty cell")
                };
                let base: u64 = (0..o).map(|p| own_w.get(p)).sum();
                if c0 < c1 {
                    x_sum_packed(
                        pv.ptr,
                        pv.len,
                        helper.ptr,
                        bits_r,
                        sb.ptr,
                        base as u32,
                        b0,
                        b1,
                        pv_array_bts,
                        pop,
                    );
                }
                for c in 0..chunks {
                    let (s0, s1) = span(c, o);
                    fill.read::<false, false, false>(o, s0, s1);
                    bar.wait();
                    for a in 0..parts {
                        for e in fill.subrange(a, o) {
                            let r = rank(e.value);
                            let p = sb.get(r) - 1;
                            sb.set(r, p);
                            qb.set(p as usize, e.index);
                        }
                    }
                    if c + 1 < chunks {
                        bar.wait();
                    }
                }
            }
        });
        let n_words: u64 = own_words.iter().sum();
        let present = own_present.iter().sum::<u64>() as usize;
        assert!(
            n_words <= total as u64 && n_words <= u32::MAX as u64 && present < cap,
            "BNCSR: more words than positions"
        );
        // SAFETY: no job is running. Every element of `starts[..present]` was written (each owner
        // zeroed, counted, summed and placed its ranks, which cover `0 .. present`), `starts[present]`
        // (no cell's end) now, and the runs partition `0 .. n_words`, each place written once.
        unsafe {
            sb.set(present, n_words as u32);
            return x_assemble_packed(starts, bits, qs, present, n_words as usize);
        }
    }
    // `offsets` is written by its owners (their counts zeroed, then counted, summed and placed)
    // and by this thread (the elements before the first count, and `offsets[cells]` newest first);
    // `qs` gets one element per word (`total` positions bound them).
    let ascending = words.ascending_cells;
    let shift = super::x_bn_csr::count_shift(ascending);
    // EXPERIMENT (LOSAT_X_MBLUTKEEP): `x_offsets` is the batch loop's kept table or an empty vector.
    let mut offsets = super::x_dc_csr::x_offsets_buffer(x_offsets, cells + 2);
    let mut qs: Vec<u32> = Vec::with_capacity(total);
    let ob = Shared {
        ptr: offsets.as_mut_ptr(),
        len: cells + 2,
    };
    // SAFETY: the first `shift` elements of the capacity, which no owner writes.
    unsafe { std::ptr::write_bytes(ob.ptr, 0, shift) };
    let qb = Shared {
        ptr: qs.as_mut_ptr(),
        len: total,
    };
    let pv = Shared::new(pv_array);
    let helper = Shared::new(helper_array);
    let mut own_words = vec![0u64; parts];
    let own_w = Shared::new(&mut own_words);
    let chunks = total.div_ceil(chunk);
    let span = |c: usize, a: usize| {
        let start = c * chunk;
        let end = total.min(start + chunk);
        (
            start + (end - start) * a / parts,
            start + (end - start) * (a + 1) / parts,
        )
    };
    let (fill, own) = (&fill, &own);
    barrier_broadcast(parts, |o, bar| {
        let (ob, qb, pv, helper, own_w) = (ob, qb, pv, helper, own_w);
        let (c0, c1) = own[o];
        let cnt = ob.ptr.wrapping_add(shift);
        // SAFETY (all of the job's accesses): reader `o` uses only its own region and row of the
        // arena and owner `o` only the sub-ranges `(*, o)`, between barriers that separate the
        // readers from the owners; owner `o` alone writes its cells' counts and cursors
        // (`cnt[c0 .. c1]`, i.e. `offsets[c0 + shift .. c1 + shift]`, then `offsets[c0 + 1 .. c1 +
        // 1]` or `offsets[c0 .. c1]`), the presence-vector words and counters of its blocks, its
        // entry of the owners' words (read by the later owners after a barrier) and `qs` at its
        // places, which lie in `base .. base + its words` (disjoint from the other owners'); every
        // element read was written before by the same thread or before a barrier (the function's
        // documentation for the cursor of `c0`).
        // SAFETY (`o`, `read`): `o < parts` (`barrier_broadcast`'s thread index on the pool of
        // `parts` threads), and `span(c, o)` has at most `shape.half` positions (`read`).
        unsafe {
            std::ptr::write_bytes(cnt.add(c0), 0, c1 - c0);
            let mut got = 0u64;
            for c in 0..chunks {
                let (s0, s1) = span(c, o);
                fill.read::<false, false, false>(o, s0, s1);
                bar.wait();
                for a in 0..parts {
                    let es = fill.subrange(a, o);
                    got += es.len() as u64;
                    for j in 0..es.len() {
                        if let Some(ahead) = es.get(j + 16) {
                            prefetch(cnt.wrapping_add(ahead.value as usize));
                        }
                        *cnt.add(es[j].value as usize) += 1;
                    }
                }
                if c + 1 == chunks {
                    own_w.set(o, got);
                }
                bar.wait();
            }
            let base: u64 = (0..o).map(|p| own_w.get(p)).sum();
            if c0 < c1 {
                sum_cells(
                    pv.ptr,
                    pv.len,
                    helper.ptr,
                    cnt,
                    base as u32,
                    c0,
                    c1,
                    pv_array_bts,
                );
            }
            for c in 0..chunks {
                let (s0, s1) = span(c, o);
                fill.read::<false, false, false>(o, s0, s1);
                bar.wait();
                for a in 0..parts {
                    for e in fill.subrange(a, o) {
                        let cell = e.value as usize;
                        if ascending {
                            let cursor = ob.ptr.add(cell + 1);
                            qb.set(*cursor as usize, e.index);
                            *cursor += 1;
                        } else {
                            let p = ob.get(cell) - 1;
                            ob.set(cell, p);
                            qb.set(p as usize, e.index);
                        }
                    }
                }
                if c + 1 < chunks {
                    bar.wait();
                }
            }
        }
    });
    let n_words: u64 = own_words.iter().sum();
    assert!(
        n_words <= total as u64 && n_words <= u32::MAX as u64,
        "BNCSR: more words than positions"
    );
    // SAFETY: no job is running. Every element of `offsets[..cells + 1]` was written (the elements
    // before the counts here, the owners' counts covering the rest; newest first `offsets[cells]`,
    // no cell's end, now), and the runs partition `0 .. n_words`, each place written once.
    unsafe {
        if !ascending {
            ob.set(cells, n_words as u32);
        }
        assemble(offsets, qs, cells, n_words as usize)
    }
}

#[cfg(test)]
#[path = "x_mb_lookup_once_tests.rs"]
mod tests;
