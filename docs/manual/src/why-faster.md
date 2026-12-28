# Why LOSAT is faster and uses less memory

LOSAT takes the same decisions as NCBI BLAST+ and writes the same output, often faster in less memory. It waits less for memory, computes more per instruction, avoids repeated list comparisons, uses finer thread units and reads databases in pieces. All numbers: [Threads, speed and memory](performance.md) (v0.2.0 unless noted).

| Cause | Programs | Example |
| --- | --- | --- |
| [Wide gapped alignment](#gapped-alignment-many-cells-per-instruction) | `blastn`, `blastp`, `blastx`, `tblastn` | `blastn`, 31,168 fly cDNAs vs 3-Mb genome (16 threads, development build): gapped stages 8.3× |
| [Protein word scan](#protein-word-hits-scanned-and-tested-in-one-pass) | `blastp`, `blastx`, `tblastn`, `tblastx` | `blastp` scan (development build): 3.0× to 3.4× fewer cycles |
| [Less memory wait](#megablast-less-waiting-for-memory) | `megablast`, `dc-megablast`, `blastn` | `megablast`, 210 contigs vs `ref_prok_rep_genomes` (16 threads): BLAST+ 47.5 s, LOSAT 29.1 s |
| [Indexed alignment lists](#lists-of-alignments-looked-up-not-walked) | `tblastn` (human), `tblastx` | `tblastx`, two genomes (1 thread, development builds): BLAST+ 752 s, LOSAT 236 s to 27.4 s |
| [Smaller thread units](#threads-smaller-units-of-work) | `-subject`, one-sequence databases, `rpsblast`, `rpstblastn` | `blastp -subject`, 3,000 vs 6,600 proteins (16 threads): BLAST+ 132 s, LOSAT 2.86 s (46×) |
| [Database read in pieces](#the-database-read-in-pieces-not-mapped) | `-db` sequence searches | `megablast`, `core_nt` (16 threads): peak BLAST+ 245 GiB, LOSAT 393 MiB (private close) |

Over 126 searches (16 threads): median 3.1× speedup, 66% (1/1.5) private memory (without mapped files), 22% (1/4.6) peak memory (with mapped pages). Gains vary: `tblastn`'s 22× (1 thread) and 85× (16 threads) are on GRCh38 (human genome; other `tblastn`, 16 threads: 2.3× to 12×); `blastn`'s 16× median (`dc-megablast`: 15×) comes from seven of eight searches on one-sequence *E. coli* (2,000 simulated 250-nt reads; [threads](#threads-smaller-units-of-work); vs SILVA: 2.4×).

## What stays the same

LOSAT ports BLAST+'s algorithm step by step: same word hits, rules, cutoffs, statistics in order and alignments apart from [Differences from NCBI BLAST+](differences.md). It uses no approximate method and drops no hit BLAST+ keeps, omitting a step only when output cannot change (such as alignments too far apart to join). Gains come from layout, instruction width, list lookup, thread units, file reading and avoiding repeated work.

The programming language alone does not explain the gain. LOSAT v0.1.0 was also in Rust, yet at 16 threads (LOSAT `-subject`, BLAST+ `-db`) it trailed BLAST+ in `megablast`, `blastp` and `blastn` (BLAST+ 18.7 s, LOSAT v0.1.0 211 s, LOSAT v0.2.0 4.59 s) and led only in `tblastx`, with differing output in `megablast` and `tblastx` ([Coming from LOSAT v0.1.0](from-losat-v0-1.md)).

## Speed

### Gapped alignment: many cells per instruction

Used in `blastn`, `dc-megablast`, `blastn-short`, `blastp`, `blastp-fast`, round 1 `psiblast`, `blastx` and `tblastn`—not `megablast`'s default greedy extension, `tblastx` or position-specific matrices (profiles: `psiblast` round 2+, `deltablast`, `rpsblast`, `rpstblastn`). BLAST+ fills one cell per step with a test, for score-only and traceback (building the alignment).

LOSAT handles 32 8-bit or 16 16-bit cells per AVX2 instruction, 16 or 8 with 128-bit (x86-64 SSSE3 and SSE4.1, ARM NEON, WebAssembly SIMD) and one elsewhere (and ARM `blastp`'s quick first pass), chosen automatically. Cells in the result score at or above the X-drop threshold (where BLAST stops extending); lower values cannot change kept cells. In that `blastn` run, gapped stages took BLAST+ about 650, LOSAT about 79 billion cycles (84% of saved cycles); ARM and non-AVX2 unmeasured.

### Protein word hits: scanned and tested in one pass

In `blastp` and (less so) `blastx`, BLAST+ buffers word hits and re-reads them for a second hit on the same diagonal (about 95% fail in one `blastp` job). LOSAT tests hits in the lookup table, eight per AVX2 step (128-bit without; one on ARM), without a per-hit branch; batched hits lie on distinct diagonals and passing hits extend in BLAST+'s order.

In development builds, this saved 20% to 38% of cycles in three of four `blastp` jobs (`blastx` standard-search share unknown). `blastp-fast` and `tblastx` test singly without unpredictable branches; `tblastn` computes 16 table places per AVX2 step (one elsewhere) without per-word branches where BLAST+ looks up translated words singly (1 human protein vs GRCh38, 1 thread, development build: BLAST+ 82, LOSAT 20 billion cycles).

### `megablast`: less waiting for memory

Applies to `megablast` with a few hundred thousand query letters or more on large databases (partly `dc-megablast`, `blastn`). BLAST+ tests a shared bit, reads a 64 MiB table randomly and follows chains; its source notes cache misses dominate. LOSAT keeps one exact bit per word, stores positions side by side in BLAST+'s order and uses prefetch (loading memory ahead). On 210 contigs vs `ref_prok_rep_genomes` (16 threads), scanning took BLAST+ 1,601, LOSAT 938 billion cycles (59%; 79% of saved cycles, 50% on `core_nt`); across the search, LOSAT ran 1.23 times the instructions in 0.63 of the cycles—waiting less, not computing less.

### `megablast`: eight bases at once in greedy extension

BLAST+ unpacks 2-bit bases and compares one per step. LOSAT keeps hit surroundings unpacked and compares eight bases per 64-bit step (not vector code), keeping BLAST+'s recurrence and order. This stage (also one pass per distance, not eight-base comparison alone) took LOSAT 59% of BLAST+'s cycles on `ref_prok_rep_genomes` and 57% on `core_nt` (16 threads); on 100 16S rRNAs vs a 16S database (development build), it dominated the search.

### Lists of alignments: looked up, not walked

Applies to `tblastn` with thousands of HSPs (high-scoring segment pairs) per chromosome (30,000 to 160,000 in one human repeat-protein test) and `tblastx` on genomes (not `tblastn` vs cDNA or bacteria). BLAST+ compares HSPs pairwise to chain and drop covered ones, at roughly square cost. LOSAT keeps HSPs sorted or in a tree, skipping only those too far away, with unchanged best partner or unable to cover the new one; the rest get BLAST+'s test in BLAST+'s order.

For 20 human proteins (`tblastn`, 16 threads), CPU time (all threads) rose from BLAST+ 179 s, LOSAT 68 s (2.7×) on zebrafish to BLAST+ 16,126 s, LOSAT 184 s (88×) on GRCh38 (2.3 times more letters: BLAST+ 90 times, LOSAT 2.7 times). The evidence points to these lists for most of this gap—from that jump and faster-than-linear growth—not `tblastn` generally (ordinary protein, development build, 3.6×: under a tenth of BLAST+'s time). In that `tblastx` run, joining was 96% of LOSAT's 236 s before its index.

### Threads: smaller units of work

- **`-subject`:** BLAST+ uses one thread; LOSAT uses all, even in one subject (`blastn`, two *E. coli* genomes, 16 threads: BLAST+ 22.1 s, LOSAT 1.06 s, 21×; BLAST+ 1 vs LOSAT 11 cores busy—CPU time divided by wall time).
- **One long database sequence:** BLAST+ uses one thread; LOSAT splits it (*E. coli*, 16 threads: the 2,000 `blastn` reads ran 15× to 23× faster, 2.1 to 2.8 times less CPU time, BLAST+ 1 vs LOSAT 7 to 8 cores).
- **`rpsblast`, `rpstblastn`:** BLAST+ `-mt_mode 0` assigns whole volumes (CDD has 29, largest an eighth); LOSAT shares one volume at a time by query or frame (1 to 16 threads: BLAST+ 7.0×, 7.2×, LOSAT 14×, 16×; `-mt_mode 1` unmeasured).
- **Single-thread stages:** LOSAT threads masking, lookup tables and some report writing where work allows; six of nine 1-to-16-thread searches scale alike.

Results return to one-thread order before hit lists.

### Other gains: matrices, masking, `makeblastdb` and short calls

In development builds, LOSAT computes composition matrices four at a time (2% of cycles saved in three `blastp` jobs, 11% in one) and masks nucleotides with lighter containers (5.5-Mb genome: BLAST+ 0.48, LOSAT 0.19 billion cycles). In `makeblastdb` (1 thread), BLAST+ builds object trees, encodes definition lines (FASTA headers) twice and handles residues singly; LOSAT encodes once and converts 64 nucleotides at once (v0.2.0: 3.8× Swiss-Prot to 8.8× UniRef50; unknown which gives more).

On small databases with many query letters, LOSAT masks and fills tables across threads where BLAST+ uses one (`megablast`, 210 contigs vs 0.3-million-letter resistance database, 16 threads: BLAST+ 0.71 s, LOSAT 0.08 s, 8.6×; BLAST+ 1.5 vs LOSAT 5.9 cores). In short calls, LOSAT opens the database once without an object manager; BLAST+ reopens it to report (Easyfig's `blastn`, 1 thread: BLAST+ 0.082 s, LOSAT 0.005 s; only for many sub-second calls).

## Memory

Peak memory counts mapped database pages the system can drop; private memory counts only process-owned memory. Never mix them.

### The database: read in pieces, not mapped

BLAST+ maps databases, counting touched pages in peak memory; sequence searches in LOSAT read up to 1 MiB blocks (longer ones whole) into reused buffers. On `core_nt` (`megablast`, 319 GB, 16 threads), private memory was close (BLAST+ 312, LOSAT 352 MiB)—lowering mostly reported peak. Both finish under hard limits (1 GiB `core_nt`, 0.5 GiB `ref_prok_rep_genomes`), though BLAST+ slows re-reading dropped pages (disk, unlimited vs 0.5 GiB: BLAST+ 94 to 191 s, LOSAT 48 to 63 s) and pays 521 MiB of `core_nt` page tables (mapping records). Not `rpsblast` or `rpstblastn` (LOSAT maps one volume, about 150 MiB).

### `tblastn` on long chromosomes: translated in pieces

In `tblastn` stage 1, BLAST+ holds six translated frames per chromosome per thread (two bytes per base); LOSAT shares one packed copy (quarter byte per base) and translates searched pieces. On 20 human proteins vs GRCh38 (16 threads): private BLAST+ 5,567, LOSAT 1,176 MiB, 21% (1/4.7). Holds above about 3 million bases; at 1 thread (50 proteins), LOSAT used more (BLAST+ 655, LOSAT 762 MiB).

### `megablast` with many reads: one shared search

On small databases with large query files (`megablast`: under 6 billion database letters, query over 10 MB, 2+ threads, `-db`, `-query` file), BLAST+ `-mt_mode 0` runs one 5-million-letter search per thread (`-mt_mode 2` unmeasured; `blastp`, `blastx`, `tblastn` similar). LOSAT shares one batch (about 5 million letters) and drops results between batches (files only, not pipes or multiple formats). On 1 million 150-nt reads vs 16S rRNA (16 threads, private): BLAST+ 5.0 GiB, LOSAT 279 MiB, 5.5% (1/18); under 0.5 GiB, BLAST+ took 100 parts (169 s), LOSAT ran whole on 16 threads (7.8 s).

### `rpsblast` and `rpstblastn`: one volume at a time

Under BLAST+ `-mt_mode 0`, each thread searches one volume with profile-row pointers, word-hit buffers and diagonal table (`-mt_mode 1` unmeasured); LOSAT maps one volume once, with small per-thread areas. 1 to 16 threads (private): `rpsblast` BLAST+ 72 to 635, LOSAT 126 to 214 MiB (34% (1/3.0) at 16 threads; higher at 1 thread partly from memory ready for all queries); `rpstblastn` BLAST+ 65 to 498, LOSAT 14 to 116 MiB (23% (1/4.3)).

### `makeblastdb` on genomes: half a byte per base

On genomes, BLAST+ holds a chromosome at one byte per letter plus copies; LOSAT uses half a byte. On GRCh38 (1 thread): peak BLAST+ 1,021, LOSAT 192 MiB, 19% (1/5.3). UniRef50 is close (private BLAST+ 504, LOSAT 446 MiB): both store one entry per sequence.

## Where LOSAT is not ahead

- **Many protein queries on parsed-ID databases** (NCBI or `makeblastdb -parse_seqids`): from about 3,000 `blastp` queries and tens of thousands in `blastp-fast` (less at 3,000 to 4,300), v0.2.0 holds results until done; BLAST+ writes 10,000-letter batches (`tblastn` also waits; unmeasured). Swiss-Prot private: 10,000 `blastp` BLAST+ 972, LOSAT 2,067 MiB (213%; 2.3× to 3.8× faster in series); 23,879 `blastp-fast` BLAST+ 667, LOSAT 3,131 MiB (469%; ten parts: LOSAT 448 MiB).
- **Private memory in 34 of 126 searches** (16 threads; under 20 MiB higher in 14), including seven of twelve standard searches—`dc-megablast` (BLAST+ 2,098, LOSAT 2,289 MiB), `megablast` (BLAST+ 277, LOSAT 333 MiB)—from read buffers and, in `megablast`, allocator memory (25 December 2026 build, just after v0.2.0).
- **`-subject` with many threads:** `tblastx` on three 1.9-Mb genomes (16 threads) peaked at BLAST+ 279, LOSAT 571 MiB (outputs differ on purpose, [Differences](differences.md#a-local--subject-search-of-tblastx-and-tblastn-uses--db_gencode)); three others peaked lower.
- **`rpstblastn` on one query:** a 300-kb segment vs CDD (16 threads) ran at 0.6× (BLAST+ 23.1 s, LOSAT 41.6 s), at most six frames per volume.
- **`megablast` on large databases:** 1.6× to 1.7×; both read the database per batch at BLAST+'s cuts (output-dependent).
- **`blastn-short` on GRCh38:** 1.1× (1 thread), 1.5× (16 threads); single word hits and ungapped extension dominate at similar cost (small databases, 16 threads: fly 4.2×, *E. coli* 22.5×).
- **`psiblast`, `rpsblast`, `rpstblastn` (1 thread):** 1.4×, 1.4×, 1.2× (`psiblast` 2.0× to 4.1× on small databases, 16 threads); [wide alignment](#gapped-alignment-many-cells-per-instruction) is unused for position-specific matrices (not profiled by stage).
- **`megablast` on millions of reads:** 1 to 10 million 150-nt reads vs 16S rRNA (16 threads); LOSAT took 4.4 to 5.3 times less CPU time, yet BLAST+ kept 11 to 14.5 cores busy, LOSAT about 4 (1.2× to 1.9×).
- **`dc-megablast` CPU time:** 100 fly cDNAs vs zebrafish (16 threads) ran 1.2× faster with more CPU time (BLAST+ 40.4 s, LOSAT 48.6 s).
- **Further cases:** [v0.2.0 release record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/release/v0.2.0.md#open-known-differences-at-v020) lists more (mostly development builds); slowest was `blastn -db` with non-default `-word_size 7` on mixed-length databases (pyani genomes, 16 threads, development build: BLAST+ 61.4 s, LOSAT 1,235 s, 20× slower; pyani: 1.7× faster in v0.2.0, [Inside published tools](performance.md#inside-published-tools)).
- **WebAssembly:** slower than native LOSAT ([WebAssembly](performance.md#webassembly)).

## How we know

Unless noted, numbers compare LOSAT v0.2.0 (`6739af03d`) and BLAST+ 2.17.0 on two Xeon Gold 6338 CPUs (AVX2), with matching output except where stated. Marked development-build numbers come from pre-v0.2.0 builds (plus a 25 December 2026 build for `megablast`'s allocator). Inputs and tables: [v0.2.0 benchmark report](https://github.com/satoshikawato/LOSAT/blob/main/benchmarks/v0.2.0/README.md).
