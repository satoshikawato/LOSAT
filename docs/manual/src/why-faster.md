# Why LOSAT is faster and uses less memory

LOSAT runs the same algorithm as NCBI BLAST+ and makes the same decisions, so it writes the same alignments. It finishes sooner and uses less memory by changing how the computer executes those steps, not what the algorithm decides.

| Cause | Matters most in | Example |
| --- | --- | --- |
| [Wide gapped alignment](#gapped-alignment-many-cells-per-instruction) | `blastn`, `blastp`, `blastx`, `tblastn` | `blastn` (development build): BLAST+ about 650, LOSAT about 79 billion cycles |
| [Protein word hits](#protein-word-hits-scanned-and-tested-in-one-pass) | `blastp`, `tblastn`, `blastx` | `blastp` (development build): LOSAT 3.0× to 3.4× fewer cycles than BLAST+ |
| [Memory waits in `megablast`](#megablast-less-waiting-for-memory) | `megablast` on large databases | `megablast`, `ref_prok_rep_genomes`: BLAST+ 47.5 s, LOSAT 29.1 s |
| [Lists of alignments](#lists-of-alignments-looked-up-not-walked) | `tblastn` (human genome), `tblastx` | `tblastn` CPU time: BLAST+ 16,126 s, LOSAT 184 s |
| [Smaller units of work](#threads-smaller-units-of-work) | `-subject`, one-sequence `-db`, `rpsblast`, `rpstblastn` | `blastp -subject`: BLAST+ 132 s, LOSAT 2.86 s |
| [Database read in pieces](#the-database-read-in-pieces-not-mapped) | `-db` sequence searches | `megablast`, `core_nt` peak: BLAST+ 245 GiB, LOSAT 393 MiB |
| [`tblastn` translated in pieces](#tblastn-on-long-chromosomes-translated-in-pieces) | `tblastn` on long chromosomes | `tblastn`, human genome private: BLAST+ 5,567 MiB, LOSAT 1,176 MiB |
| [One shared search for many reads](#megablast-with-many-reads-one-shared-search) | `megablast` with many reads | `megablast`, 1 million reads private: BLAST+ 5.0 GiB, LOSAT 279 MiB |

Across 126 searches at 16 threads, LOSAT had a median speedup of 3.1× over BLAST+. Its median private memory was 66% (1/1.5) of BLAST+'s. Its median peak memory was 22% (1/4.6) of BLAST+'s. Gains depend on the search, and full tables appear in [Threads, speed and memory](performance.md).

Two published figures are not typical: `tblastn`'s 22× at 1 thread and 85× at 16 threads belong to the human genome. Other `tblastn` searches at 16 threads ran 2.3× to 12× faster. Seven of the eight searches behind `blastn`'s 16× median test simulated reads against a one-sequence *E. coli* database where BLAST+ uses one thread. Against SILVA, `blastn` was 2.4× faster, and `dc-megablast`'s 15× median has the same reason.

## What stays the same

LOSAT ports NCBI BLAST+'s algorithm step by step and takes the same decisions. It finds the same word hits, applies the same rules, cutoffs, and statistics in the same order, and keeps the same alignments. Its output matches BLAST+ apart from [Differences from NCBI BLAST+](differences.md). LOSAT uses no approximate method and never drops a hit BLAST+ keeps.

LOSAT omits a step only when it cannot change the result, such as comparing alignments too far apart to join. A faithful port may still choose memory layout, instruction width, list lookup, thread units, and file reading. Every gain below comes from those choices or from avoiding repeated work.

The programming language alone does not explain the gain. LOSAT v0.1.0 was also in Rust, yet it trailed BLAST+ in three of four searches in [Coming from LOSAT v0.1.0](from-losat-v0-1.md). In `blastn` at 16 threads, BLAST+ ran with `-db` in 18.7 seconds and LOSAT v0.1.0 ran with `-subject` in 211 seconds. LOSAT v0.2.0 ran that `-subject` search in 4.59 seconds.

## Speed

### Gapped alignment: many cells per instruction

Wide gapped alignment matters in `blastn`, `dc-megablast`, `blastn-short`, `blastp`, `blastp-fast`, round 1 of `psiblast`, `blastx`, and `tblastn`. To extend a hit with gaps, BLAST fills a matrix whose cells hold the best score ending there. BLAST+ computes these cells one after another with a test per cell. It runs twice: first for score alone, and again for reported hits in traceback, which recovers the alignment itself.

LOSAT fills many cells at once with wide instructions. With AVX2 on x86-64, one instruction handles 16 or 32 cells. With 128-bit instructions on older x86-64, ARM NEON, or WebAssembly SIMD, it handles half as many. Elsewhere, and in `blastp`'s quick first pass on ARM, it runs one cell at a time, chosen automatically.

The output matches because every cell in the final alignment scores at or above the X-drop threshold, where BLAST gives up an extension. Anything LOSAT computes differently lies below that threshold, so it cannot win or change kept cells. We timed 31,168 fly cDNAs against a 3-Mb genome in `blastn` at 16 threads on a development build. Gapped stages took BLAST+ about 650 billion cycles and LOSAT about 79 billion, an 8.3× speedup giving 84% of saved cycles.

Wide alignment does not act in `megablast`'s default greedy extension or in `tblastx`, which has no gapped alignment. It is also unused with position-specific matrices in `psiblast` from round 2, `deltablast`, `rpsblast`, and `rpstblastn`. Speed against BLAST+ was not measured on ARM or CPUs without AVX2.

### Protein word hits: scanned and tested in one pass

Protein word scanning matters most in `blastp` and `tblastn`. In `blastp`, BLAST+ copies a database stretch's word hits into a buffer, then reads them back to check each hit. It tests whether a second hit fell close enough on the same diagonal. A diagonal is a fixed offset between query and database positions linking hits in one ungapped alignment.

Nearly all hits fail that test, about 95% in one `blastp` job, causing a branch the processor cannot foresee. Such a branch costs more than the test itself. LOSAT avoids the buffer and tests hits directly in the lookup table without per-hit branches. It checks eight hits at once with AVX2, uses 128-bit batches without it, and checks singly on ARM.

The result matches because each hit touches only its own diagonal, batched hits lie on different diagonals, and passing hits extend in BLAST+'s order. In `blastp` development builds, this stage took LOSAT 3.0× to 3.4× fewer CPU cycles than BLAST+.

In `tblastn`, BLAST+ looks up translated words singly with a test per word. LOSAT finds 16 table places per AVX2 step, or singly elsewhere, and lists matching words without per-word branches. On one human protein against the human genome GRCh38 at 1 thread on a development build, this took BLAST+ 82 billion cycles and LOSAT 20 billion. The whole search took BLAST+ 45.0 seconds and LOSAT 12.6 seconds.

In `blastx`, LOSAT uses `blastp`'s batched scan with less gain, while `blastp-fast` and `tblastx` test hits singly without branches the processor cannot foresee.

### `megablast`: less waiting for memory

Memory waits matter most in `megablast` with a few hundred thousand query letters or more on a large database, and partly in `dc-megablast` and `blastn`. For each database word, BLAST+ checks a presence bit shared by many words. When that bit is set, it reads a 64-MiB table randomly and follows a chain of random reads per hit. BLAST+'s source notes that cache misses dominate run time for such tables.

LOSAT keeps one exact presence bit per word so misses stop immediately. Matching query positions sit side by side instead of along a chain. LOSAT also uses prefetch, asking the processor to load upcoming memory locations ahead of time. Because positions arrive in BLAST+'s order, output stays identical.

On 210 bacterial contigs against `ref_prok_rep_genomes` at 16 threads, scanning took BLAST+ 1,601 billion cycles and LOSAT 938 billion. Across the search, LOSAT ran 1.23 times BLAST+'s instructions in 0.63 of its cycles. It waits less, it does not compute less. The whole search took BLAST+ 47.5 seconds and LOSAT 29.1 seconds.

### `megablast`: eight bases at once in greedy extension

Greedy extension matters most in `megablast` when sequences are related, such as 16S ribosomal RNAs against a 16S database. BLAST+ unpacks bases from the 2-bit database and compares one base per step. LOSAT keeps hit surroundings unpacked and compares eight bases in one 64-bit operation, not vector code. It computes the same greedy alignment scores in the same order, so alignments match.

This stage took LOSAT 59% of BLAST+'s cycles on `ref_prok_rep_genomes`. On `core_nt`, LOSAT needed 57% of BLAST+'s cycles. Eight-base comparisons do not give those shares alone, because LOSAT also uses one pass per distance.

### Lists of alignments: looked up, not walked

Alignment lists matter most in `tblastn` when one protein gets thousands of hits on one chromosome, as on the human genome, and in `tblastx` between genomes. They do not matter in `tblastn` against cDNA or bacteria. After extension, BLAST collects HSPs, or high-scoring segment pairs, each one local alignment. BLAST+ walks that list and compares HSPs pairwise to chain them and drop covered ones.

Ten times as many HSPs bring roughly ten times as many checks per hit, so work grows roughly with the square of the count. Repeat-family proteins reached 30,000 to 160,000 HSPs on one human chromosome. LOSAT keeps HSPs sorted or in a tree, checking only hits that can interact. Every skipped HSP is too far away, has an unchanged best partner, or cannot cover the hit; the rest get BLAST+'s test in order.

CPU time, the sum of time across all threads, shows this gap. For 20 human proteins in `tblastn` at 16 threads on the zebrafish genome, BLAST+ took 179 seconds and LOSAT took 68 seconds (2.7×). On the human genome, with 2.3 times as many letters, BLAST+ took 16,126 seconds and LOSAT took 184 seconds (88×). CPU time grew 90 times in BLAST+ and 2.7 times in LOSAT.

The evidence points to these lists for most of this gap, from that jump and because list work grows faster than the hit count. This does not hold for `tblastn` in general. For one ordinary protein in a development build, alignment lists took under a tenth of BLAST+'s time.

In `tblastx` on two bacterial genomes at 1 thread in development builds, BLAST+ took 752 seconds. An early LOSAT build joining HSPs in BLAST+'s way took 236 seconds, spending 96% of its own time joining. Adding LOSAT's first index lowered that time to 27.4 seconds.

### Threads: smaller units of work

Finer thread units matter whenever `-num_threads` exceeds one and BLAST+'s units leave cores idle. CPU time divided by wall time gives the cores kept busy.

- **Local `-subject` searches.** With `-subject`, BLAST+ uses one thread, while LOSAT uses all and splits even one long subject. On 3,000 human against 6,600 yeast proteins in `blastp -subject` at 16 threads, BLAST+ took 132 seconds and LOSAT took 2.86 seconds (46×). BLAST+ kept 1 core busy while LOSAT kept 15 cores busy with 3.1 times less CPU time.
- **One long database sequence.** BLAST+ searches one sequence on one thread, while LOSAT splits it across threads. On 20 fly cDNAs against the one-sequence *E. coli* genome in `tblastx` at 16 threads, BLAST+ took 7.12 seconds and LOSAT took 0.56 seconds (12.7×). BLAST+ kept 1 core busy while LOSAT kept 9.8, with 1.3 times less CPU time.
- **Profile databases in `rpsblast` and `rpstblastn`.** Under `-mt_mode 0`, BLAST+ gives each thread whole volumes, and the largest of CDD's 29 volumes holds an eighth of the data. LOSAT searches one volume at a time, assigning single queries or frames to free threads. From 1 to 16 threads on CDD, `rpsblast` scaled 7.0× in BLAST+ and 14× in LOSAT. In `rpstblastn`, scaling was 7.2× in BLAST+ and 16× in LOSAT, while `-mt_mode 1` was not measured.
- **Single-thread stages.** When splitting by database, BLAST+ masks queries, builds tables, and writes reports on one thread. LOSAT threads masking, tables, and some report writing where work allows, though not in every program or format. In large searches this is small, and six of nine 1-to-16-thread searches scaled alike.

Dividing work into smaller pieces never changes the reported alignments. Before hits enter hit lists, LOSAT restores every thread's results to one-thread order.

### Database creation, small databases and short calls

Building databases with `makeblastdb` runs on one thread in both programs. BLAST+ builds an object tree per sequence, encodes each FASTA definition line twice, and handles letters singly. LOSAT encodes each definition line once and converts 64 nucleotides at once. LOSAT ran 3.8× faster than BLAST+ on Swiss-Prot and 8.8× on UniRef50, though which change gives more is not known.

When many query letters search a small database, query preparation takes a large part of the run. BLAST+ reads, masks, and builds tables on one thread, while LOSAT masks and fills tables across threads at lower cost. On 5.5 million contig letters against a 0.3-million-letter resistance database in `megablast` at 16 threads, BLAST+ took 0.71 seconds and LOSAT took 0.08 seconds (8.6×). About 2.2 times less CPU time helped, while BLAST+ kept 1.5 cores busy and LOSAT kept 5.9.

Start-up cost matters only in pipelines running many calls well under a second each. BLAST+ opens the database a second time for the report, while LOSAT opens it once without an object manager. On Easyfig's `blastn` call at 1 thread, BLAST+ took 0.082 seconds and LOSAT took 0.005 seconds.

## Memory

Peak memory and private memory measure different things and must never be mixed. Peak memory is the largest resident memory reported, including mapped database files the system can drop when memory gets tight. Private memory excludes mapped files and counts only memory owned by the process.

### The database: read in pieces, not mapped

Reading databases in pieces matters in `-db` sequence searches, except `rpsblast` and `rpstblastn`, where LOSAT maps one profile volume of about 150 MiB. BLAST+ maps database files into memory, so every touched page counts in peak memory until reclaimed. LOSAT reads blocks up to 1 MiB, or longer sequences whole, into reused buffers. Both read the same bytes, so output matches.

On the 319-GB `core_nt` database in `megablast` at 16 threads, peak memory was 245 GiB for BLAST+ and 393 MiB for LOSAT. Private memory was close: BLAST+ used 312 MiB and LOSAT used 352 MiB. Reading in pieces therefore lowers mostly reported peak memory, not what BLAST+ needs.

Both programs finish under hard limits such as 0.5 GiB on `ref_prok_rep_genomes` or 1 GiB on `core_nt`. Reading `ref_prok_rep_genomes` from disk without a limit took BLAST+ 94 seconds and LOSAT 48 seconds. Under a 0.5-GiB limit, BLAST+ slowed to 191 seconds because it re-read dropped pages, while LOSAT took 63 seconds. Mapping `core_nt` also costs BLAST+ 521 MiB for the system's mapping record.

### `tblastn` on long chromosomes: translated in pieces

Translating chromosomes in pieces matters in `tblastn` for sequences above about 3 million bases. In its first stage, BLAST+ holds all six translated frames of a whole chromosome per thread at two bytes per base. LOSAT shares one packed nucleotide copy at a quarter byte per base across threads and translates each piece on demand. Every reading frame translates identically, so reported alignments match.

On 20 human proteins against GRCh38 at 16 threads, private memory was 5,567 MiB for BLAST+ and 1,176 MiB for LOSAT, or 21% (1/4.7). At 1 thread with 50 proteins, LOSAT used more: BLAST+ used 655 MiB and LOSAT used 762 MiB.

### `megablast` with many reads: one shared search

Sharing one search matters in `megablast` for a large query file against a small `-db` database on multiple threads. Below 6 billion database letters and above 10 MB of queries, BLAST+'s default `-mt_mode 0` runs one 5-million-letter search per thread with separate tables and results. BLAST+ applies this rule with other limits in `blastp`, `blastx`, and `tblastn`, while `-mt_mode 2` was not measured.

LOSAT shares one batch of at most about 5 million query letters across threads. It writes and drops each batch's results in order before loading the next, keeping output identical. This requires `-query` to name a file rather than a pipe, and LOSAT holds all results when multiple formats are requested.

On 1 million 150-nucleotide reads against 16S rRNA at 16 threads, private memory was 5.0 GiB for BLAST+ and 279 MiB for LOSAT, or 5.5% (1/18). Under a 0.5-GiB limit on those reads, BLAST+ needed 100 parts and 169 seconds. LOSAT ran the whole file on 16 threads in 7.8 seconds.

### `rpsblast` and `rpstblastn`: one volume at a time

Sharing volumes matters in multi-threaded `rpsblast` and `rpstblastn` searches on multi-volume databases like CDD. Under `-mt_mode 0`, each BLAST+ thread searches one volume with its own profile-row pointers, word-hit buffers, and diagonal table sized for that volume. LOSAT maps one volume once for all threads, leaving each thread a small working area. Each volume is searched identically, while `-mt_mode 1` was not measured.

In standard `rpsblast` on CDD from 1 to 16 threads, BLAST+'s private memory grew from 72 to 635 MiB. LOSAT grew from 126 to 214 MiB, or 34% (1/3.0) at 16 threads. At 1 thread, LOSAT used more private memory, partly because it kept memory ready for every query at once.

### `makeblastdb` on genomes: half a byte per base

Compact storage matters in `makeblastdb` on large genomes, though not on protein databases like UniRef50. BLAST+ holds a chromosome at one byte per letter plus extra copies, while LOSAT stores nucleotides at half a byte from the start. Both build the database from the same sequences.

On GRCh38, peak memory was 1,021 MiB for BLAST+ and 192 MiB for LOSAT, or 19% (1/5.3). On UniRef50, private memory is close because both keep one table entry per sequence.

## Where LOSAT is not ahead

- **Many protein queries on parsed-ID databases.** On NCBI databases or `makeblastdb -parse_seqids`, LOSAT v0.2.0 holds all results until the end while BLAST+ writes 10,000-letter batches. This raises LOSAT's private memory from about 3,000 `blastp` queries: 10,000 proteins against Swiss-Prot took BLAST+ 972 MiB and LOSAT 2,067 MiB (213%). In `blastp-fast` with tens of thousands of queries, 23,879 proteins took BLAST+ 667 MiB and LOSAT 3,131 MiB (469%), which splitting the query file lowers.
- **Higher private memory in 34 of 126 searches.** At 16 threads, LOSAT used more private memory in 34 of 126 searches, including seven of twelve standard searches. One reason is that LOSAT's read buffers count as private memory while BLAST+ reads mapped files. In standard `megablast`, BLAST+ used 277 MiB and LOSAT used 333 MiB, mostly from free memory the allocator retains per thread.
- **Local `-subject` searches with many threads.** Running `-subject` with many threads can use more memory in LOSAT than BLAST+'s single thread. On three 1.9-Mb genomes in `tblastx` at 16 threads, peak memory was 279 MiB for BLAST+ and 571 MiB for LOSAT. Outputs differ on purpose as noted in [Differences](differences.md#a-local--subject-search-of-tblastx-and-tblastn-uses--db_gencode), while three other `-subject` searches peaked lower.
- **`rpstblastn` on one query.** On one 300-kb segment against CDD at 16 threads, BLAST+ took 23.1 seconds while LOSAT took 41.6 seconds (0.6×). One query has at most six reading frames, leaving six pieces for 16 threads per volume.
- **`megablast` against large databases.** On large databases, `megablast` is 1.6× to 1.7× faster in LOSAT. Both read the whole database per query batch, and LOSAT must match BLAST+'s batch cuts because output can depend on them.
- **`blastn-short` against the human genome.** On GRCh38, `blastn-short` ran 1.1× faster at 1 thread and 1.5× at 16 threads. Nearly all its time goes into single word hits and ungapped extensions at similar cost. Against smaller databases at 16 threads, LOSAT keeps more threads busy, reaching 4.2× on the fly genome and 22.5× on one *E. coli* genome.
- **Profile searches at 1 thread.** At 1 thread, `psiblast` ran 1.4× faster than BLAST+, `rpsblast` ran 1.4× faster, and `rpstblastn` ran 1.2× faster. Position-specific matrix searches do not use LOSAT's [wide alignment code](#gapped-alignment-many-cells-per-instruction), though no stage profile shows what drives the remaining time. On small databases at 16 threads, `psiblast` reached 2.0× to 4.1×.
- **`megablast` with millions of short reads.** On 1 to 10 million 150-nucleotide reads against 16S rRNA at 16 threads, LOSAT ran 1.2× to 1.9× faster. LOSAT used 4.4 to 5.3 times less CPU time, yet BLAST+ kept 11 to 14.5 cores busy while LOSAT kept about 4 of 16.
- **`dc-megablast` CPU time on zebrafish.** On 100 fly cDNAs against zebrafish at 16 threads, LOSAT finished 1.2× faster by the clock yet used more CPU time. BLAST+ spent 40.4 seconds while LOSAT spent 48.6 seconds.
- **Further cases in the v0.2.0 release record.** The [v0.2.0 release record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/release/v0.2.0.md#open-known-differences-at-v020) lists other cases, mostly from development builds, including slow `blastn -db` runs with non-default `-word_size 7` on mixed-length databases. On the pyani genomes at 16 threads in a development build, BLAST+ took 61.4 seconds and LOSAT took 1,235 seconds (20× slower). With its own options in v0.2.0, pyani ran 1.7× faster in [Inside published tools](performance.md#inside-published-tools).
- **WebAssembly builds.** Running LOSAT in WebAssembly is slower than the native program, as described in [WebAssembly](performance.md#webassembly).

## How we know

Unless noted, numbers compare LOSAT v0.2.0 (`6739af03d`) against BLAST+ 2.17.0 on two Xeon Gold 6338 CPUs with AVX2, with matching output unless stated. Marked development-build numbers come from builds before v0.2.0. The allocator profile for `megablast`'s private memory comes from a build of 25 December 2026, just after v0.2.0. Full inputs and tables appear in the [v0.2.0 benchmark report](https://github.com/satoshikawato/LOSAT/blob/main/benchmarks/v0.2.0/README.md).
