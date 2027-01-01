<!-- description: See why LOSAT is faster and uses less memory than NCBI BLAST+ with the same alignments. It explains SIMD, indexing, block reads, and where LOSAT is not ahead. -->

# Why LOSAT is faster and uses less memory

LOSAT runs the same algorithm as NCBI BLAST+ and makes the same decisions, so it writes the same alignments. It usually finishes sooner and uses less memory, because it changes how the computer carries out the steps, not what the algorithm decides. The searches where it is not ahead are [listed below](#where-losat-is-not-ahead).

<img src="images/why-summary.svg" alt="Six steps of a search, BLAST+ on the left and LOSAT on the right: work on one thread or in a few large parts, against many small parts; lookup tables in every thread, against one set for all threads; database pages that add up in memory, against blocks that are replaced; one word hit or word at a time, against 8 hits or 16 words; one matrix cell at a time, against 16 or 32; alignments compared with nearly all the others, against only those that can matter. Both end in the same alignments. Median of 126 searches at 16 threads: LOSAT is 3.1× as fast, with 66% of BLAST+'s private memory and 22% of its peak memory" width="100%">

**Six differences, roughly in the order of a search.** Each row describes the searches named in it, with BLAST+ in its default thread mode and LOSAT on a processor with AVX2. In other searches the difference may be small or absent, so the gain depends on the search. The second and third row save mainly memory, the others mainly time. Peak memory also counts database files that the system keeps in memory and can drop when memory gets tight. The small pictures are sketches, not measurements. The alignments are the same, apart from the cases listed in [Differences from NCBI BLAST+](differences.md).

| Cause | Matters most in | Example |
| --- | --- | --- |
| [Wide gapped alignment](#gapped-alignment-many-cells-per-instruction) | `blastn`, `blastp` | This step in `blastn` (development build): BLAST+ about 650, LOSAT about 79 billion cycles |
| [Protein word hits](#protein-word-hits-scanned-and-tested-in-one-pass) | `blastp`, `tblastn`, `blastx` | This step in `blastp` (development build): LOSAT 3.0× to 3.4× fewer cycles than BLAST+ |
| [Memory waits in `megablast`](#megablast-less-waiting-for-memory) | `megablast` on large databases | `megablast`, `ref_prok_rep_genomes`: BLAST+ 47.5 s, LOSAT 29.1 s |
| [Lists of alignments](#lists-of-alignments-looked-up-not-walked) | `tblastn` (human genome), `tblastx` | `tblastn` CPU time: BLAST+ 16,126 s, LOSAT 184 s |
| [Smaller units of work](#threads-smaller-units-of-work) | `-subject`, one-sequence `-db`, `rpsblast`, `rpstblastn` | `blastp -subject`: BLAST+ 132 s, LOSAT 2.86 s |
| [Database read in pieces](#the-database-read-in-pieces-not-mapped) | `-db` sequence searches | `megablast`, `core_nt`, peak memory: BLAST+ 245 GiB, LOSAT 393 MiB |
| [`tblastn` translated in pieces](#tblastn-on-long-chromosomes-translated-in-pieces) | `tblastn` on long chromosomes | `tblastn`, human genome, private memory: BLAST+ 5,567 MiB, LOSAT 1,176 MiB |
| [One shared search for many reads](#megablast-with-many-reads-one-shared-search) | `megablast` with many reads | `megablast`, 1 million reads, private memory: BLAST+ 5.0 GiB, LOSAT 279 MiB |

Across 126 searches at 16 threads, LOSAT had a median speedup of 3.1× over BLAST+. Its median private memory was 66% (1/1.5) of BLAST+'s. Its median peak memory was 22% (1/4.6) of BLAST+'s. Gains depend on the search, and full tables appear in [Threads, speed and memory](performance.md).

Some published figures are not typical. The 22× of `tblastn` at 1 thread and its 85× at 16 threads belong to the human genome. Against other databases, `tblastn` ran 2.3× to 12× faster at 16 threads.

The 16× median of `blastn` comes from eight searches, and seven of them search a database that holds a single *E. coli* genome. BLAST+ searches one sequence with one thread, while LOSAT shares it among all threads. The 15× median of `dc-megablast` has the same reason. Against the many sequences of SILVA, `blastn` was 2.4× faster.

## What stays the same

LOSAT ports NCBI BLAST+'s algorithm step by step and takes the same decisions. It finds the same word hits, applies the same rules, cutoffs, and statistics in the same order, and keeps the same alignments. Its output is the same as BLAST+'s, apart from the cases listed in [Differences from NCBI BLAST+](differences.md). LOSAT uses no approximate method and never drops a hit BLAST+ keeps.

LOSAT leaves out a step only when that step cannot change the result. For example, it does not compare two alignments that lie too far apart to be joined.

The algorithm leaves other things open: how data lie in memory, how many values one instruction handles, how a list is searched, which thread does which part, and how files are read. Every gain below comes from one of these choices, or from not doing the same work twice.

The programming language alone does not explain the gain. LOSAT v0.1.0 was also in Rust, yet it trailed BLAST+ in three of four searches in [Coming from LOSAT v0.1.0](from-losat-v0-1.md). In `blastn` at 16 threads, BLAST+ ran with `-db` in 18.7 seconds and LOSAT v0.1.0 ran with `-subject` in 211 seconds. LOSAT v0.2.0 ran that `-subject` search in 4.59 seconds.

## Speed

### Gapped alignment: many cells per instruction

LOSAT computes gapped alignments many cells at a time in `blastn`, `dc-megablast`, `blastn-short`, `blastp`, `blastp-fast`, round 1 of `psiblast`, `blastx`, and `tblastn`. This brings most in `blastn` and `blastp`.

To extend a hit with gaps, BLAST fills a matrix. Each cell holds the best score of an alignment that ends at one query position and one database position. BLAST+ computes these cells one after another, with a test per cell. It does so twice: first for the score alone, and later again to recover the alignment itself, a step called traceback.

LOSAT fills many cells at once with wide instructions. With AVX2 on x86-64, one instruction handles 16 or 32 cells. With 128-bit instructions on older x86-64, ARM NEON, or WebAssembly SIMD, it handles half as many. On other processors it computes one cell at a time. LOSAT picks the form that fits the processor by itself.

<img src="images/why-gapped-alignment.svg" alt="The alignment matrix being filled: BLAST+ works on one cell in a step, LOSAT on 16 neighboring cells of the same row" width="100%">

**Filling the matrix.** Drawn as in `blastp`, with 16 cells per instruction. Both programs keep the same cells. A step of LOSAT takes longer than a step of BLAST+, so the gain is smaller than 16×.

BLAST gives up an extension when its score falls too far below the best score so far. This limit is called the X-drop. Every cell that takes part in the result scores at or above the limit. What LOSAT computes differently lies below it, so it can neither win nor change which cells are kept, and the output is the same.

We measured `blastn` with 31,168 fly cDNAs against 3 Mb of a fly chromosome at 16 threads, with a development build. The two gapped stages took BLAST+ about 650 billion processor cycles and LOSAT about 79 billion (8.3×). A cycle is one tick of the processor's clock, so cycles measure computing time. These two stages gave 84% of all the cycles saved in that search.

Wide alignment does not act in `megablast`'s default greedy extension or in `tblastx`, which has no gapped alignment. It is also unused with position-specific matrices in `psiblast` from round 2, `deltablast`, `rpsblast`, and `rpstblastn`. Speed against BLAST+ was not measured on ARM or CPUs without AVX2.

### Protein word hits: scanned and tested in one pass

Protein word scanning matters most in `blastp` and `tblastn`. In `blastp`, BLAST+ copies the word hits of a stretch of the database into a buffer, then reads them back and tests each one. The test asks whether an earlier hit lies close enough on the same diagonal. Two hits are on the same diagonal when an alignment without gaps can hold both.

Nearly all hits fail that test, about 95% in one `blastp` job. They fail for one of two reasons: the earlier hit is too far away, or the two hits overlap. The reason changes from hit to hit, so the processor often guesses the next step wrong. A wrong guess costs more than the test itself.

LOSAT uses no buffer. It tests the hits where they already stand, in the lookup table that lists the query positions of each word. The test is written so that the processor has nothing to guess for each hit. With AVX2, LOSAT tests eight hits at once. Without AVX2 it uses 128-bit batches, and on ARM it tests one hit at a time. [In a browser](how-browser.md), it uses 128-bit batches on every processor, even one with AVX2.

<img src="images/why-protein-word-hits.svg" alt="Word hits in the lookup table: BLAST+ copies them to a buffer and tests them one at a time, LOSAT tests eight at a time in the table" width="100%">

**Testing word hits in `blastp`.** Three successive words of a database protein. Each square is one word hit: a query position that has this word or a similar one. Drawn with AVX2. The same hits pass in both programs.

The result is the same because a hit changes only the record of its own diagonal. Hits that are tested together lie on different diagonals, and the hits that pass are extended in BLAST+'s order. In four `blastp` searches with a development build, this stage took LOSAT 3.0× to 3.4× fewer cycles than BLAST+.

`tblastn` has to look up every word of the translated database. BLAST+ takes one word at a time, with a test for each. At the default word size of 3, with AVX2 on x86-64, with NEON on 64-bit ARM, or in WebAssembly, LOSAT works out where 16 words stand in the lookup table at once, and it lists those that have hits without a guess for each word. On other processors, such as older x86-64 without AVX2, it lists them one word at a time, but also without a guess for each. In every case the words come out in BLAST+'s order, so the hits are the same.

We measured one human protein against the human genome (GRCh38) at 1 thread, with a development build. The search ran on an x86-64 processor with AVX2. This step took BLAST+ 82 billion cycles and LOSAT 20 billion. The whole search took BLAST+ 45.0 seconds and LOSAT 12.6 seconds.

`blastx` uses the same batches as `blastp`, with less gain. `blastp-fast` and `tblastx` test one hit at a time, but also in a form that leaves the processor nothing to guess.

### `megablast`: less waiting for memory

Memory waits matter most in `megablast` with a few hundred thousand query letters or more on a large database, and partly in `dc-megablast` and `blastn`. A processor reads its own small cache quickly, but it waits long for a value that is only in main memory.

For each database word, BLAST+ first checks a bit that tells whether a query may contain the word. Many words share one such bit. If it is set, BLAST+ reads a random place in a 64-MiB table and then follows a chain of further random reads, one per hit. A comment in BLAST+'s source says that waits of this kind, called cache misses, dominate the run time with such tables.

LOSAT keeps one exact bit per word, so a word that is in no query needs no further read. All query positions of one word stand side by side, so they are read together instead of along a chain. LOSAT also uses prefetch, asking the processor to load upcoming memory locations ahead of time. Because positions arrive in BLAST+'s order, output stays identical.

<img src="images/why-megablast-memory.svg" alt="The memory reads for a word with three hits: BLAST+ makes four reads that follow one another through two tables, LOSAT makes two that it asks for ahead of time" width="100%">

**Reading the hits of one word.** The filled square in the top row is the word just read from the database. It occurs three times in the queries. The numbers count the reads after the presence bit. In BLAST+ the fourth read only finds the end of the chain.

On 210 bacterial contigs against `ref_prok_rep_genomes` at 16 threads, scanning took BLAST+ 1,601 billion cycles and LOSAT 938 billion. Across the search, LOSAT ran 1.23 times BLAST+'s instructions in 0.63 of its cycles. It waits less, it does not compute less. The whole search took BLAST+ 47.5 seconds and LOSAT 29.1 seconds.

### `megablast`: eight bases at once in greedy extension

Greedy extension matters most in `megablast` when sequences are related, such as 16S ribosomal RNAs against a 16S database. `megablast` follows identical bases until they differ, and then tries the next number of differences. The database packs four bases into one byte, and BLAST+ unpacks and compares one base per step. LOSAT keeps the surroundings of a hit unpacked and compares eight bases with one ordinary 64-bit operation. It follows the same rules in the same order, so the alignments are the same.

<img src="images/why-greedy-eight-bases.svg" alt="Eight bases of a query and a database sequence that first differ at the sixth: BLAST+ unpacks and compares one base per step and needs six steps, LOSAT compares eight unpacked bases in one step" width="100%">

**Following identical bases.** Both programs stop at the sixth base, the first one that differs. The gain of the whole stage is far smaller than 8×: in the two searches below, LOSAT took 59% and 57% of BLAST+'s cycles.

With the 210 contigs of the last section, this stage took LOSAT 59% of BLAST+'s cycles on `ref_prok_rep_genomes`. On `core_nt` it took 57%. The eight-base comparison does not give all of that. LOSAT also handles each number of differences in a single pass.

### Lists of alignments: looked up, not walked

Alignment lists matter most in `tblastn` when one protein has thousands of alignments on one chromosome, as proteins of repeat families have on the human genome, and in `tblastx` between genomes. They do not matter in `tblastn` against cDNA or bacteria. After extension, BLAST collects HSPs, or high-scoring segment pairs, each one local alignment. BLAST+ goes through that list and compares the HSPs with one another, to join them into chains and to drop those that another one covers.

With ten times as many HSPs, each HSP has about ten times as many others to be compared with. The whole work then grows about a hundred times. In one test, proteins of repeat families had 30,000 to 160,000 HSPs on one human chromosome.

LOSAT keeps the HSPs sorted or in a tree, and looks only at those that can matter. An HSP that it skips is too far away, has an unchanged best partner, or cannot cover the other one. The rest get BLAST+'s test in BLAST+'s order, so the result is the same.

<img src="images/why-hsp-lists.svg" alt="One HSP among many on a chromosome: BLAST+ compares it with nearly all the others, LOSAT with a few near it. CPU time from zebrafish to human grows from 179 to 16,126 seconds in BLAST+ and from 68 to 184 seconds in LOSAT" width="100%">

**One HSP and its comparisons.** The dot is one HSP, the thick strokes are the others, and each thin line is one comparison. The bars show the searches described below, at 16 threads and on one scale for both programs. The human genome has 2.3 times as many letters as the zebrafish genome.

CPU time, the sum of the time of all threads, shows this growth. We searched the same 20 human proteins with `tblastn` at 16 threads against two genomes. On the zebrafish genome, BLAST+ needed 179 seconds of CPU time and LOSAT 68 seconds (2.7×). The human genome has 2.3 times as many letters. There, BLAST+ needed 16,126 seconds of CPU time and LOSAT 184 seconds (88×). The CPU time grew 90 times in BLAST+ and 2.7 times in LOSAT.

The evidence points to these lists for most of this gap, because the work on them is what grows faster than the number of hits. This does not hold for `tblastn` in general. When one ordinary protein was searched against the human genome, the lists took under a tenth of BLAST+'s time.

In `tblastx` on two bacterial genomes at 1 thread, BLAST+ took 752 seconds. A development build of LOSAT that still joined HSPs in BLAST+'s way took 236 seconds, and 96% of its own time went into joining. With LOSAT's first index for these lists, that time fell to 27.4 seconds.

### Threads: smaller units of work

Finer thread units matter whenever `-num_threads` exceeds one and BLAST+'s units leave cores idle. CPU time divided by wall time gives the cores kept busy.

<img src="images/why-threads.svg" alt="Four threads over time: in BLAST+ one thread does a whole -subject search, and the largest database volume keeps one thread busy while the others are idle; in LOSAT all four threads work on small pieces until the end" width="100%">

**Four threads over time.** A sketch, not a measurement. In the lower rows the shade changes from one volume to the next.

- **Local `-subject` searches.** With `-subject`, BLAST+ uses one thread, while LOSAT uses all and splits even one long subject. On 3,000 human against 6,600 yeast proteins in `blastp -subject` at 16 threads, BLAST+ took 132 seconds and LOSAT took 2.86 seconds (46×). BLAST+ kept 1 core busy while LOSAT kept 15 cores busy with 3.1 times less CPU time.
- **One long database sequence.** BLAST+ searches one sequence on one thread, while LOSAT splits it across threads. On 20 fly cDNAs against the one-sequence *E. coli* genome in `tblastx` at 16 threads, BLAST+ took 7.12 seconds and LOSAT took 0.56 seconds (12.7×). BLAST+ kept 1 core busy while LOSAT kept 9.8, with 1.3 times less CPU time.
- **Profile databases in `rpsblast` and `rpstblastn`.** By default (`-mt_mode 0`), BLAST+ gives each thread whole database volumes. The largest of CDD's 29 volumes holds an eighth of the data, and it limits how much more threads can help. LOSAT searches one volume at a time. In v0.2.0, it gave each free thread the next query or reading frame, so one protein used one thread and one nucleotide query at most six. From 1 to 16 threads on CDD in v0.2.0, `rpsblast` became 7.0× faster in BLAST+ and 14× in LOSAT; `rpstblastn` became 7.2× faster in BLAST+ and 16× in LOSAT. From v0.3.0, threads in `rpsblast`, `rpstblastn` and `deltablast`'s domain search also share a single query. Each frame's or protein's word search is split into ranges of diagonals, and gapped alignments are shared out profile by profile. How many threads find work depends on the query's length, and the output is the same. Against CDD v3.22 at 16 threads (development build after v0.2.0), one 300-residue protein in `rpsblast` fell from 0.46 to 0.26 seconds (BLAST+: 0.29 seconds). One 5,600-residue protein fell from 4.0 to 1.5 seconds (BLAST+: 1.5 seconds); peak memory went from 158 to 190 MiB against BLAST+'s 1,786 MiB. On 4,300 *E. coli* proteins, `rpsblast` moved from 29.2 to 28.2 seconds. With `-mt_mode 1`, BLAST+ splits the queries instead, which was not measured.
- **Single-thread stages.** When BLAST+ splits the work by database, it masks the queries, builds the lookup table, and writes the report on one thread. LOSAT uses several threads for the masks and the table, and in some programs and formats for the report. In large searches these steps are small. Six of the nine searches measured from 1 to 16 threads scaled alike in both programs.

Dividing the work does not change the output. LOSAT puts the results of all threads back into the order of a one-thread run before they enter the hit lists.

### Database creation, small databases and short calls

Building databases with `makeblastdb` runs on one thread in both programs. BLAST+ builds a set of linked objects for each sequence, encodes its definition line twice, and handles its letters one at a time. LOSAT encodes the definition line once and converts 64 nucleotides at a time. LOSAT ran 3.8× faster than BLAST+ on Swiss-Prot and 8.8× on UniRef50, though which change gives more is not known.

<img src="images/why-makeblastdb-steps.svg" alt="One sequence in makeblastdb: BLAST+ holds it as linked objects, encodes its definition line twice and takes one letter at a time, LOSAT holds it as one record, encodes the definition line once and takes 64 nucleotides at a time" width="100%">

**One sequence in `makeblastdb`.** Drawn without `-parse_seqids`. With it, as in the Swiss-Prot run above, LOSAT also builds objects for the names, but it still encodes the definition line once. The picture shows what each program does, not how long it takes. LOSAT takes 64 letters at a time only in nucleotide sequences, not in the two protein sets above.

When many query letters search a small database, query preparation takes a large part of the run. BLAST+ reads, masks, and builds tables on one thread, while LOSAT masks and fills tables across threads at lower cost. On 5.5 million contig letters against a 0.3-million-letter resistance database in `megablast` at 16 threads, BLAST+ took 0.71 seconds and LOSAT took 0.08 seconds (8.6×). LOSAT needed 2.2 times less CPU time. BLAST+ kept 1.5 cores busy and LOSAT 5.9.

<img src="images/why-small-database.svg" alt="Work of four threads over time: one BLAST+ thread reads the queries, masks them and builds the lookup table while the others are idle, LOSAT splits each of these steps between all threads, and both search on all threads" width="100%">

**Many contigs against a small database.** The lanes are a sketch of which threads do which step, not measured times. The bars are the search described above, where LOSAT reads the queries on all threads. A file under about 4 MB, a report that shows the alignments, or one long query can keep the reading on one thread, and one long query is also masked on one thread.

Start-up cost matters only in pipelines running many calls well under a second each. BLAST+ sets up a manager for sequence objects and opens the database a second time for the report. LOSAT does neither. The one `blastn` call of the tool Easyfig took BLAST+ 0.082 seconds and LOSAT 0.005 seconds at 1 thread.

<img src="images/why-short-call.svg" alt="Steps of one short call: BLAST+ sets up an object manager, opens the database, opens it a second time for the report, searches and writes the report, LOSAT opens the database once, searches and writes the report" width="100%">

**One short call.** The boxes show the order of the steps, not their time; how much of the difference comes from these steps was not measured. BLAST+ opens the database again before the search, to look up its name, date and size for the report, also when the report does not show them, as in this call. The bars are the Easyfig call.

## Memory

This page uses two measures of memory. Peak memory is the most memory that a program held at one time. It includes mapped database files, which the system can drop and read again when memory gets tight. Private memory leaves out mapped files and counts what the program holds for itself, which the system cannot drop.

### The database: read in pieces, not mapped

Reading databases in pieces matters in `-db` sequence searches, except `rpsblast` and `rpstblastn`, where LOSAT maps one profile volume of about 150 MiB. BLAST+ maps the database files into memory, so every page that it has read counts in its peak memory until the system takes the page back. LOSAT reads blocks up to 1 MiB, or longer sequences whole, into reused buffers. Both read the same bytes, so output matches.

<img src="images/why-database-blocks.svg" alt="BLAST+ keeps every database page that it has read mapped in its memory, LOSAT holds only the blocks that it is reading" width="100%">

**The database in memory.** The boxes are not to scale. The numbers are those of the `core_nt` search below.

On the 319-GB `core_nt` database in `megablast` at 16 threads, peak memory was 245 GiB for BLAST+ and 393 MiB for LOSAT. Private memory was close: BLAST+ used 312 MiB and LOSAT used 352 MiB. Reading in pieces therefore lowers mostly reported peak memory, not what BLAST+ needs.

Both programs finish under hard limits such as 0.5 GiB on `ref_prok_rep_genomes` or 1 GiB on `core_nt`. We ran a `megablast` search of `ref_prok_rep_genomes` that had to read the database from disk. Without a limit it took BLAST+ 94 seconds and LOSAT 48 seconds. Under a 0.5-GiB limit, BLAST+ took 191 seconds, because it had to read dropped pages again, and LOSAT took 63 seconds. For `core_nt`, the system also needs 521 MiB to keep track of BLAST+'s mapping.

### `tblastn` on long chromosomes: translated in pieces

Translating chromosomes in pieces matters in `tblastn` for sequences above about 3 million bases. In its first stage, BLAST+ holds all six translated frames of a whole chromosome per thread at two bytes per base. LOSAT holds one packed copy of each chromosome that it is searching, at a quarter byte per base, shares it across threads, and translates each piece on demand. Each piece gives the same residues as the whole frame would, so the alignments are the same.

<img src="images/why-tblastn-pieces.svg" alt="Memory of four threads, each on its own chromosome: six whole translated frames in every BLAST+ thread, against one packed copy of the chromosome and one short translated piece in every LOSAT thread" width="100%">

**Four threads in the first stage, each on a chromosome of its own.** Each chromosome is drawn as long as human chromosome 1. The dashed lines stand for the frames that LOSAT does not hold. LOSAT threads that work on the same chromosome share its packed copy.

On 20 human proteins against GRCh38 at 16 threads, private memory was 5,567 MiB for BLAST+ and 1,176 MiB for LOSAT, or 21% (1/4.7). At 1 thread with 50 proteins, LOSAT used more: BLAST+ used 655 MiB and LOSAT used 762 MiB.

### `megablast` with many reads: one shared search

Sharing one search matters in `megablast` for a large query file against a small `-db` database on multiple threads. When the database has fewer than 6 billion letters and the query file is larger than 10 MB, BLAST+ splits the queries by default (`-mt_mode 0`). Each thread then runs a complete search of its own on 5 million letters of queries, with its own tables and results. BLAST+ has the same rule with other limits in `blastp`, `blastx`, and `tblastn`. With `-mt_mode 2`, it splits the database instead, and the memory of that mode was not measured.

LOSAT shares one batch of at most about 5 million query letters across threads. It writes and drops each batch's results in order before loading the next, keeping output identical. This needs a query file, because LOSAT reads all queries first when they come from a pipe. A library call that asks for several output formats at once keeps all results until the end.

<img src="images/why-shared-search.svg" alt="Four BLAST+ threads, each with its own reads, table and results, against four LOSAT threads that share one batch of reads, one table and one set of results" width="100%">

**What the threads hold.** BLAST+ is drawn in its default mode for such a search, which splits the queries.

On 1 million 150-nucleotide reads against 16S rRNA at 16 threads, private memory was 5.0 GiB for BLAST+ and 279 MiB for LOSAT, or 5.5% (1/18). Under a 0.5-GiB limit, BLAST+ finished only with the reads split into 100 parts, in 169 seconds. LOSAT searched the whole file with 16 threads in 7.8 seconds.

### `rpsblast` and `rpstblastn`: one volume at a time

Sharing volumes matters in multi-threaded `rpsblast` and `rpstblastn` searches on multi-volume databases like CDD. By default, each BLAST+ thread searches a volume of its own, with its own tables and buffers sized for that volume. LOSAT maps one volume once for all threads, and each thread needs only a small working area. Both compare every query with the same profiles by the same rules, so the output is the same. The memory of BLAST+'s other mode, `-mt_mode 1`, was not measured.

<img src="images/why-rps-volumes.svg" alt="Four threads: every BLAST+ thread holds a volume of its own with its own tables and buffers, LOSAT threads share one volume and hold small buffers. Private memory from 1 to 16 threads grows from 72 to 635 MiB in BLAST+ and from 126 to 214 MiB in LOSAT" width="100%">

**What four threads hold.** Not to scale, and with BLAST+ in its default mode, where a thread that has finished a volume goes on to its next one. The bars show the search described below, on one scale for both programs.

In standard `rpsblast` on CDD from 1 to 16 threads, BLAST+'s private memory grew from 72 to 635 MiB. LOSAT grew from 126 to 214 MiB, or 34% (1/3.0) at 16 threads. At 1 thread, LOSAT used more private memory, partly because it kept memory ready for every query at once.

### `makeblastdb` on genomes: half a byte per base

Compact storage matters in `makeblastdb` on large genomes, though not on protein databases like UniRef50. BLAST+ holds a chromosome at one byte per letter plus extra copies, while LOSAT stores nucleotides at half a byte from the start. Half a byte holds every base and every ambiguity code, so nothing is lost.

<img src="images/why-makeblastdb-half-byte.svg" alt="Eight letters of a chromosome, one of them an N: BLAST+ holds them in eight bytes and makes extra copies, LOSAT holds them in four bytes. Peak memory for GRCh38 is 1,021 MiB in BLAST+ and 192 MiB in LOSAT" width="100%">

**A few letters in memory.** BLAST+ makes the extra copies when a long sequence holds an N or another ambiguity code, as the chromosomes of GRCh38 do. Both programs then pack four bases into one byte for the file. The bars are on one scale for both programs.

On GRCh38, peak memory was 1,021 MiB for BLAST+ and 192 MiB for LOSAT, or 19% (1/5.3). On UniRef50, private memory is close because both keep one table entry per sequence.

## Where LOSAT is not ahead

- **Many protein queries on parsed-ID databases (v0.2.0).** On databases that NCBI distributes or that `makeblastdb -parse_seqids` made, LOSAT v0.2.0 held the results of all queries until the end, while BLAST+ writes them after each batch of 10,000 letters. With 10,000 proteins against Swiss-Prot, `blastp` took 972 MiB of private memory in BLAST+ and 2,067 MiB (213%) in LOSAT v0.2.0; `blastp-fast` with 23,879 proteins took 667 and 3,131 MiB (469%). From v0.3.0 the command line searches in blocks of queries, so memory no longer grows with their number, except with `-outfmt` `10`, `18` or `20`, `-query_loc` or `-ungapped`, and in `psiblast` with `-outfmt` `13`–`16` or several rounds. LOSAT Web and library calls that return all records at once still hold every result until the end.
- **Higher private memory in 34 of 126 searches.** Seven of the twelve standard searches at 16 threads are among them. One reason is that LOSAT reads the database into buffers of its own, which count as private, while BLAST+ reads the same bytes from mapped files. In the standard `megablast` search, BLAST+ used 277 MiB and LOSAT 333 MiB. The largest part of LOSAT's memory there is free memory that the system's allocator keeps for each thread.
- **Local `-subject` searches with many threads.** Running `-subject` with many threads can use more memory in LOSAT than BLAST+'s single thread. On three 1.9-Mb genomes in `tblastx` at 16 threads, peak memory was 279 MiB for BLAST+ and 571 MiB for LOSAT. Outputs differ on purpose as noted in [Differences](differences.md#a-local--subject-search-of-tblastx-and-tblastn-uses--db_gencode). In the three other `-subject` searches measured, LOSAT's peak was below BLAST+'s.
- **`rpstblastn` on one query (v0.2.0).** On one 300-kb segment against CDD at 16 threads, BLAST+ took 23.1 seconds while LOSAT v0.2.0 took 41.6 seconds (0.6×). In v0.2.0, one reading frame was the smallest piece, leaving at most six pieces for 16 threads per volume. From v0.3.0, threads split each reading frame's word search into ranges of diagonals and share gapped alignments profile by profile, while LOSAT still opens one volume at a time. In a development build after v0.2.0 against CDD v3.22 at 16 threads, that 300-kb query dropped from 28.0 to 10.4 seconds (BLAST+: 23.5 seconds). Its peak memory fell from 272 to 253 MiB against BLAST+'s 2,257 MiB. At 1 thread it took 113 seconds instead of 143 seconds (21% less), with the same output. How many threads find work still depends on the query's length.
- **`megablast` against large databases.** On large databases, `megablast` is 1.6× to 1.7× faster in LOSAT. Both read the whole database per query batch, and LOSAT must match BLAST+'s batch cuts because output can depend on them.
- **`blastn-short` against the human genome.** On GRCh38, `blastn-short` ran 1.1× faster at 1 thread and 1.5× at 16 threads. In v0.2.0, nearly all its time goes into single word hits and their ungapped extension, where both programs do the same steps at about the same cost. Against smaller databases at 16 threads, LOSAT keeps more threads busy, reaching 4.2× on the fly genome and 22.5× on one *E. coli* genome.
- **Profile searches at 1 thread.** At 1 thread, `psiblast` ran 1.4× faster than BLAST+, `rpsblast` ran 1.4× faster, and `rpstblastn` ran 1.2× faster. Position-specific matrix searches do not use LOSAT's [wide alignment code](#gapped-alignment-many-cells-per-instruction), though no stage profile shows what drives the remaining time. On small databases at 16 threads, `psiblast` reached 2.0× to 4.1×.
- **`megablast` with millions of short reads.** On 1 to 10 million 150-nucleotide reads against 16S rRNA at 16 threads, LOSAT ran 1.2× to 1.9× faster. LOSAT used 4.4 to 5.3 times less CPU time, yet BLAST+ kept 11 to 14.5 cores busy while LOSAT kept about 4 of 16.
- **`dc-megablast` CPU time on zebrafish.** On 100 fly cDNAs against the zebrafish genome at 16 threads, LOSAT finished 1.2× faster by the clock yet used more CPU time. BLAST+ spent 40.4 seconds while LOSAT spent 48.6 seconds.
- **Further cases in the v0.2.0 release record.** The [v0.2.0 release record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/release/v0.2.0.md#open-known-differences-at-v020) lists other cases, mostly from development builds, including slow `blastn -db` runs with non-default `-word_size 7` on mixed-length databases. On the pyani genomes at 16 threads in a development build, BLAST+ took 61.4 seconds and LOSAT took 1,235 seconds (20× slower). With its own options in v0.2.0, pyani ran 1.7× faster in [Inside published tools](performance.md#inside-published-tools).
- **WebAssembly builds.** Running LOSAT in WebAssembly is slower than the native program, as described in [WebAssembly](performance.md#webassembly).

## Could BLAST+ do the same?

Yes, every change on this page could be made in BLAST+ as well. C and C++, the languages of BLAST+, can express each of them. The program was also designed so that parts of it can be replaced. The [BLAST+ paper](https://doi.org/10.1186/1471-2105-10-421) notes that another design can take the place of the lookup table, and that a new module can supply the database sequences without changing the BLAST algorithm code.

Others have used NCBI's BLAST code to build separate tools that give the same results faster: [GPU-BLAST](https://doi.org/10.1093/bioinformatics/btq644) for protein searches and [G-BLASTN](https://doi.org/10.1093/bioinformatics/btu047) for nucleotide searches. Both move part of the work to a graphics processor, while LOSAT uses only the CPU.

## How we know

Unless noted, numbers compare LOSAT v0.2.0 (`6739af03d`) against BLAST+ 2.17.0 on two Xeon Gold 6338 CPUs with AVX2, with matching output unless stated. Marked development-build numbers come from builds before v0.2.0. The allocator profile for `megablast`'s private memory comes from a build of 25 December 2026, just after v0.2.0. Full inputs and tables appear in the [v0.2.0 benchmark report](https://github.com/satoshikawato/LOSAT/blob/main/benchmarks/v0.2.0/README.md).
