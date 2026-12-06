# Differences from NCBI BLAST+

LOSAT v0.2.0 writes the output of NCBI BLAST+ 2.17.0. This page lists every case in which it does not, with what you see, when it happens, and why the difference is acceptable or better. Each difference has a decision record on GitHub, linked from its item.

Cases that LOSAT refuses with an error are on [What LOSAT refuses](refusals.md), not here.

The differences you are most likely to meet in everyday use:

- [A local `-subject` search of `tblastx` and `tblastn` translates the subject with `-db_gencode`](#a-local--subject-search-of-tblastx-and-tblastn-uses--db_gencode); NCBI uses genetic code 1 there.
- [`-db` output is the same at every `-num_threads`](#-db-output-does-not-depend-on--num_threads), and [`-subject` searches use the threads you ask for](#threads-with--subject).
- [`tblastx` on large genome pairs and all search programs at very small `-evalue` keep finite cutoffs](#cutoff-quotients-past-the-range-of-a-double) where NCBI BLAST+ overflows a double (in `tblastx`, running out of memory or time; in `blastn`, extending every seed).
- [A `-query`, `-subject` or `makeblastdb -in` file named `.gz`, `.bz2` or `.zst` is read through its decompressor](#compressed--query--subject-and--in).
- [On macOS, the last digit of a full-precision E value can differ by 1](#last-digit-of-a-full-precision-value-on-macos).
- [SAM output (`-outfmt 17`) records LOSAT's command line](#sam-output-the-cl-tag).
- [The version line and the error prefixes name LOSAT](#the-version-line-and-the-error-prefixes-name-losat), where NCBI writes its own version and `BLAST`.
- [`rpsbproc` keeps hits that tie in E-value and bit score in their input order](#rpsbproc-hits-that-tie); NCBI's order of them can differ.
- [`deltablast` keeps domain hits of one domain that tie in E-value in their domain-search order](#deltablast-domain-hits-that-tie); NCBI's order of them can differ.

The other items are rare cases in which NCBI BLAST+ crashes, reads outside its memory, or overflows an integer.

## Search results

### A local `-subject` search of `tblastx` and `tblastn` uses `-db_gencode`

- **What you see.** With `-subject`, `tblastx` and `tblastn` translate the subject sequences with the genetic code of `-db_gencode`. NCBI BLAST+ translates a local subject with code 1 whatever `-db_gencode` says, and only hands your code to the report. With a code other than 1, LOSAT's alignments, scores and E values differ from NCBI's.
- **When.** `tblastx` or `tblastn`, with `-subject` (not `-db`), and `-db_gencode` other than 1. `-db` searches, code 1 and `-query_gencode` match NCBI. In the 20 `tblastx` cases of one test profile, the 6 that use another subject code differ and 14 are identical. For example, one case gives 12,672 rows with NCBI and 13,644 with LOSAT.
- **Why.** NCBI searches the sequence with a code you did not ask for. LOSAT searches with the code you asked for. `tblastn` also accepts genetic code 32 (NCBI's `tblastn` does not list it).
- **Records.** [The decision record on genetic codes for local tblastx subjects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-TBLASTX-LOCAL-SUBJECT-GENCODE.md), [the decision record on genetic code 32 for local tblastn subjects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-TLOSAN-LOCAL-GENCODE-32.md).

### Cutoff quotients past the range of a double

- **What you see.** In `tblastx` on large genome pairs, LOSAT writes hits where NCBI BLAST+ 2.17.0 runs out of memory or time without output. In `blastn` on large genome pairs with `-evalue 1e-300`, LOSAT finishes in seconds with low memory instead of extending every seed, and a few tied alignments can choose another equal-score alignment that matches NCBI's own finite-quotient output (e.g. `-evalue 1e-290`). On extreme `-searchsp` and `-evalue 1e-300` inputs, x86-64 NCBI BLAST+ can report extra rows that LOSAT does not (`blastn`, `tblastx`, `blastx -ungapped`).
- **When.** Any of the eight search programs (`blastn`, `tblastx`, `tblastn`, `blastx`, `blastp`, `psiblast`, `rpsblast`, `rpstblastn`) when `K * searchsp / E` in NCBI's cutoff calculation overflows a double (above about `1.8e11` for `K * searchsp` with `E <= 1e-297`, or a larger search space with a larger `-evalue`). `tblastx` reaches this with default options on ordinary genome pairs (1.2 Mb against 5.5 Mb: NCBI crashed after 44 GB or wrote nothing in 4 hours with 300 GB; LOSAT wrote 88,562 rows in 2 minutes). `blastn` reaches it on ordinary genome pairs with `-evalue 1e-300` (E. coli MG1655 against O157:H7 Sakai, `-task blastn`, 1 thread: NCBI 196 s and 1.19 GiB, LOSAT 9.7 s and 61 MiB; 1 of 476 rows and 6 of 455 `megablast` rows take another equal-score alignment, all 931 present byte for byte in NCBI's `-evalue 1e-290` output). Where `K * searchsp / E` stays finite, both give the same bytes.
- **Why.** On x86-64, NCBI BLAST+ 2.17.0 turns the overflow into a cutoff of 1 through a conversion of `+inf` to `Int4` that C leaves undefined. LOSAT keeps the mathematically equal finite cutoff `ln K + ln searchsp - ln E` across all eight search programs.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### Very many short queries, or a very short query, against one subject

- **What you see.** LOSAT writes linked hits. NCBI BLAST+ 2.17.0 crashes (exit status 139) and writes nothing.
- **When.** `tblastx` against a single subject sequence (`-subject` with one sequence, or a database of one; other subjects of fewer than 3 bases in all count as none), when one query batch holds so many very short queries that the batch's average translated length rounds down to 0: for example a 1,200-nt query with 1,300 queries of 3 nt, or with `-strand plus` or `minus` only 300 of them. When the other subjects add at least one codon, LOSAT and NCBI give the same results (apart from the version line, which names LOSAT). The same happens to `tblastx`, `tblastn -ungapped` and `blastx -ungapped` with a very short query against one very short subject: for example `tblastx -window_size 0` with 9 to 11 bases against 12 to 14 bases, or with `-word_size 2 -threshold 1` 6 to 8 bases against 12 to 20 bases; `tblastn -ungapped -word_size 2 -threshold 1` with `WWWW` against 12 to 14 bases; `blastx -ungapped -window_size 0 -word_size 2 -threshold 1` with 6 to 8 bases against 2 to 6 residues. For the shortest of these a few more very short subjects (a few residues in all) change nothing: NCBI still crashes and LOSAT still writes the hits. `tblastx` refuses such a search against a subject of fewer than 12 bases (see [What LOSAT refuses](refusals.md#tblastx)). In every case we tested, NCBI, given a second subject that has no hits and `-dbsize` set to the subject's length, wrote exactly LOSAT's rows.
- **Why.** NCBI's statistics for linking hits then give a cutoff of minus infinity, or for the shortest inputs a value that is not a number, which NCBI's build for x86-64 turns into the same lowest integer; a sum with it overflows a 32-bit integer. LOSAT links the hits by NCBI's rules with the sums in 64-bit integers. For many short queries no run that NCBI completes can check these rows: NCBI's nearest one, with a second subject that has no hits, links the hits differently. For a very short query and subject the nearest run gave LOSAT's rows in every case we tested; where a reading frame offers competing chains of hits it could link them differently.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### One-hit gapped starts past the end of a sequence

- **What you see.** The same output as NCBI (apart from the version line, which names LOSAT) where NCBI does not crash, and a result where NCBI sometimes crashes.
- **When.** `blastp`, `blastx`, `tblastn` or round 1 of `psiblast` with `-window_size 0` (one-hit word finder) and a low `-threshold`, when the 11-letter window of a one-hit alignment passes the end of a sequence.
- **Why.** NCBI reads memory outside its buffer there. LOSAT reads the letters past the end as the end marker. Under valgrind, NCBI's output is LOSAT's output in all the cases of the test.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `-db_hard_mask` when a sequence's first mask runs to its end

- **What you see.** LOSAT searches such a sequence before its mask, as NCBI searches every other piece. NCBI scans the masked letters past that piece and can report an extra alignment or a different one, lose the alignments of the next sequence, write one alignment many times (`tblastx`), or crash.
- **When.** `-db_hard_mask` on a sequence whose first mask with letters runs to its end with nothing before it but one piece (a sequence masked entirely, or a masked tail such as a poly-A tail): `blastn` with a word size of 11 or more (megablast, blastn, dc-megablast), and `blastp` and `blastx` at every word size. `tblastn` and `tblastx` read this in each reading frame: a frame whose first piece, from its first letter, ends at a mask with no other piece of the frame after it (masks at or near either end of a sequence). With `blastn -task blastn-short` LOSAT refuses such a database (see [What LOSAT refuses](refusals.md)).
- **Why.** NCBI uses two lengths for one subject there. In `blastn` LOSAT gives NCBI's result wherever its scan past the piece finds nothing more. In the other programs LOSAT searches the piece as NCBI searches it in the same database with the mask shortened until a letter follows the piece (one letter in `blastp` and `blastx`, a few bases in `tblastn` and `tblastx`). The masked letters stay masked in the alignments and the statistics, so LOSAT's result is NCBI's result for that database with the freed letters masked (`X`, or `N` in nucleotides). Where no such shorter mask exists (a mask of one or two bases at the end of a very short sequence), LOSAT's result is NCBI's own.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `-db_hard_mask` with a short mask at an end of a sequence (`tblastn`, `tblastx`)

- **What you see.** LOSAT searches the sequence and writes its alignments. NCBI crashes.
- **When.** `tblastn` or `tblastx` with `-db_hard_mask` on a sequence with a mask within its first two bases, or within the one or two bases after its last whole codon (for example [1200, 1202) of 1,202 bases), or with an empty mask at its start. Such a mask leaves a reading frame an empty part at its start.
- **Why.** NCBI then searches the rest of that frame as the whole frame and frees memory that it did not allocate, in every run. LOSAT searches the frame as a frame without a mask, and the masked bases stay masked in every frame, as for every other mask. In the cases checked, LOSAT's result is NCBI's result for the same database with that short mask dropped and its bases stored as `N`, which is also what NCBI gives where another mask of the sequence avoids the crash. NCBI's preliminary search reads such a stored `N` as a random base, where LOSAT reads the real base, so a result can differ from that run.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `-db_hard_mask` with overlapping masks that reach a neighbouring sequence

- **What you see.** `blastp`, `blastx`, `tblastn` and `tblastx` search such a sequence without the entries that other sequences leave in the table of diagonals, so its rows do not depend on those entries, and they are the same at every `-num_threads`. Like NCBI's 1-thread rows, they can depend on the lengths of the sequences searched before it, which set its place on the table. NCBI's rows for it can differ from LOSAT's, and from one thread count to another: an extra short alignment, a missing one, or other E values with `-ungapped`.
- **When.** `-db_hard_mask` on a database whose masks overlap or nest (`segmasker` writes such masks; `tblastn` and `tblastx` search masks stored in the order of their start), when NCBI's word hits, after those masks, reach NCBI's table of diagonals where the sequence before left entries, or leave entries that the next sequence reaches. The output differs from NCBI's 1-thread output only where such an entry changes a result; in a test database of 40 A. thaliana proteins with overlapping masks it changed none. With `segmasker`'s defaults, A. thaliana TAIR10 has 118 such proteins (578 with `-window_size 0`), and the first 60,000 sequences of UniRef50 have 242 (1,438 with `-window_size 0`). In a search of A. thaliana TAIR10 for 55 proteins next to such proteins, LOSAT's output equalled NCBI's 1-thread output at the default window; with `-window_size 0` LOSAT found 3 more alignments (E values 0.001 to 1.1) that NCBI misses at 1 and 4 threads, and LOSAT wrote the same bytes at 1, 4 and 16 threads. These TAIR10 numbers were measured before LOSAT's latest two changes to this search, which can change only a sequence that NCBI's 1-thread search places within reach of the part of the table that no sequence has written yet, or, in `blastp` with several batches of queries, one whose masks move the table back within reach of its own entries.
- **Why.** NCBI keeps one table of diagonals per thread and moves back on it where masks overlap, so a sequence can meet the entries of the sequences searched next to it, which depend on how the threads share out the database. LOSAT moves the table forward past those entries before such a sequence and past the sequence's own entries after it (in `tblastn` and `tblastx`, by running all six reading frames of the sequence in order on a table of its own). Where NCBI's 1-thread search places a sequence so that its word hits reach the part of the table that no sequence has written yet (near the start of the database, or after sequences whose masks moved the table back), LOSAT starts that sequence on such a table at NCBI's 1-thread place. NCBI also searches each batch of queries (10,000 letters in `blastp`, or `BATCH_SIZE`) on a table of its own; `blastp` searches several batches at once, so it searches such a sequence, and one whose masks move the table back within reach of its own entries, on NCBI's table of each batch. So each sequence's rows are NCBI's 1-thread rows for the same query file and batches and the same database with the letters of every other sequence replaced by letters that no query word hits.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### Titles made only of punctuation

- **What you see.** LOSAT writes the report. NCBI crashes.
- **When.** `blastn`, `tblastn` or `tblastx`, outfmt 0, for a subject whose definition line is commas, semicolons, tildes and spaces ending in a run of them (such as `, ,`) and that has hits. Also the tabular id of a database record `lcl|Subject_N , ,`.
- **Why.** NCBI's title clean-up reads past the end of the string. LOSAT stops the clean-up at the end (`, ,` gives `, `).
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### Query chunks that NCBI would split again

- **What you see.** LOSAT searches each chunk once. NCBI stops with a null-pointer exception (exit status 3).
- **When.** `blastn` with `CHUNK_SIZE` and `OVERLAP_CHUNK_SIZE` set so that a chunk is long enough to be split again.
- **Why.** NCBI's failure is an unchecked condition. LOSAT's output equals NCBI's output at the largest overlap that does not split a chunk again, within the weak alignments at chunk boundaries that NCBI's own splits also lose.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `-culling_limit` near the largest 32-bit integer

- **What you see.** Limits of 2147483645 to 2147483647 cull nothing, as 2147483644 does. NCBI adds 3 to the limit in a signed 32-bit integer; the sum overflows, and the last two limits act as a limit of 1.
- **When.** Any program with `-culling_limit` at those values. Every other limit matches NCBI.
- **Why.** NCBI's behaviour is a signed overflow, which is undefined in C. LOSAT computes the sum without overflow.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### Hit list sizes from 2^30

- **What you see.** A hit list size (`-max_target_seqs`, `-num_alignments`, or `-num_descriptions` in `-outfmt` 0 to 4) of 2^30 or more, or 2^30 - 25 or more with composition-based statistics, keeps every hit, as 2^30 - 26 does. NCBI computes the preliminary hit list size in a signed 32-bit integer, which overflows there: NCBI keeps 10 hits per query (without composition-based statistics, up to 2^31 - 51) or 2 to 48 (with them, from 2147483624), and crashes at the other sizes. With `-best_hit_overhang` or `-best_hit_score_edge` NCBI's best-hit filter counts twice that size in the same integer, which overflows from 2^30 - 50 (2^29 - 25 with composition-based statistics, 2^30 in ungapped searches): there NCBI keeps some alignments that the filter removes at smaller sizes, and LOSAT gives the result of the size just below.
- **When.** Gapped `blastn`, `blastp`, `psiblast`, `rpsblast`, `blastx`, `rpstblastn` and `tblastn` searches with such a size, and searches with `-best_hit_overhang` or `-best_hit_score_edge`. Ungapped searches and `tblastx` otherwise keep the size itself, as NCBI does. Every smaller size matches NCBI.
- **Why.** NCBI's behaviour is a signed overflow, which is undefined in C. LOSAT computes the sizes without overflow.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `-in_pssm` with a very small or negative gapped Lambda

- **What you see.** A report without hits, as with a slightly larger Lambda. NCBI BLAST+ 2.17.0 never ends, or, where it ends, writes the same report.
- **When.** `psiblast -in_pssm` or `tblastn -in_pssm` with a PSSM file whose gapped Lambda is so small that NCBI's search for the score of the hit-saving cutoff passes the largest 32-bit integer (about 7e-9 or less for a PSSM of 30 columns at the default `-evalue`; where it starts depends on the e-value and the lengths), or is below 0. For that PSSM NCBI never ends with 1e-9 (psiblast also with 4e-9); with the other Lambdas from 4e-9 to 7e-9, and below 0, it writes LOSAT's report.
- **Why.** NCBI finds the cutoff's score by doubling and halving a signed 32-bit integer, which overflows there (undefined in C). LOSAT makes the same search without overflow and keeps the hits whose score reaches that cutoff: over a billion for that PSSM, or, below about 3.4e-9 and below 0, above every score. So for that PSSM no hit is kept.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### Large `-task megablast` gap costs

- **What you see.** `blastn -task megablast` (with or without `-no_greedy`) runs with any `-gapopen` and `-gapextend` up to 2147483647. Where NCBI BLAST+ finishes, LOSAT writes the same output. With very large values without `-no_greedy`, NCBI BLAST+ can stop with `BLAST engine error: Unknown error code -1`, crash, or run out of memory; LOSAT finishes and writes the alignments that NCBI BLAST+ finds when its arithmetic does not overflow.
- **When.** `blastn -task megablast` with very large `-gapopen` or `-gapextend` values.
- **Why.** NCBI's failures come from 32-bit signed overflow (undefined behaviour in C) and from tables sized by the gap costs. LOSAT computes in 64-bit integers and stores only the distances it reaches.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `gb`, `emb` and `dbj` ids

- **What you see.** LOSAT prints the id type that is stored. NCBI can print `gb|AF000002.1|` for a sequence stored as `emb|AF000002.1|`.
- **When.** Only in a custom tabular field list (`sseqid` with `-db`, `qseqid` with `-parse_deflines`, and with `-subject -parse_deflines` also `sseqid` and `sallseqid`) and in the ids of outfmt 5, 8, 9, 11, 12 and 13 to 16, and only when definition lines give one accession prefix two of these types. NCBI's core_nt has no such ids. The default tabular fields do not show it.
- **Why.** NCBI keeps the three types in one table for the whole run. LOSAT's output equals NCBI's with `OBJECTS_PACK_TEXTID=0`, which turns this off.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `-taxids 1`, and an accession on very many sequences

- **What you see.** `-taxids 1` (the root) with `-db` expands to every tax id of the taxonomy file and the search ends; NCBI searches without end. A `-seqidlist` or `-negative_seqidlist` naming an accession stored under more than about 500 sequences of a version 5 database works; NCBI stops with `Accessions to Oids lookup error`. The same two cases apply to `blastdbcmd -taxids` and `-entry`.
- **Why.** Both are failures of NCBI's lookup code. LOSAT gives what NCBI gives for a nearby input.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### Numbers and nesting in a PSSM, mask, archive or XML file

- **What you see.**
  - A real number whose exponent does not fit in a 32-bit integer, such as `1.55e-2147483647`, is read with its exact exponent: the smallest normal double. NCBI's reader overflows the exponent and reads the largest double.
  - `psiblast` and `tblastn` read a PSSM (`-in_pssm`) whose values nest to any depth, and `psiblast -out_pssm` writes it back. NCBI reads and writes such values by recursion and can crash (exit status 139, no output) with its default 8 MiB stack; with a stack large enough it writes LOSAT's output.
  - `makeblastdb -mask_data` reads a mask file whose locations nest inside each other (`mix`, `equiv`) to any depth. NCBI reads them by recursion and crashes (exit status 139, no database) from about 6,500 to 6,900 levels with its default 8 MiB stack; with a stack large enough it writes LOSAT's database.
  - When `psiblast` writes a PSSM (`-out_pssm`) that holds -2147483648 or -9223372036854775808, LOSAT writes the number. NCBI's writer overflows on these two numbers and prints `-8` or `-0`.
  - A database length of -9223372036854775808 is written as that number in BLAST XML and XML2 (`-outfmt` 5, 14 and 16), in the search strategy (`-export_search_strategy`) and in the BLAST archive. NCBI's writer prints `-0` there.
- **When.** Only with a file that holds such a number or nest (a PSSM given to `-in_pssm`, a mask file given to `-mask_data`, an archive or XML given to `rpsbproc`). A PSSM that `psiblast` makes from a FASTA query does not nest this way, nor do the masks that `dustmasker`, `segmasker`, `windowmasker` and `convert2blastmask` write, and NCBI's writers do not write such exponents. A database has that length only with an alias file's `LENGTH` of 9223372036854775808 or with `-dbsize -9223372036854775808`.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `rpsbproc`: ids and positions past 2^31

- **What you see.** LOSAT prints positions and orders PSSM ids without overflow (NCBI's binary prints `-2147483648` for a base at 2^31). A motif check that would read NCBI's list of motif positions past its end counts as failed, and the site is dropped.
- **When.** Only with data that reaches these limits. No CDD release has a PSSM id of 2^31.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `rpsbproc`: hits that tie

- **What you see.** Hits of one query with equal E-value and bit score keep their order in the archive or XML. NCBI's `rpsbproc` orders them with its C++ library's unstable sort, so the order of such hits can differ, and so can which of two tied hits is `Specific`: `-m std` then prints the other hit's line, and `-m full` swaps their hit types. A hit whose E-value is not a number (`-nan`) comes after every hit whose E-value is a number; among hits of one E-value, one whose bit score is not a number comes last. NCBI's place for such a hit depends on the steps of its library's sort, and in such a query the representative and `Specific` hits, and their sites and motifs, can differ too.
- **When.** In the DOMAINS lines of `-m std` and `-m full`. In 74 reports of E. coli K-12 proteins and genome pieces against CDD v3.22, 18 differed, by 1 to 6 lines each; in 7 of them one query's `Specific` hit changed. None of them has a `-nan` value.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `deltablast`: domain hits that tie

- **What you see.** When building a query's round-1 PSSM from conserved domains, hits of one domain with equal E-value keep their order from the domain search, and intersected hit segments with equal domain start keep their intersection order. NCBI's `deltablast` orders both with its C++ library's unstable sort, so their order can differ; where two tied hits of one domain overlap in the query (or a worse hit of that domain overlaps both), or where a segment tie lands at an endpoint of a hit with 17 or more segments that overlaps another hit, the trimming can change the query's round-1 PSSM and every round's alignments, statistics and PSSM files for that query.
- **When.** `deltablast`, only for a query that gets two hits of the same domain with the same E-value whose trimming depends on their order, or a hit with 17 or more intersected segments whose endpoint ties on domain start and overlaps another hit. In a search of the 4,300 E. coli K-12 MG1655 proteins against `cdd_delta` (3,909 queries with domain hits), at most 10 queries (0.26 %) had overlapping tied hits where the order could change the PSSM, and 0 queries were affected by segment-start ties.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `deltablast`: a `-query_loc` part that NCBI crashes on

- **What you see.** LOSAT completes the search of the part: its results are those NCBI gives when the part's letters are the query, shown in the part's coordinates with the record's length and letters, and its PSSM files are those of that search. NCBI BLAST+ 2.17.0 writes outside its memory: it usually crashes after at most its version line, and otherwise its results differ from those of the part's letters as the query.
- **When.** `deltablast -query_loc` with a part that starts after the first letter, for a query whose last domain hit kept for the PSSM ends further into the record than the part is long. Other parts, those that start at 1 included, give NCBI's output.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### Organism report (`-outfmt 18`) for a sequence with a definition line without a Seq-id

- **What you see.** LOSAT writes the rows of the definition lines before the first line without a Seq-id once per subject, with its first alignment's bit score and E-value (and writes nothing for the subject if its first definition line has no Seq-id). NCBI BLAST+ 2.17.0 repeats those rows once for every alignment (HSP) of that subject.
- **When.** `-outfmt 18` (text and `-html`) in any search program (`blastp`, `blastn`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`), only on a hand-edited database containing a sequence with a definition line that has no Seq-id (`makeblastdb` and `makeprofiledb` never write one), and only when that subject has two or more alignments (HSPs). When the subject has one alignment or its first line lacks a Seq-id, LOSAT and NCBI write the same bytes.
- **Why.** NCBI stops walking a subject's definition lines with a null-pointer exception when it reaches a line without a Seq-id, and its exception handler skips recording the subject as already shown, so the next alignment of the same subject adds the earlier lines again. LOSAT stops at the same line and marks the subject as shown, matching NCBI's output when each subject has one alignment (`-max_hsps 1`).
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### A taxonomy record past NCBI's mapping of `taxdb.btd`

- **What you see.** LOSAT writes what NCBI writes (apart from the version line, which names LOSAT) when NCBI completes. Whether NCBI completes depends on its memory map: it may crash on the same files.
- **When.** A damaged `taxdb.btd` whose record ends past NCBI's mapping, where the output does not write the bytes read there. Output that would write those bytes is refused (see [What LOSAT refuses](refusals.md)).
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### An index file whose header runs past NCBI's mapping

- **What you see.** LOSAT writes what NCBI writes (apart from the version line, which names LOSAT) when NCBI completes. Whether NCBI completes depends on its memory map: it may crash, or fail with "Could not construct all volumes.", on the same files.
- **When.** A damaged database whose index file (`.pin`, `.nin`) has a header that passes the end of the file's last 4,096-byte page (a title longer than the file), where the output uses only the fields inside the page: for example `blastdbcmd -list` with `%f %p %t` when the title holds a NUL inside the page. Output that uses a field past the page is refused: every program but `blastdbcmd -list` when a count (of sequences or letters) lies past the page, `blastdbcmd -info` (it prints the longest length, the header's last field), `-list` with a letter whose field lies past the page, and a version 5 database whose title passes the page (the name of its LMDB file follows the title).
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `blastx -use_sw_tback` in e-value mode

- **What you see.** LOSAT writes a report where NCBI BLAST+ 2.17.0 crashes, and the same report in every run and at every `-num_threads`. Where NCBI ends, LOSAT's report is NCBI's in the cases we ran, except that NCBI's rows can change from one run to the next.
- **When.** `blastx -use_sw_tback` with `-sum_stats false` (or a `-max_intron_length` of 1 to 4), on a query batch with a hit in a frame whose number is the batch's number of queries or more. The number is 6 × the query's place in the batch (counted from 0) plus 0 to 5 for frames +1, +2, +3, -1, -2, -3. With one query in a batch (for example a search of a single query, or a query that fills a batch of 10,002 letters, BLASTX's batch size, by itself), every hit outside frame +1 is such a case.
- **Why.** NCBI checks each new Smith-Waterman alignment against a list of kept alignments that it picks by that number, but it keeps one list per query. Past its lists it reads other memory: it crashes (with more than one thread, in every run we made), fails the batch with `Traceback failed`, or goes on with what it read. LOSAT checks such an alignment against an empty list. Its report equals NCBI's report of the same queries followed by enough queries without hits to keep NCBI inside its lists, in all 9 cases of our test in which NCBI ends.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `blastn -use_index true` with `-db_hard_mask`

- **What you see.** LOSAT reports the alignments in the unmasked parts of each masked sequence, the same in every run and at every `-num_threads`. NCBI BLAST+ 2.17.0 reports fewer or other alignments for such sequences, and with more than one thread its rows can change from run to run.
- **When.** `blastn -use_index true` with a MegaBLAST index of the database and `-db_hard_mask`, for sequences with masked letters. A sequence without masked letters gets NCBI's result, except for a match that runs on past its end into masked letters of the sequence after it in the index.
- **Why.** NCBI's search takes the index's seeds of a masked sequence from another part of it, or from the sequence after it, because it numbers the index's pieces of a sequence over the whole sequence but the pieces of a masked search from each unmasked stretch. LOSAT reads the index as if the masked letters matched nothing and searches each unmasked stretch with its own seeds, so no masked letter changes the result. With the default `-window_size 0` of megablast, LOSAT's rows were those of NCBI's search without the index with the same `-db_hard_mask` in every case of our tests (the test suite's cases and 308 random databases and queries). With a `-window_size` above 0 the index and the scan pick different seeds even without a mask, and LOSAT keeps the index's choice.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `blastn -use_index true` with an index of only some volumes

- **What you see.** LOSAT reports every alignment in every query batch, the same in every run and at every `-num_threads`. NCBI BLAST+ 2.17.0 reports fewer alignments after its first query batch, or stops with `double free detected` or a crash there.
- **When.** `blastn -use_index true` with a MegaBLAST index of only some volumes of `-db` (for example when a volume's `.shd` file is missing or does not read), when the search runs more than one query batch or splits a long query into pieces. The first query batch, and an index of every volume, give NCBI's result.
- **Why.** NCBI keeps the index's results for the last index volume before each volume without an index after its first query batch has used them, so the later batches find no seeds there; when the scan of the next volume then saves hits, NCBI frees memory it still uses. LOSAT searches the index again for every query batch, as NCBI does for the first one. In our tests LOSAT's rows were those of NCBI's search of all the queries as one query batch (and, for the pieces of a long query, of its search without the index).
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `-db` output does not depend on `-num_threads`

- **What you see.** LOSAT's `-db` output is NCBI's output for `-num_threads 1` (apart from the version line, which names LOSAT), at every `-num_threads`. NCBI's own `-db` output can depend on the thread count (with composition-based statistics, `blastp` ends the redo of a query early by the hit lists of its batch, and with more threads NCBI keeps one set per thread: 42 rows differed in one test).
- **`-mt_mode`.** `-mt_mode 0`, `1` and `2` are accepted by `blastn`, `blastp`, `blastx` and `tblastn` and do not change the output, which is always that of `-num_threads 1`. NCBI's `-mt_mode 1` writes the end of an outfmt 0 report, or each XML document, once per batch of queries; LOSAT does not. With `-import_search_strategy`, NCBI's `-mt_mode 1` also writes the strategy's warnings again for each batch, after `[Query 1-2]`; LOSAT writes them once.
- **GI-indexed masks.** With `-db_soft_mask` or `-db_hard_mask` on a database whose masks are indexed by GI (`makeblastdb -gi_mask`), NCBI's `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` on more than one thread stop with a memory-map error or crash in some runs (in one test, 1 to 18 of 60 runs at 2, 4 and 8 threads, and up to 10 of 30 at 8 threads). LOSAT writes the `-num_threads 1` output at every thread count.
- **Record.** [The decision record on database search](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-DATABASE-SEARCH.md).

### Database sequence of length 0 at more than one thread

- **What you see.** LOSAT writes NCBI's `-num_threads 1` output at every `-num_threads`, with no warning or error. NCBI BLAST+ 2.17.0 aborts (exit status 134, no output) at 2 or more threads.
- **When.** `blastp`, `blastx`, `psiblast`, `blastn`, `tblastn` or `tblastx` searching a protein or nucleotide `-db` that contains a sequence of length 0 with `-num_threads` 2 or more. NCBI `makeblastdb` drops empty records and does not write such databases; they occur only when written or modified by other tools.
- **Why.** At 2 or more threads NCBI checks a sequence out of a per-thread buffer, returns an error on length 0 without releasing the buffer, and throws `Sequence not returned.` on the next refill. LOSAT skips length-0 sequences at every thread count, as NCBI does at 1 thread.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md), approved exception 36.

### Alias `FIRST_OID`/`LAST_OID` ranges at more than one thread

- **What you see.** LOSAT searches only the OIDs inside the alias range and writes the range's valid result (NCBI's `-num_threads 1` bytes) at every `-num_threads`. NCBI BLAST+ 2.17.0 can crash (`SIGSEGV`) at 2 or more threads when an index entry at or past the range end is damaged.
- **When.** A search at `-num_threads` 2 or more against a top-level alias file whose sole filter is `FIRST_OID`/`LAST_OID` ending inside a volume, when an OID at or past the range end in that volume has a damaged index entry (such as an ambiguity offset past the `.nsq` file). Ordinary undamaged databases give the same output in both tools.
- **Why.** NCBI's multithreaded buffer fill reads the OID at the range end before comparing it with the end and, in volumes after the first, compares the volume-relative OID with the database-wide range end, reading past the range end as far as the chunk budget goes. LOSAT never reads at or past the range end.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md), approved exception 38.

### Nucleotide sequences of 2^31 bases or more in a database index

- **What you see.** LOSAT counts the length of such a sequence correctly. `blastdbcmd -info` (with and without `-exact_length`) shows the real total and longest length, `-outfmt %l` the real length, `blastdbcmd -metadata` shows the real `number-of-letters`, and a search of the database computes its E-values with the real database length and prints that length in its report (the `-outfmt 0` header and `Number of letters in database` line, the XML `Statistics_db-len`, the JSON `db_len`), also at `-num_threads 1` with a list that leaves the sequence out: every other line of that search is NCBI's. At `-num_threads` 2 or more, a search with a list that leaves such a sequence out goes on past it and writes the `-num_threads 1` result. NCBI BLAST+ 2.17.0 shows a wrong length there (it can be negative, or near 2^64 in the total, in `-metadata` for example 18446744071562068422 where LOSAT shows 2147484102), computes the E-values with the wrong database length and prints it in the report (for example -2,147,483,194 total letters where LOSAT prints 2,147,484,102), and at 2 or more threads stops before the sequence and drops the sequences after it.
- **When.** A nucleotide database whose index gives a sequence of 2^31 (about 2.1 billion) bases or more, used with `blastdbcmd -outfmt %l` or `-info -exact_length`, or with a GI, taxid or Seq-id list (or an alias with such a list). A search or a `blastdbcmd` output that needs the letters of such a sequence is refused (see [What LOSAT refuses](refusals.md)). A damaged index can also give a negative length. Where NCBI's 32-bit multiplication overflows on it (offsets more than 2^31 and at most 2^32 - 2^29 bytes apart, or an ambiguity offset 2^29 bytes or more before the sequence's start), NCBI BLAST+ shows a wrapped length, for example 20, -4 or 2147483622, and LOSAT the negative length of its 64-bit multiplication, -8589934572, -4294967300 or -2147483674 (in `-outfmt %l`, and in the `-info` totals: near 2^64 where NCBI's are 454, 430 and 2,147,484,054). At `-num_threads` 2 or more, LOSAT's search stops at such a sequence, as both tools do at a negative length, while NCBI's goes on past it where its wrapped length is positive. A negative length that does not overflow is the same in both tools.
- **Why.** NCBI multiplies the number of bytes by 4 in a 32-bit integer, which overflows from 2^31 bases (undefined in C++). LOSAT does the multiplication in 64 bits.
- **`blast_formatter`.** A BLAST archive whose alignments hold a subject position of 2^31 or more is formatted with the real positions in every output format, also when it is written again as an archive or as Seq-aligns (`-outfmt` 8, 9, 11 and 12). Where `blast_formatter` reads the length or the letters of such a sequence from the database (with `-db`, every output format except `-outfmt` 8, 9, 11 and 12), it refuses, as LOSAT's searches of such a sequence are refused for now (see [What LOSAT refuses](refusals.md)). NCBI BLAST+ 2.17.0 stops with an error (`number overflow`, `Invalid input format for BLAST Archive.` or `Invalid Dense-seg`) when a subject position of the archive is past its types. When a subject start fits NCBI's 32-bit integer and only the end of the aligned row reaches 2^31 or more, NCBI reads the archive, exits with status 0 and writes that end as a negative number (for example -2147483096 in `-outfmt 6` and `<Hsp_hit-to>-2147483096</Hsp_hit-to>` in `-outfmt 5`, where LOSAT writes 2147484200), and in `-outfmt` 0, 1 and 3 it also leaves the start of the following lines of the row blank; LOSAT writes the true values there. Before this version LOSAT's pairwise (`-outfmt` 0 to 4), XML and JSON (5, 13 to 16) formats wrote NCBI's negative end; the tabular formats (6, 7, 10) already wrote the true end (a difference that no exception recorded before `PD-LOSAT-NCBI-DEFECTS #1884`). A query row that ends at 2^31 or past now ends at NCBI's negative int in `-outfmt` 6, 7 and 10, as in the other formats. The frame of a TBLASTN or TBLASTX subject on the minus strand is counted from the subject's true length, as in LOSAT's searches, where NCBI's 32-bit length of a subject of 2^31 letters or more gives another frame or 0. Query positions and every other number past NCBI's 32-bit limits stop with NCBI's error in both tools. LOSAT's searches of such a sequence are still refused (see above), so no LOSAT or NCBI search writes such an archive yet.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md), approved exception 40.

### Compressed lookup table that needs more than 1024 overflow banks

- **What you see.** LOSAT searches to the end and writes NCBI's output where NCBI exits 0. Where NCBI crashes, LOSAT writes the output NCBI would write with enough banks; for a batch whose queries each fit, that is the output NCBI writes with `BATCH_SIZE=1`. NCBI BLAST+ 2.17.0 aborts (exit status 134, `malloc(): corrupted top size`) when a query batch's table needs more than 1024 overflow banks, and a table that needs exactly 1025 banks runs to its end only because the extra pointer lands in spare bytes of the allocator's block.
- **When.** `blastp -task blastp-fast`, `blastx` and `tblastn` with a very low `-threshold` and a large `-word_size` (for example `-word_size 6 -threshold 0.1`), a few hundred query letters per batch (about 5 GB of memory in NCBI). With the default `-threshold` no search comes near the limit. LOSAT 0.1.0 stopped with an internal error on these searches.
- **Why.** NCBI keeps the overflow cells of the table in banks of 209,710 cells that hang from an array of 1024 pointers and does not check the count. LOSAT takes as many banks as the words need. Where a batch needs more than 1024, NCBI's result is not defined; LOSAT writes the result of a table with enough banks. When each query of the batch fits on its own, NCBI gives that result with `BATCH_SIZE=1`, which searches each query on its own table; a single query that needs more than 1025 banks overruns NCBI's array with `BATCH_SIZE=1` too, so there is no NCBI output to compare with.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md), approved exception 42.

## Platforms

### Last digit of a full-precision value on macOS

- **What you see.** The last (15th) digit of a value printed with all its digits can differ by 1 from the Linux and Windows value.
- **When.** macOS: the E value in `-outfmt 11` and `-outfmt 8` (tabular output is not affected). Values rounded to 6 digits (XML, JSON) or printed with 2 or 3 digits (tabular) are not affected in practice. The WASI modules and the Web engine give the Linux value.
- **Why.** The platform's maths library differs by 1 ULP. NCBI BLAST+ on macOS is expected to show the same (not tested).
- **Record.** [The decision record on the last digit of full-precision values](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-PLATFORM-LIBM.md).

### NCBI's own builds differ across platforms

- **What you see.** If you compare LOSAT with NCBI's own binary on Windows, macOS or Linux aarch64, NCBI's output may differ from its Linux x86_64 output within bounds recorded in the decision. LOSAT's tests compare its output on every platform with the Linux x86_64 bytes: on the release test set it is the same, apart from the macOS last digit above.
- **Record.** [The decision record on differences between NCBI builds](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-NCBI-PLATFORM-VARIANCE.md).

## Command line and files

These cases are about what the program prints around the search, not the search results. They are described in [the decision record on command-line behavior outside the search results](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md).

### Threads with `-subject`

- **What you see.** With `-subject`, NCBI BLAST+ ignores `-num_threads` and writes `'num_threads' is currently ignored when 'subject' is specified.` on the standard error. LOSAT uses the threads you ask for and does not print the line. A strategy's subjects (`-import_search_strategy`) are searched once with the threads you ask for, and the output is that of `-num_threads 1`; NCBI prints every alignment once per thread, or stops with an error. Above the CPU count NCBI also writes `Number of threads was reduced to N to match the number of available CPUs`; LOSAT does not. With `-outfmt 11`, NCBI BLAST+ also puts each of these two warnings in the archive's `messages`; LOSAT does not.
- **Why.** The output is the same at every thread count, so using the threads makes the search faster without changing its output. Every other byte of standard output and standard error equals NCBI's, apart from the version line and the error prefixes, which name LOSAT, and `blastn`'s progress bar on a terminal (next section).
- **Memory with more than 64 threads.** LOSAT's memory grows with each thread, while NCBI BLAST+'s does not grow with `-num_threads` in a `-subject` search, which it runs on one thread. Above 64 threads LOSAT can then use more memory than NCBI BLAST+: in the v0.2.0 tests (development build `ff07c6a7d`, 64 logical CPUs), up to 1.21 times NCBI's peak memory at 96 threads and up to 1.44 times at 128 threads (`tblastn -subject`; also `blastx`, `blastn` and `blastp` with `-subject`, and `tblastn` with a database of one sequence), while LOSAT finished 8 to 69 times sooner.

### `blastn`'s progress bar on a terminal

- **What you see.** While `blastn` searches with `-num_threads` 2 or more against two subjects or more (the records of `-subject` or the sequences of `-db`), it draws a progress bar on the standard error: the elapsed time, a bar and the number of subjects done (`19/33`). When the search of each batch of queries ends, the bar is erased, so nothing of it stays on the screen: the report and the shell's prompt appear where they would without it. NCBI BLAST+ writes nothing there during a search.
- **When.** Only when the standard error is a terminal and, outside Windows, `TERM` is set and is not `dumb`. A standard error sent to a file or a pipe (`2> log.txt`, `2>&1 | less`) gets no byte of it. The library, pylosat and LOSAT Web never draw it.
- **What does not change.** The bytes of the standard output, the `-out` file and the exit status.

### Argument errors and help

- **What you see.** An error found while reading the arguments (an unknown option, a missing value, a value outside its range such as `-word_size 3`) prints NCBI's usage and error messages and exits with status 1, as NCBI BLAST+ does; the second message omits NCBI's `(CArgException::eX) ` part. `-help`, `-help-full` and `-h` print NCBI's help text with LOSAT's name and version in its description line. `-xmlhelp` prints NCBI's XML for the arguments LOSAT runs, with LOSAT's name and version in its description line, and without the arguments LOSAT refuses. `--help` after a program name is not an option, as in NCBI (`Unknown argument: "-help"`, status 1); use `-help`, which LOSAT v0.1.0 also reads. With `-logfile`, the error messages go to the log file and the standard error says `Error in command-line arguments. See error logs for more details.`, as NCBI's does.
- **What does not change.** Errors that NCBI raises after it has read the arguments (where NCBI writes `BLAST query/options error: ...`, input errors and engine errors) keep NCBI's condition, message and exit status. Their prefix names LOSAT (`LOSAT query/options error:`, `LOSAT engine error:`, `LOSAT database error:`, `LOSAT options error:`); see [the version line and the error prefixes](#the-version-line-and-the-error-prefixes-name-losat).

### Wording of messages

- **What you see.** Messages refer to LOSAT, not to NCBI's product: the last line of a query or options error reads `Please refer to the LOSAT user manual.`, and an error that NCBI reports as a C++ exception shows its message only, without NCBI's `NCBI C++ Exception:` header, source file, line, class name and function (`Error: Cannot convert string 'abc' to Int8 (position 0)`). Some message texts that name a class, a function or another internal part of NCBI's C++ Toolkit say it in LOSAT's words (`Empty sequence list` where NCBI writes `Empty CBlastQueryVector`, `Seq-align range: Row is empty` where NCBI writes `CSeq_align::GetSeqRange(): Row is empty`, `FASTA input: Near line 4, ...` where NCBI writes `CFastaReader: Near line 4, ...`, also in LOSAT Web's check of a FASTA input; `In member taxid` where NCBI writes `Frame type= eFrameClassMember, Member name= taxid`; `output stream error` where NCBI writes `basic_ios::clear: iostream error`); some of LOSAT's own refusals that name an NCBI function (`SeqDB_SimplifyAccession`) and the database checks' `Validation failed: [<condition>]` texts keep NCBI's names until a later change of this release.
- **What does not change.** The other words of the message texts, NCBI's diagnostic codes such as `(106.15)`, the exit statuses and every search result. The error prefixes name LOSAT, as [the version line and the error prefixes](#the-version-line-and-the-error-prefixes-name-losat) describes.
- **Record.** [The decision record on command-line behavior outside the search results](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md), exception 12.

### Version text

- **What you see.** `-version` writes `blastn: LOSAT 0.2.0` and a `Package:` line that names LOSAT (`Package: LOSAT 0.2.0, output compatible with blast 2.17.0`). `-version-full`, `-version-full-xml` and `-version-full-json` give NCBI's forms with LOSAT's version and package; the lines in which NCBI's build describes itself (configuration, build signature, dates, revisions) are not written.

### The version line and the error prefixes name LOSAT

- **What you see.** Where NCBI writes its own version, LOSAT writes its own name and version, and where NCBI starts an error with `BLAST`, LOSAT starts it with `LOSAT`.
  - After a program's name, `BLASTP (LOSAT 0.2.0)` where NCBI writes `BLASTP 2.17.0+`: in the first line of `-outfmt 0`, in the `# BLASTP (LOSAT 0.2.0)` line of `-outfmt 7`, in `<BlastOutput_version>` of `-outfmt 5`, in the `"version"` of `-outfmt 13` and `15`, in the `<version>` of `-outfmt 14` and `16`, and in the description line of `-xmlhelp` and of the `-h`, `-help` and `-help-full` texts of every BLAST search program (`Protein-Protein BLAST (LOSAT 0.2.0)`), which the usage of an argument error repeats.
  - On its own, `LOSAT 0.2.0` where NCBI writes `2.17.0+`: in the `ident` of an `-outfmt 11` archive and of `-export_search_strategy`, in the `VN:` of the `@PG` line of `-outfmt 17`, in the first line of `-version` (`blastn: LOSAT 0.2.0`; also `dustmasker`, `segmasker`, `rpsbproc` and `cleanup-blastdb-volumes.py`, where NCBI writes its own versions 1.0.0, 0.5.1 and 1.0), and in `BLAST database client, version LOSAT 0.2.0` of `blastdbcmd -help` and `Application to create BLAST databases, version LOSAT 0.2.0` of `makeblastdb -help` (and the `version LOSAT 0.2.0` line of `makeprofiledb -help`). The banner that `rpsbproc` writes on the standard error reads `Post-RPSBLAST Processing Utility (LOSAT 0.2.0)`.
  - As a number, `0.2.0` in the program's `<version>` of `-xmlhelp`, where NCBI writes `2.17.0` (`1.0.0` for `dustmasker` and `segmasker`, `0.5.1` for `rpsbproc`).
  - The error prefixes are `LOSAT query/options error:`, `LOSAT engine error:`, `LOSAT database error:`, `LOSAT database creation error:`, `LOSAT options error:` and `LOSAT query error:`, where NCBI writes `BLAST query/options error:`, `BLAST engine error:`, `BLAST Database error:`, `BLAST Database creation error:`, `BLAST options error:` and `BLAST query error:`.
- **When.** In every run that writes one of these lines or errors. Every other byte is NCBI's: `-outfmt 6` and `10` (they have no such line), `8`, `9` and `12`, the output of `dustmasker`, `segmasker` and `convert2blastmask`, what `blastdbcmd` retrieves, the files of `makeblastdb`, the `Reference:` lines, `# BLAST processed N queries`, and the structure of the XML and JSON documents (DOCTYPE, namespaces, schema locations, element names). The messages after the prefix, NCBI's diagnostic codes and the exit statuses are unchanged.
- **Why.** The outputs of LOSAT name LOSAT, not NCBI's program. The program's name stays first in each line, so a tool that reads the first word as the program (Biopython's reader of `-outfmt 7`, for example) keeps working.
- **Comparing with NCBI.** To compare LOSAT's output with an NCBI file, map the NCBI file to LOSAT's wording with `python3 -I LOSAT/tests/losat_wording.py map-output <file>` from a LOSAT checkout, or leave these lines out of the comparison.

### SAM output: the `CL:` tag

- **What you see.** In `blastn -outfmt 17` and `blast_formatter -outfmt 17`, the `CL:` tag of the `@PG` line holds LOSAT's own command line, as it was run. `VN:` reads `LOSAT 0.2.0` where NCBI writes `2.17.0+` (see [the version line](#the-version-line-and-the-error-prefixes-name-losat)). The rest of the document is NCBI's, byte for byte. A search run through the library has no command line, so its `@PG` line has no `CL:` tag.
- **Record.** [The decision record on command-line behavior outside the search results](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md), exception 13. See also [Output formats](output-formats.md).

### A write that fails, a closed pipe, memory

- **A search program runs out of memory**: NCBI catches it and writes `BLAST ran out of memory` (exit status 4). LOSAT aborts.
- **The reader of a pipe closes it** (`... | head`): NCBI is ended by the signal (exit status 141 in a shell, no message). LOSAT stops at once and reports the write failure for outfmt 0, 6 and 7 (exit status 6 for outfmt 0). `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask` and `blastdbcheck` stop at once at their output too, with nothing written after it, and end with `BLAST failed to write output` (exit status 6), as the search programs do; so does `blastdb_aliastool` at the text of `-seqid_file_info` and at a list that `-seqid_file_out` writes to `/dev/stdout`; so do those tools, `makembindex`, `makeprofiledb`, `blastdb_aliastool` and `blastdbcheck` at the first message they write to a `-logfile` or a standard error that is the closed pipe, such as `-logfile /dev/stdout` (no text where the standard error is the closed pipe; `makembindex` makes no index when its first progress line is lost; `windowmasker -infmt seqids` runs on to exit status 1, as NCBI's does; an error in the arguments keeps exit status 1). So do `blastdbcmd -metadata`, `makembindex` (`-show_filters`, `-stat`, and index outputs that are named pipes), the log of `makeblastdb` (a reader that is gone when it starts leaves no new file, and an existing database of the name stays as it was), `makeprofiledb` (its deletion log line and writer `cout` line) and `rpsbproc` (its report and its standard error). `makeblastdb` without `-logfile` stops with exit status 6 too at its first message to a standard error that is the closed pipe, its messages about a `.ncbirc` or `-conffile` at the start included: the files it wrote before stay as NCBI's ended run leaves them, and no database is made where NCBI's makes none (a malformed `.ncbirc`, a `-mask_data` file that does not exist, letters of the other molecule type or letters that are not residues, an accession warning with `-parse_seqids`, a title that is not ASCII); an error in the arguments and a refusal of LOSAT's own keep exit status 1. The search programs and `blast_formatter` write their report where NCBI writes it, so a run meets the closed pipe at the write that ends NCBI's run, and a report written whole before the reader closes ends with status 0 in both. A closed pipe on the standard error of a search program or `blast_formatter` loses the messages only: NCBI is ended by the signal at its first message (`blast_formatter` only at a message it writes before it starts on the first search in the archive; a later message does not end it, and it ends as LOSAT does), while LOSAT writes the whole report and ends as NCBI's does when its standard error is a full device.
- **A write that fails otherwise** (a full disk, a file at its size limit): `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask` and `rpsbproc` drop the rest of their output and run on to the end, as NCBI's do; so do `blastdb_aliastool` with the files it writes by their names (`-seqid_file_out`, `-gi_file_out`, its alias files), and those tools with their messages to a `-logfile`. NCBI then ends with exit status 0. LOSAT ends with `BLAST failed to write output` (exit status 6), unless the run already ends with an error. So does `blastdbcheck` at a failed write of its report (on the standard output or in `-logfile`), which ended with exit status 0 before, and `blast_formatter` at a failed write to its `-logfile` (also a pipe whose reader has closed), unless it posted nothing to it. The `-logfile` of the search programs is not yet so, and ends as NCBI's. So do the log of `makeblastdb` (`-logfile` or the standard output) and the files of its build that cannot be opened or written (a volume file, a GI-mask file, the metadata file), the index files and `-stat` file of `makembindex`, the own log and standard output of `makeprofiledb`, `blastdbcmd -metadata` where NCBI ends with exit status 0, and the binary GI list of `blastdb_aliastool -gi_file_in` that cannot be opened (`<gi_file_in>.bgl`, its name without `-gi_file_out`, when that file exists without write permission). A volume file of `makeblastdb` or `makeprofiledb` that cannot be renamed from its numbered name (`db.00.psq` to `db.psq`) stays under that name, as NCBI's does without a message, and LOSAT ends with exit status 6.
- **A version or help text that cannot be written** (`-version`, `-help`, `-h`, `-xmlhelp` and the like, or `losat --help`, on a full disk or a pipe whose reader has gone): NCBI ends with exit status 0 and no message, or is ended by the signal. LOSAT ends with `BLAST failed to write output` (exit status 6) in every program, as a search does when its report cannot be written; `cleanup-blastdb-volumes.py` ends as NCBI's script does (exit status 120).
- **Standard output closed at the start** (`>&-`): NCBI fails on its first write. LOSAT writes the report to `/dev/null` and exits as the search ends.
- **A file of a search cannot be written** (a full disk, a file at its size limit, a closed pipe): the report (SAM output, and the end of a report in the other formats), the ASCII PSSM file of `psiblast` and `deltablast` (`-out_ascii_pssm`), the side files of `-outfmt 13` and `14`, and the strategy file of `-export_search_strategy` (also `-`). NCBI ends with exit status 0, or, at a closed pipe, is ended by the signal (exit status 141 in a shell). Before it ends, NCBI writes a message about the failed write on the standard error for a side file, for the strategy file and for an archive (`-outfmt 11`, for example) whose last write fails as the file is closed; it writes none for SAM output, for the last bytes of a report in the other formats, or for the ASCII PSSM file. LOSAT writes the messages that NCBI writes on a full disk, in its own words, and ends with `BLAST failed to write output` (exit status 6), unless the run already ends with an error. A side file or the strategy file whose write fails before the file is closed stops the run there, after NCBI's message, as NCBI's stops. On a full disk or at a size limit, a file whose only failed write is its last one, as the file is closed, SAM output, the end of a report and the ASCII PSSM file let the run go on, as NCBI's does, and LOSAT's ends with the error after its reports. With `-outfmt 11`, a failed strategy file also puts that message in an error archive at the end of the report. A run whose PSSM query, subject or ASN.1 input makes NCBI's object manager stop at a failed write of a message (once NCBI's messages show their headers only, its message stream has failed) ends there with exit status 6 too, where NCBI's ends with exit status 0.

These are error paths: when the output can be written, the output matches NCBI's.

### Compressed `-query`, `-subject` and `-in`

- **What you see.** A `-query`, `-subject` or `makeblastdb -in` file whose name ends in `.gz`, `.bz2` or `.zst` is read through gzip, bzip2 or zstd. NCBI's search programs read such a file as text and stop at its first line (`CFastaReader: Near line 1, there's a line that doesn't look like plausible data`).
- **When.** A search program inflates the whole file into an unnamed temporary file beside the input before the search. If that directory refuses the file or has no room, the native program uses the temporary directory (`TMPDIR`; see [Environment variables](environment.md#temporary-files)), and the WASI command, which has no temporary directory, stops with an error. `makeblastdb` streams. The name alone decides, in any case. A file that is not what its name says stops the run before the search (`-query: 'x.fa.gz' is named .gz but is not gzip data (...)`, exit status 1).
- **Why.** NCBI's own `makeblastdb` reads `.gz`, `.bz2` and `.zst` names, so LOSAT does the same for the searches. A plain file, or a compressed file read through `-query -`, is unchanged.

### Ignored NCBI C++ Toolkit environment variables

- **What you see.** LOSAT ignores `BLAST_USAGE_REPORT` (and `NCBI_CONFIG__BLAST__BLAST_USAGE_REPORT` / `[BLAST] BLAST_USAGE_REPORT`), `DIAG_*`, `ABORT_ON_THROW`, `DEBUG_STACK_TRACE_LEVEL`, `EXCEPTION_STACK_TRACE_LEVEL`, `NCBI_ABORT_ON_COBJECT_THROW`, `NCBI_ABORT_ON_NULL`, `LOG_TRUNCATE`, `LOG_NOCREATE`, `LOG_PERFLOGGING`, `THREAD_STACK_SIZE`, `GETURL_DEBUG` and `OBJMGR_*`, rather than emulating or refusing them. Every program reads `.ncbirc` once at configuration load (as in NCBI BLAST+ with `BLAST_USAGE_REPORT=false`), `-html` does not write `REGISTRY: <path>` for `GETURL_DEBUG`, and default object-manager cache sizes are assumed.
- **When.** When one of these NCBI C++ Toolkit telemetry, diagnostic, error-handling, thread-stack, formatter-debug or object-manager variables is set in the environment (or `[BLAST] BLAST_USAGE_REPORT` in a registry file), and also in default runs (`BLAST_USAGE_REPORT` unset) with a malformed `.ncbirc` or a symlink-directory registry file, where LOSAT follows NCBI BLAST+'s `BLAST_USAGE_REPORT=false` behavior. Unsupported registry entries such as `[DEBUG] DIAG_POST_LEVEL` in `.ncbirc` or `NCBI_CONFIG__DEBUG__DIAG_POST_LEVEL` are still refused.
- **Why.** LOSAT has no usage telemetry or C++ Toolkit diagnostic/object-manager layer; ignoring these variables avoids rejecting runs in environments that set them while keeping search outputs unchanged. See [Variables that LOSAT does not read](environment.md#variables-that-losat-does-not-read).
- **Record.** [The decision record on command-line behavior outside the search results](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md), exception 15.

### Ignored `SERIAL_VERIFY_DATA_*` environment variables

- **What you see.** LOSAT ignores `SERIAL_VERIFY_DATA_READ`, `SERIAL_VERIFY_DATA_GET` and `SERIAL_VERIFY_DATA_WRITE` at any value and always runs with NCBI BLAST+'s default ASN.1/XML serial data checks, rather than altering error handling or refusing runs when those variables are set. NCBI BLAST+ 2.17.0 changes with some values: with `NO`, `NEVER`, `DEFVALUE` or `DEFVALUE_ALWAYS` it reads on past a missing mandatory member (`READ`), takes a default for a member that is not set (`GET`), or leaves a list element stated as `NULL` out of a PSSM it writes (`WRITE`); with `SERIAL_VERIFY_DATA_WRITE` set to `ALWAYS` its XML report (`-outfmt 5`) stops with an error, and with `DEFVALUE_ALWAYS` it gets an empty `BlastOutput_iterations` element. LOSAT answers those runs as NCBI BLAST+ does without the variable: it stops with NCBI's default error, or writes NCBI's default report.
- **When.** Only when `SERIAL_VERIFY_DATA_READ`, `SERIAL_VERIFY_DATA_GET` or `SERIAL_VERIFY_DATA_WRITE` is set in the environment (for example to `NO`, `NEVER`, `DEFVALUE`, `DEFVALUE_ALWAYS` or `ALWAYS`) and an input or output triggers a check that the variable changes in NCBI BLAST+ 2.17.0. Their registry forms (`[SERIAL] VERIFY_DATA_READ` and the like in `.ncbirc`, `NCBI_CONFIG__SERIAL__VERIFY_DATA_READ` and the like) are still refused, as other unsupported registry entries.
- **Why.** These variables are NCBI C++ Toolkit serialization knobs rather than BLAST search parameters; ignoring them keeps every program on NCBI's default behavior without refusing runs in environments that set them. See [Variables that LOSAT does not read](environment.md#variables-that-losat-does-not-read).
- **Record.** [The decision record on command-line behavior outside the search results](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md), exception 16.

## Databases and tools

### `makeblastdb`

- A `-in` file made of several bzip2 streams or zstd frames is read to the end; NCBI's `makeblastdb` stops after the first and drops the rest silently. A single-stream file builds the same files as NCBI.
- `-gi_mask` on a database in one volume writes an alias file that names the volume by its file name, so the database opens and the build ends with exit status 0 and its metadata file. NCBI's `makeblastdb` names the database by its full path there, which no program can open, and ends with `DB alias files are mutually recursive` (exit status 2). Every other file is NCBI's, and NCBI's programs read the database and its masks.
- An `-out` path with a space or a double quote, or an existing database that has to be replaced, is handled as one database. NCBI treats the path as a list of names and can keep volume files of the old database.
- Database files are compared with NCBI's `makeblastdb` 2.17.0 on Linux x86-64. On Windows and macOS LOSAT follows NCBI's source where the file layout depends on the platform; those files have not been compared with NCBI's builds there. The order of `-randomize` is the Linux builds' on every platform: NCBI's Windows and macOS builds shuffle with their own C++ libraries.

Records: [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md) and [the decision record on database search](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-DATABASE-SEARCH.md).

### `blastdbcmd`

LOSAT writes correct output where NCBI's `blastdbcmd` writes letters or sequences that do not belong to the header or id you asked for. The six cases are `-long_seqids` with `-range` on the minus strand; `gnl|BL_ORD_ID|N` in a version 4 database of several volumes; `-mask_sequence_with` with `-strand minus`; two or more `%m` in one `-outfmt`; `-mask_sequence_with` on a protein without a range; a batch line without masks after a line with masks for the same sequence. In each, LOSAT's output is NCBI's own output for the neighbouring input that does not reach the defect.

Record: [The decision record on blastdbcmd output that NCBI gets wrong](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-BLASTDBCMD-DEVIATIONS.md).

### `windowmasker`: an empty id in `-ids` or `-exclude_ids`

- **What you see.** LOSAT writes NCBI's error `bad id: ...: ignoring` for the line, skips it, and masks (or counts) as NCBI does for the file without that line. NCBI BLAST+ 2.17.0 writes the same error and then crashes (exit status 139) without output.
- **When.** `windowmasker` with an `-ids` or `-exclude_ids` file matched as text (without `-text_match F`), in masking or with `-mk_counts`, when a line gives an empty id: a line that starts with a space or a tab, or a line `>`, `|`, `>|`, `>>` or `>>|` (alone or before a space or a tab).
- **Why.** NCBI's error says that it ignores the id, but NCBI then stores the id far past the end of its list of ids, which is undefined in C++. LOSAT does what the error says.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `blast_formatter`: queries in a set inside the archive's set of queries

- **What you see.** LOSAT writes the report of the same archive with every query at the top level of its set of queries, at every output format it writes. NCBI BLAST+ 2.17.0 crashes (exit status 139) without output.
- **When.** `blast_formatter -archive` of an archive whose set of queries holds a set of queries (more queries than entries at its top level) and whose query masks name no more queries than those top-level entries (including archives without masks). No BLAST+ program writes such an archive; a hand-made one can. Archives whose masks name more queries than the top-level entries are refused.
- **Why.** NCBI counts the queries of the archive by the entries at the top level and its results by every query, and reads past the end of its list of the queries' masks, which is undefined in C++. LOSAT reads every query of the nested sets in order.
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md), approved exception 41.

### `blastdbcheck`: alias count checks and `-ends` near 2^31

- **What you see.** An alias file whose `FIRST_OID`, `LAST_OID`, `MAXOID`, `NSEQ`, `LENGTH` or `OIDLIST` combinations overflow NCBI's 32-bit or 64-bit signed integer arithmetic (such as `FIRST_OID 65535` with `LAST_OID 65535`) passes without a false error, while keeping any unrelated warnings such as a missing `.msk` extension. With `-ends` near `-2147483648`, LOSAT jumps past the end of the volume and fails with `OID not found` just as NCBI does for nearby negative values such as `-ends -2147483638`, whereas NCBI wraps the 32-bit subtraction and passes all OIDs.
- **When.** `blastdbcheck` on alias files or `-ends` options whose arithmetic passes signed 32-bit or 64-bit bounds. All values inside those bounds give NCBI's exact report and exit status.
- **Why.** NCBI's behaviour is signed integer overflow, which is undefined in C++. LOSAT evaluates those expressions in wider signed integers (`i128` for alias count checks, `i64` for OID bounds).
- **Record.** [The decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md).

### `cleanup-blastdb-volumes.py`

- **Version line.** `-version` writes `cleanup-blastdb-volumes.py LOSAT 0.2.0` where NCBI BLAST+ 2.17.0 writes `cleanup-blastdb-volumes.py 1.0`.
- **Record.** [The decision record on command-line behavior outside the search results](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md), exception 14.

## The library

### `-outfmt 11` and a definition line kept as read

- **What you see.** The command line stores the definition line of each query or subject as read, as NCBI does. A caller of the Rust library that hands over already-parsed records without a kept definition line gets `>` and the title, which differs from NCBI's archive for a definition line with extra spaces or control bytes.
- **Record.** [The decision record on the definition line in the BLAST archive](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-ARCHIVE-DEFLINE.md).
