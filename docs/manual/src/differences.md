# Differences from NCBI BLAST+

LOSAT v0.2.0 writes the output of NCBI BLAST+ 2.17.0, apart from the version statement and message wording ([The version line and the error prefixes name LOSAT](#the-version-line-and-the-error-prefixes-name-losat), [Wording of messages](#wording-of-messages)) and the cases below. Refused inputs and options are on [What LOSAT refuses](refusals.md).

Unless another record is linked, items under **Search results** and **Databases and tools** are covered by [the decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md), and items under **Command line and files** by [the decision record on command-line behavior outside the search results](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md).

Everyday differences:

- [Local `-subject` searches in `tblastx` and `tblastn` translate subjects with `-db_gencode`](#a-local--subject-search-of-tblastx-and-tblastn-uses--db_gencode); NCBI uses genetic code 1.
- [`-db` output is identical at every `-num_threads`](#-db-output-does-not-depend-on--num_threads), and [`-subject` searches use `-num_threads`](#threads-with--subject).
- [`tblastx` on large genomes and searches at very small `-evalue` keep finite cutoffs](#cutoff-quotients-past-the-range-of-a-double) where NCBI overflows a double.
- [`-query`, `-subject` and `makeblastdb -in` files named `.gz`, `.bz2` or `.zst` are decompressed](#compressed--query--subject-and--in).
- [SAM output (`-outfmt 17`) records LOSAT's command line](#sam-output-the-cl-tag).
- [Version lines and error prefixes name LOSAT](#the-version-line-and-the-error-prefixes-name-losat).
- [`rpsbproc` keeps hits tied in E-value and bit score in input order](#rpsbproc-hits-that-tie).
- [`deltablast` keeps tied domain hits of one domain in domain-search order](#deltablast-domain-hits-that-tie).

The remaining items are rare cases where NCBI BLAST+ crashes, reads out of bounds, or overflows an integer.

## Search results

### A local `-subject` search of `tblastx` and `tblastn` uses `-db_gencode`

With `-subject` (not `-db`) and `-db_gencode` other than 1, `tblastx` and `tblastn` translate subjects with `-db_gencode`, so alignments, scores and E-values differ from NCBI BLAST+, which translates local subjects with code 1 and only passes `-db_gencode` to the report. `-db` searches, code 1 and `-query_gencode` match NCBI. `tblastn` also accepts genetic code 32 (unlisted in NCBI `tblastn`). Records: [local tblastx subject genetic codes](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-TBLASTX-LOCAL-SUBJECT-GENCODE.md), [genetic code 32 for local tblastn subjects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-TLOSAN-LOCAL-GENCODE-32.md).

### Cutoff quotients past the range of a double

In `blastn`, `tblastx`, `tblastn`, `blastx`, `blastp`, `psiblast`, `rpsblast` and `rpstblastn`, when `K * searchsp / E` overflows a double (above ~`1.8e11` for `K * searchsp` at `E <= 1e-297`, or larger search spaces at larger `-evalue`), LOSAT keeps the finite cutoff from `ln K + ln searchsp - ln E` instead of overflowing to 1. Where `K * searchsp / E` stays finite, output matches NCBI.

- `tblastx` on large genome pairs (including with default options) writes hits where NCBI exhausts memory or time without output.
- `blastn` (`-task blastn`, `megablast`) on large genome pairs at `-evalue 1e-300` avoids extending every seed; tied alignments can pick another equal-score alignment matching NCBI's finite-quotient output (e.g. `-evalue 1e-290`).
- On extreme `-searchsp` and `-evalue 1e-300` inputs, x86-64 NCBI can report extra rows (`blastn`, `tblastx`, `blastx -ungapped`).

### Very many short queries, or a very short query, against one subject

LOSAT links hits in 64-bit arithmetic where NCBI BLAST+ 2.17.0 crashes (exit status 139, no output):

- `tblastx` against one subject (`-subject` of one sequence or a one-sequence `-db`; extra subjects totalling under 3 bases count as none) when a query batch has so many very short queries that its average translated length rounds down to 0 (fewer with `-strand plus` or `minus`). Adding at least one codon in other subjects matches NCBI; adding a hitless second subject alters linking parameters, so no completing NCBI run checks this case.
- `tblastx` (e.g. `-window_size 0`, or `-word_size 2 -threshold 1`), `tblastn -ungapped` (`-word_size 2 -threshold 1`) and `blastx -ungapped` (`-window_size 0 -word_size 2 -threshold 1`) on a very short query against one very short subject (or a few totalling a few residues). `tblastx` refuses subjects under 12 bases ([What LOSAT refuses](refusals.md#tblastx)). Frames with competing hit chains can link differently from a two-subject `-dbsize` run.

### One-hit gapped starts past the end of a sequence

In `blastp`, `blastx`, `tblastn` and round 1 of `psiblast` with `-window_size 0` and a low `-threshold`, when a one-hit alignment's 11-letter window passes a sequence's end, LOSAT treats letters past the end as the end marker: it matches NCBI where NCBI finishes and completes where NCBI crashes.

### `-db_hard_mask` when a sequence's first mask runs to its end

Applies under `-db_hard_mask` when a sequence's first non-empty mask runs to the end after a single unmasked piece (an all-masked sequence or masked tail): `blastn` at word size 11+ (`megablast`, `blastn`, `dc-megablast`), `blastp` and `blastx` at any word size, and `tblastn`/`tblastx` in any reading frame whose first piece from the frame's start ends at a mask with no later piece in that frame. (`blastn -task blastn-short` refuses such databases; [What LOSAT refuses](refusals.md).)

LOSAT searches only before the mask and keeps masked letters masked (`X`, or `N` in nucleotides) in alignments and statistics (matching NCBI where no shorter mask exists, such as a 1–2 base end mask on a very short sequence). NCBI scans into the mask and can add or alter alignments, lose the next sequence's alignments, repeat an alignment (`tblastx`), or crash.

### `-db_hard_mask` with a short mask at an end of a sequence (`tblastn`, `tblastx`)

In `tblastn` or `tblastx` with `-db_hard_mask` on a sequence with an empty mask at its start, a mask within its first two bases, or a mask in the 1–2 bases after its last whole codon (leaving a reading frame an empty initial part), NCBI crashes. LOSAT searches the frame with masked bases kept masked in all frames and reads the real base during preliminary search (unlike dropping the short mask for stored `N`, which NCBI's preliminary search replaces randomly).

### `-db_hard_mask` with overlapping masks that reach a neighbouring sequence

In `blastp`, `blastx`, `tblastn` and `tblastx` with `-db_hard_mask` on overlapping or nested masks (such as `segmasker` output; `tblastn` and `tblastx` require start-ordered masks; more sequences qualify at `-window_size 0`), word hits after overlapping masks in NCBI can hit diagonal-table entries left by an adjacent sequence (or, in multi-batch `blastp` at 10,000 letters / `BATCH_SIZE`, the sequence's own entries). NCBI's rows can then vary across `-num_threads`, add or miss a short alignment, or alter `-ungapped` E-values.

LOSAT isolates affected sequences from neighbours' diagonal entries (and per batch in `blastp`), giving identical rows at every `-num_threads` (matching 1-thread NCBI when other sequences hold no matching query words, while keeping the 1-thread dependence on preceding sequence lengths).

### Titles made only of punctuation

In `blastn`, `tblastn` or `tblastx` `-outfmt 0` on a hit subject whose definition line is only commas, semicolons, tildes and spaces ending in a run of them (e.g. `, ,` -> `, `), and for the tabular id of a database record `lcl|Subject_N , ,`, LOSAT stops title clean-up at the string end and writes the report; NCBI crashes.

### Query chunks that NCBI would split again

In `blastn` when `CHUNK_SIZE` and `OVERLAP_CHUNK_SIZE` leave a split query chunk long enough to be split again, LOSAT searches each chunk once (matching NCBI at the largest non-resplitting overlap, within weak chunk-boundary alignments); NCBI stops with a null-pointer exception (exit status 3).

### `-culling_limit` near the largest 32-bit integer

With `-culling_limit` `2147483645` to `2147483647` in any program, LOSAT culls nothing (as at `2147483644`); NCBI overflows signed 32-bit `+ 3` so `2147483646` and `2147483647` act as `1`. Other limits match NCBI.

### Hit list sizes from 2^30

In gapped `blastn`, `blastp`, `psiblast`, `rpsblast`, `blastx`, `rpstblastn` and `tblastn`, hit list sizes (`-max_target_seqs`, `-num_alignments`, or `-num_descriptions` in `-outfmt` 0–4) of `2^30`+ (`2^30 - 25`+ with composition-based statistics) keep every hit in LOSAT, like `2^30 - 26`; NCBI overflows 32-bit preliminary sizes, keeping 10 hits per query (up to `2^31 - 51` without composition-based statistics) or 2–48 (from `2147483624` with them) or crashing. Ungapped searches and `tblastx` keep the size itself in both tools.

With `-best_hit_overhang` or `-best_hit_score_edge`, NCBI overflows `2 × size` in 32 bits from `2^30 - 50` (`2^29 - 25` with composition-based statistics, `2^30` ungapped), keeping alignments removed at smaller sizes; LOSAT gives the result of the size just below. Smaller sizes match NCBI.

### `-in_pssm` with a very small or negative gapped Lambda

In `psiblast -in_pssm` or `tblastn -in_pssm` when gapped Lambda is negative or so small that the hit-saving cutoff score exceeds 32-bit signed range (~`7e-9` or less on a 30-column PSSM at default `-evalue`, depending on `-evalue` and lengths), LOSAT finds the cutoff without overflow and reports no hits when no score reaches it; NCBI loops endlessly or writes the same empty report.

### Large `-task megablast` gap costs

`blastn -task megablast` (with or without `-no_greedy`) accepts `-gapopen` and `-gapextend` up to `2147483647`, matching NCBI wherever NCBI finishes. For very large costs without `-no_greedy`, where NCBI fails with `BLAST engine error: Unknown error code -1`, crashes, or runs out of memory, LOSAT finishes with the unoverflowed alignments.

### `gb`, `emb` and `dbj` ids

When definition lines give one accession prefix two of `gb`, `emb` and `dbj`, custom tabular fields (`sseqid` with `-db`; `qseqid` with `-parse_deflines`; `sseqid` and `sallseqid` with `-subject -parse_deflines`) and `-outfmt` 5, 8, 9, 11, 12 and 13–16 print the stored type in LOSAT (matching NCBI with `OBJECTS_PACK_TEXTID=0`). NCBI can print another type (e.g. `gb|AF000002.1|` for `emb|AF000002.1|`). Default tabular fields do not show this.

### `-taxids 1`, and an accession on very many sequences

- `-taxids 1` (root) with `-db`, and `blastdbcmd -taxids`, expands to every taxid in the taxonomy file and finishes; NCBI searches without end.
- `-seqidlist` or `-negative_seqidlist` (and `blastdbcmd -entry`) naming an accession stored on more than ~500 sequences in a version 5 database succeeds; NCBI fails with `Accessions to Oids lookup error`.

### Numbers and nesting in a PSSM, mask, archive, search strategy, database input or XML file

| Case | When | What LOSAT does |
| --- | --- | --- |
| Real exponent past 32-bit `int` (e.g. `1.55e-2147483647`) | ASN.1 or XML input holding such a number | Reads the exact exponent (smallest normal double); NCBI overflows to the largest double. |
| Deeply nested PSSM | `psiblast`/`tblastn -in_pssm`, `psiblast -out_pssm` | Reads and writes to any depth; NCBI recurses and can crash (exit status 139, no output) on an 8 MiB stack. |
| Deeply nested mask locations (`mix`, `equiv`) | `makeblastdb -mask_data` | Reads to any depth; NCBI crashes (exit status 139, no database) at ~6,500–6,900 levels on an 8 MiB stack. |
| Deeply nested ASN.1 | `blast_formatter -archive`, `-import_search_strategy`, `rpsbproc` archive, `makeblastdb -input_type asn1_txt` or `asn1_bin` | Reads to any depth, except inputs refused at every depth (`Seq-align` with `disc` segments in `rpsbproc`, [Rare and pathological inputs](refusals-edge-cases.md); strategies of non-importing programs, [What LOSAT refuses](refusals.md)). NCBI crashes (exit status 139) at ~2,900–6,900 levels on an 8 MiB stack. |
| `-2147483648` or `-9223372036854775808` in PSSM | `psiblast -out_pssm` | Writes the number; NCBI overflows and prints `-8` or `-0`. |
| Database length `-9223372036854775808` | Alias `LENGTH` `9223372036854775808` or `-dbsize -9223372036854775808` in `-outfmt` 5, 14, 16, `-export_search_strategy`, `-outfmt 11` | Writes `-9223372036854775808`; NCBI prints `-0`. |

### `rpsbproc`: ids and positions past 2^31

On data reaching 2^31+, `rpsbproc` prints positions and orders PSSM ids without 32-bit overflow (NCBI prints `-2147483648` at 2^31), and counts a motif check reading past the motif-position list as failed, dropping the site.

### `rpsbproc`: hits that tie

In `DOMAINS` lines of `-m std` and `-m full`, hits of one query tied in E-value and bit score keep their archive or XML order; `-nan` E-values sort after numbers, and `-nan` bit scores sort last within an E-value. NCBI's unstable sort can reorder tied or `-nan` hits and change representative or `Specific` hits (altering `-m std`'s printed line, swapping `-m full` hit types, or changing sites and motifs when `-nan` occurs).

### `deltablast`: domain hits that tie

When `deltablast` builds a round-1 PSSM from conserved domains (such as `cdd_delta`), equal-E-value hits of one domain keep domain-search order, and intersected segments with equal domain start keep intersection order. Where NCBI's unstable sort reorders overlapping tied hits of one domain (or two tied hits overlapped by a worse hit of that domain), or an endpoint segment tie on a hit with 17+ intersected segments overlapping another hit, trimming and the query's PSSMs, alignments and statistics across rounds can differ.

### `deltablast`: a `-query_loc` part that NCBI crashes on

In `deltablast -query_loc` starting after the first letter when the last kept domain hit ends further into the record than the part's length, LOSAT completes the search with the alignments and PSSM files of searching the part's letters as query (shown in part coordinates with the record's length and letters). NCBI writes out of bounds and crashes or writes different results. Parts starting at 1 or with shorter domain hits match NCBI.

### Organism report (`-outfmt 18`) for a sequence with a definition line without a Seq-id

In `-outfmt 18` (text and `-html`) across `blastp`, `blastn`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast` and `rpstblastn`, on a hand-edited database sequence having a definition line without a Seq-id (`makeblastdb` and `makeprofiledb` write none) and 2+ alignments (HSPs), LOSAT writes rows before that line once per subject with the first alignment's bit score and E-value (matching `-max_hsps 1`). NCBI repeats those rows per HSP. Single-alignment subjects and sequences whose first line lacks a Seq-id (nothing written) match NCBI.

### A taxonomy record past NCBI's mapping of `taxdb.btd`

On a damaged `taxdb.btd` whose record ends past NCBI's memory mapping, LOSAT writes NCBI's completed output when those out-of-map bytes are not written (NCBI may crash depending on memory layout). Outputs that would write those bytes are refused ([What LOSAT refuses](refusals.md)).

### An index file whose header runs past NCBI's mapping

On a damaged database index (`.pin`, `.nin`) whose header passes the file's last 4,096-byte page, LOSAT writes NCBI's completed output when only in-page fields are used (e.g. `blastdbcmd -list` with `%f %p %t` when the title has an in-page NUL; NCBI may complete, crash, or fail with `Could not construct all volumes.`). Outputs reading past-page fields are refused: non-`-list` programs when sequence/letter counts pass the page, `blastdbcmd -info`, `-list` formats reading past-page fields, and version 5 databases whose title passes the page before the LMDB filename.

### `blastx -use_sw_tback` in e-value mode

In `blastx -use_sw_tback` with `-sum_stats false` (or `-max_intron_length` 1–4), when a hit falls in frame index `6 × query_place_in_batch + 0..5` (frames `+1, +2, +3, -1, -2, -3`) at or above the batch's query count (such as any hit outside `+1` in a one-query batch or a single query filling the 10,002-letter batch), LOSAT writes a deterministic report identical across `-num_threads`. NCBI reads past its per-query lists and crashes, fails with `Traceback failed`, or varies across runs.

### `blastn -use_index true` with `-db_hard_mask`

In `blastn -use_index true` with a MegaBLAST index and `-db_hard_mask`, LOSAT treats masked letters as non-matching and reports deterministic alignments in unmasked stretches across `-num_threads` (matching unindexed `-db_hard_mask` at default `-window_size 0`, and keeping the index's seed choice at `-window_size` > 0). Unmasked sequences match NCBI unless a match runs into masked letters of the next indexed sequence; on masked sequences NCBI misnumbers index pieces and reports fewer, different or thread-varying rows.

### `blastn -use_index true` with an index of only some volumes

In `blastn -use_index true` when only some `-db` volumes have a readable MegaBLAST index (e.g. a missing or unreadable `.shd` file) across multiple query batches or split long-query pieces, LOSAT searches the index on every batch with deterministic output across `-num_threads`. After batch 1, NCBI misses alignments or fails with `double free detected` or a crash. Batch 1 and fully indexed databases match NCBI.

### `-db` output does not depend on `-num_threads`

- **Thread independence.** `-db` output equals NCBI's `-num_threads 1` output at every `-num_threads` (NCBI can vary, e.g. `blastp` composition-based statistics batch redos).
- **`-mt_mode`.** `blastn`, `blastp`, `blastx` and `tblastn` accept `-mt_mode 0`, `1` and `2` without changing the `-num_threads 1` output; unlike NCBI `-mt_mode 1`, LOSAT does not repeat `-outfmt 0` footers, XML documents, or `-import_search_strategy` warnings after `[Query 1-2]` per batch.
- **GI-indexed masks.** With `-db_soft_mask` or `-db_hard_mask` on a `makeblastdb -gi_mask` database at `-num_threads` > 1, LOSAT writes `-num_threads 1` output; NCBI's `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` can fail with a memory-map error or crash.
- **Record.** [The decision record on database search](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-DATABASE-SEARCH.md).

### Database sequence of length 0 at more than one thread

When `blastp`, `blastx`, `psiblast`, `blastn`, `tblastn` or `tblastx` searches a `-db` containing a length-0 sequence (from non-NCBI tools; `makeblastdb` drops empty records) at `-num_threads` 2+, LOSAT skips length-0 sequences and writes `-num_threads 1` output; NCBI aborts (exit status 134, `Sequence not returned.`). Approved exception 36.

### Alias `FIRST_OID`/`LAST_OID` ranges at more than one thread

At `-num_threads` 2+ on a top-level alias whose sole filter is `FIRST_OID`/`LAST_OID` ending inside a volume, if an OID at or past the range end has a damaged index entry (e.g. an ambiguity offset past `.nsq`), LOSAT reads only inside the range and writes `-num_threads 1` output; NCBI reads at/past the range end and can crash (`SIGSEGV`). Undamaged databases match. Approved exception 38.

### Nucleotide sequences of 2^31 bases or more in a database index

On a nucleotide `-db` index with a sequence of 2^31+ bases, LOSAT multiplies bytes by 4 in 64 bits instead of overflowing 32 bits (approved exception 40):

- **Lengths and filtered searches.** `blastdbcmd -info` (with or without `-exact_length`), `blastdbcmd -outfmt %l`, `blastdbcmd -metadata` (`number-of-letters`), and search E-values and database-length fields (`-outfmt 0` header and `Number of letters in database`, XML `Statistics_db-len`, JSON `db_len`) use the true length (including at `-num_threads 1` when a GI, taxid, Seq-id or alias list excludes the sequence), and list-filtered searches continue past it at `-num_threads` 2+ with `-num_threads 1` output. NCBI wraps the length (negative or near-2^64 totals) and stops before the sequence at 2+ threads. Reading the sequence's letters in a search or `blastdbcmd` is refused ([What LOSAT refuses](refusals.md)).
- **Damaged negative-length offsets.** Where damaged offsets overflow NCBI's 32-bit multiplication (offsets > 2^31 and <= `2^32 - 2^29` bytes apart, or ambiguity offset >= `2^29` bytes before start), LOSAT reports the negative 64-bit length in `-outfmt %l` and `-info` totals and stops at the sequence at `-num_threads` 2+, whereas NCBI wraps (continuing if positive). Unoverflowed negative lengths match.
- **`blast_formatter`.** Archives with subject positions >= 2^31 (not produced by LOSAT or NCBI searches yet) format true subject positions in every output format (including `-outfmt` 8, 9, 11 and 12) and count `tblastn`/`tblastx` minus-strand frames from the true subject length; `-db` formats reading the sequence's length or letters (all except 8, 9, 11 and 12) are refused ([What LOSAT refuses](refusals.md)). NCBI errors (`number overflow`, `Invalid input format for BLAST Archive.`, `Invalid Dense-seg`) or—when only the aligned subject end reaches 2^31+—exits 0 with a negative end (e.g. `-outfmt 6` and `<Hsp_hit-to>` in `-outfmt 5`), blank continuation starts in `-outfmt` 0, 1 and 3, and a wrapped frame. Query ends >= 2^31 keep NCBI's negative int (including `-outfmt` 6, 7 and 10), and other values past 32-bit limits error in both tools.

### Compressed lookup table that needs more than 1024 overflow banks

In `blastp -task blastp-fast`, `blastx` and `tblastn` with large `-word_size` and very low `-threshold` (e.g. `-word_size 6 -threshold 0.1`), when a batch's compressed lookup table needs > 1024 overflow banks, LOSAT allocates the needed banks (matching NCBI up to 1025 banks where NCBI exits 0, and matching `BATCH_SIZE=1` when each query fits alone). NCBI aborts (exit status 134, `malloc(): corrupted top size`) above 1024/1025 banks. With default `-threshold` no search comes near the limit. Approved exception 42.

## Platforms

### NCBI's own builds differ across platforms

Native NCBI binaries on Windows, macOS and Linux aarch64 can differ from NCBI's Linux x86_64 output within bounds recorded in [the decision record on differences between NCBI builds](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-NCBI-PLATFORM-VARIANCE.md). LOSAT matches the Linux x86_64 bytes on every supported platform, macOS included.

## Command line and files

### Threads with `-subject`

- **What you see.** With `-subject`, LOSAT uses `-num_threads` and omits `'num_threads' is currently ignored when 'subject' is specified.` on standard error. Above the CPU count it also omits `Number of threads was reduced to N to match the number of available CPUs`. With `-outfmt 11`, NCBI BLAST+ also puts each of these two warnings in the archive's `messages`; LOSAT does not. `-import_search_strategy` subjects are searched once using `-num_threads` with `-num_threads 1` output (NCBI repeats alignments per thread or errors). Every other byte of standard output and standard error equals NCBI's, apart from the version line and the error prefixes, which name LOSAT, and `blastn`'s progress bar on a terminal (next section).
- **Memory with more than 64 threads.** LOSAT's memory grows with `-num_threads`, while 1-thread NCBI `-subject` does not. Above 64 threads LOSAT can use more memory than NCBI BLAST+: in the v0.2.0 tests (development build `ff07c6a7d`, 64 logical CPUs), up to 1.21 times NCBI's peak memory at 96 threads and up to 1.44 times at 128 threads (`tblastn -subject`; also `blastx`, `blastn` and `blastp` with `-subject`, and `tblastn` on a one-sequence `-db`), while LOSAT finished 8 to 69 times sooner.

### `blastn`'s progress bar on a terminal

CLI `blastn` at `-num_threads` 2+ against 2+ subjects (`-subject` or `-db`) draws elapsed time, a bar and `done/total` on standard error and erases it after each query batch, only when standard error is a terminal and (outside Windows) `TERM` is set and not `dumb`. Files or pipes (`2> log.txt`, `2>&1 | less`), the library, `pylosat` and LOSAT Web receive no progress bytes; standard output, `-out` and exit status are unchanged.

### Argument errors and help

Argument errors (unknown option, missing value, out-of-range value such as `-word_size 3`) print NCBI's usage and error messages and exit with status 1, omitting `(CArgException::eX) ` from the second message; with `-logfile`, messages go to the log and standard error says `Error in command-line arguments. See error logs for more details.`. `-help`, `-help-full` and `-h` print NCBI's help naming LOSAT; `-xmlhelp` prints NCBI's XML naming LOSAT and omits refused arguments. `--help` after a program name fails (`Unknown argument: "-help"`, status 1); use `-help`. Post-parse errors (`BLAST query/options error: ...` in NCBI, input/engine errors) keep NCBI's condition, message and exit status with LOSAT prefixes.

### Wording of messages

Query/options errors end with `Please refer to the LOSAT user manual.`, and C++ exceptions print only the message without `NCBI C++ Exception:`, source file/line, class or function (e.g. `Error: Cannot convert string 'abc' to Int8 (position 0)`). Internal NCBI C++ Toolkit names use LOSAT wording (`Empty sequence list` for `Empty CBlastQueryVector`; `Seq-align range: Row is empty` for `CSeq_align::GetSeqRange(): Row is empty`; `FASTA input: Near line 4, ...` for `CFastaReader: Near line 4, ...`, including LOSAT Web FASTA checks; `In member taxid` for `Frame type= eFrameClassMember, Member name= taxid`; `output stream error` for `basic_ios::clear: iostream error`), LOSAT refusals name the step rather than the function (`throws in NCBI's simplification of the id` for `SeqDB_SimplifyAccession`), and `blastdbcheck -verbosity 3` prints `Validation failed: ` in words (e.g. `Validation failed: a range of bytes read from a database file is empty` instead of `[start < end] at .../seqdbfile.hpp:128`). Other words, diagnostic codes like `(106.15)`, exit statuses and search results are unchanged (exception 12).

### Version text

`-version` writes `blastn: 2.17.0+ compatible (LOSAT 0.2.0)` (for NCBI's `blastn: 2.17.0+`) and `Package: LOSAT 0.2.0, output compatible with blast 2.17.0`. `-version-full` (starting with the same two lines), `-version-full-xml` and `-version-full-json` use NCBI's layouts with LOSAT's version and package and omit NCBI's build-configuration, signature, date and revision lines.

### The version line and the error prefixes name LOSAT

| Form | Where it appears | What LOSAT writes |
| :--- | :--- | :--- |
| Program + version (`BLASTP 2.17.0+` in NCBI) | `-outfmt 0` line 1; `-outfmt 7` `# BLASTP (LOSAT 0.2.0)`; `-outfmt 5` `<BlastOutput_version>`; `-outfmt` 13, 15 `"version"`; `-outfmt` 14, 16 `<version>`; search `-xmlhelp`, `-h`, `-help`, `-help-full` and argument-error usage descriptions | `BLASTP (LOSAT 0.2.0)` (descriptions: `Protein-Protein BLAST (LOSAT 0.2.0)`) |
| Standalone version (`2.17.0+` in NCBI) | `-outfmt 11` and `-export_search_strategy` `ident`; `-outfmt 17` `@PG` `VN:`; `blastdbcmd`, `makeblastdb` and `makeprofiledb` `-help` (`BLAST database client, version LOSAT 0.2.0`, `Application to create BLAST databases, version LOSAT 0.2.0`, `version LOSAT 0.2.0`); `rpsbproc` stderr banner | `LOSAT 0.2.0` (`rpsbproc` banner: `Post-RPSBLAST Processing Utility (LOSAT 0.2.0)`) |
| `-version` / `-version-full` line 1 | Every program | NCBI's line + ` compatible (LOSAT 0.2.0)`: `2.17.0+` for BLAST+ programs; `1.0.0` for `dustmasker`, `segmasker`, `windowmasker`; `0.5.1` for `rpsbproc`; `2.17.0` (no `+`) for `makembindex`; `cleanup-blastdb-volumes.py 1.0 compatible (LOSAT 0.2.0)` |
| `-xmlhelp` `<version>` | Program `<version>` element of `-xmlhelp` | `0.2.0` (NCBI: `2.17.0`; `1.0.0` for `dustmasker`, `segmasker`, `windowmasker`; `0.5.1` for `rpsbproc`) |
| Error prefixes (`BLAST ... error:` in NCBI, `Database` capitalized there) | Standard error and archive messages | `LOSAT query/options error:`, `LOSAT engine error:`, `LOSAT database error:`, `LOSAT database creation error:`, `LOSAT options error:`, `LOSAT query error:` |

Unchanged: `-outfmt` 6, 8, 9, 10 and 12, `dustmasker`/`segmasker`/`convert2blastmask` output, `blastdbcmd` retrievals, `makeblastdb` files, `Reference:`, `# BLAST processed N queries`, XML/JSON DOCTYPE/namespaces/schemas/elements, diagnostic codes and exit statuses. Keeping the program name first preserves parsers like Biopython's `-outfmt 7` reader. Map NCBI outputs for comparison with `python3 -I LOSAT/tests/losat_wording.py map-output <file>`.

### SAM output: the `CL:` tag

In `blastn -outfmt 17` and `blast_formatter -outfmt 17`, `@PG` `CL:` holds LOSAT's command line (with `VN:LOSAT 0.2.0`); library searches omit `CL:`. All other SAM bytes match NCBI (exception 13; [Output formats](output-formats.md)).

### A write that fails, a closed pipe, memory

When outputs can be written, output matches NCBI. On resource or write failures:

| Failure | When it applies | What LOSAT does |
| ---- | ---- | ---- |
| Out of memory | Search program allocation failure | Aborts (NCBI writes `BLAST ran out of memory`, exit status 4). |
| Closed pipe (`... \| head`; NCBI exits 141) — searches and `blast_formatter` | Report stdout, `-logfile`, or stderr on a closed pipe | Report writes match NCBI's write points: reports completed before close exit 0, and writes hitting a closed pipe report the failure (`outfmt` 0, 6 and 7; exit status 6 for `outfmt` 0). Closed-pipe `-logfile` (`-logfile /dev/stdout`) exits 6 (`BLAST failed to write output`). Closed-pipe stderr drops messages and finishes the report (NCBI exits 141 on its first message, or in `blast_formatter` before the first archive search). |
| Closed pipe — databases and tools | Output, `-logfile` or stderr on a closed pipe in `blastdbcmd` (incl. `-metadata`), `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask` and `blastdbcheck`; `blastdb_aliastool` (`-seqid_file_info`, `-seqid_file_out /dev/stdout`, `-logfile`, stderr); `makembindex` (`-show_filters`, `-stat`, named-pipe index outputs, `-logfile`, stderr); `makeblastdb` (log on stdout or `-logfile`, or stderr without `-logfile` incl. `.ncbirc`/`-conffile` startup messages); `makeprofiledb` (deletion log, writer `cout`, `-logfile`, stderr); `rpsbproc` (report, stderr) | Stops at once with `BLAST failed to write output` (exit status 6; no text on closed-pipe stderr; argument errors and LOSAT refusals keep exit status 1; `windowmasker -infmt seqids` runs on to exit status 1 as in NCBI). `makembindex` writes no index if its first progress line is lost; `makeblastdb` leaves existing databases untouched if the log reader is already gone, and writes no database wherever NCBI makes none (malformed `.ncbirc`, missing `-mask_data`, wrong-molecule/non-residue letters, `-parse_seqids` accession warning, non-ASCII title). |
| Other write failures (full disk, size limit, unopenable file; NCBI exits 0) | `blastdbcmd` (output, `-metadata`), `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `rpsbproc`; `blastdb_aliastool` (`-seqid_file_out`, `-gi_file_out`, alias files, unopenable `<gi_file_in>.bgl` of `-gi_file_in` without `-gi_file_out`); `blastdbcheck` (stdout, `-logfile`); `-logfile` of `blast_formatter` (incl. closed pipe) and of `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn` (incl. LOSAT Web) when a message is posted; `makeblastdb` (log, volume/GI-mask/metadata files); `makembindex` (index, `-stat`); `makeprofiledb` (log, stdout); failed volume rename (`db.00.psq` to `db.psq`) in `makeblastdb`/`makeprofiledb` | Ends with `BLAST failed to write output` (exit status 6) unless already failing (retrievers/maskers/`rpsbproc`/`blastdb_aliastool` drop remaining output and run to completion first, and unrenamed `db.00.psq` files keep their numbered names, as in NCBI). |
| Version or help write failure | `-version`, `-help`, `-h`, `-xmlhelp`, `losat --help` on full disk or closed pipe | Ends with `BLAST failed to write output` (exit status 6) in every program except `cleanup-blastdb-volumes.py`, which exits 120 like NCBI's script (NCBI exits 0 or 141). |
| Closed stdout at start (`>&-`) | Process started with stdout closed | Writes report to `/dev/null` and exits normally (NCBI fails on first write). |
| Search output or side file write failure | Full disk, size limit or closed pipe on SAM (`-outfmt 17`), end of report in other formats, `-out_ascii_pssm` (`psiblast`, `deltablast`), `-outfmt` 13/14 side files, `-export_search_strategy` (incl. `-`), or object-manager message-stream failure on PSSM/subject/ASN.1 input | Writes NCBI's full-disk stderr messages in LOSAT wording (side files, strategy file—also put in an `-outfmt 11` error archive—and archive close failures; none for SAM, report end or `-out_ascii_pssm`), stops mid-write on side/strategy/message-stream failure or after reports on close-only/SAM/report-end/`-out_ascii_pssm` failure, and exits 6 (`BLAST failed to write output`) unless already failing (NCBI exits 0 or 141). |

### Compressed `-query`, `-subject` and `-in`

`-query`, `-subject` and `makeblastdb -in` files ending in `.gz`, `.bz2` or `.zst` (by filename suffix alone; plain files and `-query -` are unchanged) are read via gzip, bzip2 or zstd; NCBI's search programs read them as text and fail at line 1 (`CFastaReader: Near line 1, there's a line that doesn't look like plausible data`). Searches inflate to an unnamed temporary file beside the input, falling back to `TMPDIR` on native builds ([Environment variables](environment.md#temporary-files)) or erroring on WASI; `makeblastdb` streams. Mismatched data fails before searching (`-query: 'x.fa.gz' is named .gz but is not gzip data (...)`, exit status 1).

### Ignored NCBI C++ Toolkit environment variables

LOSAT ignores `BLAST_USAGE_REPORT` (`NCBI_CONFIG__BLAST__BLAST_USAGE_REPORT`, `[BLAST] BLAST_USAGE_REPORT`), `DIAG_*`, `ABORT_ON_THROW`, `DEBUG_STACK_TRACE_LEVEL`, `EXCEPTION_STACK_TRACE_LEVEL`, `NCBI_ABORT_ON_COBJECT_THROW`, `NCBI_ABORT_ON_NULL`, `LOG_TRUNCATE`, `LOG_NOCREATE`, `LOG_PERFLOGGING`, `THREAD_STACK_SIZE`, `GETURL_DEBUG` and `OBJMGR_*`: `.ncbirc` is read once at configuration load (as with `BLAST_USAGE_REPORT=false` in NCBI, including malformed `.ncbirc` or symlink-directory registry paths), `-html` omits `REGISTRY: <path>`, and default object-manager cache sizes apply. Unsupported registry entries like `[DEBUG] DIAG_POST_LEVEL` or `NCBI_CONFIG__DEBUG__DIAG_POST_LEVEL` remain refused (exception 15; [Variables that LOSAT does not read](environment.md#variables-that-losat-does-not-read)).

### Ignored `SERIAL_VERIFY_DATA_*` environment variables

LOSAT ignores `SERIAL_VERIFY_DATA_READ`, `SERIAL_VERIFY_DATA_GET` and `SERIAL_VERIFY_DATA_WRITE` (e.g. `NO`, `NEVER`, `DEFVALUE`, `DEFVALUE_ALWAYS`, `ALWAYS`) and always uses NCBI's default ASN.1/XML checks (where NCBI with those values can skip a missing mandatory member on `READ`, take a default for an unset member on `GET`, omit a `NULL` list element in a written PSSM on `WRITE`, or in `-outfmt 5` error on `ALWAYS` and write an empty `BlastOutput_iterations` on `DEFVALUE_ALWAYS`). Registry forms (`[SERIAL] VERIFY_DATA_READ` in `.ncbirc`, `NCBI_CONFIG__SERIAL__VERIFY_DATA_READ`) remain refused (exception 16; [Variables that LOSAT does not read](environment.md#variables-that-losat-does-not-read)).

## Databases and tools

### `makeblastdb`

| Input or option | When | What LOSAT does |
| :-- | :-- | :-- |
| Multi-stream `.bz2` or `.zst` `-in` | Concatenated bzip2 streams or zstd frames | Reads every stream/frame (single-stream files match NCBI; NCBI drops data after the first). |
| `-gi_mask` in one volume | Single-volume `-gi_mask` build | Writes the volume's filename in the alias file, writes metadata and exits 0; NCBI writes the full path and fails with `DB alias files are mutually recursive` (exit status 2). |
| `-out` with space/quote or existing DB | `-out` containing spaces or double quotes, or replacing an existing database | Treats `-out` as one database and removes old volumes; NCBI splits `-out` and can leave old volume files. |
| Platform layout and `-randomize` | Windows and macOS | Matches Linux x86-64 `makeblastdb` 2.17.0 (platform-dependent layout follows NCBI source on Windows/macOS; `-randomize` uses the Linux shuffle order on every platform). |

Also covered by [the decision record on database search](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-DATABASE-SEARCH.md).

### `makeprofiledb`: keeping a database found only in `BLASTDB`

With a relative output name (`-out NAME`, or `-in` as the name) having no database at that path while `BLASTDB` or `[BLAST] BLASTDB` in the [configuration file](environment.md#finding-a-database) holds a protein or profile database of that name, LOSAT leaves that remote database untouched and omits `Deleted existing BLAST database with identical name.` (deleting, with the message, only files of it in the output directory—such as volumes its alias lists there—or a database at the output path itself such as `-out dir/db` or `/abs/db`). NCBI partially deletes that remote profile database—leaving `.rps`, `.loo`, `.aux`, `.freq`, and in version 5 `.pdb`, `.pos`, `.pot`, `.ptf` and `.pto`—breaking `rpsblast -db NAME` from other directories (`Cannot retrieve path to RPS database`, exit status 3). Record: [approved exception #2082](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2082.md).

### `blastdbcmd`

LOSAT outputs the requested letters and sequences in six cases where NCBI's `blastdbcmd` returns mismatched letters or records:

1. `-long_seqids` with `-range` on the minus strand.
2. `gnl|BL_ORD_ID|N` in a multi-volume version 4 database.
3. `-mask_sequence_with` with `-strand minus`.
4. Two or more `%m` specifiers in one `-outfmt`.
5. `-mask_sequence_with` on a protein without a range.
6. A batch line without masks after a masked line for the same sequence.

Record: [the decision record on blastdbcmd output that NCBI gets wrong](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-BLASTDBCMD-DEVIATIONS.md).

### `windowmasker`: an empty id in `-ids` or `-exclude_ids`

In `windowmasker` (masking or `-mk_counts`) with text-matched `-ids` or `-exclude_ids` (without `-text_match F`), a line giving an empty id—starting with space/tab, or `>`, `|`, `>|`, `>>`, `>>|` alone or before space/tab—prints `bad id: ...: ignoring`, skips the line and continues; NCBI prints the error and crashes (exit status 139).

### `blast_formatter`: queries in a set inside the archive's set of queries

On a hand-made `blast_formatter -archive` input with nested query sets whose query masks name no more queries than top-level entries (including unmasked archives), LOSAT formats every query in order in every output format it writes (refusing archives whose masks name more queries than top-level entries); NCBI crashes (exit status 139). Approved exception 41.

### `blastdbcheck`: alias count checks and `-ends` near 2^31

In `blastdbcheck`, alias files whose `FIRST_OID`, `LAST_OID`, `MAXOID`, `NSEQ`, `LENGTH` or `OIDLIST` combinations overflow signed 32- or 64-bit arithmetic (e.g. `FIRST_OID 65535` with `LAST_OID 65535`) pass without false error while keeping other warnings like missing `.msk`; `-ends` near `-2147483648` fails with `OID not found` like nearby negative values (`-ends -2147483638`), whereas NCBI wraps 32-bit subtraction and passes all OIDs. In-bounds values match NCBI.

### `cleanup-blastdb-volumes.py`

`cleanup-blastdb-volumes.py -version` writes `cleanup-blastdb-volumes.py 1.0 compatible (LOSAT 0.2.0)` where NCBI writes `cleanup-blastdb-volumes.py 1.0` ([command-line behavior record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md), exception 14).

## The library

### `-outfmt 11` and a definition line kept as read

The command line keeps each query or subject definition line as read in `-outfmt 11`, as NCBI does. Rust library callers passing pre-parsed records without a kept raw definition line get `>` and the title, differing when the original line had extra spaces or control bytes. Record: [the decision record on the definition line in the BLAST archive](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-ARCHIVE-DEFLINE.md).
