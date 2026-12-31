<!-- description: Review intentional differences between LOSAT and NCBI BLAST+: local -subject genetic codes, compressed FASTA, thread consistency, wording, and NCBI defects. -->

# Differences from NCBI BLAST+

LOSAT v0.3.0 writes the output of NCBI BLAST+ 2.17.0 except in the cases below. Refused inputs and options are on [What LOSAT refuses](refusals.md).

Unless another record is linked, items under **Search results** and **Databases and tools** are covered by [the decision record on NCBI BLAST+ defects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md), and items under **Command line and files** by [the decision record on command-line behavior outside the search results](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md).

Everyday differences:

- [Local `-subject` searches in `tblastx` and `tblastn` translate subjects with `-db_gencode`](#a-local--subject-search-of-tblastx-and-tblastn-uses--db_gencode); NCBI uses genetic code 1.
- [`-db` output is identical at every `-num_threads`](#-db-output-does-not-depend-on--num_threads), and [`-subject` searches use `-num_threads`](#threads-with--subject).
- [`tblastx` on large genome pairs and searches at very small `-evalue` keep finite cutoffs](#cutoff-quotients-past-the-range-of-a-double) where NCBI overflows a double.
- [`-query`, `-subject` and `makeblastdb -in` files named `.gz`, `.bz2` or `.zst` are decompressed](#compressed--query--subject-and--in).
- [SAM output (`-outfmt 17`) records LOSAT's command line](#sam-output-the-cl-tag).
- [Version lines and error prefixes name LOSAT](#the-version-line-and-the-error-prefixes-name-losat).
- [`rpsbproc` keeps hits tied in E-value and bit score in input order](#rpsbproc-hits-that-tie).
- [`deltablast` keeps tied domain hits of one domain in domain-search order](#deltablast-domain-hits-that-tie).

The remaining items are rare cases, such as those where NCBI BLAST+ crashes, reads out of bounds, or overflows an integer.

## Search results

### A local `-subject` search of `tblastx` and `tblastn` uses `-db_gencode`

With `-subject` (not `-db`) and `-db_gencode` other than 1, `tblastx` and `tblastn` translate subjects with `-db_gencode`, so alignments, scores and E-values differ from NCBI BLAST+, which translates local subjects with code 1 and only passes `-db_gencode` to the report. `-db` searches, code 1 and `-query_gencode` match NCBI. `tblastn` also accepts genetic code 32 (unlisted in NCBI `tblastn`). Records: [local tblastx subject genetic codes](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-TBLASTX-LOCAL-SUBJECT-GENCODE.md), [genetic code 32 for local tblastn subjects](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-TLOSAN-LOCAL-GENCODE-32.md).

### Cutoff quotients past the range of a double

In `blastn`, `tblastx`, `tblastn`, `blastx`, `blastp`, `psiblast`, `rpsblast` and `rpstblastn`, when `K * searchsp / E` overflows a double (above ~`1.8e11` for `K * searchsp` at `E <= 1e-297`, or larger search spaces at larger `-evalue`), LOSAT keeps the finite cutoff from `ln K + ln searchsp - ln E`. Where `K * searchsp / E` stays finite, output matches NCBI.

- `tblastx` on large genome pairs (including with default options) writes hits where NCBI exhausts memory or time without output.
- `blastn` on large genome pairs at `-evalue 1e-300` avoids extending every seed; tied alignments can pick another equal-score alignment matching NCBI's finite-quotient output (e.g. `-evalue 1e-290`).
- On extreme `-searchsp` and `-evalue 1e-300` inputs, x86-64 NCBI can report extra rows (`blastn`, `tblastx`, `blastx -ungapped`).

### Very many short queries, or a very short query, against one subject

LOSAT links hits in 64-bit arithmetic where NCBI BLAST+ 2.17.0 crashes (exit status 139, no output):

- `tblastx` against one subject (`-subject` of one sequence or a one-sequence `-db`; extra subjects totalling under 3 bases count as none) when a query batch has so many very short queries that its average translated length rounds down to 0 (fewer with `-strand plus` or `minus`). Adding at least one codon in other subjects matches NCBI.
- `tblastx`, `tblastn -ungapped` and `blastx -ungapped` (for example `tblastx -window_size 0` or `tblastx -word_size 2 -threshold 1`, `tblastn -ungapped -word_size 2 -threshold 1`, `blastx -ungapped -window_size 0 -word_size 2 -threshold 1`) on a very short query against one very short subject; for the shortest of these, a few more very short subjects (a few residues in all) change nothing. `tblastx` refuses such a search against a subject of fewer than 12 bases ([What LOSAT refuses](refusals.md#tblastx)).

### One-hit gapped starts past the end of a sequence

In `blastp`, `blastx`, `tblastn` and round 1 of `psiblast` with `-window_size 0` and a low `-threshold`, when a one-hit alignment's 11-letter window passes a sequence's end, LOSAT treats letters past the end as the end marker: it matches NCBI where NCBI finishes and completes where NCBI crashes.

### `-db_hard_mask` when a sequence's first mask runs to its end

Applies under `-db_hard_mask` when a sequence's first non-empty mask runs to the end after a single unmasked piece (an all-masked sequence or masked tail): `blastn` at word size 11+ (`megablast`, `blastn`, `dc-megablast`), `blastp` and `blastx` at any word size, and `tblastn`/`tblastx` in any reading frame whose first piece from the frame's start ends at a mask with no later piece in that frame. (`blastn -task blastn-short` refuses such databases; [What LOSAT refuses](refusals.md).)

LOSAT searches only the piece before the mask and keeps the masked letters masked in alignments and statistics. NCBI scans into the mask and can add or alter alignments, lose the next sequence's alignments, repeat an alignment (`tblastx`), or crash.

### `-db_hard_mask` with a short mask at an end of a sequence (`tblastn`, `tblastx`)

In `tblastn` or `tblastx` with `-db_hard_mask` on a sequence with an empty mask at its start, a mask within its first two bases, or a mask in the 1–2 bases after its last whole codon (leaving a reading frame an empty initial part), NCBI crashes. LOSAT searches that frame as a frame without a mask, keeps the masked bases masked in every frame, and writes the alignments.

### `-db_hard_mask` with overlapping masks that reach a neighbouring sequence

In `blastp`, `blastx`, `tblastn` and `tblastx` with `-db_hard_mask` on overlapping or nested masks (such as `segmasker` output; `tblastn` and `tblastx` require start-ordered masks), word hits after overlapping masks in NCBI can hit diagonal-table entries left by an adjacent sequence (or, in multi-batch `blastp` at 10,000 letters / `BATCH_SIZE`, the sequence's own entries). NCBI's rows can then vary across `-num_threads`, add or miss a short alignment, or alter `-ungapped` E-values.

LOSAT isolates affected sequences from neighbours' diagonal entries (and per batch in `blastp`), giving identical rows at every `-num_threads` (matching 1-thread NCBI when other sequences hold no matching query words, while keeping the 1-thread dependence on preceding sequence lengths).

### Titles made only of punctuation

In `blastn`, `tblastn` or `tblastx` `-outfmt 0` on a hit subject whose definition line is only commas, semicolons, tildes and spaces ending in a run of them (e.g. `, ,` -> `, `), and for the tabular id of a database record `lcl|Subject_N , ,`, LOSAT stops title clean-up at the string end and writes the report; NCBI crashes.

### Query chunks that NCBI would split again

In `blastn` when `CHUNK_SIZE` and `OVERLAP_CHUNK_SIZE` leave a split query chunk long enough to be split again, LOSAT searches each chunk once (matching NCBI at the largest non-resplitting overlap, within weak chunk-boundary alignments); NCBI stops with a null-pointer exception (exit status 3).

### `-import_search_strategy` with a saved query range

In `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` (on the command line, in LOSAT Web and in the library), `-import_search_strategy` searches the whole query range saved by `-export_search_strategy` from a run with `-query_loc`: a saved range of `10-100` searches letters 10 to 100, and `1-2` searches those two letters. NCBI BLAST+ 2.17.0 leaves out the last letter (`10` to `99`, which can shorten or miss a hit at the end of the range, and `-outfmt 11` saves that shorter range), and searches the whole query for `1-2`. Give the saved range with `-query_loc` (such as `-query_loc 10-100`) beside `-import_search_strategy` to get the same result from NCBI BLAST+ 2.17.0.

Files without a range, `-export_search_strategy` files themselves, and runs with `-query` or `-query_loc` beside the file match NCBI. Both tools share the format's limit: a strategy file stores at most one range, the one searched in the first query, and applies it to every query on import, so a later longer query is cut to the first query's saved range unless you give `-query_loc` again. Saved ranges of fewer than two letters are refused ([What LOSAT refuses](refusals.md#all-five-search-programs)). Record: [approved exception #2626](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2626.md).

### `-culling_limit` near the largest 32-bit integer

With `-culling_limit` `2147483645` to `2147483647` in any program, LOSAT culls nothing (as at `2147483644`); NCBI overflows signed 32-bit `+ 3` so `2147483646` and `2147483647` act as `1`. Other limits match NCBI.

### Hit list sizes from 2^30

In gapped `blastn`, `blastp`, `psiblast`, `rpsblast`, `blastx`, `rpstblastn` and `tblastn`, hit list sizes (`-max_target_seqs`, `-num_alignments`, or `-num_descriptions` in `-outfmt` 0–4) of `2^30`+ (`2^30 - 25`+ with composition-based statistics) keep every hit in LOSAT, like `2^30 - 26`; NCBI overflows 32-bit preliminary sizes, keeping 10 hits per query (up to `2^31 - 51` without composition-based statistics) or 2–48 (from `2147483624` with them) or crashing. Without `-best_hit_overhang` or `-best_hit_score_edge`, ungapped searches and `tblastx` keep the size itself in both tools.

With `-best_hit_overhang` or `-best_hit_score_edge`, NCBI overflows `2 × size` in 32 bits from `2^30 - 50` (`2^29 - 25` with composition-based statistics, `2^30` ungapped), keeping alignments removed at smaller sizes; LOSAT gives the result of the size just below. Smaller sizes match NCBI.

### `-in_pssm` with a very small or negative gapped Lambda

In `psiblast -in_pssm` or `tblastn -in_pssm` when gapped Lambda is negative or so small that NCBI's search for the hit-saving cutoff score passes the largest 32-bit integer (~`7e-9` or less on a 30-column PSSM at default `-evalue`, depending on `-evalue` and lengths), LOSAT finds the cutoff without overflow and reports no hits when no score reaches it; NCBI loops endlessly or writes the same empty report.

### Large `-task megablast` gap costs

`blastn -task megablast` (with or without `-no_greedy`) accepts `-gapopen` and `-gapextend` up to `2147483647`, matching NCBI wherever NCBI finishes. For very large costs without `-no_greedy`, where NCBI fails with `BLAST engine error: Unknown error code -1`, crashes, or runs out of memory, LOSAT finishes and writes the alignments that NCBI finds when its arithmetic does not overflow.

### Very large gap costs and X-drops in `blastn` dynamic programming

In `blastn`'s dynamic programming (`-task blastn`, `-task dc-megablast`, `-task blastn-short` and `-task megablast -no_greedy`), when `-gapopen` and `-gapextend` are so large that `2 * (gapopen + gapextend) + gapextend` is above `2^31` (`2147483648`, for example `-gapopen 500000000 -gapextend 500000000`, `-gapopen 1073741823 -gapextend 1073741824` or `-gapopen 2147483647 -gapextend 2147483647`), NCBI BLAST+'s 32-bit arithmetic overflows: it writes no hits, and on some inputs at `-gapopen 1073741823 -gapextend 1073741824` it stops with `realloc(): invalid next size` (exit status 134). LOSAT writes the alignments of the exact calculation at the given gap costs (whenever alignment scores stay far below the gap costs, these are the hits NCBI BLAST+ writes for the same search at `-gapopen 100000000 -gapextend 100000000`, where its arithmetic does not overflow). Where NCBI BLAST+'s arithmetic does not overflow (for example `-gapopen 1000000000 -gapextend 4`), LOSAT writes NCBI BLAST+'s output.

In rare settings on alignments of more than about 32,768 matched bases (gap costs between about `3.6e8` and the 32-bit overflow above together with very large scores, or ordinary gap costs with scores near NCBI BLAST+'s limit for one letter, for example `-reward 30000 -penalty -40000`, with an `-xdrop_gap_final` of about 60,000 bits or more), NCBI BLAST+'s alignment step reads memory that its own loops did not write in that alignment, so its result depends on what earlier work left in memory and can change from run to run. There LOSAT writes the one alignment that exact 64-bit arithmetic gives, the same in every run.

### `gb`, `emb` and `dbj` ids

When definition lines give one accession prefix two of `gb`, `emb` and `dbj`, custom tabular fields (`sseqid` with `-db`; `qseqid` with `-parse_deflines`; `sseqid` and `sallseqid` with `-subject -parse_deflines`) and `-outfmt` 5, 8, 9, 11, 12 and 13–16 print the stored type in LOSAT (matching NCBI with `OBJECTS_PACK_TEXTID=0`). NCBI can print another type (e.g. `gb|AF000002.1|` for `emb|AF000002.1|`). Default tabular fields do not show this.

### `-taxids` expansion, and an accession on very many sequences

- `-taxids 1` (the root), with `-db` or in `blastdbcmd`, expands to every taxid in the taxonomy file and finishes; NCBI searches without end.
- `taxonomy4blast.sqlite3` is read only in the form in which NCBI distributes it (in `taxdb.tar.gz`). For `-taxids`, `-negative_taxids`, `-taxidlist` and `-negative_taxidlist` (searches with `-db`, and `blastdbcmd` with `-taxids` or `-taxidlist`), a file that is damaged, or that was rebuilt or edited with other SQL, ends the run with an error (exit status 1) that names the file and gives the address of NCBI's `taxdb.tar.gz`; download NCBI's file again. NCBI BLAST+ reads some of those other files, and with others it warns and searches with no taxid filter, or gives other descendants; LOSAT gives no result from such a file. With `-no_taxid_expansion`, the file is not read ([decision record](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2645.md)).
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

On data that reaches 2^31, `rpsbproc` prints positions and orders PSSM ids without 32-bit overflow (NCBI prints `-2147483648` for a base at 2^31; no CDD release has a PSSM id of 2^31). A motif check that would read NCBI's list of motif positions past its end counts as failed, and the site is dropped.

### `rpsbproc`: hits that tie

In `DOMAINS` lines of `-m std` and `-m full`, hits of one query tied in E-value and bit score keep their archive or XML order; `-nan` E-values sort after numbers, and `-nan` bit scores sort last within an E-value. NCBI's unstable sort can reorder such hits and change which of two tied hits is `Specific` (`-m std` then prints the other hit's line, `-m full` swaps their hit types); with a `-nan` value the representative and `Specific` hits and their sites and motifs can differ too.

### `deltablast`: domain hits that tie

When `deltablast` builds a round-1 PSSM from conserved domains (such as `cdd_delta`), equal-E-value hits of one domain keep domain-search order, and intersected segments with equal domain start keep intersection order. Where NCBI's unstable sort reorders overlapping tied hits of one domain (or two tied hits overlapped by a worse hit of that domain), or an endpoint segment tie on a hit with 17+ intersected segments overlapping another hit, trimming and the query's PSSMs, alignments and statistics across rounds can differ.

### `deltablast`: a `-query_loc` part that NCBI crashes on

In `deltablast -query_loc` starting after the first letter when the last kept domain hit ends further into the record than the part's length, LOSAT completes the search with the alignments and PSSM files of searching the part's letters as query (shown in part coordinates with the record's length and letters). NCBI writes out of bounds and crashes or writes different results. Other parts, those starting at 1 included, match NCBI.

### `psiblast -phi_pattern`: pattern rows where NCBI aborts

In `psiblast -phi_pattern` with `-parse_deflines` and the query's own record as `-subject`, in the pairwise report (`-outfmt 0`, also with `-html`, and the report `-outfmt 11` writes) and the query-anchored formats (`-outfmt 1` to `4`), when a subject alignment row carrying the query's Seq-id ends before the pattern's first position—or, in `-outfmt 1` and `2`, has the pattern's first letter in an insertion—LOSAT writes no pattern row for that alignment row, writes the rest of the report, and exits with status 0 (as NCBI writes no pattern row when a row starts after the pattern's positions). NCBI BLAST+ writes out of bounds (one byte before the memory that holds that row's pattern row) and can end abnormally (in recorded runs of `-outfmt 0`, `1` and `3`, NCBI BLAST+ 2.17.0 aborted with exit status 134, leaving only the output before that row's pattern occurrence). Other alignment rows, other formats, and other inputs (runs without `-parse_deflines`, or subjects whose Seq-id does not match the query's) match NCBI. In the pairwise report and the query-anchored formats, another `-subject` record or a `-db` sequence that NCBI BLAST+ shows as the query (such as one with the query's Seq-id) is refused when the search reports an alignment of it (a `-subject` record whose display ID alone matches the query's ID even without one); one that NCBI BLAST+ shows as itself though its Seq-id matches the query's (such as `ref|NP_1.1|` beside the query `ref|NP_1|`, or `tr||NAMEA_HUMAN` beside `sp||NAMEA_HUMAN`) is searched and written as the query's own record is above. [Rare and pathological inputs](refusals-edge-cases.md) lists the other formats that refuse a record or sequence that NCBI BLAST+ shows as the query. Record: [approved exception #2276](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2276.md).

### `psiblast -outfmt 5`: a long query whose database record an earlier query has reported

In `psiblast -outfmt 5` with several queries, `-parse_deflines` and two or more rounds against a database made with `-parse_seqids`, when a query of more than 1,024 letters is the exact record (same Seq-id, title and letters; one definition line without a taxid) of a database sequence that an earlier query has reported as a hit, LOSAT writes the complete report (exit status 0); NCBI BLAST+ stops after that query's first round with `Cannot get sequence data` (exit status 3). Where the Seq-id is the same but the database record has another title, a taxid or a second definition line, LOSAT refuses the run (exit status 1, no output; [Rare and pathological inputs](refusals-edge-cases.md#shared-query-and-subject-ids--parse_deflines)). Record: [approved exception #2513](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2513.md).

### Tabular output with `nident` as the only alignment column

In a table (`-outfmt` `6`, `7`, `10` or `20`) whose field list names `nident` and no other alignment column—for example `-outfmt "6 qseqid sseqid nident evalue"`, without `qstart`, `qend`, `sstart`, `send`, `length`, `gaps`, `gapopen`, `qseq`, `sseq`, `positive`, `mismatch`, `ppos`, `pident`, `qframe`, `btop`, `sstrand` or `std` (which holds some of them)—LOSAT shows the hit's number of identical residues, the number that the same table shows with `pident`. NCBI BLAST+ 2.17.0 shows `0` there for hits whose identical residues are all masked in the query (`rpsblast`, `rpstblastn`, the later rounds of `psiblast`, and `tblastn` with composition-based statistics, its default) or in the subject (`-db_hard_mask` in `blastp`, `blastx`, `tblastn` and `tblastx`), for every hit of the first round of `psiblast -phi_pattern`, and for every hit of `rpsblast` and `rpstblastn` with composition-based statistics and `-evalue nan`; with `pident` in the table, NCBI shows the right number too. Where two sequences share an ID and the number at hand would be the other sequence's, a search keeps NCBI's `0` (and `0/0` or `0` for `frames` and `sframe`).

In such a table, `frames` and `sframe` beside `nident` show the hit's frames in LOSAT also where NCBI shows `0/0` and `0`, and also for a hit without an identical residue (except a `blastx` HSP of length 0, which keeps `0/0`); in a table without any alignment column, `frames` and `sframe` are `0/0` and `0` in both programs. For a row whose archived count is `0` (or absent), `blast_formatter` (outside `blastn`, which prints the archive's count) counts the identities from the two sequences and writes the frames where it can read both sequences; otherwise, and where the subject's ID finds a query, it keeps the archive's count (`0`, and `0/0` or `0` for `frames` and `sframe`). Where two database sequences share an ID, the sequence `blast_formatter` reads by that ID can be the other one; such a row then shows the count of the sequence it read, the same number that the table shows with `pident`. Record: [approved exception #2632](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2632.md).

### Organism report (`-outfmt 18`) for a sequence with a definition line without a Seq-id

In `-outfmt 18` (text and `-html`) across `blastp`, `blastn`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast` and `rpstblastn`, on a hand-edited database sequence having a definition line without a Seq-id (`makeblastdb` and `makeprofiledb` write none) and 2+ alignments (HSPs), LOSAT writes the rows of the definition lines before the first one without a Seq-id once per subject, with the first alignment's bit score and E-value (NCBI's output with `-max_hsps 1`). NCBI repeats those rows per HSP. Single-alignment subjects and sequences whose first line lacks a Seq-id (nothing written) match NCBI.

### A taxonomy record past NCBI's mapping of `taxdb.btd`

On a damaged `taxdb.btd` whose record ends past NCBI's memory mapping, LOSAT writes NCBI's completed output when those out-of-map bytes are not written (NCBI may crash depending on memory layout). Outputs that would write those bytes are refused ([What LOSAT refuses](refusals.md)).

### A taxonomy database whose `taxdb.btd` is too short

When a taxonomy database (`taxdb.bti`, `taxdb.btd`) on the `BLASTDB` path has its last entry in `taxdb.bti` beginning past the end of a non-empty `taxdb.btd` (a broken download, or two files of different releases), the names of that one tax ID are missing; if a cut download leaves other entries reaching past the end too, LOSAT warns of the last one only and refuses names of the others ([the entry above](#a-taxonomy-record-past-ncbis-mapping-of-taxdbbtd)). In the searches, `blast_formatter`, `blastdbcmd`, `blastdbcheck`, `makembindex` and the maskers, NCBI BLAST+ writes `Offset error at end of taxdb file.` once or up to hundreds of times depending on its internal cache. In those programs, LOSAT writes NCBI's report and exit status with one warning a run, except for a few rare runs that still end with an error (listed in the record). That warning says what to do: download `taxdb.tar.gz` again and put both files in place together. An archive (`-outfmt 11`) holds that one warning where NCBI's holds each of its messages; `blast_formatter` also writes an archive's messages, so when formatting such an archive it can write two warnings: the archive's and its own. In some `deltablast -show_domain_hits` runs, LOSAT writes no warning at all where NCBI writes its message; the report and the exit status are NCBI's. Record: [approved exception #2544](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.d/2544.md).

### An index file whose header runs past NCBI's mapping

On a damaged database index (`.pin`, `.nin`) whose header passes the file's last 4,096-byte page, LOSAT writes NCBI's completed output when only in-page fields are used (e.g. `blastdbcmd -list` with `%f %p %t` when the title has an in-page NUL; NCBI may complete, crash, or fail with `Could not construct all volumes.`). Outputs reading past-page fields are refused: non-`-list` programs when sequence/letter counts pass the page, `blastdbcmd -info`, `-list` formats reading past-page fields, and version 5 databases whose title passes the page before the LMDB filename.

### `blastx -use_sw_tback` in e-value mode

In `blastx -use_sw_tback` with `-sum_stats false` (or `-max_intron_length` 1–4), when a hit falls in a frame whose number (6 × the query's place in the batch, counted from 0, plus 0 to 5 for frames +1, +2, +3, -1, -2, -3) is the batch's number of queries or more (such as any hit outside `+1` in a one-query batch or a single query filling the 10,002-letter batch), LOSAT writes a deterministic report identical across `-num_threads`. NCBI crashes, fails with `Traceback failed`, or varies across runs.

### `blastn -use_index true` with `-db_hard_mask`

In `blastn -use_index true` with a MegaBLAST index and `-db_hard_mask`, LOSAT treats masked letters as non-matching and reports deterministic alignments in unmasked stretches across `-num_threads` (at the default `-window_size 0`, in LOSAT's tests, the rows of NCBI's search without the index with the same `-db_hard_mask`; at a `-window_size` above 0 LOSAT keeps the index's seed choice). Unmasked sequences match NCBI unless a match runs into masked letters of the next indexed sequence; on masked sequences NCBI reports fewer, different or thread-varying rows.

### `blastn -use_index true` with an index of only some volumes

In `blastn -use_index true` when only some `-db` volumes have a readable MegaBLAST index (e.g. a missing or unreadable `.shd` file) across multiple query batches or split long-query pieces, LOSAT searches the index on every batch with deterministic output across `-num_threads`. After batch 1, NCBI misses alignments or fails with `double free detected` or a crash. Batch 1 and fully indexed databases match NCBI.

### `-db` output does not depend on `-num_threads`

- **Thread independence.** `-db` output equals NCBI's `-num_threads 1` output at every `-num_threads` (NCBI can vary, e.g. `blastp` composition-based statistics batch redos).
- **`-mt_mode`.** `blastn`, `blastp`, `blastx` and `tblastn` accept `-mt_mode 0`, `1` and `2` without changing the `-num_threads 1` output; unlike NCBI `-mt_mode 1`, LOSAT does not repeat `-outfmt 0` footers, XML documents, or `-import_search_strategy` warnings after `[Query 1-2]` per batch.
- **Automatic split by queries.** In `blastn`, BLAST+ searches queries together in groups. Splitting queries across threads changes the groups from BLAST+'s 1-thread search, which can change the rows. BLAST+ never splits by queries at 1 thread. At `-num_threads` 2 or more, `-mt_mode 1` splits by queries, and default `-mt_mode 0` splits at word size 10+ when the database is under 6 billion bases and the query file is over 10 MB. Below word size 10 (`blastn-short`, `-word_size 7`), the limits are a database under 150 million bases and a query file over 1.5 MB. Neither tool is wrong: compare with BLAST+ `-num_threads 1`, the reference LOSAT follows. For a quicker comparison, BLAST+ with `-mt_mode 2` (split by database) keeps the groups of its 1-thread search at any `-num_threads`.
- **GI-indexed masks.** With `-db_soft_mask` or `-db_hard_mask` on a `makeblastdb -gi_mask` database at `-num_threads` > 1, LOSAT writes `-num_threads 1` output; NCBI's `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` can fail with a memory-map error or crash.
- **Record.** [The decision record on database search](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-DATABASE-SEARCH.md).

### Database sequence of length 0 at more than one thread

When `blastp`, `blastx`, `psiblast`, `blastn`, `tblastn` or `tblastx` searches a `-db` containing a length-0 sequence (from non-NCBI tools; `makeblastdb` drops empty records) at `-num_threads` 2+, LOSAT skips length-0 sequences and writes `-num_threads 1` output; NCBI aborts (exit status 134, no output). Approved exception 36.

### Alias `FIRST_OID`/`LAST_OID` ranges at more than one thread

At `-num_threads` 2+ on a top-level alias whose sole filter is `FIRST_OID`/`LAST_OID` ending inside a volume, if an OID at or past the range end has a damaged index entry (e.g. an ambiguity offset past `.nsq`), LOSAT reads only inside the range and writes `-num_threads 1` output; NCBI reads at/past the range end and can crash (`SIGSEGV`). Undamaged databases match. Approved exception 38.

### Nucleotide sequences of 2^31 bases or more in a database index

Nucleotide sequences of 2^31 bases or more, damaged index lengths, archive positions of 2^31 or more, and nucleotide or protein subject lengths of 2^31 letters or more in archives (approved exception 40):

- **Lengths and filtered searches.** `blastdbcmd -info` (with or without `-exact_length`), `blastdbcmd -outfmt %l`, `blastdbcmd -metadata` (`number-of-letters`), and search E-values and database-length fields (`-outfmt 0` header and `Number of letters in database`, XML `Statistics_db-len`, JSON `db_len`) use the true length (including at `-num_threads 1` when a GI, taxid, Seq-id or alias list excludes the sequence), and list-filtered searches continue past it at `-num_threads` 2+ with `-num_threads 1` output. NCBI wraps the length (negative or near-2^64 totals) and stops before the sequence at 2+ threads. Reading the sequence's letters in a search or `blastdbcmd` is refused ([What LOSAT refuses](refusals.md)).
- **Damaged negative-length offsets.** Where damaged offsets overflow NCBI's 32-bit multiplication (offsets > 2^31 and <= `2^32 - 2^29` bytes apart, or ambiguity offset >= `2^29` bytes before start), LOSAT reports the negative length of its 64-bit multiplication in `-outfmt %l` (in the `-info` totals, a value near 2^64) and stops at the sequence at `-num_threads` 2+, whereas NCBI wraps (continuing if positive). Unoverflowed negative lengths match.
- **`blast_formatter`.** Archives with subject positions >= 2^31 (not produced by LOSAT or NCBI searches yet) format true subject positions in every output format (including `-outfmt` 8, 9, 11 and 12) and count `tblastn`/`tblastx` minus-strand frames from the true subject length (NCBI's 32-bit length of a subject of 2^31 letters or more gives another frame or 0); `-db` formats reading the sequence's length or letters (all except 8, 9, 11 and 12) are refused ([What LOSAT refuses](refusals.md)). NCBI errors (`number overflow`, `Invalid input format for BLAST Archive.`, `Invalid Dense-seg`) or—when only the aligned subject end reaches 2^31+—exits 0 with a negative end (e.g. `-outfmt 6` and `<Hsp_hit-to>` in `-outfmt 5`) and blank continuation starts in `-outfmt` 0, 1 and 3. XML and JSON reports (`-outfmt` 5 and 13–16) write the true length (`Hit_len`, `len`) of a nucleotide or protein subject of 2^31 letters or more, as in LOSAT's searches, where NCBI BLAST+ writes a negative number (e.g. `-1` for a `-subject` sequence declaring 4294967295 letters with `BL2SEQ_LEGACY=1` and `PRE_FETCH_SEQS_LIMIT=0`); a subject with no sequence in the archive or database keeps NCBI's length (`0` in `-outfmt 5`, `-1` in 13–16). Query ends >= 2^31 keep NCBI's negative int (including `-outfmt` 6, 7 and 10), and other values past 32-bit limits error in both tools.

### Compressed lookup table that needs more than 1024 overflow banks

In `blastp -task blastp-fast`, `blastx` and `tblastn` with large `-word_size` and very low `-threshold` (e.g. `-word_size 6 -threshold 0.1`, a few hundred query letters per batch), when a batch's compressed lookup table needs more than 1024 overflow banks, LOSAT takes the banks it needs: where NCBI exits 0 (a table of exactly 1025 banks) it writes NCBI's output, and where NCBI aborts (exit status 134, `malloc(): corrupted top size`) it writes the output NCBI would write with enough banks (NCBI's output with `BATCH_SIZE=1` when each query fits on its own). With default `-threshold` no search comes near the limit. Approved exception 42.

## Platforms

### NCBI's own builds differ across platforms

Native NCBI binaries on Windows, macOS and Linux aarch64 can differ from NCBI's Linux x86_64 output within bounds recorded in [the decision record on differences between NCBI builds](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-NCBI-PLATFORM-VARIANCE.md). LOSAT's tests compare its output with the Linux x86_64 bytes; on the release test set it is the same on every supported platform, macOS included.

### WebAssembly memory in Node.js

WebAssembly in Node.js needs memory before a search starts, and more with more threads: 118 MiB at 1 thread and 251 MiB at 16 threads for the threaded build (development build `c0f77120b9`, Node.js 26.8.2), against 4 MiB for native LOSAT. Most of it is Node.js itself, V8's copy of the module, and one worker for each thread after the first. In small searches it therefore peaked above native BLAST+: 2.3 to 3.0 times in `blastp`, `megablast` and `blastx` at 16 threads, and 1.3 to 2.2 times in six of eight searches at 1 thread. Some large searches are above BLAST+ too ([known differences of v0.2.0](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/release/v0.2.0.md#open-known-differences-at-v020)). Fewer threads lower the peak; the native program lowers it most.

## Command line and files

### Threads with `-subject`

- **What you see.** With `-subject`, LOSAT uses `-num_threads` and omits `'num_threads' is currently ignored when 'subject' is specified.` on standard error. Above the CPU count it also omits `Number of threads was reduced to N to match the number of available CPUs`. With `-outfmt 11`, NCBI BLAST+ also puts each of these two warnings in the archive's `messages`; LOSAT does not. `-import_search_strategy` subjects are searched once using `-num_threads` with `-num_threads 1` output (NCBI repeats alignments per thread or errors). Every other byte of standard output and standard error equals NCBI's, apart from the version line and the error prefixes, which name LOSAT, and `blastn`'s progress bar on a terminal (next section).
- **Memory with more than 64 threads.** LOSAT's memory grows with `-num_threads`, while 1-thread NCBI `-subject` does not. Above 64 threads LOSAT can use more memory than NCBI BLAST+: in the v0.2.0 tests (development build `ff07c6a7d`, 64 logical CPUs), up to 121% of NCBI's peak memory at 96 threads and up to 144% at 128 threads (`tblastn -subject`; also `blastx`, `blastn` and `blastp` with `-subject`, and `tblastn` on a one-sequence `-db`), while LOSAT was 8× to 69× faster (exception 2).
- **Memory in a 16-thread `tblastx -subject` search.** On release build `6739af03d`, in `tblastx -subject` of three *Candidatus* genomes against three (1.9 Mb each) with `-query_gencode 4 -db_gencode 4`, LOSAT at 16 threads peaked at 571 MiB against NCBI BLAST+'s 279 MiB (one run each; a second run: 556 against 280 MiB) in 4.6 s against 1,561 s; at 1 thread LOSAT peaked at 161 MiB. NCBI BLAST+ ran `-subject` on one thread and translated the subject with code 1, so the outputs differ; with `-db`, which writes LOSAT's output, NCBI BLAST+ peaked at 728 MiB. This case is listed as an open known difference in [the v0.2.0 release record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/release/v0.2.0.md#open-known-differences-at-v020).

### `blastn`'s progress bar on a terminal

CLI `blastn` at `-num_threads` 2+ against 2+ subjects (`-subject` or `-db`) draws elapsed time, a bar and the number of subjects done (`19/33`) on standard error and erases it after each query batch, only when standard error is a terminal and (outside Windows) `TERM` is set and not `dumb`. Files or pipes (`2> log.txt`, `2>&1 | less`), the library, `pylosat` and LOSAT Web receive no progress bytes; standard output, `-out` and exit status are unchanged.

### Argument errors and help

Argument errors (unknown option, missing value, out-of-range value such as `-word_size 3`) print NCBI's usage and error messages and exit with status 1, omitting `(CArgException::eX) ` from the second message; with `-logfile`, messages go to the log and standard error says `Error in command-line arguments. See error logs for more details.`. `-help`, `-help-full` and `-h` print NCBI's help naming LOSAT; `-xmlhelp` prints NCBI's XML naming LOSAT and omits refused arguments. `--help` after a program name is not an option, as in NCBI (`Unknown argument: "-help"`, status 1); use `-help`. Post-parse errors (`BLAST query/options error: ...` in NCBI, input/engine errors) keep NCBI's condition, message and exit status with LOSAT prefixes.

### Wording of messages

Query/options errors end with `Please refer to the LOSAT user manual.`, and C++ exceptions print only the message without `NCBI C++ Exception:`, source file/line, class or function (e.g. `Error: Cannot convert string 'abc' to Int8 (position 0)`). Internal NCBI C++ Toolkit names use LOSAT wording (`Empty sequence list` for `Empty CBlastQueryVector`; `Seq-align range: Row is empty` for `CSeq_align::GetSeqRange(): Row is empty`; `FASTA input: Near line 4, ...` for `CFastaReader: Near line 4, ...`, including LOSAT Web FASTA checks; `In member taxid` for `Frame type= eFrameClassMember, Member name= taxid`; `output stream error` for `basic_ios::clear: iostream error`; `Database index: could not load index<path>: ...` for `CIndexedDb: could not load index<path>: ...`), LOSAT refusals name the step rather than the function (`throws in NCBI's simplification of the id` for `SeqDB_SimplifyAccession`), and `blastdbcheck -verbosity 3` writes `Validation failed: ` and the check in words where NCBI writes the C++ condition and its source file and line (e.g. `Validation failed: a range of bytes read from a database file is empty` for `Validation failed: [start < end] at <NCBI's build tree>/seqdbfile.hpp:128`). Other words, diagnostic codes like `(106.15)`, exit statuses and search results are unchanged (exception 12).

### Version text

`-version` writes `blastn: 2.17.0+ compatible (LOSAT 0.2.0)` (for NCBI's `blastn: 2.17.0+`) and `Package: LOSAT 0.2.0, output compatible with blast 2.17.0`. `-version-full` (starting with the same two lines), `-version-full-xml` and `-version-full-json` use NCBI's layouts with LOSAT's version and package and omit NCBI's build-configuration, signature, date and revision lines.

### The version line and the error prefixes name LOSAT

| Form | Where it appears | What LOSAT writes |
| :--- | :--- | :--- |
| Program + version (`BLASTP 2.17.0+` in NCBI) | `-outfmt` 0 to 4 line 1 (line 6 with `-html`); `-outfmt 7` `# BLASTP (LOSAT 0.2.0)`; `-outfmt 5` `<BlastOutput_version>`; `-outfmt` 13, 15 `"version"`; `-outfmt` 14, 16 `<version>`; search `-xmlhelp`, `-h`, `-help`, `-help-full` and argument-error usage descriptions | `BLASTP (LOSAT 0.2.0)` (descriptions: `Protein-Protein BLAST (LOSAT 0.2.0)`) |
| Standalone version (`2.17.0+` in NCBI) | `-outfmt 11` and `-export_search_strategy` `ident`; `-outfmt 17` `@PG` `VN:`; `blastdbcmd`, `makeblastdb` and `makeprofiledb` `-help` (`BLAST database client, version LOSAT 0.2.0`, `Application to create BLAST databases, version LOSAT 0.2.0`, `version LOSAT 0.2.0`) | `LOSAT 0.2.0` |
| `rpsbproc` banner | First line that `rpsbproc` writes on standard error | `Post-RPSBLAST Processing Utility (LOSAT 0.2.0)` |
| `-version` / `-version-full` line 1 | Every program | NCBI's line + ` compatible (LOSAT 0.2.0)`: `2.17.0+` for BLAST+ programs; `1.0.0` for `dustmasker`, `segmasker`, `windowmasker`; `0.5.1` for `rpsbproc`; `2.17.0` (no `+`) for `makembindex` |
| `-xmlhelp` `<version>` | Program `<version>` element of `-xmlhelp` | `0.2.0` (NCBI: `2.17.0`; `1.0.0` for `dustmasker`, `segmasker`, `windowmasker`; `0.5.1` for `rpsbproc`) |
| Error prefixes (NCBI: `BLAST query/options error:`, `BLAST engine error:`, `BLAST Database error:`, `BLAST Database creation error:`, `BLAST options error:`, `BLAST query error:`, `Indexed BLAST database error:`) | Standard error and archive messages | `LOSAT query/options error:`, `LOSAT engine error:`, `LOSAT database error:`, `LOSAT database creation error:`, `LOSAT options error:`, `LOSAT query error:`, `LOSAT indexed database error:` |

Unchanged: `-outfmt` 6, 8, 9, 10 and 12, `dustmasker`/`segmasker`/`convert2blastmask` output, `blastdbcmd` retrievals, `makeblastdb` files, `Reference:`, `# BLAST processed N queries`, XML/JSON DOCTYPE/namespaces/schemas/elements, diagnostic codes and exit statuses. Keeping the program name first preserves parsers like Biopython's `-outfmt 7` reader. To compare with an NCBI file, map it with `python3 -I LOSAT/tests/losat_wording.py map-output <file>` from a LOSAT checkout, or leave these lines out of the comparison.

### SAM output: the `CL:` tag

In `blastn -outfmt 17` and `blast_formatter -outfmt 17`, `@PG` `CL:` holds LOSAT's command line; library searches omit `CL:`. All other SAM bytes match NCBI (exception 13; [Output formats](output-formats.md)).

### A write that fails, a closed pipe, memory

When outputs can be written, output matches NCBI. On resource or write failures:

| Failure | When it applies | What LOSAT does |
| ---- | ---- | ---- |
| Out of memory | Search program allocation failure | Aborts (NCBI writes `BLAST ran out of memory`, exit status 4). |
| Closed pipe (`... \| head`; NCBI is ended by the signal, exit status 141 in a shell) — searches and `blast_formatter` | Report stdout, `-logfile`, or stderr on a closed pipe | Report writes match NCBI's write points: a report written whole before the reader closes exits 0 in both; at a write that meets the closed pipe LOSAT stops at once and reports the failure (`outfmt` 0, 6 and 7; exit status 6 for `outfmt` 0). Closed-pipe `-logfile` (`-logfile /dev/stdout`) exits 6 (`BLAST failed to write output`). A closed-pipe stderr loses the messages only: LOSAT writes the whole report and ends as NCBI does when its standard error is a full device (NCBI is ended by the signal at its first message; `blast_formatter` only at a message before its first archive search). |
| Closed pipe — databases and tools | Output, `-logfile` or stderr on a closed pipe in `blastdbcmd` (incl. `-metadata`), `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask` and `blastdbcheck`; `blastdb_aliastool` (`-seqid_file_info`, `-seqid_file_out /dev/stdout`, `-logfile`, stderr); `makembindex` (`-show_filters`, `-stat`, named-pipe index outputs, `-logfile`, stderr); `makeblastdb` (log on stdout or `-logfile`, or stderr without `-logfile` incl. `.ncbirc`/`-conffile` startup messages); `makeprofiledb` (deletion log, writer `cout`, `-logfile`, stderr); `rpsbproc` (report, stderr) | Stops at once with `BLAST failed to write output` (exit status 6; no text on closed-pipe stderr; argument errors keep exit status 1, and so do LOSAT's own refusals in `makeblastdb`; `windowmasker -infmt seqids` runs on to exit status 1 as in NCBI). `makembindex` writes no index if its first progress line is lost; `makeblastdb` leaves no new file and an existing database of the name as it was when the log's reader is gone at its start, leaves the files it wrote before as NCBI's ended run leaves them, and makes no database where NCBI makes none (malformed `.ncbirc`, missing `-mask_data`, wrong-molecule/non-residue letters, `-parse_seqids` accession warning, non-ASCII title). |
| Other write failures (full disk, size limit, unopenable file; NCBI exits 0) | `blastdbcmd` (output, `-metadata`), `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask` and `rpsbproc`, each also with its `-logfile`; `blastdb_aliastool` (`-seqid_file_out`, `-gi_file_out`, alias files, `-logfile`, and `<gi_file_in>.bgl` of `-gi_file_in` without `-gi_file_out` when that file exists without write permission); `blastdbcheck` (stdout, `-logfile`); `-logfile` of `blast_formatter` (incl. closed pipe) and of `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn` (incl. LOSAT Web) when a message is posted; `makeblastdb` (log, volume/GI-mask/metadata files); `makembindex` (index, `-stat`); `makeprofiledb` (log, stdout); failed volume rename (`db.00.psq` to `db.psq`) in `makeblastdb`/`makeprofiledb` | Ends with `BLAST failed to write output` (exit status 6) unless already failing (retrievers/maskers/`rpsbproc`/`blastdb_aliastool` drop remaining output and run to completion first, and unrenamed `db.00.psq` files keep their numbered names, as in NCBI). |
| Version or help write failure | `-version`, `-help`, `-h`, `-xmlhelp` and the like, or `losat --help`, on full disk or closed pipe | Ends with `BLAST failed to write output` (exit status 6) in every program except `cleanup-blastdb-volumes.py`, which exits 120 like NCBI's script (NCBI exits 0 or 141). |
| Closed stdout at start (`>&-`) | Process started with stdout closed | Writes report to `/dev/null` and exits normally (NCBI fails on first write). |
| Search output or side file write failure | Full disk, size limit or closed pipe on SAM (`-outfmt 17`), end of report in other formats, `-out_ascii_pssm` (`psiblast`, `deltablast`), `-outfmt` 13/14 side files, `-export_search_strategy` (incl. `-`), or object-manager message-stream failure on PSSM/subject/ASN.1 input | Writes NCBI's full-disk stderr messages in LOSAT wording (side files, strategy file—also put in an `-outfmt 11` error archive—and archive close failures; none for SAM, report end or `-out_ascii_pssm`), stops the run there on side/strategy/message-stream failure (as NCBI's stops) or, on a full disk or at a size limit, after its reports on close-only/SAM/report-end/`-out_ascii_pssm` failure, and exits 6 (`BLAST failed to write output`) unless already failing (NCBI exits 0 or 141). |

### `psiblast` and `deltablast` as root or in a sandbox: a PSSM file named `/dev/stdout` or `/dev/stderr`

When `psiblast` or `deltablast` writes `-out_pssm` or `-out_ascii_pssm` (without `-save_each_pssm`) to the `stdout` or `stderr` entry of `/dev` (e.g. `-save_pssm_after_last_round -out_pssm /dev/stdout > out.txt`), LOSAT keeps `/dev/stdout` and `/dev/stderr` working and gives a run that may delete `/dev`'s entries the same result as an ordinary user's run on an ordinary system: while the entry is a symbolic link with the system's exact text for that stream (`/proc/self/fd/1` as Linux makes it or `fd/1` as macOS makes it for `stdout`, `/proc/self/fd/2` or `fd/2` for `stderr`; either text on either system, whoever made the link), it leaves the entry intact and writes the PSSM through it into the file the stream goes to, and on Linux and macOS it does so however `/dev` is spelled (`/dev/stdout`, `/dev/./stdout`, `/dev/../dev/stdout`, a relative path such as `../../dev/stdout`, or a symbolic link to `/dev`); a regular file left in place of that link (as NCBI leaves one there after such a run) is deleted and made again as in NCBI, with the PSSM going into the new file, not the stream. Before writing, NCBI BLAST+ 2.17.0 `psiblast` and `deltablast` try to delete the name when it reaches an existing regular file (also through a symbolic link: the link is deleted, not the file it points to), without checking the deletion, and make the file again: on Linux, `/dev/stdout` and `/dev/stderr` are symbolic links to the program's streams, so when a stream goes to a file, the deletion fails silently for an ordinary user where `/dev` belongs to root and the PSSM still goes into that file, whereas run as root (the default user in a Docker container) with `/dev` writable, or in a sandbox that gives an ordinary user its own `/dev` (for example bubblewrap's `--dev` option, where `/dev` belongs to the user), NCBI deletes `/dev/stdout` and replaces it with a regular file holding the PSSM (exit status 0, no message), so later programs in that container or sandbox writing to `/dev/stdout` write into that file. Every other name or file—a regular file standing at `/dev/stdout` or `/dev/stderr` in place of the system's link, a symbolic link placed by hand at `/dev/stdout` or `/dev/stderr` with any other text, whether it leads to another file or to the stream itself under another name such as `/dev/fd/1` (on Linux both programs delete the link and make a regular file there, without deleting the file it led to or writing the PSSM into it; on macOS, where `/dev` can make no files, both programs delete the link and then fail to make the file), the stream's file itself (`-out_pssm out.txt > out.txt`), a link to that file, a user's own symbolic link elsewhere to `/proc/self/fd/1` or `/dev/fd/1`, or a file named `stdout` in another folder—is deleted and, where a file can be created, made again as in NCBI, so on an ordinary system (where `/dev` belongs to root) an ordinary user's result equals NCBI's for every name, and only a run that may delete `/dev`'s entries (root, or a sandbox that gives the user its own `/dev`) sees a difference.

On macOS, where `/dev/stdout` is also a link to `fd/1`, LOSAT keeps the name and writes the PSSM through it as both programs do for an ordinary user, whereas NCBI BLAST+ run as root deletes `/dev/stdout` (leaving it gone until the machine restarts) and fails to make the file (known from macOS's source; not run on a Mac). In the WebAssembly (WASI) build under Node.js given the whole file system (`/`), where a deletion would reach the host's names, LOSAT keeps names such as `/dev/stdout`, `/dev/./stderr` and `stdout` from the working directory `/dev` while they are symbolic links with the system's exact text for that stream (a link with any other text placed there by hand is deleted and, where a file can be created, made again as in NCBI), whereas a spelling through `..` or a symbolic link (`/dev/../dev/stdout`, a link to `/dev`) is not matched there and, like a regular file at the host's `/dev/stdout` or `/dev/stderr`, is deleted and made again as in NCBI; under wasmtime, which refuses absolute link texts (known from its source; not run), a link there with such a text, Linux's own link among them, is neither read nor followed, so it is not deleted, while a regular file there is still deleted and, where a file can be created, made again as in NCBI; Windows has no `/dev`, so nothing changes there. Record: [approved exception #2262](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2262.md).

### Compressed `-query`, `-subject` and `-in`

`-query`, `-subject` and `makeblastdb -in` files ending in `.gz`, `.bz2` or `.zst` (by filename suffix alone; plain files and `-query -` are unchanged) are read via gzip, bzip2 or zstd; NCBI's search programs read them as text and fail at line 1 (`CFastaReader: Near line 1, there's a line that doesn't look like plausible data`). Searches inflate to an unnamed temporary file beside the input, falling back to `TMPDIR` on native builds ([Environment variables](environment.md#temporary-files)) or erroring on WASI; `makeblastdb` streams. Mismatched data fails before searching (`-query: 'x.fa.gz' is named .gz but is not gzip data (...)`, exit status 1).

A `.bz2` or `.zst` file cut short (an interrupted download, for example) is refused wherever it is cut inside a stream or frame, before searching or with the build's files removed (`-in: 'x.fa.zst' is named .zst but ends too early: its zstd data is cut short; get the file again, or compress it again`, exit status 1); NCBI's `makeblastdb` builds the database of the part before the cut, with exit status 0 and no message. A `.gz` file cut short fails where `makeblastdb`'s decompressor fails too (cut inside a member's header, right after it or inside its compressed data; exit status 1, where `makeblastdb` exits with 6), except that a file cut in its last member's first 4 KiB, a few bytes into its compressed data but before they decode to anything (or a file of 1 byte), ends there without an error, as in `makeblastdb`: the members before it are read, and with none before it `makeblastdb` says `No sequences added` (exit status 1, as LOSAT); one that lacks some or all of its last 8 bytes (the checksum and length) is read whole.

### Ignored NCBI C++ Toolkit environment variables

LOSAT ignores `BLAST_USAGE_REPORT` (`NCBI_CONFIG__BLAST__BLAST_USAGE_REPORT`, `[BLAST] BLAST_USAGE_REPORT`), `DIAG_*`, `ABORT_ON_THROW`, `DEBUG_STACK_TRACE_LEVEL`, `EXCEPTION_STACK_TRACE_LEVEL`, `NCBI_ABORT_ON_COBJECT_THROW`, `NCBI_ABORT_ON_NULL`, `LOG_TRUNCATE`, `LOG_NOCREATE`, `LOG_PERFLOGGING`, `THREAD_STACK_SIZE`, `GETURL_DEBUG` and `OBJMGR_*`: `.ncbirc` is read once at configuration load (as NCBI does with `BLAST_USAGE_REPORT=false`; this differs from NCBI also in default runs, with `BLAST_USAGE_REPORT` unset, that have a malformed `.ncbirc` or a symlink-directory registry file), `-html` does not write `REGISTRY: <path>` for `GETURL_DEBUG`, and default object-manager cache sizes apply. Unsupported registry entries like `[DEBUG] DIAG_POST_LEVEL` or `NCBI_CONFIG__DEBUG__DIAG_POST_LEVEL` remain refused (exception 15; [Variables that LOSAT does not read](environment.md#variables-that-losat-does-not-read)).

### Ignored `SERIAL_VERIFY_DATA_*` environment variables

LOSAT ignores `SERIAL_VERIFY_DATA_READ`, `SERIAL_VERIFY_DATA_GET` and `SERIAL_VERIFY_DATA_WRITE` (e.g. `NO`, `NEVER`, `DEFVALUE`, `DEFVALUE_ALWAYS`, `ALWAYS`) and always uses NCBI's default ASN.1/XML checks (where NCBI with those values can skip a missing mandatory member on `READ`, take a default for an unset member on `GET`, omit a `NULL` list element in a written PSSM on `WRITE`, or, with `SERIAL_VERIFY_DATA_WRITE` set to `ALWAYS`, stop `-outfmt 5` with an error (with `DEFVALUE_ALWAYS`, write an empty `BlastOutput_iterations`)). Registry forms (`[SERIAL] VERIFY_DATA_READ` in `.ncbirc`, `NCBI_CONFIG__SERIAL__VERIFY_DATA_READ`) remain refused (exception 16; [Variables that LOSAT does not read](environment.md#variables-that-losat-does-not-read)).

## Databases and tools

### `makeblastdb`

| Input or option | When | What LOSAT does |
| :-- | :-- | :-- |
| Multi-stream `.bz2` or `.zst` `-in` | Concatenated bzip2 streams or zstd frames, or `pzstd` files | Reads every stream/frame and builds the database of the whole file, but refuses, in any position, a zstd frame whose window is over 128 MiB unless its window is under 4 GiB, it declares at most 16 KiB of content and it ends within 16 KiB of its start (exit status 1; NCBI refuses it as the first frame, exit status 6, and drops it and the rest as a later frame, building the first frame's database, exit status 0). A frame with a block larger than its window is read or refused by the same 16 KiB condition. A file cut short in any stream or frame is refused ([Compressed inputs](#compressed--query--subject-and--in)). Single-stream `.bz2` and other single-frame `.zst` of zstd 0.8.0's format and later match NCBI; NCBI drops data after the first stream/frame, and on `pzstd` files, which start with a skippable frame, builds no database at all: `No sequences added`, exit status 1. |
| Pre-1.0 `.zst` `-in` | File named `.zst` (any case) holding a zstd frame in format v0.5, v0.6 or v0.7 (written by zstd 0.5.0–0.7.5 in 2016) | Reads only the format of zstd 0.8.0 and later, so it stops with exit status 1, removes the build's files, and reports `-in: '<file>' is named .zst but is not zstd data (a zstd frame of a format from before zstd 1.0 (v0.N), which LOSAT does not read); LOSAT reads a file named .zst through zstd` (LOSAT Web stops with the same message without `-in:`). NCBI's `makeblastdb` reads a v0.5, v0.6 or v0.7 frame and builds the database of the plain file (or, after an earlier zstd 1.0 frame, ends at the first frame and drops the rest). Run `zstd -d <file>` to write a plain file that LOSAT reads. Record: [approved exception #2321](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.d/2321.md). |
| `-gi_mask` in one volume | Single-volume `-gi_mask` build | Writes the volume's filename in the alias file, writes metadata and exits 0; NCBI writes the full path and fails with `DB alias files are mutually recursive` (exit status 2). Every other file is NCBI's; NCBI's programs read the database and its masks. |
| Replacing an existing database (quote or space in the output's full path) | The output's full path holds `"` or a space (e.g. `-out db` run inside `my data`) | Deletes the old database's own files in the output's folder, builds the new one cleanly and exits 0, so the rebuilt database is not left broken; a volume that the old alias file (`.pal`, `.nal`) names in another folder, or another database it names, stays, as with NCBI BLAST+. NCBI BLAST+ deletes only part of the old database, writes the new files over and beside the old ones and exits 2, so when the old database had two or more volumes, the database left at that name does not open. A space typed in `-out` itself is refused by LOSAT and NCBI BLAST+ alike (exit status 1, nothing deleted). Record: [approved exception #2199](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2199.md). |
| Building a new database (quote or space in the output's full path) | No database of that name exists yet, and the output's full path holds `"` (from the working folder or `-out`) or a space (from the working folder, e.g. `-out db` run inside `my data`) | Builds the database, writes its metadata file (`db.pjs` for a protein database, `db.njs` for a nucleotide one) and exits 0. NCBI BLAST+ writes the same database files, then ends with an error that it cannot find the new database (it reads the name back split at the space or `"`) and exit status 2, and writes no metadata file; run in the database's folder, `blastdbcmd -db db -info` opens those files with either program. Record: [approved exception #2199](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2199.md). |
| Building a database in a very deep working folder with `BLASTDB=.` | The working folder's path is 4095 bytes or more, `-out` is a name without a folder (e.g. `-out db`), and `BLASTDB` is `.`, or `[BLAST] BLASTDB` in the [configuration file](environment.md#finding-a-database) (`~/.ncbirc`) or `NCBI_CONFIG__BLAST__BLASTDB` is `.` while `BLASTDB` is unset or names folders of which at most one holds a database of that name; a fresh build or one over an old database of that name | Builds the database, writes its metadata file (`db.pjs` for a protein database, `db.njs` for a nucleotide one) and exits 0. NCBI BLAST+ writes the same database files, then ends with an error that it cannot find the new database's volume and exit status 2, and writes no metadata file (an old one is left as it was). When an old protein database of one volume is built again as several volumes (`-max_file_sz`), NCBI BLAST+ leaves the old `db.phr`, `db.pin` and `db.psq` beside the new database; LOSAT removes them, unless `BLASTDB` names another folder with a database of that name (then both leave them). With such a folder, some rebuilds over an old database in the working folder end with an error and exit status 2 in LOSAT too, as in NCBI BLAST+. Without `BLASTDB` (and without `[BLAST] BLASTDB` in the configuration file or `NCBI_CONFIG__BLAST__BLASTDB`) both end with a database error and exit status 2. Records: [approved exception #2199](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2349.md), [configuration-file case](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2419.md), [remaining cases](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2491.md). |
| Replacing an existing database in `makeprofiledb` (quote or space in `-out`) | `-out` as typed holds a space (accepted here, unlike `makeblastdb`) or `"` (e.g. `-out 'my data/db'`, also as an absolute path), and the old or new database has two volumes | Deletes the old database's own files in the output's folder and prints `Deleted existing BLAST database with identical name.`, so a new database of one volume opens (exit status 0; a new database of two volumes fails at its alias file in both programs); a volume that the old `.pal` alias file names in another folder, or another database it names, stays, as with NCBI BLAST+. NCBI BLAST+ deletes only part of the old database: with two old volumes and one new, it exits 0 without that message and leaves the old alias file (`.pal`) and the second old volume's `.phr`, `.pin` and `.psq`, so the new database does not open; with one old volume and two new, it leaves the old volume's `.phr`, `.pin` and `.psq`; with two and two, only the message differs. Record: [approved exception #2199](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2199.md). |
| Replacing an existing database with relative alias volume names | Old database's alias lists relative volume names (`db.00`, `db.01`, ...) while the working folder holds files of those names from another database (also `makeprofiledb`) | Deletes only the volumes in the old database's own folder, so a database you did not name is not deleted. NCBI BLAST+ deletes volume files of that other database in the working folder (and leaves behind files of the old volumes of those names (such as `.pin`, `.phr`, `.psq`) that the new database does not overwrite). Record: [approved exception #2199-2](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2199.md). |
| Replacing an existing database whose volume is found only along `BLASTDB` | Old database's alias names a volume by a relative name (e.g. `db.00`) that is neither beside the alias file nor in the working folder, while a folder on `BLASTDB` (or `[BLAST] BLASTDB` in the [configuration file](environment.md#finding-a-database)) holds another database's volume of that name, or its alias file of that name with the volumes it names (also `makeprofiledb`) | Deletes the old database's alias file and the volumes beside it, keeps the other database's files that lie outside the output's folder unchanged so a database you did not name is not deleted, and exits 0; the new database opens with one volume or several. NCBI BLAST+ exits 0 as well, but also deletes the other database's files that it finds along the search path (the volume's files, or the alias file and the volumes it names). Record: [approved exception #2342](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2342.md). |
| Platform layout and `-randomize` | Windows and macOS | Database files are compared with NCBI's `makeblastdb` 2.17.0 on Linux x86-64; where the layout depends on the platform, LOSAT follows NCBI's source (not compared with NCBI's Windows and macOS builds). `-randomize` uses the Linux builds' order on every platform; NCBI's Windows and macOS builds shuffle with their own C++ libraries. |

Also covered by [the decision record on database search](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-DATABASE-SEARCH.md).

### `makeprofiledb`: keeping a database found only in `BLASTDB`

With a relative output name (`-out NAME`, or `-in` as the name) that has no database at that path, while `BLASTDB` or `[BLAST] BLASTDB` in the [configuration file](environment.md#finding-a-database) holds a protein or profile database of that name, LOSAT leaves that database as it is and does not print `Deleted existing BLAST database with identical name.`; only its files in the output's directory (such as volumes that its alias file lists there) are deleted, with the message, as in NCBI. The new database is built as NCBI builds it. NCBI deletes files of that database and prints the message; of a profile database it deletes only part (`.rps`, `.loo`, `.aux`, `.freq`, and in version 5, the default, `.pdb`, `.pos`, `.pot`, `.ptf` and `.pto` stay), so `rpsblast -db NAME` from another directory fails with `Cannot retrieve path to RPS database` (exit status 3). A database at the output path itself (such as `-out dir/db` or `/abs/db`) is replaced with the message, as in NCBI. Record: [approved exception #2082](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2082.md).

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

In `windowmasker` (masking or `-mk_counts`) with text-matched `-ids` or `-exclude_ids` (without `-text_match F`), a line giving an empty id—starting with space/tab, or `>`, `|`, `>|`, `>>`, `>>|` alone or before space/tab—prints `bad id: ...: ignoring`, skips the line and masks (or counts) as NCBI does for the file without it; NCBI prints the error and crashes (exit status 139) without output.

### `blast_formatter`: queries in a set inside the archive's set of queries

On a hand-made `blast_formatter -archive` input with nested query sets whose query masks name no more queries than top-level entries (including unmasked archives), LOSAT formats every query in order in every output format it writes (refusing archives whose masks name more queries than top-level entries); NCBI crashes (exit status 139). Approved exception 41.

### `blastdbcheck`: alias count checks and `-ends` near 2^31

In `blastdbcheck`, alias files whose `FIRST_OID`, `LAST_OID`, `MAXOID`, `NSEQ`, `LENGTH` or `OIDLIST` combinations overflow signed 32- or 64-bit arithmetic (e.g. `FIRST_OID 65535` with `LAST_OID 65535`) pass without false error while keeping other warnings like missing `.msk`; `-ends` near `-2147483648` fails with `OID not found` like nearby negative values (`-ends -2147483638`), whereas NCBI wraps 32-bit subtraction and passes all OIDs. In-bounds values match NCBI.

### `cleanup-blastdb-volumes.py`

`cleanup-blastdb-volumes.py -version` writes `cleanup-blastdb-volumes.py 1.0 compatible (LOSAT 0.2.0)` where NCBI writes `cleanup-blastdb-volumes.py 1.0` ([command-line behavior record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md), exception 14).

## The library

### `-outfmt 11` and a definition line kept as read

The command line keeps each query or subject definition line as read in `-outfmt 11`, as NCBI does. Rust library callers passing pre-parsed records without a kept raw definition line get `>` and the title, differing when the original line had extra spaces or control bytes. Record: [the decision record on the definition line in the BLAST archive](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-ARCHIVE-DEFLINE.md).
