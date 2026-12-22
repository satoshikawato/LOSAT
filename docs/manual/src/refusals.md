# What LOSAT refuses

LOSAT stops with an error (exit status `1`, unless noted) for each case below instead of running a substitute. Use NCBI BLAST+ for these cases, except where the row says that NCBI BLAST+ fails there too (by the code `[crash]` or `[undef]`, or in words).

Refusal reason codes used across this page:

- `[crash]` — NCBI BLAST+ 2.17.0 crashes, aborts, never finishes, or reads outside its buffers, leaving no valid output to match.
- `[undef]` — NCBI's result depends on memory contents, an uninitialised value, or the machine.
- `[server]` — Needs NCBI's servers.
- `[pending]` — Not implemented yet.
- `[scope]` — Not part of v0.2.0.

A refusal occurs before the first output byte unless noted. With `-outfmt` `0` to `4`, every program writes the report header (program/version line, references, database lines) before reading the first query batch (with `-in_pssm`, after reading the PSSM), so refusals found in a query batch, search, or report follow that header. Refusals of `-in_pssm` values read only after the search strategy request follow what NCBI writes before that stage ([Rare and pathological inputs](refusals-edge-cases.md#psiblast)). Where noted, LOSAT writes NCBI's pre-failure output (with LOSAT's version line) before stopping.

## What you see

LOSAT names the option and program in three forms (all exit status `1`):

1. Option refused by name, after NCBI's argument reader accepts the command line (so NCBI's own argument errors come first):

```text
Error: the NCBI BLAST+ option -remote is not supported by LOSAT's BLASTP
```

2. Value or setting refused after reading options:

```text
Error: -ungapped (NCBI BLAST+ 2.17.0's rpstblastn crashes after an ungapped search) is not supported by LOSAT's RPSTBLASTN
```

3. Unsupported output format combination (`tblastn -in_pssm -outfmt 11`):

```text
Error: output format 11 with -in_pssm is not supported by LOSAT's TBLASTN (NCBI BLAST+ 2.17.0's tblastn stops with a C++ exception whose report changes from run to run)
```

Example triggering the second message (where NCBI BLAST+ crashes after the search):

<!-- example: refusals-1 -->
```bash
losat rpstblastn -query query.fna -db profiles -comp_based_stats 0 -ungapped
```

## How this page is organised

One section covers the five core search programs (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`), followed by database alias rules and one section per program. Common refusals are in the tables below; rare and pathological inputs (where NCBI BLAST+ itself crashes, loops or reads memory it should not) are in [Rare and pathological inputs](refusals-edge-cases.md).

### At a glance: common CLI refusals

| Option or feature | Programs affected | Status in v0.2.0 |
| :--- | :--- | :--- |
| `-remote`, `-entrez_query` | All search programs | Refused `[server]` |
| `-import_search_strategy` | `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`; binary or XML strategies | Refused `[pending]` (text strategies run in `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`) |
| `-use_sw_tback` | `blastp`, `blastx`, `tblastn` with `-ungapped` (at first searched query batch); `tblastn -in_pssm` (when a match is found); `rpstblastn` profiles whose Smith-Waterman redo never ends; queries NCBI never finishes or crashes on in `blastp`, `blastx`, `tblastn`, `psiblast`, `deltablast` | Refused `[crash]` / `[undef]`; also refused, with no code, an `rpstblastn` alignment that starts with a query gap (no search is known that gives one); `rpstblastn -use_sw_tback` runs otherwise |
| `-ungapped` | `rpstblastn` without CBS; `tblastn -in_pssm` | Refused `[crash]` (`rpstblastn` with CBS gives NCBI's error) |
| `-use_index true` | `blastn` | Runs (including partial-volume indexes, `-window_size` > 0, `-db_hard_mask`); damaged or mismatched index volumes refused `[crash]` / `[undef]` |
| `-outfmt` in `psiblast` | `psiblast` | Formats `0`–`16`, `18`, `20` run (FASTA, `-in_pssm`, `-in_msa`, `-phi_pattern`); `17`, `19`, `21`, and `13`/`14` without `-out` give NCBI's errors; specific `1`–`4`, `11`, `13`–`16` edge cases refused |
| `-mk_counts -infmt seqids` | `windowmasker` | Refused `[server]` |

## All five search programs

Applies to `blastn`, `blastp`, `blastx`, `tblastn`, and `tblastx`.

| Option or value | What happens |
| :--- | :--- |
| `-db` volume with an empty (0-byte) `.nsq` or `.psq` file | Refused `[crash]` when reading letters from that file. Single-threaded runs skip proteins with index length <= 0 and nucleotides starting at offset 0 (length `-1`); at `-num_threads` > 1 when splitting the database (not `tblastn` `-mt_mode 1` or automatic query splitting), `blastn`, `blastp`, `blastx`, `tblastn`, and `tblastx` stop scanning at a negative-length sequence without reading later volumes (even if missing), matching NCBI. |
| `-import_search_strategy` in binary or XML form | Refused `[pending]`. Text strategy files (as written by `-export_search_strategy`) run. |
| `-import_search_strategy` with location-list queries, GI lists, PHI-BLAST patterns, or PSI-BLAST / RPS-BLAST / PSSM searches | Refused `[pending]`. |
| `-import_search_strategy` with an option the program lacks or refuses on the CLI | Refused (e.g., CBS in `blastn`). Supported CLI options in the strategy (database masks, `-subject_besthit`, `-filtering_db`, MegaBLAST index) run. |
| `-import_search_strategy` with `-use_index true` (in strategy or CLI) outside `blastn -db` | Refused `[pending]`. |
| `-import_search_strategy` from another program | Refused (NCBI stops with an error or reads the query as the wrong molecule), except `blastn` and `blastx` running a `tblastx` strategy and `tblastx` running a `blastn` or `blastx` strategy, which run as in NCBI. |
| `-import_search_strategy` with negative `WindowSize` (hand-edited; CLI `-window_size` requires >= 0) | Runs NCBI's one-hit search across all five programs, yielding `-num_threads 1` output at any thread count; `-window_size 0` refusals also apply. |
| `-import_search_strategy` with hand-edited values outside CLI ranges | Runs or gives NCBI's error (e.g., `HSP Filtering options invalid` for `BestHitOverhang` / `BestHitScoreEdge` outside `0`–`0.5` or with `Culling`; task defaults stay when matrix/word size is set without threshold, window, or gap costs). Refused: a genetic code without a table (NCBI crashes); `CompositionBasedStats` outside `0`–`3` (NCBI crashes on `4`; `-1` turns some steps of its search on and others off); `UnifiedP` > 0 in `tblastn` or without `CompositionBasedStats`; `WordSize` 1 in `blastp`, `blastx`, `tblastn` (NCBI builds a one-letter lookup table); gapped extension/traceback pairs other than dynamic programming or megablast greedy (NCBI crashes on some and runs its jumper or Smith-Waterman extension on others); `StrandOption` contradicting `-strand`; and the values the command line refuses (infinite or `DBL_MAX` `EvalueThreshold` with CBS in `blastp`, `blastx`, `tblastn`; `MatchReward` < 1 with non-zero penalty). |
| `-import_search_strategy` in `psiblast`, `deltablast`, `rpsblast`, `rpstblastn` | Refused `[pending]`. |
| `-export_search_strategy` with `-dbsize` and a filter list keeping no database sequence | Refused. |
| `-export_search_strategy` in the library API and `pylosat` | Refused. Supported on the CLI and in LOSAT Web. |
| `-export_search_strategy` in LOSAT Web naming stdout (`-`, `/dev/stdout`, `/dev/fd/1`), stderr (`/dev/stderr`, `/dev/fd/2`), system devices/files (`/dev/full`, `/proc/self/status`), `-query`, `-subject`, `-in_pssm`, `-in_msa`, `-window_masker_db`, any read/checked file of `-db`, `-filtering_db`, `-gilist`, `-negative_gilist`, `-ipglist`, `-negative_ipglist`, `-seqidlist`, `-negative_seqidlist`, `-taxidlist`, `-negative_taxidlist` (even if missing), `.ncbirc`, `-conffile`, or other run files | Refused when writing the first request (the CLI writes there). Other names are returned under the CLI path (`s.asn` for `./s.asn`), sharing one file when matching `-logfile`, `-out_pssm`, or `-out_ascii_pssm` (`-logfile L -export_search_strategy L` yields strategy file `L`); missing directories (`out/s.asn`) or directory names give NCBI's error. |
| `-parse_deflines` with two subjects sharing one id (versioned and unversioned accessions match; accessioned and bare names match) | Refused (NCBI cannot report it correctly), except `-outfmt 11`, which matches NCBI: an unversioned accession maps to the highest prior version read (`gb\|X.2\|` for `gb\|X\|`), a bare name maps to the highest-versioned prior accessioned name (`emb\|B.2\|N` for `gb\|\|N`), and a later accessioned name maps to an earlier bare-name record. |
| `-subject` and `-parse_deflines` with two subjects NCBI treats as one sequence (same name under two types, e.g. `emb\|\|X` and `gb\|\|X`) when one has hits in a batch with `PRE_FETCH_SEQS_LIMIT` off/failing (and no earlier hits) while the other has hits in that or an earlier batch | Refused, naming both records, when a report shows one in the other's place, when `psiblast`'s or `deltablast`'s PSSM for the next round (also with `-outfmt` `8`, `9`, `12`) takes the other's letters, or in `-outfmt` `0`–`4` with `-sorthits` `1`–`4` (either order). Other formats (including `qseqid slen`), prefetched later batches, earlier-hit records, and `-outfmt 11` run as in NCBI, except `-outfmt 11` is refused when id order is undecided (cross-family versions like `gb\|X.1\|` and `tpg\|X.2\|` before `gb\|X\|`, or equal-version accessions before a bare name), in `psiblast`/`deltablast` at `PRE_FETCH_SEQS_LIMIT=2147483647` when prefetch changes the list, or when a subsequent saved PSSM (`-out_pssm`, `-out_ascii_pssm` via `-num_iterations` or `-save_pssm_after_last_round`) reads the substituted record's letters. |
| `-parse_deflines` with repeated query ids in one batch, or across batches with `-subject` or `-outfmt 5` | Searched as in NCBI (with or without `-export_search_strategy`, all formats, `run_batches`) across `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `rpsblast`, `rpstblastn`, `deltablast`, and `psiblast`: a repeat is read as its interval of the earlier query's letters, shown with that query's title and length, and counted into query batches by that length (lower-case masks stay its own). Intervals past the earlier query's end warn (`Sequence letters: cannot locate segment`) and skip that query (exit `0`), unless no query of the batch has a valid context (a repeat past the earlier query's end or with an empty interval, alongside any translated query below one codon: NCBI's setup error, exit `3`) or `blastn` DUST/WindowMasker hits a past-end query (stops batch, exit `3`); unknown `-matrix` (e.g. lowercase `blosum62`) in `-outfmt` `5`, `13`–`16` gives NCBI's error showing nothing of the repeat (`deltablast`: `LOSAT engine error: unsupported score matrix`, exit `3` in all formats). Refused `[crash]` / `[undef]`: `psiblast` with `-subject` or `-outfmt 5` when a repeat's interval passes the earlier query's end (even with `-export_search_strategy`; in-bounds repeats run); partial, two-query, name-with/without-accession, or (`blastn`) versioned/unversioned query-id matches whose result depends on scope resolution (always refused with `-export_search_strategy`; without it, refused except where NCBI's error does not depend on the repeat's letters, which ends with that error: the subjects fail setup, the `-matrix` failure above, or `deltablast`'s PSSM engine fails on an earlier query of the batch). |
| `-subject` and `-parse_deflines` where a distinct subject matches a query id (exact, unversioned-to-versioned, a name for an id of that name of the same type, `pir`/`prf` accession-to-name, or empty-defline `lcl\|Subject_1` matching query `Subject_1`) | Written as in NCBI (showing the query's title, length, and letters) in `blastp`, `psiblast`, `deltablast`, `blastn`, and `tblastx` (except `-outfmt` `0`–`4`); `blastx` and `tblastn` write `-outfmt 11` for unmapped own/weak matches and formats unchanged by the match (all except `0`–`4` for display-id matches; `8`, `9`, `12`, `18` otherwise). Refused `[crash]` / `[pending]`: `blastx`/`tblastn` pairs NCBI maps as one sequence, other-molecule subjects in tabular/`5`/`13`–`16` (or `tblastn` where `-query_loc` skips the matched query), and `0`–`4`; `tblastx` `0`–`4`, or `5`/`13`–`16` when an alignment passes a shorter query's end (with `-db` too); `-outfmt 11` uncertain weak matches or own/weak matches in `psiblast` with `-in_msa`, `-in_pssm`, or `-phi_pattern` (`-subject_loc`, batch-1 multi-batch, and unreported `-query_loc` matches run, and `blast_formatter` formats them; display-id matches keep their own archive record); `psiblast`/`deltablast` own/weak matches hitting a PSSM-producing round (before last round, `-num_iterations 0`, or `-save_pssm_after_last_round`; `deltablast` round 1: first query vs first subject only; 1-round `psiblast -phi_pattern` saves none) or any later `psiblast` round (even when aligned letters match), plus hitless 1-round `psiblast -save_pssm_after_last_round -outfmt 11`; `-query_loc` own/weak matches with a reported alignment (`blastn`, `blastp`, `psiblast`, `deltablast`, `tblastx`, `tblastn`, `blastx`; `tblastn`/`blastx` also refuse `8`, `9`, `12`, `18` there) or display-id match to a skipped query in `0`–`4` (`blastn`, `blastp`, `deltablast`, `tblastx`, `tblastn`, `blastx`; tables write it); subject matching multiple queries. In a call of several formats, each format decides by itself (a format that can write the subject is written); a library or `pylosat` call fails as a whole, with the message the refused format gives alone, if any of its formats is refused; LOSAT Web fails only if the requested `-outfmt` (default `-outfmt 0`) is refused (unrequested `0`/`6`/`7` fail empty with a message). |
| `-subject` and `-parse_deflines` across multiple query batches when the matched query above is after batch 1 (or any `run_batches` call after the first) | Refused at that batch (NCBI keeps the first lookup of an id for the whole run, so it shows the subject as itself where an earlier batch looked the id up, or stops with an error) after prior batch reports (`-outfmt 17` writes no SAM output); `run_batches` calls after the first refuse batch-1 matches too. |
| `blastx` and `tblastn` with `-subject` and `-parse_deflines` on an unmatched query/subject pair NCBI maps as one sequence upon alignment (e.g. query `ref\|NP_000001\|` vs subject `ref\|NP_000001.1\|`, `emb\|AB000005\|` vs `gb\|AB000005.1\|`) | Stops with NCBI's error (exit `255`) if aligned, after earlier batch reports with no output for that batch; unaligned pairs and non-colliding pairs (`tr\|\|NAMEA_HUMAN` vs `sp\|\|NAMEA_HUMAN`, query `sp\|P01001\|` vs subject `sp\|P01001.1\|`, `pdb\|1ABC\|A` vs `pdb\|1ABC\|`) run. |
| `-db` sequence with an id NCBI cannot report accurately | Refused, naming the sequence. |
| `-db` reported sequence whose stored title has bytes outside `' '` to `'~'` | Refused `[undef]` / `[pending]` for: multi-format runs unless all are `8`, `9`, `11`, `12` without prefetch; `0`–`7`, `10`, `13`–`18`, `20` (and `8`, `9`, `12` at `PRE_FETCH_SEQS_LIMIT=2147483647`) when an earlier batch released > 10 sequences or shares a header-cache slot; `PRE_FETCH_SEQS_LIMIT` set to another value (`0`–`7`, `10`, `13`–`18`, `20`); parsed-id databases (except `8`, `9`, `11`, `12`); damaged-taxdb prefetch messages; `-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, `-taxids`, `-negative_taxids`, `-taxidlist`, `-negative_taxidlist`, alias volume lists, or volume OID masks; batches also posting NCBI's UTF8String warning. Otherwise writes NCBI's per-byte errors and output (at Seq-aligns, prefetch loads, defline-reading tabular rows, `0`–`4` descriptions/headings with or without `-html`, `5`/`13`–`16` hits, `18` alignments; `-outfmt 5` caches across the run, others per batch; unreadable headers emit prior title messages first). |
| `-db` reported sequence with parsed ids whose stored Seq-id has bytes outside `' '` to `'~'` | Refused (NCBI shows the byte as `#` and writes an error message each time it reads the definition line). |
| `-db` sequence with a taxid when `taxdb.btd` is empty (also `psiblast`, `rpsblast`, `rpstblastn`, and `deltablast -show_domain_hits` on `-rpsdb`) | Refused `[crash]` at the first batch looking up the taxid (preload, report, or empty-title fallback), after writing earlier batches (`-outfmt` `13`, `14` files; report header on batch 1). |
| Alias file with `MEMB_BIT` > 32 on a sequence with membership bits | Refused `[undef]`. See [Alias files and database arithmetic](#alias-files-and-database-arithmetic). |
| `SEQ_ID_PREFER_ACCESSION_OVER_GI` or `SEQ_ID_AVOID_GI` on a database with parsed ids | Refused. |
| `-xmlhelp`, `-version`, `-version-full`, `-version-full-xml`, `-version-full-json` in the library API and `pylosat` | Refused. Supported on the CLI and in LOSAT Web. |
| `-dryrun` | Checks arguments and exits, refusing whatever a normal run refuses. |
| `-logfile` with `tblastx`, `rpsblast`, or `rpstblastn` in the WASI CLI build | Refused (the WASI command-line build cannot send its standard error to a file). |
| `-logfile` naming any input file read or checked by the run (`-query`, `-subject`, `.ncbirc` / `ncbi.ini`, `<program>.ini`, `-conffile`, `-in`, `-ustat`, `-in_pssm`, `-in_msa`, `-gilist`, `-negative_gilist`, `-ipglist`, `-negative_ipglist`, `-seqidlist`, `-negative_seqidlist`, `-taxidlist`, `-negative_taxidlist`, `-window_masker_db`, `-window_masker_taxid` counts, `-import_search_strategy`, `-mask_data`, `-taxid_map`, `-entry_batch`, `-ipg_batch`, `-ids`, `-exclude_ids`, `-i`, `windowmasker -fa_list true` entries, `rpsbproc` data files; database lookup candidates up to the match — `.nal`/`.pal`, `.nin`/`.pin`, `index.alx`, `DBLIST` targets, search-path candidates — and opened alias/list/volume files for `-db`, `blastdbcmd` default `nr` or `-list` with `-list_outfmt` / `-remove_redundant_dbs`, `-filtering_db`, `deltablast` `-rpsdb` / `cdd_delta`, `blastdbcheck -dir`, strategy DBs, `blast_formatter -archive`, `blastdb_aliastool` `-dblist` / `-dblist_file` / `-db` list or `-oid_masks` (unwritable existing alias read from disk; non-Unix new alias in unwritable folder read as written) / converted `-gilist` / `-num_volumes`, `makeblastdb` (current-folder relative `-out`) and `makeprofiledb` (search-path relative `-out`) lookup files; index/header/sequence files, v4 `.Xsi`/`.Xsd`, `.Xni`/`.Xnd`, `.Xti`/`.Xtd` and v5 `.Xni`/`.Xnd` plus `TILIST` `.Xti`/`.Xtd` when paired and queried by `-entry`/`-entry_batch` (bare numbers try GI then string; volumes without requested id indexes open no header/sequence), lists (`-filtering_db` checks only its alias `GILIST`/`TILIST`/`SEQIDLIST` id indexes), or volume id types; v5 LMDB and `-seqidlist`/`-taxids`/`-taxidlist` (and negative) LMDB lookups, `-ipglist` IPG index, `-db` (not `-filtering_db` or `-rpsdb`) `-db_soft_mask`/`-db_hard_mask`/`-import_search_strategy` `MASKLIST`/`.nog`/column masks; `rpsblast`/`rpstblastn` RPS files (excluding `.freq` at `-comp_based_stats 0` without `-import_search_strategy`) and `deltablast` RPS + `.wcounts`/`.obsr`; sequential readers' files for `dustmasker`, `segmasker`, `windowmasker`, `makembindex`, `makeblastdb -input_type blastdb` (plus the column, GI-index and `MASKLIST` files for `makeblastdb` and `makembindex -db_mask`); mode-specific files for `blastdbcmd -info`/`-outfmt`/`-mask_sequence_with`, `blastdb_aliastool`, `blastdbcheck` (`-no_isam`, `-cdd_delta`), `blast_formatter`, and all non-RPS DB files for other tools; `-use_index true` / `-index_name` MegaBLAST index files (including `.shd`-listed mismatched-count volumes); imported strategy DB, nucleotide repeat/WindowMasker/`FilterString` files, and non-Web forced index; relative paths, symlinks, hard links, and missing inputs; stdin/pipe archives, lists, or strategies and options ignored by strategy import — list files without `-db`/`-subject`, `-filtering_db`, `-window_masker_db`, `-window_masker_taxid`, `-index_name` without `-use_index true`, `-in_pssm` — are not checked) | Refused `[crash]` (exit status `1`) in all programs before opening or creating the log file, leaving inputs untouched. |
| LOSAT Web `-logfile` naming an existing run-directory file or checked missing file (`taxdb.bti`/`taxdb.btd` for `-outfmt`, `taxonomy4blast.sqlite3` for `-taxids`/`-taxidlist`, `blast_formatter -archive`), or `windowmasker`/`blast_formatter` `-out` naming an existing file or late-read missing input (`-mk_counts` `-in`, `-fa_list true`, `-infmt blastdb` candidates/lists, masking `-ustat`) | Refused (exit status `1`). The CLI appends, creates, or overwrites; LOSAT Web never modifies input run files. |
| `-remote`, `-entrez_query` | Refused `[server]`. |
| `-db_soft_mask` or `-db_hard_mask` on a volume with masks but without the algorithm, or with only the big-endian mask file | Refused. |
| `-use_sw_tback` with `-ungapped` in `blastp`, `blastx`, `tblastn` (only `-comp_based_stats 0` allows it) | Refused `[crash]` at the first searched query batch, with or without hits. |
| Infinite `-evalue` (`+inf`, `1e999`) or `1.7976931348623157e308` (`DBL_MAX`) with `-comp_based_stats` `1`–`3` in `blastp`, `blastx` (default `2`) and `tblastn` | Refused `[crash]`. Runs with `-comp_based_stats 0`; also with `-matrix IDENTITY` in `blastp` and `tblastn`, and with `-ungapped` in `tblastn`. |

Rare inputs: [all five search programs](refusals-edge-cases.md#all-five-search-programs).

## blastn

| Option or value | What happens |
| :--- | :--- |
| `-reward 0` with non-zero `-penalty`, or negative strategy `MatchReward` | Refused (exit status `1`; message below): no query has Karlin-Altschul values (NCBI writes a warning for each query and no hits). `-reward 0 -penalty 0` (`-task rmblastn`) runs. |
| `-reward 0 -penalty 0` with `-task megablast` greedy extension (without `-no_greedy`, or with `-ungapped` and `0`/`0` gap costs) | Refused `[crash]` (NCBI exits `136` or hangs). |
| `-use_index true` with a 36–39-byte or unreadable new-style volume, empty first volume, non-terminating `-index_name` range (e.g. `oidx,,0,-1` or last volume `-1`), or on Windows a `0x1A` byte truncating `.shd` volume count (e.g. 26 volumes), volume sequence-range end (`6,656`–`6,911`), or an index volume whose first byte is `0x1A` | Refused `[crash]` / `[undef]`. |
| `-use_index true` with inconsistent volume sections (out-of-bounds list/offset/id, Nmer 0, stride >= 32,768), an index not made from the database (a sequence with more chunks than the index has), seed at/past sequence end, or old-style `-index_name` covering fewer sequences than `-db` across multiple query batches/chunks | Refused `[crash]` / `[undef]` (for the old-style short index, refused at NCBI's second search of the index, a later query batch or query chunk, after the output of the batches before). Valid indexes (including `-window_size` > 0) match NCBI; missing index, unreadable first header, or small word size logs NCBI's messages and searches unindexed; see [Differences](differences.md#blastn--use_index-true-with-an-index-of-only-some-volumes) for partial-volume indexes and [Differences](differences.md#blastn--use_index-true-with--db_hard_mask) for `-db_hard_mask`. |
| `-xdrop_gap` or `-xdrop_gap_final` overflowing 32-bit arithmetic | Refused `[undef]`. Limits: [Rare and pathological inputs](refusals-edge-cases.md#blastn). |
| Large `-xdrop_ungap` (e.g. `1e10`) with `-subject` producing an alignment left of the query | Refused ([Rare and pathological inputs](refusals-edge-cases.md)). Right-side extensions and `-db` searches match NCBI. |
| `-db_hard_mask` with sequences masked to their end under `-task blastn-short` | Refused `[crash]`. |
| `-db_hard_mask` on overlapping or out-of-order masks | Refused. |
| `-db` nucleotide index with `amb > next` at `-num_threads` > 1 when traceback reads the sequence | Refused `[crash]`. At `-num_threads 1`, reports `File error: could not get ambiguity data.` (exit `2`). |
| `-db` nucleotide index with fewer stored ambiguity entries than declared (all inside the sequence) when a read passes the last stored entry (whole-sequence fetch for max length < 5,000, mean < 2,048, `-ungapped`, or chunk-end hit; traceback fetch; 65,536-base report/prefetch parts or minus-strand mirror parts, `-outfmt 17` included; or `-parse_seqids` substitute sequence) | Refused `[undef]` (exit `1`). Reads ending before the last stored entry run as in NCBI. |
| `-window_masker_taxid` counts file with unit size `17` to `251` | Refused `[undef]`. |
| Chunk-merged alignment whose density-scaled score exceeds 32-bit `Int4` (e.g. > ~1.07 Gbp at reward 2) | Refused `[undef]` when reached, naming the sequence OID (exit `1`). |
| `CHUNK_SIZE` and `OVERLAP_CHUNK_SIZE` ([Environment](environment.md)) leaving a queryless piece or (negative chunk > negative overlap) gaps between pieces | Refused (NCBI stops in its query splitter, or searches on and loses the hits in the gaps) after prior batch output (and batch-1 `-outfmt` `0`, `15`, `16`, `20` prologs): empty pieces before chunk masking, database setup errors and empty-database completion; gaps where the first piece with searchable query letters would read subjects, after that piece's setup (empty subjects/pieces report normally). Re-splittable non-empty pieces run once ([Differences](differences.md#query-chunks-that-ncbi-would-split-again)). |

Message for `-reward 0` with default `-task megablast` penalty:

```text
Error: a reward of 0 with a penalty of -2 (NCBI BLAST+'s 16-bit values), for which no query has Karlin-Altschul values, is not supported by LOSAT's BLASTN; reward 0 needs penalty 0 (matrix-only scoring, as -task rmblastn)
```

Rare inputs: [blastn](refusals-edge-cases.md#blastn).

## blastp

| Option or value | What happens |
| :--- | :--- |
| `-ungapped` with a `-matrix` starting with `IDENTITY` other than `IDENTITY`, or loaded from a matrix file ([Environment](environment.md)) | Refused `[crash]`. |
| `CHUNK_SIZE` and `OVERLAP_CHUNK_SIZE` ([Environment](environment.md)) leaving a re-splittable or queryless piece, or negative chunk > negative overlap leaving gaps | Refused (NCBI stops, or searches on and loses the hits in the gaps) after prior batch output (stops precede DB and `-searchsp` errors; gaps refused when reading subjects; empty subjects/pieces report normally). Also applies to `psiblast` and `tblastn`. |
| `-ungapped` on a protein subject > 5,000,000 residues (`-subject` or `-db` without `-db_hard_mask`) | Refused `[pending]`. With `-db_hard_mask`, LOSAT splits and merges overlapping parts. |
| `-comp_based_stats` unified P-values (`1u`, `2u`, `3u`) when a scorable query is followed in the same batch by an unscorable one (all `X`, empty, or fully masked by `-seg yes`) without positive `-searchsp` | Refused (NCBI reports every e-value of the first of the two queries as 0). |
| `-matrix IDENTITY` with the compressed lookup table (word size `5`–`7`; default `5` in `-task blastp-fast`) | Refused `[crash]`. |
| Gapped X-drop large enough to overflow alignment kernels | Refused `[undef]` ([Rare and pathological inputs](refusals-edge-cases.md)). |
| `-db_hard_mask` where an unmasked gap shorter than the word between overlapping masks causes an endless gapped seed search | Refused `[crash]` when reached (exit `1`). Other short parts, > 5,000,000-letter ranges, and valid out-of-order overlaps run. |
| `-db_hard_mask` with out-of-order masks whose final part overlaps an earlier range's part (or short-part alignment) | Refused `[undef]` (before search, or when reaching the short part's overlap; exit `1`). Merges within a final range > 5,000,000 letters run. |
| `-db_hard_mask` with `-ungapped -window_size 0` when two merged one-hit alignments have query lengths summing to 0 | Refused `[crash]` when reached (exit `1`). |
| `-db_hard_mask` with a mask reaching sequence end followed by later stored masks, or a mask ending before its start or past sequence end | Refused (NCBI applies the later masks to the alignments' letters but not when it searches that part; `makeblastdb` never writes a mask that ends before it starts or past its sequence). |

Rare inputs: [blastp](refusals-edge-cases.md#blastp).

## blastx

| Option or value | What happens |
| :--- | :--- |
| `-query_gencode 32` | NCBI's argument error (exit `1`; not an NCBI code). |
| `-matrix IDENTITY` with compressed lookup table (word size `5`–`7`; default `5` in `-task blastx-fast`), or a name starting with `IDENTITY` | Refused `[crash]`. |
| `CHUNK_SIZE` and `OVERLAP_CHUNK_SIZE` ([Environment](environment.md)) leaving a re-splittable or queryless piece, or an overlap not divisible by 3 | Refused (NCBI stops, or searches pieces out of the query's reading frames) after prior batch output (non-multiple-of-3 overlap refused only when readable subjects exist). |
| Gapped X-drop overflowing alignment kernels | Refused `[undef]`, as in `blastp`. |
| Protein subject > 5,000,000 residues (`-subject` or `-db` without `-db_hard_mask`) | Refused `[pending]` (message below; splits and merges with `-db_hard_mask`). |
| `-db_hard_mask` cases refused in `blastp` (endless short-part seed, final-part out-of-order overlap, 0-length `-ungapped -window_size 0` merge, mask to end followed by masks, inverted/past-end mask) | Refused, as in `blastp` (one refused sequence refuses the database; other databases whose masks overlap, are stored out of order, or leave more than 5,000,000 letters between masks run). |
| `-use_sw_tback` on a query batch where NCBI hangs or crashes | Refused `[crash]`, as in `blastp` and `tblastn` ([Rare and pathological inputs](refusals-edge-cases.md#blastx)). |

Long-subject error (exit `1`, 1-based `N` for `-subject`, 0-based OID `N` for `database sequence N`): `Error: subject sequence N has M residues; a subject longer than 5000000 residues, which NCBI BLAST+ searches in overlapping parts, is not supported by LOSAT's BLASTX`.

Rare inputs: [blastx](refusals-edge-cases.md#blastx).

## tblastn

| Option or value | What happens |
| :--- | :--- |
| `-ungapped` with a `-matrix` starting with `IDENTITY` other than `IDENTITY`, or from a matrix file ([Environment](environment.md)) | Refused `[crash]`. |
| `-matrix IDENTITY` with compressed lookup table (word size `5`–`7`), or gapped X-drop overflowing alignment kernels | Refused, as in `blastp` (`-matrix IDENTITY` `[crash]`, the X-drop `[undef]`). |
| Subject (or `-subject_loc`) < 12 bases reaching traceback or `-ungapped` re-evaluation | Refused `[crash]`. |
| `-use_sw_tback` on a query/subject or batch where NCBI hangs or crashes | Refused `[crash]`, as in `blastp` ([Rare and pathological inputs](refusals-edge-cases.md#tblastn)). |
| `-db_hard_mask` with out-of-order or past-end masks | Refused (exit `1`; ordered overlapping/nested masks run, except edge cases in [Rare and pathological inputs](refusals-edge-cases.md#tblastn)). |
| `-db_soft_mask` on a sequence > ~15,000,000 bases with out-of-order masks when gapped search finds an alignment starting before a 5,000,000-aa frame chunk (mainly `-window_size 0`) that exceeds 11 aa or centers before the chunk | Refused `[crash]` (exit `1`): `Error: TBLASTN: database sequence N, frame F: an initial alignment of the chunk from residue R starts before the chunk (...)`. Shorter chunk-centered alignments and `-ungapped` run. |
| `-db` nucleotide index with unreadable ambiguity offsets (`amb > next` or `next < start`) on an aligned sequence in gapped `-num_threads` > 1, or short stored ambiguity data (all entries in-bounds) read past its end (whole fetch, traceback fetch, 65,536-base report/prefetch or minus-frame mirror parts, `-parse_seqids` substitute) | Refused `[crash]` / `[undef]` (exit `1`) across all `-comp_based_stats` and `-mt_mode`. Unaligned damaged sequences, in-bounds reads, and counts stopping at the first out-of-sequence entry run; gapped `-num_threads 1` gives `File error: could not get ambiguity data.` (exit `2`); `-ungapped` gives `Database memory map file error` (exit `3`); `amb <= start` skips at 1 thread or query-split (`-mt_mode 1`/auto) and stops DB-split scans. |
| `-ungapped -window_size 0` on a chunked subject (> 5,000,000 aa per frame or `-db_hard_mask`) when merged one-hit alignments have 0 total query length or out-of-range scaled score | Refused `[crash]` / `[undef]` when reached, naming OID and frame (exit `1`). |
| `-in_pssm` | See [tblastn with `-in_pssm`](#tblastn-with--in_pssm). |

Rare inputs: [tblastn](refusals-edge-cases.md#tblastn).

## tblastx

| Option or value | What happens |
| :--- | :--- |
| `-query_gencode 32`, `-db_gencode 32` | NCBI's argument error (exit `1`; not an NCBI code). |
| `-xdrop_ungap` >= ~15,000 bits (BLOSUM62) extending into the next query frame | Refused ([Rare and pathological inputs](refusals-edge-cases.md)). |
| Subject (or `-subject_loc`) < 12 bases reaching ungapped re-evaluation | Refused `[crash]`. |
| `-db_hard_mask` with out-of-order or past-end masks | Refused (exit `1`; ordered overlapping/nested masks run, except [Rare and pathological inputs](refusals-edge-cases.md#tblastx)). |
| `-db` nucleotide index with short stored ambiguity data (all entries in-bounds) on an aligned sequence, or `-parse_seqids` substitute sequence whose 65,536-base parts up to the last aligned base (or mirror parts from sequence end: substituted by prefetch on minus query vs plus subject frame, and also read by letter-reading reports on minus subject frame) pass the last stored entry | Refused `[undef]` (exit `1`). Unaligned damaged sequences and counts stopping at an out-of-sequence entry run; `amb > next` or `next < start` gives `Database memory map file error` (exit `3`) at all thread counts; `amb <= start` skips at `-num_threads 1` and stops multi-thread scans. |
| `-outfmt` `1`–`4` with `-parse_deflines` | See [All five search programs](#all-five-search-programs). |

Rare inputs: [tblastx](refusals-edge-cases.md#tblastx).

## Alias files and database arithmetic

Applies to every search program that reads databases. `TITLE`, `DBLIST`, `NSEQ`, `LENGTH`, `STATS_NSEQ`, `STATS_TOTLEN`, `MIN_SEQ_LENGTH`, `FIRST_OID`, `LAST_OID`, and `OIDLIST` work as in NCBI (`VDBLIST` and `MAX_SEQ_LENGTH` are ignored); `rpsblast` and `rpstblastn` apply all keys on single-volume RPS databases, and per-volume stats under positive `LENGTH`/`STATS_TOTLEN` and `NSEQ`/`STATS_NSEQ` on multi-volume RPS databases.

| Option or value | What happens |
| :--- | :--- |
| Alias `MEMB_BIT` > 32 when reading a defline carrying membership bits | Refused `[undef]` when read. `MEMB_BIT` `1`–`32` (`0` disables), `GILIST`, `TILIST`, `SEQIDLIST` (v4/v5), `TAXIDLIST` (v5; ignored on v4), and `MASKLIST` work ([Databases](databases.md)); lines without bits hide deterministically, and `blastdbcmd -info` / `blastdbcheck` work. |
| `SEQIDLIST` id that accession lookup cannot simplify, or whose comparison with a search list warns | Refused. |
| Version 5 alias `SEQIDLIST` with `-seqidlist` or `-negative_seqidlist` when the alias list or `-seqidlist` has equivalent differently spelled ids (`NP_000103` and `NP_000103.1`, `LOC7` and `loc7`), two unparseable ids with different exceptions, or an unparseable id plus a warning id | Refused `[undef]`. Runs without a search seqid list, with one unparseable exception text, or with equivalent pairs only in `-negative_seqidlist`. |
| Alias `OID_MASK_TYPE` hiding predicted RefSeq lines over a sequence whose accession triggers an NCBI warning | Refused when read (NCBI writes the warning again at each read). |
| `OIDLIST` empty, < 5 bytes, or truncated more than a memory page before the bits read | Refused (NCBI crashes on an empty file, its error for a short one names a line of its source, and past the page it reads memory beyond the file). |
| Nucleotide index offsets giving a sequence >= 2,147,483,648 (`2^31`) bases when a search or `blastdbcmd` reads letters, or `blast_formatter` reads length/letters (all formats except `8`, `9`, `11`, `12`) | Refused `[crash]` (`the sequence is longer than a signed 32-bit length`, exit `1`). `blastdbcmd -info`, `-outfmt %l`, and E-value database lengths use 64-bit lengths ([Differences](differences.md#nucleotide-sequences-of-231-bases-or-more-in-a-database-index)). |
| GI, TI, or PIG index (`.pni`/`.pnd`, `.pti`/`.ptd`, `.ppi`/`.ppd`, `.n*`) whose data file is empty or ends more than a page before its last indexed term when opened by `-gilist`, `-negative_gilist`, `-ipglist`, `-negative_ipglist`, alias `GILIST`/`TILIST`, or `blastdbcmd` | Refused `[undef]`. Cuts within the last page match NCBI (unused index, GI/IPG batch-mode error, `TILIST` empty). |
| Volume `.nog` empty or ending more than a page before a sequence's entry when reading GI-indexed masks (`blastdbcmd -outfmt %m` / `-mask_sequence_with`, `-db_soft_mask`, `-db_hard_mask`, `makeblastdb -input_type blastdb`, `makembindex -db_mask`) | Refused `[crash]` / `[undef]`. Cuts within the last page zero-pad and fall back to defline GIs as in NCBI. |
| Alias `FIRST_OID`–`LAST_OID` outside the OID array kept by underlying alias files | Refused `[crash]` / `[undef]` when OID list is used (`blastdbcmd -info` works). |
| `-db` list whose total lengths overflow 64 bits (`-outfmt` `0`–`5`, `13`–`16`) or sequence counts overflow 32 bits (`-outfmt 5`) | Refused `[undef]`. |
| `rpsblast`, `rpstblastn`: reported hit excluded by alias `FIRST_OID`, `LAST_OID`, or `OIDLIST` | Refused `[crash]` (unless an included copy shares the id, which is reported as in NCBI). |
| `rpsblast`, `rpstblastn` on multi-volume RPS DB: reported hit hidden by alias `OID_MASK_TYPE`, `GILIST`, `TILIST`, `SEQIDLIST`, `TAXIDLIST`, or `MEMB_BIT` | Refused `[crash]`. Single-volume RPS DBs drop such hits as in NCBI. |

Rare inputs: [alias files and database arithmetic](refusals-edge-cases.md#alias-files-and-database-arithmetic).

## psiblast

`-matrix IDENTITY` gives NCBI's error.

| Option or value | What happens |
| :--- | :--- |
| `-phi_pattern` with >= 2 queries and `-num_iterations` != 1 | Refused `[crash]` at query 2 after writing query 1's complete reports (including buffered tails of `-outfmt` `0`, `5`, `18` and `-out_ascii_pssm` lost when NCBI crashes). |
| `-phi_pattern` with `-outfmt` `8`, `9` or `12` | NCBI's error (exit `3`) where an alignment is found; no output otherwise. |
| `-phi_pattern`: order of its refusals | NCBI's own errors come first (a pattern NCBI rejects, a query without the pattern, a last query record without letters, and with `-outfmt 11` NCBI's error archive). A matrix and gap costs without pattern statistics give NCBI's answer (its message and no hits) in one round whatever `-num_iterations` says; with `-outfmt 18` LOSAT refuses there `[crash]`. |
| `-phi_pattern` syntax/size defects: unterminated `(`, `{`, `x(`; non-numeric `x(n,m)` (`x(a,b)`, `x(3,)`); count outside 32 bits; positions > 330 (`A(400)`, `M-x(330)`); non-ASCII byte outside `[]` or inside `{}`; > 2 machine words with adjacent variable wildcards or > 100 words | Refused `[crash]` / `[undef]`. |
| `-phi_pattern` hit/buffer overflows: > 10,000 hits on a sequence (> 1 machine word); > 32 hits of one word or > 20,000 word positions in an alignment (> 2 machine words); > 5,000,000-aa subject merged hit extending > 2 letters past query end or > 1 past subject end | Refused `[crash]` / `[undef]` (extensions within the trailing 2 query / 1 subject zero bytes run). |
| `-in_msa` with a PHYLIP header of 0 sequences, or an empty command (a lone `;`) in a NEXUS file | Refused `[crash]`. |
| `-in_msa` with a FASTA alignment whose rows have different lengths (query row shorter than row 1, or row 1 having letters past a shorter row) | Refused `[undef]`. Pad rows to equal length. |
| `-in_msa` with a `secondary-accession` range that runs backwards (`AB000003-AB000001`) or has a number of more than 18 digits | Refused `[crash]`. Numbers > `2,147,483,647` up to 18 digits are written in 64 bits without wrapping. Ranges of any length are answered. |
| `-in_msa` with a master sequence yielding no ungapped Karlin-Altschul parameters (`X`, `O`, `*` or lower-case `x` alone, or `X` with gaps), or `-matrix IDENTITY` | Refused `[crash]`. |
| `-in_msa` where the master sequence (`-msa_master_idx`) is a prefix of a longer row above it | Refused `[undef]`. Place the master sequence above the longer row. |
| `-outfmt` `13`–`16` with FASTA queries and `-db` when a query id (`lcl\|Query_N` or `-parse_deflines`) matches a DB sequence that cannot be written identically (unparsed/non-matching defline, taxdb-generated or ungeneratable title, non-NCBIstdaa residue, name-only match like `gb\|\|AB12` for `pir\|AB12\|`), failed/unopened DB lookup, or UTF8String header read before warning `(803.10)` is posted; or when batch reports load a non-served DB sequence matching the query id (exact, case-only, or GenBank/EMBL/DDBJ equivalent), in multi-query case-only/equivalent collisions not served by lookup, when a query shown as a DB sequence also hits the next query's id, or in library calls combining `13`–`16` with `5` (on query-matching hits) or with formats like `6` when the served DB Bioseq fails to build | Refused `[undef]` / `[pending]` (before search, or after search for batch-loaded / library-combined conflicts). Exact single/first served matches (`gi\|888` behind `lcl\|888` and `pdb\|1ABC\|AB` for `pdb\|1ABC\|` excluded, as in NCBI), non-holding first lookup hits (`lcl\|AB000001` for `gb\|AB000001\|`), single-query case-only matches, and next-query substitutions on normal queries write NCBI's bytes. `-outfmt` `17`, `19`, `21`, and `13`/`14` without `-out` give NCBI's errors. |
| `-outfmt` `13`–`16` with FASTA queries, `-db`, and `-parse_deflines` when the next distinct-id query matches the prior query in NCBI's scope (e.g. `gb\|AB000001.1\|` then `ref\|AB000001.1\|`, unversioned before versioned, or Swiss-Prot name/accession) | Refused before the search (NCBI shows the next query, its id, title and letters, for the earlier one). |
| Gapped X-drop overflow (including later rounds and `-in_pssm` Lambda), or infinite / `1.7976931348623157e308` `-evalue` with CBS | Refused, as in `blastp` (the `-evalue` values `[crash]`, the X-drop `[undef]`). |
| Infinite or `1.7976931348623157e308` `-evalue` with `-use_sw_tback -comp_based_stats 0` when SW redo drops all alignments of a kept match (e.g. NaN/`-inf` `-in_pssm` Lambda) | Refused `[crash]` after earlier queries/rounds (finite `-evalue` runs). |
| `-use_sw_tback` on a query/subject or round where NCBI hangs or crashes | Refused `[crash]` after earlier queries/rounds ([Rare and pathological inputs](refusals-edge-cases.md#psiblast)). |
| `-subject` set where all sequences are empty | Refused `[crash]` (`blastp` runs it). |
| `-window_size 0` with low `-threshold` in a PSSM search (round >= 2, `-in_pssm`, `-in_msa`, `deltablast` in every round, and `tblastn -in_pssm`) hitting a negative-length 1-hit alignment whose 11-aa window passes PSSM end | Refused `[crash]` at that search after prior reports (exit `1`). |
| `-outfmt` `1`–`4` with an `-in_pssm` query of molecule `other` at a round whose merge faults, corrupts, reads freed memory, or underflows segment length in NCBI | Refused `[crash]` / `[undef]` after the pre-section report. Rounds returning empty or raising `CAlnException` (exit `255`) match NCBI. |
| `-outfmt 11` with `-db` and a frequency-ratios-only `-in_pssm` lacking `params.rpsdbparams` (text, `ARCHIVE_FORMAT=xml`, `ARCHIVE_FORMAT=bin`) | Refused (NCBI stops with a C++ exception while it writes the request's PSSM), unless the strategy request throws first (exit `255`). `-subject`, `-outfmt 6`, and `-export_search_strategy` match NCBI. |
| `-out_pssm` or `-out_ascii_pssm` when `-in_pssm` strategy request throws, or when output files fail to open/write | Strategy throw: writes prolog, partial request, and NCBI error (exit `255`), no PSSM file is made and the refusals of these files do not apply. Unwritable `-out_pssm` (CLI, library, Web): NCBI's output, its serial-stream messages included; stops where NCBI stops, or if failing on close (e.g. short PSSM on `/dev/full`), finishes reports and exits `6` (`BLAST failed to write output`, where NCBI exits `0`) unless superseded by an error like a `NULL` PSSM element (exit `255`). Unwritable `-out_ascii_pssm`: finishes reports and exits `6` unless superseded by another error (NCBI exits `0`). |
| `-out_pssm` targeting a named pipe (other than stdout/stderr), block device, or dangling symlink | Refused. |
| Library `run` / `run_collect` with formats requiring two searches (differing `-num_descriptions`/`-num_alignments`, or `5`/`11` mixed with others) alongside PSSM output files | Refused. Call once per format. |
| `-db` with missing, unreadable, or empty (0-byte) `.psq` (also `deltablast`, and `tblastn -in_pssm` `.nsq`) | Empty file: refused `[crash]` when letters are read. Missing/unreadable: exit `2` with `LOSAT database error: Error: File (<path>) not found.` or `LOSAT database error: Database memory map file error - Cannot memory map file '<path>':...` (e.g. `Permission denied`) at `-num_threads 1`, where only a volume holding a searched sequence is opened (an empty DB: `LOSAT database error: OID not found`), and `LOSAT database error: Database memory map file error - Database memory map file error` at `-num_threads` > 1, an empty DB too (the scan reads the whole range up to a negative length; a volume it does not reach is never opened); `-phi_pattern` reports `LOSAT engine error: Database memory map file error` (exit `3`). |
| `-db` reported sequence with stored title byte outside `' '` to `'~'` | Refused in all formats (`8`, `9`, `11` included), unless the batch stops at an unreadable header (writes prior title messages and NCBI's error). |

Rare inputs: [psiblast](refusals-edge-cases.md#psiblast).

## deltablast

`deltablast` inherits `psiblast`'s refusals for shared options. `-remote` and `-entrez_query` are refused `[server]` as in all programs; `-import_search_strategy` is refused `[pending]`; `-matrix IDENTITY` gives NCBI's error.

| Option or value | What happens |
| :--- | :--- |
| `-outfmt` `13`–`16` with `-db` when a batch-ending query (the batch's trailing matching-Seq-id run, or under `-num_iterations 0` multi-query batches either the batch's first query or a trailing-run query) collides with a `-db` or (`-show_domain_hits`) `-rpsdb` sequence under `psiblast`'s `-outfmt` `13`–`16` rules | Refused `[undef]` / `[pending]` after the domain search (or after the search, where the batch's reports load a `-db` sequence that holds the id). Under `-show_domain_hits`, `-rpsdb` is checked before `-db` (non-holding `-rpsdb` lookup hits fall back to `-db`), unrecorded domain loads refuse unserved `-rpsdb`/`-db` matches before round 1 in single-batch runs, UTF8String headers before `(803.10)` (including v4 domain version checks) are refused, and a main-DB hit whose id is in `-rpsdb` and matches a batch query is refused when `-rpsdb` may serve it (otherwise it is written as the domain database's sequence, as NCBI shows it). Formats `17`, `19`, `21`, and `13`/`14` without `-out` give NCBI's errors. |
| `-outfmt` `13`–`16` with `-db`, `-parse_deflines`, and a batch-ending query matching a query in the next distinct-id batch, or (`-num_iterations` != `1`, multi-query adjacent batches) a batch's first query matching the prior batch's first or trailing-run query | Refused before round 1, after the domain search (NCBI shows the later query for this one). |
| `-outfmt` `13`–`16` with `-db` and `-show_domain_hits` when a damaged taxdb writes messages or fails on `-rpsdb` (or on `-db` at `-num_iterations` != `1`), or when a domain sequence load fails in a report flushed by a later query or run end | Refused after the domain search (or at that failing report; without `-show_domain_hits`, or at 1 round when `-rpsdb` taxdb lookups write nothing, messages follow `psiblast`). |
| `-use_sw_tback` where NCBI hangs or crashes | Refused `[crash]` after prior batches/rounds ([Rare and pathological inputs](refusals-edge-cases.md#deltablast)). |
| Multi-volume domain database (`-rpsdb`) | Refused `[pending]` at the domain search, after `-rpsdb` and `-domain_inclusion_ethresh` validation. |
| Query without Karlin-Altschul parameters (e.g. all `X`) batched with other queries (1 round or `-num_iterations 0`, up to 10,000 letters) | Refused `[crash]`. Alone or at >= 2 rounds, gives `LOSAT engine error: NULL alignments` (exit `3`). |
| `-save_pssm_after_last_round` at 1 round when the first batched query has no alignments | Refused `[crash]` after earlier PSSM files. |
| Damaged `.wcounts` or `.obsr` in `-rpsdb` (0-byte at open, truncated header/data/offsets/columns on hit, or zero-count `.wcounts` column aligned to non-`X`) | Refused `[crash]` / `[undef]`. Missing files or bad magic numbers (including 1–3-byte files) give NCBI's errors. |

Rare inputs: [deltablast](refusals-edge-cases.md#deltablast).

## tblastn with `-in_pssm`

`tblastn -in_pssm` (PSI-TBLASTN) inherits `tblastn` and `psiblast -in_pssm` refusals, plus:

| Option or value | What happens |
| :--- | :--- |
| `-ungapped` | Refused `[crash]`. |
| `-use_sw_tback` | Refused `[crash]` / `[undef]` after the report header when an alignment is found (runs when no hits are found). |
| `-outfmt 11` | Refused `[undef]`, unless NCBI stops before the search or throws in the strategy request (writes prolog and error archive). |
| `-mt_mode 1` with `-num_threads` > 1 and `-db` | Refused `[crash]`. |
| PSSM query completely masked by `-seg` | Refused `[crash]` after writing the report header. |
| `-db_gencode 32` | Refused (not one of NCBI's codes; LOSAT's `tblastn` takes it for its own translations). |

Rare inputs: [tblastn with `-in_pssm`](refusals-edge-cases.md#tblastn-with--in_pssm).

## rpsblast

Missing `.aux`/`.loo`/`.rps`, bad magic numbers, and empty `.aux` give NCBI's errors (exit `3`).

| Option or value | What happens |
| :--- | :--- |
| `-outfmt` `17`, `19`, `21`, or `13`/`14` without `-out`; `-subject` | NCBI's errors (`-subject`: `Unknown argument: "subject"`, exit `1`). |
| `-entrez_query`, `-remote`; `-import_search_strategy` | Refused (`[server]` for remote options; `[pending]` for strategy import). |
| `-sum_stats true` | Refused `[crash]` / `[undef]`. |
| `-outfmt` `0`–`4` when a hit profile has id `lcl\|Query_N` matching a batch query | Refused (NCBI takes the query for the profile: its title in the pairwise report, its letters in the identities). Formats `5` and `13`–`16` (query ids, title, length), `6`, `7`, `10`, `18`, `20` (query ids, `N/A` title/taxonomy, length, letters), and `8`, `9`, `11` and `12` (`LOSAT 0.2.0` as `11`'s `ident` where NCBI writes `2.17.0+`) match NCBI's bytes. |
| Query > 5,000,000 letters; volumes differing in matrix or gap costs | Refused. |
| `-db` listing a volume twice (`-db "x x"`) | Refused: the database layer refuses it in every program (NCBI's `rpsblast` searches the volume once). |
| Empty or inconsistent `.rps`/`.loo`, inconsistent `.aux`, or hit on a profile whose `.psq` consensus length differs from `.rps` columns when traceback reads out of bounds | Refused `[crash]` / `[undef]` (at that batch for out-of-bounds hits; in-bounds hits run). |
| `rpsblast` in the library API and Web engine | Refused. |
| Profile-database alias exclusions in [Alias files](#alias-files-and-database-arithmetic) | Refused `[crash]`. |
| `-db` reported profile with stored title byte outside `' '` to `'~'` | Refused in all formats (`8`, `9`, `11`, `12` included), unless stopping at an unreadable header. |

Rare inputs: [rpsblast](refusals-edge-cases.md#rpsblast).

## rpstblastn

Missing `.aux`/`.loo`/`.rps` and empty `.aux` give NCBI's errors (exit `3`); refusals occur at the same stage as `rpsblast` (even for frameless queries).

| Option or value | What happens |
| :--- | :--- |
| `-outfmt` `17`, `19`, `21`, or `13`/`14` without `-out`; `-subject`; `-query_gencode 32` | NCBI's errors (`-subject` and `-query_gencode 32` exit `1`). |
| `-ungapped` without composition-based statistics (`-comp_based_stats 0`) | Refused `[crash]`. With composition-based statistics, NCBI's error. |
| `-sum_stats true` | Refused `[crash]` / `[undef]`, as in `rpsblast`. |
| `-entrez_query`, `-remote`; `-import_search_strategy` | Refused (`[server]` / `[pending]`). |
| Hit profile with id `lcl\|Query_N` matching a batch query in `-outfmt` `0`–`5`, `13`–`16`, `18` (with taxid + taxdb), or `6`/`7`/`10`/`20` requesting alignment fields (`qstart`, `length`, default) or non-id profile fields (`sallseqid`, `sallacc`, `stitle`, `salltitles`, `staxids`, `slen`, `staxid` with taxid, tax names when a taxonomy database is found) | Refused `[crash]` / `[pending]`. `-outfmt` `8`, `9`, `11` and `12`, and `6`, `7`, `10`, `18` and `20` otherwise (such as `20 qseqid sseqid sacc evalue`), write NCBI's bytes (`11` apart from its `ident`: `LOSAT 0.2.0` where NCBI writes `2.17.0+`). |
| `rpstblastn` in the library API and Web engine | Refused. |
| `-use_sw_tback` when a frame window loops endlessly in SW redo (score 0 passes `-evalue` — always on `-strand minus` — >= 2 prelim HSPs, profile pos 1 scores window letter 1 > 0) or starts with a query gap | Refused at that batch after prior batch reports: the endless redo `[crash]`, and an alignment starting with a query gap (no search is known that gives one, so there is no NCBI output to follow). Alignments starting with a profile gap match NCBI. |
| `rpsblast` database and alias-file refusals, or `-db` reported profile title byte outside `' '` to `'~'` | Refused, as in `rpsblast`. |
| `-comp_based_stats 0` hit on a profile with fewer `.psq` consensus letters than `.rps` columns when alignment starts at/past consensus end | Refused `[crash]` / `[undef]` for that query batch. |

## rpsbproc

| Input | What happens |
| :--- | :--- |
| Motif match depending on bytes read past a site's residues; or site / protein-query motif outside query or frame residues (except end) | Refused `[undef]` (nucleotide motif lines print positions only and run). |
| `[datafiles]` in `rpsbproc.ini` or `-conffile`; `.ncbirc` syntax error; `OBJECTS_SEQ_DESCR_ALLOW_EMPTY`; `SEQ_ID_PREFER_ACCESSION_OVER_GI` or `SEQ_ID_AVOID_GI` on a query with a GI | Refused (for the `.ncbirc` syntax error, NCBI's report names a source file of its own build). |
| Archive with unread parts | Refused `[pending]` ([Rare and pathological inputs](refusals-edge-cases.md)). |

Rare inputs: [rpsbproc](refusals-edge-cases.md#rpsbproc).

## makeblastdb

Refused builds leave no new volume, alias, GI-mask, or v5 LMDB/lock files (any prior `-out` database already removed stays removed; NCBI's own errors leave NCBI's files). In the rows that say "when kept titles/messages differ", LOSAT makes the title with each pick NCBI could make and writes it when they all agree; it refuses where `makeblastdb` keeps the title, and for a sequence of the other molecule type or one without sequence data only where the title's messages or the bad characters `makeblastdb` reports would differ.

| Option or value | What happens |
| :--- | :--- |
| `-gi_mask` where two masks write the same GI-mask data file concurrently (duplicate `-gi_mask_name` or aliased paths) | Refused `[undef]` when concurrent writes begin (after log header and old `-out` removal; sequential or empty writes run). |
| `-input_type asn1_txt`, `asn1_bin`: feature-location Seq-id matching two entry Bioseqs equally (`NM_1` vs `ref\|NM_1.1\|` and `gb\|NM_1.1\|`) or `pir`/`prf` accession-to-name match depending on alignment/Seq-table handles or prior ambiguous lookups (checking feature locations/products, graph/`locs` regions, segmented master parts, and `ref` chains) | Refused `[undef]` when kept titles/messages differ. |
| `-input_type asn1_txt`, `asn1_bin`: `NM_` CDS product on a segmented, `ref`, or `delta` protein carrying part features | Refused (NCBI maps those features onto the product and names the CDS after the first). |
| `-input_type asn1_txt`, `asn1_bin`: feature walks > `2^20` map pieces, backward across multi-reference maps, to 0-length references, below map level 1, across multiple segmented Bioseqs, needing unset/ambiguous `whole` segment lengths, inverted mapped CDS, top-level `equiv`, unset-length circular origin-crossing CDS or `whole` source overlap, `feat` / all-`null` `mix` / empty `packed-pnt` CDS locations, or unset segmented `ext` | Refused `[pending]` at that Bioseq (walks NCBI cannot start give NCBI's errors). |
| `-input_type asn1_txt`, `asn1_bin`: Bioseq without `Seq-inst.length` whose map depends on ambiguous earlier title builds or ambiguous/unset `whole` segments | Refused `[undef]` (deterministic map builds emit NCBI's unset-length error). |
| `-input_type asn1_txt`, `asn1_bin`: title (`NR_`, protein, CDS, source, gene) from range selection with multi-Bioseq CDS locations, > 16 total ranges across tied genes (<= 16 runs), segmented-sequence tied same-location genes alongside another location, backward multi-Seq-id or circular `both-rev` (`both` fallback) locations or piece-free turns, circular origin splits without `inst` length (also `-dbtype nucl`), multi-Seq-id pieces on one Bioseq (`local` + `genbank`), mapped segmented-part features, or `feat` location pieces | Refused `[undef]` / `[pending]` when kept titles/messages differ (normal circular origin ranges, unique candidates, genes of one location and one name or equal genes all of one location, and single-Seq-id non-`both-rev` origin splits run). |
| `-input_type asn1_txt`, `asn1_bin`: CDS product title via Feat-id parent mRNA (RNA type mRNA) or Ig segment (`C_region`, `V_segment`, `D_segment`, `J_segment`) with ambiguous Gene-ref locus/tag, duplicate Feat-id targets, mRNA->segment Feat-id chain, or non-containing / unread-end / extra-xref parent alongside CDS gene, trans-splicing, or multiple touching genes | Refused when kept titles/messages differ (other RNA/imported features use overlapping genes as in NCBI). |
| `-input_type asn1_txt`, `asn1_bin`: segmented set master naming an accession matched by >= 2 Bioseqs with a feature spanning non-adjacent segments | Refused `[undef]` (`-dbtype nucl` included; segments that each name one Bioseq run). |
| `-input_type asn1_txt`, `asn1_bin`: annotation reported with a memory address (`Empty region in 0x...`), crashing NCBI, or containing a read `NULL` element | Refused `[crash]` / `[undef]` (other annotation diagnostics and `Failed to parse location of` messages match NCBI; [Rare and pathological inputs](refusals-edge-cases.md#makeblastdb)). |
| `-input_type blastdb` with empty `-in` and no `-title` | Refused `[crash]`. |
| `[BLAST] LONG_SEQID`, active `[BLAST] MAX_SEQID_LENGTH` with `-parse_seqids`, unaccepted `NCBI_CONFIG_*`, or non-empty `NCBI_MAKEBLASTDB_DONT_SCAN_BIOSEQ_FOR_CFASTAREADER_USER_OBJECTS` with `-input_type fasta` | Refused (`LONG_SEQID` and `MAX_SEQID_LENGTH` change which ids are parsed, and the user-objects variable which titles are stored for FASTA input; it works with `asn1_txt`/`asn1_bin`). |
| Nucleotide FASTA record packed into 4,294,967,293–4,294,967,295 contiguous `A`/`C`/`G`/`T` bases, or 4,294,967,295 bases including ambiguities / `>?` gap `N` runs (`-dbtype nucl`) | Refused `[crash]`. Records >= 4,294,967,296 letters wrap modulo `2^32` as in NCBI. |
| Finished `.pin`/`.nin` left empty or truncated more than a 4 KiB page before title/date/count end (e.g. full disk) | Refused `[crash]` / `[undef]` (same-page truncations zero-pad as in NCBI). |
| Existing `-out` database in or referencing a folder with a group alias file (`index.alx`) | Refused (exit `255`) after opening lines: `Error: an existing database is in the way and LOSAT cannot list its files (<folder>/index.alx: the directory has a group alias file; LOSAT does not read group alias files); remove it before building <db>`. |

Example (`-gi_mask`):

```text
losat makeblastdb: -gi_mask: two masking algorithms would write one GI-mask data file at the same time (the files of "masks"); NCBI makeblastdb's bytes then depend on how the C++ runtime buffers two streams on one file, and LOSAT does not reproduce that (a -gi_mask_name that names other files for one of them avoids it)
```

Rare inputs: [makeblastdb](refusals-edge-cases.md#makeblastdb).

## blastdbcmd

| Option or value | What happens |
| :--- | :--- |
| `-db` list where an alias and another name resolve to the same volume | Refused. |
| Sequence with taxid in FASTA output, `-outfmt` `%S`/`%L`/`%B`/`%K`/`%C`/`%N`, or `-tax_info` name fields when `taxdb.btd` is empty | Refused `[crash]` (`-outfmt "%a %T"`, non-lookup formats, and `-info` work). |
| `-range ""`, `-taxids abc`, or empty/blank/overflowing/non-numeric `-taxids` or `-taxidlist` id | Refused `[crash]` / `[undef]`. |
| `-mask_sequence_with` < `-1` | Refused `[crash]`. |
| `-ipg` or `-ipg_batch` on a database without PIG files | Refused `[undef]` (NCBI writes an OID it never set). |

Rare inputs: [blastdbcmd](refusals-edge-cases.md#blastdbcmd).

## blastdbcheck

Runs all `-help` options including `-cdd_delta` (`-xmlhelp` on CLI only).

| Option or input | What happens |
| :--- | :--- |
| `-stride 0` or negative `-stride` | Refused `[crash]` after the first OID passes. |
| `-random` or default 200-OID sample on a database whose alias leaves 0 OIDs | Refused `[crash]`. |
| Empty (0-byte) `.psq`/`.nsq` or CDD `.loo`/`.rps`/`.freq`/`.wcounts`/`.obsr`, file truncated past its last 4 KiB page, nucleotide index reading before mapping start (e.g. ambiguity offset 0), cut `.psd`/`.nsd` string ISAM, or non-index file under `-dir` | Refused `[crash]` / `[undef]` (same-page cuts and in-mapping ambiguity offsets match NCBI). |
| `-must_have_taxids` on a sequence whose first defline lacks a Seq-id | Refused `[crash]`. |
| Unknown error text at `-verbosity` `3` or `4` | Refused `[pending]`. |

## dustmasker

`dustmasker` runs all `-help` options (`-xmlhelp` on CLI only).

| Input | What happens |
| :--- | :--- |
| Title with undetectable text encoding, or DB defline containing bytes NCBI maps to `#` | Refused (for the encoding, NCBI stops with a string error). |
| DB sequence with a taxid in any `-outfmt` when `taxdb.btd` is empty | Refused `[crash]`. |
| Failed write of `seqloc_*`, or of `maskinfo_*` >= 8,191 bytes to `-out` or >= buffer size to stdout (4,096 on `/dev/full`, library, or Web; 4,097 for `maskinfo_asn1_text`) | Refused: NCBI's serial stream reports it, and a `maskinfo_*` object makes NCBI abort. A smaller `maskinfo_*` output reports its failed close, then exits `6` (NCBI exits `0`) or ends with the input's error; the other formats write nothing more, as NCBI's do, and end with exit `6` where NCBI's end with `0`. |
| Nucleotide FASTA record hitting the 4,294,967,293–4,294,967,295-base packing overflow of `makeblastdb` | Refused `[crash]` (records >= `2^32` wrap modulo `2^32`). |

Rare inputs: [dustmasker](refusals-edge-cases.md#dustmasker).

## windowmasker

Runs `-mk_counts` (with `-checkdup`), `-convert`, and `-ustat`, plus all `-help` options (`-xmlhelp` on CLI only; cross-mode options get NCBI's error; `-meta` with `-ustat` is a no-op).

| Option or input | What happens |
| :--- | :--- |
| `-mk_counts` without unambiguous units (all `N`, or `-unit` with no kept `-ids` sequence) | Refused `[undef]` (NCBI prints `0/0` as `-nan`). |
| `-mk_counts -infmt seqids` | Refused `[server]`. |
| `-mk_counts` or `-convert` of 1–3-letter units to `oascii`/`obinary` when `-smem` is a multiple of `65536` | Refused `[undef]` (units >= 4 letters give NCBI's error). |
| Counts `##pct:` line with library-dependent numbers (`inf`, `nan`, hex `0x10`, trailing letters `5x`, double overflow) under `-t_*_pct` or `-convert` | Refused `[undef]` (missing/non-numeric words read as `0`). |
| `ascii` counts file with units >= 17 letters | Refused `[undef]`. |
| Nucleotide FASTA record hitting `makeblastdb`'s 4,294,967,293–4,294,967,295-base packing overflow, or failed `maskinfo_*` write at `dustmasker`'s thresholds | Refused `[crash]`, as in `dustmasker`. A smaller `maskinfo_*` output reports its failed close, then exits `6` (NCBI exits `0`) or ends with the error that follows (a counts file or an input that does not open, a record that fails). |

Rare inputs: [windowmasker](refusals-edge-cases.md#windowmasker).

## segmasker

`segmasker` runs all `-help` options (`-xmlhelp` on CLI only).

| Input | What happens |
| :--- | :--- |
| All `dustmasker` refusals (titles, DB sequences/deflines, empty `taxdb.btd`, serial writer, failed `seqloc_*` or `maskinfo_*` writes at `dustmasker` thresholds) | Refused, as in `dustmasker`; a smaller `maskinfo_*` output reports its failed close, then exits `6` (NCBI exits `0`) or ends with the input's error, as in `dustmasker`; a FASTA record of 4,294,967,295 letters gives NCBI's error. |
| Protein database with residue bytes > `127` | Refused `[undef]`. |

Rare inputs: [segmasker](refusals-edge-cases.md#segmasker).

## convert2blastmask

`convert2blastmask` runs all `-help` options (`-xmlhelp` on CLI only).

| Input | What happens |
| :--- | :--- |
| `Blast-db-mask-info` that LOSAT's serial writer cannot write identically, failed `maskinfo_*` write at `dustmasker` thresholds (as in `dustmasker`, a smaller `maskinfo_*` output reports its failed close; it and `interval`, which writes nothing more, then end with exit `6` (NCBI's end with `0`) or with the input's error), or `makeblastdb`'s 4,294,967,293–4,294,967,295-base FASTA packing overflow | Refused `[crash]` / `[pending]`. |

Rare inputs: [convert2blastmask](refusals-edge-cases.md#convert2blastmask).

## blast_formatter

Runs all `-help` options (`-xmlhelp` on CLI only) and writes `-outfmt` `0`–`16`, `18` and `20` from ASN.1 text, binary or XML archives of every search program (`-html` and any tabular field list included), and SAM (`17`, any tag list) from `blastn` archives, the one program NCBI writes it for. An empty `-rid`, the archive's other errors (a PHI-BLAST archive is NCBI's engine error in `8`, `9`, `12`), `-outfmt` errors and failed output writes match NCBI. Without `BL2SEQ_LEGACY`, `-subject` sequences are validated upfront across all formats; with `BL2SEQ_LEGACY`, upfront validation is skipped, `6`, `8`, `9`, `10`, `11`, `12`, `20` are otherwise unchanged, and `-outfmt 7` of a `-subject` archive names each query's subject (`# Subject:`), in NCBI as in LOSAT.

| Input | What happens |
| :--- | :--- |
<<<<<<< HEAD
| The tabular output formats (`6`, `7`, `10` and `20`) of an archive of queries given as locations with a Seq-id other than a local or SRA one (`gnl|SRA|...`) that neither the database nor the `-subject` sequences hold (NCBI BLAST+ asks NCBI's servers for them; for a local or SRA Seq-id in `6`, `10` and `20` LOSAT writes their rows without the query's sequence, apart from the undefined cases below) or whose database sequences have a definition line that NCBI BLAST+ repairs (or taxids, where the taxonomy database is damaged so that NCBI BLAST+ stops at their lookup), whose Seq-aligns name a sequence that NCBI BLAST+'s scope may find otherwise (a subject that the database holds under a header with a UTF8String), whose `qseqid` or `sseqid`, or the `sallseqid` of a subject that is not a database sequence, would show a GenBank, EMBL or DDBJ id that the run also meets under another of these three types with the same accession prefix, digit count (leading zeros past six digits count to the prefix) and version, where LOSAT cannot show that NCBI BLAST+ meets an id of the shown type first (NCBI BLAST+ prints the type of the first one it meets), or whose Seq-aligns or Bioseqs take a form that BLAST+ does not write and whose result NCBI BLAST+ does not decide (each named in the message, such as a subject Bioseq with a BioSource while taxonomy fields are asked for) | Refused, with the case named. |
| The pairwise and query-anchored output formats (`0` to `4`) of an archive of queries given as locations with a Seq-id other than a local or SRA one that neither the database nor the `-subject` sequences hold (NCBI BLAST+ asks NCBI's servers for them), of `-subject` sequences with `BL2SEQ_LEGACY` set (NCBI BLAST+ writes the legacy bl2seq report, which LOSAT's search programs refuse too), or whose Seq-aligns take a form that NCBI's search programs do not write (such as a Dense-seg whose strands BLAST does not write, or subjects in a row that LOSAT's report would show in other hits than NCBI BLAST+), or where one subject sequence that the database or the `-subject` sequences hold is in two hits of a query (ids of it that do not match, as NCBI's search programs write for subject records that NCBI BLAST+ takes for one sequence, ids that match with other hits between them, or a `-subject` sequence that the hit of another `-subject` sequence whose ids match shows, which counts as in that hit, and that a later hit shows too) in the query-anchored formats (`1` to `4`, whose rows NCBI BLAST+ makes per sequence, of all its hits together, where LOSAT's are per hit; the hits of a subject that no sequence holds make no rows and do not count) or under `-sorthits` or `-sorthsps` `1` to `4` (after which NCBI BLAST+ joins the hits whose ids match where they follow each other), or, in a query in which a subject that no sequence holds (a local or SRA Seq-id that neither the database nor the `-subject` sequences hold) is in two hits, where the sort of `-sorthits` or `-sorthsps` `1` to `4` puts next to each other two hits whose subject ids match (those two or others; NCBI BLAST+ joins them in one hit), or whose query or `-subject` Bioseq declares 4294967295 letters, or a Seq-align whose Seq-ids do not read past the Seq-aligns that the description table reads (NCBI BLAST+ stops at it in its alignment display; one that the description table reads ends the report there, after the query's `Query=` lines, as NCBI BLAST+ does, or with the error that the table meets first in the values it has read of the subjects before it, where a form that LOSAT does not read there is refused by its name), or a discontinuous Seq-align (Disc-seg) that the description table does not read: past the Seq-aligns that it reads, in an archive of a blastn search with reward 0 and penalty 0 (matrix-only scoring, which has no description table), in a query whose first Seq-align is of `type global` (with `-sorthits` or `-sorthsps` above 0, any of its Seq-aligns), or among a subject's Seq-aligns whose first carries a `seq_hspnum` score other than 0, from which the table takes its values (NCBI BLAST+ shows it in its alignment display; one that the description table reads ends the report after the query's `Query=` lines with NCBI BLAST+'s error, as NCBI BLAST+ does, or with the error that the table meets first in the values it reads before, those of the runs before the Disc-seg's and of the Disc-seg's run (the table reads a run once it has read the Seq-ids of the next run's first Seq-align), where a form that LOSAT does not read there is refused by its name), with `-sorthits` or `-sorthsps` above 0 when its query has more subjects than `-num_descriptions` (the sort's order decides whether the description table reads it; with no more subjects, the report ends there as NCBI BLAST+'s does) or among Seq-aligns whose scores, ranges or other segments do not read (the sort's order decides which of them NCBI BLAST+ reads first) or where a Seq-align that the sort may put first in the description table's run of the Disc-seg's subject (of its hit with `-sorthsps` alone, of all the subject's hits with `-sorthits`) carries a `seq_hspnum` score other than 0, or, with `-sorthits` or `-sorthsps` above 0, a Seq-align whose `seq_` scores do not read where NCBI BLAST+ reads them in a query with the description table (the table reads those of the Seq-align that the sort puts first in each subject that the table shows, and `-sorthits 3` those of the first Seq-align of each two subjects that it compares, as they are then; where NCBI BLAST+ reads none of them, LOSAT writes its report), and the query-anchored formats (`1` to `4`) of a query Bioseq among its own subjects whose merge leaves out the subject's rows, on which NCBI BLAST+ aborts (not in tblastx archives: NCBI's tblastx merge keeps them), of a blastx or tblastn archive whose one Seq-id names both a nucleotide and a protein sequence among the `-subject` sequences, which no NCBI BLAST+ search writes, or of a Seq-align whose query id names a query sequence of the other molecule than its subjects where NCBI BLAST+ cannot merge the query's alignments (it crashes, stops with an error or does not end there) | Refused, with the case named. Of a Std-seg Seq-align that NCBI BLAST+ cannot convert to a Dense-seg or whose ranges it cannot read, with or without a sort, LOSAT writes NCBI BLAST+'s report up to the Seq-align that its sort, its description table or its alignment display reads first, then its error, as NCBI BLAST+ does (the description table's own reads first: those of the subjects before it and its subject's scores), and NCBI BLAST+'s whole report where none of them reads it (past `-num_alignments`). |
| The query-anchored output formats (`1` to `4`) of a `blastx`, `rpstblastn`, `tblastn` or `tblastx` archive whose Seq-align names as its query another sequence than its block's query (another query or a subject; only an edited archive has one: NCBI BLAST+'s searches write the block's own query Seq-id, and NCBI BLAST+'s merge gives each Seq-id a row of its own) | Refused, with the case named (`a blastx, rpstblastn, tblastn or tblastx Seq-align in the query-anchored output formats whose query Seq-id names another sequence than its block's query`). |
| `-sorthits` with an archive whose subject row the description table takes from a Seq-align's `seq_` scores (its first Seq-align after the sort carries a `seq_hspnum` score other than 0) and whose `seq_percent_coverage` has more than 4 characters (such as `10000` or `-1000`), or whose `seq_percent_identity` NCBI BLAST+ shows in more than 9 characters (`-100000000.5` or less) or cannot convert to a whole number (`2147483647.5` or more, or not a number) | Refused. NCBI BLAST+ pads that row of the description table with spaces without end and never finishes the report. LOSAT writes what NCBI writes before the table, then stops. |
| The structured XML and JSON output formats (`5`, `13`, `14`, `15` and `16`) of an archive of queries given as locations with a Seq-id other than a local or SRA one that neither the database nor the `-subject` sequences hold (NCBI BLAST+ asks NCBI's servers for them; for a local or SRA Seq-id LOSAT writes the query's hits without its sequence, as NCBI BLAST+ does), or whose Seq-aligns take a form that NCBI's search programs do not write, or with a Std-seg interval in the query's row that starts past 2,147,483,647 (2^31 - 1), as NCBI BLAST+'s ungapped `blastx` can write, or with a query Bioseq whose best Seq-id is no query's first Seq-id (NCBI BLAST+ finds no query for that result: it crashes, or with a database stops with an error or writes the other results only) | Refused, with the case named. Where an interval of the query's row starts past 2^31 - 1, NCBI BLAST+ stops with an error of its own on the segment lengths (exit status 0 with no hits at `5`, `15` and `16`, exit status 255 at `13` and `14`) and LOSAT refuses the archive (exit status 1); the other output formats of that archive come as in NCBI. An interval of a subject's row that starts there is a subject of 2^31 letters or more, shown with its true positions (see [Differences from NCBI BLAST+](differences.md)). |
| A `Std-seg` alignment row that holds both a reversed interval (`to` below `from`) and a position of 2^32 or more | Refused, with the case named. NCBI BLAST+ does not read positions past 2^32 - 1, and a reversed interval in a row whose positions fit 32 bits ends at NCBI's wrapped 32-bit stop (`to + 1` in the tabular formats, empty row in `-outfmt 5`). |
| The SAM output format (`17`) of an archive of queries given as locations with a Seq-id that neither the database nor the `-subject` sequences hold (NCBI BLAST+ asks NCBI's servers for one other than a local or SRA Seq-id, and for a local or SRA one follows a null pointer where the query's result has alignments), whose Seq-aligns take a form that NCBI's search programs do not write (Std-seg or discontinuous Seq-aligns, a result set of Dense-diag and other Seq-aligns, one query under two ids, a query id that names another query's sequence (of queries given as locations), several query Bioseqs or none, a subject under two ids with the subjects as the references (`SR`)), with a Bioseq declaring 4294967295 letters, or with a Seq-align whose ids or segments NCBI BLAST+'s SAM formatter does not read (such as a Dense-seg without its subject id, where NCBI BLAST+ ends with a report of memory addresses) | Refused, with the case named. Records of one start without the scores that order them, and letters that NCBI BLAST+ reads with an exception, end the output as NCBI's does: the records before, then NCBI's error. |
| The organism report (`18`) of an archive of queries given as locations with a Seq-id that neither the database nor the `-subject` sequences hold (NCBI BLAST+ asks NCBI's servers for one other than a local or SRA Seq-id and follows a null pointer for a local or SRA one), or whose Seq-aligns take a form that NCBI's search programs do not write (such as discontinuous Seq-aligns, or one subject under ids that do not match) | Refused, with the case named. |
| A `-subject` Bioseq of the archive, or a query Bioseq, whose title LOSAT's makeblastdb would not make either (it refuses that Bioseq as an ASN.1 input object of its own, or ends there with an error), or whose title NCBI makes with the features of a Seq-table in its annotations (LOSAT does not read those features yet), where the report uses that title: the pairwise, query-anchored and structured formats for each subject that they show (a description line or alignment heading within `-num_descriptions` and `-num_alignments`, or every hit under a sort or of a psiblast archive; a hit of the XML and JSON formats), the tabular formats where they print `sseqid`, `sgi`, `sacc` or `saccver` (the default fields include `saccver`) of a subject whose Seq-ids, as those fields read them (a local id without `-parse_deflines` reads as the first word of the title descriptor), include a `Subject_` local id or a `gnl|BL_ORD_ID` id (the `sall` fields read no title), and the organism report for a protein | Refused, with the case named. The titles of every other such Bioseq are NCBI BLAST+'s titles of the whole Bioseq, made as makeblastdb makes them (with its features, its BioSource, an `AutodefOptions` title and the gaps of a delta); its own BioSource is read as NCBI BLAST+ reads it, and the organism report reads no taxid from it. |
| A `-subject` sequence (`BL2SEQ_LEGACY` unset) in a form whose letters LOSAT does not read as NCBI BLAST+ does when it sets up the subject sequences: packed letters (`ncbi2na`, `ncbi4na`) that end inside their last byte before the length the sequence declares (NCBI BLAST+ reads past the data), segments of other sequences, segments that pass 4,294,967,294 letters | Refused, with the case named, in every output format. Its other errors (letters short of the declared length, a length of 4294967295, a residue outside NCBIstdaa's 28 codes, a Seq-data coding that does not convert) come as in NCBI (NCBI's engine error), and a sequence of 0 letters gets NCBI's warning. NCBI's own programs do not write such archives. |
| A database named in the archive that cannot be opened here as NCBI opens it (with the archive's taxid list) | Refused. NCBI BLAST+ then asks NCBI's servers for its sequences. |
| A Seq-id of the archive (a subject of its alignments, or a query id of a row) that the archive's database, opened here, does not hold | Refused, with the Seq-id named. NCBI BLAST+ then asks NCBI's servers for its sequence. A subject with a local or SRA Seq-id (`gnl|SRA|...`) that neither the request nor the database holds is written as NCBI BLAST+ writes it (its "no longer exists in database ... alignment skipped" report), with NCBI BLAST+'s warning "Error pre-fetching sequence data" on standard error where it writes one, except at the tabular fields of the next row and for the `-show_gis` GI of its description line at `-outfmt` 0 to 4 (see the "no defined result" row). |
| The tabular output formats (`6`, `7`, `10` and `20`) of an archive with a row of a local or SRA subject Seq-id that neither the request nor the database holds, at a field of that row where NCBI BLAST+ has no result: `sacc` and `saccver` (the default fields of `6`, `7` and `10` contain `saccver`), `sframe` and `frames` of a `tblastn` or `tblastx` row on the subject's minus strand whose other fields read the alignment (also in a file whose first archive is of another program), and `staxid` in the first row of a query | Refused at that field, after the bytes before it. NCBI BLAST+ follows a null pointer there (an exception with a stack trace that differs from run to run), or prints an uninitialised number for `staxid`. The other fields of such a row are written as NCBI BLAST+ writes them, also its error (exit status 255) where the row reads the subject's letters; which fields read them is the rule of the program of the file's first archive, for the rows of every archive in the file (in a `blastn` file, `nident`, `mismatch` and `pident` read none, also in the rows of a later `tblastn` archive). |
| The tabular output formats (`6`, `7`, `10` and `20`) of an archive with more than one object, where an id of a later object may be held by another sequence of the database than the one an earlier object's load left for it, once the run has loaded 1000 sequences of that database | Refused, with the case named. NCBI BLAST+ keeps the earlier objects' loads for the whole run and its map of ids drops the least recently used past 1000 of them, so the sequence it gives for the id depends on loads that LOSAT does not follow past that point. Below that point the rows are NCBI's. |
| A database named in the archive with a nucleotide index whose ambiguity data hold fewer entries than their count while every entry lies inside the sequence, where a report that reads the letters (the tabular formats and the pairwise report) reads the 65,536-base parts up to an alignment's last base and the last part ends after the last stored entry | Refused (exit status 1). NCBI BLAST+ reads past the entries it stored. Where every part ends before the last stored entry, the sequence is reported as NCBI BLAST+ reads it. |
| An archive on which NCBI BLAST+ has no defined result: a query or subject sequence without an id, a request without a query or subject, an element stated as `NULL` in a list, values that make NCBI's code abort, a query location of a local id that neither the database nor the subjects hold (in `-outfmt 7` and `11`, and in `6`, `10` and `20` for the field `qcovs` (and `qcovus` of a BLASTN search) and for the query frame of a translated alignment on the query's minus strand), and in `-outfmt 11` a `FilterString` number that NCBI's `sscanf` does not read (such as `abc` in `D abc 64 1`) when no later option of the archive sets that value again, and `-show_gis` at `-outfmt` 0 to 4 where the description table prints the line of a local or SRA subject Seq-id that neither the request nor the database holds (its GI) | Refused. NCBI reads memory the archive does not decide, follows a null pointer or aborts; for the `FilterString` number, it writes the value of a variable it never set. NCBI's own programs do not write such archives. |
| An archive in a form that LOSAT does not read | Refused, with the form named. |
| A stored message of severity Fatal in the archive | Refused. NCBI BLAST+ posts it with a stack trace of its own binary and stops with exit status 255. |
| `PRE_FETCH_SEQS_LIMIT=2147483647` with `-outfmt` `0` to `5`, `8`, `9`, `12` or `13` to `16` | Refused. NCBI BLAST+ then loads every subject sequence ahead, from NCBI's servers where the database lacks one. |
| An archive of the mapper | Refused. NCBI's programs write none. |
| A value in an archive that LOSAT does not yet write in `-outfmt` `11` (request or results) or `12` (results): a UTF8String, a NULL value or an OCTET STRING | Refused, with the value and the format named. |
| `-outfmt 11` of an archive whose queries are a list of sequence locations (`seq-loc-list`) when the id of a location is not in the local database or the subjects | Refused. NCBI BLAST+ then asks NCBI's servers for its sequence. Locations that the database or the subjects hold are written as NCBI BLAST+ writes them. |
| The archive output formats (`-outfmt 11` in ASN.1 text, binary or XML) of an archive of queries given as locations whose database sequences have a definition line that NCBI BLAST+ repairs (or taxids, where the taxonomy database is damaged so that NCBI BLAST+ stops at their lookup or reads past its file), or whose database sequence NCBI BLAST+'s scope may find otherwise | Refused, with the case named. |
| `-rid` | Refused. It names the results of a search that NCBI's servers ran, as `-remote` does for the search programs. |

An empty `-rid`, the archive's other errors (an archive of PHI-BLAST is NCBI's engine error in `-outfmt` `8`, `9` and `12`), the errors of `-outfmt` and a failed write of the output come as in NCBI. Without `BL2SEQ_LEGACY`, NCBI BLAST+ reads every `-subject` sequence when it sets up the formatter, in every output format, and LOSAT checks them there too; with it, neither does, and otherwise `BL2SEQ_LEGACY` changes nothing in `-outfmt` `6`, `8`, `9`, `10`, `11`, `12` and `20`; in `-outfmt` `7` of a `-subject` archive it names each query's subject (`# Subject:`), in NCBI as in LOSAT.
=======
| The tabular output formats (`6`, `7`, `10`, `20`) on location queries with non-local/non-SRA (`gnl\|SRA\|...`) Seq-ids absent from DB/`-subject` (`[server]`; local/SRA in `6`/`10`/`20` write sequence-free rows), repaired DB deflines or damaged-taxdb lookups, UTF8String-header scope ambiguity, order-dependent GenBank/EMBL/DDBJ id-type collisions (same prefix, digit count where leading zeros past 6 digits count toward the prefix, and version) in `qseqid`/`sseqid`/non-DB `sallseqid`, non-BLAST+ Seq-align/Bioseq forms (e.g. subject `BioSource` when taxonomy fields are requested), missing local/SRA subject rows at `sacc`, `saccver` (the default fields of `6`, `7`, `10` hold `saccver`), `sframe`/`frames` of a minus-strand `tblastn`/`tblastx` row whose other fields read the alignment, or `staxid` in a query's first row (refused after prior bytes; rows reading missing letters exit `255`, where the file's first archive sets letter-read rules — in a `blastn`-first file, `nident`, `mismatch`, `pident` read none even in later `tblastn` archives), or archives of several objects where, once the run has loaded 1,000 sequences of the database, an id of a later object may be held by another sequence than the one an earlier object's load left for it (below that point the rows are NCBI's) | Refused `[server]` / `[undef]` / `[pending]`, naming the case. |
| The pairwise and query-anchored output formats (`0` to `4`, `-html` included) on absent non-local/non-SRA location queries (`[server]`), `BL2SEQ_LEGACY` `-subject` archives, non-BLAST+ Seq-aligns, duplicate DB/`-subject` hits in `1`–`4` or under `-sorthits`/`-sorthsps` `1`–`4` (or adjacent matching unheld local/SRA hits after sort), `4294967295`-letter Bioseqs, unreadable post-table Seq-align ids or Disc-seg alignments (`blastn` `reward 0`/`penalty 0`, `type global`, non-zero `seq_hspnum`, or sort-dependent > `-num_descriptions` / unreadable-peer cases; table-read ones stop after `Query=` lines), unreadable sorted `seq_` scores (including `-sorthits 3`), or in `1`–`4` dropped self-subject rows (non-`tblastx`), dual-molecule `-subject` Seq-ids (`blastx`/`tblastn`), unmergeable cross-molecule query ids, or `blastx`/`rpstblastn`/`tblastn`/`tblastx` Seq-aligns naming another block's query (message: `a blastx, rpstblastn, tblastn or tblastx Seq-align in the query-anchored output formats whose query Seq-id names another sequence than its block's query`) | Refused `[server]` / `[crash]` / `[pending]`, naming the case (an unconvertible or unreadable Std-seg Seq-align writes NCBI's report up to the Seq-align read first, then NCBI's error, and NCBI's whole report where none reads it, past `-num_alignments`). |
| `-sorthits` when a description row from `seq_` scores (`seq_hspnum` != 0) has `seq_percent_coverage` > 4 chars (`10000`, `-1000`) or `seq_percent_identity` > 9 chars (`<= -100000000.5`) or non-integer-convertible (`>= 2147483647.5`, NaN) | Refused `[crash]` after writing pre-table output. |
| The structured XML and JSON output formats (`5`, `13`, `14`, `15`, `16`) on absent non-local/non-SRA location queries (`[server]`; local/SRA ones write the hits without the query's sequence, as NCBI does), non-BLAST+ Seq-aligns, query `Std-seg` intervals starting > `2,147,483,647` (e.g. ungapped `blastx`; NCBI exits `0` empty in `5`/`15`/`16` and `255` in `13`/`14`, other formats match NCBI, and subject intervals >= `2^31` show true positions, [Differences](differences.md)), or query Bioseqs whose best Seq-id matches no query's first Seq-id | Refused `[server]` / `[crash]` / `[pending]`, naming the case. |
| `Std-seg` row combining a reversed interval (`to < from`) and a position >= `2^32` | Refused, naming the case (NCBI does not read positions past `2^32 - 1`; 32-bit reversed intervals end at NCBI's wrapped `to + 1` in tabular formats and an empty row in `-outfmt 5`). |
| The SAM output format (`17`) or organism report (`18`) on location queries absent from DB/`-subject` (`[server]`; a local/SRA one too, `[crash]`: NCBI follows a null pointer, in `17` where the query's result has alignments), non-BLAST+ Seq-aligns (in `17`: Std-seg, Disc-seg, mixed Dense-diag sets, multi-id or cross-query location ids, 0 or >= 2 query Bioseqs, `SR` multi-id subjects; in `18`: Disc-seg or non-matching subject ids), or (`17`) `4294967295`-letter Bioseqs or unreadable Dense-seg ids/segments | Refused `[server]` / `[crash]` / `[pending]`, naming the case (in `17`, same-start ties lacking sort scores and letter-read exceptions write prior records then NCBI's error). |
| Archive query or `-subject` Bioseq whose title `makeblastdb` refuses when read by `0`–`5` (within `-num_descriptions`/`-num_alignments`, or all hits under sort / `psiblast`), `13`–`16`, protein `18`, or tabular `sseqid`/`sgi`/`sacc`/`saccver` (the default fields hold `saccver`) on `Subject_` / `gnl\|BL_ORD_ID` ids (`sall*` reads no title; other Bioseqs use `makeblastdb` titles with features, `BioSource`, `AutodefOptions`, and delta gaps, and `18` reads no taxid from `BioSource`) | Refused, naming the case. |
| `-subject` sequence (`BL2SEQ_LEGACY` unset) whose letters LOSAT cannot match when NCBI sets up the subject sequences (byte-truncated `ncbi2na`/`ncbi4na`, external segments, segments > `4,294,967,294` letters) | Refused `[undef]` / `[pending]` in all formats (short letters, length `4294967295`, residue >= 28, or unconvertible coding give NCBI's engine error; 0 letters warns). |
| Archive database that cannot be opened here (with archive taxid list), or archive Seq-id that the opened database does not hold | Refused `[server]` (absent local/SRA subjects write NCBI's skipped-alignment report and `Error pre-fetching sequence data` warning, except in the undefined tabular/`-show_gis` cases). |
| Archive database with short in-bounds nucleotide ambiguity data read past its last stored entry by tabular or pairwise reports | Refused `[undef]` (exit `1`). |
| Archive on which NCBI BLAST+ has no defined result (id-less query/subject, missing query/subject, `NULL` list element, aborting values, unheld local query location in `7`/`11` or `6`/`10`/`20` `qcovs`, `blastn` `qcovus`, or translated minus frame, unparsed `FilterString` number like `D abc 64 1` in `11` unless reset later, `-show_gis` unheld local/SRA GI in `0`–`4`) | Refused `[crash]` / `[undef]`. |
| Archive in a form that LOSAT does not read; stored message of severity Fatal; or archive of the mapper | Refused (`[pending]` / `[crash]`); an unread form is named in the message. |
| `PRE_FETCH_SEQS_LIMIT=2147483647` with `-outfmt` `0`–`5`, `8`, `9`, `12`, `13`–`16` | Refused `[server]`. |
| Unwritable archive value (`UTF8String`, `NULL`, `OCTET STRING`) in `-outfmt` `11` (request or results) or `12` (results) | Refused `[pending]`, naming value and format. |
| `-outfmt 11` on `seq-loc-list` queries with an id absent from DB/subjects, or archive output formats (`11` in text, binary, XML) on location queries with repaired DB deflines, failing taxdb lookups, or ambiguous DB scope resolution | Refused `[server]` / `[undef]` / `[pending]`. Locations that the database or the subjects hold are written as NCBI writes them. |
| `-rid` | Refused `[server]`. |
>>>>>>> origin/dev

## makembindex

`makembindex` runs all `-help` options (`-xmlhelp` on CLI only).

| Input | What happens |
| :--- | :--- |
| `-legacy false` with `-stride` > `-ws_hint` - `-nmer` + 1 (`20` at defaults) or `-stride` >= `32768` | Refused `[crash]` / `[undef]` when reading the first volume sequence. |
| `dustmasker` DB/defline/taxdb refusals; empty-letter DB sequence; `-old_style_index true` sequence with all deflines hidden by `OID_MASK_TYPE` | Refused `[crash]` / `[pending]`. |
| `makeblastdb`'s 4,294,967,293–4,294,967,295-base FASTA packing overflow, `-old_style_index true` FASTA >= `4,294,914,101` letters (modulo `2^32`, including `>?` gaps), or index volume > 4 GiB packed (> ~16 Gbp, `-volsize` >= ~18,000) | Refused `[crash]` / `[undef]` (other records >= `2^32` wrap modulo `2^32`). |

## makeprofiledb

Runs all `-help` options for `-dbtype rps` and `-dbtype delta` (`-xmlhelp` on CLI only).

| Input | What happens |
| :--- | :--- |
| `-dbtype cobalt` | Refused `[pending]`. |
| `-dbtype delta` with `byRow TRUE`, `numRows < 28` and non-empty `weightedResFreqsPerPos`, empty `numIndeptObsr`, non-multiple-of-28 `weightedResFreqsPerPos` matching `numIndeptObsr` length at `28` per column (each summing within `0.0001` of `1.0`), out-of-range/NaN `Uint4` scaled values, or missing/unwritable `TMPDIR` | Refused `[crash]` / `[undef]`. |
| Query `iupacna` byte >= `0x80` in an even pair position before any final odd byte (`< 0x80`, final odd byte, and `mol na` molecule error match NCBI); truncated nucleotide buffers (`ncbi2na` < 1 byte/4 bases, `ncbi4na` < 1 byte/2 bases, `iupacna` >= 4 letters short of even length or >= 3 of odd); or frequency-ratios-only profile with `gap` `seq-data` (`ncbi8na` and nucleotide codings give NCBI conversion error, `ncbi8aa` uses its codes, `ncbipna`/`ncbipaa` give NCBI unknown exception) or non-28-code query residue (non-uppercase/`*`/`-` `ncbieaa`, non-letter `iupacaa`, `ncbistdaa` >= 28; length or unknown `-matrix` errors come first) | Refused `[crash]` / `[undef]`. A nucleotide query of enough bytes is built as NCBI builds it (with frequency ratios only, NCBI's conversion error). |
| `-max_smp_vol 0`; `-in` naming a directory; `byRow TRUE` with > 28 positions or scoreless `4,294,967,295`-letter query (`numColumns -1`); ratio * `10^9` overflowing 64 bits (`1e300`) or a frequency-ratio list shorter than the profile in a profile with frequency ratios only | Refused `[crash]` / `[undef]`. |
| A word score threshold (times the scale factor) that is not a number, or a `-scale` beyond 32-bit integers | Refused. |
| GI-only sequence between non-GI sequences in v5 `-index true` (refused with `makeblastdb`'s message; `-blastdb_version 4` runs); query without Seq-ids/descriptors (v5, or `-index false`; v4 `-index true` gives NCBI's message); `-index false` first binary defline lacking Seq-id; v5 `ASN1_BlastDefLine` `NULL` `Seq-id` on the first sequence without an active taxid map (`-taxid` and an empty `-taxid_map` give none; a non-empty `-taxid_map` or an `org` descriptor gives one) (posts `(802.5)` first; `-blastdb_version 4`, `-index false` when `NULL` is first id of line 1, or after a prior v5 sequence match NCBI, as do damaged binary deflines and replaced visible chars); `:OtherType` pointers in text/`-binary` inputs; v5 writer close cascading error (missing later input with empty `-out`, or deflineless query) | Refused `[crash]` / `[undef]`. |
| Existing output DB in or referencing a folder with `index.alx` | Refused (exit `1`, after removing output RPS files): `Error: the database error 'an existing database is in the way and LOSAT cannot list its files (<folder>/index.alx: the directory has a group alias file; LOSAT does not read group alias files); remove it before building <db>' is not supported by LOSAT's MAKEPROFILEDB` (appending ` (it is in a folder of BLASTDB or of the registry's [BLAST] BLASTDB: building under another name leaves it as it is)` when found outside the output directory). |

## blastdb_aliastool

Runs all `-help` options (`-xmlhelp` on CLI only), with no refusals of its own beyond the [alias-file refusals](#alias-files-and-database-arithmetic) above.

## cleanup-blastdb-volumes.py

Runs `-db`, `-dbtype`, `-dry-run`, `-verbose`, `-version`, and `-h`/`--help` as a port of NCBI BLAST+ 2.17.0's Python script (matching it under Python 3.13) (no C++ Toolkit flags `-logfile`, `-conffile`, `-dryrun`, `-xmlhelp`, `-version-full`). Where Python prints a traceback (status `1`, or `120` on final flush failure), LOSAT writes a concise `Error:` line with the same exit status (except in the last row):

| Input | What happens |
| :--- | :--- |
| Unreadable or non-UTF-8 `.pal`/`.nal` alias file | `Error: cannot read <path>: ...` or `Error: <path>: invalid UTF-8: ...` (exit `1`) after processing prior 8 KiB `DBLIST` chunks. |
| Invalid UTF-8 or `ConfigParser` error (syntax, missing header, duplicate section/option, interpolation) in `.ncbirc` / `ncbi.ini` | `Error: <path>: ...` (exit `1`). |
| Unremovable matched volume file (e.g. directory `db.02.pxx` or read-only folder); or inaccessible working directory when DB is not direct or in `BLASTDB` | `Error: cannot remove <path>: ...` or `Error: cannot determine current working directory: ...` (exit `1`). |
| Failed or partial stdout write (closed/non-blocking pipe, full disk, `ulimit -f` with `SIGXFSZ` ignored, closed terminal) | `Error: failed to write output: ...` (exit `1`) after matching removals, using Python 3.13 buffering (8 KiB or terminal line over `st_blksize`, line-buffered stderr); a failed final flush of standard output prints `Exception ignored on flushing sys.stdout:` (e.g. `BrokenPipeError: [Errno 32] Broken pipe`, `BlockingIOError: [Errno 11] write could not complete without blocking`), and a failed final flush of either stream exits `120`. |
| Directory attached to stdin, stdout, or stderr at startup | `Error: standard input is a directory` (or `standard output`; silent on stderr directory; exit `1`), including `-h` and `-version`, removing nothing. |
| Stderr `ulimit -f` fitting LOSAT's `Error:` line but not Python's longer traceback | Exits `1` where NCBI's failed stderr flush exits `120` (matches NCBI when stderr fails earlier or fits both). |

## Programs LOSAT does not provide

`blast_formatter_vdb`, `blast_vdb_cmd`, `blastn_vdb`, `tblastn_vdb`, `legacy_blast.pl`, `update_blastdb.pl` and `get_species_taxids.sh`.

## On the list for a later release

- `makeprofiledb -dbtype cobalt`.
- `blast_formatter`: archive values (`UTF8String`, `NULL`, `OCTET STRING`) in `-outfmt 11` (request or results) and `12` (results).
- `-import_search_strategy` in `psiblast`, `deltablast`, `rpsblast`, and `rpstblastn`, and binary or XML strategy files.

## Out of scope: they need NCBI's servers

- `-remote` and `-entrez_query`: all programs.
- `blast_formatter -rid` and `windowmasker -mk_counts -infmt seqids`.

## See also

- [Differences from NCBI BLAST+](differences.md)
- [Output formats](output-formats.md)
- [BLAST databases](databases.md)
