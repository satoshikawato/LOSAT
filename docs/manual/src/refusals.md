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
| `-parse_deflines` with two subjects sharing one id (versioned and unversioned accessions match; accessioned and bare names match) | Refused (NCBI BLAST+ 2.17.0 may show one record in the other's place, or stop with an error where the earlier record is shorter), except `-outfmt 11`, which matches NCBI: an unversioned accession maps to the highest prior version read (`gb\|X.2\|` for `gb\|X\|`), a bare name maps to the highest-versioned prior accessioned name (`emb\|B.2\|N` for `gb\|\|N`), and a later accessioned name maps to an earlier bare-name record. |
| `-subject` and `-parse_deflines` with two subjects NCBI treats as one sequence (same name under two types, e.g. `emb\|\|X` and `gb\|\|X`) when one has hits in a batch with `PRE_FETCH_SEQS_LIMIT` off/failing (and no earlier hits) while the other has hits in that or an earlier batch | Refused, naming both records, when a report shows one in the other's place, or when `psiblast`'s or `deltablast`'s PSSM for the next round (also with `-outfmt` `8`, `9`, `12`) takes the other's letters. `-outfmt` `0`–`4` with `-sorthits` `1`–`4` read the records in the sorted order: refused only when that order reads the found record first. Other formats (including `qseqid slen`), prefetched later batches, earlier-hit records, and `-outfmt 11` run as in NCBI, except `-outfmt 11` is refused when id order is undecided (cross-family versions like `gb\|X.1\|` and `tpg\|X.2\|` before `gb\|X\|`, or equal-version accessions before a bare name), in `psiblast`/`deltablast` at `PRE_FETCH_SEQS_LIMIT=2147483647` when prefetch changes the list, or when a subsequent saved PSSM (`-out_pssm`, `-out_ascii_pssm` via `-num_iterations` or `-save_pssm_after_last_round`) reads the substituted record's letters. |
| `-parse_deflines` with repeated query ids in one batch, or across batches with `-subject` or `-outfmt 5` | Searched as in NCBI (with or without `-export_search_strategy`, all formats, `run_batches`) across `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `rpsblast`, `rpstblastn`, `deltablast`, and `psiblast`: a repeat is read as its interval of the earlier query's letters, shown with that query's title and length, and counted into query batches by that length (lower-case masks stay its own). Intervals past the earlier query's end warn (`Sequence letters: cannot locate segment`) and skip that query (exit `0`), unless no query of the batch has a valid context (a repeat past the earlier query's end or with an empty interval, alongside any translated query below one codon: NCBI's setup error, exit `3`) or `blastn` DUST/WindowMasker hits a past-end query (stops batch, exit `3`); unknown `-matrix` (e.g. lowercase `blosum62`) in `-outfmt` `5`, `13`–`16` gives NCBI's error showing nothing of the repeat (`deltablast`: `LOSAT engine error: unsupported score matrix`, exit `3` in all formats). Refused `[crash]` / `[undef]`: `psiblast` with `-subject` or `-outfmt 5` when a repeat's interval passes the earlier query's end (even with `-export_search_strategy`; in-bounds repeats run); partial, two-query, name-with/without-accession, or (`blastn`) versioned/unversioned query-id matches whose result depends on scope resolution (always refused with `-export_search_strategy`; without it, refused except where NCBI's error does not depend on the repeat's letters, which ends with that error: the subjects fail setup, or the `-matrix` failure above). |
| `-subject` and `-parse_deflines` where a distinct subject matches a query id (exact, unversioned-to-versioned, a name for an id of that name of the same type, `pir`/`prf` accession-to-name, or empty-defline `lcl\|Subject_1` matching query `Subject_1`) | Written as in NCBI (showing the query's title, length, and letters) in `blastp`, `psiblast`, `deltablast`, `blastn`, and `tblastx` (except `-outfmt` `0`–`4`); `blastx` and `tblastn` write `-outfmt 11` for unmapped own/weak matches and formats unchanged by the match (all except `0`–`4` for display-id matches; `8`, `9`, `12`, `18` otherwise). Refused `[crash]` / `[pending]`: `blastx`/`tblastn` pairs NCBI maps as one sequence, other-molecule subjects in tabular/`5`/`13`–`16` (or `tblastn` where `-query_loc` skips the matched query), and `0`–`4`; `tblastx` `0`–`4`, or `5`/`13`–`16` when an alignment passes a shorter query's end (with `-db` too); `-outfmt 11` uncertain weak matches or own/weak matches in `psiblast` with `-in_msa`, `-in_pssm`, or `-phi_pattern` (`-subject_loc`, batch-1 multi-batch, and unreported `-query_loc` matches run, and `blast_formatter` formats them; display-id matches keep their own archive record, except in `psiblast -phi_pattern`); `psiblast -phi_pattern` own/weak matches in `0`–`4` (also with `-html`), `5`, `13`–`16`, and letter fields of tables (`sseq`, `btop`, `positive`, `ppos`, `pident`, `nident`, `mismatch`, and default `6`, `7`, and `10`) when an alignment of the matched record is reported (`18` and table fields that read none of its letters, such as `-outfmt "6 qseqid sseqid slen"`, `qstart`, `send`, `evalue`, `bitscore`, `stitle`, and `qseq`, are written), and display-id matches in `0`–`4` (also with `-html`) and `11`, even without a reported alignment; `-query_loc` own/weak matches with a reported alignment (`blastn`, `blastp`, `psiblast`, `deltablast`, `tblastx`, `tblastn`, `blastx`; `tblastn`/`blastx` also refuse `8`, `9`, `12`, `18` there) or display-id match to a skipped query in `0`–`4` (`blastn`, `blastp`, `deltablast`, `tblastx`, `tblastn`, `blastx`; tables write it); subject matching multiple queries. In a call of several formats, each format decides by itself (a format that can write the subject is written); a library or `pylosat` call fails as a whole, with the message the refused format gives alone, if any of its formats is refused; LOSAT Web fails only if the requested `-outfmt` (default `-outfmt 0`) is refused (unrequested `0`/`6`/`7` fail empty with a message). In rare database searches, a format that fails or is refused alone is still written and the call succeeds (so too for LOSAT Web's other outputs). |
| `-subject` and `-parse_deflines` across multiple query batches when the matched query above is after batch 1 (or any `run_batches` call after the first) | Refused at that batch (NCBI keeps the first lookup of an id for the whole run, so it shows the subject as itself where an earlier batch looked the id up, or stops with an error) after prior batch reports (`-outfmt 17` writes no SAM output); `run_batches` calls after the first refuse batch-1 matches too. |
| `blastx` and `tblastn` with `-subject` and `-parse_deflines` on an unmatched query/subject pair NCBI maps as one sequence upon alignment (e.g. query `ref\|NP_000001\|` vs subject `ref\|NP_000001.1\|`, `emb\|AB000005\|` vs `gb\|AB000005.1\|`) | Stops with NCBI's error (exit `255`) if aligned, after earlier batch reports with no output for that batch; unaligned pairs and non-colliding pairs (`tr\|\|NAMEA_HUMAN` vs `sp\|\|NAMEA_HUMAN`, query `sp\|P01001\|` vs subject `sp\|P01001.1\|`, `pdb\|1ABC\|A` vs `pdb\|1ABC\|`) run. |
| `-parse_deflines` with a query named `gnl\|BL_ORD_ID\|n`, or a query or subject whose Seq-id is a Geninfo import id (`gim\|n`) | Refused, for queries in every search program with `-parse_deflines` (the five above, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`) and for `-subject` records in the five, `psiblast`, and `deltablast` (with `-db`, NCBI reads such a query as the database's sequence `n`; NCBI cannot resolve `gim\|n`). A `-subject` record named `gnl\|BL_ORD_ID\|n` runs as in NCBI in the five, `psiblast`, and `deltablast`. |
| `-db` sequence with an id NCBI cannot report accurately | Refused, naming the sequence. |
| `-db` reported sequence whose stored title has bytes outside `' '` to `'~'` | Refused `[undef]` / `[pending]` for: `0`–`7`, `10`, `13`–`18`, `20` (and `8`, `9`, `12` at `PRE_FETCH_SEQS_LIMIT=2147483647`) when an earlier batch released > 10 sequences or shares a header-cache slot; `PRE_FETCH_SEQS_LIMIT` set to another value (`0`–`7`, `10`, `13`–`18`, `20`); parsed-id databases (except `8`, `9`, `11`, `12`); damaged-taxdb prefetch messages; `-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, `-taxids`, `-negative_taxids`, `-taxidlist`, `-negative_taxidlist`, alias volume lists, or volume OID masks; batches also posting NCBI's UTF8String warning. Otherwise writes NCBI's per-byte errors and output (at Seq-aligns, prefetch loads, defline-reading tabular rows, `0`–`4` descriptions/headings with or without `-html`, `5`/`13`–`16` hits, `18` alignments; `-outfmt 5` caches across the run, others per batch; unreadable headers emit prior title messages first). |
| `-db` reported sequence with parsed ids whose stored Seq-id has bytes outside `' '` to `'~'` | Refused (NCBI shows the byte as `#` and writes an error message each time it reads the definition line). |
| `-db` sequence with a taxid when `taxdb.btd` is empty (also `psiblast`, `rpsblast`, `rpstblastn`, and `deltablast -show_domain_hits` on `-rpsdb`) | Refused `[crash]` at the first batch looking up the taxid (preload, report, or empty-title fallback), after writing earlier batches (`-outfmt` `13`, `14` files; report header on batch 1). In `deltablast -show_domain_hits` with `-num_iterations` other than 1, LOSAT also writes the batch's domain reports that come before that lookup, except with `-outfmt` `13`–`16`, where it refuses before any report. |
| Alias file with `MEMB_BIT` > 32 on a sequence with membership bits | Refused `[undef]`. See [Alias files and database arithmetic](#alias-files-and-database-arithmetic). |
| `SEQ_ID_PREFER_ACCESSION_OVER_GI` or `SEQ_ID_AVOID_GI` on a database with parsed ids | Refused. |
| `-xmlhelp`, `-version`, `-version-full`, `-version-full-xml`, `-version-full-json` in the library API and `pylosat` | Refused. Supported on the CLI and in LOSAT Web. |
| `-dryrun` | Checks arguments and exits, refusing whatever a normal run refuses. |
| `-logfile` with `tblastx`, `rpsblast`, or `rpstblastn` in the WASI CLI build | Refused (the WASI command-line build cannot send its standard error to a file). |
| `-logfile` naming any input file read or checked by the run (`-query`, `-subject`, `.ncbirc` / `ncbi.ini`, `<program>.ini`, `-conffile`, `-in`, `-ustat`, `-in_pssm`, `-in_msa`, `-gilist`, `-negative_gilist`, `-ipglist`, `-negative_ipglist`, `-seqidlist`, `-negative_seqidlist`, `-taxidlist`, `-negative_taxidlist`, `-window_masker_db`, `-window_masker_taxid` counts, `-import_search_strategy`, `-mask_data`, `-taxid_map`, `-entry_batch`, `-ipg_batch`, `-ids`, `-exclude_ids`, `-i`, `windowmasker -fa_list true` entries, `makeprofiledb -in` list profiles in order up to the first at which reading or checking a profile ends the run (a missing file counts too; a profile that reads but cannot be added to the database, such as one with another matrix or other gap costs, does not end the list), `rpsbproc` data files; database lookup candidates up to the match — `.nal`/`.pal`, `.nin`/`.pin`, `index.alx`, `DBLIST` targets, search-path candidates — and opened alias/list/volume files for `-db`, `blastdbcmd` default `nr` or `-list` with `-list_outfmt` / `-remove_redundant_dbs`, `-filtering_db`, `deltablast` `-rpsdb` / `cdd_delta`, `blastdbcheck -dir`, strategy DBs, `blast_formatter -archive`, `blastdb_aliastool` `-dblist` / `-dblist_file` / `-db` list or `-oid_masks` (unwritable existing alias read from disk; non-Unix new alias in unwritable folder read as written) / converted `-gilist` / `-num_volumes`, `makeblastdb` (current-folder relative `-out`) and `makeprofiledb` (search-path relative `-out`) lookup files; index/header/sequence files, v4 `.Xsi`/`.Xsd`, `.Xni`/`.Xnd`, `.Xti`/`.Xtd` and v5 `.Xni`/`.Xnd` plus `TILIST` `.Xti`/`.Xtd` when paired and queried by `-entry`/`-entry_batch` (bare numbers try GI then string; volumes without requested id indexes open no header/sequence), lists (`-filtering_db` checks only its alias `GILIST`/`TILIST`/`SEQIDLIST` id indexes), or volume id types; v5 LMDB and `-seqidlist`/`-taxids`/`-taxidlist` (and negative) LMDB lookups, `-ipglist` IPG index, `-db` (not `-filtering_db` or `-rpsdb`) `-db_soft_mask`/`-db_hard_mask`/`-import_search_strategy` `MASKLIST`/`.nog`/column masks; `rpsblast`/`rpstblastn` RPS files (excluding `.freq` at `-comp_based_stats` off (`0`, `F`, `D`, ...) without `-import_search_strategy`) and `deltablast` RPS + `.wcounts`/`.obsr`; at `-outfmt` 13 or 14 without a file `-out` (which ends with NCBI's error before the search), a search does not check its databases' (`-db`, strategy DBs) header or sequence files (`.phr`/`.nhr`, `.psq`/`.nsq`), their id-index files that no id list asks for, the `.Xot` of its own `-taxids`/`-taxidlist`, the `.nog` of a database with GI masks (mask options check only the volumes' mask columns or the GI-mask files), `rpsblast`/`rpstblastn` RPS files (`.rps`, `.loo`, `.aux`, `.freq`), `-filtering_db` or an imported strategy's repeat database, or `deltablast` `-rpsdb` unless `-show_domain_hits` is given (then the domain database's opening files, not its header, sequence, RPS, `.wcounts` or `.obsr` files); sequential readers' files for `dustmasker`, `segmasker`, `windowmasker`, `makembindex`, `makeblastdb -input_type blastdb` (plus the column, GI-index and `MASKLIST` files for `makeblastdb` and `makembindex -db_mask`); mode-specific files for `blastdbcmd -info`/`-outfmt`/`-mask_sequence_with`, `blastdb_aliastool`, `blastdbcheck` (`-no_isam`, `-cdd_delta`), `blast_formatter`, and all non-RPS DB files for other tools; `-use_index true` / `-index_name` MegaBLAST index files (including `.shd`-listed mismatched-count volumes); imported strategy DB, nucleotide repeat/WindowMasker/`FilterString` files, and non-Web forced index; taxonomy files looked up along the search path, working directory first: `taxdb.bti` in each directory up to the first that holds one, for searches that load the subjects of a database (`-db`, strategy DBs; not BLASTN `-filtering_db`; `deltablast` `-rpsdb` only with `-show_domain_hits`; not `-outfmt` 13 or 14 without a file `-out`; `-outfmt` 8, 9, 11 and 12 load none, except `psiblast` and `deltablast` with `-num_iterations` other than 1 or with `-save_pssm_after_last_round` (not with `-phi_pattern`), `psiblast -phi_pattern` at `-outfmt 11`, and `PRE_FETCH_SEQS_LIMIT=2147483647` at 8, 9 and 12 (in `psiblast` also 11)) or whose `-subject` report looks every taxid up (`sscinames`, `scomnames`, `sblastnames`, `sskingdoms`, `-outfmt 18`), `blast_formatter` reports that read the definition lines of the archive's database (not `-outfmt` 8, 9, 11 or 12, nor 13 or 14 without a file `-out`, nor 17 of an archive that is not `blastn`'s) or that look every taxid of a `-subject` archive up, `dustmasker`, `segmasker`, `windowmasker` and `makembindex` with a database, `blastdbcheck` (`-db` or each `-dir` database), and `blastdbcmd` printing taxonomy names (`-tax_info`, FASTA or Bioseq output, `-outfmt` with `%L`, `%B`, `%K`, `%S`, `%C` or `%N`) of entries that a volume can yield; the `taxdb.btd` beside it where names are looked up (not for `sscinames`-like fields of a `-subject` report); and `taxonomy4blast.sqlite3` likewise where the run's own `-taxids`/`-taxidlist` (or negative forms) are expanded (with `-db`, or `blastdbcmd`; no `-no_taxid_expansion`); relative paths, symlinks, hard links, and missing inputs; stdin/pipe archives, lists, or strategies and options ignored by strategy import — list files without `-db`/`-subject`, `-filtering_db`, `-window_masker_db`, `-window_masker_taxid`, `-index_name` without `-use_index true`, `-in_pssm` — are not checked; nor are the profiles of a `makeprofiledb` run that ends before opening the first (`-dryrun`, `-dbtype cobalt`, or a `-taxid_map` file that fails to read; with `-dbtype rps`, `-max_smp_vol 1`, a `-max_smp_vol` giving no volume, or a `-scale` out of range); nor are files a run would read only after an error that stops it first: a search (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`) without `-export_search_strategy` or `-import_search_strategy` whose `-outfmt` NCBI cannot read (out of range, not a number, or a word right after the number that starts with `delim` and has no `=`), `blastn` with `-db`, `-taxids`/`-taxidlist` (or negative forms) and `-window_masker_taxid`, or a search in `blastn`, `blastp`, `blastx`, `tblastn` or `tblastx` with `-import_search_strategy` and an `-outfmt` that is unreadable as above, has a `delim=` that one of its fields uses as its own separator, or names a format the program does not take (`-outfmt` `17` outside `blastn`, `19` or `21`), reads only its configuration files (with `-import_search_strategy` also the strategy file and the query); `blastdbcmd` on a v4 database stopped by `gnl\|BL_ORD_ID\|0` in `-entry` or in a regular `-entry_batch` file (with `-get_dups`, only on a line naming no mask algorithm) reads no taxonomy, header or sequence file where no entry can come before that id (`-entry_batch` without `-get_dups`, or that id first), and no id-index file for the ids after it (a bare number after it still counts toward the string-index fallback of a bare number before it)) | Refused `[crash]` (exit status `1`) in all programs before opening or creating the log file, leaving inputs untouched. Where `-logfile` names an existing file that a search or `blastdbcmd` stopped as the first cell says does not read before stopping, it is not refused outside LOSAT Web (and, for `tblastx`, `rpsblast` and `rpstblastn`, outside the WASI command-line build): the run opens it to append, ends with NCBI's exit status, and writes NCBI's error into the file in `tblastx`, `rpsblast`, `rpstblastn` and `blastdbcmd` (after its bytes), or on the standard error in `blastn`, `blastp`, `blastx`, `tblastn`, `psiblast` and `deltablast` (leaving the file as it was). Where it names a profile that a `makeprofiledb` run does not open, it is not refused either, and the run empties the file first, as NCBI's does. |
| LOSAT Web `-logfile` naming an existing run-directory file or checked missing file (`blast_formatter -archive`), or `windowmasker`/`blast_formatter` `-out` naming an existing file or late-read missing input (`-mk_counts` `-in`, `-fa_list true`, `-infmt blastdb` candidates/lists, masking `-ustat`) | Refused (exit status `1`). The CLI appends, creates, or overwrites; LOSAT Web never modifies input run files. |
| `-remote`, `-entrez_query` | Refused `[server]`. |
| `-db_soft_mask` or `-db_hard_mask` on a volume with masks but without the algorithm, or with only the big-endian mask file | Refused. |
| `-db_soft_mask`, or `blastn` `-db_hard_mask`, on a database whose masks start past the end of a sequence, or end at a negative 32-bit position, so that NCBI would read outside the sequence (translated programs: outside the reading frame), or with a mask that ends before it starts and leaves a range past the piece it is searched in, in a sequence of more than `5,000,000` letters | Refused before any output; some `blastn` `-db_soft_mask` cases at a later query batch ([Refusals: edge cases](refusals-edge-cases.md)). |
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
| `-db` protein database with a sequence whose `.psq` letters hold a byte of `28` or more (not an NCBIstdaa residue; only a damaged database has one) | Refused `[crash]` / `[undef]` when the search reads the database, before scanning the block holding it (exit `1`: `Error: database sequence N holds a byte that is no NCBIstdaa residue at position P, which is not supported by LOSAT's BLASTP`, naming the first offending sequence OID in ordinal order and 1-based position; sequences skipped for non-positive 32-bit length, sequences left out by an alias file or ID list such as `-seqidlist` or `-taxidlist`, sequences past a negative-length stop in multi-thread DB-split scans, and runs with no searchable query are not read). |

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
| `-db` protein database with a sequence whose `.psq` letters hold a byte of `28` or more (not an NCBIstdaa residue; only a damaged database has one) | Refused `[crash]` / `[undef]` at the first searched query batch when reading the block holding it, before scanning that block, as in `blastp` (exit `1`, naming `LOSAT's BLASTX` and the first offending sequence OID in ordinal order; earlier batches with no valid reading frames report first). |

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
| `-outfmt` `13`–`16` with FASTA queries and `-db` when a query id (`lcl\|Query_N` or `-parse_deflines`) matches a DB sequence that cannot be written identically (unparsed defline, taxdb-generated or ungeneratable title, non-NCBIstdaa residue, name-only match like `gb\|\|AB12` for `pir\|AB12\|`), failed/unopened DB lookup, or UTF8String header read before warning `(803.10)` is posted; or when batch reports load a non-served DB sequence matching the query id (exact, case-only, or GenBank/EMBL/DDBJ equivalent — except when the DB lookup of a `-parse_deflines` query id gives a sequence whose ids hold that id, but none of whose definition lines does, so its load fails), in multi-query case-only/equivalent collisions not served by lookup, when a query shown as a DB sequence also hits the next query's id | Refused `[undef]` / `[pending]` (before search, or after search for batch-loaded conflicts). Exact single/first served matches (`gi\|888` behind `lcl\|888` and `pdb\|1ABC\|AB` for `pdb\|1ABC\|` excluded, as in NCBI), non-holding first lookup hits (`lcl\|AB000001` for `gb\|AB000001\|`), single-query case-only matches, and next-query substitutions on normal queries write NCBI's bytes; when the DB lookup of a `-parse_deflines` query id gives a sequence whose ids hold that id, but none of whose definition lines does, the run stops with NCBI's database error (exit `2`) if a batch's prefetch loads it without that query, or writes the report as in NCBI. `-outfmt` `17`, `19`, `21`, and `13`/`14` without `-out` give NCBI's errors. |
| `-outfmt` `13`–`16` with FASTA queries, `-db`, and `-parse_deflines` when the next distinct-id query matches the prior query in NCBI's scope (e.g. `gb\|AB000001.1\|` then `ref\|AB000001.1\|`, unversioned before versioned, or Swiss-Prot name/accession) | Refused before the search (NCBI shows the next query, its id, title and letters, for the earlier one). |
| Gapped X-drop overflow (including later rounds and `-in_pssm` Lambda), or infinite / `1.7976931348623157e308` `-evalue` with CBS | Refused, as in `blastp` (the `-evalue` values `[crash]`, the X-drop `[undef]`). |
| Infinite or `1.7976931348623157e308` `-evalue` with `-use_sw_tback -comp_based_stats 0` when SW redo drops all alignments of a kept match (e.g. NaN/`-inf` `-in_pssm` Lambda) | Refused `[crash]` after earlier queries/rounds (finite `-evalue` runs). |
| `-use_sw_tback` on a query/subject or round where NCBI hangs or crashes | Refused `[crash]` after earlier queries/rounds ([Rare and pathological inputs](refusals-edge-cases.md#psiblast)). |
| `-subject` set where all sequences are empty | Refused `[crash]` (`blastp` runs it). |
| `-window_size 0` with low `-threshold` in a PSSM search (round >= 2, `-in_pssm`, `-in_msa`, `deltablast` in every round, and `tblastn -in_pssm`) hitting a negative-length 1-hit alignment whose 11-aa window passes PSSM end | Refused `[crash]` at that search after prior reports (exit `1`). |
| `-outfmt` `1`–`4` with an `-in_pssm` query of molecule `other` at a round whose merge faults, corrupts, reads freed memory, or underflows segment length in NCBI | Refused `[crash]` / `[undef]` after the pre-section report. Rounds returning empty or raising `CAlnException` (exit `255`) match NCBI. |
| `-outfmt 11` with `-db` and a frequency-ratios-only `-in_pssm` lacking `params.rpsdbparams` (text, `ARCHIVE_FORMAT=xml`, `ARCHIVE_FORMAT=bin`) | Refused (NCBI stops with a C++ exception while it writes the request's PSSM), unless the strategy request throws first (exit `255`). `-subject`, `-outfmt 6`, and `-export_search_strategy` match NCBI. |
| `-out_pssm` or `-out_ascii_pssm` when `-in_pssm` strategy request throws, or when output files fail to open/write | Strategy throw: writes prolog, partial request, and NCBI error (exit `255`), no PSSM file is made and the refusals of these files do not apply. Unwritable `-out_pssm` (CLI, library, Web): NCBI's output, its serial-stream messages included; stops where NCBI stops, or if failing on close (e.g. short PSSM on `/dev/full`), finishes reports and exits `6` (`BLAST failed to write output`, where NCBI exits `0`) unless superseded by an error like a `NULL` PSSM element (exit `255`). Unwritable `-out_ascii_pssm`: finishes reports and exits `6` unless superseded by another error (NCBI exits `0`). |
| `-out_pssm` targeting a named pipe (other than stdout/stderr), block device, or dangling symlink | Refused before the search, after the report header (`-outfmt` `0` to `4`, `20`); NCBI's errors of the formatter and of the first query batch come first. |
| Library `run` / `run_collect` with formats requiring two searches (differing `-num_descriptions`/`-num_alignments`, psiblast's `5` and `13`–`16`, `18`, or `11` where it does not share another format's search, each mixed with others) alongside PSSM output files | Refused. Call once per format. In a call that shares one search, an unwritable PSSM file ends the call as described above; an archive (`11`) that left the shared search between rounds then holds only the beginning of its report. |
| `-db` with missing, unreadable, or empty (0-byte) `.psq` (also `deltablast`, and `tblastn -in_pssm` `.nsq`) | Empty file: refused `[crash]` when letters are read. Missing/unreadable: exit `2` with `LOSAT database error: Error: File (<path>) not found.` or `LOSAT database error: Database memory map file error - Cannot memory map file '<path>':...` (e.g. `Permission denied`) at `-num_threads 1`, where only a volume holding a searched sequence is opened (an empty DB: `LOSAT database error: OID not found`), and `LOSAT database error: Database memory map file error - Database memory map file error` at `-num_threads` > 1, an empty DB too (the scan reads the whole range up to a negative length; a volume it does not reach is never opened); `-phi_pattern` reports `LOSAT engine error: Database memory map file error` (exit `3`). |
| `-db` protein database with a sequence whose `.psq` letters hold a byte of `28` or more (not an NCBIstdaa residue; only a damaged database has one) | Refused `[crash]` / `[undef]` in round 1, when the search reads the block holding it and before scanning that block, with a FASTA query, `-in_pssm`, `-in_msa` or `-phi_pattern`, as in `blastp` (exit `1`, naming `LOSAT's PSIBLAST` and the first offending sequence OID in ordinal order; with `-in_pssm` or `-in_msa` and `-out_pssm`/`-out_ascii_pssm`, round 1 writes the input PSSM files first). |
| `-db` reported sequence with stored title byte outside `' '` to `'~'` | Refused in all formats (`8`, `9`, `11` included), unless the batch stops at an unreadable header (writes prior title messages and NCBI's error). |

Rare inputs: [psiblast](refusals-edge-cases.md#psiblast).

## deltablast

`deltablast` inherits `psiblast`'s refusals for shared options. `-remote` and `-entrez_query` are refused `[server]` as in all programs; `-import_search_strategy` is refused `[pending]`; `-matrix IDENTITY` gives NCBI's error.

| Option or value | What happens |
| :--- | :--- |
| `-outfmt` `13`–`16` with `-db` when a batch-ending query (the batch's trailing matching-Seq-id run, or under `-num_iterations 0` multi-query batches either the batch's first query or a trailing-run query) collides with a `-db` or (`-show_domain_hits`) `-rpsdb` sequence under `psiblast`'s `-outfmt` `13`–`16` rules | Refused `[undef]` / `[pending]` after the domain search (or after the search, where the batch's reports load a non-served `-db` sequence that holds the id, outside the failed-load case in `psiblast` above). Under `-show_domain_hits`, `-rpsdb` is checked before `-db`. Non-holding `-rpsdb` lookup hits whose sequence loads fall back to `-db`. Where the lookup of a `-parse_deflines` query id gives an `-rpsdb` sequence whose ids hold that id, but none of whose definition lines does, the load fails without asking `-db` and writes the query by its id, as in NCBI. Otherwise, where `-rpsdb`'s lookup gives a sequence that LOSAT does not serve, NCBI asks `-db` and LOSAT writes it as NCBI writes it: the query as the `-db` sequence where `-db` serves the id, or by its id, with the `-db` hit as the catch of its load with the `-rpsdb` sequence's length, where that load fails. There, LOSAT refuses at batch end (after the prolog and any earlier queries' reports) only when the batch's domain loads — domain sections' kept sequences, `-db` subjects whose ids `-rpsdb` kept, and sequences the batch's lookups loaded — hold another `-rpsdb` sequence (other than the one `-rpsdb`'s lookup gives) with that id or an equivalent one, or before round 1 in multi-batch runs. In single-batch runs, those domain loads are recorded and other unserved `-rpsdb` matches are checked at batch end (refused after the reports of queries before the holder's; multi-batch runs still refuse before round 1). Unserved `-db` matches are refused after the domain search, before round 1's reports (only the prolog is written). UTF8String headers before `(803.10)` (including v4 domain version checks) are refused. A main-DB hit whose id is in `-rpsdb` and matches a batch query is refused when `-rpsdb` may serve it (first lookup hit holding it, or unreadable lookup; where another `-rpsdb` sequence has the id, single-batch runs are refused only at batch end and only when the batch's domain loads hold that other sequence, else the hit is written; multi-batch runs are refused before round 1), except where `-rpsdb`'s load of that sequence fails and `-db`'s own load fails alike, where it is written as the catch of its load, including under `-num_iterations 0` (runs where `-db`'s load succeeds remain refused after earlier reports). Other `-rpsdb`-held main-DB hits are written as the domain database's sequence, as NCBI shows them. Formats `17`, `19`, `21`, and `13`/`14` without `-out` give NCBI's errors. |
| `-outfmt` `13`–`16` with `-db`, `-parse_deflines`, and a batch-ending query matching a query in the next distinct-id batch, or (`-num_iterations` != `1`, multi-query adjacent batches) a batch's first query matching the prior batch's first or trailing-run query | Refused before round 1, after the domain search (NCBI shows the later query for this one). |
| `-outfmt` `13`–`16` with `-db` and `-show_domain_hits` when a damaged taxdb writes messages or fails on `-rpsdb` (or on `-db` at `-num_iterations` != `1`), or when a domain sequence load fails in a report flushed by a later query or run end — except when a query read with `-parse_deflines` itself holds that sequence's id, when `-db`'s own load of that sequence fails alike (still refused where `-db`'s load succeeds), or when the report's domain section shows a hit for which `-rpsdb`'s lookup gives its own sequence that `-rpsdb` does not keep and `-db`'s load of that id fails, with no query in the report's scope holding the id and prefetch not loading it | Refused after the domain search (or at that failing report; without `-show_domain_hits`, or at 1 round when `-rpsdb` taxdb lookups write nothing, messages follow `psiblast`). The excepted failed-load cases write NCBI's catch of the load with the `-rpsdb` sequence's length (for the domain-section hit, the hit's id alone with that length); where another sequence holds the hit's id, see the next row. |
| `-show_domain_hits` with `-db`, any `-outfmt`: a hit of the domain section or of the `-db` report whose sequence cannot be loaded by its id or that neither database gives, or a domain section's hit that only `-db` gives | Refused where another sequence of `-rpsdb` (or, for most of these hits, of `-db`) holds the hit's id. Any hit is refused too where a `-db` sequence that a domain section's hit loads, or an `-rpsdb` sequence that any hit loads, holds its id and LOSAT would write the hit as another sequence, unless the hit certainly comes before the load, `-rpsdb` serves the hit and the loaded sequence is from `-db`, or both are domain section hits that `-rpsdb` serves. A domain section's hit that `-rpsdb` does not keep and `-db` cannot load is also refused in formats that NCBI does not finish (`-outfmt` `0`–`4`, the default `6`, `7`, `10` and `20`, tables with `sacc` or `saccver`). Conditions, and the formats that are written: [Rare and pathological inputs](refusals-edge-cases.md#shared-query-and-subject-ids--parse_deflines). |
| `-show_domain_hits` with `-db`, `-outfmt` `0`–`4` (also with `-html`) or `11` with `-num_iterations` != `1` (for its domain sections): a hit whose description line lists it by another of its sequence's ids | Refused (unless `-num_descriptions 0`) for a domain section's hit that `-db` serves where another sequence of `-rpsdb` or `-db` holds the listed id, for a `-db` hit that `-rpsdb` serves where another sequence of `-rpsdb` holds it, and for a `-db` hit that `-db` serves where a sequence of `-rpsdb` holds the listed id or another `-db` sequence also holds the hit's id and would be listed by an id that a sequence of `-rpsdb` holds (the same accession and version with and without a name count as one id). Otherwise the title of the listed id is written, as in NCBI BLAST+ except in the rare cases listed under **Another sequence with the same ID, not refused** in [Rare and pathological inputs](refusals-edge-cases.md#shared-query-and-subject-ids--parse_deflines). Full rule: **The title of a description line** on that page. |
| `-outfmt` `6`, `7`, `10`, or `20` with `-db` and `-show_domain_hits` requesting `slen` (with no field that names the subject or reads its title, taxonomy, or strand) on a `-db` hit that loads normally from `-db` while `-rpsdb`'s lookup of its id gives a sequence of another length (including a `-db` sequence without parsed ids, `gnl\|BL_ORD_ID\|N`, using `-rpsdb` sequence `N`), or on a domain section's own row whose subject is held by a `-db` record of another length: for a sequence that no earlier round of the query included, when the report's own prefetch fails, or when the report's own prefetch is off (such as `PRE_FETCH_SEQS_LIMIT=0`, or a limit below the report's number of hits) and either the row also has a field that reads the aligned letters (such as `qseq`, `sseq`, `pident`, `mismatch`, `positive`, `ppos`, `btop`, or `nident`) or it is a later round (`-num_iterations` 2 or more, including later rounds of `-num_iterations 0`); on a domain section's row in a run with `-num_iterations` other than 1 (2 or more, or 0), which NCBI writes before any prefetch whatever `PRE_FETCH_SEQS_LIMIT` says, when the row also has a field that reads the aligned letters; on a `-db` report's row in a one-round run where that report's own prefetch is off while the domain results' may have run (a limit below the `-db` report's number of hits but not below the domain results') when the domain results' prefetch fails, is not known to LOSAT, loaded the row's id for another `-db` sequence or as another id of a loaded one, or loaded any `-db` sequence where the row's id has no fixed handle (any accession-type id — GenBank, EMBL, DDBJ, RefSeq, Swiss-Prot, PIR, and the others — with neither accession nor name, or a `giim` id); or on a domain section's row in a one-round run where that section's own prefetch is off while the `-db` prefetch may have run (a limit below the section's number of hits but not below the `-db` report's) when the batch's `-db` prefetch (which NCBI runs before it) ran, failed, or is not known | Refused (LOSAT cannot tell which sequence NCBI holds). Otherwise writes the `-db` sequence's length when the report's own prefetch runs and succeeds (aligned-letter fields included; in a one-round run this includes a domain report whose own prefetch runs), in a later round for a sequence any earlier round of the query included (even when prefetch fails or is off, aligned-letter fields included), or in a one-round `-db` report with its own prefetch off when the domain results' prefetch loaded that `-db` sequence by the row's id, and writes the `-rpsdb` sequence's length in the first round with the report's own prefetch off when nothing else loaded the sequence (including a one-round `-db` report row whose id has no fixed handle when the domain results' prefetch loaded no `-db` sequence). In a domain report (`-show_domain_hits`) of a run with `-num_iterations` other than 1 (2 or more, or 0), which NCBI writes before any prefetch, rows read as with the prefetch off whatever `PRE_FETCH_SEQS_LIMIT` says: `slen` alone writes the `-rpsdb` sequence's length; a row that also reads the aligned letters is refused. Rows with a subject-naming, title, taxonomy, or strand field, and other output formats, write the `-db` sequence's length ([Rare and pathological inputs](refusals-edge-cases.md#databases-with-parsed-ids)). |
| `-use_sw_tback` where NCBI hangs or crashes | Refused `[crash]` after prior batches/rounds ([Rare and pathological inputs](refusals-edge-cases.md#deltablast)). |
| Multi-volume domain database (`-rpsdb`) | Refused `[pending]` at the domain search, after `-rpsdb` and `-domain_inclusion_ethresh` validation. This also holds for a batch that NCBI BLAST+'s PSSM engine would stop (for example one with a query without letters alongside a query with letters, where NCBI BLAST+ 2.17.0 exits `3`): LOSAT refuses the database there too, except where NCBI BLAST+'s domain search fails as it sets up the first volume's files (such as a first `.aux` file without a matrix name), in which case LOSAT writes NCBI's error for that batch. A first volume whose `.wcounts` file is missing or unreadable (NCBI BLAST+ reads it only after its domain search) is still refused. |
| Query without Karlin-Altschul parameters (e.g. all `X`) batched with other queries (1 round or `-num_iterations 0`, up to 10,000 letters) | Refused `[crash]` at that batch, including when a later query of the same batch has no letters (the query without Karlin-Altschul parameters is read before the empty query; NCBI BLAST+ 2.17.0 crashes there, exit `139`). A single-volume domain database whose `.aux` has no matrix name, or whose `.wcounts` or `.obsr` file is missing, unreadable, or has a bad magic number, gives NCBI's error instead (exit `3`). Alone or at >= 2 rounds, gives `LOSAT engine error: NULL alignments` (exit `3`). |
| `-save_pssm_after_last_round` at 1 round when the first batched query has no alignments | Refused `[crash]` after earlier PSSM files. |
| Damaged `.wcounts` or `.obsr` in `-rpsdb` (0-byte at open, truncated header/data/offsets/columns on hit, or zero-count `.wcounts` column aligned to non-`X`) | Refused `[crash]` / `[undef]`. Missing or unreadable files or bad magic numbers (including 1–3-byte files) give NCBI's errors. |
| `-db` protein database with a sequence whose `.psq` letters hold a byte of `28` or more (not an NCBIstdaa residue; only a damaged database has one) | Refused `[crash]` / `[undef]` in round 1 when the search reads the block holding it, after the `-rpsdb` domain search and PSSM build and before scanning that block, as in `blastp` (exit `1`, naming `LOSAT's DELTABLAST` and the first offending sequence OID in ordinal order). |
| `-rpsdb` profile whose `.aux` gives a `K` of `0` or negative, or an extreme `K` (about `1.5e308` or more, or `-1.5e308` or less) leaving a high-scoring domain hit without an E-value | Profiles with `K` of `0` or negative (including a last `K` that is not a number, read as `0`) are searched as in NCBI; where an extreme `K` leaves a domain hit without an E-value, stops with `LOSAT engine error: Evalue not found in Seq-align` (NCBI's error, exit `3`). |
| `-rpsdb` profile database refused by [`rpsblast`](#rpsblast) (empty or inconsistent `.rps`/`.loo`, inconsistent `.aux`, or a hit on a profile whose `.psq` consensus length differs from `.rps` columns or holds a byte of `28` or more when traceback reads out of bounds) | Refused `[crash]` / `[undef]`, as in `rpsblast` (naming `LOSAT's DELTABLAST`). |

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

Missing or unreadable `.aux`/`.loo`/`.rps`, bad magic numbers, and an `.aux` without a matrix name (empty, or its first word begins with a NUL byte) give NCBI's errors (exit `3`).

| Option or value | What happens |
| :--- | :--- |
| `-outfmt` `17`, `19`, `21`, or `13`/`14` without `-out`; `-subject` | NCBI's errors (`-subject`: `Unknown argument: "subject"`, exit `1`). |
| `-entrez_query`, `-remote`; `-import_search_strategy` | Refused (`[server]` for remote options; `[pending]` for strategy import). |
| `-sum_stats true` | Refused `[crash]` / `[undef]`. |
| `-outfmt` `0`–`4` when a hit profile has id `lcl\|Query_N` matching a batch query | Refused (NCBI takes the query for the profile: its title in the pairwise report, its letters in the identities). Formats `5` and `13`–`16` (query ids, title, length), `6`, `7`, `10`, `18`, `20` (query ids, `N/A` title/taxonomy, length, letters), and `8`, `9`, `11` and `12` (`LOSAT 0.2.0` as `11`'s `ident` where NCBI writes `2.17.0+`) match NCBI's bytes. |
| Query > 5,000,000 letters; volumes differing in matrix or gap costs | Refused. |
| `-db` listing a volume twice (`-db "x x"`) | Refused: the database layer refuses it in every program (NCBI's `rpsblast` searches the volume once). |
| Empty or inconsistent `.rps`/`.loo`, inconsistent `.aux` (broken header, or fewer `K` values than profiles: `K` values are read up to the first that is not a number or lies outside a double's range, such as `-1e400`, so a profile after it has none), or hit on a profile whose `.psq` consensus length differs from `.rps` columns or holds a byte of `28` or more when traceback reads out of bounds | Refused `[crash]` / `[undef]` (at that batch for out-of-bounds hits; in-bounds hits run; `.aux` profiles with `K` of `0` or negative — including a last `K` that is not a number, read as `0` — are searched as in NCBI, subject to the volume-merge refusal below and the [`-use_sw_tback` endless-redo refusal](refusals-edge-cases.md#rpsblast)). |
| Multi-volume profile database whose merge of a query's hits across volumes would compare a hit without an E-value (an extreme `.aux` `K` of about `1.5e308` or more, or `-1.5e308` or less, with a high-scoring hit) | Refused `[undef]` at that query batch after its searches of every volume (whose own errors come first) and after the reports of the query batches before it (exit `1`, naming `LOSAT's RPSBLAST`; NCBI compares an uninitialised value). Single-volume databases, and uncompared hits appended at the end of a merge, run as in NCBI. |
| `rpsblast` in the library API and Web engine | Refused. |
| Profile-database alias exclusions in [Alias files](#alias-files-and-database-arithmetic) | Refused `[crash]`. |
| `-db` reported profile with stored title byte outside `' '` to `'~'` | Refused in all formats (`8`, `9`, `11`, `12` included), unless stopping at an unreadable header. |

Rare inputs: [rpsblast](refusals-edge-cases.md#rpsblast).

## rpstblastn

Missing or unreadable `.aux`/`.loo`/`.rps` and an `.aux` without a matrix name (empty, or its first word begins with a NUL byte) give NCBI's errors (exit `3`); refusals occur at the same stage as `rpsblast` (even for frameless queries).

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
| Multi-volume profile database whose merge of a query's hits across volumes would compare a hit without an E-value (such as an extreme `.aux` `K` of about `1.5e308` or more, or `-1.5e308` or less, with a high-scoring hit under composition-based statistics) | Refused `[undef]` at that query batch after its searches of every volume (whose own errors come first) and after the reports of the query batches before it, as in `rpsblast` (exit `1`, naming `LOSAT's RPSTBLASTN`). With `-comp_based_stats 0`, `rpstblastn` uses its matrix's `K` as in NCBI; otherwise profiles with `K` of `0` or negative (including a last `K` that is not a number, read as `0`), single-volume databases, and uncompared hits appended at the end of a merge are searched as in NCBI (subject to the `-use_sw_tback` endless-redo refusal above). |
| `-comp_based_stats 0` hit on a profile with fewer `.psq` consensus letters than `.rps` columns when alignment starts at/past consensus end | Refused `[crash]` / `[undef]` for that query batch. |
| Query > ~15 Mbp (a translated frame > 5,000,000 residues, searched in chunks of up to 5,000,000 residues overlapping by 100) when two alignments merged across a chunk overlap have 0 total profile length or a density-scaled score outside 32-bit `Int4` | Refused `[undef]` when reached, naming the query frame (exit `1`). |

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
| Existing `-out` database in or referencing a folder with a group alias file (`index.alx`), or whose alias files name each other only through the database search path | Refused (exit `255`) after opening lines: `Error: an existing database is in the way and LOSAT cannot list its files (<folder>/index.alx: the directory has a group alias file; LOSAT does not read group alias files); remove it before building <db>` (for alias files that name each other: `(<alias file>: the alias files name each other through the database search path (NCBI BLAST+ does not end on them))`). |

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
| The tabular output formats (`6`, `7`, `10`, `20`) on location queries with non-local/non-SRA (`gnl\|SRA\|...`) Seq-ids absent from DB/`-subject` (`[server]`; local/SRA in `6`/`10`/`20` write sequence-free rows), repaired DB deflines or damaged-taxdb lookups, UTF8String-header scope ambiguity, order-dependent GenBank/EMBL/DDBJ id-type collisions (same prefix, digit count where leading zeros past 6 digits count toward the prefix, and version) in `qseqid`/`sseqid`/non-DB `sallseqid`, non-BLAST+ Seq-align/Bioseq forms (e.g. subject `BioSource` when taxonomy fields are requested), missing local/SRA subject rows at `sacc`, `saccver` (the default fields of `6`, `7`, `10` hold `saccver`), `sframe`/`frames` of a minus-strand `tblastn`/`tblastx` row whose other fields read the alignment, or `staxid` in a query's first row (refused after prior bytes; rows reading missing letters exit `255`, where the file's first archive sets letter-read rules — in a `blastn`-first file, `nident`, `mismatch`, `pident` read none even in later `tblastn` archives), or archives of several objects where, once the run has loaded 1,000 sequences of the database, an id of a later object may be held by another sequence than the one an earlier object's load left for it (below that point the rows are NCBI's) | Refused `[server]` / `[undef]` / `[pending]`, naming the case. |
| The pairwise and query-anchored output formats (`0` to `4`, `-html` included) on absent non-local/non-SRA location queries (`[server]`), `BL2SEQ_LEGACY` `-subject` archives, non-BLAST+ Seq-aligns, duplicate DB/`-subject` hits in `1`–`4` or under `-sorthits`/`-sorthsps` `1`–`4` (or adjacent matching unheld local/SRA hits after sort), `4294967295`-letter Bioseqs, unreadable post-table Seq-align ids or Disc-seg alignments (`blastn` `reward 0`/`penalty 0`, `type global`, non-zero `seq_hspnum`, or sort-dependent > `-num_descriptions` / unreadable-peer cases; table-read ones stop after `Query=` lines), unreadable sorted `seq_` scores (including `-sorthits 3`), or in `1`–`4` dropped self-subject rows (non-`tblastx`), dual-molecule `-subject` Seq-ids (`blastx`/`tblastn`), unmergeable cross-molecule query ids, or `blastx`/`rpstblastn`/`tblastn`/`tblastx` Seq-aligns naming another block's query (message: `a blastx, rpstblastn, tblastn or tblastx Seq-align in the query-anchored output formats whose query Seq-id names another sequence than its block's query`) | Refused `[server]` / `[crash]` / `[pending]`, naming the case (an unconvertible or unreadable Std-seg Seq-align writes NCBI's report up to the Seq-align read first, then NCBI's error, and NCBI's whole report where none reads it, past `-num_alignments`). |
| `-outfmt` `1`–`4` (with `-html` too) of a `psiblast` archive whose PSSM query is of molecule `other`, where NCBI cannot finish merging the query's alignments | Refused `[crash]` / `[undef]` (exit `1`) before writing anything of that archive's report (NCBI BLAST+ 2.17.0 crashes there, never ends, or has no defined result); when the file holds several archives, the reports of the earlier ones are written first. A section whose merge NCBI finishes with a defined result (an empty line), one whose merge ends in NCBI's `CAlnException` (exit `255`), and `-outfmt 0` are not refused and match NCBI. |
| `-sorthits` when a description row from `seq_` scores (`seq_hspnum` != 0) has `seq_percent_coverage` > 4 chars (`10000`, `-1000`) or `seq_percent_identity` wider than the Max ident column (> 9 chars, `<= -100000000.5`, unless a computed row widens the column) or non-integer-convertible (`>= 2147483647.5`, `<= -2147483649.5`, NaN) | Refused `[crash]` after writing pre-table output. |
| `-sorthits` when a computed description row's query (that of the archive) has length 0, so that its Query cover has no value | Refused `[crash]` after writing pre-table output. |
| `-sorthits` when a computed description row's identity (its best HSP's identities over its alignment length) plus 0.5 is non-integer-convertible (identities other than 0 over a length of 0, `>= 2147483647.5`, `<= -2147483649.5`) | Refused `[undef]` after writing pre-table output. |
| The structured XML and JSON output formats (`5`, `13`, `14`, `15`, `16`) on absent non-local/non-SRA location queries (`[server]`; local/SRA ones write the hits without the query's sequence, as NCBI does), non-BLAST+ Seq-aligns, query `Std-seg` intervals starting > `2,147,483,647` (e.g. ungapped `blastx`; NCBI exits `0` empty in `5`/`15`/`16` and `255` in `13`/`14`, other formats match NCBI, and subject intervals >= `2^31` show true positions, [Differences](differences.md)), or query Bioseqs whose best Seq-id matches no query's first Seq-id | Refused `[server]` / `[crash]` / `[pending]`, naming the case. |
| `Std-seg` row combining a reversed interval (`to < from`) and a position >= `2^32` | Refused, naming the case (NCBI does not read positions past `2^32 - 1`; 32-bit reversed intervals end at NCBI's wrapped `to + 1` in tabular formats and an empty row in `-outfmt 5`). |
| The SAM output format (`17`) or organism report (`18`) on location queries absent from DB/`-subject` (`[server]`; a local/SRA one too, `[crash]`: NCBI follows a null pointer, in `17` where the query's result has alignments), non-BLAST+ Seq-aligns (in `17`: Std-seg, Disc-seg, mixed Dense-diag sets, multi-id or cross-query location ids, 0 or >= 2 query Bioseqs, `SR` multi-id subjects; in `18`: Disc-seg or non-matching subject ids), or (`17`) `4294967295`-letter Bioseqs or unreadable Dense-seg ids/segments | Refused `[server]` / `[crash]` / `[pending]`, naming the case (in `17`, same-start ties lacking sort scores and letter-read exceptions write prior records then NCBI's error). |
| Archive query or `-subject` Bioseq whose title `makeblastdb` refuses, or whose annotations hold a Seq-table of features that NCBI's title may read (a record with no title of its own and a table of any features, or a protein whose title ends in its organism's name in brackets when the table holds CDS features (whatever protein they are for), or holds source features beside a CDS for that protein where either the table can name an organism (it has a column for the organism's name) or another source feature of the record names one; LOSAT does not read a table's rows yet), when read by `0`–`5` (within `-num_descriptions`/`-num_alignments`, or all hits under sort / `psiblast`), `13`–`16`, protein `18`, or tabular `sseqid`/`sgi`/`sacc`/`saccver` (the default fields hold `saccver`) on `Subject_` / `gnl\|BL_ORD_ID` ids (`sall*` reads no title; other Bioseqs use `makeblastdb` titles with features, `BioSource`, `AutodefOptions`, and delta gaps, and `18` reads no taxid from `BioSource`) | Refused, naming the case (a record with a Seq-table whose own title NCBI keeps is written with that title, and a protein whose title ends in its organism's name in brackets is written with its title as NCBI writes it when the table holds other features (such as protein features), source features without a CDS, source features beside a CDS for another protein, or source features that cannot name an organism beside the protein's CDS where no other source feature names one). |
| `-subject` sequence (`BL2SEQ_LEGACY` unset) whose letters LOSAT cannot match when NCBI sets up the subject sequences (byte-truncated `ncbi2na`/`ncbi4na`, external segments, segments > `4,294,967,294` letters) | Refused `[undef]` / `[pending]` in all formats (short letters, length `4294967295`, residue >= 28, or unconvertible coding give NCBI's engine error; 0 letters warns). |
| Archive database that cannot be opened here (with archive taxid list), or archive Seq-id that the opened database does not hold | Refused `[server]` (absent local/SRA subjects write NCBI's skipped-alignment report and `Error pre-fetching sequence data` warning, except in the undefined tabular/`-show_gis` cases). |
| Archive database with short in-bounds nucleotide ambiguity data read past its last stored entry by tabular or pairwise reports | Refused `[undef]` (exit `1`). |
| Archive on which NCBI BLAST+ has no defined result (id-less query/subject, missing query/subject, `NULL` list element, aborting values, unheld local query location in `7`/`11` or `6`/`10`/`20` `qcovs`, `blastn` `qcovus`, or translated minus frame, unparsed `FilterString` number like `D abc 64 1` in `11` unless reset later, `-show_gis` unheld local/SRA GI in `0`–`4`) | Refused `[crash]` / `[undef]`. |
| Archive in a form that LOSAT does not read; stored message of severity Fatal; or archive of the mapper | Refused (`[pending]` / `[crash]`); an unread form is named in the message. |
| `PRE_FETCH_SEQS_LIMIT=2147483647` with `-outfmt` `0`–`5`, `8`, `9`, `12`, `13`–`16` | Refused `[server]`. |
| Unwritable archive value (`UTF8String`, `NULL`, `OCTET STRING`) in `-outfmt` `11` (request or results) or `12` (results) | Refused `[pending]`, naming value and format. |
| `-outfmt 11` on `seq-loc-list` queries with an id absent from DB/subjects, or archive output formats (`11` in text, binary, XML) on location queries with repaired DB deflines, failing taxdb lookups, or ambiguous DB scope resolution | Refused `[server]` / `[undef]` / `[pending]`. Locations that the database or the subjects hold are written as NCBI writes them. |
| `-rid` | Refused `[server]`. |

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
| Existing output DB in or referencing a folder with `index.alx`, or whose alias files name each other only through the database search path | Refused (exit `1`, after removing output RPS files): `Error: the database error 'an existing database is in the way and LOSAT cannot list its files (<folder>/index.alx: the directory has a group alias file; LOSAT does not read group alias files); remove it before building <db>' is not supported by LOSAT's MAKEPROFILEDB` (for alias files that name each other: `(<alias file>: the alias files name each other through the database search path (NCBI BLAST+ does not end on them))`; appending ` (it is in a folder of BLASTDB or of the registry's [BLAST] BLASTDB: building under another name leaves it as it is)` when found outside the output directory). |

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
