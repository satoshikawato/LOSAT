<!-- description: Build version 4 or 5 BLAST databases with LOSAT makeblastdb from FASTA, ASN.1, or existing databases, covering -parse_seqids, -taxid_map, and -mask_data. -->

# makeblastdb

`losat makeblastdb` (`makeblastdb` with the NCBI names installed; see [Coming from NCBI BLAST+](../from-ncbi-blast.md)) builds BLAST databases from FASTA files, ASN.1 text or binary `Seq-entry`/`Bioseq-set` files (`-input_type asn1_txt` or `asn1_bin`), or existing BLAST databases (`-input_type blastdb`), writing NCBI `makeblastdb` 2.17.0 files (version `5` by default, `4` with `-blastdb_version 4`) readable by LOSAT and NCBI BLAST+.

## Synopsis

```bash
losat makeblastdb -in FASTA -dbtype nucl|prot [options]
```

## Common options

| Option | Default | Meaning |
| --- | --- | --- |
| `-in` | `-` | Input file(s) or database(s); `-` reads standard input, and space-separated names (`-in "a.faa b.faa"`) merge into one database. `.gz`, `.bz2` and `.zst` inputs stream through gzip, bzip2 and zstd, reading multi-stream `bgzip`, `pbzip2` and `pzstd` files to the end. |
| `-input_type` | `fasta` | `fasta`, `asn1_txt`, `asn1_bin` or `blastdb` ([Copying databases](#copying-databases)). |
| `-dbtype` | required | `nucl` or `prot`. |
| `-out` | `-in` name | Output database name (required with multiple inputs or `-input_type blastdb`, where `-out` must differ from `-in`). |
| `-title` | `-in` name | Database title, stored and shown by the search programs (defaults to a single `-input_type blastdb` database's title; required when copying multiple databases). |
| `-blastdb_version` | `5` | Format version: `5` or `4`. |
| `-parse_seqids` | off | Store definition-line Seq-ids (`sp\|P69905.2\|...`, `NP_000002.1`, `lcl\|name`) for `blastdbcmd -entry`, `-seqidlist` and `-taxid_map`; otherwise sequences get positional local ids (`BL_ORD_ID:0`, `BL_ORD_ID:1`, ...). Duplicate ids stop with `Duplicate seq_ids are found`. |
| `-taxid` | none | Assign one tax id (such as `-taxid 9606`) to every sequence. |
| `-taxid_map` | none | Whitespace-separated `SEQUENCE_ID TAXID` lines (`-` reads standard input; needs `-parse_seqids`). Tax ids of `-taxid` and `-taxid_map` are used by `-taxids`, `-taxidlist`, tabular `staxid` and [outfmt 18](../output-formats.md); scientific names need `taxdb` ([BLAST databases](../databases.md)). |
| `-hash_index` | off | Write sequence hash indexes (`blastdbcmd -outfmt %h`). |
| `-mask_data` | none | Comma-separated ASN.1 mask files (`maskinfo_asn1_bin` or `maskinfo_asn1_text`) from [`dustmasker`](dustmasker.md), [`segmasker`](segmasker.md), [`windowmasker`](windowmasker.md) or [`convert2blastmask`](convert2blastmask.md), for `-db_soft_mask`, `-db_hard_mask` and `blastdbcmd -mask_sequence_with` (look up the numeric algorithm id in the "Available filtering algorithms" table of `blastdbcmd -db DB -info`; give the masker `-parse_seqids` when the database will have parsed ids, and build with `-parse_seqids` when the mask file names accessions). Damaged files stop with `makeblastdb`'s error and status; non-visible-ASCII bytes become `#` and are reported. |
| `-mask_id` / `-mask_desc` | the algorithm named in the mask file / none | Comma-separated non-numeric algorithm names (mismatched count stops with `the size of mask_id does not match that of mask_data`) / descriptions. |
| `-gi_mask` | off | Write GI-indexed mask files instead of a mask column ([GI-indexed masks](#gi-indexed-masks)); needs `-parse_seqids`, incompatible with `-mask_id`. |
| `-gi_mask_name` | `-mask_data` names | Comma-separated GI-mask prefixes, one per mask file; needs `-mask_data` and `-gi_mask`. |
| `-max_file_sz` | `3000000000` | Maximum database file size in bytes before splitting into volumes with a `.pal`/`.nal` alias; search programs and `blastdbcmd` take the alias name like any database name. |
| `-logfile` | standard output and error | Append log and messages to this file. |
| `-metadata_output_prefix` | none | Prefix added to file names in `.pjs`/`.njs` JSON metadata (adds `/` or Windows `\` if missing). |
| `-oid_masks` | none | `1` writes `.pxm`/`.nxm` per volume marking sequences whose ids are all predicted RefSeq accessions (`XP_`, `XM_`, `XR_`, ...) for `OID_MASK_TYPE 1` aliases. |

For every option: `losat makeblastdb -help` (`-help-full` adds `-randomize`).

### GI-indexed masks

`-gi_mask` writes six files per mask file instead of the mask column: `NAME.gmd`/`.gnd` (ranges; `NAME.00.gmd`, ... across volumes), `NAME.gmo`/`.gno` (GIs) and `NAME.gmi`/`.gni` (indexes), where `NAME` is the `-gi_mask_name` entry or typed mask path relative to the current directory (not the database directory), plus a `.pal`/`.nal` alias listing them in `MASKLIST`. Only sequences with a GI receive masks; others are omitted silently, and a mask file reaching no GI writes no files and is omitted from `MASKLIST`. At read time, sequences without a GI receive the masks of GI `4294967295` if present in the database, as in NCBI.

Every search program searches such a database. Its masks are read as NCBI reads them (`blastdbcmd` `-info`, `-outfmt %m`, `-mask_sequence_with`; `-db_soft_mask` and `-db_hard_mask` of `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`; `makeblastdb -input_type blastdb`; [`makembindex -db_mask`](makembindex.md), which leaves them out of the index), looked for from the current directory and `BLASTDB`, not the database's directory: run where the build ran, set `BLASTDB` to that directory, or build with an absolute `-gi_mask_name`; elsewhere they stop with `Could not open gi-mask index files.` [BLAST databases](../databases.md) says when `MASKLIST` applies.

With `-gi_mask` the files, messages and exit status are NCBI `makeblastdb` 2.17.0's, except on a single-volume database: NCBI writes the database's full path in `DBLIST`, failing with recursive alias error (exit status 2). LOSAT writes the volume file name (`DBLIST db` for `-out db`), writes `.njs`/`.pjs` and exits 0 so both NCBI and LOSAT open it. An unreadable `.nal`/`.pal` left by such an NCBI build is overwritten by a `-gi_mask` build, but stops a build without `-gi_mask` (`LOSAT database error: Illegal configuration: DB alias files are mutually recursive.`, exit status 2) until deleted, as in NCBI.

### Copying databases

`-input_type blastdb` copies one or more space-separated databases or aliases (`-in`) into `-out` to merge databases, change `-blastdb_version` or `-max_file_sz`, or add `-taxid`, `-taxid_map`, `-mask_data`, `-gi_mask`, `-hash_index` or `-oid_masks` (`-taxid_map` and `-gi_mask` still need `-parse_seqids`).

- Preserves definition lines (ids, tax ids, membership, leaf tax ids), PIGs, mask algorithms and other columns, always indexing Seq-ids.
- Honors alias OID ranges/lists and `OID_MASK_TYPE 1` (omitting predicted RefSeq definition lines; refuses a sequence left with no line, where NCBI stops with a null-pointer report).
- A single `-in` database built with `-gi_mask` copies its GI-indexed masks into the mask column with NCBI's algorithm ids (`11, 12, ...` for dust; mask files looked for from the current directory and `BLASTDB`; elsewhere `Could not open gi-mask index files.`); multiple `-in` names skip GI-indexed masks, as in NCBI. Adding `-gi_mask` writes GI-mask sets named `<algorithm><id>` (`dust11`, ...) under all GIs of each sequence's definition lines.
- `-randomize` (`-help-full`; errors with other `-input_type` values) shuffles sequences using the clock second (read at build start in LOSAT vs after reading definition lines in NCBI; for the same second, matches Linux `makeblastdb` 2.17.0 on every platform; NCBI's Windows and macOS C++ library shuffles have not been compared).
- An invalid database name prints `Unable to open input NAME as BLAST db` before the database error when `-title` or multiple names are given, and stops earlier with the database error alone for a single name without `-title`, as in NCBI.

## Output

Log lines go to standard output or `-logfile`. Files start with `-out` (except `-gi_mask`):

| Files | Content |
| --- | --- |
| `.pin` `.phr` `.psq` (prot), `.nin` `.nhr` `.nsq` (nucl) | Index, headers and sequences (byte-identical to NCBI; `.pin`/`.nin` differ only in date). |
| `.pjs` `.njs` / `.pal` `.nal` | JSON metadata / multi-volume or `-gi_mask` alias (differ only in date, plus 1-volume `-gi_mask` `DBLIST`). |
| `.pdb` `.ptf` `.pot` `.pto` (prot), `.ndb` `.ntf` `.not` `.nto` (nucl) | Version 5 id and tax id lookup tables. |
| `.psi` `.psd` / `.nsi` `.nsd`; `.pog` `.nog`; `.pos` `.nos` | `-parse_seqids`: v4 id indexes; v4+v5 id data; v5 per-sequence ids. |
| `.phi` `.phd` (prot), `.nhi` `.nhd` (nucl) | `-hash_index` files. |
| `.paa` `.pab` `.pac` (prot), `.naa` `.nab` `.nac` (nucl) / `.pxm` `.nxm` | `-mask_data` mask column / `-oid_masks 1` OID masks. |
| `.gmd` `.gnd` `.gmo` `.gno` `.gmi` `.gni` | `-gi_mask` files (`NAME.00.gmd`, ... across volumes; `.gmi`/`.gni` differ only in date). |

## Differences from NCBI BLAST+

| Case | What LOSAT does |
| --- | --- |
| Multi-stream `.bz2` or `.zst` `-in` files (including `pzstd`) | Reads every stream/frame and builds the database of the whole file, but refuses, in any position, a zstd frame whose window is over 128 MiB unless its window is under 4 GiB, it declares at most 16 KiB of content and it ends within 16 KiB of its start (exit status 1; NCBI refuses it as the first frame, exit status 6, and drops it and the rest as a later frame, building the first frame's database, exit status 0). The same 16 KiB condition governs a frame with a block larger than its window, and a later bzip2 stream or zstd frame cut short follows the same rule as a first one cut short, after the preceding ones ([Compressed inputs](../differences.md#compressed--query--subject-and--in)). NCBI stops silently after the first stream/frame, and on `pzstd` files (which start with a skippable frame) builds no database at all: `No sequences added`, exit status 1 ([record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md)). |
| Pre-1.0 `.zst` `-in` files (zstd 0.5.0–0.7.5, 2016) | A file named `.zst` (any case) holding a zstd frame in format v0.5, v0.6 or v0.7: LOSAT reads only the format of zstd 0.8.0 and later, so it stops with exit status 1, removes the build's files, and reports `-in: '<file>' is named .zst but is not zstd data (a zstd frame of a format from before zstd 1.0 (v0.N), which LOSAT does not read); LOSAT reads a file named .zst through zstd` (LOSAT Web stops with the same message without `-in:`). NCBI's `makeblastdb` reads such a frame and builds the database of the plain file (or, after an earlier zstd 1.0 frame, ends at the first frame and drops the rest). Run `zstd -d <file>` to write a plain file that LOSAT reads ([approved exception #2321](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.d/2321.md)). |
| Nested `mix`/`equiv` locations in `-mask_data` | Reads any depth and writes the database NCBI writes with no stack limit; NCBI crashes near 6,500–6,900 levels on an 8 MiB stack ([record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md)). |
| Single-volume `-gi_mask` build | Writes volume file name in `DBLIST`, `.njs`/`.pjs` and exits 0 instead of 2 ([GI-indexed masks](#gi-indexed-masks)). |
| Replacing an existing database (quote or space in the output's full path) | When the output's full path holds `"` or a space (for example, running inside `my data` with `-out db`), deletes the old database's own files in the output's folder, builds the new one cleanly and exits 0, so the rebuilt database is not left broken; a volume that the old alias file (`.pal`, `.nal`) names in another folder, or another database it names, stays, as with NCBI BLAST+. NCBI BLAST+ deletes only part of the old database, writes the new files over and beside the old ones and exits 2, so when the old database had two or more volumes, the database left at that name does not open. A space typed in `-out` itself is refused by LOSAT and NCBI BLAST+ alike (exit status 1, nothing deleted) ([approved exception #2199](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2199.md)). |
| Building a new database (quote or space in the output's full path) | When no database of that name exists yet and the output's full path holds `"` (from the working folder or `-out`) or a space (from the working folder; for example `-out db` run inside `my data`), builds the database, writes its metadata file (`db.pjs` for a protein database, `db.njs` for a nucleotide one) and exits 0. NCBI BLAST+ writes the same database files, then ends with an error that it cannot find the new database (it reads the name back split at the space or `"`) and exit status 2, and writes no metadata file; run in the database's folder, `blastdbcmd -db db -info` opens those files with either program ([approved exception #2199](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2199.md)). |
| Building a database in a very deep working folder with `BLASTDB=.` | When the working folder's path is 4095 bytes or more, `-out` is a name without a folder (for example `-out db`), and `BLASTDB` is `.`, or `[BLAST] BLASTDB` in the [configuration file](../environment.md#finding-a-database) (`~/.ncbirc`) or `NCBI_CONFIG__BLAST__BLASTDB` is `.` while `BLASTDB` is unset or names folders of which at most one holds a database of that name (a fresh build or one over an old database of that name), builds the database, writes its metadata file (`db.pjs` for a protein database, `db.njs` for a nucleotide one) and exits 0. NCBI BLAST+ writes the same database files, then ends with an error that it cannot find the new database's volume and exit status 2, and writes no metadata file (an old one is left as it was). When an old protein database of one volume is built again as several volumes (`-max_file_sz`), NCBI BLAST+ leaves the old `db.phr`, `db.pin` and `db.psq` beside the new database; LOSAT removes them, unless `BLASTDB` names another folder with a database of that name (then both leave them). With such a folder, some rebuilds over an old database in the working folder end with an error and exit status 2 in LOSAT too, as in NCBI BLAST+. Without `BLASTDB` (and without `[BLAST] BLASTDB` in the configuration file or `NCBI_CONFIG__BLAST__BLASTDB`) both end with a database error and exit status 2 ([approved exception #2199](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2349.md), [configuration-file case](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2419.md), [remaining cases](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2491.md)). |
| Replacing an existing database with relative alias volume names | When the old database's alias file names its volumes by relative names (`db.00`, `db.01`, ...) and the working folder holds files of those names from another database, deletes only the volumes in the old database's own folder, so the database you did not name is not deleted. NCBI BLAST+ deletes volume files of that other database in the working folder and leaves behind files of the old volumes of those names (such as `.pin`, `.phr`, `.psq`) that the new database does not overwrite ([approved exception #2199-2](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2199.md)). |
| Replacing an existing database whose volume is found only along `BLASTDB` | When the old database's alias file names a volume by a relative name (for example `db.00`) that is neither beside the alias file nor in the working folder, while a folder on `BLASTDB` (or `[BLAST] BLASTDB` in the [configuration file](../environment.md#finding-a-database)) holds another database's volume of that name, or its alias file of that name with the volumes it names, deletes the old database's alias file and the volumes beside it, keeps the other database's files that lie outside the output's folder unchanged so the database you did not name is not deleted, and exits 0; the new database opens with one volume or several. NCBI BLAST+ exits 0 as well, but also deletes the other database's files that it finds along the search path (the volume's files, or the alias file and the volumes it names) ([approved exception #2342](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2342.md)). |
| Failed write of log, build file or volume rename (full disk, closed pipe, uncreatable file) | Ends with `BLAST failed to write output` (exit status 6) vs status 0 or signal 141 ([Differences](../differences.md#a-write-that-fails-a-closed-pipe-memory)). |
| Platform layout | Follows NCBI's source for the LMDB page size and the size of a `long` on Windows and macOS (files compared with NCBI's on Linux x86-64 only). |

## What LOSAT refuses

- `-gi_mask` when two mask files have the same GI-mask files (one `-gi_mask_name` twice, or two names of one path) and would write one GI-mask data file at the same time (stops where the second starts writing; succeeds if one writes nothing or they write sequentially).
- `-input_type asn1_txt` or `asn1_bin` kept feature-derived titles that vary with which matching Bioseq NCBI picks (two Bioseqs matching a feature location's Seq-id alike, or a bare `pir`/`prf` accession matching a Bioseq name whose pick depends on unread alignment/Seq-table Seq-ids or an earlier title's pick), stopping with no volumes written (unanimous titles and unkept titles of the other molecule type or without sequence data proceed); also `NM` titles whose CDS product is a segmented, `ref` or `delta` protein whose parts carry protein features. (Unmatched `whole` segments in `seg`, `ref` or `delta` sequences of untitled proteins, untitled `NM`/`NR` sequences, `NM` CDS products, or HTGS-1, HTGS-2 or `UNORDERED` `delta` sequences, titled or not, end as in NCBI with `Cannot resolve <id>: unknown`, exit status 255, after prior sequences; on a segmented set master they emit NCBI's two `null scope pointer` lines before the first title.)
- `-dbtype nucl` FASTA records packing 4,294,967,293 bases or more into one piece (such as 4,294,967,293 contiguous `A`/`C`/`G`/`T` bases).
- NCBI settings altering parsed ids or titles (`[BLAST] LONG_SEQID`, `[BLAST] MAX_SEQID_LENGTH` with `-parse_seqids`, and unaccepted `NCBI_CONFIG_*` entries).
- An existing `-out` database in, or referencing via alias files, a folder with a group alias file (`index.alx`): stops with exit status 255 after opening lines and asks you to remove it first (LOSAT reads no group alias files; full list in [What LOSAT refuses](../refusals.md)).

## Examples

```bash
losat makeblastdb -in proteins.faa -dbtype prot -out proteins_db -title "my proteins"
losat makeblastdb -in proteins.faa -dbtype prot -out tax_db -parse_seqids -taxid_map taxids.txt
losat makeblastdb -in proteins.faa -dbtype prot -out proteins_v4 -blastdb_version 4 -parse_seqids -hash_index
losat makeblastdb -in proteins.faa -dbtype prot -out split_db -max_file_sz 30000
losat dustmasker -in genome.fna -parse_seqids -outfmt maskinfo_asn1_bin -out genome.dust.asnb
losat makeblastdb -in genome.fna -dbtype nucl -parse_seqids -mask_data genome.dust.asnb -mask_id dust_default -out genome_db
```

## See also

- [BLAST databases](../databases.md), [blastdbcmd](blastdbcmd.md), [What LOSAT refuses](../refusals.md), [dustmasker](dustmasker.md), [segmasker](segmasker.md), [windowmasker](windowmasker.md), [convert2blastmask](convert2blastmask.md)
