<!-- description: Use version 4 and 5 BLAST databases in LOSAT: NCBI downloads like swissprot, aliases, BLASTDB paths, taxdb names, -taxids filters, and database masks. -->

# BLAST databases

LOSAT shares NCBI BLAST+'s database format: NCBI tools read `losat makeblastdb` outputs, and LOSAT reads NCBI `makeblastdb` outputs and prebuilt downloads.

Use `-query` with `-subject` for direct FASTA comparisons, or `-db` for repeated searches, NCBI databases, parsed IDs, taxonomy and masks. `-db` searches match NCBI BLAST+ 2.17.0 `-num_threads 1` output at every `-num_threads`, and differ from `-subject` on identical sequences as in NCBI BLAST+ (whole-database statistics, `Database:` headers, and nucleotide `-` stored as `N` in `-db` vs. dropped in `-subject`).

## Make a database

```bash
losat makeblastdb -in proteins.faa -dbtype prot -out proteins_db
losat blastp -query query.faa -db proteins_db -outfmt 6
```

`-out` is the database prefix without an extension ([makeblastdb](programs/makeblastdb.md)).

## Get an NCBI database

Download and unpack archives (plus `taxdb.tar.gz` for taxonomy names) from <https://ftp.ncbi.nlm.nih.gov/blast/db/>:

```bash
curl -O https://ftp.ncbi.nlm.nih.gov/blast/db/swissprot.tar.gz && tar -xzf swissprot.tar.gz
curl -O https://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz && tar -xzf taxdb.tar.gz
losat blastp -query query.faa -db swissprot -outfmt 6
```

Run the search in the folder that holds the files, or put that folder in `BLASTDB`. Multi-volume databases (`nt.000.tar.gz`, `nt.001.tar.gz`, ...) unpack into one folder (NCBI's `update_blastdb.pl`, part of NCBI BLAST+ rather than LOSAT, automates downloads). Parsed sequence IDs in `swissprot`, `pdbaa`, `16S_ribosomal_RNA` and RefSeq nucleotide databases work across all search programs, with their IDs written as NCBI does.

## Format versions 4 and 5

| Feature | Version 5 | Version 4 |
| --- | --- | --- |
| `losat makeblastdb` | Default | `-blastdb_version 4` |
| Read by LOSAT | Auto-detected (`blastdbcmd -db DB -info` prints `BLASTDB Version`) | Auto-detected |
| ID / taxid indexes | LMDB (`.pdb`/`.ndb`, `.ptf`/`.ntf`, `.pot`/`.not`, `.pto`/`.nto`) | ISAM (`.psi`/`.psd`, `.nsi`/`.nsd`) |
| NCBI downloads | Current | Older databases |

## Volumes and alias files

Multi-volume databases (`name.00`, `name.01`, ..., via `makeblastdb -max_file_sz`) use `.pal` (protein) or `.nal` (nucleotide) alias files. Pass the alias prefix to `-db`, or quote space-separated names, searched as one database (`-db "swissprot pdbaa"`; inner double quotes for names with spaces).

LOSAT reads these alias keys as NCBI BLAST+ does:

| Alias key | Effect |
| --- | --- |
| `TITLE`, `DBLIST`, `NSEQ`, `LENGTH`, `STATS_NSEQ`, `STATS_TOTLEN`, `MIN_SEQ_LENGTH`, `FIRST_OID`, `LAST_OID` | The title (`TITLE`), other databases (`DBLIST`), counts and lengths (`NSEQ`, `LENGTH`, `STATS_NSEQ`, `STATS_TOTLEN`, `MIN_SEQ_LENGTH`), and a range of OIDs that selects part of a database (`FIRST_OID`, `LAST_OID`). |
| `OIDLIST` | Applies OID mask file (`.pxm`/`.nxm` of `makeblastdb -oid_masks`) to child volumes. |
| `OID_MASK_TYPE` | `1` (`blastdb_aliastool -oid_masks 1`) hides predicted RefSeq deflines (`XP_`, `XM_`); defline-free sequences stay searchable without reporting (refused on hit for multi-volume RPS profiles; [What LOSAT refuses](refusals.md)). |
| `GILIST`, `TILIST`, `SEQIDLIST`, `TAXIDLIST` | List files (GIs, TIs, sequence ids, taxids; such as `blastdb_aliastool` writes) relative to the alias (`TAXIDLIST`: v5 only, ignored on v4); restricts searched sequences and hides unlisted deflines (defline-free sequences stay searchable without reporting); skipped if an ancestor alias also lists the volume directly. `TILIST` matches nothing (as in NCBI 2.17.0); form-feed/vertical-tab-only `SEQIDLIST` tokens are dropped with `WARNING:  <token> is not a valid seqid string.` on stderr, as often as NCBI writes it with `-num_threads 1`, at every thread count and `-mt_mode`. |
| `MEMB_BIT` | `1`–`32` keeps deflines with bit `MEMB_BIT - 1` in their first membership bitmask (before ID/taxid/`OID_MASK_TYPE` filters); `0` disables; conflicting non-zero bits on one volume fail with `MEMB_BIT error: conflicting bit found.`; `>32` refused on lines with membership bits ([What LOSAT refuses](refusals.md)). |
| `MASKLIST` | GI-indexed masks of [`makeblastdb -gi_mask`](programs/makeblastdb.md#gi-indexed-masks) (IDs `0`, `1`, ... in list order for `blastdbcmd -info`, `-outfmt %m`, `-mask_sequence_with`, `makeblastdb -input_type blastdb` (copies them into a mask column), and `-db_soft_mask`/`-db_hard_mask` in `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`), found via current directory and `BLASTDB` (not the `-db` folder); skipped under outer aliases or multi-database `-db`. |
| `VDBLIST`, `MAX_SEQ_LENGTH` | Ignored. |

## Where LOSAT looks for a database

Paths containing a directory (`../data/swissprot`, `/data/blast/nt`) open directly. Bare `-db` names are searched in order (`losat blastdbcmd -show_blastdb_search_path` prints these folders): (1) current directory; (2) `BLASTDB` (`:`-separated, `;` on Windows); (3) `NCBI_CONFIG__BLAST__BLASTDB`, `<program>.ini`, `.ncbirc` ([Environment variables](environment.md#finding-a-database)):

```ini
# .ncbirc
[BLAST]
BLASTDB=/data/blast
```

The same path finds `taxdb.*`, `taxonomy4blast.sqlite3`, `-gilist`, `-negative_gilist`, `-ipglist`, `-negative_ipglist`, `-seqidlist`, `-negative_seqidlist`, `-taxidlist` and `-negative_taxidlist`. Missing databases fail with NCBI's search-path error.

## Taxonomy

`makeblastdb` stores taxids via `-taxid` or `-taxid_map`; NCBI downloads include them.

| Feature | Requirement |
| --- | --- |
| Hit taxids (`staxid`, `staxids`, `-outfmt 13`–`16`) | Database taxids. |
| Names (`ssciname`, `sscinames`, `scomname`, `scomnames`, `sblastname`, `sblastnames`, `sskingdom`, `sskingdoms`, `13`–`16` `sciname`, `blastdbcmd` `%S`/`%L`/`%B`/`%K`) | `taxdb.bti` and `taxdb.btd` in one folder of the search path (not the `-db` folder; unpack `taxdb.tar.gz` into a `BLASTDB` folder); missing `taxdb` prints `N/A` and `Taxonomy name lookup from taxid requires installation of taxdb database ...`. |
| Organism report (`-outfmt 18`) | `taxdb.bti` and `taxdb.btd` (headers only if missing). |
| `-taxids`, `-negative_taxids`, `-taxidlist`, `-negative_taxidlist` | Database taxids; without `-no_taxid_expansion`, also `taxonomy4blast.sqlite3` to include descendants: without that file LOSAT prints `The -taxids command line option requires additional data files` and, as NCBI BLAST+ does, does not filter by taxid at all. LOSAT ends the run with an error when the table or index of `taxonomy4blast.sqlite3` was made with other SQL statements than NCBI's, or when the run comes upon damage in the file ([Differences](differences.md#-taxids-expansion-and-an-accession-on-very-many-sequences)). |

## Masks

Masks from [dustmasker](programs/dustmasker.md), [segmasker](programs/segmasker.md), [windowmasker](programs/windowmasker.md) or [convert2blastmask](programs/convert2blastmask.md) added via [makeblastdb](programs/makeblastdb.md) (`makeblastdb -mask_data`) use the algorithm ID or name from `blastdbcmd -info` ("Available filtering algorithms"):

- **`-db_soft_mask ID` / `-db_hard_mask ID`** (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`): soft masks block seed starts; hard masks exclude masked letters. Formats `0`–`4` lowercase masked database letters in `blastn`/`blastp`/`blastx` and uppercase them in `tblastn`/`tblastx`. `tblastn`/`tblastx` map masks per frame at positions divided by 3, score `-db_hard_mask` bases as ambiguous after initial search ([What LOSAT refuses](refusals.md)), and handle out-of-order `-db_soft_mask` on sequences of more than about 15,000,000 bases, with NCBI BLAST+'s `-num_threads 1` rows at every `-num_threads`.
- **Overlapping, nested, or out-of-order `-db_hard_mask`:** `blastp`/`blastx` search all three as NCBI BLAST+ does (`segmasker` writes them; proteomes like TAIR10 and UniRef50); where NCBI's rows for a sequence depend on entries its neighbours leave in its diagonal table, LOSAT searches it without them, with the same result at every `-num_threads` ([Differences](differences.md#-db_hard_mask-with-overlapping-masks-that-reach-a-neighbouring-sequence)), and refuses masks it cannot search as NCBI does ([What LOSAT refuses](refusals.md#blastp)). `tblastn`/`tblastx` search start-ordered overlapping/nested masks the same way, with the same rows at every `-num_threads`, and refuse out-of-order masks; `blastn` refuses every database whose masks overlap or are out of order.
- **`blastdbcmd`:** `blastdbcmd -mask_sequence_with ID` lowercases masked letters; `-outfmt "%m<ID>"` prints mask ranges.

## Which programs read which databases

| Program | Database type |
| --- | --- |
| [`blastn`](programs/blastn.md), [`tblastx`](programs/tblastx.md), [`tblastn`](programs/tblastn.md) | Nucleotide (`-subject` also supported). |
| [`blastp`](programs/blastp.md), [`blastx`](programs/blastx.md), [`psiblast`](programs/psiblast.md), [`deltablast`](programs/deltablast.md) | Protein (`-subject` also supported); `deltablast` also reads `-rpsdb`. |
| [`rpsblast`](programs/rpsblast.md), [`rpstblastn`](programs/rpstblastn.md) | Profile (`.rps`, `.loo`, `.aux`, `.freq`, single/multi-volume, e.g. CDD or [`makeprofiledb`](programs/makeprofiledb.md); `-db` only). |
| [`blastdbcmd`](programs/blastdbcmd.md) | Nucleotide or protein (`-dbtype` selects when both exist). |
| [`dustmasker`](programs/dustmasker.md), [`windowmasker`](programs/windowmasker.md) (`-infmt blastdb`) | Nucleotide. |
| [`segmasker`](programs/segmasker.md) (`-infmt blastdb`) | Protein. |
| [`rpsbproc`](programs/rpsbproc.md) | None (reads `rpsblast`/`rpstblastn` archives and CDD data files). |

`deltablast -rpsdb` (default `cdd_delta`, on the `-db` search path) requires a single-volume DELTA-BLAST domain database (NCBI's `cdd_delta` from `blast/db/cdd_delta.tar.gz`, or one built by `losat makeprofiledb -dbtype delta` or NCBI's `makeprofiledb -dbtype delta`, with `.freq`, `.wcounts`, `.obsr` plus RPS files; multi-volume refused, [What LOSAT refuses](refusals.md#deltablast)). Wrong molecule types report `No alias or index file found for nucleotide database [NAME]` (or `protein`).

## Search options that use the database

- **Statistics (`-db` and `-subject`):** `-dbsize`, `-searchsp`.
- **Filters (`-db` only):** `-taxids`, `-taxidlist`, `-negative_taxids`, `-negative_taxidlist`, `-no_taxid_expansion`, `-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, and on protein databases (`blastp`, `blastx`, `psiblast`) `-ipglist`, `-negative_ipglist` (`.ppi`/`.ppd` PIG indexes).

## Differences from NCBI BLAST+

LOSAT reads a database as NCBI does, apart from a few cases that NCBI cannot finish or that depend on memory contents, and sequences that share an ID, or whose ID NCBI cannot look up, in `blastn`, `blastp`, `blastx`, `rpsblast`, `rpstblastn`, `tblastn` and `tblastx` ([each hit shows the sequence that was hit](differences.md#each-hit-shows-the-sequence-that-was-hit)): see [Differences from NCBI BLAST+](differences.md), [database search decision record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-DATABASE-SEARCH.md), and [blastdbcmd deviations decision record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-BLASTDBCMD-DEVIATIONS.md).

## See also

- [makeblastdb](programs/makeblastdb.md), [blastdbcmd](programs/blastdbcmd.md), [Output formats](output-formats.md), [What LOSAT refuses](refusals.md)
