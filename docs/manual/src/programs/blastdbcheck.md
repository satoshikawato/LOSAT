<!-- description: Check BLAST databases and folders for missing files, index errors, broken aliases, and CDD headers using LOSAT blastdbcheck (-full, -random, -dir). -->

# blastdbcheck

`losat blastdbcheck` (`blastdbcheck` with the NCBI names installed; see [Coming from NCBI BLAST+](../from-ncbi-blast.md)) checks a BLAST database (`-db`) or every database in a directory (`-dir`; `-recursive` adds its subdirectories) for missing or empty files, out-of-bounds index entries, missing definition lines, inconsistent alias counts and failed Seq-id lookups. It exits `0` when all checks pass and `1` when any fails, matching NCBI `blastdbcheck` 2.17.0 (including files truncated within the last 4 KiB memory page) except as noted below.

## Synopsis

```bash
losat blastdbcheck -db DB [-dbtype prot|nucl] [-full | -stride N | -random N | -ends N] [-verbosity 0-4]
losat blastdbcheck -dir DIR [-recursive] [-verbosity 0-4]
```

## What it tests

| Test | Checks |
| --- | --- |
| Metadata (always) | Database opens, date and title read, volume files exist and are non-empty, sequence count and total length match index, `taxdb.bti`/`taxdb.btd` knows `Homo sapiens` (taxid 9606); `-legacy` fails on leftover `formatdb` temporary files. |
| Sequences | Definition lines, Seq-ids, letters, Bioseq, ISAM id round-trip (skipped by `-no_isam`), and taxids (`-must_have_taxids`). |
| Alias files | Target files exist and `NSEQ`, `LENGTH`, `FIRST_OID`, `LAST_OID`, `MAXOID` and `OIDLIST` match the database. |
| CDD headers (`-cdd_delta`) | `.aux`, `.loo`, `.rps`, `.freq`, `.wcounts` and `.obsr` headers, magic numbers, profile counts and offset tables in protein DELTA-BLAST profile databases. |

Sampled sequences of each volume: `-full` (all), `-stride N` (every `N`-th), `-random N` (`N` random), `-ends N` (first and last `N`), or `200` random by default (clock-seeded, as in NCBI). `-verbosity`: `0` silent, `1` failures, `2` (default) volume summary, `3` failure details, `4` per-sequence status. `-logfile FILE` writes to `FILE`. Run `losat blastdbcheck -help` for all options.

## Differences from NCBI BLAST+

- **Integer overflow**: alias count checks and `-ends` OID bounds overflowing 32-bit or 64-bit signed integers use wider signed integers to prevent false errors or wrapped OIDs ([Differences](../differences.md#blastdbcheck-alias-count-checks-and--ends-near-231)).
- **Failed writes**: unwritable standard output or `-logfile` (full disk or early closed pipe such as `blastdbcheck ... | head`) ends with `BLAST failed to write output` (exit status 6) where status would be 0; non-zero statuses stay unless the pipe is closed ([record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md)).
- **Refusals**: empty sequence or CDD profile files, truncated files whose offsets pass the last 4 KiB page, truncated string ISAM files, non-index files found by `-dir`, `-stride 0` or negative, and random sampling on a database selecting no sequences ([What LOSAT refuses](../refusals.md#blastdbcheck)).
