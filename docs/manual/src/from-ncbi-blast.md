# Coming from NCBI BLAST+

Run NCBI BLAST+ 2.17.0 commands through `losat <program> ...`, or install program-name shims so scripts calling `blastn` or `makeblastdb` on `PATH` need no changes.

## Call through `losat`

| NCBI BLAST+ | LOSAT |
|:---|:---|
| `blastn -query q.fa -db nt_db -outfmt 6` | `losat blastn -query q.fa -db nt_db -outfmt 6` |
| `makeblastdb -in p.faa -dbtype prot` | `losat makeblastdb -in p.faa -dbtype prot` |
| `blastdbcmd -db p_db -info` | `losat blastdbcmd -db p_db -info` |

Programs (22): `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`, `makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck`, `cleanup-blastdb-volumes.py`, `blast_formatter`, `rpsbproc`.

## Install NCBI names (`losat --install-shims`)

`losat --install-shims [DIR]` (or `-install-shims`) creates the 22 program names in `DIR` (default: `losat`'s folder) and prints each path:

<!-- example: from-ncbi-blast-1 -->
```bash
losat --install-shims ./ncbi-names
```

- **Links and copies:** Symbolic links on Linux/macOS (relative inside `losat`'s folder so it can move; full path elsewhere—re-run if `losat` moves or is replaced); copies of `losat.exe` on Windows.
- **Re-runs and collisions:** Existing links to this `losat` stay and earlier LOSAT shims are replaced. Any non-LOSAT file (such as NCBI's `blastn`) aborts with exit status `1` and changes nothing:

<!-- example: from-ncbi-blast-2 -->
```bash
mkdir -p tools
touch tools/blastn
losat --install-shims tools
```

```text
losat --install-shims: these files exist and are not this executable; nothing was installed: /path/to/tools/blastn
```

Prepend `DIR` to `PATH` (ahead of NCBI BLAST+ if both are installed) and check `-version`:

```bash
export PATH="$PWD/ncbi-names:$PATH"
blastn -query query.fna -subject subject.fna -outfmt 6
makeblastdb -in subject.faa -dbtype prot -out subject_db
```

```text
blastn: 2.17.0+ compatible (LOSAT 0.2.0)
 Package: LOSAT 0.2.0, output compatible with blast 2.17.0
```

## What stays the same

- **Options:** Single-dash flags (`-query`, `-subject`, `-db`, `-evalue`, `-outfmt`, `-num_threads`), values, and defaults. `-help` and `-h` open with `USAGE` and `DESCRIPTION`; `-version` prints the two lines above.
- **Output and errors:** On the release test set, output matches NCBI BLAST+ 2.17.0 byte for byte in every output format a program writes (scores, E-values, coordinates, ordering), and input/post-parse error messages and exit codes match, apart from the version line, `LOSAT` error prefixes, and the intentional differences below. Argument syntax errors print NCBI's `USAGE` and error lines without `(CArgException::eX)` and exit `1` ([Differences](differences.md#argument-errors-and-help)). `losat makeblastdb` writes identical sequence and header bytes; index/metadata files differ only in creation date (vs. NCBI `makeblastdb` on Linux x86-64).
- **Databases:** Interchangeable with NCBI BLAST+, searched in the current directory, then `BLASTDB`, then `.ncbirc` ([BLAST databases](databases.md)).
- **Threads:** Every `-num_threads` gives NCBI's `-num_threads 1` output (apart from the version line). `-mt_mode` is accepted without changing output (`0`/`1`/`2` in `blastn`, `blastp`, `blastx`, `tblastn`; `0`/`1` in `rpsblast`, `rpstblastn`; absent in `tblastx`, `psiblast`, as in NCBI BLAST+ 2.17.0).

## What differs

See [Differences from NCBI BLAST+](differences.md) for all intentional differences:

- `tblastx` and `tblastn` local `-subject` searches apply `-db_gencode` (NCBI uses code 1); `tblastn` also accepts code 32.
- Inputs hitting NCBI undefined behaviour (such as signed overflow) are computed without overflow or refused.
- SAM (`-outfmt 17`) `@PG` `CL:` holds LOSAT's command line.
- Version lines (`BLASTN (LOSAT 0.2.0)` vs. `BLASTN 2.17.0+`) and error prefixes (`LOSAT engine error:` vs. `BLAST engine error:`) name LOSAT ([details](differences.md#the-version-line-and-the-error-prefixes-name-losat)).

Unimplemented options (`-remote`, `-entrez_query`, `-import_search_strategy`, etc.) stop with an error ([What LOSAT refuses](refusals.md)); omitted NCBI tools are in the [Introduction](introduction.md). Report unlisted differences via [Troubleshooting](troubleshooting.md).
