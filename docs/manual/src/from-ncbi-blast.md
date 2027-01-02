<!-- description: Switch NCBI BLAST+ commands and scripts to standalone LOSAT using the losat command or program-name shims on PATH. See what stays the same and what differs. -->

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

- **Links:** Symbolic links on Linux/macOS (relative in `losat`'s own folder, so that folder can move; the full path of `losat` elsewhere). On Windows, hard links: the names and `losat.exe` are one file that takes its space once, although a folder's properties count it for every name. Windows cannot link to another drive, on an exFAT drive, or to a `losat.exe` that you have no right to change; there, and in v0.2.0, the names are copies of `losat.exe`. Run `losat --install-shims DIR` again after you move or replace `losat`, or copy its folder; on Windows, end running LOSAT programs first.
- **Another program under one of the names:** delete the name first. Copying a file over a link writes into `losat` itself, and so into every name.
- **Re-runs and collisions:** Names that already link to this `losat` (or are copies of it where Windows makes no link) are kept; names made by an earlier LOSAT are replaced. If `DIR` already holds a file of one of the 22 names that is not LOSAT's (such as NCBI's `blastn`), the command lists it, changes nothing and exits with status `1`:

<!-- example: from-ncbi-blast-2 -->
```bash
mkdir -p tools
touch tools/blastn
losat --install-shims tools
```

```text
losat --install-shims: these files exist and are not this executable; nothing was installed: /path/to/tools/blastn
```

Prepend `DIR` to `PATH` (ahead of NCBI BLAST+ if both are installed):

```bash
export PATH="$PWD/ncbi-names:$PATH"
blastn -query query.fna -subject subject.fna -outfmt 6
makeblastdb -in subject.faa -dbtype prot -out subject_db
```

`blastn -version` then prints:

```text
blastn: 2.17.0+ compatible (LOSAT 0.2.0)
 Package: LOSAT 0.2.0, output compatible with blast 2.17.0
```

## What stays the same

- **Options:** Each program's options as in NCBI BLAST+ 2.17.0: single-dash names such as `-query`, `-subject`, `-db`, `-evalue`, `-outfmt` and `-num_threads`, the same values and the same defaults. `-help` and `-h` open with `USAGE` and `DESCRIPTION`; `-version` prints the two lines above.
- **Output and errors:** On the release test set, output matches NCBI BLAST+ 2.17.0 byte for byte in every output format a program writes (scores, E-values, coordinates, ordering), and the error messages and exit codes of input errors and of errors raised after the arguments are read match, apart from the version line, `LOSAT` error prefixes, and the intentional differences below. Argument syntax errors print NCBI's `USAGE` and error lines without `(CArgException::eX)` and exit `1` ([Differences](differences.md#argument-errors-and-help)). `losat makeblastdb` writes identical sequence and header bytes; index/metadata files differ only in creation date (vs. NCBI `makeblastdb` on Linux x86-64).
- **Databases:** Interchangeable with NCBI BLAST+, searched in the current directory, then `BLASTDB`, then `.ncbirc` ([BLAST databases](databases.md)).
- **Threads:** Every `-num_threads` gives NCBI's `-num_threads 1` output (apart from the version line). `-mt_mode` is accepted without changing output (`0`/`1`/`2` in `blastn`, `blastp`, `blastx`, `tblastn`; `0`/`1` in `rpsblast`, `rpstblastn`; absent in `tblastx`, `psiblast`, `deltablast`, as in NCBI BLAST+ 2.17.0).

## What differs

See [Differences from NCBI BLAST+](differences.md) for all intentional differences:

- `tblastx` and `tblastn` local `-subject` searches apply `-db_gencode` (NCBI uses code 1); `tblastn` also accepts code 32.
- In `blastn`, `blastp`, `blastx`, `rpsblast`, `rpstblastn`, `tblastn` and `tblastx`, every hit shows the sequence (for `rpsblast` and `rpstblastn`, the profile) that was hit, whereas NCBI BLAST+ looks the hit up again by its ID ([details](differences.md#each-hit-shows-the-sequence-that-was-hit)).
- Where NCBI's result depends on undefined behaviour in its code (such as a signed overflow), LOSAT computes the value without it or refuses the input.
- SAM (`-outfmt 17`) `@PG` `CL:` holds LOSAT's command line.
- Version lines (`BLASTN (LOSAT 0.2.0)` vs. `BLASTN 2.17.0+`) and error prefixes (`LOSAT engine error:` vs. `BLAST engine error:`) name LOSAT ([details](differences.md#the-version-line-and-the-error-prefixes-name-losat)).

Unimplemented options and values (such as `-remote`, `-entrez_query`, or `-import_search_strategy` in `psiblast`, `deltablast`, `rpsblast`, and `rpstblastn`) stop with an error ([What LOSAT refuses](refusals.md)); omitted NCBI tools are in the [Introduction](introduction.md). If a command that works with NCBI BLAST+ fails or gives different output with LOSAT and is not on those pages, report it ([Troubleshooting](troubleshooting.md)).
