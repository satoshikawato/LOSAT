<!-- description: LOSAT cleanup-blastdb-volumes.py deletes orphaned BLAST database volume files omitted from a .pal or .nal alias, with -dry-run and no Python needed. -->

# cleanup-blastdb-volumes.py

`losat cleanup-blastdb-volumes.py` (`cleanup-blastdb-volumes.py` with the NCBI names installed; see [Coming from NCBI BLAST+](../from-ncbi-blast.md)) deletes orphaned BLAST database volume files omitted from a `.pal` (protein) or `.nal` (nucleotide) alias file. It is a pure-Rust port of NCBI BLAST+ 2.17.0's script and needs no Python runtime.

## Synopsis

```bash
losat cleanup-blastdb-volumes.py -db DB -dbtype {prot,nucl} [-dry-run] [-verbose]
losat cleanup-blastdb-volumes.py -h | -version
```

## Options and behavior

| Option | Meaning |
| --- | --- |
| `-db DB` | Required. Database name, searched directly, in `BLASTDB`, and via `[BLAST] BLASTDB` in `.ncbirc` or `ncbi.ini` under the working directory, home directory and `$NCBI`. |
| `-dbtype {prot,nucl}` | Required. `prot` (`.pal`/`.pin`/`.p??`) or `nucl` (`.nal`/`.nin`/`.n??`). |
| `-dry-run` | Keep files; print `Will remove extra volume <vol>` for each unlisted volume. |
| `-verbose` | With `-dry-run`, also print `Will remove <path>` for each file. |
| `-h`, `--help` / `-version` | Print help or `cleanup-blastdb-volumes.py 1.0 compatible (LOSAT 0.2.0)` and exit `0`. |

If neither `{db}.pal` nor `{db}.pin` (`-dbtype prot`; `.nal`/`.nin` for `nucl`) is found, it writes `Cannot find protein|nucleotide <db> BLAST database` to standard error and exits `1`; if no `.pal`/`.nal` alias exists (such as a single-volume database), it exits silently with `1`. For each `DBLIST` line in the alias, any `{db}.*.pin` (or `.nin`) volume base name absent from that line has its `{vol}.p??` (or `.n??`) files and `{vol}.tar.gz.md5` deleted, printing `Removed <path>`.

## Differences from NCBI BLAST+

- **`-version`**: prints `cleanup-blastdb-volumes.py 1.0 compatible (LOSAT 0.2.0)` instead of `cleanup-blastdb-volumes.py 1.0`.
- **`argparse` and Python 3.13**: matches NCBI's script on Python 3.13 (wrapping, wording such as `(choose from prot, nucl)` vs Python 3.12's `(choose from 'prot', 'nucl')`, exit status `2` on argument errors) and takes no C++ Toolkit flags (`-logfile`, `-conffile`, `-dryrun`, `-xmlhelp`, `-version-full`).
- **Windows and error inputs**: Windows paths follow Python 3.13 `ntpath` and `LCMapStringEx` case folding (live Windows runs against NCBI BLAST+ have not been compared); inputs where Python prints a traceback (status `1`) are documented in [What LOSAT refuses](../refusals.md#cleanup-blastdb-volumespy).
