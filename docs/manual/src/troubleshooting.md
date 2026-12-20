# Troubleshooting

Common issues in LOSAT v0.2.0. For unlisted problems, see [Where to report a problem](#where-to-report-a-problem).

## LOSAT says an option is not supported

```text
Error: the NCBI BLAST+ option -remote is not supported by LOSAT's BLASTN
```

LOSAT exits with status 1 without running rather than ignoring unsupported flags. Check [What LOSAT refuses](refusals.md) and the program's page (for `tblastn -in_pssm -outfmt 11`, see [Output formats](output-formats.md) and [below](#which--outfmt-values-psiblast-deltablast-and-tblastn--in_pssm-write)). `-remote`, `-entrez_query`, and `-import_search_strategy` in `psiblast`, `deltablast`, `rpsblast`, `rpstblastn` (or binary/XML strategies) need NCBI BLAST+ ([Introduction](introduction.md) lists deferred features).

Short usage plus `Error: Unknown argument: "xyz"` (exit status 1) means an unknown flag: check `losat <program> -help` and use single dashes (`-evalue`, not `--evalue`).

## `losat --install-shims` stops with "nothing was installed"

```text
losat --install-shims: these files exist and are not this executable; nothing was installed: /path/to/bin/blastn
```

One of the 22 program names already exists and is not an earlier LOSAT shim (e.g. NCBI's `blastn`), so LOSAT exits with status 1 without writing anything. Install into another folder first on `PATH` (`losat --install-shims ~/losat-bin`), or remove the conflicting file and re-run. Earlier LOSAT shims are replaced automatically ([Coming from NCBI BLAST+](from-ncbi-blast.md)).

## `blastn: command not found`, or the wrong `blastn` answers

Run `losat --install-shims`, place that folder on `PATH` before NCBI BLAST+, and re-run `losat --install-shims DIR` if `losat` moved. `blastn -version` shows who answers: LOSAT prints `blastn: 2.17.0+ compatible (LOSAT 0.2.0)` and `Package: LOSAT...`.

## The database is not found

```text
LOSAT database error: No alias or index file found for protein database [nodb] in search path [...]
```

Check the database name, molecule type (`blastp` reads protein; `blastn` reads nucleotide), and search path (`BLASTDB`, `.ncbirc`; [BLAST databases](databases.md#where-losat-looks-for-a-database)).

## A `-seqidlist` warning names `blastdb_aliastool`

Text `-seqidlist` or `-negative_seqidlist` files print `Warning: [blastp] To obtain better run time performance, please run blastdb_aliastool -seqid_file_in <INPUT_FILE_NAME> -seqid_file_out <OUT_FILE_NAME> and use <OUT_FILE_NAME> as the argument to -seqidlist` on stderr while searching normally. Convert via [`losat blastdb_aliastool -seqid_file_in`](programs/blastdb_aliastool.md) if desired; text and binary lists both work.

## A compressed input fails

`-query`, `-subject` and `makeblastdb -in` files named `.gz`, `.bz2` or `.zst` inflate by suffix alone. Plain text with those suffixes fails before searching (`-query: 'x.fa.gz' is named .gz but is not gzip data`, exit status 1); rename or decompress it. For temp-space failures (`makeblastdb` streams without a copy), set `TMPDIR` ([Environment variables](environment.md#temporary-files)); WASI has no `TMPDIR` ([below](#wasi-host-problems)).

## macOS blocks the downloaded program

Unsigned browser downloads may be quarantined by Gatekeeper. First [check the file](installation.md#check-a-download) against `SHA256SUMS`, then clear quarantine:

```bash
xattr -d com.apple.quarantine ./losat
# unpacked folder: xattr -dr com.apple.quarantine LOSAT-0.2.0-aarch64-apple-darwin
./losat --version
```

## Windows

- **Security prompt on `losat.exe`:** binaries are unsigned; check `SHA256SUMS` first.
- **Not found or stale shims:** unzip, add `losat.exe`'s folder to `PATH`, and re-run `losat --install-shims` after upgrades to refresh `.exe` copies ([Platforms](platforms.md#windows) covers `;` in `BLASTDB` and local times).

## WASI host problems

Applies when running `losat.wasm` directly ([Platforms and WebAssembly](platforms.md#wasi-losatwasm)):

| Symptom | Fix |
| :--- | :--- |
| `"File not found"` on an existing path | Preopen the folder in the host (release tests preopen `/`). |
| `makeblastdb` prints UTC or `New DB name: /...` | Pass `TZ` (or zone files) and `PWD`. |
| Compressed search input stops | Make the input's folder writable (no `TMPDIR` on WASI) or pipe to `-query -`. |
| Path with `..` works past a missing folder | Node.js resolves `..` lexically (`-query gone/../q.fa`); native LOSAT and NCBI error. |
| `EINVAL` at 2 GiB+ memory | Pass unsigned 32-bit WASI pointers/lengths (`LOSAT/tests/run_losat_wasi.js` does). |
| Threaded module will not start | Needs shared memory and WASI threads (declares up to 4 GiB minus one page; `LOSAT/tests/run_losat_wasi_threads.js` retries smaller limits). |

## Memory and threads

`-num_threads` defaults to `1` (integers >= `1`; `rpsblast` also takes `0` = one thread per volume) and matches NCBI BLAST+ `-num_threads 1` output (apart from LOSAT's version line) at every count ([Threads, speed and memory](performance.md)). `-mt_mode` changes nothing (`0`, `1`, `2` in `blastn`, `blastp`, `blastx`, `tblastn`; `0`, `1` in `rpsblast`, `rpstblastn`; none in `tblastx`, `psiblast`). Keep `LOSAT_X_*` and `LOSAT_TIMING` unset.

## The output differs from NCBI BLAST+

Check [Differences from NCBI BLAST+](differences.md) (e.g. local `tblastx`/`tblastn` `-db_gencode`, SAM `CL:`); report any unlisted difference.

## Which `-outfmt` values `psiblast`, `deltablast` and `tblastn -in_pssm` write

`psiblast` (FASTA, `-in_pssm`, `-in_msa`, `-phi_pattern`) and `deltablast` write `-outfmt 0`–`16`, `18` and `20` at any `-num_iterations`; `tblastn -in_pssm` writes every format except `11` ([Output formats](output-formats.md)). Use NCBI BLAST+ for:

- `psiblast -phi_pattern` `-outfmt 8`, `9` or `12` (hits NCBI's error, exit status 3, when an alignment is found).
- `tblastn -in_pssm -outfmt 11` (exits with status 1 after reading the PSSM, or writes NCBI's error and error archive if stopped earlier).

## `rpsblast` or `rpstblastn` rejects `-subject`

Both take `-db` only; `-subject` prints usage and `Unknown argument: "subject"` (exit status 1), as in NCBI BLAST+ 2.17.0.

## `blastn -use_index true` stops with an error

`losat blastn -use_index true` refuses damaged or mismatched `makembindex` volumes ([What LOSAT refuses](refusals.md#blastn)); omit `-use_index true` to search unindexed.

## `deltablast`, `rpsblast`, `rpstblastn`, or `rpsbproc` is missing in Python (`pylosat`), Rust (`losat::api`), or LOSAT Web

`losat::api`, `pylosat`, the `losat` npm package and LOSAT Web run `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx` and `psiblast`, plus six tools (`windowmasker`, `blast_formatter`, `makeblastdb`, `dustmasker`, `segmasker`, `convert2blastmask`); `losat::api` and `pylosat` also wrap `blastdbcmd` and `makembindex`. `deltablast`, `rpsblast`, `rpstblastn`, `rpsbproc`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck` and `cleanup-blastdb-volumes.py` are CLI-only.

## Full-precision E-values on macOS vs. NCBI BLAST+ built on macOS

LOSAT's cross-platform `exp`, `log`, `log10` and `pow` match Linux x86_64 NCBI BLAST+ 2.17.0 bytes on macOS (`-outfmt 8` and `11` included); native macOS builds using Apple's `libm` can differ by 1 in the 15th significant digit ([Differences](differences.md#ncbis-own-builds-differ-across-platforms), [Platforms](platforms.md#macos)).

## Where to report a problem

Open an issue at [github.com/satoshikawato/LOSAT/issues](https://github.com/satoshikawato/LOSAT/issues) with: (1) LOSAT command and `losat --version`; (2) matching NCBI command and `<program> -version` (or "not run"); (3) small public/synthetic input (no confidential, restricted or proprietary data); (4) expected vs. actual output; (5) OS/architecture or WebAssembly host. Report security vulnerabilities privately via the **Security** tab ("Report a vulnerability").
