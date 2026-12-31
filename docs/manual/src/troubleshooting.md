<!-- description: Fix common LOSAT errors: unsupported options, missing BLAST databases, shim conflicts, compressed inputs, macOS blocks, Windows shims, and WASI host issues. -->

# Troubleshooting

Common issues in LOSAT v0.2.0. For unlisted problems, see [Where to report a problem](#where-to-report-a-problem).

## `losat` does not start

See [System requirements](installation.md#system-requirements) for the OS and runtime libraries each download needs.

### Linux: `GLIBC_2.34` not found

```text
losat: /lib/x86_64-linux-gnu/libc.so.6: version `GLIBC_2.34' not found (required by losat)
```

This message comes from the pre-built v0.2.0 Linux archive, which requires glibc 2.34 or later (for example, Rocky Linux 9 or Debian 12), or from a `losat` that was built from source on a newer Linux system than this one. On older systems such as Rocky Linux 8, Ubuntu 20.04 and Debian 11, `losat` prints one such line for each glibc version that is missing (`GLIBC_2.32`, `GLIBC_2.33`, ...) and exits with status 1.

Use one of these instead ([System requirements](installation.md#system-requirements) gives the glibc version each download needs):

- Use the Linux archive or PyPI wheel (`pip install losat`) of v0.3.0 or later, which needs glibc 2.17 or later (for example, CentOS 7, Rocky Linux 8, Ubuntu 20.04 and Debian 11; [Pre-built release files](installation.md#pre-built-release-files), [PyPI](installation.md#pypi)).
- Install `losat` from [Bioconda](installation.md#bioconda).
- Install from crates.io with `cargo install --locked losat`, using Rust 1.92 or later (not 1.97.0) and a linker ([Build from source](installation.md#build-from-source)).
- With Python 3.10 or later, run `pip install pylosat` if you only need the Python library ([Python (`pylosat`)](libraries/python.md)); `pylosat` needs glibc 2.17 or later even in v0.2.0, and does not provide the `losat` command. The system Python of Rocky Linux 8, Ubuntu 20.04 and Debian 11 is older: see [Python older than 3.10](#python-older-than-310).

### Alpine Linux: `sh: losat: not found`

```text
sh: losat: not found
```

Although the `losat` file is there, Alpine Linux does not have the glibc loader that the release binary expects.

On Alpine 3, install `gcompat` and `libgcc`, then run `losat` again:

```bash
apk add gcompat libgcc
```

### Windows: missing `VCRUNTIME140.dll`

The v0.2.0 Windows release archive (and its PyPI `losat` wheel), and a `losat.exe` built by `cargo install losat` or from a v0.2.0 checkout of the repository, need `VCRUNTIME140.dll`, which the Microsoft Visual C++ Redistributable installs; without that file Windows cannot start `losat.exe`. A build from a checkout of v0.3.0 or later (`cargo build --release` in `LOSAT/`, `x86_64` MSVC toolchain) does not need that file.

If you installed v0.2.0 from the Windows archive or PyPI, use v0.3.0 or later ([Pre-built release files](installation.md#pre-built-release-files), [PyPI](installation.md#pypi)), or install the [Microsoft Visual C++ Redistributable, x64](https://aka.ms/vc14/vc_redist.x64.exe) and run `losat.exe` again. If you built `losat.exe` yourself, install that redistributable and run `losat.exe` again.

## `pip install losat` fails

### No matching version

```text
ERROR: Could not find a version that satisfies the requirement losat (from versions: none)
ERROR: No matching distribution found for losat
```

`losat` on PyPI ships pre-built wheels only (no source distribution) for the platforms in [System requirements](installation.md#system-requirements).

- **Older `pip`:** a `pip` older than 20.3 can stop with no matching version (for example, v0.2.0 on Linux). Upgrade `pip` (`python3 -m pip install -U pip`) and try again.
- **Older glibc on Linux:** v0.2.0 needs glibc 2.34 or later, and v0.3.0 or later needs glibc 2.17 or later. On glibc 2.17 to 2.33, use v0.3.0 or later or [Bioconda](installation.md#bioconda); on older glibc, build from source ([Build from source](installation.md#build-from-source)).
- **Alpine Linux (musl):** PyPI has no musl wheel. Use the Linux release archive with `gcompat` and `libgcc` ([Alpine Linux: `sh: losat: not found`](#alpine-linux-sh-losat-not-found)), or build from source with `cargo install --locked losat` ([Build from source](installation.md#build-from-source)).
- **Other platforms:** install from crates.io with `cargo install --locked losat` ([Build from source](installation.md#build-from-source)).

### Debian 12, Ubuntu 24.04 and later: `externally-managed-environment`

```text
error: externally-managed-environment
```

On Debian 12, Ubuntu 24.04, and later, the system's own `pip` refuses to install packages into the system's Python.

Install `losat` with `pipx` or `uv tool` ([PyPI](installation.md#pypi)):

```bash
pipx install losat
# or:
uv tool install losat
```

Or install into a virtual environment (first `sudo apt install python3-venv`):

```bash
python3 -m venv ~/losat-env
~/losat-env/bin/pip install losat
~/losat-env/bin/losat --version
```

## `pip install pylosat` fails

### Python older than 3.10

```text
ERROR: Could not find a version that satisfies the requirement pylosat (from versions: none)
ERROR: No matching distribution found for pylosat
```

`pylosat` requires Python 3.10 or later ([System requirements](installation.md#system-requirements)), so `pip` finds no version for an older one, such as the system Python of Rocky Linux 8 (3.6), Ubuntu 20.04 (3.8) or Debian 11 (3.9). Newer versions of `pip` first print `ERROR: Ignored the following versions that require a different python version: 0.2.0 Requires-Python >=3.10`.

Create an environment with CPython 3.10 or later and install into it, for example with conda:

```bash
conda create -n pylosat -c conda-forge python=3.12 pip
conda activate pylosat
pip install pylosat
```

### Debian 12: `externally-managed-environment`

```text
error: externally-managed-environment
```

Debian's own `pip` does not install packages into the system's Python. Install `pylosat` into a virtual environment (first `sudo apt install python3-venv`) and run your scripts with its `python`:

```bash
python3 -m venv ~/pylosat-env
~/pylosat-env/bin/pip install pylosat
~/pylosat-env/bin/python -c "import pylosat; print(pylosat.__version__)"
```

### Alpine Linux and other systems without a wheel

```text
error: metadata-generation-failed
```

PyPI has no musl wheel for Alpine Linux (or wheels for platforms outside [System requirements](installation.md#system-requirements)), so `pip` falls back to building the source distribution; on Alpine without Rust, its build tool downloads Rust, which does not start there because `libgcc` is missing.

To install a pre-built wheel instead, use a glibc-based Linux with CPython 3.10 or later rather than Alpine, for example Debian 12 with a [virtual environment](#debian-12-externally-managed-environment). On other platforms without a wheel, follow the source-build instructions on [Python (`pylosat`)](libraries/python.md#installation).

### Free-threaded Python

PyPI has no `pylosat` wheel for free-threaded CPython, so `pip` starts to build the source distribution. To install a pre-built wheel, use a standard (not free-threaded) CPython 3.10 or later.

## LOSAT says an option is not supported

```text
Error: the NCBI BLAST+ option -remote is not supported by LOSAT's BLASTN
```

LOSAT exits with status 1 without running rather than ignoring unsupported flags. Check [What LOSAT refuses](refusals.md) and the program's page (for `tblastn -in_pssm -outfmt 11`, see [Output formats](output-formats.md) and [below](#which--outfmt-values-psiblast-deltablast-and-tblastn--in_pssm-write)). `-remote` and `-entrez_query` (NCBI's servers), and `-import_search_strategy` in `psiblast`, `deltablast`, `rpsblast` and `rpstblastn` or with a binary or XML strategy file, need NCBI BLAST+ ([Introduction](introduction.md) lists deferred features).

Short usage plus `Error: Unknown argument: "xyz"` (exit status 1) means an unknown flag: check `losat <program> -help` and use single dashes (`-evalue`, not `--evalue`).

## `losat --install-shims` stops with "nothing was installed"

```text
losat --install-shims: these files exist and are not this executable; nothing was installed: /path/to/bin/blastn
```

One of the 22 program names already exists and is not an earlier LOSAT shim (e.g. NCBI's `blastn`), so LOSAT exits with status 1 without writing anything. Install into another folder first on `PATH` (`losat --install-shims ~/losat-bin`), or remove the conflicting file and re-run. Earlier LOSAT shims are replaced automatically ([Coming from NCBI BLAST+](from-ncbi-blast.md)).

## `blastn: command not found`, or the wrong `blastn` answers

Run `losat --install-shims`, place that folder on `PATH` before NCBI BLAST+, and re-run `losat --install-shims DIR` if `losat` moved or was replaced. `blastn -version` shows who answers: LOSAT prints `blastn: 2.17.0+ compatible (LOSAT 0.2.0)` and `Package: LOSAT...`.

## The database is not found

```text
LOSAT database error: No alias or index file found for protein database [nodb] in search path [...]
```

The message is NCBI's, with `LOSAT database error:` where NCBI writes `BLAST Database error:` ([Differences](differences.md#the-version-line-and-the-error-prefixes-name-losat)). Check the database name, molecule type (`blastp` reads protein; `blastn` reads nucleotide), and search path (current folder, `BLASTDB`, `.ncbirc`; [BLAST databases](databases.md#where-losat-looks-for-a-database)).

## A `-seqidlist` warning names `blastdb_aliastool`

Text `-seqidlist` or `-negative_seqidlist` files print `Warning: [blastp] To obtain better run time performance, please run blastdb_aliastool -seqid_file_in <INPUT_FILE_NAME> -seqid_file_out <OUT_FILE_NAME> and use <OUT_FILE_NAME> as the argument to -seqidlist` on stderr while searching normally. Convert via [`losat blastdb_aliastool -seqid_file_in`](programs/blastdb_aliastool.md) if desired; text and binary lists both work.

## A compressed input fails

`-query`, `-subject` and `makeblastdb -in` files named `.gz`, `.bz2` or `.zst` inflate by suffix alone. A file with those suffixes that is not really compressed fails before searching (`-query: 'x.fa.gz' is named .gz but is not gzip data`, exit status 1); rename or decompress it. Search programs write the inflated copy next to the input; if that folder refuses it or has no room, they use `TMPDIR`, so point it to a folder with room (`makeblastdb` streams without a copy; [Environment variables](environment.md#temporary-files)); WASI has no `TMPDIR` ([below](#wasi-host-problems)).

A `.bz2` or `.zst` file cut short, by an interrupted download for example, fails (`is named .zst but ends too early: its zstd data is cut short`, exit status 1): fetch it again, or compress the original again. A `.gz` file cut inside a member's header, right after it or inside its compressed data fails (`is named .gz but is not gzip data (...)`), except for the short-cut and trailing-8-byte cases that `makeblastdb` accepts ([Compressed inputs](differences.md#compressed--query--subject-and--in)).

## macOS blocks the downloaded program

A browser download can carry a quarantine mark; Gatekeeper can then refuse to start the unsigned `losat`, saying it cannot be opened because it comes from an unidentified developer. This is the standard macOS step, not something LOSAT checks (the maintainers cannot test on Apple hardware). If you trust the file, first [check it](installation.md#check-a-download) against `SHA256SUMS`, then clear the mark:

```bash
xattr -d com.apple.quarantine ./losat
# unpacked folder: xattr -dr com.apple.quarantine LOSAT-0.2.0-aarch64-apple-darwin
./losat --version
```

## Windows

- **Security prompt on `losat.exe`:** binaries are unsigned; check `SHA256SUMS` first.
- **Not found or stale shims:** unzip, add `losat.exe`'s folder to `PATH` (or run it by its full path), and re-run `losat --install-shims` after upgrades, so that the names run the new `losat.exe` ([Platforms](platforms.md#windows) covers `;` in `BLASTDB` and local times).

## WASI host problems

Applies when running `losat.wasm` directly ([Platforms and WebAssembly](platforms.md#wasi-losatwasm)):

| Symptom | Fix |
| :--- | :--- |
| `"File not found"` on an existing path | Preopen the folder in the host (release tests preopen `/`). |
| `makeblastdb` prints UTC or `New DB name: /...` | Pass `TZ` (or zone files) and `PWD`. |
| Compressed search input stops | Make the input's folder writable or pipe to `-query -` ([Platforms](platforms.md#what-a-wasi-host-must-pass)). |
| Path with `..` works past a missing folder | Node.js reads `..` as text ([Platforms](platforms.md#a-nodejs-difference-with-)); native LOSAT and NCBI stop with an error. |
| `EINVAL` at 2 GiB+ memory | Pass unsigned 32-bit WASI pointers/lengths (`LOSAT/tests/run_losat_wasi.js` does). |
| Threaded module will not start | Needs shared memory and WASI threads (declares up to 4 GiB minus one page; `LOSAT/tests/run_losat_wasi_threads.js` retries smaller limits). |

## Memory and threads

`-num_threads` defaults to `1` (integers >= `1`; `rpsblast` also takes `0` = one thread per volume) and matches NCBI BLAST+ `-num_threads 1` output (apart from LOSAT's version line) at every count ([Threads, speed and memory](performance.md)). `-mt_mode` changes nothing (`0`, `1`, `2` in `blastn`, `blastp`, `blastx`, `tblastn`; `0`, `1` in `rpsblast`, `rpstblastn`; none in `tblastx`, `psiblast`). Keep `LOSAT_X_*` and `LOSAT_TIMING` unset.

## The output differs from NCBI BLAST+

Check [Differences from NCBI BLAST+](differences.md) (e.g. local `tblastx`/`tblastn` `-db_gencode`, SAM `CL:`); report any unlisted difference.

## Which `-outfmt` values `psiblast`, `deltablast` and `tblastn -in_pssm` write

See [Output formats](output-formats.md#which-program-writes-which-format). Use NCBI BLAST+ for:

- `psiblast -phi_pattern` `-outfmt 8`, `9` or `12` (hits NCBI's error, exit status 3, when an alignment is found).
- `tblastn -in_pssm -outfmt 11` (exits with status 1 after reading the PSSM; where NCBI stops earlier, before the search or at a search strategy's request that its stream cannot write, LOSAT writes NCBI's error and its error archive).

## `rpsblast` or `rpstblastn` rejects `-subject`

Both take `-db` only; `-subject` prints usage and `Unknown argument: "subject"` (exit status 1), as in NCBI BLAST+ 2.17.0.

## `blastn -use_index true` stops with an error

On damaged or mismatched `makembindex` volumes, `losat blastn -use_index true` stops with NCBI's error—`LOSAT indexed database error: Database index: could not load index<path>: ...` (exit status 2) for a later old-style volume that cannot be opened or has a damaged or wrong-endian header, or any old-style volume of an index version other than 5 and 6, and `LOSAT engine error:` (exit status 3) for a wrong-version new-style volume, one after the first with a bad header, or a short old-style index across multiple query batches or chunks—while other damaged or mismatched volumes are refused with exit status 1 ([What LOSAT refuses](refusals.md#blastn)). Omit `-use_index true` to search unindexed.

## `deltablast`, `rpsblast`, or `rpstblastn` is missing in Python (`pylosat`), Rust (`losat::api`), or LOSAT Web

`losat::api`, `pylosat`, the `losat` npm package and LOSAT Web run `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx` and `psiblast`, plus six tools (`windowmasker`, `blast_formatter`, `makeblastdb`, `dustmasker`, `segmasker`, `convert2blastmask`). `losat::api`, `pylosat` and the npm package also run `blastdbcmd`. `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck` and `rpsbproc` run in `losat::api` and `pylosat`, not in the npm package or LOSAT Web. `deltablast`, `rpsblast`, `rpstblastn` and `cleanup-blastdb-volumes.py` are CLI-only.

## Full-precision E-values on macOS vs. NCBI BLAST+ built on macOS

On macOS LOSAT writes the Linux x86_64 NCBI BLAST+ 2.17.0 bytes ([Platforms](platforms.md#macos)); an NCBI BLAST+ built on macOS against Apple's `libm` can differ by 1 in the 15th significant digit of a full-precision E-value ([Differences](differences.md#ncbis-own-builds-differ-across-platforms)).

## Where to report a problem

Open an issue at [github.com/satoshikawato/LOSAT/issues](https://github.com/satoshikawato/LOSAT/issues) with: (1) LOSAT command and `losat --version`; (2) matching NCBI command and `<program> -version` (or "not run"); (3) a small public or synthetic input that shows the problem (attach long files; no confidential, restricted or proprietary data); (4) expected vs. actual output (for a difference, the lines that differ); (5) OS and architecture, or the WebAssembly host (browser, Node.js or another). Report security vulnerabilities privately via the **Security** tab ("Report a vulnerability").
