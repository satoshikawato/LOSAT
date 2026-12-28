# LOSAT/fuzz: fuzz targets of the readers of files from outside

[cargo-fuzz](https://github.com/rust-fuzz/cargo-fuzz) targets that give damaged files to LOSAT's
readers. No NCBI counterpart: tests of LOSAT's own code. The crate is not published, and the product
depends on nothing here. It compiles LOSAT's sources itself, as one program `readers` with every
target (`src/fuzz_entry.rs` says why), so `Cargo.toml` names LOSAT's Linux dependencies again: a
dependency that LOSAT gets or changes is changed here too, and in the lock file.

| target | files |
| --- | --- |
| `seqdb_volume` | index, sequence and header files, mask columns, alias files and the lists they name (the TI ISAM through one) |
| `seqdb_lookup` | string, GI and PIG ISAM files, LMDB, taxid and OID files (version 5) |
| `seqdb_tax` | `taxdb.bti`, `taxdb.btd`, `taxonomy4blast.sqlite3` |
| `seqdb_lists` | GI, TI, IPG, taxid and Seq-id lists, text and binary |

A target passes when a reader answers with a value or an error. A panic (debug assertions and overflow
checks are on), a hang, an allocation past the limit and a report of the address sanitizer are findings.
The targets and the damaged-input tests of `cargo test` call the same functions
(`src/seqdb/exercise_tests.rs`); `src/fuzz_entry.rs` describes the form of an input. An input changes the
files of a fixture and cannot remove one, so a file that is read only where another is missing is not
read: the big-endian mask data (`.?ab`) beside the little-endian (`.?ac`). No fixture has a GI mask
(`.gni`, `.gno`, `.gnd`), so the `.?og` files, which only its reader opens, are not read.

## Use (Linux x86-64)

Install cargo-fuzz (0.13.2), then in this directory:

```sh
./fuzz.sh build    # the compiler of rust-toolchain.toml; no nightly
./fuzz.sh seeds    # corpus/<target>, from the fixtures under LOSAT/tests
./fuzz.sh run seqdb_volume -max_total_time=600 -fork=4
```

`run` reads every input of the corpus once, then searches. It sets the limits of time and memory that
make a hang or an oversized allocation a finding, stops at the first finding with a status other than 0,
and takes libFuzzer's options; without `-fork` it is one process. The time limit is wall time: run a
reported hang alone (`./fuzz.sh one`) before looking for its cause. The files of a run are in
`/dev/shm/losat-fuzz-<process>`; the next start removes those of ended processes. `corpus/`,
`artifacts/` and `target/` are not committed.

## The weekly run

`.github/workflows/fuzz.yml` builds the program and searches each target for 6 minutes on every CPU of a
runner, every week on `dev` (due on Saturdays at 17:37 UTC; GitHub starts it up to half a day late), or on a
branch when it is started there by hand (`gh workflow run fuzz.yml --ref <branch> -f seconds=<n>`; on `dev`
it goes on from the weekly run's corpus). The job of a target with a finding is red. Its input is kept 30 days:

```sh
gh run list --workflow fuzz.yml
gh run download <run> -p 'findings-*' -D findings    # findings/findings-<target>-<attempt>/crash-...
```

`oom-...` is an oversized allocation, `timeout-...` a hang; `slow-unit-...` is no finding. The job's log has
the panic or the sanitizer's report, and names the commit. The run keeps the inputs that add coverage, at
most 256 MiB for a target, and the findings for the next one (artifact `corpus-<target>`, 30 days): a target
with a kept finding stays red, and its search does not go on, until that is fixed. A job that was cancelled,
ran out of time or could not read the old corpus keeps nothing: its finding is only in `findings-...`.
An artifact, not the Actions cache:
the workflow says why. To go on from that corpus here, unpack `corpus.tar.gz` into `corpus/<target>`.

## A finding

1. Minimise it: `./fuzz.sh tmin seqdb_volume artifacts/seqdb_volume/crash-... <output>`.
2. Write the files it stands for: `./fuzz.sh unpack seqdb_volume <input> <dir>`, and run the
   release binary and NCBI BLAST+ 2.17.0 on them. It prints the path to open: a database, except for
   `lmdb_p5` (lookup files alone), `taxdb` and the SQLite files; for `seqdb_lists` it writes `<dir>/list`.
3. Fix the cause in the reader, and add the damaged file to the damaged-input tests of that reader
   (`src/seqdb/damaged_files_tests.rs`, `src/seqdb/seqid_taxid_damaged_tests.rs`), which run in
   every pull request that changes code under LOSAT/.
