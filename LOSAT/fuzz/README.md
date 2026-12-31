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
| `seqdb_rps` | profile databases: `.aux`, `.loo`, `.rps`, `.freq`, `.wcounts`, `.obsr` with the volume's index and letters, then a small rpsblast search where they read otherwise than intact, but not where a profile's highest score lies above half of `INT4_MAX` and up to `INT4_MAX` (the overflow checks would report scores that wrap around in the product as in NCBI BLAST+) |
| `seqdb_gi_mask` | GI masks: `.gni`, `.gno`, `.gnd`, the GI index `.nog` or `.pog` of a volume, and the alias file that names the masks |
| `dbindex` | MegaBLAST indexes: `.NN.idx` and `.shd`, their loading by blastn and the search of a small query |
| `asn_document` | ASN.1 text, ASN.1 binary and NCBI XML, as values: the types of the files that the next five targets read, but for search strategies and BLAST XML, and two types that such files hold (`Seq-annot`, `Bioseq`) |
| `asn_pssm` | `-in_pssm` of psiblast and tblastn, the profiles of makeprofiledb |
| `asn_archive` | BLAST archives: blast_formatter in formats 0, 5, 6, 11, 15 and 17, and rpsbproc's readers of archives and of BLAST XML |
| `asn_strategy` | `-import_search_strategy` of blastn, blastp, blastx, tblastn and tblastx |
| `asn_seq_entry` | `-input_type asn1_txt` and `asn1_bin` of makeblastdb with the definition lines that the entries hold (binary, or the text of `CFastaReader`), and its `-mask_data` |
| `defline_ber` | one record of a database's header file |

A target passes when a reader answers with a value or an error. A panic (debug assertions and overflow
checks are on), a hang, an allocation past the limit and a report of the address sanitizer are findings.
The targets and the damaged-input tests of `cargo test` call the same functions (the `exercise_tests.rs`
of each reader's module); `src/fuzz_entry.rs` describes the form of an input. An input of a target that
reads databases changes the files of a fixture and cannot remove one, so a file that is read only where
another is missing is not read: the big-endian mask data (`.?ab`) beside the little-endian (`.?ac`). The
big-endian files of a GI mask (`.gmi`, `.gmo`, `.gmd`) are read on a big-endian machine only.

Not read by the `asn_` targets either:

- delta sequences whose gaps and literals without data state more than 2^26 letters, summed over the
  sequences of an input: makeblastdb allocates the length that they state, as NCBI's does, so the
  allocation is no finding, and `asn_seq_entry` does not expand them;
- a file with a feature table (Seq-table) that states more than 2^18 rows, from that table on: the fuzz
  program refuses it, as LOSAT refuses one of more than 10,000,000 (NCBI's index makes an object for each
  row);
- after the first 16 bad characters of a string that is read from ASN.1 binary or written in ASN.1, its
  messages: each quotes the whole string;
- the second reading of an archive that blast_formatter makes with `-logfile` (`next_request`);
- the merging of the masks read, by sequence (`MaskedRangeSet::insert`): `asn_seq_entry` stops at the
  objects of the mask file.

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

With `LOSAT_FUZZ_COUNT=<file>` in the environment `seqdb_rps` adds a line to the file for each input, and
one for each intact fixture when a process starts: the fixture, then `not-opened`, `intact` (read as the
intact files, no search), `high-scores` (no search), `refused` (the search ended with an error) or `reported`. `sort <file> | uniq -c` tells how many inputs
reached the search in each.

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
   `lmdb_p5` (lookup files alone), `taxdb` and the SQLite files. For `seqdb_rps` it prints the
   search and writes its query; for `dbindex` it writes the database too, whose search of a query of your
   own reads the index. For the targets of one file it writes
   `<dir>/file`; for `asn_pssm`, `asn_archive`, `asn_strategy` and `asn_seq_entry` it prints the command
   that reads it (what follows a `#` is the variant for other files), for the others what the file is.
3. Fix the cause in the reader, and add the damaged file to the damaged-input tests of that reader
   (`src/seqdb/damaged_files_tests.rs`, `src/seqdb/seqid_taxid_damaged_tests.rs`,
   `src/seqdb/gi_mask_damaged_tests.rs`, `src/algorithm/rpsblast/damaged_tests.rs`,
   `src/dbindex/damaged_tests.rs`, `src/report/serial/asn_types/damaged_asn_tests.rs`), which run in
   every pull request that changes code under LOSAT/.
