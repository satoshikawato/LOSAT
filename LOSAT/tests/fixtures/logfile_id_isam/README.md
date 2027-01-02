# -logfile that names an id-ISAM file (D41, WQA DECISIONS 78)

What it is: rows of NCBI BLAST+ 2.17.0 runs that `tests/logfile_self_ref.rs`
`id_isam_logfile_rows_equal_ncbi_or_are_refused` repeats with LOSAT. In each row `-logfile` names a file of a
string, GI or TI id-ISAM pair (`.nsi`/`.nsd`, `.nni`/`.nnd`, `.nti`/`.ntd`, protein `.p..`) of the database, or another
file next to it. NCBI opens the log before the database, so a run that looks up that kind of id reads its own log as
the index when the other file of the pair exists (a half pair): SIGSEGV or a wrong answer. LOSAT refuses a run that would
read its log so (exit status 1, "a -logfile file ... that is also an input file read by this run") and changes nothing; every
other run gives NCBI's bytes.

## Origin
- Program: NCBI BLAST+ 2.17.0 (`blastdbcmd`, `blastn`, `blastp`, `psiblast`, `blast_formatter`, `blastdbcheck` of the official
  x64-linux build), run on the local ws host on 2026-12-07 (the rows `n4-str-C-entry-gi` and `*-num` on 2026-12-08) by
  `freeze.py` of line WQA-LOG (outside the repository,
  `web-qa-20261119/fix-d41/probe-c2b2a/`), as `timeout 60 unshare -cn prlimit --as=8589934592 -- env
  BLAST_USAGE_REPORT=false LANG=C HOME=<RUN> <program> <args>`, standard input `/dev/null`, working directory the
  row's fresh run directory `<RUN>`. No network.
- Databases (`db/`): the 2 KB databases of the probe of I-D41a/b (2026-11-30, `makeblastdb -parse_seqids` of three
  nucleotide or protein records, `-blastdb_version 4` or `5`): `n4` (nucleotide, v4, with GIs `1001`..), `n5` (nucleotide,
  v5, LMDB), `p4` (protein, v4), `nogi4` (nucleotide, v4, no GI in any header: `ref|NC_...`), each with the query `q.fa` and
  (n4, n5, p4) the BLAST archive `arch.asn` of a search of that database; `ti/h.nni`, `ti/h.nnd` are the GI ISAM of a
  helper database whose key 5001 is OID 2: `makeblastdb` 2.17.0 writes no TI ISAM, so a TI pair is made by copying
  them as `db.nti`/`db.ntd`. `batch/gi-miss` is an `-entry_batch` file with the bare number `99999`, which is no GI of
  `n4`.

## Rows
`cases.tsv`: `id`, `class`, `form` (the directory of `db/` whose files, `q.fa` and `arch.asn` are copied into `<RUN>`),
`edits`, `argv` (words separated by one space; the program is the first word), `runs` (1 or 2: how many of the two
frozen runs the test repeats).
`edits` (`;` between, `-` = none): `rm:FILE` deletes a file of `<RUN>`; `add:DEST=SRC` copies `db/SRC` to `<RUN>/DEST`;
`filt:FORM` copies the `db.*` files of `db/FORM` to `<RUN>/f/` (a `-filtering_db f/db`); `frm:FILE` deletes `<RUN>/f/FILE`.
Row naming: `<form>-<kind>-<state>-<run>`; state `P` = both files of the pair of `<kind>` absent and the log takes the
index's name, `D` = the same, the log takes the data file's name, `I` = the index absent and the data file present
(the log takes the index's name), `J` = the data file absent and the index present (the log takes the data file's
name), `C` = both files present (a complete pair; the log takes one file's name and is appended to it), `I0`/`J0` =
the same half pair with the log elsewhere (`ctl.log`). A suffix names the id asked: `-acc` an accession, `-gi` the
number `1001` (a GI of `n4`; `nogi4` holds no GI), `-num` the number `99999` (no GI of `n4`).
- `same` (19 rows; in `nogi4-gi-I-search` run 1 makes the log `db.nni`, which completes a GI pair on a database whose
  headers hold no GI; NCBI reads no GI index there, so run 2 runs, and LOSAT does not refuse it, DECISIONS 163): LOSAT
  gives NCBI's exit status, standard output, standard error and log bytes in both runs: pair absent on both sides
  (P/D, including the natural states: a version 4 database has no TI pair, version 5 no string pair), a half pair of a
  kind the run does not look up (`n4-gi-I-entry-acc`, `n4-str-J-entry-gi` (the GI is found, so the string index is not
  looked up), `nogi4-gi-I-search`), a complete string pair that a found GI leaves unread (`n4-str-C-entry-gi`: the log
  is appended to `db.nsi` on both sides, DECISIONS 166), half pairs with the log elsewhere (I0/J0), `-filtering_db`
  whose repeat search reads no id index (`n5-filt-halfpair-nsd`: `-logfile f/db.nsd`, the filtering database has no
  `.nsd`), and `blastn -logfile db.pin|db.pal` on a nucleotide database (`n5-blastn-log-pin`, `-pal`: NCBI never looks
  at them; WSR-R2 r1 M1).
- `refuse` (8 rows): a half pair of the kind the run looks up, including a bare number that is no GI of the database
  (`-num` rows, `-entry` and `-entry_batch ... -get_dups`: NCBI looks it up in the string index after the GI index
  misses, DECISIONS 166), and a file of a complete pair that the run reads as the index (`n4-str-C-entry-num`). NCBI's
  rows stay beside as it gave them (`rc` -11 = SIGSEGV, standard error `timeout: the monitored command dumped core`;
  `n4-str-C-entry-num`: `rc` 1, the entry is not found and the log is appended to the user's `db.nsi`, which NCBI also
  reads as the string index); LOSAT must exit 1 with the refusal naming the file, print nothing on standard output and
  leave every file of `<RUN>` as it was.
- `own` (3 rows, `n4-str-J-search`, `n4-ti-I-search` and `p4-gi-I-search`; `refuse` until pull request 2700, the last
  until `psiblast` too wrote each hit from its own record): a half pair that NCBI's `blastn` or `psiblast` reads to look
  its hits up (`rc` -11 = SIGSEGV, kept beside). LOSAT's writes a hit from its own record and opens no id index, so the
  named file is its log: exit status 0, nothing on standard error, and the standard output of
  `ncbi/n4-ti-I0-search/out1`, NCBI's run of the same search with the log elsewhere, or for `p4-gi-I-search` of
  `ncbi/p4-ti-P-search/out1`: NCBI's `psiblast` with the log elsewhere writes the same bytes as that run of `blastp`
  (2.17.0, 2027-01-03).

## How frozen
Each row ran twice in the same `<RUN>`: run 1 makes the log, run 2 appends to it. `ncbi/<id>/rc` = the two exit
statuses; `out1`, `err1`, `log1` and `out2`, `err2`, `log2` = standard output, standard error and the bytes of the file
named by `-logfile` after the run (no `logN` = NCBI made no such file). The run directory's absolute path is replaced
by `<RUN>` (only the `blastdbcheck` logs contain it). Standard error of the `same` rows is empty.
`p4-gi-I-search` was a row of `blastp`, whose LOSAT looks no hit up by its id since #2709 and reads no id index; it is a
row of `psiblast` since 2027-01-02. NCBI's `psiblast` 2.17.0 was run for it in the same way on that day (Bioconda's
build) and gave the bytes and the exit status of the `blastp` row.
