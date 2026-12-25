- Date: 2026-12-25
- Entry: exception #2199-2 also for makeblastdb and makeprofiledb in a working directory of
  4095 bytes or more, with `BLASTDB` of `.`, over an old database of two volumes there that the
  new build makes of one volume (an old database of version 5 or 4 built at version 5, one of
  version 4 at version 4): LOSAT removes the old second volume's `.phr`, `.pin` and `.psq` files
  (of a version 4 profile database also its `.psd` and `.psi` files, and those of the first
  volume where the new build is of version 5), where NCBI 2.17.0 (probed) looks for them
  through the working directory that it cannot read and leaves them beside the new database;
  makeprofiledb ends with exit status 0 in both programs, makeblastdb with exit status 0 in
  LOSAT and 2 in NCBI (the next entry) (decided by the Owner on 2026-12-25 11:03 JST, question
  Q-DELDB-LONG1, recommended option A, the Owner's words 「推奨通り」; line WQA-LOG item
  D41OA-B4-LONG1; LOSAT's code unchanged)
- Date: 2026-12-25
- Entry: exception #2199 also for makeblastdb in a working directory of 4095 bytes or more,
  with `BLASTDB` of `.`, a fresh build or one over an old database of the output's name, of a
  protein or a nucleotide database, version 5 or 4, of one volume or more: LOSAT ends with exit
  status 0 and writes the metadata file (`db.pjs`, `db.njs`), where NCBI 2.17.0 (probed) writes
  the database files, then ends with "BLAST Database error: Error: File (/db.pin) not found."
  and exit status 2 and writes no metadata file (an old one is left as it was) (decided by the
  Owner on 2026-12-25 11:03 JST, question Q-DELDB-LONG2, recommended option A, the same words;
  option A names no exception number, and line WQA-LOG files the case under #2199,
  Owner-delegated; line WQA-LOG item D41OA-B4-LONG2; LOSAT's code unchanged)

## Exceptions #2199-2 and #2199: a working directory of 4095 bytes or more with `BLASTDB` of `.` (Owner, 2026-12-25)

On 2026-12-25 at 11:03 JST the Owner answered line WQA-LOG's question card
(`wqa-log/q-deldb-long1.json` of the line's folder `web-qa-20261119`; a copy and the answer in
`qbatch-20261225-wqalog-long/card.json` and `ANSWERS.md`; line WQA-LOG's record, decision 275)
with the words 「推奨通り」 ("as recommended"), so option A of its two questions, Q-DELDB-LONG1 and
Q-DELDB-LONG2. The approved text of each question is its option A, nothing wider. Both keep
LOSAT's behaviour and record it under the exceptions of `PD-LOSAT-NCBI-DEFECTS.d/2199.md`
(Q-DELDB-DEP=A, 2026-12-22 15:03 JST); they change no code.

The NCBI programs are the official Linux x64 release of NCBI BLAST+ 2.17.0. File names are
relative to the database's folder; `x.{a,b}` stands for `x.a` and `x.b`. The probes of
2026-12-24 (line WQA-LOG's `fix-d41oa-rec/probe-long1.md` and `probe-long2.md`; scripts, the full
output with each command, and the raw bytes and straces in `fix-d41oa-rec/logs/probe-long1/` and
`fix-d41oa-rec/logs/probe-long2/`) ran NCBI's programs and a LOSAT build whose database sources
equal those of dev 9b0a42b100, locally, as `fix-d41oa/probe/probe_f4.py` does: the old database
built in a short folder, the folder renamed to a path of 4095 bytes, the new build run there with
`BLASTDB=.` under `unshare -cn`, the folder renamed back and listed, and NCBI's `blastdbcmd -db db
-dbtype <type> -info` run in it at its short path without `BLASTDB`. Inputs: for makeblastdb two
proteins (or two nucleotide sequences) of 30 letters, two volumes with `-max_file_sz 40B`; for
makeprofiledb the profiles `c1.smp` and `c2.smp` of `LOSAT/tests/fixtures/makeprofiledb/in/`, two
volumes with `-max_smp_vol 2`.

### Q-DELDB-LONG1: an old database of two volumes built again as one, under exception #2199-2

The question read 「作業 folder の path が 4095 byte 以上で BLASTDB（DB を探す folder を指す環境変数）=. の時、2 巻の古い DB（BLAST の検索用データベース（makeblastdb・makeprofiledb が作る file の組）） を 1 巻の新しい DB で作り直すと、NCBI は古い 2 つ目の巻の file を残し、LOSAT は消します。この差も 12-22 の例外の 2 つ目（古い DB の folder の巻だけを消す）に含めて記録しますか？」
("when the working folder's path has 4095 bytes or more and `BLASTDB`, the environment variable
that names the folders where databases are looked for, is `.`, and an old database of two
volumes is built again as a new one of one volume, NCBI leaves the files of the old second
volume and LOSAT removes them; is this difference also recorded under the second exception of
12-22, removing only the volumes in the old database's folder?"). Option A read
「2 つ目の例外に含めて記録し、この場合（version 5 と 4、2 つの program）を test で固定します。code は変えません。」
("record it under the second exception and pin this case, versions 5 and 4 and the two
programs, with a test; the code does not change"), with the merit
「古い DB の file が新しい DB の横に残りません。12-22・12-24 の答えと同じ 1 つの規則のままです。」 ("files of the
old database are not left beside the new one; it stays the one rule of the answers of 12-22 and
12-24") and the cost 「NCBI と残る file が違います（とても深い folder で巻の数を減らして作り直す時だけ）。」 ("the
files left differ from NCBI's, only when a database is built again with fewer volumes in a very
deep folder"). Not taken: option B, 「NCBI に合わせ、この場合だけ古い 2 つ目の巻の file を残します。」
("match NCBI and leave the files of the old second volume in this case only"), for the reason
the card gave: 「Q-DELDB-LONG=A と同じ原因の別の場合で、NCBI に合わせると深さだけで動きを変える特別な道が要るからです。」
("another case of the same cause as Q-DELDB-LONG=A, and matching NCBI needs a special path that
changes the behaviour by the depth alone").

The card of Q-DELDB-LONG (`PD-LOSAT-NCBI-DEFECTS.d/2322.md`) described a version 4 database
built again as two volumes only, and its cost said 「とても深い folder で version 4 の DB を作り直す時だけ」
("only when a version 4 database is built again in a very deep folder"); this card's situation
says that with a new database of one volume the difference comes with version 5 too, of the same
cause.

NCBI (NCBI reference (598d8ae6)): the removal (`DeleteBlastDb`,
c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590) finds `db` through the `.` of the
search path, removes the alias file and the LMDB files of the name (and makeprofiledb's
`s_DeleteMakeprofileDb`, c++/src/app/blastdb/makeprofiledb.cpp:689-715, the RPS files of the
volumes), and looks for the volumes that the alias file names in the working directory first
(`CSeqDBAliasNode::x_ExpandAliases`, c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-849),
whose name `CDir::GetCwd` does not read: the strace shows `unlink("/db.01.pin")` and the other
volume files of `/db.00` and `/db.01` ending with ENOENT. The new build of one volume, written as
`db.00` and renamed to `db` (c++/src/objtools/blast/seqdb_writer/writedb_volume.cpp:65,
writedb_impl.cpp:344-346, writedb_files.cpp:267-277), takes the files of `db.00` that it writes;
the old `db.01` files stay.
After every run the new database opens (`-info`, exit status 0).

| program, case | NCBI's exit status | files only NCBI's run leaves |
|---|---|---|
| makeprofiledb, old version 5, new version 5 | 0 | `db.01.{phr,pin,psq}` |
| makeprofiledb, old version 4, new version 5 | 0 | `db.00.{psd,psi}` `db.01.{phr,pin,psd,psi,psq}` |
| makeprofiledb, old version 4, new version 4 | 0 | `db.01.{phr,pin,psd,psi,psq}` |
| makeblastdb, old version 5, new version 5 | 2 | `db.01.{phr,pin,psq}` |
| makeblastdb, old version 4, new version 5 | 2 | `db.01.{phr,pin,psq}` |
| makeblastdb, old version 4, new version 4 | 2 | `db.01.{phr,pin,psq}` |

Each run writes "Deleted existing BLAST database with identical name." (makeprofiledb) or
"Deleted existing Protein BLAST database named db" (makeblastdb) in both programs. LOSAT ends
each with exit status 0 and no message, and the folder holds the files of the new database only;
makeblastdb's exit status 2 is the next section's. LOSAT looks for the alias file's volumes beside
the alias file (`find_volume_paths`, `LOSAT/src/seqdb/alias.rs`), the rule of exception #2199-2,
so it removes the old database whole. In the controls with a new database of two volumes,
makeblastdb leaves the same files in both programs (its exit status is the next section's), and
makeprofiledb ends with exit status 2 and "BLASTDB alias file creation failed" in both, with the
same files but for the `.psd` and `.psi` files of version 4, case B4-f4 of
`PD-LOSAT-NCBI-DEFECTS.d/2322.md`.

Tests (`LOSAT/tests/makeblastdb_long_cwd.rs`):
`makeprofiledb_in_a_long_cwd_rebuilds_as_one_volume_the_database_that_blastdb_dot_finds` and
`makeblastdb_in_a_long_cwd_rebuilds_as_one_volume_the_database_that_blastdb_dot_finds`, the three
cases of the table for each program: LOSAT's exit status 0, the "Deleted" line, nothing on the
standard error, the files of the new database and no other, and `blastdbcmd -info`; the
makeblastdb test also checks the new `db.pjs` (the next section).

### Q-DELDB-LONG2: makeblastdb's metadata file with `BLASTDB` of `.`, under exception #2199

The question read 「作業 folder の path が 4095 byte 以上で BLASTDB（DB を探す folder を指す環境変数）=. の時、makeblastdb は NCBI では DB（BLAST の検索用データベース（makeblastdb・makeprofiledb が作る file の組）） の file を作った後にエラーで終わり（終了コード 2）、DB の情報の file（db.pjs）を書きません。LOSAT は終了コード 0 で db.pjs も書きます。この差を、12-24 に答えていただいた空白を含む folder の場合と同じく、NCBI の欠陥の例外として記録しますか？」
("when the working folder's path has 4095 bytes or more and `BLASTDB` is `.`, NCBI's makeblastdb
ends with an error, exit status 2, after it writes the database files, and does not write the
database's information file `db.pjs`; LOSAT ends with exit status 0 and writes `db.pjs` too; is
this difference recorded as an NCBI-defect exception, like the case of a folder with a space
answered on 12-24?"). Option A read
「今のまま（終了コード 0、db.pjs も書く）とし、NCBI の欠陥の例外として記録し、誤った 2 か所の文を直し、test で固定し、manual に 1 行足します。code は変えません。」
("keep it as it is, exit status 0 with `db.pjs` written; record it as an NCBI-defect exception,
correct the two untrue sentences, pin it with a test and add one row to the manual; the code does
not change"), with the merit
「作れた DB が成功として終わり、DB の情報の file もそろいます。12-24 の Q-DELDB-FRESH=A と同じ扱いになります。」 ("a
database that was built ends as a success, with its information file; the same treatment as
Q-DELDB-FRESH=A of 12-24"; the card glossed Q-DELDB-FRESH at length) and the cost
「NCBI と終了コード（0 と 2）、エラーの表示、file 1 つ（db.pjs）が違います（とても深い folder で BLASTDB=. の時だけ）。」
("the exit status, 0 against 2, the error message and one file, `db.pjs`, differ from NCBI's, only
in a very deep folder with `BLASTDB=.`"). Not taken: option B,
「NCBI と同じく、DB の file を作った後に LOSAT の言葉でエラーを出して終了コード 2 で終わり、db.pjs を書かないようにします。」
("as NCBI does, end with an error in LOSAT's words and exit status 2 after the database files are
written, and do not write `db.pjs`"), for the reason the card gave:
「12-24 に同じ形の差（作った後に NCBI だけ終了コード 2、db.pjs なし）を Q-DELDB-FRESH=A で例外と認めたので、同じ扱いにするのが一貫します。」
("a difference of the same form, NCBI alone ending with exit status 2 after the build and without
`db.pjs`, was approved as an exception by Q-DELDB-FRESH=A on 12-24, so treating this one the same
way is consistent").

Option A names no exception number. Line WQA-LOG files the case under exception #2199, where
`PD-LOSAT-NCBI-DEFECTS.d/2322.md` records Q-DELDB-FRESH, the case that the question and the
reason compare it to; the cause is not #2199's (`SeqDB_SplitQuoted`) but the working directory
that NCBI cannot read, given below. The placement is the line's reading of option A, not the
Owner's words (Owner-delegated, standing instruction 2026-09-29, restated 2026-10-07).

NCBI (NCBI reference (598d8ae6)): makeblastdb writes the metadata file only after it opens the
new database by its name (`CSeqDB`, c++/src/app/blastdb/makeblastdb.cpp:1296-1310). `CDir::GetCwd`
(c++/src/corelib/ncbifile.cpp:3708-3716) calls `getcwd` with a buffer of 4095 bytes, which fails
(ERANGE) for a working directory of 4095 bytes or more, and gives an empty name. With `BLASTDB`
of `.` the open finds `./db.pin` through the search path's `.`, then looks for the volume as
`/db.pin` (the strace of `probe-long2.md`: `stat("./db.pin")` = 0, `stat("db.pin")` = 0,
`stat("/db.pin")` ENOENT), and the open of the volume's file throws "Error: File (/db.pin) not
found." (c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:122-128), which makeblastdb writes as
"BLAST Database error: Error: File (/db.pin) not found." and ends with exit status 2, before the
metadata file.

Probe (`probe-long2.md`): fresh builds, a protein and a nucleotide database, version 5 and 4, one
volume and two: in all eight NCBI writes the database files (names and sizes as LOSAT's), then
that message (`/db.pin`, `/db.nin`, `/db.00.pin` or `/db.00.nin`) and exit status 2, and no
`db.pjs` (`db.njs`); LOSAT ends with exit status 0, no message, the same files and the metadata
file; NCBI's `-info` opens either program's database. Over an old database (`probe-long1.md`, the
three makeblastdb cases of the table above and the two with a new database of two volumes) NCBI
ends the same and leaves the old `db.pjs` (its description still the old title), and LOSAT ends
with exit status 0 and a new `db.pjs`. Not a departure: with `BLASTDB` unset or naming the working
directory by its absolute path, both programs end with "No alias or index file found for protein
database [db] in search path [...]" and exit status 2 (LOSAT in its own words), without the
metadata file; makeprofiledb's fresh builds there end alike in both programs.

LOSAT: makeblastdb opens the new database for the metadata file along the same search path and
reads its volumes where the search path found them, so in this working directory it writes the
metadata file (`write_metadata_file`, `LOSAT/src/writedb/metadata.rs`) and ends with exit status 0.

Tests (`LOSAT/tests/makeblastdb_long_cwd.rs`): `makeblastdb_in_a_long_cwd_with_blastdb_dot_ends_with_its_metadata`,
a fresh protein database of version 5 and one volume and a nucleotide one of version 4 and two
volumes (between them each molecule type, version and number of volumes of the probe): exit
status 0, the log, nothing on the standard error, the files with `db.pjs` (`db.njs`) and the
metadata's description and version; over an old database,
`makeblastdb_in_a_long_cwd_rebuilds_as_one_volume_the_database_that_blastdb_dot_finds` (above): a
new `db.pjs` with the new description. With `BLASTDB` unset,
`a_working_directory_ncbi_does_not_read_leaves_the_name_relative` keeps NCBI's exit status 2.
The manual's row for this case (`docs/manual/src/differences.md` and `programs/makeblastdb.md`, as
Q-DELDB-FRESH's) is in the same pull request, written by the line's documentation job.
