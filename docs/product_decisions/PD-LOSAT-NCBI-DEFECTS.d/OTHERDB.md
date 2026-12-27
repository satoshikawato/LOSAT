- Date: 2026-12-27
- Entry: exception #2199-2 also for the other kinds of old database in a working directory of
  4095 bytes or more with `BLASTDB` of `.` (also where the configuration file gives the `.`):
  makeprofiledb's databases, nucleotide databases and the index files of `-hash_index`: LOSAT
  removes the whole old database, where NCBI 2.17.0 (probed) leaves some of its index files
  beside the new database and, for an old version 4 database of one volume, does not write that
  it deleted one (decided by the Owner on 2026-12-27 09:08 JST, question Q-DELDB-LONG3B,
  recommended option A, the Owner's words 「推奨通り」; line WQA-LOG item L3-O3O4;
  LOSAT's behaviour unchanged)

## Exception #2199-2: the other kinds of database in a very deep working directory (Owner, 2026-12-27)

On 2026-12-27 at 09:08 JST the Owner answered line WQA-LOG's question card
(`wqa-log/q-deldb-long3b.json` of the line's folder `web-qa-20261119`; the line's record, decision
284) with the words 「推奨通り」 ("as recommended"), so option A of its one question,
Q-DELDB-LONG3B. The approved text is that option A, nothing wider. It keeps LOSAT's behaviour.

The question read 「とても深い作業 folder で古い database を作り直す時、LOSAT が古い file を全部消す動きを、残りの種類の database でも認めますか？」
("when an old database is built again in a very deep working folder, is LOSAT's removal of all the
old files accepted for the remaining kinds of database too?"). Its situation read
「作業 folder の path が 4,095 byte 以上で、環境変数 BLASTDB が「.」の時（設定 file が「.」を指す時も同じです）だけの話です。LOSAT は古い database の file を全部消し、NCBI は索引の file を一部残します。12-25 に、makeblastdb で作る蛋白質の database（分割なし）は「LOSAT のまま記録する」とお答えいただきました。その後の review の実測で、同じ違いが makeprofiledb の database、核酸の database、-hash_index の索引 file にもあると分かりました。」
("this is only about a working folder whose path has 4,095 bytes or more with the environment
variable BLASTDB of `.` (the same where the configuration file names `.`). LOSAT removes all the
files of the old database; NCBI leaves some of the index files. On 12-25 you answered 'record it,
keeping LOSAT's behaviour' for protein databases made by makeblastdb (not split). A later review's
measurement showed the same difference for makeprofiledb's databases, nucleotide databases and the
index files of -hash_index"). Option A read
「12-25 と同じ例外に含めて記録し、test で固定します。LOSAT の動きは変わりません。」 ("record it under
the same exception as on 12-25 and pin it with a test; LOSAT's behaviour does not change"), with
the merit 「どの種類の database でも同じ動きになり、古い索引の file が新しい database の横に残りません。」
("every kind of database behaves the same, and no old index file is left beside the new database")
and the cost 「この場合だけ、残る file と「消した」という message が NCBI と違います。」 ("in this case
only, the files left and the message that the old database was deleted differ from NCBI's"). Not
taken: option B, 「この 3 つの場合は NCBI に合わせ、索引の file を残します。」 ("match NCBI in these three
cases and leave the index files"), for the reason the card gave:
「12-25 にお答えいただいた場合と原因が同じで、B は path の長さだけで動きを変える処理が要るからです。」
("the cause is that of the case answered on 12-25, and B needs code that changes the behaviour by
the length of the path alone"). The exception of 12-25 is Q-DELDB-LONG3's
(`PD-LOSAT-NCBI-DEFECTS.d/2419.md`), which has NCBI's cause.

What NCBI 2.17.0 leaves (the official Linux x64 release, run on 2026-12-27 under `unshare -cn` in a
working directory of 4095 bytes; line WQA-LOG's `fix-d41oa-long3/r1/probe_r1.log`). Each case is an
old database of one volume built again as one volume with `BLASTDB=.` and `-out db`:

| old database | old -> new version | files only NCBI leaves | "Deleted existing" line: NCBI / LOSAT | exit status: NCBI / LOSAT |
|---|---|---|---|---|
| makeprofiledb | 4 -> 5 | `db.psd` `db.psi` | no / yes | 0 / 0 |
| makeprofiledb | 5 -> 5 | none | yes / yes | 0 / 0 |
| makeblastdb, nucleotide, `-parse_seqids` | 5 -> 5 | `db.nog` | yes / yes | 2 / 0 |
| makeblastdb, nucleotide, `-parse_seqids` | 4 -> 4 | `db.nog` `db.nsd` `db.nsi` | no / yes | 2 / 0 |
| makeblastdb, protein, `-hash_index` | 5 -> 5 | `db.phd` `db.phi` `db.pog` | yes / yes | 2 / 0 |

makeblastdb's exit statuses differ as in the case of Q-DELDB-LONG2
(`PD-LOSAT-NCBI-DEFECTS.d/2349.md`): NCBI ends with "File (/db.nin) not found." or
"File (/db.pin) not found." and leaves the old metadata file, LOSAT writes a new one.

Not recorded: an old database of one volume built again as several there. NCBI then leaves the old
`db.phr`, `db.pin` and `db.psq` beside the new volumes (makeblastdb and makeprofiledb, protein,
5 -> 5: `mb-approved-.-old1-new2` and `mp-approved-.-old1-new2` of the probe below). The card does
not name that case.

Test (`LOSAT/tests/makeblastdb_long_cwd.rs`):
`an_old_database_of_every_kind_that_blastdb_dot_finds_is_removed_whole`. It pins today's behaviour
(no fail-before); NCBI's different results are in its comments.

## A database of the output's name in another folder: what NCBI passes over, LOSAT leaves too

This part is no exception: the same pull request makes LOSAT do what NCBI does. A name without a
path separator has a rule of its own in NCBI's look-up (NCBI reference (598d8ae6),
c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:255-259, `m_SkipLocal`): of such a name, and of
each volume that an alias file names, the working directory's volume (its `.pin` or `.nin` file) is
taken before the one beside the database found (831-840), and it is recorded under the directory
that `CDir::GetCwd` gives (845-859). In a working directory of 4095 bytes or more that is the empty
string, so NCBI's name of the volume is `/db`. LOSAT took the database that the search path found
whatever the working directory held.

makeblastdb's `-out` is made absolute, so the rule reaches it only in a working directory of 4095
bytes or more, where a relative name stays relative (`-out ./db` is `-out db` there).
makeprofiledb's `-out` stays as typed. The facts below are NCBI 2.17.0's of 2026-12-27 (line
WQA-LOG's `fix-otherdb/probe/probe_o.base.log`, script `probe_o.py`; case names in parentheses), with
`BLASTDB` naming other folders that hold a `db`:

- The removal, one volume in each folder (`mb-prot-v5-norc-old1-oth1-new1`,
  `mb-prot-v4-norc-old1-oth1-new1`; the same for nucleotide databases, `-parse_seqids` and
  `-hash_index`). The working directory holds an old `db`, `BLASTDB` names a folder with another.
  NCBI removes no file of the other folder's database, and of the working directory's only the LMDB
  files of version 5, which it removes by the name as given; it writes the "Deleted existing" line
  for version 5 and not for version 4. The new database is written, and the run ends with
  "File (/db.pin) not found.", exit status 2 and the old metadata file. LOSAT removed the volume
  files of the other folder's database.
- The removal, two volumes in each folder (`mb-prot-v5-norc-old2-oth2-new1`,
  `mb-prot-v4-norc-old2-oth2-new1`). NCBI removes the other folder's alias file `db.pal` and none
  of its volumes, for which it takes the working directory's `db.00` and `db.01`; it writes the line
  and ends with "No alias or index file found", exit status 2. LOSAT removed the volumes too.
- Where the working directory holds no volume of the same name, the other folder's database is
  removed in both programs, as before (`mb-prot-v5-norc-old1-oth2-new1`,
  `mb-prot-v5-norc-old2-oth1-new1`, `mb-prot-v5-norc-old0-oth1-new1`).
- The metadata file at the end of the build (`BLASTDB=<a>:<b>`, each folder with a `db`). The
  removal takes the one in `<a>`; NCBI's open of the new database then finds the one in `<b>`,
  takes the working directory's new volume in its place and ends with "File (/db.pin) not found.",
  exit status 2, without a metadata file (`mb-prot-v5-norc-old0-oth11-new1`); with several volumes
  and alias files the same with "File (/db.00.pin) not found." (`mb-prot-v5-norc-old0-oth22-new2`).
  LOSAT ended with exit status 0 and a metadata file that described the database in `<b>`.
- makeprofiledb in a working directory named `a:b`, which it can read but which the search path
  splits at its `:` and so does not reach (`mp-coloncwd-old1-oth1-new2`). NCBI takes the working
  directory's own old `db`, removes it and leaves the other folder's; the new database of two
  volumes is built with its alias file, exit status 0. LOSAT left the old `db.pin`, and the run
  ended with exit status 2 at the alias file. The same without `BLASTDB` where the folder `a`, which
  the search path names in its place, holds a `db` too (`c/d` for a working directory `c\d`): NCBI
  removes the working directory's and leaves that one, LOSAT removed that one
  (`probe_o.e.base.log`, `mp-spelled-colon-old1-oth1-new2`, `mp-spelled-backslash-old1-oth1-new2`).

LOSAT's look-up and removal now have the rule (`resolve_one_found`, `Resolver::local_volume`,
`OldDbFiles::passed_over` and `OutputFolder::removal`, `LOSAT/src/seqdb/alias.rs`). In the output's
own folder nothing changes: there LOSAT still removes the whole old database (exceptions #2199-2
and #2199, and the section above), and makeprofiledb still keeps another folder's files that NCBI
removes (exception #2082), as with `-out ./db`, whose path separator makes NCBI skip the working
directory's volume (`mp-dotslash-old1-oth1`).

One thing of NCBI's is not imitated. Having taken `/db` for the volume, NCBI's removal calls
`unlink` on `/db.pin`, `/db.phr` and the other files of that name in the root folder
(`DeleteBlastDb`, c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1573-1585; system calls in
`fix-otherdb/probe/trace_o.log`, where no such file was there), so a run that may write there (as
root) would delete a real database `/db`, which neither the command line nor `BLASTDB` names. LOSAT
removes nothing there. No run as root was made. The Owner's answer above does not cover it.

Tests (`LOSAT/tests/makeblastdb_long_cwd.rs`), which fail without the fix:
`makeblastdb_in_a_long_cwd_leaves_the_database_of_another_folder` (the removal, one volume and
two), `makeblastdb_in_a_long_cwd_does_not_describe_the_database_of_another_folder` (the metadata
file, one volume and alias files) and
`makeprofiledb_in_a_folder_with_a_colon_rebuilds_its_own_database` (`a:b`).
