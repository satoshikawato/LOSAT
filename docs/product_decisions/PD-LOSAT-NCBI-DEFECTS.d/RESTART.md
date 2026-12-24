- Date: 2026-12-24
- Entry: exception #RESTART, makeblastdb and makeprofiledb over an old database whose alias file
  names a volume, by a relative name, that is neither beside the alias file nor in the working
  directory, where a folder of `BLASTDB` (or of the registry's `[BLAST] BLASTDB`) holds files of
  that name (another database's): LOSAT removes the old database's own files (its other volumes
  and its alias file), keeps the files found along `BLASTDB` byte for byte, and ends with exit
  status 0 with a new database that opens, whatever its count of volumes, where NCBI 2.17.0
  (makeblastdb probed, makeprofiledb by its code) restarts the name along the search path and
  unlinks the files that it finds there with the old ones (decided by the Owner on 2026-12-24
  09:3x JST, question Q-DELDB-RESTART, recommended option A, the Owner's words
  「Q-2224-BX=A Q-DELDB-LONG=A Q-DELDB-MKPDB=A Q-DELDB-RESTART=A Q-DELDB-FRESH=A」; line WQA-LOG item
  D41OA-B4-RESTART)

## Exception #RESTART: a missing volume's name restarted along the search path (Owner, 2026-12-24)

On 2026-12-24 at 09:3x JST the Owner answered line WQA-LOG's question card (`wqa-log/q-batch-33.json`
of the line's folder `web-qa-20261119`, whose question Q-DELDB-RESTART is also
`wqa-log/q-deldb-restart.json`; a copy and the answer in `qbatch-20261224-wqalog/card.json` and
`ANSWERS.md`; line WQA-LOG's record, decision 271) with the words
「Q-2224-BX=A Q-DELDB-LONG=A Q-DELDB-MKPDB=A Q-DELDB-RESTART=A Q-DELDB-FRESH=A」. The approved text is
option A of Q-DELDB-RESTART, nothing wider. The other four answers are recorded in
`PD-LOSAT-NCBI-DEFECTS.d/2322.md` (three) and in `#2224` (Q-2224-BX, a P4 exception of that pull
request only).

The question read 「makeblastdb・makeprofiledb で古い DB を作り直す時、古い DB の巻（db.00 など）がその folder にも作業 folder
にも無く、BLASTDB（DB を探す場所の設定）側の別の folder に同じ名前の file がある場合、NCBI はそれを消します。LOSAT もそれを消しますか？」
("when makeblastdb or makeprofiledb builds an old database again and a volume of the old database,
such as `db.00`, is neither in its folder nor in the working folder, while another folder on the
`BLASTDB` side, the setting of where databases are looked for, has a file of the same name, NCBI
removes it. Does LOSAT remove it too?"). Option A read
「BLASTDB 側の別の DB の file は残し、b の古い file（db.01・db.02・db.pal）は消して終了コード 0 で終わり、新しい DB が開けるようにします。
NCBI の欠陥の例外に 1 件足します（#2199-2 と同じ考え）。」 ("keep the files of the other database on the
`BLASTDB` side, remove `b`'s old files, `db.01`, `db.02` and `db.pal`, end with exit status 0 and
let the new database open; add one NCBI-defect exception, the same idea as #2199-2"), with the merit
「ユーザーが名前を挙げていない folder のデータが消えません（12-10 の Q-D41-OA=A、12-22 の Q-DELDB-DEP=A と同じ理由）。新しい DB も開けます。」
("the data of a folder that the user did not name is not removed, the same reason as Q-D41-OA=A of
12-10 and Q-DELDB-DEP=A of 12-22; the new database opens too") and the cost
「NCBI と、残る file が 1 点違います（BLASTDB 側の 3 file）。」 ("the files left differ from NCBI's in one
point, the three files on the `BLASTDB` side"). Not taken: option B,
「NCBI と同じく、BLASTDB 側の別の DB の file も消します。」 ("as NCBI, remove the files of the other database
on the `BLASTDB` side too"), whose cost the card gave as
「ユーザーが名前を挙げていない folder の別の DB が壊れます。」 ("another database in a folder that the user did
not name is broken"). The card's reason for A:
「12-10・12-22 の答えと同じく、名前を挙げていない folder のデータを消さないためです。どちらでも今の結果（新しい DB が 1 巻（-gi_mask なし）の時: makeblastdb は作った後に終了コード 2 で終わり新しい DB が隠れる、makeprofiledb は古い b/db.pal が新しい巻を隠す）は直ります。」
("as in the answers of 12-10 and 12-22, not to remove data of a folder that was not named; either
option fixes the current result, where with a new database of one volume, without `-gi_mask`,
makeblastdb ends with exit status 2 after the build and the new database is hidden, and
makeprofiledb's old `b/db.pal` hides the new volume"). Option A names `b`'s files of the probe's
layout; the rule as written here (the old database's own files, those found along the working
directory included, removed; those found along `BLASTDB` kept) is the line's reading of it for any
layout (Owner-delegated, standing instruction 2026-09-29, restated 2026-10-07).

### What NCBI does

`DeleteBlastDb` (c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1593) lists the old database
with `CSeqDB::FindVolumePaths`. For each name that an alias file names, `x_ExpandAliases`
(seqdbalias.cpp:831-848) takes the working directory's volume of that name first, then the one
beside the alias file; a name found in neither is looked for again along the whole search path,
the working directory, `BLASTDB` and the registry's `[BLAST] BLASTDB` (`FindBlastDBPath`,
seqdbalias.cpp:877-917), and what that finds, an index file or an alias file with its tree, joins
the listing. The removal then unlinks each listed volume's files and the alias files. Where the
restart finds nothing, the listing throws, `DeleteBlastDb` has removed only the LMDB files of the
name (makeprofiledb also its RPS files, by the name, up to the first missing volume number:
makeprofiledb.cpp:689-710), and the build goes on.

### What LOSAT does

`find_volume_paths` (`LOSAT/src/seqdb/alias.rs`) restarts such a name along the same search path
(`Noted::restart`). What the restart finds by the name's spelling, along the working directory's
part of the path, joins the listing, as NCBI's; what it finds along `BLASTDB` or the registry's
entry is set apart (`OldDbFiles::restarted`), and the removal takes of it only the files in the
output's folder; it keeps the others, which the run's later look-ups take for absent, as NCBI's
run finds them gone (`OutputFolder::removal`). The old alias file and the volumes beside it are
removed, so the build ends with exit status 0 and the new database opens, of one volume or of
several, in both programs. Where the restart finds nothing, LOSAT's listing fails as NCBI's does
and each program ends as NCBI's (below).

Not covered:

- A restart that finds the name along the working directory's part of the search path (a name
  with a folder in it, or an alias file of that name in the working directory, which the look-up
  of the working directory's volume of exception #2199-2 does not take) removes what it finds, as
  NCBI's does: option A names the files on the `BLASTDB` side only, and exception #2199-2 covers
  the working directory's volumes that NCBI takes first.
- An alias file found by the restart along `BLASTDB` is set apart with its whole tree; of its
  files only those in the output's folder are removed.
- No folder of the search path holds the name (no `BLASTDB`, probe case P1ctl): LOSAT ends as
  NCBI does, unchanged by this exception. makeblastdb removes only the LMDB files and writes
  "Deleted existing ... BLAST database named ...", and a new database of one volume (without
  `-gi_mask`) ends with exit status 2 at the old alias file ("Could not find volume or alias file
  (db.00) referenced in alias file (...)"), the old alias file and volumes `db.01`, `db.02` left;
  makeprofiledb removes the RPS and LMDB files of the old volumes, writes no line, and ends with
  exit status 0, the old alias file hiding a new database of one volume. One volume with
  `-gi_mask` stays exception 25.

### Evidence

Probe P-D41OA-TOTr1 (2026-12-23, ws, the official Linux x64 release of NCBI BLAST+ 2.17.0; line
WQA-LOG's `fix-d41oa-tot/probe-r1.md`, cases P1 and P1ctl; script `fix-d41oa-tot/scripts/probe_r1.sh`;
raw logs `fix-d41oa-tot/logs/probe-r1/p1.txt` and `p1ctl.txt`, with the strace of each build's
unlinks in `p1.build.st` and `p1ctl.build.st`). Layout: in a case folder, `w/b/db` an old protein
database of three volumes (`makeblastdb -in A.fa -dbtype prot -out db -title oldA -max_file_sz
1KB` run in `w/b`; A three sequences of 600 residues) whose `db.00.{phr,pin,psq}` were then
removed, and in `x` another database of three volumes (O, three of 700, `-title otherO`) whose
`db.pal` was removed; `w` holds no `db.*`. Then `makeblastdb -in C.fa -dbtype prot -out b/db
-title newC` run in `w` (C two sequences of 60 residues), with `BLASTDB=<case>/x` (P1) or without
it (P1ctl).

- P1: exit status 0, an empty standard error, "Deleted existing Protein BLAST database named ..."
  on the standard output. NCBI unlinked `b/db.{pdb,pot,ptf,pto}`, `x/db.00.{pin,phr,psq}` (the
  restart's find, the other database's), `b/db.01.{pin,phr,psq}`, `b/db.02.{pin,phr,psq}` and
  `b/db.pal`; `b` then held the 8 files of the new database, `x` the rest of the other's, and
  `blastdbcmd -db db -info` in `b` ended with exit status 0 ("newC", 2 sequences, 120 residues).
- P1ctl: exit status 2 and "BLAST Database error: Could not find volume or alias file (db.00)
  referenced in alias file (<case>/w/b/db)." on the standard error after the build; NCBI unlinked
  only `b/db.{pdb,pot,ptf,pto}`, and `b` kept `db.pal` and `db.01`, `db.02` beside the new files.

makeprofiledb runs `DeleteBlastDb` after its RPS removals (makeprofiledb.cpp:689-715), so its
listing is the same; it was read in NCBI's code, not probed.

Tests: in `LOSAT/tests/makeblastdb_kept_volumes.rs`,
`a_volume_found_only_along_blastdb_is_kept_and_one_new_volume_opens` (P1: exit status 0, `b`
holding the 8 new files, `x` byte for byte, `-info` in `b`),
`a_volume_found_only_along_blastdb_is_kept_and_two_new_volumes_open` (the same with a new database
of two volumes, `b/db.02` gone) and `a_volume_found_nowhere_leaves_the_old_alias_file_as_ncbi_does`
(P1ctl: NCBI's exit status and message, `b`'s old alias file and volumes and `x` unchanged); in
`LOSAT/tests/makeprofiledb_fixtures.rs`,
`makeprofiledb_keeps_what_the_restart_of_a_missing_volume_finds_along_blastdb` (the three cases for
makeprofiledb: one and two new volumes with `BLASTDB`, one without). Library tests:
`the_removal_keeps_what_the_restart_found_outside_the_output_s_folder`
(`LOSAT/src/seqdb/alias_tests.rs`) and `volumes_to_remove_are_those_beside_the_alias_file`
(`LOSAT/src/seqdb/tests.rs`: a volume and an alias file found along `BLASTDB` set apart, a volume
of the working directory joining the listing).
