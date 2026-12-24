- Date: 2026-12-24
- Entry: exception #2199-2 also for makeprofiledb in a working directory of 4095 bytes or more,
  with `BLASTDB` of `.`, over an old version 4 profile database of two volumes there (case B4-f4):
  LOSAT removes the old volumes' `.psd` and `.psi` files too, where NCBI 2.17.0 (probed) looks for
  them through the working directory that it cannot read and leaves them; both end with exit
  status 2 and the same messages (decided by the Owner on 2026-12-24 09:3x JST, question
  Q-DELDB-LONG, recommended option A, the Owner's words
  「Q-2224-BX=A Q-DELDB-LONG=A Q-DELDB-MKPDB=A Q-DELDB-RESTART=A Q-DELDB-FRESH=A」; line WQA-LOG item
  D41OA-B4-LONG; LOSAT's code unchanged)
- Date: 2026-12-24
- Entry: exception #2199 also for makeprofiledb over an existing database of the output's name
  where `-out` as typed has a space or a `"` and the old or the new database has two volumes:
  LOSAT removes the whole old database and writes "Deleted existing BLAST database with identical
  name.", where NCBI 2.17.0 (probed) removes only a part of it; an old database of two volumes
  and a new one of one: both end with exit status 0, NCBI without the line and with the old alias
  file and second volume left, so the new database does not open, LOSAT's opens; one old volume
  and two new: both end with exit status 2 and the same messages, NCBI leaving the old volume's
  `.phr`, `.pin` and `.psq` files; two and two: the same files, the line from LOSAT alone
  (decided by the Owner on 2026-12-24 09:3x JST, question Q-DELDB-MKPDB, recommended option A,
  the same words; line WQA-LOG item D41OA-B4-P1; LOSAT's code unchanged)
- Date: 2026-12-24
- Entry: exception #2199 also for a fresh makeblastdb build, with no old database of the
  output's name, where the absolute output name has a `"` (from the working directory or from
  `-out`) or a space (from the working directory): LOSAT ends with exit status 0 and writes the
  metadata file (`db.pjs`, `db.njs`), where NCBI 2.17.0 (probed) writes the database files, then
  ends with "No alias or index file found" and exit status 2 and writes no metadata file
  (decided by the Owner on 2026-12-24 09:3x JST, question Q-DELDB-FRESH, recommended option A,
  the same words; line WQA-LOG item D41OA-B4-O1; LOSAT's code unchanged)

## Exceptions #2199 and #2199-2: three more cases (Owner, 2026-12-24)

On 2026-12-24 at 09:3x JST the Owner answered line WQA-LOG's question card (`wqa-log/q-batch-33.json`
of the line's folder `web-qa-20261119`; a copy and the answer in `qbatch-20261224-wqalog/card.json`
and `ANSWERS.md`; line WQA-LOG's record, decision 271) with the words
「Q-2224-BX=A Q-DELDB-LONG=A Q-DELDB-MKPDB=A Q-DELDB-RESTART=A Q-DELDB-FRESH=A」. The approved text of
each question is its option A, nothing wider. Three of the answers keep LOSAT's behaviour and record
it under the exceptions of `PD-LOSAT-NCBI-DEFECTS.d/2199.md` (Q-DELDB-DEP=A, 2026-12-22 15:03 JST);
they change no code. Q-2224-BX was a P4 exception of `#2224` only, and Q-DELDB-RESTART (item
D41OA-B4-RESTART) is a new exception with a code change of its own pull request: neither is
recorded here.

The NCBI program is the official Linux x64 release of NCBI BLAST+ 2.17.0 on ws. File names are
relative to the database's folder; `x.{a,b}` stands for `x.a` and `x.b`.

### Q-DELDB-LONG: case B4-f4 under exception #2199-2

The question read 「4095 byte 以上のとても深い作業 folder で makeprofiledb が古い DB を作り直す時の NCBI との差も、15:03 に答えていただいた例外の 2 つ目（古い DB の folder の巻だけを消す）に含めて記録しますか？」
("in a very deep working folder of 4095 bytes or more, when makeprofiledb builds an old database
again, is its difference from NCBI also recorded under the second exception answered at 15:03,
removing only the volumes in the old database's folder?"). Option A read
「2 つ目の例外に含めて記録し、この場合を test で固定します（code は変えません）。」 ("record it under the second
exception and pin the case with a test; the code does not change"), with the merit
「古い DB の file が新しい DB の横に残りません。15:03 の例外と同じ 1 つの規則のままです。」 ("files of the old
database are not left beside the new one; it stays the one rule of the 15:03 exception") and the
cost 「NCBI と残る file が 1 点違います（とても深い folder で version 4 の DB を作り直す時だけ）。」 ("the files left
differ from NCBI's in one point, only when a version 4 database is built again in a very deep
folder"). Not taken: option B, 「NCBI に合わせ、この場合だけ .psd・.psi を残します。」 ("match NCBI and leave
`.psd` and `.psi` in this case only"), for the reason the card gave:
「15:03 の例外と同じ規則の別の場合で、NCBI に合わせると深さだけで動きを変える特別な道が要るからです。」 ("another
case of the same rule as the 15:03 exception, and matching NCBI needs a special path that changes
the behaviour by the depth alone").

Probe of 2026-12-14 (line WQA-LOG's `fix-d41oa/logs/probe-ncbi-f4.log`, case B4; raw bytes
`fix-d41oa/logs/probe-f4-raw/B4.out`, `B4.err`; script `fix-d41oa/probe/probe_f4.py`): an old version 4
profile database `db` of two volumes (`makeprofiledb -in l.lst -blastdb_version 4 -out db
-max_smp_vol 2 -title old`, two profiles) in a working directory of 4095 bytes, then
`makeprofiledb -in l.lst -out db -max_smp_vol 2` there with `BLASTDB=.`. NCBI ends with exit status
2, "Deleted existing BLAST database with identical name." on the standard output and "Error: ERROR:
BLASTDB alias file creation failed.  Some referenced files may be missing" on the standard error.
Before the run the folder held `db.00.{aux,freq,loo,phr,pin,psd,psi,psq,rps}`, the same of `db.01`,
and `db.pal`; after it `db.00.{pdb,phr,pin,pog,pos,pot,psd,psi,psq,ptf,pto}` and the same of
`db.01`: the old `.psd` and `.psi` files, which the new version 5 build does not write, stay. As in
case B5-f4 (`PD-LOSAT-NCBI-DEFECTS.d/2082.md`, Evidence), NCBI's removal takes the alias file and
looks for the volume files through the working directory that `CDir::GetCwd` does not read (as
`/db.00`); the new build writes its files over the others. LOSAT looks for the alias file's volumes
beside the alias file (`find_volume_paths`, `LOSAT/src/seqdb/alias.rs`), the rule of exception
#2199-2, so it removes the old database whole, `.psd` and `.psi` included, and ends with NCBI's
exit status and messages; the files after its run are `db.00.{pdb,phr,pin,pog,pos,pot,psq,ptf,pto}`
and the same of `db.01`.

Test: `makeprofiledb_in_a_long_cwd_removes_the_database_that_blastdb_dot_finds`
(`LOSAT/tests/makeblastdb_long_cwd.rs`), which ran case B5-f4 and now runs B4-f4 too: exit status 2,
the two messages, and the 18 files above, no `.psd` or `.psi` among them.

### Q-DELDB-MKPDB: makeprofiledb under exception #2199

The question read 「makeprofiledb の -out に空白か " を書いて、同じ名前の古い DB を作り直す時の NCBI との差も、15:03 の例外（Q-DELDB-DEP=A）と同じく「NCBI の欠陥の例外」として記録しますか？」
("when a space or a `"` is written in makeprofiledb's `-out` and an old database of the same name is
built again, is its difference from NCBI also recorded as an NCBI-defect exception, like the
exception of 15:03, Q-DELDB-DEP=A?"). Option A read
「今の動きのまま、makeprofiledb の 3 つの場合を NCBI の欠陥の例外として記録し、test で固定します（code は変えません）。」
("keep the current behaviour, record the three cases of makeprofiledb as NCBI-defect exceptions
and pin them with tests; the code does not change"), with the merit
「(1) の場合、作り直した DB が古い file に隠されず、開けます。15:03 の例外と同じ考えです。」 ("in case (1) the
rebuilt database is not hidden by old files and opens; the same idea as the 15:03 exception") and
the cost 「NCBI と、残る file と標準出力の 1 行が違います（-out に空白か " を書き、2 巻が関わる時だけ）。」 ("the
files left and one line of the standard output differ from NCBI's, only when a space or a `"` is
written in `-out` and two volumes are involved"). Not taken: option B,
「NCBI に合わせ、この場合は古い DB の一部だけを消し、古い DB が 2 巻の時は消した旨の 1 行も出しません。」 ("match
NCBI: remove only a part of the old database here, and when the old database has two volumes do not
write the line that says it was removed either"), for the reason the card gave:
「NCBI に合わせると、作り直した DB が開けない状態を持ち込むからです。15:03 の例外と同じ理由です。」 ("matching NCBI
brings in a rebuilt database that does not open; the same reason as the 15:03 exception").

`PD-LOSAT-NCBI-DEFECTS.d/2199.md` ("Not part of this exception: makeprofiledb") gives both programs'
source for these cases: the name is `-out` as typed, NCBI's removal tokenizes it at the space or the
`"` and leaves the volume and alias files, and a build of several volumes fails at its own alias
file in both programs. Probe P-D41OA-P1 of 2026-12-22 (line WQA-LOG's `fix-d41oa-b4/probe-p1.md`; raw
bytes, listings and `results.json` in `fix-d41oa-b4/logs/probe-p1/raw/`, script
`fix-d41oa-b4/logs/probe-p1/p1.py`; NCBI 2.17.0 and LOSAT v0.2.0, whose removal code is dev's):
two profiles, an old database titled `old` built in a plain folder (one volume by default, two with
`-max_smp_vol 2`) and copied to the folder `my data` or `my"data`, then `makeprofiledb -in l.lst
-out <name> -title newC` (`-max_smp_vol 2` for a new database of two volumes) run in the folder
above, with the name `'my data/db'` (case 1), `'my"data/db'` (case 2) or `"$PWD/my data/db"` (case 4).
In each of the three names:

- Old database of two volumes, new of one: NCBI ends with exit status 0 and writes nothing to
  either stream; it removes `db.00.{aux,freq,loo,pdb,phr,pin,pos,pot,psq,ptf,pto,rps}` and
  `db.01.{aux,freq,loo,pdb,pos,pot,ptf,pto,rps}` and leaves `db.01.{phr,pin,psq}` and `db.pal`; the
  new `db.*` volume is written beside them and `blastdbcmd -info` ends with exit status 2 ("Could
  not find volume or alias file (db.00) referenced in alias file"). LOSAT ends with exit status 0,
  writes "Deleted existing BLAST database with identical name.", removes every old file, and the
  new database opens (newC, 2 sequences, 40 residues).
- Old database of one volume, new of two: both end with exit status 2, "Deleted existing BLAST
  database with identical name." and "Error: ERROR: BLASTDB alias file creation failed.  Some
  referenced files may be missing"; NCBI leaves the old `db.{phr,pin,psq}`, LOSAT removes them;
  both write `db.00.{pdb,phr,pin,pog,pos,pot,psq,ptf,pto}` and the same of `db.01`.
- Old and new of two volumes: both end with exit status 2 and that error, with the same files
  (those of the case above); only LOSAT writes "Deleted existing BLAST database with identical
  name." on the standard output.

The same with `-out db` run inside `my data` (case 3) and where both databases have one volume:
there the two programs end alike. Where both write a file, its bytes are the same in all 16 setups.

Test: `makeprofiledb_replaces_a_database_whose_typed_output_name_has_a_space_or_a_double_quote`
(`LOSAT/tests/makeprofiledb_fixtures.rs`): the three cases with each of the three names, LOSAT's
exit status, both streams, the files of the folder, nothing else beside it, and `blastdbcmd -info`
where the new database has one volume.

### Q-DELDB-FRESH: a fresh makeblastdb build under exception #2199

The question read 「makeblastdb で、作業 folder の path に空白、または作業 folder か -out に " を含む所（例: my data の中で -out db。-out に打った空白は NCBI も LOSAT も option の誤りとして断ります）で新しく DB を作ると、NCBI は DB の file を作った後にエラーを出して終了コード 2 で終わり、DB の情報の file（db.pjs）を書きません。LOSAT は終了コード 0 で終わり db.pjs も書きます。この違いを、12-22 に認めた例外 #2199（古い DB を作り直す時の同じ原因の違い）に含めてよいですか？」
("when makeblastdb builds a new database where the working folder's path has a space, or the
working folder or `-out` has a `"` (for example `-out db` inside `my data`; a space typed in `-out` is
refused as an options error by NCBI and LOSAT alike), NCBI ends with an error and exit status 2
after it writes the database files and does not write the database's information file `db.pjs`;
LOSAT ends with exit status 0 and writes `db.pjs` too; may this difference go under exception
#2199 of 12-22, the difference of the same cause when an old database is built again?"). Option A
read 「今のまま（終了コード 0、db.pjs も書く）とし、例外 #2199 にこの新規作成の場合（空白と "）を足す記録を書き、manual に 1 行足します。code は変えません。」
("keep it as it is, exit status 0 with `db.pjs` written; write the record that adds this case of a
new build, with a space and with a `"`, to exception #2199, and add one row to the manual; the code
does not change"), with the merit
「空白を含む folder（Windows や macOS の利用者の folder によくある）でも、DB の作成が成功として終わり、DB の情報の file もそろいます。12-22 の答え（Q-DELDB-DEP=A）と同じ扱いになります。」
("in a folder with a space, common among Windows and macOS users' folders, the build ends as a
success and the database's information file is there too; the same treatment as the answer of
12-22, Q-DELDB-DEP=A") and the cost 「NCBI と終了コード（0 と 2）、エラーの表示、file 1 つ（db.pjs）が違います。」
("the exit status, 0 against 2, the error message and one file, `db.pjs`, differ from NCBI's"). Not
taken: option B, 「NCBI と同じく、DB の file を作った後に LOSAT の言葉でエラーを出して終了コード 2 で終わり、db.pjs を書かないようにします。」
("as NCBI does, end with an error in LOSAT's words and exit status 2 after the database files are
written, and do not write `db.pjs`"), for the reason the card gave:
「12-22 に古い DB がある場合を同じ原因で例外と認めた（Q-DELDB-DEP=A）ので、古い DB が無い場合も同じ扱いにするのが一貫します。利用者にとっては、作れた DB が成功として終わる方が役に立ちます。」
("since the case with an old database was approved as an exception of the same cause on 12-22,
Q-DELDB-DEP=A, treating the case without one the same way is consistent; for users, a database
that was built ending as a success is more useful").

NCBI (NCBI reference (598d8ae6)): makeblastdb writes the metadata file only after it opens the new
database by its name (`CSeqDB`, c++/src/app/blastdb/makeblastdb.cpp:1294-1320); that open tokenizes
the name with `SeqDB_SplitQuoted` (c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1762-1803),
which splits at a space and at a `"` outside quotes, the cause of exception #2199. Probe P-D41OA-O1
of 2026-12-23 (line WQA-LOG's `fix-d41oa-o1/probe-o1.md`; scripts `fix-d41oa-o1/probe_o1.sh`,
`probe_o1b.sh`; output `fix-d41oa-o1/res/report.txt`, `report-o1b.txt`; LOSAT built from dev
d062d02bfa): with `-out db` run inside `my data`, a protein database of one volume, of three
(`-max_file_sz 1KB`) and of version 4, and a nucleotide one; with `-out db` run inside `my"data`; and
with `-out 'q"d/db'` run in a plain folder. In every case NCBI writes the database files (volumes,
LMDB files, `db.pal` of three volumes), then "BLAST Database error: No alias or index file found for
protein database [<path cut at the space or the `"`>] in search path [...]" (nucleotide database for
the nucleotide one), ends with exit status 2 and writes no `db.pjs` (`db.njs`). LOSAT ends with
exit status 0 and writes the same files and `db.pjs` (`db.njs`). In the database's folder `blastdbcmd
-info -db db` of either program opens either program's database (the `my data`, `my"data` and
`q"d` cases of the protein database of three sequences). `PD-LOSAT-DATABASE-SEARCH.md` lists the
exit status under "knowingly differs"; `#149`, merged by the Owner on 2026-10-13, listed it among
the decisions to confirm, when LOSAT wrote no `db.pjs`; no approval in words was found before this
answer.

Test: `a_fresh_build_in_a_folder_with_a_space_or_a_double_quote_ends_with_its_metadata`
(`LOSAT/tests/makeblastdb_replaced_database.rs`): run inside `my data` (one volume, three volumes,
version 4), inside `my"data`, and with `-out 'q"d/db'`: exit status 0, no message, no "Deleted
existing" line, the files of the database with `db.pjs`, nothing else beside the folder, and
blastdbcmd -info. The manual's row for this case comes with the same line's documentation job.
