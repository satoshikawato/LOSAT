- Date: 2026-12-31
- Entry: approved difference, `-taxids`, `-taxidlist`, their `-negative_` forms and `blastdbcmd
  -taxids` and `-taxidlist`, with a `taxonomy4blast.sqlite3` that is damaged or not in the form in
  which NCBI distributes it: NCBI BLAST+ 2.17.0 reads what its SQLite reads, or warns and goes on
  without the descendants where SQLite cannot open the file; LOSAT ends with one error that names the
  file and says where to get NCBI's, exit status 1 (Owner 2026-12-31 16:44 JST 「Q1=A Q2=A Q3=A Q4=A
  Q5=A」; `PD-LOSAT-NCBI-DEFECTS #@PR@`)

## Approved difference: `taxonomy4blast.sqlite3` is read in NCBI's form only (`PD-LOSAT-NCBI-DEFECTS #@PR@`)

The Owner's words, typed on 2026-12-31 at 16:44:45 JST below five questions: 「Q1=A Q2=A Q3=A Q4=A
Q5=A」. Question 4 was 「分類で絞る検索が使う SQLite のファイルは、NCBI が配る形だけ読み、ほかの形はエラーにしますか？」
("may the SQLite file used by searches filtered by taxonomy be read only in the form that NCBI
distributes, any other form being an error?"). Option A: 「NCBI の形だけ読み、ほかは LOSAT の言葉でエラーにします。先に、NCBI
がこれまで配ったファイルがすべてこの形かを確かめます。」 ("only NCBI's form is read, the rest is an error in
LOSAT's words; first it is checked that every file NCBI has distributed so far has this form"). Its
cost: 「自分で索引を作り替えたファイルは読めなくなります。12-24 と 12-27 の 2
つの決定の対象（索引が表と食い違うファイル、手で壊したファイル）は、NCBI の形と違う定義をもつかぎり、「NCBI と違う答えを返す」から「エラー」に変わります。12-31
の記録はこの 2 つを「変えない」としているので、決定の変更になります。」 ("files whose index somebody rebuilt can no
longer be read; the files of the two decisions of 12-24 and 12-27 change, where their definition
differs from NCBI's form, from an answer other than NCBI's to an error; the record of 12-31 leaves
these two unchanged, so this changes a decision"). Not taken: option B, 「今のままにします。」 On
2026-12-31 at 17:03 JST the Owner made it a condition of v0.3.0: 「Q4 と Q5 も v0.3.0 の条件にしましょう」.

**The form.** Pages of 4096 bytes, no write-ahead log, a size equal to the header's page count, and the
two rows of `sqlite_master` equal byte for byte to NCBI's: the table `TaxidInfo` and the index
`TaxidInfoCompositeIdx_parent` on `(parent,taxid)` (`TaxonomySqlite::open` in
`LOSAT/src/seqdb/tax_sqlite.rs`). The rest of the header is not tested, since the reader is right
without it. White space in the statements counts (Owner-delegated, standing instruction 2026-09-29,
restated 2026-10-07; not taken: runs of white space reduced to one space, which would read files built
by hand from other SQL). An index page that a query reads must hold integers in ascending order,
between the entries of its parent page; otherwise the file is damaged and refused (Owner 2026-12-31,
`docs/decisions/OWNER_DECISIONS.d/2584.md`).

**The check of NCBI's files.** Twelve distinct files that NCBI distributed, dated 2024-04-26 to
2026-12-30 (NCBI's FTP site, its AWS and Google buckets, public copies), and the file of NCBI's unit
test (2023-07-12) have this form; no file of another form was found. No copy from July 2023, when the
reader entered NCBI's source, to 2024-04-25 could be reached, and none from 2025-09-29 to 2026-10-09
but a small test file of NCBI's. For the first nine months the evidence is indirect: NCBI's reader has
asked for the two names since its first commit, and the unit test's file of that day has the form. A
user of a file from then in another form would see the error and have to download the present file.

**What becomes of earlier decisions.**

- Q-TAXIDX-PLAN=A (Owner 2026-12-24 14:34) and Q-TAXBROKEN=A (Owner 2026-12-27 13:39), both of
  `PD-LOSAT-NCBI-DEFECTS #2346`: their files end in the error where a definition differs from NCBI's
  form. A file of NCBI's two statements whose index does not hold the table's rows is read by its index,
  as by NCBI BLAST+.
- Q-TAXSQL-PARSE=C (Owner 2026-12-24, #2321) and Q-TAXVIEW=A (Owner 2026-12-26, #2346): nothing is
  left of the difference in the first (a statement that SQLite rejects is not NCBI's text), and the view
  of the second is refused with the one error.
- Q-TAXROOT0=A (Owner 2026-12-24, exception #2321): an index at root page 0 is damage, refused.
- The Owner-delegated choices behind #2346 to read other definitions as SQLite does end.

A missing file keeps NCBI's warning, and a read that the system fails keeps NCBI's messages.
