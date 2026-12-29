- Date: 2026-12-29
- Entry: exception #PRNUM, psiblast with 2 or more rounds, `-outfmt 5`, `-parse_deflines`, a database
  made with `-parse_seqids` and several queries, where a query above 1,024 letters is a sequence that
  an earlier query has reported as a hit: LOSAT writes the whole report and ends with exit status 0,
  where NCBI BLAST+ 2.17.0 ends after that query's first round with `BLAST engine error: Cannot get
  sequence data`, exit status 3 (decided by the Owner on 2026-12-29 21:18 JST, question Q-PSI-STOP,
  recommended option A, the Owner's words 「Q-PSI-STOP=A」; line RG-ID; LOSAT's code unchanged)

## Approved exception #PRNUM: psiblast's XML report goes on at a long query that an earlier query has reported (Owner, 2026-12-29)

On 2026-12-29 at 21:18 JST the Owner answered line RG-ID's question card (`q_psi_stop.md` of the line's
folder `id-scope-plan-20261229`) with the words 「Q-PSI-STOP=A」. The question read
「NCBI の psiblast が途中でエラー終了する入力で、LOSAT も同じ所で止めますか、それとも今のまま最後まで結果を出しますか？」
("for an input on which NCBI's psiblast ends with an error part-way, does LOSAT stop at the same place
too, or does it write the results to the end as it does now?"). Option A read
「今のまま最後まで結果を出し、承認済みの例外として記録します。コードは変えません。」 ("write the results to the
end as now, and record it as an approved exception; the code does not change"), with the merit
「利用者は全部の結果を受け取れます。2026-10-02 の「妥当な結果が出るならば承認済みの例外」と同じ考え方です。」 ("the user
gets all the results; the same idea as 'an approved exception if a valid result comes out' of
2026-10-02") and the cost
「この入力では NCBI と終了の仕方が違います。例外が 1 つ増え、マニュアルに 1 行足します。」 ("on this input the run
ends otherwise than NCBI's; one exception more, and one line in the manual"). Not taken: option B,
「NCBI と同じ所で、同じエラー文を出して止めます。」 ("stop at the same place as NCBI with the same error text").

The line's record (`DECISIONS.md` 22) gives the scope: "where NCBI BLAST+ 2.17.0's psiblast ends with
"Cannot get sequence data" (exit 3) in the middle of its report (2 or more rounds, -outfmt 5,
-parse_deflines, a database with ids, several queries, a query above 1,024 letters that an earlier
query has reported as a hit), LOSAT goes on and writes the whole report, as today". "It covers these
runs only. Not in it: 1 round with -save_pssm_after_last_round (LOSAT refuses, NCBI stops), other
titles in the database (row refuse-later-batch-title), any other stop of NCBI."

### What NCBI does

With `-outfmt 5` the object manager's scope lives for the whole run (`CBlastFormat::ResetScopeHistory`
does nothing there) and keeps the first answer for an id: once a hit's id has been bound to the
database's Bioseq, the later query of the same id is read from the database too. For the next round's
PSSM psiblast takes the query's Bioseq from the scope; the database's loader puts the letters into that
object only up to 1,024 (`kFastSequenceLoadSize`), and for a longer sequence they are not there yet, so
the read of the letters throws.

NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313,
c++/src/app/blast/psiblast_app.cpp:142-162, c++/src/algo/blast/api/psiblast.cpp:126-130

NCBI 2.17.0 (runs of 2026-12-29, the official Linux x64 release; the line's `real/psi/REPORT.md`):

| run (two queries, the long one second, unless named) | NCBI |
|---|---|
| 1,025 or 1,200 letters, 2 rounds; with 1,200 letters also 3 and 5 rounds, 4 threads, and without the prefetch | exit status 3 after the long query's first round |
| 300 or 1,024 letters | the whole report, exit status 0 |
| the long query first | the whole report, exit status 0 |
| without `-parse_deflines`, a database without `-parse_seqids`, `-subject`, 1 round, `-outfmt` 0, 6, 7, 11 or 18 | the whole report, exit status 0 |
| deltablast, 1 to 3 rounds | the whole report, exit status 0 |

### What LOSAT writes

Both rounds of every query, exit status 0. The nearby input that does not reach the defect is the same
two queries in the other order, which NCBI finishes.

Tests: `an_xml_report_goes_on_where_ncbi_cannot_read_a_long_query`
(`LOSAT/tests/psiblast_pssm_files.rs`) compares the four `Iteration`s with those of NCBI's run in the
other order (row `db.xmllong.ps.1025.ab.5`), at 1 and 4 threads; the row `db.xmllong.ps.1024.ba.5`
holds NCBI's whole report for a query one letter shorter. Both pin today's behaviour.
