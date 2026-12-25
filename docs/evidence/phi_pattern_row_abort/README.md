# A pattern right of a row of the query's Seq-id in PHI-BLAST's alignments (PD-LOSAT-NCBI-DEFECTS exception #2276)

Line DBID-HLB, review of the PHI-BLAST output item (PR #2267), 2026-12-23. NCBI BLAST+ 2.17.0 (`psiblast` of the
bioconda build) and LOSAT `losat-hlbpx2` (commit 1509d6412a of PR #2267), run locally (WSL2, Linux x86-64) by
`cmp3.py` from the `LOSAT/` folder of a checkout; `rerun.py` ran LOSAT `losat-hlbpx3` (commit 34a7ea2337 of the same
PR) on the same cells. The PR's head bf8e5e71df changes only comments after 34a7ea2337.

## What the runs show

The query is a record of 130 residues, a sequence of 65 residues twice, with the pattern `N-G-L-S-T`
(`LOSAT/tests/fixtures/phi/nglst.pat`) at positions 31-35 and 96-100; the same record is the subject, and
`-parse_deflines` gives the query's row and the subject's the same Seq-id, so NCBI's report takes the pattern to the
subject's rows too. Occurrence 2 (positions 96-100) has an HSP of the query's 66-130 with the subject's 1-65: the
pattern starts right of that subject row's last position, and NCBI writes one byte before the string of the pattern
row (undefined behaviour). With rows of 65 columns (outfmt 0) and 130 columns (outfmt 1 and 3) the runs end in glibc's
heap check.

| Run | Command (from `LOSAT/`) | NCBI 2.17.0 | LOSAT |
|---|---|---|---|
| `qxydself_0` | `psiblast -query tests/db_search/hlbpx/qxyd.faa -subject tests/db_search/hlbpx/qxyd.faa -parse_deflines -phi_pattern tests/fixtures/phi/nglst.pat` | stderr `double free or corruption (out)`, exit status 134 (the review's record; this run's status was not kept in a file); stdout 70 lines, occurrence 1 only | exit status 0, empty stderr; lines 2-70 are NCBI's lines 2-70, then occurrence 2 (from line 73) and the report's end |
| `qrep_0` | the same with `qrep.faa` (id `qrep`, the same letters) as query and subject | exit status 134, stderr `double free or corruption (out)`; stdout 70 lines, occurrence 1 only | exit status 0, empty stderr; lines 2-70 are NCBI's, then occurrence 2 and the report's end |
| `qrep_1`, `qrep_3` | the same with `-outfmt 1` and `-outfmt 3` | exit status 134, the same stderr; stdout 50 lines (the same bytes in both), occurrence 1 only | exit status 0, empty stderr; lines 2-50 are NCBI's, then occurrence 2 (from line 53) and the report's end |
| `qxydql66_0` | `qxyd.faa` with `-query_loc 66-130`, the rest as `qxydself_0` | exit status 0, empty stderr | exit status 0, NCBI's bytes in LOSAT's words |

Line 1 of each stdout is the version line, `PHIBLASTP 2.17.0+` in NCBI's and `PHIBLASTP (LOSAT 0.2.0)` in LOSAT's.
`results.txt` holds `cmp3.py`'s lines of the runs above except `qxydself_0` (and of `qxydql66` in outfmt 1 to 4 and 0
with `-html`, all SAME); `rerun.log` holds `rerun.py`'s lines: `losat-hlbpx3` writes `losat-hlbpx2`'s bytes in
`qxydself` (outfmt 0, 1 and 3) and `qxydql66`. LOSAT's runs are those of `losat-hlbpx2` (`runs/<run>/losat.stdout`).

LOSAT's output where NCBI aborts: occurrence 2's HSP of the query's 66-130 with the subject's 1-65 has the pattern row
above its query row and none below its subject row (`runs/qxydself_0/losat.stdout` lines 99-106: `Query    66` at
100, `Sbjct    1` at 102; `runs/qrep_1/losat.stdout` lines 56-67: that subject row, `qrep     1` at line 63 and
`qrep     56` at 67, has none, where the other subject row has one at 62). LOSAT's result for these inputs, no
pattern row for that row, is NCBI's output for the nearest configuration that completes, (a) below (the valid result
of rule 1 of PD-LOSAT-NCBI-DEFECTS); (b) checks the same HSP shape where NCBI completes:

- (a) In the same run, occurrence 1's HSP of the query's 1-65 with the subject's 66-130, whose subject row starts
  right of the pattern's positions 31-35: NCBI writes no pattern row below it (`runs/qxydself_0/ncbi.stdout` lines
  58-68: the pattern row at 61 above `Query    1`, none after `Sbjct    66` at 64; `runs/qrep_1/ncbi.stdout` lines
  38-43: none after `qrep     66` at 42). The frozen row `db.hlb.px.off.1` of
  `LOSAT/tests/db_search_manifest/psiblast.hlb.tsv` (`-query_loc 1-65`, outfmt 1) holds NCBI's bytes of that shape.
- (b) The same HSP of the query's 66-130 with the subject's 1-65 with the pattern's positions on the subject row:
  under `-query_loc 66-130` NCBI takes the occurrence's offsets as positions 31-35 of the record, which lie on the
  subject row 1-65, and writes the subject row's pattern row and none above `Query    66`, whose row starts right of
  positions 31-35 (`runs/qxydql66_0/ncbi.stdout` lines 37-41: the pattern row at 41, below `Sbjct    1`). LOSAT writes
  NCBI's bytes in outfmt 0 to 4 and 0 with `-html`.

By NCBI's source, every row of the query's Seq-id that ends before the pattern's first position reaches the write
before the string, so no run of NCBI defines a result there. The outcome was observed only for the strings above, which
lie on the heap; for an alignment of at most 15 columns the byte lies inside the string object and the outcome is not
established (not run). The same write is reached, by the source, where the pattern's first letter lies in an insertion
of the query-anchored map (outfmt 1 and 2; not run). Without `-parse_deflines` the query's and the subject's ids differ,
so a subject's row has no pattern row and does not reach it.

## Subjects whose Seq-id matches the query's

The fact check of the manual's item (line DBID-HLB, 2026-12-25) found a second kind of subject with the feature. NCBI
tests a row against the feature's Seq-id with `CSeq_id::Match`, which passes an accession without a version beside the
same accession with one, while NCBI's scope finds the subject `ref|NP_1.1|` beside the query `ref|NP_1|` as itself (it
finds the pair the other way round). So do other matches that the scope does not take, such as `tr||NAMEA_HUMAN`
beside the query `sp||NAMEA_HUMAN` (one name, two releases) and `tpg|AB000001.1|` or `emb|AB000001.1|` beside the
query `gb|AB000001|`. Such a subject is searched, and by NCBI's source its rows have the feature and
reach the same write. `match_pairs/run.sh` ran LOSAT alone on `qrep.faa`'s letters (NCBI's abort is not run, as
above), with LOSAT `losat-hlb2cp5` (commit fcf7b2c8bb of PR #2184; against 55883492c7, the head of PR #2276 before its merge of dev at 79795f1384, its
`seqid/id_scope.rs`, `blastinput/query_batch.rs`, `report/query_bioseq.rs`, `report/phi_round.rs`, `report/pairwise.rs`,
`seqid/relation.rs` and `report/query_anchored/aln_vec.rs` are the same and `report/query_anchored/mod.rs` differs in
comments only, while `algorithm/blastp/blast_engine.rs`, `blast_engine/database.rs` and `blast_engine/report_prep.rs`
hold PR #2184's own changes):

| Run | Query, subject | LOSAT |
|---|---|---|
| `unvq_vers_0` | `ref\|NP_1\|`, `-subject` `ref\|NP_1.1\|`, outfmt 0 | exit status 0, empty stderr; the output of `qrep_0`'s cell but for the names: occurrence 2's HSP of the query's 66-130 with the subject's 1-65 has no pattern row below its subject row (lines 99-106) |
| `unvq_vers_1` | the same, outfmt 1 | exit status 0, empty stderr; the subject rows `NP_1.1   1` (line 63) and `NP_1.1   56` (line 67) have none, the other subject row has one (line 62) |
| `db_unvq_vers_0` | `ref\|NP_1\|`, `-db` of `ref\|NP_1.1\|` (LOSAT `makeblastdb -parse_seqids`), outfmt 0 | exit status 0, empty stderr; `unvq_vers_0`'s output but for the database lines |
| `verq_unvs_0`, `db_verq_unvs_0` | `ref\|NP_1.1\|`, `-subject` or `-db` of `ref\|NP_1\|`, outfmt 0 | exit status 1 and LOSAT's refusal (the scope shows the subject as the query), as on dev |
| `sp_tr_0`, `gb_tpg_0`, `gb_emb_0` | `sp\|\|NAMEA_HUMAN` with `-subject` `tr\|\|NAMEA_HUMAN`; `gb\|AB000001\|` with `-subject` `tpg\|AB000001.1\|` or `emb\|AB000001.1\|`; outfmt 0 | exit status 0, empty stderr; `qrep_0`'s output but for the names (and, in `gb_tpg_0`, `TPA: ` before the subject's title in its two alignment headings) |

`match_pairs/exit.txt` holds the exit statuses, `match_pairs/<run>.stdout` and `.stderr` (where not empty) the output.

## Files

- `cmp3.py`: the probe (NCBI under a lock once, then each LOSAT binary; exit status, stdout and stderr compared after
  NCBI's words are turned into LOSAT's). `rerun.py`: the rerun of LOSAT's later commit.
- `qrep.faa`: the input of the `qrep_*` runs (the letters of `LOSAT/tests/db_search/hlbpx/qxyd.faa`, id `qrep`).
- `runs/<run>/ncbi.stdout`, `ncbi.stderr` (where not empty), `losat.stdout`; LOSAT's stderr was empty in every run.
- `match_pairs/`: `run.sh` (LOSAT only), its inputs (`q_unv.faa`, `q_ver.faa`, `s_unv.faa`, `s_ver.faa`: `qrep.faa`'s
  letters under the ids above; `q_sp.faa`, `s_tr.faa`, `q_gb.faa`, `s_tpg.faa`, `s_emb.faa` likewise) and its output.

Every run was capped (`prlimit --core=0 --as=8000000000`, `timeout 300`). NCBI's abort is not run again by any test
(the Owner, 2026-10-10: NCBI's crashes are not reproduced); LOSAT's output for these inputs is pinned by the unit tests
`a_phi_blast_sbjct_row_that_ends_before_the_pattern_has_no_pattern_row` (`LOSAT/src/report/pairwise_tests.rs`,
outfmt 0) and `a_subject_row_of_the_querys_seq_id_left_of_the_pattern_has_no_pattern_row`
(`LOSAT/src/report/query_anchored/tests_patcol.rs`, the query-anchored formats).
