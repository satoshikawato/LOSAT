# deltablast databases and queries (line PS, series PR, item PS13a)

NCBI BLAST+ 2.17.0's unit-test domain databases (public domain, `c++/src/algo/blast/unit_tests/api/data`): `deltatest`
(three serpin domains, with `.freq`, `.wcounts`, `.obsr`) and `deltatest_nocbs` (the same without `.freq`); `prof_rps` is
an RPS-only database (no `.wcounts`, `.obsr`; NCBI's error of the missing `.wcounts` comes also where a query of X only
is read with others, row `db.dl.rpsonly.xs.6` of line RL4 item deltablast-rpsdb-nomatrix-row, 2026-12-23); `dbs` is a
protein database of 380 kB (`dbs.faa`) that the queries search;
`q_*.faa`, `serpin3.faa`, `multi.faa` are queries and `subj_*.faa` subject sets. The rows `db.dl.*` of
`../../db_search_manifest/deltablast.tsv` run `deltablast -db tests/db_search/delta/dbs -rpsdb tests/db_search/delta/deltatest`.

PS13a fix round 1 (2026-11-24) adds the queries of its NCBI 2.17.0 probes: `q_batch2.faa` and `q_batch3.faa` (more
than NCBI's 10000 letters of a query batch), `q_gap2.faa`, `q_lc.faa` (lower case), `q_none.faa` (no alignments),
`q_x1.faa`, `q_x2.faa`, `q_xs.faa` (a query of X alone, after and before a query with letters) and `q_e1.faa`,
`q_e1s.faa`, `q_e2.faa`, `q_ee.faa`, `q_ees.faa`, `q_see.faa` (queries without letters, alone and mixed).
Line LIB-DOMAIN (2026-12-31) adds `q_lcd.faa`: `q_lc.faa`'s sequence with letters 100 to 160 alone in lower case, over
identities of its domain hits (`db.dl.sh.lcd.8`).

PS13a fix round 2 (2026-11-24) adds `q_latin.faa` (the query `t5/hd_q1.faa` with the byte 0xE9 in its title, which the
PSSM file's ASN.1 text writes with a post); its rows search the databases `../t5/phd_vstr` and `../t5/phd_utf8` (a header
that NCBI cannot read, and a UTF8String title) with the queries `../t5/hd_q*.faa`.

PS13b (2026-11-27) adds the queries of `-query_loc` and `-show_domain_hits`: `q_tail.faa` (a serpin then a kinase, 1094
letters), `q_head.faa` (a kinase then a serpin), `q_dd.faa` (serpin letters 1-200, a kinase, a serpin; 1294 letters),
`q_tt.faa` (two records like `q_tail.faa`), `q_tp.faa` (`q_tail.faa` and the kinase of `q_pk.faa`), `q_three.faa`
(`q_serpin.faa`, `q_pk.faa`, `q_tail.faa`) and `q_empty.faa` (no bytes), letters of `q_serpin.faa` and `q_pk.faa`.
The `o_*.faa` files are the oracles of the rows `db.dl.ql.or.*`: each record is a record of the named query cut to the
range of its name (`o_serp_100_364.faa` = `q_serpin.faa` letters 100-364, `o_serp_10_200.faa` = `q_serpin.faa` letters
10-200, `o_m_100_500.faa` = each record of `multi.faa` cut to 100-500, as NCBI's `-query_loc` cuts them), under the
record's definition line, so NCBI's run of the range's letters as a query of their own (PD-LOSAT-NCBI-DEFECTS
exception 37).

PS13b R2 (2026-11-29) adds `deltatest_utf8` (a copy of `deltatest` whose OID 0 `.phr` title tag byte at offset 6 is
re-encoded from ASN.1 `VisibleString` `0x1a` to `UTF8String` `0x0c`, like `../t5/phd_utf8`, to check NCBI's
`Warning: (803.10) [deltablast]` post on domain databases).

DL-SW PR 1 (line PS12c, 2026-11-30) adds `subj_win12.faa`, a subject set of 12 records, letters 1-N of `q_serpin.faa`
(N from 50 to 160, out of order): at `-comp_based_stats 0` with `-max_target_seqs 1`, NCBI's preliminary hit list of a
PSSM search keeps 10 subjects, so the two shortest keep no hit (row `db.dl.sset.cut.c0.7`).

PSP1 (line PS, 2026-11-29) adds `q_psp1.faa` and `subj_psp1.faa` (random proteins, case c1628 of the item's corpus) for
`db.dl.psp1.6.reject`: with `-window_size 0 -word_size 3 -threshold 2`, the PSSM search meets a one-hit alignment of
negative length whose window passes the PSSM's last row.

PS15b-6 (2026-12-01) adds the queries of deltablast's XML2 and JSON rows (`../../db_search_manifest/deltablast.dl15b6.tsv`):
`q_dbone.faa` (the record `BDT63498.1` of `dbs.faa`), `q_dbfirst.faa` and `q_dblast.faa` (that record before and after
the record of `q_serpin.faa`; with `-parse_deflines` their Seq-id is a title word of `dbs`, which has no Seq-ids),
`q_two.faa` (the first and third records of `q_three.faa`), and `q_nzp_first.faa` and `q_nzp_last.faa` (the record of
`../../fasta/psiblast/ps15b4_nzp_self.faa`, whose Seq-id `../nz_p` holds, before and after the record of `q_serpin.faa`).

PS15b-6 fix round 1 (2026-12-01) adds the queries of the rows that read them in batches of `BATCH_SIZE=400` letters
(a FASTA query's Seq-id with `-parse_deflines` shared across two batches): `q_dup.faa` (`qserp`, `dupA` with a kinase,
`dupA` with a serpin, `qtail`: the batches `qserp dupA` and `dupA qtail`), `q_dup_gap.faa` (`qserp`, `dupA`, `qY`, `dupA`:
the second `dupA` is not the next batch's first query), `q_dup_join1.faa` (`qserp`, `dupA`, `dupA`: the second batch is the
second `dupA` alone) and `q_dup_join2.faa` (`dupB`, `k1`, `dupB`: the second batch is the second `dupB` alone), and `q_dup_weak.faa`
(`qserp`, `gb|AB000001|`, `qY`, `gb|AB000001.1|`: NCBI's scope weakly matches the unversioned dropped query against the
versioned query in the next batch).

Line PS (2026-12-05) adds `q_o.faa`: a record with the letters of `q_serpin.faa` but O at letters 31 and 251 and o at letter 121
(domain hits), then one with the letters of `q_pk.faa` but O at letters 13 and 141 (no domain hits). NCBI's deltablast searches
the query of each PSSM's Bioseq, the domain search's query block, where every O is X: its results have no O warning,
while the domain section of `-show_domain_hits` (the domain search's results) has one.

PS15b-7 (2026-12-08) adds `multi_sw.faa`: `multi.faa` with its first two records swapped (`YP_009220615.1`, 730 letters,
then `qserp`, 364 letters, then the three CDD records; made by reading `multi.faa` into records and writing records 2, 1,
3, 4, 5). With `BATCH_SIZE=1000` the batches are `YP_009220615.1 qserp` and the three CDD records, so with
`-num_iterations 0 -show_domain_hits` the first batch's last domain section (`qserp`, three domain Hits) is the report
that the first query's round 1 makes (rows `db.dl15b6.hm.it0.b2sw.*`); `multi.faa` itself gives the batches `qserp
YP_009220615.1` and the CDD records (rows `db.dl15b6.hm.it0.b2.*`).

Line RL4 item rps-later-batch-search-refusal-reports (2026-12-24) adds `dl0.pal`, an alias of `deltatest` with
`LENGTH 0` (as `../rps/l0rps.pal` of `rps_mini`): the domain search reads the volume as 3 concatenated positions,
below its 1095 rows, where NCBI BLAST+ 2.17.0's interval tree splits a node without end and LOSAT refuses the query
batch (rows `db.dl.rps.*` of `../../db_search_manifest/deltablast.tsv`, with `-db tests/db_search/paja`).

`pd_ord_sp_o7.faa` (2026-12-24): the first record of `subj_serpin.faa` (`s1 serpin variant a`, 369 letters) named
`gnl|BL_ORD_ID|7 s1 serpin variant a`, a `-subject` record that `-parse_deflines` reads as its own sequence (rows
`db.pd.ord.dl.*` of `tests/db_search_manifest/deltablast.tsv`).

Line DBID item pig-rps-range (review 1 S1, 2026-12-24) adds `dt_f2.pal` and `dt_f3.pal` (`DBLIST deltatest`, `FIRST_OID 2` and
`FIRST_OID 3`: OIDs 1 and 2, `CDD:200983` and `CDD:197513`, or OID 2 alone) and `q_oid2.faa` (`f1`: letters 41-80 of OID 2's
sequence, smart00093). With `-domain_inclusion_ethresh 1e-15` only OID 2's domain hit is kept, whose ordinal id the alias
moves (1 or 0); NCBI builds the PSSM of OID 2's columns (rows `db.dlz.dlr.dtf2.*`, `.dtf3.*` of
`../../db_search_manifest/deltablast.dlz.tsv`). LOSAT before the fix read the ordinal id as an OID: OID 1's PSSM (other
E-values and subjects) over `dt_f2`, and over `dt_f3` OID 0, whose Seq-align id the range does not hold (LOSAT's refusal).

Line RG-XT (2026-12-30) adds `subj_slc.faa` for the rows `db.slc.dl.*` (`-subject` with `-lcase_masking`): `s1` of
`subj_serpin.faa` six times, with the lower-case letters of `../../fasta/psiblast/slc_tk.faa` (README.md there);
`subj_slc_up.faa` holds its `slc_upper`, `slc_all` and `slc_head` in this order: deltablast makes the PSSM of a second round only
where the first record has a hit.

Line LIB-DOMAIN part C1b (2027-01-02) adds `subj_empty.faa` and `subj_empty2.faa`: one and two subject records without
letters, where NCBI's search space stays 0 and no subject is hit (rows `db.dl.sempty*`; LOSAT panicked before).
