# Archives and strategies with replaced bytes (line RG K4b)

`cases.tsv` lists the cases; `ncbi/` holds NCBI BLAST+ 2.17.0's output of each (the comments in `cases.tsv` say how).

`in/`: query and subject files of these cases; no generator or source of the letters is recorded. Added in commit
e8d3cee03 (2026-11-14, RG K4b): `n_ctrl.fa`, `n_ff.fa`, `n_lcl_del.fa`, `n_two_e.fa`, `p_e.fa`, `p_plain.fa`, `s_n_e.fa`,
`s_p_e.fa`; in commit 85446c15b (2026-11-14, RG K4m): `n_m3.fa`, `s_m8.fa`; in commit 6f9b46b5c (2026-11-14, RG K4b
review L7): `k_pallx.fa`, `s_pm24.fa`, `s_pmx.fa`. (`k_*.fa` are the queries of the strategy rows and `s_pm24.fa`, `s_pmx.fa`
the subjects whose titles are in the archive's request, as `cases.tsv` says.)

`in/pssm_dl3.asn` (line WQA-AR item D65, 2026-12-08): the PSSM of the rows `ps_dl3_*`,
`../fixtures/pssm/d65_dl3_f_dbxref_null.asn.gz` without its `NULL` element (`,`, an end of line, the indent and `dbxref { NULL }`),
made by `web-qa-20261119/fix-d65/p/mk_inputs.py` (`C_k3.asn`). The rows `ps_*` also read copies that the test makes:
`tests/db_search/paja` under `in/d/` and `in/d\x01/`, and `../fixtures/pssm/ps9_xml_dl_base.xml` (rows `ps_xdl_*`).

`in/k_nb3d.fa` (line RL4 item rpt-stream-posts-text-empty, 2026-12-23): the query of the rows `k_bn_d3_*`, three records
`q1 one`, `q2 tw<DEL>o` (byte 0x7F) and `q3 three`, each with the 180 letters of `k_nb3.fa`'s first record (no reader
warning), so that with `BATCH_SIZE=100` the second batch's only post is its search strategy request's `803.7` post.

`in/k_nb3c.fa` (line RL4 item rpt-stream-posts-text-empty, review 1, 2026-12-23): the query of the rows `later.*.fsz3072m`
of `../fixtures/strategy/f1c1_cases.tsv` (which also read `in/k_nb3d.fa` and `in/s_n.fa`), the records of `k_nb3d.fa` with
the byte 0x01 in place of q2's DEL (NCBI posts nothing for it), so that with `BATCH_SIZE=100` and the strategy file at its
3,072-byte size limit the second batch's request fails at its close (NCBI's 4-line failure chain) and the third batch's as it
is written (`write fault`).
