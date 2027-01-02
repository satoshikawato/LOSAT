# Inputs of the psiblast fixtures

Used by the `db.ps.*` rows of `LOSAT/tests/db_search_manifest/psiblast.tsv` (against `tests/db_search/paja`) and
the `ps.subj.*` rows of `LOSAT/tests/outfmt0_manifest.tsv` (against `-subject tests/fasta/PajaWSV.faa`).
The oracle is NCBI BLAST+ 2.17.0 `psiblast ... -num_threads 1`.

- `tk.faa`: YP_009220601.1 of `tests/fasta/WSSV.faa` (TK-TMK, 398 letters).
- `two.faa`: YP_009220601.1 and YP_009220615.1 of `tests/fasta/WSSV.faa`.
- `pol.faa`: YP_009220649.1 of `tests/fasta/WSSV.faa` (DNA polymerase, 2,351 letters).
- `rnd.faa`: a random 30-letter protein without hits.
- `tk_rnd.faa`: `tk.faa`, then `rnd.faa` (PS2: the second query writes no PSSM).
- `tk_xbz.faa`: `tk.faa` with X at positions 50-55, B Z U J at 100-103 and `*` at 201 (1-based), its
  definition line ending in ` with X B Z U J *`, 60 letters a line (PS2: the PSSM's X columns and
  printed letters).
- `tk_o.faa`: `tk.faa` with O at positions 30 and 121 (1-based), its definition line ending in ` with O`, 60
  letters a line (PS2: an O of the query is X in the search's buffer and in the PSSM, with NCBI's warning).
- `tk_x_pol.faa`: `tk.faa`, a record of 20 X (no valid Karlin-Altschul parameters), `pol.faa`: psiblast
  stops at the second query with `BLAST engine error: Could not calculate ungapped Karlin-Altschul
  parameters ...`.
- `tk_lc_pol.faa`: `tk.faa`, a record of 60 A, `pol.faa`: with `-seg yes` the second query is masked
  entirely and stops the run the same way.
- `tk_e_pol.faa`: `tk.faa`, a record without residues, `pol.faa`: the empty record and the next query form
  one batch of psiblast (`CBlastInput(&*fasta, 1)`), which `CPsiBlast` refuses (`PSI-BLAST only accepts one
  protein sequence as query`).
- `e_only.faa`: a record without residues alone, on which NCBI 2.17.0 psiblast crashes (LOSAT rejects it).
- `x1800.faa`: a record of 1,800 X (no valid Karlin-Altschul parameters). With `CHUNK_SIZE=1001` it is
  not split (1,800 < 2 x (1,001 - 100)) and psiblast stops with the BLAST engine error; with
  `CHUNK_SIZE=1000` NCBI 2.17.0 splits it and crashes (LOSAT rejects it).
- `notitle.faa`, `quote.faa`, `long.faa`, `lc.faa`, `tab.faa`, `utf8.faa` (PS3, `-out_pssm`): `tk.faa`'s letters
  under other definition lines, for the title of the PSSM's query Bioseq: none (`>` alone: `title ""`), quotes
  (doubled in the ASN.1 string), a 685-byte title (wrapped at word ends), `tk tab<TAB>here` (the reader keeps
  `tk tab`), `tk café title` in UTF-8 (LOSAT refuses it with `-out_pssm`; NCBI writes `#` for each byte with an
  error message); `lc.faa` has letters 61-120 in lower case (the PSSM's query is the search's buffer, upper case).
- `ps4b_q2.faa` (PS4b, design question Q2): a record without residues (`>e1 empty record`), then BDT63550.1,
  BDT63556.1 and BDT63563.1 of `tests/fasta/PajaWSV.faa`: the `Subject sequence contains no data` warning comes
  before the PSSM query's warning line.
- `ps4b_stale_s1.faa` (PS4b review N3): `s_bz` (24 `BZ`, no true amino acid) and `s_good` (`tk.faa`'s 398 letters; the query
  of `tests/fixtures/pssm/ps4_stale_q` is three TK stretches with 40-letter `DE` runs between them), for NCBI's adjusted PSSM kept across matches: `s_good`
  is redone first, then `s_bz`'s first HSP is not redone (its adjustment fails) and its later HSPs are redone on the
  PSSM `s_good` left.
- `ps5_*.faa` (PS5a, psiblast's rounds; the queries of the step-1 cases, `PS/scripts/ncbi_ps5_check.py`):
  `ps5_pk.faa` YP_009220615.1 (putative protein kinase; with `-inclusion_ethresh 5` five rounds without
  convergence, a sixth that converges), `ps5_rr1.faa` YP_009220529.1, `ps5_exhaust.faa` YP_009220499.1 and
  `ps5_conv6.faa` YP_009220492.1 (with `-inclusion_ethresh 10`: six rounds without convergence, and convergence on
  the sixth), `ps5_nohit2.faa` YP_009220505.1 and `ps5_nohit2b.faa` YP_009220545.1 (round 1's hits are all above
  0.002: round 2 searches the PSSM of the query alone and has no hits), all of `tests/fasta/WSSV.faa`;
  `ps5_three.faa`: `tk.faa`, `ps5_nohit2.faa`, `qnone` (36 G, no hits) and `rnd.faa` (the rounds start again for
  each query; outfmt 7 counts the rounds); `ps5_subj_one.faa` (BDT63550.1) and `ps5_subj_two.faa` (BDT63550.1 and
  BDT63556.1) of `tests/fasta/PajaWSV.faa`, subject sets of one and two records (the two-part table with `-subject`).
- `ps15b_ploop_rnd.faa` (PS15b-1, psiblast's per-round archive and XML in rows `db.ps15b.*` of
  `tests/db_search_manifest/psiblast.ps15b.tsv`): letters 20-35 of `tk.faa` (its P-loop), then `rnd.faa`. With
  `-num_iterations 3 -inclusion_ethresh 0.005 -evalue 1` the first query takes two rounds (the second converges) and
  `rnd` one, so that the archive of three rounds and two queries stays small: a PSSM round's request carries a
  PSSM of 28 columns a letter.
- `ps15b_lcmix.faa` and `ps15b_pd_pol.faa` (review fixes of PS15b-1, rows `db.ps15b.fix.*`): `tk.faa` with letters
  31-70 and 151-175 in lower case (`-lcase_masking`: round 2 aligns across them, where psiblast's XML shows the
  query's letters, not X); `pol.faa` under the made-up defline `>sp|P99998.1|POL_WSSV DNA polymerase test`, searched
  against itself with `-parse_deflines -seg yes` (psiblast's outfmt 0 draws no query masks, so the record that is
  both a query and a subject is written, where blastp refuses it).
- `ps15b_lcmix_pd.faa` (second review fixes of PS15b-1, rows `db.ps15b.fix.self.lcm.*`): `ps15b_lcmix.faa` under the made-up
  defline `>sp|Q99997.1|TKLC_TEST lowercase stretches`, searched against itself with `-parse_deflines -lcase_masking`
  (psiblast's outfmt 0 draws no query masks, so the record that is both a query and a subject is written).
- `ps5c_big.faa` (PS5c): YP_009220597.1 of `tests/fasta/WSSV.faa` (capsid protein, 6,077 letters), searched
  against itself with `-searchsp 9223372036854775807 -evalue 1e-300`: a hit cutoff whose `K × searchsp / E`
  is past the double (`stats::cutoffs::karlin_etos_simple`).
- `ps5c_qx.faa` (PS5c): one query of 30 X, which gives no Karlin-Altschul parameters (NCBI does not search its
  batch); `ps5c_qx_tk.faa`: `ps5c_qx.faa`, then `tk.faa`. With `BATCH_SIZE=1` and a search that fails in its
  setup (here the empty database `tests/seqdb/db/empty`), NCBI reports the first batch, then the error of the
  second (blastp rows `db.empty.unsearched.*`).
- `ps7_mixed.fna` (PS7, tblastn `-in_pssm` with `-subject`, rows `ps7.subj.*` of `tests/outfmt0_manifest.tsv`): the
  first record of `tests/db_search/tslice.fna`, an empty record (`Subject sequence contains no data`) and the second
  record in lower case.
- `q1_*.faa` (line RG, series Q, Q1: psiblast's filters, `-show_gis`, `-parse_deflines` and `-lcase_masking` in
  its rounds; rows `db.ps.q1.*` and `ps.q1.*`): `q1_lc.faa` is `tests/db_search/taxfilter/q.faa` (P69905.2, 142
  letters) with letters 30-60 in lower case; `q1_tfp_lc.faa` is `tests/db_search/taxfilter/tfp.faa` with letters
  20-70 of records 2, 5 and 9 in lower case; `q1_subj_ids.faa` holds the first 8 records of `tfp.faa` under the ids
  `gi|4504347|ref|NP_000549.1|`, `sp|P01942.2|HBA_MOUSE`, `lcl|my_seq1`, `gnl|db|tag7`, `P01966.2`, `pdb|1ABC|A`,
  `gb|AAA12345.1|`, `emb|CAA01234.1|` and the first title of each; `q1_gi.faa`, `q1_pdb.faa`, `q1_lclnum.faa`,
  `q1_gnlid.faa`, `q1_word.faa` and `q1_ref.faa` are the letters of `q.faa` under `gi|4504347|ref|NP_000549.1|`,
  `pdb|1A3N|A`, `lcl|123`, `gnl|mydb|42`, `myquery` and `ref|NP_000549.1|` (with `-parse_deflines` the PSSM's query
  takes that Seq-id); `q1_subj_q1.faa` is `q1_subj_ids.faa` after a first record `lcl|Query_1` (the letters of
  `q.faa` with W at position 71), the local id of an `-in_pssm` query (`tests/db_search/q1_sq1` is its database).
- `q4a_skip.faa` (line RG, series Q, Q4a): a record of 10 letters, which `-query_loc 20-300` skips, before the letters
  of `tk.faa`; `q4a_xprefix.faa`: 400 X, then the letters of `tk.faa` (with `-query_loc 401-798` the later rounds read
  the PSSM's X columns, whose frequency ratios are 0).
- `q4b_lc1_200.faa` (line RG, series Q, Q4b): the letters of `tk.faa` with letters 1-200 in lower case; with
  `-lcase_masking` round 1 masks them, and NCBI's later rounds index them again (round 1's filtering takes the
  lower-case mask out of the query's sequence block), so the later rounds find alignments in them.
  `q4b_inv.faa`: 20 lower-case letters, then `WCYHWCYHWC`; `q4b_inv_s.faa`: two subjects with `WCYHWCYHWC`. With
  `-lcase_masking -seg yes` round 1 masks the lower case only; round 2's SEG on those X letters masks the island too,
  so round 2 has no Karlin-Altschul parameters (NCBI 2.17.0 psiblast crashes there, exit 139).
- `q4c_tk_pol.faa` (line RG, series Q, Q4c): `tk.faa` then `pol.faa`; with `CHUNK_SIZE=1000` NCBI splits only the second
  query (rows `db.ps.it.split.two.*`).
- `ps8_*.faa` (line PS, PS8a fix round 1; the `db.phi.*` rows of `psiblast.phi.tsv`, with the patterns
  `tests/fixtures/phi/c2c.pat` `C-x(2)-C`, `x3.pat` `x(3)` and `brknum.pat` `[C1]-x-C`, a digit in a bracket):
  `ps8_q3.faa`: YP_009220477.1, YP_009220540.1 and YP_009220504.1 of `tests/fasta/WSSV.faa` (a search strategy of
  three PHI queries); `ps8_e1_q3.faa`: an empty record `e1`, then `ps8_q3.faa` (psiblast's batch of one query takes
  the empty record with the next protein); `ps8_emptylast.faa`: YP_009220477.1, then an empty last record
  (`Sequence contains no data`, exit 3); `ps8_x10_p30.faa` and `ps8_p30_x10.faa`: 10 `X` and the first 30 letters of
  `ps8_c2c.faa`, in both orders (an X-only query is searched); `ps8_s_dneq.faa`: a 63-letter subject rich in D, N,
  E and Q; `ps8_c2c.faa`: YP_009220489.1 of `tests/fasta/WSSV.faa`; `ps8_s_lc.faa`: its letters with the first 60 in
  lower case (`-lcase_masking` masks a subject's lower case); `ps8_sid_q.faa` and `ps8_sid_s.faa`: a query and a
  subject set whose first record has the query's Seq-id `gb|ABC12345.1|` (under `-parse_deflines` NCBI shows them as
  one sequence; LOSAT's rule refuses it). For the `db.phi.long.*` rows (PS8a dev merge): `ps8_q24k.faa`, one
  24,334-letter record made of BDT63125.1, BDT61687.1, BDT63580.1 and BDV50172.1 (the wsv360-like proteins of the
  `tests/fasta/` virus sets, longest first), long enough for blastp's query split, which NCBI never applies to
  PHI-BLAST; `ps8_x21000p.faa`: 21,000 `X`, then the letters of `ps8_c2c.faa`, in one record; `ps8_s_bdt63125.faa`:
  BDT63125.1 alone. For the `db.phi.cull.*` and `db.phi.bh.*` rows (PR #1654 R2): `ps8_cull_q.faa` (two-domain
  synthetic query) and `ps8_cull_s.faa` (three synthetic subjects, with pattern `tests/fixtures/phi/cwh.pat`
  `C-W-x(2)-H-C`), exercising preliminary culling and best-hit HSP drops under `-max_target_seqs 1`. For the
  `db.phi.varlen.*` rows (PR #1654 R3): `ps8_varlen_q1.faa` / `ps8_varlen_s1.faa` and `ps8_varlen_q2.faa` /
  `ps8_varlen_s2.faa` with `tests/fixtures/phi/cx12c.pat` (`C-x(1,2)-C`), exercising variable-length pattern
  hits starting at the same offset (`CACC`) under `-culling_limit` and `-best_hit_*`.
- `phi_empty_*.faa` (line RG-ID, phi-empty-query-report; rows `db.phi.own.*` of `psiblast.phi.tsv`): PHI-BLAST queries
  beside records without letters. `phi_empty_two.faa`: two such records after the first of three queries. With `-parse_deflines`:
  `phi_empty_ids.faa`: `q1` without letters, then `Q1` and `q2`; `phi_empty_ids_mid.faa`: `q1`, `Q1` without letters, `q2`;
  `phi_empty_equal.faa`: `gb|AAA00001.1|` without letters, the same id with letters, then `hB`; `phi_empty_dbid.faa`: a
  record without letters with the id of a sequence of `tests/db_search/taxfilter/tfp`, then `hC` and `hB`.
- `ps8a2_set_q.faa` and `ps8a2_set_s.faa` (line PS, PS8a-2; rows `db.phi.set.0` and `db.phi.ss.set.*` of
  `psiblast.phi.tsv`, pattern `tests/fixtures/phi/wcx2hw.pat` `W-C-x(2)-H-W`): a random 300-letter query (Python's
  `random.Random(7)`, letters without `W`) with the pattern at 51 (`WCAAHW`) and 251 (`WCKLHW`), and a subject of
  40 random letters, the query's first 150 letters, 30 random letters, its last 150 and 40 random letters: with
  `-sum_stats true` the two places' HSPs link into one set of two, which outfmt 0 shows as `Expect(2)`.
- `ps15b2_othr_*.faa` (line PS, PS15b-2 fix 1): subjects of the molecule-`other` PSSM
  `tests/fixtures/pssm/ps15b2_tk_other_stdaa.asn.gz` (rows `db.ps15b2.p.othr.*`), from `tk.faa`: `del100` without
  letter 101 (a query letter against a gap of the subject on a query row of its own: NCBI 2.17.0's merge writes
  through a null row, SIGSEGV), `cover` that subject and letters 2-300 (another subject's block opens that row: NCBI
  answers), `t2a_s1` letters 1-121 with a `W` after letter 61 (a later pass finds no row of its HSP), `t2a` that
  subject and letters 101-192 with a `W` after letter 132 (with `-evalue 1e-10`, the two HSPs order their shared
  segments in two ways), `tk195` letters 195-313 (at `-num_iterations 2`, round 2's two HSPs leave a segment's
  start behind its row's end when NCBI orders the segments: NCBI reads past the row's end, `CObject is corrupted`).
- `ps8b_tk30.faa` (line PS, PS8b): letters 1-30 of `tk.faa` (one place of `tests/fixtures/phi/ploop.pat`), the query of
  rows `db.phi.b.tk30.*` against `tests/db_search/ps8b_qid`: PHI-BLAST's rounds in outfmt 11, whose archive of round 2
  stays under 64 KB.
- `ps8b_q3_first.faa` (line PS, PS8b): the first query of `ps8_q3.faa` alone, NCBI's run of row
  `db.phi.b.q3first.it2.6` that writes the rows LOSAT writes before its refusal of `db.phi.b.q3.it2.6` (NCBI crashes at
  the second query of three).
- `ps8b_o2.faa` and `ps8b_e_o2.faa` (line PS, PS8b fix round 1): RAS2 of *S. cerevisiae* with an `O` as its 201st
  letter and a second place of `tests/fixtures/phi/ploop.pat` (two results of one PHI query, the first with the query's
  message), and the same after a record without letters (`empty first`: each result carries the message of the
  batch's record of its index), rows `db.phi.b.o2.5` and `db.phi.b.eo2.5`.
- `ps8b_w1.faa` and `ps8b_w2.faa` (line PS, PS8b fix round 2): the first lines of `tk.faa` with a hyphen on line 3 (`w1`), and
  two records, a hyphen on line 3 and a digit on line 7 (`w2`), so that the FASTA reader warns once for each query: the rows
  `db.phi.b.w1.{5,0,it2.5}` and `db.phi.b.w2.{5,6}` pin the warnings' number and order in BLAST XML (outfmt 5) of one PHI round.
- `ps8b_b1.faa` (line PS, PS8b fix round 4): `tk.faa` with a digit inserted on line 3 (the FASTA reader's warning of an
  invalid residue), the query of rows `db.phi.b.x2.b1.it2.{15,16}` and `db.phi.b.x2.ws5.it2.15`: PHI-BLAST with rounds writes
  the start of the JSON and XML2 documents before the warning, as NCBI does.
- `tests/fixtures/phi/cpp.pat` (`C-P-P-G-G-G-E-P`) and `wlnaw.pat` (`W-L-N-A-W-S-K`) (line PS, PS8b fix round 3e): one place each
  in `tests/db_search/ids/pdup_q.faa` and `tests/db_search/pdbchain/q_dualx.faa`, the PHI queries of rows `db.phi.b.pdb.*`
  against `tests/db_search/pdbchain/pdbdual` and `pdbdualx`, whose subject's load throws (a duplicated pdb Seq-id).
- `sw_lpinf_BDT63560.faa` and `sw_lpinf_BDT63579.faa` (line PS-SW, row PS12c fix round 1; rows `db.sw.evnan.p.lpinf.*`
  of `psiblast.sw.tsv`): the subjects BDT63560.1 and BDT63579.1 (4,023 letters) of `tests/db_search/paja`, searched with
  the PSSM `tests/fixtures/pssm/ps7c_lambda_pinf.asn` (Lambda +inf) under `-comp_based_stats 0 -evalue 1000
  -use_sw_tback`: each first alignment passes, the lists' Spouge e-values are NaN and none is kept, so the output
  is empty (rows `db.sw.evnan.p.lpinf.e1000.*`); NCBI BLAST+ 2.17.0 took 576 s on BDT63579.1 (it tests every
  forbidden range at each cell), LOSAT 7 s. With `-searchsp 1000000` the e-value is Karlin-Altschul's, 0 for a
  positive score, so the list is kept with bit scores of inf (row `db.sw.evnan.p.lpinf.searchsp.BDT63560.sw.6`:
  1,033 alignments, 52061 bytes). `sw_lpinf_BDT63560.faa` is also the `-subject` of the refusal rows
  `db.sw.evnan.r.lambda_nan.{pinf,dmax}.s.lpinf_BDT63560.6` (row PS12c fix round 2): with the PSSM
  `tests/fixtures/pssm/ps7c_lambda_nan.asn` (Lambda NaN) under `-comp_based_stats 0 -use_sw_tback` and `-evalue`
  +inf or DBL_MAX, the match keeps no alignment, NCBI BLAST+ 2.17.0 crashes on its list without HSPs (SIGSEGV) and
  LOSAT refuses.
- `ps15b4_*.faa` (line PS, PS15b-4, rows `db.ps15b4.*` of psiblast's outfmt 13 to 16): `ps15b4_q3nh.faa`
  (`tk.faa`, a query without hits, `rnd.faa`), `ps15b4_esc.faa` (`tk.faa`'s letters with the title
  `a "quoted" \back & <lt> title`, the escapes of XML2 and JSON), `ps15b4_phi_two.faa` (`tk.faa` and BDT63550.1 of
  `tests/fasta/PajaWSV.faa`, two queries with the pattern of `tests/fixtures/phi/ploop.pat`), `ps15b4_phi_gap.faa`
  (a record without letters, then `tk.faa`: PHI-BLAST reports the batch under the first), `ps15b4_phi_lc.faa`
  (`tk.faa` with its first 9 letters in lower case: with `-lcase_masking` PHI-BLAST's results carry that mask) and
  `ps15b4_nzp_self.faa`
  (`sM_nz_p` of `tests/db_search/nz_p.faa`: with `-parse_deflines` the database holds the query's Seq-id, which
  LOSAT refuses in psiblast's outfmt 13 to 16), `ps15b4_nohit.faa` (a query without hits in the databases of
  `tests/db_search/multidb`), `ps15b4_mix_held.faa` (`multidb/pq_1.faa`'s letters under
  `ref|NP_100001.1|`, which `multidb/hpP` and `pP` hold: with `-parse_deflines` LOSAT refuses it in psiblast's
  outfmt 13 to 16 against a list with `multidb/pU`, a database without the accession table) and
  `ps15b4_q1u.faa` (`qp1` and `qpU` of `multidb/pq_U12.faa`, in that order: with `PRE_FETCH_SEQS_LIMIT=4`
  against `multidb/pP pU` the first reads one by one and the second is prefetched).

PS15b-6 (2026-12-01) adds `ps15b6_alt.faa` (the serpin `gb|AB000001.1|`, then the kinase `ref|AB000001.1|` of
`../../db_search/delta/q_dup.faa`: two Seq-ids that do not match, which NCBI's scope finds as one; with `-parse_deflines`
NCBI shows the second query in the first query's XML2 and JSON report against a database, which LOSAT refuses) and
`ps15b6_weak.faa` (`gb|AB000001|`, then `ref|AB000001.1|`: NCBI's scope weakly matches the unversioned first query against
the versioned second query and shows the second query in the first query's report, which LOSAT refuses).

Line RG item X7-2c (2026-12-04) adds `x72c_rej_several.faa` (`gb|EEE00005.1|` of `ids/pdup_ab`, which two sequences hold), `x72c_rej_taxname.faa` (`gb|EEE00006.1|` of `ids/pdupe_t`, whose title NCBI makes from the taxonomy database's name of its source) and `x72c_rej_nodefline.faa` (`sp|P01923.1|` of `aliaskeys/p_abovecut`, whose lookup in that database, restricted by FIRST_OID, gives its first sequence, OID 1): the queries of the rows `db.ps15b4.r.x72c.*` and `db.dl15b6.r.x72c.*` (psiblast and deltablast, `-outfmt 15`), where NCBI writes the XML2 and JSON report with exit status 0. LOSAT refused them by decision XT-X7-2c-4; it writes NCBI's report for `x72c_rej_several.faa` since decision XT-X7-2c-14 and for `x72c_rej_nodefline.faa` since decision XT-X7-2c-12 (rows `.several.15` and `.nodefl.15`, exit status 0), and refuses `x72c_rej_taxname.faa` still (rows `.taxname.15`).

Line DBID-HLB item hlb-b3 (2026-12-22) adds, for the rows `db.hlb.ps.phi.sp.*` of `psiblast.hlb.tsv` (psiblast
`-phi_pattern tests/fixtures/phi/nglst.pat` with `-subject` records read with `-parse_deflines`), `hlbb3_qxy.faa` (one
query, NGLST at 31 and 126: two pattern occurrences; its letters 1-65 are `x`'s, 66-190 `y`'s), `hlbb3_sp_xy.fa`
(`pir||ABCD x`, 65 letters, found by occurrence 1, then `pir|ABCD| y`, 125 letters, found by occurrence 2 with the
better E-value, so first in the query's merged hit list; NCBI's lookup by `pir|ABCD|` finds `pir||ABCD`, not the
reverse) and `hlbb3_sp_yx.fa` (the same letters with the two names swapped). Review rvb3 (B1, S1) adds, for the rows
`db.hlb.ps.phi.sp.nd_*` and `db.hlb.ps.phi.sp.ne_xy.0`, `hlbb3_nd_xy.fa` (`pir|EFGH| a`, `x`'s letters, and
`pir|ABCD| b`, letters 21-55 of `x`, both found by occurrence 1; `pir||ABCD c`, `y`'s letters, found by occurrence 2),
`hlbb3_nd_yx.fa` (the names of `b` and `c` swapped) and `hlbb3_ne_xy.fa` (`pir||ABCD c`, `y`'s letters, and
`pir|ABCD| d`, letters 41-85 of `y`, both found by occurrence 2 alone).

Line RG-XT (2026-12-30) adds `slc_tk.faa` for the rows `db.slc.*` of `psiblast.slc.tsv` (`-subject` with `-lcase_masking`):
BDT63550.1 of `tests/fasta/PajaWSV.faa` six times, its letters in lower case from end to end (`slc_all`), nowhere (`slc_upper`),
in the first half (`slc_head`), in all but two of twelve letters (`slc_comb`), from the second letter to
the end of the first third (`slc_first`) and in the last two thirds (`slc_tail`).
