# Inputs of the `-db` fixtures

Used by `LOSAT/tests/db_search_fixtures.py` and `LOSAT/tests/db_search_manifest/` (rows that run
`losat blastp -db ...`, `losat blastn -db ...`, `losat tblastn -db ...`, `losat blastx -db ...` or `losat tblastx -db ...` against frozen NCBI BLAST+ 2.17.0
`blastp -db ...`, `blastn -db ...`, `tblastn -db ...`, `blastx -db ...` or `tblastx -db ... -num_threads 1` bytes; the manifest's `program` column says which). NCBI is the
comparison oracle only; the tests read the committed files and run no NCBI program.

FASTA files:

- `residues.faa`: the records of `subjects()` of the DB-3 residue experiment whose sequence has no `-` (17
  records: a plain copy, three- and four-letter replacements of O U * B Z J X, a beta chain with U and O, and a
  ten-letter record).
- `residues_gap.faa`: all records of `subjects()` (20 records; `s_dash`, `s_dashrun` and `s_mix` hold `-`).
- `residues_q.faa`: the records of `queries()` (five queries).
- `o_stored.faa` / `o_stored_q.faa`: an alpha chain with a tract of 24 Q and twelve O (`s_o`, `q_o`), the
  same with X (`s_x`), without them (`s_plain`, `q_plain`), and a ten-letter record. NCBI's composition redo
  reads the stored O (26), which is not the X the query holds for its own O, so `q_o` against `s_o` is not
  "near identical", the subject is SEG-filtered and scores 266 bits; against `s_x` it scores 307 (and
  `-subject` gives 307 for both).
- `oseed.faa` / `oseed_q.faa` (rows `db.oseed.*`, line NP item DBO): `oseed_o`, 20 V, `AOA`, 10 V, `AOA`, 20 V, and
  `oseed_x`, the same with X; the queries `q_o`, `q_x` and `q_ox` are the same with I for V and O, X, or O then X in the
  two words. A query word `AXA` (the query's O is read as X) scores 7 against itself with BLOSUM62, under the threshold
  11, so NCBI's lookup table holds it under its own letters only: it finds the stored `AXA` of `oseed_x` and not the
  stored `AOA` of `oseed_o`, which it would meet only as a neighbour (O scores as X). At `-threshold 7` (`db.oseed.t7.6`)
  it is a neighbour of `AOA` and both subjects are found; with words of 6 (`db.oseed.w6.6`) the compressed alphabet
  has no letter for O or X. `oseed_bx_q.fna` is `q_x` as DNA (ATT for I, GCT for A, NNN for X), the BLASTX query of
  `db.oseed.bx.6`.
- `len0_l0015` (rows `db.ung.len0.*`, line NP item O4b, PR (c)): the subject of `tests/fasta/outfmt0/len0_l0015_s.faa`
  (one protein of 189 letters), searched by the 3 proteins of `len0_l0015_q.faa` with `-ungapped -window_size 0
  -word_size 7 -threshold 9 -matrix PAM30 -seg yes`: query `q1` shows an ungapped HSP of length 0 at subject offset 23.
- `oreal.faa` / `oreal_q.faa` (row `db.oreal.psi.6`, line NP item DBO): four proteins of `LOSAT/tests/fasta/AP027132.faa`
  (records `a_BDV02837.1`, `a_BDV02907.1`, `a_BDV02938.1`, `a_BDV02956.1`) with 2 % of their letters replaced by O, X or U, and a protein of
  `AP027131.faa` (`BDV02481.1_x`) with 3 % replaced by X (a fixed pseudo-random generator; the set was cut down from 1,116
  such proteins while NCBI's result stayed apart from that of a search that reads a stored O as X). In PSIBLAST's
  iterations 2 and 3 the PSSM scores a stored O with its own score for O (`BLAST_SCORE_MIN` at a position that has
  aligned sequences, the matrix's score of X at one that has none), not with its score for X.
- `opssm.faa` (row `db.opssm.inpssm.6`, line NP item DBO): `opssm_o`, 40 random letters, 12 O and 40 random letters (a
  fixed pseudo-random generator), and `opssm_x`, the same with X. The row's `-in_pssm` query
  `LOSAT/tests/fixtures/pssm/dbo_qx_o9.asn.gz` is NCBI's `-out_pssm` of `psiblast -query` `q_x` of `oseed_q.faa`
  `-db oseed -num_iterations 2 -comp_based_stats 0`, with the score for O set to 9 at every position (the other scores
  and the frequency ratios as NCBI wrote them): NCBI finds the 12 stored O at every query offset, which a search that
  reads them as X (score -1) does not.
- `o_stored_bx_q.fna`: `s_x` back-translated with its twelve X as `NNN` codons, the BLASTX query of `db.o_stored.bx.8`
  (BLASTX reads the stored O of `s_o` as stored, 154 identities; `-subject o_stored.faa` reads it as X, 166, row
  `pyl.blastx.ostored.8` of `outfmt0_manifest.tsv`).
- `bx_title_stop_q.fna`: two records with a title that ends with 24 nucleotide letters; the first has a
  hyphen and an invalid letter (`7`) in its first data line, the second starts with a line that is not plausible
  data, the BLASTX query of `db.bxtitle.stop.6` (NCBI writes the first record's title warning after its data
  warnings, then stops; the second record's title warning is never posted).
- `bx_title_later_q.fna`: the same first record; the second has a data line `EF-` (no nucleotide letter: a hyphen
  and two invalid letters, with their warnings), then a line that is not plausible data, which NCBI still checks
  because the record has no residues yet (`db.bxtitle.later.6`).
- `bx_gap_first_q.fna`: a gap line `>?5` and 60 nucleotides, then the record `r1`, the BLASTX query of
  `db.bxgap.first.6` (with `-parse_deflines` NCBI stops at line 1: `Input doesn't start with a defline or
  comment`) and of the control `db.bxgap.first.nopd.6` (without it the gap line starts a record without a
  defline). `bx_gap_comment_q.fna` is the same after a comment, a blank line and a `#` line
  (`db.bxgap.comment.6`: NCBI names line 4), and `bx_gap_bad_q.fna` starts with `>?abc` instead
  (`db.bxgap.bad.6`: NCBI stops at line 1 before it parses the gap).
- `bx_prescan_data_q.fna`, `bx_prescan_gap_q.fna`: a data line, or the gap line `>?5`, before any defline,
  then the record `r1` whose title is not US-ASCII (`café x`), the BLASTX queries of `db.bxprescan.*`: with
  `-parse_deflines` NCBI stops at line 1 (`Input doesn't start with a defline or comment`) in every format,
  before any title is written (and before it fails on that one). `bx_prescan_badgi_q.fna`: the record `r0` with that title, then `>gi|abc`, which
  NCBI cannot read as a Seq-id under `-parse_deflines` (`Could not construct seq-id from 'gi|abc'`): in one batch
  the error comes before `r0` is written, with `BATCH_SIZE=1` after; with `BATCH_SIZE=0` (`db.bxprescan.bs0.*`, without
  `-parse_deflines`) NCBI reads no query and stops with `Empty CBlastQueryVector`. `bx_prescan_badgi_big_q.fna`: the same with
  10,200 nucleotides in `r0`, more than BLASTX's batch of 10,002 letters (`db.bxprescan.badgi.big.5`,
  `BATCH_SIZE=1000000`: one batch).
- The rows `db.bxgapline.*` search `bslice` with `LOSAT/tests/fasta/outfmt0/bx_gapline_q.fna`, the query of the
  `-subject` rows `gapline.blastx.*` of `outfmt0_manifest.tsv`: gap lines of bad sizes (`>?abc` before any
  defline, `>?0`, `>?unk`, `>?99999999999`, `>?-5` as a record's last line), text after the size and unknown,
  conflicting or unclosed modifiers, which NCBI reads as `ParseGapLine` does (a gap of 1 after `Bad gap size`,
  warnings for the rest).
- `p3.faa`: records p01, p03 and p08 of `LOSAT/tests/seqdb/prot.faa`, in that order.
- `d1_q.faa`: D1, a hit that `-db` keeps and `-subject` drops. Two proteins of `LOSAT/tests/fasta/WSSV.faa`
  (YP_009220551.1 and YP_009220614.1: for each, NCBI `blastp -db paja -outfmt 6` prints 2 rows and
  `blastp -subject tests/fasta/PajaWSV.faa -outfmt 6` prints 1), then `nohit`, a 72-residue low-complexity
  glycine/serine sequence for which NCBI `-db paja` reports no hit. For the whole file: 4 rows with `-db`, 2
  rows with `-subject` (outfmt 6).
- `gapmix.faa` (DI-12): six proteins of the CDS translations of Salmonella Typhi CT18 (AL513382.1, from the
  drop-in survey's Roary data, the first six of at least 120 residues without `-`) with `-`: one inserted in
  the middle (`ins1_pA`), one replacing a residue (`rep1_pA`), a run of three (`ins3_pB`), one at the
  end (`end1_pC`), two at the start (`lead2_pC`), at the start, in the middle and at the end (`sme_pD`), one every
  15 residues (`every15_pE`), none (`ctrl_pF`), and records of `-` only (`allgap5`, `onegap`).
  `gapmix_q.faa`: the six proteins without `-`; `gapmix_q.fna`: the same back-translated with one codon per
  letter (the BLASTX queries).
- `nohit.faa`: `GGGGG`, a query without hits in `nophr` (the database of `LOSAT/tests/seqdb/prot.faa`).
- `empty.faa`: an empty query file.
- `split_q.faa`: one query of 20,600 letters (a fixed pseudo-random filler with records p10, p05, p06 and p01 of
  `LOSAT/tests/seqdb/prot.faa` at 1001, 9851, 15001 and 20401), which NCBI searches in two chunks (CHUNK_SIZE
  10000, overlap 100: [0, 10000) and [9900, 20600)); rows `db.split.*` against `LOSAT/tests/seqdb/db/prot_v4`.
- `vol2.faa`: `A` (record p10 of `LOSAT/tests/seqdb/prot.faa`) and `B`, the same with every fifth letter
  replaced by `W` (`A` where it is `W`); `vol2_q.faa`: `A` as the query.
- `q3b_chains.faa` (rows `db.ps.q3b.*` of psiblast `-sum_stats true`, line RG item Q3b): eight subjects made of parts
  of `LOSAT/tests/fasta/psiblast/tk.faa` with some letters changed and random letters between them (a fixed
  pseudo-random generator), whose HSPs with that query form linked sets: two parts far apart (`split2`), close
  (`split2_close`) and in reverse order (`reversed2`), three parts (`split3`), overlapping parts (`overlap`), two weak
  parts (`weak2`), one part (`single`) and one part three times (`tandem`).
- `q3b_weak.faa` (rows `db.cnt.l0q3w.*` through `dbcounts/l0q3w.pal`, review 4 R4-S1 and review 5 R5-S1 and R5-N2 of
  D1a-3): five subjects, each 20 random letters, `LOSAT/tests/fasta/psiblast/tk.faa` 1-110 (the strong part), a barrier
  of 30 letters chosen to score lowest against the query letters they meet on the two parts' diagonals, a weak part a few
  letters after the strong part in the query and 30 after it in the subject (so the two HSPs link with a small gap) and a
  barrier tail. The weak parts: `weak10` tk.faa 118-127, `weak11` tk.faa 115-125, `gap7` tk.faa 118-124, `W`, tk.faa
  125-131 (two stretches that each score below the gap trigger), `gap7p` the same as `gap7`, `long8k` tk.faa 118-127 with
  D127E followed by 7,810 random letters (8,000 in all). `weak10`, `weak11` and `gap7` choose the barrier with BLOSUM62:
  with the matrix no gapped extension crosses it with an X-drop of 15 bits, while with the PSSM
  `tests/fixtures/pssm/ps4_tk_paja.asn.gz` the strong HSPs of `weak11` and `gap7` cross it. `gap7p` (a barrier of 36)
  and `long8k` choose it with BLOSUM62 and the PSSM, so that neither extension crosses it. Generator:
  `remaining-gaps-20261112/D/fixtures/make_q3b_weak.py` (Python 3 only; a fixed pseudo-random generator for the random
  letters).
- `q3b_long.faa` (rows `db.ps.q3b.long.*` and `db.oldfsc.blastp.split.6`): one protein of 21,000 random letters (a fixed
  pseudo-random generator) with `LOSAT/tests/fasta/psiblast/tk.faa` planted at 500, 9,800, 14,000 and 20,500 (cut at the
  end), a query that NCBI splits into chunks of 10,000 that overlap by 100.
- The database `x2g_c0054` (rows `db.x2g.*`, line RG item X2g) is the subject
  `LOSAT/tests/fasta/outfmt0/x2g_c0054_s.faa` (70 random letters, case c0054 of the line's survey; its query is
  `x2g_c0054_q.fna` there): with `-ungapped -window_size 0` and a low `-threshold`, the search reports one-hit
  ungapped HSPs of length 0. `x2g_f0616`, `x2g_f3147` and `x2g_f1144` are the subjects `x2g_f0616_s.faa`,
  `x2g_f3147_s.faa` and `x2g_f1144_s.faa` there (cases of the line's format survey: an HSP of length 0 in frame
  -2, in frame +1 at query offset 0, at subject offset 0), `x2g_ms` the two subjects `x2g_ms.faa` (with the two
  queries `x2g_mq.fna`, the second's HSP of length 0) and `x2g_rk` the two subjects `x2g_rk.faa` (the one
  ranked second holds the HSP of length 0 of `x2g_f0616_q.fna`); `x2g_rk_ver.faa` and `x2g_rk_lcl.faa` there are its
  letters under the ids `gb|AAA00001.1|` and `gb|AAA00001.2|`, and `lcl|AAA00001` and `gb|AAA00001.1|` (written by hand
  for the rows `db.html.bx.x2g.rk.ver.subj.pd.f0` and `db.html.bx.x2g.rk.lcl.subj.pd.f0`: two versions of one accession,
  and a local id before a versioned one). `x2g_s1`, `x2g_s1z` and `x2g_s1d` are the
  subjects `x2g_s1_s.faa`, `x2g_s1z_s.faa` and `x2g_s1d_s.faa` there (pairs of the line's probe s1c, built for
  one-hit HSPs of length 0: with `x2g_s1_q.fna` one at subject offset 1 and, without the subject's first letter,
  one at offset 0; with `x2g_s1d_q.fna` two, the subject written twice), whose every HSP has length 0.
  `x2g_p0127` is the subject `x2g_p0127_s.faa` there and `x2g_ord` the three subjects `x2g_ord.faa` (rows
  `db.x2g.bx.of.*`, line RG T3c after X2g; titles `x2g p0127 subject` and `x2g ord subjects`, `-blastdb_version 4`):
  `x2g_p0127_q.fna` / `x2g_p0127_s.faa` is the pair p0127 of the X2g-1 probe P1 (`p_gen.py p 150 20261116 36 300
  12 150`), whose HSP of length 0 starts at a codon of an HSP of the query's frame +1, where NCBI's
  query-anchored merge frees a segment it still reads; `x2g_ord.faa` holds p0127's subject, a protein that
  matches the first 48 nucleotides of P1's p0055 query in frame +1, and p0055's subject, and `x2g_ord_q.fna` and
  `x2g_ord_q2.fna` the two queries in both orders. `x2g_r11_001` and `x2g_r11_019` (rows `db.x2g.bx.of.r11_*`,
  line RG T3c fix 3; titles `x2g r11_001 subjects` and `x2g r11_019 subjects`) are the five subjects
  `x2g_r11_001_s.faa` and `x2g_r11_019_s.faa` there, with their queries `x2g_r11_001_q.fna` (one) and
  `x2g_r11_019_q.fna` (two): the sets r11_001 and r11_019 of the seed-11 fuzz of the review 3 of T3c
  (`gen_sets.py 11 30`), whose HSPs of length 0 with `-strand minus` make segments of length 0 of a query row,
  where NCBI's `FillUnalignedRegions` frees one that it still reads.

- The database `bx_html_ver` (rows `bx_html_ver_c3_*` of `LOSAT/tests/blast_formatter/cases.d/d64-x5.tsv`, line WQA item D64-x5,
  2026-12-23; title `bx html ver subjects`, `-parse_seqids -blastdb_version 4`) is the two subjects
  `tests/fasta/outfmt0/bx_html_ver.faa`, two versions of one accession (`gb|ABC00001.1|` and `gb|ABC00001.2|`),
  with the query `bx_html_ver_q.fna` there; NCBI's blastx `-outfmt 11` archive of the pair, its third Seq-align
  cut, is `LOSAT/tests/blast_formatter/in/bx_html_ver_c3.asn`:

        makeblastdb -in tests/fasta/outfmt0/bx_html_ver.faa -dbtype prot -parse_seqids \
            -out tests/db_search/bx_html_ver -title "bx html ver subjects" -blastdb_version 4

- The database `bf_ins` (rows `bp_ins*` of `LOSAT/tests/blast_formatter/cases.d/d64-x5.tsv`, line WQA item D64-x5,
  2026-12-23; title `bf ins subject`, `-parse_seqids -blastdb_version 4`) is the one subject
  `tests/fasta/outfmt0/bf_ins.faa`, `q1` (3200 letters), the first of the two queries `bf_ins_q.faa` there; NCBI's
  blastp `-parse_deflines -outfmt 11` archive of the pair, edited (its rows' comment), is
  `LOSAT/tests/blast_formatter/in/bp_ins1900_c3050.asn` and `bp_ins1400_c2300.asn`:

        makeblastdb -in tests/fasta/outfmt0/bf_ins.faa -dbtype prot -parse_seqids \
            -out tests/db_search/bf_ins -title "bf ins subject" -blastdb_version 4

- The database `bn_cutq` (rows `bn_cutq_*` of `LOSAT/tests/blast_formatter/cases.d/d64-insreads.tsv`, line WQA item
  D64-insreads, 2026-12-24; title `bn cutq subjects`, `-parse_seqids -blastdb_version 4`) is the two subjects
  `tests/fasta/outfmt0/bn_cutq.fna`: `s1` (260 letters) and `q1` (402 letters), the first of the two queries
  `bn_cutq_q.fna` there (random letters; `q2` is q1's last 200 letters with two of them changed, and s1 is q2 between
  30 letters on each side); NCBI's blastn `-parse_deflines -outfmt 11` archive of the pair, edited (its rows'
  comment), is `LOSAT/tests/blast_formatter/in/bn_cutq_c400.asn` and `bn_cutq_c400r.asn`:

        makeblastdb -in tests/fasta/outfmt0/bn_cutq.fna -dbtype nucl -parse_seqids \
            -out tests/db_search/bn_cutq -title "bn cutq subjects" -blastdb_version 4

- The database `x2d_a0m` (rows `db.x2d.*`, line RG item X2d; title `x2d a0m subjects`, `-blastdb_version 4`) is the
  two subjects `LOSAT/tests/fasta/outfmt0/x2d_a0m_s.fna`: `x2d_a0_r0`, whose frame +1 ends with the word W V K and
  two letters, and `x2d_motif`, a match of the PSSM `LOSAT/tests/fixtures/pssm/x2d_d50.asn.gz`'s rows 18 to 29 (rows from 0).
  That PSSM scores its `-` column 50 at rows 13 to 15, so with `-window_size 0 -threshold 1` the one-hit alignment
  of length -1 on that word gets its gapped start on frame +1's NULLB; `x2d_b1m_s.fna` there is the same with
  `x2d_b1_r0` (the word and one letter: the start one past the NULLB). Made by the line's `gen_x2d.py` (the
  PSSM's rows of -6 but row 9 at -61, W +60 at row 10, V -60, K +1, S +4 at row 14, the motif MHYFREDQILTA at
  +25; subjects of random codons without another TGG or any CCA, so that no other frame holds a W).
  `x2d_m3_s.fna` there (rows `db.x2.tblastn.pssmpast.*`, line RG J2A, from its review 1) is the reverse complement of
  `AA` and `x2d_b1_r0`: its frame -3, the last frame of NCBI's translation buffer, ends with the word and one letter.
  `x2d_d50r.asn.gz` is `x2d_d50.asn.gz` with its `-` column at 50 on rows 16 to 20 too (title `x2d dash 50 rows
  13-20`; `gzip -9n` of the text PSSM), so that the window's NULLBs past frame -3's NULLB sum above 0.

- The databases under `x2d2/` (rows `db.x2d2.*`, line RG-XS2 item X2d-2; `-blastdb_version 4`, built with
  `makeblastdb -dbtype nucl -blastdb_version 4`) are single- and two-sequence nucleotide databases of
  `LOSAT/tests/fasta/x2d2/{a0_r1,a0_r2,a0_r2_m,fm1_r0,fm1_r1,fm1_r2}.fna`, exercising frame +1 and -1 with 0, 1 and 2
  remainder bases past the frame's last codon for `-in_pssm -window_size 0` NULLB-start reporting.
  `LOSAT/tests/fixtures/pssm/x2d_w10.asn.gz` is `x2d_d50.asn.gz` with row 10 `W` set to +10 and row 11 `V` to -10 so
  ungapped NULLB-start alignments (`Sub(2)` / `Sub(1)`) map to an empty alignment under `-subject` (`eBadAlignment`).
  `LOSAT/tests/fixtures/pssm/x2d_w20.asn.gz` sets row 10 `W` to +20 and row 11 `V` to -20 so negative-frame `-db`
  NULLB-start alignments whose entire edit script lies in the trailing `Sub(k)` segment leave an empty subject row
  (`Row is empty` in pairwise/XML/XML2/JSON/prefetch and `Row 1 contains gaps only.` in tabular).

- The database `dxs_n` (rows `db.dxs.blastn.d*`, line RG series D, item xml-stream, fix round 2, 2026-11-28; title
  `dxs subjects`, `-blastdb_version 4`, NCBI BLAST+ 2.17.0 `makeblastdb -in LOSAT/tests/fasta/outfmt0/dxs_s.fna
  -dbtype nucl`) holds `pa` (93 bases, which the query `na` of the files `dxs_*` hits) and a subject titled `, ,`
  (which `r` of `dxs_na_r.fna` hits): a `-db` search whose XML2 or JSON report of a query titled `, ,` NCBI crashes
  on when it makes that report, after the reports before it (remaining-gaps DECISIONS D-SO-8); NCBI writes the
  database's title `, ,` as it is (row `db.dxs.blastn.dnar.16`).
- The database `xs_w12w11` (rows `db.xs.*`, line RG item X-short; title `xs w12 w11 subjects`, `-blastdb_version 4`) is
  `LOSAT/tests/fasta/outfmt0/xs_w12w11_s.fna`: `w12` (`TGGTGGTGGTTT`, 12 bases) and `w11` (`TGGTGGTGGTT`, 11 bases),
  whose frame +1 is W W W, the last three letters of the query `xs_q.faa` (`MHYWWW`). NCBI BLAST+ translates a subject's
  frames for its traceback only from 12 bases (blast_hits.c:1162-1164); with `-window_size 0` the one-hit HSP on `w11`
  reaches the traceback, which reads the translation never made (NCBI crashes, LOSAT refuses). `xs_*_s.fna` there:
  the same words and their reverse complements (`m11`, `m12`, frame -1) at 9, 11 and 12 bases, and `h11`/`h12`
  (`ATGCATTATTT`, M H Y in frame +1) for the PSSM `x2d_d50.asn.gz`, whose motif rows 18-20 score M H Y +25 each. `xs_long32_s.fna` is
  `w11` followed by 21 A, searched in `-subject_loc` 1-11 and 1-12 (NCBI measures the range).
  `xsb_*` (rows `db.xs.tblastn.bat.*`, line RG item X-short-bat): two query batches (`BATCH_SIZE=1`) whose second
  is refused there. `xsb_qa.faa` is `qa` (31 residues); `xsb_s.fna` is `pa`, its back-translation (93 bases), then
  `w11`: `qa` hits only `pa`. `xsb_q.faa` is `qa` then `q` (`MHYWWW`), `xsb_k.faa` is `qk` (`SRPP`, which hits only
  `w12` of `xs_w12w11`) then `q`, and `xsb_ql.faa` is `qa` then `ql` (`qa` ten times, 310 residues, which
  `CHUNK_SIZE=100 OVERLAP_CHUNK_SIZE=80` split into chunks that NCBI would split again, and
  `CHUNK_SIZE=-100 OVERLAP_CHUNK_SIZE=-200` into a first wrapped chunk that covers it and chunks without a query, at
  which NCBI's `CQuerySplitter::Split` stops first), and `xsb_qg.faa` is `qa` then `qg` (`qa` eight times, 248
  residues, which `CHUNK_SIZE=-100 OVERLAP_CHUNK_SIZE=-200` split into 2 chunks with gaps between them, row
  `db.xs.tblastn.bat.gap.6`). `xsb_qk.faa` is `qk` alone, row `db.xs.tblastn.bat.qk.6`, whose report is what NCBI writes
  before it crashes in row `db.xs.tblastn.bat.db.6`, as row `db.xs.tblastn.bat.qa.6` (`.qa.7`) is for rows `.6` (`.7`).
  Rows `db.xs.tblastn.bat.nosub.7` and `.nosubneg.7` search
  `xsb_ql.faa` in `taxfilter/tfn` with `-negative_seqidlist seqidlist/sl_tfn_all.txt` (every id: no subject left),
  where NCBI still splits `ql`'s batch and stops; `xsb_l.faa` is `ql` alone, one batch, for rows
  `db.xs.tblastn.bat.min1*.6` on `aliaskeys/n_min1` (`MIN_SEQ_LENGTH 1`), where the setup of the first chunk that NCBI
  searches fails (`The average subject length is too short`) unless a chunk stop comes first, and
  `db.xs.tblastn.bat.e0.6` on `aliaskeys/e_nF` (volumes without an OID), whose setup fails to read the length of OID 0
  (`Database memory map file error`), and `db.xs.tblastn.bat.nosq.6` on `arch_tbn_snucl_nonsq` (no sequence file), whose
  search fails to read the first sequence of chunk 0 (the same error).
  `xsb_nanr.fna` (row `db.xs.blastx.bat.bank.t2.6`, line RG item X-sb2n-rows) is `na` of `xsb_na.fna` (`pa`, 93 bases)
  then `nr`, the first 8,714 of 9,000 random bases (Python's `random.Random(1124)`, `choice("ACGT")` 9,000 times):
  with `-word_size 5 -threshold 1` the words of `nr`'s batch need more than 1024 overflow banks of the compressed table
  from its first 8,694 bases (LOSAT's count of NCBI's cells, by bisection; under memcheck NCBI's first write past its 1,024
  bank pointers comes at 8,694 bases, none at 8,693), where NCBI 2.17.0 writes past them (up to 8,704 bases it ended with
  exit 0, the pointer past the array of 8,192 bytes landing in the 8 spare bytes of glibc's block; at 8,714 it
  crashes). Since line RG item Q-BANK=B (2026-11-30) LOSAT searches to the end there (approved exception Q-BANK,
  PD-LOSAT-NCBI-DEFECTS exception 42); the row of `-threshold 2`, whose words fit, is the only one that keeps the file.
- `xsb_qb_pS.faa` (BLASTP `-task blastp-fast` and TBLASTN) and `xsb_qb_xS.fna` / `xsb_qb_xC.fna` (BLASTX), rows
  `db.xs.{blastp,blastx,tblastn}.qbank.*` (line RG item Q-BANK=B, probe `remaining-gaps-20261112/X/x2/qbank/probe`,
  generator `qb_lib.py`), all with `-word_size 6 -threshold 0.1` against `xsb_qa.faa` (BLASTP, BLASTX) or `xsb_na.fna`
  (TBLASTN): `S` is one query whose compressed lookup table needs exactly 1025 overflow banks (714 letters: `xsb_qa` and
  683 random letters; BLASTX 647 bases: `xsb_na` and the first 554 bases of `nr`), where NCBI's 1025th bank pointer
  lands in the spare 8 bytes of its 8,192-byte array and it runs to its end (exit 0, 5.4 GB); BLASTX's `C` is two
  queries in one batch whose tables together need more banks, where NCBI crashes (SIGABRT, exit 134,
  `malloc(): corrupted top size`). The `C` row (exception 42's near row) takes the bytes of the `C.b1` row, the same
  file with `BATCH_SIZE=1`, where each query's table fits and NCBI exits 0: LOSAT writes the bytes NCBI writes with
  enough banks. A control (the first query 60 letters shorter, so that the batch fits) was byte-identical to
  `BATCH_SIZE=1` in NCBI's outfmt 0, 6 and 7 in all three programs. Only BLASTX has `C` rows: BLASTX builds a
  table per query batch on the vectors of the batch before (`LOSAT_X_BXCLUTPOOL`), which `C.b1` runs after a table
  near 1025 banks; BLASTP's one table of a call's batches and TBLASTN's table per batch are built by the builders that
  `S` runs past 1024 banks, which take no count per batch. Each row takes up to about 7 GB (`mem: 7 GiB` in its covers
  cell: the runners run these rows after the others, one at a time, `../db_search_fixtures.py`).
  The cells of these rows are frozen from NCBI BLAST+ 2.17.0 (about 5.4 GB maximum RSS each).

- `x2f_c0384_q.fna` / `x2f_c0384_s.faa`, `x2f_c0326_q.fna` / `x2f_c0326_s.faa`: two random pairs of the line RG
  X2f survey (cases c0384 and c0326), rows `db.x2f.*`: with `-window_size 0` and a low `-threshold`, BLASTX's
  one-hit HSPs of negative length whose gapped start's window passes the end of the subject `s1` (18 letters)
  or of the query batch. `x2f_in.faa` is `s1` (as `x2f_s1`) followed by a filler protein `x2f_f1`, and
  `x2f_last.faa` the same two in the other order, for the databases `x2f_in` and `x2f_last`.
  `x2f_page.faa` is a filler of 4,075 `X` (`x2f_f1`, no hits), then `x2f_s1`, for the database `x2f_page`, whose
  `.psq` file is exactly 4,096 bytes (1 + 4,076 + 19): a window past `s1`'s NULLB leaves the file's last
  memory page. `x2f_pagepad` (line RG J2A, row `db.x2f.bx.pagepad.6`, the expectation of `db.x2f.bx.page.6`) is
  `x2f_page` with 16 zero bytes after its `.psq` file (4,112 bytes; `.pin` and `.phr` copied unchanged), so that
  NCBI's window past `s1` reads zeros inside its mapping. `x2f_c0346_q.fna` / `x2f_c0346_s.faa` (case c0346 of the
  survey, rows `db.x2f.bx.crash.*`; the database `x2f_c0346` of its subject, title `x2f c0346 subject`): windows past
  the query batch's buffer, where NCBI BLAST+ 2.17.0 exits with SIGSEGV natively; the rows are frozen from NCBI
  under valgrind.

- `scanpage.faa` (rows `db.scanpage.*`, line RL4 item SCANPAGE): the first ten records of `tests/fasta/LvMJNV.faa`
  (3,870 letters), a filler of 212 `X` (`sp_fill`, no hits) and the one letter `I` (`sp_one`), for the database
  `scanpage`, whose `.psq` file is exactly 4,096 bytes (1 + 3,880 + 213 + 2): the two-hit scan of `sp_one`, a
  sequence shorter than the word less one letter, reads its one word of 3 letters one byte past the file, outside
  NCBI's mapping of it (PD-LOSAT-NCBI-DEFECTS exception 3). `scanpage_q.faa`: the first ten records of
  `tests/fasta/MeenMJNV.faa`, the query of BLASTP and of PSIBLAST (row `db.scanpage.ps.6`,
  PD-LOSAT-NCBI-DEFECTS #2104); BLASTX's is `tests/fasta/LvMJNV.fasta`.

- The databases `x2_negwin` and `x2_negtail` (rows `db.x2.tblastn.qpast.db.6` and `db.x2.tblastn.frame.db.6`, line
  RG J2A; titles `x2 negwin subject (VNV in frame 1)` and `x2 negtail subject (VNV at the end of frame -3)`,
  `-dbtype nucl -blastdb_version 4`, only `.nin .nsq .nhr` kept) are `LOSAT/tests/fasta/outfmt0/x2_negwin_s.fna` and
  `x2_negtail_s.fna`: the `-db` twins of the rows `db.x2.tblastn.qpast.6` (the query `x2_negpast_q.faa`, 15 letters,
  whose one-hit windows pass the query batch's buffer) and `db.x2.tblastn.frame.6` (windows past the subject's
  translation buffer).
- `LOSAT/tests/fasta/outfmt0/j2a_bp_q.faa` / `j2a_bp_s.faa` (row `db.j2a.bp.past.6`, line RG J2A, from its review 1):
  the round-2 audit's BLASTP case R2A2-2 (`docs/evidence/losat_web_e2e/audit/round2/a2_blastp.md`), a query of 37
  letters and two subjects of 20 and 14, whose one-hit windows pass the query batch's buffer and a subject's,
  where NCBI BLAST+ 2.17.0 reads past its buffers (natively it crashed in the audit's runs).

Databases (all `-blastdb_version 4`, no `-parse_seqids`; only `.pin .psq .phr` are kept, the `.pjs` file
makeblastdb also writes was deleted). Run from `LOSAT/`:

    makeblastdb -in tests/db_search/residues.faa -dbtype prot -out tests/db_search/residues \
        -title "residues O U * B Z J X" -blastdb_version 4
    makeblastdb -in tests/db_search/residues_gap.faa -dbtype prot -out tests/db_search/residues_gap \
        -title "residues O U * - B Z J X" -blastdb_version 4
    makeblastdb -in tests/db_search/gapmix.faa -dbtype prot -out tests/db_search/gapmix \
        -title "gap character - at the start, in the middle, at the end, alone" -blastdb_version 4
    makeblastdb -in tests/fasta/PajaWSV.faa -dbtype prot -out tests/db_search/paja \
        -title "PajaWSV proteins" -blastdb_version 4
    makeblastdb -in tests/db_search/o_stored.faa -dbtype prot -out tests/db_search/o_stored \
        -title "stored O against the query's X" -blastdb_version 4
    makeblastdb -in tests/db_search/oseed.faa -dbtype prot -out tests/db_search/oseed \
        -title "stored O and X in words under the threshold" -blastdb_version 4
    makeblastdb -in tests/fasta/outfmt0/len0_l0015_s.faa -dbtype prot -out tests/db_search/len0_l0015 \
        -title "len0 l0015 subject" -blastdb_version 4
    makeblastdb -in tests/db_search/oreal.faa -dbtype prot -out tests/db_search/oreal \
        -title "four proteins with stored O, X and U" -blastdb_version 4
    makeblastdb -in tests/db_search/opssm.faa -dbtype prot -out tests/db_search/opssm \
        -title "12 stored O, and X, between random letters" -blastdb_version 4
    makeblastdb -in tests/db_search/vol2.faa -dbtype prot -out tests/db_search/vol2_nophr \
        -title "two volumes, the second without its header file" -blastdb_version 4 -max_file_sz 128B
    rm tests/db_search/vol2_nophr.01.phr
    makeblastdb -in tests/db_search/bxchunk.faa -dbtype prot -out tests/db_search/bxchunk \
        -title "proteins planted in bxchunk_q.fna" -blastdb_version 4
    makeblastdb -in tests/db_search/q3b_chains.faa -dbtype prot -out tests/db_search/q3b_chains \
        -title "subjects whose HSPs with tests/fasta/psiblast/tk.faa form linked sets" -blastdb_version 4
    makeblastdb -in tests/db_search/q3b_weak.faa -dbtype prot -out tests/db_search/q3b_weak \
        -title "subjects whose weak HSPs with tests/fasta/psiblast/tk.faa link with small gaps" -blastdb_version 4
    makeblastdb -in tests/db_search/x2f_in.faa -dbtype prot -out tests/db_search/x2f_in \
        -title "x2f_s1, then a filler" -blastdb_version 4
    makeblastdb -in tests/db_search/x2f_last.faa -dbtype prot -out tests/db_search/x2f_last \
        -title "a filler, then x2f_s1" -blastdb_version 4
    makeblastdb -in tests/db_search/x2f_page.faa -dbtype prot -out tests/db_search/x2f_page \
        -title "a filler of 4,075 letters, then x2f_s1" -blastdb_version 4
    for x in pin phr; do cp tests/db_search/x2f_page.$x tests/db_search/x2f_pagepad.$x; done
    { cat tests/db_search/x2f_page.psq; head -c 16 /dev/zero; } > tests/db_search/x2f_pagepad.psq
    makeblastdb -in tests/db_search/x2f_c0346_s.faa -dbtype prot -out tests/db_search/x2f_c0346 \
        -title "x2f c0346 subject" -blastdb_version 4
    makeblastdb -in tests/db_search/scanpage.faa -dbtype prot -out tests/db_search/scanpage \
        -title "ten proteins, a filler, then one letter" -blastdb_version 4
    makeblastdb -in tests/fasta/outfmt0/x2g_c0054_s.faa -dbtype prot -out tests/db_search/x2g_c0054 \
        -title "x2g c0054 subject" -blastdb_version 4
    for n in f0616:x2g_f0616_s.faa f3147:x2g_f3147_s.faa f1144:x2g_f1144_s.faa ms:x2g_ms.faa rk:x2g_rk.faa; do
        makeblastdb -in tests/fasta/outfmt0/${n#*:} -dbtype prot -out tests/db_search/x2g_${n%%:*} \
            -title "x2g ${n%%:*} subjects" -blastdb_version 4; done
    for n in s1 s1z s1d; do
        makeblastdb -in tests/fasta/outfmt0/x2g_${n}_s.faa -dbtype prot -out tests/db_search/x2g_$n \
            -title "x2g $n subject" -blastdb_version 4; done
    makeblastdb -in tests/fasta/outfmt0/x2g_p0127_s.faa -dbtype prot -out tests/db_search/x2g_p0127 \
        -title "x2g p0127 subject" -blastdb_version 4
    makeblastdb -in tests/fasta/outfmt0/x2g_ord.faa -dbtype prot -out tests/db_search/x2g_ord \
        -title "x2g ord subjects" -blastdb_version 4
    for n in r11_001 r11_019; do
        makeblastdb -in tests/fasta/outfmt0/x2g_${n}_s.faa -dbtype prot -out tests/db_search/x2g_$n \
            -title "x2g $n subjects" -blastdb_version 4; done

`wm_s60k` (rows `db.wm.*`, line NP M2: `-window_masker_db`) is the subject `s60k.fa` of
`LOSAT/tests/blastn_regression_fixtures.py`, with only `.nin .nsq .nhr` kept:

    makeblastdb -in tests/fixtures/blastn_regression/inputs/s60k.fa -dbtype nucl -out tests/db_search/wm_s60k \
        -title "s60k Sakai 2000001-2060000 mutated" -blastdb_version 4

`rpt_d4` (rows `db.rpt.*` and the `rpt.*` cases of `LOSAT/tests/blastn_regression_fixtures.py`, line RG item D4:
blastn `-filtering_db`) is a database of repeats: pieces of the queries of `wm_query.fa` (some with changed letters
or indels, some reverse-complemented, two 4 and 7 letters apart) and 500 random letters, written by
`tests/db_search/make_rpt_d4.py` (a fixed pseudo-random generator, Python 3 only; it also writes the queries
`rpt_query_lc.fa` and `rpt_edge.fa` of `tests/fixtures/blastn_regression/inputs/`), with only `.nin .nsq .nhr` kept:

    python3 -I tests/db_search/make_rpt_d4.py
    makeblastdb -in tests/db_search/rpt_d4.fna -dbtype nucl -out tests/db_search/rpt_d4 \
        -title "rpt_d4 repeats" -blastdb_version 4

`rpt_d4_badcount.nal` (row `db.rpt.badcount.6`) is an alias file of `rpt_d4` whose `STATS_NSEQ` (`2e1`) NCBI cannot
convert to a number, written by hand.

`txrand.fna` (rows `db.cnt.l0txr.*` through `dbcounts/l0txr.nal`, review 6 R6-M1 of D1a-3): two subjects of 12,000 random
nucleotides each, with two to five pieces of `tests/db_search/taxfilter/q.fna` (60-250 letters, 20-35 % of them changed,
half reverse-complemented) written over them (records `g2_3_12000` and `g5_2_12000` of review 6's generator; a fixed
pseudo-random generator: `remaining-gaps-20261112/D/fixtures/make_txrand.py`, Python 3 only), with only
`.nin .nsq .nhr` kept:

    makeblastdb -in tests/db_search/txrand.fna -dbtype nucl -out tests/db_search/txrand \
        -title "random subjects with mutated pieces of tests/db_search/taxfilter/q.fna" -blastdb_version 4

`nophr.pin` and `nophr.psq` are copies of `LOSAT/tests/seqdb/db/prot_v4.pin` and `.psq`: the database without
its header file. `vol2_nophr` (one sequence per volume, `vol2_nophr.pal`) lacks the header file of its second
volume. NCBI opens a volume's header file when it first reads a header of it, after the search and for the
final hit lists only, so these searches succeed when no reported subject is in such a volume.

Nucleotide inputs (BLASTN rows, `db.blastn.*`), written by `make_nucl_inputs.py` (run from `LOSAT/`; slices
of `tests/fasta/LC738875.fasta` and `AP027202.fasta`, two related viruses, mutations from a seeded generator):

- `nslice.fna`: six records for the database `nslice`: `a_l6k` (LC738875 bases 1-6000), `a_mut_8pct` (the same
  with 8 % substitutions and six short indels), `b_p6k` (AP027202 bases 1-6000), `c_amb` (LC738875 20001-23000
  with the codes R Y K M S W B D H V N, a block of 60 N and further runs of ambiguity letters), `d_mut_15pct`
  (LC738875 40001-44000 with 15 % substitutions), `e_p2k` (AP027202 30001-32500).
- `nslice_q.fna`: five queries: `q_a` (1500 bases of `a_l6k`), `q_c_amb` (1400 bases across the ambiguity codes of
  `c_amb`, 4 % substitutions), `q_d_minus` (reverse complement of `d_mut_15pct` bases, 12 % substitutions),
  `q_e_p` (1600 bases of `e_p2k`, 20 % substitutions) and `q_nohit` (900 random bases).
- `nslice_nohit.fna`: `q_nohit` alone.
- `nslice_qa.fna`: `q_a` alone (one query, for `-query_loc` and `-subject_loc`; rows `db.tab.bn.qloc.6`, `tab.bn.loc.6`).
- `nnophr.nin` and `nnophr.nsq` are copies of `LOSAT/tests/seqdb/db/nucl_v4.nin` and `.nsq`: the nucleotide
  database without its header file (NCBI's `blastn` fails with exit 2 when it opens the header file).

The database (version 4, no `-parse_seqids`; only `.nin .nsq .nhr` are kept, the `.njs` file makeblastdb also
writes was deleted). Run from `LOSAT/`:

    python3 tests/db_search/make_nucl_inputs.py
    makeblastdb -in tests/db_search/nslice.fna -dbtype nucl -out tests/db_search/nslice \
        -title "nucleotide slices of two viruses" -blastdb_version 4
    rm tests/db_search/nslice.njs

The nucleotide rows also use `tests/seqdb/db/nucl_v4`, `nucl_v5` and `nucl_mv` with queries cut from
`tests/seqdb/nucl.fna`.

TBLASTN `-max_intron_length` inputs (rows `db.x3.tn.*` and `x3.tblastn.*`, line RG item X3), written by
`make_x3_inputs.py` (run from `LOSAT/`; the generator is seeded):

- `x3ex_q.faa`: the query BDT61866.1 of `tslice_q.faa` (731 residues).
- `x3ex.fna`: `ex_plus`, six pieces of 45 residues of the query (25 % of their residues substituted, back-translated)
  with 91, 212, 450, 1201 and 4002 random bases between them and flanks of 300, and `ex_minus`, its reverse
  complement: which pieces NCBI links depends on the largest subject gap, which `-max_intron_length` sets.
  Database `x3ex`:

      makeblastdb -in tests/db_search/x3ex.fna -dbtype nucl -out tests/db_search/x3ex \
          -title "x3 exon-like subject" -blastdb_version 4

- `tests/fasta/outfmt0/x3_edl_q.faa`: three transposases of `tests/fasta/EDL933.fna` (ISAs1 family 272653..273789,
  ISEc26 276198..277370, ISEc8 346224..347762), queries of the rows on a subject longer than 5,000,000 bases.

Translated-search inputs (TBLASTN rows, `db.tblastn.*`), written by `make_tblastn_inputs.py` (run from `LOSAT/`;
slices of `tests/fasta/MelaMJNV.fasta`, `LvMJNV.fasta` and `AP027133.fasta`; the protein queries are proteins of
`PemoMJNVA.faa`, `LvMJNV.faa` and `AP027131.faa` that NCBI `tblastn -subject` finds in those genomes; mutations
and ambiguity codes come from a seeded generator):

- `tslice.fna`: five records for the database `tslice`: `m_plus` (MelaMJNV 36001-44000: plus-strand genes, a run
  of 15 ambiguity letters and an N block of 30 inside a gene, single codes every 97 bases in another),
  `m_minus` (MelaMJNV 59001-62000: a minus-strand gene with a run of the codes R Y K M S W B D H V N and single
  codes every 151 bases), `v_slice` (LvMJNV 21001-39000: genes on both strands, ambiguity runs on both),
  `v_mut_8pct` (LvMJNV 28501-30700 with 8 % substitutions and whole-codon indels) and `v_far_22pct` (the same
  region with 22 % substitutions).
- `tslice_q.faa`: seven queries (PemoMJNVA BDT61857.1, BDT61859.1, BDT61866.1; LvMJNV BDT62090.1, BDT62091.1,
  BDT62092.1, BDT62096.1). With the default options NCBI `tblastn -db tslice -outfmt 6` prints 37 rows and
  `tblastn -subject tslice.fna` prints 36 (D1: a database answers 3 as the shortest subject length, a FASTA
  set its real shortest; the extra row is BDT62092.1 against `m_plus`, E value 0.11).
- `tslice_q_lc.faa`: LvMJNV BDT62095.1 with residues 41-100 and 191-230 in lower case.
- `tbnunr/tslice_cut` (rows `db.tbnunr.*`, line RG series D, item tbn-unr-fold): copies of `tslice.nhr` and
  `tslice.nin` with the first half of `tslice.nsq` (4,322 of 8,644 bytes), so that the index names bytes past the
  last 4 KiB page of the cut file: LOSAT refuses the database at the first query batch with a valid context, after
  the reports of the batches before; NCBI BLAST+ 2.17.0 searches it (exit status 0). `tbnunr/xq.faa`: `xx all X`
  (32 `X`, no valid context: a batch that does not read the database) and BDT61857.1 of `tslice_q.faa`, two query
  batches under `BATCH_SIZE=1`.
- `tslice_nohit.faa`: a random protein of 40 residues with no hit in `tslice` or `tgc4`;
  `tslice_nohit_masked.faa`: a 72-residue glycine/serine sequence that SEG masks completely (NCBI warns that it
  cannot calculate Karlin-Altschul parameters).
- `tgc4.fna`: three records for the database `tgc4`: `h_slice` (AP027133 106001-121000, genetic code 4 with an N
  block, a run of ambiguity letters and single codes), `h_mut_10pct` (AP027133 118901-120300, 10 % substitutions
  and indels) and `tiny` (8 bases, shorter than a translated search can use). `tgc4_q.faa`: five AP027131 proteins.
- `nnophr` (above) is also the database without a header file for `db.tblastn.no_nhr.nohit.0`.

The databases (version 4, no `-parse_seqids`; only `.nin .nsq .nhr` are kept, the `.njs` files were deleted).
Run from `LOSAT/`:

    python3 tests/db_search/make_tblastn_inputs.py
    makeblastdb -in tests/db_search/tslice.fna -dbtype nucl -out tests/db_search/tslice \
        -title "nucleotide slices of two shrimp viruses" -blastdb_version 4
    makeblastdb -in tests/db_search/tgc4.fna -dbtype nucl -out tests/db_search/tgc4 \
        -title "slices of a genetic code 4 genome" -blastdb_version 4
    makeblastdb -in tests/fasta/outfmt0/x2_negwin_s.fna -dbtype nucl -out tests/db_search/x2_negwin \
        -title "x2 negwin subject (VNV in frame 1)" -blastdb_version 4
    makeblastdb -in tests/fasta/outfmt0/x2_negtail_s.fna -dbtype nucl -out tests/db_search/x2_negtail \
        -title "x2 negtail subject (VNV at the end of frame -3)" -blastdb_version 4
    rm tests/db_search/tslice.njs tests/db_search/tgc4.njs

TBLASTN tblastn-fast inputs (rows `tfast.*` of `outfmt0_manifest.tsv` and `db.tfast.*`, line DI4: AMRFinderPlus runs
`tblastn -subject GENOME -query AMRProt.fa -task tblastn-fast -word_size 5 -window_size 15 -threshold 100 ...`),
written by `make_tfast_amr_inputs.py` from the nucleotide sequences of ABRicate's `ncbi` database (NCBI's AMR
reference genes, `db/ncbi/sequences`; the accessions are in the files):

- `tfast_amr.fna`: two contigs of seeded random spacer DNA with ten AMR genes: forward (TEM-1, CTX-M-15, Sul1,
  Tet(A)), reverse-complemented (KPC-2, NDM-1, QnrS1), with about 5 % substituted bases (OXA-48 forward, Erm(B)
  reverse-complemented), the first 60 % of VanA, and a run of 40 N. The database `tfast_amr` is these contigs.
- `tfast_amr_q.faa`: thirteen proteins (translations): TEM-116 and CTX-M-14 (other alleles of the families in the
  contigs), the eight others in the contigs, and SHV-12 (related to TEM), OXA-1 and APH(3')-Ia (not in them).

Run from `LOSAT/`:

    python3 tests/db_search/make_tfast_amr_inputs.py ABRICATE/db/ncbi/sequences tests/db_search
    mv tests/db_search/tfast_amr_s.fna tests/db_search/tfast_amr.fna
    makeblastdb -in tests/db_search/tfast_amr.fna -dbtype nucl -out tests/db_search/tfast_amr \
        -title "synthetic contigs with AMR genes" -blastdb_version 4
    rm tests/db_search/tfast_amr.njs

Translated-query inputs (BLASTX rows, `db.blastx.*`), written by `make_blastx_inputs.py` (run from `LOSAT/`;
slices of `tests/fasta/MelaMJNV.fasta`, proteins of `tests/fasta/PemoMJNVA.faa`; the decoy proteins and the query
without hits come from seeded generators):

- `bslice.faa`: 35 proteins for the database `bslice` (14,391 residues, shortest 75): the 11 PemoMJNVA proteins that
  NCBI `blastx -subject` finds in the two query slices (BDT61857.1, BDT61858.1, BDT61861.1, BDT61866.1, BDT61876.1,
  BDT61959.1 to BDT61964.1) and 24 more proteins of at most 1,000 residues.
- `bslice_q.fna`: two queries: `m_fam` (MelaMJNV 26001-31000: minus-strand genes, a family of five related proteins
  with several HSPs each) and `m_mix` (MelaMJNV 56001-61600: a plus-strand and a minus-strand gene). With the
  default options NCBI `blastx -db bslice -outfmt 6` prints 36 rows and `blastx -subject bslice.faa` prints 35
  (D1: a database answers 3 as the shortest subject length, a FASTA set its real shortest; the extra row is
  `m_fam` against BDT61959.1, E value 0.21). Query codes 1 and 11 give the same output (they differ in start codons
  only); code 4 changes the scores.
- `bslice_q_lc.fna`: `m_fam` bases 1-3000 with 301-700 and 1501-1800 in lower case (`-lcase_masking`).
- `bslice_nohit.fna`: 300 random bases with no hit in `bslice` (candidate 25 of 40 from `random.Random(20261019)`;
  the others all have weak hits at the default E value). `bslice_alln.fna`: 300 N (NCBI warns that it cannot
  calculate Karlin-Altschul parameters).
- `bxchunk_q.fna`: one query of 25,001 random bases (`random.Random(5)`, as the review of #702 made it) with a
  back-translated protein of 150 residues planted 200 bases before each of 3000, 5997, 6000, 9705, 10001, 12000,
  15000, 19410 and 20000 (the chunk borders of several `CHUNK_SIZE` values), and short lower-case runs at those
  points; `bxchunk.faa`: the nine planted proteins with a quarter of their residues changed, for the database
  `bxchunk` (rows `db.bxchunk.*`: BLASTX `CHUNK_SIZE` and `OVERLAP_CHUNK_SIZE`). `bxchunk_empty.fna`: a record of a
  defline only (NCBI reports the query splitter's errors before the empty query's `Sequence contains no data`).
- `bxempty_*.fna` (rows `db.bxempty.*`, against `bxchunk`, with `BATCH_SIZE=200000`: LOSAT searches such a batch in
  units of 10002 letters): `bxempty_le.fna` is the query of `bxchunk_q.fna` and an empty record (a defline only);
  `bxempty_lel.fna` adds a second query (its first 12,000 bases) and a second empty record; `bxempty_none.fna` is an
  empty record, 5,001 records of 2 bases (no context to search) and an empty record; `bxempty_none1.fna` the 5,001
  records and one empty record.
- `bnophr.pin` and `bnophr.psq` are copies of `bslice.pin` and `.psq`: the database without its header file, used
  with the query without hits (with a hit NCBI fails with exit 2).

The database (version 4, no `-parse_seqids`; only `.pin .psq .phr` are kept, the `.pjs` file was deleted).
Run from `LOSAT/`:

    python3 tests/db_search/make_blastx_inputs.py
    makeblastdb -in tests/db_search/bslice.faa -dbtype prot -out tests/db_search/bslice \
        -title "protein slice of a shrimp virus proteome" -blastdb_version 4
    rm tests/db_search/bslice.pjs
    cp tests/db_search/bslice.pin tests/db_search/bnophr.pin; cp tests/db_search/bslice.psq tests/db_search/bnophr.psq

Query-coverage inputs of the ungapped searches (row `db.blastx.ungapped_qcov60_mts1.6`, and the TBLASTX
`-subject` fixtures `qcov.tblastx.*` of `LOSAT/tests/outfmt0_manifest.tsv`), written by `make_qcov_inputs.py`
(run from `LOSAT/`; random letters from `random.Random(20261019)`):

- `qcovp_q.fna`: the query, 600 random bases.
- `qcovp.fna`: `s_part` (the query's first 330 bases unchanged between random flanks: 55 % of the query and the
  best e-value) and `s_full` (the whole query with 25 % substitutions: a weaker e-value).
- `qcovp.faa`: the translations of the same two (`p_part`, `p_full`; `p_full` has its own substitutions), the
  records of the database `qcovp`.
- With `-max_target_seqs 1 -qcov_hsp_perc 60` NCBI reports `s_full` (`p_full` with `blastx -ungapped
  -comp_based_stats 0`): an ungapped search removes the HSPs below the coverage before the preliminary hit list,
  which has the final size, is filled (`blast_engine.c:1538`). Without the coverage it reports `s_part` alone.

The database (version 4, no `-parse_seqids`; only `.pin .psq .phr` are kept, the `.pjs` file was deleted). Run from
`LOSAT/`:

    python3 tests/db_search/make_qcov_inputs.py
    makeblastdb -in tests/db_search/qcovp.faa -dbtype prot -out tests/db_search/qcovp \
        -title "query coverage, ungapped" -blastdb_version 4
    rm tests/db_search/qcovp.pjs

`bxbest` (row `db.blastx.best_hsp.0`) is the database of `tests/fasta/outfmt0/bx_best_hsp_subject.faa`, the Ensembl
R64-1-1 peptide YOL075C, searched with `tests/fasta/outfmt0/bx_best_hsp_query.fna`, the Ensembl BDGP6.54 cDNA
FBtr0100310 (both copied unchanged from the release files; the same pair is the `-subject` fixture `best_hsp.blastx` of
`LOSAT/tests/outfmt0_manifest.tsv`). The subject's first HSP by E-value is a sum-statistics pair of 119 and 45.4 bits
(Expect(2) = 8e-38) and its third has 131 bits (5e-35), so the description table shows 131 and 5e-35. Version 4, no
`-parse_seqids`, `.pjs` deleted; run from `LOSAT/`:

    makeblastdb -in tests/fasta/outfmt0/bx_best_hsp_subject.faa -dbtype prot -out tests/db_search/bxbest \
        -title "BLASTX best HSP: yeast YOL075C" -blastdb_version 4
    rm tests/db_search/bxbest.pjs

Nucleotide-versus-nucleotide translated inputs (TBLASTX rows, `db.tblastx.*`), written by `make_tblastx_inputs.py`
(run from `LOSAT/`; slices of `tests/fasta/MelaMJNV.fasta`, `LvMJNV.fasta` and `PemoMJNVA.fasta`; mutations and
ambiguity codes come from a seeded generator). TBLASTX is slow, so the database holds 14 kb and the queries 5 kb:

- `xslice.fna`: six records for the database `xslice`: `m_plus` (MelaMJNV 37001-41500: a plus-strand gene with a
  run of 15 ambiguity letters, an N block of 30 and single codes every 97 bases, all inside the region the
  queries are homologous to), `m_minus` (MelaMJNV 59301-61700: a minus-strand gene with a run of the codes
  R Y K M S W B D H V N and single codes every 151 bases), `v_mut_8pct` (LvMJNV 28501-30700 with 8 % substitutions
  and whole-codon indels), `v_far_22pct` (the same region with 22 % substitutions), `v_slice` (LvMJNV 37001-39000:
  genes on both strands with an ambiguity run, an N block of 12 and single codes) and `tiny` (8 bases). The
  codes are stored by makeblastdb as random bases, which the seed stage reads (D2), and as the real codes, which
  the ungapped extension and the alignments read.
- `xslice_q.fna`: four queries: `q_p_plus` (PemoMJNVA 10601-12200, 1600 bases of the plus-strand gene BDT61858.1,
  about 71 % identical to the MelaMJNV gene), `q_p_minus` (PemoMJNVA 32001-33500, 1500 bases of the minus-strand
  gene BDT61866.1), `q_v_a` (LvMJNV 28501-29500) and `q_v_b` (LvMJNV 37801-38600). With the default options NCBI
  `tblastx -db xslice -outfmt 6` prints 188 rows (`-db` and `-subject` agree: the search is ungapped, so
  there is no D1).
- `xslice_nohit.fna`: a random query of 45 bases without hits (every random query of 60 bases or more has weak hits
  at E value 10 in this database); `xslice_nohit_masked.fna`: 300 bases of CAG repeats that SEG masks completely
  (NCBI warns that it cannot calculate Karlin-Altschul parameters).
- `nnophr` (above) is also the database without a header file for `db.tblastx.no_nhr.nohit.0`.
- No row has a second query batch: NCBI's TBLASTX batch is 10,002 bases and a search of that size is too slow
  for the fixtures; the batches are covered by the `-subject` fixtures.

The database (version 4, no `-parse_seqids`; only `.nin .nsq .nhr` are kept, the `.njs` file was deleted). Run from
`LOSAT/`:

    python3 tests/db_search/make_tblastx_inputs.py
    makeblastdb -in tests/db_search/xslice.fna -dbtype nucl -out tests/db_search/xslice \
        -title "nucleotide slices of two shrimp viruses for TBLASTX" -blastdb_version 4
    rm tests/db_search/xslice.njs

`xslice_flip.{nin,nhr,nsq}` is `xslice` with the stored 2-bit base changed at every ambiguous position (126 positions;
the ambiguity data, the index and the header file are copies). makeblastdb stores at each ambiguous
letter the base that `-subject` also draws (`CRandom(length)`), so for `xslice` a `-db` search that translates the
stored bases and one that re-resolves the letters as `-subject` does give the same bytes. `xslice_flip` tells them
apart (rows `db.tblastx.flipped.6` and `.0`; D2: the preliminary stage translates the stored bases, the
re-evaluation and the reports read the stored codes). It is hand-edited, not written by makeblastdb: copy the three
files of `xslice` and rewrite the copy's `.nsq` in place with `flip_stored_bases.py` (the rule is in its docstring).
Run from `LOSAT/`:

    cp tests/db_search/xslice.nin tests/db_search/xslice_flip.nin
    cp tests/db_search/xslice.nhr tests/db_search/xslice_flip.nhr
    cp tests/db_search/xslice.nsq tests/db_search/xslice_flip.nsq
    python3 tests/db_search/flip_stored_bases.py tests/db_search/xslice.fna tests/db_search/xslice.nin \
        tests/db_search/xslice_flip.nsq tests/db_search/xslice_flip.nsq

NCBI `tblastx -db xslice_flip -query tests/db_search/xslice_q.fna -outfmt 6 -num_threads 1` prints 184 rows (188
for `xslice`). `db.tblastx.dbsize.0` and `.6` use `-dbsize 1000000000` (112 rows in outfmt 6): at that value a
search that feeds `-dbsize` to the link cutoffs gives 111 rows, at 100000000 it gave the same bytes.

`residues_gap` and `gapmix` hold stored `-` (NCBIstdaa 0), which NCBI searches as a residue that scores
`BLAST_SCORE_MIN` against every letter and its reports show as the letter of a gap (rows `db.residues_gap.*`,
`db.gap.*`). The other databases of the rows are the ones of
`LOSAT/tests/seqdb/db` (see `LOSAT/tests/seqdb/README.md`). A rebuild changes the dates stored in the index
files, so the frozen outputs (`Posted date:` lines) must then be frozen again:
`python3 LOSAT/tests/db_search_fixtures.py freeze --ncbi-bin DIR`. A freeze runs NCBI BLAST+ with its usage
report off (`BLAST_USAGE_REPORT=false` in each NCBI run's environment, `db_search_fixtures.ncbi_env`): without it NCBI
BLAST+ 2.17.0 sends each run's parameters to NCBI when it ends (`blast_usage_report.cpp:195-220`). LOSAT's runs
(`check`) do not get the variable.

OF5a (XML2 and JSON, outfmt 15 and 16): `x16_taxid.faa` (the two `-subject` records of the XML2 probe sprot_tax, `st1` and
`st2`) and `x16_taxid_q.faa` (its query), and `x16_taxid`, built from them with a taxid in each definition line (only `.pin
.psq .phr` are kept):

    makeblastdb -in tests/db_search/x16_taxid.faa -dbtype prot -out tests/db_search/x16_taxid \
        -title "x16 taxid 9606" -blastdb_version 4 -taxid 9606

NCBI writes the taxid in the `Hit` description of outfmt 13-16 (`HitDescr_taxid`); the rows `db.sa.x16_taxid.15` and
`db.sa.x16_taxid.16` freeze that, with no `taxdb.bti` on the search path.

OF5a part 1b (taxonomy names in outfmt 15 and 16): `x16_taxid_99990` and `x16_taxid_7777` are `x16_taxid` built with
`-taxid 99990` and `-taxid 7777` (same command); `x16_taxid_q2.faa` is `x16_taxid_q.faa` with a third query (`qp3`, hits
both subjects) so that a subject is a `Hit` of two queries. The rows `db.sa.x16_taxid.<case>.{15,16}` set
`BLASTDB=tests/seqdb/taxdb/<variant>` in `extra_args` (a `BLASTDB=DIR` token is the environment variable of both programs,
not an argument): `good`, `bad_magic`, `count_larger`, `no_btd`, `empty_fields`, `offset_last_past_end` and
`tests/seqdb/taxdb_xml2/no_9606` (`make_taxdb.py write` of `taxdb.tsv` without the row of 9606). The rows `.nonascii.*`
(`high_bytes_utf8`, the scientific name of 9606 has bytes >= 0x80) are frozen from NCBI like the others (K4h): its XML2
writer stops at the byte (outfmt 16 is cut there with a `Frame type= eFrameNamed` post and exit status 0, outfmt 14
leaves the side file cut and exits 255), its JSON writer copies the bytes (outfmt 15 and 13).

K4h (titles with bytes >= 0x80 or control bytes in the XML family): `xb/` holds the inputs of the rows `db.xb.*`, made by
`make_xb_inputs.py` (its docstring names the byte classes: `u2`, `u2end`, `l1x`, `c01first`, `ent1`, `x81`, `ovl3`; a query
title against a clean `-subject` or `-db`, a `-subject` title with a hit, a `-subject` title that no hit reaches). `xb_p` and
`xb_n` (only `.phr .pin .psq` and `.nhr .nin .nsq` kept) are the databases of the `-db` rows, made with
`makeblastdb -in xb/xb_sp_clean.faa -dbtype prot -out xb_p -title "xb proteins" -blastdb_version 4` and
`makeblastdb -in xb/xb_sn_clean.fna -dbtype nucl -out xb_n -title "xb nucleotides" -blastdb_version 4`. Every row is frozen from
NCBI BLAST+ 2.17.0 (`freeze --only db.xb.`), the trace lines of its exceptions naming NCBI's own build path, which LOSAT prints.
K4j (BLASTX titles that are not UTF-8, and every other byte class of K4h, in every report): `xj/` holds the inputs of the
rows `db.xj.*` of `blastx.tsv` and `rpstblastn.tsv`, made by `make_xj_inputs.py` (its docstring names the files: one query
title per byte class, `-subject` titles of every class, long titles, ASCII titles that `GenerateDefline` changes,
`-parse_deflines` titles with the byte in the first word, empty subjects, rpstblastn queries); the `-db` rows search `xb_p`.
Every row is frozen from NCBI BLAST+ 2.17.0 (`freeze --only db.xj.`). The titles that the rows `db.t7.*` (`t7/`) cover, a
first word `Subject_N` with a byte NCBI cannot decode and single `x81` titles, are not repeated here.
`xb/e2/` (K4h review 3, case E2: rows `db.xb.e2.*`) holds the BLASTP and BLASTN queries of `e2probe.py prep` (remaining-gaps
K/k4h/review3/e2): q0 without hits, q1 titled `q1 a\xc3\xa9b z` that hits only `multidb/put` (`nut`), q2 that hits `multidb/pa` (`na`)
and `put` (`nut`); `qmp` has the ASCII title `q1 ab z`, `qm1`'s q2 hits only `pa` (`na`), `qm2`'s only `put` (`nut`).

OF5a part 2 (XML2 and JSON of BLASTN): `x16_ntitles.fna` (three records: an empty definition line, a title with an
ampersand, angle brackets and quotes, and `.`) and `x16_ntaxid.fna` with its query `x16_ntaxid_q.fna` (`qn1` hits both
subjects, `qn2` none, `qn3` is a slice of `qn1`), and the databases built from them (only `.nhr .nin .nsq` are kept):

    makeblastdb -in tests/db_search/x16_ntitles.fna -dbtype nucl -out tests/db_search/x16_ntitles \
        -title "x16 ntitles" -blastdb_version 4
    makeblastdb -in tests/db_search/x16_ntaxid.fna -dbtype nucl -out tests/db_search/x16_ntaxid \
        -title "x16 ntaxid 9606" -blastdb_version 4 -taxid 9606
    makeblastdb -in tests/db_search/x16_ntaxid.fna -dbtype nucl -out tests/db_search/x16_ntaxid_99990 \
        -title "x16 ntaxid 99990" -blastdb_version 4 -taxid 99990

The rows `db.sa.x16_ntitles.{15,16}` and `db.sa.x16_ntaxid[.<case>].{15,16}` are the BLASTN counterparts of the BLASTP rows of
part 1 and 1b (`BLASTDB=DIR` tokens as there); `db.sa.x16_ntaxid.lastoff.16` freezes the messages that NCBI's BLASTN
writes (`Error: [blastn] ...`).

- `bpqb_q.faa`: 30 records of `tests/fasta/MeenMJNV.faa` of 280-560 letters (11,940 letters, so NCBI searches
  them in two query batches of its default size; LOSAT's block search takes one block at the default
  `LOSAT_X_BPQBLOCK` of 50,000 letters and two with a value of at most 10,000, which
  `tests/blastp_query_blocks_fmt.rs` runs against these frozen bytes), the first 30 of that length in file order. Rows `db.sa.bpqb.{5,8,9,12}`: `blastp -db paja -evalue 0.1
  -max_target_seqs 2 -max_hsps 1` (9 rows of outfmt 6: some queries have hits, some do not).
- `bpqb5.faa` (rows `db.cnt.l0paja.*`, review 7 R7-S2 of D1a-3): `bpqb_q.faa` five times, each record's id suffixed
  `_c0` to `_c4` in turn (`for c in 0 1 2 3 4; do sed "s/^>\([^ ]*\)/>\1_c$c/" bpqb_q.faa; done > bpqb5.faa`): 150
  records, 59,700 letters, six query batches of NCBI's default size, which LOSAT searches as two blocks at the default
  `LOSAT_X_BPQBLOCK` of 50,000 letters (batches 1 to 5, and 6).

## -culling_limit rows (line NP, O3b)

Rows `db.blastp.culling_*` and `db.tblastn.culling_*` search `paja` with `bpqb_q.faa` (BLASTP) and `tslice` with
`tslice_q.faa` (TBLASTN) with `-culling_limit`. The split rows `db.{blastp,tblastn}.culling_split_*` use two databases
of the `culling_dom_s.{faa,fna}` subjects in `tests/fasta/outfmt0/` (45 protein records; 25 nucleotide records, the
`-subject` rows `culling.{blastp,tblastn}.*` of `outfmt0_manifest.tsv` search the same files) and the queries
`culling_dom_q.faa` / `culling_domq_q.faa`; their `CHUNK_SIZE=300 OVERLAP_CHUNK_SIZE=50` tokens are environment
variables of both programs (a query is searched in chunks of 300 letters with an overlap of 50; each chunk is
culled by itself). Version 4, no `-parse_seqids`; only `.pin .psq .phr` / `.nin .nsq .nhr` are kept. Run from `LOSAT/`:

    makeblastdb -in tests/fasta/outfmt0/culling_dom_s.faa -dbtype prot -out tests/db_search/culldom \
        -title "culling dom" -blastdb_version 4
    makeblastdb -in tests/fasta/outfmt0/culling_dom_s.fna -dbtype nucl -out tests/db_search/culldomn \
        -title "culling dom nucl" -blastdb_version 4
    rm tests/db_search/culldom.pjs tests/db_search/culldomn.njs
Rows `db.{blastx,tblastn,tblastx}.bh*` (line NP, O6a-3: `-best_hit_overhang` and `-best_hit_score_edge`) search `bh3p`
(BLASTX) and `bh3n` (TBLASTN, TBLASTX), the subjects `bh3_s.faa` / `bh3_s.fna` of `tests/fasta/outfmt0/` (40 records of
overlapping, nested and repeated pieces of the three `bh3_q.faa` proteins; `bh3_s.fna` back-translated, every other one
reverse-complemented; generator `o6a3_gen.py 7` of line O6), with the queries `bh3_q.fna` (BLASTX, TBLASTX) and `bh3_q.faa`
(TBLASTN). `db.tblastn.bh_inpssm.6` reads `tests/fixtures/pssm/o6a3_q0_bh3p.asn.gz`, NCBI psiblast 2.17.0's PSSM
(`-num_iterations 2 -out_pssm`) of the first `bh3_q.faa` query against the `bh3_s.faa` proteins. Version 4, no
`-parse_seqids`; only `.pin .psq .phr` / `.nin .nsq .nhr` are kept. Run from `LOSAT/`:

    makeblastdb -in tests/fasta/outfmt0/bh3_s.faa -dbtype prot -out tests/db_search/bh3p \
        -title "best hit O6a-3 prot" -blastdb_version 4
    makeblastdb -in tests/fasta/outfmt0/bh3_s.fna -dbtype nucl -out tests/db_search/bh3n \
        -title "best hit O6a-3 nucl" -blastdb_version 4
    rm tests/db_search/bh3p.pjs tests/db_search/bh3n.njs
- OF-BPQB2 (outfmt 15 and 16 in the same block search): rows `db.sa.bpqb.15` and `db.sa.bpqb.16`, the same search as
  `db.sa.bpqb.8` (65 KB at most). `paja_taxid` is `paja` built with a taxid (`make_paja_taxid.py MAKEBLASTDB OUTDIR`: `makeblastdb
  -in tests/fasta/PajaWSV.faa -dbtype prot -blastdb_version 4 -taxid 10090`, then the taxid of BDT63547.1 patched to 9606 in
  the header file, the same length); BDT63547.1 is one of the two subjects that only the second NCBI query batch of `bpqb_q.faa`
  hits, so the row `db.sa.bpqb.taxdb.16` (`BLASTDB=tests/seqdb/taxdb/good`) writes `Mus musculus` in the first block and
  `Homo sapiens` in the second. `tests/seqdb/taxdb_xml2/last_10090_past_end` is `make_taxdb.py all` of a two-entry TSV (9606, 10090),
  variant `offset_last_past_end` (the last entry, 10090, has its offset past the end of `taxdb.btd`); the row
  `db.sa.bpqb.taxdb.lastoff.15` freezes NCBI's messages across the two query batches (the volume's lookup once, the `Hit`'s each time).
  The rows `db.phi.b.tx.*` (psiblast.phi.tsv, line PS item PS8b fix round 3) search `paja_taxid` with it and prefetch off
  (`PRE_FETCH_SEQS_LIMIT=0`): each subject's load writes NCBI's taxdb error where the PHI batch's report first reads the subject.

OF6 (SAM, outfmt 17, BLASTN): the rows `db.sa.sam.*` (stems `mega`, `dc`, `tb`, `mv`, `short`, `ambrc`, `mts1`, `maxhsps1`,
`cull1`, `qloc`, `nohit`, `b100`; suffix `.17p` = `-outfmt 17`, `.17q` = `17 SQ`, `.17r` = `17 SR`, `.17b` = `17 SQ SR`, `.5` = the
outfmt 5 sibling that `S/scripts/check_sam_layout.py` predicts the document from) search `nslice` with `nslice_q.fna`
(`mega`, `dc`, `tb`, `short`, the option rows and `b100`: `BATCH_SIZE=100`, one query per batch), `nucl_mv` with
`tests/seqdb/nucl.fna` (`mv`) and `sam_ambrc` with `tests/fasta/outfmt0/sam_ambig_q.fna` (`ambrc`: ambiguity letters in
the stored data of a minus-strand hit). `sam_ambrc` is built from `tests/fasta/outfmt0/sam_ambig_rc_s.fna` (only
`.nhr .nin .nsq` are kept):

    makeblastdb -in tests/fasta/outfmt0/sam_ambig_rc_s.fna -dbtype nucl -out tests/db_search/sam_ambrc \
        -title "sam ambiguity letters on a minus strand" -blastdb_version 4

The frozen documents are NCBI's bytes, including the `CL:` tag of the `@PG` line (the path of the NCBI binary that
froze them); the check removes that tag from both sides (`db_search_fixtures.py strip_sam_cl`).

OF5b part 1 (XML2 and JSON of BLASTX): `make_x16_blastx_inputs.py` writes the inputs (run from `LOSAT/`):
`x16_bx_taxid_q.fna` (three nucleotide queries for `x16_taxid`: a minus frame, a plus frame, one without hits) and
`x16_bx_taxid_q2.fna` (two queries of 10,003 bases, each its own NCBI query batch of 10,002 bases, that both hit
`x16_taxid_99990`), `tests/fasta/outfmt0/x16_bx_q_unsearched.fna` (a 10,003-base slice with lower-case stretches, then a
300-N query and a 2-base query: a batch NCBI does not search) and, in `tests/fixtures/outfmt16`, `qnx_bad.fna`,
`qnx_firstbad.fna`, `qnx_late.fna`. BLASTX does not read `BATCH_SIZE`, hence the padding to 10,003 bases. The rows
`db.x16.blastx.*` (bslice) and `db.x16_bx_taxid.*` (taxid and `BLASTDB=` variants, as in the BLASTP rows) are frozen from NCBI
BLAST+ 2.17.0; `tests/fixtures/outfmt16/db/sprot_tax` is `sprot.faa` built with `makeblastdb -dbtype prot -blastdb_version 4
-taxid 9606` (only `.phr .pin .psq` kept).

OF5b part 1 fix (DECISIONS 32, BLASTX `-db` 15/16 with a taxonomy database): `tests/fixtures/outfmt16/db/sprot_mixtax.pal` lists
`sprot_tax10090` (`sprot.faa`, `makeblastdb -dbtype prot -blastdb_version 4 -taxid 10090`) and `other_tax9606` (`other.faa`, one protein
nothing hits, `-taxid 9606`; only `.phr .pin .psq` kept). `mixtax_blastx_{good,badname}_{15,16}` are NCBI BLAST+ 2.17.0
`blastx -query qnx_late.fna -db db/sprot_mixtax -num_threads 1` with `BLASTDB=tests/seqdb/taxdb/good` and `.../high_bytes_utf8` (the name of
9606 has bytes >= 0x80; 9606 is in the database and never reported, so NCBI writes the same bytes as with `good`).

- `x16_ttaxid_q.faa`, `x16_ttaxid_qwarn.faa`, `x16_ttaxid_qwarn2.faa` (OF5b part 2, TBLASTN outfmt 15 and 16): protein queries
  translated from `sn1` (frame +1) and `sn2` (frame -3) of `x16_ntaxid.fna`, and an unrelated one without hits; the `qwarn` files
  add a title that ends in 60 amino-acid letters (the reader's warning) and the `qwarn2` order puts the query without hits
  first. They search the existing nucleotide databases `x16_ntaxid` (taxid 9606) and `x16_ntaxid_99990`: rows
  `db.sa.x16_ttaxid.*` (`BLASTDB=DIR` and `BATCH_SIZE=N` tokens as in the BLASTP and BLASTN rows; the messages on standard
  error name `tblastn`).

- `x16_xtaxid_q.fna`, `x16_xtaxid_qwarn.fna`, `x16_xtaxid_qwarn2.fna` (OF5b part 3, TBLASTX outfmt 15 and 16): nucleotide queries made
  from `sn1` (its first 150 bases, `xq1`) and `sn2` (the reverse complement of its first 150 bases, `xq2`) of `x16_ntaxid.fna`, and an
  unrelated one without hits (`xq3`); the `qwarn` files add a title that ends in 28 nucleotide letters (the reader's warning) to `xq2`
  and the `qwarn2` order puts the query without hits first. With `-evalue 1e-20` each query hits its own subject only. They search the
  existing databases `x16_ntaxid` (taxid 9606) and `x16_ntaxid_99990`: rows `db.sa.x16_xtaxid.*` (`BLASTDB=DIR` and `BATCH_SIZE=N`
  tokens as in the BLASTP, BLASTN and TBLASTN rows, the other tokens are options; the messages on standard error name `tblastx`).

## Databases with parsed Seq-ids (line DBID, ID2a)

`ids/`: rows `db.id.*`. `ids/make_ids.py` (its docstring has the usage and the records) writes
`ids/prot_v5` (version 5) and `ids/prot_v4` (version 4) with `makeblastdb -parse_seqids` from the records of
`LOSAT/tests/seqid/fasta` and `ids/gen.faa` (titles that NCBI makes from the Seq-ids), with every file
makeblastdb writes: NCBI's formatters find a reported sequence again through the ISAM or LMDB files, so the
frozen outputs need them (LOSAT reads the index, sequence and header files). Queries: `ids/ids_q.faa` (three
proteins: one hits every sequence, one hits a few weakly, one has no hit), `ids/ids_q.fna` (the same
back-translated, for BLASTX) and `ids/ids_qw.faa` (thirty W, which hits the records of
`LOSAT/tests/seqid/db/variants` that no NCBI formatter finds again). `ids/refuse_v5` (version 5, from
`ids/refuse.faa` and `ids/taxmap_refuse.txt`) holds one record per case of the rows `db.id.*.taxdb_nf.*` and
of LOSAT's refusals, each hit by its own query `ids/refuse_<case>.faa` (`.fna` for BLASTX) alone with
`-evalue 1e-20`: NCBI's outfmt 0 does not end on the records `long` and `punct`, so no other query may
report them.

Nucleotides (line DBID, ID2b; rows `db.id.blastn.*`, `db.id.tblastn.*`, `db.id.tblastx.*`): `make_ids.py` also
writes `ids/nucl_v5` and `ids/nucl_v4` from `ids/nucl.fna` and `ids/taxmap_nucl.txt` (the Seq-id forms of
`LOSAT/tests/seqid/fasta/nucl_ids.fa`, every record with its sequence, and records whose titles NCBI makes
from their Seq-ids), `ids/nrefuse_v5` from `ids/nrefuse.fna` (`lcl|777` before `gi|777`, which NCBI's
formatters do not find again) and the two volumes `ids/njoined_a` and `ids/njoined_b` of the alias
`ids/njoined.nal` (`gb|AF000040|` and `gb|AF000040.1|`, whose hits NCBI's XML and outfmt 0 join). Queries:
`LOSAT/tests/seqid/fasta/qnucl.fa` (BLASTN, TBLASTX) and `qprot.fa` (TBLASTN); the second query of each has
no hit. TBLASTN and TBLASTX run with `-max_hsps 1` to keep the frozen files small. `ids/nambig_v4` (from
`ids/nambig.fna`: a record with ambiguity data) has no row; `tests/blastn_report_stream.rs` searches it.
Rows `db.id.blastn.stream.q25.*` (line DBID, blastn's report stream of these databases): the 25 records of
`ids/nucl.fna` as queries in batches of `BATCH_SIZE=1500`, each batch with hits.

Seq-align ids by which NCBI's formatters find another sequence (line DBID N1; rows `db.id.*.found.*`):
`make_ids.py` writes, from the FASTA of `ids/make_found_fasta.py`, `ids/pfound_v5` and `ids/pfound_v4` from
`ids/pfound.faa` (five pairs of unrelated proteins, each hit by its query `ids/pfound_q<k>.faa`;
`ids/pfound_q1.fna` and `ids/pfound_q4.fna` for BLASTX), `ids/nfound_v5` and `ids/nfound_v4` from
`ids/nfound.fna` (`gb|AF000050.1|`, then `gb|AF000050|`; queries `qnucl.fa` and `qprot.fa`), and the aliases
`ids/pdup_ab.pal` (two databases with the same record `gb|EEE00005.1|`) and `ids/pdup_ac.pal` (the second
copy with another title). NCBI looks the Seq-align id of a reported sequence up again in the database and
takes the first sequence the lookup gives: by `gb|AAA00001|` it finds `gb|AAA00001.1|` before it, by
`emb|BBB00002.1|` the `gb|BBB00002.1|` before it, by `lcl|CCC00003` the `gb|CCC00003.1|` before it (whose ids
do not compare equal, so NCBI finds no sequence); `gb|DDD00004|` before `gb|DDD00004.1|` and `pdb|2XYZ|` before
`pdb|2XYZ|AA` each find their own. LOSAT refuses such a sequence in the formats that read its Bioseq, unless the
sequence found holds the same definition lines and letters (`pdup_ab`); `-negative_seqidlist
seqidlist/sl_pfound_neg.txt` leaves `gb|AAA00001.1|` out of the search, and NCBI's lookup with it.

The same record with other taxids (line DBID N1b; rows `db.id.*.found.taxid.*`): `make_ids.py --copytaxid-only`
writes `ids/pdup_t` (`pdup.faa` with taxid 9606), `ids/pdup_u` (without one), `ids/pdup_n` and `ids/pdup_o` (both
with taxid 99990, the last entry of the taxonomy databases of `../seqdb/taxdb`), `ids/ndup_a` and `ids/ndup_t`
(`ndup.fna`, the back-translation of `pdup.faa`, without a taxid and with 9606), `ids/pdupe_a` and `ids/pdupe_t`
(`pdupe.faa`, without a title, without a taxid and with 9606), and the aliases `ids/pdup_at.pal`, `ids/pdup_tu.pal`,
`ids/pdup_no.pal`, `ids/pdupe_at.pal` and `ids/ndup_at.nal` (queries `pdup_q.faa` and `ndup_q.fna`). NCBI shows for
both copies the one its lookup gives first, with its taxids: the same rows where no report writes taxids, which
LOSAT writes; LOSAT refuses the sequence in the formats of taxids and their names, for `pdupe_at` with the
taxonomy database (a title made from the taxids), and with a taxonomy database on `BLASTDB` whose texts depend on
the copy NCBI fetches (`bad_magic` for `pdup_at`, `offset_last_past_end` for the copies of 99990 in `pdup_no`).

Copies whose title NCBI can make from the taxids (line DBID N1b L1; rows `db.id.title.*`): `make_ids.py
--titlesrc-only` writes `ids/ndupe_a` and `ids/ndupe_t` (`ndupe.fna`, the letters of `ndup.fna` without a title,
without a taxid and with 9606, through `ids/ndupe_at.nal`), `ids/psubj_a`, `ids/psubj_t` (`psubj.faa`, lcl|Subject_1
without a title) and `ids/psubjb_a`, `ids/psubjb_t` (`psubjb.faa`, lcl|Subject_2 with a title ending in `]`), through
`ids/psubj_at.pal` and `ids/psubjb_at.pal`, and `ids/nsubj_t` (`nsubj.fna`, lcl|Subject_1 without a title, taxid
9606, one database). NCBI generates the title of the copy it fetches, from its taxids where the taxonomy database names them,
only in outfmt 0 and for the tabular word that replaces a `lcl|Subject_` id: LOSAT writes the other formats
(`pdupe_at` and `ndupe_at` with `tests/seqdb/taxdb/good`, `psubj_at`, whose word is `unnamed` either way) and refuses
those two where the word is printed (`psubjb_at`, whose word is taken after NCBI rewrites the end of the title). Of
`nsubj_t` alone with the taxonomy database LOSAT writes NCBI's word `Homo`, the organism's (line RG item T5; refused
before).

Copies with a GI that only a query after the run's end shows (line RG-XT unit U10; row `db.tchar.tblastn.u10.titlesrc.0`):
`make_ids.py --titlesrcgi-only` writes `ids/ndupg_a` and `ids/ndupg_t` (`ndupg.fna`, `gi|9006|gb|EEN00096.1|` without a
title, the letters of `bptg/na`'s seq A, without a taxid and with 9606, through `ids/ndupg_at.nal`); the query
`ids/ndupg_q.faa` is `pdup_q.faa`'s pdq, then `bptg/h2.faa`'s b3_A. The lookup of a GI does not throw in a list with
`multidb/nnp` (no accession table), that of `ndupe_at`'s accession does: in one batch with the prefetch off, NCBI's
outfmt 0 ends the run at pdq's first alignment and never shows the copies that only b3_A's report shows.
`make_ids.py --runendgi-only` writes their protein twin (line RG-XT item X7-2h-U12; rows `db.runend.bp.src.0`,
`db.runend.bp.srcb.0`, `db.runend.ps.src.0`): `ids/pdupg_a` and `ids/pdupg_t` (`pdupg.faa`, `gi|9007|gb|EEN00097.1|`
without a title, the letters of `ndupg_q.faa`'s b3_A, without a taxid and with 9606, through `ids/pdupg_at.pal`), read
in a list with `ids/noacc_v5` and `ids/pdupe_at` by `ndupg_q.faa`; and `ids/plng_v5` (`plng.faa`) and `ids/nlng_v5`
(`nlng.fna`), one sequence each of the letters of `pdupg.faa` and `ndupg.fna` under a `gnl` description id longer than
65 bytes, whose outfmt 0 line NCBI pads without end (rows `db.runend.*.lng.0`: only the report after the run's end
describes it).

An empty title without parsed Seq-ids (line DBID H3; rows `db.id.bare.*`): `make_ids.py --emptytitle-only` writes
`ids/nbare_t` and `ids/pbare_t` (`nbare.fna` and `pbare.faa`, the letters of `ndup.fna` and `pdup.faa` under `>` alone,
without `-parse_seqids`, taxid 9606). The Bioseq that NCBI's formatters fetch has a source for the taxid, so outfmt 0
makes the title from it where the taxonomy database names the taxid (`tests/seqdb/taxdb/good`: `unnamed protein
product [Homo sapiens]`, `Homo sapiens`), as LOSAT makes it (line RG item T5; refused before), and without a
taxonomy database or with `no_btd` the title of a Bioseq without a name; the other formats show the stored title (XML)
or the first word of the made one (the tabular id of a protein is `unnamed` either way).

Titles made from the taxonomy database's names (line RG item T5; rows `db.t5.*`): `t5/make_t5.py` (run from `LOSAT/`
with the directory of NCBI's makeblastdb) writes the taxonomy database `../seqdb/taxdb/t5` (`t5.tsv`: `uncultured
bacterium`, `Bacillus sp.`, `  Spaced   name  `, `A &amp; B &lt;x&gt; &#65;`, `TPA: tpa organism`, `MAG uncultured
thing`, a name with the byte 0x81, which NCBI cannot decode, and an empty scientific name) and in `t5/` one version 4
database of one sequence without a title per taxid (`n_<taxid>`, `p_<taxid>`, the letters of `ids/ndup.fna` and
`ids/pdup.faa`; 77777 is not in the taxonomy database), without `-parse_seqids`, and `np_<taxid>`, `pp_<taxid>` with
it (`gb|AB0000nn.1|`), with the alias files `nall`, `pall` (every taxid), `nclean`, `pclean` (no name NCBI cannot
decode), `ntab` (the named taxids: an empty nucleotide title has no subject id) and `npall`, `ppall`. NCBI makes each
title from the name (`CDeflineGenerator`: a nucleotide's name without white space at its ends and its first letter
upper-cased, a protein's `unnamed protein product [name]`; the heading drops a `TPA:` or `MAG` prefix, the description
keeps it). The same databases serve `blastdbcmd -long_seqids` (`../blastdbcmd_discovery.rs`, cases `T501`-`T507`) and
`dustmasker` and `segmasker` (`-conffile conf/t5.ini`, rows `db_t5_*`). `t5/make_t5.py NCBI_BIN --mix-only` writes
the version 5 databases `t5/nmix` and `t5/pmix` (rows `db.t5.mix.*`, blastdbcmd cases `T508`-`T514`): with
`-parse_seqids` and a `-taxid_map` of `t5.tsv`'s taxids, one sequence per record, records of two definition lines
(taxids 100001 and 100002; the first without a taxid; the first untitled and the second titled; the other way round)
and one line of each Seq-id kind whose title NCBI makes from the source (`tpg`, `emb`, `gi` for `-show_gis`, `pdb`
without and with a chain, `lcl|Subject_1`, `gnl`; in `pmix` also `sp`, `ref|NP_`, `ref|WP_`), and the version 4
database `t5/psuffix` of one record whose first line, without a taxid, has a title ending in
`, partial [Bacillus sp.]` (blastdbcmd case `T512`; row `db.t5.psuffix.blastp.0`: the outfmt 0 heading of its untitled
second line, `AB362002.1 alpha [Bacillus sp.]`). The title is made from the Bioseq's first source, the first
positive taxid in `x_GetTaxDefline`'s order of the lines that the taxid list keeps (`-taxids 100002` and
`-negative_taxids 100001` with `-no_taxid_expansion`, which NCBI applies to a version 5 database only), with
`blastdbcmd -target_only` the target's line first and the others after it.

Protein titles ending in `]` (line RG item T5c; rows `db.t5.sfx.*`, `db.t5.sfs.*`, `db.t5.psuffix.*`, blastdbcmd cases
`T515`-`T518`, segmasker rows `db_t5c_*`): `t5/make_t5.py NCBI_BIN --suffix-only` writes `t5/psfx` (version 5,
`-parse_seqids`, `-taxid_map`: records of a titled line and an untitled one, whose outfmt 0 heading and outfmt 18 show
the titled line's title as `GenerateDefline` makes it, and `lcl|Subject_9nn` records, whose tabular ids are its first
word) and `t5/psfs_100002`, `psfs_77777`, `psfs_none` (version 4 without `-parse_seqids`, `-taxid`; the alias
`t5/psfs`: the tabular ids that replace `gnl|BL_ORD_ID|n`). NCBI's `x_AdjustProteinTitleSuffix` rewrites the end of
such a title from the Bioseq's first source, also without a name: a title ending in ` [<name>]` (any case) or ` [ ]`
loses it, then an organelle in parentheses of NCBI's list (`(mitochondrion)`, not `(virus)` or `(chromosome)`) and
`, partial`, and gets ` [<name>]` back where the taxonomy database names the taxid (`alpha, partial [Bacillus sp.]` ->
`alpha [Bacillus sp.]`; without the taxonomy database `zeta protein, partial [ ]` -> `zeta protein`, and the rows
`.nt.` show the rest unchanged); ` []` stays. The description (`fLeavePrefixSuffix`), outfmt 5, 13 to 16, `stitle`
and the stored headings show the title as stored.

Titles without a first word (fix 1 of line RG item T5c; rows `db.t5.word.*`): `t5/make_t5.py NCBI_BIN --word-only`
writes `t5/pword_77777` and `t5/pword_none` (version 4 without `-parse_seqids`, `-taxid 77777` and none; the alias
`t5/pword`) of the titles ` ` (one space), `TPA:`, `MAG: (plastid) [ ]`, `chi, partial [ ]` and `  MAG:  `. Where the
title that `GenerateDefline` makes has no first word (a title of spaces, a prefix alone, `MAG: (plastid) [ ]` cut to
`MAG:` by `x_AdjustProteinTitleSuffix` with the source of taxid 77777), NCBI keeps the sequence's `gnl|BL_ORD_ID|n` in
`sseqid` and `sallseqid` and writes `BL_ORD_ID:n` in `sacc`, `saccver` and `sallacc`; the nucleotide rows search
`t5/nclean` and `t5/nall`, whose empty titles of a taxid that the taxonomy database does not name (or without one)
give no word either.

Taxids in other encodings (fix 2 of line RG item T5c; rows `db.t5.taxid.*`, blastdbcmd cases `T519`-`T524`, segmasker
and dustmasker rows `db_t5c_taxid_*`): `t5/make_t5.py NCBI_BIN --taxid-only` writes the version 4 databases
`t5/ptx_<name>` and `t5/ntx_<name>` (without `-parse_seqids`, `-taxid 9606`, two records with the letters of
`ids/pdup.faa` and `ids/ndup.fna`) and rewrites the `taxid [2]` of the first record (and the header offsets of the
index): `app42` (the application INTEGER tag `0x42`) and `sx9` (nine content bytes, seven of them sign extension),
which NCBI's `ReadInt4` reads as 9606, and `big5` (2^31 in five bytes), on which NCBI fails (`eOverflow`: `TTaxId` is
an `int`) wherever it reads the header: exit 255 in the reports of the record (since line RG item T5d NCBI's rows
`db.t5.taxid.*.big5.*`, which LOSAT refused), `Error: [blastdbcmd] error while reading taxid` (exit 1). Probe:
`remaining-gaps-20261112/T/taxid_t5c.md`.

Header records that NCBI's read fails on (line RG item T5d; rows `db.t5d.*`, blastdbcmd cases `T523`, `T524`, `T527`, `T528`, `T541` and `T542` (`T525` and `T526` before the merge with item T5c), segmasker and
dustmasker rows `db_t5d_*`): `t5/make_t5.py NCBI_BIN --header-only` writes `t5/hd.faa` and `t5/hd.fna` (three records, the
nucleotides the codons of the proteins), the queries `t5/hd_q.*` (query n hits record n) and `t5/hd_q1.*` (record 1 alone), and
the version 4 databases `t5/phd_<name>` and `t5/nhd_<name>` (`-taxid 9606`) whose record of OID 1 is edited: `vstr` (the taxid's
tag a VisibleString), `extra` (data where the taxid's end is expected), `prim` (the taxid's tag primitive), `big5` (2^31), `title`
(the title's tag an OctetString), `cut` (the record without its last four bytes), `seqid` (`-parse_seqids`, `lcl|hd<n>`: the tag of
the local id's string); `title_z` edits OID 0, which `hd_q1.*` never reports. NCBI writes its exception after the outfmt 0
prolog and the reports of the batches before (`BATCH_SIZE=1` rows); `title_z` exits 0. Survey:
`remaining-gaps-20261112/T/SURVEY_T5d.md`. Records that NCBI reads (fix 1 of item T5d, `make_t5.py NCBI_BIN --header-only utf8
utf8id long longx`): `utf8` (the title a UTF8String; `utf8_z` at OID 0), `utf8id` (`-parse_seqids`, the local id's string a
UTF8String), read with NCBI's warning `(803.10) ... UTF8String data for VisibleString member <member>` once per run, where the
Seq-aligns of a batch first read the record (the `BATCH_SIZE=1` rows: in the second batch; `utf8_z` with `hd_q1.*`: none);
`long` (the title's member tag in the long form, `bf 00`), read with no message; `longx` (`bf 20`), NCBI's unexpected member. `eof`
(the record of OID 1 cut after its first byte): NCBI's `CEofException`, which the programs' `CATCH_ALL` takes as a
`CIOException` without a post, so the run ends there with exit status 0.
Probe: `remaining-gaps-20261112/T/fix1_t5d.md`. NCBI's other reads of a UTF8String header (fix 2 of item T5d, rows
`db.t5d.*.fx*`, blastdbcmd cases `T534`-`T537`): `make_t5.py NCBI_BIN --fetch-only` writes the version 5 databases
`pfx_utf8`, `pfx_utf8r`, `nfx_utf8`, `pfx_copy` and `nfx_copy` (`-parse_seqids`; hd0, which `hd_q0.*` matches, a weak
match with a UTF8String title (hd2, a chance alignment of E-value about 6, or a weaker copy of hd0), hd1), the negative seqid
lists `*fx_neg1.txt` and `*fx_neg2.txt`, and the version 4 database `pva_utf8` (`gb|HDA<n>.1|`, the UTF8String title at
OID 1) with `pva_batch.txt`: under a negative seqid list with ids NCBI's traceback and composition-based redo read the
header of every subject they fetch (the redo only those its early termination test leaves), and blastdbcmd's version check
of `HDA1.2` reads HDA1.1's. Probe: `remaining-gaps-20261112/T/fix2_t5d.md`. NCBI's scope's read of another sequence
that holds a reported sequence's Seq-align id (fix 3 of item T5d, rows `db.t5d.*.dup*`, blastdbcmd cases `T538`-`T540`):
`make_t5.py NCBI_BIN --dup-only` writes the version 5 databases `pds`, `pda` (the subject `gb|DUP00001.1|`, hd0),
`pdo_same` (that record, its title a UTF8String), `pdo_none` (`gb|DUP00001.1|`, hd1, a UTF8String title), their
nucleotide `nds`, `ndo_same`, `ndo_none`, the version 4 `pds4` and `pdo4_same`, and `dup_batch.txt`. NCBI orders a
list's volumes by path: `pdo_* pds` puts the other sequence first, whose header the data loader reads (`x_GetOid`)
wherever the scope resolves the subject's id, with the warning; `pda pdo_none` the subject first, whose other holder
is not read. Probe: `remaining-gaps-20261112/T/fix3_t5d.md`. Rows `db.t5d.*.dup.same.pf0.*` (fix 4 of item T5d): with
`PRE_FETCH_SEQS_LIMIT=0` the warning comes inside the report, where it reads the subject (a tabular row, outfmt 0's
description line, a JSON `Hit`; psiblast's PSSM before the first round's report where the report reads nothing),
`db.t5d.blastp.dup.same.15` at the JSON prefetch, `db.t5d.blastp.dup.none.magic.6e` (`BLASTDB=../seqdb/taxdb/bad_magic`)
before the taxonomy database's texts of opening of the same load. Probe: `remaining-gaps-20261112/T/fix4_t5d.md`.
Rows `db.t5d.*.dup5*` (fix 5 of item T5d): `make_t5.py NCBI_BIN --dup5-only` writes `pdo5_same`, `pds5`
(`gb|DUP00005.1|`, hd0, the copy's title a UTF8String), `ppig1` (`gnl|PIG|x001`, hd1: its lookup throws, and its
Seq-id handle, packed 1, loads before DUP00005's, packed 5), `ppig5` (`gnl|PIG|x005`, one packed number with
DUP00005's), `pdo5b_same`, `pdo5b_id`, `pds5b` (`gb|DUQ00005.1|`, hd2, the copy's title or accession a UTF8String),
`pgo5`, `pgs5` (`gi|5`, hd0, the copy's title a UTF8String), `pplain` (no `-parse_seqids`: a list's lookup of a text
id stops NCBI's prefetch), the nucleotide `ndo5_same`, `nds5`, `npig1`, and the queries `hd_q10.*` (q1, q0, q0b) and
`hd_q02.*` (q0, q2). A prefetch whose loads end at the throwing lookup writes `Error pre-fetching sequence data` and
no warning, which the next batch's prefetch writes; the reject rows are orders that NCBI takes from the addresses of
its Seq-id infos and a report that reads the throwing subject. Probe: `remaining-gaps-20261112/T/fix5_t5d.md`.
Rows `db.thr.*` (line DBID item dlz-thr-f0): `make_t5.py --thr-only` (no NCBI program) writes the queries `thr_q.faa`
(`lcl|qa` hd0, `gnl|PIG|x001` hd1), `thr_qx.faa` (x001 hd1), `thr_qy.faa` (`lcl|qb` hd1, x001 hd1), `thr_qv.faa`
(`lcl|qb` hd1, x001 hd0), `thr_qz.faa` (`lcl|qb` hd1), `thr_qd.faa` (`gb|DUP00005.1|` hd0, `lcl|qb` hd0), `thr_nq.fna`
(`lcl|qa` the first 60 bases of hd1's codons, x001 hd1's codons) and `thr_nqy.fna` (`lcl|qb` and x001, hd1's codons),
searched against `ppig1` or `npig1` alone or after `pdo5_same pds5` or `ndo5_same nds5` (DELTABLAST with `-rpsdb
dlz/dm2`): NCBI's scope finds a reported subject whose Seq-id a query of the same batch holds as that query's Bioseq, so
the lookup that throws on x001 never runs (exit 0, the query's record in outfmt 0-4); `thr_qz` (no query holds the id)
and PSIBLAST's one-query batches are the controls whose lookup throws. Probe: `blastdb-ids-20261021/R/ad124/inv/thr/REPORT.md`.
The queries of its reviews put x001 in one query batch and a query that does not hold its id in another
(`BATCH_SIZE=1`, PSIBLAST's one-query batches, or a second batch at BLASTP's 10000 letters): `thr_qyr.faa` (x001 hd1,
`lcl|qb` hd1), `thr_qr.faa` (x001 hd1, `lcl|qa` hd0), `thr_qm.faa` (`lcl|qc` hd0 and the first 70 letters of hd1, x001
hd1) and `thr_qbig.faa` (x001 hd1, 100 fillers of 120 letters, `lcl|qb` hd1): only x001's own batch finds the subject
as its query, and the other batch's lookup throws where that batch reports x001 (`thr_qyr`, `thr_qm`, `thr_qbig`;
`lcl|qa` of `thr_qr` does not report it). `thr_nqzy.fna` puts `lcl|qz` (a filler's codons, no hit) before `thr_nqy.fna`'s
queries (`db.thr.tblastx.nqzy.*`, `BATCH_SIZE=1`): `lcl|qb`'s rows show no sequence, x001's the query's. TBLASTN refuses, in
the formats that read its load, a subject that a batch of its call finds as its query and whose lookup throws
(`db.thr.tblastn.*.reject`); `-outfmt 18` and `6 qseqid evalue` read nothing of it, and like BLASTX's `-outfmt 18` they are
written without the prefetch's warning (`db.thr.tblastn.py.f18`, `.f6q`; `db.thr.blastx.nby.f18`). TBLASTX writes NCBI's
report there (`db.thr.tblastx.{txy,txyr}.*` of outfmt 0, 1 and 3; `thr_nqyr.fna` is `thr_nqy.fna` reversed; line RG-KB, PR
#2070). The rows `db.thr.psiblast.it2.*`, `it3.*` and `db.thr.deltablast.it2.*`
run the later rounds (`-num_iterations` 2 and 3): each round's report shows the query's record, as the first round's
(but `it2.pyr.f0`, where the first round of `lcl|qb` throws, exit 255).
The rows `db.thr.psiblast.phi.*` run `-phi_pattern` (`tests/fixtures/phi/qwca.pat`, one occurrence in x001 and in
`lcl|qb`; `wdye.pat`, several) in the reports that do not show its letters, whose rows are numbered by the pattern's
occurrences: x001's occurrences show the query's record, and every occurrence of `lcl|qb` throws.

Rewritten ends that NCBI cannot decode (merge 4 of line RG item T5c with item T7; rows `db.t5.sfu.*`, `db.t5.sfux.*`):
`t5/make_t5.py NCBI_BIN --sfu-only` writes `t5/psfu_100009` (version 4 without `-parse_seqids`, `-taxid 100009`; the
alias `t5/psfu`) of `chi, partial [ ]`, `hypothetical protein [ ]` and `kappa, partial [Homo sapiens]`, and `t5/psfux`
(version 4, `-parse_seqids`, `-taxid_map`) of `lcl|Subject_901 chi, partial [ ]` (taxid 100009), a titled line `gb|AC400031.1|
omega, partial [ ]` followed by the untitled `gb|AD400031.1|` (taxid 100009) and `lcl|Subject_904 delta, partial [Homo
sapiens]` (taxid 100001). With `../seqdb/taxdb/t5`, `x_AdjustProteinTitleSuffix` writes the name of 100009 (`Bad \x81
name`) at the end of a ` [ ]` title, and `GenerateDefline` cannot decode the result: the tabular lookup fails (`Unknown`,
the Seq-align id after the `sall*` lists of the row before), the default fields stop at `saccver` (NCBI exit 255,
LOSAT's rejection) and the outfmt 0 heading of the untitled line is `Sequence with id AC400031 no longer exists in
database...alignment skipped`. Without a taxonomy database the ` [ ]` end goes (`chi`, `hypothetical`). makeblastdb
2.17.0 stores a title byte such as 0x81 as `#`, so a stored database title never carries such a byte itself.

Rewritten ends whose names hold bytes outside US-ASCII or control bytes (merge 5 of line RG item T5c with item K4h; rows
`db.t5.k5.*`, `db.t5.k5s.*`, `db.t5.k5x.*`): `t5/make_t5.py NCBI_BIN --k5-only` writes the taxonomy database
`../seqdb/taxdb/k5` (`k5.tsv`: `taxdb.tsv`'s rows and 5001 `Caf\xc3\xa9 sp.`, 5002 `Ctl\x07 name`, 5003 `Bad \x81 name`,
each with such bytes in all four names; 99990 stays the last entry), the version 4 databases `t5/pk5_<taxid>` (without
`-parse_seqids`, `-taxid` 99990, 5001, 5002, 77777 and 9606; the alias `t5/pk5`), `t5/pk5x` (`-taxid 5003`) and
`t5/pk5s` (`-parse_seqids`, `-taxid_map`: `lcl|Subject_9nn` records and titled lines followed by untitled ones) of titles
ending in `]`, and the queries `t5/k5_qa` and `t5/k5_qc` (`.faa`, `.fna` back-translated): q0 without hits, q1 with the
title `q1 a\xc3\xa9b z` (`qa`) or `q1 c\x07d z` (`qc`) hitting every record, q2 hitting only the records of group A (10
in `pk5`). The tabular word of `MAG: (plastid) [ ]` with 5001 is `[Caf\xc3\xa9`; XML2 writes a control byte of a
`sciname` as `#` with NCBI's 803.7 post and throws on the UTF-8 one and on 0x81 (outfmt 16 goes on); JSON writes them
(`\u0007`). With `../seqdb/taxdb/offset_last_past_end` and `-outfmt 5`, q1's `Iteration` is left out at its title and
the offset error of taxid 99990 comes at q2's load (`PRE_FETCH_SEQS_LIMIT=0`) or at its batch's prefetch (`BATCH_SIZE=1
PRE_FETCH_SEQS_LIMIT=10`). Probe: `remaining-gaps-20261112/T/merge5_t5c.md` (645 cases, NCBI 2.17.0 and LOSAT at 1
and 4 threads).

Subjects and queries whose title NCBI cannot decode (line RG item T7; rows `db.t7.*`): `t7/` holds the inputs of the
survey probe of T7 (its `gen.py`): `nq.fna`, `pq.faa` and their two-query forms `nq2x.fna`, `pq2x.faa`; `nqbad.fna`,
`pqbad.faa` (a query title `qbad x\x81y title`); subject sets `lone` (`Subject_9 bad x\x81y title`), `bg` and `gb`
(that title and a good one), `bb` (two such titles), `plain` (`bad x\x81y title`, no `Subject_` word), `lat`, `latp`
(cp1252 `caf\xe9`), `utf` (UTF-8 `\xc3\xa9`), `good` and `gen` (titles that `GenerateDefline` changes: `Subject_4.`,
`Subject_5 a &amp; b,`, `TPA: s7 third ~`), each as `.fna` and `.faa`. The alias files `t5/nt7_bf`, `t5/pt7_bf` (the
sequence of taxid 100009, whose name has 0x81, then 100001) and `t5/nt7_fb`, `t5/pt7_fb` (the other order) are
`make_t5.py`'s.
The rows `db.t7.b.*`, `db.t7.c.*`, `db.t7.p.*` and `db.t7.j.*` (the T7 fix of the review's probe
`T/t7/review`, its `mkin.py`) add `-parse_deflines` subject sets `lclS9` (`lcl|Subject_9 bad x\x81y title`),
`lclS9g` (that record, then `lcl|s2 good two`) and `pS9tpa` (`lcl|Subject_9 TPA: s7 third ~`), the queries
`qpd_local` (`qbad x\x81y title`), `qpd_gb` (`gb|AB000099.1| qbad ...`), `qpd_lcl` (`lcl|Query_1 qbad ...`), `qpd_gi`
(`gi|4504347|ref|NP_000549.1| qbad ...`) and `qpd_refgi` (`ref|NP_000549.1|gi|4504347| qbad ...`), each as `.fna` and
`.faa`, and the version 5 databases `t7/nlcls9`, `t7/plcls9` (one definition line `lcl|Subject_9`), `t7/ns9gb`,
`t7/ps9gb` (`lcl|Subject_9`, then `gb|AB000001.1|`) and `t7/ngbs9`, `t7/pgbs9` (the other order), each with an empty
title and the taxid 100009 of `../seqdb/taxdb/t5`, written by NCBI's `makeblastdb -parse_seqids -blastdb_version 5
-taxid_map` 2.17.0 from the letters of `t7/bg.fna` and `t7/bg.faa`.

A damaged taxonomy database in dustmasker, segmasker and blastdbcmd (line RG item T5b): `t5b/make_t5b.py` (run from
`LOSAT/` with the directory of NCBI's makeblastdb) writes the version 5 databases `t5b/nm`, `t5b/pm` (volume 1) and
`t5b/nmb`, `t5b/pmb` (volume 2) with `-parse_seqids` and a `-taxid_map` (the letters of `ids/ndup.fna` and
`ids/pdup.faa`), the alias files `t5b/nmv`, `t5b/pmv` over both, and `t5b/batch.txt` (the ids with taxid 99990).
Volume 1: two titled sequences without a taxid, titled and untitled 9606, untitled 99990, titled 150 (the slot of
99990 in NCBI's 256-slot taxonomy cache of a volume), titled 99990, one of two lines 99990 and 150, untitled 77777;
volume 2: untitled 99990, titled 9606. With `../seqdb/taxdb/<variant>` on the search path they serve the rows
`db_t5b_*` of `../dustmasker` and `../segmasker` (`-conffile conf/t5b_<variant>.ini`), the blastdbcmd cases
`T5B101`-`T5B504` (`../blastdbcmd_discovery.rs`) and `../taxdb_tool_texts.rs` (the merged streams, `-logfile`, and
the runs on `btd_empty` where NCBI crashes, which LOSAT refuses). `make_t5b.py --taxdb` (no NCBI program) writes the
taxonomy databases of fix 2, `t5b/taxdb/kingdom_past_page` and `t5b/taxdb/names_past_page`: the `taxdb.btd` of
`../seqdb/taxdb/good` (266 bytes) with an index whose record of 9606 reaches past NCBI's mapping of the file (the end
of its 4,096-byte page), after its third tab (68..5,000: its names inside the mapping, its kingdom not) or wholly
(4,096..5,000). NCBI reads memory past its mapping there; with them on the search path the databases serve the rows
`db_t5b_*_past_page_*` of the maskers, the blastdbcmd cases `T5B601`-`T5B608`, the rows `db.t5b.*` of
`../db_search_manifest/blastp.tsv` and `blastn.tsv`, and the refusals of `../taxdb_tool_texts.rs` (a name written from
past the mapping). Fix 3 adds `t5b/taxdb/zero_kingdom_past_page` (an entry of taxid 0 whose record runs past the
mapping after its third tab: the blastdbcmd cases `T5B609`-`T5B610`, `-tax_info` writes `N/A` for taxid 0) and
`t5b/taxdb/dup_last_btd_empty` (an empty `taxdb.btd` with good's index and its last taxid again after it: the search
for that taxid reads a record, so no lookup writes the offset error, and NCBI faults at the first lookup that reads a
record; the rows `db.t5b.de.*` of the six programs, LOSAT's refusals). The rows `db.t5b.ldo.*` of the six programs
(merge 2 with line DBID loadord) put `../seqdb/taxdb/btd_empty`, `t5b/taxdb/names_past_page` and
`t5b/taxdb/dup_last_btd_empty` on the search path of loadord's batch whose prefetch NCBI stops at a Seq-id lookup
(`multidb/ldl` or `ldb` with `ldp`, and their nucleotide copies): the loads before the stop write the offset error,
nothing, or make NCBI fault (LOSAT's refusal), then NCBI's error.

A title of punctuation without parsed Seq-ids (line DBID tabfields; rows `db.id.tf.*.punct.*`): `make_ids.py
--tabfields-only` writes `ids/ppunct_np` (version 4, without `-parse_seqids`) from `ids/ppunct.faa`, whose first title
`, ,` NCBI's `x_CleanAndCompress` reads past the end of where it makes the tabular id of a protein; the query
`ids/ppunct_q.faa` hits both records. A table that prints no subject id (`6 qseqid evalue`) does not make it, so LOSAT
writes NCBI's rows; `sseqid` is LOSAT's refusal.

Each batch's prefetch counts its own Seq-aligns (line DBID pfbatch; rows `db.id.pfb.*`): `make_ids.py --pfbatch-only`
writes `ids/nordtag_v5` (version 5, `-parse_seqids`) from `ids/nordtag.fna`, a sequence whose first id
`gnl|BL_ORD_ID|0` makeblastdb stores with a text tag, so NCBI's lookup by that Seq-align id fails (as in `pshare_v5`),
and another sequence. The queries `ids/nordtag_q.fna` and `ids/nordtag_q.faa` (qa, qb) hit one each; `ids/pfb_aba.faa`
(qa, qb, qa2: with `BATCH_SIZE=101` the batches [qa, qb] and [qa2]) and `ids/pfb_aab.faa`, `ids/pfb_aab.fna` (qa, qa2,
qb) put the sequence with the text tag in a batch of more Seq-aligns than the limit and in one within it, or only in the
first; `ids/pfb_s.fna` holds two pieces of it (two HSPs gapped, one Seq-align with `-ungapped`). `ids/pfb_rc_nambig.fna`
and `ids/pfb_rc_ids_q.fna`, the reverse complements of `ids/nambig.fna` and `ids/ids_q.fna`, align on the minus strand
of the query with `lcl|777` of `ids/nrefuse_v5`, whose Bioseq NCBI's prefetch does not get. With a positive
`PRE_FETCH_SEQS_LIMIT`, a batch whose Seq-aligns outnumber it reads nothing in its prefetch, so a table that reads
nothing of the subject writes NCBI's rows (NCBI writes no warning); a batch within it reads the subject, and where its
prefetch fails NCBI and LOSAT write `Error pre-fetching sequence data` (line DBID pfwarn).

The warning of a batch whose prefetch fails (line DBID pfwarn; rows `db.id.pfw.*`): `make_ids.py --pfwarn-only` writes
`ids/ntag_t5` (version 5) from `ids/nordtag.fna`, `ids/nlook_t4` (version 4) from `ids/nlook.fna` and `ids/pshare_t5`
(version 5) from `ids/pshare.faa`, every sequence with taxid 99990, whose lookup in
`tests/seqdb/taxdb/offset_last_past_end` writes the offset error. NCBI's prefetch writes the taxonomy database's texts of
the subjects it loads, then `Warning: [<program>] Error pre-fetching sequence data`, once for the batch, before the
batch's query warnings. A minus-strand Seq-align of `bbs|123` (no ISAM key in version 4, so no Bioseq) fails after every
load (`ids/pfw_look_fw_rc.fna`, `ids/pfw_look_rc_fw.fna`: `fw70` on the plus strand of `gb|AF000070.1|`, `rc123` on the
minus strand of `bbs|123`); the lookup of `gnl|BL_ORD_ID|0` with a text tag fails where the loads reach it, in the
order of NCBI's Seq-id handles (the ids its mapper packs first), which LOSAT follows since line NP item O4b2-10
(below): a batch with it whose other subjects' loads write a text is LOSAT's refusal only where LOSAT does not know
whether such a load comes before it (a handle of its key, both unpacked). In psiblast, where the report reads the sequences it shows
(`pfw_weak_v5` with `pfw_q6.faa`, `-max_target_seqs 3`: the text tag ranks last, beyond the cut), the failed prefetch
leaves `sp||NAMEY` unloaded and NCBI's formatter reads it one by one, matching `sp|P00042.1|NAMEY` weakly: LOSAT refuses
there, and where the PSSM (`-out_ascii_pssm`) holds such a sequence (NCBI drops its letters). `pfw_bad/ntag_t5` fails the
lookup of an accession on its file, which NCBI's prefetch rethrows (exit 2): LOSAT's refusal. With `-ungapped` BLASTN makes one Seq-align of a subject's HSPs, whose strand is its first
HSP's: `ids/pfw_fwL_rcS.fna` aligns with `bbs|123` on the plus strand first (240 letters) and on the minus strand (60),
`ids/pfw_fwS_rcL.fna` the other way round. `ids/pfw_ps_q21.faa` holds `pshare_q2.faa` and `pshare_q1.faa`.

The order of a failed prefetch's loads (line NP item O4b2-10; rows `db.o4b2_10.*`, `db.id.pfw.bn.tag.off.6` and `db.id.pfw.bp.tag.bad.6`):
`make_ids.py --pfworder-only` writes `ids/ntagx_t5` from `ids/nordtagx.fna` (`gnl|BL_ORD_ID|x002`, a text tag that
NCBI's mapper packs as 2 and whose lookup throws, with `gb|FFF00093.1|`; then `gb|FFF00094.1|`, packed 94),
`ids/ntagc_t5` from `ids/nordtagc.fna` with `ids/nordtagc.taxid_map` (`gb|FFF00010.1|`, `gnl|BL_ORD_ID|x050`, then
`gb|FFF00090.1|` with taxid 150, which shares the slot of 99990 in a volume's 256-slot taxonomy cache) and the protein
copies `ids/ptagx_t5` (`pordtagx.faa`) and `ids/ptagc_t5` (`pordtagc.faa`, `pordtagc.taxid_map`; `x051`), every other
sequence with taxid 99990 (version 5, official makeblastdb 2.17.0). With `BLASTDB=tests/seqdb/taxdb/offset_last_past_end`
and the queries `ids/nordtag_q.fna` and `ids/nordtag_q.faa` (qa hits the sequence with the text tag, qb the other ones),
NCBI's prefetch loads the Seq-id handles below the failing one in its map and ends there: `ntag_t5` writes the offset
error of `gb|FFF00092.1|` (92, before the unpacked text tag), then the warning; `ntagx_t5` the warning alone (a report
that reads `gb|FFF00094.1|` loads it then and writes the offset error after the warning); `ntagc_t5` one offset error
(`gb|FFF00010.1|`), then the warning, and `gb|FFF00090.1|` takes no step through the slot there. NCBI wrote the same
bytes of every `ncbi` row in four heap layouts. Its default `-outfmt 6` of these databases stops at the first row's
`saccver` (after its `qaccver` and a tab) with a null pointer exception whose report carries a stack trace with the
run's addresses: LOSAT writes NCBI's bytes before it (that stdout, and the texts before the exception) and refuses there
(the `.6.reject` rows: NCBI's stdout, `ncbi-stderr`). `pshare_t5`'s `lcl|555` and the text tag are both unpacked, so
NCBI's map orders them by address: LOSAT refuses where that load writes the offset error (`ids/pshare_q2.faa`,
`-max_target_seqs 2`, one query per batch: NCBI wrote 0, 1, 1 and 0 offset errors in four heap layouts) and writes
NCBI's bytes where the load of a packed id before the failure wrote it first (`ids/pfw_ps_q21.faa`, and
`db.id.pfw.bp.tag.bad.6` with `bad_magic`). PSIBLAST's `-outfmt 13` to `16` with these taxonomy databases are refused
before the search (NCBI writes the texts of a held XML2 or JSON report's loads where it makes that report, at the next
query's first result or at the end of the run), and the reports of `pshare_t5` that read its subjects because `lcl|555`
is held by two sequences: neither has a row here. With `BLASTDB=tests/seqdb/taxdb/good`, `db.id.pfw.ps.good.q2.16`
(`ids/pshare_q2.faa`, `-outfmt 16`) writes NCBI's prefetch warning, the lookup's error and the XML2 document without a
report.

The loads that a failed prefetch made (line NP item O4b2-10, round 2; query `ids/pordslot_q.faa`, the same
`BLASTDB`): NCBI's data source holds the locks of a prefetch's loads until its data loader returns them to the scope,
and a lookup that throws ends that, so the loads made before it go to the data source's cache of 10 (its map releases
the largest key first, so the 10 smallest keys stay) and not to the scope, and a report's read of a dropped one loads it
again and looks its slot up again. `make_ids.py --pfworder-only` writes `ids/pslot11_t5` (`ids/pordslot11.faa`,
`ids/pordslot11.taxid_map`: `gb|FFF00090.1|` taxid 150, the best hit, then `gb|FFF00011.1|` to `gb|FFF00001.1|` taxid
99990, then the failing `gnl|BL_ORD_ID|x050`, the worst hit): NCBI drops `gb|FFF00011.1|` and its report's read of it
writes the offset error again after the 150 load; `ids/pslot12_t5` and `ids/pslot10_t5` the same with 12 and 10 loads
before the failure (two dropped, none), `ids/pslotc_t5` the control with `gb|FFF00050.1|` in place of the failing id
(every load held by the scope), and `ids/pslotr_t5` and `ids/pslotm_t5` with `gb|FFF00011.1|` or `gb|FFF00001.1|` the
best hit (one offset error and two: the largest key is the dropped one). `ids/ptie_t5` and `ids/ptie150_t5`
(`ids/pordtie.faa`: `gb|FFF00010.1|`, `gb|FFF00050.1|` of the failing tag's packed number, the tag, `gb|FFF00090.1|`
taxid 150; `gb|FFF00050.1|` with taxid 99990 or 150) hold a load that NCBI's map may put before the failure or after it:
LOSAT takes it made and not made, and writes NCBI's bytes where both give the same texts, as here (refused before); for
the same reason `db.o4b2_9.bp.r2.mix.off.16` is an `ncbi` row now. The aliases `ids/pvab_t5.pal` and `ids/pvcd_t5.pal`
put the loads before and after the tag in two volumes (`pordva.faa` to `pordvd.faa`). `ids/nordtag_rc.fna`, the reverse
complement of `ids/nordtag_q.fna`, gives BLASTN Seq-aligns on the minus strand, whose lengths NCBI reads only after
every lookup of the batch succeeded (rows `db.o4b2_10.bn.rc.*` on `ntag_t5`, `ntagx_t5` and `ntagc_t5`, with and without
`BATCH_SIZE=1`), and `db.o4b2_10.psi.it{2,3}.*` run two and three rounds of psiblast on `ptagx_t5` and `ptagc_t5`.
NCBI wrote the same bytes of every row in four heap layouts. The 200 ids of NCBI's map count every Seq-align id of the
batch, also one that a query resolves (a query's own id, line RG-KB item 12; unit tests only).

Every load that a failed prefetch made counts among the blobs that the cache of 10 takes after a load of a larger key,
whatever its taxids (line NP item O4b2-10, round 3; rows `db.o4b2_10.bp.pslotmix*`, `db.o4b2_10.bp.pslotscope.*` and
`db.o4b2_10.bp.pslottie.*`):
`ids/pslotmix_t5` (`ids/pordslotmix.faa`, `ids/pordslotmix.taxid_map`) is `ids/pslot11_t5` with `gb|FFF00001.1|` of
taxid 9606, another slot, so 10 releases follow `gb|FFF00011.1|`, which NCBI drops (an offset error after the 150 load),
and `ids/pslotmix12_t5` puts the 9606 load at key 11, released first, so the cache keeps the 10 loads of 99990 after it.
LOSAT counts such a load where NCBI's scope holds no read of the run since its reset and refuses where that decides the
texts: `ids/pslotscope_t5` (`ids/pordslotscope.faa`, query `ids/pordslotscope_q.faa`, `BATCH_SIZE=1`, `-evalue 1e-10`)
is `ids/pslotmix_t5` whose `gb|FFF00001.1|` is the first query's only hit, which the first batch reads; the pairwise
report and outfmt 6 reset the scope after that batch (two offset errors in outfmt 0), and BLAST XML keeps it, so the
second batch's prefetch resolves that load in the scope, which then releases nothing (one offset error; LOSAT refuses).
`ids/pslottie_t5` (`ids/pordslottie.faa`): `gb|FFF00010.1|` to `gb|FFF00001.1|` and `gb|FFF00050.1|` of the failing
tag's packed number, all of taxid 99990: NCBI loads `gb|FFF00050.1|` before the failure (released first and dropped
after the 10 others) or not at all, and its report's read loads it either way (refused before).

Copies of one record that follow each other in a hit list (line DBID N3; rows `db.id.join.*`): `make_ids.py
--join-only` writes, from the FASTA of `ids/make_join_fasta.py`, `ids/pjoin_a`, `ids/pjoin_b`, `ids/pjoin_c` and
`ids/njoin_a`, `ids/njoin_b`, `ids/njoin_c` (version 5; r1 in all three, r3 with two definition lines and two
pieces of the query in a and b, r6 the letters of r1 under another id in b), `ids/pjoin_bt` and `ids/njoin_bt` (the b
records with taxid 9606), and the aliases `ids/pjoin_abc.pal`, `ids/pjoin_abt.pal`, `ids/njoin_abc.nal` and
`ids/njoin_abt.nal` (queries `pjoin_q.faa`, `njoin_q.fna` and `njoin_q2.fna`, the last with two records for two
query batches). NCBI orders tied hits by the later ordinal id first: r1 of c, r6, then r1 of b and a, which outfmt 0,
5 and 13 to 16 show in one hit (r3 of b and a too), as LOSAT does; `-num_descriptions`, `-num_alignments` and
psiblast's cut to `-max_target_seqs` count them as one subject, the tabular `qcovs` and `qcovus` take the group's
coverage. The rows `db.id.join.*.sh0.0` (line WPUB, `-sorthits 0`) hold the table whose row has the scores and the cover of all the copies'
HSPs, which the Web engine's values of a subject are compared with (`web/adapter/src/run_subject_scores_tests.rs`). `ids/pjoin_x` and `ids/njoin_x` hold the definition lines of r1 and r3 with other letters (no copies,
refused until line DBID hr-2, which writes the holder that the lookup gives first as NCBI does: rows
`db.id.join.*.letters.*`; aliases `ids/pjoin_ax.pal`, `ids/njoin_ax.nal`); `ids/njoin_ta` and `ids/njoin_tb` (alias `ids/njoin_tab.nal`)
hold r10 with taxid 9606 and a second definition line `lcl|loc10`, which the outfmt 0 heading under `-taxids 9606
-no_taxid_expansion` hides where each copy has one HSP.

Copies of one record that only `-sorthits` puts next to each other (line WPUB SORT; rows `db.sortjoin.*`, files
`db_search_manifest/<program>.sortjoin.tsv`): `make_ids.py --sortjoin-only` writes, from the FASTA of
`ids/make_sortjoin_fasta.py`, `ids/psort_a`, `ids/psort_b` and `ids/nsort_a`, `ids/nsort_b` (version 5) and the aliases
`ids/psort_ab.pal` and `ids/nsort_ab.nal` (queries `psort_q.faa` and `nsort_q.fna`). s1 (`gb|JHS00001.1|`) is in a and
b; s2, in a after s1, has s1's best HSP (the same score and E-value) and a second one, so NCBI's hit list orders the
three by their ordinal ids (s1 of b, s2, s1 of a) and `-sorthits 2` (total score) and `-sorthits 4` (query cover) put
s2 first and the copies next to each other. NCBI's pairwise reports (`SortSeqalignForSortableFormat` flattens the
sorted hits into one Seq-align set, whose table, cuts and alignments join a Seq-align whose id matches the one before
it) then show the copies as one hit: one description line with the scores and the cover of the HSPs of both, one
heading. The rows hold that in the five programs (BLASTN, BLASTP, BLASTX, TBLASTN and TBLASTX, `-sorthits 2`; BLASTP
also `-sorthits 4` and outfmt 3), and the Web engine's values of each copy are compared with their tables
(`web/adapter/src/run_subject_scores_tests.rs`).

Two records whose Seq-align ids match but that are not copies, which only `-sorthits` puts next to each other (line
WPUB SORT9; rows `db.sortjoin.<program>.m1.*` and `.m2.*`): `make_ids.py --sortjoin-only` also writes `ids/psort_m1`,
`ids/psort_m2`, `ids/nsort_m1` and `ids/nsort_m2` (version 5) from the FASTA of `ids/make_sortjoin_fasta.py`
(`MATCHING`): s1's letters under `gb|JHT00001|` and `gb|JHT00001.1|`, first and third, with s2 between them, so that
`-sorthits 2` puts the two records next to each other and NCBI's outfmt 0 to 4 reports show them as one hit. In m2
the first is `gb|JHT00001|`: two Bioseqs, not copies of one record (rows `.m2.sh2.0`, refused until #2271). In m1 the
first is `gb|JHT00001.1|`, which NCBI's lookup gives for the third's id too: copies for LOSAT (rows `.m1.sh2.0`).

The m2 pair in outfmt 1 without descriptions (line WPUB SORT34; rows `db.sortjoin.blastp.m2.sh2.nd0.1` and
`db.sortjoin.blastn.m2.sh2.nd0.1`, `-sorthits 2 -num_descriptions 0`): the query-anchored formats show which hits are
joined in the description table alone, so nothing in the report shows the pair's join. With one description (line WPUB
SORT35; rows `.m2.sh2.nd1.1`) the table ends before the pair; with two (rows `.m2.sh2.nd2.1`, refused until #2271) its
last line shows the pair as one hit.

The same two records next to each other in the search's order (line WPUB SORT11; rows `db.sortjoin.<program>.so.0`,
no `-sorthits`): `make_ids.py --sortjoin-only` also writes `ids/psort_so` and `ids/nsort_so` (version 5) from the
FASTA of `ids/make_sortjoin_fasta.py` (`MATCHING` so): `gb|JHT00001.1|`, then `gb|JHT00001|`, both with s1's letters.
NCBI's lookup of the second's id gives the first, so its reports show both in one hit with the first's names; every
program reads the pair with the record that the writer writes (the holder's), as the check of the sort's order does.
Their table (rows `db.sortjoin.<program>.so.6.qcov`, `6 std qcovs qcovus`, line WPUB SORT14) shows the coverage of
both on the first's rows and `N/A` on the second's: the rows keep a hit's coverage only while their Seq-align id has
the FASTA string of the row before (`report::tabular::subject_coverage`), and the second's is `gb|JHT00001|`.
Their query-anchored rows (rows `db.sortjoin.<program>.so.1`, `.so.3`, and `.m1.sh2.1`, `.m1.sh2.3` of the m1
pair, line WPUB SORT15) are two sequences of the alignment: where the prefetch loads them, NCBI loads a Bioseq for
each Seq-align id, so the first's rows come first and the second's after them, where copies of one record
(`psort_ab`, one id) share their rows. In BLASTN's four rows each record has one HSP, so they show the same either
way; its rows `db.sortjoin.blastn.rep.1`, `.rep.3` (line WPUB SORT23) tell them apart: `make_ids.py --sortjoin-only`
also writes `ids/nsort_rep` (version 5) from `ids/nsort_rep.fna` of `ids/make_sortjoin_fasta.py`, ids of the so pair's
kind, `gb|JHT00009.1|` and `gb|JHT00009|`, on one record that holds the query `ids/nsort_qr.fna` once and its first 150 nt
once more, so each has two HSPs that overlap on the query, and NCBI shows the second's rows after the first's.
The same reports with the prefetch off (line WPUB SORT18; rows `db.sortjoin.<program>.pf1.*`, `PRE_FETCH_SEQS_LIMIT=1`
in their extra_args): read one by one, NCBI's scope loads a hit by its first Seq-align id, and the other subjects
shown in the hit are that hit's Bioseq, so their HSPs share the hit's rows: the copies of one record in three
databases (`ids/pjoin_abc`, `ids/njoin_abc`; rows `.pf1.join.1`, `.pf1.join.3`) and the copies that `-sorthits 2`
puts in one hit (`psort_ab`, `nsort_ab`; rows `.pf1.sh2.3`). LOSAT keeps a subject that the loads give no row in the
hit's row where the reports read their subjects one by one, and makes it a Bioseq of its own where the batch's
prefetch loads them (`report::db_subject::HitLoads::anchored_row_in`). The so pair (rows `.pf1.so.1`) is one
Bioseq read one by one, its rows mixed, where the prefetch makes it two (rows `.so.1`); so is BLASTN's rep pair (rows
`.pf1.rep.1`, `.rep.1`).
One run whose query batches do both (line WPUB SORT22B; rows `db.sortjoin.tblastx.mix.b1000.1`, `.mix.b1300.1`):
`ids/make_sortjoin_fasta.py` also writes `ids/nsort_q4.fna`, a query without hits at `-evalue 1e-10` (q0) and three
copies of `nsort_q.fna` (t1 to t3). With `-out` (device `out-stdout-merged`) the command line writes each query batch
as a call of its own, and `PRE_FETCH_SEQS_LIMIT=3` with `BATCH_SIZE=1000` or `1300` leaves the prefetch of one batch
on (t1's or t3's): the so pair is two Bioseqs in that query and one in the others, as NCBI decides batch by batch.
These rows guard that rule of one batch at a time. They do not guard the numbering of a call's reports
(`algorithm::tblastx::database::hit_loads`, where a query without hits keeps the numbers of the queries after it): that
can change rows only where one call writes several batches at its end (`algorithm::tblastx::report_stream::check`: a
library call whose sink is a file the call creates (`OutputSink::File`), that keeps the hit records, has an observer or
writes several formats), and its guard is the unit test `a_query_without_hits_keeps_the_numbers_of_the_reports_after_it`.
TBLASTN's row of that rule is `db.sortjoin.tblastn.mix.b321.1` (`ids/psort_q3.faa`, three copies of `psort_q.faa`;
`ids/nsort_m1`): `BATCH_SIZE=321` puts the first two queries in one batch, read one by one, and the third in another,
which `PRE_FETCH_SEQS_LIMIT=4` prefetches. The rows of `gb|JHT00001|` follow those of `gb|JHT00001.1|` in the first two
reports (one Bioseq) and those of `gb|JHT00002.1|` in the third (its own).
A hit of two sequences that `-sorthsps` alone ends on the second's HSP (line WPUB SORT32; rows
`db.sortjoin.blastp.hs.*` and `db.sortjoin.blastn.hs.*`): `make_ids.py --sortjoin-only` also writes `ids/psort_hs` and
`ids/nsort_hs` (version 5) from the FASTA of `ids/make_sortjoin_fasta.py`: `gb|JHT00001.1|`, `gb|JHT00001|` and
`gb|JHT00001.2|`, each with another piece of the query. The search finds them in the order second, first, third. The
first two are one hit (NCBI's lookup of the second's id gives the first), and the third is another: two description
lines and two headings (rows `.hs.0`). `-sorthsps 2` sorts the first two's HSPs by their query start, so the second's
comes last, and its id matches the third's, which is not a copy: NCBI shows the three as one hit, with `-sorthits 0`
too (rows `.hs.sp2.0`, `.hs.sh0.sp2.0`, refused until #2271). BLASTP's rows have `-evalue 1e-10`, which leaves out the
chance hits of the random residues: one of them, of the first, would end the hit.
The same three hits without a sort in the other formats (rows `db.sortjoin.<program>.hs.5.reject`, five programs, and
BLASTP's `.hs.16.reject` and `.hs.6.qcov.reject`): NCBI's XML, XML2 and JSON reports and its `qcovs` compare each
Seq-align id with that of the hit's first alignment, not with the one before it as outfmt 0 to 4 do. The search finds
`gb|JHT00001|` first, and the third's id matches it, so NCBI writes one `Hit` with all three. The third is not a copy, so
LOSAT refuses the report. psiblast and deltablast with outfmt 16 on the so pair (rows
`db.sortjoin.{psiblast,deltablast}.so.16.reject`) hold each report until the next query's result, and the walk of the
held reports joins two sequences by their own records, not by the record that NCBI finds for each: LOSAT refuses the
pair by name, where NCBI writes one `Hit`. psiblast's outfmt 5 holds no report and writes NCBI's one `Hit` (row
`db.sortjoin.psiblast.so.5`).
The other order (line WPUB S47; rows `db.sortjoin.<program>.hq.*`): `ids/psort_qs.faa`, the first 105 residues of the
query, finds the three as first, second, third. The third matches the one before it, not the first, so NCBI's outfmt 0
shows one hit (LOSAT refuses it, `.hq.0.reject`), and its outfmt 5 and 16 and `qcovs` two, as LOSAT writes them.
Three `-subject` records with `-parse_deflines` (rows `db.sortjoin.<program>.pdb1.*`, `.pdb2.*`; `ids/psort_pdb1.faa`,
`ids/psort_pdb2.faa`, the letters of the same three): `pdb|1ABC|` matches `pdb|1ABC|AA` and `pdb|1ABC|BB`, which do not
match each other. Where the id without a chain is found first (pdb1), outfmt 5 shows all three in one `Hit`; where chain
AA is (pdb2), chain BB has its own.
`ids/psort_pdb3.faa` and `ids/nsort_pdb3.fna` (rows `db.sortjoin.<program>.pdb3.*`) have `gb|JHT00002.1|` between
`pdb|1ABC|A` and `pdb|1ABC|`: `-sorthits 2` puts the two next to each other, and NCBI shows them as one hit.

Such records with the prefetch off or found as a query (line WPUB S49; `make_ids.py --sortjoin-only`, FASTA and queries
of `ids/make_sortjoin_fasta.py`):
- Rows `db.sortjoin.<program>.pf1.ver.*` (`psort_hs`, `nsort_hs`; `psort_qv.faa`, `nsort_qv.fna`;
  `PRE_FETCH_SEQS_LIMIT=1`): the first two queries load `gb|JHT00001.1|` and `gb|JHT00001.2|`, the third finds
  `gb|JHT00001|`. NCBI's scope holds two sequences that this id matches and takes the higher version, not the one
  loaded first, so the third query's rows show the letters of `gb|JHT00001.2|`. Where no version decides (two ids of
  other databases, two records of one locus name), NCBI's choice follows the memory addresses of the ids and changes
  with the output format: LOSAT refuses those by name.
- Row `db.sortjoin.psiblast.pf1.held.6.qcov.reject` (`psort_hr`: `gb|JHT00001|`, then `gb|JHT00001.1|`; `psort_qb.faa`):
  the first query loads `gb|JHT00001|`, the second finds both, and NCBI counts them as one hit in `qcovs`. They are not
  copies, so LOSAT refuses the report.
- Row `db.sortjoin.blastp.pf1.end.sp2.0.reject` (`psort_hr`; `psort_qe.faa`; `-sorthsps 2`): NCBI loads the sequences in
  the order of the sorted alignments, `gb|JHT00001|` first, and shows two records in one hit. LOSAT refuses the report
  after its prolog.
- Row `db.sortjoin.blastp.pf1.mid.1` (`psort_h2`; `psort_qm.faa`): `gb|JHT00001|` is read as `gb|JHT00001.1|`, and the one
  row of both shows that sequence's letters also past the end of its own alignment.
- Rows `db.sortjoin.<program>.*found*` (`psort_h2`, `nsort_h2`, `psort_so`; `psort_qf.faa`, `nsort_qf.fna`;
  `-parse_deflines`): the query `gb|JHT00001.3|` is what NCBI finds for the subject `gb|JHT00001|`, and not for
  `gb|JHT00001.1|`, the other subject of the same hit. NCBI's reports name the hit after the first of its sorted
  alignments. In their query-anchored rows `gb|JHT00001.1|` has its own letters, and `gb|JHT00001|` is shown under the
  query's id with the letters read from the query (in TBLASTN its residues taken as bases and translated); BLASTX's section
  has no subject row. The rows run BLASTX and PSIBLAST with the prefetch off, TBLASTN with a batch for each query, also with
  the prefetch off (`pf1.found.b1`, `nsort_hs`), BLASTP `-sorthsps 2` with a batch for each query, and BLASTX `-sorthsps 2`
  in the default environment. On `psort_so` NCBI's BLASTX crashes in outfmt 1: LOSAT refuses it after the prolog (`.blastx.found.so.1.reject`).
- Rows `db.sortjoin.<program>.found.first.*` (`psort_h2`; `psort_ql.faa`, the records of `psort_qf.faa` in the other order):
  the first query finds `gb|JHT00001|` as itself, and only the query after it loads the two sequences of the hit. In
  blastp each query is a batch of its own, so blocks of one batch (`LOSAT_X_BPQBLOCK=1`) write the hit as the search of
  all queries does.
- Row `db.sortjoin.blastp.found.alone.1.reject` (`psort_h2`; `psort_qo.faa`): the same query alone. No query loads the two
  sequences, so LOSAT does not take them for copies of one record and refuses the report after its prolog.
- Rows `db.sortjoin.<program>.found.hr.*` (`psort_hr`; `psort_qn.faa`; the prefetch is off): as `.found.first.*`, in the
  database whose first sequence is `gb|JHT00001|`, so that NCBI's lookup of that id gives this sequence itself.
- Row `db.sortjoin.blastp.found.hs.b1.0` (`psort_hs`; `psort_ql.faa`): the three sequences of `psort_hs`, where
  `gb|JHT00001.1|` follows `gb|JHT00001|` in the hits and `gb|JHT00001.2|` is a hit of its own.
- Row `db.sortjoin.blastp.found.fl.b1.6` (`psort_fl`; `psort_ql.faa`; a batch for each query, the prefetch off):
  `gb|JHT00001.2|` is the hit before `gb|JHT00001|`, and the lookup of `gb|JHT00001|` gives `gb|JHT00001.1|`, which is no
  hit and whose title holds a byte 0xE9. Neither program reads that sequence.
- Rows `db.sortjoin.blastp.found.two.b1.0` (`psort_hr psort_h2`; `psort_qn.faa`; `-num_alignments 0`) and `.pf2.two.b1.1`
  (`psort_h2 psort_hr`; `psort_qb.faa`; `PRE_FETCH_SEQS_LIMIT=2`): the two records in each of two databases, a batch for
  each query. The loads of one query's batch alone do not show that LOSAT can write the hit, those of both do, so blocks
  of one batch hand the run to the search of all queries.
- Rows `db.sortjoin.blastp.w.b1.*` (`psort_w0 psort_w1 psort_w2`; `psort_qw.faa`, one query four times; a batch for each
  query, the prefetch off): the records of the first two databases have a second definition line `gb|JHT00001|`, the id of
  the third's. NCBI's loads of one batch change what the lookup of that id gives in the next, so the four copies of the
  query do not get the same table. Rows `db.sortjoin.blastp.w.gap.b1.*` (`psort_qx.faa`): the second query finds nothing.
  LOSAT refuses outfmt 0 here with and without blocks: NCBI shows two records in one hit that are not copies.
- Row `db.sortjoin.blastp.v.b1.6` (`psort_v0 psort_v1`; `psort_qv2.faa`, two queries, a batch for each) and
  `.y.b300.6` (`psort_y0 psort_y1`; `psort_qy.faa`; the same, `PRE_FETCH_SEQS_LIMIT=2`): a load by `gb|JHT00001|` gives a
  record of the definition lines `gb|JHT00001.1|` and `gb|JHT00001|`. NCBI shows it by the first line that matches the id.
- Row `db.sortjoin.blastp.z.pf0.1` (`psort_z0 psort_z1 psort_z2`; `psort_qz.faa`; `blastp-fast`, the prefetch off): the
  lookup of `sp|P12345.3|` gives a record whose first matching line does not have that id. NCBI's handle is empty: the
  description says `Unknown`, outfmt 1 has no row of the hit, and the other hit's row stays its own.
- Rows `db.sortjoin.blastp.e.b1.*` (`psort_e0 psort_e1`; `psort_qv2.faa`, a batch for each query) and `.c.b1.*`
  (`psort_c0 psort_c1`, PDB ids): the first query's batch loads the record of the second database, which has the id of
  the first's as its last line and another id that matches it before that. The second query's lookup of the id finds
  that record, and NCBI's handle is empty as in the row above, with the default prefetch. `psort_qk.faa` puts the
  second query in front as well: `blastp_query_blocks_fmt.rs` compares its outfmt 15 in blocks of one batch with
  NCBI's bytes in `tests/fixtures/blastp_query_blocks/` (the search of all queries refuses it).
- Row `db.sortjoin.psiblast.apart.it2.0` (`psort_3p`; `psort_q.faa`; two rounds): a hit that the first round did
  not find stands between `gb|JHT00001|` and `gb|JHT00001.1|` in the second round's hits. NCBI splits the hits into the
  two parts of the table and then joins the lines of each part by the ids, so the two are one line of the first part,
  though their records are not copies.
- Row `db.sortjoin.psiblast.found.dropped.15.reject` (`psort_hr`; `psort_q1.faa`; `-parse_deflines`): NCBI drops the query
  from its scope before it makes an outfmt 13 to 16 report, so it reads both sequences of the hit from the database.
  LOSAT refuses the two records, which are not copies.
- Row `db.sortjoin.deltablast.found.held.15.reject` (`psort_hr`; `psort_qh.faa`, two queries; `-parse_deflines`): NCBI makes
  the first query's outfmt 13 to 16 report before it drops the queries and joins the two sequences by the ids. LOSAT joins
  the hits of a report that it holds until the next query by the sequences' own records, so it refuses the two.
- Row `db.sortjoin.blastp.pdb1.sp2.0` (`-subject ids/psort_pdb1.faa`, `-parse_deflines -sorthsps 2`, the default
  environment): `pdb|1ABC|AA` is found first, but the hit has the name of `pdb|1ABC|`, whose alignment starts first in
  the query.

Two records that match, in a run that a load ends (line WPUB SORT; rows `db.sortjoin.<program>.end.*`, queries
`runend/q_ej*` of `runend/make_runend.py`): LOSAT does not refuse two such records of a query that the run never
reports, and of the query whose report ends it only those next to each other in the search's order that its written
description lines can show (with a sort, whatever the lines, since NCBI joins them before it sorts and LOSAT does not
know their line; so it refuses some that NCBI's output does not show, item WPUB-ENDJOIN). In the rows `.end.sh2.0` (the m2 pair, `-sorthits 2`, five programs) the first query's report ends the run
and a later query has the pair, which NCBI never writes: LOSAT writes NCBI's bytes, error and exit status. BLASTP and
BLASTN need no environment variable there (`t5/ppig1`, `t5/npig1` with `t5/thr_qy.faa`, `t5/thr_nqy.fna`; exit status
255); the other three end as the rows `db.runend.*` do (`ids/pdupe_at` or `ids/ndupe_at` in a list with a database
without an accession table, `PRE_FETCH_SEQS_LIMIT=0`; exit status 2). `.end.pf.0` is the same with `ids/pfound_v5`'s
pair in the search's order. In the rows `.end.one.*` one query has both, so the report that holds the pair ends the
run. NCBI writes the description table before the first alignment ends the run, so the pair shows only in the lines
of the table. LOSAT writes the pair that BLASTN's `-sorthits 2` puts next to each other (the m2 pair) in the table of
500 lines (`.end.one.0`, refused until #2271) and nothing of it without lines (`.end.one.nd0.0`). It refuses BLASTP's
pair in the search's order with two lines (`.end.one.nd2.0.reject`), and writes NCBI's report with one, which comes
before the pair (`.end.one.nd1.0`), and with `-html`, whose first line ends the run before it is written
(`.end.one.nd2.html.0`).

Sequences whose only Seq-id is `gnl|BL_ORD_ID|n` (line DBID N2a; rows `db.id.*.ord.*`): `make_ids.py` writes, from
the FASTA of `ids/make_ord_fasta.py`, `ids/pord_v5` and `ids/pord_v4` from `ids/pord.faa` (two accessions, then
`gnl|BL_ORD_ID|2`, its own number, `gnl|BL_ORD_ID|6`, the number of no sequence, and `gnl|BL_ORD_ID|1`, the
number of a sequence with an accession; each hit by its query `ids/pord_q<k>.faa`, `.fna` for BLASTX), `ids/pord_x`
from `ids/pord_x.faa`, read after `pord_v5` through the alias `ids/pord_vx.pal`, which lists it first (NCBI orders
the volumes of an alias by their base names; there `gnl|BL_ORD_ID|6` of `pord_v5` is the number of the second sequence of `pord_x`, whose
`gnl|BL_ORD_ID|1` is its own number in its volume), and `ids/nord_v5` and `ids/nord_v4` from `ids/nord.fna`
(`gnl|BL_ORD_ID|3` first, the number of no sequence, then `gnl|BL_ORD_ID|1` and an accession; queries
`ids/nord_q<k>.fna` and `.faa`, and `ids/nord_qall.fna` with the three in reverse order). NCBI looks n up
plus the first ordinal id of the volume, so its own number finds the sequence, which LOSAT reads as one without
parsed Seq-ids; another n finds no sequence or another one, which LOSAT refuses in the formats that read the
Bioseq, but another one whose header holds only its own ordinal id (the second of `pord_x` for `gnl|BL_ORD_ID|6`
through `pord_vx`): NCBI's data loader keeps it and its formatters write its names and letters, the holder that
LOSAT writes too (line RG-KB item 12i-b, rows `db.id.blastp.ord.alias.6` and `db.kb12i.blastp.pordt.*`). No record
names `gnl|BL_ORD_ID|0`: makeblastdb stores it with a string tag.

Aliases that restrict a database with parsed Seq-ids by `FIRST_OID` and `LAST_OID` (line DBID ordnum; rows
`db.id.on.*`): `make_ids.py` writes `ids/pfound_r.pal` (OIDs 1 to 9 of `ids/pfound_v5`), `ids/refuse_r.pal` (OIDs 1
to 5 of `ids/refuse_v5`) and `ids/njoined_r.nal` (`nfound_v4`, `njoined_a` and `njoined_b`, OIDs 2 and 3 only: the
pair of `ids/njoined`), and the list `ids/pfound_nsl.txt` (AAA00001.1, OID 0 of `ids/pfound_v5`, for
`-negative_seqidlist`). The rank of a searched sequence is its OID less the OIDs left out before it; LOSAT's refusals
name the OID, as `blastdbcmd -outfmt %o` prints it (with `taxfilter/tfe_nr` and `taxfilter/tfe_pr`, OIDs 1 to 3).

Seq-align ids that NCBI's formatters look up like any other (line DBID N2b; rows `db.id.*.look.*`): `make_ids.py`
writes, from the FASTA of `ids/make_look_fasta.py`, `ids/plook_v5` and `ids/plook_v4` from `ids/plook.faa` (an
accession, `bbs|123`, `nat|NA000001.1|`, `lcl|777`, `gnl|PIG|124`, `bbs|300` then `lcl|300` and `lcl|301` then
`bbs|301` (one key each), `gnl|BL_ORD_ID|n` beside an accession with n its own number on two definition lines and on
one, the number of the PIG sequence and of no sequence, `bbs|500|gb|...|`, `lcl|778` beside an accession; each hit by
its query `ids/plook_q<k>.faa`, `.fna` for BLASTX), `ids/plook_z` from `ids/plook_z.faa`, read after `plook_v5` through
the alias `ids/plook_vz.pal` (its second sequence holds `gnl|BL_ORD_ID|1`, its own number in its volume), and
`ids/nlook_v5` and `ids/nlook_v4` from `ids/nlook.fna` (queries `ids/nlook_q<k>.fna` and `.faa`, `ids/nlook_qall.fna`
and `ids/nlook_qfound.fna` for the report streams). Version 5 finds `bbs|`, `nat|` and `lcl|<integer>` by their LMDB
keys unless an earlier sequence holds the key; version 4 finds neither `bbs|` nor `nat|`; no version finds `gnl|PIG|`.
A Seq-align id that another sequence also holds (review 1 of N2b): `ids/pshare_v5` and `ids/pshare_v4` from
`ids/pshare.faa` (`lcl|555`, then `gb|FFF00030.1|` with `lcl|555` in a second definition line and nearly the same
letters, so that the query `ids/pshare_q1.faa` hits both and NCBI's scope shows the second for the first; a
`gnl|BL_ORD_ID|0`, which makeblastdb stores with a text tag, query `ids/pshare_q2.faa`), `ids/pshare_a` and
`ids/pshare_b` (`bbs|123` in each) through the alias `ids/pshare_ab.pal` (query `ids/pshare_b_q0.faa`), and
`ids/nshare_v5` from `ids/nshare.fna` (query `ids/nshare_q1.fna`). Ids that differ in case alone (review 2 of N2b):
`ids/pshare.faa` 4 `lcl|abc` and 5 with `lcl|ABC` (query `ids/pshare_q5.faa`), and `ids/pshare_c` (`pdb|1ABC|A`,
`gnl|db|abc`) and `ids/pshare_d` (`pdb|1abc|A`, `gnl|DB|ABC`) through the alias `ids/pshare_cd.pal` (queries
`ids/pshare_d_q<k>.faa`); `ids/pdup_abc.pal` reads the copies `pdup_a` and `pdup_b` and the record of another title
`pdup_c`.

Seq-ids that NCBI's scope matches weakly (line DBID N2c; rows `db.id.*.weak.*`): `make_ids.py` (`--weak-only` builds
just these) writes, from the FASTA of `ids/make_weak_fasta.py`, `ids/pweak_v5` and `ids/pweak_v4` from `ids/pweak.faa`
(`sp|P00041.1|NAMEW`, `gb|FFF00040|`, `pir|PIRW1|`, `sp||NAMEX`, `gb|FFF00041.1|`, then three pairs S, T of nearly
equal letters: `sp||NAMEY` before `sp|P00042.1|NAMEY`, `gb|FFF00043|` before `gb|FFF00043.1|`, `sp|P00044.1|NAMEZ`
before `sp||NAMEZ`) and `ids/nweak_v5` and `ids/nweak_v4` from `ids/nweak.fna` (`gb|AF000081|` before
`gb|AF000081.1|`, then `gb|AF000082|`). NCBI's scope finds an accession without a version by the same one with a
version, an id of accession and name by the name-only id, a name-only id by an id of that name and an accession, and a
pir accession-only id by the name-only id; not the other way. The queries `ids/pweak_qa<k>.faa` (`.fna` for BLASTX,
`ids/nweak_qa2.fna`) carry such an id and are read with -parse_deflines (`qa4` the direction NCBI does not match);
`ids/pweak_q<k>.faa`, `ids/pweak_q8.fna`, `ids/nweak_q1.fna` and `.faa` hit record k (the second of a pair also hits
the first) and are run with `PRE_FETCH_SEQS_LIMIT=N` in `extra_args`, an environment variable of both programs (NCBI
reads the reported sequences one by one when N is 0 or below the batch's Seq-align count and then writes the names of
the sequence it read first). LOSAT refuses both cases, the second in a batch above N (line DBID weakbatch, rows
`db.id.wkb.*` below);
in a version 5 database LOSAT does not reproduce NCBI's lookup and refuses every Seq-align id with a name and every pir or prf id
without it, in version 4 the lookup of the id decides (a name alone with no other holder is written as NCBI does:
`db.id.blastp.weak.v4.pf.alone.6`, `v4.pf.none.6`). The `ncbi` rows are the searches without the variable or at 2147483647, the
version 4 sequences with no weak holder and outfmt 8. Review 1 of N2c: `ids/pweak_r_v5` and `ids/pweak_r_v4` from `ids/pweak_r.faa`,
four pairs S, T (T's first definition line holds its own id and the second id that S's matches weakly: `gb|FFF00051.1|`
with `sp||NAME_R` for `sp|P00051.1|name_r` (another letter case), `gb|FFF00053.1|` with `prf||NAME_S` for
`tpg|FFF00052.1|NAME_S`, `gb|FFF00054.1|` with `prf||PIRW3` for `pir|PIRW3|`, `gb|FFF00055.1|` with `emb|S12347.1|` for
`pir|S12347|`; queries `ids/pweak_r_q<k>.faa` are T's letters; rows `db.id.blastp.weak.r.*` and `.v4.r.*`: NCBI writes T's names
for S at `PRE_FETCH_SEQS_LIMIT=0` in both versions, and both its own rows without the variable).

Rows `db.id.wkb.*` (line DBID weakbatch): NCBI counts a positive `PRE_FETCH_SEQS_LIMIT` against each query batch's
Seq-aligns. A batch at or below it prefetches its sequences, each by its own id, and shows each pair of the rows above as
two sequences (the `ncbi` rows, in all six programs, versions 4 and 5, outfmt 0 and 5); a batch above it reads them one by
one and shows T for S (the rejection rows). `ids/wkb_q8x2.faa` and `ids/wkb_n1x2.fna` are `pweak_q8.faa` and
`nweak_q1.fna` twice, joined by 30 `X` and 40 `N` (two HSPs a subject, so 4 Seq-aligns in a gapped search), and
`ids/wkb_q0_q4x3.faa` is `pweak_q0.faa` followed by `pweak_q4.faa` three times (with `BATCH_SIZE=1`, a batch of 1 Seq-align
that prefetches beside one of 3 that does not). The psiblast rows `db.id.wkb.ps.*` run rounds (`-num_iterations 2`):
each round that makes the next round's PSSM reads the sequences before the cut by their Seq-align ids, so
`pir|S12347|` beyond `-max_target_seqs 1` (`pweak_r_v5`) is refused where the round's prefetch is off, and two
following hits whose Seq-align ids `Match` (`gb|FFF00043.1|` and `gb|FFF00043|` of `pweak_v5`), which NCBI puts in one
row of the PSSM's multiple alignment, make that PSSM as NCBI does (`db.id.wkb.ps.join.i2.6`, NCBI's bytes since line DBID
pssmrows; weakbatch refused it). `ids/wkb_e3_v5` (`make_ids.py
--weakbatch-only`, from `ids/wkb_e3.faa`) holds `gb|FFF00043.1|`, `gb|ZZZ00001.1|` and then `gb|FFF00043|`, which the
lookup finds as the first: beyond `-max_target_seqs 2` it is in round 1's PSSM, which reads the first one's letters
for it (`db.id.wkb.ps.e3.s1.7`, NCBI's bytes since line DBID pssmread; refused before); `ids/wkb_p1_v5` makes it a weak hit above `-inclusion_ethresh` behind
`gb|WWW00001.1|`, which the PSSM does not read (`db.id.wkb.ps.p1.i2.7`, NCBI's bytes); the query is `ids/wkb_qy.faa`.

Rows `db.id.psr.*` (line DBID, pssmrows; databases `ids/psr_*` from `ids/psr_*.faa` by `make_ids.py --pssmrows-only`, all
version 5, query `ids/psr_q.faa`, a random protein of 250 letters; `ids/psr_cpa` holds three variants of the query with 62, 72 and
82 substitutions): psiblast counts the rows of the PSSM's multiple alignment by Seq-align id handles, and a
Seq-align whose id `CSeq_id::Match`es the previous one's joins that row. `psr_cp.pal` (`psr_cpa`, then `psr_cpb`, a copy
of its first record) puts two copies of one record after each other: one row, as NCBI (`db.id.psr.cp.*`, round 2 and the
ASCII PSSM); `psr_cbxp.pal` puts another subject between the copies, where NCBI writes round 1's report and crashes
(SIGSEGV, rc 139) and LOSAT refuses after the same report (`db.id.psr.cbx.i2.6.reject`, stdout frozen from NCBI).
`psr_jm` (`gb|HHH00001|`, `gb|HHH00001.1|`, a third record) holds a Match pair whose second record fills only the cells
after the first's alignment (`db.id.psr.jm.*`: round 2, the ASCII and ASN.1 PSSMs, and `-inclusion_ethresh 1e-90`, which
leaves the second out); `psr_jn` the same with `sp||NAMEH` and `sp|P00009.1|NAMEH`; `psr_jx.pal` (`psr_jx1`, `psr_jx2`) the
pair in two databases (`-num_iterations 3`); `psr_jctl` the same letters under ids that never Match (the control: another
PSSM); `psr_self` a Match pair both identical to the query, purged as self hits (the empty row). `psr_cul.pal` (`gb|ABC00001.1|`,
then `gb|abc00001.1|`) and `psr_cue.pal` (`gb|ABC00001.1|`, then `emb|ABC00001.1|`) are one handle to NCBI and one key to
LOSAT (`db.id.psr.case.i2.q6`, `db.id.psr.gbemb.i2.q6`: tables that read nothing of the subject; the default table shows the
record that NCBI finds for the second id, which LOSAT refuses: `db.id.psr.case.i2.6.reject`, `db.id.psr.gbemb.i2.6.reject`). `psr_k.pal` (`psr_ka`:
`gb|SSS00001.1|` identical to the query, `gb|AAA00001.1|`, `gb|ABC00001.1|`; `psr_kb`: `emb|ABC00001.1|`) puts that pair in
a search where neither is included in the PSSM nor shown (`db.id.psr.k.i2.6`, `-inclusion_ethresh 1e-150
-max_target_seqs 1`). `psr_gim` holds `gim|123` (a giim id) in front of
`gb|BBB00001.1|` and `gb|CCC00001.1|`: NCBI's handles never take a giim id for one with an equal id, so NCBI writes
`Unknown` for it and does not converge in 4 rounds, and LOSAT refuses (`db.id.psr.gim.i4.6.reject`).
Review 2 (`ids/psr_gz.faa`: `gb|SSS00001.1|` identical to the query, `gb|AAA00001.1|`, `gim|123`; `ids/psr_gimn.fna`: `gim|456`
and `gb|NNN00001.1|`, queries `ids/psr_qp.fna` and `ids/psr_qm.fna`): `db.id.psr.last.k2.*` is `psr_k` with
`-inclusion_ethresh 1e-135 -max_target_seqs 2` (outfmt 6 and 0, the last row of the PSSM's multiple alignment) and
`db.id.psr.gz.r2m2.6` the same search of `psr_gz`. A giim id is refused wherever a report reads its sequence:
`db.id.psr.gim.bp6q`, `bnm6q` and `tbx6q` (`qseqid`, which reads nothing of the subject; the blastn row has NCBI's
`Error pre-fetching sequence data` warning in its `.err`) are NCBI's bytes, and `db.id.psr.gim.bp6.reject`,
`bnm6.reject` and `ni.reject` (psiblast with three rounds; `sseqid`, where NCBI writes `Unknown`) are LOSAT's refusals.
psiblast's PSSM reads the letters of the subjects it includes (below `-inclusion_ethresh`), not those of every reported
subject: at `-inclusion_ethresh 1e-140` the giim id of `psr_gim` is not included, so `db.id.psr.gim.r3q.6` (three
rounds) and `db.id.psr.gim.s1q` (round 1 and its ASCII PSSM) are NCBI's bytes. `psr_jv` (`gb|HHH00001.1|`, then
`gb|HHH00001|`) and `psr_vm` (`gb|AAA00001.1|`, then `gb|AAA00001|`) hold a sequence whose Seq-align id the lookup
does not give back as that sequence; it is not included at `-inclusion_ethresh 1e-100` (`psr_jv`) and `1e-150`
(`psr_vm`), so `db.id.psr.jv.r3q.6` and `db.id.psr.vm.r3q.6` (three rounds, `qseqid`) are NCBI's bytes. At the default
threshold `psr_jv` includes it: NCBI warns `Failed to retrieve sequence gb|HHH00001|` (its lookup gives the shorter
`gb|HHH00001.1|`) and the row, joined with `gb|HHH00001.1|`'s, becomes the query's; `db.id.psr.jv.r3q.i.6` is NCBI's bytes
(pssmread writes it).

Rows `db.id.prd.*` (line DBID, pssmread; databases `ids/prd_*` from `ids/prd_*.faa` by `make_ids.py --pssmread-only`, all
version 5 but `prd_as1_4`; queries `ids/prd_q.faa`, `ids/prd_q2.faa` (two queries), `ids/prd_q3.faa` (three, the second with an
`O`) and the PSSM query `ids/prd_q.asn.gz`, NCBI's `-out_pssm` of `prd_q.faa`): psiblast's PSSM reads the letters of each
included subject by its Seq-align id, so a record whose id the lookup gives back as another sequence Y (A is
`gb|AAA00001|`, Y `gb|AAA00001.1|`, listed first) has Y's letters in its row if A's HSP range fits in Y, and otherwise NCBI
warns `Failed to retrieve sequence gb|AAA00001|` once for each such HSP and the row is the query's. `prd_av` (Y of A's
length: read; `db.id.prd.av.s1`, the ASCII PSSM, and `.r3`, three rounds), `prd_ad` (Y as `dbj|AAA00001.1|`: read, no
warning; `db.id.prd.ad.s1`), `prd_as1` (Y one letter shorter than A's HSP: one warning; `db.id.prd.as1.*`: round 1's ASCII PSSM
(`s1`), two queries over three rounds (`r3q2`; each PSSM's warning comes after its round, before the next round's), two
queries and the last round's PSSM (`s2q2`; a warning at each PSSM), three queries (`s1q3`, `r2q3`; each query's PSSM warning
comes after its report, before the next query's warnings) and an `-in_pssm` search (`ip2`; the PSSM after round 1 warns)),
`prd_as1_4` (the same in a version 4 database; `db.id.prd.as1v4.s1`), `prd_ar` (Y as `ref|AAA00001.1|`, whose ids do not
compare equal to A's: the loader keeps none and NCBI warns; `db.id.prd.ar.r3`) and `prd_t2` (A in two HSPs over a short Y:
two warnings; `db.id.prd.t2.s1`). The `.err` files are frozen (the warning counts are 0 for `av` and `ad`, 1 for `s1`,
`as1v4.s1`, `ip2` and `ar.r3`, 2 for `r3q2` and `t2.s1`, 3 for `s1q3` and `r2q3`, 4 for `s2q2`).

Review 1 of pssmread (rows `db.id.prd.*` over `ids/prd_unf.pal`, `prd_zunf.pal`, `prd_otag`, `prd_otag_4`, `prd_wk5`, `prd_ah4`
and `prd_txself`, query `ids/prd_q.faa`, all psiblast against the same single query): `unf.s1`, `unf.r3` read an unfetchable
subject (`lcl|777` before `gi|777`) whose lookup gives Y (`prd_u0y`, listed first) first, so NCBI reads Y's letters and does
not warn; `zunf.s1`, `zunf.r3` do the same where Y's kept definition line is `lcl|777` and does not hold the id, so NCBI warns
`Failed to retrieve sequence gi|777`; `otag.s1`, `otag.pf0.s1` (`PRE_FETCH_SEQS_LIMIT=0`) and `otag4.s1` (version 4) store
`gnl|BL_ORD_ID|0` with a text tag, whose lookup throws: NCBI writes `Error pre-fetching sequence data` (prefetch on) and
`Failed to retrieve sequence gnl|BL_ORD_ID|0` and exits 0. `txself.pf0` (A itself with taxid 99990 by `prd_txself.map`,
`BLASTDB=tests/seqdb/taxdb/bad_magic` and the prefetch off: NCBI's PSSM read loads the Bioseq and writes the taxonomy
database's text after the report; a refusal until review 3 of the line). `wk5.pf0` (the prefetch off, a weakly matching
sequence C that NCBI's scope has read before: NCBI reads C's letters; a `losat-rejection` row until line DBID hr-3) and the
`losat-rejection` row (rc 1, with the `pssm` files kind: no PSSM file is written) `ah4.reject` (Z holds `emb|AAA00001.1|`
on its second line and both A and Z pack to 1, so NCBI's bulk prefetch orders them by `CSeq_id_Info` heap addresses: the
PSSM reads Z's letters or warns; LOSAT's walk keeps such a tie's handle as unknown, so the read stays refused; line DBID
hr-1 f1 adds the deterministic siblings `ids/prd_aha1` (`db.id.prd.aha1`, A packed 1 before Z packed 2: A stays unresolved
in the scope and NCBI warns) and `ids/prd_ahz1` (`db.id.prd.ahz1`, Z packed 1 before A packed 2: Z registers A's handle in
`m_Ids` first and NCBI reads Z's letters, refused until line DBID hr-3); `prd2.pah` is deterministic and frozen as NCBI's
output). `ids/lru12x100`, `ids/lru9x100` and `ids/lru12x1` (query `ids/lru_q.faa`, built by `make_ids.py --lru-only`;
rows `db.hr1.bp.lru*.6t*`) test
`CBlastDbDataLoader::m_Ids`'s 1,000-entry LRU eviction: 1,202 registrations evict S's registration so T resolves to its own
record (`lru12x100`), while 902 (`lru9x100`) and 12 (`lru12x1`) stay within 1,000 and keep the hold (refused).

Review 2 of pssmread (rows `db.id.prd2.*`; databases from `ids/prd_*.faa` and `ids/prdn_*.fna` by `make_ids.py
--pssmread-only`, read through `ids/prd_xg.pal`, `prd_tw.pal`, `prd_tu.pal`, `prd_pah.pal`, `prdn_u.nal` and
`prdn_z.nal`; the taxonomy databases of `tests/seqdb/taxdb`): `txself.tax.pf0.s1`, `txself.sid.pf0.r2` and
`txself.lastoff.pf0.0` read A (taxid 99990) by the query's report one by one (`staxids`, `sseqid`, outfmt 0, the prefetch
off) before the PSSM, so the taxonomy database's text (a wrong magic number, the offset error of taxid 99990) comes with
the report's read and the PSSM's read loads nothing; `xg.s1`, `xg.r3`: A `gnl|DB|SEQA`, whose lookup gives Y
(`gnl|DB|OTHER ^A gnl|DB|SEQA`) first: NCBI's reader keeps Y's second definition line, which holds the id, so the PSSM
reads Y's letters; `tw.pf0.s1`: the lookup gives Y (`gb|AAA00002.1|gb|AAA00001.1|`, taxid 99990), whose definition line
the reader's filter does not keep for A's `gb|AAA00001.1|` (`s_SeqDB_SeqIdIn` stops at the line's first comparable id,
`gb|AAA00002.1|`): `GetBioseq` throws before its taxid lookup, so NCBI writes
`Failed to retrieve sequence` and no taxonomy text; `tu.bad.s1` and `tu.lastoff.r1`: A `lcl|777 ^A gi|777` (unfetchable by
its own ids) after Y (`gi|777|gb|YYY00001.1|`, 20 letters, taxid 99990): the prefetch reads Y and looks its taxid up, and
the PSSM warns `Failed to retrieve sequence gi|777`; `tu.bad.pf0` (the same with the prefetch off: the PSSM's read loads Y
first, so NCBI writes the text, then the warning; a refusal until review 3); `pah` (C
`gi|888|gb|CCC00001.1| ^A gi|777` also holds A's `gi|777`: NCBI warns `Failed to retrieve sequence gi|777`; a refusal that
named database sequence 2 until line DBID hr-1). BLASTN (megablast) and TBLASTX with the
minus-strand query `ids/prdn_qrc.fna` (the prefetch asks the length of a minus-strand Seq-align's subject): `bn.u.rc`,
`tx.u.rc` (A `lcl|777 ^A gi|777` after Y `gi|777|gb|YYY00001.1|`: the scope gets Y's Bioseq, no warning) and `bn.z.rc`,
`tx.z.rc` (A `gi|777` after Y `lcl|777 ^A gi|777`, whose kept line `lcl|777` does not hold the id: `Error pre-fetching
sequence data`). `ids/prd_mb.pal` (`prd_mb0ys`: Y `gb|BBB00001.1|` of 100 letters; `prd_mbab`: A `gb|AAA00001.1|`, B
`gb|BBB00001|`, C) is `tests/psiblast_pssm_read_order.rs`'s: with `-max_target_seqs 1` no report reads B, whose PSSM read
fails, and the last query's warning comes before the epilog where both streams go to one file.

Where the reports read their subjects one by one (line DBID taxrow; `ids/txr_p` and `ids/txr_n` by `make_ids.py
--taxrow-only`, a decoy `gb|DDD00001.1|` without hits, A `gb|AAA00001.1|` taxid 9606, the best hit of `ids/txr_q.faa` /
`ids/txr_q.fna`, and B `gb|BBB00001.1|` taxid 99990; `ids/txr_q2.*` end with a query without hits): with `PRE_FETCH_SEQS_LIMIT=0` NCBI's formatter loads each subject when it formats it, so the offset error of
`tests/seqdb/taxdb/offset_last_past_end` comes between A's and B's tabular rows, description lines and BLAST XML `Hit`s
where both streams go to one file; the organism report (outfmt 18) reads each subject after the `Query=` block, before the
lookups of its taxids. `tests/taxonomy_read_order.rs` compares LOSAT's merged stream with NCBI 2.17.0's
(`tests/fixtures/taxonomy_read_order`) in the six programs, with `ids/prd_txself` for a plural name's open, and
`ids/txr_s` and `ids/txr_sn` (`make_ids.py --taxrow-only`; F `gb|FFF00001.1|` taxid 99990, a fragment of the query that
`-sorthits 3` puts before A) for the order of the pairwise report's reads (line DBID taxrow2): `bad_magic`'s open comes
before F's description line, where the sorted report reads first.

Review 3 of pssmread (rows `db.id.prd3.*`; `ids/prd_np` and its version 4 copy `ids/prd_np_4` from `ids/prd_np.faa`, A and B
without `-parse_seqids` and taxid 99990 by `-taxid 99990`, and `ids/prd_tc` from `ids/prd_tc.faa`, A taxid 99990 and B taxid
150 by `prd_tc.map`, all by `make_ids.py --pssmread-only`; the prefetch off and a report that reads nothing of the subjects):
psiblast's PSSM reads a subject without parsed Seq-ids by `gnl|BL_ORD_ID|n`, whose load looks its taxid up, so where that
is the run's first lookup NCBI writes the taxonomy database's text after the query's report, before the PSSM's warnings and
the next query's. `np.bad.pf0.s1` (a wrong magic number), `np4.lastoff.pf1.q3` (three queries, the offset error of taxid
99990 after the first query's report and before the second query's O warning), `np.count.pf0.r2` (two rounds, a count larger
than the entries: after round 1's report, before round 2's composition warning) and `np.bad.pf0.stop` (`-pseudocount -1`:
the text, then NCBI's PSSM error, exit 1) are NCBI's bytes; `tc.lastoff.pf0.q2.reject` is refused: each query's PSSM
reads B, then A; the second query reads B again, whose taxid takes the same slot of NCBI's 256-slot taxonomy cache of a
volume only where NCBI's scope loads B again, so A's read again writes the offset error or not as the scope decides (it
loads them again after 40 other included subjects, not after none).

Review 4 of pssmread (rows `db.id.prd4.*`; `ids/prd_m`, `ids/prd_m2` and `ids/prd_ax` from the FASTA and maps of the same
names by `make_ids.py --pssmread-only`, `BLASTDB=tests/seqdb/taxdb/offset_last_past_end`, the prefetch off and a report that
reads nothing of the subjects): NCBI's volume cache keeps one taxid per slot (`taxid & 255`), and each lookup of taxid 99990
that finds another taxid of its slot (150) there writes the offset error again, in the order of the PSSM's reads and of the
definition lines of each load. `m.lastoff.pf0.s1` (A's lines 99990, 150, 99990: twice), `m2.lastoff.pf0.s1` (A 99990 and 150,
then B 99990: twice), `ax.lastoff.pf0.q2` and `ax.lastoff.pf0.r2` (A 99990 and X 150, which no PSSM includes: once, the second
query's or round's read of A writes nothing whether NCBI's scope loads A again or not) are NCBI's bytes;
`m2.lastoff.pf0.q2.reject` is refused: the second query reads A again, which puts 150 in the slot only where NCBI's scope
loads A again, so B's read again writes the offset error or not as the scope decides.

## The taxonomy database's prefetch messages (line DBID, item T, review 1)

Rows `db.tm.bp.fast.*`, `db.tm.bp.2vol.*` and `db.tm.*.cache*`, all with `BLASTDB=tests/seqdb/taxdb/offset_last_past_end`
(the last entry, taxid 99990, begins past the end of `taxdb.btd`):

- `tm_fast_q289.faa`: 289 copies of `qp1` of `x16_taxid_q.faa`, the first with its first letter replaced by `O` (a warning
  of its own). With `-task blastp-fast` against `x16_taxid_99990` the search makes two query blocks; the offset error
  must come before that warning, at any thread count.
- `tm_2vol.pal` (`DBLIST tm_2vol_a tm_2vol_b`): two volumes that are copies of `x16_taxid_99990` (`.phr .pin .psq`); NCBI
  writes the offset error once per volume.
- `tm_cache.faa` (`st1`, `st2`, `st3`: the same protein), `tm_cache_q.faa` (its query), and the databases built from them
  with every file makeblastdb writes (version 5):

      makeblastdb -in tm_cache.faa -dbtype prot -out tm_cache150 -title "tm cache 150" \
          -parse_seqids -taxid_map tm_cache150.map
      makeblastdb -in tm_cache.faa -dbtype prot -out tm_cache151 -title "tm cache 151" \
          -parse_seqids -taxid_map tm_cache151.map

  (run in this directory). `tm_cache150` holds the taxids 99990, 150, 99990: 150 takes the slot of 99990 (`99990 & 255`) in
  NCBI's 256-slot taxonomy cache of a volume (`CSeqDBVol::m_TaxCache`), so NCBI writes the offset error again after a fetch
  of 150, as often as its order of fetches makes it (twice for the row's query, once for the same query with a version 4
  database or an absolute `BLASTDB`). NCBI's prefetch loads the batch's subjects in the order of their Seq-id handles; the
  mapper does not pack these local ids, so the order is that of the handles' addresses, and LOSAT refuses the run (line NP
  item O4b2-3). `tm_cache151` (151 instead of 150) is the control: once.
- `tm_cache_gi.faa` and `tm_cache_gi.map` (line NP item O4b2-3): 12 copies of the protein of `tm_cache.faa` with the ids
  `gi|7`, `gi|3`, `gi|12`, `gi|1`, `gi|9`, `gi|5`, `gi|11`, `gi|2`, `gi|8`, `gi|4`, `gi|10`, `gi|6` (in this OID order) and the
  taxids 99990 and 150 (the map), built with

      makeblastdb -in tm_cache_gi.faa -dbtype prot -out tm_cache_gi -title "tm cache gi" \
          -parse_seqids -taxid_map tm_cache_gi.map

  NCBI's mapper packs gi ids, so its prefetch loads the batch's subjects in the order of their gi numbers, where the taxids
  alternate from gi 1 to gi 10: the offset error comes six times (the order of the OIDs would give it once). Rows
  `db.tm.bp.cachegi.*`.
- `tm_hd.pal` (`DBLIST tm_hd_a tm_hd_b`) and `tm_hdr.pal` (`DBLIST tm_hdr_a tm_hdr_b`), line NP item O4b2-7: two
  volumes of the protein of `tm_cache.faa` each. `tm_hd_a` holds one sequence with two definition lines,
  `gb|AAA00001.1|` (taxid 99990) and `gb|XYZ00002.1|` (150), `tm_hd_b` one with `gb|XYZ00002.1|` (562); `tm_hdr_a` holds
  `gb|XYZ00005.1|` (99990) and `gb|AAA00002.1|` (150), `tm_hdr_b` `gb|AAA00002.1|` (562) (the `.faa` and `.map` of each
  volume), built in this directory with

      for v in tm_hd_a tm_hd_b tm_hdr_a tm_hdr_b; do
          makeblastdb -in $v.faa -dbtype prot -out $v -title "${v//_/ }" -parse_seqids -taxid_map $v.map
      done

  NCBI's data loader gives the first volume's sequence for the second volume's Seq-align id, which it holds in its second
  line, and names a blob by the sequence with the id's Seq-id handle: the prefetch loads that sequence twice, by its own
  id and by the other, and `tm_hd`'s handles in that order look 99990 up again after 150 (the offset error twice), while
  `tm_hdr`'s other order gives it once. `tm_hd_q2.faa` holds the query of `tm_cache_q.faa` twice: a second batch
  (`BATCH_SIZE=1`) loads nothing again. Rows `db.tm.hd.*`.
- `tm_hdg.pal` (`DBLIST tm_hdg_a tm_hdg_b`), line NP item O4b2-7 (review 1, M2): as `tm_hd`, but the second volume's
  `gb|XYZ00002.1|` (562) is on the first line of `tm_hdg_a`'s sequence, `gi|5|gb|XYZ00002.1|` (99990), whose second line
  is `gb|CCC00003.1|` (150); built as above (`for v in tm_hdg_a tm_hdg_b`). Each Seq-align id gives that sequence's
  first line, so the Bioseq of either load holds the other's id; the prefetch still loads both blobs (it asks its scope
  only for ids resolved before it): the offset error twice. Rows `db.tm.hd.g.*`.
- `tm_hdg2.pal` (`DBLIST tm_hdg_a tm_hdg_c`), `tm_hdg2_q.faa`, line NP item O4b2-8: reuses `tm_hdg_a` (protein P1) and
  adds `tm_hdg_c` (`gb|XYZ00002.1|`, taxid 562, unrelated 130-aa protein P2), built with `makeblastdb -in tm_hdg_c.faa
  -dbtype prot -out tm_hdg_c -title "tm hdg c" -parse_seqids -taxid_map tm_hdg_c.map`. `tm_hdg2_q.faa` holds P1 then P2:
  with `BATCH_SIZE=1`, batch 1 prefetches `gi|5` and resets NCBI's scope, so batch 2's prefetch of `gb|XYZ00002.1|` loads
  fresh (the offset error twice; row `db.tm.hd.g2.bp.qe.q2b1.6`).
- `tm_cache_ngi`, `tm_cache_ngi_q1.fna`, and `tm_cache_ngi_q2.fna`, line NP item O4b2-8: nucleotide counterpart of
  `tm_cache_gi` (12 copies of the 390-bp coding sequence of P1 with the same gi numbers and taxids 99990/150, built with
  `makeblastdb -in tm_cache_ngi.fna -dbtype nucl -out tm_cache_ngi -title "tm cache ngi" -parse_seqids -taxid_map
  tm_cache_ngi.map`) and one/two query copies, for two-batch outfmt 5 (scope kept) vs outfmt 6 (scope reset) rows across
  `blastn`, `tblastn`, `tblastx`, and `blastx` (`db.tm.*.cachengi.*`, `db.tm.bx.cachegi.*`, `db.tm.bp.cachegi.q2b1.*`,
  `db.tm.psi.cachegi.*`).
- `tm_cache_gi12a` (12 proteins: 6 copies of P1 `gi|1..6` and 6 copies of P2 `gi|7..12`, alternating taxids 99990 and 150)
  and `tm_gi21` (21 copies of P1 `gi|1..21`, alternating 99990 and 150), built with `makeblastdb -dbtype prot -parse_seqids
  -taxid_map`, plus `nz_qcut.faa` and `nz_qcut.fna` (a non-hitting ASCII `>q0 none` query followed by `nz_q1` with a
  non-ASCII UTF-8 query title `>q1 a\xc3\xa9b z`), line NP item O4b2-8 (L6): 11-20 sequence two-batch rows
  (`db.tm.bp.cachegi12a.q2b1.lim0.6`, `db.tm.bp.cachegi.q2b1.lim0.*`), >20 sequence rows (`db.tm.bp.gi21.*`: outfmt 5 pins
  all 21 prefetched blobs while outfmt 6 and prefetch-off report reads are refused), and end-to-end BLAST XML stream-cut
  refusals (`db.nz.bp.c150.lim0.xmlcut.5.reject` anchored by `db.nz.bp.xmlcut.good.5`, and
  `db.nz.bx.c150.lim0.xmlcut.5.reject`).
- `tm_stop_gi`, `tm_stop_u`, `tm_stop_tie`, and `tm_stop_q2.faa`, line NP item O4b2-8 (b): `tm_stop_gi` holds 11 copies of
  P1 (`gi|5,1,3` taxid 99990, `gi|6,2,4` taxid 150, `ref|NP_000008.1|` taxid 99990, `gi|9..12` alternating 99990/150;
  `-parse_seqids`), `tm_stop_u` holds one unparsed v5 sequence of P2 (`-taxid 9606`, no `-parse_seqids`, so no accession
  table), `tm_stop_tie` adds `gi|8` (taxid 99990, same packed key 8 as `ref|NP_000008.1|`), and `tm_stop_q2.faa` holds P2
  then P1. Mixed with `tm_stop_u`, `gi|1..6` surely load before `ref|NP_000008.1|` stops with exit 2 and 3 offset errors
  (`db.tm.bp.stopgi.{6,0,16,q2b1.6}`), while `tm_stop_tie`'s tied key varies across heap layouts and is refused
  (`db.tm.bp.stopgi.tie.6.reject`).

Rows `db.tm.psi.*` and `db.tm.bp.off0.*` (line DBID, item P1): psiblast's prefetch, and `PRE_FETCH_SEQS_LIMIT`, which turns
NCBI's prefetch of a query batch off when it is 0 or below the batch's number of Seq-aligns (one per HSP; the count of
outfmt 7's `# N hits found`): its formatters then fetch the subjects each query's report shows, after the query's own
warnings (where a tabular report has a field that reads them: not `6 qseqid evalue`).

- `tm_psi.faa` and `tm_psi.map`: eight proteins `gb|PTX00001.1|` to `gb|PTX00008.1|` (written by the line's probe script,
  kept outside the repository), six of them copies of `q1` with more and more letters changed, with the taxids
  9606, 10090, 99990, 562, 7777 and none, and two of `q2` (99990, 9606). With `-max_target_seqs 1` psiblast's traceback
  hit list of `q1` still holds `PTX00003.1` (99990), whose lookup writes the offset error of `offset_last_past_end`.
- `tm_psi_q.faa` (`q1`, `q2`, `q3` with weak hits only), `tm_psi_q1.faa` (`q1`), `tm_psi_qw.faa` (`q1` with an `O`
  first, a warning of its own, then `q2` and `q1`), `tm_psi_qb.faa` (`q3`, then `q1`; `psiblast_taxdb_blocks.rs`).
- The databases (version 5, every file makeblastdb writes; `tm_psi_u.faa` is `tm_psi.faa` with the titles
  `subject PTX0000N.1`):

      makeblastdb -in tm_psi.faa -dbtype prot -parse_seqids -taxid_map tm_psi.map -blastdb_version 5 \
          -title "tm psi" -out tm_psi
      makeblastdb -in tm_psi_u.faa -dbtype prot -taxid 9606 -blastdb_version 5 -title "tm psi u" -out tm_psi_u

  `tm_psi_u`, without parsed Seq-ids, is searched in blocks of query batches (`LOSAT_X_BPQBLOCK`) by
  `tests/psiblast_taxdb_blocks.rs`.
- Review 1 of P1: a subject beyond `-max_target_seqs 1` whose Seq-align id NCBI's prefetch finds nowhere, whose lookup
  fails, or that an earlier sequence holds. `tm_psi_rq.faa` (`q1`) is the query; `tm_psi_ra.faa` (`gb|PSX00001.1|`, the
  top hit), `tm_psi_rpig.faa` (`gnl|PIG|124`), `tm_psi_rz.faa` (the top hit and `gnl|BL_ORD_ID|0` with a second
  definition line, which makeblastdb stores with a text tag), `tm_psi_rhx.faa` (`gb|PSX00011.1|`, an unrelated holder of
  `lcl|555` in a second definition line), `tm_psi_rhy.faa` (`lcl|555`, the second hit), with the aliases
  `tm_psi_pig.pal` (`DBLIST tm_psi_ra0 tm_psi_rpig`), `tm_psi_held.pal` (`DBLIST tm_psi_rhx0 tm_psi_ra0 tm_psi_rhy`: the
  holder without a taxid, the subject with 99990) and `tm_psi_held2.pal` (`DBLIST tm_psi_rhx tm_psi_ra0 tm_psi_rhy0`: the
  holder with 99990, the subject without):

      makeblastdb -in tm_psi_ra.faa -dbtype prot -parse_seqids -blastdb_version 5 -title tm_psi_ra0 -out tm_psi_ra0
      makeblastdb -in tm_psi_rpig.faa -dbtype prot -parse_seqids -taxid 99990 -blastdb_version 5 -title tm_psi_rpig \
          -out tm_psi_rpig
      makeblastdb -in tm_psi_rz.faa -dbtype prot -parse_seqids -blastdb_version 5 -title tm_psi_rz -out tm_psi_rz
      makeblastdb -in tm_psi_rhx.faa -dbtype prot -parse_seqids -blastdb_version 5 -title tm_psi_rhx0 -out tm_psi_rhx0
      makeblastdb -in tm_psi_rhy.faa -dbtype prot -parse_seqids -taxid 99990 -blastdb_version 5 -title tm_psi_rhy \
          -out tm_psi_rhy
      makeblastdb -in tm_psi_rhx.faa -dbtype prot -parse_seqids -taxid 99990 -blastdb_version 5 -title tm_psi_rhx \
          -out tm_psi_rhx
      makeblastdb -in tm_psi_rhy.faa -dbtype prot -parse_seqids -blastdb_version 5 -title tm_psi_rhy0 -out tm_psi_rhy0
- Review 2 of P1: `tm_psi_c150`, one volume without parsed Seq-ids holding the taxids 99990, 150, 99990 (`st1` to `st3` of
  `tm_cache.faa`) and 9606 (`tm_psi_ra.faa`), made from four volumes of one taxid each (`makeblastdb -taxid`, version 5,
  `cn1` to `cn4`, not kept) listed in an alias `cnx` with `makeblastdb -in cnx -input_type blastdb -dbtype prot
  -blastdb_version 5 -out tm_psi_c150 -title tm_psi_c150`; `tm_psi_qbig.faa`: 365 copies of the letters of `tm_cache_q.faa`
  (`qp0` to `qp364`, more than one block of 50,000 letters), then `q1` of `tm_psi_rq.faa`.

## Taxid filtering (DI-8a)

Rows `db.tf.*`: `-taxids`, `-taxidlist`, `-negative_taxids`, `-negative_taxidlist` and `-no_taxid_expansion` with `-db`, five
programs. `taxfilter/` holds the inputs and what `make_taxfilter.py MAKEBLASTDB TAXONOMY4BLAST_SQLITE` builds from them
(makeblastdb 2.17.0, version 5, `-parse_seqids` with a taxid map; `.pjs` and `.njs` dropped):

- `tfp.faa` and `tfp.map`: 23 Swiss-Prot globins of mammals, birds, reptiles, amphibians and fishes (the HBA_HUMAN hits of
  the DI-8 probe); the records of P69905.2, P01923.1, Q9TS35.2 and P63107.2 carry a second definition line (control-A) of a
  bird or another mammal. Database `tfp` (one volume).
- `tfn.fna` and `tfn.map`: 16 globin cDNAs of human (Ensembl GRCh38), zebrafish and fly; human HBA1 (ENST00000320868.9) carries
  a second definition line of a zebrafish transcript, zebrafish hbaa1 (ENSDART00000113098.5) one of a fly transcript.
  Database `tfn` in two volumes (`-max_file_sz 4KB`: OIDs 0-11 and 12-15) under one LMDB.
- `taxonomy4blast.sqlite3`: the 226 rows of NCBI's taxonomy file (the copy distributed with swissprot) for the taxids of both
  maps and all their ancestors, in a new file with the source's schema text. NCBI reads the table `TaxidInfo` and its index
  only, so a taxid's descendants within the databases are those of the whole file. The rows reach it by `BLASTDB=tests/db_search/taxfilter`;
  the `nosql` rows leave it out of reach (NCBI's warning, no restriction).
- `root/taxonomy4blast.sqlite3`: the same file without the rows of 7227 (fly) and 8237 (tuna). The rows `db.tf.bp.root.6` and
  `db.tf.tbn.root.6` freeze NCBI's `-taxids 131567` (the root's only child there) with it, and `tests/db_taxid_root.rs`
  checks that LOSAT's `-taxids 1` writes those bytes (taxid 1 is its own parent: NCBI's expansion of it does not end;
  DI-8 DECISIONS 10).
- `q.faa` (HBA_HUMAN) and `q.fna` (human HBA1 cDNA): the queries. `tl_crlf.txt` (40674 and 8782 with CRLF line ends, an
  empty line and blanks) and `tl_neg.txt` (9443): the taxid lists.
- `tfu_n`, `tfu_p` (rows `db.id.otx.*`, line DBID ordtax) and `tfe_n`, `tfe_p` (rows `db.id.ord.*`, line DBID ordname):
  databases without parsed Seq-ids of four records of `tfn.fna` and `tfp.faa`, taxids 7955, 9606, 7227 (protein 8237)
  and 9606 in OID order, under short titles (`tfu.fna`, `tfu.faa`) or the titles `zebrafish hbaa1 cDNA`, ` `, `  ` and
  the empty one (`tfe.fna`, `tfe.faa`), with the aliases `tfu_nr`, `tfu_pr`, `tfe_nr`, `tfe_pr` of OIDs 1 to 3
  (`make_taxfilter.py --unparsed-only MAKEBLASTDB`; its docstring says how).

The `v4` rows search `x16_taxid` and `x16_ntaxid` (version 4 databases with taxids, above).

## Seqid lists (DI-8b)

Rows `db.sa8.*`: the `ext` `use_this_seqid` of a positive list on the Seq-align formats and what it limits, on
`taxfilter/tfp`, `taxfilter/tfn` and `useseqid/`. `useseqid/` holds `p5m`, `p5mt` (protein, version 5, the records of
`p_m.fa`: a text id and a local id on one OID, a GI that is the Seq-align id, a local id first, a PRF name, PDB ids) and
`n5m` (nucleotide, `n_m.fa`), written by NCBI BLAST+ 2.17.0:
`makeblastdb -in p_m.fa -dbtype prot -out p5m -parse_seqids -blastdb_version 5 -taxid 9606 -title p5m`,
`makeblastdb -in p_m.fa -dbtype prot -out p5mt -parse_seqids -blastdb_version 5 -taxid_map p_m.map -title p5mt`,
`makeblastdb -in n_m.fa -dbtype nucl -out n5m -parse_seqids -blastdb_version 5 -taxid 562 -title n5m`;
`makeblastdb -in n_l.fa -dbtype nucl -out n5l -parse_seqids -blastdb_version 5 -taxid 562 -title n5l` (a local id and a
text id on one OID). `q.faa`, `q.fna`, `qx.fna` are the queries, `qnn.fna`, `qxx.fna` the queries with two copies apart (two
ungapped HSPs per subject), and `sl_m.txt` a seqid list.

Rows `db.sl.*`: `-seqidlist` and `-negative_seqidlist` with `-db`, five programs, on `taxfilter/tfp`, `taxfilter/tfn`
(two volumes), `ids/prot_v5`, `ids/nucl_v5` (version 5) and `ids/prot_v4`, `ids/nucl_v4` (version 4, string ISAM).
`seqidlist/` holds the lists, written by `seqidlist/make_seqidlist.py`:

- text lists in the forms NCBI's reader takes (white-space separated tokens, a leading `>` skipped, `#` to the end of the
  line a comment, CRLF lines): `sl_tfp.txt` (five Swiss-Prot ids of tfp, with and without versions, one in FASTA form, and an
  unknown id), `sl_tfp_neg.txt` (the same ids without versions: a versionless id excludes the versioned stored id),
  `sl_tfn.txt` (four local ids across tfn's two volumes), `sl_prot.txt` and `sl_nucl.txt` (every Seq-id form of
  `ids/prot_v5` and `ids/nucl_v5`: tpg, RefSeq and Swiss-Prot without versions, a pdb chain, local ids, a general id as
  `db:tag`, a versionless accession of an OID of several definition lines, a gi that NCBI drops), `sl_gi.txt` (gi ids only:
  NCBI's `Empty seqid list` warning on a version 5 database; as a positive list no restriction where one volume is reached
  through a path of alias files without a range that cuts it, else no OID: rows `db.gisl.*`; as a negative one no
  restriction; on a version 4 database no OID as a positive list),
  `sl_comment.txt` (no id: no list), `sl_none.txt` (ids no database has: NCBI searches an empty database, LOSAT refuses),
  `sl_empty.txt` (0 bytes: NCBI's `Failed to map seqidlist file ` error);
- binary lists in the format of `blastdb_aliastool -seqid_file_out` (NUL, file size, count, title, date, database length
  and, when it is not 0, the database's date and volume names, then the ids with a one-byte length): `sl_tfp.bsl` and
  `sl_nucl.bsl` (the processed ids of the text lists: no warning), `sl_tfp_badlen.bsl` (a database length that is not
  tfp's: NCBI's `Seqidlist file db info does not match input db` warning, the list is used).

The negative lists on `ids/prot_v5`, `ids/prot_v4`, `ids/nucl_v5` and `ids/nucl_v4` (rows `db.sl.bp.nforms.6`,
`db.sl.bp.v4neg.6`, `db.sl.bp.v4gi.6`, `db.sl.bn.nforms.6`, `db.sl.bn.v4neg.6`) are `losat-rejection` rows: those databases
hold sequences whose every definition line has only a gi or a ti, and a negative seqid list leaves such a sequence without a
line (`CSeqDBNegativeList::FindId` matches no gi or ti): NCBI searches it and drops its hits from the report without notice,
LOSAT refuses when the sequence is to be reported (`the seqid list keeps sequence N of the volume but none of its definition
lines`, DI-8b DECISIONS 17). A positive list that selects such a sequence is refused before the search.

`ids/noacc_v5` (three proteins of `ids/ids_q.faa`, `makeblastdb -dbtype prot -blastdb_version 5` without `-parse_seqids`,
NCBI 2.17.0) has no accession table: a seqid list on it is NCBI's `BLAST Database error: DB contains no accession info.`
(row `db.sl.bp.noacc.6`, rc 2).

A list file that is not on the search path (NCBI: `Error: NCBI C++ Exception: ... To be memory mapped the file must
exist: ''`, exit 255, with the path of NCBI's build tree) is checked by `src/cli_v2_tests.rs`, not by a row.

Rows `db.gisl.*` (line DBID, item gisl): `-seqidlist seqidlist/sl_gi.txt` (a positive list) on version 5 databases of one
and of two volumes, and on the alias files of `aliaskeys/` over one volume. NCBI's `x_ApplyUserGiList` clears every OID of
the list that lost every id, and the search finds an empty database (each query's `Filtering resulted in an empty
database.`), unless its OID bit set is the special all-set one, which a copy of one volume's special set makes (the `-db`
names reach one volume, and at least one path of alias files to it crosses no range that cuts it): the clearing writes into
a stale array, and the whole database is searched. So `taxfilter/tfp`, `taxfilter/tfn.00` (one volume of `tfn`),
`aliaskeys/p_r123` (the range of the whole volume), `p_twice`, `p_dupvol`, `p_chain` (an alias of `p_dupvol`), `p_above`
(the whole range above `p_dupvol`), `p_cover` and `p_coverr` (`p_r123` and `p_range` in both orders), `p_arrcov` (`p_union`,
a bit array, then `p_r123`) are searched whole; `taxfilter/tfn` (two volumes), the two databases `taxfilter/tfp
ids/prot_v5`, `aliaskeys/p_range`, `p_union`, `p_halves` (`p_lo` and `p_hi`, ranges 1-11 and 12-23 whose union is the
volume), `p_abovecut` (a range that cuts the volume above `p_dupvol`) and `n_vol1` are searched empty. The negative list on
`taxfilter/tfn` excludes nothing. `sl_gifull.txt` (`gi|1111|ref|NP_1.1|`) adds NCBI's two warnings `Ignoring extra parts
(synonyms?) in FASTA-style ID`.

Rows `db.ordsl.*` (line DBID, item ordsl): seqid lists that name `gnl|BL_ORD_ID|n` (`multidb/sl_ord*.txt`,
`sl_ord1.bsl`, `sl_pxm*.txt`, `sl_nxm7.txt`) where a line with such an id lies in a volume whose first OID is not 0: a
later database of the list (`taxfilter/tfu_p` behind `multidb/pa`, 12 sequences; `tfu_n` behind `multidb/na`, 8;
`multidb/pxm` and `nxm` likewise) or the second volume of `multidb/ov_p` and `ov_n`. The accession tables of
`makeblastdb -input_type blastdb` (`tfu_*`, `ov_*`) and of `-parse_seqids` FASTA ids (`pxm`, `nxm`) hold the stored
number, which the lookup reads, while NCBI's filtered header read tests the line as `gnl|BL_ORD_ID|<stored number plus the
volume's first OID>` (`CSeqDBVol::x_GetHdrAsn1` with `adjust_oids`). So a positive list can select a sequence whose every
line it then removes, and a negative list can remove a line of a sequence it did not exclude; NCBI leaves such a sequence's
hits out of the report without notice (a positive list's at the Seq-aligns, line DBID item lineless; a negative list's at
the fetches of the traceback, the redo and the ungapped re-evaluation, item lineless2), and so does LOSAT (`bp.list.6` on
`pa tfu_p`, `bp.listb.6` with the binary list, `bp.listneg.6` and `bn.listneg.6` negative, `bp.vol.6` the second volume of
`ov_p`, one row in each other program; LOSAT refused them before). Where a sequence keeps another line, the
test decides which lines NCBI writes (`bp.two.*`, `bn.two.*`: OID 12 of `pa pxm` and OID 8 of `na nxm` hold
`ref|NP_900003.1|` / `ref|NM_900003.1|` and `gnl|BL_ORD_ID|7`, read as 19 / 15; positive and negative lists of 7 and of
the sum, outfmt 6 with `sallseqid salltitles` and 16). `bp.tag.6` and `bp.tagq.6`: the line `gnl|BL_ORD_ID|0` of OID 13 of
`pa pxm`, which makeblastdb stores with the string tag "0", selected by `NP_900005.1`; NCBI reads the header only for a
sequence it reports and then throws (`GetId`, exit 255): a query that misses it (`-evalue 1e-5`) is NCBI's run, one that
hits it (`multidb/xq.faa`) LOSAT's refusal. The other `ncbi` rows: a list whose number no key holds (`bp.none.6`, an
empty database), and a sequence of the first volume, which keeps its line (`bp.vol0.0`, `bn.vol0.6`, `tx.vol0.6`).

`ll2/`: rows `db.ll2.*` (line DBID, item lineless2). `ll2/make_ll2.py` (its docstring has the usage and the records)
writes `ll2/prot_v4`, `prot_v5`, `nucl_v4` and `nucl_v5` with `makeblastdb -parse_seqids`: 14 subjects made from one query
with 0, 2, 4, ... substitutions (distinct ranks, one equal pair), of which the only line of r0 (the query itself), r2a
(the first of the pair) and r6 has a gi (version 4) or a ti (version 5). A `-negative_seqidlist` (`ll2/neg.txt`: r12's
accession, which the OID mask removes, and an id no database holds) keeps those three sequences and removes their lines;
NCBI's fetches with `check_oid_exclusion` exclude them, so they count in the statistics and take no place in the final
hit lists (`.m1.`: r1 is the best row; `db.ll2.tx.m10.6`, `db.ll2.bn.ug.m10.6` and `db.ll2.bn.ug.m1.6`: an ungapped
search of a nucleotide database never holds them in its preliminary hit list), except a protein subject of an ungapped
search (`db.ll2.bx.ug.*`), which takes its place before the cut and leaves at the Seq-aligns. `ll2/neggi.txt` (a gi) is a non-empty id set on version 4 and an empty list on version 5. `ll2/prot_v4bad` and
`nucl_v4bad` (`make_ll2.py --damaged-only`) damage the header of OID 8 (r7, which keeps its line): under `neg.txt`
NCBI's fetch reads it although r7 is not reported at `-max_target_seqs 3`, and the search fails (exit 255 in the
traceback, 3 in the ungapped re-evaluation); LOSAT refuses (the `losat-rejection` rows `db.ll2.*.bad.6`).
Queries: `ll2/q.faa`, `q.fna` (the query and its codons), `q2.faa`, `q2.fna` (the same and its first part).

`x4b/`: rows `db.x4b.dbfail.*`, `db.x4b.excl.*`, `db.x4b.cut0.db.*`, `db.x4b.sp.db.*`, `db.x4b.sp.two.db.*` and
`db.x4b.pssm.none.db.*` (line RG, item X4b-1 fix rounds 1 and 2: tblastn `-use_sw_tback`). `x4b/make_x4b.py` (its
docstring has the usage and the records) writes with NCBI BLAST+ 2.17.0 makeblastdb (version 5) `x4b/fail`
(`-parse_seqids`: X4's sok1 in frame +1 and sfail in frame -1, on which tks_W's Smith-Waterman redo fails), `x4b/excl`
(the same and, at OID 2, a weaker copy of sfail's first half whose only line has a ti) and `x4b/polycg`
(`tests/fasta/x4b/polycg.fna`, no hit for a PSSM). `x4b/neg.txt` lists an id that no database holds: as a
`-negative_seqidlist` it keeps OID 2 of `excl` without a line, so NCBI's redo excludes that subject at its fetch and
sets the batch's status back to 0 (`blast_kappa.c:3560-3575`), which clears the failure of the match on sfail before it
(exit 0 where `fail` ends with `Traceback failed`).

`x4excl/`: rows `db.x4excl.*` (line RG item X4-excl, BLASTP `-use_sw_tback`). `x4excl/make_x4excl.py` (its docstring has
the usage and the records) writes the version 5 databases `x4excl/fwd` (sexact, sfail, sok1 and sx_frag, whose only line
has a ti) and `x4excl/rev` (sx_strong, ti only, then sfail) with `makeblastdb -parse_seqids` from
`tests/fasta/rps/tks_w.faa` and `tests/fasta/x4/sw_subjects.faa`, and the lists `neg.txt` (an id no database holds) and
`neg_exact.txt` (also sexact's accession, which the OID mask removes). The negative list keeps the ti-only subjects
without a line, and NCBI's fetch of the Smith-Waterman redo excludes them after the early termination test of their
match, which sets the redo's status back to 0: a failed match before such a match does not fail the batch. On version 4
the list masks a gi-only sequence, which is then never searched, hence version 5 (as `ll2/prot_v5`).

`pssw/`: rows `db.sw.fail.inpssm.*`, `db.sw.excl.*`, `db.sw.rej.endless.inpssm.*`, `db.sw.rej.crash.pswk.*` and
`db.sw.scores.*` (line PS-SW, PSIBLAST `-use_sw_tback`). `pssw/make_pssw.py` (its docstring has the usage and the
records) writes the version 5 databases `pssw/psw` (sx_frag, whose only line has a ti, then sfail) and `pssw/pswk`
(sexact, sx_frag, then sfail) with `makeblastdb -parse_seqids`, the subjects `tests/fasta/pssw/sfail.faa` (a failing
Smith-Waterman redo) and `tests/fasta/pssw/smm.faa` (tks_M twice, a redo that NCBI never ends), and the scores-only PSSM
`tests/fixtures/pssm/ps_sw_tk_scores.asn.gz`. Searched with `x4excl/neg.txt`, the negative list keeps sx_frag without a
line, and NCBI's fetch of the redo excludes it, which sets the redo's status back to 0. The redo takes the matches in OID
order at `-comp_based_stats 0` and in e-value order at 1 to 3, so the excluded subject's mark comes before sfail's
failing match in the one and after it in the other: the same search fails, crashes NCBI or ends with exit 0 by the mode.
With `--fix2-only` (fix round 2) it writes the version 5 databases `pssw/pfu8` (rows `db.sw.utf8.*`: OID 0 a weak match
with a UTF8String title, then ten copies of the query hd0 of `t5/hd_q0.faa`), `pssw/pfu2t` (rows `db.sw.rej.hdr2.*`: the
weak match with its title's tag an OctetString, then hd0 with an INTEGER tag) and `pssw/pende` (rows
`db.sw.rej.endless.hdr.*` and `db.sw.rej.hdr.endless.*`: smm, then the tk PSSM's query, whose match comes first by
e-value, with an OctetString tag), the PSSM of hd_q0
`tests/fixtures/pssm/ps_sw_hd0.asn.gz` and the subjects `tests/fasta/pssw/sflip.faa` (rows `db.sw.flip.*` and
`db.sw.rej.crash.r2.*`: sfail, then tks_W with two letters changed, whose match round 2 redoes before sfail's). Under a
negative list NCBI's redo reads the header of each subject it fetches: in OID order at `-comp_based_stats 0` and in
e-value order at 1 to 3, so the mode decides which header NCBI reads first, or whether it reaches one after a redo that
never ends. With `--review2-only` (review of fix round 2) it writes `pssw/pende6` (row
`db.sw.rej.hdr.endless.rank.inpssm.c0`): five subjects without a match (fifty W, E, C, S and T: no word of theirs reaches
the word threshold against the tk PSSM), then stk with the OctetString tag and smm. LOSAT ranks stk and smm 0 and 1
among the subjects with a match, not 5 and 6: at `-comp_based_stats 0` NCBI ends at OID 5's header before smm's redo,
and LOSAT gives that refusal only where it maps smm's rank back to its OID before it compares the two.

## Alias files with OIDLIST (line RG, series D, D1b-1)

`oidlist/` (`make_oidlist.py`): alias files with `OIDLIST` over taxfilter's `tfp` (23 proteins) and `tfn` (two volumes of
12 and 4 nucleotides), and their OID list files (the big-endian index of the last OID, then one bit per OID, the most
significant bit first, set for a kept OID): `k.msk` keeps 12 OIDs of `tfp`, `n.msk` six OIDs of each volume of `tfn`
(read relative to each volume), `h1.msk` and `h2.msk` the bits past the header's last OID and past the file's end,
`wrap.msk` the last OID 0xFFFFFFFF (no OID), `hdr.msk` the header alone and `empty.msk` no byte. `p_k`, `p_kn` (with
`NSEQ`), `p_kr` (with `FIRST_OID` and `LAST_OID`), `p_ku` (`p_k` and `aliaskeys/p_range` over one volume) and `n_n` make
NCBI's constructor scan the kept OIDs; `p_knl`, `n_nnl` (with `NSEQ` and `LENGTH`) and `p_kpn` (`NSEQ` above `p_knl`)
do not. `p_miss`, `p_missl`, `n_miss` and `n_missl` name the absolute path of a file that does not exist (NCBI's error
prints it, the same on every machine), with and without `NSEQ` and `LENGTH`, and `p_dir` the directory `/`. The rows are
`db.ol.*` (every search program; `rps/olrps.pal` and `olwrps.pal` over `rps_mini` with `olall.msk`, `olno2.msk` or
`olonly2.msk` as `rps_mini.msk`); `segmasker` and `dustmasker` read them in their rows `db_oidlist_*`.

`x4b2/`: rows `db.x4b2.fail.w.db.*`, `db.x4b2.dbsize1.w.db.*`, `db.x4b2.rej.crash.db.*`, `db.x4b2.ctx.*.db.*`,
`db.x4b2.rej.ungapped.ac.b1.db.*`, `db.x4b2.excl.*` and `db.x4b2.past.excl.nolist.*` (line RG, item X4b-2: blastx
`-use_sw_tback`).
`x4b2/make_x4b2.py` (its docstring has the usage and the records) writes the queries `tests/fasta/x4b2/*.fna` (X4's
crafted proteins back-translated with one codon per letter, and cuts of `bslice_q.fna`; the `*_pad.fna` files are
query files whose batches are followed by queries without a hit, NCBI's runs of which are the expectations of the rows
`db.x4b2.past.*` and `db.x4b2.bh.false.6`, approved exception 23 of PD-LOSAT-NCBI-DEFECTS; `bh3_pad.fna` pads dev's
`tests/fasta/outfmt0/bh3_q.fna`), the subjects
`tests/fasta/x4b2/ok_fail.faa`, and with NCBI BLAST+ 2.17.0 makeblastdb (version 5, `-parse_seqids`) the protein
databases `x4b2/fail` (sok1 and sfail, on which tks_W's Smith-Waterman redo fails) and `x4b2/excl` (the same and, at
OID 2, a weaker copy of sfail's first half whose only line has a ti). `x4b2/neg.txt` lists an id that no database
holds: as a `-negative_seqidlist` it keeps OID 2 of `excl` without a line, so NCBI's redo excludes that subject at its
fetch and sets the batch's status back to 0, which clears the failure of the match on sfail before it. The databases
carry their creation date: the committed files, not a new run of the script, are the inputs of the frozen outputs.

## Alias files with OID_MASK_TYPE (line RG, series D, D1b-2)

`oidmask/` (`make_oidmask.sh`): `om.faa`, eight proteins whose definition lines carry predicted RefSeq ids (`XP_`) alone,
with a GenBank id, beside a normal RefSeq line (record 4, two lines) or none, and `omn.fna`, their back-translation with
the nucleotide ids (`XM_`, `XR_`, `NM_`, `NR_`). `omp` and `omp4` (versions 5 and 4) and `omn` (two volumes of four) are
`makeblastdb -parse_seqids -oid_masks 1` databases, `ompx`, `omp4x` and `omnx` the `blastdb_aliastool -oid_masks 1` aliases
over them (`OIDLIST` of the `.pxm`/`.nxm` mask and `OID_MASK_TYPE 1`). `tall.pal` and `ntall.nal` keep every OID
(`ones.msk`, `onesn.msk`) with the type 1, so that OIDs 1, 2 and 5 are left without a line; `t0` to `tfirst` write the
key's other values (0, 2, 3, 4294967295, +1, abc, 4294967296, -1, empty, the key alone, the key without `OIDLIST`, a bad
`FIRST_OID` before it, no `NSEQ` and `LENGTH`), `j1`, `j2`, `ompy` and `j5` its nesting (a range, a parent list without
the key, two siblings over one volume). `neg.txt` and `pos.txt` are the seqid lists of rows `db.om.bp.tall.neg.6` and
`.pos.6`. `rps/xp101.{phr,pin,pdb,pos}.gz` are the files of `rps_mini` built with profile 101 under the Seq-id
`ref|XP_000101.1|` (`rps/build.sh`; its other files are the same as `rps_mini`'s), searched through `rps/omrps.pal` and
`omwrps.pal` (`OID_MASK_TYPE 1`, the second with `NSEQ` and `LENGTH`) with `olall.msk` as `rps_mini.msk`.
`rps/xp3v01.{phr,pin,pdb,pos}.gz` are the files of volume `rps_mini3v.01` built with profile 102 under
`ref|XP_000102.1|`, searched through `rps/om3vrps.pal` (`DBLIST rps_mini3v`, `OIDLIST` of `olall.msk` as
`rps_mini3v.msk`, `OID_MASK_TYPE 1`): NCBI searches the three volumes bare, so the profile reaches the reports
(`db.om.rps.rej.x3v`, `db.om.rtbn.rej.x3v`) unless it is past the cut (`oidmask/qrps8.faa`, eight queries of
`tests/fasta/rps/q40.faa` whose first subject is another profile, rows `db.om.rps.x3vc.*` with `-max_target_seqs 1`).
`rps/tx3v{00,01,02}.{phr,pin,pot,ptf}.gz` are the files of the volumes `rps_mini3v.00` to `.02` made as `rps/build.sh` makes
them, with `makeprofiledb -taxid` 9606, 10090 and 562 (the other files are `rps_mini3v`'s; probe
`PS/scripts/impl15b2_rps18_probe.sh` of line PS): row `db.ps15b2.rps.tax3v.18`, the organism report of the merged
volumes at `-max_target_seqs 1` with the taxonomy database `tests/seqdb/taxdb/good`.
`omb` (`make_oidmask.sh`) holds the byte 0x80 in the titles of two predicted lines, patched into its `.phr` after a
build with `#` there, behind `ombx.pal` (`OID_MASK_TYPE 1`): row `db.om.bp.rej.omb.6` and A271. `ompart.pal` (`nol.msk`:
OIDs 0, 3, 4, 6 and 7, each left with a line under the type) is the input of makeblastdb case `B_al_om`; `ompartn.nal`
(`noln.msk`: local OIDs 0 and 3 of each volume of `omn`, global 0, 3, 4 and 7), its nucleotide twin, that of `B_al_omn`;
`t0.pal`, `t2.pal`, `j2.pal` and `j5.pal` are copied in cases `B_al_t0`, `B_al_t2`, `B_al_j2` and `B_al_j5`. The rows are
`db.om.*` (every search program); `segmasker`, `dustmasker`, `windowmasker`, `makembindex` and `blastdbcmd` read the
databases in their rows `db_oidmask_*`, `oidmask_*` and A242 on.

## Alias files with GILIST, TILIST, SEQIDLIST and TAXIDLIST (line RG, series D, D1c-1 and D1c-2)

`idlist/` (`make_idlist.py`, whose docstring lists the sources and databases): `g` (version 5, 14 proteins, some with two
or three definition lines), `g4` (version 4), `gm` (two volumes), `gu` (no parsed Seq-ids, no ISAM), `gt` (`g4` with a TI
ISAM written by the script; makeblastdb writes none), `n` and `n4` (nucleotides), and the GI, TI, seqid and taxid list
files and alias files over them: the list alone, under `NSEQ` and `LENGTH` (read at the search's first use instead of
the constructor's scan), ANDed with a range or an `OIDLIST`, nested, two alias files over one volume, beside the bare
volume (sequences left with no line), over one or both volumes of `gm`, and the list files' forms and errors (binary,
no last separator, a GI past 2^32, a taxid past 2^31-1, `#`, empty, a bad count, missing at the absolute path
`/losat-idlist-fixture-missing/none.txt`, two files in one value), and databases whose headers were rewritten with
definition lines without a Seq-id (`ln`, `lnn`, `lm`, `x1`, `xw`, `pn`). D1c-2 adds version 5 `SEQIDLIST` (text and binary
`.bsl`, versioned and unversioned ids, unparseable FASTA fallback, empty and 0-count lists, missing eager and lazy
lists, combined with `GILIST`, `TAXIDLIST`, and user `-seqidlist`/`-negative_seqidlist`/`-taxids`/`-negative_taxids`)
and version 5 `TAXIDLIST` (text, past `i32::MAX`, unknown, empty, non-numeric, missing eager and lazy, combined with
ranges, `OIDLIST`, nested/sibling/bare aliases, multi-volume `gm`, `ln`, `lx`, and user search lists). The rows are
`db.il.*` (every search program; `rps/ilmiss.pal`, `ilmissw.pal`, `ilv5sqm.pal`, `ilv5sqmw.pal`, `ilv5txm.pal`,
`ilv5txmw.pal`, `ilv5sq.pal`, `ilv5sqw2.pal`, `ilv5txw.pal` over `rps_mini` and `rpstax`) and blastdbcmd's cases
A272-A366 and A447 on (`tests/blastdbcmd_alias_keys.rs`). `u_np101.txt`, `u_p10102.txt`, `u_np103.txt`, `u_np103v.txt`,
`u_np103_1.txt`, `u_np103_2.txt`, `u_np103_amb.txt` and `u_1abc.txt` are the searches' own `-seqidlist` files beside the
alias files' lists (`g_sqamb0`/`g_sqamb1`/`g_sqamb2` hold `NP_000103`, `NP_000103.1` and `NP_000103.2` in three orders
for the rule-3 strict-weak-ordering refusal rows; `g_squns` holds `NP_000118.1` and `NP_000103.1` unsorted without an
equivalent pair). `pw` and `nw` (version 4, line DBID pfoff-7) hold general ids whose lookups throw on the id itself
(`gnl|PIG|abc`, `gnl|ti|xyz`, `gnl|BL_ORD_ID|zz`), for the rows `db.pfo.<program>.thr.*` with the queries `pwq.faa` and
`pwq.fna`.

## Ungapped nucleotide databases (line NP, O4a-1)

`ungapped_abr` (the 33 genes of `LOSAT/tests/fixtures/blastn_regression/inputs/culling_abricate_genes.fa`, as `ungapped_abr.fna`) is built like
the mlst databases (parsed Seq-ids and a hash index), `ungapped_ambrun` (the subject `ambrun_s.fa`, a stretch with 30 `N` and one `R` inside a match)
without, `ungapped_re` (the six subjects of `re_s.fa`: N every other base, a run of N, IUPAC codes, a minus-strand copy) without; rows
`db.blastn.ungapped*` (`blastn -ungapped`). Run from `LOSAT/`:

    makeblastdb -in tests/db_search/ungapped_abr.fna -dbtype nucl -out tests/db_search/ungapped_abr \
        -parse_seqids -hash_index -title PubMLST -blastdb_version 4
    makeblastdb -in tests/db_search/ungapped_ambrun.fna -dbtype nucl -out tests/db_search/ungapped_ambrun \
        -title "ambiguity run" -blastdb_version 4
    makeblastdb -in tests/db_search/ungapped_re.fna -dbtype nucl -out tests/db_search/ungapped_re \
        -title "ungapped re-evaluation" -blastdb_version 4
    rm tests/db_search/ungapped_abr.njs tests/db_search/ungapped_ambrun.njs tests/db_search/ungapped_re.njs

`mejo` is `LOSAT/tests/fasta/MejoMJNV.fasta` (one sequence, 401,182 bases) as pyani ANIb builds its databases
(`makeblastdb -dbtype nucl -in FILE -title STEM -out OUT`, no parsed Seq-ids; version 4 for the repository), the
subject of rows `db.xdrop.*` (DI-6: the X-drops, `-window_size`, `-off_diagonal_range` and `-no_greedy`) and of some of
rows `db.minraw.*` (DI-6b: `-min_raw_gapped_score`; the queries
`tests/fasta/outfmt0/anib_frags*.fna` are 1020-nt fragments of `MelaMJNV.fasta`, pyani's fragment size). Run from `LOSAT/`:

    losat makeblastdb -dbtype nucl -in tests/fasta/MejoMJNV.fasta -title MejoMJNV -out tests/db_search/mejo -blastdb_version 4
    rm tests/db_search/mejo.njs

The rows `db.blastn.ungapped.{mb,bn}.{8,9,11,12}` (O4b) are NCBI's Dense-diag Seq-aligns of the same search; the rows `db.blastn.ungapped.mb.17` and `db.blastn.ungapped.bn.17b` (O4a-2) are its SAM (outfmt 17: one record per subject, its HSPs joined).

## Several databases in -db (DI-8f)

Rows `db.mdb.*`: `-db "a b"` searches the databases `a` and `b` as one virtual database, as NCBI's `CSeqDB` does (the `db` cell
of a row is one argument, so a cell with spaces is a list of names). `multidb/` holds the databases and what
`make_multidb.py MAKEBLASTDB` builds them from (makeblastdb 2.17.0; the records and taxids are those of `taxfilter/tfp.faa`,
`tfp.map`, `tfn.fna` and `tfn.map`, definition lines kept; `.pjs` and `.njs` dropped; the whole directory is about 0.8 MB):

- `pa` / `pb`: version 5 protein, `-parse_seqids`, taxid map; records 1-12 of `tfp.faa`, and records 13-23 plus `Q00001.1`, an
  exact copy of record 2's sequence (taxid 9606), so that two databases hold an identical sequence. `p4a` / `p4b`: the same
  records as version 4 without `-parse_seqids`.
- `na` / `nb`: version 5 nucleotide, `-parse_seqids`, taxid map; records 1-8 of `tfn.fna`, and records 9-16 plus
  `ENSTTEST0001.1`, a copy of record 1's sequence (taxid 9606). `n4a` / `n4b`: version 4 without `-parse_seqids`; `nnp`:
  the records of `nb` as version 5 without `-parse_seqids`.
- `d1/g` and `d2/g`: the records of `na` and `nb` under one base name in two directories. `et`: the records of `na` with an
  empty title. `al.nal`: an alias file (`TITLE multidb alias of na`, `DBLIST na`). `mix_u.nal` (line DBID mixdb, written by hand): an
  alias file of `na nnp` whose `FIRST_OID 9`, `LAST_OID 17` keep the sequences of `nnp` (without the accession table) alone. `sl.txt`: a seqid list of the first
  accession of `na`, `nb`, `pa` and `pb`.
- `ov_p` / `ov_n` (line DBID ordsl; `make_multidb.py --ordsl-only MAKEBLASTDB` builds only these): `-input_type blastdb` of
  `../taxfilter/tfu_p` and `tfu_n` in two volumes of two records each (`-max_file_sz` 400 and 500 bytes) under one LMDB file;
  `sl_ord0.txt`, `sl_ord1.txt`, `sl_ord2.txt`, `sl_ord9.txt`, `sl_ord13.txt`: the list `gnl|BL_ORD_ID|n`, and `sl_ord1.bsl`
  its binary form (rows `db.ordsl.*`).
- `pxm` / `nxm` (line DBID ordsl): version 5 `-parse_seqids` of two records: record 13 of `tfp.faa` (record 9 of `tfn.fna`)
  under the lines `ref|NP_900003.1|` (`NM_`) and `gnl|BL_ORD_ID|7`, and a random sequence under
  `ref|NP_900005.1|gnl|BL_ORD_ID|0` (stored with the string tag "0"); `xq.faa`, that random protein; the lists
  `sl_pxm7.txt`, `sl_pxm19.txt`, `sl_nxm7.txt`, `sl_ord7.txt`, `sl_ord15.txt`, `sl_ord19.txt`, `sl_np5.txt`.
- `xpP` / `vpP` (line DBID hlb; rows `db.hlb.{bp,ps}.o2.*`, built by hand before the script's mode below, `.pjs` kept): version 5
  `-parse_seqids` of `xpP.fa` (`gi|5201|ref|NP_100001.1|`, the letters of `pq_1.faa`'s qp1, default title) and `vpP.fa`
  (`ref|NP_100001|`, `-title vpP`): one accession, so that in a list of both the reports of some query batches write one's
  record for the other (`pq_12.faa`, `pq_21.faa`, prefetch off). `xpT` / `vpT` (line DBID hlb 2c-tax; rows
  `db.hlb.*.o2t.*`; `make_multidb.py --hlbtax-only MAKEBLASTDB` builds only these): the same records (`xpT.fa`, `vpT.fa`)
  with `-taxid 10090` and `-taxid 9606`, so that a batch holder's taxonomy names (with `BLASTDB=tests/seqdb/taxdb/good`)
  differ from the subject's own.
- `xnN` / `vnN`, `s140nN` / `bnP` / `bnU` (line DBID hlb 2e; rows `db.hlb.tn.*`; `make_tblastn_hlb.py MAKEBLASTDB` builds
  them): nucleotide back-translations of the protein sets `xpP`, `vpP`, `pP` and `pU`, for TBLASTN: two records of one
  accession in two databases (`"xnN vnN"`), and one Seq-id in two volumes (`"s140nN bnP bnU"`). `"xnN vnN"` (BLASTN,
  TBLASTX) and `"xpP vpP"` (BLASTX), with the letters of `xnN.fa` and `vnN.fa` as queries, are also the cells
  `scope.split.*` of `tests/multi_format_diff.py` and the calls of `src/api/local_blast_tests/several_formats.rs`.

The ncbi rows search `taxfilter/q.fna` (BLASTN, BLASTX, TBLASTX) or `taxfilter/q.faa` (BLASTP, TBLASTN, PSIBLAST) and cover:
two names in outfmt 0, 5, 6, 7, 8, 11, 15 and 16 (`bn`), the other order (`bn.rev`), a name twice (`dup`), Galaxy's call with
each name in double quotes (`galaxy`), extra spaces around the names (`space`), an alias file (`alias`), one base name in two
directories (`samename`), two version 4 databases (`v4`, `bp.v4`), a version 4 and a version 5 database (`v4v5`: NCBI exits 2,
`DB list contains both Version 4 and Version 5 dbs`), an empty title (`title`), `-taxids` and `-seqidlist` over both names
(`tx`, `sl`), the five other programs (`bp`, `bx`, `tbn`, `tbx`; `ps` searches the version 4 pair, because LOSAT's PSIBLAST
refuses databases with parsed Seq-ids). The three `losat-rejection` rows are LOSAT's refusals of a version 5 pair with and
without the accession table (`bn.mixed.6`: NCBI stops at the first hit of a parsed sequence), of an alias that lists the
volume of another name (`bn.aliasdup.0`), and of a negative seqid list (`multidb/sl_negpartial.txt`, FBtr0083245 of the
second volume) on `taxfilter/tfn.00`, the first of the two volumes of one LMDB file (`bn.negpartial.6`: NCBI clears bit -1 of
its OID mask and crashes).

## The environment around BLASTX's search and report (line DBID, N2d)

Rows `db.bxenv.*` search `bslice` with `bslice_q.fna` (BLASTX) with an environment variable in `extra_args`. NCBI converts
`PRE_FETCH_SEQS_LIMIT` with `NStr::StringToInt` before the report of each query batch (`blast_app_util.cpp:732-737`) and
stops with a `CStringException` (exit 255; with `-mt_mode 1` its nodes catch it, so NCBI writes nothing and exits 0) on a
value it cannot convert, an empty one too; the archive of outfmt 11 is written without that call (`blastx_app.cpp:283-288`).
`BL2SEQ_LEGACY` makes the subjects of `-subject` a search of each subject on its own (`blast_app_util.cpp:206-210`); a `-db`
search ignores it. LOSAT stops where NCBI's first batch converts the value, after the batch's search and before its report
(NCBI's exception, exit 255, after the outfmt 0 prolog; env parity H), and refuses `BL2SEQ_LEGACY` with `-subject`
before the search (a search whose report would not change, no hits or one subject record in outfmt 5, 6 or 10, is
refused too). The rows are `abc` in outfmt 6, 16 and 11, an empty value in outfmt 0, the integer 5 in outfmt 6, and
`BL2SEQ_LEGACY=1` in outfmt 0 and 6, all of kind ncbi. The `-subject` cases are
`environment_that_ncbi_reads_around_the_report_stops_where_ncbi_reads_it` in `tests/run_local_blastx.rs`.

## The same environment in the other programs (line DBID, N2e)

Rows `db.envshared.*` search `arch_sprot` (BLASTP, PSIBLAST), `arch_tbn_snucl` (TBLASTN), `arch_tbx_snucl` (TBLASTX) and
`arch_snucl` (BLASTN) with the queries of `tests/fasta/outfmt11/` and the environment of the section above. BLASTP, TBLASTN,
TBLASTX and BLASTN write the archive of outfmt 11 without the prefetch too (`blastp_app.cpp:280-285`,
`tblastn_app.cpp:294-299`, `tblastx_app.cpp:197-202`, `blastn_app.cpp:304-309`), so a value that NCBI cannot convert leaves it
as without the variable; psiblast's iterations fetch ahead before they write an archive (`psiblast_app.cpp:262-266`), which
LOSAT's PSIBLAST does not write. A `-db` search of each of them ignores `BL2SEQ_LEGACY`. NCBI's automatic split of a `-db`
search by queries (`-num_threads` 2 or more, a large query file, a small database) catches the exception as `-mt_mode 1` does. The rows are `abc` (BLASTN: an
empty value) in outfmt 11, `BL2SEQ_LEGACY=1` in outfmt 6 (TBLASTN: 0) and BLASTN's `abc` in outfmt 6 (NCBI's exception, exit
255), all of kind ncbi. The `-subject` cases of the five programs are `tests/search_environment.rs`.

## Values that NCBI cannot convert (env parity H)

Rows `db.envconv.*` search the databases of the two sections above (`bslice` for BLASTX, `rps_mini` with `-comp_based_stats 0`
for RPSBLAST) with a `CHUNK_SIZE`, `OVERLAP_CHUNK_SIZE`, `BATCH_SIZE` or `PRE_FETCH_SEQS_LIMIT` that `NStr::StringToInt`
(flags 0: a sign and digits, no spaces, within an `int`) cannot convert. NCBI stops with its `CStringException`
(`CATCH_ALL`: `Error: ` and its report, which names `ncbistr.cpp` in the build tree of the official Linux x64 release, exit
255) where it reads the value: `CHUNK_SIZE` and `OVERLAP_CHUNK_SIZE` in the query splitter of the first batch, after the
outfmt 0 prolog (BLASTN reads `CHUNK_SIZE` first for its batch size mixer, after the prolog too); `BATCH_SIZE` before
anything (BLASTN after the prolog; PSIBLAST does not read it); `PRE_FETCH_SEQS_LIMIT` before the first batch's report,
except where every format is outfmt 11 (but in PSIBLAST). With outfmt 11 NCBI writes its error archive, 523 bytes for
every input. The probe of every program, mode and value is `env-parity-20261108/h_probe/REPORT.md` (outside the tree).
The `-subject` cases are `tests/search_environment.rs` and `tests/run_local_blastx.rs`. NCBI reads the titles of a
batch's reported sequences in its traceback, before the prefetch: with `nophr`, `bnophr` or `nnophr` (no header file)
and a query with hits it stops with the header file's error (exit 2) whatever `PRE_FETCH_SEQS_LIMIT` holds; the message
names the file's absolute path, so these cases are `a_header_file_that_ncbi_cannot_read_comes_before_the_prefetch` in
`tests/search_environment.rs`, not rows.

## TBLASTN `-query_loc` and the chunk masks (line NP, series SM)

Rows `db.tqloc.*` search `tqloc` with `tqloc_q.faa`, `-query_loc 5-3004 -lcase_masking` and
`CHUNK_SIZE=1000 OVERLAP_CHUNK_SIZE=100`. NCBI restricts the lower-case runs of the whole record to each chunk
(`split_query_cxx.cpp:278-281`), one letter longer, so a run that ends on the letter before the interval masks the
interval's first letter in the first chunk's preliminary search. The inputs come from `random.Random(20261104)`:

- `tqloc_q.faa`: `a` (`AC`, which the range skips), `p` (`MKVA` and 200 random residues) and `q` (`MKVa` and a random
  protein Q of 3,000 residues that starts with W). `q` is the batch's second query and its part starts the first chunk.
- `tqloc.fna`: `s14` and `s30`, the first 14 and 30 residues of Q between 50 random residues on each side,
  back-translated with one codon per residue. At `-evalue 1e-7` NCBI reports `q` against `s30` only; with `MKVA` in
  place of `MKVa` it reports `s14` too.

The database (version 4, no `-parse_seqids`; only `.nin .nsq .nhr` are kept). Run from `LOSAT/`:

    makeblastdb -in tests/db_search/tqloc.fna -dbtype nucl -out tests/db_search/tqloc \
        -title "Q[0:14] and Q[0:30] of tqloc_q.faa between random letters, back-translated" -blastdb_version 4
    rm tests/db_search/tqloc.njs

The `-subject` rows `tqloc.tblastn.*` of `outfmt0_manifest.tsv` use `tests/fasta/outfmt0/tqloc_q.faa` (`MKVa`, the same
Q and 37,000 more random residues: 40,000 searched letters, which NCBI splits at the default sizes) and
`tests/fasta/outfmt0/tqloc_s.fna` (a copy of `tqloc.fna`), at `-evalue 1e-6`.

## BLASTX `-query_loc` and the chunk masks (line NP, series SM)

Rows `db.bxqloc.*` search `bxqloc` with `bxqloc_q.fna`, `-query_loc 10-9009 -lcase_masking` and
`CHUNK_SIZE=1002 OVERLAP_CHUNK_SIZE=99` (a BLASTX chunk is a multiple of 3). NCBI restricts the lower-case runs of the
whole record to each chunk (`split_query_cxx.cpp:278-281`), one letter longer, so a run that ends on the letter before
the interval masks the interval's first letter in the first chunk's preliminary search. NCBI splits a BLASTX query
batch only when it holds one query. The inputs come from `random.Random(20261104)` (Q and its back-translation, as in
the `db.tqloc.*` rows) and `random.Random(20261105)`:

- `bxqloc_q.fna`: `a` (`AC`, which the range skips), `p` (`ATGAAAGTT` and 600 random nucleotides) and `q`
  (`ATGAAAGTt` and Q of 3,000 residues, which starts with W, back-translated with one codon per residue: 9,000
  nucleotides). Without `BATCH_SIZE`, `p` and `q` share a query batch, which is not split (`db.bxqloc.two.6`: `s14` is
  reported); with `BATCH_SIZE=100` `q` is alone in its batch and split (`db.bxqloc.b100.6`: at `-evalue 1e-7` NCBI
  reports `q` against `s30` only; with `ATGAAAGTT` in place of `ATGAAAGTt` it reports `s14` too).
- `bxqloc.faa`: `s14` and `s30`, the first 14 and 30 residues of Q between 50 random residues on each side.

The database (version 4, no `-parse_seqids`; only `.pin .psq .phr` are kept). Run from `LOSAT/`:

    makeblastdb -in tests/db_search/bxqloc.faa -dbtype prot -out tests/db_search/bxqloc \
        -title "Q[0:14] and Q[0:30] of bxqloc_q.fna's q between random letters" -blastdb_version 4
    rm tests/db_search/bxqloc.pjs

The `-subject` rows `bxqloc.blastx.*` of `outfmt0_manifest.tsv` use `tests/fasta/outfmt0/bxqloc_q.fna` (`ATGAAAGTt`,
the same 9,000 nucleotides and 11,000 more random ones: 20,000 searched nucleotides, which NCBI splits at the default
sizes, 10,002 and 297) and `tests/fasta/outfmt0/bxqloc_s.faa` (a copy of `bxqloc.faa`), at `-evalue 2e-7`.

## BLASTN `-query_loc` and the chunk masks (line NP, series SM)

Rows `db.bnqloc.*` search `bnqloc` with `bnqloc_q.fna`, `-query_loc 10-3009 -lcase_masking` and
`CHUNK_SIZE=1001 OVERLAP_CHUNK_SIZE=100` (NCBI BLASTN stops at 1000/100 with `Empty CBlastQueryVector`: its batch size
mixer's maximum is the chunk size less 1,000). NCBI restricts the lower-case runs of the whole record to each chunk
(`split_query_cxx.cpp:278-281`), one letter longer, so a run that holds the letter before the interval masks the
interval's first letter in the preliminary search of each chunk that holds it, when the query's part there is longer than
the interval's start (here 9 letters). Without `BATCH_SIZE` each record is a batch of its own; with `BATCH_SIZE=100000`
`p` and `q` share a split batch (four chunks of 1,126 letters) and `q`'s first letter lies 174 letters into the second
chunk. The inputs come from `random.Random(20261105)`:

- `bnqloc_q.fna`: `a` (`AC`, which the range skips), `p` (1,209 random nucleotides) and `q` (`ACGTACGTa` and B, 3,000
  random nucleotides).
- `bnqloc.fna`: `s11`, `s24` and `s40`, the first 11, 24 and 40 nucleotides of B between 50 random nucleotides on each
  side (the nucleotide after each differs from B's).

At `-task blastn -soft_masking false -evalue 1e-7` (`db.bnqloc.hard.*`, `db.bnqloc.two.6`) NCBI reports `q` against
`s40` only; with `ACGTACGTA` in place of `ACGTACGTa` it reports `s24` too. With the default `-soft_masking true` at
`-evalue 10` (`db.bnqloc.soft.6`) the masked letter leaves the lookup table, and `s11`, whose only seed starts there, is
not reported (with `ACGTACGTA` it is). Megablast at `-evalue 5e-17` (`db.bnqloc.mb.7`) reports no hit (with
`ACGTACGTA`, `s40`).

The database (version 4, no `-parse_seqids`; only `.nin .nsq .nhr` are kept). Run from `LOSAT/`:

    makeblastdb -in tests/db_search/bnqloc.fna -dbtype nucl -out tests/db_search/bnqloc \
        -title "B[0:11], B[0:24] and B[0:40] of bnqloc_q.fna's q between random letters" -blastdb_version 4
    rm tests/db_search/bnqloc.njs

## `nident` alone and HSPs without identities (line DBID, L1)

Rows `db.nz.*`: with `PRE_FETCH_SEQS_LIMIT` turning NCBI's prefetch off, a tabular report whose only field of the
alignment block is `nident` (`6 qseqid nident`; in the translated programs also with `sframe` or `frames`) reads a
subject only on a row whose HSP has identities (the Seq-align's `num_ident` above 0, tabular.cpp:904), so a subject whose
shown HSPs have none is not looked up in the taxonomy database. The `pident` rows are the controls (every row reads the
subject). `-threshold 9` lets the seeds of alignments without identities through (a word of three such pairs scores at
most 9 in BLOSUM62).

- `nz_p.faa` (protein) and `nz_n.fna` (its proteins as codons): `sZ` (`M`, then `VY` 30 times, `CC` and `VY` 10 times),
  `sI` (`M` and B, 60 random residues), `sM` (`M`, `VY` 30 times, `W` 20 times and B) and `sN` (`M` and `VY` 20 times),
  with the taxids 9606, 562, 10090 and 99990 (`nz_p.map`, `nz_n.map`): only `sN` has the taxid whose lookup writes the
  offset error of `offset_last_past_end`. Queries `nz_q.faa` / `nz_q.fna`: `q1` (`IF` 30 times: aligned to the `VY`
  parts without identities), `q2` (`q1`, `D` 20 times and B), `q3` (B), `q4` (B, `D` 20 times and `q1`); `nz_q1.*` and
  `nz_q2.*` hold `q1` and `q2` alone. In BLASTX, TBLASTN and TBLASTX other frames align with identities too, hence
  `-max_hsps 1` and lower e-values in some rows.
- `nz_psi.faa`: psiblast's composition-based statistics drop the `IF`/`VY` alignments, so `sP` is `M` and `qP` (120
  residues of `IFKELSD`) with I/V, F/Y, K/R, E/Q, L/M, S/T and D/N exchanged, `sQ` is `M` and `qP`, `sR` the first half
  of `sP` and the second of `sQ`, with the taxids 99990, 9606 and 10090 (`nz_psi.map`); `nz_psi_q.faa` holds `qP`, its
  first half `qPh` and its second half `qP2`.
- `nz_pc.faa` / `nz_nc.fna` (`db.nz.*.c150.*`) are `nz_p` / `nz_n` with `sZ`'s taxid 150 (`nz_pc.map`, `nz_nc.map`),
  which NCBI's taxonomy cache (256 slots, taxid & 255) puts in the slot of 99990, the damaged last entry of
  `offset_last_past_end`: LOSAT refuses a run that may look both up (`TaxdbRun::cache_collision`), but not one whose
  rows look nothing up (`q1` alone with `nident`, a positive `PRE_FETCH_SEQS_LIMIT` below the batch's Seq-aligns).
  BLASTX writes each batch before it searches the next, so it refuses such a run at its first batch also where no row
  looks a tax id up (`db.nz.bx.c150.*`, as before line L1).
- Rows `db.nz.cq.*` (line DBID, L1b): TBLASTN and TBLASTX without the report stream make every batch's lookups before
  any report, so they ask for that refusal only where NCBI fetches a subject: not for fields that read none (`6 qseqid
  evalue`) where `PRE_FETCH_SEQS_LIMIT` turns the prefetch off, nor for a batch without hits, whose prefetch loads no
  sequence. `nz_qx.faa` / `nz_qx.fna` hold `qx` (`M` and 70 random residues, no hit at `-evalue 1e-3`) and
  `nz_qx2.*` `qx` then `q2`: with `BATCH_SIZE=1` the refusal of `q2`'s batch still comes before any byte. TBLASTX's
  report stream (outfmt 7 in two batches), which would write `qx`'s block before `q2`'s lookups, is off for a run that
  the taxonomy cache refuses, so `nz_qxy.fna` (`qx`, then `qy` without hits either) gets NCBI's bytes.
- Rows `db.nz.cq.bn.*` (line DBID, L1c): BLASTN asks for that refusal only where NCBI fetches a subject too: not for
  fields that read none (`6 qseqid evalue`) where a positive `PRE_FETCH_SEQS_LIMIT` below the batch's Seq-aligns turns
  the prefetch off, not for queries without hits whose reports would fetch (`PRE_FETCH_SEQS_LIMIT=0`, outfmt 6), and not
  for a batch without hits (`nz_qx.fna` in outfmt 0; `nz_qxy.fna` with `BATCH_SIZE=1` in outfmt 7, where the report
  stream writes each batch's reports). `nz_qx2.fna` with `BATCH_SIZE=1` is refused at `q2`'s batch, whose subjects
  (taxids 562 and 10090) NCBI fetches without a message (the superset kept since L1b); outfmt 6 writes nothing for
  `qx` before it, and `tests/blastn_report_stream.rs` checks that outfmt 0 and 7 write `qx`'s report first where the
  report stream acts (and only outfmt 0's prolog where it does not). The rows use `-task blastn -dust no -evalue 1e-3`
  (megablast and dc-megablast find no hit of these queries).
- Rows `db.nz.cq.x.*` (line DBID, L1d): the XML2 and JSON formats (outfmt 13 to 16), whose reports fetch every reported
  subject, ask for that refusal too, where a reported subject has a positive taxid. `nz_rep.fna` holds `a1` (the
  letters of `sN` as in `nz_n`), `b1` (`sZ`) and `c1` (`sI`) with the taxids 99990, 150 and 99990 (`nz_rep.map`), `d1`
  (the codons of 60 random residues) without a taxid and `e1` (another 60) with the taxid -5: one volume where NCBI
  really writes the offset error again (for `c1` after `b1`; `nz_nc`'s only 99990 is `sN`, whose entry NCBI keeps
  loaded, so it writes the message once there). `nz_rep_q.fna` holds `qN`, `qZ` and `qI`, the whole of `a1`, `b1` and
  `c1`, and `nz_rep_q.faa` their translations (`nz_repp.faa` holds those of `a1` to `d1`): NCBI writes the message 3 to
  5 times in outfmt 15 / 16, as in outfmt 6 with `BATCH_SIZE=1` (twice). LOSAT refused these runs before any byte
  until line NP item O4b2-6, which follows the slot through the XML2 and JSON reports' loads (rows `*.off0.*`,
  `db.nz.cq.x.bn.repo.*`, `db.nz.cq.x.b[npx].reppo.*`); a prefetch of `nz_rep`'s local ids, whose order NCBI takes from
  addresses, stays refused (`*.reject`). `nz_rep_qdq.fna` is `qD` then `nz_rep_q.fna` (one batch whose first `Hit`,
  `d1`, asks the taxonomy database nothing: `db.nz.cq.x.bn.repo.qd.16`), `nz_rep_qxn.faa` the proteins `qx` (of
  `nz_qx.faa`) then `qN` (BLASTP's `db.nz.cq.x.bp.reppo.b1.qx.16`).
  `nz_rep_qd.*` (`qD`, the start of `d1`) and `nz_rep_qe.fna` (`qE`, the start of `e1`) hit `d1` or `e1` alone: no
  volume looks a positive taxid up, so their `ncbi` rows are not refused. `nz_repo` and `nz_reppo` hold `a1` to `d1`
  (nucleotide, protein) without parsed Seq-ids: their taxid is that of the definition line, a branch of its own
  (`db.nz.cq.x.bn.repo.*`: NCBI writes the message 4 times with `BATCH_SIZE=1`). `nz_rep_qxn.fna` is `nz_qx.fna`'s `qx`
  then `qN`: BLASTX writes each batch's XML2 report before it searches the next, so on `nz_reppo` it held the
  document of a run with this refusal and dropped it at `qN`'s batch (no byte of `qx`'s; since O4b2-6 it writes NCBI's
  bytes, `db.nz.cq.x.bx.reppo.b1.qx.16`); `tm_cache_qx.fna` (`qx` then the three records of `x16_bx_taxid_q.fna`)
  still does so on `tm_cache150`, whose prefetch of local ids NCBI orders by addresses and whose parsed Seq-ids make
  BLASTX hold anyway. BLASTP's search in blocks of query batches searches such a run in its blocks one by one, with
  the bytes of the search of all queries (`tests/blastp_query_blocks.rs`, `nz_reppo`: two blocks).
- The sequences come from the line's probe script (kept outside the repository). The databases (version 4, every file
  makeblastdb writes; `nz_pc` and `nz_nc` alike with their maps), run from `LOSAT/`:

      makeblastdb -in tests/db_search/nz_p.faa -dbtype prot -parse_seqids -taxid_map tests/db_search/nz_p.map \
          -blastdb_version 4 -title "nz p" -out tests/db_search/nz_p
      makeblastdb -in tests/db_search/nz_n.fna -dbtype nucl -parse_seqids -taxid_map tests/db_search/nz_n.map \
          -blastdb_version 4 -title "nz n" -out tests/db_search/nz_n
      makeblastdb -in tests/db_search/nz_psi.faa -dbtype prot -parse_seqids -taxid_map tests/db_search/nz_psi.map \
          -blastdb_version 4 -title "nz psi" -out tests/db_search/nz_psi
      makeblastdb -in tests/db_search/nz_rep.fna -dbtype nucl -parse_seqids -taxid_map tests/db_search/nz_rep.map \
          -blastdb_version 4 -title "nz rep" -out tests/db_search/nz_rep
      D=$PWD/tests/db_search; cd "$(mktemp -d)"   # nz_repo, nz_reppo: one database per record, then one volume
      for k in a1 b1 c1 d1; do  # a1, b1, c1, d1 of nz_rep.fna / nz_repp.faa, each in $k.fna / $k.faa
          t=""; case $k in a1|c1) t="-taxid 99990";; b1) t="-taxid 150";; esac
          makeblastdb -in $k.fna -dbtype nucl $t -blastdb_version 4 -out n$k
          makeblastdb -in $k.faa -dbtype prot $t -blastdb_version 4 -out p$k
      done
      makeblastdb -in "na1 nb1 nc1 nd1" -input_type blastdb -dbtype nucl -blastdb_version 4 -title "nz repo" \
          -out $D/nz_repo
      makeblastdb -in "pa1 pb1 pc1 pd1" -input_type blastdb -dbtype prot -blastdb_version 4 -title "nz reppo" \
          -out $D/nz_reppo

## `rps/`: the RPS-BLAST profile databases (line PS, series PR, PS11a, PS11b, PS11c-1 and PS12a)

- `rps_mini` (version 5), `rps_mini4` (version 4) and `rps_mini26` (version 4, a 26-column `.rps` with the 26-letter
  magic `0x1e16` in `.rps` and `.loo`, its `.freq` left at 28 columns, as NCBI's own test database `rpstest_le`):
  three profiles of WSSV protein fragments (`gnl|CDD|101` TK-TMK residues 1-190, `gnl|CDD|102` ribonucleotide
  reductase residues 301-480, `gnl|CDD|103` DNA polymerase residues 1101-1290, from `tests/fasta/WSSV.faa`), the
  frequency ratios of two psiblast rounds against `paja` with their scores computed by makeprofiledb at its default
  scale 100 (as CDD's). `rps/build.sh NCBI_BIN OUT_DIR` records how they were made with NCBI BLAST+ 2.17.0; makeprofiledb
  writes the date into the index files, so the committed `.gz` files are the fixtures (a rebuild differs).
  `rps_pam30.aux` is `rps_mini.aux` with `PAM30` and gap costs 9/1 (row `db.rps.rej.matrix`). `empty.aux` is an empty
  file (0 bytes), put in place of `rps_mini.aux` for NCBI's engine error of a `.aux` without a matrix name (row
  `db.rpstbn.emptyaux.6`). `rps_mini_lenpre.aux` is `rps_mini.aux` with its first length `190.5` and
  `rps_mini_ktail.aux` with its last K `4.163980e-02x` (rows `db.rps.auxpre.len.6`, `db.rps.auxpre.ktail.6`: NCBI's
  stream reads the number at the start of each and leaves the rest for the next read); `rps_mini_kbig.aux` and
  `rps_mini_kover.aux` are `rps_mini.aux` with its last K `1.6e308` and `1e400` (read as the largest double), whose
  search's K (1.2 times it) is infinite (rows `db.rps.auxpre.kbig.6`, `db.rps.auxpre.kover.0`: NCBI drops the hits of
  that profile). `rps_mini_nulname.aux` is `rps_mini.aux` with its first word `BLOSUM62`, a NUL byte and `x` (row
  `db.rps.auxpre.nul.6`: NCBI's matrix name ends at the NUL, review 1 L2 of #2189). `rps_mini_nullead.aux` is a NUL byte
  followed by `rps_mini.aux` (row `db.rps.auxpre.nullead.6`: NCBI's matrix name is empty, and NCBI writes what it writes
  for `empty.aux`, review 2 L3 of #2189). Line RL4 item aux-numeric-prefix, 2026-12-22. DELTABLAST's domain search
  reads `empty.aux` and `rps_mini_nullead.aux` through `-rpsdb rps_mini` (rows `db.dl.emptyaux.6`,
  `db.dl.auxpre.nullead.6`, the same database as `-db`: NCBI writes the stderr of row `db.rps.emptyaux.6`). With the
  queries `../fasta/rps/xoj.faa` (a query of X only, one with an O, a plain one) both files give each query's error
  followed by its reader's messages, the O warning too, in rpsblast and deltablast alike (rows `db.rps.emptyaux.xoj.6`,
  `db.rps.auxpre.nullead.xoj.6`, `db.dl.emptyaux.xoj.6`, `db.dl.auxpre.nullead.xoj.6`); deltablast's domain search
  fails at its set-up also for queries of X only alone (rows `db.dl.emptyaux.allx.6`, `db.dl.emptyaux.x1.6`). With
  `-parse_deflines` and `../fasta/rps/rep.faa` (`>q1` of 30 letters, then `>q1` of 80) the second query's error is
  followed by the failure of its read past the first (rows `db.rps.emptyaux.rep.6`, `db.dl.emptyaux.rep.6`), and with
  `../fasta/rps/nolet_mid.faa` (a record without letters between two plain queries) by `Sequence contains no data`
  (row `db.dl.emptyaux.nolet_mid.6`): deltablast's domain search fails before its PSSM engine. Line RL4 item
  deltablast-rpsdb-nomatrix-row, 2026-12-23.
  `rps_mini_nameonly.aux` is the line `BLOSUM62` alone (an `.aux` that is not NCBI's text, which LOSAT refuses). With
  composition-based statistics NCBI's set-up opens `.freq` after `.rps` and before it uses the `.aux` values: a `.freq`
  left out, or replaced by `rps_mini.aux.gz` (a wrong magic number), gives NCBI's `.freq` error over this file and over
  `empty.aux` (rows `db.dl.eanf.6`, `db.dl.ntnf.6`, `db.dl.m3v.eanf.6`, `db.rps.eabf.6`, `db.rps.ntbf.6`,
  `db.rpstbn.eanf.6`, `db.rpstbn.ntnf.6`). Line RL4 item deltablast-rpsdb-multivol-first-errors, fix 1, 2026-12-25.
  `abc.bin` is the 3 bytes `abc` and `magic2.bin` the 2 bytes `16 1e`: NCBI reads the magic number of a `.loo`, `.rps` or
  `.freq` through the file's mapping, a file of 1 to 3 bytes with the zeros of its page. As any of the three, `abc.bin`
  is not NCBI's magic number: NCBI's error (rows `db.rps.s3loo.6`, `db.rps.s3rps.6`, `db.rps.s3freq.6`, `db.dl.s3freq.6`,
  `db.dl.s3loo.6`, `db.rpstbn.s3freq.6`); `magic2.bin` as the `.freq` is NCBI's `0x1e16`, and NCBI reads the rows past
  the file's end, which LOSAT refuses (row `db.rps.rej.m2freq.6`). `empty.aux` as the `.freq` or `.loo` is an empty file,
  whose magic number NCBI reads through a null pointer (it crashes), which LOSAT refuses (rows `db.rps.rej.e0freq.6`,
  `db.rps.rej.e0loo.6`, `db.dl.rej.e0freq.6`, `db.rpstbn.rej.e0freq.6`). Fix 2, 2026-12-25.
  `rps_mini_k0.aux`, `rps_mini_kneg0.aux`, `rps_mini_kneg.aux` and `rps_mini_knegmax.aux` are `rps_mini.aux` with its
  last K (profile 103) `0`, `-0`, `-4.163980e-02` and `-1e400` (read as the most negative double), and
  `rps_mini_k0all.aux` with every K `0` (rows `db.rps.auxk0*`, `db.rps.auxkneg*`, `db.rpstbn.auxk*`: NCBI searches with
  that K, so the hits of the profile have the E-value 0 and the bit score inf, or for a K below 0 the bit score that the
  reports write as -1); `rps_mini3v01_k0.aux`, `rps_mini3v02_k0.aux`, `rps_mini3v01_kneg.aux` and
  `rps_mini3v02_kneg.aux` are the `.aux` files of the volumes `rps_mini3v.01` and `.02` with the K `0` or the negative
  K of their profile (rows `db.rps.auxk0.v3.6`, `db.rps.auxkneg.v3.6`: the merge of the volumes). Line RL4 item
  aux-k-zero-search, 2026-12-23.
  `rps_mini_s531.aux` and `rps_mini_s531.rps.gz` are those files of `rps_mini` built by `rps/build.sh`'s steps with
  `makeprofiledb -scale 531` (NCBI BLAST+ 2.17.0; the other files are the same but `.loo`, which the rows leave at the
  scale 100): 0.267 / 531 * 531 is not 0.267 (rows `db.rps.s531.*`, `db.rpstbn.s531.*`). Line RL4 item
  rps-late-lambda-reproduce, 2026-12-26. `rps_mini_const.obsr` is a `.obsr` for `rps_mini` with one constant count per
  profile (twelve `Int4`: the header and offsets of the format, then 1000 over 190, 180 and 190 columns); the row
  `db.dl.s531.sh.8` puts it and `rps_mini.freq.gz` as the `.wcounts` in place, without which deltablast opens no `-rpsdb`.
  That `.wcounts` has columns of zero counts in the profiles 101 and 102, which NCBI's PSSM leaves undefined where a domain
  hit covers them (LOSAT refuses such a hit), so the row's query is q649.faa, whose one hit is on the profile 103.
  `rps_wide_knegmax.aux` is `rps_wide.aux` with the K `-1e400` and `rps_wide_tiled.freq.gz` a `.freq` for `rps_wide`
  (`build_wide.py tile-freq`: the rows of `rps_mini.freq`'s first profile tiled 700 times; 136 KB, a 15 MB file), both put
  in place by the rows `db.rps.auxknegmax.nan.*` and `db.dl.auxknegmax.nan.*`
  (`rps-gz:rps_wide!aux=rps_wide_knegmax.aux!freq=rps_wide_tiled.freq.gz`). With the query `tests/fasta/rps/wide5.faa`
  (the fragment five times, 950 residues) a hit's raw score reaches 4,191, where 1.2 K is infinite and the exponential of
  the score 0, so its E-value is a NaN: the Seq-align leaves it out (the reports write -1, tabular as 0.0), and
  deltablast's domain search stops with NCBI's `Evalue not found in Seq-align` (exit 3; deltablast `-db rps_wide -rpsdb
  rps_wide`, the search path being the inflated directory). Fix round 1 of the same item, 2026-12-23.
  `rps_wide_kposmax.aux` is `rps_wide_knegmax.aux` with the K `1e400` (read as the largest double): with `wide5.faa`
  the E-value is a NaN too (row `db.rps.auxkposmax.nan.c0.6`, frozen twice with the same bytes).
  `tests/fasta/rps/wide_w5.faa` is `wide.faa` then `wide5.faa`, and `tests/fasta/rps/w5_ppp.faa` is `wide5.faa` then
  the record `ppp` of `hp.faa` (40 P). With the cell
  `rps-gz:rps_wide+dup/rps_wide!aux=rps_wide_knegmax.aux!freq=rps_wide_tiled.freq.gz` (`rps_wide` and its copy in
  `dup/`, two volumes of the one profile, no new database bytes) and one query per batch they give the merge's refusal
  of a later batch after the report of the batch before (row `db.rps.rej.auxknegmax.2v.b1`, near row
  `db.rps.auxknegmax.2v.c0.6`) and of a batch before one whose cutoffs are refused (row
  `db.rps.rej.auxknegmax.2v.ppp`). Fix round 2 of the same item, 2026-12-23.
  `wk101.{phr,pin,pdb,pos}.gz` are the files of `rps_mini` built with profile 101 under the
  unversioned `ref|XP_000101|` (`build.sh`; its other files are the same as `rps_mini`'s), which finds the query
  `ref|XP_000101.1|` weakly (rows `db.x73.rps.weak_unver.*`, review B1 of line RG-KB item X7-3 PR-B, 2026-12-05).
- `rpscol` (PS15a-1): one profile (`makeprofiledb` of a PSSM whose query id is the local id `Query_1`, an entry that
  NCBI's scope takes for the first query of a run read without `-parse_deflines`; the PSSM is the one of
  `PR/followups/rps_lcl_query_title.md`'s fixture, `tests/fasta/rps/col_qp.faa` the protein of it, `col_qn.fna` its
  back-translation). Rows `db.rps.of11.col` and `db.rpstbn.of11.col` are NCBI's archive; `db.rps.of5col` and `db.rps.of15col` NCBI's
  BLAST XML and JSON, which show the query's Bioseq for the entry (line RG item X7-2c); `db.rpstbn.rej.of5col` is
  LOSAT's refusal of BLAST XML (NCBI's rpstblastn stops with an exception after half a document). The files keep their original names
  (`rpscol`): the `.pin` and the `.aux` name them.
- `rpscoltax` (PS15a-2, review S1): `rpscol`'s profile made again with the taxid 9606: only its
  `.phr`, `.pin`, `.pdb`, `.pot` and `.ptf` are here (the `.pin` names the `.pdb`, so the files keep that name); a row's
  cell `rps-gz:rpscoltax!aux=rpscol.aux.gz!...` takes `rpscol`'s other files, which are the same. Rows `*.rej.of18coltax`
  and `*.rej.of20txcoltax`: NCBI shows the query's taxonomy (none) for the colliding entry.
- `rpstax` (PS15a-2, review S2): `rps_mini`'s three profiles with the taxids 7777 (`gnl|CDD|101`) and 9606 (`102`) and
  none (`103`), its `.phr`, `.pin`, `.pdb`, `.pot`, `.ptf` and `.pto` here and `rps_mini`'s other files by `!EXT=FILE`;
  rows `*.of*.tax` run with `BLASTDB=tests/seqdb/taxdb/good` (after the inflated directory in the search path), rows
  `*.taxn` without a taxonomy database.
- `rps_mini3v` (version 5, PS11b): the same three profiles as three volumes of one profile each (`rps_mini3v.00` to
  `.02`, each made by makeprofiledb from one profile, and the alias file `rps_mini3v.pal`, written by `build.sh`):
  the volumes' diagonal tables have 256 entries, so the hits of a long query differ from those of `rps_mini`'s one
  volume (the merge, the per-volume hit list size, outfmt 7's `# N hits found` before the cut, volume 0's K). A row
  `rps-gz:rps_mini3v!01.freq` leaves one volume's `.freq` out (`!00.freq`: the first, which NCBI answers with its
  warning and mode 0).
- `rps_wide` and `rps_wide_ug.loo.gz` (version 5, PS12m): one profile of 133,000 columns (`gnl|CDD|901`: the first
  fragment of `rps_mini`, 190 columns, tiled 700 times by `rps/build_wide.py tile`), made by makeprofiledb with
  `-threshold 20 -force`, so that its table holds the nine words that match exactly (700 hits each, one per tile) and
  the volume has 65 buckets of 2,048 rows: two groups of the scan of `losat rpsblast` and `rpstblastn` (the first
  of 64 buckets, `RPS_GROUP_BUCKETS`, the second of one bucket, rows 131,072 to 133,000), and each cell's hits lie in both. Its `.freq` is left out (rows with `-comp_based_stats 0`
  only) and `.rps.gz` is 113 KB (a 15 MB file of one tile's rows repeated). `rps_wide_ug.loo.gz` is its `.loo` with the
  hits of the nine cells not in ascending order (reversed, rotated by a third, first and last swapped; `build_wide.py
  ungroup`), which makeprofiledb never writes: rows `db.rps.ungrouped.6` and `db.rpstbn.ungrouped.6` put it in place
  of `rps_wide.loo` (`rps-gz:rps_wide!loo=rps_wide_ug.loo.gz`), `db.rps.wide.6` and `db.rpstbn.wide.6` search the
  table as it is; NCBI's bytes are the same for both (the order of a cell is invisible to its scan), LOSAT regroups
  the cells when it opens the volume. Queries `tests/fasta/rps/wide.faa` (the 190 residues of the fragment, which hit
  each tile) and `wide.fna` (their back-translation, `build_nq.py`, seed 21).
- `db_search_fixtures.py` runs a row whose `db` cell is `rps-gz:NAME[+NAME2][!EXT][!EXT=FILE][@ALIAS]` with the files
  `rps/NAME.*.gz` inflated into a fresh directory (without `NAME.EXT`, or with `rps/FILE` in its place, inflated when `FILE`
  ends in `.gz`), `BLASTDB` set to that directory and `-db "NAME NAME2"` (a name `DIR/NAME` has its files inflated into
  the subdirectory `DIR`: a copy of a volume under its own base name, line RG D1a-4 fix 2); with `@ALIAS` the alias file
  `rps/ALIAS.pal` is copied beside them and the run searches `-db ALIAS`. A row whose `covers` cell has `path: {db_dir}` keeps that directory as
  `{db_dir}` in the frozen bytes (NCBI's RPS errors print the volume's canonical path); the directory's path then has
  the `db_dir_len.txt` characters (the name's prefix is lengthened, `db_search_fixtures.py` `temp_dir_of_length`), because
  the wraps of an archive's message that holds it (`message "..."`) depend on its length, and `{db_dir}` stands for
  that length in `wording::tests::archive_messages_are_wrapped_again_as_ncbi_wraps_them`.
- `rps/uneq2.pal` (item PS15a-1, review S1 and S2; rows `db.rps.of11.udbs`, `db.rpstbn.of5.u2m`, `db.rpstbn.u2m.7`):
  `DBLIST "rps_mini3v.00" "rps_mini"`, two volumes of different size (one profile of 190 letters, three of 560) of which
  CDD:101 and CDD:102 are in both.
- Alias files (line RG, D1a-3 review 7 S1 and D1a-4), written by hand, each `TITLE t` and a `DBLIST` of `rps_mini`
  (one volume: `*rps.pal`), `rps_mini3v` (three volumes: `*rps3v.pal`) or `rps_mini3v.01 rps_mini3v.02` (two volumes:
  `l0rps2v.pal`) with one or two keys, as named: `l0` `LENGTH 0`, `l0n0` `LENGTH 0` and `NSEQ 0`, `n0` `NSEQ 0`, `nm5`
  `NSEQ -5`, `sn7` `STATS_NSEQ 7`, `snm5` `STATS_NSEQ -5`, `st5k` `STATS_TOTLEN 5000`, `st63` `STATS_TOTLEN
  9223372036854775809`, `min1` and `min100` `MIN_SEQ_LENGTH 1` and `100`, `l563n0` `LENGTH 563` and `NSEQ 0`, `fo11` and `fo22` `FIRST_OID` and `LAST_OID` 1
  and 2 (`fo11rps3v` over the three volumes), `fo3` `FIRST_OID 3` (`fo3rps`, `fo3rps3v`), `n1000`, `n4` and `n5` `NSEQ` 1000, 4
  and 5, `l400`, `l1000`, `l2p30`, `l2p31`, `l2p63` and `l2p63p1` `LENGTH` 400, 1000, 2^30, 2^31, 2^63 and 2^63 + 1 (the last
  two 0 and negative as NCBI's `Int8`), `nm300` and `nm562` `NSEQ` -300 and -562, `l400n200`, `l0n600` and `l2p63p1n600`
  `LENGTH` 400, 0 and 2^63 + 1 with `NSEQ` 200, 600 and 600. The rows `db.rps.{1v,2v,3v}.*`, `db.rpstbn.{1v,3v}.*`,
  `db.rpstbn.fo11.e5.6`, `db.{rps,rpstbn}.{empty,nolet}.*` and the rejection rows `db.rps.rej.{l0,nm300,l2p30,l2p31,over,n5.over,fo22,l563n0.oldfsc}`,
  `db.rpstbn.rej.{l0,nm300,fo22,l563n0.oldfsc}` search them (NCBI's search units of item D1a-4: one volume is searched with
  all its keys, its `LENGTH` plus `NSEQ` the concatenated length of the search, several volumes each bare under the
  database's length and count; the queries `tests/fasta/rps/lc403.faa`, `lcm2.faa`, `lc403.fna` and `over.faa` are records
  of `q40.faa` and `nq.fna` whose trees end below the rows, or whose extension runs past the last profile; fix round 1 of
  D1a-4: `q649.faa` is record YP_009220649.1 of `tests/fasta/WSSV.faa` (its residues 1101-1290 are `gnl|CDD|103`'s
  fragment), `n103.fna` those 190 residues back-translated with the first codon of each amino acid (A GCT, R CGT, N AAC, D
  GAC, C TGC, Q CAG, E GAA, G GGT, H CAC, I ATC, L CTG, K AAA, M ATG, F TTC, P CCG, S TCT, T ACC, W TGG, Y TAC, V GTT), and
  `nolet.fa` two records without letters (`>a`, `>b`); fix round 3 of D1a-4: `tests/fasta/rps/alln.fna` (`n1`, 60 N,
  and `n2`, 40 N; 110 bytes), a nucleotide run without a valid frame, and `allx.faa` give the rows
  `db.{rps,rpstbn}.1v.{l563n0,l2p31}.*` (with `OLD_FSC=1` or a count past `Int4`, a run without a valid query is
  reported as NCBI reports it) and `db.ak.bp.nseq0.oldfsc.allx.7` (BLASTP over `aliaskeys/p_nseq0`);
  `tests/fixtures/strategy/cases.tsv` copies some of them (`rpsblast.{3v,2v}.*.q40`, `rpstblastn.3v.*.nq.b2000`).
  Line RL4 item rps-later-batch-search-refusal-reports (fix round 3) adds `nm5rps.pal` (`NSEQ -5` over `rps_mini`)
  for the rows `db.rps.nm5.ss.qw.7` and `db.rpstbn.nm5.ss.a90.7` (`-searchsp 1000000 -sum_stats true`: the setup's
  average subject length of -112, on which NCBI's hit-saving parameters fail).
- Queries: `tests/fasta/WSSV.faa` (177 records, 10 query batches; its long records share diagonals of the 1,024-entry
  table of these databases), `tests/fasta/rps/q40.faa` (33 WSSV records, 11,434 letters, two query batches: the outfmt
  0 K of each batch's first query), `tests/fasta/rps/xoj.faa` (a record of X only, the TK-TMK record with an O at 30
  and a J at 60, part of the ribonucleotide reductase) and `tests/fasta/rps/mask.faa` (PS11c-1, the masks:
  `YP_009220478.1` of `WSSV.faa` as it is, whose acidic low-complexity run SEG masks, and `YP_009220601.1`, the TK-TMK
  record, as `tk_lc` with its residues 61-120 in lower case for `-lcase_masking`; lines of 60 letters, 819 bytes. Made
  from `WSSV.faa` by taking the two records, renaming the second and lowering the case of its letters 61-120), and
  `tests/fasta/rps/nident_gate.faa` (PS11c-1 review: record `BDT63522.1` of `tests/fasta/PajaWSV.faa`, lines of 60
  letters, 1,563 bytes, with 401 of its 1,473 letters in lower case at random: Python's `random.seed(7)`, then one
  `random.random() < 0.3` draw per letter over the first 30 records of `PajaWSV.faa` in file order, a letter lowered
  where it is true; with `-lcase_masking` some of its HSPs have identities on masked letters only).
- rpstblastn's queries (PS12a, rows `db.rpstbn.*`): `tests/fasta/rps/nq.fna`, `nedge.fna` and `odd.fna`, written by
  `tests/fasta/rps/build_nq.py` (seeded back-translations of `q40.faa`, the docstring there says how): `nq.fna`
  (12,440 bytes, two query batches of 10,000 letters; its first query `stopq` has stop codons only in frame +1, then 15
  records of alternating strands and flanks), `nedge.fna` (5,498 bytes: queries of 1 to 12 letters, cuts of 570 to 572
  letters and their reverse complements, a run of N, a lower-case run, ambiguity codes) and `odd.fna` (a 4-letter
  query, an empty one, one of N); `-query_loc 1-2` on `nedge.fna` gives a batch without a valid frame. The empty query
  file is `tests/db_search/empty.faa`.
- PS12a review A rows: `tests/fasta/rps/bound1.fna` (11,101 bytes: `n9999`, 9,999 letters of N, and `t2` of 2 letters,
  which fill rpstblastn's first query batch of 10,000 letters without a valid frame, then `v900`, 900 letters of a
  valid record in the next batch; lines of 60 letters) and `tests/fasta/rps/allx.faa` (42 bytes: two records of X
  only, 20 and 12 letters, a protein batch without a valid query), written by hand for the review's probes, and
  `tests/fasta/rps/tkcut570.fna` (the record `tkcut570` of `nedge.fna` alone, 589 bytes: rows `db.rpstbn.ll1.0`, `ll.0`,
  `sort.0`, `3v.0`, `mix2v.*`), and `tests/fasta/rps/nq4.fna` (the first four records of `nq.fna`, 2,922 bytes: rows
  `segsoft.0`, `pdsg.0`; review B S1 kept PS12's outfmt 0 rows small). Rows `db.rpstbn.mix2v.*` and `db.rps.mix2v.ds.0`
  search `rps_mini` (3 profiles) and `rps_tie.00` (1 profile) as two volumes (`rps-gz:rps_mini+rps_tie.00`).
- PS12f rows `db.rps.nopsq.later.*`: `tests/fasta/rps/b2v01.faa` (records `YP_009220493.1` and `YP_009220507.1` of
  `q40.faa`, in that order; 659 bytes) with `BATCH_SIZE=1` on `rps_mini3v` without `rps_mini3v.01.psq`: the first query
  hits volume 00 only and the second volume 01, so NCBI writes the first batch's report (without the epilog) and then
  fails the second batch's traceback (`BLAST Database error`, exit status 2). Rows `db.rps.noloo.inv.*` and
  `db.rps.3v.noloo1.inv.7` (review S1): `tests/fasta/rps/xfirst.faa` (`x1`, 20 X, then `YP_009220493.1` of `q40.faa`;
  386 bytes) with `BATCH_SIZE=1`, a first batch without a valid query, on a database without a volume's `.loo`: NCBI
  sets up every volume's RPS files in the first batch's set-up whatever its queries, so that batch fails (`BLAST
  engine error`, exit status 3).

## outfmt 11 titles where NCBI's search fails (line NP, series SM, DECISIONS 25)

Rows `db.archtitle.*.nosq.*` search databases without their sequence file:

- `arch_sprot_nopsq.pin` and `.phr` are copies of `arch_sprot.pin` and `.phr` (BLASTP, BLASTX); `arch_tbn_snucl_nonsq.nin`
  and `.nhr` are copies of `arch_tbn_snucl.nin` and `.nhr` (TBLASTN, BLASTN, TBLASTX). NCBI reads the sequence file first in
  the preliminary search of the first query batch with a valid context and fails that batch (`BLAST engine error: Database
  memory map file error`, exit 3); the batches before it are written.
- `aliaskeys/p_nopsq_short.pal` (line RG item X-bpgap, fix round 6) is an alias over `arch_sprot_nopsq` with statistics of
  2 letters in 3 sequences (`STATS_TOTLEN 2`, `STATS_NSEQ 3`): without the Gumbel block (`-searchsp`, `OLD_FSC`, an
  ungapped search) the setup's average subject length (0) fails before the search's read of the missing sequence file,
  and with it the read fails (rows `db.x4.chunk.avgdup.nps.*`). `../fasta/x4/chunk_gapvalid_tk.faa` is
  `chunk_gapvalid.faa` then `chunk_tk.faa` (row `db.x4.chunk.neg.gapvalid.tk.nopsq.7`).
- The queries `tests/fixtures/fasta_input/batch_title_unsearched.{prot.faa,nuc.fa}` and `batch_title_unsearched_next.*`
  hold `u1` and `u2`, 30 X (protein) or 90 N (nucleotide) only, which have no valid context, then the sequences of q2
  and q3 of `batch_title_first` as `q3` and `q4`; `café` is in the title of `u1` or of `q3`. With `BATCH_SIZE` 60 (180)
  the first batch is `{u1, u2}`.

A database without its header file fails the first batch whose hits read a definition line, with a message that holds the
file's absolute path; that case is `a_title_in_the_batch_that_a_missing_header_file_fails_is_not_refused` in
`tests/outfmt11_titles.rs` (a temporary database made by `LOSAT makeblastdb`).

## Databases with column files (line SW, SW8 follow-up 2)

Rows `db.col.*` search databases whose volumes have column files: a column is the files `.?Xa` (index), `.?Xb`
(big-endian data) and `.?Xc` (little-endian data) for a letter X, and `makeblastdb -mask_data` writes the masks as the
column `BlastDb/MaskData` (`.paa .pab .pac`, `.naa .nab .nac`). NCBI's searches open a volume's columns only through
`CSeqDBVol::x_OpenAllColumns`, which runs only for a masking algorithm named by `-db_soft_mask`, `-db_hard_mask` or an
imported search strategy (`-import_search_strategy`; LOSAT refuses all three: rows `db.col.rej.*` for the first two),
so a search without one writes the bytes of the same database without its columns, whatever the column files hold.
`coldb/` holds what `make_coldb.py NCBI_BIN` builds (makeblastdb, segmasker, dustmasker and windowmasker 2.17.0; the
records and taxids of `taxfilter/tfp.faa`, `tfp.map`, `tfn.fna` and `tfn.map`; `.pjs` and `.njs` dropped), and the
files below that it does not build:

- `p5m`: version 5 protein, `-parse_seqids`, taxid map, the seg masks of `segmasker -parse_seqids` (algorithm 21).
- `p4m`: version 4 protein without `-parse_seqids`, the seg masks of `segmasker`.
- `n5m`: version 5 nucleotide, `-parse_seqids`, taxid map, two volumes (`-max_file_sz 4KB`), each with its column, the
  masks of `dustmasker -parse_seqids` (11) and `windowmasker -parse_seqids` (30).
- `n4m`: version 4 nucleotide without `-parse_seqids`, the masks of `dustmasker`.
- `dmg/CASE/p4m` (twelve cases) and `dmg/CASE/n4m` (`idx_junk`, `data_cut`, `be_only`): copies of `p4m` and `n4m` whose
  column is damaged (`make_coldb.py` `DAMAGE`): the index cut, junk, empty or of format version 2, the data files cut or
  junk, one data file or both missing, the index missing, the column of a database of 6 sequences, the column twice under
  two letters. NCBI's column reader stops on most of them (`blastdbcmd -info`, or a search with `-db_soft_mask`); its
  searches without a database mask do not read them.
- `ucol/user-column-db.*` (not built by the script): every file of NCBI's
  `c++/src/algo/blast/unit_tests/seqdb_reader/data/user-column-db`, copied as it is (598d8ae6; six proteins with parsed Seq-ids and the user column `comedy`, its big-endian data file `.pab` alone; NCBI's
  tools cannot write a user column). `tests/seqdb/db` holds the same database without its ISAM files, on which NCBI's
  outfmt 6 and 7 stop with a null pointer exception, columns or not. `uq.faa` (calfumirin-1, XP_642131.1) and `uq.fna`
  (its back-translation by hand, one fixed codon per amino acid; neither built by the script) are the queries of its
  rows.

The other queries are `taxfilter/q.faa` (BLASTP, TBLASTN, PSIBLAST) and `taxfilter/q.fna` (BLASTN, BLASTX, TBLASTX).

## ADAPTIVE_CBS (line SW, env parity G2+G3)

- `acbs` (protein) and `acbs_n` (nucleotide, the same 1,700 subjects back-translated), with the queries
  `acbs_q.faa` and `acbs_q.fna`: written by `make_acbs_inputs.py` (its docstring gives the commands and the
  shape). The rows `db.acbs.*` run them with the environment variable `ADAPTIVE_CBS`: NCBI BLAST+ keeps 1,500
  preliminary subjects instead of 1,050 and cuts them at 1,100 (BLASTP, BLASTX with `-seg no`, TBLASTN with
  `-seg no`: 400 subjects reported, 350 without the variable; `-max_target_seqs 600`: 500, 550 without);
  PSIBLAST keeps the 1,500 and does not cut them. `db.acbs.rpsblast.*` run `rps/rps_mini` with the
  variable: a database of three profiles shows no difference, only that the variable is read (a local
  database of 1,700 single-sequence profiles of the same subjects gave rpsblast 351 -> 401 and 551 -> 501,
  too large to commit).
- `db.acbs.blastx.wrap*` and `db.acbs.blastx.crash*` search `bslice` with a `-max_target_seqs` whose
  preliminary size passes NCBI's 32-bit int: 2147483624 (NCBI keeps 2 subjects per query with
  composition-based statistics), 1073741824 without them (NCBI keeps 10), and 1073741824 with them (NCBI crashes). LOSAT computes the size
  without the overflow (approved exception 19 of PD-LOSAT-NCBI-DEFECTS) and keeps every hit: each row is
  compared with NCBI's run at 1073741798, its `ncbi-near` row `db.acbs.blastx.near*`.

## Alias-file keys (line RG, series D, D1a)

Rows `db.ak.*`: alias files of `aliaskeys/` over `taxfilter/tfp`, `taxfilter/tfn` (its volumes `tfn.00` and `tfn.01` too) and
`multidb/p4a` (PSIBLAST reads databases without parsed Seq-ids), written by hand for the keys NCBI's `CSeqDB` reads
(`remaining-gaps-20261112/D/fixtures/make_d1a_fixtures.py` writes them and the rows): `NSEQ` and `LENGTH` that are not the
sums of the volumes (`p_nseq`, `p_nseqhi`, `p_nseqonly`, `p_nseqplus`, `p_nseq0`: each query's warning `Filtering resulted
in an empty database.` and a search that goes on, `p_nseq4g`: NCBI's `int` of 4294967297 is 1, `n_nseq`, `n_nseq4g`,
`s_range`), `STATS_NSEQ` and `STATS_TOTLEN` (`p_stats`, `p_statsn`, `p_statsl`, `p_statsz`, `p_statsnest`, `p_statsover`, the
`-dbsize` row, `p_statsl` with `p_r123` in one `-db`, `n_stats`, `s_stats`), `MIN_SEQ_LENGTH` (`p_min`, `n_min1`: TBLASTN's
`The average subject length is too short`, exit 3, `n_min1000`), `MAX_SEQ_LENGTH abc` (never read), `VDBLIST` (`p_vdb`),
`FIRST_OID` / `LAST_OID` ranges (`p_range`, `p_nest` and `p_rin`: nested ranges ANDed, `p_union`: two alias files over one
volume ORed, `p_twice`: an alias file and the volume itself, `p_dupvol`: one volume twice in a `DBLIST`, `p_first0`, `p_last2`,
`p_empty`, `p_beyond`, `p_r312` and `p_r312s` with `-taxids` and `-negative_taxids`, `p_range` with `-seqidlist`, `n_range`,
`n_mv`: the global OIDs 9-13 of the two volumes, `n_vol1`: the second volume alone; `p_lo`, `p_hi`, `p_halves`, `p_cover`,
`p_coverr`, `p_arrcov`, `p_chain`, `p_above` and `p_abovecut` for the rows `db.gisl.*`). The ncbi rows were frozen with NCBI
BLAST+ 2.17.0 on the workstation (`env_blast`; two rows checked against the release build on the developer machine, the same
bytes); the `db.ak.bp.err.*` rows (NCBI's `CStringException` texts, exit 255, which carry the path of NCBI's build tree:
`p_bad_nseq`, `p_bad_first`, `p_bad_min`, `p_bad_stlen`, `p_bad_two` without and with `-taxids`) with the release build on the
developer machine.

Rows `db.ak.*.e0*` (D1a-2, `remaining-gaps-20261112/D/fixtures/make_d1a2_fixtures.py`): alias files `e_p*` over the
protein volume of no OID `../seqdb/db/empty` and `e_n*` over `aliaskeys/en` (a version 4 nucleotide index of no sequence)
with `NSEQ 1` and `LENGTH 100` (A), `LENGTH 100` (B), `STATS_TOTLEN 100` (C), `STATS_NSEQ 1` and `STATS_TOTLEN 100` (D),
`NSEQ 1` (F) and `NSEQ 1` and `STATS_TOTLEN 100` (G): NCBI reads the length of OID 0 only where the statistics' total is
not positive (F: `Database memory map file error`, PSIBLAST `OID not found`); otherwise it searches no sequence, with each
query's warning where `GetNumSeqs` is 0 (B, C, D); BLASTN and TBLASTX divide B's and C's 100 letters by 0 sequences
(SIGFPE: LOSAT's refusal). Frozen with the release build on the developer machine (2026-11-13; the same bytes as the
workstation's probes p4c_dp, p4c_dn).

Rows `db.ak.*.nseq0*`, `db.ak.*.e0len*`, `db.ak.*.e0stl*` (D1a-5 of line RG): a statistics count of 0 (`NSEQ 0`,
or `e_nB`'s and `e_nC`'s totals over a volume of no OID) where every query has no letters to search (`../fasta/rps/alln.fna`,
`allx.faa`): NCBI divides by the count only in the setup of a batch with a valid context, so it reports the run (exit 0);
the rejection rows give it a valid query, where NCBI crashes (SIGFPE) and LOSAT refuses: `.b1` with `BATCH_SIZE=1` and
`../fasta/rps/alln_q.fna` (`alln.fna`, then `taxfilter/q.fna`) or `allx_q649.faa` after the two reports NCBI writes
before its crash (`ncbi-near`), `nseq0ns` over `aliaskeys/n_nseq0ns` (`NSEQ 0` over `arch_tbn_snucl_nonsq`, which has no
sequence file) before the error of the missing file, which NCBI meets only after the division (TBLASTN with the Gumbel
block, which does not divide: that error). Frozen with NCBI BLAST+ 2.17.0 on the workstation (`env_blast`).

Rows `db.cnt.avg2p32.mb.*`, `db.cnt.avg2p32.mo00.split.6`, `db.cnt.avg2p32.mo52.split.6` and `db.ak.bn.rej.nseq0.mbsplit` (D1a-6 of line RG): a query batch split into chunks
(`CHUNK_SIZE=200`) over `dbcounts/avg2p32`, whose average length is too short, with options that LOSAT refuses for the
greedy extension (`-task megablast` with gap costs 40000 and 40000, or reward 0 and penalty 0): NCBI checks the subjects in
the setup of the first chunk with a valid context, before the greedy set-up, so it stops with `The average subject length is
too short` (exit 3), as an unsplit batch does (`.mbwhole.6`). `.b1.7` reports two queries without letters first (`BATCH_SIZE=1`,
`../fasta/rps/alln_q.fna`); `.nq` puts a query of 300 N (`../fasta/rps/n300_q.fna`: that query, then `taxfilter/q.fna`) before
it, so the first chunks have no valid context. The rejection row has `NSEQ 0`, where NCBI crashes in that setup (SIGFPE).
Rows `db.gr.bn.*` (the same item): `db.gr.bn.rej.mo00.b1` refuses matrix-only scoring with the greedy extension in the third
batch of `alln_q.fna` (`BATCH_SIZE=1`) after the reports of the two batches before, the 142 bytes NCBI writes before it
divides by zero there (SIGFPE); `db.gr.bn.alln_q.b1.7` is the near run NCBI finishes (`ncbi-near`).
Rows `db.ak.*.l62*` (D1a-6 review A F2): `aliaskeys/n_nseq0_l62` (`NSEQ 0`, `LENGTH 4611686018427387904`) and
`aliaskeys/n_nseq1_l62p3` (`NSEQ 1`, `LENGTH 4611686018427387907`) over `../taxfilter/tfn` with `BATCH_SIZE=1` and
`allx_q649.faa` (TBLASTN, with and without `OLD_FSC=1`) or `alln_q.fna` (BLASTN split `CHUNK_SIZE=200`, TBLASTX):
LOSAT writes the reports of the two unsearchable batches before batch 3 refuses the 64-bit effective search space overflow
(`ncbi-near` against the matching `allx.faa` / `alln.fna` runs).
Rows `db.ak.bp.*x6*`, `db.ak.bp.rej.nseq0.oldfsc.blocks*`, `db.ak.bp.*.b1*`, `db.ak.bp.*l55*`, `db.rps.*.b1*` and
`db.rps.*ds55*` (line RG series D, item bp-SF1): BLASTP's and RPSBLAST's refusals of a call's setup come after the reports
of the query batches before the batch that meets them. `aliaskeys/p_l55` (`LENGTH 36028797018963968`, 2^55, over
`../taxfilter/tfp`) with `aliaskeys/q_hba_long.faa` (`hba`, the 142 letters of `taxfilter/q.faa`, then `long`, `hba` 35
times, 4,970 letters) and `BATCH_SIZE=1`: the first batch has hits, the second's effective search space overflows `Int8`
(NCBI wraps it and goes on); `aliaskeys/q_hba.faa` alone is the near run. `../fasta/rps/x6only.faa` (the six X-only
queries of `x6q.faa`) is the near run of the count-0 refusal after six unsearched batches, and over `p_l55` an input
whose invalid contexts NCBI computes no space for (exit 0).
Review rows of bp-SF1: `db.ak.bp.rej.l55.b1.{0,5}` and `db.ak.bp.rej.nseq0.oldfsc.one.0` (a refusal of the first batch:
outfmt 0's prolog, which NCBI writes before the batch's setup, then the refusal; nothing in outfmt 5),
`db.ak.bp.l55.x1hba.7` (`aliaskeys/q_x1_hba.faa`: an X-only query of 10,000 letters, then `q_hba.faa`'s hba, in one
batch: exit 0), `db.ak.bp.l55.hba.5` and `db.ak.bp.rej.l55.b2.5` (outfmt 5 up to the end of the first batch's iteration),
`db.ak.ps.l55.hba.7` and `db.ak.ps.rej.l55.b2.7` (psiblast: the first query's report, then the plain refusal).
Rows `db.ub.*` (line RG series D, item bp-SF2): NCBI's engine error of a query batch's setup (`The average subject length
is too short`, exit 3) after first batches that NCBI does not search, in every format: `OLD_FSC=1 BATCH_SIZE=1` with
`../fasta/rps/allx_q649.faa` (two X-only queries, then a valid one) against `-subject q1c/avg_s.faa` (2, 0 and 0 letters;
BLASTP) or `rps_mini` with the alias `n1000rps` (RPSBLAST, `-comp_based_stats 0`). Rows `db.empty.unsearched.bs1.{5,11}`,
`db.nopsq.unsearched.bs1.{7,5,11}` and `db.archtitle.blastp.nosq.{next,unsearched}` give BLASTP's database errors after such
batches in the formats that LOSAT refused there before.
Rows `db.cnt.avg2p32.g3.*`, `db.cnt.g3.*`, `db.ak.bn.rej.nseq0.g3.*` and `db.gr.bn.rej.mo00.g3.split.b1` (D1a-6 review A F1):
`../fasta/rps/g3_acn.fna` (`>g3`, `aC` followed by 398 `N`) and `../fasta/rps/alln_g3.fna` (`alln.fna`, then `g3_acn.fna`)
with `-task megablast -lcase_masking -soft_masking false -dust no -strand plus CHUNK_SIZE=200`: the whole batch keeps base `C`
unmasked (valid batch context) while `restrict_masks` covers `aC` in chunk 0 so every chunk has no valid context. Chunk 0
still reads OID 0 of an empty database (`aliaskeys/en`: `Database memory map file error`, exit 3), a database without its
sequence file (`arch_tbn_snucl_nonsq`) is reported with exit 0, and otherwise the batch's traceback set-up checks the
subjects (`dbcounts/avg2p32`: `Traceback failed`, exit 3, before greedy refusals; `aliaskeys/n_nseq0`: count 0 refusal) and
then the greedy set-up (`db.gr.bn.rej.mo00.g3.split.b1`).
Frozen with NCBI BLAST+ 2.17.0 on the developer machine and again on the workstation (`env_blast`), the same bytes.

Rows `db.ak.*.ord.*` (D1a-2): the order of a search database's errors, NCBI's (probes p4c_e*, p4c_f2): the list, the alias
files' counts, the formatter's reopening of each name, then the headers (before line DBID mixdb also the accession tables). `o_mix` and `o_mixs` are
`multidb/na` (with the accession table) and `multidb/nnp` (without) under `NSEQ abc` / `STATS_NSEQ abc`, with `-seqidlist`
(the list's `DB contains no accession info.` first) and `-taxids` (the alias file's error); `o_np` is `nnp` alone, `o_v4`
the version 4 `multidb/n4a` (`Taxonomy filtering is not supported in v4 BLAST dbs` first); `o_dh` and `o_dhs` are over
`dh`, a copy of `multidb/p4a` whose header file is 4,096 bytes of 0xff (the alias file's error, before any header is
read). Frozen with the release build on the developer machine (the `CStringException` texts carry its path).

Rows `db.oir.*` (D1a-2 part 2, `remaining-gaps-20261112/D/SURVEY_D1a2_A.md`, `remaining-gaps-20261112/D/fixtures/make_d1a2a_fixtures.py`
and `build_o.sh`): the probe cases `p4a_*` of that survey, each command of a search program a row (the row id ends with the
command's index in the probe case; the commands with `-num_threads 4` are left out, the harness runs each row at 1 and 4
threads; `-taxids` and `-negative_taxids` with `-no_taxid_expansion`). `oidrange/` holds the cases' alias files
(`<case>_<name>.pal|nal`, over `../taxfilter/tfp`, `tfn`, `tfn.00` and `o`) and `o`: `o.faa`, ten sequences of `tfp` as
`lcl|o0`..`lcl|o9`, made with NCBI BLAST+ 2.17.0 `makeblastdb -in o.faa -dbtype prot -out o -parse_seqids -blastdb_version 5
-taxid 10116 -title o`; NCBI sorts the volumes by name, so `o` holds the OIDs 0-9 and `tfp` 10-32 wherever both are in a
`-db`. `FIRST_OID` and `LAST_OID` of 2^31 or more (NCBI's negative `int`s: a negative first OID keeps no OID, a negative last
OID is no bound and ends the iteration range at 0, `FIRST_OID 2147483648` gives `INT_MAX`), and the iteration range of the only
alias file of a `-db` with another database or volume (a search reads the listed OIDs inside it; with `-taxids` or
`-seqidlist` every listed OID, and the statistics count NCBI's loop over the list, which can pass the first listed OID and the
OID at the range's end). Frozen with the release build on the developer machine (2026-11-13).

Rows `db.cnt.*` (D1a-3 part 1, `remaining-gaps-20261112/D/SURVEY_D1a3.md`, `remaining-gaps-20261112/D/fixtures/make_d1a3_fixtures.py`):
`dbcounts/` holds alias files `<name>.pal` over `../taxfilter/tfp` and `<name>.nal` over `../taxfilter/tfn`, each with
`TITLE t` and one key: `neg1` `LENGTH 9223372036854775809`, `negm1` `LENGTH 18446744073709551615`, `l2p63` `LENGTH
9223372036854775808` (negative as NCBI's `Int8`), `l4295` `LENGTH 4294967296000000000` (NCBI's commas lose a digit),
`l4294` `LENGTH 4294967295999999999`, `l5e18` `LENGTH 5000000000000000000`, `nsm5` `NSEQ -5`, `ns2p31` `NSEQ 2147483648`,
`nsm1` `NSEQ 4294967295` (-1 as NCBI's `int`), `ns2e9` `NSEQ 2000000000`, and `avg2p32` (`NSEQ 23` / `16` with `LENGTH`
23 x 2^32 / 16 x 2^32: an average whose `Int4` is 0); `nsm5nopsq` is `NSEQ -5` over `../arch_sprot_nopsq`, which has no
sequence file (2026-12-26). Frozen with the release build on the developer machine (2026-11-14).
`l0b.pal` is `LENGTH 0` over `../bslice` (`DBLIST ../bslice`; rows `db.cnt.l0b.*`: `-subject_besthit` removes HSPs of
`bslice_q.fna` there, which it does not over `tfp`). `x300r.faa` is a query of 300 `X` (no countable letter: NCBI's
Karlin-Altschul setup fails on it, "Could not calculate ungapped Karlin-Altschul parameters") followed by a 142-letter
random protein (`random.Random(1002)` choices of `ACDEFGHIKLMNPQRSTVWY`), for the split-query rows
`db.cnt.*.bp_c0.split.fsc.inv`: with `CHUNK_SIZE=80` a chunk's first context is a part of the random query while the
batch's first query is the invalid one (review 2 R2-M1 of D1a-3). Frozen with the local NCBI BLAST+ 2.17.0 release build
(2026-11-14). `l0q3b.pal` is `LENGTH 0` over `../q3b_chains` (`DBLIST ../q3b_chains`; rows `db.cnt.l0q3b.*`: psiblast
`-sum_stats true` with the statistics of each subject, whose HSPs with `tests/fasta/psiblast/tk.faa` form linked sets:
the rounds with the matrix guard the linking's small-gap cutoff at each subject's length, as round 2 of the
`-num_iterations 2` row does with the PSSM, the `-in_pssm` rows the linking's search space at each subject's length; review
3 R3-M1 and review 5 R5-S1 of D1a-3). At their `-evalue` of 100 and 1000 the hit-saving cutoff is
already below the sum statistics' cutoff, so its lowering does not act there (review 4 R4-S1). `l0q3w.pal` is `LENGTH 0`
over `../q3b_weak` (rows `db.cnt.l0q3w.*`, `-evalue 1e-6`, the hit-saving cutoff of each subject lowered to the sum
statistics' cutoff at the subject's length: with the matrix the weak parts of `weak10` and `weak11` score below the
hit-saving cutoff and above the lowered one, so only that lowering keeps them for the preliminary stage, which links each
to its strong part with a small gap, and a build without the lowering prints their strong parts only; with the PSSM
`weak10`'s weak part does so, while the PSSM's extension joins the weak parts of `weak11` and `gap7` to their strong HSPs;
`long8k`'s weak part (43 with the matrix, 42 with the PSSM) scores below the cutoff lowered at its length of 8,000 and above
one lowered at the setup's subject length, which a build that lowers at that length prints; the weak parts of `gap7`
(with the matrix) and `gap7p` (with the PSSM), whose two stretches score below the gap trigger, are never extended, as the
initial words' cutoff reads the hit-saving cutoff before the lowering: a build whose words read the lowered cutoff prints
them; `-xdrop_gap_final 15` keeps the traceback from joining the parts). Frozen with the local NCBI BLAST+ 2.17.0 release
build (2026-11-14 and 2026-11-15). `l0txr.nal` is `LENGTH 0` over `../txrand` (rows `db.cnt.l0txr.*`: tblastx at
`-num_threads 1`: the two-hit extensions are saved against each subject's word cutoffs, not the setup's, which
are 1 for a database length of 0; review 6 R6-M1 of D1a-3. The units take `db.cnt.l0txr.tx` and `.tx.e1` at both thread
counts; the frame loop's per-subject cutoffs are checked by `tests/tblastx_unit_gate.rs`
`the_frame_loop_reads_each_subjects_cutoffs`; `db.cnt.l0txr.tx.w0`: the one-hit word finder of `-window_size 0`
the same, review 8 R8-S1). Frozen with the local NCBI BLAST+ 2.17.0 release build
(2026-11-15). `l0paja.pal` is `LENGTH 0` over `../paja` (`DBLIST ../paja`; rows `db.cnt.l0paja.*` with `bpqb5.faa` and
`-evalue 0.01`: blastp's preliminary stage in blocks (outfmt 10) and its block search (outfmt 6, blastp and psiblast's one
round), each block's call with the statistics of each subject; a build whose blocks take the setup's statistics prints 130
rows instead of 95; review 7 R7-S2 of D1a-3). Frozen with the local NCBI BLAST+ 2.17.0 release build (2026-11-15). `l2p63b.pal` is `LENGTH
9223372036854775808` over `../bslice` (row `db.cnt.l2p63b.bx_c0.16`: a database without parsed Seq-ids or taxonomy, so that
only the report sums can make BLASTX's library hold its XML2 start before the refusal; review 3 R3-S1 of D1a-3).

## psiblast -phi_pattern with a database sequence of the query's id (line PS, item PS8b)

- `ps8b_qid` (protein, version 5): `makeblastdb -in tests/fasta/psiblast/ps8b_qid_db.faa -dbtype prot -parse_seqids
  -out tests/db_search/ps8b_qid` (NCBI BLAST+ 2.17.0, run from `LOSAT/`): its first sequence has the Seq-id of the
  query `tests/fasta/psiblast/tk.faa` (`ref|YP_009220601.1|`, the query's first 181 letters), which NCBI's
  `-parse_deflines` shows as the query in the tables of each pattern occurrence (rows `db.phi.b.qid.*`).

## psiblast's id options (line RG, series Q, Q1)

- `q1_sq1` (protein, version 5): `makeblastdb -in tests/fasta/psiblast/q1_subj_q1.faa -dbtype prot -parse_seqids
  -out tests/db_search/q1_sq1` (NCBI BLAST+ 2.17.0, run from `LOSAT/`): its first sequence is `lcl|Query_1`, the
  Seq-id of an `-in_pssm` query, which NCBI's `-parse_deflines` then shows as the PSSM's query (rows
  `db.ps.q1.*q1db*`).
- `tests/fixtures/pssm/q1_tfp.asn.gz`: NCBI BLAST+ 2.17.0 `psiblast -query tests/db_search/taxfilter/q.faa -db
  tests/db_search/taxfilter/tfp -save_pssm_after_last_round -out_pssm` (gzip -n -9), the `-in_pssm` of the rows
  `db.ps.q1.in.*`.
- `tests/fixtures/pssm/q1_tfp_id5.asn.gz`: the same PSSM with its query's `local str "Query_1"` replaced by `local id 5`
  by hand (rows `db.ps.q1.in.id5.*`).
- `tests/fixtures/pssm/ps15b_rnd_id0.asn.gz` and `ps15b_rnd_idmax.asn.gz`: `tests/fixtures/db_search/db.ps.asn.rnd.6.asn`
  with its query's `local str "Query_1"` replaced by `local id 0` and `local id 2147483647` by hand (gzip -n -9; rows
  `db.ps15b.fix.id0.*` and `db.ps15b.fix.idmax.*`: the Seq-aligns keep the integer Object-id).

`-subject` sets of two subject records of one Seq-id key (rows `db.sph.*`, line RG-XT item subj-pair-other-handle,
2026-12-24), in `sph/`: `qp.fa` and `qn.fa` (one query each, the letters of the first record of `sp_three.fa` and
`sn_three.fa`), `sp_short.fa` / `sn_short.fa` (`lcl|a` of 40 letters or 120 bases, then `lcl|a` of 80 or 240),
`sp_three.fa` / `sn_three.fa` (`gi|900007`, `lcl|a`, `lcl|a|gi|900007` of 80, 40, 60 letters or 240, 120, 180
bases), `sp_names.fa` (`gb|KCW99999.1|KCNA` then `gb|KCW99999.1|KCNB`) and `sp_own.fa` (`lcl|a` then
`lcl|a|gb|KCW99999.1|KCNB`); random letters (Python `random.Random(20261224)`). LOSAT refuses the later record;
NCBI BLAST+ 2.17.0 (`-num_threads 1`) stops on the `short` sets with exit status 3 (`cannot locate segment at 40`,
`at 120`), searches the third record of the `three` sets in the first's letters under the first's id, and searches
each record of `names` and `own` in its own letters.

Query-anchored inputs (rows `db.of1.bp.*`, line RG T3a: BLASTP `-outfmt 1` to `4`), in `of1/`, from the
survey's probes (`T/t3/scripts/gen.py`, a seeded generator, and three hand-made records):

- `qp.fa`: three queries: `qa` (150 letters), `qnone` (no hits with `sp`: two weak ones), `qc`; `qa.fa` and `qc.fa`
  hold one of them each. `qgi.fa`: `qa` under `gi|7777|ref|XP_000009.1|` (with `-parse_deflines` its rows are
  labelled `XP_000009.1`, with `-show_gis` too `7777`).
- `sp.fa`: six subjects of `qa` and `qc`: `s_multi` (two HSPs with `qc` whose rows come in the order of their
  longest segments, not of their E-values), `s_ins` (insertions and a deletion), `s_ins2` (an insertion at the
  same place), `s_twice` (two HSPs on the same query range), `s_far` (weak), `s_c`. `sp_ids.fa`: the same with
  Seq-ids of each kind (`ref`, `sp`, `gi|...|ref`, `gnl`, `lcl`, `pdb`); `s_multi.fa`: `s_multi` alone (with
  `qc` its two HSPs leave the query stretch 11-37 between them, which the query row fills).
- `q100.fa`, `s100.fa`: one identical pair of 100 letters (`-line_length 99`: the start column is two digits
  wide, from the largest 0-based position 99).
- `s_twice_lc.fa`: `s_twice` with the lower-case runs 85-92 (in the ranges of both HSPs with `qa`) and
  120-125 (in the second's only). With `-lcase_masking` NCBI maps each run to the columns of the first row
  of the subject whose letters it meets and puts those columns in lower case in every row of the subject
  (the rows' own letters there are other positions of the subject):

  NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4300-4329
- `qseg.fa`, `sseg.fa`: `qa` with a run of 20 Q at 76-95, which `-seg yes` masks; `sseg` is the same with every
  11th letter changed, and `s_ins`.
- `sp_dupid.fa` (two subjects `lcl|dup1`): the `-parse_deflines` refusal `db.of1.bp.dupid.reject`. A query with a
  subject's id is refused in the query's batch, after the prolog as in outfmt 0, which a rejection row cannot
  hold: `tests/parse_deflines_subject.rs` checks it in formats 0 to 4.
- `self1.fa` and `selfseg3.fa` (the T3a review's probes, `T/t3/review_t3a/in/`), each searched against itself
  with `-parse_deflines`, so that the subject is the query's own Bioseq. `self1` is a record A, a spacer, A with
  GG inserted, a spacer, A with a quarter of its letters changed and PW inserted before its last 10, and a
  spacer: with `-query_loc 1-48 -subject_loc 49-223` its HSP with the third copy holds the longest segment
  and takes the subject's first row from the HSP with the second copy, which NCBI then shows below it
  (`db.of1.bp.self1.*`, `alnmerger.cpp:499-501`). `selfseg3` is 30 letters, 80 Q and 40 letters: `-seg yes`
  splits its self diagonal into two ungapped HSPs, the second the longer, where NCBI aborts
  (`db.of1.bp.selfseg3.reject`, PD-LOSAT-NCBI-DEFECTS 1.23). `of1/selfseg3` (`.phr` ... `.psq`) is the database
  of that record (version 4, `-parse_seqids`): the same abort in a database search (rows
  `db.x73.bp.own_self.f1-f4.reject` of `../db_search_manifest/blastp.x73.tsv`, line RG-KB item X7-3 PR-C, review
  C1 M1, 2026-12-05; their prolog is `db.pro.bp.of1_selfseg3db.1-4`).
- `deflineonly.fa` (a record without letters) and `allx_q3.fa` (an all-X query, then a query): runs that stop
  at their first query batch, which write outfmt 0's prolog (`db.of1.bp.defl.*`, `db.of1.bp.emptydb.*`, the
  empty database `tests/seqdb/db/empty`).
- `lo24.fa`, `lp17.fa`, `lp20.fa`, `lp58.fa` (review 2 of T3a, `T/t3/review2_t3a/in2/`, `in3/`), each searched
  against itself with `-parse_deflines` and a `-query_loc` and `-subject_loc` that keep one copy as the query:
  the HSP of the longest segment follows a subject insertion, so the subject row that keeps its other segments
  ends with that insertion, after the alignment's last column, where NCBI writes its `\` and `|` onto the
  strings' terminators (`db.of1.bp.lo24.f1`, `lp17.f2`, `lp58.f2`; `lp20.ll20.f1` with `-line_length 20`).
- `qid` (the database of `qid.fa`) and `qid_q1.fa`, `qid_q2.fa` (review 2 of T3a, D2): database sequences with the
  ids that queries read without `-parse_deflines` get, `lcl|Query_1` (the letters of `qid_q1.fa`'s query) and
  `lcl|query_2` (those of `qa`), and `other1`. NCBI's scope finds a query of the batch for such a sequence and
  shows the query in its place (and aborts on its merge with `-seg yes`): `db.of1.bp.qid*.reject`; with
  `BATCH_SIZE=1` the second query is in the next batch and NCBI shows the database sequence
  (`db.of1.bp.qid2.e1.b1.f2`).
- `dispid` (the database of `dispid.fa`), `dispref` (of `dispref.fa`) and the queries `dispid_q.fa` (three
  records without ids), `dispid_q2.fa` (the second of them alone) and `dispid_pq.fa` (`lcl|abc`, `lcl|def`, read
  with `-parse_deflines`) and `dispid_q2pd.fa` (`lcl|abc` and `lcl|Query_1`, read with `-parse_deflines`, with the second query's
  letters: `db.of1.bp.dispid.pd2.s2.f1.reject`, line DBID hr2dl, merge review 2 S1) (review 3 of T3a, D1; `T/t3/review3_t3a/`): `gi|777|lcl|Query_1` and `gi|779|lcl|abc`
  (the first query's letters with a tenth changed), whose Seq-align id is the GI and whose description line
  shows the display id `lcl|Query_1` or `lcl|abc` (`GetDisplayIds`, the `WorstRank` best id); NCBI looks the
  title up again by that id and shows the query's title there (`db.of1.bp.dispid.*.reject`, `psiblast`'s
  `db.of1.ps.dispid.pd.f0.reject`), not past `-num_descriptions` nor its `-sorthits` order
  (`db.of1.bp.dispid.nd0.f3`, `db.of1.bp.dispid.q2.s3.f1`). `ref|NP_000777.1|lcl|Query_1` shows the display id
  `ref|NP_000777.1|`, so NCBI shows the database sequence (`db.of1.bp.dispref.f1`).
- The rows `db.of1.bp.otx.*` (review 3 of T3a, D2) search `../taxfilter/tfu_pr` (an alias of `FIRST_OID 2` and
  `LAST_OID 4`) and `../taxfilter/tfu_p` with `-taxids 9606`, without parsed Seq-ids: the rows are labelled with
  each sequence's OID, the tag of `gnl|BL_ORD_ID|<OID>`.

The databases (version 4; `.pjs` deleted). Run from `LOSAT/`:

    makeblastdb -in tests/db_search/of1/sp.fa -dbtype prot -out tests/db_search/of1/sp \
        -title "subjects of the query-anchored rows" -blastdb_version 4
    makeblastdb -in tests/db_search/of1/sp_ids.fa -dbtype prot -out tests/db_search/of1/sp_ids \
        -title "subjects of the query-anchored rows with Seq-ids" -parse_seqids -blastdb_version 4
    makeblastdb -in tests/db_search/of1/qid.fa -dbtype prot -out tests/db_search/of1/qid \
        -title "a database sequence under the id of a query" -parse_seqids -blastdb_version 4
    makeblastdb -in tests/db_search/of1/dispid.fa -dbtype prot -out tests/db_search/of1/dispid \
        -title "database sequences whose display id is a query id" -parse_seqids -blastdb_version 4
    makeblastdb -in tests/db_search/of1/dispref.fa -dbtype prot -out tests/db_search/of1/dispref \
        -title "a database sequence whose display id is not its local id" -parse_seqids -blastdb_version 4
    makeblastdb -in tests/db_search/of1/selfseg3.fa -dbtype prot -out tests/db_search/of1/selfseg3 \
        -title "a database sequence that its query finds as its own Bioseq" -parse_seqids -blastdb_version 4
    rm tests/db_search/of1/*.pjs

BLASTN and TBLASTN inputs of the query-anchored rows (rows `db.of1.bn.*` and `db.of1.tn.*`, line RG T3b), in
`of1/`, from the T3b probes (`T/t3/scripts_t3b/gen3b.py`, a seeded generator; `tnq1.pssm` from NCBI's
`psiblast -query tnq.fa(first record) -db <six mutated copies> -num_iterations 2 -out_pssm`):

- `bnq.fa`: two nucleotide queries, `bnq` (300 letters with a run of 25 T that DUST masks) and `bnq2`; `bns.fa`:
  `s_pmo` (a plus-strand and a minus-strand HSP over the query's 61-160), `s_mins` and `s_mins2` (minus-strand
  copies with insertions of 4 and 2 letters at one query column), `s_mdel` (a minus-strand deletion), `s_plus`
  (a plus-strand insertion at the same column); `bnslc.fa`: a subject whose first 40 letters are lower case
  (`-lcase_masking`: the mask shows on the columns of its first row, also in its minus-strand row);
  `bnids.fa`: the subjects of `bns.fa` under `gi|...|gb|`, `ref|`, `lcl|` and `gnl|` ids.
- `bself.fa` (copies of a 80-letter stretch: the second with a 5-letter insertion, the third ungapped and
  mutated; `-query_loc 1-80 -subject_loc 81-325 -parse_deflines`, NCBI aborts) and `bselfrc.fa` (a record with an
  inverted repeat and a lower-case run; with itself under `-parse_deflines` its rows of both strands).
- `bself81` (the database of `bself81.fa`, `bself.fa`'s letters 81-325 under its id `lcl|bself`; version 4,
  `-parse_seqids`) and `bself81_q.fa` (its letters 1-80): the database twin of the `bself.fa` abort. With
  `-parse_deflines` NCBI's scope finds the query's own Bioseq for the database sequence; outfmt 0 is a report
  (`db.x73.bn.own_self.f0` of `../db_search_manifest/blastn.x73.tsv`) and NCBI aborts in outfmt 1 to 4, which
  LOSAT refuses after its prolog (rows `db.x73.bn.own_self.f1-f4.reject`, line RG-KB item X7-3 PR-C, review C2
  M1, 2026-12-05; their prolog is `db.pro.bn.of1_bself81db.1-4`).
- `bnqid.fa` (`lcl|Query_1`) and `bnqgi.fa` (`gi|777|lcl|Query_1`): database sequences named as the first query
  read without `-parse_deflines`, which BLASTN refuses in outfmt 1 to 4 after its prolog
  (`tests/parse_deflines_subject.rs`).
- `tnq.fa`: two protein queries (`tnq` with 16 Q that SEG masks); `tns.fa`: `t_pm` (a plus and a minus frame over
  the query's 61-80), `t_fr` (two plus frames over 46-55), `t_ins`, `t_mins` (insertions on a plus and a minus
  frame), `t_mdel`, `t_code` (codons that genetic code 2 translates otherwise: AGA, AGG, ATA, TGA);
  `tnsids.fa`: four of them under parsed ids; `tnqid.fa` (`lcl|Query_1`) and `tnqgi.fa` (`gi|778|lcl|Query_1`):
  the refusals `db.of1.tn.qid.reject` and `db.of1.tn.qgi.reject` (NCBI's merge reads the protein query as the
  sequence's nucleotides; its description line shows the query's title).
- `bnsr.nal`: an alias of the OIDs 2 to 4 of `bns` (rows labelled by OID).

The databases (version 4; `.njs` deleted). Run from `LOSAT/`:

    makeblastdb -in tests/db_search/of1/bns.fa -dbtype nucl -out tests/db_search/of1/bns \
        -title "nucleotide subjects of the query-anchored rows" -blastdb_version 4
    makeblastdb -in tests/db_search/of1/bnids.fa -dbtype nucl -out tests/db_search/of1/bnids \
        -title "nucleotide subjects of the query-anchored rows with Seq-ids" -parse_seqids -blastdb_version 4
    makeblastdb -in tests/db_search/of1/bnqid.fa -dbtype nucl -out tests/db_search/of1/bnqid \
        -title "a nucleotide database sequence under the id of a query" -parse_seqids -blastdb_version 4
    makeblastdb -in tests/db_search/of1/bnqgi.fa -dbtype nucl -out tests/db_search/of1/bnqgi \
        -title "a nucleotide database sequence whose display id is a query id" -parse_seqids -blastdb_version 4
    makeblastdb -in tests/db_search/of1/bself81.fa -dbtype nucl -out tests/db_search/of1/bself81 \
        -title "a nucleotide database sequence that its query finds as its own Bioseq" -parse_seqids \
        -blastdb_version 4
    makeblastdb -in tests/db_search/of1/tns.fa -dbtype nucl -out tests/db_search/of1/tns \
        -title "translated subjects of the query-anchored rows" -blastdb_version 4
    makeblastdb -in tests/db_search/of1/tnsids.fa -dbtype nucl -out tests/db_search/of1/tnsids \
        -title "translated subjects of the query-anchored rows with Seq-ids" -parse_seqids -blastdb_version 4
    makeblastdb -in tests/db_search/of1/tnqid.fa -dbtype nucl -out tests/db_search/of1/tnqid \
        -title "a translated database sequence under the id of a query" -parse_seqids -blastdb_version 4
    makeblastdb -in tests/db_search/of1/tnqgi.fa -dbtype nucl -out tests/db_search/of1/tnqgi \
        -title "a translated database sequence whose display id is a query id" -parse_seqids -blastdb_version 4
    rm tests/db_search/of1/*.njs

BLASTX and TBLASTX inputs of the query-anchored rows (rows `db.of1.bx.*` and `db.of1.tx.*`, line RG T3c), in `of1/`,
from the T3c probes (`T/t3/scripts_t3c/gen3c.py`, a seeded generator that places coding pieces in the frames it names):

- `bxq.fa`: one nucleotide query (1229 letters) with pieces in all six frames (+1 with isoleucines coded ATA, which
  genetic code 2 reads as M; +2 with 16 Q that SEG masks; +3, -1, -2, -3); `bxqlc.fa`: the same with two lower-case
  runs (in the +1 piece and in the -2 piece); `bxqminus.fa`: a query with HSPs in one minus frame (-3) only;
  `bxqm.fa`: `bxq`, a query without hits, a query of one frame and `bxqminus`.
- `bxs.fa`: seven proteins: `bx_a` (frames +1 and -2), `bx_ins` and `bx_ins2` (insertions of 5 and 3 residues at one
  query column of frame +2), `bx_rep` (two copies over frame +3), `bx_mins` (an insertion and a deletion on frame -1),
  `bx_m6` (frame -3), `bx_far` (weak); `bxsids.fa`: the same under `gi|...|gb|`, `ref|`, `lcl|`, `gnl|`, `sp|` and
  `gi|...|emb|` ids; `bxslc.fa`: the same with lower-case runs (`-lcase_masking`: shown on every row of the subject);
  `bxqid.fa` (`lcl|Query_1`) and `bxqgi.fa` (`gi|779|lcl|Query_1`): database sequences named as the first query read
  without `-parse_deflines`, which BLASTX refuses after its prolog (`tests/parse_deflines_subject.rs`).
- `txq.fa`: one nucleotide query (571 letters) with pieces in frames +1 (isoleucines coded ATA), +2 (12 Q), -1 and -3;
  `txqlc.fa`: the same with a lower-case run in the -1 piece; `txqm.fa`: `txq`, a query without hits and one of one
  frame.
- `txs.fa`: `tx_pm` (a strong plus copy and a weaker minus copy of the +1 piece: in the query's frame +1 the minus
  HSP comes later and NCBI leaves it out of formats 1 to 4), `tx_mp` (a strong minus copy and two weaker plus copies of
  the +2 piece: the plus HSPs are left out), `tx_c` (the -1 piece on the subject's plus strand and the -3 piece on its
  minus strand), `tx_two` (two plus frames over the +1 piece), `tx_far` (weak); `txsids.fa`: the same under parsed
  ids; `txqid.fa` (`lcl|Query_1`) and `txqgi.fa` (`gi|781|lcl|Query_1`): refused as `bxqid`, `bxqgi`;
  `txself.fa`: one record with repeats on both strands, read as a query and a subject under `-parse_deflines`
  (`tests/parse_deflines_subject.rs`). `txgapq.fa` (`lcl|gap1`, 60 letters, a gap line `>?5`, 60 letters),
  `txgapn.fa` (its defline and letters with the gap written as five `N`) and `txgapq2.fa` (the same letters with an
  `N` and a gap line `>?4`): rows `db.of1.tx.gap.l2.f1` and `db.of1.bn.gap.f1` (line RG-XT item
  lib-two-read-tx-anchored): one record, as NCBI's reader without `fParseGaps` makes a gap line its run of `N`.
  From the review of T3c (`T/t3/review_t3c/in/t_self*.fa`), rows
  `db.of1.tx.self.*` (line RG T3c fix 1: TBLASTX's sections of a query record that is also a subject, which NCBI's
  `CAlnMix` folds into the query's row): `txselfq.fa` (`lcl|selfx`, 453 letters), `txselfq2.fa` (`lcl|other1`
  before `lcl|selfx`), `txselfs.fa` (`lcl|ydup`, two copies of `selfx`, then `selfx`), `txselfs2.fa` (`lcl|ycopy`,
  the letters of `selfx`, then `selfx`: equal hits) and `txselfs3.fa` (`selfx`, then `ydup`). `txrep2.fa`
  (`lcl|rep2`, two copies of a 300-letter coding piece; `T/t3/fix1_t3c/in/rep2.fa`) and `txrep2b.fa` (`lcl|other1`
  before it): with `-query_loc 1-300` or a second query, and `-subject_loc 301-600`, NCBI's merge throws on its
  sections (`Start iterator already exists for seq2`); `txmg0.fa` (`lcl|mg0`, a tandem record `A+A`) and
  `txmg0s.fa` (`mg0`, then `lcl|mx0`, which holds `A`; review 2 of T3c fix 1, `T/t3/review2_t3c/in/mg0_*.fa`):
  with `-subject_loc 154-303 -seg no` NCBI's `Build` throws (`Infinite loop detected`). Rows `db.of1.tx.throw.*`
  (T3c fix 2: NCBI's report up to the query's description table, then its error, exit 255) and
  `tests/parse_deflines_subject.rs`.
- `bxsr.pal` and `txsr.nal`: aliases of the OIDs 2 to 4 of `bxs` and `txs`.

The databases (version 4; `.pjs` and `.njs` deleted). Run from `LOSAT/`:

    makeblastdb -in tests/db_search/of1/bxs.fa -dbtype prot -out tests/db_search/of1/bxs \
        -title "protein subjects of the BLASTX query-anchored rows" -blastdb_version 4
    makeblastdb -in tests/db_search/of1/bxsids.fa -dbtype prot -out tests/db_search/of1/bxsids \
        -title "protein subjects of the BLASTX query-anchored rows with Seq-ids" -parse_seqids -blastdb_version 4
    makeblastdb -in tests/db_search/of1/bxqid.fa -dbtype prot -out tests/db_search/of1/bxqid \
        -title "a protein database sequence under the id of a query" -parse_seqids -blastdb_version 4
    makeblastdb -in tests/db_search/of1/bxqgi.fa -dbtype prot -out tests/db_search/of1/bxqgi \
        -title "a protein database sequence whose display id is a query id" -parse_seqids -blastdb_version 4
    makeblastdb -in tests/db_search/of1/txs.fa -dbtype nucl -out tests/db_search/of1/txs \
        -title "nucleotide subjects of the TBLASTX query-anchored rows" -blastdb_version 4
    makeblastdb -in tests/db_search/of1/txsids.fa -dbtype nucl -out tests/db_search/of1/txsids \
        -title "nucleotide subjects of the TBLASTX query-anchored rows with Seq-ids" -parse_seqids \
        -blastdb_version 4
    makeblastdb -in tests/db_search/of1/txqid.fa -dbtype nucl -out tests/db_search/of1/txqid \
        -title "a nucleotide database sequence under the id of a TBLASTX query" -parse_seqids -blastdb_version 4
    makeblastdb -in tests/db_search/of1/txqgi.fa -dbtype nucl -out tests/db_search/of1/txqgi \
        -title "a nucleotide database sequence whose display id is a TBLASTX query id" -parse_seqids \
        -blastdb_version 4
    rm tests/db_search/of1/*.pjs tests/db_search/of1/*.njs
## `dbmask/`: database masks of BLASTN searches (line NP, series M, M4a-2a)

Rows `db.dbmask.*` (`-db_soft_mask`, `-db_hard_mask`). The inputs are the probe inputs of the M4a-2 survey
(`ncbi-parity-20261019/M/m4a2/probe/in`, written by its `scripts/gen.py`, seed 20261114): `subj.fna` (five subjects:
`s1` with a 100-letter CA repeat at 1000 and a 24-letter poly-A at 2000, `s2` without low complexity, `s3` with
repeats at both ends, `s4` all `GA`, `s5` random), the queries `q.fna` (all five), `q1.fna` (over the CA repeat of
`s1`), `q4.fna` (over its poly-A), `q5.fna` (over `s5`), `q56.fna` (`q5` and the `s4` query of the edge cases) and the
seqid list `ids_s1.txt`. Made with NCBI BLAST+ 2.17.0 from `dbmask/` (`BLAST_USAGE_REPORT=false`):

```
dustmasker -in subj.fna -infmt fasta -outfmt maskinfo_asn1_bin -out dust.asnb
dustmasker -in subj.fna -infmt fasta -level 40 -window 32 -outfmt maskinfo_asn1_bin -out dust40.asnb
windowmasker -mk_counts -in subj.fna -infmt fasta -out wm.counts
windowmasker -ustat wm.counts -in subj.fna -infmt fasta -outfmt maskinfo_asn1_bin -out wm.asnb
dustmasker -in subj.fna -infmt fasta -parse_seqids -outfmt maskinfo_asn1_bin -out dust_p.asnb
makeblastdb -in subj.fna -dbtype nucl -out a5 -title "mask probe v5" -mask_data dust.asnb,dust40.asnb,wm.asnb
makeblastdb -in subj.fna -dbtype nucl -out a4 -title "mask probe v4" -blastdb_version 4 -mask_data dust.asnb,dust40.asnb,wm.asnb
makeblastdb -in subj.fna -dbtype nucl -out b5 -title "dust40 only" -mask_data dust40.asnb
makeblastdb -in subj.fna -dbtype nucl -out k5 -title "mask ids v5" -mask_data dust.asnb,wm.asnb -mask_id mydust,mywm
makeblastdb -in subj.fna -dbtype nucl -out nm5 -title "no mask v5"
makeblastdb -in subj.fna -dbtype nucl -out p5 -title "parsed v5" -parse_seqids -mask_data dust_p.asnb
makeblastdb -in subj.fna -dbtype nucl -out xb4 -title "big-endian mask data only" -blastdb_version 4 -mask_data dust.asnb
rm xb4.nac
blastdb_aliastool -dblist "a5 nm5" -dbtype nucl -out al_a_nm -title "a5 and nm5"
blastdb_aliastool -dblist "a5 b5" -dbtype nucl -out al_a_b -title "a5 and b5"
blastdb_aliastool -dblist "b5 a5" -dbtype nucl -out al_b_a -title "b5 and a5"
sed 's/^>s/>t/' subj.fna > t.fna
dustmasker -in t.fna -infmt fasta -level 40 -window 32 -parse_seqids -outfmt maskinfo_asn1_bin -out t_dust40.asnb
makeblastdb -in t.fna -dbtype nucl -out zz5 -title "zz dust40" -parse_seqids -mask_data t_dust40.asnb
rm t.fna
```

(`wm.counts` is not kept.) `a5` and `a4` have the algorithms 11 (dust, defaults), 12 (dust `window=32; level=40;
linker=1`) and 30 (windowmasker, default options); `b5` has the second dust as its 11; `k5` has 100 (`mydust`) and 101
(`mywm`); `p5` has the dust of `-parse_seqids` ids as 11; `nm5` has no mask data; `xb4` is a mask column without its
little-endian `.nac`, which LOSAT refuses for a search (NCBI reads its ranges byte-reversed, M/DECISIONS 9); `zz5`
(review 1 of M4a-2a, F2) holds the same subjects as `t1`-`t5` with the second dust alone (its 11), so that in the list
`p5 zz5` the algorithm 11 is `p5`'s dust and `zz5` lacks it: NCBI reads no mask of `zz5` when `-seqidlist`
(`ids_s1s2s3.txt`) searches `p5`'s sequences only, and LOSAT refuses the search only where it would read one. The seqid
lists `ids_s1.txt`, `ids_s1s2s3.txt` and `ids_s3s5.txt` hold those local ids, one per line. The rows
also use `../seqdb/db/mask_nucl_colon_id` (`-mask_id c:id`, stored with 0x01 for the colon),
`../seqdb/db/mask_nucl_mv` (two volumes, dust 11 and windowmasker 30) and `../fasta/outfmt11/arch_empty.fna`
(an empty query).

The edge databases hold hand-made masks of `s5` (local id 5, 1200 letters) and `s4` (local id 4, 300 letters) in
ASN.1 text (`edge_<case>.asnt`, the survey's `scripts/mkedge.py` form: `algo-program dust`, `algo-options "edge
<case>"`, one `packed-int` per sequence, `from`/`to` inclusive): `unsorted` (600-699, 100-199), `overlap` (100-299,
200-399), `adjacent` (100-199, 200-299), `ends` (0-99, 1100-1199), `tiny` (301-301, 500-502, 703-705), `nested`
(100-499, 200-299), `many` (25 masks of 5 letters every 37 from 150), `head` (0-99), `tail` (1000-1199), `whole5`
(0-1199) and `whole4` (`s4` 0-299, `s5` 400-449). makeblastdb stores each sequence's masks in the order given, so the
searches meet unsorted and overlapping lists:

```
makeblastdb -in subj.fna -dbtype nucl -out edge1 -title "edge masks 1" -blastdb_version 4 \
  -mask_data edge_unsorted.asnt,edge_overlap.asnt,edge_adjacent.asnt,edge_ends.asnt,edge_tiny.asnt
makeblastdb -in subj.fna -dbtype nucl -out edge2 -title "edge masks 2" -blastdb_version 4 \
  -mask_data edge_nested.asnt,edge_many.asnt,edge_head.asnt,edge_tail.asnt,edge_whole5.asnt,edge_whole4.asnt
```

`edge1` has the algorithms 11 to 15 in that order, `edge2` 11 to 16.

Review 2 of M4a-2a added damaged copies of `a5` and alias files over `p5 zz5`:

```
mkdir dmg dmg3 && cp a5.* dmg/ && cp a5.* dmg3/
truncate -s 360 dmg/a5.nac dmg/a5.nab
for f in dmg3/a5.nac dmg3/a5.nab; do printf '\x00\x00\x10\x00' | dd of=$f bs=1 seek=8 conv=notrunc; done
```

`dmg/a5` has mask data files cut inside the blob of `s1` (a range past the end of the data file: NCBI's
`SEQDB_FILE_ASSERT`), `dmg3/a5` a first blob whose algorithm 11 states 4096 pairs (`CBlastDbBlob::x_ReadRaw: hit end
of data`); NCBI's search reports both as `BLAST engine error: Database memory map file error`, exit status 3. The alias
files `zr_t2.nal`, `zr_p5.nal` and `zr_t1.nal` give `DBLIST p5 zz5` with the OID ranges 7-7 (`t2` alone, no mask
data), 3-5 (`s3`-`s5`) and 1-6 (`s1`-`s5` and `t1`, which has mask data that `zz5`'s volume reads without the
algorithm 11 of the list): NCBI reads masks of `zz5` only in the last.

M4a-2b (`-db_hard_mask`, line NP) added `edge3` (s5's one-letter mask 1001, `edge_short.asnt`: a last mask shorter
than the two letters before its end that the last chunk starts with, which LOSAT refuses) and four alias files that
leave out the sequences whose mask runs to their end (`a5`'s and `k5`'s `s4`, `mask_nucl_mv`'s `m04`, OID 3): `zh_a5.nal`
and `zh_k5.nal` (OIDs 1-3, `s1`-`s3`), `zh_mv_a.nal` (`../../seqdb/db/mask_nucl_mv`, OIDs 1-3: `m01`-`m03`) and
`zh_mv_b.nal` (OIDs 5-8: `m05`-`m08`, the second volume):

```
makeblastdb -in subj.fna -dbtype nucl -out edge3 -title "edge masks 3" -blastdb_version 4 -mask_data edge_short.asnt
```

`edge_short.asnt` is `edge_tail.asnt` with `algo-options "edge short"` and `from 1001, to 1001`.

The review fixes of M4a-2b (ad-M4a-6) added `edge4` and `edgew`. `edge4` holds two masks of `s5` with an empty mask
at 0 first (`from 0, to 4294967295`, which makeblastdb stores as `[0, 0)`): algorithm 11 (`edge_e0tail.asnt`, then
1000-1199: the chunk after the empty mask starts at 0 and the next mask runs to the end, refused; review F1) and 12
(`edge_e0mid.asnt`, then 500-599: searched). `edgew` holds four sequences of 3 to 6 letters (`wb.fna`, `w3`-`w6`) whose
mask runs to their end (`edge_wb.asnt`: 1-2, 2-3, 3-4 and 3-5), searched alone through `zw_s3.nal`, `zw_s4.nal` and
`zw_s5.nal` (OIDs 1, 2 and 3) with the query `qw.fna` at words 4, 5 and 7 (review F2: NCBI scans every BLASTN
subject, and its scan of the whole sequence reads a word when the sequence has at least the word's letters):

```
makeblastdb -in subj.fna -dbtype nucl -out edge4 -title "edge masks 4" -blastdb_version 4 -mask_data edge_e0tail.asnt,edge_e0mid.asnt
makeblastdb -in wb.fna -dbtype nucl -out edgew -title "edge masks word" -blastdb_version 4 -mask_data edge_wb.asnt
```

The second review fixes of M4a-2b (ad-M4a-6, 2026-11-15) added `edge5`: last masks shorter than the letters before their
end that the final chunk starts with, refused only where NCBI's merge after that chunk can take an alignment of an earlier
chunk by the overlap it reads past its list of ranges (review 2 F1). Algorithm 11 (`edge_ov.asnt`: `s5`'s one-letter
masks 300 and 302; the chunk between them scans no word) and 12 (`edge_em.asnt`: 700-701, then a mask of no letters at
702, `from 702, to 701`) are searched; 13 (`edge_ovr.asnt`: 301 and 302; the chunk 0-301 ends after the final chunk's
offset 300) is refused; 14 (`edge_fw.asnt`: `s4`'s mask 289; the final chunk 288-300 is scanned from 290) is searched at
words of 11 and 28 letters and refused at blastn-short's 7:

```
makeblastdb -in subj.fna -dbtype nucl -out edge5 -title "edge masks 5" -blastdb_version 4 -mask_data edge_ov.asnt,edge_em.asnt,edge_ovr.asnt,edge_fw.asnt
```

M4a-2c (line NP, 2026-11-15; PD-LOSAT-NCBI-DEFECTS exception 13: with `-db_hard_mask`, a sequence whose first mask
runs to its end is searched before the mask at a scanned word of 11 or more) added four databases. `edge6` holds the
near inputs of the rows on which NCBI BLAST+ 2.17.0 crashes: algorithm 11 (`edge_whole4n.asnt`) is `edge2`'s 16 with
`s4`'s mask one letter shorter (0-298), 12 (`edge_e0tailn.asnt`) is `edge4`'s 11 with the mask after the empty one one
letter shorter (1000-1198). `mvn` holds `../../seqdb/mask_nucl.fna` with `mask_nucl_mv`'s dust (algorithm 11, from
`../../seqdb/expected/mask_nucl_mv.masks.tsv`) and `m04`'s mask one letter shorter (`mvn_dust.asnt`: 300-388, one
volume; a search's numbers and rows are those of the two volumes). `edge7` (`tl.fna`, queries `q7.fna`) holds four
sequences of the M4a-2c probes with tail masks (`edge_tl.asnt`, algorithm 11): `x1`-`x3` of 916, 326 and 788 letters
whose last 1, 2 and 3 letters are masked (queries that match to the end: the traceback reads the whole mask as `B`, so
no alignment reaches the last letter, while in the near input of `edge_tln.asnt`, algorithm 12, each mask one letter
shorter and `x1` unmasked, the alignments reach it) and `x4`, a short subject (74 letters, mask 55-73). `edge8`
(`ts.fna`, queries `q8.fna`) holds `y1` (37 letters, mask 12-36) and `y2` (1877 letters, mask 1682-1876) whose
queries hold only 12 and 17 letters before the masks, where NCBI's scan past the chunk finds words across the masks'
start (`edge_ts.asnt`, algorithm 11) that its normal chunks of the near input (`edge_tsn.asnt`, 12) do not: the rows
of `edge8`'s 11 expect the near input's output (`ncbi-near:` in the manifest). The masks of `edge7` and `edge8` name
the sequences by number (`local id N`), as the other edge files do:

```
makeblastdb -in subj.fna -dbtype nucl -out edge6 -title "edge masks 6" -blastdb_version 4 -mask_data edge_whole4n.asnt,edge_e0tailn.asnt
makeblastdb -in tl.fna -dbtype nucl -out edge7 -title "edge masks 7" -blastdb_version 4 -mask_data edge_tl.asnt,edge_tln.asnt
makeblastdb -in ts.fna -dbtype nucl -out edge8 -title "edge masks 8" -blastdb_version 4 -mask_data edge_ts.asnt,edge_tsn.asnt
makeblastdb -in ../../seqdb/mask_nucl.fna -dbtype nucl -out mvn -title "mask_nucl_mv dust near" -blastdb_version 4 -mask_data mvn_dust.asnt
```

The O1 follow-up of M4a-2c (2026-11-15, `M/m4a2c/O1_SURVEY.md` of line NP) added `edge9` and `edge10`, from the survey's
probes `co` and `rp`. `edge9` (`tc.fna`, query `q9.fna`) holds `c1` (620 letters, mask 20-619 in `edge_tc.asnt`, algorithm
11; 20-618 in `edge_tcn.asnt`, 12) and then `c2` (no mask), which holds the query's first 300 letters on the diagonal of
`c1`'s masked copy: NCBI's search of `c1`'s tail drops `c2`'s row in the following subject (always at one thread, in some
runs at two and four). `edge10` (`tr.fna`, query `q10.fna`) holds `r1` (900 letters) with two copies of the query inside the
mask 20-899 (`edge_tr.asnt`, 11; 20-898 in `edge_trn.asnt`, 12), on which NCBI's interval tree runs out of memory and NCBI
crashes at words of 11 and more. The rows of their algorithm 11 expect NCBI's output of algorithm 12 (`ncbi-near:`):

```
makeblastdb -in tc.fna -dbtype nucl -out edge9 -title "edge masks 9" -blastdb_version 4 -mask_data edge_tc.asnt,edge_tcn.asnt
makeblastdb -in tr.fna -dbtype nucl -out edge10 -title "edge masks 10" -blastdb_version 4 -mask_data edge_tr.asnt,edge_trn.asnt
```

## `dbmaskp/`: database masks of BLASTP and BLASTX searches (line NP, series M, M4b)

Rows `db.pmask.*` (`blastp.pmask.tsv`, `blastx.pmask.tsv`: `-db_soft_mask`, `-db_hard_mask`). The inputs are the probe
inputs of the M4b survey (`ncbi-parity-20261019/M/m4b/probe/in`, written by its `scripts/gen.py`, seed 20261120):
`prot.faa` (seven proteins: `p1` with a Q block and an SG block, `p2` random, `p3` with an EK head and a K tail, `p4`
all GS, `p5` random for the hand masks, `p6` a homolog of `p1`, `p7` with a PA block), `proth.faa` (the same without
`p4`, whose seg mask covers it whole), the protein queries `qp.faa` (`qp_all.fa`) and the nucleotide queries `qx.fna`
(`bx_all.fa`), and the hand masks of `p5` `edge_*.asnt` (`pedge_*.asnt`, ASN.1 text, `local id 5`, algorithm seg).
Made with NCBI BLAST+ 2.17.0 from `dbmaskp/` (`BLAST_USAGE_REPORT=false`; the script is
`ncbi-parity-20261019/M/m4b/ws/fixtures.sh`):

```
segmasker -in prot.faa -infmt fasta -outfmt maskinfo_asn1_bin -out seg.asnb
segmasker -in prot.faa -infmt fasta -outfmt maskinfo_asn1_bin -window 8 -locut 1.8 -hicut 2.1 -out seg8.asnb
segmasker -in proth.faa -infmt fasta -outfmt maskinfo_asn1_bin -out segh.asnb
segmasker -in proth.faa -infmt fasta -outfmt maskinfo_asn1_bin -window 8 -locut 1.8 -hicut 2.1 -out segh8.asnb
makeblastdb -in prot.faa -dbtype prot -out ps5 -title "seg masks v5" -mask_data seg.asnb,seg8.asnb
makeblastdb -in proth.faa -dbtype prot -out ph5 -title "seg masks v5 without p4" -mask_data segh.asnb,segh8.asnb
makeblastdb -in proth.faa -dbtype prot -out ph4 -title "seg masks v4 without p4" -blastdb_version 4 -mask_data segh.asnb,segh8.asnb
makeblastdb -in proth.faa -dbtype prot -out phmv -title "seg masks, volumes" -max_file_sz 600B -mask_data segh.asnb
for c in mid head adjacent gap2 tiny neartail two_tail tail unsorted; do
  makeblastdb -in prot.faa -dbtype prot -out pe_$c -title "edge $c" -mask_data edge_$c.asnt
done
makeblastdb -in prot.faa -dbtype prot -parse_seqids -out pl3a -title "parsed ids, p5 masked in the middle" -mask_data l3_mid.asnt
makeblastdb -in prot.faa -dbtype prot -parse_seqids -out pl3b -title "parsed ids, p5 masked at the head" -mask_data l3_head.asnt
blastdb_aliastool -dblist "ph5 phmv" -dbtype prot -out pal -title "alias of ph5 and phmv"
python3 ../make_dbmaskp_pbh.py --ncbi-only WORK $NCBI_BIN .   # pbh.faa, edge_pbh.asnt, qbh.fna, qbh.faa, pbh
makeblastdb -in pshort.faa -dbtype prot -out pshort -title "short pieces between masks" -mask_data edge_short.asnt
python3 - <<'PY'   # prot_p4x.faa, prot_p5x.faa: prot.faa with p4[119], p5[399] stored as X (the near inputs' freed letters)
def put(src, dst, name, pos):
    recs, cur = [], None
    for line in open(src):
        if line.startswith('>'):
            cur = [line, '']; recs.append(cur)
        else:
            cur[1] += line.strip()
    with open(dst, 'w') as f:
        for head, seq in recs:
            if head[1:].split()[0] == name:
                seq = seq[:pos] + 'X' + seq[pos + 1:]
            f.write(head + '\n'.join(seq[i:i + 60] for i in range(0, len(seq), 60)) + '\n')
put('prot.faa', 'prot_p4x.faa', 'p4', 119)
put('prot.faa', 'prot_p5x.faa', 'p5', 399)
PY
makeblastdb -in prot_p4x.faa -dbtype prot -out ps5n -title "seg masks v5, p4 one shorter" -mask_data near_ps5.asnt
makeblastdb -in prot_p5x.faa -dbtype prot -out pe_tailn -title "edge tail, one shorter" -mask_data edge_tailn.asnt
makeblastdb -in prot.faa -dbtype prot -out pe_e0tail -title "edge e0tail" -mask_data edge_e0tail.asnt
makeblastdb -in prot_p5x.faa -dbtype prot -out pe_e0tailn -title "edge e0tail, one shorter" -mask_data edge_e0tailn.asnt
rm -f *.pjs
```

The review of PR 1 added `pl3a` and `pl3b` (parsed Seq-ids; `l3_mid.asnt` and `l3_head.asnt` are `edge_mid.asnt` and
`edge_head.asnt` with `local str "p5"` and one algorithm text, so that the two databases share the Seq-id `p5` under
different masks), the alias file `pal`, and `pbh` with the blastx query `qbh.fna` and the blastp query `qbh.faa` (the
protein that `qbh.fna` back-translates): subjects that hold a weaker copy of a query stretch, a still weaker one starting
a little before it, a hard-masked stretch, and a close copy of the stretch, on which `-subject_besthit` after every
chunk (NCBI) and once after the merge differ. `make_dbmaskp_pbh.py` (seed 20261121) draws rounds of 400 such subjects.
With `--ncbi-only` (resume 2 of PR 1, run with NCBI 2.17.0 alone) it keeps the first three of a round where NCBI's rows
with `-subject_besthit` hold fewer alignments than its rows without the option filtered once, and the first three where
blastp's do (round 0: blastx s1, s2, s4, s6 and blastp s4, s6 of the six differ so); with OLD and NEW (LOSAT before
and after the fix) it keeps the first three where those two builds differ.

`ps5`, `ph5` and `ph4` have the algorithms 21 (seg, defaults) and 22 (seg `-window 8 -locut 1.8 -hicut 2.1`); `phmv`
(several volumes) and the `pe_*` databases have 21 only. `ps5` keeps `p4`, masked whole, and `pe_tail` has a masked
tail: with `-db_hard_mask` both are searched over the part before the mask (the Owner's answer Q1 = B of M4b,
PD-LOSAT-NCBI-DEFECTS exception 21, M4b-3), and their rows hold NCBI's run of the near input where NCBI's own run
crashes or differs from it: `ps5n` (`near_ps5.asnt`: `ps5`'s algorithm 21 written out by `segmasker -outfmt interval`,
with `p4`'s mask one letter shorter, [0, 119)) and `pe_tailn` (`edge_tailn.asnt`: [300, 399)). `pe_e0tail`
(`edge_e0tail.asnt`: an empty mask at 0, `from 0, to 4294967295`, which makeblastdb stores as [0, 0), then [300, 400))
is searched the same way, as BLASTN's `edge4`; its near input is `pe_e0tailn` ([0, 0) and [300, 399)). The near
inputs store the letter that the shorter mask frees as `X` (`prot_p4x.faa`, `prot_p5x.faa`), so that it stays masked in
the alignments and the composition-based statistics, as LOSAT reads the masked letters. `ph5`, `ph4` and
`phmv` are the other hard-mask databases; `pe_unsorted` (masks `[250, 280)` then `[100, 130)` on `p5`) is refused because its final range `[130, 400)` overlaps the earlier range `[0, 250)` across NCBI's out-of-bounds overlap read (`LastRangeOverlap`), while `pe_unsorted_mid` (`edge_unsorted_mid.asnt`, adding trailing mask `[320, 340)` on `p5`) is searched and merged across its overlapping middle parts.

`pshort` (resume 2 of PR 1, 2026-11-21; `pshort.faa`, `edge_short.asnt`, `qshort.faa`, `qshort.fna`, written by
`ncbi-parity-20261019/M/m4b/probe3/make.py`, seed 20261121) holds four copies of one random protein without `W` but for
a run of six `W` at 60-65, under hand masks (algorithm 21, local ids 1 to 4): `s1` [30, 60) and [62, 90), which leave the
piece `WW` before a masked `W`; `s2` [30, 60) and [63, 90), the piece `WWW`; `s3` [30, 60) and [60, 90), touching masks;
`s4` [1, 10), a first piece of one letter. The query `qshort.faa` (and its back-translation `qshort.fna`) holds one
`WWW`. NCBI's one-hit scan (`-window_size 0`) aligns that `WWW` with `s2`'s piece only: it reads no word of a hard piece
shorter than the word (aa_ungapped.c:762-766, no raise of the range's end), where a word read at the piece's start
would have given `s1` the same alignment; with `-db_soft_mask` it reads no word of `s4` at all, whose first scan range
is shorter than the word. The rows `*.w0.*` of `pe_tiny`, `pe_gap2` and `pe_adjacent` search the hand masks of `p5`
with pieces of two and no letters the same way. The rows `*.ungapped.*` of BLASTP (restored after dev's BLASTP
`-ungapped`, #1420, and `ps5`/`ph5` with seg masks) search each hard piece's ungapped hits and merge them as the
gapped pieces are merged.

`ov_*` and `ov_atha` (M4b-3b, 2026-11-22; overlapping hard masks, rows `db.pmask.{bp,bx}.hard.ov_*`): databases whose masks
overlap, so that `-db_hard_mask` searches an inverted range (a chunk of negative length: a mask that starts before the
previous one ends). `../../make_dbmaskp_ov.py` (seeds 20261121 and 20261122, the letters and masks of the probes of
`ncbi-parity-20261019/M/m4b3/probe/make_p1.py` and `M/m4b3b/probe/make_p2.py`) writes `ov_<shape>.faa` and `ov_<shape>.asnt`
(ASN.1 text, algorithm seg, `local id N`, N the order of the subject) and the queries `qov1.faa`/`qov1.fna` (probe 1: `e3`,
`e3c`, `g3`, `nest`, `big`) and `qov2.faa`/`qov2.fna` (probe 2: `s2`, `tl`, `r37`, `r36`, `nb`, `lk`; a random protein with one `WWW`
and its back-translation for BLASTX); each shape is one subject of 240 random letters without `W` but for the `W` runs named
in the script's header (`ov_lk`: two subjects), and the database is made as the `pe_*`:

```
python3 ../../make_dbmaskp_ov.py --ncbi-bin /home/kawato/micromamba/bin   # = for each shape X:
makeblastdb -in ov_X.faa -dbtype prot -out ov_X -title "overlapping masks X" -mask_data ov_X.asnt && rm -f ov_X.pjs
python3 ../../make_dbmaskp_ovatha.py --atha ATHA_FAA --ncbi-bin /home/kawato/micromamba/bin   # ov_atha, qova.faa, qova.fna
```

`ov_e3` (masks [40,60) [55,70), `WWW` at 60 and 70: NCBI's two-hit scan pairs the word at 70 with the stale diagonal entry of
the word at 60) and its control `ov_e3c` (touching masks [60,70), the same letters), `ov_g3` (two consecutive inverted chunks;
NCBI's gapped two-hit BLASTP search of it never ends: the seed of the chunk of length -5 goes into an interval tree whose
subject bounds that length sets, which splits its nodes without end, so those runs are rejection rows), `ov_nest` (a mask
inside the previous one), `ov_big` (overlap 60 > the window 40), `ov_s2` (an inverted chunk, then a chunk of 2 letters shorter
than the word: the seed of its one word, read from the stored letters past the chunk, extended with the chunk's length; NCBI
writes the same rows in every run), `ov_tl` (`ov_s2`'s letters with the masks [65,240) then [55,64): a mask that runs to the
end after the chunk from the start, with a mask stored after it, which LOSAT refuses before the search), `ov_wpe` (A, of 100
letters with masks [10,60) [20,99) [30,40), whose one word at 99 covers A's sentinel and B's first letter, then B; searched
for `qov2.faa` and for `qwpe.faa`, `qov2.faa`'s protein with `W-W`, whose `-` the FASTA reader drops), `ov_r37` and
`ov_r36` (overlaps 37 = window - word and 36), `ov_nb` (consecutive inverted chunks with different words) and `ov_lk` (two
subjects, A with masks [40,200) [60,238): diagonal entries that outlive A reach B, 98 positions past A's end, 137 in the
one-hit scan (`-window_size 0`); NCBI's rows of B depend on the thread order). LOSAT searches B with A's entries out of reach
(PD-LOSAT-NCBI-DEFECTS exception 29, the Owner's answer Q5 = B of M4b, 2026-11-22; it refused `ov_lk` before). At the default
NCBI's rows are those of the near input `ov_lkn`; the rows at `-evalue 1000` and `-ungapped` expect NCBI's run of `ov_lkn`
(`ncbi-near:`, rows `.hard.near.ov_lkn.*`): `make_dbmaskp_ov.py` (`near_db`) writes `ov_lkn.faa` (A, a spacer of 240 `X`, which
no word of these queries hits, as they hold no `X`, then B; at least as long as the walk's margin less the window, `spacer_length`, here the database's average
length) and `ov_lkn.asnt` (A's and B's masks, `local id` renumbered), and the alias `ov_lkn.pal` over the volume `ov_lknv` keeps
`ov_lk`'s NSEQ, LENGTH, STATS_NSEQ and STATS_TOTLEN, so that NCBI's statistics are `ov_lk`'s. At `-window_size 0` NCBI's
one-thread search starts B 98 below 0, on the entries that no sequence wrote, as LOSAT's does (fix round 2 of M4b-3b,
DECISIONS 55 of series M), so those rows expect NCBI's own bytes; the near input `ov_lkx` (`blank_db`: A's letters all `X`, the
lengths and masks the same, so NCBI's offsets too) gives B's rows the same (rows `.hard.near.ov_lkx.21.w0.6`):

```
makeblastdb -in ov_lkn.faa -dbtype prot -out ov_lknv -title "overlapping masks lk" -mask_data ov_lkn.asnt && rm -f ov_lknv.pjs
printf 'TITLE overlapping masks lk\nDBLIST ov_lknv\nNSEQ 2\nLENGTH 480\nSTATS_NSEQ 2\nSTATS_TOTLEN 480\n' > ov_lkn.pal
makeblastdb -in ov_lkx.faa -dbtype prot -out ov_lkx -title "overlapping masks lk" -mask_data ov_lkx.asnt && rm -f ov_lkx.pjs
```

`ov_zt` and `ov_ztl` (fix round 2 of M4b-3b, review 2's probe `M/m4b3b/review/probe_zt`, seed 20261123; rows
`db.pmask.{bp,bx}.hard.ov_zt*`): A (`ov_zt`: 5 `X`; `ov_ztl`: 100), which stores no entry, then B (240 letters, masks [10,100)
[20,110): chunks 10, -80 and 130, a one-hit walk 70 below its start); the query `qzt.faa` (`qzt.fna` its back-translation)
holds B's letters 110-121 at 18. NCBI's one-thread search starts B at 5 in `ov_zt`, where its walk meets the entries that no
sequence wrote, and at 100 in `ov_ztl`, where it does not; `ov_zto.pal` is an alias over `ov_zt` of its OID 2 alone (FIRST_OID 2,
LAST_OID 2), where B is the first searched sequence. Made as the other shapes (`make_dbmaskp_ov.py`, the alias by its
`main`).

`ov_th10`, `ov_thm20`, `ov_th10f` and `ov_thm20f` (fix round 3 of M4b-3b, review 3's probe `M/m4b3b/review/probe_r3`,
`probe5` of `make_dbmaskp_ov.py`, no draw of its own; rows `db.pmask.{bp,bx}.hard.ov_th*`): A (430 `X`, or 400 in the `thm20`
forms; masks [10,300) [20,310)), which stores no entry and whose two-hit walk goes back, then B (`ov_zt`'s B with the query's
letters 18-29 at 3, or in the `f` forms its letters 20-24, one run of three word hits; no masks). NCBI's one-thread search
starts B on a new table at 10 (`thm20`: -20), within the window of the entries that no sequence wrote (below them at -20).
The rows of `qzt.faa` / `qzt.fna` (one query) are NCBI's one-thread bytes, and LOSAT gives them at every thread count
(NCBI's own runs at 4 threads can differ: `ov_thm20f` gave 4 rows instead of 10); `q1q.faa` / `q1q.fna` (q1, 60 letters,
then `qzt`'s query) are two NCBI query batches at `BATCH_SIZE=50` and one by default, and q's rows differ between the two in
NCBI's runs (BLASTP: 5 and 4 rows of q in `ov_th10`), as NCBI searches each batch alone, its queries counted from the batch's
start: the rows `.q1q.` (and `.q1q.b50.`) check both batchings, and `LOSAT/tests/blastp_prelim_blocks.rs` runs them with
LOSAT_X_BPQBLOCK 0 and 1 too.

The other batch rows of BLASTP (fix round 4 of M4b-3b, review 4's L2, `probe6` of `make_dbmaskp_ov.py`): `q1q.faa` on
`ov_s2` and `ov_nb` (sequences kept apart because their walks read back; q's rows 1 and 3, 2 and 4 in one batch and in two),
`ov_zt` and `ov_ztl` with `-window_size 0` (the one-hit rings; q1's rows 15 and 14, and 22 in two batches of `ov_ztl`);
`q4.faa` (q1, q, q1b, qb: three batches at `BATCH_SIZE=50`, of 60, 108 and 48 letters) on `ov_th10`, `ov_s2` and `ov_zt`
(`-window_size 0`), which LOSAT_X_BPQBLOCK=120 searches in two blocks, the first of two batches; and `qbig10000.faa` (a
random query of 10,000 letters without `W`, seed 20261125, then q) on `ov_th10`, two batches at BLASTP's default batch
size (q's rows 5, as in a batch of its own). All are NCBI's one-thread bytes; `blastp_prelim_blocks.rs` runs every
`.q1q.`, `.q4.` and `.qbig10000.` row with LOSAT_X_BPQBLOCK unset, 0, 1 and 120 at 1 and 4 threads and reads from
LOSAT_X_REACH that the blocks ran exactly where an arm plans two or more.

The batch rows of BLASTX (line NP item M4b-3b2, decision 57 of series M; `qfc.fna` of `make_dbmaskp_ov.py`): 10,002 `A`,
whose frames SEG masks whole (no word), then the query `cand` (75 letters, `M/m4b3b2/scripts/find_fx.py` candidate 1 of
seed 1, back-translated with seed 20261125), on `ov_th10`: one NCBI query batch at `BATCH_SIZE=30000` (rows
`db.pmask.bx.hard.ov_th10.qfc.b30000.*`: 18 rows of `cand`, 20 with `-ungapped`), two at the default batch size
(`.qfc.21.e1000.6`: 19, `cand` first in its batch; the `.err` file holds NCBI's warning for the filler), and the search
without masks (`db.pmask.bx.none.ov_th10.qfc.b30000.*`: 5 rows). A word of `cand`'s first frame near
B's start reads the entries of B's new table at `cand`'s offset in the batch, so BLASTX, which searches a batch in units
of 10,002 letters, searches the whole batch as one unit where the walk keeps a sequence apart
(`blastx::query_setup::unit_ranges`); the units wrote 19 and 21 rows at `BATCH_SIZE=30000` before.

`ov_m1` (fix round 4 of M4b-3b, review 4's L1 and its database `M/m4b3b/review/probe_r4/m1`, `probe6`, no draw of its
own; rows `db.pmask.{bp,bx}.hard.ov_m1.*`, `qzt.faa` / `qzt.fna`): 600 subjects `s0` to `s599`, each one `X` but `s62`
(5,000 `X`, masks [10,4990) [20,4995): its walk goes about 4,955 back), `s63` (P, 50 `X` without masks, the last of the
first 64 subjects, which NCBI's one-thread search starts on a new table below the entries that no sequence wrote), `s64`
(5,000 `X`) and `ov_zt`'s B without masks at `s128`, `s192`, ..., `s512`, the first subject of each later group of 64.
BLASTX at two threads or more in waves of 64 subjects per worker (LOSAT_X_BXSUBJFLOW=0) or in tasks of 64 subjects
(LOSAT_X_BXTASKRES=0) searches one of those B right after P on P's table, so its rows are NCBI's only where P's search
moves the offset past those entries; `LOSAT/tests/blastx_subject_flow.rs` runs the two BLASTX rows so at 2 and 4
threads (before that move, CI's build of 5fcc98420 lost the rows of one to four B there). Made as the other shapes
(`makeblastdb -in ov_m1.faa -dbtype prot -out ov_m1 -title "overlapping masks m1" -mask_data ov_m1.asnt`).

6 of `ov_atha`'s 40 proteins (AT1G02550.1, AT1G02800.1, AT1G04080.2, AT1G04080.5, AT1G06760.1, AT1G09460.1) scan below
their starts or leave diagonal entries past the next subject's start in the one-hit scan, which LOSAT refused before
exception 29 (decision 52); NCBI's rows of `ov_atha` at `-window_size 0` equal those of its near input with a spacer of `X`
at each of the six boundaries (at 1 and 4 threads, BLASTP and BLASTX; `ncbi-parity-20261019/M/m4b3b/Q5B_PROGRESS.md`), so
they are `ncbi` rows. `ov_athaw` (`make_dbmaskp_ovatha.py` too: the 34 other proteins, `segmasker` and `makeblastdb` as for
`ov_atha`) has the one-hit rows `.ov_athaw.21.w0.6`. NCBI BLAST+ 2.17.0 gave the same stdout bytes at 1 thread twice and at 4 threads for every
frozen row. `ov_atha` holds 40 proteins of the A. thaliana TAIR10 set (150-600 letters) whose
`segmasker` masks (`-outfmt maskinfo_asn1_bin`, algorithm 21) overlap: the first ten by name with two or more consecutive
overlaps, the first five of the rest with a nested mask and then the first with an overlap up to 40, none with a mask that
reaches the last letter (`make_dbmaskp_ovatha.py` has the rule); `qova.faa` is the four with the most overlaps and `qova.fna`
their back-translation (seed 20261122). The rows run the default two-hit search, `-evalue 1000`, `-window_size 0` and
`-ungapped -comp_based_stats 0 -evalue 1000`, outfmt 6 with the long field list, and `ov_atha` also outfmt 0 at the default.

## `dbmask/past/`, `dbmaskp/past/`: database masks past the end of a sequence (line ANONMEM)

Rows `db.maskpast.*` (`<program>.maskpast.tsv` of BLASTN, TBLASTN, TBLASTX, BLASTP and BLASTX: `-db_soft_mask`, BLASTN also
`-db_hard_mask`). `make_dbmask_past.py` (seed 20261226) writes the sequences, the databases, the queries and the alias
files, and its docstring lists each sequence's masks. It also writes the smaller databases `dbmask/past_first/`,
`dbmask/past_onehit/`, `dbmask/past_end/`, `dbmask/past_greedy/`, `dbmask/past_short/`, `dbmask/past_next/`,
`dbmaskp/past_first/` and `dbmaskp/past_before/`, each with its own seed. makeblastdb refuses such masks, so the script
changes them in the finished `.nac`, `.nab`, `.pac` and `.pab` files. A new run changes the dates in the `.naa`, `.nin`,
`.paa` and `.pin` files only. Made with NCBI BLAST+ 2.17.0:

```
python3 -I LOSAT/tests/db_search/make_dbmask_past.py $NCBI_BIN
```

## `dbmaskt/`: database masks of TBLASTN and TBLASTX searches (line NP, series M, M4b PR 2)

Rows `db.tmask.*` (`tblastn.tmask.tsv`, `tblastx.tmask.tsv`: `-db_soft_mask`, `-db_hard_mask`). The inputs are written by
`ncbi-parity-20261019/M/m4b/scripts2/gen_fix2.py` (seed 20261121): `nucl.fna` (four subjects: `t1`, 1,500 bases with a
60-base CA repeat at 600 and a 30-base poly-A at 1100; `t2`, `t1`'s bases 300-1199 with 8 % substitutions; `t3`, 6,000
bases with an 80-base CA repeat at 2500 and a 50-base GT repeat at 4800, long enough for the traceback's partial fetch;
`t4`, 1,200 random bases for the hand masks), `nuclf.fna` (the same and `t5`, 300 bases of `GA`, which dust masks whole),
the TBLASTN queries `qn.faa` (translations, with 10 % substitutions, of stretches that cross the masks in plus and minus
frames) and the TBLASTX queries `qx.fna` (stretches with 8 % substitutions, both strands), and the hand masks of `t4`
(`hedge_<case>.asnt`, `local id 4`, from/to inclusive): `mid0` (300-389), `mid1` (301-390), `mid2` (302-391), `adjacent`
(600-699, 700-799), `overlap` (600-749, 700-799), `mid` (300-389, 900-959), `unsorted` (600-699, 300-389), `head`
(0-99), `tail` (1000-1199) and `near` (1000-1197). Made with NCBI BLAST+ 2.17.0 from `dbmaskt/` (`BLAST_USAGE_REPORT=false`;
the script is `ncbi-parity-20261019/M/m4b/ws2/fixtures.sh`):

```
dustmasker -in nucl.fna -infmt fasta -outfmt maskinfo_asn1_bin -out dust.asnb
dustmasker -in nucl.fna -infmt fasta -level 10 -outfmt maskinfo_asn1_bin -out dust10.asnb
dustmasker -in nucl.fna -infmt fasta -parse_seqids -outfmt maskinfo_asn1_bin -out dust_p.asnb
dustmasker -in nuclf.fna -infmt fasta -outfmt maskinfo_asn1_bin -out dustf.asnb
makeblastdb -in nucl.fna -dbtype nucl -out tm5 -title "dust masks v5" -mask_data dust.asnb,dust10.asnb
makeblastdb -in nucl.fna -dbtype nucl -out tb5 -title "dust level 10 only" -mask_data dust10.asnb
makeblastdb -in nucl.fna -dbtype nucl -out tm4 -title "dust masks v4" -blastdb_version 4 -mask_data dust.asnb,dust10.asnb
makeblastdb -in nucl.fna -dbtype nucl -out tp5 -title "dust masks, parsed ids" -parse_seqids -mask_data dust_p.asnb
makeblastdb -in nucl.fna -dbtype nucl -out tmv -title "dust masks, volumes" -blastdb_version 4 -max_file_sz 1600B -mask_data dust.asnb
makeblastdb -in nuclf.fna -dbtype nucl -out tf4 -title "dust masks with t5" -blastdb_version 4 -mask_data dustf.asnb
blastdb_aliastool -dblist "tm5 tb5" -dbtype nucl -out tal -title "tm5 and tb5"
makeblastdb -in nucl.fna -dbtype nucl -out th1 -title "hand masks 1" -blastdb_version 4 \
  -mask_data hedge_mid0.asnt,hedge_mid1.asnt,hedge_mid2.asnt,hedge_adjacent.asnt,hedge_overlap.asnt,hedge_mid.asnt
makeblastdb -in nucl.fna -dbtype nucl -out th2 -title "hand masks 2" -blastdb_version 4 \
  -mask_data hedge_unsorted.asnt,hedge_head.asnt,hedge_tail.asnt,hedge_near.asnt
sed '164s/....$/NNNN/' nucl.fna > nucl_t4n.fna   # t4's bases 1196-1199, which hedge_tailn frees, stored as N
makeblastdb -in nucl_t4n.fna -dbtype nucl -out th2tn -title "hand mask tail, 4 bases shorter" -blastdb_version 4 \
  -mask_data hedge_tailn.asnt
rm -f *.njs
```

`tm5`, `tm4` and `tp5` have the algorithms 11 (dust, defaults) and 12 (dust `level=10`; `tp5` has 11 only); `tb5` has
the second dust alone, as its 11, which the alias `tal` and the list `tm5 tb5` number 12 as `tm5` does; `tmv` (three
volumes: `t1` and `t2`, `t3`, `t4`) and `tf4` have 11. `th1` has the hand masks `mid0`, `mid1`, `mid2`, `adjacent`,
`overlap` and `mid` as 11 to 16, `th2` `unsorted`, `head`, `tail` and `near` as 11 to 14. A mask is mapped to the six
reading frames by its positions divided by 3 (the minus frames from frame -1's length); with `-db_hard_mask` a
sequence whose masks leave NCBI one part of a frame to search, from the frame's start, that stops before the frame's
end (`tf4`'s `t5`, `head` for frame -1, `tail` for frame +1, `near` for frames +2 and +3) is searched over that part
alone (the Owner's answers Q1 = B and Q2 = B of M4b, PD-LOSAT-NCBI-DEFECTS exception 21, M4b-3). TBLASTX's rows of
`tail` and `near`, where NCBI writes an HSP once per seed past the part, hold NCBI's run of the near input `th2tn`
(`hedge_tailn.asnt`: `t4` [1000, 1196), the fewest bases short of the end after which frames +1 to +3 each keep a
letter after the mask; `nucl_t4n.fna` stores the 4 freed bases as `N`, so that they stay masked as LOSAT reads them);
the other rows are NCBI's own, which equal its run of the near input there. Masks that overlap in
start order (`overlap`, `th1.15`) are searched with NCBI's rows (M4b-3c part 2); masks stored out of
the order of their start (`unsorted`, `th2.11`) stay refused.

The review rows of PR 2 (2026-11-21; `db.tmask.*.te.*`, `*.tl.*`, `*.th1.*`, `*.tm5.*.w0.*`, `*.3f`, `*.1a`) read
inputs written by `ncbi-parity-20261019/M/m4b/scripts3/gen_fix3.py` (seed 20261124): `edge.fna` (`e1`, 1,200 bases whose
bases 901-1020 are 40 sense codons of frame +2; `e2`, 1,202 bases, 400 sense codons and `AT`; `e3`, 1,200 bases, and
`e4`, 1,201, the minus strands of 400 sense codons; `e5` to `e8`, 10, 11, 16 and 17 random bases, around the shortest
subjects searched: 11 bases at word size 3, the default of both programs, 17 at TBLASTN's `-word_size 5`), `long.fna`
(`l1`, 7,000 bases with coding stretches at 3000-3599, frame +1, and 5000-5449, frame -1; `l2`, 3,000 bases: longer than
the average, so the traceback fetches parts of `l1`), the TBLASTX queries `qxe.fna`, the TBLASTN queries `qne.faa`, the
PSSM query `pn1.faa` (the PSSM is `../fixtures/pssm/m4b2_pl1.asn.gz`) and the hand masks `hedge3_<case>.asnt` (from/to inclusive below as `[start, end)`):

| `te` | Mask | Case |
|---|---|---|
| 11 `f1` | `e1` [600, 902) | covers the first base of frame +2's residue 300 (review F1) |
| 12 `n47` | `e2` [4, 7) | searched |
| 13 `n1200` | `e2` [1200, 1202) | NCBI crashes (the minus frames start with an empty part); searched as a frame without a mask, the masked bases staying masked (PD-LOSAT-NCBI-DEFECTS exception 27, the Owner's answers Q4 = B and Q6 = B of M4b, M4b-3c; near input `te13n`) |
| 14 `h01`, 15 `h12` | `e3` [0, 1), [1, 2) | NCBI crashes (the plus frames start with an empty part); searched as a frame without a mask, the masked bases staying masked (PD-LOSAT-NCBI-DEFECTS exception 27, the Owner's answers Q4 = B and Q6 = B of M4b, M4b-3c; near input `te14n`, `te15n`) |
| 16 `h23`, 17 `h13` | `e3` [2, 3), [1, 3) | frame -1's part before the mask searched alone (no near input keeps it; NCBI's own rows) |
| 18 `h46`, 19 `h46b` | `e3` [4, 6), `e4` [4, 6) | frames -2 and -3, frame -3: the part before the mask searched alone, as 16 |
| 31 `two` | `e4` [0, 3), [1200, 1201) | NCBI crashes (frame -1 starts with an empty part, then a part before the mask [0, 3)); searched as a frame without a mask, the masked bases staying masked (PD-LOSAT-NCBI-DEFECTS exception 27, the Owner's answers Q4 = B and Q6 = B of M4b, M4b-3c; near input `te31n`), frame -1's part searched alone as 16 |
| 32 `m10` to 35 `m17` | the last 3 bases of `e5` to `e8` | the plus frames' parts before the mask searched alone where the subject is searched (from 11 bases at word size 3, 17 at TBLASTN's `-word_size 5`: row `te.34.w5`), else not searched |
| 36 `s01`, 37 `s1200` | `e3` [0, 1), [600, 700); `e2` [300, 400), [1200, 1202) | searched (near misses of 14 and 13) |

`tl` has 11 (`long`): `l1` [3270, 3330) and [5201, 5251). The two databases were made with:

```
makeblastdb -in edge.fna -dbtype nucl -out te -title "edge masks" -blastdb_version 4 -mask_data hedge3_f1.asnt,\
hedge3_n47.asnt,hedge3_n1200.asnt,hedge3_h01.asnt,hedge3_h12.asnt,hedge3_h23.asnt,hedge3_h13.asnt,hedge3_h46.asnt,\
hedge3_h46b.asnt,hedge3_two.asnt,hedge3_m10.asnt,hedge3_m11.asnt,hedge3_m16.asnt,hedge3_m17.asnt,hedge3_s01.asnt,\
hedge3_s1200.asnt
makeblastdb -in long.fna -dbtype nucl -out tl -title "long masks" -blastdb_version 4 -mask_data hedge3_long.asnt
rm -f *.njs
```

makeblastdb numbers nine algorithms per masking program (dust 11-19), so the masks after the ninth name windowmasker
(31-37); the program only names the algorithm.

The rows of M4b-3c (2026-11-23; `db.tmask.*.hard.te.{13,14,15,31}.*`, `*.hard.tq4.*` and their near rows
`*.hard.near.te{13,14,15,31}n.*`, `*.hard.near.tq4n.*`) read inputs written by `../make_dbmaskt_q4.py` from `edge.fna`:
a mask that leaves a reading frame an empty first part makes NCBI crash in every run (PD-LOSAT-NCBI-DEFECTS exception
27, the Owner's answers Q4 = B of M4b of 2026-11-22 and Q6 = B of 2026-11-23), so each row's expectation is NCBI's
run of its near input, the same database with that short mask dropped and its bases stored as `N` (not the literal
mask removal, which keeps the real bases and gives other rows). The near input is equal to LOSAT's reading only as
long as NCBI's preliminary stage reads no masked residue: makeblastdb stores an `N` as a random base (different from
the real one at every masked position here), which the near input's seed scan and early extensions read, where
LOSAT and NCBI's own runs with a far mask read the real base. The near inputs' bases (`edge_n13.fna`: `e2`'s bases 1200 and 1201; `edge_n14.fna`: `e3`'s base 0; `edge_n15.fna`: `e3`'s
base 1; `edge_n31.fna`: `e4`'s base 1200, its mask [0, 3) kept), with no other mask on a searched sequence (`hedge4_n13`,
`hedge4_n14`, `hedge4_n15`: `e5`'s last 3 bases, a subject no search reads; `hedge4_n31`: `e4` [0, 3)). `tq4` holds
`e3`'s empty mask at 0 (`from 0, to 4294967295`) and [1100, 1200) (`hedge4_q4`); its near input `tq4n` the tail 4 bases
shorter, [1100, 1196), with `e3`'s bases 1196-1199 stored as `N` (`edge_nq4.fna`, `hedge4_nq4`: exception 21's near
input). The TBLASTN queries `qneq4.faa` are 60 residues at each frame end that holds a masked base, the TBLASTX query
`qxeq4.fna` (`x4t`) `e4`'s bases 1001-1200. Each database has the one algorithm 11:

```
python3 ../make_dbmaskt_q4.py . $NCBI_BIN   # writes the files above, then for each of te13n te14n te15n te31n tq4 tq4n:
makeblastdb -in edge_n13.fna -dbtype nucl -out te13n -title "near te 13" -blastdb_version 4 -mask_data hedge4_n13.asnt
makeblastdb -in edge_n14.fna -dbtype nucl -out te14n -title "near te 14" -blastdb_version 4 -mask_data hedge4_n14.asnt
makeblastdb -in edge_n15.fna -dbtype nucl -out te15n -title "near te 15" -blastdb_version 4 -mask_data hedge4_n15.asnt
makeblastdb -in edge_n31.fna -dbtype nucl -out te31n -title "near te 31" -blastdb_version 4 -mask_data hedge4_n31.asnt
makeblastdb -in edge.fna -dbtype nucl -out tq4 -title "empty mask at 0 and a tail" -blastdb_version 4 -mask_data hedge4_q4.asnt
makeblastdb -in edge_nq4.fna -dbtype nucl -out tq4n -title "near tq4" -blastdb_version 4 -mask_data hedge4_nq4.asnt
rm -f *.njs
```

## A database title outside the visible ASCII range (M4a-1b part 5, M4a-1b2)

`title_bad` (version 4, nucleotide): the records of `tests/fasta/outfmt11/arch_s.fna` and `arch_tbn_s.fna`, built by NCBI
BLAST+ 2.17.0 `makeblastdb -dbtype nucl -blastdb_version 4 -title "café db <DEL>"` (the title holds the bytes 0xC3 0xA9 and
0x7F). The rows `db.dbtitle.*` (BLASTN and TBLASTN, outfmt 8 and 9) write the title into each query's Seq-annot (`desc` user
object `Blast Database Title`) with `#` for each such byte, and NCBI posts `Error: (803.7) [blastn]
Seq-annot.desc.E.user.data.E.label.str` / `Bad char [0xC3] in string at line N` (outfmt 9: `at byte N`) / the title for each
byte of each query's document.

`seqannot/` (M4a-1b2): `tdel` (version 5, `-parse_seqids`: `subj_del.fa`, one sequence of 16,800 nucleotides, 84 copies of a
200-nucleotide unit, whose id `lcl|s<DEL>1` makeblastdb stores as `s#1`) and `pbad` (version 4, `pdel.faa`, the protein of
`subj_del.fa`'s first frame, 5,600 letters), both built by NCBI BLAST+ 2.17.0 makeblastdb with `-title "café db <DEL>"`
(`-dbtype nucl -parse_seqids -blastdb_version 5`, `-dbtype prot -blastdb_version 4`); `q2n_del.fa` holds the unit and its
reverse complement as `lcl|q<DEL>1` and `lcl|q<DEL>2`, and `qp.faa` the protein of the unit's first frame (stops as `X`).
The rows `db.dbtitle.blastn.qdel.8` and `db.dbtitle.blastx.qdel.9` write the title and, with `-parse_deflines`, the query ids
with `#` and NCBI's 803.7 message for each byte; fasta_input's `blastp.seqannot_delid_s.*` searches `qp.faa` against
`pdel.faa` (`-subject -parse_deflines`, its id `lcl|p<DEL>1`).

A `pdb` Seq-id whose chain is an INTEGER outside 0-255 without a chain-id (line RG item K4j; rows `db.pdbchain.*`):
`pdbchain/make_pdbchain.py` (run from `LOSAT/` with the directory of NCBI's makeblastdb) writes the version 4 database
`pdbchain/pdbchain` of five sequences without a title, each with a `gb|AB60000<n>.1|` Seq-id and a `pdb` one with the
chain 321, -191, 383, 65 or none, by makeblastdb from `gb|AB60000<n>.1|pdb|1AB<n>|<letter>` and a rewrite of the stored
deflines and of the chain letter in the keys of `.psd`. NCBI's `x_SetTitleFromPDB` reads the chain as
`(unsigned char) m_PDBChain`: `Chain A` for 321, -191 and 65. The gb Seq-id lets NCBI load the sequence for its report.
`pdbchain/pdbonly` (line RG-KB item 12; rows `db.pdbchain.only.*`) holds the same records with the pdb Seq-id alone:
NCBI's data loader looks up the Seq-id of the id's handle, whose chain is the chain's low byte read back as a signed char (65
for 321 and -191, 127 for 383), and serves no sequence where no stored id `Match`es it, so the Bioseq handle of the
report is empty for 321, -191 and 383 (`ParsedSubject::scope_finds_none`): outfmt 0 `Unknown` without links and `no
longer exists in database...alignment skipped`, outfmt 1 to 4 without those subjects, XML the `Hit` and `Hsp` of the
`catch`, the tabular rows of a failed lookup (`sacc`, `saccver` and the default fields: NCBI's null pointer, LOSAT's
refusal; the sequence-reading fields without a subject-block field, such as `sseq`, `qseq`, `btop`, `positive` and
`pident`: NCBI's alignment exception, which LOSAT writes after the rows before it, exit status 255: rows
`db.pdbchain.only.blastp.6sseq`, `.7qseq`, `.10btop` and the other programs' `6sseq` rows; `.6two` and `.7two`
(`pdbchain/q_pdbonly_two.faa`, `-max_target_seqs 1`) write the first query's report before the second query's row
stops; `db.pdbchain.nonly.tblastn.6sseq_minus` reads the letters of a minus-strand row before its frame, so it stops at
the same exception), no outfmt 18 row; `-show_gis` prints a GI that NCBI never set in a description line (refused where a line
of such a subject is printed: row `db.pdbchain.only.blastp.0gs`; `-num_descriptions 0` prints none, `.0g`).
`pdbchain/pdbnorm` (line RG-KB item 12, review 1; rows `db.pdbchain.norm.*`) holds six records whose only Seq-id is a pdb
one written whole (molecule, chain, release date `rel` as a Date-std, chain-id), each with a taxid of `-taxid_map`
(9606 or 10090; the organism report rows take `BLASTDB=tests/seqdb/taxdb/good`): `1ab6` (a lower-case molecule)
chain 66 chain-id `A`, `1AB7` chain 66 chain-id `A` with a date of month 13 (a date that normalizes: year 1-4095,
month 1-15, day 1-31, hour 0-30, minute and second 0-62, no season), and `1AB8` chain 200 without a chain-id (a chain
in 128..255, the byte 0xC8 in its label) have no Bioseq (the handle looks up chain 65, 65 and -56); `1AB9` chain 66
chain-id `A` with month 16, `1ABA` the same with the season `spring` (dates that do not normalize) and `1ABB` chain 65
chain-id `A` with month 13 (the normalized chain is the stored one) load. `pdbchain/q_norm0.faa` (row
`db.pdbchain.norm.blastp.5q`, review 2 of item 12) is the query of `1ab6`'s letters, whose BLAST XML `Hit` of the
`catch` (`Unknown`) comes before NCBI's exception at `1AB8`'s label.
`pdbchain/q_pdb1ab6.faa` (line DBID hlb, fix round 2 of slice 2b, N-r2-5; rows `db.pdbchain.qb.*`) is the query
`pdb|1ab6|A` of `1ab6`'s letters: read with `-parse_deflines`, it holds `1ab6`'s Seq-align id, whose own lookup gives no
Bioseq, so NCBI's scope finds the query for that subject, and the query-anchored views (outfmt 1 to 4) of BLASTP and
PSIBLAST write its rows as the query's Bioseq. `pdbchain/pdbnself` (the same round, P-B1; row
`db.pdbchain.qb.blastp.self.1.reject`, its prolog `db.pro.bp.pdbchain_nself.1`) is `pdbnorm` (the same definition
lines, rewrites, keys and taxids) whose first record holds `of1/selfseg3.fa`'s letters, and `pdbchain/q_pdb1ab6s.faa` the
query `pdb|1ab6|A` of those letters: with `-parse_deflines -seg yes` the found record is both a query and a subject, and
NCBI aborts in outfmt 1 to 4 (exit 134; outfmt 0 exit 0), PD-LOSAT-NCBI-DEFECTS 1.23. Both are written by
`make_pdbchain.py` (`pdbnself` with the database name as its argument).
`pdbchain/pdbnnorm` and `pdbchain/pdbnnself` (line DBID-HLB hlb-pb2, review rv2 P-B2 of PR #1992; rows
`db.pdbchain.qb.n.*`, the prolog `db.pro.bn.pdbchain_nnself.1`) are BLASTN's twins: version 4 nucleotide databases
(`-parse_seqids`) of `pdbnorm`'s records back-translated, with `pdbnorm`'s definition lines, rewrites and keys (no
taxids), `pdbnnself`'s first record holding `of1/bself81.fa`'s letters. `pdbchain/q_pdb1ab6.fna` is the query
`pdb|1ab6|A` of `pdbnnorm`'s first record's letters: with `-parse_deflines` NCBI's scope finds the query for `1ab6`, and
BLASTN's outfmt 1 to 4 write its rows as the query's Bioseq. `pdbchain/q_pdb1ab6s.fna` is the query `pdb|1ab6|A` of
`of1/bself81_q.fa`'s letters: with `-task blastn -parse_deflines` the found record is both a query and a subject and
NCBI aborts in outfmt 1 to 4 (exit 134; outfmt 0 exit 0), PD-LOSAT-NCBI-DEFECTS 1.23. All four are written by
`make_pdbchain.py` (`pdbnnorm pdbnnself` as its arguments).
`x72c/q_bb_ab.faa` (row `db.fqb.o3l.dl.dom.g2.bbab.15`) is written by hand: `gb|BB000001.1|` with the letters of `x72c/g2dom`'s
sequence 1, then `lcl|AB000001` with the 20 letters of `lcl|AB000001` in `x72c/f1d_dq2.faa`.

`pdbchain/pdbtwo` (line RG-KB item 12, review 2; rows `db.pdbchain.two.*`) holds two records of two definition lines
each: the first `pdb 1AB1` or `1AB2` chain 321 without a chain-id (the Seq-align id; untitled for `1AB1`, `t0` for
`1AB2`), the second `pdb|1AB<n>|A` titled `t1`, which holds the Seq-id of the handle (taxids 100001 and 100002; the
organism report takes `BLASTDB=tests/seqdb/taxdb/t5`). NCBI's data loader makes the reports' Bioseq of the second line:
the description lines, the organism report's generated title and the heading's generated title of the untitled line
show `t1`, while the heading, the tables and the XML documents list the sequence's own lines. Where no definition line
holds the handle's id as NCBI's load reads the ids (one line with chain 321 then chain 65, the review probe
`i12/review/p3` `e15b_oneline`), NCBI's load throws `oid headers do not contain target gi/seq_id` (line DBID pfoff-9:
`pdbdual` below).
`pdbchain/pdbdual` (line DBID pfoff-9; rows `db.pdbchain.pf9.*`) is the version 4 protein database of four records:
`gb|AB600001.1|` `first`, the definition line `pdb|1AB1|A|pdb|1AB1|B` `dual` rewritten to `pdb 1AB1` chain 321 then
`pdb 1AB1` chain 65, both without a chain-id, `gb|AB600003.1|` `after` and `gb|AB600004.1|` `alt` (other letters);
`pdbchain/pdbndual` is its nucleotide database, the same letters back-translated. NCBI's lookup of the handle of the
dual record's Seq-align id (chain 65) finds the record, whose Bioseq's build then throws: the batch's prefetch stops the
run (`BLAST Database error`, exit status 2), and with `PRE_FETCH_SEQS_LIMIT=0` each format catches the throw as for a
lookup that fails on a file, but that `GetLength` succeeds (`slen`, the XML2 and JSON `Hit_len`). `pdbchain/q_dual2.faa`
(the `alt` record's letters, then the duplicated record's, those of `ids/pdup_q.faa`) with `-evalue 1e-10` and `BATCH_SIZE=1` reports the first batch before the
second's prefetch stops; `q_dual.fna` and `q_dual2.fna` are the nucleotide queries of the same letters.
`pdbchain/pdbdualdomok` (line PS, PS-FQB-O3, 2026-12-26; rows `db.fqb.o3.dl.domok.*`; `make_pdbchain.py`) is a DELTABLAST
domain database of one profile, `pdb|1AB1|A` `dom ok`, 240 letters that hit no query, whose load does not throw. With
`-db pdbdual -show_domain_hits` NCBI's scope asks the domain database's loader first, so the dual record's `Hit` is `dom ok`
and nothing throws; without it (or with `pdbdualdom`, whose record of the id throws too) the dual record's load throws.
`pdbchain/pdbdualmh` and `pdbchain/pdbdomkh` (line PS, PS-FQB-O3-L, 2026-12-26; rows `db.fqb.o3l.dl.mh.*` and
`db.fqb.o3l.dl.domkh.*`; `make_pdbchain.py`) are, as `pdbchain/pdbdualdomh` (rows `db.fqb.o3l.dl.domh.*`), databases whose
third record holds `pdb|1AB1|A` in a second definition line: NCBI's data loader gives that record for the id once the run
has loaded it, in place of a load that throws. `pdbdualmh` is such a `-db` (`pdbdual` with another third record), and
`pdbdomkh` such a domain database, `pdbdualdomh` with the dual record's Seq-ids of `pdbdualdom`, whose load throws.
Queries: `q_domh_dn.faa` (the third record's letters, then `pdbdualdomn`'s dual record's), `q_dnhdual.faa` and
`q_hdual.faa` (one query of parts of the records; row `db.fqb.o3l.dl.domh.only.hdual.pf0.6s` searches it in `pdbonly`), and for the rows `db.fqb.o3l.dl.own.*` `q_n_own.faa`, whose second query is
`pdbdualnorm`'s own record of the id. Row `db.fqb.o3l.dl.domn.okmh.hdn.it1.6st` searches the sequences of `pdbdualdomok` and
`pdbdualmh` together as `-db`: the lookup of `pdb|1AB1|A` gives `dom ok` (240 letters), and NCBI writes `main holder` (220)
for the domain hit of the id once the first query's report has loaded that record.
`pdbchain/pdbtitles`, `pdbtitlea`, `pdbtitlek` and `pdbtitleg` (line PS, PS-FQB-O3-L, 2026-12-28; rows
`db.fqb.o3l.dl.ttl.*`; `make_pdbchain.py`) are version 4 protein databases of one record as makeblastdb writes it, for the
title of the description line that NCBI looks up by the id that the line shows: `pdb|1AB1|A loaded` with two more
definition lines, `gb|AB800001.1| second` and `gb|AB700001.1| third`; `gb|AB700001.1| own`, letters that hit no query;
`gb|AB700001.1||pdb|1AB1|A loaded`; and `gi|78|gb|AB600003.1| mine`. All but `pdbtitlea` hold the letters of
`pdbdualdomn`'s dual record and 12 more. `pdbtitlea` is searched together with another one, before which its name sorts,
so that the lookup of `gb|AB700001.1|` gives it. `pdbchain/pdbdualdomt` is `pdbdualdomok` with a second definition line,
`pdb|1AC1|A dom second`. `pdbtitlem` (`gi|78|gb|AB700001.1| mine`, the query's letters without the last 40) and `pdbtitlen`
(`gi|77|gb|AB800001.1| sfirst`, then `gi|78|gb|AB600003.1| sholder`, the letters of `pdbtitleg`) are searched together:
the lookup of `gi|78` gives `pdbtitlem`'s record, and the load of the other one, which scores higher, registers `gi|78`
for that one. `q_dn_own.faa` holds `q_dn.faa`'s query, then `pdbtitlea`'s record as a query.
`pdbchain/pdbtitlev` (rows `db.fqb.o3l.dl.line.*`, searched with `q_dn.faa`) holds three records: a filler, `gb|AB700001| own`
(the query's letters and 12 `C`) and `pdb|1AB1|A loaded` with a second definition line, `gb|AB700001.3| second` (letters that
hit no query). That line is not the Bioseq's own, so its version does not join `gb|AB700001|` in the JSON report and a
table, and NCBI writes `own`. With the prefetch off `-outfmt 0` lists the sequence by that line's id and loads it by the id,
as the archive of two rounds does with default settings: NCBI then takes the loaded one, and LOSAT refuses the run.
`pdbchain/pdbdualu` and `pdbchain/pdbdualdomnu` (line PS, PS-FQB-O3, 2026-12-27; rows `db.fqb.o3.dl.u8.*`;
`make_pdbchain.py`) are copies of `pdbdual` and of the domain database `pdbdualdomn` with one title stored as a UTF8String
(`first`; `dom notkept`, the record that the domain lookup of `pdb|1AB1|A` gives and its loader does not keep): NCBI
posts its warning (803.10) once in a run and goes on as without it.
`pdbchain/pdbv5ids` and `pdbchain/pdbv5noids` (line PS, PS-FQB-O3, 2026-12-27; rows `db.fqb.o3.dl.v5.*`;
`make_pdbchain.py`) are version 5 databases, the first with Seq-ids (`pdb|1AB1|A`, `gb|AB600003.1|`), the second, one
sequence, without: searched together, the lookup of an accession fails (`DB contains no accession info.`), unless a
domain database, asked first with `-show_domain_hits`, serves the id or throws for it; `pdbdualdomn` gives only its length.
`pdbchain/pdbcopya` to `pdbchain/pdbcopyd` (line PS, PS-FQB-O3, 2026-12-28; rows `db.fqb.o3.dl.copy.*`;
`make_pdbchain.py`) are version 5 databases of `q_norm0.faa`'s letters in two swapped parts, two alignments a record:
`gb|AB600003.1|` and `gb|AB609998.1|`; `gb|AB600003.1|`; `gb|AB600003|`; `gb|AB600003.3|`. With `-show_domain_hits` and
`pdbdualdomn`, whose `gb|AB600003.1|` answers `gb|AB600003.1|` and `gb|AB600003|`, `-outfmt` 1 to 4 show which hits NCBI
takes for one sequence: those of one id, and read one by one also `gb|AB600003|`'s. `pdbcopyd`'s `gb|AB600003.3|`, which
`-db` gives, changes nothing of the domain database's answer for `gb|AB600003|` (row `db.fqb.o3.dl.copy.dc.pf0.it1.6`).
`pdbchain/pdbdualx` (line DBID pf9b, review 2 of item pfoff-9, M1; rows `db.pdbchain.pf9b.*`) holds `pdbdual`'s first two
records and X, the line `pdb|1AB1|C` `other` rewritten to `pdb 1AB1` chain 65 without a chain-id, of 200 other letters;
`pdbchain/pdbndualx` is its nucleotide database (back-translated), `q_dualx.faa` and `q_dualx.fna` the queries of X's
letters. NCBI's lookup of X's Seq-align id (`pdb|1AB1|A`) gives the dual record first, whose Bioseq's build throws: X's
load throws as the dual record's own, and with `PRE_FETCH_SEQS_LIMIT=0` each format catches it as the dual record's,
with the dual record's length (220 residues, 660 bases) where `GetLength` reads it (`slen`, the XML2 and JSON `len`).
Without `-evalue` both X and the dual record are reported.
`pdbchain/pdbtagdual` (line DBID pf9b, review of the merge of item pfoff-9, M1; rows `db.pdbchain.tagdual.*`) holds the
three records of `ids/pordtagc.faa` (`gnl|BL_ORD_ID|x051`, a packed text tag whose lookup throws on its id) and
`pdbdual`'s dual record and `first`; `pdbchain/pdbntagdual` is its nucleotide database, `q_tagdual.faa` and
`q_tagdual.fna` the queries `qd` (the duplicated record's letters) and `qa`, `qb` of `ids/nordtag_q.faa`. NCBI's prefetch
looks the packed handles up first: it fails at the text tag (`Error pre-fetching sequence data`) before the dual record's
lookup, and the reports read the dual record one by one, exit 0, as with `PRE_FETCH_SEQS_LIMIT=0`. The rows are outfmt 5,
15, 16 and 18: the tables' and outfmt 0's rows of the text tag's sequence end NCBI with a null pointer (exit 255).
`pdbchain/pdbtagdualx` (line DBID pf9b, review pf9br, M1; rows `db.pdbchain.tagdualx.*`) holds `pdbtagdual`'s records
with `pdbdualx`'s X; `pdbchain/pdbntagdualx` is its nucleotide database, `q_tagdualx.faa` and `q_tagdualx.fna` the queries
`qad` (the letters of `qa` of `ids/nordtag_q.faa`, then the dual record's) and `qx` (X's letters). With `BATCH_SIZE=1`
(psiblast: one query per batch) the first batch's prefetch fails at the text tag and its reports load the dual record,
whose throwing load registers the handle of `pdb|1AB1|A` with it in NCBI's data loader; the second batch's prefetch stops
at X with the same throw (exit 2), the data loader giving the dual record without the lookup.
`pdbchain/q_pdb1ab1.faa` (decision KB-12-1 of line RG-KB item 12; rows `db.pdbchain.seen.*`) is the query `pdb|1AB1|A`
of the duplicated record's letters: read with `-parse_deflines`, its Bioseq holds the id of the handle of `1AB1` chain 321
(chain 65), so NCBI's scope finds the query for that sequence of `pdbonly` and `pdbtwo`: the tables show the query's ids,
`N/A` titles, its length and no taxonomy, the organism report its line without a taxid. `pdbchain/pdbn` (review 3 of
item 12, F2; rows `db.pdbchain.seen.n.*` of TBLASTN, BLASTN and TBLASTX) is the nucleotide database of `pdbonly`'s first
two records back-translated, with the Seq-ids `pdb|1AB1|A` and `pdb|1AB2|A` as makeblastdb writes them, and
`pdbchain/q_pdb1ab1.fna` the nucleotide query `pdb|1AB1|A` of the same letters back-translated (also BLASTX's against
`pdbonly`, rows `db.pdbchain.seen.only.blastx.*`): NCBI's scope finds the query for `1AB1` in each program.
`pdbchain/pdbnthrow` (line DBID item rf-2, review 1 L1; rows `db.rf2.seen.tn.*`) is a nucleotide database of a sequence
without hits, then `pdbn`'s first record with one definition line holding `pdb 1AB1` chain 321 without a chain-id (the
Seq-align id) and `pdb|1AB1|A`: NCBI's load of it throws, but its scope finds `q_pdb1ab1.faa` (read with `-parse_deflines`)
for it, so TBLASTN's tables and outfmt 18 show the query; the sequence is the first reported (rank 0) and the second in the
database (ordinal 1).
`pdbchain/pdbnonly` (rows `db.pdbchain.nonly.tblastn.*`) is the one-sequence nucleotide database of `1AB1` with chain 321
and no `chain-id` (empty Bioseq handle), paired with `q_pdb1ab1.faa` (plus-strand rows: `GetFrame` computes `(start % 3) + 1`
without touching the handle) and `q_pdbn_minus.faa` (minus-strand row: `GetFrame` throws `CCoreException::eNullPtr`).
`q_pdb1ab1_tail.fna` (300 bases from offset 360) and `q_pdb1ab1_straddle.fna` (301 bases from offset 150) test TBLASTX `qseq`
against `pdbn` when a plus-strand HSP starts past the found query Bioseq's length (empty clipped slice, exit 0) vs straddles
it with a clipped length not divisible by 3 (`eTranslateFailure`, refused).
`descid/` (line RG-KB item 12, review 2 N2 and review 3 F3; rows `db.pd.n2.*`): the `-subject` sets `lng.fa` (protein) and
`nlng.fa` (nucleotide) of `gb|AAA00001.1|` and a record whose `gnl` description id is longer than 65 bytes, and the queries
`q_r0.faa` and `q_r0.fna`: with `-num_descriptions 1` the long id's description line is not printed, so NCBI's output
has no padded line and LOSAT writes it (copied from the review-2 probe `p5db`).
- `tn_amb_q.faa` / `tn_amb_s.fna` (rows `db.tn.amb.*`, line O4c): a protein of 80 random letters with an X, a B, a Z
  and a W, and its back-translation with an `RAT` codon (D or N) at the X, the B and a D, an `SAR` codon (E or Q) at
  the Z and `TGA` (a stop in code 1) at the W, between `CC` and `GG`; then (review X2 of line O4c) 32 more letters,
  written by hand without repeats so that SEG keeps them and the alignments run through them, with an I, an L, a J and
  an X against an `MTT` codon (I or L) and an A and an X against `NNN`. TBLASTN's search reads the ambiguous codons as
  X, its reports as B, Z and J (`NNN` stays X in both): the identities and positives of the reports differ from the
  Seq-aligns'.
- `tn_ac_q.faa` (rows `db.tn.rej.ungapped.sw.ac.b1.*` and `db.tn.ungapped.ac.b1.nosw.7`, line O4c): a protein of W, C
  and H alone, from which NCBI computes no ungapped Karlin-Altschul parameters (a query batch without a valid
  context, which NCBI reports with a warning and does not search), then the five G of `nohit.faa`.

`x1bp/`: rows `db.x1bp.*` (line RG, item X1b-p). `d3m`, `rs` and `d3` are `makeblastdb -dbtype nucl` (NCBI BLAST+
2.17.0, run from `LOSAT/`) of `tests/fasta/outfmt0/x1bp_d3m_s.fna`, `x1bo_R_short_s.fna` and `x1bo_d3_s.fna`: subjects
on which `-ungapped -xdrop_ungap 1e10` (and megablast for `rs`) keeps an HSP outside its query context. Fix 2 (review 1
M1 and S1): `qpa` and `r3` the same of `x1bp_qpA_s.fna` and `x1bo_r3_s.fna`; `d3t` of `x1bo_d3_s.fna` with
`-taxid 9606 -blastdb_version 4`, for the prefetch of row `db.x1bp.d3t.db.6`, whose
`BLASTDB=tests/seqdb/taxdb/bad_magic` makes NCBI's prefetch write a message.

`x1bq/`: rows `db.x1bq.*` (line RG, item X1b-q): `-db` alignments whose Seq-align query start lies below 0 in record
coordinates. `mixed` is `makeblastdb -dbtype nucl` (NCBI BLAST+ 2.17.0, run from `LOSAT/`) of `x1bq/mixed_s.fna`
(`s_infirst`: `x1bo_d3_s.fna`'s `s_plus3` + 80 random bases + `qB[0:250]`, giving normal, class N, and normal HSPs in one
subject; `s_only_classN`: `s_plus3`; `s_norm_lo`: 40 random bases + `qB[150:270]` + 40 random bases; seed `20261125`).
`rneg` is `makeblastdb -dbtype nucl` of `x1bq/rneg_s.fna` (`s_R_neg`: `x1bo_R_short_s.fna`'s first 4,200 bases; `s_norm`:
`C`x40 + `x1bo_R_q.fna`'s `qB` + `G`x40), searched with `x1bq/rneg_q.fna` (`q0`, `qA`, `rc(qB)`, `qB`, `rc(qC[:4200])`
from `x1bo_R_q.fna`) under `-task megablast -strand minus -xdrop_ungap 1e10`, which produces a gapped `Dense-seg` whose
query start is `-1020`. `qcovgrp_a` and `qcovgrp_b` (rows `db.x1bq.qcovgrp.*`, line PAUD-D1B, item D1b-QCOVGRP) are
`makeblastdb -dbtype nucl -parse_seqids` of `x1bq/qcovgrp_a.fna` and `x1bq/qcovgrp_b.fna`, one record `>sdup copy` each,
searched together (`-db "qcovgrp_a qcovgrp_b"`) with `x1bq/qcovgrp_q.fna` under the same options:
`x1bq/make_qcovgrp.py` (seed `20261223`; its docstring has the geometry) writes the three FASTA. Query X has a normal
HSP on A's copy and a gapped class N HSP on B's copy inside A's subject range: the two copies are one subject group of
`qcovs` and `qcovus`, whose `qcovus` does not read the class N HSP's query row (exit 0) and whose `qcovs` does
(`Dense_seg.cpp:235`, exit 255), also where the field list only holds the text `qcovs` (`-qcovs`, `xqcovs`; rows
`.6ud`, `.6xs`, `.6sd`).

## Where some inputs come from (provenance)

- `tm_psi_rhx.faa`, `tm_psi_rhy.faa` (commit eb27ebee4, 2026-11-04): the FASTA of the databases above; origin of the letters
  not recorded.
- `ids/plook_q*.faa`, `ids/plook_q*.fna`, `ids/plook_z_q0.faa`, `ids/nlook_q*.faa`, `ids/nlook_q*.fna`: written by
  `ids/make_look_fasta.py` (random proteins, seed 20261103; commit d191a9d3a, 2026-11-02).
- `ids/pord_q*.faa`, `ids/pord_q*.fna`, `ids/pord_x_q0.faa`, `ids/nord_q*.faa`, `ids/nord_q*.fna`: written by
  `ids/make_ord_fasta.py` (random proteins, seed 20261102; commit 99074fc9f, 2026-11-02).
- `ids/prdn_u0y.fna`: input of `ids/make_ids.py --pssmread-only` for the database `prdn_u0y`; origin of the letters not
  recorded (commit a18dd4682, 2026-11-11).
- `multidb/ld*.fa`, `multidb/l5b.fa`, `multidb/l6*.fa`, `multidb/nutl.fa`, `multidb/putl.fa`, `multidb/pfz*.fa`: written by
  `make_multidb.py` (its docstring tells, per mode, which records they hold and which come from `ids/ids_q.faa`, from
  `multidb/nnp.fa` or from seeded random letters); commits 2104f0950, dfa9763cd and db2e5a338 (2026-11-16), 6b1b2a43d,
  bfa554af4 and dc934f255 (2026-11-17), 1a529b829 (2026-11-18).
- `multidb/xpPc.fa` (line DBID-HLB 2c, review rv2c3 N1; lib test
  `a_later_record_sets_tables_refuse_that_sets_holders_of_some_batches`): `multidb/xpP.fa` with the holder's id
  `gi|5201|ref|NP_100001.1|lcl|Subject_9` and the protein title `, ,`; NCBI BLAST+ 2.17.0 `makeblastdb -in xpPc.fa
  -dbtype prot -parse_seqids -blastdb_version 5 -out xpPc` (2026-12-22).
- `multidb/pq_m1.faa` (line DBID-HLB item b3-db, rows `db.hlb.ps.phi.m1.*`): the first record of `multidb/pq_m12.faa`
  alone (qm1, two occurrences of `tests/fixtures/phi/nglst.pat`) (2026-12-23).
- `multidb/pq_g12.faa` (line DBID-HLB step 2e-1, row `db.hlb.tn.found.tx`): the two records of `multidb/pq_12.faa`, the
  first one under the id `gi|5001|ref|NP_100001.1|`, whose GI is that of sequence 1 of `multidb/gnP` (2026-12-27).
- `xpost/s60*.faa`: written by `make_xpost_inputs.py` (commit be806c7d4, 2026-11-16).
- `xpost/m2b_*_qm.*`: made by agent4's `m2/probe_m2b.py`, and `xpost/db/{nST,pA,pB,pR3}/*.fa` by the probes of K4h review 2,
  as `make_xpost_inputs.py`'s docstring says (commit 135255760, 2026-11-16); neither script is in this repository, and the
  origin of the letters is not recorded.

## `html/`: inputs of the `-html` rows (line RG, item T4a2)

Rows `db.html.*` (`../db_search_manifest/<program>.html.tsv`): `-html` in formats 0 to 4 and 18 with `-db` (formats 1 to 4: line RG T4b), and the registry
and environment cases of NCBI's HTML formatter. The inputs are those of the survey T4 of line RG
(`remaining-gaps-20261112/T/t4`, written by its `scripts/gen.py` and `in2/gen2.py`), copied byte for byte so that the
frozen bytes can be compared with the survey's runs. The rows also use `of18/ps_ids`, `of18/ns_ids`, `of18/ps_plain`,
`of18/ps_plain_8890` and `of18/pq.faa` (the T2 ids databases), `dbmask/edge1`, `dbmask/edge2` and `dbmask/q5.fna`, and
the taxonomy databases `../seqdb/taxdb/good` and `../seqdb/taxdb/of18bl`, and the queries and the `-subject` file of
`../fasta/html` (the inputs of the `html.*` rows of `../outfmt0_manifest.tsv`; its README.md): `pq_spec.faa`,
`nq_spec.fna`, `pq_ids.faa` (`-parse_deflines`) and `ps_spec.faa` (the `-subject` of the registry rows, `Subject_N`).

- `pq_nohit.faa` (`pq2`, a query without hits) and `pq_nohitfirst.faa` (that query, then `q1` of `pq_spec.faa`).
- `pmix_ids` (protein) and `nmix_ids` (nucleotide), version 5 databases of the id kinds that `of18/ps_ids` and `ns_ids`
  lack: `../fasta/html/pmix_ids.faa` holds `pir||A12345`, `prf||1234567A`, `pat|US|5000000|1`, `tpg|DAA00001.1|`,
  `gi|1000|gb|AAA00001.1|`, `gnl|TI|12345`, `sp|Q99999.1|NAME_HUMAN` with a second defline `emb|CAA99999.1|` (joined by
  `\x01`), a sequence with nine deflines `ref|XP_000901.1|` to `ref|XP_000909.1|` (more than NCBI's eight shown: `6 more
  sequence titles`), `lcl|loc_x` and `gi|999`; `nmix_ids.fna` holds `gi|2000`, `gi|2001|emb|CAA00001.1|`,
  `tpe|BN000001.1|`, `gnl|TI|54321`, `pat|EP|1000000|2` and `gb|AY000001.1|` with a second defline `ref|NM_000099.1|`.
  Built by NCBI BLAST+ 2.17.0 in the survey's directory, so their titles are the `-in` text
  (`BLAST_USAGE_REPORT=false`):

```
makeblastdb -in in/pmix_ids.faa -dbtype prot -parse_seqids -out db/pmix_ids
makeblastdb -in in/nmix_ids.fna -dbtype nucl -parse_seqids -out db/nmix_ids
```

- `rc/<name>/`: the run directories of the `cwd=` rows and the `$NCBI` directories of the `NCBI=` rows, each with the
  file that NCBI reads there: `.ncbirc` of `p_http` (`[BLASTFMTUTIL]` `PROTOCOL=http:`), `p_https` (`https:`), `p_empty`
  (`PROTOCOL=` empty), `lower` (`[blastfmtutil]` `protocol=http:`), `taxbr` (`[TAX_BROWSER]` `BLASTFMTUTIL=...`),
  `localid` (`[LOCAL_ID]` `TOOL_URL=` with the tags `seq_id`, `db_name`, `taxid`, `protocol` and `title`), `feat`
  (`[FEATURE_INFO]` `FEATURE_FILE`, `FEATURE_FILE_INDEX`), `plain_only` (`[BLAST]` `DATA_LOADERS=blastdb`), `ncbidir` (a
  `$NCBI` directory: `[LOCAL_ID]` `TOOL_URL`), and the malformed files, whose first line `this line has no equals sign`
  NCBI's registry refuses: `bad/.ncbirc` (the run directory's), `ncbibad/.ncbirc` (a `$NCBI` directory's),
  `fmtbad/bad.rc` (the file that `FMTCFG=bad.rc` names in the run directory) and `ncbifmt/bad.rc` (the same in a `$NCBI`
  directory); `fmtcfg/other.rc` is a valid file named by `FMTCFG=other.rc`. Two files that NCBI's registry reads with a
  post on stderr at each read (line RG T4a2 fix 1, B1: the references', the description table's and the alignments'
  reads of `-html`): `rep/.ncbirc` (`[BLASTFMTUTIL]` with `PROTOCOL=https:` twice, `Found multiple ... settings`) and
  `bom/.ncbirc` (the one byte 0xEF, the start of a UTF-8 byte order mark, `Error reading the registry after line 1`,
  survey T2's `bom` file).

Rows `db.html.rps.*` and `db.html.rpstbn.*` (line RG T4c, 2026-11-24; `../db_search_manifest/rpsblast.html.tsv`,
`rpstblastn.html.tsv`): `-html` in rpsblast and rpstblastn, with the `rc/` directories above,
`../seqdb/taxdb/good`, `../fasta/rps` and the profile databases of `rps/`.
`rps/hx.{phr,pin,pdb,pos}.gz` are the files of `rps_mini` built with profile 101 under `ref|XP_000101.1|` and a title that holds `<`, `>`, `&` and double
quotes, profile 102 under `pdb|1ABC|A` and profile 103 under `gnl|CDD|103` with the entities `&amp;` and `&lt;b&gt;` in its title (`rps/build.sh`; its other
files are the same as `rps_mini`'s), searched as `rps-gz:rps_mini!phr=hx.phr.gz!pin=hx.pin.gz!pdb=hx.pdb.gz!pos=hx.pos.gz`: the profile titles of an RPS
database reach the links of NCBI's HTML formatter through a reader of their own.

## `o4b2_9_*`: XML2/JSON damaged-taxdb prefetch remainder (line NP item O4b2-9)

Built with official NCBI BLAST+ 2.17.0 `makeblastdb -dbtype prot -blastdb_version 5 -parse_seqids`:

- `o4b2_9_r1_q.faa` and `o4b2_9_r1_silent_q.faa` (two queries: `q0` has a non-UTF-8 byte `0x80` in its title that triggers XML2's `CStringException` post, and `q1` hits `sN_nz_p` taxid 99990 in `nz_p` or slot-silent `sI_nz_pc` taxid 562 in `nz_pc`); `o4b2_9_r1_q.fna` is the nucleotide analogue for `nz_n` (`sN_nz_n`).
- `o4b2_9_u8mid`, `o4b2_9_u8_q6.faa`, `o4b2_9_u8tie`, `o4b2_9_u8tie_q2.faa`, and `o4b2_9_r2_q2.faa`: `o4b2_9_u8mid` holds 6 sequences (`gi|2`, `gi|4`, `gi|7` taxid 99990; `gi|3`, `gi|6` taxid 150; dummy `ref|NP_000099.1|` taxid 562 for an accession LMDB table); `o4b2_9_u8_q6.faa` (`t5/hd_q0` first, then 5 queries matching `gi|2..gi|7`) pairs with `t5/pdo5_same` and `t5/pds5` (`gb|DUP00005.1|`, packed 5, UTF8String title `0x0c`) under `-max_target_seqs 1` to interleave `803.10` between slot 150 offset errors in prefetch handle order; `o4b2_9_u8tie` (`gi|1` packed 1 taxid 99990, `gi|9` taxid 150, dummy `ref|NP_000099.1|`) and `o4b2_9_u8tie_q2.faa` pair with `t5/pdo_same` and `t5/pds` (`gb|DUP00001.1|`, packed 1) for the packed-key address-order tie refusal; `o4b2_9_r2_q2.faa` (`q0` matching `gi|2` in `o4b2_9_u8mid`, `q1` matching `gnl|PIG|x001` in `t5/ppig1`) exercises `Error pre-fetching sequence data` alongside a colliding volume.
- `o4b2_9_prestop1`, `o4b2_9_prestop2`, and `o4b2_9_prestop_q2.faa`: `q0` hits `gi|101` (99990), `gi|102` (150), and in `prestop1` also `gi|103` (99990), leaving 99990 (`prestop1`) or 150 (`prestop2`) in slot 150 at the end of batch 0; `q1` hits `gi|1` (99990), `gi|2` (150), `gi|3` (99990), and `ref|NP_000008.1|` (562), stopping at `tm_stop_u` (no accession table) in batch 1 with `BATCH_SIZE=1`.
- `o4b2_9_h2` and `o4b2_9_h2_q3.faa`: three queries (`q0` hits `gi|1` taxid 99990, `ref|NP_000008.1|` taxid 562 which throws on `tm_stop_u`, and `gi|3` taxid 150; `q1` hits `gi|2` taxid 99990; `q2` hits `gi|3` taxid 150) checking that one-by-one XML2/JSON reads stop at the throwing `Hit` in `q0` and do not evict slot 150 before `q1`.

Rows `db.html.ps.*` (line RG T4c2; `../db_search_manifest/psiblast.html.tsv`): `-html` in `psiblast` across rounds (`-num_iterations 0` to `3`),
formats `0` to `4` and `18`, two-part description tables, `-in_pssm` and `-in_msa` queries, `-subject` registry rows, id kinds and special titles,
and formats `6`, `7` and `11` where `-html` is ignored, with the `rc/` directories and databases above.

## Titles with bytes outside the visible ASCII range (line RG-KB item 9(b))

`tchar/` (rows `db.tchar.*`): `tchar/make_tchar.py` (run from `LOSAT/` with the directory of NCBI's makeblastdb,
and the stems to write, or none for all) writes the databases (version 4 except `tc_v5_*`, `tc_fam5_*`, `tc_u85_*`, `tc_du5_*`
and `tc_v5z_*`) `tc_p`, `tc_b_p`, `tc_big_p`, `tc_big2_p`,
`tc_x_p`, `tc_dmg_p`, `tc_ps_p`, `tc_u8_p`, `tc_tax_p`, `tc_fam_p`, `tc_du_p`, `tc_h1_p`, `tc_h2_p`, `tc_h3_p`,
`tc_v5_p`, `tc_fam5_p`, `tc_u85_p`, `tc_du5_p`, `tc_v5z_p` (proteins) and `tc_n`, `tc_b_n`, `tc_big_n`, `tc_big2_n`, `tc_x_n`,
`tc_dmg_n`, `tc_ps_n`, `tc_u8_n`, `tc_tax_n`, `tc_fam_n`, `tc_du_n`, `tc_h1_n`, `tc_h2_n`, `tc_h3_n`, `tc_v5_n`, `tc_fam5_n`,
`tc_u85_n`, `tc_du5_n`, `tc_v5z_n` (their
back-translations), the aliases `tc_alias_p.pal` and `tc_alias_n.nal`
(`tc_*` then `tc_b_*`), `tc_bigal_p.pal` and `tc_bigal_n.nal` (`tc_big_*` then `tc_big2_*`), `tc_h12_p.pal` and
`tc_h12_n.nal` (`tc_h1_*` and `tc_h2_*`), `tc_h31_p.pal` and `tc_h31_n.nal` (`tc_h3_*` and `tc_h1_*`), `tc_h3t_p.pal`
and `tc_h3t_n.nal` (`tc_h3_*` and `tc_*`) and the queries
`tc_q1`, `tc_q2`, `tc_qslot`, `tc_qu8`, `tc_qkeep`, `tc_q260`, `tc_q200`, `tc_q201`, `tc_qslotu`, `tc_qslotu1`,
`tc_qslotu3`, `tc_qabc`, `tc_qbac`, `tc_qacb`, `tc_qaba`, `tc_qdu`, `tc_qh1`, `tc_qh1r`, `tc_qh2`, `tc_qh3t`,
`tc_qv5`, `tc_qv5aba`, `tc_qv5u2`, `tc_qv5du` and `tc_qv5z` (`.faa`,
`.fna`;
`make_tchar.write_queries()` writes them alone). makeblastdb stores each byte outside ' '..'~' of a FASTA
title as `#`; the script rewrites those stored titles to raw bytes (0x00, 0x01, 0x1B, 0x7F, 0x80, 0xC3 0xA9, 0xE9,
0xFF; titles of 133, 300 and 1,100 bytes). `tc_big_*` holds 300 sequences, of which the OIDs 0, 1, 2, 3, 256 and 257
have such bytes and hit the queries with OID 258 (clean): 0 and 256, 1 and 257, 2 and 258 share a slot of NCBI's
cache of 256 header records per volume. `tc_qslot` reads 0 and 256 in both orders, then 2, 258 and 2 again, then 3
twice (`-evalue 1e-10` keeps the random records out). `tc_big2_*` holds 300 sequences, OID 215 with 0xE9, which
`tc_bigal_*` reads between the reads of `tc_big_*`'s OID 3 (215 is 3's slot by the alias's OIDs, 515, not by the
volume's). `tc_dmg_*` holds OID 0 with 0xE9 and OID 1 whose title tag is rewritten to 0x1B (NCBI's error, exit 255,
after the post of OID 0); `tc_ps_*` has parsed Seq-ids (`-parse_seqids`); `tc_v5_*` is version 5
(`-blastdb_version 5`, `-parse_seqids`, one `lcl|` id whose title has 0xE9), a volume beside the version 5 databases of
`multidb/`; `tc_qv5` holds its record's letters (the library test
`a_format_whose_batches_stop_checks_the_titles_of_its_own_runs_reports`, after `multidb/`'s ldo_c with `BATCH_SIZE=1`);
`tc_fam5_*`, `tc_u85_*` and `tc_du5_*` hold `tc_fam_*`'s, `tc_u8_*`'s and `tc_du_*`'s records as version 5 databases without
parsed ids (no accession table: the lookup of `tc_v5_*`'s `lcl|` id in a list with one stops NCBI's prefetch), and
`tc_v5z_*` (version 5, `-parse_seqids`) one clean title whose `lcl|` id holds 0xE9; the queries `tc_qv5aba` (`tc_qv5`'s w1,
then FAM's A, B, A), `tc_qv5u2` (w1, then `tc_qu8`'s second query), `tc_qv5du` (w1, then `tc_qdu`'s) and `tc_qv5z`
(w1, then V5Z's letters), a batch each with `BATCH_SIZE=50`, read batches after the one that stops
(`tests/prefetch_stop_title_posts.rs`, line RG-XT unit U10), and `multidb/u10_mpa.faa` (`multidb/mix2_qt`'s mix2_u,
then one query of P69905's letters followed by those of FAM's A) shows A after a `Hit` that throws in one batch
(row `db.tchar.tblastn.u10.mpa15`); `tc_u8_*` holds a UTF8String title,
which `tc_qu8`'s first query reads (NCBI's warning 803.10), and titles with 0xE9 for the second query. `tc_tax_*`
holds `tc_*`'s subjects with taxid 9606 (rows `tax.*`, with the taxonomy databases of `tests/seqdb/taxdb`);
`tc_fam_*` holds 14 titles with 0xE9 in three families (OIDs 0 to 5, 6 to 10, 11 to 13), one query each, which
`tc_qabc`, `tc_qbac`, `tc_qacb` and `tc_qaba` take in those orders, a batch each (rows `fam.*`: NCBI's cache of 10 released
sequences); `tc_du_*` holds a UTF8String title, a title with 0xE9 and a title of tag 0x1B, which `tc_qdu` reads in
that order (row `psiblast.du.r0.i2`). `tc_q260` holds the letters of `tc_big_*`'s OIDs 0 to 259 (a batch of 260
Seq-align ids, which NCBI's prefetch loads in pieces of 100, 100 and 60: rows `p260.6t`), `tc_q200` and `tc_q201`
those of OIDs 0 to 197 or 198 and 256 (with OIDs 1 and 257, 200 or 201 Seq-align ids: one map or NCBI's pieces, rows
`m2.200.6` and `m2.201.6`); `tc_h1_*` holds a clean title and one with 0xFF, taxid 99990 (the last entry of
`tests/seqdb/taxdb`'s databases), which `tc_qh1` reads in that order and `tc_qh1r` in the other, a batch each with
`BATCH_SIZE=50` (rows `h1.*`: the batch whose load looks the taxid up first writes the damaged taxonomy database's
text; `h1.later.*` and `h1.off.*` of outfmt 0, 5, 16 and 18 write the second batch's formatter posts, and in outfmt
5, 16 and 18 the offset errors of the report's own taxonomy lookups after them; `h1.null.6t` with an empty
`taxdb.btd`, where that lookup gives the offset error, and `h1y.null.*` in outfmt 0, 5, 16 and 18); `tc_h2_*` holds
a clean title of taxid 99990, which `tc_qh2`
reads in `tc_h12_*` before `tc_h1_*`'s title with 0xFF (row `h1.vol.r6t`: NCBI's taxonomy cache is the volume's, so the
second batch writes the offset error again); `tc_h3_*` holds two clean titles of the taxids 99990 and 100246 (one slot
of that cache; the script rewrites the second taxid); no query hits them in `tc_h3_*` itself (row `h1.coll.6t`:
`tc_h31_*` with `tc_qh1`, the other volume's slot does not change `tc_h1_*`'s; `h1y.coll.*` in outfmt 0, 5, 16 and 18),
but `tc_qh3t` reads the one of taxid 100246 (outside the taxonomy databases' index) in `tc_h3t_*` with `tc_*`'s a5,
whose title has 0xFF, in one batch (rows `h3t.null.*`, with an empty `taxdb.btd`: a lookup that reads no record of it
does not fault; `6t` is outfmt "6 qseqid sseqid stitle", `6ts` adds sscinames and staxids, `7t` is outfmt "7 qseqid
sseqid stitle", and `0`, `5`, `16` and `18` are those outfmts); the rows `h3e.eq.*` run `tc_tax_*` with `tc_q1` and
`taxdb_eq_empty/` (an empty `taxdb.btd` and the `taxdb.bti` of `tests/seqdb/taxdb/offsets_equal`, where taxid 9606's
record has size 0) in the same formats: the lookup reads no record either; `tc_qslotu`
reads OID 258
with OIDs 4 to 13 (11 loads), then OIDs 2 and 258 (rows `slot.6t`; `tc_qslotu1`, its first query, row
`slot1.6t`), and `tc_qslotu3` then OID 2 again (rows `slot.r6t`: its record is in the slot or OID 258's, by whether
NCBI's cache of released blobs still held OID 258; BLASTN writes the rows of `slot.6t` before it refuses).
NCBI BLAST+ 2.17.0 reads a reported subject's definition line where it makes the Seq-aligns of its query batch, and
posts `Error: (803.7) [<program>] Blast-def-line-set.E.title` / `Bad char [0x..] in string at byte N` / the title, for
each such byte in order, at each read that the cache does not answer (N is the position after the whole title in its
record; the bytes before the posted one are already `#`). Outfmt 8, 9, 11 and 12 read the definition line there only
(`PRE_FETCH_SEQS_LIMIT=2147483647` makes 8, 9 and 12 prefetch). With the prefetch (outfmt 0 to 4, 6, 7, 10, 17 and 20, and
8, 9 and 12 at `INT_MAX`, and 5, 13 to 16 and 18; rows `0`, `0h`, `3`, `mb.0`, `6`, `6t`, `mb.7t`, `10t`, `big.6t`,
`alias.6t`, `17`, `pfmax.8` and those below, line RG-KB item 9b-2), each
batch's prefetch loads each subject once, in Seq-id handle order (OID 0 last), unless NCBI's cache of 10 released blobs
still holds it from a batch before: the load reads the header through the volume's cache, then registers the ids of the
header its Bioseq holds, which posts unless a second volume wrote it again (`alias.6t`); then each table row whose fields
read the definition line (`sall*` ids, taxonomy, `stitle`, `salltitles`) posts once more, and the pairwise reports
read it twice at each description line (with `-html` the links' registry between the two) and once at each
alignment heading. BLAST XML, XML2 and JSON (outfmt 5 and 13 to 16; rows `5`, `13`, `14`, `15`, `16`, `mb.5`,
`mb.16`) read it once at each Hit, after the loads and before its taxonomy lookups, and the organism report
(outfmt 18; rows `18`, `18h`) twice at each Seq-align that it does not skip (it skips one whose
subject is that of the last Seq-align it took without an exception, so none in these rows, where
every taxonomy lookup throws without a taxonomy database), the second time at its first shown
definition line, before its taxonomy lookup. BLAST XML keeps its scope across the batches, so a subject loaded once is not loaded again
(`keep.mb.5`: `tc_qkeep` reads `tc_big_*`'s OID 2, then eleven clean subjects, then OID 2 again, a batch each), where
the other formats reset it after each batch and the release of the eleven pushes OID 2 out of the cache of 10, so
the third batch loads it again (`keep.mb.16`, `keep.mb.6t`). The
prefetch off and parsed Seq-ids with the prefetch read it where LOSAT does not model the reads, which LOSAT refuses
(the `losat-rejection` rows), except in a batch that fails at a header read, which reaches no formatter (`dmg.*`,
including `psiblast` one-round and multi-round runs and `rpsblast`/`rpstblastn` against `rps_mini` with
`rps/rps_mini_tchar_dmg.phr.gz`, where OID 2's title holds `0xE9` and OID 0's title tag is rewritten to `0x1B`;
`rps/rps_mini_tchar.phr.gz` holds OID 2's `0xE9` alone for the `rpsblast` and `rpstblastn` `losat-rejection` rows).

- `LOSAT/tests/fasta/xchunk/` (rows `db.xc.*` of `tests/db_search_manifest/blastn.xc.tsv`, line RG
  item X-chunk): slices of `HBA1` (`ENST00000320868.9`) from `taxfilter/tfn.fna` exercising
  BLASTN query-chunk stops and step order (`CHUNK_SIZE` / `OVERLAP_CHUNK_SIZE`), including empty
  chunks (`q_under*`, `q_l100`, `q_neg_empty*`, `q_neg201`), Exception 1 boundary (`q_l101`),
  negative-pair gaps (`q_neg_gap*`, `q_first`), valid letters only in a gap (`q_gapvalid`),
  unsearchable batch (`q_alln310`), and split duplicate-id batches (`q_dup300`, `q_dup_lc_both`,
  `q_dup_lc_first`, `q_dup_alln`).
- `hr2/` (rows `db.hr2.bp.zpA.{pl4,qsh,u8,txbm}.reject`, `db.hr2.bp.zpA.{qs,txbm0,txoe}.6`, `db.hr2.*.qs.*`, `db.hr2.bx.{L1e.*,qsh.reject}`,
  line DBID hr-2): `pP4` and `zpApP4` are `-blastdb_version 4` copies of `multidb/pP` and `multidb/zpApP` (the prefetch's bulk
  pass gives `zpApP`'s `ref|XP_000050.1| ^A ref|NP_100001.1|` for `pP`'s `ref|NP_100001.1|`), `pPt4` and `zpApPt4` the
  same with tax ids (`-taxid 100001`; `-taxid_map` XP_000050.1 100002, NP_100001.1 100003), `u8/` the copies whose
  holder's first title is tagged as a UTF8String (0x1A to 0x0C, the patch of `t5/make_t5.py`), `c_both.txt` a positive
  list of both ids, `pq_self.faa` and `pq_self_xp.faa` the query `multidb/pq_2.faa` whose `-parse_deflines` id is the
  subject's or the holder's; `zlxpP` (from `zlxpP.fa`: `ref|XP_000061.1| ^A ref|NP_100001.1|`) with `nq_XBx.fna`
  (two proteins back-translated: `qpX` hits `zlxpP` alone, `qpB` hits `pP`'s `ref|NP_100001.1|`) gives BLASTX's loader hold of a holder reported in an earlier query batch; `nq_XBxh.fna` is
  `nq_XBx.fna` whose first query has the holder's `-parse_deflines` id `ref|XP_000061.1|`; `spP` (from `spP.fa`:
  `gi|5101|ref|NP_100001.1|`, the first 45 letters of `pP`'s 140, which the prefetch's bulk pass gives for `pP`'s
  `ref|NP_100001.1|`) with `nq_12x.fna` (two proteins back-translated) gives BLASTX's holder shorter than the subject's
  aligned range (rows `db.hr2.bx.spP.*`: the rows end in the gap residue past the holder's end). `pq_hins.faa` (`pP`'s `ref|NP_100001.1|` letters without 81-90) with `spP pP` gives BLASTP's query-anchored rows the subject's letters 81-90 inserted past that holder's end (rows `db.hr2.bp.spP.ins.*`, line PS8a-3e: NCBI shows no letter there). `la_pq_r1.faa` (two
  proteins, the first with the `-parse_deflines` id `ref|NP_100001.1|`, with `spP pP`), `la_nq_r1.fna` and
  `la_nq_r2.fna` (seven queries: letters 0-150 of `multidb/slnH`'s holder, then letters 120-400 of `multidb/nP`'s
  `ref|NM_100001.1|` on either strand with a deletion, an insertion or both; the first or the second has the id
  `ref|NM_100001.1|`; with `multidb/nP multidb/slnH`) and `la_tq_r2.faa` (the frame 1 translations of `la_nq_r2.fna`, `*` as `X`) give a held subject whose Seq-align id a query of the batch has (rows `db.hr2.*.qs.*` and
  `db.hr2.bp.zpA.qs.6`, probe L-a of line DBID hr-2a: NCBI writes the query's record). `aHg` (from `aHg.fa`:
  `gi|7003|ref|XP_700013.1| ^A ref|NP_100001.1|`, `aH3` (`ref|XP_700003.1| ^A ref|NP_100001.1|`) and `aH2`
  (`ref|XP_700001.1| ^A ref|NP_100001.1|`) hold `multidb/pP`'s `ref|NP_100001.1|` on their second line and sort before it,
  so its lookup gives them first: `aHg` and `aH3` are `pP`'s letters with 30 more, `aH2` other letters; `llnH2`
  (`ref|XM_700001.1| ^A ref|NM_100001.1|`, the letters of `multidb/slnH`) holds `multidb/nP`'s `ref|NM_100001.1|`;
  `nqh_2.fna` is `aH2`'s letters and `multidb/pq_2.faa` back-translated, `nq_LG.fna` five queries on `nP` and `llnH2`'s letters. They give a
  holder that the lookup gives first and that `m_Ids` already holds for the subject's id (rows `db.hr2.*.aH*.*`,
  `db.hr2.mb.lnH2.b1.6`, `db.hr2.ps.aHg.6`; review hr2br of line DBID hr-2a, H1: NCBI writes the holder's line that holds
  the id). Rows `db.hr2.{bp,ps,bn}.gmi.*`
  (line DBID hr-2a, review 2 of phase B, H1; `makeblastdb -parse_seqids -blastdb_version 4`): `pQg4` holds `lcl|Query_2`
  (S, 140 letters) and `lcl|sq0`, `zQg4` the holder `lcl|hq7 ^A lcl|Query_2` (150 other letters); `gq_hq.faa` is two
  queries read without `-parse_deflines`, the holder's letters (`Query_1`, whose report loads `zQg4` by `lcl|hq7`) and
  S's (`Query_2`, whose batch's scope finds `pQg4`'s `lcl|Query_2` as its generated id); `pQgn4`, `zQgn4` and
  `gq_hqx.fna` are the same for nucleotides (S and the holder back-translated, 420 and 450 bases; `pQgn4`'s
  `lcl|sx0` 420 random bases). Rows `db.hr2.{bn,mb,bp}.gmi3.*` (review 3 of phase B, M1): `gq3_hq.faa` and `gq3_hqx.fna`
  add a third query of S's letters (`Query_3`, whose batch's scope does not find `lcl|Query_2`, so NCBI writes the
  holder's line that holds it there). `zQi4` (row `db.hr2.bp.gmi3.gi.b1.6a`, line RG-XT item X7-2g-R3; built as `zQg4`,
  title `zQi.fa`) is `zQg4`'s sequence with the lines `lcl|hq7 holder own line ^A gi|5|lcl|Query_2 line holding Query_2`. Row `db.hr2.ps.d5.lk.S.i2.pssm` (review 3 of phase B, L1): `d5_qS.faa` is a query
  read without `-parse_deflines` that reports `multidb/pP`'s `ref|NP_100001.1|`, whose own lookup gives `aH2` first; the
  round's ASCII PSSM is made from `aH2`'s letters, as NCBI's. Rows `db.hr2.*.glk.*` (M1) list `zQg4` (`zQgn4`) first, so
  that the lookup of `lcl|Query_2` gives the holder first. Rows `db.hr2.{bp,mb,tx,tn}.lk.*` (M1): `la_pq_SX.faa` is a query with the id `ref|NP_100001.1|`
  and a query `qx`, `la_nq_S.fna` a nucleotide query and `la_tq_S.faa` a protein query with the id `ref|NM_100001.1|`,
  searched with `aH2` or `llnH2` first, whose lookup gives the holder first (review hr2br's `qSX.faa`, `nS.fna`, `tS.faa`).
  `gnnF` (`gnl|TDB|TAG1`) and `agnH` (`gi|8021|gnl|TDB|TAG1`, the same letters; copies of review 3 of line DBID
  pfoff-4's fixtures) with `multidb/nU` and `multidb/nq_21.fna` (rows `db.hr2.tx.d19.*`, line DBID hr-2b) give
  TBLASTX's second query batch a holder that only the first reported. `phQ1` (from `phQ1.fa`, `makeblastdb -dbtype prot
  -parse_seqids`, NCBI 2.17.0: `lcl|Query_1`, `multidb/pq_1.faa`'s qp1 with every seventh letter from the first changed to
  `A`, or `G` for an `A`, but the one in its N-G-L-S-T, and `lcl|other1`, qp1's letters) with `multidb/pq_1.faa` read without
  `-parse_deflines` and `tests/fixtures/phi/nglst.pat` (rows `db.hr2.ps.phi.x7.*`, line DBID phirc, review 1 S1) gives
  PHI-BLAST a subject with the query's generated id, whose table of `nident` alone NCBI writes without the query's letters.
- `pcnc/` (rows `db.hr2.bp.f1.*`, line DBID pcnc, 2026-11-30): three one-record volumes with tax id 9606 whose second
  query batch reports a subject whose holder (from the first batch) is in another volume than the lookup's record, with
  no taxonomy database; `pcnc/README.md` says how they were built. `pcnc/qbig.faa` (rows `db.hr2.bp.f1.big.*`) is the
  same case at the default batch and query block sizes (two blocks).

## `runend/`: batches after the run's end (line RG-XT item X7-2h-U12)

`runend/make_runend.py` (run from `LOSAT/`) writes the queries of the rows `db.runend.*` (`blastp`, `psiblast`,
`tblastx`, `blastn`, `blastx`; `PRE_FETCH_SEQS_LIMIT=0`) from the records of `multidb/` and `tchar/`, each copied byte for byte: the first
query of `multidb/mix2_qc.faa` (`multidb/mix2_q.fna`) hits `ids/noacc_v5` (`multidb/nnp`) alone, and the second's
report loads `multidb/pa`'s (`multidb/na`'s) parsed subject, whose lookup in a list with that database without an
accession table throws and ends NCBI's run (`BLAST Database error`, exit status 2); the third query reads a database of
`tchar/` that NCBI never reaches there: `q_cu2.faa` (`tchar/tc_qu8.faa`'s qu2: `tc_u85_p`'s titles with 0xE9 and a
UTF8String header, the title posts of a batch after the run's end), `q_mz.faa` (`tchar/tc_qv5z.faa`'s z1: the XML2 and
JSON documents' taxid reads), `q_ca.faa` and `q_ma.fna` (FAM's family A, `tchar/tc_qaba`'s first query: in one batch,
the titles that only the report after the load that ends the run reports), `q_mw.fna` (`tchar/tc_qv5.fna`'s w1, a
subject with parsed Seq-ids) and `q_cpa.faa` (mix2_qc's first query, then one query of mix2_qc's second query's letters
followed by FAM A's: the `Hit`s after the one whose load throws, in the report that ends the run). `q_txsrc.fna`
(`ids/ndup_q.fna`'s ndq, then one query of `ids/ndupg.fna`'s letters) is TBLASTX's twin of `ids/ndupg_q.faa` (row
`db.runend.tx.src.0`: the copies of `gi|9006|` that only the report after the run's end shows), and BLASTN's in the
same list (row `db.runend.bn.src.0`) and BLASTX's in that of `db.runend.bp.src.0` (row `db.runend.bx.src.0`: the
translations of ndq and nb3 hit `ids/pdupe_at`'s `gb|EEE00006.1|` copies and `ids/pdupg_at`'s `gi|9007|` copies). The rows `.nva.6s` and
`.nvw.6s` run under `-negative_taxids 999999 -no_taxid_expansion`, a taxid list that applies (without
`-no_taxid_expansion` and without `taxonomy4blast.sqlite3` both programs drop it), under which LOSAT refuses a title
that a reached batch's Seq-aligns read: so they tell a subject that the run never reads from one that they read.
`q_nhpa.fna` (row `db.runend.tx.nhpa.6s`, line WPUB SORT) is a query without hits (`ids/nsort_q4.fna`'s q0),
then one of FAM A's letters and the first 90 of `ENST00000320868.9`'s, each a batch of its own (`BATCH_SIZE=1`):
TBLASTX writes a custom table in one report call for all batches, and a query without hits keeps its number there, so
the second batch is the one in which the run ends, not one after it. NCBI writes the rows of FAM A, with an error
message for each 0xE9 in a title, before the load throws (exit status 2). The queries `q_ej*` are those
of the rows `db.sortjoin.<program>.end.*` ("Two records that match, in a run that a load ends", above).

## `apost/`: outfmt 11 posts of a replaced title byte on a failing device (line RG item T8f)

Rows `db.device.*.apost.*` (`tests/db_search_manifest/<program>.device.tsv`, device `out-full`). The queries
`nslice_qbad.fna`, `bslice_qbad.fna`, `tslice_qbad.faa`, `xslice_qbad.fna` and `p3bad.faa` are `nslice_q.fna`,
`bslice_q.fna`, `tslice_q.faa`, `xslice_q.fna` and `p3.faa` with ` x<0x81>y` after the first title's first word;
`q40bad.faa` and `rnqbad.fna` are `tests/fasta/rps/q40.faa` and `tests/fasta/rps/nq.fna` changed the same way.
`nq.fna` (900 bases), `nq2.fna` (`nq.fna` twice, the second as `nq2`), `lone_bad.fna` (`Subject_9 bad x<0x81>y
title`, 1,350 bases whose first 300 are `nq.fna`'s), `pq.faa` (`nq.fna`'s first frame translated, stops left out) and
`ps_bad.faa` (`lone_bad.fna`'s first frame translated, the same title) are line RG-F's probe inputs of 2026-11-28.
`blastn_nslice.ss` and `tblastx_xslice.ss` are NCBI BLAST+ 2.17.0's `-export_search_strategy` of `blastn -db nslice
-query nslice_q.fna` and `tblastx -db xslice -query xslice_q.fna` (`-num_threads 1`). NCBI's archive stream replaces
the byte (`Error: (803.7) [<program>] Blast4-archive...title`), its handler saves that post, and where the archive's
write then throws the error archive holds it after the archive's messages (its write fault, `error at byte N`, counts
it); where the archive was written (its `Close` alone failed) the post is dropped with the archive's messages — except
in deltablast's PSSM rounds 2+ (`db.device.dl.apost.*` in `deltablast.device.tsv` and `db.dl.apost.*` in
`deltablast.tsv`, using `delta/q_latin.faa`, `apost/p3bad.faa`, and `ids/txr_q.faa`), where NCBI omits the messages
argument and skips `ResetMessages`, so posts before and during rounds 2+ accumulate into the next query's round 1
archive or the trailing error archive on exit 0.

`psp1_s` (rows `db.psp1.db.*`, line PS item PSP1) is the database of `tests/fasta/strategy/substart_s.faa`, which
`tests/fasta/strategy/substart_q.faa` searches with `psiblast -window_size 0 -word_size 3 -threshold 1` into a one-hit
alignment of negative length past its PSSM's last row in round 2. Version 4, no `-parse_seqids`, `.pjs` deleted; run
from `LOSAT/`:

    makeblastdb -in tests/fasta/strategy/substart_s.faa -dbtype prot -out tests/db_search/psp1_s \
        -title "PSP1: substart subjects" -blastdb_version 4
    rm tests/db_search/psp1_s.pjs

Rows `db.xo.bp.*` (line RG series D, item bp-SF1 review L2, `blastp.xo.tsv`): `xonly/q_x1.faa` (one X-only query of 58 letters)
and `xonly/q_x1_hba.faa` (that query, then hba, in one batch; `-max_target_seqs 2`) against `taxfilter/tfp` and, as a subject set,
`taxfilter/tfp.faa`, with and without `-searchsp 1000000`, in outfmt 0, 5, 7, 11 and 16 (NCBI 2.17.0 `-num_threads 1`): the
context that is not valid keeps the options' space and a length adjustment of 0 (`blast_setup.c:778-848`); the rows that
fit `Int8` complement the `l55` rows, where the same context's valid-style space overflowed.

## `x7w/`: found-query keys of a name-only id (line RG item X7-1w)

Rows `db.x7.{bp,ps,dl}.w.*` (`../db_search_manifest/blastp.x7.tsv`, `psiblast.x7.tsv` and `deltablast.x7.tsv`: 4, 6 and 5
rows, all kind `ncbi`, frozen from NCBI BLAST+ 2.17.0). The folder holds 14 KB of inputs: four queries and eight protein
databases. The rows run with `-parse_deflines -max_target_seqs 1` (the deltablast rows also with
`-rpsdb tests/db_search/delta/deltatest`) and `BLASTDB=tests/seqdb/taxdb/good` or `bad_magic`.

- `q_r3gb.fa`, `q_r3rel.fa`, `q_r4ngb.fa` and `q_r4nrel.fa`: one query each, `NAMEA_HUMAN query serpin` with the id
  `gb||NAMEA_HUMAN` (`r3gb`, `r4ngb`) or `tr||NAMEA_HUMAN` (`r3rel`, `r4nrel`). They are the probe's `fx/q_*.fa`
  (`remaining-gaps-20261112/X/x2/x71w/fx`) copied under lower-case names.
- `r3gb_hi_t`, `r3rel_hi_t`, `r3rel_lo_t`, `r4ngb_hi_n`, `r4ngb_hi_t`, `r4ngb_lo_t`, `r4nrel_hi_n`, `r4nrel_lo_t` (each
  with `.phr .pin .pjs .pog .psd .psi .psq`): databases of two subjects, subject A (`ref|YP_555555.1|`) and subject W
  (`sp|P01001.1|NAMEA_HUMAN` in the `r3*` databases, `sp||NAMEA_HUMAN` in the `r4*` ones). `hi` and `lo` name the two
  orders of the sequences in the database (A and W exchange their sequences). `_t` databases carry the taxid 9606 for
  W (`makeblastdb -taxid_map`, `W -> 9606`); `_n` databases carry none.
- Rows: the six `*.w.{nrel,ngb}.hi.fc` rows (`6 qseqid sseqid sallseqid evalue bitscore`, `taxdb/good`, W without a
  taxid; databases `r4nrel_hi_n` and `r4ngb_hi_n`) are the cells where LOSAT wrote a wrong byte: NCBI prints W's own
  `sp||NAMEA_HUMAN`. The nine other rows (taxid 9606 for W, `taxdb/bad_magic`) are former over-refusals: `bp.w.rel.hi.f6`
  (`r3rel_hi_t`), `bp.w.ngb.hi.f0` (`r4ngb_hi_t`), `ps.w.rel.hi.f0` (`r3rel_hi_t`), `ps.w.gb.hi.f6` (`r3gb_hi_t`),
  `ps.w.nrel.lo.f6` (`r4nrel_lo_t`, W past the cut), `ps.w.ngb.lo.it2.f6` (`r4ngb_lo_t`, `-num_iterations 2`: round 2
  reads W), `dl.w.ngb.hi.f6` (`r4ngb_hi_t`), `dl.w.rel.lo.f0` (`r3rel_lo_t`, W past the cut) and
  `dl.w.nrel.lo.it2.f6` (`r4nrel_lo_t`, `-num_iterations 2`). The suffix is the output format (`fc`: the custom
  `6 ...` columns above; `f0`, `f6`: `-outfmt 0`, `-outfmt 6`). The frozen bytes are the probe's NCBI cells (outfmt 0
  differs only in the database title's case and the posted date); all 15 rows fail on the probe's arm h binary (a build of
  26e6877ed9, without the key change: wrong ids, or a refusal with rc 1).
- How they were made: `x2/x71w/impl1/x7w_build/build.sh` copies the probe's `fx/q_*.fa` and `fx/d_*.fa` and builds each
  database with the official NCBI 2.17.0 `makeblastdb -dbtype prot -parse_seqids -blastdb_version 4` (one run per oracle
  lock; `-taxid_map` for the `_t` databases from `fx/tax_*.txt`); logs `x2/x71w/impl1/x7w_build/*.mklog`.

- `q_r3rel2.fa` (line DBID item s7wk-dl fix 1, 2026-12-05): `q_r3rel.fa`'s query, then a copy named `q2` (`q2
  second query serpin`). Row `db.x7.s7.dl.dbtax` (`deltablast.x7.tsv`, NCBI's bytes): DELTABLAST against `r3rel_lo_t`
  with `BLASTDB=tests/seqdb/taxdb/bad_magic PRE_FETCH_SEQS_LIMIT=2`: the prefetch counts the batch's 4 Seq-aligns, above
  the limit, so it is off and NCBI writes no taxonomy database error (probe `dbw2` in
  `blastdb-ids-20261021/R/ad72/s7dlrv1/work/p/`).

### `x7w/f_*`: rows `db.x7.wf.*` (fix round 1 of X7-1w, review 1's F2 and F1)

Rows `db.x7.wf.{bp,bn,bx,tn,tx}.*` (the `x7` files of blastp 25, blastn 5, blastx 12, tblastn 12, tblastx 2: 53 `ncbi`
rows frozen from NCBI BLAST+ 2.17.0, 3 `losat-rejection` rows of outfmt 6). The `f_*` files hold 39 KB: queries
`f_q_*.fa` / `f_nq_*.fa`, subjects `f_s_*.fa` / `f_ns_*.fa` (also run as `-subject`), and eight databases built from the
subjects (`f_r4nrel`, `f_r3rel`, `f_r2rev` protein; `f_n_r2rev`, `f_tn_r4nrel`, `f_tx_r2rev` nucleotide; `f_bx_r2rev`,
`f_sm_r4nrel` protein), all with `-parse_deflines`.

- F2 (`bp.ge`, `bp.dg`, `bn.ge`: refusals; `bp.g2`: NCBI's bytes): a query `gb||LOCUSY` (`dbj||LOCUSY`) beside the
  `-subject` `emb||LOCUSY` (`gb||LOCUSY`), which NCBI's scope finds by the name alone and shows as the query; two
  subjects `emb||LOCUSY` and `gb||LOCUSY` (query `ref|NP_000009.1|`), each its own record. Files of review 1's probe
  `x2/x71w/review1/f1/fx` (`q_G`, `q_Gd`, `q_N`, `s_Ge`, `s_Gg`, `s_G2`, `nq_G`, `ns_Ge`).
- F1 (outfmt 0, `-seg yes` or `-lcase_masking`): the query 340 aa `A(1-100) + B + a mask run (300-320) + C` against
  the subject 450 aa `D(1-289) + A + E` (HSP q1-100 / s290-389), with the id pairs R4nrel (`tr||NAMEA_HUMAN` /
  `sp||NAMEA_HUMAN`), R3rel (`tr||NAMEA_HUMAN` / `sp|P01001.1|NAMEA_HUMAN`), R2rev (`ref|NP_000001|` /
  `ref|NP_000001.1|`) and V4nrel (`sp||NAMEA_HUMAN` / `tr||NAMEA_HUMAN`): NCBI draws the query's mask at the subject
  row's places, where the HSP meets it (`showalign.cpp` `x_FillLocList`). BLASTP files from review 1's `fx`; BLASTX,
  TBLASTN and TBLASTX files from the translated probe `x2/x71w/fix1/tr/fx` (the same layout in each program's
  units); BLASTN `f_nq_r2rev_lc.fa` / `f_ns_r2rev.fa` (`ref|NM_000001|` / `ref|NM_000001.1|`, 340 and 450 nt) made by
  `x2/x71w/fix1/rows/mk_bn.py` (seed 20261130).
- `bx.r2rev.sub`, `tn.r2rev.sub` (fix round 2: `ncbi` rows, rc 255 and rc 0): the query `ref|NP_000001|` beside the
  `-subject` `ref|NP_000001.1|`, where NCBI's BLASTX and TBLASTN stop with the C++ exception "Segment lengths in
  std-seg alignment are inconsistent with sequence types" (rc 255) where they make the pair's Seq-align (outfmt 0: the
  prolog only; outfmt 6: nothing), and run without an HSP (`.noh`, `-evalue 1e-200`).
- How they were made: `x2/x71w/fix1/rows/build.sh` (official NCBI 2.17.0 `makeblastdb -parse_seqids
  -blastdb_version 4`, one run per oracle lock; logs `*.mklog`), rows by `add_rows.py`, frozen one row per lock
  (`freeze.sh`).
- Fix round 2 (review 2's D1 and D2; `x2/x71w/fix2/rows/add_rows.py`, frozen by `freeze.sh` one row per lock):
  D1 `bp.r4nrel.{db.seg,sub.lc}.f1-4`, `bp.v3rel.sub.lc.f1-4` (`f_q_v3rel_lc.fa` / `f_s_v3rel.fa`, `sp||NAMEA_HUMAN`
  beside `tr|A0A001.1|NAMEA_HUMAN`), `bp.sm.r4nrel.f2/f4` (`f_sm_r4nrel`: `makeblastdb -parse_seqids -mask_data
  -blastdb_version 4` of review 1's `ss_R4nrel.fa` and its segmasker mask; query `f_q_sm_r4nrel.fa`) and
  `bn.r2revb.sub.lc.f1/f3` (`f_nq_r2rev_b.fa` / `f_ns_r2rev_b.fa`, review 2's `fxbn` R2rev): outfmt 1-4 place a mask
  at the first row whose id Matches the mask's and whose range meets it. D2 (`bx`, `tn`): `r2rev.sub.f0/f6` (rc 255),
  `r2rev.sub.noh.f0`, `mq.b1.f0` (`f_q_<program>_mq_ab.fa`: `lcl|other` then `ref|NP_000001|`, `BATCH_SIZE=1`: the
  first batch's report, then the stop), `c5pir.sub.f0` (`f_q_<program>_c5pir.fa` / `f_s_<program>_c5pir.fa`:
  `pir|ABCD|` beside `gb||ABCD`, rc 0) and `c1qmulti.sub.f6` (`f_q_<program>_c1qmulti.fa`: `gb|AB000002.1|ref|NP_000001|`
  beside `ref|NP_000001.1|`, rc 0); files of review 2's `fxtr` and fix round 2's probe `mq`.
- Fix round 3 (review 3's D-H1; `x2/x71w/fix3/rows/add_rows.py`, frozen by `freeze.sh` one row per lock): BLASTX
  and TBLASTN stop with rc 255 only where the remap of the pair's Seq-align to the `-subject` location takes the two
  ids for one sequence (one is the other, or among its `CSeq_id::GetMatchingIds`), not wherever they Match.
  `r4nrel.sub.lc.f6` (`tr||NAMEA_HUMAN` beside `sp||NAMEA_HUMAN`, rc 0), `e2pdb.sub.f0` (`f_q_<program>_e2pdb.fa` /
  `f_s_<program>_e2pdb.fa`: `pdb|1ABC|A` beside `pdb|1ABC|`, rc 0), `n2spver.sub.f6` (`sp|P01001|` beside
  `sp|P01001.1|`, rc 0) and `c8embver.sub.f6` (`emb|AB000005|` beside `gb|AB000005.1|`, rc 255); files of review
  2's `fxtr` (`e2pdb`) and fix round 3's probe `fxn3` (the letters of review 2's `fxtr` C0rev under new ids).

## `kb12d/`: query masks beside alignment rows that name a database sequence (line RG-KB item 12d)

Rows `db.kb12d.*` (`../db_search_manifest/<program>.kb12d.tsv`, 40 rows over blastn, blastp, blastx, tblastn and
tblastx; formats `0`, `0` with `-html`, `1` and `3`) and the blast_formatter rows `kb12d_*` of
`../blast_formatter/cases.tsv`. Made by the probe of `remaining-gaps-20261112/K/kb/i12d` (`fx_make.py`, 2026-11-28)
and item 12c's `fx_make.py` (`K/kb/i12c/keep`), with NCBI BLAST+ 2.17.0 on ws (env_blast; databases version 5,
`makeblastdb -parse_seqids`). They cover NCBI drawing a query's masks on a subject row whose Seq-id matches the
query's (layout `a` puts the mask where only the subject row can show it).

- `db_<program>.fa` and the database `db_<program>` (title `kd12d <program>`, 24 sequences for blastn): one subject
  per kind and layout, `F + A + G` (layout `a`) or `A + G` (layout `b`), with ids `gb|KCW92nnn.1|`, `gb|KCW92nnn|`
  (kind `U`) or `lcl|Query_1` (kind `G`).
- `q_<program>_<K>_<L><S>_<M>.fa`: one query each. `K`: `V` = `gb|X|` against the database's `gb|X.1|` (another
  version of the same sequence), `C` = `emb|X|` against `gb|X.1|` (another record of that id), `N` = an id that names
  no database sequence (control), `G` = no id (`lcl|Query_1` generated without `-parse_deflines`; the blast_formatter
  rows). `L`: `a` = `A + M + T` (the mask lies beside the alignment's query part), `b` = `M + A + T`. `S`: `p` = the
  subject as written, `m` = its reverse complement (nucleotide subjects). `M`: `flt` = a low-complexity window that the
  program's default filter masks (DUST; SEG with `-seg yes` for blastp), `lc` = lower case read with `-lcase_masking`.
- `sdb_blastp`, `sdb_blastx` (with `sdb_*.fa` and `sdb_*.asnb`): databases with SEG masks (`segmasker -parse_seqids
  -outfmt maskinfo_asn1_bin`, then `makeblastdb -mask_data`; algorithm id 21, read with `-db_soft_mask 21`);
  `s_blastp_V_p.fa`, `s_blastx_V_p.fa`: their queries (`gb|X|` against `gb|X.1|`, a low-complexity window that the
  subject's mask covers, run with `-seg no`).
- `kcn` (with `kcn.fa`) and `qnn_ctl_rev_2.fna`: item 12c's nucleotide database (per id kind a subject and a better
  `lcl|kcb<i>` hit) and its `ctl_rev` query at position 2 (`gb|KCW91010|`, hitting `lcl|kcb9` first and
  `gb|KCW91010.1|` second); rows `db.kb12d.tblastx.c.ctl_rev2.*`.
- `../blast_formatter/in/kb12d_blastn_G_ap_flt.asn`, `kb12d_blastp_G_ap_lc.asn`: NCBI `blastn` / `blastp -db
  ../db_search/kb12d/db_<program> -query ../db_search/kb12d/q_<program>_G_ap_<M>.fa -evalue 1e-5 -outfmt 11` run in
  `../blast_formatter` (the archive keeps that database path).

## `kb12e/`: blastn subject masks of a database sequence whose first Seq-id is not its Seq-align id (line RG-KB item 12e)

Rows `db.kb12e.blastn.*` (`../db_search_manifest/blastn.kb12e.tsv`, 31 rows; formats `0`, `0` with `-html`, `1`, `2`,
`3` and `4`). Made by the probe of `remaining-gaps-20261112/K/kb/i12e` (`fx12e.py`, `gen12e.py`, `probe12e.py`,
`probe12f.py`, 2026-12-01) with NCBI BLAST+ 2.17.0 on ws (env_blast; databases version 5,
`makeblastdb -parse_seqids -mask_data`). NCBI keeps a database sequence's subject masks under the first Seq-id of its
own header (`CSeqDB::GetSeqIDs(oid).front()`, seqinfosrc_seqdb.cpp:115-117) and a pairwise row looks them up by the
Seq-align's id (showalign.cpp:1047-1052, 1247-1250). Where the two differ (`gb|AB123456.1|gi|1234|`: first `gb`,
Seq-align id `gi|1234`; several deflines) the row shows no subject mask (no lower case in the `Sbjct` line, outfmt 0
and `-html`; the query-anchored outfmt 2 and 4 show a subject's masks too and change the same way: rows `.f2` and
`.f4` differed from dev before #1847); outfmt 1 and 3 write no masks and are controls that dev already wrote alike (rows `.f1`, `.f3`).

- `dust_gbgi`, `dust_gifirst`, `dust_multi`, `dust_noparse` (each with `<name>.fa` and `<name>.asnb`, DUST masks,
  `dustmasker -outfmt maskinfo_asn1_bin`, algorithm id 11, read with `-db_soft_mask 11`): one sequence each, defline
  `gb|AB123456.1|gi|1234|` (masks not shown), `gi|1234|gb|AB123456.1|` (first Seq-id = Seq-align id: shown; control),
  two deflines `lcl|subj1` and `gi|4321|gb|AB654321.1|` (not shown), `gb|AB123456.1|gi|1234|` made without
  `-parse_seqids` (both ids `gnl|BL_ORD_ID|0`: shown; control).
- `lc_embgi`, `lc_same`: lower-case masks (`convert2blastmask -masking_algorithm repeat`, algorithm id 40, read with
  `-db_soft_mask 40`) on `emb|CAA12345.1|gi|5555|` (not shown) and `gb|AB123456.1|` (shown; control).
- `q_qa`, `q_qb`, `q_qm`, `q_q2`, `q_qe` (`lcl|q1 query`): the subject's mask ends where the alignment starts (`qa`),
  lies inside it (`qb`), inside it on the minus strand (`qm`), two HSPs with a mask each (`q2`), the alignment ends
  where the mask starts (`qe`); `q_qb_gb.fa`: `qb` with the id `gb|AB123456|` that names `gb|AB123456.1|`.
- `x_a`, `x_b`: two databases in one `-db` whose sequences share the Seq-align id `gi|1234` (`gi|1234|gb|AB111111.1|`
  and `gb|AB222222.1|gi|1234|`), with the same DUST masks: rows `db.kb12e.blastn.x.*`. They cannot tell whose masks a
  row shows (both sequences have the same), which the `xm` rows can.
- `xm_as_a`, `xm_as_b`, `xm_bs_a`, `xm_bs_b`: the same two sequences with different masks (a: lower case at the
  alignment, b: lower case at 30-50), as variants `as` (a is the stronger hit) and `bs` (b is). NCBI shows on both rows
  the masks of the sequence whose first Seq-id is `gi|1234` (a), also when it is the weaker hit or hidden by
  `-num_alignments 1`: rows `db.kb12e.blastn.xm.asab.s0`, `.asab.s1`, `.bsab.s1`.

## `kb7e/shown_*`: a repeated query shows the earlier record's id (line RG-KB item 7e, 2026-12-06)

Rows `db.kb7e.shown.*` (`../db_search_manifest/<program>.kb7e.tsv`, 10 rows over blastp, psiblast, deltablast, blastn,
blastx, tblastn and tblastx; formats `0`, `5`, `7` and `15`), frozen from NCBI BLAST+ 2.17.0 with `-parse_deflines`. Each
query file holds `>gb|AB000001.1|ref|<acc>_000001.1| q one` then `>ref|<acc>_000001.1| q two` with the same letters
(`NP` for the protein queries, `NM` for the nucleotide ones): NCBI's scope finds the first record's Bioseq for the
second's Seq-id, so the second is shown as `Query= AB000001.1 q one` and with the query id `AB000001.1` (psiblast, which
reads each query in a batch of its own and whose formatter empties the scope after each batch, only in outfmt 5 and with
`-subject`, where the scope spans the run); the tabular rows of the second carry `AB000001.1` too
(`db.kb7e.shown.tx.7`). Rows `db.kb7e.shown.rb.0` (rpsblast), `.rt.5` (rpstblastn), `.bs.0` (blastp `-subject`) and
`.ss.0` (psiblast `-subject`, `Query= AB000001.1 q one`) cover the programs and the form that the first ten rows leave out.

- `shown_p.faa`: the protein pair (letters of `../delta/dbs.faa`'s `s1`), against `../delta/dbs` (blastp, psiblast);
  `shown_p3.faa`: the pair and a third query `lcl|q3` (`s2`), so the repeat is not the batch's last (deltablast,
  `-rpsdb ../delta/deltatest`).
- `shown_bn.fna`, `shown_bx.fna`, `shown_tn.faa`, `shown_tx.fna`: the pair with the letters of the first query of
  `../q1c/pf1_<bn|bx|tn|tx>`, against `../nslice`, `../bslice`, `../tslice` and `../xslice` (tblastx with `-evalue
  1e-20`).

## `kbx73/`: a database sequence whose display id only is a query's id, in blast_formatter (line RG-KB item X7-3 PR-A)

The blast_formatter rows `kbx73_*` of `../blast_formatter/cases.tsv` (92 rows; NCBI BLAST+ 2.17.0, 2026-12-01, by
`remaining-gaps-20261112/K/kb/ix73/a1/rowgen_a1.py`, inputs of the probe `K/kb/ix73` (`probe73.py`)). They cover NCBI's
description table, which looks the title of a subject up a second time by its display id: the database sequence
`gi|91008|lcl|kcd8` (title `kc12c disp subject`) found as the query `lcl|kcd8 q disp pos1` writes the display id and the
query's title on its line; the heading `>`, `Length=` and the rows stay the sequence's.

- `kcp` (with `kcp.fa`, 20 sequences) and `kcn` (with `kcn.fa`): the protein and the nucleotide database, made by item
  12c's `makeblastdb -parse_seqids` (the sequence with `gi|91008|lcl|kcd8` is one of the 20).
- `q_<p>_<k>.faa|fna`: one query each; `p` = `bp` (blastp), `ps` (psiblast), `bn` (blastn); `k` = `disp1`, `disp2`
  (`>lcl|kcd8 q disp pos1|2`: the display id of the database sequence, not its Seq-align id) or `own1` (the database
  sequence itself, an EQUAL control).
- `../blast_formatter/in/kbx73_<p>_<k>.asn`: NCBI `blastp|psiblast|blastn -db ../db_search/kbx73/kcp|kcn -query
  ../db_search/kbx73/q_<p>_<k>.<ext> -evalue 1e-10 -parse_deflines -num_threads 1 -outfmt 11` run in
  `../blast_formatter` (the archive keeps that database path).
- Rows `kbx73_<p>_<k>_<pd|np>_<fmt>`: `pd` = `-parse_deflines`, `np` = without; `fmt` = `0`, `0h` (`-html`), `0g`
  (`-show_gis`), `1`, `2`, `3`, `4` (84 rows of the `disp` cells), and `kbx73_<p>_own1_pd_0` (3 controls).
- Fix rounds 1-2 (review A1, 2026-12-01; `K/kb/ix73/a5/probe_a5.py`, `freeze_a5.py`, `K/kb/ix73/a7/freeze_a7.py`):
  `q_bp_xq.faa` (`lcl|kcz9` then `lcl|kcd8`, blastp on `kcp`, one object): query 1's line writes query 2's title (rows
  `kbx73_bp_xq_*`). `q_bp_t6w.faa` (`>lcl|kcd8 , ,`, blastp on `kcp`): NCBI's description line takes the title `, ,`,
  which its x_CleanAndCompress reads past the end of, and NCBI crashes; LOSAT's refusal (row `kbx73_bp_t6w_pd_0`,
  `refused/`). tblastn and blastx archives of these titles (NCBI writes the query's title by the rules of the query's
  molecule) have no row: blast_formatter's pairwise formats refuse translated searches.
- `q_bn_tpe1.fna` (`>tpe|BN000025.1| q own_tpe`, the letters of `../ids/nucl.fna`'s 25 records) and `q_bp_tpg1.faa`
  (`>tpg|DAA00016.1| q own_tpg`, the letters of that record of `../ids/prot.faa`): rows `db.x73.bn.own_tpe.*` and
  `db.x73.bp.own_tpg.f0` and `.f1`-`.f4` (outfmts 1 to 4, PR-C review C1, 2026-12-05; `../db_search_manifest/blastn.x73.tsv`, `blastp.x73.tsv`; line RG-KB item X7-3 PR-B, slice
  b-4u, 2026-12-05, against `../ids/nucl_v5` and `prot_v5`): a database sequence with a third-party id found as the
  query by its own id; NCBI's heading prefixes the query's title with `TPA: ` (`CDeflineGenerator` of a Bioseq
  without a Blast-def-line), its description line does not (`fLeavePrefixSuffix`).
- `q_rp_weak1.faa` (`>ref|XP_000101.1| q weak_unver pos1`, the letters of `../kb12c/qrp_own_gnl_1.faa`): rows
  `db.x73.rps.weak_unver.mp1d.*` (`../db_search_manifest/rpsblast.x73.tsv`; review B1 of X7-3 PR-B, F3, 2026-12-05,
  against `rps_mini` with `../rps/wk101.*`, whose profile 101 has the unversioned `ref|XP_000101|`): NCBI's scope finds
  the query weakly by the profile's id and writes the query (its ids, title, length and letters), as for an own id.
- `bx_punct_q.fna` (`>lcl|kco1 , ,`, the letters of `bx_rt1_q.fna`): row `db.x73.bx.own_lcl.punct.f0.reject`
  (`../db_search_manifest/blastx.x73.tsv`; line RG-KB item X7-3 PR-D review fix f1c, 2026-12-07, review D4 NEW
  MEDIUM-1), BLASTX against `../kb12c/kcp`: NCBI's scope finds the query for `kco1`, and NCBI BLAST+ 2.17.0 crashes on
  its title (exit status 139). LOSAT refuses it in BLASTX and RPSTBLASTN, whose databases hold proteins: approved
  exception 2 of PD-LOSAT-NCBI-DEFECTS, which lets a nucleotide title of punctuation stop at the end of the string, is
  BLASTN's, TBLASTX's and TBLASTN's, and the title's cleaning follows its Bioseq's molecule (DECISIONS KB-F1-5,
  Owner-delegated under the standing rule of 2026-09-29 and 2026-10-07; rejected: extending exception 2 to BLASTX).
- `dbsm1`, `dbsm2` (with `dbsm1.fa`, `dbsm2.fa`; one sequence `ref|NM_912002.1|` each, DUST masks stored) and the
  queries `q_bn_dbsm1.fna`, `q_bn_dbsm2.fna` of the same id: rows `db.x73.bn.dbsm.{a1,a2,a2m}.{f0,f0h}`
  (`../db_search_manifest/blastn.x73.tsv`; line RG-KB item dbsm, 2026-12-22; `-db_soft_mask 11 -parse_deflines
  -evalue 1e-10`, outfmt 0 with and without `-html`). The query is found as the database record, so the subject row
  shows the found letters and then `-` past their end; NCBI places a stored mask by the Seq-align's map, on those `-`.
  `dbsm1` (a1): `../kb12c/qnn_own_ref_2.fna`'s 960 letters with 340-379 and 400-439 set to `A`, the query its letters
  301-660 (masks 340-439 and 495-501, 0-based; the second lies wholly past the found letters). `dbsm2` (a2): random
  letters of seed 20261222 around a shared core (the query 700 letters, the HSP q 101-400 / s 601-900; the mask
  680-719 straddles the found letters' end at 700). Rows `a2m` (`q_bn_dbsm2m.fna`, the reverse complement of
  `q_bn_dbsm2.fna` under the same defline, on `dbsm2`): the HSP is Plus/Minus and the found subject row is `-` in all
  300 columns, with the masks tagged on those `-`. Made by the generators `gen_a1.py`, `gen_a2.py` of
  `remaining-gaps-20261112/K/kb/m65/prb63b/a_dbsm/` (kept outside the repository), then with NCBI BLAST+ 2.17.0 in
  this directory:

      dustmasker -in dbsm1.fa -parse_seqids -outfmt maskinfo_asn1_bin -out dbsm1.dust.asnb   (not kept)
      makeblastdb -in dbsm1.fa -dbtype nucl -parse_seqids -mask_data dbsm1.dust.asnb -out dbsm1   (likewise dbsm2)


## `kb12c/qpp_sev*`, `qnn_sev*`: a query file that repeats a Seq-id (line RG-KB item b5-2, PR 2011, 2026-12-09)

Rows `db.x73.bp.sev.*`, `db.x73.bp.sevd.*` (`../db_search_manifest/blastp.x73.tsv`, 31 rows) and `db.x73.bn.sev.f0`,
`db.x73.bn.sevd.f0` (`blastn.x73.tsv`), frozen from NCBI BLAST+ 2.17.0 with `-evalue 1e-10 -parse_deflines`. Each query
file holds two records with one Seq-id, so NCBI's scope has two Bioseqs for the id of a database sequence that is found
as a query; it keeps the record that was added first, and the `sev` reports write that record's title, length and
letters for the sequence (`lcl|kco1` of `kcp`, the database of `kbx73/`), the `sevd` reports its title (the
description line of `lcl|kcd8`).

- `qpp_sev.faa` (the `pos1` and `pos2` records of `qpp_own_lcl_*.faa`, both `>lcl|kco1`) and `qpp_sevd.faa` (those of
  `qpp_disp_*.faa`, both `>lcl|kcd8`, the display id of the database sequence `gi|91008|lcl|kcd8`): rows `sev` (the id is
  the sequence's own) and `sevd` (the id is its display id). `sev` has formats `0`, `0h` (`-html`), `0g`
  (`-show_gis`), `1` to `7`, `8`, `10`, `11`, `12`, `13` to `16` and `18`; `sevd` has `0`, `0h`, `0g` and `1` to `4`, the
  formats that read the display id. The `pos1` record is the one NCBI writes in all of them, not the second one.
- `qpp_sevd_sk1.faa` and `qpp_sevd_sk2.faa` (rows `db.x73.bp.sevd.sk1.ql.f0` and `sk2.ql.f0`, `-query_loc 11-120`): the
  repeat is a record of 5 letters (`>lcl|kcd8 SKIPPED short rec`), which `-query_loc` skips (NCBI adds it to the scope
  before it throws on the range, `blast_fasta_input.cpp:395`, `:450-453`; the batch reader passes over it,
  `blast_input.cpp:153-155`). In `sk1` it comes first: the scope's first record for the id is the 5-letter one and NCBI
  fails with `CSeqVector_CI: cannot locate segment at 0` (exit 3, prolog only), which LOSAT matches. In `sk2` it comes
  after the searched record: NCBI writes the searched record (`Query= kcd8 q disp pos1`), and LOSAT no longer refuses the
  skipped repeat.
- `qnn_sev.fna` and `qnn_sevd.fna` (the same letters as DNA; rows `db.x73.bn.sev.f0` and `bn.sevd.f0`): NCBI's BLASTN
  fails with exit 3 (`CSeqVector_CI: cannot locate segment at 480`, the prolog only on stdout), and LOSAT fails alike.
- `qpp_sevd_sk3.faa` (rows `db.x73.bp.sevd.sk3.ql.b1.f5`, `sk3.ql.b1.f0` with `BATCH_SIZE=1`, and `sk3.ql.f5`; review
  rv_b57 LOW-1): `>lcl|kqa8` (searched, the letters of the `pos1` record), the 5-letter `>lcl|kcd8` (skipped by
  `-query_loc 11-120`) and the 160-letter `>lcl|kcd8` (searched). NCBI's scope finds the skipped record for the searched
  repeat itself (`CSeqVector_CI: cannot locate segment at 0`): exit 3 where the repeat is alone in its batch, the query's
  message (`Iteration_message`, exit 0) where one batch holds all three. LOSAT fails and writes alike.

Rows `db.x73.bp.wsev.*` (38), `db.x73.bn.wsev.*` (7) and `db.x73.ps.wsev.*` (4) (review rv_b57 MEDIUM-1 of item b5-2),
frozen from NCBI BLAST+ 2.17.0 with `-evalue 1e-10 -parse_deflines` (three runs alike, one without network): a query file
of two records whose ids NCBI's scope matches to the id of a database sequence, which it finds as a query. NCBI takes
the first added record that holds the id's own handle, else, of the records that match weakly, the one of the better
version (`x_GetSeqMatch` skips a match that the current one is better than); LOSAT writes that record
(`ScopeIndex::finds_added`; where no match is better than every other, the record that NCBI's walk of the matches in
the order of their packed numbers ends at, `seqid::relation::weak_match_choice`, decision KB-60-FOLD) and refuses where
that walk can end at two records (their order in memory decides).

- `qpp_wsev_v12.faa` and `v21` (`gb|KCW91004.1|` and `gb|KCW91004.2|`, in either order, against the unversioned
  `gb|KCW91004|` of `kcp`): the `.2` record. `v12` has the 19 formats of `sev` and `f6t`; `v21` and the cells below have `0`, `5`
  and `6 qseqid sseqid stitle slen sseq` (`f6t`).
- `qpp_wsev_u1.faa` and `1u` (`gb|KCW91004|` and `gb|KCW91004.1|`, in either order): the `gb|KCW91004|` record, the
  id's own handle. `qpp_wsev_nm.faa` (`gb|KCW91006.1|KCNAMEF` then `gb|KCW91006.2|KCNAMEF` against `gb||KCNAMEF`): the
  `.2` record. `qpp_wsev_v11.faa` (`gb|KCW91004.1|` twice) and `qpp_wsev_pp.faa` (`pir||KCPIR7` twice, against
  `pir|KCPIR7|`): the first record.
- `qnn_wsev_v12.fna` and `v21` (the same ids as DNA, against `gb|KCW91004|` of `kcn`): BLASTN writes the `.2` record
  (formats `0`, `5`, `f6t`); `qnn_wsev_v11.fna` (row `db.x73.bn.wsev.v11.f0`): NCBI fails as in `bn.sev.f0` (exit 3),
  and LOSAT fails alike. `db.x73.ps.wsev.v12.*` and `ps.wsev.u1.*` (`psiblast`, formats `0` and `f6t`): as in BLASTP.
- Still refused, where NCBI writes the record: the same accession with and without its version in BLASTN (`u1`, `1u`),
  a name with and without an accession (`gb||KCNAMEE` and `gb|KCW91005.1|KCNAMEE`, in any program), `pir||KCPIR7` beside
  `gb|KCPIR7.1|` in BLASTP (handles of two trees), and these ids in `tblastn` and `blastx` (a protein query with the
  id of a DNA database sequence, made-up input) with `-outfmt` `5`, `6`, `7`, `10`, `13` to `16` and `20`; their
  `-outfmt` `0` to `4` are written. No row is frozen for them.

Row `db.b5psi.dl.cdd0.it2` (`../db_search_manifest/deltablast.b5psi.tsv`; review R4-4 of PR 2011, 2026-12-24), frozen
from NCBI BLAST+ 2.17.0 with `-rpsdb ../delta/deltatest -evalue 1e-10 -parse_deflines -num_iterations 2
-show_domain_hits -outfmt 5`: a domain hit whose id a query holds, in the run's scope that outfmt 5 keeps.

- `kcw0` (`makeblastdb -parse_seqids`, title `kc12c kcw0`): ordinal 0 `gb|KCW91004|` (120 letters, the unversioned
  accession of `kcp`'s sequence) and ordinal 1 `lcl|kcb3`.
- `qpp_cdd0_v12.faa`: `>gnl|CDD|29117` (the id of `deltatest`'s ordinal 0, serpin letters), then `gb|KCW91004.1|` and
  `gb|KCW91004.2|`. The first query's domain hit `gnl|CDD|29117` shows that query's record, and both later queries
  write `gb|KCW91004.1|` for `gb|KCW91004|`: the domain hit is a lookup of its own Seq-id, so the `-db` sequence of
  the same ordinal keeps its own first lookup, at the `.1` query. LOSAT refused here while it noted first lookups by
  ordinal.

## `bptg/`: BLASTP's holder check with `taxdb.bti` found (line RG series D, item bp-taxgate)

Rows `db.bptg.*` (`tests/db_search_manifest/blastp.bptg.tsv`). Committed under `tests/db_search/bptg/`: `gen.py`; the FASTA
files `pa.faa` (A `gi|7001|ref|XA_000001.1|` and E `gi|7005|…`), `pb.faa` (B `gi|7002|…XB` whose second line holds A's
ids) and `pc.faa` (C `gi|7003|…XC` whose second line holds A's ids, and D `gi|7004|…` of taxid 150); `pc.taxmap` (C and A
99990, D 150); the queries `q1A.faa`, `q1B.faa`, `q1C.faa`; and the database files of `pa`, `pb` and `pc` (`.pdb .phr
.pin .pjs .pnd .pni .pog .pos .pot .psq .ptf .pto`). `gen.py bptg L1` (the all-candidates survey's generator, 2026-11-29)
wrote the `.faa` and `.taxmap` files and the queries; it writes three more kinds of file that are not kept
(`pc_noD.faa`, `q1?.fna`, `q1?_mts.faa`). Each query file holds two queries: `q1_<X>best` hits B, A, C and D, the
named one best (weaker E hits too), and `q2_A`, a copy of A's letters, hits A (E-value 1.8e-158) and, weakly (E-values
0.66 to 4.1), E, B, C and D. The databases were made with `makeblastdb -dbtype prot -parse_seqids` of NCBI BLAST+ 2.17.0
(version 5) with taxid 9606 (`pa`, `pb`) and `-taxid_map pc.taxmap` (`pc`: C 99990, D 150). With
`BLASTDB=tests/seqdb/taxdb/offset_last_past_end` taxid 99990's lookup writes `Error: Offset error at end of taxdb file.`
and D's 150 (= 99990 & 255) takes the same slot of `pc`'s taxonomy cache. With `BATCH_SIZE=1` and a table that reads
nothing of the subject, NCBI's prefetch of `q2_A`'s batch reads C (the holder that its places give for A's
`gi|7001`) and writes the offset error again; LOSAT refuses there (`db.bptg.{pc,cp}.q1?.b1.reject`, three holders
`db.bptg.pbc.q1B.b1.reject`), and writes NCBI's bytes where the holder's texts equal A's (`pa pb`) or the queries share
one batch.

Rows `db.pfb.*` (`tests/db_search_manifest/blastp.pfb.tsv`; line RG series D, item pf-batch, 2026-11-30) add `pb2.faa`
(B2 `gi|7008|ref|XI_000001.1|`, its own letters, whose second line holds A's ids), the database files of `pb2` (the
same twelve extensions), and the queries `h2.faa` (records `b1_C`, `b2_D`, `b3_A`, `b4_B2`, `b5_A`) and `h2ctl.faa`
(`b1_C`, `b2_D`, `b3_A`), each record one subject's letters, so that with `BATCH_SIZE=1` and `-max_target_seqs 1` each
batch's best hit is that subject. `gen.py` writes them too (B2's letters from seed 108); `pb2` was made with
`makeblastdb -in pb2.faa -dbtype prot -parse_seqids -taxid 9606 -out pb2` of NCBI BLAST+ 2.17.0 (version 5). With
`-db "…/pa …/pc …/pb2"` the volumes are opened in the order of their names (`pa`, `pb2`, `pc`), so the OIDs are A 0, E 1,
B2 2, C 3, D 4. NCBI's places give C for A's `gi|7001` at `b3_A`'s prefetch (the offset error again, as above) and B2
at `b5_A`'s; LOSAT checks each batch with its own prefetch's holder and refuses at `b3_A`
(`db.pfb.bp.h2.6.reject`, `db.pfb.bp.h2ctl.6.reject`), and with `BLASTDB=tests/seqdb/taxdb/good`, where no lookup
writes a text, writes NCBI's bytes (`db.pfb.bp.h2.ok.6`).

`pcn` (the database files `pcn.*`, the same twelve extensions) is `pc_noD.faa` of `gen.py bptg L1` (C only, taxid 99990), made with
`makeblastdb -dbtype prot -parse_seqids -taxid_map pc.taxmap` of NCBI BLAST+ 2.17.0 (`mkdb_L1.log` of the survey). Rows
`db.pfb.bp.pcn.q1B.6` (`pa pb pcn`) and `db.pfb.bp.pcn.q1A.6` (`pcn pa pb`), `BATCH_SIZE=1`, `BLASTDB=tests/seqdb/taxdb/offset_last_past_end`,
freeze NCBI's bytes of two of the 36 survey cells (BLASTP, databases `pa pb pcn` in every order, queries `q1A`, `q1B`, `q1C`) that an
earlier LOSAT refused: with each batch's own prefetch answer, batch 1's check of A reads batch 1's answer, so LOSAT writes NCBI's
bytes (the offset error once on stderr) in both orders and at `-num_threads 1` and 4.

The nucleotide counterparts `na`, `nb`, `nc`, `ncn`, `nb2` (the twelve nucleotide extensions `.ndb .nhr .nin .njs .nnd .nni .nog .nos .not .nsq .ntf .nto` plus `.fna` sources `na.fna`, `nb.fna`, `nc.fna`, `nb2.fna`, and nucleotide queries `q1A.fna`, `q1B.fna`, `h2.fna`, `h2ctl.fna`) are written by the same `gen.py` via `nuc(...)` and built with NCBI BLAST+ 2.17.0 `makeblastdb -dbtype nucl -parse_seqids` (`-taxid 9606` for `na`, `nb`, `nb2`; `-taxid_map pc.taxmap` for `nc` and `ncn`, built from `nc_noD.fna`). `shared.gil` lists the GIs of `na`, `nc` and `nb2` (row `db.x72g.tx.onerec.gil.b1.f6`). Rows `db.pfb.tx.*` (`tblastx.pfb.tsv`), `db.pfb.tn.*` (`tblastn.pfb.tsv`) and `db.pfb.bn.*` (`blastn.pfb.tsv`) freeze NCBI 2.17.0's bytes and LOSAT's `h2` refusals for TBLASTX (36/36 `ncn` cells REFUSED -> SAME, 12/12 `h2` cells silent DIFF -> REFUSED), TBLASTN (12/12 `h2` cells silent DIFF -> REFUSED; 36/36 `ncn` cells stay REFUSED because `reported_subjects` runs before the batch prefetch loop) and BLASTN (default streaming path unchanged; non-streaming `LOSAT_X_RPTSTREAM=0` 36/36 `ncn` REFUSED -> SAME and 12/12 `h2` silent DIFF -> REFUSED, also checked in `tests/blastn_batch_refusal.rs`).

## `dlz/`: deltablast `-show_domain_hits` subjects that the domain database holds (line DBID item dlz)

Rows `db.dlz.*` (`tests/db_search_manifest/deltablast.dlz.tsv`). With `-show_domain_hits` and a `-rpsdb` that is not `-db`,
NCBI's scope asks the domain database's BLAST database data loader before `-db`'s for each reported subject's Seq-align id,
so a subject whose id the domain database holds is written as the domain sequence (ids, title, taxid, length, letters).
Committed under `tests/db_search/dlz/`: `pz.faa` (`lcl|myprof`, `lcl|Query_1`, `sp|P00002.1|MAIN2`, no taxid) and
`wk.faa` (`sp||NAMEC_HUMAN`, `gb|AB000001|`, `sp|P00002.1|MAIN2`), each made with `makeblastdb -dbtype prot -parse_seqids`
of NCBI BLAST+ 2.17.0 (version 5: `.pdb .phr .pin .pjs .pog .pos .pot .psq .ptf .pto`); the query `zq.faa` (`lcl|zzq`);
and the domain database `wdom2`, whose sequence files are `makeblastdb -dbtype prot -parse_seqids -blastdb_version 4` of
`wdom2.faa` (`sp|P01003.1|NAMEC_HUMAN`, `gb|AB000001.1|`, `lcl|Query_2`; `.phr .pin .pjs .pog .psd .psi .psq`) and whose
RPS files (`.aux .freq .loo .obsr .rps .wcounts`) are copies of `tests/db_search/x7r/domqid`'s. The `pz` rows take
`-rpsdb tests/db_search/x7r/domqid` (`lcl|Query_1` 22 letters taxid 9606, `lcl|myprof` 18 letters taxid 2): `myprof`
and `Query_1` are written as the domain's, `MAIN2` as `-db`'s; `myprof` is shorter than its Seq-align's range, so the
pairwise and tabular `sseq` end in gaps and the PSSM of `-num_iterations 2` (`db.dlz.pz.it2`) warns `Failed to retrieve
sequence lcl|myprof`. `db.dlz.wk.f6c`: the domain hit `sp|P01003.1|NAMEC_HUMAN` is written as `wdom2`'s (not as `wk`'s `sp||NAMEC_HUMAN`), and
`wk`'s reported `gb|AB000001|` as `wdom2`'s `gb|AB000001.1|`, which the lookup of the unversioned id gives.
`db.dlz.pztx.f6t` runs with `BLASTDB=tests/seqdb/taxdb/good` (the domain sequences' taxids' names).

Review 1 of the item (2026-12-05). `pq.faa` (`gb|Query_1|`, `lcl|AB000001`, `sp|P00002.1|MAIN2`; `makeblastdb -dbtype prot
-parse_seqids`, version 5): the lookup of a reported id in the domain database gives a sequence none of whose ids is that id, so
NCBI's loader leaves it to `-db` (bdbloader.cpp:397-414): `db.dlz.pq.f6c` (`-rpsdb tests/db_search/x7r/domqid`, whose lookup of
`gb|Query_1|` gives `lcl|Query_1`) and `db.dlz.pqw.f6c` (`-rpsdb tests/db_search/dlz/wdom2`, whose lookup of `lcl|AB000001` gives
`gb|AB000001.1|`). `pzn` is `pz.faa` made without `-parse_seqids` (version 5: `.pdb .phr .pin .pjs .pot .psq .ptf .pto`), whose
reported sequences NCBI asks the domain database for by `gnl|BL_ORD_ID|N`. `u8dom` is a copy of `x7r/domqid` with one byte of its
`.phr` changed, the first title's tag, from VisibleString (0x1A) to UTF8String (0x0C): NCBI's domain loader reads that header for
`gnl|BL_ORD_ID|0` and posts its `(803.10)` warning there (`db.dlz.pzn.u8.f6c.reject`, refused by name). `dln` is a domain database
whose sequence files are `makeblastdb -dbtype prot -blastdb_version 4` without `-parse_seqids` of `dln.faa`
(`sp|P01003.1|NAMEC_HUMAN`, `lcl|AB000001`, `lcl|Query_2`; `.phr .pin .pjs .psq`) and whose RPS files are copies of
`x7r/domqid`'s: with `pzn`, NCBI writes the domain sequence N in place of each reported `gnl|BL_ORD_ID|N`
(`db.dlz.pzn.nn.f6c`, `db.dlz.pzn.nn.f0`, `db.dlz.pzn.nn.f5`, `db.dlz.pzn.nn.html`; review 2 of the item, S3), and round 1's
PSSM of `db.dlz.pzn.nn.it2` (`-num_iterations 2`) reads the domain sequences' letters, which end before their Seq-aligns' ranges
(`Failed to retrieve sequence gnl|BL_ORD_ID|0` and `|1`). `db.dlz.pztx.btd_empty.f6.reject` runs with `BLASTDB=tests/seqdb/taxdb/btd_empty`:
NCBI's load of the domain sequence `lcl|Query_1` looks its taxid 9606 up in the empty `taxdb.btd` and crashes; LOSAT stops with
the taxonomy database's error (PD-LOSAT-NCBI-DEFECTS 1.131).

Review 2 of the item (2026-12-05). `pg2.faa` (`gi|888`, `sp|P00002.1|MAIN2`) and `gx.faa` (`gnl|CDD|29117`,
`sp|P00002.1|MAIN2`) are made with `makeblastdb -dbtype prot -parse_seqids -blastdb_version 4` (`.phr .pin .pjs .pnd .pni .pog
.psd .psi .psq`; `gx` without `.pnd .pni`). `dg2` is a domain database whose sequence files are the same build of `dg2.faa`
(`sp|P01003.1|NAMEC_HUMAN`, `lcl|myprof`, and `lcl|888 ^A gi|888` with a second definition line; `-taxid_map dg2.taxid_map`: taxid 9606 on both lines of `lcl|888`) and whose RPS files are copies
of `x7r/domqid`'s. `db.dlz.dg2.f6c` and `db.dlz.dg2.f0npd`: the lookup of `pg2`'s `gi|888` in `dg2` gives its third sequence,
which `x_GetOid` keeps, but NCBI builds its Bioseq from the first line that holds the id or its local form (`lcl|888`), which
does not hold `gi|888`, so the scope asks `-db`'s loader and NCBI writes `-db`'s `gi|888`. `db.dlz.dg2.btd_empty.f6.reject` runs with `BLASTDB=tests/seqdb/taxdb/btd_empty`: NCBI's domain loader has loaded that blob and looked its taxid 9606 up in the empty `taxdb.btd`, where it crashes; LOSAT stops with the taxonomy database's error (PD-LOSAT-NCBI-DEFECTS 1.131). `db.dlz.gxn.f6c` and
`db.dlz.pg2n.f6c` take `-rpsdb tests/db_search/idlist/dt_sqffn` (an alias with `NSEQ` whose id list NCBI reads at the scope's
first ask): the domain section reads nothing, and the main report's first ask posts the list's warning once.

Review 3b of the item (2026-12-05). `pr.faa` (`pdb|2xyz|B`, `sp|P00002.1|MAIN2`; `makeblastdb -dbtype prot -parse_seqids`,
version 5) and the domain database `dm2`, whose sequence files are `makeblastdb -dbtype prot -parse_seqids -blastdb_version 4` of
`dm2.faa` (`pdb|1ABC|A`, `pdb|2XYZ|B`, `lcl|loc3`; `.phr .pin .pjs .pog .psd .psi .psq`) and whose RPS files are copies of
`x7r/domqid`'s: the domain section's hit `pdb|2XYZ|B` and `pr`'s reported `pdb|2xyz|B` are one Seq-id of NCBI's scope (its handle
upper-cases a PDB molecule name, `seq_id_tree.cpp:3408-3460`) that the two loaders answer apart (`CPDB_seq_id::Match` compares the
name with case), so NCBI shows for both the sequence that its scope loads first: `pr`'s where the main report prefetches its
subjects (`db.dlz.pr.dm2.f6c.reject`), `dm2`'s with `PRE_FETCH_SEQS_LIMIT=0` (`db.dlz.pr.dm2.pf0.reject`). LOSAT refuses both by
name. `px.faa` (`pdb|2xyz|B`, `lcl|pxo`; made as `pr`) and the domain database `dm7` (made as `dm2`, of `dm7.faa`: `pdb|1ABC|A`,
`sp|P00002.1|MAIN2|pdb|2XYZ|B` on one definition line, `lcl|loc3`): the domain section's hit `sp|P00002.1|MAIN2` loads a Bioseq
that also holds `pdb|2XYZ|B`, and the domain loader's data source answers later asks by every id of the Bioseqs it has loaded, so
with `PRE_FETCH_SEQS_LIMIT=0` NCBI writes `dm7`'s sequence for `px`'s reported `pdb|2xyz|B` (`db.dlz.px.dm7.pf0.reject`, refused by
name).

Fix round 1 of the item (2026-12-05). `pc.faa` (`pdb|2xyz|B` with the letters of `lcl|qa`, `lcl|pco`; made as `pr`) and the
queries `qab.faa` (`lcl|qa`, then `lcl|zzq`) and `qba.faa` (the other way round), with `BATCH_SIZE=1` (a query batch each):
NCBI resets its scope after each batch but with `-outfmt 5` (`CBlastFormat::ResetScopeHistory`), and each loader answers a
later ask of a handle by the sequence that it found for an earlier one (`x_GetOid`'s `m_Ids`); the domain loader is asked
first. So `pc`'s reported `pdb|2xyz|B` in batch 1 and `dm2`'s domain hit `pdb|2XYZ|B` in batch 2 each show their own sequence
(`db.dlz.xb.ab.f6`, `db.dlz.xb.ab.pf0`, `db.dlz.xb.ab.f0`), while with `-outfmt 5` (`db.dlz.xb.ab.f5.reject`) and with the
domain hit in batch 1 (`db.dlz.xb.ba.f6.reject`: NCBI writes `dm2`'s sequence for `pc`'s) they are one sequence, refused by
name. `db.dlz.px.dm7.f6c`: the main report's prefetch of one round asks for `px`'s `pdb|2xyz|B` before the domain section
loads `dm7`'s Bioseq that also holds `pdb|2XYZ|B`, so each shows its own. `db.dlz.xh.ba.f6.reject`: `dm7`'s Bioseq loaded
in batch 1 answers batch 2's ask of `pc`'s `pdb|2xyz|B` through the domain data source, whose load then throws (NCBI exits
2); refused by name. The three refusals come at batch 2, after batch 1's report, which NCBI writes too: their
stdout cells are NCBI's first bytes of the row's own command (`ncbi-first`; for outfmt 5 the XML's head and batch 1's
iteration).

Fix round 3 of the item (2026-12-05): `-outfmt 15` (JSON2 single file) across query batches, rows `db.dlz.*.f15`. `3az4.faa`
(`lcl|q3`, `lcl|qa`, `lcl|zzq`, `lcl|q4`) and `a3z.faa` (`lcl|qa`, `lcl|q3`, `lcl|zzq`) are queries of `pc` against `dm2`. NCBI writes
one sequence for `pc`'s `pdb|2xyz|B` and `dm2`'s `pdb|2XYZ|B` (its scope takes them for one Seq-id), and LOSAT refuses by name with
the stdout that it wrote before: `db.dlz.xb.ab.f15.reject` (`BATCH_SIZE=1`, `qab.faa`), `db.dlz.px.dm7.f15.reject`,
`db.dlz.1r.3az4.f15.reject` (`BATCH_SIZE=25`, two batches of two queries, `lcl|q3`, `lcl|qa` | `lcl|zzq`, `lcl|q4`: `pc`'s
`pdb|2xyz|B` in batch 1's last report, `lcl|qa`'s, which NCBI makes in batch 2's scope, and `dm2`'s domain hit `pdb|2XYZ|B` in
batch 2, `lcl|zzq`'s) and `db.dlz.nz.3az4.f15.reject` (the same with `-num_iterations 0`);
the two 20-byte stdout cells are the JSON's opening, the other two the reports before the refused one (`ncbi-first`, with
LOSAT's version statement written as NCBI's). `db.dlz.b1.a3z.f15` (`BATCH_SIZE=1`, the two ids in batches 1 and 3),
`db.dlz.it.xb.ab.f15` (`-num_iterations 2`) and `db.dlz.xb.ab.f15.pf0` (`PRE_FETCH_SEQS_LIMIT=0`) are equal to NCBI's.
Fix round 4 (2026-12-05, review 4 S2): `db.dlz.1b.ab.f15` (`qab.faa` as one query batch, no `BATCH_SIZE`): the batch's main prefetch loads
`lcl|qa`'s `pdb|2xyz|B` before the domain prefetch loads `lcl|zzq`'s domain hit `pdb|2XYZ|B` for the last report, and NCBI writes each id's own sequence.

Line RG-KB item 12i-b (2026-12-05, review B1). `pbo.faa` has `pz.faa`'s letters under `gnl|BL_ORD_ID|1`, `gnl|BL_ORD_ID|2` and
`sp|P00002.1|MAIN2` (`makeblastdb -dbtype prot -parse_seqids`, version 5: `.pdb .phr .pin .pjs .pog .pos .pot .psq .ptf .pto`).
With `-rpsdb tests/db_search/dlz/dln` (`db.dlz.pbo.f6c`, `.f0`, `.f5`, and `.it2` with `-num_iterations 2`, which warns `Failed to retrieve sequence gnl|BL_ORD_ID|1`), the domain database's lookup of each parsed
`gnl|BL_ORD_ID|N` gives its sequence N, whose ordinal id compares equal, so NCBI's domain loader keeps it and the reports write
it in that place (`lcl|AB000001`, 18 letters, for `gnl|BL_ORD_ID|1`; `lcl|Query_2` for `|2`), its letters ending in gaps where
they end before the alignment's range; `MAIN2` stays `-db`'s. `gnl|BL_ORD_ID|0` is left out: makeblastdb stores the tag `0`
as a string (`CObject_id::SetStrOrId`, Object_id.cpp:187-198), and NCBI 2.17.0 then writes that subject as `Unknown` and outfmt 0 stops with an `Object_id` choice error.

Review 6c of the item (2026-12-22, B1 and S-B): a query batch's one `Error pre-fetching sequence data` where a file of the
taxonomy database cannot be read (rows `btd.dl.*` of `../seqdb/expected/taxdb_unreadable.tsv`, which
`tests/db_taxdb_unreadable.rs` runs with `taxdb.btd` of mode 000). `dts.faa`, `dta.faa` and `dtn.faa` hold `dm2.faa`'s letters
under `gnl|TST|a1`, `gnl|TST|a2` and `gnl|TST|a3`; their sequence files are NCBI BLAST+ 2.17.0's `makeblastdb -dbtype prot
-blastdb_version 4` with `-parse_seqids -taxid 9606` (`dts`: taxid 9606 on all three; `.phr .pin .pjs .pog .psd .psi .psq`),
`-parse_seqids -taxid_map dta.map` (`dta`: 9606 on `gnl|TST|a2` only) and `-taxid 9606` (`dtn`: no parsed Seq-ids; `.phr .pin
.pjs .psq`). Their RPS files (`.aux .freq .loo .obsr .rps .wcounts`) are `dm2`'s bytes, which the harness copies under their
name, so they are not stored again. `qab.faa` against `pc` with `-show_domain_hits` and `-rpsdb dts`, `dta` or `dtn`
(`btd.dl.sym`, `btd.dl.asym`, `btd.dl.nsym`) and against `-db dta` or `dtn` with `-rpsdb dm2` (`btd.dl.masym`,
`btd.dl.mnsym`): NCBI writes the warning once for the batch, whichever query's hits hold the subject with a positive taxid (it
catches the load's exception at the batch's one prefetch, blast_app_util.cpp:768-790); dev on 2026-12-22 wrote it once
for each section (sym, nsym, mnsym: 2 lines) or not at all (masym).
`qfa.faa` (`lcl|qa`, then `gnl|TST|a2` with `qab.faa`'s second letters) and `qfb.faa` (`gnl|TST|a2` with `qab.faa`'s
first letters, then `lcl|zzq`) with `-parse_deflines`, against `pc` with `-show_domain_hits -rpsdb dta` (`btd.dl.fa`,
`btd.dl.fb`) and against `-db dta -rpsdb dm2` (`btd.dl.mfa`, `btd.dl.mfb`): the only reported sequence with a positive
taxid (`gnl|TST|a2`) is a query of the batch, which NCBI's one scope finds, so the batch's prefetch loads nothing that
looks a taxid up and NCBI writes no warning (also where only the call of the other query reports it, `fb`, `mfb`); LOSAT
before fix round 9 of line DBID item dlzpdb (2026-12-22) wrote one (probes in `blastdb-ids-20261021/R/ad116/dlz/f8c/`).
`qta.faa` (`lcl|qa` with `idlist/pw`'s fifth letters, then `gnl|PIG|abc` with its second's), `qtb.faa` (`gnl|PIG|abc`
with the fifth letters, then `lcl|zzq` with the second's) and `qtc.faa` (`lcl|qa`, then `lcl|zzq`) with `-parse_deflines`,
against `-db idlist/pw -rpsdb dm2` (`db.dlz.thr.ta.f6`, `db.dlz.thr.tb.f6`, `db.dlz.thr.tc.f6`): the second query's call
reports `gnl|PIG|abc`, whose lookup throws on the id itself; where a query of the batch is `gnl|PIG|abc` (`ta`, `tb`) NCBI's
one scope takes the subject from it, never looks it up, and writes no warning; else (`tc`) the batch's one prefetch fails
there and the warning is written once. dev on 2026-12-22 wrote it in `ta` and `tb` too (probes in
`blastdb-ids-20261021/R/ad118/dlz/f9c/`).

Line DBID item dlzpig255 (2026-12-23): a domain hit whose Seq-align id NCBI's lookup throws on. The domain database `dpig`,
whose sequence files are `makeblastdb -dbtype prot -parse_seqids -blastdb_version 4` of `dpig.faa` (`gnl|PIG|abc`,
`gnl|PIG|xyz`, `gnl|PIG|loc` with `dm2.faa`'s letters; `.phr .pin .pjs .pog .psd .psi .psq`), and `dpig5`, the same with
`-blastdb_version 5` (`.pdb .phr .pin .pjs .pog .pos .pot .psq .ptf .pto`); the RPS files of both (`.aux .freq .loo .obsr
.rps .wcounts`) are `dm2`'s bytes (git stores each once). `qab.faa` against `pc` with `-rpsdb dpig` (`db.dlz.pig.f0`, `.f6`,
`.f11`, `.f15`, `.f16`) or `-rpsdb dpig5` (`db.dlz.pig5.f6`; a `PIG` id is no text id, so version 5 looks it up as version 4
does): NCBI's PSSM input looks `lcl|qa`'s kept domain hit `gnl|PIG|abc` up after it opens the profile files
(`CCddInputData::x_FillHitsData`, `CHit::FillData`), the lookup throws `CObject_id::GetId`'s exception on the id itself, and
NCBI ends with it (exit status 255; outfmt 0 after the prolog, 11 with the error archive, 15 and 16 after their openings).
`q0a.faa` (`lcl|q0` without a domain hit, then `lcl|qa`) with `BATCH_SIZE=1` (`db.dlz.pig.b1.f0`, `.b1.f5`, `.b1.f7`,
`.b1.f8`, `.b1.f11`, `.b1.f18`): batch 1's report (outfmt 8: no byte, `lcl|q0` has no hit), then the exception; with
`-num_iterations 2` (`db.dlz.pig.it2.f0`, `.it2.f11`; each query its own rounds): `lcl|q0`'s report or archive, then the
exception or the error archive; with `PRE_FETCH_SEQS_LIMIT=0` in one batch (`db.dlz.pig.pf0.f0`): the prolog, then the
exception. NCBI's runs at `-num_threads 4` write the 1-thread bytes (no `n4` freeze). `db.dlz.pig.dth.f6`
(`-domain_inclusion_ethresh 1e-30`, a guard): no domain hit, nothing is looked up, exit status 0. Without `.wcounts` NCBI
ends with the profile files' error (exit status 3) before any lookup: `tests/deltablast_refusals.rs`
(`the_profile_files_open_before_the_lookup_of_the_kept_hits`) copies `dpig` without it into a temporary directory, and
`idlist/dt_sqffn` over `delta/deltatest` without it, whose id list's line NCBI writes once, for the domain search: the PSSM
input's lookup, which would write it again, comes after the files. dev before the item exited 1 with the exception's text,
before the profile files (probes in `blastdb-ids-20261021/R/ad124/inv/pig/`).

`zq8.faa` (`lcl|zzq`, then `lcl|zz8`, whose domain hit is `dg2`'s `lcl|888 ^A gi|888`, taxid 9606) against `pg2` with
`-rpsdb tests/db_search/dlz/dg2 -show_domain_hits -num_iterations 0` (one batch of both queries, each formatted with no prefetch
before the batch's round 1): rows `db.ps15b5.dsf.tx.*` of `tests/db_search_manifest/deltablast.ps15b5.tsv`. With
`BLASTDB=tests/seqdb/taxdb/btd_empty` NCBI crashes where it looks the taxid 9606 up in the empty `taxdb.btd`: in `lcl|zz8`'s
domain section with `staxid` (after `lcl|zzq`'s, 186 bytes), else at round 1's prefetch of `-db`'s `gi|888` (after both
sections, 326 bytes); LOSAT writes those sections, then refuses. The near rows run without a taxonomy database.

`qdup.faa` (the two sequences of `qab.faa` under one id, `lcl|z1`) against `pc` with `-rpsdb tests/db_search/dlz/dm1v -parse_deflines
-show_domain_hits -num_iterations 0 -outfmt 15` and `PRE_FETCH_SEQS_LIMIT=abc`: row `db.ps15b5.pfx.dm1v.dup.it0.15`. One held
report has both queries' domain sections, and NCBI stops at round 1's prefetch before it makes that report, so the domain
database's loader is never asked and does not write the line of `dm1v.txt`; with `qab.faa` (`db.ps15b5.pfx.dm1v.it0.15`) the
second query's section makes the first's report, which asks.

`qz2.faa` (line PS, PS-FQB-O3, 2026-12-26): `zq.faa`'s query, then `lcl|Query_2` with the title and letters of `pg`'s record of that id.
With `-outfmt 5`, whose scope NCBI keeps for the run, and one query per batch (rows `db.fqb.o3.dl.own.*`), the second query shows
`pg`'s record where the domain database has no sequence of the id (`dm2`), and `wdom2`'s `lcl|Query_2` (`dom q2`, other letters)
where `wdom2` is the domain database, as its loader is asked first; LOSAT refuses the latter by name.

Line DBID item pig-rps-range (2026-12-24): a reported profile that an alias of `dpig` leaves out, whose Seq-align id NCBI's
lookup throws on. `dpig_r23.pal` (`DBLIST dpig`, `FIRST_OID 2`, `LAST_OID 3`) and `dpig_ol.pal` (`DBLIST dpig`, `OIDLIST
dpig_ol.msk`, whose bytes `00 00 00 02 60` keep OIDs 1 and 2) leave OID 0, `gnl|PIG|abc`, out. `qab.faa` with rpsblast against
`-db dpig_r23` (`db.dlz.rpig.r23.f0`, `.f5`, `.f11`, `.f15`, `.f18`, `.f6.reject`) or `-db dpig_ol` (`db.dlz.rpig.ol.f0`,
`.f5`), and `qnr.fna` (`lcl|qn`, `lcl|qa`'s 24 residues back-translated) with rpstblastn against `-db dpig_r23`
(`db.dlz.rtpig.r23.f0`, `.f5`): RPS-BLAST searches every profile of the volume, and NCBI's reports look the reported
`gnl|PIG|abc` up, whose lookup throws on the id itself (`CObject_id::GetId`) before the range counts, so NCBI writes it as
over `dpig` itself (outfmt 0: `PIG:abc Unknown`, then the exception, exit status 255; 5, 11, 15, 18: `Unknown`, exit
status 0; 6: a null pointer exception, which LOSAT refuses as over `dpig`). The OID list changes only the statistics.
`dtie` holds one 36-letter sequence three times, as `gnl|PIG|abc`, `lcl|tin` and `gnl|PIG|xyz` (sequence files:
`makeblastdb -dbtype prot -parse_seqids -blastdb_version 4` of `dtie.faa`; RPS files `.aux .freq .loo .rps`: `makeprofiledb
-dbtype rps -threshold 9.82 -scale 100` of three copies of `../../fixtures/makeprofiledb/in/pc.smp` with the local ids `pc`,
`pd`, `pe`), and `dtie_r.pal` (`FIRST_OID 2`, `LAST_OID 2`) keeps `lcl|tin` only. With `qtie.faa` (the 36 letters) the
three hits tie in E-value and score, and NCBI orders them by OID downwards, `gnl|PIG|xyz`, `lcl|tin`, `gnl|PIG|abc`, the two
out of the range among them, as over `dtie` itself (`db.dlz.rpig.tie.f0`, `.f5`); rpstblastn with `qtn.fna` (`lcl|qtn`, the 36
letters back-translated) writes the same order (`db.dlz.rtpig.tie.f0`, `.f5`). dev before the item ended each with
LOSAT's database error (exit status 2; probes in `blastdb-ids-20261021/R/ad129/pig/i1/`, `R/ad129/pigr/` and
`R/ad130/pigr/`).

Review 1 of the item (B1 and S1, 2026-12-24): deltablast's domain search over an alias whose range moves its ordinal ids off
its OIDs. `dmx2` holds `dm2`'s RPS files (`.aux .freq .loo .obsr .rps .wcounts`, the same bytes) under the sequence ids
`lcl|one`, `gnl|PIG|abc` and `lcl|two` (sequence files: `makeblastdb -dbtype prot -parse_seqids -blastdb_version 4` of
`dmx2.faa`), and `dmx2_f3.pal` (`DBLIST dmx2`, `FIRST_OID 3`) keeps OID 2, `lcl|two`, only. `zq.faa` against `pc` with
`-rpsdb dmx2_f3` (`db.dlz.dlr.mx2.f6`, `.f5`, `.f0` with `-show_domain_hits`) has one domain hit, OID 1, `gnl|PIG|abc`, which
the range leaves out and the reports name by an ordinal id past the included ones (1 + 1 = 2): NCBI's Seq-align names it by
its OID's header, and the PSSM input's lookup of `gnl|PIG|abc` throws `CObject_id::GetId`'s exception (exit status 255; outfmt
0 after the prolog). `-rpsdb dtie_r` (`db.dlz.dlr.tie.f6`, `.f0`) and `dtie_l2.pal` (`DBLIST dtie`, `LAST_OID 2`;
`db.dlz.dlr.tiel2.f6`) with `qtie.faa`: the three tied hits, one or two of them left out by the range, reach the PSSM input,
which opens the profile files first, and `dtie` has no `.wcounts` (exit status 3, `Cannot memory map`). The rows
`db.dlz.dlr.dtf2.*` and `.dtf3.*` take `../delta/dt_f2.pal` and `dt_f3.pal` (`../delta/README.md`). The PR head before the fix
read the hit list's ordinal id as an OID: `lcl|two`'s PSSM (exit status 0) over `dmx2_f3`, `OID not found` (exit status 1)
over `dtie_r` and `dtie_l2` (probes in `blastdb-ids-20261021/R/ad131/pigr/rv1/`).

Review 1 of the item (S2, 2026-12-25): a profile that the range leaves out past the formatter's cut. `dbone` holds one
profile, `lcl|one`, of `qtie.faa`'s 36 letters (sequence files: `makeblastdb -dbtype prot -parse_seqids -blastdb_version 4`
of `dbone.faa`; RPS files `.aux .freq .loo .rps`: makeprofiledb of `../../fixtures/makeprofiledb/in/pc.smp`, the same
`.aux` numbers as `dtie`'s), and `x13.pal` (`DBLIST dbone dtie`, `FIRST_OID 1`, `LAST_OID 3`) leaves the alias's OID 3,
`dtie`'s `gnl|PIG|xyz`, out. With `-max_target_seqs 1` the hits of `qtie.faa` tie; the merge of the two volumes' lists
keeps `lcl|one` first, which the formatter reports alone, and `gnl|PIG|xyz` past the cut, whose Seq-align id NCBI's
prefetch still looks up: the lookup throws on the id and the prefetch warns `Error pre-fetching sequence data` (rpsblast
`db.dlz.rpig.x13.mts1.f6s`, `.f7s`, `.f0`; rpstblastn with `qtn.fna`, `db.dlz.rtpig.x13.mts1.f6s`, `.f0`). The PR head
before the fix dropped that list without the lookup: no warning (probes `x13.*` in `blastdb-ids-20261021/R/ad131/pigr/rv1/`).
rpstblastn over the two volumes without an alias (`-db "dbone dtie"`, `qtn.fna`, `-max_target_seqs 1`; 2026-12-26) writes
`lcl|one` with the same warning (`db.dlz.rtpig.two.mts1.f0`, `.f6s`, `.f6x` with `staxid`). The organism report takes every
hit list, not the cut ones (`CBlastFormat::x_PrintTaxReport`), and writes its table empty with exit status 0
(`db.dlz.rtpig.two.mts1.f18`, `db.dlz.rtpig.x13.mts1.f18`). `qtxyz.fna` (`gnl|PIG|xyz`) and `qtin.fna` (`lcl|tin`) hold
`qtn.fna`'s letters under the Seq-id of a profile past the cut: with `-parse_deflines` NCBI's scope finds the query for it,
loads nothing of the profile, and the report is as without the clash; no prefetch warning where the query hides
`gnl|PIG|xyz` (`db.dlz.rtpig.two.qxyz.mts1.f0`, `.f6s`; `db.dlz.rtpig.two.qtin.mts2.f6s`). LOSAT before the fix refused
each of these with exit status 1 (probes in `blastdb-ids-20261021/R/ad135/pigr/f9/probe/` and `R/ad136/pigr/f11/probe/`).
`qtxb.fna` holds these letters twice, as `gnl|PIG|xyz` and then `lcl|qb`, and `qtbx.fna` in the other order. With
`BATCH_SIZE=1` each query is a batch, and in outfmt 5 NCBI's scope keeps the queries of the batches before: over
`qtxb.fna` the prefetch of the second batch finds the first's query for the profile and does not warn
(`db.dlz.rtpig.two.qtxb.b1.mts1.f5`); over `qtbx.fna` the first batch does not have the query after it yet and warns
once (`db.dlz.rtpig.two.qtbx.b1.mts1.f5`). LOSAT at 365d314482 warned over `qtxb.fna` too (probes in
`blastdb-ids-20261021/R/ad137/pigr/rv2/work/`).

Line DBID item dlz-alias-sl (2026-12-24): alias files whose `SEQIDLIST` throws on a subject's id. `dpigsl.txt` holds a
line of two form feeds (NCBI's warning `  is not a valid seqid string.`) and `abc`; `dpigsl.pal` and `dpigsls.pal` are
alias files over `dpig` with it, `dpigsl` with `NSEQ 1` and `LENGTH 22` (NCBI builds its OID list at the list's first
use: one warning), `dpigsls` without them (NCBI scans it at its open: two). `npig` is `makeblastdb -dbtype nucl
-parse_seqids -blastdb_version 4` of `npig.fna` (`gnl|PIG|abc` with `qn.fna`'s 72 nt, `gnl|PIG|xyz`, `gnl|PIG|loc`; `.nhr
.nin .njs .nog .nsd .nsi .nsq`), and `npigsl.nal` (`NSEQ 1`, `LENGTH 72`) and `npigsls.nal` are the same alias files over
it. The list's check of the ids of a subject whose header NCBI reads throws `CObject_id::GetId`'s exception on
`gnl|PIG|abc` (exit status 255): `db.dlz.pigsl.*` and `db.dlz.pigsls.*` of `deltablast.dlz.tsv` (`-db pc -rpsdb dpigsl`,
the domain search), and of `blastp`, `psiblast`, `rpsblast`, `rpstblastn` and `blastx.dlz.tsv` (`-db dpigsl`, query
`qab.faa`, or `qn.fna` for the translated ones), and `db.dlz.npigsl.*` of `blastn`, `tblastn` and `tblastx.dlz.tsv`
(`-db npigsl`): the warning of the list's build comes before the exception, also where the first-use alias builds the
list at that read; rpsblast's scanned alias writes a third, the open of the database by the batch's RPS search. The
guards `db.dlz.npigsl.tn.g11.f6`, `db.dlz.pigsl.bx.g11.f6` (`-gapopen 1 -gapextend 1`, exit status 1) and
`db.dlz.npigsl.tx.mx.f6` (`-matrix FOO`, exit status 3) fail in the set-up, before the search asks for OIDs: no warning
(probes in `blastdb-ids-20261021/R/ad129/dlzal/`).

Where the volume's sequences cannot be read: `dnq` (`.phr .pin .pjs .pog .psd .psi`, `dpig`'s files without its `.psq`)
and `nnq` (`.nhr .nin .njs .nog .nsd .nsi`, `npig`'s without its `.nsq`), with the first-use alias files `nqa.pal`
(`DBLIST dnq`, `SEQIDLIST dpigsl.txt`, `NSEQ 1`, `LENGTH 22`) and `nna.nal` (`DBLIST nnq`, the same list, `NSEQ 1`, `LENGTH 72`). NCBI
builds the OID list at the search's first request of OIDs, before its first read of a sequence, so the list's warning
comes before the read's error: `db.dlz.nqa.*` (`blastp` and `blastx`: `Database memory map file error`, exit status 3;
`psiblast` and `deltablast -rpsdb dm2`, also `-show_domain_hits`: the missing `dnq.psq`, exit status 2, and at 4
threads `Database memory map file error - Database memory map file error`, the freezes of `n4/`) and `db.dlz.nna.*`
(`tblastn`, `tblastx` with outfmt 0, 6 and 15, `blastn`: `Database memory map file error`). The guard
`db.dlz.nqa.rp.f6` (`rpsblast -db nqa`, no RPS files) fails at the open of the auxiliary file: no warning. `nsh.nal`
(over `npig`) and `nqh.nal` (over `nnq`) have `NSEQ 100` and `LENGTH 72`: an average subject length of 0, which NCBI's
set-up of `blastn` and `tblastx` refuses before the search's request of OIDs (`The average subject length is too
short`, exit status 3, no warning; `db.dlz.nsh.bn.f6`, `.tx.f6`, `db.dlz.nqh.bn.f6`, `.tx.f6`: also before the read
of the unreadable `nnq`); `tblastn`'s set-up has no such check (`db.dlz.nsh.tn.f6`: the warning, then the exception
of the list's check, exit status 255). `qnn.fna` (`lcl|qN`, 72 `N`) has no valid context: NCBI's search makes no
request of OIDs, so `db.dlz.npigsl.bn.kn.f6` and `db.dlz.npigsl.tx.kn.f6` have the Karlin-Altschul warning and no
list warning (exit status 0). Probes in `blastdb-ids-20261021/R/ad129/dlzal/f4/p7/`, `R/ad131/dlzal/f7/`,
`R/ad133/dlzal/f8/` and `R/ad134/dlzal/f9/`.

Rows `db.dlz.fs.*` (2026-12-26, first 12 rows, frozen from NCBI 2.17.0): searches that fail after or before the build of the
OID list, one for each way to fail. `dm1.pal` (`DBLIST dm2`, `SEQIDLIST dm1.txt`: a line of two form feeds and `dm2`'s
three ids; `NSEQ 3`, `LENGTH 60`) with `qabe.faa` and `qne.fna` (a query with a hit, then a query without letters) at
`BATCH_SIZE=1`: the RPS search of the empty query's batch adds no warning. `dmh` is `dm2` and `nph` is `npig` with every
byte of the `.phr` or `.nhr` set to 0xff, a header that does not decode, under the first-use alias files `dmh1.pal` (`dm1.txt`)
and `nph1.nal` (`dpigsl.txt`): the warning, then the exception. `nqs.pal` is `nqa.pal` without `NSEQ` and `LENGTH`
(`rpsblast`, no RPS files: three warnings, then the error of the auxiliary file). `psh.pal` (over `dpig`) and `pqh.pal`
(over `dnq`) have `NSEQ 100` and `LENGTH 22`: `blastx -searchsp 1000` stops in its set-up, no warning. `qxab.faa` (40
`X`, then `qab.faa`'s first query) at `BATCH_SIZE=1` on `nqa`: the first batch is not searched, the second has the warning.
Eight rows more (2026-12-27): a search before which LOSAT itself looks through the headers, which writes no warning:
`.tax.` (`BLASTDB=tests/seqdb/taxdb/good`, a taxonomy database with more than two entries per sequence, outfmt 5 and
15) and `.blocks.` (`../tm_psi_qbig.faa`, more than 50,000 letters of queries). And `deltablast -db dm1`: `.q2.`
(`q0a.faa` with `-rpsdb dpig`: the second query's look-up throws after the first query's search), outfmt 11, and
`.dm1v.` (`-rpsdb dm1v`, which is `dm1` with a first line of three form feeds in `dm1v.txt`: the order of the
warnings of the two databases).

## `x7s7/`: `-subject` records whose ids NCBI takes for one sequence (line DBID item S7)

Inputs of the rows `db.x7.s7.*` of `../db_search_manifest/<program>.x7.tsv` (NCBI BLAST+ 2.17.0, 2026-12-04; probes
p1, p2 and p3 of `blastdb-ids-20261021/R/ad63/s7wk`). Every row runs with `-subject` and `-parse_deflines`.

- `q.fa` (`ref|NP_000009.1|`, 340 letters) and `nq.fa` (`ref|NM_000009.1|`, 1020 nt): the protein and the nucleotide
  query; `q2.fa`: `q.fa`'s record, then `ref|NP_000010.1|` (two query batches with `BATCH_SIZE=1`).
- `s_g2.fa` (`emb||LOCUSY subject`, then `gb||LOCUSY other`) and `ns_g2.fa` (`emb||LOCUSN`, `gb||LOCUSN`): two records
  of one name under two types (X in `emb||X`, `gb||X` is the name), which NCBI's scope takes for one sequence: one hit in each format, the archive
  (outfmt 11, `emb||LOCUSY` for both records) and the refusal of `PRE_FETCH_SEQS_LIMIT=1`.
- `s_u.fa` (`emb||LOCUSZ part Y` = query letters 201-340, then `gb||LOCUSZ part X` = letters 1-200), `s_r.fa` (the
  same records in the other order) and `ns_u.fa` (`emb||LOCUSW` = nt 601-1020, then `gb||LOCUSW` = nt 1-600): the
  `qcovs` union of the joined hit (100 on the first record's rows, `N/A` on the other's) and `qcovus`.
- `s_ur.fa` (`s_u.fa`'s records, then `lcl|rnd unrelated`, 150 letters) and `ns_ur.fa` (`ns_u.fa`'s, then `lcl|rnd
  unrelated`, 450 nt); `q_a.fa` (`qx` = `gb||LOCUSZ`'s letters, then `qy3` = `emb||LOCUSZ`'s followed by `lcl|rnd`'s)
  and `q_b.fa` (`qx3` = `gb||LOCUSZ`'s followed by `lcl|rnd`'s, then `qy` = `emb||LOCUSZ`'s); `nq_a.fa` (`nx` =
  `gb||LOCUSW`'s nt, then `ny3` = `emb||LOCUSW`'s followed by `lcl|rnd`'s first 30 nt) and `nq_b.fa` (`nx3`, then
  `ny`): with `BATCH_SIZE=1` and `PRE_FETCH_SEQS_LIMIT=1`, a query batch whose prefetch is off (more than one
  Seq-align) after one that holds the other record (`q_a.fa`, `nq_a.fa`; `-evalue 1` for the protein subjects) shows
  that record in the found one's place (the `*.reject` rows), and one whose prefetch is on reads its own (`q_b.fa`,
  `nq_b.fa`; probes in `blastdb-ids-20261021/R/ad63/s7wk/i8c/probe/`, `tags.log`).
- `s3.fa` (`emb||LOCUS3` 450 letters, `gb||MIDDLE3` 340, `gb||LOCUS3` 340, `dbj||locus3` 300) and `ns3.fa` (the same
  ids, 1350, 1020, 1020 and 900 nt): NCBI's archive (rows `db.x7.s7.*.s3.f11`, `db.x7.s7.bp.s3pf.f11` with
  `PRE_FETCH_SEQS_LIMIT=1`) lists `emb||LOCUS3` for the third and the fourth record (the lower-case accession finds
  it too) and each other record as itself (line DBID item s7wk-a11, 2026-12-05; probes in
  `blastdb-ids-20261021/R/ad70/a11/i1/probe/`). `db.x7.s7.bp.ub.f11` and `db.x7.s7.bn.ub.f11` (`q_a.fa` x `s_u.fa`,
  `nq_a.fa` x `ns_u.fa`, `BATCH_SIZE=1`): each batch's archive lists the first record for both.
- `s_v3.fa` (`gb|LOCUSV.1|` 450 letters, `gb|LOCUSV.2|` 340, `gb|LOCUSV|` 300), `s_v4.fa` (`gb|LOCUSV.1|` 450,
  `gb|LOCUSV.3|` 450, `gb|LOCUSV.2|` 340, `gb|LOCUSV|` 300) and `ns_v4.fa` (`s_v4.fa`'s ids, 1350, 1020, 1020 and
  900 nt): one accession under several versions and none; NCBI's archive lists the record without a version as the
  record of the highest version read before it (`LOCUSV.2` in `s_v3.fa`, `LOCUSV.3` in `s_v4.fa` and `ns_v4.fa`;
  rows `db.x7.s7.bp.v3.f11`, `db.x7.s7.bp.v4.f11`, `db.x7.s7.bn.v4.f11`, and DELTABLAST's `db.x7.s7.dl.s3.f11` and
  `db.x7.s7.dl.v4.f11`; probes in `blastdb-ids-20261021/R/ad70/a11/i2/probe/`, `sv.sh`).
- `s_nv.fa` (`gb|AAA00001.1|LOCN`, `emb|CAA00002.2|LOCN`, `gb||LOCN`: the letters of `s_v4.fa`'s first, third and
  fourth record), `s_nr.fa` (the same records, `gb||LOCN` first) and `ns_nv.fa` (`gb|AB000001.1|LOCN`,
  `emb|AJ000002.2|LOCN`, `gb||LOCN`: `ns_v4.fa`'s letters): one name with and without an accession; NCBI's archive
  lists `emb|CAA00002.2|LOCN` (`emb|AJ000002.2|LOCN`) for `gb||LOCN`, the read record of the name of the higher
  version, and in `s_nr.fa` `gb||LOCN` for the two records after it (rows `db.x7.s7.bp.nv.f11`, `db.x7.s7.bp.nr.f11`,
  `db.x7.s7.bx.nv.f11`, `db.x7.s7.bn.nv.f11`; fix round 1 of s7wk-a11, probes in
  `blastdb-ids-20261021/R/ad72/a11/fix1/probe/`). `s_vo.fa` (`gb|LOCUSV.1|` 450 letters, `tpg|LOCUSV.2|` 340,
  `gb|LOCUSV|` 300): versions of one accession in two trees, which LOSAT refuses by name in the archive
  (`db.x7.s7.bp.vo.f11.reject`: NCBI's choice follows the order of its scope's handles).
- `q_yxx.fa` (`qy` = `emb||LOCUSZ`'s letters, `qx` = `gb||LOCUSZ`'s, then `q_b.fa`'s `qx3`), `nq_yxx.fa` (`ny` =
  `emb||LOCUSW`'s nt, `nx` = `gb||LOCUSW`'s, then `nq_b.fa`'s `nx3`), `nq_yx.fa` (`ny`, then `nx3`) and `ns_gr.fa`
  (`ns_ur.fa`'s records with `gb||LOCUSW` first): a record with hits in an earlier batch is held by its own id and
  shown as itself in a later batch whose prefetch is off (`*.held.f6`: `q_yxx.fa` and `nq_yxx.fa` with
  `PRE_FETCH_SEQS_LIMIT=1`, `q_a.fa` against `ns_gr.fa` with `PRE_FETCH_SEQS_LIMIT=2`), while a record new to that batch
  finds the earlier one (`nq_yx.fa`, `db.x7.s7.tx.xb.reject`); fix round 1 of review 2, probes in
  `blastdb-ids-20261021/R/ad70/s7wkrv2/work/p/` (a1, a3, tx1) and `R/ad70/fix1/probe/` (tx5).
- `q_yxf.fa` (`qy` = `emb||LOCUSZ`'s letters, `qx` = `gb||LOCUSZ`'s, then `qf` = both records' letters): with
  `PRE_FETCH_SEQS_LIMIT=1` both records are held from earlier batches when `qf`'s batch (prefetch off) reads them, and
  NCBI joins them in `qf`'s hit as at the default prefetch (`db.x7.s7.bp.held2.f7`, outfmt 7 with `qcovs`; probe `hb7`
  in `R/ad70/fix1/probe/`).
- `v_q.fa` (`qry`, 290 letters = part A (150) + part B (140)), `v_q2r.fa` (`qb` = part B, then `qry`), `v_s1.fa`
  (`gb|AAA00001| part A`, then `gb|AAA00001.1| part B`: one accession without and with a version), `v_sn3.fa`
  (`gb||LOCN part A`, then `gb|AAA00001.1|LOCN part B`: one name alone and with an accession); `v_nq.fa`, `v_ns1.fa`,
  `v_nsn3.fa` are their nucleotide forms (`nqry` 870 letters, `gb|AB000001|`, `gb|AB000001.1|`, `gb||LOCN`,
  `gb|AB000001.1|LOCN`; line DBID item s7v, rows `db.x7.s7.v.*`): NCBI writes each record's own rows in the tables
  (outfmt 6, 7, 10) and shows them as one hit in the pairwise report and BLAST XML (`db.x7.s7.v.bp.f0`, `.bp.f5`)
  and one Seq-align per record with its own id in the ASN.1 Seq-align set (`db.x7.s7.v.bp.f8`);
  psiblast's `-max_target_seqs 1` keeps both records' rows (`db.x7.s7.v.ps.mts1`).
  With `PRE_FETCH_SEQS_LIMIT=0` (each subject of the report read by its id) psiblast and deltablast still write
  `v_s1.fa`'s own rows (`db.x7.s7.v.ps.pf0`, `.dl.pf0`), while `v_sn3.fa`'s second record is read by its name and
  NCBI shows `gb||LOCN` in its place, which LOSAT refuses (`db.x7.s7.v.ps.sn3.pf0.reject`, `.dl.sn3.pf0.reject`).
  `v_s1r.fa` is `v_s1.fa` with its ids swapped (`gb|AAA00001.1| part A`, then `gb|AAA00001| part B`): with
  `PRE_FETCH_SEQS_LIMIT=0` the report reads `gb|AAA00001|` after `gb|AAA00001.1|`, which NCBI's scope finds for it
  (an accession without a version finds one with a version, not the other way round), and NCBI shows
  `gb|AAA00001.1|` in part B's place, which LOSAT refuses (`db.x7.s7.v.ps.s1r.pf0.reject`, `.bp.s1r.pf0.reject`;
  review 3 S1, cells of the line's open item s7-subj-refuse).
- `v_t2.fa` (`gb|AAA00001|` part A, `gb|AAA00001.2|` part B, `gb|AAA00001.1|` = the last 75 letters of part A and the
  first 60 of part B), `v_t3.fa` (`gb|AAA00001.1|LOCN` part A, `gb||LOCN` part B, `gb|AAA00001|` the same 135 letters),
  `v_nt2.fa`, `v_nt3.fa` their nucleotide forms (line DBID item s7v, review 1 B1; rows `db.x7.s7.v.bp.t2.cov`,
  `.bp.t3.cov`, `.bn.t2.cov`, `.bn.t3.cov`): the third record matches the first but not the second, and NCBI's `qcovs`
  and `qcovus` group follows the hit's first id, so the three records are one group and the later rows show `N/A`.
  BLAST XML groups by the hit's first id too (one `<Hit>`: `db.x7.s7.v.bp.t2.f5`, TBLASTX's writer
  `db.x7.s7.v.tx.t2.f5`), the pairwise report by the previous id (two hits, `AAA00001 A` and `AAA00001.1 M`:
  `db.x7.s7.v.bp.t2.f0`; review 3 S2).
- `v_t1.fa` (`gb|AAA00001.1|` part A, `gb|AAA00001.2|` part B, `gb|AAA00001|` the 135 letters of `v_t2.fa`'s third),
  `v_t4.fa` (`gb|AAA00001|` part A, `lcl|rnd` part B, `gb|AAA00001.1|` the same 135; line DBID item s7v,
  fix round 1 after review 1, S1): `db.x7.s7.v.dl.t1.it2.f0`, deltablast `-num_iterations 2`, whose round-2 table
  shows `gb|AAA00001|` on a line of its own in the new part though its HSP joins part A's hit in the alignments
  (NCBI's description table groups each part by its own Seq-aligns); `db.x7.s7.v.bp.t4.f0`, the pairwise report of
  two family records that are not adjacent in the hit list (three hits, each record as itself). With
  `PRE_FETCH_SEQS_LIMIT=0` the report reads `v_t1.fa`'s `gb|AAA00001|` after the other two, and NCBI shows the highest
  version that its scope holds, `gb|AAA00001.2|`, in its place, which LOSAT refuses (`db.x7.s7.v.ps.t1.pf0.reject`,
  `.dl.t1.pf0.reject`; review 3 S1, cells of the line's open item s7-subj-refuse).
- `v_sh.fa` (`gb|AAA00001| x` = `s_sh1.fa`'s `x` letters, 92 % identity to `v_q.fa`'s part A; `lcl|rnd m` = the
  first 100 letters of part B with 4 changes, 96 %; `gb|AAA00001.1| y` = part B's last 50 letters, 100 %), `v_shr.fa`
  (the same with the two `gb` ids swapped; line DBID item s7v, dev merge 8, review 3's coverage gap: a version family
  in a pairwise report sorted with `-sorthits`, as line DBID item s7sort's rule reads it): `m` keeps the two family
  records apart in the hit list (three hits). With `PRE_FETCH_SEQS_LIMIT=0` and `-sorthits 3`, NCBI's pairwise report
  reads `y` first: in `v_sh.fa` `x`'s `gb|AAA00001|` then finds `gb|AAA00001.1|` and NCBI shows `y` in `x`'s place,
  which LOSAT refuses after the prolog (`db.x7.s7.v.bp.sh.s3.pf0.reject`), while in `v_shr.fa` `x`'s
  `gb|AAA00001.1|` finds nothing (one way) and NCBI writes the bytes of its default prefetch
  (`db.x7.s7.v.bp.shr.s3.pf0`). A table ignores `-sorthits` and reads the Seq-aligns' order, `x` first: `v_sh.fa`'s
  own rows (`db.x7.s7.v.bp.sh.s3.pf0.f6`), and `v_shr.fa`'s `y` shows `gb|AAA00001.1|`, which LOSAT refuses
  (`db.x7.s7.v.bp.shr.s3.pf0.f6.reject`). Probes in `blastdb-ids-20261021/R/ad125/s7v/m8/probe/` (p2).
- `v_adj.fa` (`v_sh.fa` with `lcl|rnd m` at 80 % identity in place of 96 %) and `s_adj.fa` (the same letters
  as `emb||LOCUSY x`, `lcl|rnd m` and `gb||LOCUSY y`, one name under two types; line DBID item s7v fix 9, review 5
  B1): `-sorthits 3` puts `y` (100 %) side by side with `x` (92 %), then `m`, and NCBI's pairwise report, which
  groups the sorted Seq-aligns again by their ids, shows `x` and `y` as one hit (`AAA00001.1 y 274 383 69%`, or
  `LOCUSY y ...`; `db.x7.s7.v.bp.adj.s3`, `.f1`, `db.x7.s7.bp.adj.s3`, `.f1`). With `-html` and a configuration file
  that NCBI cannot read (`tests/db_search/html/rc/ncbibad`), the first link of the description table ends the run
  after the table's header (`db.x7.s7.bp.adj.s3.bad`, `.f1bad`), also in an earlier query (`db.x7.s7.bp.adj.q1b.bad`:
  `v_q1b.fa`, `only`, which hits `lcl|rnd` alone, then `v_q.fa`'s `qry`); with `-num_descriptions 0` there is no table
  and each alignment is skipped under its own record's name (`.nd0bad`, and without a sort
  `db.x7.s7.v.bp.t3.nd0bad`). `s_wd.fa` and its query `q_wd.fa` (800 letters): `emb||LOCUSY x`, `lcl|rnd m` and
  `gb||LOCUSY y`, whose grouped hits set other column widths in that header (`db.x7.s7.bp.wd.s3.bad`). Probes in
  `blastdb-ids-20261021/R/ad126/s7v/rv5/work/probe/` (`p_adj.fa`, `p_adjn.fa`) and `R/ad137/s7v/f17/rv/`.
- `v_sp.fa` (`gb|AAA00001.1| A`, the first 150 letters of `v_q.fa`; `gb|AAA00001| M`, its letters 121 to 235 with one
  in six changed; `gb|AAA00001.2| B`, its letters 231 to 290 with one in twenty changed) and its nucleotide form
  `v_nsp.fa` (line DBID item s7v fix 17): the hit list A, M, B is one hit, for an id without a version matches one
  with any version, and `-sorthsps 3` orders its HSPs A, B, M, where two versions do not match: NCBI shows two hits,
  `AAA00001.1 A`, and `AAA00001.2 B` with M's alignment (`db.x7.s7.v.*.sp.hs3`).
- `v_nqg.fa` (`v_nq.fa`'s letters under the Seq-id `gb|AB000001|`), `v_ns1r.fa` (`v_ns1.fa` with its two Seq-ids
  swapped), `v_npdb.fa` (`v_ns1.fa`'s letters as `pdb|1ABC|A part A` and `pdb|1ABC| part B`) and its query
  `v_npdb_q.fa` (`v_nq.fa`'s letters as `pdb|1ABC|A`; line DBID item s7v, review 9 B3): the two records are one `Hit`
  of BLAST XML and JSON, and NCBI's scope finds the query for the one record with the query's Seq-id. That record's
  alignments show the query's letters, the other's its own, also where the record found is the second of the `Hit`
  (`v_ns1r.fa`): BLASTN and TBLASTX, `db.x7.s7.v.*.nqg.f5`, `.nqg.f15`, `.nqgr.f5`, `.pdb.f5`.
- `v_map_*` (rows `db.x7.s7.v.*.map1.reject`, line DBID item s7v, #2247): `-subject -parse_deflines` in outfmt 0 with
  the untitled `gb|AAA00001.1|` beside `gb|AAA00001|`, which LOSAT refuses by name, as in every format whose reports
  make titles (0-5, 13-16, 18): NCBI's reports make a title for the untitled record and may then show one record in
  the other's place. `v_map_s.fa` (`gb|AAA00001| part A`, 300 letters; the untitled `gb|AAA00001.1|`, 400 other
  letters; two titled records like the first) and `v_map_q.fa`; `v_map_ns.fa` / `v_map_nq.fa` are their nucleotide
  forms (the queries with one on the minus strand), `v_map_bq.fa` the queries of BLASTX, `v_map_tsp.fa` TBLASTN's
  records back-translated on the plus strand and `v_map_tq.fa` its queries. Probes in
  `blastdb-ids-20261021/R/ad158/s7v/f15/`.
- `v_unt_q.fa` (rows `db.x7.s7.v.bp.unt.reject` and `.bx.unt.f5.reject`, line DBID item s7v, #2247, review 11): `qry`
  (`v_q.fa`'s letters) and the untitled `gb|AAA00001|` with the same letters, searched with `BATCH_SIZE=1` against the
  titled pair of `v_sn3.fa`. The second query is one sequence with a record of the pair, so LOSAT refuses it by name
  after the first query's report. `v_unt_bq.fa` is BLASTX's form: `v_nq_bt.fa`'s letters, the second query only the 450
  of part A (with all of them NCBI's own XML ends at that query with `CAnnotMapperException::eBadAlignment`). Probes in
  `blastdb-ids-20261021/R/ad167/`.
- `v_lat.fa` (`gb|AAA00001.1| v`, 50 letters; `gb|AAA00001| u`, those and 56 more), `v_latr.fa` (the same two, the
  other order), `n_lat.fa` (`emb||LOCUSY x` and `gb||LOCUSY y`, 50 and 56 unrelated letters) and `n_latq.fa` (the
  unrelated `q0 z`, then `n_lat.fa` back-translated), each searched against itself, one query a batch (rows
  `db.x7.s7.v.*.lat*`, line DBID item s7v, #2247, review 15): NCBI keeps the first lookup of a record for the run, so a
  record reported before its own query's batch, but not before the batch of the query found for it, is shown as that
  query, and NCBI then stops at the record's own query. Probes in `blastdb-ids-20261021/R/ad158/s7v/f15/c/r17/`.
- `n_lat3.fa` (`n_lat.fa`'s records with `dbj||LOCUSY d`, 57 other letters, between them), `n_lat3q.fa` (`q1 m`, the
  letters of `gb||LOCUSY`, then `emb||LOCUSY` and `dbj||LOCUSY`), `v_latq.fa` (`q0 z`, 57 letters, then
  `gb|AAA00001.1| v` of `v_lat.fa`), `v_name.fa` (`gb|AAA00001.1|LOCUSN v` and `gb||LOCUSN u`, `n_lat.fa`'s letters),
  `v_nameq.fa` (`q0 z`, then `gb||LOCUSN u`), `v_nameqa.fa` (`q0 z`, then `gb|AAA00001.1|LOCUSN v`), `v_rep.fa`
  (`gb|AAA00001.1| v`, 510 bases: 171, 168 others, the 171 again) and `v_reps.fa` (that record, then `gb|AAA00001| u`,
  those bases and 150 more): queries that are subjects too beside a subject of their name or accession that is no query
  (rows `db.x7.s7.v.*.lat3.*`, `.latq.f11`, `.latnm.*`, `.rep.*`, line DBID item s7v, #2247, review 16). Probes in
  `blastdb-ids-20261021/R/ad158/s7v/rv16/p/` and `s7v/f15/c/r17/n16/`.
- `v_repm.fa` (`gb|AAA00001| u`, 171 bases, 168 others and the reverse complement of `v_rep.fa`'s record, then that
  record), `v_gene.fa` (`gb|AAA00001.1| v`, one gene), `v_genes.fa` (that record, then `gb|AAA00001| u`, which has the
  gene on the minus strand), `v_name3.fa` (`v_name.fa`, then `emb|BBB00001.2|LOCUSN b`, 57 letters), `v_nameqb.fa`
  (`q0 z`, then that record) and `v_latqu.fa` (`v_latq.fa`'s `q0 z`, then `gb|AAA00001| u` of `v_lat.fa`): the rows
  `db.x7.s7.v.bn.repm.f1`, `.bn.gene.f1`, `.bp.latnb.f11` and `.bp.latu.reject` (line DBID item s7v, #2247, review 17).
  Probes in `blastdb-ids-20261021/R/ad158/s7v/rv17/p/`.
- `v_lc.fa` (`gb|AAA00001.1| v`, 510 bases, a repeat in it), `v_lcs.fa` (that record, then `gb|AAA00001| u`, its
  letters and 150 more, bases 1 to 171 in lower case) and `v_lcr.fa` (`u` with bases 511 to 660 in lower case, then `v`
  with bases 1 to 171 in lower case): the rows `db.x7.s7.v.bn.lcr.loc.f1` and `.bn.lcs.lc.f2`
  (line DBID item s7v, #2247, review 17). `v_lcn.fa` is `v_lc.fa`'s record as `gb|AAA00001.1|LOCUSN w`, bases 172 to
  342 in lower case: the row `.bn.lcn.f2` (review 18); `v_latqu.fa` against `v_name.fa` is `.bp.latnu.f11`. Probes in `blastdb-ids-20261021/R/ad158/s7v/f15/c/r19/`.
- `s_xy.fa` (`emb||LOCUSY x`, 150 letters that are `v_q.fa`'s part A at 137 places; `gb||LOCUSY y`, part B's last
  50 letters), `s_xy_t.fa` (the same records, both titled `t`), `s_xyt.fa` (`s_xy_t.fa`'s, then `lcl|rnd m`, 30
  letters of part B with one change) and `v_xy.fa` (`s_xy.fa`'s letters as `gb|AAA00001| x` and
  `gb|AAA00001.1| y`); `ns_xy.fa`, `ns_xy_t.fa`, `ns_xyt.fa` and `v_nxy.fa` are their nucleotide forms, searched
  with `v_nq_bt.fa` (`v_q.fa` back-translated, `qry` 870 nt; line DBID item s7v fixes 10 and 11, rows
  `db.x7.s7.ld.*`): `-sorthsps 3` or `-sorthits 3` puts the second record's HSP (100 %) first in the one hit of the
  two, and NCBI names the hit by that record, the subject of the hit's first HSP after the sort. Fix 12 (review 8 S1'), all with `s_xyt.fa`'s
  letters: `s_tpg.fa` (`emb||LOCUSY t`, `tpg||LOCUSY t`, `lcl|rnd m`: the headings differ, `>LOCUSY t` and
  `>LOCUSY TPA: t`), `s_tp3.fa` (`tpg||LOCUSY TPA: t`, `tpe||LOCUSY t`: the description lines differ), `s_tp2.fa`
  (`emb||LOCUSY TPA: t`, `tpg||LOCUSY t`: both differ) and `s_ltd.fa` (`emb||LOCUSY` and `gb||LOCUSY` with one
  title of 112 bytes that ends in `A` and in `B`: the description line cuts it short, the heading does not);
  `ns_tpg.fa` and `ns_ltd.fa` are their nucleotide forms, and `v_nq2_bt.fa` holds `v_nq_bt.fa`'s record as `qry`
  and as `qry2` (two batches with `BATCH_SIZE=1`; rows `db.x7.s7.ld.p.*`). Probes in
  `blastdb-ids-20261021/R/ad134/s7v/rv8/work/probe/` and `R/ad134/s7v/f12b/probe/`.
- `s_up.fa` (`emb||LOCUSY` without a title, `gb||LOCUSY unnamed protein product`) and `s_eu.fa` (`emb||LOCUSY` titled
  `caf` and the byte 0x81, which is no UTF-8, `gb||LOCUSY Unknown`), both with `s_xyt.fa`'s letters and its
  `lcl|rnd m`; `ns_up.fa` and `ns_eu.fa` are their nucleotide forms (line DBID item s7v fix 13). `-sorthits 3` puts
  `gb||LOCUSY`'s HSP first in the one hit of the two. NCBI shows an untitled protein as `unnamed protein product`, so
  `s_up.fa` reads alike under either record (`db.x7.s7.ld.p.bp.up.s3.f0`) and `ns_up.fa` does not
  (`db.x7.s7.ld.p.tn.up.s3.f1`). It shows a title that it cannot decode as `Unknown` in the description line
  (`db.x7.s7.ld.p.tn.eu.s3.f1`, outfmt 1) and skips that record's alignments with their heading in outfmt 0
  (`db.x7.s7.ld.p.bp.eu.s3.f0`; without a sort it skips `emb||LOCUSY`'s alignment and then writes `gb||LOCUSY`'s
  heading, `db.x7.s7.ld.p.bp.eu.f0`). `db.x7.s7.ld.p.bp.rc.s3.f0html` searches `s_xyt.fa` with a configuration file that
  NCBI cannot read (`tests/db_search/html/rc/ncbibad`): the report ends at the hit's first link under either record. Probes in `blastdb-ids-20261021/R/ad135/s7v/f13/probe/` (`a.tsv`, `bad.tsv`).
- `q_cut.fa` (`qry` = `lcl|rnd`'s letters followed by `emb||LOCUSZ`'s, then `qxrr` = `gb||LOCUSZ`'s followed by
  `lcl|rnd`'s twice) and `q_w.fa` (`qe` = `emb||LOCUSZ`'s letters, then `qrg` = `lcl|rnd`'s followed by `gb||LOCUSZ`'s
  first 60), against `s_ur.fa` with `-max_target_seqs 1`: PSIBLAST's prefetch counts and loads the subjects of all of a
  batch's Seq-aligns before the cut (XML too), and in a batch whose prefetch is off the PSSM for the next round reads
  the subjects of its Seq-aligns below `-inclusion_ethresh` one by one, also those that the cut keeps out of a tabular
  report; NCBI's scope holds those records for the later batches, which then show the held record in the place of the
  one they found (`db.x7.s7.ps.cut.reject` with `PRE_FETCH_SEQS_LIMIT=2`, its XML `ps.cutx`, `ps.cutp` and `ps.pssmw`
  with `PRE_FETCH_SEQS_LIMIT=1 -num_iterations 2`); review 3 of item S7 B1, probes in
  `blastdb-ids-20261021/R/ad70/pscut/i1/probe/` (pscut, pscutx, psi2off, psw2; the controls psi1off, pscut0, bpcut and
  the run lines in `R/ad71/pscut/probe/run_all.sh`).
- `q_v.fa` (`qa` = `lcl|rnd`'s letters followed by `emb||LOCUSZ`'s first 100), `s_p1.fa` (`pir|ABCD| x` = `lcl|rnd`'s
  letters, then `pir||ABCD y` = `emb||LOCUSZ`'s) and `s_p2.fa` (the same letters under `pir||ABCD`, then `pir|ABCD|`),
  with `PRE_FETCH_SEQS_LIMIT=1 -max_target_seqs 1 -num_iterations 2`: NCBI makes a batch's PSSM after its reports and
  reads the PSSM's subjects one by one in the Seq-aligns' order, and a lookup by `pir|ABCD|` finds `pir||ABCD` but not
  the reverse: the report shows `pir|ABCD|` and the PSSM's read of `pir||ABCD` finds nothing (`db.x7.s7.ps.pir1`, NCBI's
  bytes), while the PSSM's read of `pir|ABCD|` finds the shown `pir||ABCD` and takes its letters (`ps.pir2.reject`).
  `q_ge.fa` (`qge` = `gb||LOCUSZ`'s letters followed by `emb||LOCUSZ`'s) against `s_ur.fa` with `-num_iterations 2`: a
  format that never prefetches (`-outfmt 8`, also 9 and 12) has the PSSM read its subjects one by one at the default
  `PRE_FETCH_SEQS_LIMIT`, and the read of `emb||LOCUSZ` finds `gb||LOCUSZ`, whose letters the PSSM takes
  (`ps.ge8.reject`), as in a table of fields that read no subject with the prefetch off (`ps.pw2f.reject`: `q_w.fa`,
  `-outfmt '6 qseqid bitscore evalue'`); review 1 of item s7wk-pscut B1 and B2, probes in
  `blastdb-ids-20261021/R/ad71/pscutrv1/work/p/` (p1, p2, ge8, pw2f; the run lines in `R/ad72/pscut/fix1c/p2/rv.sh`).
- `q_cut.fa` against `s_ur.fa` with DELTABLAST (`-rpsdb ../delta/deltatest`), and `q_one.fa` (`q_cut.fa`'s `qry`)
  against `s_dp1.fa` (`pir||ABCD part A` = `lcl|rnd`'s letters, then `pir|ABCD| part B` = `emb||LOCUSZ`'s) and
  `s_dp2.fa` (the same records in the other order): DELTABLAST searches each subject on its own, and its prefetch counts the
  Seq-aligns of all of a batch's results, every query and every subject (5 for `q_cut.fa`: off at
  `PRE_FETCH_SEQS_LIMIT` 0 to 4, on at 5); with the prefetch off the reports read the results one by one in that
  order, and a record finds by a weak id one read by an earlier result, never one read later (`pir|ABCD|` finds
  `pir||ABCD`, not the other way). `db.x7.s7.dl.nc0.reject` (its outfmt 0 `nc0p`), `dl.cut.reject` and `dl.l4.reject`
  refuse qxrr's `gb||LOCUSZ`, where NCBI shows `emb||LOCUSZ`, and `dl.p1.reject` `pir|ABCD|`, where NCBI shows
  `pir||ABCD`; `dl.l5` (prefetch on) and `dl.p2` (the later record finds nothing) are NCBI's bytes. Line DBID item
  s7wk-dl, probes in `blastdb-ids-20261021/R/ad71/s7dl/probe/` (dlnc0, dlnc0p, dlcut, dlL1, dlL3 to dlL6, dlp1, dlp2;
  `run_all.sh`, `run_count.sh`).
- `s_sh1.fa` (`s_p1.fa`'s records, `pir|ABCD| x` then `pir||ABCD y`, the same bytes) against `q_v.fa` with
  `PRE_FETCH_SEQS_LIMIT=1 -evalue 1e-5`: `-sorthits 3` (by percent identity) puts `pir||ABCD y` (100 %) before
  `pir|ABCD| x` (92 %), and NCBI's pairwise report reads the records in that order, so `pir|ABCD|` finds `pir||ABCD` and
  x's hit shows as `>pir||ABCD y`; LOSAT refuses a pair whose lookups find one for the other wherever `-sorthits` 1 to 4
  sorts a report of outfmt 0 to 4, either way (`db.x7.s7.bp.sh3.reject`). Without `-sorthits` the reports read the
  records in the Seq-aligns' order: `pir|ABCD|` first, and `pir||ABCD` then finds nothing (`db.x7.s7.bp.p1m2` and
  `ps.p1m2i1`, `s_p1.fa` with `-max_target_seqs 2`, NCBI's bytes), while `s_p2.fa` (the other order) shows
  `pir||ABCD` in `pir|ABCD|`'s place (`ps.p2m2i1.reject`). Line DBID item s7wk-dl fix 1, probes in
  `blastdb-ids-20261021/R/ad72/s7dl/fix1b/p/` (b1s0 to b1s4, b2s0 to b2s4; `probe.sh`) and
  `R/ad72/pscutrv2/work/p/` (bp1m2, p1m2i1, p2m2i1).
- `nx_a.fa` (`q_a.fa` back-translated: `qx`, then `qy3`) against `s_ur.fa` with BLASTX, and `q_a.fa` with BLASTP and
  PSIBLAST, `BATCH_SIZE=1 PRE_FETCH_SEQS_LIMIT=1 -outfmt '6 qseqid slen'`: a table of `qseqid` and `slen` alone reads no
  record (the length of a Seq-align's id is its own record's, `emb||LOCUSZ`'s 140), so NCBI's bytes in every program
  (`db.x7.s7.bp.sl`, `ps.sl`, `bx.sl`); so are `nq_a.fa` against `ns_ur.fa` with BLASTN and TBLASTX, and `q_a.fa`
  against `ns_ur.fa` with TBLASTN (`bn.sl`, `tx.sl`, `tn.sl`: `emb||LOCUSW`'s own 420, where `6 qseqid sseqid slen`
  shows `gb||LOCUSW` and its 600). Review 2 of item s7wk-pscut (S2), probes `sl1`, `sl2` and `bxsl` in
  `blastdb-ids-20261021/R/ad72/pscutrv2/work/p/`, and `bnsl`, `tnsl`, `txsl` (controls `*sl3`) in
  `R/ad73/s7dl/fix1c/p/`.
- `q_pf.fa` (`qa`, `qb`: the letters of `pir||ABCD s`) against `s_pb.fa` (`pir||ABCD s`, then `pir|ABCD| w`, letters that
  `qa` and `qb` hit at `-evalue 10`) with PSIBLAST `-parse_deflines -evalue 10 -outfmt 11`: with
  `PRE_FETCH_SEQS_LIMIT=2147483647` NCBI's prefetch loads each record before the archive looks them up and the archive lists
  each as itself, so LOSAT refuses where its listing (`pir|ABCD|` finds `pir||ABCD`) would differ
  (`db.x7.s7.ps.pm.f11.reject`; the probe `x.ps.i1.B.pm.f11` of `blastdb-ids-20261021/R/ad76/s7dl/merge/p/`); and with
  `-save_pssm_after_last_round` at the default prefetch NCBI's PSSM takes `pir||ABCD`'s letters for `pir|ABCD|`, so LOSAT
  refuses and writes no PSSM (`db.x7.s7.ps.sp.f11.reject`; probe `y.ps.sp.B.pd.f11`). Line DBID item s7dl + a11 merge,
  round 4, probes in `R/ad77/s7dl/p/`.
- `q_l.fa` (`ql`, letters of its own) against `s_vo.fa` with DELTABLAST `-parse_deflines -rpsdb
  tests/db_search/delta/deltatest -outfmt 11`: round 1's archive of the query batch lists for `gb|LOCUSV|` the record
  that the order of NCBI's scope's handles gives (`tpg|LOCUSV.2|`), as BLASTP's, which LOSAT refuses by name
  (`db.x7.s7.dl.vo.f11.reject`); and `q_pf.fa` against `s_pb.fa` with DELTABLAST `PRE_FETCH_SEQS_LIMIT=2147483647
  -parse_deflines -evalue 10 -num_iterations 2 -outfmt 11`: the prefetch of the query batch (`qa` alone, as
  `-num_iterations` 2 makes each query a batch; its result against each subject) loads both records before round 1's
  archive, which lists each as itself, so LOSAT refuses (`db.x7.s7.dl.pm.f11.reject`). Line DBID item s7dl + a11
  merge, review 5 B1, probes `w.dl.i1.vo.f11` and `x.dl.i2.B.pm.f11` of `blastdb-ids-20261021/R/ad80/s7dlrv5/work/p/`.
- `q_pf.fa` and `q_pvu.fa` against `s_pb.fa` with DELTABLAST `PRE_FETCH_SEQS_LIMIT=2147483647 -parse_deflines
  -num_iterations 0 -outfmt 11` (`-evalue 10` and `1e-50`): `-num_iterations 0` keeps both queries in one query batch,
  whose one prefetch of all of its results loads both records before round 1's archive, which lists each as itself, so
  LOSAT refuses, naming the batch's prefetch (`db.x7.s7.dl.i0.pm.f11.reject`; `qa`'s result against `pir|ABCD|` loads
  it before the batch's last result, and LOSAT had named the reads of an earlier query batch). With `q_pvu.fa`, `qa`
  loads `pir||ABCD` alone and `qw` then `pir|ABCD|`, so the check waits for the batch's last result
  (`db.x7.s7.dl.i0.vu.f11.reject`; one at `qa`'s last result would refuse nothing and list `pir||ABCD` for both). Line
  DBID item s7dl + a11 merge, review 6 S1 and N3, probes `i0.p2.B.pm.f11` and `i0.pVU.B.pm.f11` of
  `blastdb-ids-20261021/R/ad84/s7dlrv6/work/` (outputs in `R/ad84/s7dl/p/out/`).
- `q_pvu.fa` (`qa`, the letters of `pir||ABCD s`, then `qw`, those of `pir|ABCD| w`) against `s_pa.fa` (`pir|ABCD| w`,
  then `pir||ABCD s`) with PSIBLAST `-parse_deflines -evalue 1e-50 -save_pssm_after_last_round -outfmt 11`: `qa` hits
  `pir||ABCD` alone and `qw` `pir|ABCD|` alone; `qa`'s PSSM reads `pir||ABCD` before `qw`'s archive, which NCBI writes as
  the first archive, each record as itself (an id's first lookup in NCBI's scope fixes what it finds for the run), so
  NCBI's bytes and PSSMs (`db.x7.s7.ps.vua.sp.f11`; probe `z.ps.sp.VU.A.pd` of
  `blastdb-ids-20261021/R/ad78/s7dlrv3/work/p/`, line DBID item s7dl + a11 merge, review 3 B1).
- `q_pvu.fa` against `s_pb.fa` (`pir||ABCD s`, then `pir|ABCD| w`) with PSIBLAST `PRE_FETCH_SEQS_LIMIT=2147483647
  -parse_deflines -evalue 1e-50 -outfmt 11`: `qa`'s batch prefetches `pir||ABCD` before the call's first archive, which
  lists it as itself, and `qw`'s batch prefetches `pir|ABCD|` after that archive; an id's first lookup in NCBI's scope fixes
  what it finds for the run, so the second archive lists `pir|ABCD|` as itself too and NCBI writes both archives
  (`db.x7.s7.ps.vub.pm.f11`; probe `x.ps.i1.VU.B.pm.f11` of `blastdb-ids-20261021/R/ad77/s7dl/p/`, line DBID item s7dl +
  a11 merge, item VUB).
- `s_u.fa` with PSIBLAST `-parse_deflines -max_target_seqs 1 -outfmt '6 qseqid sseqid slen pident'` (query `q.fa`): the
  cut to `-max_target_seqs` counts the following `emb||LOCUSZ` record, whose Seq-align id matches `gb||LOCUSZ`'s, as the
  same subject, so the rows of both records are NCBI's (`db.x7.s7.v.ps.u.mts1`). Line DBID item s7v-mts, probes `ps_u`
  and `L_ps_u` in `blastdb-ids-20261021/R/ad114/s7v/mts/p/`. The same cut runs in psiblast's `-num_iterations 2 -outfmt 5`,
  whose XML cuts each round's hits before its PSSM is made (`db.x7.s7.v.ps.u.it2f5`), and in DELTABLAST's rounds after the
  first, which search the subjects together (`-rpsdb delta/deltatest -num_iterations 2`, `db.x7.s7.v.dl.u.it2`: round 2
  writes `gb||LOCUSZ`, then `emb||LOCUSZ` twice). With `PRE_FETCH_SEQS_LIMIT=0` or `=2` (the batch's 3 Seq-aligns are above
  2; at 3 the prefetch is on and NCBI writes `db.x7.s7.v.ps.u.mts1`'s bytes) NCBI writes `emb||LOCUSZ`'s HSPs under
  `gb||LOCUSZ`, which LOSAT refuses by name (`db.x7.s7.v.ps.u.pf0.reject`, `db.x7.s7.v.ps.u.pf2.reject`). Review 1 of
  s7v-mts, probes in `blastdb-ids-20261021/R/ad114/s7v/rv1/work/p/` and `blastdb-ids-20261021/R/ad115/s7v/f1b/p/`.
- `q_ab.fa` (`qa` = `q.fa`'s query, then `qb` = that query twice) against `s_u.fa` with PSIBLAST `PRE_FETCH_SEQS_LIMIT=3
  -parse_deflines -max_target_seqs 1`: `qa`'s batch has 3 Seq-aligns (prefetch on) and `qb`'s 4 (prefetch off), but both
  records first have hits in `qa`'s batch, so NCBI shows each as itself and LOSAT does not stop
  (`db.x7.s7.v.ps.u.qab.pf3`, review 2 of s7v-mts; probes in `blastdb-ids-20261021/R/ad115/s7v/rv2/work/p/`).
- The PSSM of the next round (line DBID item s7v fix 15, review 9 B1): a Seq-align whose id `Match`es the one before it
  joins its row of the multiple alignment, for `-subject` records too. `db.x7.s7.v.ps.{sp,v3,nv,s3}.it2.6` show it in the
  e-values and scores of round 2 (`v_sp.fa`, `s_v3.fa`, `s_nv.fa`, `s3.fa`), `db.x7.s7.v.ps.sp.save` in the ASCII PSSM of
  round 1, and `db.x7.s7.v.dl.{sp,s3}.it3.6` in deltablast's third iteration (the second writes the
  first's values). In `s3.fa` `emb||LOCUS3` and `gb||LOCUS3` are two handles: a name alone is one only within its type.

## `kb12ic/`: a `pir` accession alone of up to 4 letters then 2 to 12 digits and a line that holds that name alone (line RG-KB item 12i-c)

Rows `db.kb12ic.*` (`tests/db_search_manifest/{blastp,psiblast,deltablast}.kb12ic.tsv`). NCBI BLAST+ 2.17.0's scope takes
a Seq-id with that name and nothing else (`gb||AB12`) for a `pir` or `prf` accession alone (`eOnlyName`), but where the
accession is of up to 4 letters then 2 to 12 digits (`pir|AB12`, prefix `AB`) the tree of the name skips that match while it holds a live handle of an
id of another form with the same leading letters (`gb|AB34|NAMEX`; the GenBank tree holds `emb|` and `dbj|` ids too): any reported
subject of the run, even one reported later, or a `-parse_deflines` query. LOSAT decides it from the ids of the sequence's
own definition lines, whose handles the load registers, and else refuses the subject (`seqid::relation::loaded_find`).
Each database is `makeblastdb -dbtype prot -parse_seqids -blastdb_version 4` of NCBI BLAST+ 2.17.0 of its `.faa`
(`.phr .pin .pjs .pog .psd .psi .psq`). `-db` databases: `p1` (`pir|AB12`), `g2` (`gb|AB34|NAMEX` best, then `pir|AB12`),
`g4` (`gb|AB34`, an accession alone of the same form as `pir|AB12`, then `pir|AB12`), `g5` (`pir|AB12`, then `gb|AB34|NAMEX`), `g6` (`emb|AB34|NAMEX` best, then
`pir|AB12`). Domain databases for `deltablast -show_domain_hits` (RPS files `.aux .freq .loo .obsr .rps .wcounts` copied
from `tests/db_search/dlz/dg2`): `dpg`, whose third sequence is `lcl|AB12|gb||AB12 ^A pir|AB12` (the Bioseq of the
local-form line; rows `db.kb12ic.deltablast.g*`, `qg1` with the query `qn.faa`, `gb|AB56|NAMEQ`, and `-parse_deflines`),
and `dpa`, whose third is `lcl|AB12|pir||AB12 ^A pir|AB12.1`: NCBI BLAST+ 2.17.0 writes `-db`'s `pir|AB12` there, and LOSAT
the same bytes (frozen rows `db.kb12ic.deltablast.pa1.*`); why NCBI does is not established, so these rows test no rule of
the `pir` tree. Alias databases: `al1` (`aA`: `lcl|AB12|gb||AB12 ^A pir|AB12`; `aB`:
`pir|AB12`), `al2` (`aA`, `aBx`: `gb|AB34|NAMEX` best, `pir|AB12`), `al3` and `al4` (`aAh`, the same lines as `aA` with
letters that hit too, then `aB` or `aBx`), `al5` (`aN`: `lcl|ABCDE12|gb||ABCDE12 ^A pir|ABCDE12`; `aM`:
`pir|ABCDE12`, a name of 5 letters that NCBI does not pack), `al6` (`aN`, then `aZ`: `pir|ABCDE12`), `al7` (`aP`:
`gb|AB000001.1| ^A gb|AB000002.1|`; `aQ`: `gb|AB000002.1|`), `al8` (`aAo`: `lcl|AB12|gb||AB12`, `aA`'s first line alone
with its letters; then `aB`), `al9` (`aNo`: `lcl|ABCDE12|gb||ABCDE12`, `aN`'s first line alone with its letters; then
`aZ`), `al10` (`aNb`: `aNo`'s line with `zq`'s own letters; then `aZ`), `al11` (`aAb`: `aAo`'s line with `zq`'s own
letters; then `aB`); NCBI orders an alias's volumes by name. The archives of `blastp -db al1`, `al2`, `al3`, `al5`,
`al6`, `al7` and `al8` are blast_formatter's rows `kb12id2_al*` (`tests/blast_formatter/cases.tsv`, line RG-KB item 12i-d2),
those of `al9`, `al10`, `al11` and `al12` its rows in `tests/blast_formatter/cases.d/feature-rg-kb-12id2.tsv`. `al12` is `aNb`, `aXb` (`lcl|XBEST`) and `aZq` (`pir|ABCDE12`), with the two queries of `q12.faa`.
In `al8` and `al9` the lookup of the hit `pir|AB12|` (`aB`'s letters; `pir|ABCDE12|`, `aZ`'s) gives `aAo` (`aNo`) first,
which NCBI's data loader does not keep for it (`x_GetOid`: none of its ids is the hit's), so NCBI asks its servers; LOSAT
refuses those rows. In `al10` and `al11` the first hit is `aNb` (`aAb`) by its local id: without the prefetch NCBI's scope
then finds the second hit's Bioseq among its own by the name and writes `aNb` (`aAb`) for both hits, and so does LOSAT. The query is `zq.faa` (`lcl|zzq`). Where `gb|AB34|NAMEX` is reported, NCBI
writes `-db`'s `pir|AB12`, Unknown or warns `Failed to retrieve sequence pir|AB12|`; where no handle blocks the name it
writes the line's sequence; LOSAT refuses both (DECISIONS KB-12ic-1).
The outfmt 0 rows `db.kb12ic.blastp.al4.f0` and `db.kb12ic.deltablast.g2.f0` refuse where LOSAT reads the
reported subjects before the reports, after the search, so they first write the prolog that NCBI writes before the first
batch: their stdout cells are the first bytes of NCBI's run of the row's own command (`ncbi-first: N bytes`).

## `kbx73/` variant sets and the `kb12c/` mixed-molecule queries (line RG-KB item X7-3 PR-D)

The inputs of the mixed-molecule rows `db.x73.{bx,tbn,tbx,rtbn}.*` of `../db_search_manifest/{blastx,tblastn,tblastx,rpstblastn}.x73.tsv`
(NCBI BLAST+ 2.17.0 official, 2026-12-05; probe `remaining-gaps-20261112/K/kb/ix73/d3/`: `p_d3.py` prep/run/sum, `job_d3.sh`,
1,099 cells, each run twice, all deterministic). Rows are made from the probe's `cells.tsv` and `ncbi_d3.tgz` by `ix73/d0/rows_d.py`.

- `kb12c/qpn_<k>_{1,2,x}.fna` (blastx queries: nucleotides that translate to the protein `kcp` record of kind `<k>`), `kb12c/qnp_<k>_{1,2,x}.faa`
  (tblastn queries: proteins, searched in the nucleotide database `kcn`), `kb12c/qnn_<k>_*.fna` (tblastx queries) for the kinds
  `own_lcl own_ref own_pdb weak_unver weak_name weak_alone weak_pir disp ctl_none` that `kb12c/` did not have: copies of the probe's
  `fx/` files (the same record forms as the existing `qpp_*`/`qnn_*`; the `_x` files are the holder queries, named `... holder`, whose
  record carries the id of a database record). `kb12c/rq_gnl.fna` is the `rpstblastn` query `gnl|CDD|101 rps query holding the first profile's id`. Made by the
  probe's `fx` generator of item X7-3 (`ix73/ws/fx`); the databases `kcp`/`kcn` are the existing `kb12c/kcp.*`, `kb12c/kcn.*`.
- `kbx73/kcm_n.*` and `kbx73/kcm_p.*` (`kcm_n.fa`: `lcl|kcm1 kcm minus subject`, the reverse complement of the `kcn` record;
  `kcm_p.fa`: `lcl|kcm1 kcm protein subject`, the protein of `lcl|kco1`): made by `p_d3.py prep` and then, in `job_d3.sh`,
  `makeblastdb -in kcm_n.fa -dbtype nucl -parse_seqids -out kcm_n -title kcm_n` and
  `makeblastdb -in kcm_p.fa -dbtype prot -parse_seqids -out kcm_p -title kcm_p` (official 2.17.0, 2026-12-05 18:07).
  `kcm1_n.fna` (blastx query, the minus-strand nucleotides of `kcm1`, rows `v_minus`), `tbn_{p300,p359,p480}.faa` and
  `tbn_{m160,m300,m480}.faa` (tblastn queries of 300/359/480 and 160/300/480 residues of the plus-strand `kco1` and minus-strand
  `kcm1` records, rows `v_p*`/`v_m*`: a clipped slice that is not whole codons), `tbx_short.fna` (tblastx query: a 300-base holder
  of `kco1` and a reporter, rows `v_short`).
  `tbn_m300seg.faa` (tblastn query `lcl|kcm1 q minus len300 seg`: `tbn_m300.faa` with residues 151-170 replaced by 20 `Q`, a
  stretch that SEG masks, rows `db.x73.tbn.v_m300seg.*`: a mask that misses the found pair's query row and meets its subject
  row, past the query's length all fills; line RG-KB review rv2070b LOW-1, 2026-12-24).
- `kbx73/rep_bx.fna`, `rep_bx_s.fna`, `rep_tbn_s.faa`, `rep_tbx_s.fna`, `rep_rtbn.fna`: the record of `kb12c/qpn_own_lcl_2.fna`
  (`rep_bx*`), `qnp_own_lcl_2.faa`, `qnn_own_lcl_1.fna` and `rq_gnl.fna` twice in one file, in the `_s` files the second time as
  `... shorter`, cut to its first two thirds (rows `db.x73.{bx,tbn,tbx,rtbn}.rep.*`: a repeated Seq-id that a database sequence
  has too). `kbx73/skv_n.*` and `skv_p.*` (`>gi|91|gb|AAQ00001| subject_title` with the letters of `lcl|kco1` of `kb12c/kcn`,
  `kcp`): `makeblastdb -in skv_n.fa -dbtype nucl -parse_seqids -out skv_n -title skv_n`, `makeblastdb -in skv_p.fa -dbtype prot
  -parse_seqids -out skv_p -title skv_p` (official 2.17.0, 2026-12-26). `kbx73/skv_nq.fna` (blastx, tblastx) and `skv_pq.faa`
  (tblastn): `gb|AAQ00001.2| skipped` (5 letters), `gb|AAQ00001.1| one` (the third record's letters reversed), `lcl|qh hits` (rows
  `db.x73.{bx,tn,tx}.disp.skip2.f0`). PR #2070, review rv2070r LOW-3.
- `kbx73/thr_nqy.fna` (blastx) and `kbx73/thr_qy.faa` (tblastn): `lcl|qb query B`, then `gnl|PIG|x001 other query` with the same
  letters, the nucleotides (protein) of the `t5/ppig1` (`t5/npig1`) record `gnl|PIG|x001`, whose lookup by that id throws (`t5/`
  above): rows `db.x73.{bx,tbn}.thr.f<0-4>.reject` (line RG-KB fx70thr, 2026-12-23; copies of line DBID's `R/ad124/inv/thr/d/nqy.fna`
  and `qy.faa`, the inputs of probe `K/kb/m78/pr70thr`).
  `kbx73/thr_qy_rev.faa` (tblastn): the same two records in the other order (`gnl|PIG|x001 other query`, then `lcl|qb query B`),
  rows `db.x73.tbn.thr_rev.b1.f<0-4>.reject` (with `thr_qy.faa`'s rows `db.x73.tbn.thr.b1.*`: `BATCH_SIZE=1`, line DBID review S4,
  2026-12-24).

## `psiblast_held_reads/`: an id that two sequences hold, read by psiblast's PSSM in the archive's own run

Rows `HELD_ID` and `HELD_PRF` of `ROUNDS` in `tests/psiblast_archive_join.rs` (`held_*_18_11`: outfmt
0 or 1, then 18 and 11). Each folder holds a database list `aH2` (`aH2.pal`) of databases made by
`makeblastdb -dbtype prot -parse_seqids -taxid_map vN.map` of NCBI BLAST+ 2.17.0 from `vN.fa`, and its
queries `d5_qS.faa`. `sp/` (`v0 v1`, `-blastdb_version 4`): database sequences 4 and 16 both hold
`sp|P00000|NM0_X`; one query, `-num_iterations 2 -evalue 1 -inclusion_ethresh 0.1 -max_target_seqs 1`
with `PRE_FETCH_SEQS_LIMIT=1000`. `prf/` (`v0 v1 v2`, version 5): sequences 12 and 26 both hold
`prf||NM1_X`; three queries, `-num_iterations 0 -evalue 1 -inclusion_ethresh 1e-5`. The archive
shares the search of the organism report, stops at round 1's boundary and runs alone again: that
run is the archive's call alone, without the call's other formats, whose PSSM reads then walk the
subjects in their order and take the holder's letters as a call of `-outfmt 11` alone does (with the
pairwise report's format in that run, they were refused). Each format of the call is that of a call
of it alone, which NCBI BLAST+ 2.17.0 writes too, but for the version lines.

## `psiblast_line_apart/`: an id that the first format's prefetch and the archive's own run read as two sequences

Rows `APART`, `APART_IT3`, `APART_POSTS` and `FOUND_QUERY` of `ROUNDS` in `tests/psiblast_archive_join.rs`. Letters made for
these rows; databases made in this folder by NCBI BLAST+ 2.17.0 (2026-12-27):

    for d in v0 v1 w0 w1 x0 x1; do makeblastdb -in $d.fa -dbtype prot -parse_seqids -blastdb_version 4 -out $d; done
    makeblastdb -in ../x7d/kcm.fa -dbtype prot -parse_seqids -blastdb_version 4 -out kcm
    for d in r0 r1 r2; do makeblastdb -in $d.fa -dbtype prot -parse_seqids -blastdb_version 4 -title r -out $d; done

- `w0 w1` with `w_q.faa` (three queries), `v0 v1` with `v_q.faa` (two, the byte 0xE9 in the second one's title): the first
  sequence of the second database (`gb|TTT00001.1|`) holds `gb|SSS00001.1|` too, the id of the first sequence of the
  first. With `-inclusion_ethresh 1e-60` query 1 reports it without including it, so the first format's prefetch loads it
  and no PSSM reads it; the next PSSM of query 2 reads `gb|SSS00001.1|`, as the prefetched sequence there and as its own in
  a run of `-outfmt 11`, which prefetches nothing.
- `x0 x1` with `x_q.faa` (three queries): nine sequences, six of them with a second id that is another's; three rounds.
- `kcm`: `../x7d/kcm.fa` as a database, for the query `../x7d/qs1.faa` found by `-parse_deflines`.
- `r0 r1 r2` with `r_q.faa` (`api/local_blast_tests/archive_after_refused.rs`): `prf||NM1_X` is in two of the databases. With
  `-num_iterations 3 -inclusion_ethresh 1e-30 -save_pssm_after_last_round` outfmt 18 alone is refused at the PSSM after round 2
  ("past the last row"), and outfmt 11 alone writes.

## `psiblast_part_lines/`: ids that match and are neighbours in one part of a round's table

Rows `db.partline.*` of `../db_search_manifest/psiblast.partline.tsv`. Letters made for these rows (random, line WQA,
2026-12-28); databases made in this folder by NCBI BLAST+ 2.17.0:

    for d in a0 a1 b0 b1 c0 c1; do makeblastdb -in $d.fa -dbtype prot -parse_seqids -title $d -out $d; done

- `a0 a1` with `a_q.faa` (three queries) and `b0 b1` with `b_q.faa`: both databases hold `gb|AAA00001|`, with other
  letters. In the last round sequences found for the first time (`gb|BBB...|`) stand between the two in the report, so
  they are two hits, and neighbours among the sequences found again: NCBI writes one line for them there.
- `c0 c1` with `c_q.faa`: `gb|AAA00001.1|` (found again) and `gb|AAA00001.2|` (new) are one hit and a line in each part.

## `x72h/`: a self-search of more than one query batch (line RG-XT item X7-2h-V3)

Inputs of the rows `db.x72h.*` of `../db_search_manifest/<program>.x72h.tsv` and of the library test
`a_self_search_writes_each_format_where_a_later_batchs_query_is_the_sequences_own_record`
(`src/api/local_blast_tests/database_refusal.rs`); NCBI BLAST+ 2.17.0, 2026-12-18. Letters made for this item.

- `self_p.faa`: `v3p1 first query` (160 letters), `v3p2 unrelated` (140), `v3p3 homolog of the first` (v3p1's letters
  with 19 changed); `self_p_title.faa`: the same records, v3p3 titled `homolog with another title`.
- `self_n.fna`: `v3n1 first query` (360 nt), `v3n2 unrelated` (300), `v3n3 homolog of the first` (v3n1's with 21
  changed).
- `self_p.p*`, `self_n.n*`: `makeblastdb -in self_p.faa -dbtype prot -parse_seqids -out self_p -title self_p` and
  `makeblastdb -in self_n.fna -dbtype nucl -parse_seqids -out self_n -title self_n` (version 5).

With `-parse_deflines` and `BATCH_SIZE=1` (each query a batch; psiblast's batch is one query anyway) the first
query finds the third as a database sequence whose Seq-align id is that later batch's query: NCBI's outfmt 5 keeps
the run's scope, writes the first batch's report with the sequence itself and searches the third query as the
database sequence, so where the two are one record (the same ids, title and letters: LOSAT's own rule for `-db`,
Owner-delegated, docs/decisions/OWNER_DECISIONS.d/2105.md; the criterion of Owner decision 15, superseded for
`-subject` by X7-6, Q-X76-15=A) its XML is the query file's own run.
`self_p_title.faa` against `self_p` gives NCBI's XML with the database's title for v3p3's report (9,763 bytes, the
bytes of `self_p.faa`'s run; one batch, without `BATCH_SIZE`, shows the query's own title, 9,781 bytes): LOSAT
refuses it (row `db.x72h.bp.title.f5.reject`).

## `x72g/`: two queries of one Seq-id in one batch (line RG-XT item X7-2g-R3)

Inputs of the rows `db.x72g.*` of `../db_search_manifest/<program>.x72g.tsv` (blastp, psiblast, deltablast, blastn,
tblastx; NCBI BLAST+ 2.17.0, 2026-12-22, with `-parse_deflines -evalue 1e-10`, against `../kb12c/kcp` and `kcn`, or
`-subject ../x76/kcp.fa` and `kcn.fa`, the same 20 records; deltablast with `-rpsdb ../delta/deltatest`). Each file
holds two records of one Seq-id (or of two ids that one database sequence matches weakly), the letters of the `../kb12c`
queries named below; of two records of one id the first is the longer, so that the second, a repeat of the first, is
read within its letters (`query_batch::RepeatQuery`). NCBI's scope finds a database or `-subject` sequence of that id as
the first added query that holds the id's handle (`x_FindBestTSE`, `x_IsBetter`), else as the first query of the better
handle that the id matches weakly (`IsBetter`), and every report shows that query's title, length and letters for it.

- `qpp_own_ab.faa`, `qnn_own_ab.fna`: `lcl|kco1 q sev first` (`qpp_own_lcl_2`, `qnn_own_lcl_2`), then `lcl|kco1 q sev
  second` (`_1`): the sequence `lcl|kco1` shows as the first.
  With `-subject_loc 10-180 -num_iterations 2 -evalue 1` round 1's PSSM reads the first query's letters from the interval's
  start on (row `db.x72g.ps.own_ab.sub.loc.it2.f6`; `db.x72g.{ps,dl}.own_1.sub.loc.it2.f6` with the one query of
  `../x76/qpp_own_lcl_1.faa`).
- `qpp_ref_ab.faa`, `qnn_ref_ab.fna`: `ref|NP_912002.1|` and `ref|NM_912002.1|` twice (`qpp_own_ref_2` then `_1`,
  `qnn_own_ref_2` then `_1`): an accession's key holds other handles too, told apart by the queries' handles.
- `qpp_wpir_ab.faa`: `pir||KCPIR7` twice (`qpp_weak_pir_2` then `_1`), which `pir|KCPIR7|` matches weakly.
- `qpp_wver_12.faa`, `qnn_wver_12.fna`: `gb|KCW91004.1|` then `gb|KCW91004.2|` (`q*_weak_unver_1` then `_2`);
  `qpp_wver_21.faa` the two ids the other way: `gb|KCW91004|` matches both weakly and shows as the query of the later
  version. In psiblast's BLAST XML, one query a batch, NCBI shows `gb|KCW91004.1|` for both, the first query's lookup,
  which its scope keeps for the run (row `db.x72g.ps.wver_12.f5`; written since line RG-KB item b5-2, #2011).
- `qpp_wver_12b.faa`: `gb|KCW91004.1|` (the first record of `qpp_wver_12.faa`) then `gb|KCW91004.2|` with the first 200
  letters of its second record, which report `kcb3` only (rows `db.x72g.ps.wver_12b.*`, `db.x72g.dl.wver_12b.*`): one
  query a batch (psiblast; deltablast with `BATCH_SIZE=100`), the first query's report shows `gb|KCW91004.1|`, the one
  query of NCBI's scope when that report looks the id up; deltablast's one batch shows `gb|KCW91004.2|`. With
  `-num_iterations 2`, one query a batch in deltablast too, both rounds show `gb|KCW91004.1|` (rows
  `db.x72g.ps.wver_12b.it2.f5`, LOSAT's refusal until the merge of #2022, whose rounds that make a PSSM write these
  finds, and `db.x72g.dl.wver_12b.it2.f5`); deltablast's `-num_iterations 0` keeps the one batch, and each round of the
  first query shows `gb|KCW91004.2|`, whose letters round 1's PSSM reads (row `db.x72g.dl.wver_12b.it0.f5`).
- `qpp_skip_12.faa`, `qnn_skip_own.fna`, `qnn_skip_21.fna`, `qpp_own_skip.faa` (merge with #2186, 2026-12-29): two queries with
  the letters of `qpp_wver_12.faa` or `qnn_wver_12.fna`, cut to 60 to 66 residues where `-query_loc` is to skip them, then
  `lcl|reporter` with the letters of the record `gb|KCW91004|` of `../x76/kc{p,n}.fa`. That record's own ID finds
  `gb|KCW91004.1|` skipped and `gb|KCW91004.2|`; `gb|KCW91004|` twice, both skipped; `gb|KCW91004.2|` skipped and
  `gb|KCW91004.1|`; `gb|KCW91004|` and the same ID skipped: NCBI shows it as the first added of the ID itself, else as the better
  version, a skipped query too (rows `db.x72g.{bp.skip_12,bn.skip_own,tx.skip_21,ps.own_skip}.sub.f6t`).
- `qpp_wname_ab.faa`: `gb||KCNAMEE` twice (`qpp_weak_name_2` then `_1`), which `gb|KCW91005.1|KCNAMEE` matches weakly.
- `qpp_disp_ab.faa`, `qnn_disp_ab.fna`: `lcl|kcd8` twice (`../x76/qpp_disp_2` then `_1`, `../kb12c/qnn_disp_2` then
  `_1`), the display id of `gi|91008|lcl|kcd8`: its description line (outfmt 0) writes the first query's title.
- `qpp_own_later.faa`, `qnn_own_later.fna` (line RG-XT item x72h-earlier-batch-own-record, 2026-12-24): `gb|KCW91004.1| q
  weak_unver pos1` (`../kb12c/qpp_weak_unver_1`, `qnn_weak_unver_1`), then the database sequence `gb|KCW91004|`'s own record
  (`kc12c weak_unver subject`, its 120 letters of `kcp`, 360 of `kcn`, `blastdbcmd -entry 'gb|KCW91004|'`). In one batch
  NCBI shows the own record for the sequence in both reports (row `db.x72g.bp.own_later.f5`); one query a batch (psiblast,
  or `BATCH_SIZE=1`) the first query's report shows `gb|KCW91004.1|`, the one query of NCBI's scope then, which keeps that
  lookup for the run and shows and searches the second query as `gb|KCW91004.1|`: LOSAT refuses it in outfmt 5 (rows
  `db.x72g.{bp,tx,bn,dl}.own_later.b1.f5.reject`, `db.x72g.ps.own_later.f5.reject`; psiblast and deltablast with
  `-num_iterations 2` too, where NCBI shows `gb|KCW91004.1|` in both rounds, `db.x72g.{ps,dl}.own_later.it2.f5.reject`).
  `qnn_wver_12.fna` with `BATCH_SIZE=1`
  shows `gb|KCW91004.1|` in both reports of outfmt 5 in tblastx and blastn too (rows `db.x72g.{tx,bn}.wver_12.b1.*`).
- `qnn_other_later.fna`, `qnn_other_first.fna` (line RG-XT item X7-2g-R3, 2026-12-28; `-subject ../x76/kcn.fa`): `lcl|kco1` twice (the
  first 300 and 240 letters of the record `lcl|kco1`) and two queries of one accession version under two handles, `gb|AAQ00009.1|`
  (random letters) and `gb|AAQ00009.1|NAMEC` (letters of `lcl|kcb9`, or random ones), after or before them, in two query batches:
  LOSAT refuses the second batch (rows `db.x72g.{bn,tx}.other_later.sub.b2.f6.reject`, `db.x72g.bn.other_first.sub.b3.f6.reject`).
- `qnn_warn_own.fna`, `qpp_warn_own.faa`, `qpp_warn_same.faa` (the same day): `gi|91077|gb|KCW91077.1|`, then `gb|KCW91077.1|`, longer or of
  the same length, letters of `lcl|kcb0`: the second query's messages name it `KCW91077` (rows `db.x72g.*.warn_own.sub.*`).
- `sn_dust_ver.fna`, `qnn_dust_ver.fna` (review RVI, 2026-12-30; random letters, seed 722258): the record `gb|AF123456|`, which no query
  reports, and the queries `gb|AF123456.1|`, with 30 `A` and 24 `AC` that DUST masks, and `gb|AF123456.2|`: NCBI's archive writes the
  record as the masked query (row `db.x72g.bn.dust_ver.sub.f11.reject`), with `-dust no` as the better version (`.nodust.f11`).
- `sp_read_after.faa`, `sp_after_read.faa`, `qpp_read_after.faa` (the same day): the record `gnl|DB|g2`, which two queries have and none
  reports, before or after `gb|KCW91005.1|`, by whose type NCBI writes the query `emb|KCW91002.1|` in the archive.
- `sp_bx_later.faa`, `qnp_bx_later.fna` (the same day): `gb|KCW91004|` and five queries of blastx (`BATCH_SIZE=450`): a first
  batch without the id, two queries of the record's own id, then `gb|ZZZ10010.1|KCNA` and `gb|ZZZ10010.1|`, a batch each; no query hits.
## `qlo/`: located queries whose own or weak ids a reported sequence has (line RG-XT item qloc-ownid)

Queries for the rows `db.qlo.*` (`../db_search_manifest/<program>.qlo.tsv`), with `-parse_deflines` and `-query_loc`,
against `../kb12c/kcp`, `../kb12c/kcn` and the `-subject` records `../x76/kcp.fa`, `../x76/kcn.fa` (whose `lcl|kco1`
holds the first 120 letters of the query `lcl|kco1` of `../x76/qpp_own_lcl_1.faa`, its 360 bases in the nucleotide
files). NCBI BLAST+ 2.17.0's scope holds each query's whole record and searches the interval of its location, so a
reported sequence found as a query by its own or weak id shows that query's whole title, length and letters.
- `qpp_skipown.faa`, `qnn_skipown.fna`: `>lcl|kco1 short own` (5 letters, which the range `11-150` or `31-450`
  skips) then `>lcl|kcz2 long rec` (the letters of `../x76/qpp_own_lcl_1.faa`, `../x76/qnn_own_lcl_1.fna`): the
  sequence `lcl|kco1` that `lcl|kcz2` reports is found as the skipped record, whose 5 letters NCBI shows, a gap past
  them.
- `qpp_other.faa`, `qnn_other.fna`: `>lcl|kcz2 long rec` (as above) then `>lcl|kco1 q own_lcl pos2` (the record of
  `../kb12c/qpp_own_lcl_2.faa`, `../x76/qnn_own_lcl_2.fna`): the sequence `lcl|kco1` that `lcl|kcz2` reports is found
  as the second, searched query, whole.
- `qpp_b2.faa`, `qnn_b2.fna`: `>lcl|kcz2 long rec` then `>lcl|kco1 q own_lcl pos1`, both of the letters of
  `../x76/qpp_own_lcl_1.faa`, `../x76/qnn_own_lcl_1.fna`, two query batches with `BATCH_SIZE=100` (`400` for BLASTN):
  the first batch's scope does not hold `lcl|kco1`, the second's does.
- `qpp_b2skip.faa`, `qnn_b2skip.fna`: `>lcl|qz9 unrelated` (160 random letters, 480 random bases, which find nothing),
  `>lcl|kco1 short own` (5 letters, which the range `11-150` or `31-450` skips) and `>lcl|kcz2 long rec` (as in
  `qpp_skipown.faa`, `qnn_skipown.fna`). With `BATCH_SIZE=100` (`400` for BLASTN and TBLASTX; psiblast's batches are of
  one query each) the first batch holds `lcl|qz9`, the second `lcl|kco1` and `lcl|kcz2`. In outfmt 5, whose scope NCBI
  keeps for the run, the sequence `lcl|kco1` that `lcl|kcz2` reports is found as the skipped record (`Hit_len` 5;
  rows `db.qlo.{bp,bn,tx,ps,dl}.b2skip.f5`, review RVQLM3 NEW-A of #2186).
- `qpp_b1skip.faa`, `qnn_b1skip.fna`: the same records, `lcl|kco1` first: the first batch holds it and `lcl|qz9`, the
  second `lcl|kcz2`, whose find of `lcl|kco1` outfmt 5's scope of the run holds from the first batch (rows
  `db.qlo.{bp,bn,tx,ps,dl}.b1skip.f5`; NCBI's bytes equal those of `b2skip`).
- The rows `db.qlo.ps.it2.*` take `../x76/qpp_own_lcl_1.faa` with `-num_iterations 2`: the second round (a PSSM search)
  finds the located query `lcl|kco1` too, whose whole record NCBI shows (review RVQLM F1/F3 of #2186).
- `qnp_skipweak.faa` (TBLASTN): `>pir||KCPIR7 short weak` (5 letters, which `-query_loc 11-150` skips) then
  `>lcl|kcz2 long rec` (the letters of `../x76/qnp_weak_pir_1.faa`): the sequence `pir|KCPIR7|` that `lcl|kcz2`
  reports is found weakly as the skipped record.
- `skiphit.fna` (BLASTX, the probe of fact-check FC6C-5 of #2096): `>lcl|qa first kept` (360 random bases, then bases
  1-120 of `../x76/qpn_weak_pir_1.fna`) and `>pir||KCPIR7 q weak_pir skipped` (360 bases), with `-query_loc 362-480`,
  which skips the second: the subject record `pir|KCPIR7|` that `lcl|qa` reports is found weakly as the skipped record
  (rows `db.qlo.bx.{skiphit,sub.skiphit}.*`). With `-query_loc 361-480` (rows `db.qlo.bx.{emptyhit,sub.emptyhit}.*`) NCBI
  does not skip it: the range starts one past its last letter, and it is searched as a query of no letters.
- `sp_sevd.fa`, `sn_sevd.fa` (`-subject`): `>gi|91011|gb|KCW91004| subject own title` (160 random letters) and
  `>gi|91011|gb|AAQ00004| subject own title` (480 random bases). `qpp_sevd_<order>.faa`, `qnn_sevd_<order>.fna`: queries
  that match its display id `gb|KCW91004|` (`gb|AAQ00004|`), in the order of the name: `s` a `short` record of 50 other
  letters, which `-query_loc 60-130` (`60-400`) skips, `l` a `long` one of the subject's letters, `1` and `2` the version
  of its ID; `rep` is `>lcl|rep reports`, of the subject's letters. NCBI's description line writes the title of version 2
  where both are there (rows `db.qlo.{bp,bn}.sub.sevd.*`).
  `s1repl2`, `l2s3rep`, `reps1l2` and `repl0` (`l0`: the ID itself, without a version) are runs of several query batches,
  psiblast's of one query each, the others' with `BATCH_SIZE=100` (`400` for BLASTN), a batch ending at a searched
  query: NCBI's scope of a `-subject` search is the run's, so every description line writes what the first of them
  that looked the display ID up found among the records read by then: version 1 of `s1repl2`, version 2 of `l2s3rep`, the
  record's own title for `reps1l2`; of `repl0`, whose `l0` NCBI then searches and shows as the record, LOSAT refuses
  the run (rows `db.qlo.{bp,bn}.sub.sevd.repl0.f0.reject`,
  `db.qlo.bn.sub.sam.repl0.f17.reject`).
  Two files hold a query that repeats the record: `qpp_sevd_l1own.faa` (`l1`, then the record of `sp_sevd.fa`
  itself: in one batch the repeat is found; in psiblast's batches of one query the display ID finds `l1` first, whose
  title every report writes, row `db.qlo.ps.sub.sevd.l1own.f0`) and `qpp_sevd_repown.faa` (`rep`, `l1`, the record; psiblast's batches of one
  query: the first report looks the ID up before both, so the record's own title stays).
- `qnn_dust_m1p2.fna`, `qnn_dust_m2p1.fna`, `qnn_dust_same.fna`: `gb|AAQ00004.<v>| masked` (300 random bases, bases
  201-240 `AT` repeated, which DUST masks), `gb|AAQ00004.<v>| plain` (100 random bases, 300 in `same`), in versions 1
  then 2 (`m1p2`, `same`) or 2 then 1 (`m2p1`), then `>lcl|rep reports` (bases 61-150 of `sn_sevd.fa`). NCBI's `blastn`
  binds the display ID `gb|AAQ00004|` to the masked query at the batch's set-up, whatever its version (rows
  `db.qlo.bn.sub.dust.*`). `qnn_dust_two.fna`: versions 1 (200 bases) and 2 (220), both masked,
  then `rep`: NCBI's archive holds its warning (1202.17) for the second (row `db.qlo.bn.sub.dust.two.f11.reject`).
  `qnn_dust_twoacc.fna` against `sn_twosubj.fa` (the record of `sn_sevd.fa` and `>gi|91012|emb|CAA11111| other subject`,
  its first 470 bases with three changed): `>gb|AAQ00004.1|emb|CAA11111.1| masked` and `>gb|AAQ00004.2| plain`, 300 bases
  each, then `rep` (row `db.qlo.bn.sub.dust.twoacc.f17sr`: one `@SQ` line for both records). `qnn_dust_srlen.fna`: the
  two versions of `same`, 480 bases each as the record, then `rep` (row `db.qlo.bn.sub.dust.srlen.f17sr`).
  `qnn_dust_gi.fna`: `gi|5|gb|AAQ00004.1| masked` (200 bases), the same letters as `gb|AAQ00004.1| masked again`, then
  `rep`, in query batches of one: no warning in the archive (row `db.qlo.bn.sub.dust.gi.f11`).
- `sp_sevd_one.fa`: `>gb|KCW91004| subject own title`, the letters of `sp_sevd.fa`, a record with one ID.
  `qpp_sevd_onerep.faa`: `gb|KCW91004.1| other` (120 other letters), the record itself, `rep` (rows
  `db.qlo.{bp,ps}.sub.sevd.onerep.f0`: every report shows the record's own title).
- `qnn_twotrees.fna`, `qpp_twotrees.faa`: `>ref|AAQ00004.1| ref` and `>gb|AAQ00004.1| gb` (`KCW91004`; random letters, the
  second record the shorter), then `rep`: two sequences of one accession and version for NCBI, which LOSAT reads as one and
  a repeat of it; it refuses the reports that show the second (rows `db.qlo.{bn,bp}.sub.trees.f0.reject`).
- `qnn_twonames.fna`, `qpp_twonames.faa`: `>gb|AAQ00004.1|NMX first` and `>gb|AAQ00004.1| second` (`KCW91004`; random
  letters, the second record the shorter), then `rep`: as `qnn_twotrees.fna`, but NCBI shows the first for the display ID, and
  LOSAT would show the second query's own report as the first's (rows `db.qlo.{bn,bp,ps}.sub.names.f0.reject`; a table looks
  no display ID up, row `db.qlo.bn.sub.names.f6`). `qnn_twonames_late.fna`: `rep`, `gb|AAQ00004.1| first`, then
  `gb|AAQ00004.1|NMX second` with bases 101-300 of the record, in query batches of one: no report after the first batch
  shows the record, and the second query's own hit is lost in the first's letters (rows
  `db.qlo.bn.sub.names.late.{f0,f6}.reject`).
- `sn_name.fa`, `sp_name.fa`: the letters of `sn_sevd.fa` and `sp_sevd.fa` as `>gi|5|gb||NMX subj named`, a record whose
  display ID is a name. `qnn_twonames_rev.fna`, `qpp_twonames_rev.faa`: `rep`, `gb|AAQ00004.1|NMX first` (`KCW91004`;
  random letters), then `gb|AAQ00004.1| second` with bases 101-300 (residues 21-80) of the record, in query batches of one:
  the display ID finds the first of the two alone, and the second's own hit is lost in the first's letters (rows
  `db.qlo.{bn,bp}.sub.names.byname.f6.reject`).
- `sp_lcname.fa`: the letters of `sp_sevd_one.fa` as `>gi|603|gb|KCW91004.1|nmx subj named` and `>lcl|kco subj found`.
  `qpp_lcname.faa`: its residues 11-150 as `>lcl|kco found`, `>gb|KCW91004.1|NMX upper` and `>gb|KCW91004.1|nmx lower`;
  `qpp_lcname_rev.faa`: the last two in the other order. NCBI writes the name in the letters that its process read first
  (rows `db.qlo.bp.sub.lcname.loc.f6.reject` and, where the reports show the repeat by the first one's name,
  `db.qlo.bp.sub.lcname.rev.loc.f6`).
- `sp_twotypes.fa`: the letters of `sp_sevd_one.fa` as `>gb||KCNN subj one` and 160 random ones as `>lcl|x subj two`.
  `qpp_twotypes.faa`: residues 6-155 of the first as `>emb||KCNN first` and of the second as `>gb||KCNN second` (rows
  `db.qlo.bp.sub.twotypes.{loc.f5,f15}`).
- `sp_looked.fa`: the letters of `sp_sevd_one.fa` as `>gb|KCW91004.1| subj looked up` and `>lcl|w1 subj first`, and 160 random
  ones as `>lcl|z subj other`. `qpp_looked.faa`: the first record's letters as `>lcl|a reports`, then twice the last one's as
  `>gb|KCW91004.1| later` (row `db.qlo.ps.sub.lookedup.f6.reject`).
- `sp_twovers.fa`: the letters of `sp_sevd_one.fa` as `>gb|KCW91004| subj without a version`, and those of `lcl|z` of
  `sp_looked.fa` as `>gb|KCW91004.1| subj with one`; `sp_twovers.{phr,pin,pjs,pog,psd,psi,psq}`: its database, made with NCBI
  BLAST+ 2.17.0 (`makeblastdb -dbtype prot -parse_seqids -blastdb_version 4`). `qpp_twovers.faa`: the first record's letters
  as `>lcl|rep reports`, then its residues 11-150 as `>gb|KCW91004.1| found` (row `db.qlo.ps.twovers.loc.f16.reject`).
- `qnn_threenames.fna`: `rep`, then `gb|AAQ00004.1| first` and `gb|AAQ00004.2| other` in one query batch (`BATCH_SIZE=240`),
  then `gb|AAQ00004.1|NMX second` (random letters): no batch finds the record as one query, so the table is written (row
  `db.qlo.bn.sub.names.three.f6`). `qnn_twonames_itself.fna`: `rep`, `gb|AAQ00004.1| first`, `gb|AAQ00004.1|NMX second`
  (random letters), then the record of `sn_sevd.fa` itself, in query batches of one: `tblastx` reads the last before the
  search, but the read of its batch comes after the find of the first, which stops the run beside the second (row `db.qlo.tx.sub.names.itself.f6.reject`). `qpn_threereps.fna`: `rep` (bases that translate to residues 1-80 of `sp_sevd.fa`), then
  one record `gb|KCW91004.1| again` three times, two in the second query batch and one in the third: one sequence to NCBI
  (rows `db.qlo.bx.sub.threereps.{f5,f6}`). `qpn_emptyrep.fna`: the 16 bases of `tests/fasta/outfmt0/x2g_s1u_q.fna` as
  `gi|5|gb|KCW91004.1| a` and again as `gb|KCW91004.1| b`, whose row of an HSP of length 0 names the second by its own
  id (row `db.qlo.bx.sub.emptyrep.f6`).
- `sn_sevd.{nhr,nin,nnd,nni,nog,nsd,nsi,nsq}`: the database of `sn_sevd.fa` (rows `db.qlo.bn.sam.*`), made with NCBI BLAST+
  2.17.0:

      makeblastdb -in tests/db_search/qlo/sn_sevd.fa -dbtype nucl -parse_seqids -blastdb_version 4 \
          -title sn_sevd.fa -out tests/db_search/qlo/sn_sevd
      rm tests/db_search/qlo/sn_sevd.njs

  SAM (`-outfmt 17`) names the sequence `gb|AAQ00004|` and looks its Bioseq up again by that ID, at each record: where a
  query of the scope matches it, NCBI writes that query's length (the clips, `@SQ LN:`) and, with `SQ`, its letters
  (rows `db.qlo.bn.sam.*`, `db.qlo.bn.sub.sam.*`: 50 for `s`, an empty SEQ past its end).
- The rows `db.qlo.{ps,dl}.sub.sevd.s1rep.it2.nd0.f0` and `db.qlo.ps.sub.disp.first.it2.nd0.f0` take
  `-num_descriptions 0`: the table of round 2 still has the line of the first Seq-align (NCBI's `x_SplitSeqAlign` counts
  after it takes one). psiblast's round 2 of the first finds nothing; the last searches `sp_kcd8first.fa` (the record
  `gi|91008|lcl|kcd8` of `../x76/kcp.fa`, then two shorter copies, `lcl|low1` and `lcl|low2`), so that the record whose
  display ID finds the query leads the table.
- `qnn_sam_vers.fna`: `gb|AAQ00004.1|` (200 random bases), `gb|AAQ00004.2|` (400) and `>lcl|rep reports minus` (bases
  61-150 of `sn_sevd.fa`, reverse complement): SAM's length and letters are version 2's (rows `db.qlo.bn.sam.vers.f17sq`,
  `db.qlo.bn.sub.sam.vers.*`).
- `qnn_txss.fna`: `>lcl|rep reporter` and `>gb|AAQ00004.1| shorter` (the first 300 and 330 bases of `sn_sevd.fa`);
  `txss.ss`: the strategy that NCBI BLAST+ 2.17.0's `tblastx -db tests/db_search/qlo/sn_sevd -query
  tests/db_search/qlo/qnn_txss.fna -evalue 1e-10 -max_hsps 1 -strand plus -parse_deflines` exported (run from `LOSAT/`), which
  `blastn -import_search_strategy` runs (rows `db.qlo.bn.txss.*`, of which `sub.f17sq` with `-subject`: SAM's length and
  letters are the second query's).
- `rq_skipgnl.fna` (RPSTBLASTN): `>gnl|CDD|101 short own` (5 letters, which `-query_loc 10-540` skips) then `>lcl|rq long
  reporter` (the letters of `../kb12c/rq_gnl.fna`): the profile `gnl|CDD|101` is found as the skipped record (rows
  `db.qlo.rn.skipown.*`).
- The rows `db.qlo.{bx,tn}.weak.{f0,f1}`, `db.qlo.bx.{skiphit,emptyhit}.*`, `db.qlo.tn.skipweak.*`, `db.qlo.tx.{own,skipown}.{f0,f1}`,
  `db.qlo.tx.b2skip.f0`, `db.qlo.{bx,tn,tx}.rep.f1` and `db.qlo.rn.own.*` (BLASTX, TBLASTN, TBLASTX and RPSTBLASTN, `-db`,
  `-query_loc`, `-outfmt` 0 to 4) take the files of the rows beside them, `../x76`, `../kbx73/rep_{bx,tbn,tbx}_s.*` and
  `../kb12c/rq_gnl.fna`.
- `sn_pirown.fa` (`>gi|5|pir|KCPIR7| own`, 480 random bases), `qnn_pirown.fna`: that record, then `pir||KCPIR7` (100 random
  bases) and `>lcl|rep reports` (bases 61-300 of the record), in two batches of `BATCH_SIZE=480` (row
  `db.qlo.bn.sub.sam.pirown.f17sq`): the record's own letters in both.
- `sn_repskip.fa` (`>gb|KCW91004|`, 480 random bases), `qnn_repskip.fna`: `gb|KCW91004.1|` (480 other bases), a query that
  reports the record, the record itself and an unrelated query; `-query_loc 490-960` with `BATCH_SIZE=400` skips the first
  and the third (row `db.qlo.tx.sub.repskip.f6`).
- `qpp_dispskip.faa` (psiblast): `>lcl|kcd8 short disp` (5 letters, which `-query_loc 11-320` skips) then `>lcl|kcz2 long
  rec` (the letters of `../x76/qpp_disp_2.faa`), against `../x76/kcp.fa`: the record `gi|91008|lcl|kcd8` that both rounds
  report shows the skipped query's title (rows `db.qlo.ps.sub.dispskip.*`; `db.qlo.ps.sub.disp.it2.f0` takes
  `../x76/qpp_disp_2.faa`, the searched query `lcl|kcd8`; the `-db` rows `db.qlo.{ps,dl}.disp.it2.f0` search
  `../kb12c/kcp`).
- `qnn_ownrep.fna`, `qpn_ownrep.fna`: `>lcl|qa reports` (the letters of `../x76/qnn_own_lcl_1.fna`, `qpn_own_lcl_1.fna`),
  then `>lcl|kco1 other one` and `>lcl|kco1 other two` (210 random bases, the same), a batch of their own with
  `BATCH_SIZE=400`: the first batch reports the record `lcl|kco1` of `../x76/kcn.fa` (`kcp.fa`), so NCBI searches that
  record in the place of both later queries (BLASTX ends with exit status 3); LOSAT refuses the run (rows
  `db.qlo.{bn,tx,bx}.sub.ownrep.f6.reject`), but in `-outfmt` 8, 9 and 12, which look no ID up: NCBI searches
  the two queries themselves there (rows `db.qlo.bn.sub.ownrep.f8`, `db.qlo.bx.sub.ownrep.f12`).
- Two queries of one accession and version in two handles, `gb|KCW91010.1|KCNA first` and `gb|KCW91010.1| second`, two
  sequences to NCBI and one with a repeat of it to LOSAT (2026-12-28). Of the letters of the sequence `gb|KCW91010.1|` of
  `../x76/kcp.fa` (`kcn.fa`): `qpp_apart.faa`, `qnn_apart.fna`, the second a part of the first; with `BATCH_SIZE=1` outfmt 5
  shows the first in both reports (rows `db.qlo.{bp,dl,tx}.apart.b1.f5`, `db.qlo.ps.apart.f5`). `qnn_apart_same.fna`: the
  same letters twice, which SAM does not tell apart. `qnn_apart_dust.fna`: the first with 60 bases of `AT`, which DUST
  masks, so that it takes the ids of both; `qnn_apart_dust_names.fna`: so with the names `KCNB` and `KCNA`;
  `qnn_apart_dust_disp.fna`: so for the display ID of `sn_sevd.fa` (`gb|AAQ00004.1|NMX`, then `gb|AAQ00004.1|`), as a
  `-subject` record and as a database sequence (rows `db.qlo.bn.sub.apart.dust.f17sq`, `db.qlo.bn.apart.dust.disp.{f0,f17sq}`).
  `qnn_dust_disp_{three,rep,among}.fna`: the pair with a third query of `gb|AAQ00004.1|`, with the first twice, and between two
  queries `gb|KCW91010.1|` of 200 bases (rows `db.qlo.bn.apart.dust.disp.{three.f3,rep.f4,among.f0}`).
  `qnn_apart_within.fna`: bases 1-360 and 1-240, of which the default table shows neither names nor lengths (row
  `db.qlo.bn.apart.within.f6`); `qpp_apart_within.faa`: all residues and 1-80, whose `qcovhsp` is of the length searched
  (row `db.qlo.bp.apart.within.qcovhsp.f6`). Of `qnn_apart.fna` and `qpp_apart.faa` a table of GIs or of `sallacc` shows
  nothing that the two have unlike (rows `db.qlo.{bn,bp}.apart.{gis,sallacc}.f6`). `qpp_apart_other.faa`: `KCNB first` (residues
  from 51), `rep reports` (all) and `KCNC second` (all but the last 50), which LOSAT searches in the first's letters: a table of
  accessions has one row for each query (row `db.qlo.bp.apart.other.f6`).
  `qpp_apart_after.faa`, `qnn_apart_after.fna`: `lcl|kco1 own`, found for the sequence `lcl|kco1`, then the two with the
  letters of `lcl|kcb5`: NCBI's third section is the second query's, LOSAT refuses the run (rows
  `db.qlo.{bp,tx}.apart.loc.f6.reject`, `db.qlo.bn.sub.apart.after.f6.reject`, there after the first batch).
  `qpp_apart_same.faa`: three such queries (`KCNA`, no name, `KCNB`) of the whole letters of `gb|KCW91010.1|`, whose
  default table is the same whichever NCBI takes (row `db.qlo.bp.apart.same.f6`); `qpp_apart_record.faa`: the first two with
  one title (row `db.qlo.bp.apart.record.f0`). `qpn_apart.fna`: `gi|7|gb|KCW91010.1|KCNA first` (bases of 90 random residues),
  `gi|7|gb|KCW91010.1| second` and `lcl|rep reports` (of residues 21-80 and 1-90): the organism report lists none of them
  (row `db.qlo.bx.apart.f18`).
  `qnn_apart_record.fna`, `qnn_apart_record_dust.fna`: the first two with one title and the bases of the sequence, in the
  second file with 60 of `AT` after them: where the first batch's report or DUST binds the ID to the first, NCBI shows the
  first for both (rows `db.qlo.{bn,bp,tx}.apart.record.b1.f5`, `db.qlo.ps.apart.record.f5`, `db.qlo.bn.apart.record.dust.f6`);
  a table with `qseqid` shows the first's ID for the second in LOSAT (row `db.qlo.bp.apart.record.qseqid.f6.reject`).
  `qnn_apart_dust_lcase.fna`: `qnn_apart_dust.fna` with the first 30 bases of both in lower case; DUST masks and binds so
  too beside `-lcase_masking`, `-filtering_db` and WindowMasker (rows `db.qlo.bn.apart.dust.{lcase.f0,rpt.f6,wm.f6}`).
  `qpp_names_record.faa`, `qnn_names_record.fna`: the names `KCNB` and `KCNC`, one title and the letters of the sequence,
  whose ID neither has (rows `db.qlo.bn.apart.names.record.f0`, `db.qlo.bp.apart.names.record.b1.f5`). `qnn_names_disp.fna`:
  `rep` (bases 1-200 of `sn_sevd.fa`), then `gb|AAQ00004.1|NMA` and `gb|AAQ00004.1|NMB` of one title, 200 other random bases each (row
  `db.qlo.bn.apart.names.disp.f4`). `qnn_names_before.fna`: `KCNA` (180 random bases and 60 of `AT`) and `KCNB` (240 random bases)
  of one title, then `rep`, the sequence, in query batches of one (row `db.qlo.bn.apart.names.before.f5.reject`). `qnn_apart_samelength.fna`: `KCNB` and no name, 200 random bases each, then `rep`, bases
  11-110 of the sequence (row `db.qlo.bn.apart.samelength.f17`). `qnn_disp_pairlater.fna`: `gb|AAQ00004.1| first` and
  `gb|AAQ00004.1|NMA second`, 200 random bases each, then `rep`, the letters of `sn_sevd.fa` (row
  `db.qlo.bn.sub.disp.pairlater.{f17,loc.f17,loc.f17sq.reject,sloc.f17,sloc2.f17}`). `qnn_apart_names_rep.fna`: `KCNA` and `KCNB`, the letters of
  `qnn_apart_same.fna`, and `KCNB` again, their first 240 (row `db.qlo.bn.apart.names.rep.f17`).
- `qnn_dust_before.fna`: `gb|KCW91099| no version` (330 random bases), `gb|KCW91004.1| masked` (100 random bases, 60 of `AT`, 200
  random bases) and `gb|KCW91004.2| reports` (the letters of the sequence `gb|KCW91004|` of `../x76/kcn.fa`), in query batches of
  one: NCBI has read an ID of the series without a version, so DUST binds `gb|KCW91004|` to the second query, which outfmt 5's
  scope of the run keeps (rows `db.qlo.bn.dust.before.{f5.reject,b1.f6}`).
- `q{pp,nn}_disp_{beside,after}skip.{faa,fna}`: `gb|KCW91004.2| searched` (residues 1-80 of `sp_sevd.fa`; `AAQ00004`, bases 1-200
  of `sn_sevd.fa`) and `gb|KCW91004.1| skipped` (8 residues, 20 bases, which `-query_loc` skips) in either order, then
  `gb|ZZZ10010.1|` and `emb|ZZZ10011.1|` (random letters), two types of one series (rows
  `db.qlo.{bp,bn}.sub.disp.{beside,after}skip.f0`).
- `qpp_disp_skiprep.faa`: `gi|1|gb|KCW91004| skipped` (8 residues, which `-query_loc` skips), `gb|KCW91004| repeats` (90 random
  residues), `rep` (residues 1-100 of `sp_sevd.fa`), `gb|ZZZ10010.1|KCNA` and `gb|ZZZ10010.1|kcna` (random residues) (rows
  `db.qlo.bp.sub.disp.skiprep.{f0,f5}`).
- `qpp_disp_{skipname,sametitle}.faa`: a query of 8 residues, which `-query_loc` skips (`gb|KCW91004|NMB skipped`; `ref|KCW91004.1| one title`),
  one of 90 (`gb|KCW91004.1| versioned`; `gb|KCW91004.2| one title`), random both, and `rep`, residues 1-100 of `sp_sevd.fa`, whose
  display ID `gb|KCW91004|` matches the two weakly (rows `db.qlo.bp.sub.disp.{skipname,sametitle}.f0`).
- `qpp_disp_firstlook.faa`: `gb|KCW91004.1| searched` (60 random residues) and `rep` in the first query batch, `gb|KCW91004.2|
  skipped` (8) and `rep2` (residues 21-120) in the second, then two types of one series (row
  `db.qlo.bp.sub.disp.firstlook.f0`). `qpp_disp_severallater.faa`: `rep` (all of `sp_sevd.fa`) in the first batch, then
  `gb|KCW91004.1| skipped` and `gb|KCW91004.2| skipped too` (8 residues each), `gb|ZZZ10010.1|KCNA named` and `gb|ZZZ10010.1| not named`
  (80 and 70), of which LOSAT shows the second as the first (row `db.qlo.bp.sub.disp.severallater.f0.reject`).
- `qpp_disp_nolines.faa`: `gb|KCW91004.1| searched` (90 random residues), `gb|KCW91004.2| skipped` (8), `rep` (residues 1-100 of
  `sp_sevd.fa`) and two types of one series, `gb|ZZZ10010.1|` and `emb|ZZZ10011.1|` (row `db.qlo.bp.sub.disp.nolines.f0`).
  `qpp_disp_typesskip.faa`: the same without the searched query (row `db.qlo.bp.sub.disp.typesskip.f0`).
  `qpp_disp_alikepair.faa`: `gb|KCW91004| skipped` (the same 8 residues), `rep` and the queries `gb|ZZZ10010.1|KCNA alike` and
  `gb|ZZZ10010.1| alike` of one sequence (row `db.qlo.bp.sub.disp.alikepair.f0`).
  `qpp_disp_onehandle.faa`: `gb|KCW91004| skipped` (8 random residues), `rep` (residues 1-100 of `sp_sevd.fa`), the queries
  `gb|ZZZ10010.1|KCNA one` and `gb|ZZZ10010.1| one` of one sequence, `gb|ZZZ10010.1| third`, `pat|US|7|1 upper case`,
  `pat|us|7|1 lower case`, `gi|9|lcl|zz1 with a gi` and `lcl|zz1 without` (random residues) (row
  `db.qlo.bp.sub.disp.onehandle.f0`). `qpp_disp_typeslate.faa`: a query of 100 random residues, `gb|KCW91004.1| skipped` and
  `gb|KCW91004.2| skipped too` (8 each), `rep` (residues 1-100), `gb|ZZZ10010.1| one type` and `emb|ZZZ10011.1| another` (60
  random residues each) (row `db.qlo.dl.sub.disp.typeslate.f0.reject`). `qpp_twin_pair.faa`: `rep` (residues 1-100),
  `gb|KCW91004.1| weak` (70 random residues) and the record of `sp_sevd_one.fa`; `qpp_ownlater_pair.faa`: a query of 100 random
  residues, `gb|KCW91004| first` and `gb|KCW91004| second` (70 and 75); each then `gb|ZZZ10010.1|KCNA named` and
  `gb|ZZZ10010.1| not named` (80 and 70) (rows `db.qlo.bp.sub.{twin,ownlater}.pair.f5.reject`); `qpp_sevd_gibefore.faa`: `rep` (all of
  `sp_sevd.fa`), then `gi|5|gb|KCW91004| with a gi` and `gb|KCW91004| with a gi`, both its residues 1-60 (row
  `db.qlo.{ps,dl}.sub.sevd.gibefore.f0.reject`); `qnn_sevd_gibefore.fna`: `rep` (bases 1-300 of `sn_sevd.fa`), then
  `gi|5|gb|AAQ00004| with a gi` and `gb|AAQ00004| with a gi` of 120 random bases (row `db.qlo.bn.sub.sam.gibefore.f17.reject`);
  `qpp_listagain.faa`: `gb|KCW99999.1|`, then `gb|KCW99999|` twice, the one record of `sp_listagain.fa` (random residues, as
  #2244's `ppn/qp_listagain.faa`) (row `db.qlo.bp.sub.twin.listagain.f11`).
  `q{pp,nn}_disp_notitle.{faa,fna}`: `ref|KCW91004.1|` (8 residues; `AAQ00004`, 20 bases), which `-query_loc` skips, `gb|KCW91004.2|`
  (90; 200), both without a title and random, and `rep` (residues 1-100; bases 1-300) (rows `db.qlo.{bp,bn}.sub.disp.notitle.f0`).
  `qpp_disp_rounds.faa`: `gb|KCW91004.1| first`, `rep` (all of `sp_sevd.fa`), `gb|ZZZ10010.1|KCNA named`, `gb|ZZZ10010.1| not named`
  and `gb|KCW91004.2| later` (random but `rep`), in query batches of one (rows `db.qlo.{dl,ps}.sub.disp.rounds.f0.reject`).
  `qpp_disp_twotrees.faa`: `emb|KCW91004.2|NMA skipped` (8 random residues), `ref|KCW91004|NMB searched` (90) and `rep` (residues 1-100)
  (row `db.qlo.bp.sub.disp.twotrees.f0`). `qnn_disp_pairclip.fna`: `gb|AAQ00004.1| first` and
  `gb|AAQ00004.1|NMA second` (200 and 160 random bases) and `rep`, bases 1-300 (row `db.qlo.bn.sub.disp.pairclip.f17.reject`).
- `qpp_disp_{ownkey,treeslate}.faa`: `gb|KCW91004.1|` (90 random residues), `ref|KCW91004|` (80; 8, which `-query_loc` skips) and
  `rep`, residues 1-100 of `sp_sevd.fa` (rows `db.qlo.bp.sub.disp.{ownkey.f0,treeslate.f0.reject}`, the second in query batches of one).
  `qnn_disp_oneclip.fna`: `ref|AAQ00004.1| skipped` (12 random bases), `emb|AAQ00004.2| long` (480, as many as `sn_sevd.fa`) and `rep`,
  its bases 1-300. `qnn_disp_maxhsps.fna`: `gb|AAQ00004.1| first` and `gb|AAQ00004.1|NMA second` (450 and 440 random bases) and `rep`:
  bases 181-480, 100 random ones, bases 1-100 (rows `db.qlo.bn.sub.disp.{oneclip,maxhsps}.f17`).
- `sp_ver.fa`: the letters of `sp_sevd.fa` as `>gi|91011|gb|KCW91004.1| subject with a version`. `qpp_names_boundlater.faa`: `rep`
  (residues 1-100) and `gb|KCW91004.1|NMX named` (90 random residues) in the first query batch, `gb|KCW91004.1| second` (80) in the second
  (row `db.qlo.bp.sub.names.boundlater.f0`).
- `qpp_twin_weakfirst.faa`: `lcl|other` (90 random residues), `gb|KCW91004.1| versioned` (residues 1-100 of `sp_sevd_one.fa`) and the record
  `gb|KCW91004|` itself, in query batches of one (row `db.qlo.bp.sub.twin.weakfirst.f11`). `qnn_weaklater.fna`: `rep` (bases 1-240 of
  `sn_repskip.fa`), `gb|KCW91004.1| versioned` (200 random bases) and the record itself, in query batches of one (rows
  `db.qlo.tx.sub.weaklater.{f6,f11}`).
- `qnn_lcase_versions.fna`: `gb|AAQ00004.1|` and `gb|AAQ00004.2|`, 200 random bases each, the first 60 in lower case, and `rep`:
  `-lcase_masking` masks what DUST does not (rows `db.qlo.bn.sub.lcase.versions.{f11,f17}`).
- `qpp_latepair.faa`: `gb|KCW91004| skipped` (the first 20 residues of `sp_sevd.fa`, whose display ID it has; `-query_loc 31-120`
  skips it), `gb|KCW91004.1|KCNA first` (all of them), `gb|KCW91004.1| second` (40 random residues, then residues 41-120) and
  `lcl|o other`, in query batches of one: every description line writes the first record's title, and LOSAT would show the
  second query of the accession as the first (row `db.qlo.bp.sub.latepair.f2.reject`).
- `qnn_skipdisp_pair.fna`: `gb|AAQ00004| skipped` (the first 24 bases of `sn_sevd.fa`, whose display ID it has; `-query_loc 31-200`
  skips it), `lcl|x reports` (its first 240) and the two queries `gb|KCW91010.1|KCNA first` and `gb|KCW91010.1| second` (bases 1-240
  and 121-330 of the record `gb|KCW91010.1|` of `../x76/kcn.fa`), of which LOSAT would show the second as the first (row
  `db.qlo.bn.sub.skipdisp.pair.f0.reject`).
- `qnn_girep.fna`: `gi|91011|gb|AAQ00004.1| first` and `gi|91011| second` (bases 1-260 and 1-200 of `sn_sevd.fa`): NCBI finds
  the first for the ID of the second, so SAM names both queries `AAQ00004.1` (row `db.qlo.bn.sam.girep.f17`).
- `qnn_dust_unposted.fna`: `gb|AAQ99010.2| masked`, `gb|AAQ00004.1| finds` (bases 1-200 of `sn_sevd.fa`) and `gb|AAQ99010.1|
  masked too`, the first and the last bases of the record `gb|KCW91010.1|` of `../x76/kcn.fa` with 60 of `AT`, in query batches of
  one: NCBI has read `gb|AAQ00004|`, an ID of the same series without a version, so its third archive holds the warning that
  `gb|AAQ99010|` is resolved to the first query (row `db.qlo.bn.sub.dust.unposted.f11.reject`).
  `qnn_dust_unposted_ref.fna`: so of RefSeq accessions: `ref|NM_000010.2| masked` (200 random bases and 60 of `AT`),
  `gb|AAQ00004.1| finds` (bases 1-360 of `sn_sevd.fa`), `ref|NM_000099| of the series` (200 random bases) and
  `ref|NM_000010.1| masked too` (160 and 60 of `AT`), in query batches of one (row `db.qlo.bn.sub.dust.unposted.ref.f11.reject`).
- `sn_ver.fa`: the letters of `sn_sevd.fa` as `>gi|91011|gb|AAQ00004.1| subject with a version`. `qnn_names_bound.fna`:
  `gb|AAQ00004.1|NMX first` (100 random bases, then bases 1-200 of the record), `lcl|rep reports` and `gb|AAQ00004.1| second`
  (90 random bases), in query batches of one: the first batch's description line binds the record's display ID to the first
  query, which NCBI finds for the last too (row `db.qlo.bn.sub.names.bound.f1`). `qnn_names_dust.fna`: `gb|AAQ00004.1| first`
  (300 random bases, then 60 of `AT`) and `gb|AAQ00004.1|NMX second` (90 random bases): no query reports the record, but
  DUST binds the second's ID to the first (row `db.qlo.bn.sub.names.dust.f0`). In both, LOSAT shows the first for the second, as it does for every such pair; where the
  second has a hit, that is not NCBI's report. `qnn_dust_unnamed.fna`: `gb|AAQ00004.1|NMX first` and `gb|AAQ00004.1| second`,
  both masked: no warning in the archive, since NCBI finds the first for the second (row
  `db.qlo.bn.sub.dust.unnamed.f11`). `qnn_dust_named.fna`: the other way round, `gb|AAQ00004.1| first`, masked, and
  `gb|AAQ00004.1|NMX second` (200 random bases) (row `db.qlo.bn.sub.dust.named.f11`). `qnn_ownidgi.fna`: `lcl|rep reports` (bases 1-300 of
  the record `gb|KCW91010.1|` of `../x76/kcn.fa`), then `gi|5|gb|KCW91010.1| gi one` and `gb|KCW91010.1|KCNB a name` (260 and
  200 random bases) in the second query batch: NCBI looks them up by the gi and by the ID with its name, not by the ID that
  the first batch looked up, and searches them themselves (row `db.qlo.bn.sub.sam.ownidgi.f17`).
- `qnp_gi_mask.faa`: `>gi|77|gb|KCW91010.1| masked` (residues 1-100 of `gb|KCW91010.1|` of `../x76/kcp.fa`, then 14 `S`,
  which SEG masks); `qnp_gi_lcase.faa`: residues 41-160, 71-100 of them in lower case. The query's best ID is its gi, the
  sequence's the accession: one Bioseq, of which NCBI keeps one ID, so that the masks are on the query's row (rows
  `db.qlo.tn.gi.{mask.f1,lcase.f4}`).
- `qpp_type.faa`: `>emb|KCW91010.1| other type`, the letters of the record `gb|KCW91010.1|`, whose type NCBI writes for the
  query too (row `db.qlo.bp.sub.type.loc.f8.reject`). `qnn_late_types.fna`, `qpn_late_types.fna`: `gb|KCW91010.1|` and
  `emb|KCW91011.1|` (`AAQ00010`, `AAQ00011`), then a query that the display ID of `sn_sevd.fa` (`sp_sevd.fa`) finds; with
  `BATCH_SIZE=200` (`210`) the last two are the second query batch: NCBI writes the second as `gb` (rows
  `db.qlo.{bn,bx}.sub.late.types.f6.reject`).
- `qpp_keyalone.faa`: `gb|KCW91004|KCNA by its key`, then `gb|KCW91004.1| version`, for the record `gb|KCW91004|`: NCBI takes
  the version (row `db.qlo.bp.sub.keyalone.loc.f6.reject`). `qpp_ownpair.faa`: `gi|91011|gb|KCW91004| first` (90 random
  letters), a reporter of the record of `sp_sevd.fa` and `gb|KCW91004|NMX second` (60 random letters): the record is found as
  the first query, which LOSAT also shows for the last (row `db.qlo.bp.sub.ownpair.f7.reject`).
- The rows `db.qlo.dl.thr.{ta,tb}.f0` (DELTABLAST) take `../dlz/qta.faa` and `../dlz/qtb.faa` against `../idlist/pw`,
  with `-query_loc 1-40`.
- The rows `db.qlo.dl.dom.*` (DELTABLAST's domain section) take no file of this directory: `-db ../x7r/dommain -query
  ../x7r/dom_qpd.fa -rpsdb ../x7r/domqid -show_domain_hits -query_loc 1-17`, whose domain section reports the profile
  `lcl|myprof`, found as the query `lcl|myprof` (18 letters) by its own id: NCBI shows its whole record (`Length=18`).

## `x72sq/hash_*`: two handles whose handle bytes share one hash (line RG-XT item X7-2k)

Inputs of the rows `db.x72.bn.sqhash.*` of `../db_search_manifest/blastn.x72.tsv` (NCBI BLAST+ 2.17.0, 2026-12-22).
`hash_pair.fna` holds `lcl|xb87e347fc8958b44 first` and `lcl|x1feb09a6ab8e7be3 second`, two `CSeq_id_Handle`s whose
handle bytes (`seqid::mask_handle::with_handle_key`) have one 64-bit SipHash-1-3 (std's `DefaultHasher`,
a3601f1cf5d439e4), found by a parallel collision search over the ids `lcl|x<16 hex digits>`; `hash_one.fna` holds `one`.
All three records have the same 300 random nt. As queries (`-outfmt 17`, whose references are the queries) and as
`-subject` records (`-outfmt "17 SR"`, whose references are the subjects), NCBI writes an `@SQ` line for each of the
two handles; LOSAT, whose set of a run's `@SQ` handles held them by that hash, wrote one (now `seqid::relation::HandleSet`
compares their bytes).

## `x2df4/`: a later query with the id of a sequence that an earlier query's report shows (line RG-XT item x2d-f4-psi-round-scope-refusal)

Inputs of the rows `db.x2df4.*` of `../db_search_manifest/psiblast.x2df4.tsv` and `deltablast.x2df4.tsv` (NCBI BLAST+
2.17.0, 2026-12-24, with `-parse_deflines -evalue 1e-10` against `../kb12c/kcp`; deltablast with `-rpsdb
../delta/deltatest`). The first query of each file is `lcl|zz q zz with kco1 letters` (the 120 letters of the database
sequence `lcl|kco1`, then 40) or `lcl|yy q yy nohit` (60 letters that find nothing); the second has the id `lcl|kco1`.
One query a batch (psiblast; deltablast with `-num_iterations` above 1, or `BATCH_SIZE=1`), NCBI's scope of outfmt 5,
which its formatter keeps for the run, looks `lcl|kco1` up at the first query's report, when it holds that query
alone, so the report shows the database sequence itself; the scope keeps that lookup and reads the second query as the
database sequence (its `Iteration_query-def` is the sequence's title `kc12c own_lcl subject`, and its search reads the
sequence's letters over the query's length). The other formats empty the scope after each batch and read the second
query as itself. LOSAT's run index holds the second query, which the first query's report does not take (a later
batch's query is no holder, `blast_engine::resolve_seen_queries`), and refuses the find in outfmt 5 (decision
XT-X7-2c-6) before the first query's report. LOSAT 0.2.0 and dev until #2011 wrote the second query's Bioseq in the
first query's report there (exit 0) in deltablast's one round with `BATCH_SIZE=1`, and dev in the rounds from #2022
(2026-12-23) until #2011; LOSAT 0.2.0 refused the rounds (a round that makes a PSSM refused every find of a query's
id, also in outfmt 6 and with `q_later_rec.faa` and `q_unreported.faa`).

- `q_later_own.faa`: the second query `lcl|kco1 q own short`, the first 40 letters of `lcl|kco1`. Rows
  `db.x2df4.ps.later_own.it2.f5.reject`, `db.x2df4.dl.later_own.it2.f5.reject`, `db.x2df4.dl.later_own.b1.it2.f5.reject`
  and `db.x2df4.dl.later_own.b1.f5.reject` (the refusal), `db.x2df4.ps.later_own.it2.f6` (outfmt 6 writes) and
  `db.x2df4.dl.later_own.f5` (deltablast's one round without `BATCH_SIZE`: one batch of both queries, whose first report
  shows the second query, `Hit_def` `q own short`, `Hit_len` 40).
- `q_later_nohit.faa`: the second query `lcl|kco1 q own nohit`, 60 letters that find nothing; NCBI searches the first
  60 letters of `lcl|kco1` in their place, which find that sequence (row `db.x2df4.ps.later_nohit.it2.f5.reject`).
- `q_later_rec.faa`: the second query is `lcl|kco1`'s own record (`kc12c own_lcl subject`, its 120 letters): NCBI's
  reading of it as the database sequence is the same record, and LOSAT writes it (rows `db.x2df4.ps.later_rec.it2.f5`,
  `db.x2df4.dl.later_rec.it2.f5`).
- `q_unreported.faa`: the first query `lcl|yy` reports nothing, so no report looks `lcl|kco1` up before the second
  query is read, and its report shows `lcl|kco1` as that query (row `db.x2df4.ps.unreported.it2.f5`).

## `hlbpx/`: PHI-BLAST's XML identities and query-anchored pattern rows (line DBID-HLB item hlb-phiout)

- `qx1.faa`, `mqqk.pat`: a query whose round 1 with `-phi_pattern mqqk.pat` against
  `multidb/s95pP multidb/pP multidb/pU` (prefetch off, `PRE_FETCH_SEQS_LIMIT=1`) reports hits whose lookup
  throws: NCBI's BLAST XML writes those HSPs' Seq-align scores alone, `<Hsp_identity>0</Hsp_identity>` (PHI-BLAST's
  search keeps a `num_ident` of 0; psiblast's makes it none, -1). Without the prefetch setting NCBI exits 2.
- `qxy2.faa` (`qxy`, two occurrences of N-G-L-S-T) and `sp_yx.fa` (`pir|ABCD|` and `pir||ABCD`) with
  `-parse_deflines -phi_pattern tests/fixtures/phi/nglst.pat`: every shown id is shorter than `pattern`, whose
  length NCBI's ids' column takes (outfmt 2 and 3).
- `q65.faa` (`qxy`'s first 65 residues, one occurrence) as its own subject with `-parse_deflines`: the subject's
  row has the query's Seq-id, and NCBI writes the pattern row below it too (outfmt 1 and 3), below the `Sbjct`
  row in outfmt 0.
- `qpdb.faa` (`pdb|1ABC|B`, `q65.faa`'s residues) with `sp_pdbae.fa` (`pdb|1ABC|A` of the same residues, then
  `pdb|1ABC|`, a blank chain, whose last residue differs) or `sp_pdbea.fa` (the two ids swapped: `pdb|1ABC|` first,
  with the query's residues, then `pdb|1ABC|A`, whose last residue differs), `-parse_deflines` (rows
  `db.hlb.px.pdbae.*`, `db.hlb.px.pdbea.*`, line WQA D63-sh1, #2271): a PDB id of a
  blank chain matches one of every chain and two chains do not match each other, so the two records are one hit and
  the query's Seq-id matches the blank chain's record alone. NCBI tests each HSP's own subject (each Seq-align's
  `CAlnVec`) and writes the pattern row below the `Sbjct` row of the blank chain's HSP only (outfmt 0), below the
  blank chain's row only in outfmt 3; in outfmt 0 a test of the hit's heading subject would write it below neither
  HSP (`sp_pdbae.fa`) or below both (`sp_pdbea.fa`).
- `qxyd.faa` (`qxy`: `q65.faa`'s residues twice) with `-query_loc 1-65` against itself: the second HSP's subject
  row (66..130) of the query's Seq-id lies right of the pattern's positions (31..35), and NCBI writes no pattern
  row below it (outfmt 1). Without `-query_loc` NCBI 2.17.0 writes one byte before the pattern line's string
  for the second occurrence's off-diagonal HSP (undefined behaviour; it aborted in our runs, rc 134).
- `fasta/psiblast/tk.faa` with `-query_loc 100-300 -phi_pattern tests/fixtures/phi/ploop.pat` against `paja`
  (row `db.hlb.px.qloc.3`): the occurrence's positions lie left of an HSP's query row, and NCBI writes no pattern
  row there (outfmt 3).

## `x7d/`: a `-subject` record found as the query, with other letters (line RG-XT item X7-2d)

Inputs of the rows `db.x7d.ps.sb.mut.it3` and `db.x7d.dl.sb.mut.it2` of
`../db_search_manifest/psiblast.x7d.tsv` and `deltablast.x7d.tsv`; NCBI BLAST+ 2.17.0, 2026-12-23. Letters made for this
item (the KB 12c subject `lcl|kco1` of `x76/kcp.fa`, changed).

- `qm1.faa`: the query `lcl|kcm1` (120 letters, `lcl|kco1`'s).
- `kcm.fa`: `-subject` records `lcl|kcm1` (the query's id, its letters differing at 10 of 120 positions: 91.7 %
  identity, under the 94 % at which a PSSM purges a near-identical row), `lcl|kcm2`, `lcl|kcs1`, `lcl|kcs2` (other
  changes and shifts), `lcl|Query_1` (a generated id's spelling) and `lcl|kco1` (`lcl|kco1`'s own letters).
- `qs1.faa`: the query `lcl|kcs1` (120 letters, `lcl|kco1`'s), whose Seq-align's range on the 125-letter record
  `lcl|kcs1` of `kcm.fa` ends past the query's 120 letters: rows `db.x7d.ps.sb.short.*` and `db.x7d.dl.sb.short.it3.f6`.
- `sgen.fa`: one `-subject` record without an id (generated `lcl|Subject_1`), `lcl|kco1`'s 120 letters; `qgen.faa`:
  the query `lcl|Subject_1` of its letters 41 to 120 (80 letters): row `db.x7d.ps.sb.gen.short.it2.f6`.
- `kcp_kcd8first.fa`: `x76/kcp.fa` with its record `gi|91008|lcl|kcd8` moved first (2026-12-24): deltablast makes a
  `-subject` search's round-2 PSSM from the first record's round-1 alignments, and `kcd8` aligns with
  `kb12c/qpp_disp_1.faa` (`kcp.fa`'s first record `lcl|kco1` does not), so the search runs round 2: row
  `db.x7d.dl.sb.disp.k8.it2.f0`.
- `dbf` (from `dbf.fa`, NCBI makeblastdb 2.17.0 `-dbtype prot -parse_seqids`, database version 5, 2026-12-24):
  `lcl|Query_1` (letters 6 to 120 of the PSSM query of `../fixtures/pssm/x7d_lo_iupacaa.asn.gz`) and `lcl|kcz1` (all
  120 letters): NCBI's scope finds `lcl|Query_1` as that PSSM query, whose letters are partly lower case: row
  `db.x7d.ps.inpssm_lo.it2.f8.reject`.

With `-parse_deflines` NCBI's scope finds `lcl|kcm1` as the query, so its reports write the query in the record's
place and the next or saved PSSM reads the query's letters by that Seq-align id, not the record's
(`psi_pssm_input.cpp:440-447`): the ASCII PSSM of the last round is the one made of the query's letters. Where the
query's letters end before the Seq-align's subject range, that read fails: NCBI warns `Failed to retrieve sequence`
with the record's Seq-align id and puts the query's letters in the row (`psi_pssm_input.cpp:343-354, 445-450`).

## `n3c/`: a database sequence that holds a local PSSM query id (line PS, PS-DLTX-N3c)

`lk_a0` is one protein `lcl|pq1 found record` with the letters of `m_pq1.faa`'s query (the PSSM query of
`tests/fixtures/pssm/n3c_pq1.asn.gz`, whose Seq-id is `lcl|pq1`), and `lk_b` one protein `ref|NP_300001.1| other b` of
similar letters; rows `db.n3c.pq1.ba0.*` search `lk_b lk_a0`. `lk_c.fa` (`ref|NP_300002.1|`) is the database that the
PSSM was made against, and the `m_*.faa` files are the queries of the PSSMs `n3c_*.asn.gz`
(`tests/fixtures/pssm/README.md`). Made with NCBI BLAST+ 2.17.0 from `LOSAT/tests/db_search/n3c`:

    for d in lk_a0 lk_b; do makeblastdb -in $d.fa -dbtype prot -parse_seqids -blastdb_version 5 -out $d; done

## `sh1_ids/`: matching but unequal ids of one database sequence (line WQA item D63-sh1, #2271)

`a` holds one protein under the two definition lines `gb|AAA00001.2| line two` and `gb|AAA00001.1| line one`, then
`gb|BBB00002.1| another`; `b` holds `gb|AAA00001.1|` and `gb|AAA00001.2|` as two proteins of other letters; `c` holds
one protein under `gb|AAA00001.2| line two`, `gb|AAA00001.1| line one` and `gb|AAA00001.3| line three`, then
`gb|BBB00002.1| another`; `d` holds the two proteins of `b` in the other order; `e` holds one protein under
`gb||NAMEA line L1` and `gb|AAA00005.1|NAMEA line L2`, then `gb|BBB00002.1| another` and `gb|CCC00003.1| third`; `f`
holds that protein under `gb|QQQ00001.1|gb|AAA00001.2| line one Q` and `gb|AAA00001.1| line two`, then the same two
others. `q.faa` is the query of the archives of `a` to `d`, `tests/blast_formatter/in/sh1_ids_*.asn`, whose Seq-aligns
name the subject as `AAA00001.1`, `AAA00001` (no version) and `AAA00001.2`; those of `e` are
`sh1_ids_name{y,r,l,m}.asn` (the ids `AAA00005.1` with and without the name `NAMEA`), that of `f` is
`sh1_ids_pair.asn`; `q2.faa` is the query of these (rows `sh1_ids_*` of `tests/blast_formatter/cases.d/d63-sh1.tsv`).
Made with NCBI BLAST+ 2.17.0 from `LOSAT/tests/blast_formatter`:

    for d in a b c d e f; do makeblastdb -in ../db_search/sh1_ids/$d.faa -dbtype prot -parse_seqids -title $d \
        -out ../db_search/sh1_ids/$d; done

`g` holds `b`'s two ids as `gi|11|gb|AAA00001.1| line one` and `gi|12|gb|AAA00001.2| line two`; `h` holds one protein
under `gb|AAA00001.1| one`, `gb|AAA00001.2| two` and `gb|DDD00001.1| ddd`, a second under `gb|AAA00001.3| three` and
`gb|EEE00001.1| eee`, then `gb|BBB00002.1| another`; `i` holds the two proteins of `g` in the other order; `j` holds one
protein under `gi|11|gb|AAA00001.1| one` and `gi|12|gb|AAA00001.2|NAMEA two`, then `gb|BBB00002.1| another`. `q3.faa`
is the query of their archives, `sh1_ids_{weak,weak3,order,held}.asn` (databases `g`, `h`, `i`, `j`). `k` holds three
proteins of other letters, `gb|AAA00001.1|`, `gb|AAA00001.2|` and the unversioned `gb|AAA00001|`, for the search row
`db.sh1ids.blastp.np` (`tests/db_search_manifest/blastp.sh1ids.tsv`, query `q3.faa`). Made with NCBI BLAST+ 2.17.0 from
`LOSAT/tests/blast_formatter`:

    for d in g h i j k; do makeblastdb -in ../db_search/sh1_ids/$d.faa -dbtype prot -parse_seqids -title $d \
        -out ../db_search/sh1_ids/$d; done

`l` holds one protein `gb|AAA00030.1| subject`, `m` one protein `gb|AAA00031.1|gb|AAA00030.1| holder` and `n` one
protein `ref|NP_100031.1|gb|AAA00030.1| holder`, of other letters than `l`'s (`makeblastdb` refuses one id in two
records of one database, so they are separate databases, searched as `-db "l m"` or `-db "l n"`). `q4.faa` holds one
query that hits the holder and then one that hits `l`'s protein; with `BATCH_SIZE=1` they are two query batches. Rows
`db.sh1ids.blastp.twogb.b1` (NCBI stops in the second batch with `oid headers do not contain target gi/seq_id`, LOSAT
refuses) and `db.sh1ids.blastp.refgb.b1` (NCBI writes the holder for the second query) of
`tests/db_search_manifest/blastp.sh1ids.tsv`. Made with NCBI BLAST+ 2.17.0 from `LOSAT/tests/db_search/sh1_ids`:

    for d in l m n; do makeblastdb -in $d.faa -dbtype prot -parse_seqids -title $d -out $d; done

`o` holds two proteins of one family, `sp|P01001.1| versioned` and `sp|P01001| unversioned`, and two others; `q5.fna`
is the BLASTX query `sp|P01001| query`, a part of the family's gene. NCBI's scope finds the query for the database's
`sp|P01001|`, whose HSPs a sort shows in the hit of `sp|P01001.1|`: in a query-anchored section they are a row of their
own, whose letters NCBI cannot translate, so that it writes no section after the description table (exit 0). Rows
`db.sh1ids.blastx.found.*` of `tests/db_search_manifest/blastx.sh1ids.tsv`. Made with NCBI BLAST+ 2.17.0 from
`LOSAT/tests/db_search/sh1_ids`:

    makeblastdb -in o.faa -dbtype prot -parse_seqids -title o -out o

`p` holds two nucleotide sequences of one family, `sp|P01001.1| pair one` and `sp|P01001| pair two`, and two others;
`q6.fna` is the TBLASTX query `sp|P01001|`, a gene of the family. NCBI's scope finds the query for the database's
`sp|P01001|`, so that sequence's rows and the query's rows are on one sequence of the merge, where one HSP's segment
can reach past the next one's start. Rows `db.sh1ids.tblastx.own.*` of `tests/db_search_manifest/tblastx.sh1ids.tsv`:
with `-sorthits 2` NCBI merges the section, with `-sorthits 4` it takes a segment length below zero and does not end
(LOSAT refuses). Made with NCBI BLAST+ 2.17.0 from `LOSAT/tests/db_search/sh1_ids`:

    makeblastdb -in p.fna -dbtype nucl -parse_seqids -title p -out p

`r` (protein) and `s` (nucleotide, the same six sequences back-translated) hold `gb|AAA00001.2|`, `gb|AAA00001|` and
`gb|AAA00001.1|` of one family, each with two copies of the family's domain, and three fillers `lcl|fill<n>` of the
family, which keep their hits apart. `q7.faa` and `q7.fna` are the query `gi|777|gb|AAA00001|`, whose title has the
byte 0x81, which NCBI cannot decode. NCBI's scope finds the query for the database's `gb|AAA00001|`, and its title
throws. The description line then has the id of the hit itself and the title `Unknown` (rows
`db.sh1ids.<program>.found.f1`), and with `-html` each alignment of that hit starts a heading, so that the `blast_rank`
of the headings after it counts both (rows `db.sh1ids.<program>.rank.h`; not TBLASTN, where NCBI counts that hit
once). Rows in `tests/db_search_manifest/<program>.sh1ids.tsv`. Made with NCBI BLAST+ 2.17.0 from
`LOSAT/tests/db_search/sh1_ids`:

    makeblastdb -in r.faa -dbtype prot -parse_seqids -title r -out r
    makeblastdb -in s.fna -dbtype nucl -parse_seqids -title s -out s

`u` (protein) and `v` (nucleotide, the same three sequences back-translated) hold `gb|AAA00001.1| first` (90 residues),
`gb|BBB00002.1| other` and `gb|AAA00001| second` (70 residues) of one family; `q8.faa` and `q8.fna` are their query.
`-sorthits 3` puts the first and the third next to each other, and the reports show them as one hit. The lookup gives
the first sequence for the id `gb|AAA00001|`. With the prefetch each id loads a Bioseq of its own, so a query-anchored
section has a row for each, in the order of the hit, the shorter alignment first (rows
`db.sh1ids.<program>.two.s3.f3`). Without it (`PRE_FETCH_SEQS_LIMIT=0`, `.two.np.s3.f3`) the second id finds the loaded
Bioseq, and the rows are those of one sequence, the longer alignment first. `w` and `x` (proteins, searched as
`-db "w x"` with `q8w.faa`) each hold a `gb|AAA00001|` of the family, `w` also `gb|AAA00001.1| holder`, and other
sequences between them: one Seq-align id for two sequences, which loads one Bioseq, the holder's, whose row has its
letters up to the end of the longer alignment (row `db.sh1ids.blastp.pair.s3.f3`). Made with NCBI BLAST+ 2.17.0 from
`LOSAT/tests/db_search/sh1_ids`:

    makeblastdb -in v.fna -dbtype nucl -parse_seqids -title v -out v
    for d in u w x; do makeblastdb -in $d.faa -dbtype prot -parse_seqids -title $d -out $d; done

`y` (protein) and `z` (nucleotide) hold one family whose hits a sort shows as one hit although each subject has a
record of its own: `y` holds `gb|CCC00003.1| zero`, `emb||NAMEA one` and `gb|AAA00005.3|NAMEA two`, `z` holds
`gb|AAA00001.1| first`, `gb|BBB00002.1| other` and `gb|AAA00001| second`. `q9.faa` and `q9.fna` are their queries.
Without the prefetch (`PRE_FETCH_SEQS_LIMIT=0`) each alignment of the hit loads its own id. Rows
`db.sh1ids.blastp.join.f0` and `.f3` (the second id gives the first one's Bioseq, which LOSAT refuses by name) and
`db.sh1ids.blastn.join.*`. `ya`, `yb` and `yc` are searched as `-db "ya yb yc"` with `q10.faa`: `ya` holds
`gb|AAA00005| unversioned` and three others, `yb` one unrelated protein `gb|HHH00001.1|gb|AAA00005.1| holder`, `yc`
one protein `gb|AAA00005.1| versioned` of the family. `-sorthits 2` joins `gb|AAA00005|` and `gb|AAA00005.1|`; the
second id gives the record of `yb`, whose Bioseq throws, so `-outfmt 0` writes the line of a skipped alignment after
the first one's alignments (row `db.sh1ids.blastp.join.thr.f0`) and `-outfmt 1` ends the run after the description
table (`db.sh1ids.blastp.join.thr.f1`, exit 2). Made with NCBI BLAST+ 2.17.0 from `LOSAT/tests/db_search/sh1_ids`:

    for d in y ya yb yc; do makeblastdb -in $d.faa -dbtype prot -parse_seqids -title $d -out $d; done
    makeblastdb -in z.fna -dbtype nucl -parse_seqids -title z -out z

`phc` and `pho` hold `gb|AAA00005| one`, `gb|AAA00005.1| two` and `gb|CCC00001.1| other`, of which each is like one half
of `q11.faa`; each half has one place of the pattern of `tests/fixtures/phi/klgk.pat`. PHI-BLAST's reports take one
result for each pattern occurrence, so its alignments join within one occurrence only. In `phc` the first occurrence
has `one` alone and the second `two` and `other`: the two ids follow each other in the round's hit list, and NCBI
writes two hits (rows `db.sh1ids.psiblast.phi.apart.*`). In `pho` the first has `one` and `two`, the second `other`,
whose E-value is between theirs: NCBI writes one hit for the two, which LOSAT refuses (rows
`db.sh1ids.psiblast.phi.join.*`; `.qcovus`, which NCBI counts for `blastn` alone, is written). Rows in `tests/db_search_manifest/psiblast.sh1ids.tsv`. Made with NCBI BLAST+ 2.17.0
from `LOSAT/tests/db_search/sh1_ids`:

    for d in phc pho; do makeblastdb -in $d.faa -dbtype prot -parse_seqids -title $d -out $d; done

`za` and `zb` (proteins, searched as `-db "za zb"` with `q12.faa`) each hold a `gb|AAA00001.1| first` with other letters
and a neighbour of the family. Without the prefetch (`PRE_FETCH_SEQS_LIMIT=0`) the reports show the two in one hit, each
Seq-align loads its id by itself, and the lookup gives the record of `za` for both, whichever subject the sort puts first
(rows `db.sh1ids.blastp.loads.s1.f3` and `.loads.s3.f3`). `zc` and `zd` (`-db "zc zd"` with `q13.faa`) hold
`gb|AAA00001.1| holder` (in `zc`) and a `gb|AAA00001| t` each, whose ids give `holder` too: `-sorthits 3` puts the two `t`
in one hit after that of `holder`, and the rows of both hits are those of one sequence (`.loads.rows.f3`). With
`-num_alignments 0` a hit loads the subject of its description line alone, and its other subject is not read (rows
`.line.s1.f3`, `.line.s3.f3` and `.line.join.f3`, one line for the two `t`). Made with NCBI BLAST+ 2.17.0 from
`LOSAT/tests/db_search/sh1_ids`:

    for d in za zb zc zd; do makeblastdb -in $d.faa -dbtype prot -parse_seqids -title $d -out $d; done

`hd` (nucleotide) and `ht` (nucleotide) hold `gb|AAA00005.1|`, `gb|AAA00005|` and `gb|AAA00005.2|` and two other sequences
each; `-sorthits 3` puts the three in one hit, `gb|AAA00005|` in the middle. The display skips the middle alignment before
its heading, and the id of the alignment that it showed last stays `gb|AAA00005.1|`, which does not match
`gb|AAA00005.2|`: the third has a heading of its own inside the hit, and with `-html` the `blast_rank` of the headings after
it counts both (rows `db.sh1ids.blastn.mid.*` and `db.sh1ids.tblastn.mid.*`). In `hd` (query
`tests/fasta/outfmt0/x1bo_q.fna`, BLASTN `-ungapped`) the middle one starts left of the query; in `ht` the query
`q15.faa`, whose id is `gb|AAA00005.2|`, is found for it with `-parse_deflines`, and the translation of the query's letters
throws. `ha`, `hb` and `hc` (proteins, searched as `-db "ha hb hc"` with `q14.faa` and `PRE_FETCH_SEQS_LIMIT=0`) hold
`gb|HHH00001.1|gb|ZZZ00001.1| holder`, then `gb|AAA00005.1| one`, `gb|ZZZ00001.1| zet` and `gb|CCC00001.1| cee`, then
`gb|AAA00005| bare`: the hit of `zet` between those of `one` and `bare` loads the record of `ha`, which throws, so none of
its alignments is shown, and those of `bare` follow without a heading (rows `db.sh1ids.blastp.gap.*`). Made with NCBI BLAST+
2.17.0 from `LOSAT/tests/db_search/sh1_ids`:

    for d in hd ht; do makeblastdb -in $d.fna -dbtype nucl -parse_seqids -title $d -out $d; done
    for d in ha hb hc; do makeblastdb -in $d.faa -dbtype prot -parse_seqids -title $d -out $d; done

`he` (nucleotide, searched with `q16.fna`, 64 letters) holds `gb|AAA00005.1| one`, `gb|ZZZ00001.1| many` (52 letters of the
query, then 640 copies of eight letters of it with four others between), `gb|AAA00005| bare` and `gb|BBB00001.1| last`, one
hit each in that order. LOSAT formats a large report in pieces at two threads or more, each cut after the HSP that brings it
to 256 KiB estimated bytes (`x_pairwise_par.rs`, `PIECE_BYTES`: 400 for an HSP and 4 for an alignment column); with
`-max_hsps 601` that HSP is the last of `ZZZ00001.1`, so the second piece starts with the hit of `bare`. Its heading depends
on the alignment before it, of `ZZZ00001.1`, not on that of `one`, whose id matches, and with `-html` the `blast_rank` of the
headings after the cut counts the one of `ZZZ00001.1` (rows `db.sh1ids.blastn.cut.*`; one thread writes one piece). Made with
NCBI BLAST+ 2.17.0 from `LOSAT/tests/db_search/sh1_ids`:

    makeblastdb -in he.fna -dbtype nucl -parse_seqids -title he -out he

`t` holds the two proteins of `g` as `gb|AAA00005.1| line L1` and `gb|AAA00005.2|NAMEB line L2`, for the archives
`sh1_ids_name.asn` and `sh1_ids_gone.asn` of `tests/blast_formatter`, in which a Seq-align names the second by
`gb||NAMEB` alone; `sh1_ids_table.asn`, `sh1_ids_table3.asn`, `sh1_ids_part.asn` and `sh1_ids_global.asn` are archives
of `g`. Made with NCBI BLAST+ 2.17.0 from `LOSAT/tests/blast_formatter`:

    makeblastdb -in ../db_search/sh1_ids/t.faa -dbtype prot -parse_seqids -title t -out ../db_search/sh1_ids/t
