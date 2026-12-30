# d63pj: database records joined into one hit before any sort (line WQA D63-presort-join)

Rows `db.d63pj.*` (`tests/db_search_manifest/<program>.d63pj.tsv`). Each database holds three records whose Seq-align
ids are those of the shape, in OID order: two records whose ids match (NCBI's `CSeq_id::Match`) and that are not copies
of one record, and `gb|JHT00002.1| record three`, which scores below them, so that the two are next to each other in the
hit list before any sort. NCBI's reports join them into one hit: outfmt 0 and the cut to `-max_target_seqs` compare each
Seq-align's id with the one before, the XML, JSON and coverage groups with the hit's first.

- Shape a (`a.faa`, `a.fna`; databases `a_p`, `a_n`): `pdb|1ABC| record one blank chain` and `pdb|1ABC|A record one chain
  A` (a blank chain matches any chain).
- Shape b (`b.faa`, `b.fna`; databases `b_p`, `b_n`): `gb||LOCUSB record one` and `emb|AB000001|LOCUSB record two` (a
  name without an accession matches the name with one).
- `q.faa` (`pq query one`, 400 letters) and `q.fna` (`nq query one`, its back-translation, one codon per residue): the
  first record's HSPs are on the query's letters 101-200 and 301-400, the second's on 1-100 and 201-300, the third's on
  60 letters from 151.
- The letters of the three records are the same in both shapes; the `.fna` files are the `.faa` files back-translated.
- `t.faa` and `t_p`: the three records of `a.faa` as `pdb|1ABC|A chain A first`, `pdb|1ABC| blank chain second` and
  `pdb|1ABC|B chain B third`, a chain whose Match is not transitive (A and B match the blank chain, not each other). As
  `-subject` records with `-parse_deflines`, NCBI's outfmt 0 shows one hit, its XML and JSON two Hits ([A, blank] and
  [B]) and its coverage groups the same two. With `-db t_p` the lookup of `pdb|1ABC|` gives `pdb|1ABC|A` first, whose
  Bioseq NCBI's scope does not get for that id: LOSAT refuses it (rows `db.d63pj.blastp.t3.db.*`, as `db.kb12i.*`).
- `t.fna`: the records of `t.faa` with the letters of `a.fna` (back-translated), the `-subject` records of the TBLASTX
  rows `db.d63pj.tblastx.t3.sub.*` with `-parse_deflines` and the query `q.fna`. NCBI's hit list orders them `pdb|1ABC|`,
  `pdb|1ABC|A`, `pdb|1ABC|B`: outfmt 0 shows two hits ([blank, A] and [B]), its XML and JSON one Hit of the three and its
  coverage groups the same one.
- `l2db/`: `ldb` made from `l2db/s.fna` (two records with a 70-byte name, the second with the accession AB000001) and the
  query `l2db/q.fna` (TBLASTX): unsorted, NCBI describes the joined hit by the first record's 70-byte id and pads the
  description line without end (LOSAT refuses it); `-sorthsps 2` puts AB000001's alignment first, whose short id NCBI
  describes the hit by (that row keeps the
  description table alone, `-num_alignments 0`).
- The profile database `../rps/d63pj_rps_a.*.gz` (db cell `rps-gz:d63pj_rps_a`): one PSSM of each record of shape a
  (`psiblast -query <record> -db <the shape with the second record's id changed so that it does not match>
  -parse_deflines -num_iterations 1 -save_pssm_after_last_round -out_pssm a_<n>.smp`), then `makeprofiledb -in a.pn -out
  d63pj_rps_a -dbtype rps` (the `.pdb` file holds the volume name), each file `gzip -9` without a name.

Made with NCBI BLAST+ 2.17.0: `makeblastdb -in a.faa -dbtype prot -parse_seqids -title aprot -out a_p` (`a_n`: `-in a.fna
-dbtype nucl -title anucl`; `b_p`, `b_n` likewise with the titles `bprot`, `bnucl`), `makeblastdb -in t.faa -dbtype prot -parse_seqids -out t_p`, `makeblastdb -in s.fna
-dbtype nucl -parse_seqids -out ldb`.

## dual/: a kept Hit whose joined records have their own caught state (D63-pj s3)

Row `db.d63pj.psiblast.dual.a.f15.ie`. `a` and `b` are v4 protein databases of two records each, the blank chain
`pdb|1AB1| blank` and the record `pdb|1AB1|A|pdb|1AB1|B dual`, whose Seq-align id is `pdb|1AB1|A` and whose Bioseq build
throws; the two ids match, so NCBI joins them into one hit. In `a` the dual record is first in the hit list, in `b` the
blank one (the letters are swapped between the two). `a.faa` and `b.faa` are the letters; the databases were made with
NCBI BLAST+ 2.17.0 `makeblastdb` and the pdb id rewrite of `../pdbchain/make_pdbchain.py` (`with_pdbs`), as the probe
databases of D63-pj. `msa.faa` is the alignment given as `-in_msa`: a query and a near copy of it. The row runs two
rounds with `PRE_FETCH_SEQS_LIMIT=0`, so that the Hits of round 2 are kept until their report is written.

## dual/: a query found in the database, and the joined subjects of its report (D63-pj)

Rows `db.d63pj.psiblast.qjoin.*`. The alignment given as `-in_msa` is `mA.faa` (query `pdb|1AB1|A query`), run on `b` above, so that the database finds the query's id. The rows run
with `-parse_deflines`, two rounds and `PRE_FETCH_SEQS_LIMIT=0`, at outfmt 15.

## held/: joined subjects of reports that NCBI makes after it dropped the query (D63-pj, review round 1 of #2522)

Rows `db.d63pj.*.held.*`. Every row runs with `-max_hsps 1`, which keeps the reports short. The letters of the database
records are those of `a.faa` (below: records 1, 2, 3), `q` is the query of `q.faa`. The record lines, `^A` being the
byte 1 between two definition lines:

- `k1`: `gb|ZZZ00001.1| three` (3). `kk`: `pdb|1ABC| one` (1), `pdb|1ABC|A two^Agb|ZZZ00001.1| two b` (2).
- `v`: `gb|V00001| none` (1), `gb|V00001.1| one` (2), `gb|V00001.2| two` (3). `w`: the same names with the letters 2, 1, 3.
- `p`: `gb|V00001| none` (1), `gb|V00001.1| one` (2). `vc`: `gb|V00001| none` (1), `gb|JHT00002.1| three` (2),
  `gb|V00001.1| one` (3): the control, whose two records are not neighbours.
- `tb_p`, `tb_n`: `a.faa` and `a.fna` with the taxid 10090 of `tb.map` on `pdb|1ABC|A`, the joined record, alone. The
  rows run them with `BLASTDB=tests/seqdb/taxdb/bad_magic`.
- Queries: `two.faa` (`one`: letters 1-100 of `q`; `two`: letters 101-400), `v1.faa` (`gb|V00001.1| q`), `qA.faa`
  (`pdb|1ABC|A q`), `qs.faa` (`q1`: letters 101-400 of `q`).

Made with NCBI BLAST+ 2.17.0: `makeblastdb -in <name>.faa -dbtype prot -parse_seqids -title <name> -out <name>` for
`k1`, `kk`, `v`, `w`, `p` and `vc`; `makeblastdb -in ../a.faa -dbtype prot -parse_seqids -blastdb_version 5 -taxid_map
tb.map -title tbprot -out tb_p`, and `tb_n` likewise from `../a.fna` (`-dbtype nucl`, title `tbnucl`). The `.pjs` and
`.njs` metadata files, which no search reads, are not kept (also not those of the other databases of this folder).
