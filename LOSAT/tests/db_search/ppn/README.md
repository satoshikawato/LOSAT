# Queries of one accession under several handles (rows `db.ppn.*`)

Line RG-XT item pp-names-distinct-bioseq (2026-12-22). Each query file holds two or three records whose
Seq-ids share the accession `KCW99999.1` (in no database) and differ in name, alternative, tree or version
presence, or are the same handle; the rows run them with `-parse_deflines` against `../kb12c/kcp` and
`../kb12c/kcn`, or against the two subjects `s.faa` / `s.fna` (`-subject`).

- `qp_<shape>.faa` (protein) and `qn_<shape>.fna` (nucleotide): record 1 holds the letters of `kcb9` then
  those of `KCW91010.1` of the KB 12c databases (320 aa / 960 nt); record 2 those of `KCW91010.1` then 40
  random residues (120 random bases; seed 20261222); a record 3 the first 3/8 of record 1 reversed. A
  record searched with its own letters hits `KCW91010.1` (`s_kcw`) from its first letter; one read in
  record 1's letters hits `kcb9` (`s_kcb9`).
- Shapes (the ids of records 1, 2 and 3): `names` `gb|X.1|KCNA`, `gb|X.1|KCNB`; `nameoff` `gb|X.1|KCNA`,
  `gb|X.1|`; `nameon` `gb|X.1|`, `gb|X.1|KCNB`; `embname` `gb|X.1|KCNA`, `emb|X.1|KCNA`; `dbjnames`
  `gb|X.1|KCNA`, `dbj|X.1|KCNB`; `reft` `gb|X.1|`, `ref|X.1|`; `refnames` `ref|X.1|NA`, `ref|X.1|NB`;
  `spnames` `sp|X.1|NA_HUMAN`, `sp|X.1|NB_HUMAN`; `unver` `gb|X|KCNA`, `gb|X|KCNB`; `three` `gb|X.1|KCNA`,
  `gb|X.1|KCNB`, `gb|X.1|KCNB`; `nameback` `gb|X.1|KCNA`, `gb|X.1|KCNB`, `gb|X.1|KCNA`; `ncase`
  `gb|X.1|KCNA`, `gb|X.1|kcna`; `emb` `gb|X.1|`, `emb|X.1|`; `fxhash` (2026-12-24, the reader's handle store)
  `gb|X.1|ppn________________________________________0s3a1vys__________`,
  `gb|X.1|ppn________gn3pyic8avzdu2x1________________y2z__7_l__________`: two names whose handle keys
  (`seqid::mask_handle::mask_handle_key`) share their 64-bit `FxHash` (rustc-hash 2.1.4 `hash_bytes`: the
  names differ in the key's third 16-byte block, and in the fifth by the difference that the third left in
  the hash's state, which cancels it), the letters of `names` (X = `KCW99999`).
- Added 2026-12-25 (review 5 of the item): `embwgs` (`qn_embwgs.fna`) `gb|JAAAAA010000001.1|`,
  `emb|JAAAAA010000001.1|`, a WGS accession (a prefix of six letters), which does not pack, so `gb|` and `emb|`
  are two handles, the letters of `names`; `long` (`qp_long.faa`, `qn_long.fna`) `gb|X.1|KCNA`, `gb|X.1|KCNB`
  with the letters of `names`' records 2 and 1 (the second record the longer: read as a repeat of the first,
  its letters would pass the first's end); `rpsnames` and `rpsreft` (`qp_rps*.faa` for rpsblast, `qn_rps*.fna`
  for rpstblastn, against `../rps/rps_mini`) the ids of `names` and `reft`, record 1 the fragment of the
  profile `gnl|CDD|101` (`YP_009220601.1` residues 1-190 of `../../fasta/WSSV.faa`), record 2 that of
  `gnl|CDD|102` (`YP_009220529.1` residues 301-480; 180 aa, so read in record 1's letters it hits 101), the
  nucleotide files each residue as one codon (`../q1c/make_q1c_inputs.py`'s `CODON`).
- Added 2026-12-26 (review RVPPN F2): `dbnameoff` (`qp_dbnameoff.faa`, `qn_dbnameoff.fna`) and `dbreft`
  (`qp_dbreft.faa`) are `nameoff` and `reft` with the accession `KCW91010.1`, which the database sequence
  `gb|KCW91010.1|` of `../kb12c/kcp` and `kcn` also has: NCBI searches record 2 with its own letters and shows
  that sequence as the query that holds its handle (record 2 of `dbnameoff`, record 1 of `dbreft`). BLASTN and BLASTP
  show it as itself (exceptions #2700 and #2709): rows `db.ppn.bn.dbnameoff.db.f0`, `db.ppn.bp.dbnameoff.db.f0` and
  `db.ppn.bp.dbreft.db.*` hold NCBI's run with other ids for the queries (`ncbi-own`).
- `girep` (`qp_girep.faa`) `gi|77|gb|X.1|`, `gb|X.1|`, `gb|X.1|` and `girepin` (`qp_girepin.faa`) its records 1
  and 3: records 2 and 3 repeat record 1 by its second id (record 2 is read past record 1's end), and NCBI's
  warnings name them by their own id (`KCW99999`) with record 1's title.
- `s.faa`, `s.fna`: `lcl|s_kcb9` and `lcl|s_kcw`, the letters of `kcb9` and `KCW91010.1`.

NCBI BLAST+ 2.17.0 reads record 2 as a Bioseq of its own (its own letters) in every shape but `ncase` and
`emb`, whose two ids are one Seq-id handle (the name without case; `gb|` and `emb|` of an accession that packs
share the GenBank tree); a record 3 repeats the first earlier record with its handle. Each record is in one
query batch with the records before it (with `-db` and no outfmt 5, NCBI's scope holds one batch).
- Added 2026-12-30: `embthenname` (`qn_embthenname.fna`) `emb|CP000001.1|` (128 letters), `gb|CP000001.1|NAMEY` (457
  letters), and its `-subject` record `sn_embthenname.fna` (found by line RG-F3).
- Added 2026-12-30, the three cases where NCBI BLAST+ searches the second query in the first one's letters and LOSAT in its
  own (`PD-LOSAT-NCBI-DEFECTS #2558`); the row of each is compared with NCBI's run of a near input: `dust` (`qn_dust.fna`)
  the letters of `names`, the first record with 60 `A` at its end, near: one query a batch; `untitled` (`qp_untitled.faa`)
  `gb|X.1|KCNA` without a title, `gb|X.1|`, near: `untitlednames`, whose second record is `gb|X.1|KCNB`; `names` with one
  query a batch and `sp_keptfind.faa` (the letters of `s.faa`, those of `s_kcb9`, which the first query alone hits, as
  `gb|X.1|KCNB`), near: `keptnear`, the same queries against `s.faa`.
- Added 2026-12-31, the joined reports of `psiblast` and `deltablast` with `-db` in 13 to 16, NCBI's bytes (also read by
  `../../psiblast_query_names.rs`): `heldnext` and `heldthird` have the letters of `three`, the third query as `lcl|ppnnext`
  and as `lcl|kcb9`, the id of a record of `../kb12c/kcp`; `heldown` is the first two records of `three` as `gb|KCW91010.1|`,
  the id of a record of `kcp`, and `gb|KCW91010.1|KCNB`.
- Added 2027-01-02: `triple` and `tripleb`, three queries of one accession: the letters of `names` 1, its first 150 letters, and
  `names` 2, as `gb|KCW99999.1|KCNA`, `gb|KCW99999|`, `gb|KCW99999.1|KCNB` and as `gb|KCW99999.1|KCNA`, `gb|KCW99999.1|KCNB`,
  `gb|KCW99999|`.
- Added 2027-01-02: `pdbchain`, the letters of `names` as `pdb|1ABC|A` and `pdb|1ABC|`.
