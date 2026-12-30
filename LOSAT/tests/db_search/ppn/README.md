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
  that sequence as the query that holds its handle (record 2 of `dbnameoff`, record 1 of `dbreft`).
- Added 2026-12-26 (ws run 21 of the item; `KCW91010.1`, the letters of `dbnameoff`): `dbnames`
  (`qp_dbnames.faa`) `gb|X.1|KCNA`, `gb|X.1|KCNB`; `dbrefname` (`qp_dbrefname.faa`, `qn_dbrefname.fna`)
  `ref|X.1|`, `gb|X.1|KCNA`; `dbnameref` (`qp_dbnameref.faa`) the reverse. With one query a batch (psiblast,
  or `BATCH_SIZE=1`) and outfmt 5, NCBI's scope of the run keeps what the first report found for the sequence:
  record 1, also where record 2 joins the scope later. Where record 2 holds the sequence's own handle
  (`dbnameoff`), NCBI then searches record 1's letters in its place and shows it as record 1 (rows
  `db.ppn.*.dbnameoff.db.*f5`). `dbgi` (`qp_dbgi.faa`) `gb|X.1|KCNA`, `gi|77|gb|X.1|`, `gb|X.1|`: record 2, whose
  Seq-loc id is its gi, is read in its own letters there, record 3 as record 1.
- Added 2026-12-26 (the wider probe of ws run 22's red cell; `KCW99999.1`): `girep` (`qp_girep.faa`)
  `gi|77|gb|X.1|`, `gb|X.1|`, `gb|X.1|` with the letters of `dbgi`'s records 2, 1 and 2, and `girepin`
  (`qp_girepin.faa`) its records 1 and 3: records 2 and 3 repeat record 1 by its second id (record 2 is read
  past record 1's end), and NCBI's warnings name them by their own id (`KCW99999`) with record 1's title.
- Added 2026-12-27 (review RVPPNW G1, BLASTN's DUST, on by default): files whose record 1 holds letters that DUST
  masks (a run of `AT`). `dust` (`qn_dust.fna`) `gb|X.1|KCNA`, `gb|X.1|`, `gb|X.1|KCNB` (X = `KCW91010`);
  `dustkept` its records 1, 3 and 3 (the last shorter); `dustlate` `gb|X.1|KCNA`, then `gb|X.1|` with the masked
  letters, whose synonym `gb|X.1|KCNA` is another Bioseq's (NCBI's warning 1202.17). `dustpairs` (`qn_dustpairs.fna`) twelve pairs of an accession a pair, in no database: record a the first
  letters of `kcb9` with the masked run, record b the shorter first letters of `KCW91010.1`, in one of BLASTN's first
  batches (5,000 letters). NCBI's DUST maps record a's masks with the synonyms of its Bioseq, which binds every
  Seq-id of the scope with the same tree, accession and version (or none) that nothing has looked up yet to it:
  record b is then read as record a, but for `gb|` and `ref|` and for two versions; with `-dust no` each is itself.
- Added 2026-12-27 (review RVPPNW G3): `dbsame` (`qp_dbsame.faa`) `gb|KCW91010.1|` twice, the second record shorter.
- Added 2026-12-27 (review RVPPNW G6 and P1): `beside` (`qp_beside.faa`) `sp|Q9ZZZ1|QZ2_HUMAN`, `sp||QZ1_HUMAN`, and
  `besidelate` these and `sp|Q9ZZZ1|QZ3_HUMAN`, the first 100, 110 and 90 letters of `sp|Q9ZZZ1|QZ1_HUMAN` of the
  database `sp` (`sp.faa`: random letters, Python `random.Random(20261227)`; NCBI BLAST+ 2.17.0 `makeblastdb -in
  sp.faa -dbtype prot -parse_seqids -blastdb_version 4 -title "ppn sp" -out sp`).
- Added 2026-12-27 (review RVPPNY H4): `dustloc` (`qn_dustloc.fna`) `gb|KCW91010.1|`, the masked letters of `dust`'s
  record 1, and `gb|KCW91010.1|KCNA`, the letters of its record 2, against the database `loc` (`loc.fna`:
  `gb|KCW91010.1|LOCX` with those masked letters; NCBI BLAST+ 2.17.0 `makeblastdb -in loc.fna -dbtype nucl
  -parse_seqids -blastdb_version 4 -title "ppn loc" -out loc`): record 2 is read as record 1, and is still a Bioseq
  with a handle of its own.
- Added 2026-12-27 (review RVPPOC N1 and the fuzz of ws run 23), the letters of `dbgi`'s records: `ginameoff`
  (`qp_ginameoff.faa`) `gi|77|gb|KCW91010.1|KCNA`, `gi|77|gb|KCW91010.1|`; `gisplit` (`qp_gisplit.faa`)
  `gi|77|gb|KCW99999.1|KCNA`, `gi|78|gb|KCW99999.1|KCNB`, `gi|77|gb|KCW99999.1|KCNB`. The last record of each
  repeats record 1: the reader looks up its Seq-loc id alone, the gi, whatever record holds its other id.
- Added 2026-12-27 (reviews RVPPOC and RVPPOE), the letters of the `gb|KCW91010.1|` and `lcl|kcb0` records of
  `../x76/kcp.fa` and `kcn.fa`: `subapart` (`qp_subapart.faa`) `gb|X.1|KCNA` with those of `kcb0`, then `gb|X.1|` with
  its own; `subdisplong` (`qp_subdisplong.faa`) the same ids with the letters exchanged, and `subdisp`
  (`qp_subdisp.faa`) with record 2's first 100 letters alone, so that it is the shorter one, against `sgi.faa` (`gi|5|gb|X.1|`,
  `lcl|kcb0`); `giname` (`qp_giname.faa`, `qn_giname.fna`) `gi|77|gb|X.1|NMA`, `gi|77|gb|X.1|`, one title and the same
  letters; `handrep` (`qn_handrep.fna`) `gb|X.1|KCNA`, `gb|X.1|`, `gb|X.1|` (all, letters 1 to 300 and 31 to 240). With `KCW99999.1`: `dusttwo` (`qn_dusttwo.fna`) `gb|X.1|KCNC`,
  the masked letters of `dustlate`'s record 2, and `gb|X.1|KCNA`, those of its record 1 with thirty `AT` from letter
  121; `dustrange` (`qn_dustrange.fna`) the records of `dustlate`.
- Added 2026-12-27 (review RVPPOF), each query file with its `-subject` file of random letters: `subafter`
  (`qn_subafter.fna`, against `../x76/kcn.fa`) `lcl|a`, letters 1 to 300 of `gb|KCW91010.1|`, then `gb|KCW91010.1|KCNA`
  and `gb|KCW91010.1|` with 100 and 200 random letters; with `KCW99999.1`: `subdust` (`qn_subdust.fna`,
  `ssubdust.fna`) `gb|X.1|KCNB`, `gb|X.1|` that ends in thirty `AT`, `gb|X.1|KCNA` for `gi|5|gb|X.1|KCNA`; `subgi`
  (`qn_subgi.fna`, `ssubgi.fna`) `gi|77|gb|X.1|NMA` and `gi|77|gb|X.1|` with other titles and letters, and a query that
  finds the record; `subrep` (`qn_subrep.fna`, `ssubrep.fna`) `gb|X.1|`, `lcl|r` twice, and such a query; `subunseen`
  (`qp_subunseen.faa`, `ssubunseen.faa`, `qn_subunseen.fna`, `ssubunseen.fna`) `gb|X.1|KCNA` and `gb|X.1|`, which find
  nothing, and a query of the other record; `sublate` (`qn_sublate.fna`, `ssublate.fna`) `lcl|a`, the letters of the
  record `lcl|o`, then `gb|X.1|KCNA` and `gb|X.1|` with random letters, none of which finds the record `gb|X.1|`.
- Added 2026-12-27 (review RVPPOF, the types gb, emb and dbj of one accession prefix, number of digits and version):
  `types` (`qp_types.faa`) `lcl|o0`, letters 1 to 100 of `gb|KCW91010.1|`, `gb|KCW91010.1|` and `gi|7|gb|KCW91010.1|KCNB`
  with 60 and 40 random letters, and `emb|KCW91010.1|` with the accession's own 120; `typesinfo` (`qp_typesinfo.faa`)
  the same with the last id `emb|KCW91009.1|`; `typesrec` (`qp_typesrec.faa`, `stypesrec.faa`) `gb|KCW99999.1|KCNA` and
  the longer `gb|KCW99999.1|` for the record `gb|KCW99999.1|KCNA|emb|KCW99998.1|`; `typesub` (`qp_typesub.faa`,
  `stypes.faa`) `gb|KCW91010.1|KCNA`, letters 1 to 100 of the record `emb|KCW91010.1|`, and `gb|KCW91010.1|`, letters 21
  to 100 of the record `lcl|kcb0`.
- Added 2026-12-27 (review RVPPOG), of the same kind: `typescut` (`qp_typescut.faa`) `lcl|o0` of `types`,
  `gb|KCW99999.1|KCNA` and `gb|KCW99999.1|` with 30 and 90 random letters, record 3 of `types` as
  `gi|7|gb|KCW99999.1|KCNB`, and the letters of its record 4 as `emb|KCW91009.1|`; `typesdust` (`qn_typesdust.fna`)
  `emb|KCW91009.1|KCNA`, letters 1 to 150 of `gb|KCW91010.1|` of `../x76/kcn.fa` and thirty `AT`, and
  `gi|7|gb|KCW91009.1|KCNC` with 80 random letters.
- Added 2026-12-27 (review RVPPOJ), the letters of `giname`'s records, or of `gb|KCW91010.1|` and `lcl|kcb0` of
  `../x76/kcp.fa` one after the other (`...two`): `ginamerc` (`qn_ginamerc.fna`) and `ginametwo` (`qp_ginametwo.faa`)
  with `giname`'s ids; `gipair`, `gipairrc` (`qn_gipair.fna`, `qn_gipairrc.fna`) and `gipairtwo` (`qp_gipairtwo.faa`)
  `gi|77|gb|X.1|NMA`, `gi|77|gb|X.1|NMB`; the letters of `...rc` are the reverse complement; `gipairthird`
  (`qn_gipairthird.fna`) `gipair`'s ids with 300 random letters, then `lcl|third` with `gipair`'s. Of random letters
  and types mixed as above: `typeshole` (`qp_typeshole.faa`) `lcl|o0` of `types`, `gb|KCW99999.1|KCNA`,
  `gb|KCW99999.1|`, `gi|5|gb|KCW99990.1|K1`, `lcl|f`, `gb|KCW99990.1|`, `gi|5|gb|KCW99990.1|` and the last record of
  `typescut`; `typesone` (`qp_typesone.faa`, `stypesone.faa`) and `typesby` (`qp_typesby.faa`, `stypesby.faa`) and
  `typeslate` (`qp_typeslate.faa`, `stypeslate.faa`; `.fna` the same proteins back-translated), a
  query file and its `-subject` file each.
- 2026-12-27, review RVPPOL, of the letters of `KCW91010.1`: `gititle` (`qp_gititle.faa`, `qn_gititle.fna`)
  `giname`'s ids with two titles; `subsecond` (`qp_subsecond.faa`) `lcl|z0` of 40 random letters, then
  `gb|KCW91010.1|KCNA` of the first 80 and `gb|KCW91010.1|` of all; `cutwith` (`qn_cutwith.fna`) four parts under
  `gi|6|gb|KCX99999.1|`, `gb|KCX99999.1|KCNA`, `gi|6|gb|KCX99999.1|KCNB` and `gi|5|emb|KCX99998.1|`. Of random
  letters: `gipairapart` (`qp_gipairapart.faa`, `sgipairapart.faa`), a query with `gipair`'s ids and a record of its
  two ends about other letters.
- 2026-12-27, a random run: `typesloop` (`qp_typesloop.faa`), the letters of `KCW91010.1` under `ref|KCW91010.1|` and
  `emb|KCW91010.1|`, then 110 random letters under `gi|77|gb|KCW91010.1|`.
- 2026-12-27, review RVPPON: of random letters and types mixed `typesafter` (`qn_typesafter.fna`, `stypesafter.fna`)
  and `typesrep` (`qp_typesrep.faa`, `stypesrep.faa`; `.fna` the same proteins back-translated);
  `gipairafter` (`qp_gipairafter.faa`) `lcl|third` with `gipairapart`'s letters, then `gipairapart`.
- 2026-12-28, fact check RVPPNDOC and the fuzz: `subsam` (`qn_subsam.fna`) `dbnameoff` with `gi|5|` before the
  second Seq-id; `subsamgi` (`qn_subsamgi.fna`) `gi|5|gb|KCW91010.1|KCNA` and `gi|5|gb|KCW91010.1|`, the letters of
  `dbnameoff`'s record 2 and the first 400 of its record 1; `subtpg` (`qn_subtpg.fna`) `dbnameoff` as
  `tpg|KCW91010.1|` and `emb|KCW91010.1|`; `subdustkept` (`qn_subdustkept.fna`) `gb|KCW91010.1|KCNA` of `dbnameoff`'s
  record 2, `gb|KCW91010.1|KCNB` of the first 300 letters of its record 1 and thirty `AT`, `gb|KCW91010.1|` of the first
  400; `subsame` (`qp_subsame.faa`) `typesub` as `emb|KCW91010.1|` and
  `dbj|KCW91010.1|`.
- 2026-12-28, review RVPPOR F2: `subcut` (`qp_subcut.faa`) `gi|5|gb|KCW91010.1|KCNA`, the letters of `typesub`'s two
  records one behind the other, and `gi|5|emb|KCW91010.1|`, its letters 31 to 120; `ssubcut.faa` `lcl|t`, letters 1 to 170 of
  record 1, `lcl|o`, the first record of `../x76/kcp.fa`, and `gb|KCW91010.1|`, letters 41 to 152 of record 1: a hit on
  `lcl|t` comes before the one on `gb|KCW91010.1|`.
- 2026-12-28, the types where the output writes none: `ty` (`qp_ty.faa`, `s_ty.faa`) `gi|6|gb|KCW99999.1|` twice, random
  letters and their letters 151 to 310, for `lcl|t`, letters 91 to 300, `emb|KCW99999.1|`, letters 101 to 300 with four in
  ten changed, and `lcl|o`; `qn_typesinfo.fna` the proteins of `typesinfo` back-translated; `typesgi` (`qp_typesgi.faa`)
  those of `typesinfo` under `gi|6|gb|KCX99999.1|`, `gi|7|gb|KCX99999.1|KCNB` and `gi|5|emb|KCX99998.1|`.
- `s.faa`, `s.fna`: `lcl|s_kcb9` and `lcl|s_kcw`, the letters of `kcb9` and `KCW91010.1`.

NCBI BLAST+ 2.17.0 reads record 2 as a Bioseq of its own (its own letters) in every shape (without letters that
BLASTN's DUST masks in record 1) but `ncase` and `emb`, whose two ids are one Seq-id handle (the name without case; `gb|` and `emb|` of an accession that packs
share the GenBank tree); a record 3 repeats the first earlier record with its handle. Each record is in one
query batch with the records before it (with `-db` and no outfmt 5, NCBI's scope holds one batch).

## Inputs of the P4 A/B (no manifest row reads them)

- `many_acc.fa`: 10,000 records with one accession Seq-id each, `gb|KCZnnnnn.1|` and
  `sp|Qnnnnn|Nnnnnn_HUMAN` in turn (nnnnn = the record's number from 00000), so that each adds a handle to
  the reader's store of its scope (`seqid::relation::QueryHandles`); `-db` without outfmt 5 holds one batch
  of them at a time, `-subject` all of them for the run, and blastn's megablast batch all 10,000 at once.
- `many_multi.fa`: 10,000 records `gi|N|gb|KCZnnnnn.1|` (N = 100000 + nnnnn), the reader's path of a record
  with several ids.
- `many_names.fa` (2026-12-24, review 4 of the item, F9): 10,000 records whose handles are longer, in turn
  `gb|KCZnnnnn.1|NnnnnnLONGLOCUSX` (a name of 16 letters, GenBank's longest LOCUS), `gb|KCZnnnnn.1|` with a
  name of 24 letters and `tr|A0A0Knnnnn|A0A0Knnnnn_HUMAN` (UniProt TrEMBL's form), the letters of `many_acc.fa`:
  a scope of the run (`-subject`) keeps each form through the search.
- Each record holds 12 random letters of `ACGT`, which blastp and blastn read alike (Python
  `random.Random(20261223)`, `many_acc.fa` first). NCBI BLAST+ 2.17.0 reads both files without a message
  (blastp `-db ../kb12c/kcp` and `-subject s.faa`, blastn `-db ../kb12c/kcn`; `-parse_deflines`, exit 0), and
  `many_names.fa` too (blastn `-subject s.fna`, blastx `-subject s.faa`).
- Added 2026-12-28 (#2186 joined with #2244): `dustskip` (`qn_dustskip.fna`) `gb|KCW91010.1|KCNZ`, 40 random bases, which
  `-query_loc 60-900` skips, then the records of `dust`: DUST binds the sequence's id to the first searched query, the scope's
  second record.
- Added 2026-12-28 (the scope's log, `seqid::scope_log`; letters of `dust`'s records, X = `KCW91010`): `dustgi`
  (`qn_dustgi.fna`) `gi|77|gb|X.1|`, then `gb|X.1|KCNB`, both with the masked letters; `dustrec` (`qn_dustrec.fna`)
  `gb|X.1|KCNA`, then `gb|X.1|KCNC` with the masked letters, for the `-subject` record `gb|X.1|KCNB` of
  `sn_dustrec.fna` (record 1's letters), whose handle exists before the queries.
- Added 2026-12-28 (fuzz case dust1 223), for the sequence of `kb12e/dust_gbgi`: `dustline` (`qn_dustline.fna`)
  `gb|AB123456.1|NMX`, its bases 181-380 and thirty `AT`, and `gb|AB123456.1|`, its bases 421-620; `dustline.skip`
  (`qn_dustline_skip.fna`) `gb|AB123456.1|`, 10 bases, which `-query_loc 15-500` skips, the first of `dustline`, and
  `lcl|rep`, the sequence's bases 481-660. `dustlinegi` (`qn_dustlinegi.fna`) `dustline` with `gi|1234|` before the
  second Seq-id; `dustlineonlygi` (`qn_dustlineonlygi.fna`) `dustline` with the second record as `gi|1234`, then
  `gb|AB123456.1|`, the sequence's bases 481-660.
- Added 2026-12-28 (review RVD2 V10), for the sequence `gb|KCW91004|` of `kb12c/kcn`: `dustvers` (`qn_dustvers.fna`)
  `gb|KCW55555|`, 120 random bases, `gb|KCW91004.2|`, the sequence's bases 1-240, and `gb|KCW91004.1|`, its bases 101-360
  and twenty `AT`; `dustversctl` (`qn_dustversctl.fna`) `dustvers` with `lcl|o` as the first Seq-id.
- Added 2026-12-28 (fuzz cases st2 356, 462, 602): `dustverssub` (`qn_dustverstwo.fna`) `gb|KCW91004.2|` and `gb|KCW91004.1|`
  of `dustvers`, both with twenty `AT`, for the `-subject` records of `sn_dustvers.fna`: `gb|KCW55555|` of `dustvers`, whose id
  makes the handle `gb|KCW91004|`, and `lcl|s`, the sequence's bases 1-360.
- Added 2026-12-28 (the reports in the scope's log, `report::lookup_order`; X = `KCW99999`, in no database): `ntoff`
  (`qn_ntoff.fna`) the letters of `dbnameoff` as `gb|X.1|KCNA` without a title and `gb|X.1|`; `ntoffmid` (`qn_ntoffmid.fna`)
  those with `lcl|m`, 120 random bases, between them. `ntrec` (`qn_ntrec.fna`) the same letters as `gi|7|gb|KCW55555|` and
  `gb|X|` (its first 300 alone: the record is as long), for the `-subject` record `gb|X.1|KCNA` without a title (`ssubnt.fna`: `lcl|s_kcw`'s letters, then `lcl|o` with
  `lcl|s_kcb9`'s), `ntrecctl` for the record with a title (`ssubntctl.fna`). `ntload` (`qn_ntload.fna`) `lcl|z`, the letters of
  the sequence `gb|KCW91004|` of `kb12c/kcn`, then those of `ntoff` as `gb|X.1|KCNA` without a title and `gb|X|`; `ntloadctl`
  (`qn_ntloadctl.fna`) with 120 random bases for `lcl|z`. `dustversld` (`qn_dustversld.fna`) `lcl|z` of `ntload`, then the second
  and third records of `dustvers`.
- Added 2026-12-29 (review RVS2 W7): `archlist` (`qn_archlist.fna`) `lcl|a`, 360 random bases, `gb|KCW91005.1|`, its first
  180 and twenty-four `AT`, and `gb|KCW91005.2|`, its first 240, for the `-subject` records of `sn_archlist.fna`: the last two
  queries and `gb|KCW91005|`, `lcl|a`'s bases; `archlistctl` (`qn_archlistctl.fna`, `sn_archlistctl.fna`) with the `AT` on
  `gb|KCW91005.2|` instead.
- Added 2026-12-29 (review RVS2, fuzz case v1 376), for the sequence `gb|KCW91004|` of `kb12c/kcn`: `dustweak`
  (`qn_dustweak.fna`) `gb|KCW91004.1|`, its bases 1-300 and twenty-four `AT`, and `gb|KCW91004.1|KCNA`, its bases 1-240.
- Added 2026-12-29 (review RVS3): `subcopy` (`qn_subcopy.fna`) `gb|KCW91012.1|KCNA`, `lcl|a`, 360 random bases, and twice
  `gb|KCW91011.1|`, `lcl|a`'s first 180 and twenty-four `AT` with 120 more, for the `-subject` records of `sn_subcopy.fna`: that
  record and `gb|KCW91012.1|` with other letters. `subcopyname` (`qn_subcopyname.fna`) `gb|KCW91011.1|`, `lcl|a` and
  `gb|KCW91011.1|KCNA`, `lcl|a`'s last 180 with 90 more, which is the one record of `sn_subcopyname.fna`. `subcopyalias`
  (`qn_subcopyalias.fna`) `lcl|a`, 360 random bases, `gb|KCW91013.2|KCNB`, its first 150 and twenty-four `AT` with 120 more, which
  is the one record of `sn_subcopyalias.fna`, and `gb|KCW91013.2|`, 60 random bases and `lcl|a`'s first 180; `subcopynt`
  (`qn_subcopynt.fna`, `sn_subcopynt.fna`) without the title and the `AT` of that record.
- Added 2026-12-29 (review RVS3 item 4; random letters, Python `random.Random('ST3H found')`), the database `found`
  (`found.fna`, NCBI BLAST+ 2.17.0 `makeblastdb -in found.fna -dbtype nucl -parse_seqids -blastdb_version 4 -title "ppn
  found" -out found`): `gb|KCW88888.1|` with a second definition line `gb|KCW77777|`, `gb|KCW91004|` and
  `gb|KCW66666.1|KCNA`. `foundown` (`qn_foundown.fna`) the first sequence itself, `gb|KCW99999.1|KCNA` without a title and
  `gb|KCW99999|`, of other letters; `founddust` (`qn_founddust.fna`) the first sequence itself, `gb|KCW91004.1|` and
  `gb|KCW91004.2|`, the first and the last 90 bases of the second sequence, each with twenty-four `AT`; `foundownctl` and
  `founddustctl` with `lcl|z` as the first Seq-id. `foundname` (`qn_foundname.fna`) `lcl|z`, the third sequence's letters, then
  `ref|NP_000111.1|NMA` and `gb||KCNA|ref|NP_000111.1|NMB` without titles, and `ref|NP_000111.1|`, of other letters.
  `dustweaktwo` (`qn_dustweaktwo.fna`) `dustweak` with `ref|NP_000111.1|` before the first record's id.
- Added 2026-12-29 (review RVS4): `repgi` (`qn_repgi.fna`), for the sequence `gb|KCW91004|` of `kb12c/kcn`,
  `gi|5|gb|KCW91004.1|`, its bases 1-300, and `gi|5|gb|KCW91004.1|KCNA`, its bases 1-240. `foundload` (`qn_foundload.fna`)
  `lcl|z` and `gb|KCW88888.1|`, both the first sequence of the database `found`, then the last two records of `founddust`;
  `loadfound` (`qn_loadfound.fna`) with the first two the other way round. `subcount` (random letters, Python
  `random.Random('ST3I subcount')`; `qn_subcount.fna`) `gb|KCW55555|`, 945 bases, `gb|KCW99999.2|KCNB` without a title, 405, the
  first of the `-subject` records of `sn_subcount.fna`, `gb|KCW99999.2|`, 135 of its own, and `gb|KCW88888|`, 270; the other
  record is `gb|KCW88888.1|KCNA` without a title, which shares 135 bases with query 2. `subcountlong` (`qn_subcountlong.fna`)
  with 540 bases for the third query.
- Added 2026-12-29 (review RVS5 and fuzz cases; random letters, Python `random.Random('ST3J alone')`), the database `alone`
  (`alone.fna`, NCBI BLAST+ 2.17.0 `makeblastdb -in alone.fna -dbtype nucl -parse_seqids -blastdb_version 4 -title "ppn
  alone" -out alone`): `gb|KCW77777|`, `gb|KCW91004|`, `gb|KCW88888.1|` and `gi|6|gb|KCW55555|`. `alone` (`qn_alone.fna`) the
  first sequence itself, then `gb|KCW91004.1|` and `gb|KCW91004.2|`, the first and the last 90 bases of the second sequence,
  each with twenty-four `AT`; `alonename` with `gb|KCW77777|KCNA` as the first Seq-id, `alonesam` with the third sequence's
  letters in its first record. `punct` (`qn_punct.fna`) `gb|KCW55555|KCNA` without a title and `gb|KCW55555.1|` with the title
  `.`, for the last sequence. `subname` (`qn_subname.fna`) `ref||KCNA` and `gb|KCW99999.1|` with letters that DUST masks, for the
  `-subject` record `gb|KCW99999.1|KCNA` of `sn_subname.fna`. `samgi` (`qn_samgi.fna`) `gb|KCW99999.1|KCNA` with such letters and
  `gi|20|gb|KCW99999.1|`, for `sn_samgi.fna`; `samgilate` the two the other way round. `subgirec` (`qn_subgirec.fna`) `lcl|a`,
  `gi|6|gb|KCW99999.1|KCNB`, which is the first record of `sn_subgirec.fna`, and `gb|KCW99999.1|KCNB` with other letters.
  `listed` (`qn_listed.fna`, `qp_listed.faa`) `gb|KCW99999|`, the second record of `sn_listed.fna` and `sp_listed.faa`, behind
  `gb|KCW99999.1|`; `listedweak` (`qn_listedweak.fna`, `sn_listedweak.fna`) `gb|KCW99999.1|`, the second record behind
  `gb|KCW99999|`, and `lcl|b`. `skipids` (`qn_skipids.fna`, `sn_skipids.fna`) `gb|KCW99999.1|KCNB` and
  `gb|KCW99999.1||gb|KCW99999.1|KCNA`, 90 bases, which `-query_loc 100-270` skips. `subgititle` (`qn_subgititle.fna`)
  `gb|KCW99999.1|KCNA` with letters that DUST masks and `gi|22|gb|KCW99999.1|`, the record `gi|22` of `sn_subgititle.fna`.
  `repginames` (`qn_repginames.fna`) `repgi` with `KCNB` as the name of the first record.
- Added 2026-12-29 (random letters, Python `random.Random('ST3K otherid')`): `otherid` (`qn_otherid.fna`), for the sequence
  `gb|KCW91004|` of `alone` and the `-subject` record `ref|NP_000111.1|` of `sn_otherid.fna`, `gb|KCW91004.1||ref|NP_000111.1|`
  with letters that DUST masks, and `gb|KCW91004.1|KCNA|ref|NP_000111.1|`. `listedname` (`qn_listedname.fna`) `ref||KCNA` and
  `gb|KCW99999.1|`, for the record `gb|KCW99999.1|KCNA` of `sn_listedname.fna`; `listedtwo` (`qp_listedtwo.faa`)
  `gb|KCW99999.1|` and `gb|KCW99999|`, for `emb|KCW99999|NAMEA` of `sp_listedtwo.faa`.
- Added 2026-12-29 (random letters, Python `random.Random('ST3K lastids')`), the database `lastids` (`lastids.fna`, NCBI
  BLAST+ 2.17.0 `makeblastdb -in lastids.fna -dbtype nucl -parse_seqids -blastdb_version 4 -title "ppn lastids" -out lastids`):
  `gb|KCW77777|`, twelve sequences of one text with 90 local ids each, one with 101, and `gb|KCW91004|`. `lastids`
  (`qn_lastids.fna`) the first text and the twelve's, each with 60 letters more, then `gb|KCW91004.1|` and `gb|KCW91004.2|`, the halves of the last sequence,
  each with twenty-four `AT`; `lastidsmany` with the text of the sequence of 101 ids behind the first record. `typesfound`
  (`qn_typesfound.fna`) `lcl|a` and `emb|KCW99999.2|`, for the record `gi|7|gb|KCW99999.2|` of `sn_typesfound.fna` and
  `gb|KCW99999.2|` of `sn_typesarch.fna`.
- Added 2026-12-29 (random letters, Python `random.Random('ST3L')`): `qp_ntoff.faa` and `qp_ntoffmid.faa` are `qn_ntoff.fna` and
  `qn_ntoffmid.fna` translated in the first frame. `ntself` (`qp_ntself.faa`) `gb|KCW99999.1|KCNA` without a title, the first record
  of `sp_ntself.faa`, `lcl|m`, and `gb|KCW99999.1|`. `twolate` (`qp_twolate.faa`) `lcl|a`, and `gb|KCW99999.1|` twice, for the
  record `gb|KCW99999.1|` of `sp_twolate.faa`, whose first 90 residues `lcl|a` has. `pastrec` (`qn_pastrec.fna`) `lcl|a`, 120 bases,
  `lcl|b`, 60 others, and `gb|KCW99999.1|`, 240 others, for the record `gb|KCW99999.1|` of `sn_pastrec.fna`: `lcl|a`'s bases and 30 more.
- Added 2026-12-29 (review RVS3 N3; random letters, Python `random.Random('ST3H moved')`): `submoved` (`qn_submoved.fna`)
  `gb|KCW91014.1|`, 240 bases, which is the one record of `sn_submoved.fna`, and `gb|KCW91014.1|KCNA`, those bases between 60
  others on either side; `qp_submoved.faa` and `sp_submoved.faa` the proteins that the bases translate to.
- Added 2026-12-29 (review RVS6; random letters, Python `random.Random('ST3M')`): `pastown` and `pasthit` (`qn_pastown.fna`,
  `qn_pasthit.fna`) are `pastrec` with other letters in the last query: those of `lcl|a` and 120 more, and 120 before those of the record
  `lcl|o` of `sn_pastrec.fna`. `pasttwo` (`qn_pasttwo.fna`) `lcl|a`, 240 bases, and the last query of `pastrec` twice.
  `sp_ntother.faa`, for the queries of `ntself`, `gb|KCW99999.1|KCNA` with the first 60 residues of that query and 30 others, and
  `lcl|s`. `ntlate` (`qp_ntlate.faa`) `gb|KCW99999.1|` without a title, `lcl|m`, and `gb|KCW99999.1|KCNA`, for `lcl|s`, the first
  query's letters, and `gb|KCW99999.1|KCNA`, others, of `sp_ntlate.faa` (`sn_ntlate.fna`: one codon a residue); in `sp_ntlatehit.faa` that record holds 40 residues of
  the last query. `sp_ntoffself.faa`, for the queries of `ntoff`, the first of them and the first record of `s.faa`.
  `movedlate` (`qn_movedlate.fna`) `lcl|a`, the record of `sn_submoved.fna` and 60 bases more, and the queries of `submoved`.
- Added 2026-12-29 (random letters, Python `random.Random('ST3M gi')`; the nucleotide files hold one codon a residue): `gibound` (`qp_gibound.faa`,
  `qn_gibound.fna`) `gi|6|gb|KCW99999.1|`, `gi|5|gb|KCW99999.1|KCNA` without a title, `lcl|m` and `gb|KCW99999.1|`, for `lcl|s` of
  `sp_gibound.faa` and `sn_gibound.fna`. `latearch` (`qp_latearch.faa`, `qn_latearch.fna`) `lcl|m`, `gi|7|gb|KCW99999.1|` and `gb|KCW99999.1|KCNA`,
  the one record of `sp_latearch.faa` and `sn_latearch.fna`. `readyet` (`qp_readyet.faa`) `gi|7|gb|KCW99999|KCNB` and `gb|KCW99999.1|KCNA`,
  for `gb|KCW99999|` of `sp_readyet.faa`, whose first 50 residues are the first query's.
  `movedname` (`qn_movedname.fna`) the first and the last query of `movedlate`.
- Added 2026-12-30 (random letters, Python `random.Random('ST3M cut')`): `cutlater` (`qp_cutlater.faa`) `lcl|a`, whose letters hold those of both
  records of `sp_cutlater.faa`, and `gnl|DBX|5` twice with other letters, for the records `gnl|DBX|5` and `lcl|r`. `verlater`
  (`qn_verlater.fna`) `lcl|m`, `gb|KCW99999.1|` and `gb|KCW99999|KCNB`, the one record of `sn_verlater.fna`.
  `listagain` (`qp_listagain.faa`; `random.Random('ST3M again')`) `gb|KCW99999.1|` and `gb|KCW99999|` twice, the one record of `sp_listagain.faa`.
- Added 2026-12-30 (random letters, Python `random.Random('ST3N later')`; the nucleotide files hold one codon a residue; five segments a to e of 60
  residues): `repeatlater` queries `gb|KCW99999.1|` (a b), `lcl|m` (d) and `gb|KCW99999|` (c), records the last query and `lcl|s` (a); `repeatshown`
  the same with b c for the last query. `heldlookup` queries `gb|KCW99999.2|KCNA` without a title (a b) and `gb|KCW99999.2|` (a c), records `lcl|r` (a),
  `gb|KCW99999.2|` without a title (a d) and `lcl|q` (a). `typeshit`, `typesother`, `typesnamed` queries `dbj|KCW99999.1|` (`typesnamed`:
  `dbj|KCW99999.1|KCNA`) (a b) and `lcl|m` (c d), records `gb|KCW99999.1|` (c, e, a) and `lcl|r` (e, a, c). A file that no row reads is not kept.
- Added 2026-12-30 (random letters, Python `random.Random('ST3O found')`; segments a to e of 60 residues; the nucleotide files hold one codon a
  residue): `ntunshown` queries `gb|KCW99999.1|KCNA` without a title (a b) and `gb|KCW99999.1|` (a c), records `gb|KCW99999.1|KCNA` (e) and `lcl|r`
  (c). `ntrecord` queries `gb|KCW99999.1|` without a title (a b), `lcl|m` (b) and `gb|KCW99999.1|KCNA` (a c), records `gb|KCW99999.1|` (a d) and
  `lcl|r` (c); `sp_ntnamed.faa` `gb|KCW99999.1|KCNA` (e) and `lcl|r` (c) for the same queries. `movedpssm` queries `gb|KCW99999.2|KCNA` (a b c) and
  `lcl|m` (b e), records `gb|KCW99999.2|` (parts of a, d and b, 20 others, c) and `lcl|r` (e). `boundtwin` queries `gi|5|gb|KCW99999.1|` (a b),
  also the one record, and `gb|KCW99999.1|KCNA` without a title (b, 30 times AT, c).
- Added 2026-12-30 (random letters, Python `random.Random('ST3O titles')`; segments a to e of 60 residues; the nucleotide files hold one codon a
  residue): `recbind` queries `lcl|m` (a b) and `gb|KCW99999.1|` (c), records `gi|50|gb|KCW99999.1|KCNB` without a title (b c d) and `lcl|r` (c).
  `recordtype` queries `lcl|q` (a b) and `dbj|KCW99999.1|` (c d), records `gb|KCW88888|` (e) and `dbj|KCW99999|` (b d). `firstheld` queries
  `gb|KCW99999.1|KCNB` (a b), `gb|KCW99999.1|KCNA` (b), `lcl|m` (c) and the second again, records the second query and `lcl|r` (c).
- Added 2026-12-30: `twotypes` (`qn_twotypes.fna`) `gb|KCW91010.1|`, the letters of `dustloc`'s record 1, and `ref|KCW91010.1|`, the
  first 60 letters of its record 2, against the database `loc`.
- Added 2026-12-30 (random letters, Python `random.Random('ST3S listed')`; segments a to d of 60 residues; the nucleotide files hold one codon a
  residue): `listedown` queries `gb|KCW99999|` (a b), `gb|KCW99999.2|` (b) and `lcl|m` (a c), records `gb|KCW99999|` (b a) and `lcl|r` (d).
  `recsynonym` queries `gb|KCW99999.1|` (a b) and `lcl|m` (d), records `gi|50|gb|KCW99999.1|` without a title (b c) and `lcl|r` (d). `recbound`
  queries `gb|KCW99999|KCNA` (a, 25 times AT, b), `gb|KCW99999|` (b) and `lcl|m` (a c), records `gb|KCW99999|` (b a) and `lcl|r` (d).
- Added 2026-12-30 (random letters, Python `random.Random('ST3S late')`; segments a to d of 60 residues): `heldweak` queries
  `gi|5|gb|KCW99999.1|` (a b) and `gb|KCW99999.1|KCNB` (c d), records `gb|KCW99999.1|KCNA` (b d) and `lcl|r` (c).
- Added 2026-12-30 (random letters, Python `random.Random('ST3S untitled')`; segments a to d of 60 residues): `ntrepeat` queries
  `gi|5|gb|KCW99999.1|` (a b), `gi|5|gb|KCW99999.1|KCNB` without a title (c) and `gb|KCW99999.1|` (a c), records `lcl|r` (a c) and `lcl|r2` (b).
  `ntskipped` queries `gb|KCW99999.1|KCNA` without a title (c), `lcl|m` (a b c) and `gb|KCW99999.1|` (a b d c), records `sp_ntrange.faa` `lcl|r` (a)
  and `lcl|r2` (c b d a).
- Added 2026-12-30 (random letters, Python `random.Random('ST3T samrepeat')`; segments a to d of 90 bases): `samrepeat` queries
  `gi|5|gb|KCW99999.1|KCNA` (a b), `gb|KCW99999.1|KCNB` (c d) and the first again, record `lcl|r` (a b c d).
