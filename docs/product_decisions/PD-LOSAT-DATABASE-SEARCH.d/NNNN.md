- Date: 2026-12-30
- Entry: two database sequences next to each other in a query's hits, whose Seq-align ids NCBI BLAST+ 2.17.0 takes for
  one sequence without their being copies of one record, are written as NCBI writes them, in one hit, where LOSAT refused
  the search (line WQA item D63-presort-join); decision Owner-delegated, standing instruction 2026-09-29, restated
  2026-10-07; principles P2 and P3; rejected: keeping the refusal as a known difference

## Database search: hits next to each other whose ids match (`PD-LOSAT-DATABASE-SEARCH #NNNN`)

This replaces, in the main file, the sentence "Other sequences whose Seq-align ids `Match` are refused below" and the row
"Following hits of a query whose Seq-align ids `Match` but that are not copies of one record" of the table of refusals,
and in `PD-LOSAT-NCBI-DEFECTS` the known difference "Following hits whose ids NCBI takes for one sequence, other than
copies of one record".

NCBI compares Seq-align ids with `CSeq_id::Match`: `pdb|1ABC|` (a blank chain) matches `pdb|1ABC|A`, `gb|X|` matches
`gb|X.1|`, `gb||LOCUSB` matches `emb|AB000001|LOCUSB`. `Match` is not transitive, and NCBI's writers compare in two ways:

| NCBI's writer | Compares a Seq-align's id with |
| --- | --- |
| outfmt 0 to 4 (description table, alignments) and the cut to `-max_target_seqs` of PSIBLAST and DELTABLAST, and of RPS-BLAST and RPSTBLASTN over several volumes | the one before it |
| outfmt 5 and 13 to 16 (the `Hit`s), tabular `qcovs` and, in BLASTN, `qcovus` | the first one of the hit |

LOSAT compares as NCBI does in each, for database sequences and for `-subject` records read with `-parse_deflines`, with
one rule for every program (`report::x_pairwise_par::hit_continues` for the first row, `report::blast_xml::hit_ranges`
for the second). Each alignment of a joined hit shows the letters of its own sequence. Of three sequences whose ids match the one
before but not all the first, outfmt 0 can show one hit where XML and JSON have two.

Still refused, with the sequence named (`common::database::check_joined_hits`): a joined hit one of whose sequences has
an id that NCBI's lookup gives another sequence for, whose definition lines lack it, so that NCBI's scope has no Bioseq
for it (`pdb|1ABC|` stored after `pdb|1ABC|A`). It is a known difference: NCBI writes a result (exit status 0) that LOSAT
does not reproduce. LOSAT refused it before too. Rows `db.kb12i.blastp.pv4.f0s2` and `.f0s4`,
`db.kb12i.{blastn,tblastn,tblastx}.nv4.f0s2`, `db.kb12i.blastx.pv4.f0s2`, `db.d63pj.blastp.t3.db.*`.

Rows: `db.d63pj.*` (`tests/db_search/d63pj/README.md`), and the rows `db.id.*.joined.*`, `db.id.on.*`, `db.sortjoin.*.hs.*`,
`.hq.0`, `.so.16`, `.pf1.held.6.qcov`, `.pf1.end.sp2.0`, `.end.one.nd2.0` and `db.sh1ids.psiblast.phi.join.*`, which were
rejections and are now NCBI's bytes.
