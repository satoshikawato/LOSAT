- Date: 2026-12-09
- Entry: on 2026-12-09 line PS item PS-FQB wrote the sequence that NCBI's scope finds as a query in psiblast's and
  deltablast's PSSM searches too: psiblast with `-in_pssm` (by the PSSM query's own ids, not only by its generated id),
  psiblast's rounds after the first and deltablast's rounds that search a PSSM (by the ids of the query that
  `-parse_deflines` reads), and in the PSSM that a round makes (the next round's, and that of
  `-save_pssm_after_last_round`, `-out_pssm` and `-out_ascii_pssm`), which reads the found query's letters for that
  sequence as NCBI's does (`psi_pssm_input.cpp:409-451`); LOSAT refused these runs before. Decisions PS-FQB-1 (the
  writers of a PSSM search take every find, as those of a search that makes no PSSM; an `-in_pssm` whose PSSM query has
  iupacaa letters in lower case stays refused), PS-FQB-2 (one rule for the found query's letters in a PSSM, for its own
  and its generated id, in place of a refusal after the round's report) and PS-FQB-3 (two cases stay refused and are
  their own items, started after this one: a psiblast `-query` whose database load throws with outfmt 15 and 16, and
  a found sequence whose database load throws in a call that makes a PSSM with outfmt 13 to 16, made after NCBI drops
  the queries from its scope, where NCBI writes the catch of that Hit and LOSAT's rounds do not yet: the check keeps
  the refusal it had for finds in such a call, for that sequence alone; deltablast's calls that make no PSSM write it
  differently from NCBI, as before), Owner-delegated, standing instruction 2026-09-29, restated
  2026-10-07

## Database search: psiblast's and deltablast's PSSM searches of a sequence that NCBI's scope finds as a query (`PD-LOSAT-DATABASE-SEARCH #PENDING`)

The rule 2 sentences of the main file that limit the found query of psiblast and deltablast to runs that make no PSSM
("psiblast's in a one-round run of a FASTA query that makes no PSSM, and deltablast's where the call makes no PSSM";
"psiblast's `-in_pssm` and psiblast's rounds after the first ... for the generated id (the PSSM query's) alone";
"psiblast's and deltablast's next PSSM where the found letters differ keep the refusal") now hold for every round of
psiblast and deltablast: the reports write the found query (its ids, title, length and letters, as NCBI's scope holds
it: for `-in_pssm` the PSSM's query, `psiblast_app.cpp:535-537`), and the PSSM made of the round reads its letters for
that sequence. What stays refused: two queries of one batch with that id (decision XT-X7-2g of line RG-XT), an
`-in_pssm` whose PSSM query has iupacaa letters in lower case, a psiblast `-query` whose database load throws
with outfmt 15 and 16, and, until its own item (started after this one) writes it, a found sequence whose database
load throws in a call that makes a PSSM, with outfmt 13 to 16 (NCBI writes that Hit with its id, length and scores
after it dropped the queries from its scope; decision PS-FQB-3). deltablast's calls that make no PSSM write that case
differently from NCBI, as before. Rows `db.fqb.*` (psiblast and deltablast) and the rows that
were refusals before (`db.dl.pd.clash.it2.6i`, `db.dl15b6.r.nzp.first.it0.15` and `.16`, `db.ps.q1.in.pd.q1db.0`,
`db.ps.q1b.rej.sp.6`, `db.ps.q1b.rej.sp.pd.0`) hold NCBI 2.17.0's bytes; rows `db.fqb.qa.it2.15.reject`,
`db.fqb.dl.qa.it2.14.reject` and `db.fqb.dl.qab.it2.15` hold the refusal of decision PS-FQB-3.
