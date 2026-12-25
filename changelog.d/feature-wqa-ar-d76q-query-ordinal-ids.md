- The search programs (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast` and `deltablast`) now search a
  query named `gnl|BL_ORD_ID|<n>` when the subjects come from `-subject`, and write NCBI BLAST+ 2.17.0's output for
  it, where LOSAT refused it in every run. The same holds for the PSSM query of `psiblast -in_pssm` and
  `tblastn -in_pssm` and for the master sequence of `psiblast -in_msa` beside `-subject`. NCBI BLAST+ shows such a
  query as a general id of its own: under `-parse_deflines`, `qseqid` `gnl|BL_ORD_ID|7`, `qacc` and `qaccver`
  `BL_ORD_ID:7`, and `Query= BL_ORD_ID:7` in outfmt 0; beside an accession, the accession. The library and LOSAT Web
  read such a query as the command line does. With `-db` (and in `rpsblast` and `rpstblastn`), such a query is still
  refused.
