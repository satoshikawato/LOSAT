- Database search reports (`blastp`, `blastn`, `tblastx`, `rpsblast`, `psiblast`, `deltablast`):
  when a database sequence's Seq-align id is found as a query in the reporting batch's scope (by its
  own `-parse_deflines` id without `-query_loc`, by its generated `lcl|Query_N` or PSSM query id,
  or weakly where NCBI's pair rule holds), tabular formats (`-outfmt 6`, `7`, `10`, `20`), organism
  reports (`-outfmt 18`), and BLASTN/TBLASTX SAM (`-outfmt 17`) now write the found query's ids,
  length, `N/A` title and taxonomy, and aligned rows and counts of its letters as NCBI BLAST+ does
  (for `rpsblast`, `psiblast -in_pssm`, later `psiblast` rounds, and rounds that build a PSSM, for
  generated ids alone; `PD-LOSAT-NCBI-DEFECTS` 1.147). Found-query letter storage skips allocation
  when no output format reads found letters, and `FoundShown`'s integer-keyed maps use `FxHash` so
  found-heavy runs stay below base instruction counts.
