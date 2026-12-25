- BLASTN: the scan of a subject over a query's lookup table tests each word without a branch on whether the word has
  hits, so the reads of the table for the words that follow are no longer held up by it; megablast of a 5.5 Mb draft
  assembly against ref_prok_rep_genomes at 16 threads runs 1.30 times as fast (`LOSAT_X_BNSCANTILE`, on by default;
  [diagnostics](docs/agents/diagnostics.md)); the reports do not change.
