- BLASTN: the serial scan of a subject over a query's packed lookup table (`LOSAT_X_BNCSRPACK`) tests the words with one
  branch per tile of 64 instead of one per word, so the reads of the table for the words that follow are no longer held up
  by it; megablast of a large query against a large database runs faster (`LOSAT_X_BNSCANTILE`, on by default;
  [diagnostics](docs/agents/diagnostics.md)); the reports do not change.
