- `blastp -comp_based_stats 1u`, `2u` and `3u` (unified P-values) give a query the same E-values whatever other queries
  are in the file: each query's own length and search space are used. NCBI BLAST+ 2.17.0 uses those of the next query
  in the file, and for the last query of a batch, or a query alone, values that can change from run to run. A query
  followed by one without a residue to score (for example all `X`) is now searched, where LOSAT refused the batch
  ([record](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2724.md)).
