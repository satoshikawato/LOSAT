- TBLASTN: a search with one very long protein query takes less memory. The step that aligns the hits again held a copy
  of the whole query for each of dozens of hit regions at a time; these regions now share one. In our test with a query
  of 1,000,000 letters and a small database, the copies took 70 of the 84 MB of private memory. BLASTP and the first
  round of PSI-BLAST no longer copy the query for each matching sequence either. Results do not change.
