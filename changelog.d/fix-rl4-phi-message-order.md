- `psiblast -phi_pattern` writes the messages of its setup as NCBI BLAST+ 2.17.0 does. The error of a pattern that is not in
  the query, or is not a pattern, comes once for each query of the batch, also for a query without letters before the
  searched one, and after NCBI's warning of a pattern with many variable wildcards. With gap costs without PHI-BLAST
  statistics that message comes before the query's own (no letters, the letter O). A pattern as long as the query is no
  longer an error where a query without letters stands before it.
