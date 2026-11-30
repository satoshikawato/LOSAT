- On 64-bit Linux, `blastp`, `psiblast` (including PHI-BLAST, `-phi_pattern`) and `deltablast`
  database searches use less memory when the database holds subjects of a million residues or
  more, with the same reports: a long subject read again for the composition-based redo, the
  traceback or the report reuses memory the search already holds. `blastp` of one query against a
  database of 24.5 million residues (subjects of 5, 7.5 and 12 million residues) peaks at
  138.6 MiB instead of 150.6 MiB at 1 thread (NCBI BLAST+ 2.17.0: 150.7 MiB) and at 151.1 MiB
  instead of 162.1 MiB at 8 threads (NCBI: 257.0 MiB).
