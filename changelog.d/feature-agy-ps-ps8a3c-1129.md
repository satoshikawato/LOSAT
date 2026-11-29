- On 64-bit Linux, `blastp`, `psiblast` (including PHI-BLAST, `-phi_pattern`) and `deltablast`
  database searches use less memory and slightly less time when the database holds subjects of a
  million residues or more, with the same reports: a long subject read again for the
  composition-based redo, traceback, or report reuses memory the search already holds. `blastp` of
  one query against a database of 24.5 million residues (subjects of 5, 7.5 and 12 million
  residues) peaks at 138.6 MiB instead of 150.6 MiB at 1 thread (NCBI BLAST+ 2.17.0: 149.7 MiB) in
  about 1.5 % less time and at 150.1 MiB instead of 162.2 MiB at 8 threads (NCBI: 255.3 MiB) in
  about 1.5 % less time.
