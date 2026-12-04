- On 64-bit Linux, PHI-BLAST (`psiblast -phi_pattern`) database searches use less memory when the
  database holds subjects of a million residues or more and the report shows the alignments or a
  field list, with the same reports: a report reads each long subject in the memory that its read
  already holds instead of a copy, and a field list without `qseq`, `sseq`, `btop`, `positive` or
  `ppos` reads the subjects as the default `-outfmt 6` does (in `blastp`, `psiblast` and
  `deltablast` too). PHI-BLAST of one query against a database of 24.5 million residues (subjects
  of 5, 7.5 and 12 million residues) with a field list peaks at 45.8 MiB instead of 61.5 MiB at
  8 threads (NCBI BLAST+ 2.17.0: 60.0 MiB) and at 34.8 MiB instead of 51.1 MiB at 1 thread (NCBI:
  61.0 MiB); with the pairwise report (`-outfmt 0`) at 46.6 MiB instead of 62.5 MiB at 8 threads
  (NCBI: 60.0 MiB).
