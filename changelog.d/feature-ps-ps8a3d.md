- On 64-bit Linux, PHI-BLAST (`psiblast -phi_pattern`) database searches use less memory when the
  database holds subjects of a million residues or more and the report shows the alignments or a
  field list, with the same reports: a report reads each long subject in the memory that its read
  already holds instead of a copy, and a field list without `qseq`, `sseq`, `btop`, `positive` or
  `ppos` reads the subjects as the default `-outfmt 6` does (in `blastp`, `psiblast` and
  `deltablast` too). PHI-BLAST of one query against a database of 24.5 million residues (subjects
  of 5, 7.5 and 12 million residues) with a field list peaks at 39 MiB instead of 62 MiB at
  8 threads (NCBI BLAST+ 2.17.0: 60 MiB) and at 28 MiB instead of 50 MiB at 1 thread (NCBI:
  61 MiB); with the pairwise report (`-outfmt 0`) at 40 MiB instead of 63 MiB at 8 threads and at
  41 MiB instead of 52 MiB at 1 thread (NCBI: 60 and 61 MiB).
