- PHI-BLAST (`psiblast -phi_pattern`) database searches use less memory when the database holds
  subjects of a million residues or more and the report shows the alignments or a field list,
  with the same reports: a field list without `qseq`, `sseq`, `btop`, `positive` or `ppos` reads
  the subjects as the default `-outfmt 6` does (in `blastp`, `psiblast` and `deltablast` too),
  and on 64-bit Linux a report reads each long subject in the memory that its read already holds
  instead of a copy. PHI-BLAST of one query against a database of 24.5 million residues
  (subjects of 5, 7.5 and 12 million residues) with a field list peaks at 39 MiB instead of
  62 MiB at 8 threads (NCBI BLAST+ 2.17.0: 60 MiB) and at 28 MiB instead of 50 MiB at 1 thread
  (NCBI: 61 MiB); with the pairwise report (`-outfmt 0`) at 40 MiB instead of 63 MiB at 8 threads
  and at 41 MiB instead of 52 MiB at 1 thread (NCBI: 60 and 61 MiB).
- `psiblast` with a database of parsed sequence ids, where the PSSM of the next round reads a
  subject's letters from another database sequence that also holds the subject's id, reads that
  sequence only up to the end of the subject's aligned ranges instead of whole, with the same
  PSSM: a two-round search whose subject of 1.2 million residues shares its id with a sequence of
  8 million residues peaks up to 3 MiB lower, below NCBI BLAST+ 2.17.0 as before.
