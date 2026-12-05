- `blastp`, `psiblast` and `deltablast` with a database of parsed sequence ids, where a report
  shows a subject's record from another database sequence that also holds the subject's id, read
  that sequence's letters only up to the end of the subject's aligned ranges instead of whole,
  with the same reports: for a 2,000-residue subject whose id a sequence of 8 million residues
  also holds, the reports keep about 2 KB of that sequence's letters instead of 7.6 MiB while they
  are written. The searches measured peak elsewhere, below NCBI BLAST+ 2.17.0 as before.
- `blastp`, `psiblast` and `deltablast` query-anchored reports (`-outfmt 1` and `2`) of such a
  subject, where the other sequence is shorter than the subject's aligned range, show no letters
  past that sequence's end on the line of the subject's letters inserted against the query, as
  NCBI BLAST+ 2.17.0 does, instead of gap characters.
