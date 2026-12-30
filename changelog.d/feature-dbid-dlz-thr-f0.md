- `blastp`, `psiblast` without `-phi_pattern`, `deltablast` and `blastn` with `-db` and `-parse_deflines`: where a
  reported database sequence has an id whose database lookup fails on the id itself (such as `gnl|PIG|x001`) and a
  query of the same query batch has that id, NCBI BLAST+ 2.17.0 shows that query for the sequence in the pairwise
  reports (such as `-outfmt 0`) and goes on, where LOSAT stopped with `Error: Invalid choice selection` (exit status
  255) or, in `psiblast` and `deltablast` with `-num_iterations 2` or more, refused the search by name (exit status 1).
  LOSAT now writes these reports as NCBI BLAST+ does, in every round. On such an input `psiblast -phi_pattern` still
  refuses by name (exit status 1), as before, all reports but `-outfmt 18` and tables without the default columns and
  without `pident`, `nident`, `mismatch`, `positive`, `ppos`, `sseq` and `btop`.
