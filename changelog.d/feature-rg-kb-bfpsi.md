- `losat blast_formatter` writes the pairwise report (`-outfmt 0`, also with `-html`) and the
  query-anchored reports (`-outfmt 1` to `4`) of a psiblast archive (`-outfmt 11`) whose PSSM query
  is of the molecule `other` as NCBI BLAST+ 2.17.0 does, instead of refusing them: each alignment
  is the line `Sequence with id <id> no longer exists in database...alignment skipped` and each
  query-anchored section an empty line, as `losat psiblast` writes them. Other archives whose query
  letters NCBI's alignment display cannot read are still refused.
