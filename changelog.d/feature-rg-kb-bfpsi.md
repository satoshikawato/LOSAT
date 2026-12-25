- `losat blast_formatter` writes the pairwise report (`-outfmt 0`, also with `-html`) and the
  query-anchored reports (`-outfmt 1` to `4`) of a psiblast archive (`-outfmt 11`) whose PSSM query
  is of the molecule `other` as NCBI BLAST+ 2.17.0 does, instead of refusing them: each alignment
  is the line `Sequence with id <id> no longer exists in database...alignment skipped`, and a
  query-anchored section is an empty line where NCBI's merge of its alignments returns, as
  `losat psiblast` writes them. Where that merge throws, the report ends with NCBI's exception, as
  NCBI's does; where NCBI crashes or has no defined result there, LOSAT refuses it before the
  report's first byte. Other archives whose query letters NCBI's alignment display cannot read are
  still refused.
