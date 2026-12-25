- `losat blast_formatter -outfmt 0` (also with `-html`) on a psiblast archive whose PSSM query is of
  the molecule `other`: each line `Sequence with id <id> no longer exists in database...alignment
  skipped` names the id of its own alignment, as NCBI BLAST+ 2.17.0 does. Where the archive holds
  alignments of one database sequence under two of its ids (`gb|AB000011.1|` and `gi|900011`),
  every line named the first id.
