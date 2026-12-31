- Tables whose only column of the alignment is `nident` (for example `-outfmt "6 qseqid sseqid nident evalue"`) show the
  number of identical residues of every hit, the number that they show with `pident`. NCBI BLAST+ 2.17.0 prints 0, and
  `0/0` for `frames` beside it, for hits whose identical residues are all masked in the search, and for every hit of
  `psiblast -phi_pattern`; LOSAT did the same.
