- Tables whose only column of the alignment is `nident` (for example `-outfmt "6 qseqid sseqid nident evalue"`) show the
  number of identical residues of a hit where they showed 0. NCBI BLAST+ 2.17.0 prints 0, and `0/0` for `frames` beside
  it, for hits whose identical residues are all masked in the search, and for every hit of the first round of
  `psiblast -phi_pattern`; LOSAT did the same. In a search, the 0 stays where another sequence with the same ID as the
  hit's would be counted in its place, except in `blastn`, `blastp`, `blastx`, `rpsblast`, `rpstblastn`, `tblastn`
  and `tblastx`, which show the hit's own number.
