- Tables whose only column of the alignment is `nident` (for example `-outfmt "6 qseqid sseqid nident evalue"`) show the
  number of identical residues of a hit where they showed 0. NCBI BLAST+ 2.17.0 prints 0, and `0/0` for `frames` beside
  it, for hits whose identical residues are all masked in the search, and for every hit of the first round of
  `psiblast -phi_pattern`; LOSAT did the same. In `blastn`, `tblastn` and `tblastx`, each hit shows
  the sequence that was hit, so every row has the count of the hit's own letters; in the other
  programs, a search keeps the 0 where another sequence with the same ID as the hit's would be
  counted in its place.
