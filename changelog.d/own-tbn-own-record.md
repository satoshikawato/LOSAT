- `tblastn` shows the sequence that was hit: each hit has that sequence's title, IDs, tax IDs, length, letters and
  percent identity, with `-db`, `-subject` and `-in_pssm` in every supported format (`-in_pssm` refuses `-outfmt 11`).
  This helps when a protein query and its gene share an ID (`>gene1` under `-parse_deflines`), when two database
  sequences share an ID, or when `-db` mixes databases with and without `-parse_seqids`. NCBI BLAST+ 2.17.0 looks each
  hit up again by ID and can show the other sequence with exit status 0 and no message, drop alignments or hits, write
  `Unknown`, or stop. Many searches LOSAT refused now run (`-in_pssm` too); scores, E-values, coordinates and the hits
  found do not change.
