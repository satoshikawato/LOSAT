- `tblastn` shows the sequence that was hit, whatever its ID: each hit has the title, IDs, tax IDs, length, letters
  and percent identity of that sequence, in every output format, with `-db`, `-subject` and `-in_pssm`. This helps
  when a protein query and a nucleotide gene share an ID (such as `>gene1` under `-parse_deflines`), when two database
  sequences share an ID, or when `-db` mixes databases with and without `-parse_seqids`. NCBI BLAST+ 2.17.0 looks each
  hit up again by ID and there can stop with exit status 255, drop alignments or hits, write `Unknown`, or show the
  other sequence. Many such searches that LOSAT refused now run (`-in_pssm` too). Scores, E-values, coordinates and
  the hits found do not change.
