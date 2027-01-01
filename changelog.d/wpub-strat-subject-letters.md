- `-import_search_strategy`: a subject of the strategy file whose title starts with `?` is searched with that title, as in
  NCBI BLAST+; LOSAT had read the line as a gap.
- `-import_search_strategy` with a hand-edited subject: a protein with a character that is no residue ends with the error of
  NCBI BLAST+ (`Invalid residues found at positions ...`), as does a subject of the other molecule than the program searches
  (`Incompatible sequence codings: ...`), and a subject with a letter that LOSAT would read in another way
  than NCBI BLAST+ (such as a nucleotide's `U` or lower case, or a gap in a protein) is refused; LOSAT had searched another sequence.
