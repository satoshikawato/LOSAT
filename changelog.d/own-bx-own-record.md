- `blastx` and `rpstblastn` show the sequence that was really hit, whatever its ID, as `tblastx` does: a hit has the title,
  IDs, length and percent identity of that sequence, in every output format (`blastx` with `-db` and `-subject`). This
  helps where two sequences or two conserved-domain profiles share an ID, where a query and a protein do, and where `-db`
  lists a database made with `-parse_seqids` beside one made without. NCBI BLAST+ 2.17.0 looks each hit up again by its ID
  there. It can show another sequence's title, length and identity, write the query's nucleotides in the protein's place,
  write `Unknown`, write two sequences as one hit, leave alignments out, or stop; `blastx -subject -parse_deflines` stops
  in every format where a query and its hit have one ID. Many such searches that LOSAT refused now run. With
  `-db_soft_mask` and `-db_hard_mask`, lower case marks the hit's own masked letters. Scores, E-values, coordinates and the
  hits found do not change. In the library, `blastx` and `tblastx` no longer refuse a `-parse_deflines` query whose ID a
  subject has. Where one hit shows several copies of one record, `blastx`, `rpstblastn` and `tblastx` write the messages about
  a damaged taxonomy database for the copy that the hit names alone, as NCBI BLAST+ does; a table with tax IDs or taxonomy
  names shows them for each copy, and keeps the messages of each, as does a table whose subject ID is made from the
  organism's name ([record](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2707.md)).
