- `tblastx` shows the sequence that was really hit, whatever its ID: a hit has the title, IDs, length and percent
  identity of that sequence, in every output format, with `-db` and `-subject`. This helps where two sequences share an
  ID, where a query and a subject do (a search of a file against itself with `-parse_deflines`), and where `-db` lists a
  database made with `-parse_seqids` beside one made without. NCBI BLAST+ 2.17.0 looks each hit up again by its ID
  there. It can show another sequence's title, length and identity, write `Unknown`, write two sequences as one hit,
  leave alignments out, or stop. Many such searches that LOSAT refused now run. Scores, E-values and the hits found do
  not change. Coordinates change only with `-subject_loc`, where NCBI BLAST+ leaves a subject whose ID is a shorter form
  of the query's (without the version, or the name or the accession alone) at the coordinates of the searched range; and
  lower case (masked letters) of the query stays on the query's own positions
  ([record](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2579.md)).
