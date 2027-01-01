- `tblastn` shows the sequence that was hit: each hit has that sequence's title, IDs, tax IDs, length, letters and
  percent identity, with `-db`, `-subject` and `-in_pssm` in every supported format (`-in_pssm` refuses `-outfmt 11`).
  This helps when a protein query and its gene share an ID (`>gene1` under `-parse_deflines`), when two database
  sequences share an ID, or when `-db` mixes databases with and without `-parse_seqids`. NCBI BLAST+ 2.17.0 looks each
  hit up again by ID and can show the other sequence with exit status 0 and no message, drop alignments or hits, write
  `Unknown`, or stop. Many searches LOSAT refused now run (`-in_pssm` too); scores, E-values, coordinates and the hits
  found do not change. In the library, `blastn`, `tblastn` and `tblastx` no longer refuse a `-parse_deflines` query
  whose ID a subject has. On the command line and in the library, `tblastn` no longer refuses `-logfile` naming a
  database's string, GI or trace-ID index file (`.nsi`/`.nsd`, `.nni`/`.nnd`, `.nti`/`.ntd`) unless an option or
  alias list asks for that index (such as `-gilist` for the GI index, or `-seqidlist` or `-import_search_strategy` for
  all of them); LOSAT Web refuses every existing file of the run's directory, as before. Where one hit shows several
  copies of one database record, `blastn`, `tblastn` and `tblastx` write the messages about a damaged taxonomy database
  only for the copy that the hit names, as NCBI BLAST+ does, but a table with tax IDs or taxonomy names keeps those of
  each copy ([record](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2736.md)).
