- `blastn` (every `-task`) shows the sequence that was really hit, whatever its ID, as `tblastx` does: a hit has the title, IDs,
  length, percent identity, letters and database masks of that sequence (where NCBI BLAST+ shows masks at all), in every output
  format, SAM and the archive included, with `-db` and `-subject`. This helps where two sequences share an ID, where a query
  and a subject do (a search of a file against itself with `-parse_deflines`), and where `-db` lists a database made with
  `-parse_seqids` beside one made without. NCBI BLAST+ 2.17.0 looks each hit up again by its ID there. It can show another
  sequence's title, length, identity, letters, clipping or masks, write `Unknown`, write two sequences as one hit, or stop.
  Many such searches that LOSAT refused now run. Scores, E-values and the hits found do not change; coordinates change only
  with `-subject_loc`, as for `tblastx`. `blastn` and `tblastx` no longer read the ID index files of a database (`.nsi`, `.nni`,
  `.nti` and the file paired with each) for their hits, so `-logfile` may name one on the command line and in the library
  (not in LOSAT Web); the index that an ID list reads is still refused: the GI index (`.nni`, `.nnd`) with `-gilist`,
  all of them with `-seqidlist` or `-import_search_strategy` ([record](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2700.md)).
