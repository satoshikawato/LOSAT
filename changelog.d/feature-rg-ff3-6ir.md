- `blast_formatter -archive`: a tblastx archive whose query was read from its database (a query given as an
  accession) no longer stops the run when that database was rebuilt and now holds a shorter query sequence ("a
  translated query row past the end of the query's sequence"). LOSAT writes what NCBI BLAST+ 2.17.0 writes: `-`
  for the query letters past the current end, the query's frame from its current length (Frame line, reading-frame
  group at `-outfmt` 1 to 4, the masks shown under `-html`). The "Sequence with id ... no longer exists in
  database...alignment skipped" line of a tblastx alignment names the database sequence as NCBI does
  (`BL_ORD_ID:<number>` for a database made without `-parse_seqids`).
