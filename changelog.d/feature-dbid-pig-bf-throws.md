- `blast_formatter` with an archive over a database whose lookup of a subject's id fails on the id itself (such as
  `gnl|PIG|abc` in a database that `makeblastdb -parse_seqids` made, where NCBI BLAST+ 2.17.0 asks the string tag `abc`
  for a number): LOSAT now writes what NCBI BLAST+ writes where it refused such an archive. NCBI BLAST+ warns
  `Error pre-fetching sequence data`; `-outfmt` 0 to 4 write the report up to the description table and end with
  `Invalid input format for BLAST Archive.` (exit status 1); `-outfmt 5` writes the subject's hit as NCBI BLAST+ does;
  `-outfmt` 15 and 16 leave out the report of each query that has such a hit, with NCBI BLAST+'s error text; `-outfmt`
  13 and 14 end there with `Invalid input format for BLAST Archive.` (exit status 1); `-outfmt` 17 writes the records
  before the first one of such a subject, then ends the same way; `-outfmt` 18 writes the report; the tables (`-outfmt` 6, 7, 10) write such a subject's row after another subject's with that
  subject's ids and zero counts, and end with `Invalid input format for BLAST Archive.` (exit status 1) at a row that
  reads such a subject's letters (`pident`, `sseq`, `btop`), its `slen` without its ids, or, in a translated search,
  its frame in a row that computes the frames (`qframe` and `sframe`), on either strand. Other database sequences
  of the archive are written as before. LOSAT still refuses by name a table whose first row prints such a subject's
  `sacc` or `saccver` (the default fields), where NCBI BLAST+ ends at a null pointer, or its `staxid`, where NCBI
  BLAST+ prints an uninitialised number, and an archive whose other database sequences post a text of the taxonomy
  database at their loads, where the order of those texts follows NCBI BLAST+'s internal order of the loads.
