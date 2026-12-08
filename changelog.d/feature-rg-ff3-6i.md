- `blast_formatter -archive`: a tblastn or tblastx archive whose database was rebuilt so that a sequence the
  search aligned is now shorter than the alignment no longer stops the run ("a translated row past the end of its
  sequence"). LOSAT writes what NCBI BLAST+ 2.17.0 writes at `-outfmt` 0 to 4 (also `0 -html`): `-` for the
  letters past the current end, the frame computed from the current length (no Frame line for frame 0), and for an
  alignment whose read ends inside a codon NCBI's "Sequence with id ... no longer exists in database...alignment
  skipped" line at `-outfmt` 0 and, at `-outfmt` 1 to 4, no alignment lines for that reading frame. The same
  holds for a query read from such a database: at `-outfmt` 1 to 4 its rows sit under the reading frame computed
  from its current length.
