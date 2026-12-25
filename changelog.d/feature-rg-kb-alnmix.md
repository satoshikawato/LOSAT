- `losat blast_formatter -outfmt 1` to `4` of an archive whose alignments of one query mix
  protein and nucleotide rows (a BLASTP section whose query is a nucleotide sequence, or a BLASTN
  section whose query is a protein) now write the insert lines of `-outfmt 1` and `2` as NCBI
  BLAST+ 2.17.0 does, where LOSAT wrote other letters before, and stop with NCBI's error where
  NCBI's merge of such a section stops with one, where LOSAT stopped with another error before.
  Where NCBI's merge crashes, never ends or reads past the end of a row's starts, LOSAT now stops
  with an error before its first byte; before, it panicked, stopped with an internal error, or
  ran until it was out of memory.
