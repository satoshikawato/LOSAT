- `losat blast_formatter -outfmt 1` to `4` of an archive whose alignments of one query mix
  protein and nucleotide rows (a BLASTP section whose query is a nucleotide sequence, or a BLASTN
  section whose query is a protein) now write the insert lines of `-outfmt 1` as NCBI BLAST+
  2.17.0 does, where LOSAT wrote other letters before. Where NCBI's merge of such a section
  crashes or never ends, LOSAT now stops with an error before its first byte; before, it panicked
  or ran until it was out of memory.
