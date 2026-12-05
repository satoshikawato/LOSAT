- Writing the nucleotide sequences of a BLAST archive (`-outfmt 11`) and of a search strategy file
  (`-export_search_strategy`, with any `-outfmt`) takes fewer instructions: in BLASTN, BLASTX, TBLASTN, TBLASTX and
  RPSTBLASTN, and in blast_formatter's `-outfmt 11` for query locations in a database. A sequence of A, C, G and T
  only is packed four letters a byte at once, and a sequence with other letters (N, the other IUPAC codes) two
  letters a byte through a table, where each letter was packed on its own. A BLASTN search of 10,000 queries of 100
  letters against 203 subjects with `-outfmt 11` runs 4.2 % fewer instructions (the archive's own part 17.4 %
  fewer); small BLASTN searches with `-subject` and `-outfmt 11` 2-7 % fewer, TBLASTN and TBLASTX with
  `-subject` 0.4-0.6 % fewer. The output bytes do not change (`LOSAT_X_ARCHPACK`, one of the switches above since 2026-12-05; `=0`
  turns it off).
