- A search of an alias file whose `SEQIDLIST` NCBI BLAST+ cannot check against a sequence's id (such as a list over a
  database of `gnl|PIG|` ids) now ends as NCBI BLAST+ 2.17.0 does: `deltablast` with such a `-rpsdb` exits with status
  255 and NCBI's exception, and writes the error archive with `-outfmt 11` (it exited with status 1 and an error with
  a doubled `Error:`); and `blastp`, `psiblast`, `rpsblast`, `rpstblastn`, `tblastn` and `deltablast` write the alias
  file's warning about its list before that error where the alias file has `NSEQ` and `LENGTH` (they wrote none), and
  `rpsblast` writes all three of NCBI's warnings where the alias file has neither (it wrote two).
