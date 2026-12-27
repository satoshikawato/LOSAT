- A search of an alias file over one database volume whose `SEQIDLIST` NCBI BLAST+ cannot check against a sequence's id
  (such as a list over a database of `gnl|PIG|` ids) now ends as NCBI BLAST+ 2.17.0 does: `deltablast` with such a
  `-rpsdb` exits with status 255 and NCBI's exception, and writes the error archive with `-outfmt 11` (it exited with
  status 1 and an error with a doubled `Error:`); and `blastp`, `psiblast`, `rpsblast`, `rpstblastn`, `tblastn` and
  `deltablast` write the alias file's warning about its list before that error where the alias file has `NSEQ` and
  `LENGTH` (they wrote none), and `rpsblast` writes all three of NCBI's warnings where the alias file has neither (it
  wrote two).
- Over an alias file whose `SEQIDLIST` NCBI BLAST+ builds at the search's first request of sequences (`NSEQ` and
  `LENGTH` given), the alias file's warning about its list now comes where NCBI BLAST+ 2.17.0 writes it: before the
  error of a sequence file that cannot be read (`blastp`, `psiblast`, `deltablast`, `tblastn` and `tblastx` wrote the
  error alone), and not before an error of the search's set-up (`blastn`, `blastx` and `tblastx` wrote it before
  `The average subject length is too short`). This holds for the searches that NCBI BLAST+ ends with an error, but for
  `blastx` with several threads over a list that includes no sequence, which still writes the error alone, and for one
  that LOSAT refuses (for example for its query ids: one id twice in a record, two records that share a part of
  their ids, or, with `-outfmt 13` to `16` of `psiblast` and `deltablast`, a query with the id of a database sequence).
  `blastx` and `tblastx` over such a database whose sequences cannot be read and whose average length is 0 now report
  the length error, as NCBI BLAST+ does (they reported the read's error).
  The warning also comes before the error of a sequence header that cannot be decoded (`tblastn`, `rpsblast`,
  `rpstblastn` and `deltablast -rpsdb` wrote the error alone) and before `Traceback failed` of `tblastn`.
  `deltablast` over such a `-db` writes the warning at its first query's search: before the error of a later query's
  domains and with `-outfmt 11` (it wrote none), and before the warning of a later query's opening of `-rpsdb` (it
  wrote it after).
