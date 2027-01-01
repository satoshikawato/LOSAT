- Library and pylosat: the aligned rows of the HSP records (`query_aligned` and `subject_aligned`, the columns
  `qseq` and `sseq`) show masked letters in lower case as `-outfmt 0` does in blastp, rpsblast and psiblast too,
  which gave them in upper case. Code that compares the letters of the two rows has to compare them in one case.
  Counts, identities and every report stay as they were.
