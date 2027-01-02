- A library call of blastp, tblastn, blastn, blastx, tblastx or psiblast that writes the BLAST
  archive (`-outfmt 11`) after another format of the same search now keeps the archive's own
  UTF8String warning where a call of the archive alone writes it, also in the error archive of a
  psiblast call that a damaged database header stops; the archive lost it where the other
  format's reads had written the warning at an earlier query.
