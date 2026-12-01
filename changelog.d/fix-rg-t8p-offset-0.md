- A protein database (versions 4 and 5) whose index file (`.pin`) puts the first sequence at offset 0 of the sequence
  file (`.psq`), on the NUL byte that starts the file, is now read as NCBI BLAST+ 2.17.0 reads it: that sequence takes
  the byte in as its first residue (NCBIstdaa 0, a gap, printed `-`), followed by its residues as built. `blastdbcmd`
  (`-entry`, `-entry_batch`, `-range`, `-outfmt`), `blastdbcheck`, `makeblastdb -input_type blastdb`, `segmasker -infmt
  blastdb`, `blast_formatter -archive`, and `rpsblast` and `rpstblastn` on such an RPS database now give NCBI BLAST+'s
  output, where LOSAT refused the database before ("Sequence offsets 0..2 are not in ascending order", exit status 1).
  The protein searches (`blastp`, `blastx`, `psiblast`) still refuse it as before: NCBI BLAST+ reads the byte before
  the file's mapping there when an alignment reaches the first residue.
