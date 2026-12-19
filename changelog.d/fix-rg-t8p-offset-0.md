- A protein database (versions 4 and 5) whose index file (`.pin`) puts the first sequence at offset 0 of the sequence
  file (`.psq`), on the NUL byte that starts the file, is now read as NCBI BLAST+ 2.17.0 reads it: that sequence takes
  the byte in as its first residue (NCBIstdaa 0, a gap, printed `-`), followed by its residues as built. `blastdbcmd`
  (`-entry`, `-entry_batch`, `-range`, `-outfmt`), `makeblastdb -input_type blastdb`, `segmasker -infmt blastdb`,
  `blast_formatter -archive`, and `rpsblast` on such an RPS database now give NCBI BLAST+'s output, where LOSAT refused
  the database before ("Sequence offsets 0..2 are not in ascending order", exit status 1); `blastdbcheck` now passes
  that sequence as NCBI BLAST+ does, where it refused it before ("start offset 0 causes NCBI to read before the start
  of the sequence file mapping"). The protein searches (`blastp`, `blastx`, `psiblast`, `rpstblastn`) still refuse it,
  now in LOSAT's words: "start offset 0 leaves no byte before the sequence for the leading sentinel of LOSAT's search".
- `rpstblastn`'s refusals of a database's sequences found during the search (a damaged or too long sequence, a sequence
  file that cannot be read) name RPSTBLASTN, the program run, where they named BLASTX.
