- The refusal of a nucleotide database whose ambiguity offset makes NCBI BLAST+ read before the start of the sequence
  file (`.nsq`), such as an ambiguity offset of 0, no longer says "(NCBI crashes on it)": NCBI BLAST+ 2.17.0 exits 0
  there in `blastdbcmd -entry`, `-entry_batch`, `-range`, `-strand` and `-outfmt %b`. It now reads "... causes NCBI to
  read before the start of the sequence file mapping, an undefined read"; the programs that refused still refuse.
- A protein database whose first sequence starts at offset 0 of its sequence file (`.psq`; made by hand, makeblastdb
  never writes one) is now searched: `rpstblastn` on such an RPS database gives NCBI BLAST+ 2.17.0's output, and
  `blastp`, `blastx`, `psiblast` and `deltablast` read that sequence as NCBI's search does (the file's first byte, a
  NUL, as its first residue), where every one of them refused the database ("start offset 0 leaves no byte before the
  sequence for the leading sentinel of LOSAT's search").
