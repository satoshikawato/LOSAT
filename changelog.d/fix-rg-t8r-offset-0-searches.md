- The refusal of a nucleotide database whose ambiguity offset makes NCBI BLAST+ read before the start of the sequence
  file (`.nsq`), such as an ambiguity offset of 0, no longer says "(NCBI crashes on it)": NCBI BLAST+ 2.17.0 exits 0
  there in `blastdbcmd -entry`, `-entry_batch`, `-range`, `-strand` and `-outfmt %b`. It now reads "... causes NCBI to
  read before the start of the sequence file mapping, an undefined read"; the programs that refused still refuse.
