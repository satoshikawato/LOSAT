- `blastx` refuses a `-window_size` that is too large for NCBI BLAST+'s table of diagonals as the other search programs
  do: exit status 1 and a message that names the window and the length of the translated query batch, in place of exit
  status 3 and `LOSAT engine error: BLASTX diagonal length exceeds Int4`.
