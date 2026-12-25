- `rpsblast` with composition-based statistics (the default) over a profile database whose first
  volume's `.freq` is a directory now gives NCBI BLAST+'s warning that the database has no
  frequency ratios and searches without composition-based statistics, as when there is no
  `.freq`. LOSAT took the directory for the file and stopped with the error of a missing `.freq`
  (exit status 3).
- A profile-database file that `rpsblast`, `rpstblastn` and `deltablast` map (`.loo`, `.rps`,
  `.freq`, `.wcounts`, `.obsr`) and that is not a regular file now gives NCBI BLAST+'s error
  `Cannot memory map RPS-BLAST database file: ...` (exit status 3; for a `.freq`, its error of a
  database without frequency ratios) before LOSAT opens it. A FIFO of such a name made LOSAT wait
  for a writer forever, and an empty directory on a file system where it has 0 bytes (btrfs) was
  LOSAT's refusal of an empty or short file (exit status 1).
- A `.loo`, `.rps`, `.wcounts` or `.obsr` of 0 bytes that LOSAT may not read is now LOSAT's
  refusal of an empty or short file, as a readable one of 0 bytes is: NCBI BLAST+ does not open a
  file of 0 bytes that it maps, and then crashes on the null mapping whether it may read the file
  or not. It was the error `Cannot memory map RPS-BLAST database file: ...` (exit status 3).
