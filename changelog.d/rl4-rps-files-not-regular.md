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
- A profile-database file of 0 bytes that LOSAT may not read now gives what a readable one of 0
  bytes gives: NCBI BLAST+ does not open a file of 0 bytes that it maps, and then crashes on the
  null mapping whether it may read the file or not. In `rpsblast`, `rpstblastn` and `deltablast`,
  a `.loo`, `.rps`, `.wcounts` or `.obsr` of 0 bytes, and with composition-based statistics a
  `.freq` of 0 bytes, is LOSAT's refusal of an empty file (exit status 1); it was the error
  `Cannot memory map RPS-BLAST database file: ...` (for a `.freq`, the error of a database without
  frequency ratios; exit status 3). In `blastdbcheck -cdd_delta`, any of the five files of 0 bytes
  is the same refusal of an empty file (exit status 1); it was the check's error `[ERROR] caught
  exception while reading rps header` (or `... reading .wcounts freqs header`, and so on).
