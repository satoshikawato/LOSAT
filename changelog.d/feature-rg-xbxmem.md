- BLASTX and TBLASTN use less memory for the compressed lookup table of `-word_size 5` (also
  `-task blastx-fast` and `-task tblastn-fast`) at low `-threshold` values, and where the
  count-and-fill builder built it before (the cases below) build it in 0.6 to 0.8 of the time.
  For BLASTX and TBLASTN with one query batch searched at a time, the maximum RSS is at most what
  NCBI BLAST+ 2.17.0 uses in every case measured (on Linux). One 8,714-base BLASTX query,
  `-word_size 5 -threshold 2`: 3,823 MiB of maximum RSS instead of 5,070 MiB (NCBI 3,847 MiB) in
  0.61 of the time; the largest table LOSAT builds (8,693 bases, `-threshold 1`): 4,984 MiB
  instead of 6,588 MiB (NCBI 4,999 MiB). TBLASTN `-task tblastn-fast` on an 18,960-letter query
  batch at `-threshold 5`: 1,349 MiB instead of 2,623 MiB (NCBI 2,036 MiB), 0.64 of the time; a
  BLASTX query batch of more than 65,536 letters at `-threshold 8`: 1,730 MiB instead of 3,368 MiB
  (NCBI 2,592 MiB). Other matrices than BLOSUM62 (`-matrix BLOSUM45`, `PAM70`): 0.75 to 0.81 of
  the memory. BLASTP's `-task blastp-fast` at low thresholds with 1 thread: 0.54 to 0.65 of the
  memory it used (still 1.09 to 1.17 times NCBI's; with more threads its tables are built as
  before). Every table and output is the same as before.
- BLASTX's compressed lookup table (`-word_size` 5 to 7, `-task blastx-fast`) is searched one query unit at a time with all threads inside it, as the 4-letter table is, so its maximum RSS is at most what NCBI BLAST+ 2.17.0 uses in every case measured (on Linux) and the rule that chose the number of units at a time is gone. Large tables are up to 3.4 times faster (`-word_size 5 -threshold 5`, 4 large DNA queries against a protein subject: 1.53 s instead of 5.21 s at 32 threads, 3.00 s instead of 9.51 s at 8 threads, where NCBI takes 32.09 s; maximum RSS 3,239 MiB instead of 6,385 MiB at 8 threads, NCBI 3,253 MiB). Small `-task blastx-fast` runs of 0.2 to 1.6 s with 4 or more threads are 1.2 to 1.4 times slower (0.1 to 0.4 s). Every output is the same as before.
