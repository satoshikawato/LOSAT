- BLASTX and TBLASTN use less memory for the compressed lookup table of `-word_size 5` (also
  `-task blastx-fast` and `-task tblastn-fast`) at low `-threshold` values, and where the
  count-and-fill builder built it before (the cases below) build it in 0.63 to 0.79 of the time.
  For BLASTX and TBLASTN with one query batch searched at a time, the maximum RSS is at most what
  NCBI BLAST+ 2.17.0 uses in every case measured (on Linux, 1 thread). One 8,714-base BLASTX query,
  `-word_size 5 -threshold 2`: 3,823 MiB of maximum RSS instead of 5,070 MiB (NCBI 3,847 MiB) in
  0.65 of the time; the largest table LOSAT builds (8,693 bases, `-threshold 1`): 4,985 MiB
  instead of 6,589 MiB (NCBI 4,999 MiB). TBLASTN `-task tblastn-fast` on an 18,960-letter query
  batch at `-threshold 5`: 1,348 MiB instead of 2,624 MiB (NCBI 2,036 MiB), 0.67 of the time; a
  BLASTX query batch of more than 65,536 letters at `-threshold 8`: 1,722 MiB instead of 3,369 MiB
  (NCBI 2,592 MiB). Other matrices than BLOSUM62 (`-matrix BLOSUM45 -threshold 8`): 1,385 MiB
  instead of 1,838 MiB (NCBI 1,434 MiB). BLASTP's `-task blastp-fast` at `-threshold 11` with 1
  thread: 220 MiB instead of 363 MiB (still above NCBI's 215 MiB; with more threads its tables are
  built as before). At the default thresholds memory and time are as before. Every table and
  output is the same as before.
