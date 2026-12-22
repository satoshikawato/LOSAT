- `rpsblast`, `rpstblastn` and `deltablast -rpsdb`: a profile database whose `.aux` file gives a
  profile the K value 0 or a negative K value (also the 0 that NCBI reads for a K value that is not a
  number) is now searched as NCBI BLAST+ searches it, where LOSAT refused the database: the hits of
  that profile get the E-value 0, with the bit score `inf` for a K value of 0 and `-1` for a negative
  one (NCBI's report has no bit score for them), in every output format (`rpstblastn` with
  `-comp_based_stats 0` uses the K value of its matrix, as NCBI does). With `-outfmt 12` a bit score
  of `inf` stops the report with NCBI's error, which now names the program (`[rpsblast]`) instead of
  `[blastp]`.
