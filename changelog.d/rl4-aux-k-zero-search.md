- `rpsblast`, `rpstblastn` and `deltablast -rpsdb`: a profile database whose `.aux` file gives a
  profile the K value 0 or a negative K value (also the 0 that NCBI reads for a K value that is not a
  number) is now searched as NCBI BLAST+ searches it, where LOSAT refused the database. The hits of
  that profile get the E-value 0, with the bit score `inf` for a K value of 0 and `-1` for a negative
  one (NCBI's report has no bit score for them); `rpstblastn` with `-comp_based_stats 0` uses the K
  value of its matrix, as NCBI does. Where an extreme K value (about 1.5e308 or more, or -1.5e308 or
  less) leaves a high-scoring hit without an E-value, the reports print it as NCBI prints it (the
  E-value `0.0` and the bit score `-1.0` in the pairwise alignments (`0.0` in the list of
  descriptions) and in tabular and CSV output, `-1`
  for both in BLAST XML, XML2 and JSON2), `deltablast` stops with NCBI's error "Evalue not found in
  Seq-align" (exit status 3), and a database of several volumes whose merge would compare such a
  hit is refused with a message, after the reports of the query batches before it, because NCBI's
  result there is undefined.
- `rpsblast`, `psiblast` and `deltablast`: the messages that `-outfmt 8` and `-outfmt 9` write for
  bytes of a database title that are not plain ASCII text, and the error of `-outfmt 12` at a score
  that is not a finite number, now name the program (`[rpsblast]`, `[psiblast]`, `[deltablast]`)
  instead of `[blastp]`, as NCBI's do.
