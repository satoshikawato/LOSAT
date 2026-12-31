- `makeblastdb -in` on a damaged `.gz` or `.bz2` file now also prints NCBI BLAST+'s warning
  `Input file x.gz does NOT appear to be FASTA (processing anyway)` in the cases where NCBI's
  `makeblastdb` prints it: where the damage is met while the format of the file is tested. LOSAT
  printed only its error. The build stops as before, and the first file of `-in`, where it is
  compressed, is no longer decompressed twice at its start.
- The bzip2 decoder is now `libbz2-rs-sys` 0.2.8 (it was 0.2.6), which gives the same bytes in fewer
  instructions.
