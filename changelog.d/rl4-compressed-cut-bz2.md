- A `.bz2` input cut short is now read as NCBI BLAST+'s `makeblastdb` reads it, by
  `makeblastdb -in`, by the searches' `-query` and `-subject`, and by LOSAT Web: its data ends
  where the file ends, with the bytes that bzip2 gave out up to there (every block that ends before
  the cut; of a block that ends in the file's very last byte, what `makeblastdb`'s 16 KiB reads
  gave of it), so that LOSAT's `makeblastdb` builds the database that NCBI's builds (a file cut in
  its header or first block gives none: `No sequences added`). LOSAT stopped such a file as one
  that is not bzip2 data. A second or later stream cut short, which `makeblastdb` does not read,
  gives its blocks by the same rule. Damaged bzip2 data still stops the file.
- `makeblastdb -in` on a damaged `.gz` or `.bz2` file now also prints NCBI BLAST+'s warning
  `Input file x.gz does NOT appear to be FASTA (processing anyway)` in the cases where NCBI's
  `makeblastdb` prints it: where the damage is met while the format of the file is tested. LOSAT
  printed only its error. The build stops as before, and the first file of `-in`, where it is
  compressed, is no longer decompressed twice at its start.
- The bzip2 decoder is now `libbz2-rs-sys` 0.2.8 (it was 0.2.6), which gives the same bytes in fewer
  instructions.
