- A `.bz2` input cut short is now read as NCBI BLAST+'s `makeblastdb` reads it, by
  `makeblastdb -in`, by the searches' `-query` and `-subject`, and by LOSAT Web: its data ends
  where the file ends, with the bytes that bzip2 gave out up to there (every block that ends before
  the cut; of a block that ends in the file's very last byte, what `makeblastdb`'s 16 KiB reads
  gave of it), so that LOSAT's `makeblastdb` builds the database that NCBI's builds (a file cut in
  its header or first block gives none: `No sequences added`). LOSAT stopped such a file as one
  that is not bzip2 data. A second or later stream cut short, which `makeblastdb` does not read,
  gives its blocks by the same rule. Damaged bzip2 data still stops the file.
