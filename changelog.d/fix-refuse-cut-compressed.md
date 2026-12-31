- A `.bz2` or `.zst` input cut short (an interrupted download, for example) is refused with a message
  that says so, by `makeblastdb -in`, by the searches' `-query` and `-subject`, and by LOSAT Web:
  `-in: 'x.fa.zst' is named .zst but ends too early: its zstd data is cut short; get the file again,
  or compress it again` (exit status 1). LOSAT v0.2.0 said that such a file is not bzip2 or zstd
  data. NCBI BLAST+'s `makeblastdb` builds a database of the part before the cut, without a message.
