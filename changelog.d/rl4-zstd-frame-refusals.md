- A `.zst` input whose frame header has the Reserved bit set is now refused, by `makeblastdb -in`,
  by the searches' `-query` and `-subject`, and by LOSAT Web, as NCBI BLAST+'s `makeblastdb` and
  the zstd command refuse it: `-in: 'x.fa.zst' is named .zst but is not zstd data (a zstd frame's
  header has the Reserved bit set); ...`. LOSAT read such a frame where its window was 128 MiB or
  less, and refused it with the window's words otherwise.
- A `.zst` input that does not begin with zstd's magic number now says what it holds in place of
  a decoder's code (`BadMagicNumber(4247762215)`): a file of zstd's formats from before zstd 1.0
  (`a zstd frame of a format from before zstd 1.0 (v0.7), which LOSAT does not read`), or any
  other file by its first 4 bytes (`the bytes 3e 72 31 0a stand where a zstd frame begins with its
  magic number 28 b5 2f fd`). The exit status is unchanged.
