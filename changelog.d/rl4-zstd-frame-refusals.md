- A `.zst` input whose frame header has the Reserved bit set is now refused, by `makeblastdb -in`,
  by the searches' `-query` and `-subject`, and by LOSAT Web, as NCBI BLAST+'s `makeblastdb` and
  the zstd command refuse it: `-in: 'x.fa.zst' is named .zst but is not zstd data (a zstd frame's
  header has the Reserved bit set); ...`. LOSAT read such a frame where its window was 128 MiB or
  less, and refused it with the window's words otherwise.
