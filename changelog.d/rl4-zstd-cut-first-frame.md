- A `.zst` input cut short is now read as NCBI BLAST+'s `makeblastdb` reads it, by
  `makeblastdb -in`, by the searches' `-query` and `-subject`, and by LOSAT Web: its data ends
  where the file ends, with the bytes that zstd gave out up to there, so that `makeblastdb` builds
  the same database (a file cut inside its first frame's header gives none: `No sequences added`).
  LOSAT stopped such a file as one that is not zstd data. A second or later frame cut short, which
  `makeblastdb` does not read, gives its bytes by the same rule, after those of the frames before
  it. Up to 4 bytes that begin no frame, after the last frame or alone, now end the data too, as in
  `makeblastdb`. What zstd refuses before the end of the file stays refused, and a zstd block larger
  than its frame allows (its window, at most 128 KiB) is now refused where `makeblastdb` refuses it,
  in a whole file too: LOSAT read such a compressed block where the bytes it decodes to fitted.
