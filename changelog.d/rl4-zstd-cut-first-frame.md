- A `.zst` input cut short is now read as NCBI BLAST+'s `makeblastdb` reads it, by
  `makeblastdb -in`, by the searches' `-query` and `-subject`, and by LOSAT Web: its data ends
  where the file ends, with the bytes that zstd gave out up to there, so that `makeblastdb` builds
  the same database (a file cut inside its first frame's header gives none: `No sequences added`).
  LOSAT stopped such a file as one that is not zstd data. Up to 4 bytes that begin no frame,
  after the last frame or alone, now end the data too, as in `makeblastdb`.
