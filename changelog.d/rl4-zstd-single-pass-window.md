- A `.zst` input whose frame declares a window over 128 MiB is now read as NCBI BLAST+'s
  `makeblastdb` reads it where the frame declares a content size of at most 16 KiB and ends within
  its first 16 KiB: by `makeblastdb -in`, by the searches' `-query` and `-subject`, and by LOSAT
  Web. LOSAT refused such a file, which some hand-made or unusual compressors write, as not zstd
  data ("window_size is too big"). Files that LOSAT read before are read as before.
