- `makeblastdb` now reads a `.zst` input whose frame declares a window over 128 MiB but holds at
  most 16 KiB of content, the whole frame within its first 16 KiB, as NCBI BLAST+ reads it. LOSAT
  refused such a file, which some hand-made or unusual compressors write, as not zstd data
  ("window_size is too big"). Files that LOSAT read before are read as before.
