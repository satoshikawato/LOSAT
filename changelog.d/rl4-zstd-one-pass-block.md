- A small `.zst` input (at most 16 KiB of content, in a frame of at most 16 KiB) with a zstd block
  larger than its frame's window is now read as NCBI BLAST+'s `makeblastdb` reads it: by
  `makeblastdb -in`, by the searches' `-query` and `-subject`, and by LOSAT Web. LOSAT refused such a
  file, which only an unusual compressor writes, as not zstd data. A larger one is refused, as
  `makeblastdb` refuses it, now also where the block's literals decode to more than the window,
  which LOSAT read.
