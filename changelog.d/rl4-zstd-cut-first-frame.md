- A `.zst` input with a zstd block larger than its frame allows (its window, at most 128 KiB) is now
  refused where NCBI BLAST+'s `makeblastdb` refuses it: LOSAT read such a compressed block where the
  bytes it decodes to fitted.
