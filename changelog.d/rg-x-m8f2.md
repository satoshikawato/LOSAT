- On 64-bit Linux, BLASTX with `-word_size` 5, 6 or 7 (also `-task blastx-fast`, which uses word size
  5) needs less memory at its peak where building the lookup table is the largest part of the
  search; the reports do not change. On other systems, and in the Web app, memory use is as before.
