- On 64-bit Linux, BLASTX with `-word_size` 5, 6 or 7 (also `-task blastx-fast`, which uses word size
  5) needs less memory at its peak where building the lookup table is the largest part of the
  search; the reports do not change. For example, a human contig from MAKER's test data against its
  transposable-element proteins with `-word_size 6 -threshold 8` at 16 threads peaks at 11,460 MiB
  instead of 16,074 MiB (71 %; NCBI BLAST+ 2.17.0: 16,045 MiB), in 63 s instead of 70 s. On other
  systems, and in the Web app, memory use is as before.
