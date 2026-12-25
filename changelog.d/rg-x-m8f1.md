- BLASTX with a query split into chunks, at two or more threads, now holds one chunk's lookup table
  at a time: each chunk's table is built when the search reaches that chunk, in parts on the
  search's threads, instead of being built ahead on one thread while the chunk before still held
  its own table (only the first chunk's table was built in parts). The peak memory of such a search
  falls by up to one chunk's table; the reports do not change. For example, a human contig from
  MAKER's test data against its transposable-element proteins with `-word_size 6 -threshold 8` at
  32 threads peaks at 16,111 MiB instead of 19,103 MiB (84 %), and with the default word size at
  16 threads at 20 MiB instead of 22 MiB (91 %).
