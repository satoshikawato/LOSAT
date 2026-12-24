- BLASTX now returns the staging memory of its lookup-table build to the system group by group, as soon as each group
  of buckets is placed, instead of holding all of it until the table is complete. The peak memory of a search whose
  peak is a large table build falls by up to about 30 %, and such a search takes no longer; the reports do not change.
  For example, a human contig from MAKER's test data against its transposable-element proteins with `-word_size 6
  -threshold 8` at 16 threads peaks at 11,460 MiB instead of 16,074 MiB (71 %), in 63 s instead of 70 s. The Web app
  keeps these pages (WebAssembly cannot return them).
