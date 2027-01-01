- On arm64 (Apple silicon, arm64 Linux), `tblastx` scans a query of about 2 Mb or more in slices of 128 Ki letters, one
  lookup table each, as it already did on x86-64 for long queries on many threads, so that a thread's diagonal table
  stays in its core's cache. The reports do not change. E. coli Sakai (5.5 Mb) against 300 kb of EDL933 takes 14 to
  27 % less time on arm64 Linux with Neoverse-N2 and 20 to 22 % less with Neoverse-V3 (one and four threads); 2.1 Mb of
  it takes 6 to 13 % less. The peak memory of these searches rises by 4 to 5 %. Shorter queries keep their time and
  memory. Apple silicon runs the same code; it was not timed.
- On x86-64, `tblastx` of a query of about 1.8 to 2.1 Mb against a subject sequence of more than 12.6 Mb (from 10 threads
  on), of 0.9 to 1.05 Mb against more than 6.3 Mb (from about 20) or of 0.45 to 0.52 Mb against more than 3.1 Mb (from
  about 40) runs on all threads; before, one thread searched each subject. The reports do not change.
