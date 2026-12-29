- `blastp`, `psiblast` and `deltablast` in the WebAssembly build and on x86-64 CPUs with SSE4.1 but without AVX2
  take one loop over the word hits for every query size (word sizes 5 to 7, `blastp-fast`'s default among them,
  use other tables and do not change): eight or more hits of a lookup cell are tested in 128-bit vectors,
  fewer one at a time. Before, queries with few hits per cell, such as a short protein alone, took another
  loop, which had no vectors. In the WebAssembly build, on one thread, two proteins
  (350 residues in all) against the fruit fly proteome take 8 % less time, one protein of 500 to 1,800 residues
  against the yeast proteome 2-4 %, three or ten proteins 1 %; a search of a thousand proteins does not change. On x86-64 with
  the 128-bit instructions, one to fifteen proteins (50 to 6,000 residues in all) against the fly proteome take 5-8 % fewer CPU
  cycles. The reports are the same, and searches
  on CPUs with AVX2 and on aarch64 do not change.
