- `blastp`, `psiblast` and `deltablast` in the WebAssembly build and on x86-64 CPUs with SSE4.1 but without AVX2 take one
  loop over the word hits for every query size (word sizes 5 to 7, `blastp-fast`'s default among them,
  use other tables and do not change): eight or more hits of a lookup cell are tested in 128-bit vectors,
  fewer one at a time. Before, queries with few hits per cell, such as a short protein alone, took another
  loop, which had no vectors. @@NUMBERS@@ The reports are the same, and searches
  on CPUs with AVX2 and on aarch64 do not change.
