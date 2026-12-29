- `blastp`, `psiblast` and `deltablast` in the WebAssembly build and on x86-64 CPUs without AVX2 test the
  word hits of a lookup cell in 128-bit vectors for every query size (word sizes 5 to 7, `blastp-fast`'s
  default among them, use other tables and do not change); the hits of queries with few of them per
  cell, such as a short protein alone, were tested one at a time before. @@NUMBERS@@ The reports are the same, and searches
  on CPUs with AVX2 and on aarch64 do not change.
