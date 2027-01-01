- WebAssembly `tblastx` with many threads is faster when a search links many small groups of HSPs: the threads no longer
  wait for each other to get memory for each group. 20 *D. melanogaster* cDNAs against the zebrafish cDNAs with the
  threaded WASI build in Node.js: 6.5 -> 4.5 s at 32 threads, 6.7 -> 6.5 s at 16. The output is unchanged.
