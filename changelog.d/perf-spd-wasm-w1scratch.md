- BLASTX with 8 threads or more is faster in WebAssembly (LOSAT Web and the WASI command): 400 genes against Swiss-Prot
  take 26.7 s instead of 45.6 s with 16 threads and 26.0 s instead of 65.5 s with 32. Each thread now keeps the working
  memory of the gapped alignment stage from one subject to the next. Reports do not change.
