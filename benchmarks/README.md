# LOSAT benchmarks

Each directory holds one set of measurements of LOSAT against NCBI BLAST+ 2.17.0: the inputs, the
measured values and the scripts that make its tables and figures.

| Set | Measured | Machine |
| --- | --- | --- |
| [v0.2.0](v0.2.0/README.md) | LOSAT v0.2.0, one build (`6739af03d`), in seven figures: 126 searches in 12 modes, `makeblastdb` and `rpsbproc`; 21 complete runs of 14 published tools; database size up to `core_nt` (319 GB, warm and cold cache), number of queries, and 1 to 16 threads; SCOPe40, UniRef50 and SILVA 144 against DIAMOND, MMseqs2 and vsearch; WebAssembly; v0.1.0 against v0.2.0; and seven searches and the 21 complete tool runs under a memory limit | Two Intel Xeon Gold 6338 CPUs (64 cores), Linux |
| [db6-small](db6-small/README.md) | `-db` searches (megablast, blastn, blastp, blastx) on small public databases at 1, 8 and 16 threads, and database construction, during v0.2.0 development | Two Intel Xeon Gold 6338 CPUs |
| [v0.1.0](v0.1.0/README.md) | LOSAT v0.1.0: output comparison and execution time of `blastn`, `blastp` and `tblastx` with `-subject`, native at 1 and 8 threads and WebAssembly | Intel Core i9-14900HX, Ubuntu 24.04 under WSL2 |
