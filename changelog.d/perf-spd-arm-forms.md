- On arm64 (Apple silicon, arm64 Linux) three searches take forms that x86-64 and WebAssembly
  already had; results do not change. `tblastn` with one or a few proteins and `blastx` with a short
  read find the subject words from one byte per table index where the lookup table is sparse (one
  yeast protein against the fly genome x0.78-0.85 of the time, a 300-nt query against four proteomes
  x0.98), and `megablast` at one thread with a genome-sized query (about 150 kb or more) against
  subjects that are not much larger builds its lookup table with the leaner word loop (E. coli Sakai
  against EDL933 x0.93-0.94). Measured on arm64 Linux (Neoverse-N2 and V3, one core). On every CPU
  without AVX2, `tblastn` and `blastx` no longer build the byte table for lookup tables that are not
  sparse.
