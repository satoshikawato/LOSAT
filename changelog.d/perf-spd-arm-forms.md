- On arm64 (Apple silicon, arm64 Linux) at one thread, three searches take forms that x86-64 and
  WebAssembly already had; results do not change. `megablast` builds its lookup table with the leaner
  word loop (E. coli Sakai against EDL933 x0.94 of the time), and `tblastn` with one or a few proteins
  and `blastx` with a short read find the subject words from one byte per table index where the
  lookup table is sparse (one yeast protein against the fly genome x0.85, a 300-nt query against
  four proteomes x0.98). Measured on arm64 Linux (Neoverse-N2, one core).
