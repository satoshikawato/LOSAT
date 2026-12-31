- On arm64 (Apple silicon, arm64 Linux), in WebAssembly and on x86-64 CPUs without AVX2, `megablast` runs each
  distance of its greedy traceback (default gap costs) in two passes per block of diagonals instead of three, as
  x86-64 CPUs with AVX2 already did. The reports and the memory do not change. E. coli Sakai against EDL933 takes 5
  to 6 % less time on arm64 Linux with Neoverse-N2 and 3 % less with Neoverse-V3 (one core); Sakai against MG1655
  takes 5 to 6 % less in WebAssembly (Node). Searches with few or short alignments keep their time. Apple silicon
  runs the same code; it was not timed.
