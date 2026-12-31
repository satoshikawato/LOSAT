- blastx with 2 or more threads: the thread that searched a database sequence now also computes the
  links and e-values of its hits and drops those over the e-value limit, as in NCBI BLAST+. One
  thread did this for every sequence before and held up the others, most of all in WebAssembly at 32
  threads. The output is the same.
