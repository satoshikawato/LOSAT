- `blastn`, `megablast` and `dc-megablast` searches with two threads or more against a database in which one sequence
  holds most of the letters (a genome and its plasmids, a chromosome and a few short contigs) are faster: all threads
  now work on the long sequence together, where one thread searched it, sometimes twice. Reports do not change.
