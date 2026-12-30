- `blastn`, `megablast` and `dc-megablast` searches with two threads or more are faster where a few sequences hold most
  of the letters of the database (a genome and its plasmids, a chromosome and many short contigs): all threads now work
  on each long sequence together, where one thread searched it, sometimes twice, and then share out the short ones. A
  `-subject` search of a long record beside many short ones is faster too. Reports do not change.
