- `blastn -task dc-megablast` (and `megablast` with a discontiguous template) does less work: in five
  searches of many sequences at 4 and 8 threads it runs 21 to 59 % fewer instructions, and 22 % fewer in
  a search of a genome at one thread. The scan for seeds works on blocks of words, and searches of many
  sequences at two threads or more take the same path as one thread. The results do not change.
