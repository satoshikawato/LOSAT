- `blastn -task dc-megablast` (and `megablast` with a discontiguous template) does less work: in five
  searches at 4 and 8 threads it runs 21 to 59 % fewer instructions, and in searches of a genome with 1 to
  30 queries at one thread 24 to 50 % fewer. The scan for seeds works on blocks of words, and searches of
  many sequences at two threads or more take the same path as one thread. The results do not change.
