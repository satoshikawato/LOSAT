- `blastn -task dc-megablast` (and `megablast` with a discontiguous template) does less work: in five
  searches at 4 and 8 threads it runs 21 to 59 % fewer instructions, in searches of a genome with 1 or 3
  queries at one thread 24 to 47 % fewer, and in databases of sequences of 24 to 300 letters 14 to 23 %
  fewer. The scan for seeds works on blocks of words, and searches of many sequences at two threads or
  more take the same path as one thread. The results do not change.
