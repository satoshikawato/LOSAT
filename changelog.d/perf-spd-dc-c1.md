- `blastn -task dc-megablast` (and `megablast` with a discontiguous template) does less work: in five
  searches at 4 and 8 threads it runs 21 to 59 % fewer instructions, and with 1 or 3 queries at one thread
  23 to 46 % fewer against a genome and 13 to 22 % fewer against databases of sequences of 24 to 300
  letters. The scan for seeds works on blocks of words, and searches of many sequences at two threads or
  more take the same path as one thread. The results do not change.
