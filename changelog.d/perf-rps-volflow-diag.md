- `rpsblast`, `rpstblastn` and `deltablast`'s domain search use all threads on every volume of a
  profile database, also for a single query. One 300 kb nucleotide query against CDD on 16 threads
  takes about 40 % less time than before, with no more memory. On one thread they need 2 % to 15 %
  fewer instructions. Results are the same.
