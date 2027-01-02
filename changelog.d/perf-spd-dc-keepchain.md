- `blastn -task megablast` with many queries takes less time at many threads: the threads share the clearing of an
  array that one thread cleared for each batch of queries (31,168 cDNAs against 3 Mb of a genome: 5 % less time at 16
  threads, no change at one). Memory use and results do not change.
