- tblastx: with many threads, linking the HSPs of large subjects holds less memory: the scratch arrays of a
  group come from sets that all threads share instead of staying in each thread's own free space. The output is
  unchanged.
