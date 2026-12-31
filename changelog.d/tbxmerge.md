- `tblastx` of many short subjects makes far fewer small memory allocations: the lists between a subject's scan and the
  linking of its hits, and its translated frames, are kept by each thread from subject to subject. LOSAT Web's threads
  share one allocator and waited for each other there. The output is the same.
- `tblastx` against long sequences (3.1 Mb or more, such as bacterial genomes and chromosomes) reuses the memory of
  their translated frames on Linux instead of leaving unused pieces of it resident.
