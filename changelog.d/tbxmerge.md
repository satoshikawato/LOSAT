- `tblastx` of many short subjects makes far fewer small memory allocations: the lists between a subject's scan and the
  linking of its hits, and its translated frames, are kept by each thread from subject to subject. LOSAT Web's threads
  share one allocator and waited for each other there. The output is the same.
