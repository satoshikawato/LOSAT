- `blastp`, `blastx` and `tblastn` with a large `-word_size` (as `-task blastp-fast` uses) and a low `-threshold`: a
  query batch whose lookup table holds billions of query words takes less memory than before. The largest tables (more
  than about 4.3 billion words, in some searches more than about 2.1 billion) now take the memory NCBI BLAST+ 2.17.0's
  table would take with enough banks (before, about a third more), and in most searches a table of about 2.1 to 4.3
  billion words is built once, where LOSAT first spent time on a build it then dropped. Reports do not change.
