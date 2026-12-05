- `blastp -task blastp-fast` (the compressed lookup table) needs less memory at its peak when many
  queries fit one block of letters but their words would not fit one table: the block is now closed
  at a query batch boundary while its table is built, so the peak holds the table of one block
  instead of one table of every word.
- The same searches in several blocks at more than one thread need less memory at their peak: the
  next block's table is no longer built beside the table of the block being searched. Its entries
  are first recorded, 4 bytes each, with the pages returned as the build reads them, and the table
  is laid out on the vectors of the table in use once that block's preliminary stage is done, beside
  the rest of its search. On Linux the record is kept off transparent huge pages.
