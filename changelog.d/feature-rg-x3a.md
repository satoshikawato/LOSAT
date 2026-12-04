- `blastp -task blastp-fast` and other BLASTP searches with the compressed lookup table need less
  memory at their peak when many queries fit one block of letters but their words do not fit one
  table: the block is now closed at a query batch boundary while its table is built, so the peak
  holds one block's table, and no separate counting pass runs before the search.
- The same searches in several blocks at more than one thread need less memory at their peak: each
  block's table, the next block's included, is now built from a record of 4 bytes per entry whose
  pages are returned as the build reads them, in place of 8 bytes per entry held beside the table in
  use. On Linux the record is kept off transparent huge pages, which held up to 2 MiB per record
  block beyond the entries written.
