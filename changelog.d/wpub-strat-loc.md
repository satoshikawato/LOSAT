- A search strategy that was saved from a run with `-query_loc` is now searched in the whole saved range: a file
  saved with `-query_loc 10-100` is searched from letter 10 to letter 100 with `-import_search_strategy`, on the
  command line, in LOSAT Web and in the library. LOSAT used to copy a bug of NCBI BLAST+ 2.17.0, which stops at letter
  99 and can so miss or shorten a hit at the end of the range, and which searches the whole query for a range of 1-2.
  A file whose saved range has fewer than two letters is refused, as before, with a message that says so: a run saves
  one when its first query ends where `-query_loc` begins. `-query_loc` beside `-import_search_strategy` sets the range.
