- `blastp` with `-word_size 5` or `-word_size 7` (either task), and `blastp -task blastp-fast` or
  `-word_size 6` with a `-threshold` well below the default, need less memory at their peak where
  all the queries together are shorter than 50,000 letters but hold more words than one lookup table
  takes: such a search is now split between two queries into parts that each take one table, instead
  of building one table of every word. At the defaults of `-task blastp-fast` the words of 50,000
  letters fit one table, and nothing changes.
- `blastp -task blastp-fast` and `blastp` with `-word_size` 5 to 7, searched in several parts (the
  searches above, or two or more queries of more than 50,000 letters in all) at more than one
  thread, need less memory at their peak: the next part's lookup table is no longer built beside the
  table of the part being searched, but takes that table's memory once that part's search no longer
  reads it.
