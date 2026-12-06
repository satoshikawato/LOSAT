- `blastp` with `-word_size 5` or `-word_size 7` (either task), and `blastp -task blastp-fast` or
  `-word_size 6` with a `-threshold` well below the default, need less memory at their peak with two
  or more queries whose words take more than one lookup table, where the queries before the last
  one hold at least 10,000 and fewer than 50,000 letters together: such a search is now split
  between two queries into parts that each take one table, instead of building one table of every
  word. A single query, or fewer than 10,000 letters before the last query, is not split. At the
  defaults of `-task blastp-fast` the words of 50,000 letters fit one table, so these searches are
  not split.
- `blastp -task blastp-fast` and `blastp` with `-word_size` 5 to 7, searched in several parts at
  more than one thread (the searches above, or queries where those before the last one hold 60,000
  letters or more), need less memory at their peak: the next part's lookup table is no longer built
  beside the table of the part being searched, but takes that table's memory once that part's
  search no longer reads it. Neither change applies with `-query_loc` or to some reports, which
  LOSAT writes from one search of all the queries.
