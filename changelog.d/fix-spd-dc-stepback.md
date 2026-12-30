- `blastn` with `-db_soft_mask` on a database whose masks are stored out of order writes BLAST+'s rows at one
  thread in these searches too: `-task dc-megablast` could report a hit at another place of the query than BLAST+,
  where the query holds several copies of the sequence; `megablast` and `blastn` with a `-window_size` below the
  word size could report hits that BLAST+ does not; and `-off_diagonal_range` could change the reported hits where a
  database sequence is shorter than a word. Searches without `-db_soft_mask` give the same rows as before, and so do
  databases whose masks are in order, as `makeblastdb` stores those of `dustmasker` and `windowmasker`.
