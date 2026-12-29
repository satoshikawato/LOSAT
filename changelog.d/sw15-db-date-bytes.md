- A BLAST database whose date is damaged is read as NCBI BLAST+ reads it. `losat blastdbcmd -info`
  and `-list` with `%d` write a date that is not UTF-8 text as the index file holds it, where they
  refused the database, and the `Posted date:` line of a search report holds the same bytes, where
  it held replacement characters. A search of several databases (`-db "a b"`) whose dates differ
  and of which one cannot be read now runs, where every program refused the list.
