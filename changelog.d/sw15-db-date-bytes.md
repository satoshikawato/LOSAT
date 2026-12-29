- The date of a damaged BLAST database that is not UTF-8 text is written as the index file holds it,
  as NCBI BLAST+ writes it: `losat blastdbcmd -info` and `-list` with `%d` refused the database, and
  the `Posted date:` line of a search report held replacement characters. A search of several
  databases (`-db "a b"`) whose dates differ and of which one cannot be read now runs, where every
  program refused the list. One name of such volumes (an alias file) still ends a search, now with
  NCBI's message and exit status 255, and `losat blastdbcmd` still refuses both.
