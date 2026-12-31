- losat library and pylosat: the list of `-seqidlist`, `-gilist`, `-ipglist`, `-taxids`, `-taxidlist` and their `-negative_`
  forms is read once for each opening of the database. The query batches of `run_batches` and `Search.batches` and the
  calls of a session read it again each time. A session still reads it again where the file has changed.
