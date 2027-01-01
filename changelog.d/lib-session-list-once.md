- losat library and pylosat: a call reads the list of `-seqidlist`, `-gilist`, `-ipglist`, `-taxids`, `-taxidlist` or their
  `-negative_` forms once. The query batches of `run_batches` and `Search.batches`, the output formats that need a search of
  their own and the searches of an archive no longer read it again. The calls of a session read it again only where the
  database is opened again, for example after the file has changed.
