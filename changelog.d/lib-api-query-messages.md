- Library (Rust): a search gives each query's search messages as values, the texts of the query's
  warning on the command line: a query of no letters or of `N` or `X` only, an `O` replaced by `X`,
  a database that an ID list left empty. `Outcome::query_messages` and `Batch::query_messages` hold
  one `QueryMessage` per message (`q_idx`, `round`, `severity`, `text`), whichever formats the call
  writes; `Outcome::messages_of(&query)` and `Batch::messages_of(&query)` give those of one query or
  of one psiblast round. With `query_stats` a program can tell a query that was not searched from one
  searched without a hit, and need not read the text of `diagnostics`, which stays as it was: a query
  that was not searched has no statistics; its message, where NCBI has one, says why. A call that
  fails gives the messages that came before the error (`Failed::query_messages`,
  `Batches::failed_query_messages`).
- Library: `run_batches` with `-matrix IDENTITY` (blastp, tblastn) warns the queries of the first
  batch only, as the command line does, that the composition-based statistics are off (before: the
  queries of every batch).
