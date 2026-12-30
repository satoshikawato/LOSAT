- Python (`pylosat`): a search gives each query's search messages as values, as the Rust library
  does: `Outcome.query_messages` and `Batch.query_messages` hold one `QueryMessage` per message
  (`q_idx`, `round`, `severity`, `text`), whichever formats the call writes, and
  `messages_of(query)` gives those of one query or of one psiblast round. For a query that was not
  searched (`query_stats` is `None`, as before) the message, where NCBI has one, says why, so a
  script need not read the text of `diagnostics`, which stays as it was. The exceptions carry
  `query_messages` too: those that `Search.run`, or the failing step of `Search.batches`, had given
  before the failure, and an empty list for every other call. `Search.run_to_file` gives no
  messages as values; they are in its diagnostics.
