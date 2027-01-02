- Python (`pylosat`): `Search.read(query, subject)` reads FASTA inputs once. Its `query` and `subject`
  (either may be read alone) take the place of the `Sequences` in `Search.run`, `run_to_file`,
  `run_into`, `batches` and the calls of a `Session`, for any number of searches, which give the same
  reports, records and messages as with the `Sequences` without reading the files again. They are
  sequences of `Record`: the number, the id that the reports write (`qaccver`, `saccver`), the title,
  the length and the reader's messages about it, before any search. Where the reader refuses a query
  record, `query_error` is the exception that a search raises when it reaches that record. A search of
  another program or `parse_deflines` (with it, also another `strand` for the query) refuses the
  records with `ArgumentError`, which names the option. In `psiblast` with `parse_deflines`,
  records of two calls, or records beside `Sequences`, raise `SearchError` where a query has the id
  of a subject with other contents: read both in one call. `reversed` now takes an `HspTable`.
