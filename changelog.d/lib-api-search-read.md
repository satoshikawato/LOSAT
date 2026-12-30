- Rust library (`losat::api`): records read once with `read_input_records` now give what a caller
  needs to search them again. `Search::record_id(role, &record)` is the `Id` that the search's
  reports write for a record (the `qaccver` and `saccver` columns of `-outfmt 6`), from the code
  that fills `HspRecord::query_id` and `subject_id`, except for the records that its documentation
  names. Where a query record does not read, `QueryError::search_error()` is the error that a search
  of the records returns after the reports of the earlier query batches, and
  `QueryError::warnings()` the reader's messages about that record. The records of
  `read_input_records` now carry the program, `-parse_deflines` and, with `-parse_deflines`, the
  query's `-strand` of their reading, and a search with other values refuses them with `Error::Argv`
  naming the option; before, it searched them as given, and its reports could differ from the
  command line's. A subject read under another `-strand` is still searched (the subject reader does
  not take `-strand`), and so is a query without `-parse_deflines` (its records are the same).
  `InputRecords::against`, `InputRecords::pssm` and `InputRecords::msa` search such records against
  the subject records of another reading, a PSSM file or an alignment file. Records given to
  `Inputs::new` from `read_fasta`, `read_inputs` or `FastaRecord::new` are searched as before.
