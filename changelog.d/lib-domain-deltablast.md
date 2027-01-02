- Rust library and pylosat: `deltablast` runs in your process (`losat::api::Program::Deltablast`,
  `pylosat.Search("deltablast")`), against a database or sequences, with the command line's options and output
  bytes, its rounds (`-num_iterations`) and its PSSM files. The database of conserved domains is named by `-rpsdb`,
  as on the command line; a session (`open_session`) keeps it open between its calls.
- `losat deltablast -subject` with sequences of which none has letters ends as NCBI BLAST+ does, without a hit; LOSAT
  crashed there since v0.2.0.
- Rust library (`run_batches`) and pylosat (a search without a report): `psiblast` with `-parse_deflines` against
  sequences, in several rounds, no longer panics, or writes a wrong PSSM file (`-save_each_pssm`), where a query has
  the Seq-id of a query of an earlier batch. It did since v0.2.0 (the wrong file without a message, where the earlier
  query is the first and the longer one); the command line did not.
- Rust library (`run_batches`) and pylosat (a search without a report): `blastp`, `blastx` and `tblastn` with
  `-parse_deflines` and `-query_loc` against sequences give the command line's results where a query has the
  Seq-id of a query of an earlier batch and more letters. Since v0.2.0 such a batch could be searched in two parts, and
  the search then ended with an error where the last queries have no letters in the interval. `tblastx` with
  `BATCH_SIZE=0` and `blastn` with `CHUNK_SIZE=1000` end with the command line's error there too.
