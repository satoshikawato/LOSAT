- LOSAT Web runs a saved search strategy with its own query and subject: with a file chosen for `-import_search_strategy`
  and no Query or Subject in the form, the search takes them from the file, as on the command line. Before the search the form
  shows the file's sequences and the range of the query that is searched, or the name of the database that the file needs. A
  query or a subject given in the form is searched instead, and "Edit Search" puts the file back.
- `losat` (npm) and the engine's interface for LOSAT Web (version 25): `EngineGateway.strategyInputs` gives what the file
  of `-import_search_strategy` supplies to a search before it runs: the program, the query and subject sequences as
  FASTA, the range of the query that is searched, or the name of its database. Search results do not change.
