- LOSAT Web: makeblastdb no longer holds the database that it makes in memory until the run ends: its files go
  to the browser's storage while the run writes them. For a FASTA of 10 billion bases (2.8 GB as `.gz`) the page's memory
  peaks at about 0.5 GiB instead of 2.7 GiB. Where the browser does not let the site store files (a private
  window of Firefox or Safari), the database still stays in memory.
- Web engine (npm package `losat`): `ToolSinks.onDirectoryFile` takes the files that a tool run writes in its
  directory (makeblastdb's database) while the run writes them; without it they come at the end, as before.
  For code that runs a module itself, `RunDirectory.open` takes `give`, and `giveWritten` replaces `takeWritten`.
