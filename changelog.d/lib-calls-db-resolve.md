- Rust library: `resolve_database` tells which database a search will use, without a search: the search path,
  the name, the kind of its sequences, its volumes, alias files and files, as `blastdbcmd -metadata` and
  `-show_blastdb_search_path` print them. It opens the database as the search does, so a database that is not
  there, a list or a masking that it cannot serve is the search's own error, before the search starts.
