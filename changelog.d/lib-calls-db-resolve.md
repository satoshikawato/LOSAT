- Rust library: `resolve_database` tells which database a search will use, without a search: the search path,
  the name, the kind of its sequences, its volumes, alias files and files. It opens the database as the search
  does, so a database that is not there, an id list that it cannot serve or a masking id that it does not have
  is the search's own error, before the search starts.
