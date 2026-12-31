- Python (`pylosat`): `Search.resolve(db)` tells which database a search will use, without a search. It
  returns a `ResolvedDatabase`: the search path, the name, the kind of its sequences, its volumes, alias files
  and files, and the warnings of the opening (`diagnostics`). It opens the database as the search does, so a
  database that is not there, an id list that it cannot serve or a masking id that it does not have raises the
  search's own exception, before the search starts.
- Rust library: `resolve_database` with `Inputs::database(&[], name)` also takes a psiblast search with
  `-msa_master_idx` or `-ignore_msa_master`; it was an argument error.
