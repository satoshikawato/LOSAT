- Rust library (`losat::api`): `PackedRecords` holds nucleotide records with their letters packed
  (about 2 bits per base), and `Inputs::packed` and `Inputs::packed_database` give them to a
  `blastn` search, whose results are the same as with `FastaRecord`s. Existing calls are unchanged.
  [Manual](docs/manual/src/libraries/rust.md#using-less-memory)
