- Rust library (`losat::api`): `PackedRecords` holds nucleotide records with their letters packed
  (about 2 bits per base), and `Inputs::packed` and `Inputs::packed_database` give them to a
  `blastn` search, whose results are the same as with `FastaRecord`s. Two *Streptomyces* genomes, cut
  into 88,457 pieces of 1,000 bases and searched against each other in both directions with `run`
  (`-task megablast -outfmt 6`), peaked at 218 MiB instead of 294 with 12 threads and at 172 MiB
  instead of 261 with one thread, in the same time. Existing calls are unchanged.
  [Manual](docs/manual/src/libraries/rust.md#using-less-memory)
- Rust library (`losat::api`): with `-lcase_masking`, the lower-case letters after a `-` in a `blastn`
  subject record that the program made (`FastaRecord::new`) were shown one column too far right in the
  aligned rows. They are now in their own columns. Records read from FASTA were not affected.
