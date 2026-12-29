- Rust library (`losat::api`): `PackedRecords` holds nucleotide records with their letters packed
  (about 2 bits per base), and `Inputs::packed` and `Inputs::packed_database` give them to a
  `blastn` search, whose results are the same as with `FastaRecord`s. Two *Streptomyces* genomes, cut
  into 88,457 pieces of 1,000 bases and searched against each other in both directions with `run`
  (`-task megablast -dust no -max_target_seqs 1`, `-outfmt 6`), peaked at 218 MiB instead of 294 with
  12 threads, in the same time, and at 172 MiB instead of 261 with one thread. Existing code needs no
  change. [Manual](docs/manual/src/libraries/rust.md#using-less-memory)
- Rust library (`losat::api`): in `blastn`'s aligned rows, the lower-case (masked) letters after a `-`
  in a record that the program made (`FastaRecord::new`) were shown one column too far right. They are
  now in their own columns. Records read from FASTA were not affected.
- `blastn` with `-outfmt 13`, `14`, `15` and `16`: in a gapped hit on the minus strand, a letter of the
  query row at the edge of a masked region (`-dust`, on by default, or `-lcase_masking`) could be written
  in the other case than NCBI BLAST+ writes it. The masked query row is now the same.
- `tblastn` and `blastx` with the field `sallgi`: for a database sequence of several definition lines
  whose id is the one that BLAST gives a query without `-parse_deflines` (`lcl|Query_1`), LOSAT wrote
  `0;0` where NCBI BLAST+ writes `0`. LOSAT now refuses such a search with a message, as it does for the
  other fields that differ there.
