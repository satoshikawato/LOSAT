- `psiblast` and `deltablast` with `-parse_deflines`, in a round that makes a PSSM (a further
  round, or `-save_pssm_after_last_round` with `-out_pssm` or `-out_ascii_pssm`), now run
  `-subject` searches that were refused because a subject record matches a query ID (apart from
  cases still refused on their own, such as `-query_loc`, later query batches, or `-outfmt 11`
  with `-in_msa`, `-in_pssm` or `-phi_pattern`): the next round and the saved PSSM read the
  query's letters for that record, also where they differ from the record's own letters, and
  `-outfmt 11` writes the archive of a run that saves its PSSM. Where the query's letters end
  before the alignment's range in the record, LOSAT writes NCBI BLAST+'s warning
  `Failed to retrieve sequence <id>` (to standard error and in the error document of `-outfmt 11`)
  and uses the query's letters for that row. In `-outfmt 11` with two rounds or `-num_iterations 0`
  where the found record has a hit in a round that makes a PSSM, LOSAT writes NCBI BLAST+'s archive
  and exits with status 3 (`Empty reference for the search database.`, in LOSAT's wording) instead
  of refusing. In `-outfmt 0` to `4` (without `-phi_pattern`, and except `-in_pssm` queries with
  lower-case `iupacaa` letters), a `-subject` record or `-db` sequence found by the display ID of
  its description line now gets the query's title in its description line in rounds that make a
  PSSM as well (before, `-subject` wrote the record's own title and `-db` was refused). Against
  `-db`, `psiblast` and `deltablast` rounds that make a PSSM from a database sequence found as the
  query by its alignment ID now write NCBI BLAST+'s output where a damaged taxonomy database made
  LOSAT refuse them (LOSAT, as NCBI BLAST+, reads nothing of that sequence from the database).
