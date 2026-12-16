- `losat blast_formatter` now writes NCBI BLAST+ 2.17.0's bytes for archives whose alignments name a
  `pir` or `prf` accession alone (`pir|AB12|`) that a query or `-subject` sequence holds only as a name
  (`gb||AB12`): where the scope holds another accession that starts with the same letters in that
  id type at the moment of the lookup (`gb|ABXY|`, in any letter case), NCBI does not take the name
  for the accession and shows the database sequence, and LOSAT now does the same in every output
  format, with and without `PRE_FETCH_SEQS_LIMIT=0`. Before, LOSAT showed the query's id, title and
  letters there.
