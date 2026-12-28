- `losat blast_formatter`: an archive of a `-db` search whose subject id is a `pir` or `prf`
  accession alone (such as `pir|AB12|`) that the database holds on a later definition line of a
  sequence whose first line has that name alone (`lcl|AB12|gb||AB12`) now gives the same report as
  NCBI BLAST+ 2.17.0 where NCBI BLAST+ finds that sequence by the name; before, LOSAT stopped with an
  error.
  Where another hit's subject id is an id of that first line (`lcl|AB12`), NCBI BLAST+ writes the
  two hits of that one sequence with different description lines; there LOSAT's pairwise,
  query-anchored and organism reports (`-outfmt 0` to `4` and `18`) stop with a named error.
- `losat blast_formatter`: where the database lookup of a hit's subject id finds, by a name alone, a
  sequence none of whose ids is that subject id (`pir|ABCDE12|` finding `lcl|ABCDE12|gb||ABCDE12`),
  NCBI BLAST+ 2.17.0 does not take that sequence and asks NCBI's servers for the subject; LOSAT now
  stops with a named error there instead of writing that other sequence's report. Where an earlier
  hit of the same query already loaded that sequence by its own id (a hit that the report writes: a
  hit past `-num_descriptions` and `-num_alignments` loads nothing) and `PRE_FETCH_SEQS_LIMIT=0` is
  set, NCBI BLAST+ asks no server and writes that sequence for both hits; LOSAT gives the same report
  there, also for a name that NCBI BLAST+ reads as an accession (`pir|AB12|` with
  `lcl|AB12|gb||AB12`), where it stopped with an error before.
