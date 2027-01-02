- `deltablast -show_domain_hits` with a `-rpsdb`: with `-num_iterations` other than 1, NCBI BLAST+ 2.17.0 formats the
  domain sections with no prefetch, so where a section's fields read nothing of the domain sequences (such as
  `-outfmt "6 qseqid evalue bitscore"`), LOSAT no longer
  writes there a warning of the domain database that NCBI BLAST+ does not write (such as an alias with an id list,
  which posts one at its first read: two lines, where LOSAT wrote three). With one round, NCBI BLAST+ prefetches the
  batch's domain results once, so LOSAT now counts the domain Seq-aligns of every query of the batch against
  `PRE_FETCH_SEQS_LIMIT`, not each section's own: where each section was within the limit and the batch is not, LOSAT
  read domain sequences that NCBI BLAST+ does not read and wrote a warning of the domain database that NCBI BLAST+
  does not write. Also with one round, where a file of the taxonomy database cannot be read, the batch's one domain
  prefetch writes NCBI BLAST+'s `Error pre-fetching sequence data` once, where LOSAT wrote it for each query's section.
- `deltablast` with `-db`, where a file of the taxonomy database cannot be read: the main search prefetches a query
  batch's results once, and NCBI BLAST+ 2.17.0 writes its `Error pre-fetching sequence data` once for the batch, which
  LOSAT now does too. It wrote it for each query where `-db` holds no parsed Seq-ids, and not at all where only a
  query after the batch's first one with hits had a reported sequence with a taxid.
