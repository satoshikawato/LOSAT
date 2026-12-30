- `deltablast -show_domain_hits -parse_deflines -num_iterations 0` with `-outfmt` 13 to 16 and several queries of one Seq-id
  read together (for example two queries `lcl|z1`, or `5` and `lcl|5`): the domain sections and the first rounds of those queries
  now go into the one XML2 or JSON report that NCBI BLAST+ 2.17.0 writes for them, also where another query stands between them
  (`z1 z2 z1`: the first query's round 1 goes into the report of the third query's section). LOSAT wrote other bytes without a
  message. With any `-num_iterations`, where such a report goes on over several query batches and `-db` and the domain database
  answer one Seq-id (such as `pdb|2xyz|B` and `pdb|2XYZ|B`) by two sequences, of which NCBI shows one, LOSAT now ends in an
  error instead of writing both.
- `deltablast -show_domain_hits` with rounds (`-num_iterations` other than 1) and `-outfmt` 13 to 16 no longer refuses a run
  because a query batch loads a sequence that also holds the Seq-id of a hit in the report before it: NCBI BLAST+ writes that
  report before the load.
