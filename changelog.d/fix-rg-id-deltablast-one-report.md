- `deltablast -show_domain_hits -parse_deflines` with neighbouring queries of one Seq-id (for example two queries `lcl|z1`,
  or `5` and `lcl|5`) and `-outfmt` 13 to 16: the domain sections and the first rounds of those queries now go into the one
  XML2 or JSON report that NCBI BLAST+ 2.17.0 writes for them, where LOSAT wrote other bytes without a message. Where that
  report goes on over several query batches and `-db` and the domain database answer one Seq-id (such as `pdb|2xyz|B` and
  `pdb|2XYZ|B`) by two sequences, of which NCBI shows one, LOSAT now ends in an error instead of writing both.
