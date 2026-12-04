- DELTA-BLAST: a query with pyrrolysine (O) letters no longer gets the warning "One or more O characters replaced by X"
  on standard error or in the BLAST XML iteration messages of its search, as NCBI BLAST+ 2.17.0 writes none there; the
  domain section of `-show_domain_hits` keeps the warning, as NCBI's does.
