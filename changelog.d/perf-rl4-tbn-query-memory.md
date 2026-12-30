- TBLASTN: a search with one very long protein query takes less memory. The step that aligns the hits again held a copy
  of the whole query for each of dozens of hit regions at a time; it now reads the one copy that the search already
  has. With a query of 1,000,000 letters the private memory was about 4 times NCBI BLAST+'s. The other protein searches
  no longer copy the query for each matching sequence either. Results do not change.
