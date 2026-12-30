- rpstblastn is faster on long nucleotide queries with composition-based statistics (the default):
  the search for low-complexity regions runs once for each reading frame of a query instead of once
  for each match, and each match copies only the part of the frame around it. The reports do not
  change.
