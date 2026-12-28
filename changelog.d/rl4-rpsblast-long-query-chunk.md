- `rpsblast` now searches a protein query longer than 5,000,000 letters, as NCBI BLAST+ does (in
  overlapping pieces of 5,000,000 letters), with NCBI's output; before, LOSAT refused such a query.
  `deltablast`, which refused such a query in its search of the domain database, now searches it too.
