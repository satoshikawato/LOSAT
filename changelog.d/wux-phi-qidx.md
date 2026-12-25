- LOSAT Web, the npm package `losat` and the library (`losat::api`): in psiblast's PHI-BLAST round (`-phi_pattern`),
  a query record without letters is searched with the next query that has letters, and NCBI's reports name the hits
  of that search by the first of them (outfmt 0 heads them `Query= <first query>` with its `Length=`, outfmt 6 writes
  its ID in `qseqid`). The library's HSP records, the Web results page and the npm package's records and subject values
  (stream 15) now name and group those hits by that query too, with its length, as the command line's reports do.
  Before, they named the query that has letters, so the Web page showed those hits under another query than the
  reports. Where that first query has no letters, the Query Cover of its subjects shows `N/A`, as NCBI's tabular
  writes `qcovs` there, and sorts after the subjects that have a number, in both directions.
  The Graphic Summary and the Dot Plot then span the positions of its HSPs, which lie on the query searched with it.
