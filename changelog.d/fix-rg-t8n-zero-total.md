- A version 4 database whose index header gives one or more sequences and a total length of 0, and whose offset
  arrays lie past the last 4,096-byte page of the file, now gives NCBI BLAST+ 2.17.0's result in `blastdbcmd -info`
  ("2 sequences; 0 total residues"), `blastdbcmd -list` and `blastdb_aliastool -dblist`, where LOSAT refused it when
  it opened the database (exit status 1). LOSAT read the length of the first sequence there for the statistics of a
  search; it now reads it only in the searches, as NCBI's search setup does, and a search refuses the database where
  that length lies past the page (NCBI reads memory past its mapping there) in the words of an index file that ends
  inside its offset arrays, as before.
