- A version 4 database whose index file (`.pin`, `.nin`) states 2^31 sequences or more is now read as NCBI BLAST+
  reads it, where LOSAT refused it before ("index file holds more sequences than a signed 32-bit count", exit status
  1): the count is NCBI's signed 32-bit number (2^31 reads as -2,147,483,648, 2^32 - 1 as -1) and the volume holds
  no sequence. `blastdbcmd -info` prints the negative count, `-entry all` prints nothing, `-list` lists the
  database, `blastdb_aliastool` writes the negative `NSEQ`, `makeblastdb -input_type blastdb` says "No volumes were
  created.", the maskers' `-infmt blastdb` write an empty file, and the searches report the negative count and the
  effective search space NCBI computes from it (blastn with -2,147,483,648 ends with "LOSAT engine error: The
  average subject length is too short", exit status 3, as NCBI does). `blastdbcheck`, where NCBI draws OIDs without
  end, gives its refusal of a sample of a database that includes none of its OIDs. A database that has such a
  volume beside a volume that holds sequences stays refused (exit status 1).
