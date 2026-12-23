- `rpsblast` and `rpstblastn` with a `-db` alias file whose `FIRST_OID`, `LAST_OID` or `OIDLIST` leaves out a profile
  that the search reports, where that profile's id is one whose database lookup fails on the id itself (such as
  `gnl|PIG|abc`): LOSAT now writes the same output and exit status as NCBI BLAST+ 2.17.0, which reports such a profile as
  it does when the alias includes it (`Unknown`, and with `-outfmt 0` that lookup's error and exit status 255 after the
  list of hits), in NCBI BLAST+'s order where hits tie. It stopped with a database error and exit status 2.
