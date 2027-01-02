- `rpstblastn` with a `-db` alias file whose `FIRST_OID`, `LAST_OID` or `OIDLIST` leaves out a
  reported profile whose ID's lookup fails on the ID itself (such as `gnl|PIG|abc`) now reports that
  profile as itself; before, it stopped with a database error and exit status 2.
- `deltablast` with a `-rpsdb` alias file whose `FIRST_OID`, `LAST_OID` or `OIDLIST` leaves out profiles before those it
  keeps: LOSAT now builds the PSSM from the conserved domains that the search found—including a left-out domain or one
  whose ID lookup fails (such as `gnl|PIG|abc`)—and stops with exit status 3 where the domain database lacks its
  `.wcounts` or `.obsr` file. It built the PSSM of another domain, refused the domain, or stopped with a database error
  and exit status 2; NCBI BLAST+ 2.17.0 crashes on a left-out domain and stops with exit status 255 on a failed ID
  lookup.
