- `rpstblastn` with a `-db` alias file whose `FIRST_OID`, `LAST_OID` or `OIDLIST` leaves out a
  reported profile whose ID's lookup fails on the ID itself (such as `gnl|PIG|abc`) now reports that
  profile as itself; before, it stopped with a database error and exit status 2.
- `deltablast` with a `-rpsdb` alias file whose `FIRST_OID`, `LAST_OID` or `OIDLIST` leaves out profiles before those it
  keeps: LOSAT now builds the PSSM from the conserved domains that NCBI BLAST+ 2.17.0 does, and stops with its exit
  status where a domain's id lookup fails on the id itself (255) or the domain database lacks its `.wcounts` file
  (3). It built the PSSM of another domain (other E-values and hits), refused the domain, or stopped with a database
  error and exit status 2. A search that finds a left-out domain with an ordinary id, where NCBI BLAST+ crashes, is
  refused with exit status 1.
