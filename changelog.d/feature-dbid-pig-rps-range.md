- `rpsblast` and `rpstblastn` with a `-db` alias file whose `FIRST_OID`, `LAST_OID` or `OIDLIST` leaves out a profile
  that the search finds, where that profile's id is one whose database lookup fails on the id itself (such as
  `gnl|PIG|abc`): NCBI BLAST+ 2.17.0 reports such a profile as it does when the alias includes it, and LOSAT now writes
  the same output, warnings and exit status (`Unknown`, and with `-outfmt 0` that lookup's error and exit status 255
  after the list of hits; NCBI BLAST+'s order where hits tie; the warning `Error pre-fetching sequence data` also where
  the profile is past `-max_target_seqs`). It stopped with a database error and exit status 2. Two cases are refused
  with exit status 1 after the same output as NCBI BLAST+ up to them: `-outfmt 6`, `7` or `10` with `sacc` or `saccver`
  among the fields (the default fields have `saccver`), where NCBI BLAST+ stops on a null pointer with exit status
  255, and the `staxid` field in such a profile's row, where NCBI BLAST+ prints a number it never set.
- `deltablast` with a `-rpsdb` alias file whose `FIRST_OID`, `LAST_OID` or `OIDLIST` leaves out profiles before those it
  keeps: LOSAT now builds the PSSM from the conserved domains that NCBI BLAST+ 2.17.0 does and ends as it does (exit
  status 255 where a domain's id lookup fails on the id itself, 3 where the domain database lacks its `.wcounts` file).
  It built the PSSM of another domain (other E-values and hits), refused the domain, or stopped with a database error
  and exit status 2.
- `rpstblastn` over several database volumes with `-max_target_seqs`: a profile past that limit no longer stops the search
  because its id is one whose database lookup fails (such as `gnl|PIG|abc`) or, with `-parse_deflines`, is the id of a
  query. LOSAT now writes NCBI BLAST+ 2.17.0's report of the profiles within the limit, its warning `Error pre-fetching
  sequence data` where NCBI BLAST+ writes it, and `-outfmt 18`; it refused these searches with exit status 1.
