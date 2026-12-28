- `rpsblast` and `rpstblastn` with a `-db` alias file whose `FIRST_OID`, `LAST_OID` or `OIDLIST` leaves out a profile
  that the search finds, where that profile's id is one whose database lookup fails on the id itself (such as
  `gnl|PIG|abc`): NCBI BLAST+ 2.17.0 reports such a profile as it does when the alias includes it, and LOSAT now writes
  the same output, warnings and exit status (`Unknown`, and with `-outfmt 0` that lookup's error and exit status 255
  after the list of hits; NCBI BLAST+'s order where hits tie; the warning `Error pre-fetching sequence data` also where
  the profile is past `-max_target_seqs`). It stopped with a database error and exit status 2. LOSAT still
  refuses three cases with exit status 1: `-outfmt 6`, `7` or `10` with `sacc` or `saccver` among the fields (the
  default fields have `saccver`), where NCBI BLAST+ stops on a null pointer with exit status 255, and the `staxid`
  field in such a profile's row, where NCBI BLAST+ prints a number it never set (both after the same output as NCBI
  BLAST+ up to them); and a search that also reports a left-out profile with an ordinary id.
- `deltablast` with a `-rpsdb` alias file whose `FIRST_OID`, `LAST_OID` or `OIDLIST` leaves out profiles before those it
  keeps: LOSAT now builds the PSSM from the conserved domains that NCBI BLAST+ 2.17.0 does, and stops with its exit
  status where a domain's id lookup fails on the id itself (255) or the domain database lacks its `.wcounts` file
  (3). It built the PSSM of another domain (other E-values and hits), refused the domain, or stopped with a database
  error and exit status 2. A search that finds a left-out domain with an ordinary id, where NCBI BLAST+ crashes, is
  refused with exit status 1.
- `rpstblastn` over several database volumes with `-max_target_seqs` and no `SEQIDLIST`: a profile past that limit no
  longer stops the search because its id is one whose database lookup fails (such as `gnl|PIG|abc`) or, with
  `-parse_deflines`, is the id of a query. LOSAT now writes NCBI BLAST+ 2.17.0's report of the profiles within the limit
  and its warning `Error pre-fetching sequence data` where NCBI BLAST+ writes it; it refused these searches with exit
  status 1. `-outfmt 18`, which reads the profiles past the limit too, is now written where such a profile's id is not
  that of a query, and still refused with exit status 1 where it is.
- `blastx` and `tblastn` with `-db` and `-parse_deflines`: a sequence whose database lookup fails on the id itself (such
  as `gnl|PIG|x001`) no longer causes the warning `Error pre-fetching sequence data` where a query of the same query
  batch has that id, as in NCBI BLAST+ 2.17.0 (`-outfmt 18`, or `-outfmt 6` with fields that read nothing of the
  sequence, such as `qseqid evalue`).
