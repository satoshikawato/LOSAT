- `rpstblastn` with a `-db` alias file whose `FIRST_OID`, `LAST_OID` or `OIDLIST` leaves out a profile that the search
  finds, where that profile's ID is one NCBI BLAST+ cannot look up (such as `gnl|PIG|abc`): LOSAT now writes the
  profile as itself, with exit status 0. Before, it stopped with a database error and exit status 2.
- `deltablast` with a `-rpsdb` alias file whose `FIRST_OID`, `LAST_OID` or `OIDLIST` leaves out profiles before those it
  keeps: LOSAT now builds the PSSM from the conserved domains that NCBI BLAST+ 2.17.0 does, and stops with its exit
  status where a domain's id lookup fails on the id itself (255) or the domain database lacks its `.wcounts` file
  (3). It built the PSSM of another domain (other E-values and hits), refused the domain, or stopped with a database
  error and exit status 2. A search that finds a left-out domain with an ordinary id, where NCBI BLAST+ crashes, is
  refused with exit status 1.
- `rpstblastn` over several database volumes with `-max_target_seqs` and no `SEQIDLIST`: a profile past that limit no
  longer stops the search because its ID is one NCBI BLAST+ cannot look up (such as `gnl|PIG|abc`) or, with
  `-parse_deflines`, is also a query's ID. LOSAT now writes the report, with exit status 0; before, it refused these
  searches with exit status 1.
- `blastx` and `tblastn` with `-db` and `-parse_deflines`: a sequence whose database lookup fails on the id itself (such
  as `gnl|PIG|x001`) no longer causes the warning `Error pre-fetching sequence data` where a query of the same query
  batch has that id, as in NCBI BLAST+ 2.17.0 (`-outfmt 18`, or `-outfmt 6` with fields that read nothing of the
  sequence, such as `qseqid evalue`).
