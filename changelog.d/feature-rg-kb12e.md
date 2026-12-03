- blastn `-db_soft_mask` and `-db_hard_mask`: the report of a masked database takes slightly less
  work (`-0.15%` instructions and `-0.1%` to `-0.2%` wall time on 40 cDNA queries against 4,000
  DUST-masked cDNAs, with the same output); blastp and blastx with these options are unchanged
  (instructions within `0.005%`). Added 31 frozen NCBI BLAST+ 2.17.0 regression rows
  (`db.kb12e.*`) for the subject masks of a database sequence whose first Seq-id is not its
  Seq-align id.
