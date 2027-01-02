- `rpstblastn` now writes a reported hit on a profile that an alias file leaves out by `FIRST_OID`, `LAST_OID` or
  `OIDLIST` as that profile, as `rpsblast` does; before, LOSAT refused the search. NCBI BLAST+ 2.17.0 finds such
  profiles in its search, and its report can write `Unknown`, another profile, or a hit without title and alignment, or
  stop with exit status 255 ([record](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2788.md)).
- `rpsblast` and `rpstblastn` over several volumes: when a profile left out by an alias file's `FIRST_OID`, `LAST_OID`
  or `OIDLIST` lies past `-max_target_seqs`, the archive (`-outfmt 11`) now has its alignments, as in NCBI BLAST+
  2.17.0, and, where the profile has a tax ID, the organism report (`-outfmt 18`) now lists the profile; before, both
  outputs lacked it in LOSAT. Both formats list hits past the limit by design, in NCBI BLAST+ too. In `-outfmt 18`,
  NCBI BLAST+ looks each profile up by its ID, does not find a left-out one, and either leaves it out without a message
  or—where another profile of the same ID is not left out—lists that other profile in its place
  ([record](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2788.md)).
