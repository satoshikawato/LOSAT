- `rpstblastn` now writes a reported hit on a profile that an alias file leaves out by `FIRST_OID`, `LAST_OID` or
  `OIDLIST` as that profile, as `rpsblast` does; before, LOSAT refused the search. NCBI BLAST+ 2.17.0 finds such
  profiles in its search, and its report can write `Unknown`, another profile, or a hit without title and alignment, or
  stop with exit status 255 ([record](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2788.md)).
- `rpsblast` and `rpstblastn` over several volumes: when a profile left out by an alias file's `FIRST_OID`, `LAST_OID`
  or `OIDLIST` lies past `-max_target_seqs`, the archive (`-outfmt 11`) now has its alignments, as in NCBI BLAST+
  2.17.0. Before, LOSAT's archive lacked them; no other format was affected.
