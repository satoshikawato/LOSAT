- `blastp` and `rpsblast` show the sequence (in `rpsblast`, the profile) that was hit, whatever its ID: a hit has its
  own title, IDs, length and percent identity in every output format (`-outfmt 11` included), with `-db` and, in
  `blastp`, `-subject`. This helps where two sequences share an ID, where a query and a hit do (for `blastp`, also a
  search of a file against itself with `-parse_deflines`), and for `blastp` with `-db` lists where one database was
  made with `-parse_seqids` and one without. NCBI BLAST+ 2.17.0 looks each hit up again by its ID and can show another
  sequence's title, length and identity, write `Unknown`, write two sequences as one hit, leave alignments out, or
  stop. Many such searches that LOSAT refused now run (in `rpsblast`, including profiles left out by alias
  `FIRST_OID`, `LAST_OID` or `OIDLIST`). Scores, E-values and the hits found do not change (apart from
  `-max_target_seqs` in multi-volume `rpsblast` when two profiles share an ID). With `-db_soft_mask` or
  `-db_hard_mask`, `blastp` `-outfmt 0`–`4` show each hit's own masked letters rather than another sequence's.
  With `-parse_deflines`, the Rust library and `pylosat` no longer refuse a `blastn`, `blastp` or `tblastx` query whose ID
  a subject has with other letters: they write the command line's report
  ([record](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2709.md)).
- `blastp` with `-lcase_masking` and `-db_soft_mask` or `-db_hard_mask` now shows the database's masked letters in
  lower case in `-outfmt 1`–`4`, as in NCBI BLAST+. In LOSAT 0.2.0, those formats showed them in upper case;
  `-outfmt 0` was not affected.
