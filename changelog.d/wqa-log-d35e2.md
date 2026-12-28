- A `-db` search at `-outfmt 8`, `9`, `11` or `12` no longer looks for the taxonomy name database
  (`taxdb.bti`, `taxdb.btd`), as NCBI BLAST+ does not, so it accepts a `-logfile` of these names. It
  still looks for them, and refuses such a `-logfile`, where NCBI BLAST+ reads the subjects:
  `psiblast` and `deltablast` with another `-num_iterations` than 1 or with
  `-save_pssm_after_last_round`, `psiblast -phi_pattern` at `-outfmt 11`, and
  `PRE_FETCH_SEQS_LIMIT=2147483647` at `-outfmt 8`, `9` and `12` (in `psiblast` also `11`). `blastn
  -filtering_db` no longer looks for `taxdb.bti` in the filtering database's search. The reports do
  not change, but `blastx`, `tblastn` and `rpstblastn` at these four formats, with a damaged taxonomy
  name database and `-parse_deflines`, now write the report of a query that has the id of a reported
  sequence, as NCBI BLAST+ does, where they ended with an error.
- `deltablast -show_domain_hits` no longer looks for the names in the domain database (`-rpsdb`)
  either at `-outfmt 8`, `9`, `11` and `12` with one round.
- A library call that writes `-outfmt 18` or `sscinames`-like fields for `-subject` refuses a
  `-logfile` named `taxdb.bti`, as the command line does; it read its own log there. At `8`, `9`,
  `11` and `12` with `-db` it accepts these names as the command line does.
