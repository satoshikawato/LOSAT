- LOSAT Web: with a database folder picked, `-logfile taxdb.btd` and `-logfile taxonomy4blast.sqlite3`
  failed in the page where the shown command runs on the command line. The folder's taxonomy files
  were also placed at the top of the run's directory, so the run saw files that the user's directory
  does not have. They now stay where the user has them, and the engine finds them through the shown
  `BLASTDB=<folder>` as the command line does. Taxonomy lookups (`-taxids`, `sscinames`) give the
  same results.
- `-logfile` named like a taxonomy file that the run looks for is now refused on the command line as
  in LOSAT Web, before the file is made: `taxdb.bti` (and the `taxdb.btd` beside the one found) for
  every search of a database (also one named in an imported search strategy), for a `-subject`
  search with `sscinames`-like fields or `-outfmt 18`, for `blast_formatter` writing a report of a
  database search (not `-outfmt 8`, `9`, `11` or `12`), and for `dustmasker`, `segmasker`,
  `windowmasker`, `makembindex`, `blastdbcmd` and `blastdbcheck` with a database;
  `taxonomy4blast.sqlite3` with `-taxids` or `-taxidlist`. `deltablast -subject` still runs with
  them unless its format asks for the names of every taxid: its domain database (`-rpsdb`) is not
  looked up there. The run looks for these names in its
  working directory first, so it used to find its own empty log there instead of your taxonomy
  files and lost the names. LOSAT Web now refuses the same names, also where it let them run before
  (`-subject -outfmt 18`, `-db` with `-outfmt 5`, `8`, `11` or `"6 qseqid pident"`); `-subject` with
  other formats still runs with them, as on the command line.
