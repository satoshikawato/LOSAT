- `-logfile` named like a taxonomy file that the run looks for is now refused on the command line as
  in LOSAT Web, before the file is made: `taxdb.bti` for
  a search of a database (also one named in an imported search strategy; not `-outfmt 13` or
  `14` without a file `-out`, which end with an error before the search, nor `-outfmt 8`, `9`, `11`
  or `12`, whose reports show no taxonomy name, but for `psiblast` and `deltablast` runs that make a
  PSSM of the reported sequences, `psiblast -phi_pattern` at `11`, and `PRE_FETCH_SEQS_LIMIT` set to
  `2147483647`), for a `-subject` search
  or the archive of one in `blast_formatter` with `sscinames`-like fields or `-outfmt 18`, for `blast_formatter`
  writing a report of a database search (not `-outfmt 8`, `9`, `11` or `12`, nor `13` or `14`
  without a file `-out`, nor `17` of an archive that is not `blastn`'s, which ends with an error
  first), for `dustmasker`, `segmasker`, `windowmasker` and `makembindex` with a database, for
  `blastdbcheck` with a database (also each one that `-dir` finds), and for `blastdbcmd` where it
  prints taxonomy names (`-tax_info`, FASTA, `%S`-like letters; not `-info` or `%a`, nor an `-entry`
  or `-entry_batch` whose ids no volume can answer, such as `gnl|BL_ORD_ID|N` of a version 5
  database), with the
  `taxdb.btd` beside the one found where the run looks names up (not for `sscinames`-like fields of
  a `-subject` search; `-filtering_db` alone looks for neither); `taxonomy4blast.sqlite3` with `-db`
  and `-taxids`, `-taxidlist`, `-negative_taxids` or `-negative_taxidlist`, and with `blastdbcmd
  -taxids` or `-taxidlist` (neither with `-no_taxid_expansion`).
  `deltablast -subject` still
  runs with them unless its format asks for the names of every taxid: its domain database (`-rpsdb`)
  is not looked up there. The run looks for these names in its working directory first, so it used
  to find its own empty log there instead of your taxonomy files and lost the names. LOSAT Web now
  refuses the same names, also where it let them run before (`-subject -outfmt 18`; `-db` with
  `-outfmt 5` or `"6 qseqid pident"`, or with no taxonomy file on the search path);
  `-subject` with other formats still runs with them, as on the command line. `blast_formatter` with
  `-outfmt 5` or `13` to `18` (`13` and `14` with a file `-out`; `17` of a `blastn` archive alone)
  also refuses a `-logfile` named like a header or sequence file of the archive's database (`.phr`,
  `.psq`, `.nhr`, `.nsq`) or like an id index file of a kind that its volumes' sequences hold, where
  both files of the pair exist (string, GI and trace-id index: `.Xsi`/`.Xsd`, `.Xni`/`.Xnd`,
  `.Xti`/`.Xtd`), which these reports read as the other reports do; `-outfmt 18` of an
  archive of protein subjects (such as `blastp`, `blastx` and `psiblast`) reads no
  sequence file, so it runs with a `-logfile` named like one.
