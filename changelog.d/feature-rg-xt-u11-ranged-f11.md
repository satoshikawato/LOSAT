- With `-parse_deflines`, when a FASTA record's first word has a range (such as `>q1:10-40 text`
  or `>q1:c40-10`), LOSAT now writes the BLAST archive (`-outfmt 11`, including with
  `ARCHIVE_FORMAT=bin` or `xml`) and the search strategy (`-export_search_strategy`) as NCBI
  BLAST+ 2.17.0 does, holding in that sequence's entry the alignment of its generated id
  (`Query_1`, `Subject_1`) to the definition line's id. This applies to such queries in `blastn`,
  `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast` and `rpstblastn`,
  and to such `-subject` records in `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx` and
  `psiblast`. Before, the command line stopped with an error (exit status 1) for such records in
  those outputs, and the Rust library (`losat::api`, used by the Python package) and LOSAT Web
  refused them too (in LOSAT Web, the archive of such a search failed alone); the library and
  LOSAT Web now write what the command line writes. `deltablast -out_pssm` on such a query no
  longer stops with that error either (before, it failed even without the archive).
- With `-import_search_strategy` on a strategy that holds its subject sequences, LOSAT now reads
  each subject from the definition line that the strategy keeps for it (which NCBI BLAST+ and
  LOSAT keep when they export a `-subject` search), so a `>` in such a subject's title stays `>`
  in every report, as NCBI BLAST+ 2.17.0 writes it (before, LOSAT wrote `_`). A strategy in which
  NCBI BLAST+'s `-parse_deflines` export gave a subject an id of its own (such as `lcl|sn2`, from
  a first word without a range as in `>sn2 text`) is still refused, as before: LOSAT stops with
  an error (exit status 1) and reads no subject, whether or not `-parse_deflines` is given at the
  import.
