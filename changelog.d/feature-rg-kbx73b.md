- With `-parse_deflines`, the pairwise report (`-outfmt 0`, also with `-html` or `-show_gis`) of
  `blastp`, `blastn` and `rpsblast`, and of `psiblast` and `deltablast` rounds that make no PSSM
  (not `psiblast -phi_pattern`), is now written as NCBI BLAST+ 2.17.0 writes it where a database
  sequence has the id of a query of the same batch, or an id that NCBI BLAST+ takes for it; LOSAT
  refused these runs. The description line and the `>` heading show the query's ids and title,
  `Length=` the query's length, and the alignment rows the query's letters, with the counts NCBI
  makes on them; a description line whose shown id is a query's id shows that query's title, also
  with `-query_loc`. `rpsblast` now also writes such a profile in the tables (`-outfmt 6`, `7`,
  `10`, `20`), the organism report (`-outfmt 18`), the Seq-align outputs (`-outfmt 8`, `9`, `12`)
  and the archive (`-outfmt 11`), and `deltablast -show_domain_hits` in its domain sections.
  `rpsblast` with `-outfmt 5` and `13` to `16`, and `deltablast -show_domain_hits` with `-outfmt 5`
  (and with `-outfmt 13` to `16` in a domain report that NCBI BLAST+ makes before it drops the query), write
  such a profile too, as NCBI BLAST+ does. The query-anchored formats (`-outfmt 1` to `4`) write such a
  sequence too (see the entry on them); `blastx`, `tblastn` and `tblastx` keep the refusal.
