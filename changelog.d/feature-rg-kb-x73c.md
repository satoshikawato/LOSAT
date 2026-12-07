- With `-parse_deflines`, the query-anchored formats (`-outfmt 1` to `4`) of `blastp`, `blastn`
  and `rpsblast`, and of `psiblast` and `deltablast` rounds that make no PSSM (not `psiblast
  -phi_pattern`), are now written as NCBI BLAST+ 2.17.0 writes them where a database sequence has
  the id of a query of the same batch or an id that NCBI BLAST+ takes for it (its own id or the
  accession without its version), or shows such an id in its description line; LOSAT refused
  these runs. The sequence shows the query's ids and length, and the alignment rows its letters,
  as under the query in NCBI's report; a description line that shows a query's id shows that
  query's title. `blastx`, `tblastn`, `tblastx` and `rpstblastn`, BLAST XML and JSON, and a
  generated id (`Query_N`) keep the refusal, as do the sections where NCBI aborts in its own
  merge of the query's alignments.
