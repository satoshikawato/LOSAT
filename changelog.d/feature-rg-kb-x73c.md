- With `-parse_deflines`, the query-anchored formats (`-outfmt 1` to `4`) of `blastp`, `blastn`
  and `rpsblast`, and of `psiblast` and `deltablast` rounds that make no PSSM (not `psiblast
  -phi_pattern`), are now written as NCBI BLAST+ 2.17.0 writes them where a database sequence has
  the id of a query of the same batch, or an id that NCBI BLAST+ takes for it (its own id, the
  accession without its version, or the id shown in the description line); LOSAT refused these
  runs. The sequence shows the query's ids and length, and the alignment rows its letters, as
  under the query in NCBI's report. `blastx`, `tblastn`, `tblastx` and `rpstblastn`, BLAST XML
  and JSON, and a generated id (`Query_N`) keep the refusal, as does the one case where NCBI
  aborts in its own merge of the query's alignments.
