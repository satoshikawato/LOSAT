- `psiblast` with `-in_pssm` or `-in_msa`, two or more rounds, `-db` and a JSON or XML2 report (outfmt
  `13` to `16`), also through the library: where an earlier round's Hit has the id of the PSSM's
  query, LOSAT does not try to load that database sequence when a later round passes the report
  on, as NCBI BLAST+ 2.17.0 does not, so a sequence that cannot be loaded there does not stop the
  Hits after it from being written as NCBI writes them.
