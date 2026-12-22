- `psiblast` with `-in_pssm` or `-in_msa`, two or more rounds, `-db` and a JSON or XML2 report (outfmt
  `13` to `16`), also through the library: where an earlier round's Hit has the id of the PSSM's
  query, LOSAT no longer counts on a load of that database sequence when a later round passes the
  report on, as NCBI BLAST+ 2.17.0 loads nothing there. By itself this changes no run's output: it
  takes effect only where LOSAT writes such a report and does not refuse the run.
