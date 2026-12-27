- `psiblast` and `deltablast` now end where NCBI BLAST+ does when LOSAT would refuse a PSSM file
  (`-out_pssm`, `-out_ascii_pssm`, `-save_each_pssm`) that it cannot write as NCBI does: an error of
  the formatter, of reading or setting up the first batch of queries, or of `deltablast`'s domain
  search for its first query now ends the run with NCBI's error and exit status instead of LOSAT's
  refusal. A `psiblast` run of `-in_pssm` or `-in_msa` now makes these refusals, those of the PSSM's
  archive and that of a `-subject` record found as the PSSM's query after the report header, as runs
  with `-query` do, and no longer writes its messages about the PSSM's query before an error of the
  formatter with `-outfmt 11`. The library does the same, and so does `psiblast` in LOSAT Web, except
  that its check of the options still refuses a PSSM file name before the run starts. A
  `psiblast -phi_pattern` run whose gap costs or matrix have no PHI-BLAST statistics is no longer
  refused for these names: it writes no PSSM file. A search that goes on gives the same output.
