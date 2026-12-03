- psiblast and deltablast: a PSSM file (`-out_pssm`, `-out_ascii_pssm`) that is also the standard output, the standard
  error or the `-out` file now runs and gives NCBI BLAST+ 2.17.0's bytes, where LOSAT refused it before: each save lands
  among the report's writes where NCBI's does (into a pipe, a file or the same `-out` file). An `-out_pssm` file that
  cannot be written now ends the run as NCBI's does, after the report so far, with NCBI's message and exit status 0,
  where LOSAT stopped with its own refusal and exit status 1. In LOSAT Web, a PSSM file named `/dev/stdout` or
  `/dev/stderr` comes as a run file of that name, as `-logfile /dev/stdout` does.
