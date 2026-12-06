- psiblast and deltablast: an `-out_pssm` file that cannot be opened or written (a folder that does not exist,
  `/dev/full`, `-save_each_pssm` into `/dev/stdout`) now gives NCBI BLAST+ 2.17.0's messages for it and ends the run
  with `BLAST failed to write output`, exit status 6, where LOSAT stopped with a message of its own and exit status 1
  (NCBI ends with exit status 0): after the report so far where NCBI's run stops there, and after the run's reports
  where the file opens and fails only when NCBI closes it (a short PSSM on `/dev/full`). The command line, the library
  and LOSAT Web end it the same way. A PSSM file (`-out_pssm`, `-out_ascii_pssm`) that is also the standard output,
  the standard error or the `-out` file now runs and gives NCBI BLAST+ 2.17.0's bytes, where LOSAT refused it. In
  LOSAT Web, a PSSM file named `/dev/stdout` or `/dev/stderr` comes as a run file of that name, as
  `-logfile /dev/stdout` does.
