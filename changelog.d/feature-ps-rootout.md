- `losat psiblast` run as root (as in a container) no longer replaces the system's `/dev/stdout`
  or `/dev/stderr` with a regular file when `-out_pssm` or `-out_ascii_pssm` names it and the
  standard output or error goes to a file: the PSSM is written through the name into that file,
  as it is for any other user. NCBI BLAST+ 2.17.0 removes the name first when it may.
