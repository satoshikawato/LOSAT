- `losat psiblast` and `losat deltablast` run as root (as in a container), or in a sandbox that gives
  the user its own `/dev`, no longer delete the system's `/dev/stdout` or `/dev/stderr` (on Linux
  replacing it with a regular file) when `-out_pssm` or `-out_ascii_pssm` names it and the standard
  output or error goes to a file: the PSSM is written through the name into that file, as it is for
  any other user. NCBI BLAST+ 2.17.0 deletes the name first when it may. Every other name of a PSSM
  file, a regular file left in place of `/dev/stdout` or a link placed there by hand included, is
  deleted and made anew as before, as NCBI does (on macOS, whose `/dev` can make no files, both
  delete such a link and then fail to make the file).
