- `losat cleanup-blastdb-volumes.py` under a file size limit (`ulimit -f`): a write past the limit now
  fails with `File too large` and the run ends as NCBI's script does (for example exit status 120 when
  the last flush of standard output fails), where LOSAT was ended by the SIGXFSZ signal (shell status
  153). As Python does when it starts, the program sets SIGXFSZ to "ignore" on Unix; this one libc call
  is approved exception 1 of `PD-PURE-RUST-RUNTIME-AUTHORITY` (Owner 2026-11-30, `Q-D2-XFSZ=A`).
