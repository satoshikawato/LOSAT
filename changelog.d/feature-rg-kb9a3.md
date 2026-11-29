- `losat cleanup-blastdb-volumes.py` ends a run whose standard output or standard error fails as NCBI BLAST+ 2.17.0's
  script does under Python 3.13, with the same exit status (`0`, `1` or `120`), the same bytes on the device and the
  same writes. For example, a run that prints 4096 to 8191 bytes to `/dev/full`, to a pipe whose reader closed it or
  to a terminal that fails now ends `0` silently instead of `120`; a run whose output stops at a file's size limit
  ends `120` instead of `1`; a run whose standard error fails ends `120`; and the error after `Exception ignored on
  flushing sys.stdout:` is named by its error number (`BrokenPipeError`, `TimeoutError` and the others Python names).
