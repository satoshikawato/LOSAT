- `losat cleanup-blastdb-volumes.py` ends a run whose standard output or standard error fails as NCBI BLAST+ 2.17.0's
  script does under Python 3.13, with the same exit status (`0`, `1` or `120`), the same bytes on the device and the
  same writes, except that LOSAT writes its own `Error:` line where Python prints a traceback. For example, a run
  that prints 4096 to 8191 bytes to `/dev/full`, to a pipe whose reader closed it or to a terminal that fails now
  ends `0` silently instead of `120`; a run whose output stops at a file's size limit ends `120` instead of `1`; a
  run that writes to a full standard error, or to one open only for reading, ends `120`; and the error after
  `Exception ignored on flushing sys.stdout:` is named by its error number (`BrokenPipeError`, `TimeoutError` and the
  others Python names). With standard error closed, `Cannot find ... BLAST database` and the usage of an argument
  error now appear on standard output, and with standard output closed, `-h` and `-version` appear on standard
  error, as with NCBI's script. A directory as standard input, standard output or standard error now stops the run
  with status `1` before anything is removed, as Python's interpreter stops before NCBI's script runs; LOSAT writes
  `Error: standard input is a directory` (or output) where Python reports a fatal error; where standard error is the
  directory, neither writes anything. Where standard error has room for LOSAT's `Error:` line but not for Python's
  longer traceback, the status stays `1` where NCBI's is `120` (manual, Refusals).
