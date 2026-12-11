- macOS: standard output, the search programs' and tools' `-out` files, and the files that the database tools write
  through their file streams (`-logfile`, makeblastdb's and makeprofiledb's files, blastdbcmd's metadata) hold and
  write their bytes as NCBI BLAST+ 2.17.0's own macOS builds do: Apple's C `stdout` buffers the device's block size
  with no cap (16,384 bytes on a pipe, not 4,096), and libc++'s file buffer passes 4,096-byte pieces to a C `FILE` of
  the file's block size. A closed pipe now stops a run where NCBI's macOS binaries stop (makeprofiledb keeps 234
  exclusion lines of 70 bytes on standard output, `-logfile -` and `-logfile /dev/stdout`, as NCBI's macOS build does;
  Linux keeps 58 and 117). Linux and Windows writes and output do not change.
