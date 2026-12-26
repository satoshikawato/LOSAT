- Tests: a checkout on Windows and macOS has the same files as one on Linux (no conversion of line ends, no two
  names that differ only in the case of letters), and the comparison of the frozen `-db` searches with a Windows
  program gives NCBI BLAST+'s texts the paths that NCBI BLAST+ writes on Windows. The tests also know the build
  directory of cargo 1.101.
