- `deltablast -rpsdb` with a domain database of several volumes: where NCBI BLAST+ fails as it sets up
  the first volume's files (its `.aux` file missing or without a matrix name, its `.loo` or `.rps` file
  missing, or its `.freq` file missing: the domain search uses composition-based statistics whatever
  `-comp_based_stats` says), LOSAT now writes NCBI's error (exit status 3) for every query batch, where
  it wrote it only for a batch that NCBI's PSSM engine stops and refused the database for the others.
  The error of a missing `.freq` file now names the `-rpsdb` value as given, as NCBI's does, not the
  volume's path. A domain database of several volumes is still refused where NCBI goes on to search it,
  also when its first volume has no `.wcounts` or `.obsr` file, which NCBI reads only after that search.
- `rpsblast`, `rpstblastn` and `deltablast` with composition-based statistics: a volume's `.freq` file
  that NCBI BLAST+ fails to open (missing where NCBI keeps composition-based statistics, unreadable, or
  of a wrong magic number) now gives NCBI's error (exit status 3) also when the volume's `.aux` file has
  no matrix name or is not one LOSAT reads, or when LOSAT refuses the volume's other files: NCBI opens
  the `.freq` file before it uses the `.aux` values, where LOSAT gave the `.aux` file's error or refused
  the files.
- `rpsblast`, `rpstblastn` and `deltablast`: with composition-based statistics (always in deltablast's
  domain search), an empty (0-byte) `.freq` file is now refused (NCBI BLAST+ crashes on it), where LOSAT
  gave NCBI's `.freq` error. A `.loo` or `.rps` file of 1 to 3 bytes, and with composition-based
  statistics such a `.freq` file, is read as NCBI reads it, with zeros after its bytes: a wrong magic
  number gives NCBI's error (exit status 3), where LOSAT refused such a `.loo` or `.rps` file; bytes
  that make NCBI's magic number are refused (NCBI reads past the file), where LOSAT gave NCBI's error
  for such a `.freq` file. `blastdbcheck -cdd_delta` now refuses an empty `.loo`, `.rps`, `.freq`,
  `.wcounts` or `.obsr` file (NCBI crashes on it) in the words of these programs.
