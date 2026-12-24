- `deltablast -rpsdb` with a domain database of several volumes: where NCBI BLAST+ fails as it sets up
  the first volume's files (its `.aux` file missing or without a matrix name, its `.loo` or `.rps` file
  missing, or, with composition-based statistics, its `.freq` file missing), LOSAT now writes NCBI's
  error (exit status 3) for every query batch, where it wrote it only for a batch that NCBI's PSSM
  engine stops and refused the database for the others. The error of a missing `.freq` file now names
  the `-rpsdb` value as given, as NCBI's does, not the volume's path. A domain database of several
  volumes is still refused where NCBI goes on to search it, also when its first volume has no
  `.wcounts` or `.obsr` file, which NCBI reads only after that search.
