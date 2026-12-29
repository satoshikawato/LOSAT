- Bioconda: the recipe template in `packaging/bioconda/` installs `losat` only, as the v0.2.0 Bioconda recipe
  ([bioconda-recipes#73825](https://github.com/bioconda/bioconda-recipes/pull/73825)) does, and tests each of the
  22 programs as `losat <program> -version`. NCBI's program names would clash with Bioconda's `blast` and `rpsbproc`
  packages; `losat --install-shims DIR` makes them in a folder of your own
  ([Coming from NCBI BLAST+](docs/manual/src/from-ncbi-blast.md)).
