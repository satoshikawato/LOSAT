- `rpsblast` and `rpstblastn` search a profile database whose volumes were made with different matrices or gap costs
  (a `-db` list or an alias over such databases), which they refused before: each volume is searched with its own
  matrix, gap costs and statistics, as in NCBI BLAST+ 2.17.0. The reports show the Lambda, K and H of the first volume
  and the matrix and gap costs of the last one, as NCBI BLAST+ shows them with `-num_threads 1`; LOSAT writes the same
  report at every `-num_threads`, where NCBI BLAST+ shows the first volume's matrix and gap costs with two or more.
