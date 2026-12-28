- `psiblast` and `deltablast`: `-sum_stats true` together with `-searchsp` (or `OLD_FSC`) over an
  alias file that makes the average sequence length negative (a negative `NSEQ`, or an average of
  2^31 or more) now ends with NCBI BLAST+'s error in LOSAT's words (`LOSAT engine error: Unknown
  error code 1`, exit status 3), where LOSAT searched the database and wrote a report.
- `psiblast -phi_pattern`: the pattern's own errors (not in the query, not a pattern, covering the
  query) and the report of gap costs or a matrix without PHI-BLAST statistics now come before the
  errors of the database's numbers (an average sequence length that is too short, `NSEQ 0`), as in
  NCBI BLAST+.
- `psiblast` and `deltablast` over a database without its `.psq` file: the error of the database's
  numbers, or of the PHI-BLAST pattern, comes before the error of the missing file, as in NCBI
  BLAST+.
- `psiblast -phi_pattern` with gap costs or a matrix without PHI-BLAST statistics no longer adds
  `Filtering resulted in an empty database.` to a query's message where a list (`-seqidlist`) or an
  alias file's `NSEQ 0` leaves no sequence, as in NCBI BLAST+, which does not search there.
