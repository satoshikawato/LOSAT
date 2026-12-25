- `psiblast` and `deltablast`: `-sum_stats true` together with `-searchsp` (or `OLD_FSC`) over an
  alias file with a negative sequence count (`NSEQ`) now ends with NCBI BLAST+'s error `BLAST engine
  error: Unknown error code 1` (exit status 3), where LOSAT searched the database and wrote a report.
