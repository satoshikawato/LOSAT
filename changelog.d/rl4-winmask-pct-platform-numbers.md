- `losat windowmasker -convert` and the `-t_*_pct` options now read a counts file whose `##pct:` lines hold
  numbers such as `inf`, `nan`, `0x10`, `5x`, `1e999` or `1e-320` as NCBI BLAST+ 2.17.0 on Linux reads
  them, on every platform, and give NCBI's output; LOSAT refused such a file before. Other counts files
  give the same output as before.
