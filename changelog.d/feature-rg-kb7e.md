- `blastx` with `-outfmt 5`, `13`, `14`, `15` or `16` now accepts a query that is not a regular
  file (`-query -` from a pipe, `-query /dev/stdin`, a named pipe, `<(...)`) and writes what NCBI
  BLAST+ 2.17.0 writes for it, where it stopped with `unsupported BLASTX query input for -outfmt N:
  use a regular file`. The query is copied into an unnamed temporary file before the search, as
  `rpstblastn` already did; a regular file is read in place, as before.
- `rpstblastn` with `-outfmt 5`, `15` or `16` and an empty pipe as the query (`: | rpstblastn ... -query -`)
  now writes the empty document that NCBI BLAST+ 2.17.0 writes (1, 24 and 288 bytes) with exit status 0,
  where it wrote nothing and `Query is Empty!`.
- `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `deltablast`, `rpsblast`, `rpstblastn` and `psiblast`
  with `-parse_deflines`: a query whose Seq-id repeats that of an earlier record of its query batch now
  shows that record's id beside its title, as NCBI BLAST+ does (`Query= AB000001.1 q one` for
  `>ref|NP_000001.1| q two` after `>gb|AB000001.1|ref|NP_000001.1| q one`), in `Query=` of
  `-outfmt 0` to `4`, `# Query:` of `-outfmt 7` and the query id of `-outfmt 5`, 13, 14, 15 and 16. It
  showed its own id beside the earlier record's title. With `-outfmt 5` and with `-subject`, an earlier
  record of any batch of the run counts, as in NCBI: `psiblast`, which reads each query as a batch of its
  own, shows the earlier record's id in `-outfmt 5` and, with `-subject`, in every format. Its rows in the
  tabular formats of `tblastx` now carry that record's id too, as those of the other programs already did.
