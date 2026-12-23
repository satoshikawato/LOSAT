- A search at `-outfmt 13` or `14` without a file `-out`, and a search of an empty query, now end
  as in NCBI BLAST+ before LOSAT reads the subjects' headers or sequences: with
  `SEQ_ID_AVOID_GI` or `SEQ_ID_PREFER_ACCESSION_OVER_GI` set and a database with parsed Seq-ids,
  they give the error of the format (exit status 1) or `Query is Empty!` (exit status 0) in place
  of LOSAT's refusal of the variable, which still comes before any output of a search that runs. A
  nucleotide database whose alias file gives a `LENGTH` of 0 or more than 2^63 - 1 no longer has its
  first sequence read before these errors, so they no longer fail on its sequence file. A search at
  `-outfmt 13` or `14` without a file `-out` also accepts a `-logfile` named like a file it does not
  read: a header or sequence file of the database, an id index file that no id list of the run asks
  for, the per-sequence taxid file with `-taxids` or `-taxidlist`, a file of `-filtering_db`, one
  of `deltablast -rpsdb` without `-show_domain_hits`, an RPS file of `rpsblast` or `rpstblastn`
  (`.rps`, `.loo`, `.aux`, `.freq`), or, with `-db_soft_mask` or `-db_hard_mask`, the `.nog` of a
  database with GI masks.
- With an id list (`-seqidlist`, `-gilist`, `-taxids` and the like) and a database alias whose
  `NSEQ` or `LENGTH` is not a number, an empty query now ends with `Query is Empty!` (exit status 0),
  as in NCBI BLAST+, not with the database error. The warning for an unknown `-db_soft_mask` or
  `-db_hard_mask` name now comes before that error. An empty query also ends with `Query is Empty!`
  before LOSAT's refusal of report formats 0 to 4 for a database list whose sequence or letter
  totals are past what NCBI's counters hold.
- `blastn` now makes its formatter before it reads its queries, as NCBI BLAST+ does: a search that
  ends there (a format that needs a file name, the refusal of a `SEQ_ID_` variable, an error of the
  database's masks or a refusal of the list's totals) no longer reads its whole query input first,
  so a query on standard input is left unread. A search that goes on gives the same output.
