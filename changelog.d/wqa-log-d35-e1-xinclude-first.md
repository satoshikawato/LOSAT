- A search at `-outfmt 13` or `14` without a file `-out`, and a search of an empty query, now end
  as in NCBI BLAST+ before LOSAT reads the subjects' headers or sequences: with
  `SEQ_ID_AVOID_GI` or `SEQ_ID_PREFER_ACCESSION_OVER_GI` set and a database with parsed Seq-ids,
  they give the error of the format (exit status 1) or `Query is Empty!` (exit status 0) in place
  of LOSAT's refusal of the variable, which still comes before any output of a search that runs. A
  nucleotide database whose alias file gives a `LENGTH` of 0 or more than 2^63 - 1 no longer has its
  first sequence read before these errors, so they no longer fail on its sequence file. A search at
  `-outfmt 13` or `14` without a file `-out` also accepts a `-logfile` named like a file it does not
  read: a header or sequence file of the database, an id index file that no id list of the run asks
  for, the per-sequence taxid file with `-taxids` or `-taxidlist`, a file of `-filtering_db`, or
  one of `deltablast -rpsdb` without `-show_domain_hits`.
