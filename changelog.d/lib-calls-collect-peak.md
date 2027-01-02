- Library: a call that keeps its HSP records (`run_collect`, pylosat's `run` with an `outfmt`) holds
  less memory at its end: an HSP no longer has a copy of its subject's title, which no report and no record
  used, and with several threads the list of the aligned rows of blastn and blastp is no longer
  held twice while it is made.
