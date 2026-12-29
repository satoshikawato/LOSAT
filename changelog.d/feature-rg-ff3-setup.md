- `blast_formatter -archive` of an archive (edited by hand, or written by another program) that holds
  one Seq-id in two `-subject` sequences, or twice in one sequence, stops with NCBI's error where NCBI
  BLAST+ stops: where the first subject of the id is shorter than the later one (exit status 3), and
  where one query or subject has two ids that NCBI takes as one, such as `lcl|q1` and `lcl|Q1` (exit
  status 255; a pair such as `gb|AB000001.1|` and `emb|AB000001.1|` is refused). LOSAT wrote a report
  there, or refused the archive where a hit was on that id. The warning `Subject sequence contains no
  data` shows the title of the first subject of the id.
