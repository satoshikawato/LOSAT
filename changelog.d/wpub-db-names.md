- A search with a `-db` of many names, or of a database of many volumes, needs fewer open files: the
  header file of a volume is open only where the volume has a hit, as in NCBI BLAST+, not for every
  volume. Under the usual limit of 1,024 open files a `blastn` search stopped at more than 340
  databases or volumes and a `blastp` search of databases made with `-parse_seqids` at more than 255
  (`Too many open files, please raise the open file limit`).
