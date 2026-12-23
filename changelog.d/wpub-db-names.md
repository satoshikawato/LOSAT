- A search with a `-db` of many names, or of a database of many volumes, needs fewer open files: the
  header file of a volume is open only where the volume has a hit, as in NCBI BLAST+, not for every
  volume. Where few of them have a hit, a limit of 1,024 open files now allows 510 databases or volumes
  in `blastn` (340 before) and 339 databases made with `-parse_seqids` in `blastp` (255 before); with a
  hit in every one the numbers stay as they were, as with NCBI BLAST+.
- A header file that is missing ends a search with `-negative_seqidlist` with NCBI BLAST+'s error and
  exit status (3 for `tblastx` and for `-ungapped` in `blastn` and `tblastn`, else 2), not with a
  message that LOSAT does not support the database. One that the limit of open files leaves closed ends
  it with an error that has NCBI BLAST+'s text `Too many open files`.
- Threads that read a volume first at the same time open its file once; before, such a search could
  fail at a limit of open files that holds each file once.
- A search with a `-db` of many names takes less time: the title, date and counts that the report shows
  come from the files that are already open, and the volumes in the directory of a name, or under it,
  are resolved from that directory, each directory once, not each volume from the start. With 250 small databases a search runs
  41 % fewer instructions in `blastn` and 18 % fewer in `blastp` (databases made with `-parse_seqids`);
  with one alias file that names them, 1.6 % and 0.4 % fewer.
