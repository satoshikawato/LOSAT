- A search with a `-db` of many names, or of a database of many volumes, needs fewer open files: the
  header file of a volume is open only where the volume has a hit, as in NCBI BLAST+, not for every
  volume. Where few of them have a hit, a limit of 1,024 open files now allows 510 databases or volumes
  in `blastn` (340 before) and 339 databases made with `-parse_seqids` in `blastp` (255 before); with a
  hit in every one the numbers stay as they were, as with NCBI BLAST+.
- A header file that is missing, or that the limit of open files leaves closed, ends a search with
  `-negative_seqidlist` with NCBI BLAST+'s error and exit status (2, or 3 for `tblastx` and `-ungapped`),
  not with a message that LOSAT does not support the database. A search with several threads no longer
  fails at a limit of open files that is enough for one thread.
- A search with a `-db` of many names takes less time: the files of each database are opened once, not a
  second time for the title, date and counts that the report shows. With 250 small databases a search
  takes 23 % less CPU time in `blastn` and 10 % less in `blastp`.
