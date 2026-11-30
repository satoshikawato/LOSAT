- `tblastn` and `tblastx` `-db`: a nucleotide database sequence of negative length (an ambiguity
  offset at or below its start, inside the sequence file) is searched as NCBI BLAST+ 2.17.0
  searches it, instead of the whole search being refused: at `-num_threads 1` (and with `tblastn`'s
  query split, `-mt_mode 1` or its automatic choice) it is skipped, and where the threads split the
  database the search stops before it, as `blastn`, `blastp` and `blastx` do, also before a later
  volume whose sequence file is empty. With `-gilist` of only a sequence at offset 0 of an empty
  sequence file, `tblastn` at one thread skips it as NCBI does instead of refusing.
- `tblastn` and `tblastx` `-db`: the ambiguity data of a database sequence are read where NCBI
  reads them, for the sequences the search aligns. A damaged sequence (its ambiguity offset past
  the next sequence, or a count of entries past its data) without hits no longer stops the search.
  Where NCBI stops with an error, LOSAT gives NCBI's exit status and message: `tblastx` and
  `tblastn -ungapped` the engine error `Database memory map file error` (exit status 3), `tblastn`
  at one thread the database error `File error: could not get ambiguity data.` (exit status 2).
  `tblastn` with more threads, where NCBI's result changes between an error and a crash, stays
  refused.
- Nucleotide databases: ambiguity data whose count of entries passes the end of the sequence are
  read as NCBI reads them. The searches, the formatter, `blastdbcmd`'s `%s` and `%h` (also with
  `-range`), and `makeblastdb -input_type blastdb` read the entries up to the first that starts
  past the end of the sequence (NCBI completes; LOSAT refused before). `blastdbcmd`'s FASTA output
  (also `%f` and with `-range`), `blastdbcheck` and the `-infmt blastdb` input of `windowmasker`,
  `dustmasker` and `makembindex` refuse an entry that NCBI writes outside its buffer of the
  sequence (NCBI crashes there; LOSAT wrote letters before).
- `tblastn -in_pssm` (PSI-TBLASTN) `-db` at `-num_threads` above 1 reads the database as NCBI BLAST+
  2.17.0's multithreaded search does, as `psiblast` does: a volume whose sequence file is missing or
  cannot be read is opened wherever the scan reaches it, also outside the list of `-gilist` or
  `-negative_gilist`, and a database without sequences stops in the threads, with NCBI's
  `Database memory map file error - Database memory map file error` (exit status 2). Before, it read
  the database as at one thread at every thread count, and could complete where NCBI stops.
