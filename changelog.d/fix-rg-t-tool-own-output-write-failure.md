- `losat makeblastdb`, `makembindex`, `makeprofiledb`, `blastdbcmd -metadata` and `rpsbproc` now
  end with an error (`BLAST failed to write output`, exit status 6) where they ended with exit
  status 0: when the program reading their output or log stops early (`| head`), when their log
  or messages go to a pipe whose reader has gone (`makeblastdb`'s messages about a `.ncbirc` or
  `-conffile` included), and when their log, an output file or a file of the database they build
  cannot be written (a full disk, a file size limit, a file that cannot be created, a volume
  file that cannot be renamed from its numbered name). So does `losat blastdb_aliastool
  -gi_file_in` without `-gi_file_out` when its binary GI list (`<gi_file_in>.bgl`) exists and
  cannot be opened.
