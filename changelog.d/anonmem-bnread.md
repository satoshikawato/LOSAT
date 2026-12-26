- `blastn -db` with database sequences of more than 5,000,003 letters (such as chromosomes) no longer keeps
  each of them whole in memory while it looks for the preliminary hits: it reads the part of the sequence that
  each thread is searching. Reports are not meant to change.
