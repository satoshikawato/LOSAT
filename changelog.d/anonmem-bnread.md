- `blastn -db` with database sequences of more than 5,000,003 letters (such as chromosomes) no longer keeps
  each of them whole in memory while it looks for the preliminary hits: it reads the part of the sequence that
  each thread is searching. The traceback decodes sequences of 1,048,576 letters or more from the file in
  small pieces instead of reading them whole first (not in LOSAT Web). Reports are not meant to change.
