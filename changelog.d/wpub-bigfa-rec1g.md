- LOSAT Web: a FASTA record of more than about a billion letters (a chromosome of a lungfish, for example) no longer stops
  the check of the input for want of memory. With a short query and up to 4 threads, `blastn` completes against one
  sequence of up to 1.9 billion letters, `tblastx` of 1.4 billion and `tblastn` of 1.3 billion; a longer query or more
  threads leave less room.
- LOSAT Web: the engine needs less memory for an input of many short records (114 instead of 150 MiB after the checks of
  270,000 reads of 100 letters) and for long sequences on one line (960 instead of 2,493 MiB after the check of one of a
  billion letters).
