- LOSAT Web: a FASTA record of more than about a billion letters (a chromosome of a lungfish, for example) no longer stops the
  check of the input for want of memory. A `blastn` search takes one sequence of up to 1.9 billion letters, `tblastx` one of 1.4
  billion and `tblastn` one of 1.3 billion.
- LOSAT Web needs less memory for the input: 114 instead of 150 MiB after the check of 270,000 reads of 100 letters, and 960
  instead of 2,493 MiB after that of one sequence of a billion letters on one line.
