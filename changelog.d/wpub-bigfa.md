- LOSAT Web: a compressed FASTA input (`.gz`, `.bz2`, `.zst`) shows how much of it has been read from
  the start; before, nothing moved until the whole file was decompressed. An input that is removed
  while it is read stops being read.
- LOSAT Web: a FASTA input may hold up to 2.1 GB of text (2,147,483,647 bytes, counted after
  decompression), the most that a browser can hand to the search engine at once. A larger one now
  stops there and says so, instead of being read to the end and failing with "could not be read". A
  larger subject offers **Make database**, which reads the file as it is and searches it as a
  database.
