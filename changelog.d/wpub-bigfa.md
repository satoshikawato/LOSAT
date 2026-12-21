- LOSAT Web: a compressed FASTA input (`.gz`, `.bz2`, `.zst`) shows how much of it has been read from
  the start; before, nothing moved until the whole file was decompressed. An input that is removed
  while it is read stops being read.
- LOSAT Web: a FASTA input may hold up to 2.1 GB of text (2,145,000,000 bytes, counted after
  decompression), about the most that every browser can read and hand to the search engine at once. A larger one now
  stops there and says so, instead of being read to the end and failing with "could not be read".
  For a larger subject, **Make database** makes a BLAST database of the file as it is and puts it
  into the form to search.
- LOSAT Web: a search with a FASTA input of more than about 1.5 GB of text no longer ends the browser tab in WebKit, the
  engine of Safari, when **Run LOSAT** is pressed.
