- `blastp -task blastp-fast`, `blastx` and `tblastn` with a low `-threshold` and a large `-word_size`: a query batch
  whose lookup table holds more than about 2.1 billion query words no longer takes more memory than NCBI BLAST+ 2.17.0
  needs for the same table (given room for it; before, about a third more). In `tblastn`, `blastx` and most
  `blastp-fast` searches a table of up to about 4.2 billion query words now takes less memory than NCBI's and is built
  once, where LOSAT first spent time on a build it then dropped. Reports do not change.
