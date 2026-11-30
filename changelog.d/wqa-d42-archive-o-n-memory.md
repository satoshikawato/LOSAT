- blast_formatter `-archive` writes an alignment nested to any depth with little memory in `-outfmt` 8, 11 and
  12 (in the browser too): one alignment nested 5,000 levels deep took about 600 MB, 7.6 times NCBI BLAST+'s
  memory, and one of 13,000 levels failed for lack of memory under a 4 GB limit (the browser's). The output
  does not change.
