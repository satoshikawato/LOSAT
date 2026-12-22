- blastp, and blastx where its two-hit seed search takes its fused loop (a query with many word
  hits per lookup entry, on an x86-64 CPU with SSE4.1 or AVX2 or in LOSAT Web): a database protein
  sequence that holds a byte above 27 (no amino-acid letter is stored as one; only a damaged
  database has one) no longer stops the search with an internal error when its words are looked
  up. psiblast and deltablast look the words up the same way and now get past that step too, but
  they still stop with an internal error when they extend a word hit and reach such a byte. The
  results of valid databases are the same as before.
