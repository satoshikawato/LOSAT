- `blastp -task blastp-fast`, `blastx` and `tblastn` now search to the end with a very low `-threshold` and a large
  `-word_size` (for example `-word_size 6 -threshold 0.1`), where LOSAT 0.1.0 stopped with an internal error
  once the neighboring words of a query batch filled NCBI BLAST+'s 1024 overflow banks of the compressed lookup
  table. Where NCBI BLAST+ 2.17.0 runs to its end (a batch that needs exactly 1025 banks, whose extra pointer lands in
  spare bytes of the allocator's block), LOSAT writes NCBI BLAST+'s output; where NCBI BLAST+ crashes (`malloc():
  corrupted top size`, a batch that needs more banks), LOSAT writes the output NCBI BLAST+ would
  write with enough banks: for a batch whose queries each fit on their own, the output NCBI BLAST+ writes with
  `BATCH_SIZE=1`, which gives each query its own table. Searches that did not reach the limit give the same output as before. See the manual's page of differences and approved
  exception 42 of the decision record on NCBI BLAST+ defects.
