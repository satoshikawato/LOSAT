- `tblastn` and `blastx` with `-task tblastn-fast`, `-task blastx-fast` or `-word_size` 5 to 7, on
  x86-64 CPUs with AVX2 and POPCNT: the scan of the compressed lookup table lists the words of a
  block of the subject eight at a time and then copies their hits, instead of testing one word at a
  time; on one thread, one protein searched against the human genome with `-task tblastn-fast`
  takes about 18 % fewer cycles, 40 proteins against the yeast genome about 37 % fewer, and
  `-task blastx-fast` of a 50 kb genomic query about 22 % fewer. The output is the same.
  `LOSAT_X_CLUTBLOCK=0` tests a word at a time ([diagnostics](docs/agents/diagnostics.md)).
