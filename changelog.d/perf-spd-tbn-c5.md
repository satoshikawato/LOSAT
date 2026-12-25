- `tblastn` searches of four or more query batches against many subjects keep the subjects'
  translations only for a window of 512 consecutive subjects instead of for the whole search:
  1,024 proteins searched against 24,000 sequences at 4 threads use about half the memory (max
  RSS about 52 % lower, 2,400 proteins with `-task tblastn-fast` about 10 % lower), in the same
  time. The output is the same. `LOSAT_X_TBNPAGES=0` keeps every translation to the end of the
  search ([diagnostics](docs/agents/diagnostics.md)). A genome of a few long sequences and many
  short ones, at enough threads, keeps all its translations as before.
