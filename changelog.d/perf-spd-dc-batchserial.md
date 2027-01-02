- `blastn` (every task) on Linux no longer clears the whole query buffer before it writes the queries of each batch into
  it. With many threads, a megablast search of many queries takes a little less time (3 % at 16 threads for 31,168
  cDNAs). The results do not change.
