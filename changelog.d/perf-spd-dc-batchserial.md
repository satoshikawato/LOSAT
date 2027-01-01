- `blastn` (every task) on Linux no longer clears the whole query buffer before it writes the queries of each batch into
  it. A search of many queries spends a little less time on its set-up. The results do not change.
