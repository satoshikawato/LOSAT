- `blastn` (every task) no longer fills the whole buffer of each query batch before it writes the queries into it:
  each byte is written once. A search of many queries spends a little less time on its set-up. The results do not
  change.
