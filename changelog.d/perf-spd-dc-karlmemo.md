- `blastn` (every task) no longer computes the same score statistics again for each strand of each query: queries
  whose scores have the same distribution, as nearly all do, share them. A search of many queries spends less time
  on its set-up. The results do not change.
