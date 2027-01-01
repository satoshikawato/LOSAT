- `blastn` (every task) computes the statistics of a query once per distinct letter composition profile instead of
  once per query strand, and counts a query's letters in vectors, so a search of many queries spends less time on
  its set-up. The results do not change.
