- `rpsblast` needs less memory with many queries: it now searches the queries in groups (by default of about 40,000
  query letters for each thread), and writes the reports of a group and frees its results while it searches the next
  one. Before, it kept the results of every query until the last one was searched, so the first report came only then.
  This holds for `-outfmt` 0 to 9 and 11 to 16; the other formats and runs with `-query_loc` are searched as before. The
  reports do not change. Where LOSAT refuses a run because of a sequence that a later group reports, the reports of the
  groups before now stand in front of the error.
