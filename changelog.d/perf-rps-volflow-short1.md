- `rpsblast`, `rpstblastn` and `deltablast`'s domain search start faster. They no longer read a
  profile database's whole score file (`.rps`, 1.8 GB for CDD) or word table (`.loo`, about
  600 MB for CDD) before every search. They read only what the queries need. Results are the same.
  In damaged or hand-made databases, a profile with out-of-range scores is now refused at the first
  gapped alignment to it, and a word-table hit outside the profiles when a query first has the word
  that lists it.
