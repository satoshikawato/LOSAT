- rpsblast, rpstblastn and deltablast's domain search start faster: they no longer read a profile
  database's whole `.rps` file (1.8 GB for CDD) before the search. A profile whose scores can leave
  32 bits, which only a database made by hand holds, is now refused where a search first aligns it
  rather than before every search.
