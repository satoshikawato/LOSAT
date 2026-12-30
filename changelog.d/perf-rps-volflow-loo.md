- rpsblast, rpstblastn and deltablast's domain search read of a profile database's word table
  (`.loo`, about 700 MB for CDD) the hits of the words that their queries have; before, every search
  read all of it first. A table that lists a hit outside the profiles' rows, which only a database
  made by hand holds, is now refused where a query first has that word.
