- Web engine (npm package `losat`): a run gives the Max Score, Total Score, Query Cover, E value and
  Per. Ident that NCBI's description table has for each subject, as numbers and as NCBI writes them
  (`SubjectScores`, stream 15; ABI version 20, `docs/web/abi_v2.md`). One case is not NCBI's: with
  `-sorthits` 1 to 4, copies of one record (`-db` with the record in two databases) that only the sort
  brings next to each other keep a row each, so their Total Score and Query Cover are each copy's own
  where NCBI joins them into one row (`docs/web/abi_v2.md` §8).
