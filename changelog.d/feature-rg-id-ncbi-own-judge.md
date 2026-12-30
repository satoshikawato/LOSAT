- Test harness: a `-db` or `-subject` fixture row whose sequences have ids that match (two database sequences, or a
  query and a database sequence) can be marked `ncbi-own: SIDE`: its expected output is NCBI BLAST+ 2.17.0's run of the
  same search with ids that match nothing, with the old ids put back (`LOSAT/tests/ncbi_own.py`). NCBI's plain run shows
  one sequence's title, length or letters for a hit of the other there. A row for which that run is no expectation is
  refused with the reason. `db_search_fixtures.py own-proof` compares this with NCBI's frozen output on rows whose ids do
  not meet, and `--rows-dir` keeps rows outside the checks that CI runs. No search result changes.
