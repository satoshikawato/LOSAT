- `-parse_deflines`: every query and `-subject` record read with the option holds its Seq-ids in the
  room they take, not in room for four ids: 384 bytes less memory for each record of one id (256 for
  two ids, 128 for three) while the search holds it. Searches that hold many such records at once (BLASTN reads every query before the
  search under the option) peak lower; the reports do not change.
