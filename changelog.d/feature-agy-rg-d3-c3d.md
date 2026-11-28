- Database searches: a definition line that lacks its Seq-id member altogether (not one with an
  empty list of Seq-ids) stops the search with NCBI BLAST+'s read error, as NCBI's does, instead of
  its hits being dropped without a message.
