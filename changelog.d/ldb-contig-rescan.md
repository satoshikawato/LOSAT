- BLASTN: searches with `-task blastn` on several threads against a database of a few long sequences are faster: the
  threads that have no sequence left to search share the work on the long ones. The reports do not change.
