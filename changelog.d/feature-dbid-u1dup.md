- `-parse_deflines`: a query record that repeats an earlier query of its batch (or of any batch with
  `-subject` or `-outfmt 5`) exactly, with the same defline as written and the same letters (a lower-case
  mask aside), such as concatenated QIIME2 representative sequences whose MD5 ids repeat, is now searched
  and reported as read, as NCBI BLAST+ 2.17.0 does; LOSAT refused it (`two query records have the Seq-id
  ...`). Two queries of one Seq-id with other letters or another defline are still refused, and the
  message now says so.
