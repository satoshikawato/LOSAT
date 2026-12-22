- `losat blastn -db` with `-db_soft_mask` and `-html`: when the query has the sequence id of a
  database record, so that the subject row shows the query's letters and then `-` past their end,
  a stored database mask in that stretch is now drawn on those `-` columns as in NCBI BLAST+
  2.17.0; previously, LOSAT drew no font tag for a mask lying wholly past the query's letters and
  closed the tag of a mask straddling their end at the row's last letter.
