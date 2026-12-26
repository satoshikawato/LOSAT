- `blastn -ungapped -db` is faster when many database sequences have hits: the letters on which each
  hit is re-evaluated come from the part of the database already in memory, where the sequence was read
  from the files again before. The output is unchanged.
