- psiblast `-phi_pattern` database searches with the prefetch off (`PRE_FETCH_SEQS_LIMIT`), where
  a subject's Seq-align id also finds another database sequence's record: the first round's
  tables give NCBI BLAST+'s record of that subject, read by pattern occurrence, the first
  occurrence first (frozen NCBI BLAST+ 2.17.0 rows `db.hlb.ps.phi.m1.i2.len` and
  `db.hlb.ps.phi.m1.i2.7`), and with `-num_iterations` 2 or more the later rounds read the record
  that NCBI BLAST+ reads. The first round loads only the records that its reports read (a table
  of `nident` without other subject fields reads none, as PHI-BLAST's Seq-aligns count no
  identities), and the second round's PSSM reads the subjects of the first pattern occurrence's
  result, from which it is made, also with a taxonomy database on the search path (row
  `db.hlb.ps.phi.m1.i2.e15.tx`); before, the later rounds' tables could print identities counted
  on the other record's letters (rows `db.hlb.ps.phi.m1.i2.ni`, `db.hlb.ps.phi.m1.i2.ni.pf0`,
  `db.hlb.ps.phi.m1.i3.ni` and `db.hlb.ps.phi.m1.i2.ni.inc10`) (line DBID hlb).
