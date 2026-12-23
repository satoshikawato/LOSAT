- psiblast `-phi_pattern` database searches with `-num_iterations` 2 or more, where a subject's
  Seq-align id also finds another database sequence's record: the later rounds now read the
  record that NCBI BLAST+ reads. The first round loads only the records that its reports read
  (a table of `nident` without other subject fields reads none, as PHI-BLAST's Seq-aligns count
  no identities), and the second round's PSSM reads the subjects of the first pattern
  occurrence's result, from which it is made; before, the later rounds' tables could print
  identities counted on the other record's letters (frozen NCBI BLAST+ 2.17.0 rows
  `db.hlb.ps.phi.m1.i2.ni`, `db.hlb.ps.phi.m1.i2.ni.pf0`, `db.hlb.ps.phi.m1.i3.ni`,
  `db.hlb.ps.phi.m1.i2.ni.inc10`, `db.hlb.ps.phi.m1.i2.len` and `db.hlb.ps.phi.m1.i2.7`) (line
  DBID hlb).
