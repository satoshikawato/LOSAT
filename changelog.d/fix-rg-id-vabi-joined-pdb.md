- The full V-ABI suite (`web/adapter/tests/v_abi.js`) passes the four PHI-BLAST cases `db.hlb.px.pdbae.{0,3}` and
  `db.hlb.px.pdbea.{0,3}`, which failed since #2271 added them: two `-subject` records that BLAST+ joins into one hit
  (`pdb|1ABC|A` and `pdb|1ABC|`) share one row of the description table, and the check now expects one object of the hit table
  for each of them, with that row's values, as [the ABI](docs/web/abi_v2.md) says. The test alone changed.
