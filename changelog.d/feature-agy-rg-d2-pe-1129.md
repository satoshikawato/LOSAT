- `seqdb`: stop multithreaded trailing-OID checks at the exclusive end `end` of an alias
  `FIRST_OID`/`LAST_OID` iteration range instead of reading the OID at or past `end` (removing
  the `inside_volume` read of OID `end` from `4d61ef945`), so alias ranges return the range's
  valid result (NCBI's `-num_threads 1` bytes) at every thread count (`PD-LOSAT-NCBI-DEFECTS`
  1.136, approved exception 38, Owner 2026-11-28 `Q-D2-PASTEND=A`; updated
  `n4_ambpast_blastn_range3_t4` and added `mv3_pastend_{ate,paste}_t{1,2,4}` frozen cases).
- `PD-LOSAT-NCBI-DEFECTS` 1.136: extend approved exception 36 (length-0 database sequences at
  more than one thread) from protein to nucleotide databases (`blastn`, `tblastn`, `tblastx`;
  Owner 2026-11-28 `Q-DBA0-NT=A`), with frozen NCBI 1-thread fixture tests on `na_0s` and
  `ns_mid` at 1, 2 and 4 threads in `LOSAT/tests/protein_db_32bit_lengths.rs`.
