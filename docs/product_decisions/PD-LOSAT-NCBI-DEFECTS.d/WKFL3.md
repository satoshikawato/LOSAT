- Date: 2026-12-09
- Entry: blast_formatter, a Seq-align id that matches several query or `-subject` Bioseqs of an
  archive alike (name-only ids of other trees, such as `gb||AB12`, `prf||AB12` and `emb||AB12` for
  `pir|AB12|`, also beside a packed `gb|AB12.1|`), line RG-F3 item WKF-L3: NCBI's pick in the
  run's first archive object reproduced, rule 2, where LOSAT refused every such tie; its pick in a
  later object, which follows the addresses of records made in memory that the object before
  freed, an explicit rejection, rule 3 as 1.41; decision D75-2 of the line's coordinator and the
  item's record (F3/impl_wkfl3.md); Owner-delegated, standing instruction 2026-09-29, restated
  2026-10-07

## Rule 2: the Bioseq that a weakly matching Seq-align id finds in the archive's first object (`PD-LOSAT-NCBI-DEFECTS #WKFL3`)

- Within one data source NCBI's scope takes the first Bioseq added under the id itself; where none
  holds it, it walks the handles that the id matches weakly (`GetMatchingHandles` with
  `eAllowWeakMatch`, `data_source.cpp:1437-1468`, `scope_info.cpp:865-882`) in the order of its
  set of Seq-id handles: packed handles first, then the others by the address of their Seq-id
  record (`seq_id_handle.hpp:201-207`), and takes each one unless the one taken before is better
  than it (same tree and a higher version; `seq_id_mapper.cpp:301-311`, `seq_id_tree.cpp:1564-1571`).
  A packed `pir` or `prf` accession matches the names of a tree unless that tree holds an unpacked
  accession that starts with it (`seq_id_tree.cpp:1445-1484`, item WKF, #1983). In the run's first
  archive object those records are made one after another as the archive's query Bioseqs, then
  its `-subject` Bioseqs, are added, each Bioseq's ids in their order, so the address order is that
  order: in every probe of NCBI BLAST+ 2.17.0 (both runs identical; 18 orders of two to four
  candidates, 40 other queries between two candidates, one object of 3000 queries with pairs and
  triples at both ends, `-db` and `-subject` archives) NCBI took the candidate that this walk
  takes. LOSAT now walks the same order (`seqid::relation::weak_pick`, the ranks of
  `HandleRanks` that the first object's Bioseqs give), at every output format; a query given as a
  location looks the subject up among the `-subject` Bioseqs, as NCBI's query data source holds no
  Bioseq of such a query. Fixture rows (NCBI BLAST+ 2.17.0, rc 0, frozen from NCBI):
  `wkfl3_D_gp_0`, `_c`, `_15`, `_18`, `wkfl3_D_pg_0`, `_c` (queries, `-db`), `wkfl3_S_gp_0`, `_c`,
  `_5`, `_L6` (`BL2SEQ_LEGACY=1`), `wkfl3_S_pg_c` (`-subject`), `wkfl3_P_pg_0`, `_c`,
  `wkfl3_P_pge_c`, `wkfl3_P_epg_c` (a packed `gb|AB12.1|` among them: NCBI takes it first and
  then `prf||AB12` or `emb||AB12`, which it is not better than), `wkfl3_Lx_gp_0`, `_c` (a query
  location), `wkfl3_M1_0` (the tie in the first of two objects). Before, LOSAT refused all of
  them with exit status 1 ("... a subject id that names several query Bioseqs of the request").

## Explicit rejections (rule 3)

- blast_formatter, a Seq-align id that matches several query or `-subject` Bioseqs alike in an
  archive object after the first (PD-LOSAT-NCBI-DEFECTS #WKFL3, 2026-12-09, line RG-F3 item
  WKF-L3, Owner-delegated, rule 3 as 1.41). blast_formatter formats object by object
  (`blast_formatter.cpp:509-513`), with a new query scope per object (formats 5 and 13 to 16 keep
  or reset it inside, `blast_formatter.cpp:466-489`); the Seq-id records of a later object are made
  in memory that the object before freed, so their address order is not the order in which they
  were made. Official NCBI BLAST+ 2.17.0 takes the first, the last or a middle candidate there by
  object (archives of 3000 and 1000 queries in 30 and 10 objects), and in one archive another
  candidate at `-outfmt 6` than at `-outfmt 5` (two `lq9` objects then the tie: `prf||AB12` at 6,
  `gb||AB12` at 5): no rule of the archive decides it. LOSAT refuses such a tie (exit 1, "... a
  subject id that names several query Bioseqs of the request, whose Seq-ids that id matches alike,
  where NCBI BLAST+ 2.17.0 picks one by the memory addresses of its records of those Seq-ids, which
  LOSAT follows only for the Seq-ids of the query and -subject Bioseqs of the archive's first
  object ...") before the object's first byte (fixture row `wkfl3_M2_c`, `refused/`; NCBI's
  bytes in `ncbi/`). The same clause names the tie of a query id, an accession without a
  version, among database sequences loaded for queries given as locations, whose records the loads
  make at moments that LOSAT does not follow.
