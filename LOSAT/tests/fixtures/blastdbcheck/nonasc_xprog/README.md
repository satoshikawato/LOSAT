# Non-ascending index offset cross-program fixtures

Frozen outputs of official NCBI BLAST+ 2.17.0 (`blastdbcmd`, `blastp`, `blastx`, `psiblast`,
`blastn`, `blastdbcheck`) on databases with non-ascending index offset arrays, tested in
`tests/blastdbcheck_fixtures.rs` (`nonasc_cross_program_parity`) under `[profile.test]`
(integer overflow checks enabled).

How the rows of `n6db`, `mv3db`, `p2db` and `fdb` were made: the test of each row sets up its
run directory (the database copied, the poke, the alias, the list) and names the program and its
arguments; NCBI's program ran with the same arguments in a directory set up the same way, with
the environment of the test's LOSAT run (`PATH=/usr/bin:/bin`, `TZ=UTC`, `LC_ALL=C`, `HOME` and
`NCBI_CONFIG_PATH` an empty directory, `BLAST_USAGE_REPORT=false`), and its standard output,
standard error and exit status (a signal as `-N`) are the row's `.out`, `.err` and `.rc`.

## Variants
- `d_p4_nonasc_seq`: `p4` with `p4.pin` offset 106 poked to `01f4`, setting
  `seq_offsets = [1, 62, 500, 179, ...]` (OID 1 spans 437 residues across the rest of `.psq`
  with zero-padded tail; OID 2 has signed length `-322`).
  - `nonasc_seq_dbcmd_fasta`, `nonasc_seq_dbcmd_fmt`, `nonasc_seq_blastp_t1`,
    `nonasc_seq_blastp_t2`, `nonasc_seq_blastp_t4`, `nonasc_seq_blastp_mt1_t4`,
    `nonasc_seq_blastx_t1`, `nonasc_seq_blastx_t4`, `nonasc_seq_blastx_mt1_t4`,
    `nonasc_seq_psiblast_t1`, `nonasc_seq_psiblast_t4`: LOSAT matches NCBI BLAST+ 2.17.0
    byte-for-byte. In multithreaded DB-split mode (`-num_threads >= 2` without `-mt_mode 1`
    query-split), NCBI's `CSeqDBImpl::x_FillSeqBuffer` (`seqdbimpl.cpp:699-707`) returns an empty
    chunk at OID 2 (`length = -322 < 0`), stopping the scan before OIDs 3..8; `-num_threads 1`
    and `-mt_mode 1 -num_threads 4` scan all OIDs.
  - `nonasc_seq_blastp_neggi2_t4`, `nonasc_seq_blastp_neggi2_t1`, `nonasc_seq_blastx_neggi2_t4`,
    `nonasc_seq_psiblast_neggi2_t4` (`-negative_gilist` of GIs 103 and 105: OIDs 2 and 4
    excluded, so the included OIDs form three blocks, 0..2, 3 and 5..8): LOSAT matches NCBI
    BLAST+ 2.17.0 byte-for-byte. At 4 threads the excluded OID 2 before the block of OID 3 stops
    the scan, and the block of OIDs 5..8 after it, whose own excluded OID 4 does not stop, is
    read but dropped (frozen 2026-11-27 for review R5 F3 of PR #1660).
- `d_p4_nonasc_hdr`: `p4` with `p4.pin` offset 68 poked to `00000000`, setting
  `hdr_offsets = [0, 79, 167, 0, 334, ...]` (OID 2 has descending header range `[167, 0)`;
  OID 3 has range `[0, 334)` starting at OID 0's header).
  - `nonasc_hdr_dbcmd_fasta`, `nonasc_hdr_dbcmd_fmt`, `nonasc_hdr_blastp_q2_t1` (hits OID 2,
    silent `CEofException` end), `nonasc_hdr_blastp_q4_t1` (hits OID 4): LOSAT matches NCBI
    byte-for-byte at `-num_threads 1` and `-num_threads 4`.
  - `nonasc_hdr_blastp_q3_t1`: OID 3's header decodes OID 0's `gi|101` / `NP_000101.1`, whose
    lookup gives OID 0 first, a sequence whose Bioseq holds the id, so NCBI formats OID 3 with
    OID 0's names and letters at 0.000% identity: LOSAT matches NCBI byte-for-byte at
    `-num_threads 1` and `-num_threads 4` (line DBID hr-2a; LOSAT refused OID 3 before). Since
    #2709 this row is psiblast's (NCBI's psiblast writes the same bytes); LOSAT's blastp counts OID
    3's hit in its own letters, and the test states those rows.
- `n4_amb_eq_start`: `n4` with `n4.nin` offset 100 poked to `00000020`, setting
  `amb[1] = seq[1] = 32` (NCBI reads file byte 31 inside its mapping, yielding signed length
  `-4`). `n4_ambeq_dbcmd`, `n4_ambeq_dbcmd_fmt`, `n4_ambeq_blastn_t1`, `n4_ambeq_blastn_t4`
  (stops at OID 1 in DB-split mode), `n4_ambeq_blastn_mt1_t4`, `n4_ambeq_check`, and
  `n4_ambeq_check_v3` all match NCBI BLAST+ 2.17.0 byte-for-byte.
- `n4_amb_gt_next`: `n4` with `n4.nin` offset 100 poked to `0000003b`, setting
  `amb[1] = seq[2] + 4 = 59` (length 107 inside the mapping, then `x_GetAmbChar` throws
  `File error: could not get ambiguity data.`). `n4_ambgt_dbcmd`, `n4_ambgt_dbcmd_fmt`,
  `n4_ambgt_blastn_t1`, `n4_ambgt_check`, and `n4_ambgt_check_v3` match NCBI BLAST+ 2.17.0
  byte-for-byte. `n4_ambgt_blastn_t4` (and `-mt_mode 1 -num_threads 4`) aborts in NCBI
  (`SIGABRT`, `rc=-6`) and is refused by LOSAT.
- `n4_amb0_eq_0`: `n4` with `n4.nin` offset 96 poked to `00000000`, setting `amb[0] = 0`
  (NCBI reads byte `-1` before its sequence file mapping and crashes with `SIGSEGV`). Refused
  across `blastdbcmd`, `blastn` (`-num_threads 1` and `4`), and `blastdbcheck`.
- `n4_amb_past_end`: `n4` with `n4.nin` offset 108 poked to `10000000`, setting `amb[3] = 2^28`
  (OID 3's last byte lies 256 MiB past the 114-byte `.nsq`; NCBI reads it and crashes with
  `SIGSEGV`, `rc=-11`). `n4_ambpast_blastn_neggi_t1`, `n4_ambpast_blastn_neggi_mt1_t4`
  (`-negative_gilist` of GI 304, OID 3 excluded: NCBI never reads OID 3 at 1 thread or with
  `-mt_mode 1`), `n4_ambpast_blastn_negall_t1` (every OID excluded: `Filtering resulted in an
  empty database.`), `n4_ambpast_blastn_range3_t1` (`-db n4r`, an alias file whose only filter is
  `FIRST_OID 1`, `LAST_OID 3`: OIDs 0..2, iteration range end 3) and `n4_ambpast_blastn_range2_t4`
  (`-db n4r2`, `LAST_OID 2`: NCBI reads OID 2 at the range's end, not OID 3) match NCBI BLAST+
  2.17.0 byte-for-byte. `n4_ambpast_blastn_t1`, `n4_ambpast_blastn_t4`,
  `n4_ambpast_blastn_neggi_t4` and `n4_ambpast_blastn_negall_t4`
  crash in NCBI and are refused by LOSAT with the same message (`byte range
  268435455..268435456 passes the end of the file`): in multithreaded DB-split mode NCBI's
  `x_FillSeqBuffer` (`seqdbimpl.cpp:684-710`) reads the excluded OIDs after the last included
  one, up to the iteration range's end, and every OID of a list that includes none (frozen
  2026-11-27 for review R5 F1 of PR #1660). `n4_ambpast_blastn_range3_t4` crashes in NCBI
  (`rc=-11`, kept for provenance) because NCBI reads the OID at the range's end before comparing
  it with the end; under PD-LOSAT-NCBI-DEFECTS approved exception 38 (Q-D2-PASTEND=A), LOSAT
  never reads at or past an alias range's end and matches `n4_ambpast_blastn_range3_t1`
  byte-for-byte at 2 and 4 threads.
- `mv3_pastend_{ate,paste}_t{1,2,4}` (PD-LOSAT-NCBI-DEFECTS approved exception 38,
  Q-D2-PASTEND=A; frozen 2026-11-29; test `nonasc_alias_range_past_end_exception_parity`): `mv3db`
  under `r_head.nal` (`FIRST_OID 1`, `LAST_OID 7`, ending at DB OID 7 inside `v1`, padded with
  100 comment lines so NCBI's atlas chunk budget reaches `v1` OID 4), with `v1` OID 2 (`ate`, DB
  OID 7 at `E`) or `v1` OID 4 (`paste`, DB OID 9 past `E`) poked to ambiguity offset `2^28`.
  NCBI BLAST+ 2.17.0 writes 35 rows at 1 thread (`rc=0`) and crashes with `SIGSEGV` (`rc=-11`) at
  2 and 4 threads (`seqdbimpl.cpp:684-710` compares `vol_oid` with `m_RestrictEnd`); LOSAT
  matches the 1-thread bytes at 1, 2 and 4 threads.
- `n6db` (PR #1660 review R6; test `nonasc_gap_stop_before_crash_parity`): six sequences made
  with NCBI `makeblastdb` (v4, GIs 601..606), `n6.nin` poked so that OID 1 has `amb == start`
  (signed length `-4`) and OID 5 has `amb = 2^28` (last byte far past the file).
  `n6_<row>_t<T>.{out,err,rc}` are NCBI BLAST+ 2.17.0 `blastn -db n6 -outfmt 6` at
  `-num_threads` 1, 2 and 4, without a list (`n6_t<T>`) or with the `-negative_gilist` of GIs
  602, 604 and 606 (`neg135`), 604 and 606 (`neg35`) or 606 (`neg5`): `t1` crashes (`rc=-11`,
  refused by LOSAT); at 2 and 4 threads only OID 0's rows (the scan stops at OID 1); the other
  rows complete and LOSAT matches them byte-for-byte (frozen 2026-11-27, RG-D2 tail item 4; the
  2-thread rows and `neg35_t1` frozen 2026-11-28 for review R4 finding 4).
- `mv3db` (RG-D2 tail item 3, 2026-11-27): three volumes `v0` (5 OIDs), `v1` (6), `v2` (4), GIs
  601..615, made with NCBI `makeblastdb`. `mv3e_rows.tsv` and `mv3e_o*.out`, `mv3e_e6.err` (test
  `nonasc_empty_later_volume_sequence_file_parity`): `v1.nsq` of 0 bytes (`empty`), also OID 2 of
  `v0` with signed length `-4` (`neg`), also the first sequence offset of `v1` 0 (`zero`,
  `negzero`); aliases `n`, `r_head`, `r_tail`, `r_pre`; lists none/GI lists; 1, 2 and 4 threads.
  NCBI's read of an OID of the empty file that starts at 0 gives the length -1, which stops the
  multithreaded scan and which one thread skips, and it crashes (`SIGSEGV`) at any other start.
  The rows of the lists `posv1first` (`-gilist` of GI 606, the first OID of `v1`) and
  `posv1first2` (606 and 607), kinds `zero` and `empty` (frozen 2026-11-28 for review R4 finding
  3(a)): with `zero`, `posv1first` completes without rows at every thread count, and
  `posv1first2` crashes at one thread (OID 6 is read) and completes at 2 and 4. LOSAT matches all
  204 rows (59 refused, 145 identical). Each crash is NCBI's
  first read of a sequence of `v1`, inside the iteration range of its row (`r_head`'s range ends
  at OID 7, inside `v1`, after OIDs 5 and 6; with a `-gilist` or `-negative_gilist` NCBI's range is
  the whole database), so no row depends on NCBI's reads past the end of a range.
- `p2db` (RG-D2 tail R2, review finding 8, 2026-11-28): two protein volumes `pv0` (GIs
  7001-7003) and `pv1` (7004-7006), made with NCBI `makeblastdb`; the test
  `nonasc_protein_scan_stop_parity` adds the alias `p` (`DBLIST pv0 pv1`) and a GI list `gl.txt`.
  `p2_<case>_t<T>.{out,err,rc}`: NCBI `blastp -db p -outfmt 6 -gilist gl.txt` at 1 and 2 threads
  (`p2x_`: `blastx` with the query of the codons of the protein query). A protein of length -1
  has its end (the next start) set to its start. `gapstop`: OID 1 of `pv0` of length -1, left out
  by the list before the block of `pv1`; with `pv1.psq` empty or missing, NCBI's 2-thread scan
  stops before `pv1` and completes. `v1gap`: the negative OID is OID 1 of `pv1`, after its first
  OID (a missing file is NCBI's memory map error). `emptyv1_skipfirst`: no stop before the empty
  `pv1.psq` (`SIGSEGV`). Review R4 finding 1 (frozen 2026-11-28, blastp and
  blastx): `trail_missingv1` (list 7001, `pv1.psq` missing): the 2-thread scan reads the excluded
  OIDs after OID 0 and stops with NCBI's memory map error (`rc=3`) where one thread completes;
  `trail_neg_missingv1` (and OID 1 of `pv0` of length -1, which stops that scan first) and
  `trail_emptyv1` (`pv1.psq` empty: a protein's length comes from the index) complete;
  `none_missingv1` (list 9999, no OID included): one thread warns that the filtering left an
  empty database, two threads give the memory map error without the warning;
  `none_neg_missingv1`: the warning at both. Review R4 finding 2 (frozen 2026-11-28):
  `v1firstneg_emptyv1` (no list; OID 0 of `pv1` of length -1, `pv1.psq` empty): the 2-thread scan
  stops at that OID (`pv0`'s rows), one thread skips it and crashes at OID 4 (`SIGSEGV`);
  `v1firstneg_emptyv1_list` (list 7001 and 7004): nothing is read from the empty file (blastp:
  OID 0's row; blastx: `BLAST engine error: Unknown error code 1`, `rc=3`, at both thread
  counts). LOSAT matches every row (the crashes refused).
- `fdb` (RG-D2 tail R4 item 5, 2026-11-28; test `nonasc_filtering_db_repeat_search_runs_one_thread`):
  NCBI `makeblastdb` v4 databases `main` (`s0` holds R,
  the first 150 bases of the query `fdb_q.fna`; `s1` holds U, its last 150), and the repeat
  databases `rep` (`r2` holds R) and `repa` (`r1` holds R). `fdb_<case>_t<T>.{out,err,rc}`: NCBI
  `blastn -db main -filtering_db rep|repa -outfmt 6` at 1 and 2 threads. `clean`: R is masked, only
  `s1` is reported. `neg`: OID 1 of `rep` with `amb == start` (signed length -3): NCBI's search of
  the repeats runs one thread, reads past it and still masks R (the same rows). `ambnext`: OID 1 of
  `repa` with its ambiguity offset 4 bytes past the next start: the search of the repeats cannot
  read its ambiguity data, and NCBI stops with `BLAST engine error: Warning: File error: could not
  get ambiguity data. ` (exit status 3) at both thread counts.
- `mv3t_rows.tsv` (RG-D2 item 1, review finding 5, 2026-11-28; test
  `nonasc_translated_scan_stop_parity`, probe `D/d2/tt/probe/freeze_mv3t.py`): NCBI `tblastn`
  (`-seg no`, query `RQLHNNPGLNPGLNPGLNPGLNPGLIHVSTK`) and `tblastx` (the query of `mv3e`) on
  `mv3db` with the aliases `n`, `r_head`, `r_tail` and `r_pre`, at 1, 2 and 4 threads, `tblastn`
  also with `-mt_mode 1`. Columns: label, shape, program, database, mode (`plain` or `mt1`),
  threads, NCBI's exit status, standard output and error files (`mv3t_o*.out`; `-` for none).
  Shapes: `stop` (OID 2 of `v0` with signed length `-4`), `stopcrash` (also OID 1 of `v1` with
  `amb = 2^28`), `first` (OID 0), `v1neg` (OID 1 of `v1`), `v2last` (OID 3 of `v2`, the last),
  `negs` (OID 2 of `v0` and OID 3 of `v1`), `lt` (OID 2 of `v0` with `amb = start - 4`),
  `negemptyv1` (OID 2 of `v0`, and `v1.nsq` of 0 bytes) and `v1negemptyv2` (OID 1 of `v1`, and
  `v2.nsq` of 0 bytes). NCBI's scan stops at the first negative length where the threads split
  the database, and skips it at one thread and with `-mt_mode 1`; the 28 rows where NCBI crashes
  (`SIGSEGV`) are refused by LOSAT, and LOSAT matches the other 260 byte for byte.
- `mv3z_rows.tsv` (RG-D2 item 1, 2026-11-28; test `nonasc_translated_empty_volume_parity`,
  probe `D/d2/tt/probe/tt_zero.py`): NCBI `tblastn` and `tblastx` (the queries of `mv3t`) on
  `mv3db` (alias `n`) with `v1.nsq` of 0 bytes (`empty`), and also the first sequence offset of
  `v1` set to 0 (`zero`), without a list (`none`), with `-gilist` of GI 606 (`posv1first`, OID 5)
  or GIs 606 and 607 (`posv1first2`), and with `-negative_gilist` of GI 601 (`negv0`), at 1, 2
  and 4 threads. Columns: label, kind, list, program, threads, NCBI's exit status, standard
  output and error files (`mv3z_o*.out`; `-` for none). NCBI maps the empty file as a null
  pointer: a sequence at offset 0 has the length -1 (the multithreaded scan stops there, one
  thread skips it), any other offset crashes (30 rows, refused by LOSAT). LOSAT matches the 18
  other rows byte for byte (round 2, 2026-11-29: `mv3z_zero_posv1first_{tblastn,tblastx}_t1`,
  where one thread skips OID 5 and completes, were refused before).
- `mv3a_rows.tsv` (RG-D2 item 1 round 2, 2026-11-30; test `nonasc_translated_ambiguity_parity`,
  probe `D/d2/tt/probe2/freeze_tt2.py`): the columns, queries and aliases of `mv3t`, modes
  `plain`, `mt1` and `ungapped` (`tblastn -comp_based_stats 0 -ungapped`). Shapes: `amb1` (OID 2
  of `v0` with `amb = start + 1`: the count in the header passes the data, NCBI reads the runs it
  has and completes), `next` (OID 2 of `v0` with `amb` 4 bytes past the next start), `nextv2`
  (the same on OID 3 of `v2`) and `seqdesc` (OID 3's sequence offset 2 below OID 2's start).
  NCBI reads the ambiguity data only where it aligns the subject: `File error: could not get
  ambiguity data.` is `BLAST engine error: Database memory map file error` (exit status 3) in
  `tblastx` and `tblastn -ungapped` at every thread count, and `BLAST Database error: File
  error: could not get ambiguity data.` (exit status 2) in gapped `tblastn` at one thread. Gapped
  `tblastn` at 2 and 4 threads crashes (`SIGSEGV`, `SIGABRT` with `-mt_mode 1`) or changes its
  exit status with the threads' timing (`racy`: three runs differed or gave the error; 8 runs per
  row in `D/d2/tt/logs2/racy_ncbi.log`): 32 rows refused by LOSAT, the other 144 byte for byte.
- `nhdb/` and `nh_rows.tsv` (RG-D2 item 1 round 2, 2026-11-30; test
  `nonasc_translated_unaligned_damage_parity`, probe `D/d2/tt/probe2/freeze_tt2.py`): `nh` and
  `nhc`, made with NCBI `makeblastdb -parse_seqids -blastdb_version 4` (GIs 801..804; `n0`, `n2`
  and `n3` hold the motif of the queries, `n1` is 120 `A`s in `nh` and `A`x60 `NNNN` `A`x56 in
  `nhc`, with no word hit). The test copies one of them to `nh.*` under the alias `n`. Columns of
  `mv3t` (database always `n`); modes `plain`, `mt1`, `cbs0`, `cbs1`, `cbs3`
  (`-comp_based_stats`), `ungapped` and `of0` (`-outfmt 0`, one thread). Shapes: `nhok`
  (intact), `nhnext` (`n1`'s `amb` 4 bytes past the next start), `nhnext0` (the same on `n0`,
  which has hits) and `nhcnt` (`nhc`, `n1`'s count of ambiguity entries raised by 2). NCBI
  completes `nhnext` and `nhcnt` as `nhok` (it never reads `n1`'s ambiguity data); `nhnext0`
  gives the errors of `mv3a`, and its gapped `tblastn` rows at 2 and 4 threads crash or are
  `racy` (`D/d2/tt/logs2/racy_cbs_ncbi.log`: with `-comp_based_stats 1` at 2 threads, 4 of 32
  runs pinned to two CPUs end in `SIGSEGV`). 10 rows refused by LOSAT, the other 78 byte for
  byte.
- blastdbcmd on a sequence file of no bytes (RG-D2 tail R6, review R5 findings 1 and 5, frozen
  2026-11-28; test `nonasc_blastdbcmd_empty_sequence_file_parity`). `mv3z_dbcmd_<row>`: `mv3db` of
  kind `zero` (`v1.nsq` of no bytes, the first sequence offset of `v1` 0) under the alias `n`,
  NCBI `blastdbcmd -db n`: `e606` (`-entry 606`, OID 5 at offset 0): no output, exit status 0;
  `e606_s` (`-outfmt %s`): `Error: [blastdbcmd] Error: could not get sequence or range.`, exit
  status 1; `e606_al` (`-outfmt "%a %l"`, the exact length) and `e607` (`-entry 607`, OID 6 at
  offset 28): `SIGSEGV`; `e605_606` (`-entry 605,606`): OID 4's FASTA only. `p2_dbcmd_<row>`:
  `p2db` with OID 0 of `pv1` of length -1 and `pv1.psq` of no bytes under the alias `p`, NCBI
  `blastdbcmd -db p`: `e7004`: no output; `e7004_als` (`-outfmt "%a %l %s"`): the same error;
  `e7001_7004`: OID 0's FASTA only; `e7005` (a positive length): `SIGSEGV`. A `-outfmt` line
  without `%l`, `%s` or `%h` reads neither the length nor the letters: `mv3z_dbcmd_e607_a`,
  `_e607_aot` (`"%a %o %g %t"`), `_e606_a` and `_e607_a_range` (`-range 1-5`) print the line,
  `_e606_h` gives the same error, `_e607_h` and `_e607_s` crash; `far_dbcmd_e603_<row>`: `mv3db/v0`
  under the alias `n` (`DBLIST v0`) whose OID 2 (GI 603) has its ambiguity offset at 2^28, so
  its last byte lies far past `v0.nsq`: `a` (`%a`) prints the accession, `l`, `s`, `h` and `f`
  (the FASTA) crash. LOSAT matches every row (the crashes refused). `-range 0-` (RG-D2 tail R7,
  review R6 finding 3) is NCBI's empty range, so no length is read: `mv3z_dbcmd_e606_s_r0` (`%s`)
  gives the same error, `_e606_a_r0` (`%a`) the accession, `_e606_r0` (the FASTA) no output, and
  `_e605_s_r0` OID 4's whole sequence.
- `ap_<row>_info{,_t}` (RG-D2 tail R5 finding 6, frozen 2026-11-28 for review R5 finding 2; test
  `nonasc_approx_length_info_parity`): NCBI `blastdbcmd -db g -info` (`_t`: and `-exact_length`)
  of the alias `g` (`DBLIST v0`, `GILIST g.gil`, `ap_g.gil` made by NCBI `blastdb_aliastool
  -gi_file_in` from GIs 601-605) over `mv3db/v0` whose OID 2 has its ambiguity offset at its
  start plus 2^29 + 6 (`pos29`), 2^30 + 6 (`pos30`), 2^31 + 2^30 (`neg30`), 2^31 + 6 (`neg31`) or
  0 (`eq`): the totals are those of NCBI's 32-bit `int` approximate lengths (454, 430, or near
  2^64 for `pos29`, printed with NCBI's lost digit); `-exact_length` crashes (`SIGSEGV`) except
  for `eq`. The run directory is `<RUN>`. Since approved exception 40 (Owner 2026-11-28 21:46 JST,
  「Q-D2T-APPROX:B」) LOSAT counts each length without the overflow of NCBI's 32-bit product
  `4 x whole bytes + remainder` and prints NCBI's lines with the totals and the longest length of
  those lengths (the test's table); `-exact_length` and `eq` stay NCBI's bytes.
- `aps_<row>_{info,info_t,l,f}`, `aps_pos29_{meta,bn_neg_f0}`, `xs_pos29_{neg,none}_t<T>`, `ev_info`, `ev_t<T>`, `ev_dbsize_t<T>`,
  `hm_info`, `hm2_info` (line RG-D2 item i64, Q-D2T-APPROX=B, frozen 2026-11-29; test
  `nonasc_long_nucleotide_lengths_in_64_bits`): NCBI BLAST+ 2.17.0 over `mv3db/v0` (GIs 601-605)
  under the aliases `g` (as for `ap_*`) and `n` (`DBLIST v0`), with the GI list `x.gil` (602) and
  the query `qn` (60 bases, in the test). The repeats at 2 and 4 threads gave the same bytes.
  - `aps_<row>_*`: OID 2's ambiguity offset at its start plus the `delta` of `ap_<row>`, with
    `v0.nsq` sparse up to it (so every byte NCBI reads lies in the file). `-db g -info` (`info`)
    and `-info -exact_length` (`info_t`) print the totals of NCBI's 32-bit lengths (`pos29`: near
    2^64 with NCBI's lost digit; `pos30` and `neg31`: 454 and 455; `neg30`: 430 and 431);
    `-entry 603 -outfmt %l` (`l`) prints -2147483628, 20, -4 and 20; the FASTA of `-entry 603`
    (`f`) is empty with exit status 0 (`pos29`), `could not get ambiguity data` with exit status 1
    (`pos30`), or a crash (`SIGSEGV`; `neg30`, `neg31`).
  - `aps_pos29_meta`, `aps_pos29_bn_neg_f0` (review 1 finding 4, 2026-11-30): on the `aps_pos29` layout,
    `blastdbcmd -db g -metadata` (`number-of-letters` 18446744071562068422) and `blastn -db g -outfmt 0`
    at 1 thread with `-negative_gilist` of GI 603 (`z.gil`; header `5 sequences; -2,147,483,194 total
    letters`, footer `Number of letters in database: -2,147,483,194`). LOSAT prints NCBI's bytes with the
    list's total in 64 bits, 2147484102 (2,147,484,102 in the report).
  - `xs_pos29_*`: OID 1 (GI 602) at its start plus 2^29 + 6 (2^31 + 20 bases or more), sparse;
    `blastn -db n -outfmt 6` with `-negative_gilist x.gil` (`neg`) or without (`none`) at 1, 2 and
    4 threads. At 1 thread NCBI skips OID 1 (its wrapped length is negative) and writes 20 lines;
    at 2 and 4 threads its scan stops at OID 1 and writes OID 0's 5 lines, with the list or
    without.
  - `ev_*`: OID 1's ambiguity offset at its start (length -3) and OID 2's at its start plus
    2^30 + 6 (not sparse). `-db g -info` prints 342 total bases (the true total is 2^32 + 342 =
    4294967638); `blastn -db g` crashes at 1 thread (`SIGSEGV`: OID 2's last byte lies past the
    file) and at 2 and 4 threads stops at OID 1 with E-values of the database length 342;
    `ev_dbsize_t<T>` is the same search with `-dbsize 4294967638`.
  - `ev_tbn_t<T>`, `ev_tbn_dbsize_t<T>`, `ev_tbx_t<T>`, `ev_tbx_dbsize_t<T>` (RG-D2 tt review
    finding F2, frozen 2026-11-30, probe `D/d2/tt/probe_f2/freeze_f2.py`): the same searches on
    the `ev` layout with `tblastn -seg no` (the query `qp` of `write_translated_queries`) and
    `tblastx` (`qn`), `-outfmt 6`: at 1 thread NCBI crashes (`SIGSEGV`; with `-dbsize` too, not
    frozen); at 2 and 4 threads its scan stops at OID 1 and writes OID 0's hits with E-values of
    the length 342 (3 lines of `tblastn`, 13 of `tblastx`), or of 4294967638 with `-dbsize` (2
    and 1). Every row ran twice and gave the same bytes.
  - `hm_info`, `hm2_info`: `-db n -info` with the index's longest length set to 2^31 + 5 or
    0xF0000000: `Longest sequence: 0 bases` (NCBI's `int` of the stored `Uint4`, negative, and the
    volume set's maximum from 0).
  LOSAT gives the 64-bit lengths' totals, longest lengths and `%l`, the E-values of
  `ev_dbsize_t<T>`, `ev_tbn_dbsize_t<T>` and `ev_tbx_dbsize_t<T>` at 2 and 4 threads, the
  `xs_pos29_neg_t1` rows at every thread count, NCBI's `hm*_info` bytes, and refuses where NCBI
  crashes; where the letters of a sequence of 2^31 bases or more are read (`aps_pos29_f`,
  `aps_pos30_f`, `xs_pos29_none_t<T>`) see the test.
- `mv3z_wm_counts`, `mv3z_dust_iv`, `wmnull_*` (RG-D2 tail R6, test
  `nonasc_masker_entry_without_bioseq_parity`): NCBI BLAST+ 2.17.0 windowmasker `-mk_counts`
  (also with `-checkdup true`) and dustmasker `-outfmt interval` of `-infmt blastdb` over an OID
  whose `GetBioseq` gives no Bioseq: OID 5 (GI 606) of `run_mv3z` (above), or OID 0 or 2 of `mv3db/v0`
  (alias `n`, `DBLIST v0`) whose ambiguity offset is its sequence's start (`wmnull_k0`,
  `wmnull_k2`). `CMaskBDBReader` gives an empty Seq-entry for it, and the readers' request for
  its Bioseq (windowmasker's `CInputBioseq_CI`: `Seq_entry.seq`) or Bioseq set (dustmasker:
  `Seq_entry.set`) ends the run with exit status 3, after the output of the earlier sequences.
- `omn*_dbcmd_*`, `nullhdr_dbcmd_*` (RG-D2 tail R7, review R6 finding 1, frozen 2026-11-28; test
  `nonasc_blastdbcmd_length_read_by_printed_line_parity`): NCBI `blastdbcmd -dbtype nucl` over a copy
  of `tests/db_search/oidmask` whose OID 2 (`XM_000003.1`, `AY000003.1`) has its ambiguity offset at
  2^28 in `omn.00.nin` (its exact length crashes NCBI), and `blastdbcmd -db n` over `mv3db/v0` (alias
  `n`, `DBLIST v0`) whose OID 2 (GI 603) has that offset and a header of no bytes (`hdr[2] = hdr[3]`).
  `%l` is read only where `x_Print` reaches it for a printed line: `omnx` (every line of OID 2
  erased) `-entry all` with `"%o %a %l"` or `"%a %l"` prints 5 lines (exit status 0), the entries
  `AY000003.1` and `XM_000003.1` print nothing, `"%o %l"` crashes after the lines before OID 2
  (`omnx_dbcmd_all_ol`, `omn_dbcmd_all_ol`, `nullhdr_dbcmd_all_ol`); `omn -entry XM_000003.1` with
  `"%o %z %l"` writes `2 ` and NCBI's error of the unknown specifier, with `"%o %l %z"` or
  `"%o %a %l"` it crashes; `nullhdr_dbcmd_all_oal` prints 4 lines (the null set skipped).
- `v1z_check*`, `v1z1_check*` (RG-D2 tail R7, review R6 finding 2, frozen 2026-11-28; test
  `nonasc_blastdbcheck_empty_sequence_file_parity`): NCBI `blastdbcheck -db v1 -dbtype nucl` (`_full`:
  and `-full -verbosity 3`) over `mv3db`'s `v1` alone with `v1.nsq` of no bytes and every sequence
  offset 0 (`v1z`) or the first only (`v1z1`): `GetSequence` (`x_GetSequence`) gives the null pointer
  at OID 0, reported as `sequence failed; oid=0: sequence data is empty` (the volume's test stops
  there), with the metadata test's `Taxid 9606 not found` (no taxonomy database); exit status 1. The
  run directory is `<RUN>`.
- `pf_<shape>_<row>_<outfmt>_t<threads>` (RG-D2 item 6 "pf", frozen 2026-11-30; rows listed in
  `pf_rows.tsv`; test `descending_ambiguity_runs_parity`, and its blastn rows again with the
  traceback on ranges in `descending_ambiguity_runs_parity_on_ranges`): NCBI `blastn` (megablast and
  `-task blastn`), `tblastn` (`-comp_based_stats` 0 and 2, batches of several queries) and
  `tblastx` with `-db swap` in `pf_<shape>/`, a one-sequence database (`makeblastdb
  -blastdb_version 4`) whose ambiguity runs were reversed in `swap.nsq`, so their offsets
  decrease. NCBI rebuilds each slice of its partial fetch after the preliminary stage and each
  65,536-base slice of its data loader as its own region, and such a slice leaves out a run that
  the whole sequence's rebuild writes there: the alignments, `sseq` and the pairwise letters show
  the slice's letters (`big70k`: an `R` at 1000 stored after an `N` at 66000; `big70k_c1`: both in
  the second slice; `base8k`, `fence`, `quiet`, `stops`, `batch`, `nbatch`: the slices of the
  partial fetch). Each row's arguments are in `pf_rows.tsv` (label, directory, threads, program,
  then one argument per field); NCBI's two runs of each row gave the same bytes. Rows: every
  cell of the round-8 probe (`pf_probe.py`, 776 cells) where LOSAT before the change differed
  from NCBI, at outfmt 0 with 1 thread and at `6 std sseq qseq` with 1 and 4 threads.
- `pf_q3_<shape>_<row>_dm<K>_<outfmt>_t<threads>` (RG-D2 item 6 "pf", question 3, frozen 2026-11-30;
  rows in `pf_rows.tsv`; tests `descending_ambiguity_runs_parity` and, for the blastn rows,
  `descending_ambiguity_runs_parity_on_ranges`): NCBI `blastn` (megablast and
  `-task blastn`) and `tblastn` (`-comp_based_stats 2`, the default) with `-db dm<K>` in
  `pf_q3_<shape>/`, a database (`makeblastdb -blastdb_version 4`) whose first sequence's ambiguity
  data count more runs than they store: `dm0` count + 1, `dm1` the runs reversed and count + 1,
  `ov8k`'s `dm2` count 0x7FFFFFF0; `ov8k_long` (the long format, whose count is in words): `dm0`
  count + 1 word, `dm1` count + 2 words, `dm2` the runs reversed and count + 2 words. NCBI's rebuild
  of a region stops at the first stored run at or past the region's end, so it reads only stored
  runs where every region it rebuilds ends at or before the last stored run's offset: `ov70k`
  (70,000 bases, an `R` at 1000, an `N` at 66000) and `q70k` (tblastn, a coding stretch at 1000 in
  poly-A, an `N` at 66000) at `-outfmt` 0, 6, `6 std sseq qseq`, 8 and 11; `ov8k`, `ov8k_long` and
  `ovmulti` (8,000 bases, an `R` near 150 and an `N` at 7040, `ov8k_long` 20 `N` there; `ovmulti`:
  three sequences) and `q8k` (as `q70k` in 8,000 bases, the `N` at 7040) at `-outfmt` 8 and 11,
  which do not prefetch the reported sequences.
  Rows: every damaged-database search cell of the question-3 probe (`q3_probe.py`, 980 cells) where
  NCBI's three runs were equal, LOSAT before the change refused and LOSAT after it matches NCBI
  (124 rows); 1 and 4 threads.
- `pf_r15_*` to `pf_r18_*` (RG-D2 item 6 "pf", rounds 15-18, frozen 2026-12-01; rows in
  `pf_rows.tsv`, 62 rows, in `pf_r<N>_<shape>/`; tests `descending_ambiguity_runs_parity` and, for
  the blastn rows, `descending_ambiguity_runs_parity_on_ranges`): NCBI's
  results (each row ran twice with the same bytes) on the databases above, for the readers that
  the first rounds left out. `pf_r15_w1_*` and `pf_r15_w2_*`: `tblastn` (`-comp_based_stats` 0 and
  the default 2; `-outfmt` 6, `6 std sseq qseq` and 0; `-ungapped -comp_based_stats 0` at one
  thread) and `blastn -ungapped` (megablast; `-outfmt` 6 and `6 std sseq qseq`) on `swap`, a
  sequence of 70,000 bases (`w1`) or 8,000 (`w2`) with decreasing runs, at 1 and 4 threads: the
  report's identities count on the data loader's letters and `-ungapped` fetches the sequence
  whole. `pf_r15_ov70k_bf_*` (`blast_formatter -archive <db>.blastn.asn`, `-outfmt` `6 std sseq
  qseq` and 0) and `pf_r16_a1_bf_*` (`<db>.e10.asn`, `6 std sseq qseq`): NCBI's archives of the
  count-overrun databases `dm0` (count + 1) and `dm1` (the runs reversed, count + 1).
  `pf_r16_w9_*`, `pf_r16_w11_*` and `pf_r18_w11_*`: `-db dm/ab`, an alias of two volumes that hold
  the same Seq-id (`ref|NM_999999.1|`) with `-parse_seqids`, so that the sequence of volume `a`
  (OID 0, its ambiguity count + 1; `w9` 70,000 bases with an `N` at 66000, blastn; `w11` 70,000
  bases of `A` with the `N`, tblastn) is the holder whose letters NCBI's table of OID 1 shows. `blastn` and
  `tblastn` show the letters of the hit itself, volume `b`'s, which are not damaged (exceptions #2700 and #2736).
  The `dm/ab` rows of `blastn` (`pf_r16_w9_*`, `pf_r17_w6_*`) are NCBI's output (2027-01-01) for the same query and
  options on a database of as many letters `A` and volume `b`'s sequence, whose ids do not meet; `-outfmt 8`, which
  shows no letters, keeps that on `dm/ab`, whose name it holds. The rows of `tblastn` on `dm/ab`
  (`w11`, `x9` and `s9` below) are NCBI's output (2027-01-01) for the same query and options
  where volume `a`'s sequence has another id (`ref|NM_999998.1|`, and the same bytes with
  `ref|NM_777777.1|`), so that the ids do not meet;
  `-outfmt` `6 std sseq qseq`, 6 and 8 (`pf_r18_w11_*` `-outfmt 6` at 1 and 4 threads).
  `pf_r18_pssm_*`: `tblastn -in_pssm q.pssm` on `swap` (70,000 bases), `-comp_based_stats` default
  and 0, `-outfmt` 6, `6 std sseq qseq` and 0.
  Rows with `_refuse_` in their label (`pf_r17_refuse_*`, 6 of the 62) have no NCBI results: LOSAT
  refuses there with the text of `<label>.refusal`, because NCBI reads past its ambiguity data
  (valgrind: an invalid read in `x_GetAmbigSeq`, also for the four rows of `w6`, a holder of 8,000 bases in
  `blastn`, which LOSAT does not read: `pf_r17_w6_*`).
  Rows: `w7` (tblastn), a holder of 8,000 bases at `-outfmt` 6 and `6 std sseq qseq`, 1 and 4
  threads (volume `a`'s sequence is a hit itself, so that `tblastn` reads its letters
  too); `ov70k` `tblastn` archives `dm0` and `dm1`.
- `pf_r22_*` (RG-D2 item 6 "pf", round 22, frozen 2026-12-01; rows in `pf_rows.tsv`, 18 rows, in
  `pf_r22_x9/` and `pf_r22_s9/`; tests `descending_ambiguity_runs_parity` and, for the blastn rows,
  `descending_ambiguity_runs_parity_on_ranges`): the reads of alignments on
  the minus strand and of holders. `x9/dm` holds volume `a` (OID 0, 70,000 bases with
  an `N` at 66000, its ambiguity count + 1) and volume `b` with the same Seq-id (`-parse_seqids`;
  `dm/ab` is their alias, so `a` is the holder whose letters the reports of OID 1 show). For a
  Seq-align with the query on the minus strand and the subject on the plus strand, NCBI's fetch
  ahead reads the subject's bases `[L - e - 1, L - s + 1]` of the plus range `[s, e]` (0-based) in
  place of the aligned ones, and a report that reads the aligned strings of a subject row on the
  minus strand reads `[L - e - 1, L - s)` as well; `p4465`/`pb4465` (`s` = 4465, so the read ends
  at base 65,537, past the first 65,536-base slice: NCBI reads past, valgrind one invalid read in
  `x_GetAmbigSeq`) and `p4466`/`pb65400` (ending at or before 65,536: NCBI prints) mark the
  boundary on the subject itself (`dm/a`) and on the holder (`dm/ab`). `rc` rows: a reversed query
  (`blastn`, `tblastn`) on the holder and on the subject; `fw` rows: the forward controls.
  `blastn`, `tblastn` and `tblastx` show the letters of the hit itself (exceptions #2700, #2736 and #2579). The four `blastn` rows
  on `dm/ab` (`pb4465`, `pb65400`, `rc`) are frozen as those of `pf_r16_w9_*` are.
  `tblastx` shows the letters of the hit itself, volume `b`'s, which are not damaged: its four rows
  (`-strand plus` with `-outfmt` `6 std sseq qseq` at 1 and 4 threads and with 6, `-strand minus` with
  `6 std sseq qseq`) are NCBI's output (2026-12-31) for the same query and options on a database of 70,000
  `A` and volume `b`'s sequence, whose ids and letters do not meet. On `dm/ab` NCBI writes `a`'s letters
  (2.500 % identity at E-value 1.43e-56) for `-strand plus` and reads past for `-strand minus`. `s9` (`pf_r22_s9_*`): a holder whose letters equal the
  subject's before the slice that reads past its data, `tblastn -evalue 1e-10 -outfmt 6` at 1 and
  4 threads (NCBI prints, valgrind 0 errors). The 4 `_refuse_` rows are reads past (valgrind: an
  invalid read for each shape).
- `pt3db` and `psi_rows.tsv` (RG-D2 item 5, frozen 2026-11-29; test
  `nonasc_psi_search_first_read_parity`): `pt3db` holds three nucleotide volumes `v0`, `v1`, `v2` of
  three sequences each (GIs 9001-9009), made with NCBI `makeblastdb -dbtype nucl -parse_seqids
  -blastdb_version 4`; each sequence holds the codons of the query of the PSSM
  `tests/fixtures/db_search/db.ps.asn.rnd.6.asn` (`MWWHPKQCYRWNMHFWQCPYRGWTMHKWYQ`) with 0, 1 or 2
  letters changed, between random flanks. `psi_rows.tsv` (exit status, standard output, standard
  error: `psi_o<N>.out`, `psi_e<N>.err`, `-` for none, `<RUN>` for the test's folder) holds NCBI's
  rows of `psiblast` (`psi_p2_`), `psiblast -phi_pattern psi_ykn.pat` (`phi_p2_`, the pattern
  `Y-K-N-T`) and `deltablast -rpsdb tests/db_search/delta/deltatest` (`delta_p2_`) on `p2db` under
  the alias `p`, of `tblastn -in_pssm` (`ptn_pt3_`) on `pt3db` under the alias `n` (`DBLIST v0 v1
  v2`), and of these programs on a database without sequences (`*_empty_whole`: a copy of
  `tests/seqdb/db/empty`; `ptn_nempty_whole`: of `tests/db_search/aliaskeys/en`), with `-outfmt 6`
  at 1, 2 and 4 threads; each row ran twice with the same bytes. The test names the setup of each
  case. One thread opens only the volumes that hold an included OID: a missing sequence file of
  another volume is never opened, also one before the included OIDs (`*_p2_lead_missingv0`: the
  list of GI 7004 of `pv1`, `pv0.psq` missing, rows added 2026-11-30) and where the list includes
  no OID (the list of no OID warns that the filtering left an empty database), one of such a volume is
  `BLAST Database error: Error: File (<path>) not found.` (exit status 2). Two and four threads
  read every OID of the iteration range from its start (OID 0 under a list, not the list's first OID)
  up to the first negative length: a missing
  file before it is `BLAST Database error: Database memory map file error - Database memory map
  file error` (exit status 2), also where the list includes no OID, and a negative length before
  it completes the search. deltablast's search is multithreaded at 2 and 4 threads also with a
  query file of more than 200,000 bytes (`bigq`). A database without sequences is `BLAST Database
  error: OID not found` at one thread and the memory map error at two. PHI-BLAST's round reads the
  same volumes, and `CLocalBlast`'s catch makes each of these errors `BLAST engine error: Database
  memory map file error` (exit status 3). `tblastn -in_pssm` at 2 and 4 threads reads as psiblast
  does (tblastn's search is NCBI's multithreaded one there). LOSAT matches every row.
