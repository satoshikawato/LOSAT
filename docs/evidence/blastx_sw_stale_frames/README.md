# BLASTX -use_sw_tback at one thread: the frame lists a failed redo leaves (PD-LOSAT-NCBI-DEFECTS exception #2104)

2026-12-17, line RL4 (the valgrind sweep of the C6 rehearsal, site C4). NCBI BLAST+ 2.17.0 (the ws vendor build) and
the LOSAT binary of the C6 cut (commit 75fa531a5), on the options of the fixture rows (`-searchsp 1000 -evalue 1e4
-sum_stats false -use_sw_tback`), with `-outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore
score qframe"`, `-num_threads 1`, under `env -i`. The ws work dir is deleted; this directory is the evidence.

## What NCBI does

BLASTX keeps six frame lists per thread (`incoming_align_set`, `blast_kappa.c:3302-3305, 3498`) and frees and clears a
frame's list after its Smith-Waterman redo (`:3666-3667`). When a match's redo fails (`:3644-3646`), the clean-up
frees the failed frame's list but keeps its pointer (`:3755`), the later frames keep theirs, and at one thread the
batch goes on to the next match (`:3756-3762`; at more threads a failure sets `interrupt`). The next match resets the
counts of the lists, not the lists (`:781-784`). A frame where the next match has no HSP is therefore redone from the
old list with a count of 0 (`:3594-3613`): `s_WindowsFromTranslatedAligns` writes one 8-byte window per old alignment
into `calloc(0)` (`redo_alignment.c:657-700`), and the old list is walked and freed (`:3666`); a list that the
clean-up already freed is freed a second time.

- With the 2 alignments of the three fixture rows (and, by reading, 3: the writes fit the 24 usable bytes of glibc's
  chunk for `calloc(0)`), nothing is redone. The fixture rows `db.x4b2.ev.s.pre20w12.sw.6`,
  `db.x4b2.ev.s.pre20w12.sw.0` and `db.x4b2.fail.qok1w12.sw.6` are of this kind: `probe1.log` has NCBI's rc (0, 0, 3)
  and stdout equal to the frozen bytes in each of 5 runs (3 native, `MALLOC_PERTURB_=170`, valgrind; 53 and 2859 bytes
  for the two rows with output).
- From the 4th alignment on, the writes pass that chunk into the next chunk's size field, and a freed list is walked
  and freed again. On the two crafted inputs, case (a) (a stale live list of 4) and case (b) (the failed frame's own
  freed list of 2), NCBI aborts in glibc's heap checks or crashes in 6 of 6 native runs (and 4 of 4 runs with
  `MALLOC_PERTURB_` 170 and 85). The size rule is glibc's; other sizes are known by reading only.
- Reach: BLASTX only (six frame lists; BLASTP and TBLASTN have one, which every match overwrites), `-use_sw_tback`
  (only the Smith-Waterman redo fails a match), one thread, a failed match that is not the batch's last, then a match
  without an HSP in a frame where the failed one left a list. By reading, not seen in the runs: a freed list reused by
  a live one, and a stale frame on a context without a gapped Karlin block (`kbp` NULL, set at `:3601`, read at
  `:3609-3610`).

## What LOSAT does

`LOSAT/src/algorithm/blastx/kappa.rs:833-870` (`redo_list_tested`) redoes only the contexts where the match has HSPs
(`continue` otherwise, `:849-851`), from the match's own HSPs (`:309-334`). A failed match is dropped and the batch
status is the last match's (`runtime/kappa_batch.rs:265, 331`; `kappa.rs:378-393`). LOSAT gives the batch's output
with the failed match dropped: NCBI's output under valgrind (freed memory left intact), and on the two inputs below,
whose failed query has no other hit, NCBI's output of the same batch with that query replaced by a no-hit query. The
general case, where the failed query keeps its other hits, is in the last section before the files.

## The runs (`probe4.log` to `probe8.log`, `trace.gdb`, the valgrind logs)

Case (a), a stale live list of 4 (`probe4.log`, second block). Queries `qok1_w12.fna` (repository:
`LOSAT/tests/fasta/x4b2/qok1_w12.fna`; 12 queries) against `subj4.faa` (`sfail4` = tks_M with D first, 4 times; then
`sok1`). gdb: the failed redo of tks_W/sfail4 (hspcnt 4, ctx 6, status -1); qok1/sok1 (ctx 0, status 0); then the
stale call, hspcnt 0 with a list of 4, ctx 10, SIGABRT. NCBI native x3 and `MALLOC_PERTURB_` 170 and 85: rc -6
(`free(): invalid next size (fast)`), no stdout, 5 of 5. Valgrind (`qok1_w12.subj4.vg`, `-q`): rc 3,
`BLAST engine error: Traceback failed`, no stdout, one error, an invalid write of size 8. Reference without the
failed match, `aref_w12.fna` (qok1 and 11 no-hit queries, made by `aref.sh`; `probe7.log`): NCBI rc 3 `Traceback
failed`, no stdout, x2. LOSAT on `qok1_w12.fna` (x2) and on `aref_w12.fna`: rc 3, `LOSAT engine error: Traceback
failed`, no stdout.

Case (b), the failed frame's own freed list. `rcw.fna` (qok1_rc, tks_W) against the hand-over's `subj.faa` reached the
walk (gdb: hspcnt 0 at the address of the freed list) but is confounded (`probe4.log`, first block): qok1_rc/sok1
alone crashes NCBI (SIGSEGV, rc -11, or 139 in `probe8.log`), because its hit is in context 2 of a batch of one or two
queries, the read past the heap array of exception 23 (`PD-LOSAT-NCBI-DEFECTS`). `x23.sh` pads it with 11 no-hit
queries (`x23_w12.fna`): NCBI rc 3 x2, LOSAT rc 3 (`probe8.log`). The clean case (b) is `prc_w12.fna` (`prc.py`,
`probe6.log`): `pre20` reverse-complemented (frame -1, query 0), tks_W (query 1) and 10 no-hit queries (12 queries,
every context below 12) against `LOSAT/tests/fasta/x4/sw_subjects.faa`. The queries are derived from
`LOSAT/tests/fasta/x4b2/pre20_w12.fna`. gdb: tks_W/sfail (ctx 6, hspcnt 2, -1); then hspcnt 0 with a list of 2 at the
address of the first call's freed list, ctx 6 (the walk of freed memory and the second free, `:3666`); then
pre20_rc/sok1 (ctx 3), SIGABRT. NCBI native x3: rc -6 (`malloc_consolidate(): unaligned fastbin chunk detected`), no
stdout; `MALLOC_PERTURB_` 170 and 85: rc -11, no stdout. Valgrind (`prc.vg`, `-q`): rc 0 and one row, `pre20_rc sok1
95.000 20 60 1 1 20 7.03e-10 40.4 93 -1` (54 bytes, SHA-256 prefix 39debfbe68a4), with invalid reads inside a freed
48-byte block, the invalid write of size 8 past the block of `calloc(0)` and an invalid free (the second free).
Reference without the failed match, `prc_ref_w12.fna` (tks_W replaced by a no-hit query): NCBI rc 0, the same 54
bytes, x2. LOSAT on `prc_w12.fna` and `prc_ref_w12.fna`: rc 0, the same 54 bytes (x2 each).

Per pair (`pairs.py`, `probe5.log`): each of 9 (query, subject) pairs alone (one match per run, so no earlier
match and no stale list), NCBI x2 and LOSAT. LOSAT equals NCBI (rc, stdout) in 8; the 9th, qok1_rc/sok1, is
exception 23's site.

Summary: LOSAT equals NCBI's clean output on both inputs: (a) rc 3 `Traceback failed`, no stdout; (b) rc 0, the one
row byte for byte. "Clean" is NCBI's native run of the same batch with the failed match's query replaced by a no-hit
query (still 12 queries), and NCBI under valgrind. NCBI's native runs of the two inputs themselves abort or crash in 6
of 6.

## gdb trace

`trace.gdb` breaks at `Blast_RedoOneMatchSmithWaterman` (rcx = hspcnt, list length through `next` at +40, ctx =
queryIndex at +8, oid = `matchingSeq->index` at +4 of r8) and at its return (`*0xFF9243`, eax = status), addresses of
the vendor build. `gdbonly.py` ran it on the fixture rows (`probe3.log`: the stale call has hspcnt 0, list of 2, ctx
10, status 0 in `db.x4b2.ev.s.pre20w12.sw.6` and `db.x4b2.fail.qok1w12.sw.6`, which then ends with its last match's
`Traceback failed`, rc 3). `custom2.py`, `pairs.py` and `prc.py` print the trace of their cases.

## The general case: the failed query keeps its other hits (review 1 of #2104, 2026-12-18)

LOSAT drops the failed match (one query, one subject) and keeps that query's other matches. The run with the replaced
query has none of that query's hits. The two outputs are therefore equal only when the failed query has no other hit,
as in cases (a) and (b) above. `review1_stks/` shows the general case: case (b), `prc_w12.fna`, with a third subject
`stks`, tks_W's own protein, so that the failed query tks_W has another hit (`run.sh`; it needs `prc_w12.fna` and
`prc_ref_w12.fna` from this directory; same options as above). NCBI is the official NCBI BLAST+ 2.17.0 release
binary (build of 2025-07-01, not the ws vendor build); LOSAT is a release binary built on 2026-12-08 at 09:19 JST from
the work branch `feature/rg-ff3-6i` (its head was then dedbb90028), not dev and not the C6 cut.

| run | rc | stdout |
|---|---|---|
| NCBI native on `prc_w12.fna` | 134 (SIGABRT, `malloc_consolidate(): unaligned fastbin chunk detected`) | none |
| NCBI under `valgrind -q` on `prc_w12.fna` | 0 | 164 bytes: `pre20_rc/sok1` and two rows `tks_W_nt/stks` |
| NCBI native on `prc_ref_w12.fna` (the replaced-query input) | 0 | 54 bytes (only `pre20_rc/sok1`) |
| LOSAT on `prc_w12.fna` | 0 | the same 164 bytes as valgrind, byte for byte |

So LOSAT equals NCBI under valgrind, but not the replaced-query run.

## Files

| file | what it is | step |
|---|---|---|
| `probe1.log` | fixture rows: native x3, `MALLOC_PERTURB_=170`, valgrind; rc and bytes as frozen | `probe_c4.py` |
| `probe_c4.py` | runs those rows (from the repository root, the directory that holds `LOSAT/`; uses `db_search_fixtures`) | probe 1 |
| `probe3.log`, `gdbonly.py`, `trace.gdb` | gdb trace of the fixture rows `db.x4b2.fail.qok1w12.sw.6` and `db.x4b2.ev.s.pre20w12.sw.6` | `gdbonly.py` |
| `probe4.log`, `custom2.py` | cases (a), (b) first run: native, perturb, valgrind, gdb | `custom2.py` |
| `rcw.fna`, `subj4.faa` | qok1_rc and tks_W queries; subjects `sfail4`, `sok1` | cases (b) first, (a) |
| `qok1_w12.subj4.vg` | valgrind log of case (a) | `custom2.py` |
| `probe5.log`, `pairs.py` | the 9 single pairs | per pair |
| `aref.sh`, `aref_w12.fna`, `probe7.log` | case (a) reference without the failed match | `aref.sh` |
| `prc.py`, `prc_w12.fna`, `prc_ref_w12.fna`, `prc.vg`, `probe6.log` | case (b), reference, valgrind | `prc.py` |
| `x23.sh`, `x23_w12.fna`, `probe8.log` | qok1_rc/sok1 padded and alone (exception 23's site) | `x23.sh` |
| `review1_stks/run.sh` | the general case: case (b) with a third subject `stks`; the four runs | the section above |
| `review1_stks/subj3.faa` | the three subjects (`sfail`, `sok1`, `stks`) | `run.sh` |
| `review1_stks/ncbi_valgrind_prc_w12_subj3.out`, `losat_prc_w12_subj3.out` | NCBI under valgrind and LOSAT: the same 164 bytes | `run.sh` |
| `review1_stks/ncbi_native_prc_ref_w12_subj3.out` | NCBI on the replaced-query input: 54 bytes | `run.sh` |
| `review1_stks/vg3.log` | valgrind's log of NCBI on `prc_w12.fna` with the three subjects | `run.sh` |

Not kept here: the hand-over's `subj.faa`, `_one_*.fa` (written by `pairs.py` from `rcw.fna`, `subj4.faa`), and the
fixture rows' gdb and valgrind files (their numbers are in `probe3.log` and `probe1.log`).

## How to rerun

The scripts ran from a scratch dir on ws (`OUT`) holding their inputs. They take the NCBI bin dir (`NCBI`), valgrind
(`VG`), `OUT` and the LOSAT binary (`LOSAT`) as arguments, as the scripts read `sys.argv` or `$1..$3`:

```sh
python3 custom2.py NCBI VG OUT LOSAT QUERY.fna:SUBJECT.faa ...   # inputs: qok1_w12.fna, rcw.fna, subj4.faa
python3 pairs.py   NCBI OUT LOSAT          # needs rcw.fna, qok1_w12.fna, subj.faa, subj4.faa in OUT
python3 prc.py     NCBI VG OUT LOSAT LOSAT/tests/fasta/x4b2/pre20_w12.fna LOSAT/tests/fasta/x4/sw_subjects.faa
bash aref.sh OUT NCBI LOSAT                                      # needs qok1_w12.fna, subj4.faa in OUT
bash x23.sh  OUT NCBI LOSAT                                      # needs qok1_w12.fna, and _one_qok1_rc.fa, _one_sok1.fa from pairs.py
python3 gdbonly.py NCBI OUT ROW_ID ...                           # from the repository root, with trace.gdb in OUT
python3 probe_c4.py NCBI VG OUT ROW_ID ...                       # from the repository root, with trace.gdb in OUT
```
