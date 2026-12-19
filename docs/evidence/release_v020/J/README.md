# v0.2.0 release test set J: memory and speed

Set J of [the release test plan](../../../release/v0.2.0_certification_plan.md) (section 2) for the
candidate commit `2e965cc30df9d7bc944bb10618d8032cdf92d185`, measured on the Linux x86_64 workstation
(dual Intel Xeon Gold 6338, 2 NUMA nodes) on 2026-12-19 and 2026-12-20. NCBI BLAST+ 2.17.0 (official
Linux x64 archive) ran on the same machine in the same windows. LOSAT was built with
`cargo build --release --locked` and Rust 1.92.0 (binary SHA-256 prefix `b8a7d84e7ab00dba`).

The memory and speed runs below measured LOSAT built at commit 6739af03d; its native binary is byte-identical to the one built at the candidate commit 2e965cc30 (SHA-256 b8a7d84e7ab00dba2127c445ccf4d81a779395793689ea6ffd69262af0675111), which differs from 6739af03d only in tests and a changelog entry, so the runs were not repeated.

## Memory: passed

2,090 runs, none failed or hit a cap. Peak is the peak resident memory of the process (for the memory floor rows,
of its anonymous memory, `RssAnon`, which the floor bounds), read by a sampler (50 ms, 2 ms or 0.1 ms as
named in each file; each file names its columns); NCBI is the same command line of NCBI BLAST+ 2.17.0. In the tables `L` is LOSAT built at
6739af03d (the native binary above), `N` is NCBI BLAST+ 2.17.0, and `O` is the binary of an earlier
candidate (55571400) run in the same window as a control.

| Part | Rule | Result | File |
| --- | --- | --- | --- |
| Standard table, 1 to 16 threads | max RSS at or below NCBI on every cell | 0 of 99 cells above NCBI (highest: tblastx `-subject` 16 and 8 threads and tblastx `-db` 16 threads, 0.63 of NCBI; three tblastx `-subject` cells have no NCBI run to compare with) | `memory_standard_n1-16.md` |
| 24 to 64 threads | at or below NCBI | 0 of 95 cells above NCBI (highest: blastx 800 queries x 200 subjects `-subject` 64 threads, 0.959 of NCBI: 79.2 MiB against 82.6 MiB over 8 rounds, the two ranges do not overlap) | `memory_n24-64.md`, `memory_bx800s200_n64_8rounds.md` |
| Memory floor rows | at most 1.05 x the recorded floor | 0 of 25 rows above (tblastx Sakai x MG1655 `-subject` 16 threads: 1,983.3 MiB over 8 rounds, 0.997 of its floor of 1,990.0 MiB; the 1-thread trivial run is 0.930 of its floor scaled to the run window, read in the 0.1 ms table) | `memory_floor_50ms.md`, `memory_floor_2ms_8rounds.md`, `memory_triv_0.1ms_16rounds.md` |

The trivial 16-thread run is not one of the 25 rows (a recorded known difference of the floor rule; 1.132 in
`memory_triv_0.1ms_16rounds.md`). The 2 ms table is too coarse for the 1-thread trivial run, so that row
is read in the 0.1 ms table. Output: `L` and `O` write the same bytes in every cell; both differ from NCBI
only in the `-subject` cells of the two cases (tblastn and tblastx, at 1, 8 and 16 threads) that the
tblastn and tblastx local-subject genetic-code rules cover.

## Speed: passed

Nine search modes (`speed_inputs.tsv` names every input and its SHA-256). Arms: `cp` = LOSAT built at
6739af03d (native release build); `v010` = the v0.1.0 Linux x64 release binary (SHA-256
`fb01e0f6561a57f58772d154d68a4a190626c3029186995db353ef7486cb4fb4`; it cannot run blastp-fast,
dc-megablast, blastn-short, tblastn and blastx, so those cells are empty); `ncbi` = NCBI BLAST+ 2.17.0 with
`-db` against a database it built from the same FASTA.

- 16 threads: wall time, 16 CPUs of NUMA node 1 booked for timing, 8 rounds after one discarded round,
  arm order rotated each round.
- 1 thread: `cycles:u` and `instructions:u`, median of 5 runs for `cp`, one run for `v010` and `ncbi`, on
  NUMA node 0. Node 0 is shared with other jobs, so only same-run ratios compare there.
- LOSAT runs each mode with `-subject` (`cp`, `v010`); `ncbi` runs the same search with `-db` (the plan's
  "NCBI `-db` same conditions"), and for blastp and blastp-fast `ncbis` runs NCBI with LOSAT's own
  `-subject` command line once. The tblastx `ncbi` cell at 16 threads is one run.

| Rule | Result |
| --- | --- |
| `cp` faster than NCBI | met in all 9 modes at 16 threads (0.0015-0.377 of NCBI's wall time) and at 1 thread (0.010-0.921 of NCBI's cycles, 0.010-0.924 of its wall time) |
| `cp` against v0.1.0 | 0.022-0.181 of v0.1.0's wall time at 16 threads and 0.062-0.227 of its cycles at 1 thread, in the 4 modes v0.1.0 can run |

Every arm wrote the same output in every run (`speed_grid.md`, the sha16 columns) and every run exited 0,
apart from v0.1.0's runs of the five modes it cannot run, which stop at once with exit status 2 (left out of
`speed_grid.md`; their rows are in `speed_runs_n16.tsv` and the perfstat files).
v0.1.0 differs from `cp` in megablast and tblastx (fixed since). NCBI's `-db` output equals LOSAT's
`-subject` output in 7 modes; in blastp and blastp-fast the two forms report different statistics
(`-subject` searches each subject on its own, `-db` the whole database as one search space), and NCBI's own
`-subject` run (`ncbis`) gives LOSAT's bytes.

`speed_grid.md` is this run's tables without the columns and sections that compared them with earlier runs on
other commits.

Other files: `speed_runs_n16.tsv` (every 16-thread run, the source of the medians),
`speed_n1_perfstat_1.tsv` to `speed_n1_perfstat_4.tsv` (the 1-thread runs, one file per lane) and
`speed_n4_gate.tsv` (the 4-thread output check before the timed runs).
