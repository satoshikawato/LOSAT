# v0.2.0 release test set E: the `-db` rows re-run against NCBI BLAST+ 2.17.0

Set E of [the release test plan](../../../release/v0.2.0_certification_plan.md) (section 2) on the
candidate commit `C` = `2e965cc30df9d7bc944bb10618d8032cdf92d185`, 2026-12-19, 23:18 JST to 2026-12-20,
00:03 JST.

- Where: the Linux x86_64 workstation (Intel Xeon Gold 6338, Linux 6.8), eight CPUs booked untimed on NUMA
  node 0 in one lease. NCBI BLAST+ 2.17.0 is the official Linux x64 archive; every binary has the SHA-256 of the
  oracle on the release machine (`ncbi_bin.sha256`, the same list as the file-by-file comparison of 2026-11-19).
- LOSAT: `cargo build --release --locked` of `C` with Rust 1.92.0 (`toolchain.txt`, `losat_bin.sha256`: native
  `b8a7d84e7ab00dba2127c445ccf4d81a779395793689ea6ffd69262af0675111`), built on 2026-12-19, 21:54-22:27 JST.
- Rows: `LOSAT/tests/db_search_manifest/` (eight programs: blastn, blastp, blastx, tblastn, tblastx,
  psiblast, rpsblast, rpstblastn), 16,807 rows, NCBI at `-num_threads 1`. `split.log` lists them: 15,329 are
  `ncbi` rows and 420 of the rows are frozen under valgrind. The rows are
  divided into eight lanes (2,059 to 2,121 rows each, disjoint, their union all 16,807 rows; per lane the
  rows, exit status, seconds and peak memory are in `lanes.tsv`); the lanes run at the same time.

| Step | Command | Result |
| --- | --- | --- |
| NCBI re-run into 8 scratch checkouts of `C` (one per lane) | `python3 epar.py freeze <checkout>/LOSAT/tests <lane's row list> --ncbi-bin <NCBI bin> --valgrind "<valgrind> -q --log-file=/dev/null"` in each lane: one process of the candidate's own harness (`db_search_fixtures.py` freeze, imported by the kit script `epar.py`, which only restricts the rows to the lane's list) | all 8 lanes exit 0 (`E freeze rc=0 1571s`, `E.out`) |
| Frozen files unchanged | `git status --porcelain` in every lane's checkout, joined | empty: NCBI writes every frozen file again byte for byte |
| LOSAT against the frozen bytes | `python3 LOSAT/tests/db_search_fixtures.py check --losat <losat>` | `# rows=16807 differing=0 threads=1` (1,093 s) |

`epar.py` is a script of the release kit on the workstation, not a file of the repository.

Files: `freeze_el01.log.gz` to `freeze_el08.log.gz` (one per lane) and `check.log.gz` (one line per row),
`split.log` (the division into lanes), `lanes.tsv`, `git_status_porcelain.txt` (empty), `ncbi_bin.sha256`,
`losat_bin.sha256`, `toolchain.txt`. `MANIFEST.tsv` lists every file with its size and SHA-256; its SHA-256 is
`local_evidence.E.evidence_sha256` in `docs/release/v0.2.0_rc_contract.json`.
