# v0.2.0 release test set D: the `-subject` rows re-run against NCBI BLAST+ 2.17.0

Set D of [the release test plan](../../../release/v0.2.0_certification_plan.md) (section 2) on the
candidate commit `C` = `2e965cc30df9d7bc944bb10618d8032cdf92d185`, 2026-12-19, 23:18-23:49 JST.

- Where: the Linux x86_64 workstation (Intel Xeon Gold 6338, Linux 6.8), CPUs booked untimed on NUMA
  node 0 (checks at 1, 2 and 4 threads: 206 s, 159 s and 168 s). NCBI BLAST+ 2.17.0 is the official Linux x64 archive; every binary has the SHA-256 of the
  oracle on the release machine (`ncbi_bin.sha256`, the same list as the file-by-file comparison of 2026-11-19).
- LOSAT: `cargo build --release --locked` with Rust 1.92.0 (`toolchain.txt`, `losat_bin.sha256`: native
  `b8a7d84e7ab00dba2127c445ccf4d81a779395793689ea6ffd69262af0675111`). The binary was built on
  2026-12-19, 21:54-22:27 JST, at `C`.
- Rows: `LOSAT/tests/outfmt0_manifest.tsv`, 3,165 rows (blastn 772, blastp 706, blastx 601, tblastn 478,
  tblastx 487, psiblast 121).

| Step | Command (from the repository root) | Result |
| --- | --- | --- |
| NCBI re-run | `TMPDIR=/tmp python3 docs/evidence/losat_web_e2a/run_oracle.py --bin-dir <NCBI bin> --out <tmp>` | `# fixtures=3165 differing=[]`: every NCBI output has the frozen hash (1,321 s) |
| Frozen files untouched | `git status --porcelain` | empty |
| LOSAT, 1 thread | `python3 docs/evidence/losat_web_e2a/check_losat.py --losat <losat> --threads 1` | `# fixtures=3165 differing=[]` |
| LOSAT, 2 threads | same with `--threads 2` | `# fixtures=3165 differing=[]` |
| LOSAT, 4 threads | same with `--threads 4` | `# fixtures=3165 differing=[]` |

Files: `run_oracle.log.gz` and `check_losat_t{1,2,4}.log.gz` (one line per row), `git_status_porcelain.txt`
(empty), `ncbi_bin.sha256`, `losat_bin.sha256`, `toolchain.txt`. `MANIFEST.tsv` lists every file with its
size and SHA-256; its SHA-256 is `local_evidence.D.evidence_sha256` in `docs/release/v0.2.0_rc_contract.json`.
