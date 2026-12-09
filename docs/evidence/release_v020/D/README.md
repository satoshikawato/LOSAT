# v0.2.0 release test set D: the `-subject` rows re-run against NCBI BLAST+ 2.17.0

Set D of [the release test plan](../../../release/v0.2.0_certification_plan.md) (section 2) on the
candidate commit `C` = `e6bb70549e63339eccfd5b16a08543df61fd9e57`, 2026-12-10, 01:42-02:13 JST.

- Where: the Linux x86_64 workstation (Intel Xeon Gold 6338, Linux 6.8), CPUs booked untimed on NUMA
  node 0 (checks at 1, 2 and 4 threads: 204 s, 165 s and 178 s). NCBI BLAST+ 2.17.0 is the official Linux x64 archive; every binary has the SHA-256 of the
  oracle on the release machine (`ncbi_bin.sha256`, the same list as the file-by-file comparison of 2026-11-19).
- LOSAT: `cargo build --release --locked` with Rust 1.92.0 (`toolchain.txt`, `losat_bin.sha256`: native
  `2173a1b163d7d1d2e6f4ab278c9caebc10efedbb23b61ae342face145924ed1a`). The binary was built on
  2026-12-10, 01:19-01:32 JST, at the commit `685124a4eaa4f651639011e83320b49701fcb080`, whose tree
  (`87888ceaed76fdfe2474df266878b716e7d7f962`) is the tree of `C`; after the source tree was moved to `C`,
  a second build there compiled nothing and gave the same SHA-256, and the binary was adopted as that of `C`.
- Rows: `LOSAT/tests/outfmt0_manifest.tsv`, 3,165 rows (blastn 772, blastp 706, blastx 601, tblastn 478,
  tblastx 487, psiblast 121).

| Step | Command (from the repository root) | Result |
| --- | --- | --- |
| NCBI re-run | `TMPDIR=/tmp python3 docs/evidence/losat_web_e2a/run_oracle.py --bin-dir <NCBI bin> --out <tmp>` | `# fixtures=3165 differing=[]`: every NCBI output has the frozen hash (1,334 s) |
| Frozen files untouched | `git status --porcelain` | empty |
| LOSAT, 1 thread | `python3 docs/evidence/losat_web_e2a/check_losat.py --losat <losat> --threads 1` | `# fixtures=3165 differing=[]` |
| LOSAT, 2 threads | same with `--threads 2` | `# fixtures=3165 differing=[]` |
| LOSAT, 4 threads | same with `--threads 4` | `# fixtures=3165 differing=[]` |

Files: `run_oracle.log.gz` and `check_losat_t{1,2,4}.log.gz` (one line per row), `git_status_porcelain.txt`
(empty), `ncbi_bin.sha256`, `losat_bin.sha256`, `toolchain.txt`. `MANIFEST.tsv` lists every file with its
size and SHA-256; its SHA-256 is `local_evidence.D.evidence_sha256` in `docs/release/v0.2.0_rc_contract.json`.
