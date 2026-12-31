- LOSAT Web's old interface for host pages (ABI v1, `losat_web_*`, `docs/web/abi_v1.md`): removed what gbdraw, the page
  that uses it, never calls. The Wasm modules no longer export `losat_web_store_fasta`, `losat_web_release_fasta`,
  `losat_web_clear_fasta_store`, `losat_web_run_pair_handles` and `losat_web_has_direct_api`, and `losat_web_run_pair`
  no longer runs `blastx` (it answers `unsupported LOSAT program: blastx`). Its `blastn`, `blastp`, `tblastx` and
  `tblastn` give the same results as before. LOSAT Web itself uses the newer interface (ABI v2), which still runs BLASTX
  and does not change.
