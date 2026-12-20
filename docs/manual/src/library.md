# Using LOSAT as a library

Run LOSAT in-process from Rust or Python—or in the browser via the `losat` npm package—without spawning a `losat` or NCBI binary. Searches take CLI options and return byte-identical CLI reports alongside typed HSP records and per-query statistics.

| Interface | Install | Runs | Guide |
|:---|:---|:---|:---|
| Python `pylosat` | `pip install pylosat` ([PyPI](https://pypi.org/project/pylosat/)) | `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`; `makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `blast_formatter` | [Python (`pylosat`)](libraries/python.md) |
| Rust `losat` (`losat::api`) | `cargo add losat` ([crates.io](https://crates.io/crates/losat)) | Same 6 searches and 8 tools | [Rust (`losat`)](libraries/rust.md) |
| Browser npm `losat` | Build `web/packages/losat/` from the [repository](https://github.com/satoshikawato/LOSAT) (not on npm) | Same 6 searches on page FASTA; `windowmasker`, `blast_formatter`, `makeblastdb`, `dustmasker`, `segmasker`, `convert2blastmask` on page files | [WebAssembly](libraries/webassembly.md) |

`deltablast`, `rpsblast`, `rpstblastn`, and `rpsbproc` run only via the `losat` CLI ([GitHub Releases](https://github.com/satoshikawato/LOSAT/releases), [Bioconda](https://anaconda.org/bioconda/losat); WASI `losat.wasm` on [Platforms](platforms.md)).
