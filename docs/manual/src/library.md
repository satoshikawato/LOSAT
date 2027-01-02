<!-- description: Compare LOSAT library interfaces for in-process BLAST searches in Python (pylosat), Rust (losat::api), and browser WebAssembly, with supported tools. -->

# Using LOSAT as a library

From Rust or Python, a search runs inside your process without starting a `losat` or NCBI program: it takes the command line's options and returns the command line's reports byte for byte, with a typed record per HSP and each query's statistics. Web pages run the same engine in the browser through the `losat` npm package.

| Interface | Runs | Guide |
|:---|:---|:---|
| Python `pylosat` | `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`; `makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck`, `blast_formatter`, `rpsbproc` | [Python (`pylosat`)](libraries/python.md) |
| Rust `losat` (`losat::api`) | Same 9 searches and 12 tools | [Rust (`losat`)](libraries/rust.md) |
| Browser npm `losat` | `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast` on page FASTA; `windowmasker`, `blast_formatter`, `makeblastdb`, `dustmasker`, `segmasker`, `convert2blastmask`, `blastdbcmd` on page files | [WebAssembly](libraries/webassembly.md) |

[Installation](installation.md#channels) says where to get each. All nine search programs run in Rust and Python; `cleanup-blastdb-volumes.py` runs only via the `losat` CLI (WASI `losat.wasm`: [Platforms](platforms.md)).
