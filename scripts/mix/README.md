# Native protein search experiment

The working tree already contains the three optional Rust changes. The reference commit is **a8c5ffa2f1cb6d6e000ba03421069b27dfc579fe**. The file `port.patch` replays them on that reference only. Its SHA-256 is `02b74d7c12ab73ec10eb2a2d8cb5e50e7e035176aa67f708c96382695c882711`. The build and kernel jobs were launched at earlier, patch-only revisions of this branch. For the fixed release binaries see [build 51956613483](https://github.com/satoshikawato/LOSAT/actions/runs/51956613483). [Benchmark 51962156836](https://github.com/satoshikawato/LOSAT/actions/runs/51962156836) uses those binaries.

## Reproduce

Use a clean working directory and a checkout containing the reference commit. Provide Rust 1.92.0, a C compiler for resource sampling, Python 3, Git, and the NCBI BLAST+ 2.17.0+ comparison tools on Linux. The benchmark uses public, digest-checked FASTA inputs and builds version 4 databases. The fourth pair of yeast and bacterial searches uses the complementary query indices of the first two pairs with the target databases interchanged. Natural redundancy is retained. The additional whole-proteome run uses all E. coli queries against all three yeast proteomes.

```bash
export ROOT=/absolute/path/to/LOSAT
mkdir -p bench review
cp "$ROOT"/scripts/mix/{*.py,*.c,modes.json,matrix.sh} bench/
cp "$ROOT"/scripts/mix/{replicate.sh,whole.sh,port.patch} .
cp "$ROOT"/scripts/mix/check_kernels.py review/
bash replicate.sh
```

The CLI uses the normal defaults unless an experimental environment variable is set. `measure.py` clears inherited LOSAT settings and records the effective settings in each run's `env.json`. Each mode gets one warmup and three retained trials. The monitor uses wait4 for peak RSS and samples RssAnon from /proc about every millisecond. It records the maximum observed gap. Diagnostics run separately.

| Code | Experimental settings |
|---|---|
| dev | Unmodified reference |
| off | Patched executable with experiments off |
| L | LOSAT_X_K26LOG=1, AVX2 + FMA logarithms with scalar fallback |
| F | LOSAT_X_CLUT5=1, ordered five-letter compressed table expansion |
| D | LOSAT_X_DEADLINE=d, restricted two-hit diagonal update |
| G | LOSAT_X_DEADLINE=ga, broad variant including compressed walks |
| ALL | L + F + G where eligible |
| M | L + D on blastp, L + F on blastp-fast, L on blastp-short |
| B | Unmodified reference with a block-size override |

A number gives the nominal block size in thousands of residues (`LOSAT_X_BPQBLOCK`) with prebuild enabled (`LOSAT_X_BPLKPAHEAD=1`). A trailing n disables prebuild. Unspecified sizes use the reference defaults. Block ends follow batch boundaries. The same sensitivity, composition options, hit limits, reporting and comparison rules are used throughout. An enabled switch can be ineligible for a particular task. Review the diagnostic routes for actual use.
