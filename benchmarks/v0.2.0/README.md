# LOSAT v0.2.0 benchmarks

Inputs, options, runs and results behind seven figures that compare LOSAT `6739af03d` with NCBI BLAST+ 2.17.0. The values here and on the manual's [speed and memory page](../../docs/manual/src/performance.md) come from the tables in [`snapshot/`](snapshot/), as do the figures.

## How to read the numbers

- **Speedup and memory share.** Speedup is BLAST+'s wall time divided by LOSAT's (above `1×`: LOSAT faster). Memory share is LOSAT's peak memory as a percentage and fraction (`1/N`) of BLAST+'s. The baseline is LOSAT v0.1.0 in Figure 6 and BLAST+ `blastp` in Figure 4 (a, b).
- **Mapped pages and cache.** Peak memory is the largest resident memory (`max RSS`). BLAST+ maps database files with `mmap`, so this includes database pages the system can drop. The part without mapped files (`RssAnon`) is in the tables of Figures 2, 3, 4 and 7. Before "warm" runs the database was loaded into the page cache; before "cold" runs its pages were dropped from it.
- **Runs and output checks.** Values are medians; each section gives the runs. "Same output" means identical SHA-256 checksums, apart from the version line.

## Builds and machine

| | |
| --- | --- |
| LOSAT | v0.2.0, commit `6739af03d`, in all seven figures ([`snapshot/metadata.json`](snapshot/metadata.json) records the build and the SHA-256 of every input table). |
| Baselines | NCBI BLAST+ 2.17.0, NCBI `rpsbproc` 0.5.1, DIAMOND 2.2.9, MMseqs2 20.ae60e, vsearch 2.32.0, and LOSAT v0.1.0 (Figure 6). |
| Machine | Two Intel Xeon Gold 6338 processors (2.00 GHz, 64 physical cores, 2 NUMA nodes), Linux. Runs were pinned to cores and memory of one NUMA node with `numactl`, and the programs took turns on the same cores (exceptions: §1 and §3 to §5). |

The [v0.2.0 release record](../../docs/release/v0.2.0.md) quotes other runs ([set J](../../docs/evidence/release_v020/J/README.md) and, for large databases, earlier development builds), so its numbers differ.

## 1. The 12 search modes and the utilities (Figure 1)

Every command had the table's options, `-outfmt 6` and `-num_threads 1` or `16`. For example: `blastp -task blastp -query hsap_q250.faa -db swissprot -evalue 1e-3 -outfmt 6 -num_threads 16`; LOSAT ran the same with `losat` in front. File names, sizes and SHA-256 digests are in [`snapshot/inputs.tsv`](snapshot/inputs.tsv).

| Program | Query | Database | Options |
| --- | --- | --- | --- |
| `blastn -task megablast` | Bacterial draft contigs (210) | NCBI `ref_prok_rep_genomes` (1,135,884 sequences) | `-evalue 1e-25 -max_target_seqs 10 -lcase_masking -dust "20 64 1"` |
| `blastn -task dc-megablast` | Mouse cDNA (2,000) | Human genome GRCh38 (194 sequences) | `-evalue 1e-5 -max_target_seqs 5` |
| `blastn -task blastn` | 16S rRNA amplicons (100, 253 nt each) | SILVA 144 NR99 (905,628 sequences) | `-evalue 0.001 -perc_identity 80 -qcov_hsp_perc 80 -max_target_seqs 10` |
| `blastn -task blastn-short` | Human miRNA (500) and sgRNA (500) | Human genome GRCh38 | `-evalue 1 -max_target_seqs 10` |
| `blastp -task blastp` | Human proteins (250) | NCBI `swissprot` (487,728 sequences) | `-evalue 1e-3` |
| `blastp -task blastp-fast` | Human proteome (first 3,000) | NCBI `swissprot` | `-evalue 1e-3 -max_target_seqs 20` |
| `blastx` | Human cDNA (250) | NCBI `swissprot` | `-evalue 1e-5 -max_target_seqs 5` |
| `tblastn` | Human proteins (50) | Human genome GRCh38 | `-evalue 1e-5 -max_target_seqs 10` |
| `tblastx` | *D. melanogaster* cDNA (20) | Zebrafish cDNA (57,775 sequences) | `-evalue 1e-5 -max_target_seqs 10` |
| `psiblast` | *E. coli* MG1655 proteins (100) | NCBI `swissprot` | `-num_iterations 3 -evalue 0.001` |
| `rpsblast` | *E. coli* MG1655 proteome (4,300) | NCBI CDD v3.22 (71,136 profiles) | `-evalue 0.01` |
| `rpstblastn` | *E. coli* MG1655, 5-kb segments (100) | NCBI CDD v3.22 | `-evalue 0.01` |

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/fig1_suite_overview_dark.png">
    <img alt="Speedup and peak memory of LOSAT versus BLAST+ across 12 modes and utilities" src="figures/fig1_suite_overview.png" width="100%">
  </picture>
</p>

**Figure 1.** Speed and peak memory of LOSAT `6739af03d` compared with BLAST+ 2.17.0 in 12 search modes, `makeblastdb` and `rpsbproc`. **a**, Speedup, faster to the right: orange points are searches, filled at 16 threads and open at 1 thread; teal points are `makeblastdb` and `rpsbproc` at 1 thread. **b**, LOSAT's peak memory as a share of BLAST+'s (the full grey bar), at 16 threads for the searches and 1 thread for the others.

Tables: [`snapshot/standard_workloads.tsv`](snapshot/standard_workloads.tsv), [`snapshot/utilities.tsv`](snapshot/utilities.tsv). Summary: [Speed and memory by program](../../docs/manual/src/performance.md#speed-and-memory-by-program).

- **Runs.** Searches: medians of 3 runs; other programs used the same processor during many 1-thread runs (§3). Runs per utility: 3, but 2 for `makeblastdb` (GRCh38) and 1 for `makeblastdb` (UniRef50). `makeblastdb` ran with `-dbtype nucl` or `prot` and, except for UniRef50, `-parse_seqids`; `rpsbproc` with `-t both -m rep -f`.
- **Output.** LOSAT's output was the same as BLAST+'s in all 24 searches, and the same at 1 and 16 threads. `rpsbproc` wrote the same report as NCBI's; `makeblastdb` databases were not compared.

## 2. Published tools end to end (Figure 2)

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/fig2_real_pipelines_dark.png">
    <img alt="Run time and peak memory of published tools using LOSAT or BLAST+" src="figures/fig2_real_pipelines.png" width="100%">
  </picture>
</p>

**Figure 2.** Time and peak memory of 14 published tools in 21 complete runs, with BLAST+ 2.17.0 and with LOSAT `6739af03d` in its place. **a**, Time of the whole run, on separate axes for long and short runs. The upper, dark bar is BLAST+ and the lower, orange bar LOSAT; solid is time inside BLAST calls, pale the rest. Below the dotted lines, BLAST+ took under 1 s per call. **b**, LOSAT's peak memory as a share of BLAST+'s (grey bar), teal when smaller, amber when not. Dots (upper BLAST+, lower LOSAT) are filled when the peak fell inside a BLAST call, open when outside.

Table: [`snapshot/whole_tool.tsv`](snapshot/whole_tool.tsv). Summary: [Inside published tools](../../docs/manual/src/performance.md#inside-published-tools).

- **Runs.** 5 of 21 runs used full-size data, the rest each tool's test data. Medians of 3 runs (BUSCO on *S. cerevisiae*: 1). Below 1 s per BLAST+ call, start-up time dominates, so no BLAST-step speedup is shown.
- **Memory.** Whole-tool peak memory is the resident memory summed over the tool's processes, sampled at most 0.2 s apart (`*_tree_rss_mib` in `whole_tool.tsv`). It was lower with LOSAT in every run except Prokka (E. coli MG1655), at 100.4% of BLAST+'s.
- **Output.** The tools' result files were the same in all 21 runs after masking: in OrthoFinder the dated results folder, the date line and the numbering and order of orthogroups; in BUSCO the version line, work-folder paths and time stamps; in ABRicate and mlst the input path in column 1; in Prokka dates and work-folder paths; in Biopython the BLAST version tag of the XML; and in Easyfig, ECTyper, Kaptive, MOB-suite, pyani ANIb, SISTR and ViPTreeGen work-folder paths. Nothing was masked in AMRFinderPlus.
- The BLAST steps of 28 tools, compared with development builds, are in [this table](https://github.com/satoshikawato/LOSAT/blob/ba5e3891d8/benchmarks/v0.2.0/snapshot/downstream_tools.tsv).

## 3. Database size, query volume, and threads (Figure 3)

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/fig3_scaling_dark.png">
    <img alt="LOSAT and BLAST+ memory and wall time across database size, queries, and threads" src="figures/fig3_scaling.png" width="100%">
  </picture>
</p>

**Figure 3.** Peak memory and time of LOSAT `6739af03d` (orange, filled) and BLAST+ 2.17.0 (grey, open, dashed). **a**, Memory and **b**, time against database size at 16 threads, warm; circles are `megablast`, diamonds `blastp` and squares `blastx`. Lines join parts of one database, from 1/128 to all of it; single points are other databases; the box gives cold times. **c**, `megablast` and **d**, `blastp` with more queries: time above, memory below. **e**, Speedup over the same program's 1-thread run (dotted: ideal) and **f**, memory, at 1 to 16 threads in 9 modes.

Tables: [`snapshot/db_subsets.tsv`](snapshot/db_subsets.tsv), [`snapshot/named_dbs.tsv`](snapshot/named_dbs.tsv), [`snapshot/query_volume.tsv`](snapshot/query_volume.tsv), [`snapshot/thread_scaling.tsv`](snapshot/thread_scaling.tsv). Summary: [Threads](../../docs/manual/src/performance.md#threads), [Memory](../../docs/manual/src/performance.md#memory).

- **Database size (a, b).** At 16 threads. `megablast` ran as in §1; on the protein databases, 100 human proteins ran with `blastp -evalue 1e-3` and 100 human cDNAs with `blastx -evalue 1e-5 -max_target_seqs 5`. Database subsets are nested: 8,874 to 1,135,884 sequences of `ref_prok_rep_genomes`, 303,153 to 38,840,027 of UniRef50. Medians of 1 to 3 runs. On `core_nt`, 312 MiB of BLAST+'s 245 GiB is not mapped files (LOSAT: 352 MiB of 393 MiB). Of the seven `tblastn` and `tblastx` searches in `named_dbs.tsv`, six are in Figure 7; BLAST+ did not finish the other (§7). In these two modes LOSAT's memory grows with the database: `tblastn` with 20 human proteins from 19.0 MiB on *E. coli* to 1.2 GiB on GRCh38 (BLAST+: 77.0 MiB to 6.2 GiB), and `tblastx` with 20 *D. melanogaster* cDNAs from 40.5 MiB on *E. coli* to 2.8 GiB on the zebrafish genome.
- **Queries (c, d).** Each set begins with the next smaller one: 1,000 to 10,000,000 reads of 150 nt (SRA run DRR1003646), `blastn -task megablast` against RefSeq 16S rRNA; 10 to 10,000 human proteins, `blastp -evalue 1e-3` against `swissprot`. Medians of 1 to 3 runs.
- **Threads (e, f).** Commands as in §1; medians of three runs, except BLAST+ `tblastn` at 2, 4 and 8 threads (one run). Other programs ran on the same 32-core processor during many runs: up to 28 cores were busy at 1 thread, 19 at 2, 23 at 4 and 18 at 8 (the run's own included). The runs at 16 threads had it to themselves. LOSAT's output was the same as BLAST+'s in every search of Figure 3.

## 4. Against DIAMOND, MMseqs2, and vsearch (Figure 4)

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/fig4_vs_heuristics_dark.png">
    <img alt="LOSAT, BLAST+, DIAMOND, MMseqs2, and vsearch on SCOPe40, UniRef50, and SILVA 144" src="figures/fig4_vs_heuristics.png" width="100%">
  </picture>
</p>

**Figure 4.** LOSAT `6739af03d` (orange circles), BLAST+ 2.17.0 (grey squares), DIAMOND 2.2.9 (blue triangles), MMseqs2 20.ae60e (purple diamonds) and vsearch 2.32.0 (green crosses). **a**, SCOPe40, 32 threads: more sensitive (AUC1) to the right, faster per query upwards. Dotted lines join LOSAT to BLAST+ in the same mode. Runs used 10,000 queries or the number in brackets; dashed arrows start at the same setting's result for 10,000. **b**, UniRef50, 32 threads: time, and memory and hits found as shares of BLAST+ `blastp`'s, for 100 queries (open) and 1,000 (filled). **c**, SILVA 144, 16 threads: time and memory, better to the left.

Tables: [`snapshot/scop_auc1.tsv`](snapshot/scop_auc1.tsv), [`snapshot/vs_heuristics_uniref50.tsv`](snapshot/vs_heuristics_uniref50.tsv), [`snapshot/vs_heuristics_silva.tsv`](snapshot/vs_heuristics_silva.tsv). Summary: [LOSAT or a faster aligner](../../docs/manual/src/performance.md#losat-or-a-faster-aligner).

- **SCOPe40 (a).** Queries, database, options and scoring follow [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) ([data](https://doi.org/10.6084/m9.figshare.c.5053112.v1), CC BY 4.0). AUC1 is the share of a query's family found before the first hit from another fold, averaged over queries. BLAST+, DIAMOND and MMseqs2 were timed on 25–26 November 2026 and LOSAT on 21 December 2026, one run each on the same processor. BLAST+ and LOSAT ran 10,000 queries, the others up to 1,708,356, so small AUC1 differences mean nothing. LOSAT's output was the same as BLAST+'s in both modes.
- **UniRef50 (b).** `blastp -evalue 1e-3`; medians of 3 runs for 100 queries, 1 run for 1,000. BLAST+'s runs with 1,000 queries are from 14 October 2026; its times for the 100 queries then and now differ by less than 0.1%. The share of hits leaves out queries that reach the default `-max_target_seqs` of 500. Building databases and indexes is not timed. LOSAT's output was the same as BLAST+'s in both modes.
- **SILVA 144 (c).** Reads: `blastn -task megablast -evalue 0.001 -max_target_seqs 10`, 2 runs. Amplicons: `blastn` as in §1, 3 runs for 1,000 and, for 10,000, one run of LOSAT and two of BLAST+; 3 runs of `vsearch --usearch_global --id 0.8 --query_cov 0.8 --strand both --maxaccepts 10 --maxrejects 0` (1,000 amplicons), which found 56% of BLAST+'s hits. LOSAT's output was the same as BLAST+'s in all three searches.

## 5. WebAssembly (Figure 5)

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/fig5_webassembly_dark.png">
    <img alt="Wall time and peak memory of native LOSAT, WebAssembly LOSAT, and BLAST+" src="figures/fig5_webassembly.png" width="100%">
  </picture>
</p>

**Figure 5.** Time and peak memory of LOSAT in WebAssembly (`wasm32-wasip1-threads` in Node.js, teal triangles), native LOSAT (orange circles), both build `6739af03d`, and native BLAST+ 2.17.0 (grey diamonds) in 9 searches of Figure 1; better to the left. **a**, Time at 16 threads and **b**, at 1 thread, with WebAssembly's speed as a percentage of native LOSAT's. **c**, Peak memory at 16 threads.

Table: [`snapshot/webassembly.tsv`](snapshot/webassembly.tsv). Summary: [WebAssembly](../../docs/manual/src/performance.md#webassembly).

- **Runs.** Medians of three at 1 and 16 threads; `psiblast`, `rpsblast` and `rpstblastn` were not run as WebAssembly. Native LOSAT and the threaded build took turns on the same cores; the serial build (`wasm32-wasip1`) is only in the table.
- **BLAST+.** Its times and memory are Figure 1's where native LOSAT's time was within 2% of its time there (`suite_a_same_run` in the column `ncbi_source`); the other searches were timed again (`g1_runs`).

## 6. From v0.1.0 to v0.2.0 (Figure 6)

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/fig6_v01_to_v02_dark.png">
    <img alt="Wall time and peak memory of LOSAT v0.1.0, BLAST+, and LOSAT v0.2.0" src="figures/fig6_v01_to_v02.png" width="100%">
  </picture>
</p>

**Figure 6.** Time and peak memory of LOSAT v0.1.0, BLAST+ 2.17.0 and LOSAT v0.2.0 (`6739af03d`) in four searches at 16 threads, one line per search. Both LOSAT versions ran with `-subject` and BLAST+ with `-db`. **a**, Time and **b**, peak memory, both on log scales; lower is better. Labels on the right give v0.2.0's value and, in parentheses, its speedup over v0.1.0 or share of v0.1.0's memory. Asterisks mark v0.1.0 outputs that differed from BLAST+'s (`tblastx`, `megablast`).

Table: [`snapshot/generations.tsv`](snapshot/generations.tsv). Summary: [Speed and memory since v0.1.0](../../docs/manual/src/from-losat-v0-1.md#speed-and-memory-since-v010).

- **Runs and inputs.** Medians of 3 runs at 16 threads; `tblastx`: one run. `blastn -task blastn`: 31,168 *D. melanogaster* cDNAs against 3 Mb of chromosome 2L. `blastn -task megablast`: 100 16S rRNA genes against 28,036 RefSeq 16S rRNAs. `blastp -evalue 0.001`: 3,000 human against 6,600 *S. cerevisiae* proteins. `tblastx -query_gencode 4 -db_gencode 4`: three *Candidatus* genomes (`AP027131`, `AP027132`, `AP027133`) against three, two of them the same (`AP027133`, `AP027078`, `AP027131`); 1.9 Mb each.
- **Output and BLAST+ baseline.** With `-subject`, BLAST+ runs on one thread and its `tblastx` translates the subject with code 1, so Figure 6 plots BLAST+'s `-db` times and peak memory (without the time to build the database). In `tblastx`, LOSAT v0.2.0 peaked at 556 MiB, below BLAST+ `-db`'s 728 MiB (76%, the plotted point, same output), but above 1-thread BLAST+ `-subject`'s 280 MiB (199%, different output); the other three modes stayed below both BLAST+ forms. v0.2.0's output was the same as BLAST+'s in all four searches (`tblastx`: BLAST+ with `-db`; the others: with `-subject`). v0.1.0's differed in `tblastx`, `megablast`.

## 7. Many searches per mode, and read identity (Figure 7)

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/fig7_distribution_dark.png">
    <img alt="Per-mode speedup and memory distributions and read-identity sweep for LOSAT versus BLAST+" src="figures/fig7_distribution.png" width="100%">
  </picture>
</p>

**Figure 7.** Speedup and memory of LOSAT `6739af03d` compared with BLAST+ 2.17.0 in 126 searches at 16 threads, grouped by mode. **a**, Speedup and **b**, LOSAT's share of BLAST+'s peak memory. Each circle is one search, coloured by kind of query and sized by database; the diamond is the mode's search in Figure 1, the grey bar the middle half of the searches, and the tick the median. **c**, Speedup for simulated reads 70% to 100% identical to the searched genome, one line per mode; the level dashed line at `1×` is BLAST+'s speed.

Tables: [`snapshot/search_cases.tsv`](snapshot/search_cases.tsv), [`snapshot/identity_sweep.tsv`](snapshot/identity_sweep.tsv), [`snapshot/named_dbs.tsv`](snapshot/named_dbs.tsv). Summary: [Many searches, one mode at a time](../../docs/manual/src/performance.md#many-searches-one-mode-at-a-time).

- **Searches (a, b).** 126 warm searches with `-mt_mode 0`, medians of 1 to 3 runs. LOSAT was slower than BLAST+ in one: `rpstblastn` of a single 300-kb genome segment against CDD (LOSAT 41.6 s, BLAST+ 23.1 s; 0.6×). It used more memory in two, both against Swiss-Prot: `blastp` of 10,000 proteins (LOSAT 2.0 GiB, BLAST+ 1.3 GiB; 153%) and `blastp-fast` of 23,879 proteins (LOSAT 3.1 GiB, BLAST+ 1.0 GiB; 301%). Not plotted, but in `search_cases.tsv`: other thread counts, searches measured twice, `-mt_mode 1`, cold cache, four `-subject` searches (one of them, `tblastx` with `-db_gencode 4`, peaked above 1-thread BLAST+ at 571 against 279 MiB, 204%; next bullet), and one that BLAST+ did not finish: `tblastx` of 20 *D. melanogaster* cDNAs against the zebrafish genome, stopped after 12.4 hours (44,470 s); LOSAT took 62.0 s and 2.8 GiB.
- **Output and `-subject`.** LOSAT's output was the same as BLAST+'s in every plotted search. BLAST+ runs `-subject` searches on one thread; LOSAT with 16, and with the same output, was 21× faster in `blastn -task blastn` of *E. coli* MG1655 against Sakai, with 41% (1/2.5) of BLAST+'s memory, 46× faster in `blastp` of 3,000 human against 6,600 yeast proteins, with 33% (1/3.1), and 17× faster in `tblastx` of 10 phages, with 44% (1/2.3). In the fourth `-subject` search, `tblastx` of three 1.9-Mb *Candidatus* genomes against three with `-query_gencode 4 -db_gencode 4` (build `6739af03d`, one run each), LOSAT at 16 threads took 4.61 s and 571 MiB against 1-thread BLAST+'s 1,561 s and 279 MiB (204%); the outputs differ on purpose (199,377 rows against BLAST+'s 173,546), because BLAST+ translates the subject with code 1 ([Differences](../../docs/manual/src/differences.md#a-local--subject-search-of-tblastx-and-tblastn-uses--db_gencode)). With `-db`, which writes LOSAT's output, BLAST+ took 3,005 s and 728 MiB (`generations.tsv`).
- **Read identity (c).** Each of the 21 points is a search with 2,000 simulated 250-nt reads against *E. coli* MG1655 (`-evalue 1e-5 -max_target_seqs 5`) in `megablast`, `dc-megablast`, `blastn`. LOSAT was faster than BLAST+ and wrote the same output at every point.

## Reproducing the tables and figures

The raw logs are not in this repository. From its root:

```bash
python3 -I benchmarks/v0.2.0/scripts/build_snapshot.py --tier1-only \
  --losat-commit <40-hex sha> --manifest <MANIFEST.tsv> \
  --tier1 <label=path> --suite-e <label=path> \
  --subset-builds <path> --scop-tsv <path> --scop-sha256 <sha256 of that file>
python3 -I benchmarks/v0.2.0/scripts/render_figures.py
python3 scripts/check_manual_links.py docs/manual/src --repo-root . --check-figure-sync
```

`--tier1` and `--suite-e` can be repeated; `build_snapshot.py --help` lists all inputs. The PNGs are byte-identical with Matplotlib 3.10.3, NumPy 2.2.5 and the Lato font. `render_figures.py` writes 14 PNGs (seven figures, light and dark) to `figures/` and copies them to `docs/manual/src/images/`.

[All benchmark sets](../README.md)
