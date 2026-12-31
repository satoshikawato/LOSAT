# LOSAT v0.2.0 benchmarks

Inputs, options, runs and results behind seven figures that compare LOSAT `6739af03d` with NCBI BLAST+ 2.17.0. Folded tables below the figures give the values that the figures leave out. The values here and on the manual's [speed and memory page](../../docs/manual/src/performance.md) come from the tables in [`snapshot/`](snapshot/), as do the figures; only the Node.js memory floor and the small searches of §5 are from another build and are not in `snapshot/`.

## How to read the numbers

- **Speedup and memory share.** Speedup is BLAST+'s wall time divided by LOSAT's (above `1×`: LOSAT faster). Memory share is LOSAT's peak memory as a percentage and fraction (`1/N`) of BLAST+'s. The baseline is LOSAT v0.1.0 in Figure 6 and BLAST+ `blastp` in Figure 4.
- **Mapped pages and cache.** Peak memory is the largest resident memory (`max RSS`). BLAST+ maps database files with `mmap`, so this includes database pages the system can drop. Private memory (`RssAnon`), which the system cannot drop, is in the tables of Figures 1 to 4 and Figure 7, and is plotted directly in Figures 3 and 7**h**. Across the 126 searches of Figure 1, LOSAT's median share of BLAST+'s memory is 22% (1/4.6) by peak memory (above BLAST+ in 2 searches) and 66% (1/1.5) by private memory (above BLAST+ in 34). Figure 7 tests both programs under hard memory limits. Before "warm" runs the database was loaded into the page cache; before "cold" runs its pages were dropped from it.
- **Runs and output checks.** Values are medians; each section gives the runs. "Same output" means identical SHA-256 checksums, apart from the version line.

## Builds and machine

| | |
| --- | --- |
| LOSAT | v0.2.0, commit `6739af03d`, in all seven figures ([`snapshot/metadata.json`](snapshot/metadata.json) records the build and the SHA-256 of every input table). |
| Baselines | NCBI BLAST+ 2.17.0, NCBI `rpsbproc` 0.5.1, DIAMOND 2.2.9, MMseqs2 20.ae60e, vsearch 2.32.0, and LOSAT v0.1.0 (Figure 6). |
| Machine | Two Intel Xeon Gold 6338 processors (2.00 GHz, 64 physical cores, 2 NUMA nodes), Linux. Runs were pinned to cores and memory of one NUMA node with `numactl`, and the programs took turns on the same cores (exceptions: §1, §3 to §5, and §7). |

The [v0.2.0 release record](../../docs/release/v0.2.0.md) quotes other runs ([set J](../../docs/evidence/release_v020/J/README.md) and, for large databases, earlier development builds), so its numbers differ.

## 1. The 12 search modes and the utilities (Figure 1)

Each mode has one standard search, with these options, `-outfmt 6` and `-num_threads 1` or `16`. For example: `blastp -task blastp -query hsap_q250.faa -db swissprot -evalue 1e-3 -outfmt 6 -num_threads 16`; LOSAT ran the same with `losat` in front. File names, sizes and SHA-256 digests are in [`snapshot/inputs.tsv`](snapshot/inputs.tsv).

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
    <img alt="Speedup and peak memory of LOSAT versus BLAST+ in 126 searches grouped by mode, and in makeblastdb and rpsbproc" src="figures/fig1_suite_overview.png" width="100%">
  </picture>
</p>

**Figure 1.** Speed and peak memory of LOSAT `6739af03d` compared with BLAST+ 2.17.0 in 126 searches at 16 threads, grouped by mode (number of searches in parentheses), and in `makeblastdb` and `rpsbproc` at 1 thread. **a**, Speedup, faster to the right; the line at `1×` is BLAST+'s speed. **b**, LOSAT's peak memory as a share of BLAST+'s, the line at 100%. A point is one search and the tick the mode's median, also written on the right; the utilities' rows give their own value there. Values beside points mark the search that was slower than BLAST+ and the two that used more memory.

Tables: [`snapshot/search_cases.tsv`](snapshot/search_cases.tsv), [`snapshot/standard_workloads.tsv`](snapshot/standard_workloads.tsv), [`snapshot/utilities.tsv`](snapshot/utilities.tsv), [`snapshot/identity_sweep.tsv`](snapshot/identity_sweep.tsv), [`snapshot/named_dbs.tsv`](snapshot/named_dbs.tsv). Summary: [Speed and memory by program](../../docs/manual/src/performance.md#speed-and-memory-by-program), [Many searches, one mode at a time](../../docs/manual/src/performance.md#many-searches-one-mode-at-a-time).

<details>
<summary>The 12 standard searches at 1 and 16 threads, and the utilities at 1 thread</summary>

| Search | 1 thread: LOSAT / BLAST+ | Speedup | 16 threads: LOSAT / BLAST+ | Speedup | Peak memory, 16 threads: LOSAT / BLAST+ | Share of BLAST+'s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `megablast` | 478 / 824 s | 1.7× | 29.1 / 47.5 s | 1.6× | 364 MiB / 25 GiB | 1.4% (1/70) |
| `dc-megablast` | 229 / 1,175 s | 5.1× | 31.7 / 120 s | 3.8× | 2.5 GiB / 2.8 GiB | 87% (1/1.2) |
| `blastn` | 655 / 1,506 s | 2.3× | 41.7 / 98.7 s | 2.4× | 45.4 MiB / 440 MiB | 10% (1/9.7) |
| `blastn-short` | 624 / 698 s | 1.1× | 39.9 / 59.9 s | 1.5× | 813 MiB / 1.5 GiB | 52% (1/1.9) |
| `blastp` | 321 / 938 s | 2.9× | 20.2 / 67.6 s | 3.3× | 123 MiB / 476 MiB | 26% (1/3.9) |
| `blastp-fast` | 206 / 895 s | 4.3× | 13.2 / 58.8 s | 4.4× | 310 MiB / 800 MiB | 39% (1/2.6) |
| `blastx` | 793 / 1,964 s | 2.5× | 48.9 / 126 s | 2.6× | 56.0 MiB / 324 MiB | 17% (1/5.8) |
| `tblastn` | 529 / 11,731 s | 22× | 33.7 / 2,876 s | 85× | 2.0 GiB / 7.0 GiB | 29% (1/3.4) |
| `tblastx` | 71.7 / 144 s | 2.0× | 5.06 / 9.74 s | 1.9× | 31.2 MiB / 102 MiB | 31% (1/3.3) |
| `psiblast` | 553 / 778 s | 1.4× | 49.0 / 71.9 s | 1.5× | 35.8 MiB / 417 MiB | 8.6% (1/12) |
| `rpsblast` | 440 / 614 s | 1.4× | 31.3 / 88.2 s | 2.8× | 287 MiB / 2.0 GiB | 14% (1/7.0) |
| `rpstblastn` | 253 / 294 s | 1.2× | 15.4 / 40.6 s | 2.6× | 229 MiB / 1.9 GiB | 12% (1/8.3) |

| Utility and input | LOSAT / NCBI | Speedup | Peak memory: LOSAT / NCBI | Share of NCBI's |
| --- | ---: | ---: | ---: | ---: |
| `makeblastdb`, 28,036 16S rRNAs | 0.22 / 0.92 s | 4.1× | 11.0 MiB / 58.1 MiB | 19% (1/5.3) |
| `makeblastdb`, GRCh38 (194 sequences, 3.1 Gb) | 6.16 / 37.1 s | 6.0× | 192 MiB / 1,021 MiB | 19% (1/5.3) |
| `makeblastdb`, 575,748 Swiss-Prot proteins | 2.72 / 10.4 s | 3.8× | 45.0 MiB / 133 MiB | 34% (1/3.0) |
| `makeblastdb`, 38.8 million UniRef50 proteins | 66.3 / 586 s | 8.8× | 452 MiB / 711 MiB | 64% (1/1.6) |
| `rpsbproc`, `rpsblast` XML of 4,300 *E. coli* proteins against CDD | 0.84 / 2.72 s | 3.2× | 61.0 MiB / 331 MiB | 18% (1/5.4) |

</details>

<details>
<summary>Speedup over BLAST+ by read identity (16 threads)</summary>

| Read identity | 70% | 75% | 80% | 85% | 90% | 95% | 100% |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `megablast` | 10× | 8.8× | 9.4× | 10× | 11× | 10× | 11× |
| `dc-megablast` | 13× | 15× | 17× | 17× | 17× | 18× | 21× |
| `blastn` | 15× | 15× | 16× | 17× | 19× | 21× | 23× |

Each value is one search with 2,000 simulated 250-nt reads against *E. coli* MG1655 (`-evalue 1e-5 -max_target_seqs 5`). LOSAT's peak memory was 30% (1/3.3) to 50% (1/2.0) of BLAST+'s (private memory: 49% (1/2.0) to 77% (1/1.3)), and its output was the same as BLAST+'s in all 21.

</details>

- **Standard searches.** Medians of 3 runs, at 16 threads among the points of Figure 1; other programs used the same processor during many 1-thread runs (§3). LOSAT's output was the same as BLAST+'s in all 24 searches, and the same at 1 and 16 threads.
- **Utilities.** Runs: 3, but 2 for `makeblastdb` (GRCh38) and 1 for `makeblastdb` (UniRef50). `makeblastdb` ran with `-dbtype nucl` or `prot` and, except for UniRef50, `-parse_seqids`; `rpsbproc` with `-t both -m rep -f`. `rpsbproc` wrote the same report as NCBI's; `makeblastdb` databases were not compared.
- **All searches.** 126 warm searches with `-mt_mode 0`, medians of 1 to 3 runs. LOSAT was slower than BLAST+ in one: `rpstblastn` of a single 300-kb genome segment against CDD (LOSAT 41.6 s, BLAST+ 23.1 s; 0.6×). By peak memory it used more in two, both against Swiss-Prot: `blastp` of 10,000 proteins (LOSAT 2.0 GiB, BLAST+ 1.3 GiB; 153%; private memory 2.0 GiB against 972 MiB, 213%) and `blastp-fast` of 23,879 proteins (LOSAT 3.1 GiB, BLAST+ 1.0 GiB; 301%; private memory 3.1 GiB against 667 MiB, 469%). Not plotted, but in `search_cases.tsv`: other thread counts, searches measured twice, `-mt_mode 1`, cold cache, four `-subject` searches (one of them, `tblastx` with `-db_gencode 4`, peaked above 1-thread BLAST+ at 571 against 279 MiB, 204%; next bullet), and one that BLAST+ did not finish: `tblastx` of 20 *D. melanogaster* cDNAs against the zebrafish genome, stopped after 12.4 hours (44,470 s); LOSAT took 62.0 s and 2.8 GiB.
- **Output and `-subject`.** LOSAT's output was the same as BLAST+'s in every plotted search. BLAST+ runs `-subject` searches on one thread; LOSAT with 16, and with the same output, was 21× faster in `blastn -task blastn` of *E. coli* MG1655 against Sakai, with 41% (1/2.5) of BLAST+'s memory, 46× faster in `blastp` of 3,000 human against 6,600 yeast proteins, with 33% (1/3.1), and 17× faster in `tblastx` of 10 phages, with 44% (1/2.3). In the fourth `-subject` search, `tblastx` of three 1.9-Mb *Candidatus* genomes against three with `-query_gencode 4 -db_gencode 4` (build `6739af03d`, one run each), LOSAT at 16 threads took 4.61 s and 571 MiB against 1-thread BLAST+'s 1,561 s and 279 MiB (204%); the outputs differ on purpose (199,377 rows against BLAST+'s 173,546), because BLAST+ translates the subject with code 1 ([Differences](../../docs/manual/src/differences.md#a-local--subject-search-of-tblastx-and-tblastn-uses--db_gencode)). With `-db`, which writes LOSAT's output, BLAST+ took 3,005 s and 728 MiB (`generations.tsv`).

## 2. Published tools end to end (Figure 2)

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/fig2_real_pipelines_dark.png">
    <img alt="Run time and peak memory of published tools with LOSAT as a share of the same runs with BLAST+" src="figures/fig2_real_pipelines.png" width="100%">
  </picture>
</p>

**Figure 2.** Time and peak memory of 14 published tools in 21 complete runs with LOSAT `6739af03d`, as a share of the same runs with BLAST+ 2.17.0. **a**, Time of the whole run: the grey bar is the BLAST+ run (100%); in the LOSAT run's bar, the right part (strong orange) is time inside BLAST calls and the left part (muted) the rest of the tool. Beside it stand the speedup and both times, BLAST+ → LOSAT. **b**, Peak memory; the line at 100% is the BLAST+ run's. Tools in bold ran on full-size data, the others on their own test data.

Table: [`snapshot/whole_tool.tsv`](snapshot/whole_tool.tsv). Summary: [Inside published tools](../../docs/manual/src/performance.md#inside-published-tools).

<details>
<summary>The 21 runs: BLAST calls, times, BLAST step and memory</summary>

| Tool and data | Program, threads | BLAST+ search calls (time each) | Whole run: LOSAT / BLAST+ | Speedup | BLAST step | Time in BLAST | Peak memory: LOSAT / BLAST+ | Share of BLAST+'s | Peak in a BLAST call: LOSAT / BLAST+ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| **AMRFinderPlus (full E. coli)** | `blastx`, 16 | 16 (15.0 s) | 1.38 / 28.7 s | 21× | 30× | 98% | 482 MiB / 1.6 GiB | 30% (1/3.4) | yes / yes |
| AMRFinderPlus (test DNA) | `blastx`, 16 | 1 (2.15 s) | 0.81 / 2.47 s | 3.0× | 3.9× | 87% | 88.8 MiB / 164 MiB | 54% (1/1.8) | yes / yes |
| **OrthoFinder (3 eukaryotes)** | `blastp`, 16 | 12 (77.3 s) | 68.4 / 205 s | 3.0× | 3.7× | 91% | 1.5 GiB / 1.5 GiB | 99.9% | no / no |
| Kaptive (2 Klebsiella) | mixed, 16 | 6 (3.32 s) | 9.02 / 22.1 s | 2.4× | 2.8× | 90% | 190 MiB / 298 MiB | 64% (1/1.6) | yes / yes |
| mlst (3 test genomes) | `blastn`, 16 | 3 (0.53 s) | 1.08 / 2.31 s | 2.1× | – | 68% | 92.9 MiB / 212 MiB | 44% (1/2.3) | yes / yes |
| AMRFinderPlus (test prot) | `blastp`, 16 | 1 (1.84 s) | 1.37 / 2.89 s | 2.1× | 5.2× | 64% | 90.5 MiB / 130 MiB | 70% (1/1.4) | no / yes |
| ABRicate (9 DBs) | `blastn`, 8 | 18 (0.77 s) | 8.19 / 16.6 s | 2.0× | – | 83% | 63.7 MiB / 137 MiB | 47% (1/2.1) | yes / yes |
| ABRicate (ncbi DB) | `blastn`, 8 | 2 (0.94 s) | 1.12 / 2.24 s | 2.0× | – | 84% | 50.2 MiB / 133 MiB | 38% (1/2.6) | yes / yes |
| Biopython (blastx + XML) | `blastx`, 1 | 1 (10.8 s) | 6.06 / 11.1 s | 1.8× | 1.9× | 97% | 54.7 MiB / 311 MiB | 18% (1/5.7) | yes / yes |
| pyani ANIb (4 genomes) | `blastn`, 12 | 16 (41.6 s) | 54.7 / 94.7 s | 1.7× | 2.5× | 72% | 15 GiB / 17 GiB | 93% (1/1.1) | yes / yes |
| MOB-suite (mob_recon) | `blastn`, 16 | 8 (1.87 s) | 14.3 / 24.3 s | 1.7× | 3.0× | 61% | 549 MiB / 1.1 GiB | 49% (1/2.0) | no / yes |
| **mlst (4 E. coli genomes)** | `blastn`, 16 | 4 (1.74 s) | 6.15 / 10.3 s | 1.7× | 2.7× | 68% | 148 MiB / 290 MiB | 51% (1/2.0) | yes / yes |
| **Prokka (E. coli MG1655)** | `blastp`, 16 | 99 (5.98 s) | 49.1 / 74.7 s | 1.5× | 2.7× | 53% | 1.6 GiB / 1.6 GiB | 100.4% | no / no |
| OrthoFinder (ExampleData) | `blastp`, 16 | 20 (4.72 s) | 13.4 / 19.9 s | 1.5× | 2.9× | 47% | 1.3 GiB / 1.4 GiB | 91% (1/1.1) | no / yes |
| SISTR (Salmonella 00_0163) | `blastn`, 16 | 6 (0.76 s) | 7.76 / 10.5 s | 1.3× | – | 44% | 1.1 GiB / 1.2 GiB | 91% (1/1.1) | yes / yes |
| ECTyper (E. coli Sakai) | `blastn`, 16 | 2 (2.15 s) | 6.81 / 8.95 s | 1.3× | 1.9× | 48% | 2.0 GiB / 2.1 GiB | 98% (1/1.02) | no / no |
| ViPTreeGen (Begomovirus 40) | `tblastx`, 16 | 41 (0.12 s) | 4.60 / 5.04 s | 1.1× | – | 9.2% | 294 MiB / 988 MiB | 30% (1/3.4) | no / yes |
| ViPTreeGen (ssDNA 8) | `tblastx`, 16 | 9 (0.09 s) | 3.87 / 4.09 s | 1.1× | – | 4.5% | 260 MiB / 423 MiB | 61% (1/1.6) | no / yes |
| **BUSCO (S. cerevisiae R64)** | `tblastn`, 16 | 3 (2.91 s) | 339 / 348 s | 1.03× | 3.6× | 2.5% | 4.3 GiB / 4.4 GiB | 99% (1/1.01) | no / no |
| Easyfig (E. coli phage ex2) | `blastn`, 1 | 1 (0.08 s) | 3.91 / 3.98 s | 1.02× | – | 2.1% | 62.2 MiB / 96.1 MiB | 65% (1/1.5) | no / yes |
| BUSCO (test eukaryota) | `tblastn`, 16 | 3 (0.27 s) | 38.9 / 39.6 s | 1.02× | – | 2.0% | 1.7 GiB / 1.7 GiB | 99.8% | no / no |

Bold: full-size data. Time in BLAST: share of the BLAST+ run during which at least one BLAST process ran. BLAST step: speedup of that time, given where BLAST+ took 1 s or more per search call. Peak in a BLAST call: whether the peak memory fell inside a BLAST call in at least half of the runs.

</details>

- **Runs.** 5 of 21 runs used full-size data, the rest each tool's test data. Medians of 3 runs (BUSCO on *S. cerevisiae*: 1). Below 1 s per BLAST+ call, start-up time dominates, so the table gives no BLAST-step speedup.
- **Memory.** Whole-tool peak memory is the resident memory summed over the tool's processes, sampled at most 0.2 s apart (`*_tree_rss_mib` in `whole_tool.tsv`), so pages shared by forked processes are counted once per process (§7 gives the kernel's count). It was lower with LOSAT in every run except Prokka (E. coli MG1655), at 100.4% of BLAST+'s. By private memory (`*_tree_anon_mib`), the median share across the 21 runs was 94% (1/1.1) against 64% (1/1.6) by peak memory, because BLAST+'s peak includes the database pages it maps (LOSAT was slightly above BLAST+ in Prokka at 102% and OrthoFinder ExampleData at 100.1%).
- **Output.** The tools' result files were the same in all 21 runs after masking: in OrthoFinder the dated results folder, the date line and the numbering and order of orthogroups; in BUSCO the version line, work-folder paths and time stamps; in ABRicate and mlst the input path in column 1; in Prokka dates and work-folder paths; in Biopython the BLAST version tag of the XML; and in Easyfig, ECTyper, Kaptive, MOB-suite, pyani ANIb, SISTR and ViPTreeGen work-folder paths. Nothing was masked in AMRFinderPlus.
- The BLAST steps of 28 tools, compared with development builds, are in [this table](https://github.com/satoshikawato/LOSAT/blob/ba5e3891d8/benchmarks/v0.2.0/snapshot/downstream_tools.tsv).

## 3. Database size, query volume, and threads (Figure 3)

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/fig3_scaling_dark.png">
    <img alt="LOSAT and BLAST+ wall time and peak memory across database size, number of queries, and threads" src="figures/fig3_scaling.png" width="100%">
  </picture>
</p>

**Figure 3.** Wall time (top) and peak memory (bottom) of LOSAT `6739af03d` (orange, filled) and BLAST+ 2.17.0 (grey, open, dashed), warm, on log scales. In the memory panels, points and lines show private memory (`RssAnon`), which the system cannot drop, and the band above them reaches up to peak memory (`max RSS`); for BLAST+ the band is mostly database pages that it maps and the system can drop. **a**, Database size at 16 threads: lines join parts of one database, from 1/128 to all of it, `ref_prok_rep_genomes` in `megablast` (circles) and UniRef50 in `blastp` (diamonds); `core_nt` in `megablast` is a database of its own. **b**, Number of queries at 16 threads in the same two modes. **c**, 1 to 16 threads in `blastp` and `tblastn` (triangles).

Tables: [`snapshot/db_subsets.tsv`](snapshot/db_subsets.tsv), [`snapshot/named_dbs.tsv`](snapshot/named_dbs.tsv), [`snapshot/query_volume.tsv`](snapshot/query_volume.tsv), [`snapshot/thread_scaling.tsv`](snapshot/thread_scaling.tsv). Summary: [Threads](../../docs/manual/src/performance.md#threads), [Memory](../../docs/manual/src/performance.md#memory).

<details>
<summary>Named databases, warm and cold cache (16 threads)</summary>

| Mode | Database | Size | Cache | LOSAT / BLAST+ | Speedup | Peak memory: LOSAT / BLAST+ | Share of BLAST+'s |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: |
| `megablast` | `abr_genes` | 158 kB | warm | 0.08 / 0.71 s | 8.6× | 109 MiB / 186 MiB | 59% (1/1.7) |
| `megablast` | RefSeq 16S rRNA | 15 MB | warm | 0.32 / 1.11 s | 3.4× | 136 MiB / 183 MiB | 74% (1/1.3) |
| `megablast` | SILVA 144 NR99 | 570 MB | warm | 4.99 / 9.12 s | 1.8× | 127 MiB / 515 MiB | 25% (1/4.0) |
| `megablast` | `ref_prok_rep_genomes` | 27 GB | warm | 29.9 / 48.6 s | 1.6× | 359 MiB / 25 GiB | 1.4% (1/71) |
| `megablast` | `ref_prok_rep_genomes` | 27 GB | cold | 41.3 / 87.0 s | 2.1× | 352 MiB / 25 GiB | 1.4% (1/73) |
| `megablast` | `core_nt` | 319 GB | warm | 416 / 697 s | 1.7× | 393 MiB / 245 GiB | 0.16% (1/638) |
| `megablast` | `core_nt` | 319 GB | cold | 461 / 757 s | 1.6× | 394 MiB / 245 GiB | 0.16% (1/636) |
| `blastp` | *S. cerevisiae* proteins | 6.4 MB | warm | 0.22 / 0.83 s | 3.7× | 20.0 MiB / 73.0 MiB | 27% (1/3.6) |
| `blastp` | *D. melanogaster* proteins | 30 MB | warm | 1.57 / 7.75 s | 4.9× | 38.1 MiB / 129 MiB | 29% (1/3.4) |
| `blastp` | `swissprot` | 366 MB | warm | 9.07 / 28.9 s | 3.2× | 69.0 MiB / 456 MiB | 15% (1/6.6) |
| `blastp` | UniRef50 | 20 GB | warm | 628 / 1,793 s | 2.9× | 96.5 MiB / 13 GiB | 0.70% (1/142) |
| `blastx` | *S. cerevisiae* proteins | 6.4 MB | warm | 0.29 / 1.53 s | 5.3× | 29.0 MiB / 74.5 MiB | 39% (1/2.6) |
| `blastx` | *D. melanogaster* proteins | 30 MB | warm | 2.18 / 7.76 s | 3.6× | 34.0 MiB / 96.7 MiB | 35% (1/2.8) |
| `blastx` | `swissprot` | 366 MB | warm | 17.5 / 44.6 s | 2.6× | 46.0 MiB / 297 MiB | 15% (1/6.5) |
| `blastx` | UniRef50 | 20 GB | warm | 1,222 / 3,041 s | 2.5× | 97.4 MiB / 12 GiB | 0.81% (1/123) |
| `tblastn` | *E. coli* MG1655 genome | 1.2 MB | warm | 0.06 / 0.70 s | 12× | 19.0 MiB / 77.0 MiB | 25% (1/4.1) |
| `tblastn` | *D. melanogaster* genome | 36 MB | warm | 0.59 / 4.51 s | 7.6× | 138 MiB / 367 MiB | 38% (1/2.7) |
| `tblastn` | Zebrafish genome | 344 MB | warm | 4.35 / 16.9 s | 3.9× | 385 MiB / 2.2 GiB | 17% (1/5.7) |
| `tblastn` | Human genome GRCh38 | 775 MB | warm | 11.8 / 2,112 s | 178× | 1.2 GiB / 6.2 GiB | 19% (1/5.2) |
| `tblastx` | *E. coli* MG1655 genome | 1.2 MB | warm | 0.56 / 7.12 s | 13× | 40.5 MiB / 105 MiB | 38% (1/2.6) |
| `tblastx` | *D. melanogaster* genome | 36 MB | warm | 8.12 / 101 s | 12× | 497 MiB / 889 MiB | 56% (1/1.8) |
| `tblastx` | Zebrafish genome | 344 MB | warm | 62.0 s / stopped after 12.4 h, not finished | – | 2.8 GiB / – | – |

</details>

<details>
<summary>`blastx` against parts of UniRef50 (16 threads, warm)</summary>

| Part of UniRef50 | Size | LOSAT / BLAST+ | Speedup | Peak memory: LOSAT / BLAST+ | Share of BLAST+'s |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1/128 | 157 MB | 9.73 / 26.3 s | 2.7× | 42.5 MiB / 180 MiB | 24% (1/4.2) |
| 1/64 | 315 MB | 19.5 / 50.8 s | 2.6× | 46.0 MiB / 283 MiB | 16% (1/6.2) |
| 1/32 | 630 MB | 38.7 / 99.4 s | 2.6× | 50.0 MiB / 482 MiB | 10% (1/9.6) |
| 1/16 | 1.3 GB | 77.2 / 196 s | 2.5× | 58.0 MiB / 869 MiB | 6.7% (1/15) |
| 1/8 | 2.5 GB | 154 / 403 s | 2.6× | 66.1 MiB / 1.6 GiB | 4.1% (1/25) |
| 1/4 | 5.0 GB | 307 / 797 s | 2.6× | 69.3 MiB / 3.0 GiB | 2.2% (1/45) |
| 1/2 | 10 GB | 619 / 1,529 s | 2.5× | 86.0 MiB / 6.0 GiB | 1.4% (1/71) |
| all | 20 GB | 1,225 / 3,040 s | 2.5× | 98.8 MiB / 12 GiB | 0.82% (1/122) |

</details>

<details>
<summary>Thread scaling in 9 modes: speedup over the same program's 1-thread run, LOSAT / BLAST+</summary>

| Mode | 2 threads | 4 threads | 8 threads | 16 threads | Memory at 1 thread: LOSAT / BLAST+ | Memory at 16 threads: LOSAT / BLAST+ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `megablast` | 2.0× / 2.0× | 4.2× / 4.5× | 8.0× / 8.6× | 16× / 17× | 113 MiB / 25 GiB | 364 MiB / 25 GiB |
| `blastn` | 2.0× / 1.9× | 3.8× / 3.8× | 8.1× / 7.7× | 16× / 15× | 20.1 MiB / 451 MiB | 45.4 MiB / 440 MiB |
| `blastp` | 2.0× / 1.9× | 3.7× / 3.8× | 7.8× / 7.2× | 16× / 14× | 103 MiB / 453 MiB | 123 MiB / 476 MiB |
| `blastx` | 1.9× / 1.9× | 3.8× / 3.9× | 7.9× / 7.7× | 16× / 16× | 24.4 MiB / 304 MiB | 56.0 MiB / 324 MiB |
| `tblastn` | 1.9× / 1.2× | 3.8× / 2.3× | 7.7× / 3.5× | 16× / 4.1× | 772 MiB / 1.4 GiB | 2.0 GiB / 7.0 GiB |
| `tblastx` | 1.8× / 1.9× | 3.7× / 3.9× | 7.4× / 7.7× | 14× / 15× | 18.3 MiB / 105 MiB | 31.2 MiB / 102 MiB |
| `psiblast` | 1.8× / 1.8× | 3.6× / 3.5× | 6.6× / 6.6× | 11× / 11× | 35.5 MiB / 420 MiB | 35.8 MiB / 417 MiB |
| `rpsblast` | 1.6× / 1.6× | 3.5× / 2.7× | 7.1× / 4.6× | 14× / 7.0× | 217 MiB / 307 MiB | 287 MiB / 2.0 GiB |
| `rpstblastn` | 1.9× / 1.9× | 3.6× / 3.4× | 8.2× / 6.5× | 16× / 7.2× | 166 MiB / 295 MiB | 229 MiB / 1.9 GiB |

Figure 3c draws `blastp` and `tblastn`. At 16 threads the two programs scale alike in six modes; BLAST+ falls behind in `tblastn`, `rpsblast` and `rpstblastn`.

</details>

- **Database size (a).** At 16 threads. `megablast` ran as in §1; on the protein databases, 100 human proteins ran with `blastp -evalue 1e-3` and 100 human cDNAs with `blastx -evalue 1e-5 -max_target_seqs 5`. Database subsets are nested: 8,874 to 1,135,884 sequences of `ref_prok_rep_genomes`, 303,153 to 38,840,027 of UniRef50. Medians of 1 to 3 runs. On `core_nt`, 312 MiB of BLAST+'s 245 GiB is private memory (LOSAT: 352 MiB of 393 MiB); on `ref_prok_rep_genomes` (`megablast`) and UniRef50 (`blastp`, `blastx`), BLAST+'s 12 to 25 GiB peaks are likewise mostly mapped pages (private memory 115 to 270 MiB against LOSAT's 88.3 to 341 MiB). Of the seven `tblastn` and `tblastx` searches in `named_dbs.tsv`, six are in Figure 1; BLAST+ did not finish the other (§1). In these two modes both programs' private memory grows with the database: `tblastn` with 20 human proteins from 13.9 MiB on *E. coli* to 1.1 GiB on GRCh38 (BLAST+: 18.6 MiB to 5.4 GiB; peak memory 19.0 MiB to 1.2 GiB against 77.0 MiB to 6.2 GiB), and `tblastx` with 20 *D. melanogaster* cDNAs from 31.2 MiB on *E. coli* to 2.8 GiB on the zebrafish genome (peak memory 40.5 MiB to 2.8 GiB).
- **Queries (b).** Each set begins with the next smaller one: 1,000 to 10,000,000 reads of 150 nt (SRA run DRR1003646), `blastn -task megablast` against RefSeq 16S rRNA; 10 to 10,000 human proteins, `blastp -evalue 1e-3` against `swissprot`. Medians of 1 to 3 runs.
- **Threads (c).** Commands as in §1; medians of three runs, except BLAST+ `tblastn` at 2, 4 and 8 threads (one run). Other programs ran on the same 32-core processor during many runs: up to 28 cores were busy at 1 thread, 19 at 2, 23 at 4 and 18 at 8 (the run's own included). The runs at 16 threads had it to themselves. LOSAT's output was the same as BLAST+'s in every search of Figure 3 and of the tables above that BLAST+ finished.

## 4. Against DIAMOND, MMseqs2, and vsearch (Figure 4)

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/fig4_vs_heuristics_dark.png">
    <img alt="LOSAT, BLAST+, DIAMOND and MMseqs2 on SCOPe40 and UniRef50" src="figures/fig4_vs_heuristics.png" width="100%">
  </picture>
</p>

**Figure 4.** LOSAT `6739af03d` (orange circles), BLAST+ 2.17.0 (grey squares), DIAMOND 2.2.9 (blue triangles) and MMseqs2 20.ae60e (purple diamonds) at 32 threads. **a**, SCOPe40: more sensitive (AUC1) to the right, faster per query upwards. Dotted lines join LOSAT to BLAST+ in the same mode. A point joined to a faint one ran 200,000 queries or more, and the faint point is the same setting on 10,000, the number of all other points; "indexed" is `-s 7.5` with a precomputed index, "max-seqs 100k" `-s 7.5 --max-seqs 100000`. **b**, UniRef50 with 1,000 queries: time, peak memory and, on the right, the share of BLAST+ `blastp`'s hits found.

Tables: [`snapshot/scop_auc1.tsv`](snapshot/scop_auc1.tsv), [`snapshot/vs_heuristics_uniref50.tsv`](snapshot/vs_heuristics_uniref50.tsv), [`snapshot/vs_heuristics_silva.tsv`](snapshot/vs_heuristics_silva.tsv). Summary: [LOSAT or a faster aligner](../../docs/manual/src/performance.md#losat-or-a-faster-aligner).

<details>
<summary>SCOPe40: AUC1 and speedup of every setting (32 threads)</summary>

| Program and setting | Queries | AUC1 | Speedup over BLAST+ `blastp` | Same setting, 10,000 queries: AUC1 | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| LOSAT `blastp` | 10,000 | 0.617 | 3.9× | – | – |
| BLAST+ `blastp` | 10,000 | 0.617 | 1.00× | – | – |
| LOSAT `blastp-fast` | 10,000 | 0.477 | 50× | – | – |
| BLAST+ `blastp-fast` | 10,000 | 0.477 | 8.8× | – | – |
| DIAMOND default | 1,708,356 | 0.279 | 3,338× | 0.275 | 1,010× |
| DIAMOND `--sensitive` | 200,000 | 0.547 | 962× | 0.544 | 171× |
| DIAMOND `--very-sensitive` | 200,000 | 0.603 | 355× | 0.619 | 46× |
| DIAMOND `--ultra-sensitive` | 200,000 | 0.623 | 93× | 0.619 | 34× |
| MMseqs2 `-s 1.0 --max-seqs 12500` | 200,000 | 0.154 | 817× | 0.149 | 221× |
| MMseqs2 `-s 2.5 --max-seqs 12500` | 200,000 | 0.255 | 482× | 0.249 | 168× |
| MMseqs2 `-s 6.0 --max-seqs 12500` | 200,000 | 0.535 | 96× | 0.530 | 76× |
| MMseqs2 `-s 7.5 --max-seqs 12500` | 200,000 | 0.596 | 54× | 0.590 | 46× |
| MMseqs2 `-s 7.5 --max-seqs 100000` | 10,000 | 0.599 | 15× | – | – |
| MMseqs2 `-s 7.5 --max-seqs 12500`, precomputed index | 10,000 | 0.590 | 48× | – | – |

</details>

<details>
<summary>UniRef50: 100 and 1,000 queries (32 threads)</summary>

| Program and setting | Time, 100 queries | Time, 1,000 queries | Peak memory, 100 / 1,000 queries | BLAST+ hits found, 100 / 1,000 queries |
| --- | ---: | ---: | ---: | ---: |
| LOSAT `blastp` | 379 s | 3,621 s | 119 MiB / 312 MiB | 100.0% / 100.0% |
| BLAST+ `blastp` | 1,068 s | 10,692 s | 13 GiB / 16 GiB | 100.0% / 100.0% |
| LOSAT `blastp-fast` | 24.9 s | 207 s | 133 MiB / 310 MiB | 89.1% / 86.2% |
| BLAST+ `blastp-fast` | 91.7 s | 860 s | 13 GiB / 16 GiB | 89.1% / 86.2% |
| DIAMOND default | 44.0 s | 59.7 s | 5.0 GiB / 5.5 GiB | 64.7% / 59.2% |
| DIAMOND `--more-sensitive` | 182 s | 249 s | 9.0 GiB / 7.4 GiB | 89.7% / 85.7% |
| DIAMOND `--ultra-sensitive` | 964 s | 1,758 s | 3.5 GiB / 5.5 GiB | 94.1% / 90.4% |
| MMseqs2 `-s 5.7` (no index) | 236 s | 249 s | 95 GiB / 103 GiB | 85.5% / 81.8% |
| MMseqs2 `-s 7.5` (no index) | 260 s | 341 s | 116 GiB / 117 GiB | 91.2% / 85.8% |
| MMseqs2 `-s 5.7` (precomputed index) | 13.4 s | 26.8 s | 95 GiB / 103 GiB | 85.5% / 81.8% |
| MMseqs2 `-s 7.5` (precomputed index) | 90.8 s | 173 s | 199 GiB / 200 GiB | 91.2% / 85.8% |

</details>

<details>
<summary>SILVA 144, with vsearch (16 threads)</summary>

| Search against SILVA 144 | LOSAT | BLAST+ | vsearch | Peak memory: LOSAT | BLAST+ | vsearch |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1M shotgun reads (megablast) | 16.8 s | 59.3 s | – | 298 MiB | 5.7 GiB | – |
| 1,000 amplicons (QIIME 2) | 437 s | 1,006 s | 348 s | 48.5 MiB | 533 MiB | 15 GiB |
| 10,000 amplicons (QIIME 2) | 4,407 s | 10,024 s | – | 59.2 MiB | 582 MiB | – |

</details>

- **SCOPe40 (a).** Queries, database, options and scoring follow [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) ([data](https://doi.org/10.6084/m9.figshare.c.5053112.v1), CC BY 4.0). AUC1 is the share of a query's family found before the first hit from another fold, averaged over queries. BLAST+, DIAMOND and MMseqs2 were timed on 25–26 November 2026 and LOSAT on 21 December 2026, one run each on the same processor. BLAST+ and LOSAT ran 10,000 queries, the others up to 1,708,356, so small AUC1 differences mean nothing. LOSAT's output was the same as BLAST+'s in both modes.
- **UniRef50 (b).** `blastp -evalue 1e-3`; medians of 3 runs for 100 queries, 1 run for 1,000. BLAST+'s runs with 1,000 queries are from 14 October 2026; its times for the 100 queries then and now differ by less than 0.1%. The share of hits leaves out queries that reach the default `-max_target_seqs` of 500. With 1,000 queries, BLAST+'s 16 GiB peak memory is mostly mapped UniRef50 pages (private memory 257 MiB in `blastp` and 277 MiB in `blastp-fast`, against LOSAT's 311 and 307 MiB), whereas DIAMOND's 5.5 to 7.4 GiB and unindexed MMseqs2's 103 to 117 GiB are private memory. Building databases and indexes is not timed. LOSAT's output was the same as BLAST+'s in both modes.
- **SILVA 144 (table).** Reads: `blastn -task megablast -evalue 0.001 -max_target_seqs 10`, 2 runs. Amplicons: `blastn` as in §1, 3 runs for 1,000 and, for 10,000, one run of LOSAT and two of BLAST+; 3 runs of `vsearch --usearch_global --id 0.8 --query_cov 0.8 --strand both --maxaccepts 10 --maxrejects 0` (1,000 amplicons), which found 56% of BLAST+'s hits. In the 1M reads search, 5.3 GiB of BLAST+'s 5.7 GiB is private memory (LOSAT: 286 MiB of 298 MiB); in the two amplicon searches, BLAST+'s peak memory is mostly mapped database pages (27.7 MiB private, against LOSAT's 44.1 and 51.0 MiB). LOSAT's output was the same as BLAST+'s in all three searches.

## 5. WebAssembly (Figure 5)

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/fig5_webassembly_dark.png">
    <img alt="Wall time and peak memory of native LOSAT, WebAssembly LOSAT, and BLAST+ at 16 threads" src="figures/fig5_webassembly.png" width="100%">
  </picture>
</p>

**Figure 5.** Time (**a**) and peak memory (**b**) at 16 threads of LOSAT in WebAssembly (`wasm32-wasip1-threads` in Node.js, teal triangles), native LOSAT (orange circles), both build `6739af03d`, and native BLAST+ 2.17.0 (grey squares) in 9 standard searches of §1; log scales, better to the left. The percentages are WebAssembly's speed as a share of native LOSAT's.

Table: [`snapshot/webassembly.tsv`](snapshot/webassembly.tsv). Summary: [WebAssembly](../../docs/manual/src/performance.md#webassembly).

<details>
<summary>The 9 searches at 1 and 16 threads</summary>

| Search | 1 thread: WebAssembly / native / BLAST+ | Of native speed | 16 threads: WebAssembly / native / BLAST+ | Of native speed | Peak memory, 16 threads: WebAssembly / native / BLAST+ |
| --- | ---: | ---: | ---: | ---: | ---: |
| `megablast` | 1,767 / 542 / 943 s | 31% | 74.4 / 29.3 / 47.5 s | 39% | 568 MiB / 365 MiB / 25 GiB |
| `dc-megablast` | 378 / 231 / 1,175 s | 61% | 41.9 / 32.5 / 121 s | 77% | 3.1 GiB / 2.5 GiB / 2.8 GiB |
| `blastn` | 880 / 643 / 1,506 s | 73% | 96.5 / 41.5 / 98.7 s | 43% | 357 MiB / 45.9 MiB / 440 MiB |
| `blastn-short` | 838 / 609 / 694 s | 73% | 56.0 / 40.5 / 59.9 s | 72% | 2.2 GiB / 890 MiB / 1.5 GiB |
| `blastp` | 454 / 324 / 938 s | 71% | 32.1 / 20.4 / 67.6 s | 64% | 379 MiB / 123 MiB / 476 MiB |
| `blastp-fast` | 347 / 198 / 854 s | 57% | 38.3 / 13.3 / 58.8 s | 35% | 561 MiB / 312 MiB / 800 MiB |
| `blastx` | 1,107 / 798 / 1,964 s | 72% | 172 / 49.5 / 126 s | 29% | 334 MiB / 56.0 MiB / 324 MiB |
| `tblastn` | 805 / 534 / 11,731 s | 66% | 52.5 / 33.9 / 2,876 s | 64% | 2.0 GiB / 2.0 GiB / 7.0 GiB |
| `tblastx` | 110 / 74.6 / 149 s | 68% | 52.7 / 5.06 / 9.74 s | 10% | 297 MiB / 34.3 MiB / 102 MiB |

</details>

- **Runs.** Medians of three at 1 and 16 threads; `psiblast`, `rpsblast` and `rpstblastn` were not run as WebAssembly. Native LOSAT and the threaded build took turns on the same cores; the serial build (`wasm32-wasip1`) is only in the table.
- **BLAST+.** Its times and memory are those of §1's standard searches where native LOSAT's time was within 2% of its time there (`suite_a_same_run` in the column `ncbi_source`); the other searches were timed again (`g1_runs`).
- **Node.js memory floor.** WebAssembly in Node.js needs memory before a search starts, and more with more threads: `losat.wasm blastp -version` peaked at 118 MiB at 1 thread, 179 MiB at 8, 251 MiB at 16 and 307 MiB at 32 (native LOSAT 4 MiB, BLAST+ 68 MiB). Most of it is Node.js itself, V8's copy of the module, and one Node.js worker for each thread after the first. Small searches can therefore peak above BLAST+: `blastx` of 50 kb at 16 threads took 287 MiB, against 95 MiB for BLAST+ and 19 MiB for native LOSAT. The floor does not explain every case: in the table above, WebAssembly used 0.7 GiB (`dc-megablast`) and 1.3 GiB (`blastn-short`) more than native LOSAT at 16 threads. The floor and the small searches below are from development build `c0f77120b9`, newer than Figure 5's build.

<details>
<summary>Node.js memory floor and small searches (development build c0f77120b9)</summary>

Peak resident memory (`max RSS`, MiB), Node.js 26.8.2, `wasm32-wasip1-threads`, development build `c0f77120b9`, on the machine above, on 16 logical CPUs of one processor, 2026-12-23. Floors are medians of three runs; searches are one run each.

Floor with no search: Node.js alone 40 MiB; Node.js with 1 / 7 / 15 / 31 idle worker threads: 58 / 107 / 173 / 314 MiB; `losat.wasm blastp -version` with `-num_threads` 1 / 8 / 16 / 32: 118 / 179 / 251 / 307 MiB; BLAST+ 2.17.0 `blastp -version`: 68 MiB; native LOSAT: 4 MiB.

| Search | 1 thread: WebAssembly / native / BLAST+ (MiB) | 16 threads: WebAssembly / native / BLAST+ (MiB) |
| --- | ---: | ---: |
| `blastp` (3,000 proteins against 6,600 proteins, 2.9 million residues) | 143 / 32 / 77 | 304 / 50 / 134 |
| `blastp-fast` (23,879 proteins against the same 6,600) | 207 / 84 / 95 | 384 / 106 / 558 |
| `megablast` (100 queries against 28,036 16S rRNA sequences, 41 Mb) | 179 / 43 / 136 | 350 / 72 / 146 |
| `blastn` (31,168 fruit fly cDNAs against 3 Mb of its genome) | 203 / 43 / 126 | 368 / 79 / 1,910 |
| `dc-megablast` (the same) | 245 / 90 / 150 | 401 / 111 / 683 |
| `blastn-short` (30,000 short queries against the same 3 Mb) | 195 / 70 / 390 | 385 / 95 / 412 |
| `blastx` (50 kb of the fruit fly genome against its 30,802 proteins) | 120 / 18 / 93 | 287 / 19 / 95 |
| `tblastn` (one human protein of 411 residues against the human genome) | 243 / 118 / 1,087 | 1,080 / 679 / 5,532 |

Options: `-outfmt 6`, with `-evalue 0.001` in `blastp`, `blastp-fast` and `blastn-short`, `-evalue 1e-5` in `blastx`, and `-evalue 1e-5 -max_target_seqs 5` in `tblastn`. Native LOSAT and WebAssembly read the subject with `-subject` in the first six searches and BLAST+ with `-db`; `blastx` and `tblastn` used `-db` in all three. In `blastp` and `blastp-fast`, the output of BLAST+ with `-db` differed from LOSAT's with `-subject`; in the other six searches it was the same.

WebAssembly's peak minus native LOSAT's was 102 to 160 MiB at 1 thread (floor 118 MiB) and 253 to 290 MiB at 16 threads (floor 251 MiB), except in `tblastn` at 16 threads (401 MiB). WebAssembly peaked above BLAST+ in `blastp`, `megablast` and `blastx` at 16 threads, and in `blastp`, `blastp-fast`, `megablast`, `blastn`, `dc-megablast` and `blastx` at 1 thread (1.3 to 2.2 times). Native LOSAT was below BLAST+ in all eight searches at both thread counts.

The run also had one `tblastx -subject` search (three *Candidatus* genomes against three): WebAssembly 287 and native LOSAT 161 MiB at 1 thread, 641 and 606 MiB at 16. BLAST+ was not run on it; native LOSAT is known to use more memory than BLAST+ in such a search at 16 threads ([manual](../../docs/manual/src/differences.md#threads-with--subject)).

</details>

## 6. From v0.1.0 to v0.2.0 (Figure 6)

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/fig6_v01_to_v02_dark.png">
    <img alt="Wall time and peak memory of LOSAT v0.1.0, LOSAT v0.2.0, and BLAST+" src="figures/fig6_v01_to_v02.png" width="100%">
  </picture>
</p>

**Figure 6.** Time (**a**) and peak memory (**b**) of LOSAT v0.1.0 (open circles), LOSAT v0.2.0 (`6739af03d`, filled circles) and BLAST+ 2.17.0 (grey squares) in four searches at 16 threads; log scales, better to the left. Both LOSAT versions ran with `-subject` and BLAST+ with `-db`. The numbers are v0.2.0's speedup over v0.1.0 and its share of v0.1.0's memory. Asterisks mark the searches in which v0.1.0's output differed from BLAST+'s (`tblastx`, `megablast`).

Table: [`snapshot/generations.tsv`](snapshot/generations.tsv). Summary: [Speed and memory since v0.1.0](../../docs/manual/src/from-losat-v0-1.md#speed-and-memory-since-v010).

<details>
<summary>The four searches: times and memory</summary>

| Search, 16 threads | v0.1.0 | v0.2.0 | Speedup | BLAST+ `-db` | Memory: v0.1.0 | v0.2.0 | Share of v0.1.0's | BLAST+ `-db` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `blastn` | 211 s | 4.59 s | 45.9× | 18.7 s | 3.8 GiB | 71.6 MiB | 1.9% (1/53.9) | 1.9 GiB |
| `tblastx` | 188 s | 4.61 s | 40.7× | 3,005 s | 1.5 GiB | 556 MiB | 37% (1/2.7) | 728 MiB |
| `megablast` | 57.7 s | 3.88 s | 14.9× | 10.4 s | 2.0 GiB | 64.1 MiB | 3.2% (1/31.7) | 140 MiB |
| `blastp` | 15.7 s | 2.88 s | 5.4× | 9.02 s | 578 MiB | 49.7 MiB | 8.6% (1/11.6) | 132 MiB |

</details>

- **Runs and inputs.** Medians of 3 runs at 16 threads; `tblastx`: one run. `blastn -task blastn`: 31,168 *D. melanogaster* cDNAs against 3 Mb of chromosome 2L. `blastn -task megablast`: 100 16S rRNA genes against 28,036 RefSeq 16S rRNAs. `blastp -evalue 0.001`: 3,000 human against 6,600 *S. cerevisiae* proteins. `tblastx -query_gencode 4 -db_gencode 4`: three *Candidatus* genomes (`AP027131`, `AP027132`, `AP027133`) against three, two of them the same (`AP027133`, `AP027078`, `AP027131`); 1.9 Mb each.
- **Output and BLAST+ baseline.** With `-subject`, BLAST+ runs on one thread and its `tblastx` translates the subject with code 1, so Figure 6 plots BLAST+'s `-db` times and peak memory (without the time to build the database). In `tblastx`, LOSAT v0.2.0 peaked at 556 MiB, below BLAST+ `-db`'s 728 MiB (76%, the plotted point, same output), but above 1-thread BLAST+ `-subject`'s 280 MiB (199%, different output); the other three modes stayed below both BLAST+ forms. v0.2.0's output was the same as BLAST+'s in all four searches (`tblastx`: BLAST+ with `-db`; the others: with `-subject`). v0.1.0's differed in `tblastx`, `megablast`.

## 7. Under a memory limit (Figure 7)

Under a hard memory limit, private memory decides whether a search finishes at full thread count, must lower `-num_threads` or split its query, or stops. Each search ran inside a Linux cgroup v2 scope (`memory.max`, no swap) with database pages dropped from the page cache beforehand, at limits from 0.5 to 16 GiB and, except `core_nt`, without a limit; the table shows which limits were tried. When the limit stopped a program, it ran again with fewer threads or with the query split into parts; the `tried` column of `memory_limit.tsv` lists the settings.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="figures/fig7_memory_limit_dark.png">
    <img alt="Wall time of LOSAT and BLAST+ under hard memory limits in seven searches, and private memory at 1×, 10× and 100× queries" src="figures/fig7_memory_limit.png" width="100%">
  </picture>
</p>

**Figure 7.** Wall time under a hard memory limit (**a**–**g**) and private memory as query count grows (**h**) for LOSAT `6739af03d` (orange, filled) and BLAST+ 2.17.0 (grey, open, dashed), on log scales. In **a**–**g**, each point is the fastest setting that finished (16 threads on the whole query unless marked otherwise: "8 thr" is threads, "10 parts" or "100 parts" is the query split into that many parts run one after the other, "none" is no limit); lines join tested limits that finished. In **g**, LOSAT's points at 1 and 2 GiB are split runs; the whole query was killed there. A cross (×) in the bottom band marks a limit where every setting tried was stopped by the memory limit. A limit without any mark was not tried. **h**, Peak private memory (`RssAnon`) of the warm 16-thread runs from Figure 3**b** at 1×, 10× and 100× queries (1× = 100,000 reads in `megablast`, 100 proteins in `blastp`).

Tables: [`snapshot/memory_limit.tsv`](snapshot/memory_limit.tsv), [`snapshot/query_volume.tsv`](snapshot/query_volume.tsv). Summary: [Memory](../../docs/manual/src/performance.md#memory).

<details>
<summary>The seven searches under each memory limit: fastest finishing setting and wall time</summary>

| Search | Program | 0.5 GiB | 1 GiB | 2 GiB | 4 GiB | 8 GiB | 16 GiB | No limit |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `megablast`, 1M reads vs 16S rRNA | LOSAT | 7.79 s | 7.84 s | 7.88 s | 7.81 s | 7.83 s | 7.91 s | 7.89 s |
| | BLAST+ | 169 s (100 parts) | 39.1 s (10 parts) | 39.3 s (10 parts) | 16.2 s (8 thr) | 12.8 s | 11.2 s | 11.9 s |
| `megablast`, 10M reads vs 16S rRNA | LOSAT | – | 78.1 s | 76.1 s | 75.5 s | – | – | 76.5 s |
| | BLAST+ | – | 394 s (100 parts) | 393 s (100 parts) | 157 s (10 parts, 8 thr) | 131 s (10 parts) | – | 94.2 s |
| `megablast`, 210 contigs vs `ref_prok` | LOSAT | 62.9 s | 58.8 s | – | 57.0 s | – | – | 47.9 s |
| | BLAST+ | 191 s | 189 s | – | 185 s | – | – | 94.2 s |
| `megablast`, 210 contigs vs `core_nt` | LOSAT | – | 506 s | – | 495 s | – | – | – |
| | BLAST+ | – | 1,149 s | – | 1,152 s | – | – | – |
| `tblastn`, 20 proteins vs zebrafish | LOSAT | 4.47 s | 4.43 s | 4.37 s | 4.47 s | 4.43 s | 4.37 s | 4.68 s |
| | BLAST+ | 89.1 s (2 thr) | 24.7 s (8 thr) | 17.1 s | 17.1 s | 17.0 s | 16.9 s | 16.9 s |
| `tblastn`, 20 proteins vs GRCh38 | LOSAT | not finished | 44.7 s (4 thr) | 12.0 s | 11.9 s | 11.8 s | 11.9 s | 12.0 s |
| | BLAST+ | – | 5,271 s (2 thr) | 3,493 s (4 thr) | 2,314 s (8 thr) | – | – | – |
| `blastp-fast`, 23,879 proteins vs Swiss-Prot | LOSAT | – | 170 s (10 parts) | 169 s (10 parts) | 179 s | – | – | 178 s |
| | BLAST+ | – | 642 s | 640 s | – | – | – | – |

16 threads on the whole query unless noted. "–": limit not tried. "not finished": stopped by the memory limit at every setting tried.

</details>

- **Short reads against 16S rRNA (a, b).** On 1M reads (**a**), LOSAT finished at 16 threads from 0.5 GiB up (7.79 to 7.91 s; 280 to 293 MiB private memory). BLAST+ dropped to 8 threads at 4 GiB (16.2 s, LOSAT 2.1× faster) and was fastest with the query in ten parts at 16 threads at 1 and 2 GiB (39.1 and 39.3 s, LOSAT 5.0× faster; whole-query runs needed 1 and 2 threads). At 0.5 GiB, BLAST+ finished only with the query in 100 parts at 16 threads (169 s, LOSAT 22× faster); the whole query (1 to 16 threads) and ten parts (1, 4 and 16 threads) were stopped by the limit. On 10M reads (**b**), LOSAT kept 16 threads on the whole query down to 1 GiB (75.5 to 78.1 s). BLAST+ was fastest with the query split: in 100 parts at 16 threads at 1 and 2 GiB (394 and 393 s; LOSAT 5.1× and 5.2× faster), in 10 parts at 8 threads at 4 GiB (157 s; LOSAT 2.1× faster), and in 10 parts at 16 threads at 8 GiB (131 s; LOSAT was not run at 8 GiB), against 1.2× faster without a limit (76.5 against 94.2 s). On the whole query, BLAST+ ran at 1 thread at 1 to 4 GiB and 4 threads at 8 GiB; 2 threads at 1 to 4 GiB and 8 threads at 8 GiB were not tried, because even twice the speed of the 1-thread or 4-thread run would be slower than the split run.
- **Large mapped databases (c, d).** Against `ref_prok_rep_genomes` (27 GB, **c**) and `core_nt` (319 GB, **d**), both programs kept 16 threads at every limit tried, because the kernel drops BLAST+'s mapped database pages as needed. Reading dropped pages back slowed BLAST+ more: on `ref_prok_rep_genomes`, LOSAT was 3.0× to 3.2× faster at 0.5, 1 and 4 GiB (57.0 to 62.9 s against 185 to 191 s), compared with 2.0× faster without a limit (47.9 against 94.2 s). On `core_nt` at 1 and 4 GiB, LOSAT took 506 and 495 s against BLAST+'s 1,149 and 1,152 s (2.3× faster; BLAST+'s page tables alone took 521 MiB against LOSAT's 1.2 MiB).
- **Translated searches (e, f).** Against the zebrafish genome (**e**), LOSAT finished at 16 threads down to 0.5 GiB (4.37 to 4.68 s), while BLAST+ dropped to 8 threads at 1 GiB (24.7 s, LOSAT 5.6× faster) and 2 threads at 0.5 GiB (89.1 s, LOSAT 20× faster). Against GRCh38 (**f**), LOSAT could not finish at 0.5 GiB with the settings tried (1 to 16 threads; BLAST+ was not tried at 0.5 GiB). At 1 GiB, LOSAT dropped to 4 threads (44.7 s) and BLAST+ to 2 threads (5,271 s; 1 thread did not finish within 2.5 h); at 2 and 4 GiB, LOSAT kept 16 threads (12.0 and 11.9 s) while BLAST+ needed 4 threads (3,493 s; 1 and 2 threads did not finish within 2.5 h) and 8 threads (2,314 s). Without a limit, BLAST+ took 2,112 s at 16 threads in the same search (`search_cases.tsv`, case `D1T_tbn_hsap`), so most of its time at 4 GiB is the search itself; at 1 and 2 GiB, running fewer threads added to it.
- **Where LOSAT needs more memory: many protein queries (g).** In `blastp-fast` of 23,879 proteins against Swiss-Prot, LOSAT needs more memory than BLAST+ (3.1 GiB private memory on the whole query, against BLAST+'s 644 and 632 MiB). LOSAT did not finish the whole query at 1 or 2 GiB (stopped by the limit at 16, 8, 4, 2 and 1 threads), while BLAST+ finished at 16 threads without splitting (642 and 640 s). On the whole query, LOSAT finished at 16 threads at 4 GiB, the next limit tried, and without a limit (179 and 178 s). Splitting the query is the way out at 1 and 2 GiB: in ten parts, LOSAT finished at 16 threads in 170 and 169 s (3.8× faster than BLAST+), using 448 and 449 MiB (anonymous memory of the run, `cg_anon_mib`).
- **Private memory as queries grow (h).** In the 16-thread runs of Figure 3**b** (`query_volume.tsv`), LOSAT's private memory in `blastp` against Swiss-Prot grows with the number of queries: 19.2 MiB for 100 proteins, 231 MiB for 1,000, and 2.0 GiB for 10,000. BLAST+ used 85.9 MiB, 244 MiB and 972 MiB, so LOSAT used less at 100 and 1,000 proteins and more at 10,000 (213%). In `megablast` against RefSeq 16S rRNA, LOSAT's private memory grew more slowly: 179 MiB for 100,000 reads, 279 MiB for 1,000,000, and 743 MiB for 10,000,000, staying at 18% (1/5.6), 5.5% (1/18) and 8.5% (1/12) of BLAST+'s 1,006 MiB, 5.0 GiB and 8.5 GiB.
- **Searches.** `blastn -task megablast` with default options for the reads (**a**, **b**) and with §1's options for the draft contigs (**c**, **d**); `tblastn -evalue 1e-5 -max_target_seqs 10` (**e**, **f**); `blastp -task blastp-fast -evalue 1e-3 -max_target_seqs 20` (**g**); all with `-outfmt 6`.
- **Machine, builds and repeats.** LOSAT `6739af03d` and BLAST+ 2.17.0 on the Intel Xeon Gold 6338 machine (Builds and machine). Runs used 16 cores of one processor with memory bound to that NUMA node. There were two exceptions: three BLAST+ tries on GRCh38 that reached the 2.5 h cap (2 GiB at 2 and 1 threads, and 1 GiB at 1 thread) ran on 2 cores of the other processor, and LOSAT's 1-thread try of `blastp-fast` at 2 GiB ran on 1 core. Values are medians of five runs for settings of at most 100 s, three for at most 600 s, and one for longer runs. BLAST+'s single runs on `core_nt` and `blastp-fast` differed by under 1% between limits.
- **Output.** Every finished run gave the same output as BLAST+ without a limit (from Figures 1 and 3 for `core_nt`, GRCh38 and `blastp-fast`).

### Published tools

Of the 21 runs of Figure 2, LOSAT finished at a smaller memory limit than BLAST+ in three: AMRFinderPlus on a full *E. coli* genome (0.375 against 0.75 GiB, 50% (1/2.0)), SISTR (0.375 against 0.5 GiB, 75% (1/1.3)), and pyani ANIb on 4 genomes (1.5 against 2 GiB, 75% (1/1.3)). In 18 runs both programs finished at the same smallest limit (11 of them at 0.25 GiB, the lowest tried), and in none did LOSAT need a larger one.

Tables: [`snapshot/whole_tool_memory_limit.tsv`](snapshot/whole_tool_memory_limit.tsv), [`snapshot/whole_tool.tsv`](snapshot/whole_tool.tsv). Summary: [Memory](../../docs/manual/src/performance.md#memory).

| Tool and data | Same results | Whole run: LOSAT / BLAST+ | Smallest limit (GiB): LOSAT / BLAST+ |
| --- | --- | ---: | ---: |
| **AMRFinderPlus (full E. coli)** | yes | 1.38 / 28.7 s | 0.375 / 0.75 |
| SISTR (Salmonella 00_0163) | yes | 7.76 / 10.5 s | 0.375 / 0.5 |
| pyani ANIb (4 genomes) | yes | 54.7 / 94.7 s | 1.5 / 2 |
| MOB-suite (mob_recon) | yes | 14.3 / 24.3 s | 0.75 / 0.75 |
| OrthoFinder (ExampleData) | yes | 13.4 / 19.9 s | 0.75 / 0.75 |
| **OrthoFinder (3 eukaryotes)** | yes | 68.4 / 205 s | 1 / 1 |
| BUSCO (test eukaryota) | yes | 38.9 / 39.6 s | 1.5 / 1.5 |
| **Prokka (E. coli MG1655)** | yes | 49.1 / 74.7 s | 2 / 2 |
| ECTyper (E. coli Sakai) | yes | 6.81 / 8.95 s | 3 / 3 |
| **BUSCO (S. cerevisiae R64)** | yes | 339 / 348 s | 4 / 4 |

Bold: full-size data. Whole-run times and result checks are from the unlimited runs of §2 (`whole_tool.tsv`). In the other 11 runs, all with the same results as BLAST+ (times in §2), both programs finished at 0.25 GiB, the lowest limit tried: ABRicate (9 DBs), ABRicate (ncbi DB), AMRFinderPlus (test DNA), AMRFinderPlus (test prot), Biopython (blastx + XML), Easyfig (E. coli phage ex2), Kaptive (2 Klebsiella), **mlst (4 E. coli genomes)**, mlst (3 test genomes), ViPTreeGen (Begomovirus 40), and ViPTreeGen (ssDNA 8).

- **How limits were tested.** Each run placed the whole tool and all of its processes under one Linux cgroup v2 limit (`memory.max`, no swap) at §2's thread count, after dropping the tool's files, inputs and databases from the page cache. OrthoFinder's own program files stayed cached for both BLAST+ and LOSAT. Limits tried came from 0.25, 0.375, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12, 16, 24 and 32 GiB, starting at the largest limit at or below the run's private memory without a limit, stepping up until it finished and down while it still finished, with one run per limit. Equal limits mean the same step of this list, not equal memory use.
- **Per-process sums and the kernel's count.** In §2, pyani is listed at 15 and 17 GiB, while here it finishes at 1.5 and 2 GiB. §2 sums every process (the same way for both programs), so pages shared by forked workers are counted once per process (up to 165 in pyani). The kernel counts a shared page once. The limit applies to the kernel's count, which also includes the kernel's own memory (131 to 139 MiB in pyani) and file pages; `*_cg_anon_mib` is its private part (in `whole_tool_memory_limit.tsv`, from the finished run with the largest limit). That value also includes the benchmark's own runner (about 9 MiB) and is sampled every 20 ms, so where little memory is shared it is slightly higher than the per-process sum (`*_tree_anon_mib`). Where pages are shared it is much lower (LOSAT / BLAST+): for pyani, 912 / 1,527 MiB (60% (1/1.7)) instead of 15,239 / 15,859 MiB, and similarly for SISTR (329 / 378 against 1,036 / 1,097 MiB) and OrthoFinder (sums 1,404 / 1,406 on three eukaryotes and 1,219 / 1,218 MiB on `ExampleData`). By this count, LOSAT used more than BLAST+ in three runs: OrthoFinder on three eukaryotes (807 against 708 MiB, 114%; one run each, and BLAST+ reached 750 MiB in its run at 0.75 GiB), Prokka (1,509 against 1,482 MiB, 102%) and OrthoFinder on `ExampleData` (595 against 594 MiB, 100.1%).
- **What counts as finished.** A run counted as finished only with exit status 0, the same final output as without a limit, and no process killed. Some tools exit 0 with another result after a search or other child process is killed, and those runs count as not finished; examples are MOB-suite at 0.5 GiB with both BLAST+ and LOSAT, ECTyper at 2 GiB, OrthoFinder (3 eukaryotes) at 0.75 GiB, and SISTR with BLAST+ at 0.375 GiB. A run that no longer advanced because it only waited for memory was stopped by the system or at the time cap and likewise counts as not finished.
- **When another step sets the limit.** In BUSCO, ECTyper, Prokka and OrthoFinder on three eukaryotes, neither program's peak fell inside a BLAST call (`peak_in_blast_*` in `whole_tool.tsv`), and OrthoFinder on `ExampleData` used nearly the same private memory with both: there the smallest limit is the tool's own, not BLAST's. In MOB-suite, private memory was lower with LOSAT (513 against 601 MiB by the kernel's count), but both finished from the same step of the list.

## Reproducing the tables and figures

The raw logs are not in this repository. From its root:

```bash
python3 -I benchmarks/v0.2.0/scripts/build_snapshot.py --tier1-only \
  --losat-commit <40-hex sha> --manifest <MANIFEST.tsv> \
  --tier1 <label=path> --suite-e <label=path> \
  --subset-builds <path> --scop-tsv <path> --scop-sha256 <sha256 of that file> \
  --memory-limit <label=dir> --tool-memory-limit <label=dir>
python3 -I benchmarks/v0.2.0/scripts/render_figures.py
python3 scripts/check_manual_links.py docs/manual/src --repo-root . --check-figure-sync
```

To rebuild the memory-limit tables and Figure 7 alone:

```bash
python3 -I benchmarks/v0.2.0/scripts/build_snapshot.py --only memory_limit \
  --memory-limit <label=dir>
python3 -I benchmarks/v0.2.0/scripts/build_snapshot.py --only whole_tool_memory_limit \
  --tool-memory-limit <label=dir>
python3 -I benchmarks/v0.2.0/scripts/render_figures.py --only fig7
```

`--tier1`, `--suite-e` and `--memory-limit` can be repeated (pass `--memory-limit` with round 1 first, then the repeat rounds; a full rebuild without it drops `memory_limit.tsv`). `--tool-memory-limit` needs `--suite-e` in a full build, and a full rebuild without it drops `whole_tool_memory_limit.tsv`. `build_snapshot.py --help` lists all inputs. The PNGs are pixel-identical with Matplotlib 3.10.3, NumPy 2.2.5, Pillow 13.0.0 and Lato 2.015 (the Ubuntu package `fonts-lato` 2.015-1). `render_figures.py` writes 14 PNGs (seven figures, light and dark) to `figures/` and copies them to `docs/manual/src/images/`.

[All benchmark sets](../README.md)
