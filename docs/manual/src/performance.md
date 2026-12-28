# Threads, speed and memory

LOSAT writes the output of NCBI BLAST+ 2.17.0, apart from [listed differences](differences.md), usually in less time and with less memory:

- Across 126 searches at 16 threads, LOSAT's median speedup over BLAST+ was 3.1×, with medians by mode from 1.6× (`blastn-short`) to 16× (`blastn`).
- Its median memory in those searches was 22% (1/4.6) of BLAST+'s by peak memory and 66% (1/1.5) by private memory (without mapped files).
- LOSAT was slower in one of them and used more peak memory in two, or more private memory in 34 ([details](#many-searches-one-mode-at-a-time)).
- The output is the same at every `-num_threads`, and LOSAT also uses all threads in `-subject` searches, which BLAST+ runs on one.
- On `core_nt` (319 GB, `megablast`), LOSAT peaked at 393 MiB and BLAST+ at 245 GiB, nearly all of it mapped database pages.

Inputs, commands and tables: [v0.2.0 benchmark report](https://github.com/satoshikawato/LOSAT/blob/main/benchmarks/v0.2.0/README.md). LOSAT v0.1.0 against v0.2.0: [Coming from LOSAT v0.1.0](from-losat-v0-1.md).

For what causes these speed and memory differences—and where LOSAT is not ahead—see [Why LOSAT is faster and uses less memory](why-faster.md).

## How the numbers were measured

LOSAT v0.2.0 (`6739af03d`), BLAST+ 2.17.0 and NCBI `rpsbproc` 0.5.1 ran on a Linux computer with two Intel Xeon Gold 6338 processors (64 cores), in turn on the same cores; the report names the exceptions.

Speedup is BLAST+'s time divided by LOSAT's: above `1×`, LOSAT is faster. Peak memory is the largest resident memory, given as LOSAT's share of BLAST+'s.

BLAST+ maps database files into memory, so its peak memory includes database pages the system can drop and read again. Private memory (`RssAnon`), which the system cannot drop, is plotted directly in Figures 3 and 7. In a "warm" run the database was already in the file cache; in a "cold" run it was read from disk. Values are medians: 3 runs for the standard searches, 1 to 5 elsewhere. "Same output" means the same bytes apart from the version line. In the figures, both programs searched `-db` databases, except Figure 2 (each tool decides) and [Figure 6](from-losat-v0-1.md) (LOSAT used `-subject`).

## Speed and memory by program

<img class="figure-for-light" src="images/fig1_suite_overview.png" alt="Speedup and peak memory of LOSAT versus BLAST+ in 126 searches grouped by mode, and in makeblastdb and rpsbproc" width="100%">
<img class="figure-for-dark" src="images/fig1_suite_overview_dark.png" alt="Speedup and peak memory of LOSAT versus BLAST+ in 126 searches grouped by mode, and in makeblastdb and rpsbproc" width="100%">

**Figure 1.** Speed and peak memory of LOSAT `6739af03d` compared with BLAST+ 2.17.0 in 126 searches at 16 threads, grouped by mode (number of searches in parentheses), and in `makeblastdb` and `rpsbproc` at 1 thread. **a**, Speedup, faster to the right; the line at `1×` is BLAST+'s speed. **b**, LOSAT's peak memory as a share of BLAST+'s, the line at 100%. A point is one search and the tick the mode's median, also written on the right; the utilities' rows give their own value there. Values beside points mark the search that was slower than BLAST+ and the two that used more memory.

The standard searches, one per mode, ran at 1 and 16 threads:

| Program | Query | Database | 1 thread: LOSAT / BLAST+ | Speedup | 16 threads: LOSAT / BLAST+ | Speedup | LOSAT memory, 16 threads | Share of BLAST+'s |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `blastn -task megablast` | 210 bacterial contigs | `ref_prok_rep_genomes` | 478 / 824 s | 1.7× | 29.1 / 47.5 s | 1.6× | 364 MiB | 1.4% (1/70) |
| `blastn -task dc-megablast` | 2,000 mouse cDNAs | GRCh38 | 229 / 1,175 s | 5.1× | 31.7 / 120 s | 3.8× | 2.5 GiB | 87% (1/1.2) |
| `blastn -task blastn` | 100 16S amplicons | SILVA 144 | 655 / 1,506 s | 2.3× | 41.7 / 98.7 s | 2.4× | 45.4 MiB | 10% (1/9.7) |
| `blastn -task blastn-short` | 1,000 miRNAs and sgRNAs | GRCh38 | 624 / 698 s | 1.1× | 39.9 / 59.9 s | 1.5× | 813 MiB | 52% (1/1.9) |
| `blastp` | 250 human proteins | Swiss-Prot | 321 / 938 s | 2.9× | 20.2 / 67.6 s | 3.3× | 123 MiB | 26% (1/3.9) |
| `blastp -task blastp-fast` | 3,000 human proteins | Swiss-Prot | 206 / 895 s | 4.3× | 13.2 / 58.8 s | 4.4× | 310 MiB | 39% (1/2.6) |
| `blastx` | 250 human cDNAs | Swiss-Prot | 793 / 1,964 s | 2.5× | 48.9 / 126 s | 2.6× | 56.0 MiB | 17% (1/5.8) |
| `tblastn` | 50 human proteins | GRCh38 | 529 / 11,731 s | 22× | 33.7 / 2,876 s | 85× | 2.0 GiB | 29% (1/3.4) |
| `tblastx` | 20 fly cDNAs | zebrafish cDNA | 71.7 / 144 s | 2.0× | 5.06 / 9.74 s | 1.9× | 31.2 MiB | 31% (1/3.3) |
| `psiblast` | 100 *E. coli* proteins, 3 iterations | Swiss-Prot | 553 / 778 s | 1.4× | 49.0 / 71.9 s | 1.5× | 35.8 MiB | 8.6% (1/12) |
| `rpsblast` | 4,300 *E. coli* proteins | CDD v3.22 | 440 / 614 s | 1.4× | 31.3 / 88.2 s | 2.8× | 287 MiB | 14% (1/7.0) |
| `rpstblastn` | 100 pieces of 5 kb | CDD v3.22 | 253 / 294 s | 1.2× | 15.4 / 40.6 s | 2.6× | 229 MiB | 12% (1/8.3) |

At 16 threads, LOSAT was 1.5× (`psiblast`) to 85× (`tblastn`) faster in them. In all 24 searches, LOSAT was faster than BLAST+, used less memory and wrote the same output, identical at 1 and 16 threads.

`rpsbproc` wrote the same report as NCBI's; `makeblastdb` databases were not compared here.

| Program | Input | LOSAT / BLAST+ | Speedup | LOSAT memory | Share of BLAST+'s |
| --- | --- | ---: | ---: | ---: | ---: |
| `makeblastdb` | 28,036 16S rRNAs | 0.22 / 0.92 s | 4.1× | 11.0 MiB | 19% (1/5.3) |
| `makeblastdb` | GRCh38, 194 sequences (3.1 Gb) | 6.16 / 37.1 s | 6.0× | 192 MiB | 19% (1/5.3) |
| `makeblastdb` | 575,748 Swiss-Prot proteins | 2.72 / 10.4 s | 3.8× | 45.0 MiB | 34% (1/3.0) |
| `makeblastdb` | 38.8 million UniRef50 proteins | 66.3 / 586 s | 8.8× | 452 MiB | 64% (1/1.6) |
| `rpsbproc` | `rpsblast` XML of 4,300 *E. coli* proteins against CDD | 0.84 / 2.72 s | 3.2× | 61.0 MiB | 18% (1/5.4) |

## Many searches, one mode at a time

Figure 1 shows how much the gain varies: one search per mode can be far from the mode's median (`tblastn`: 85× against 7.6×; `blastn`: 2.4× against 16×). Across all 126 searches, the median speedup was 3.1× and the largest 178× (`tblastn`, 20 proteins vs GRCh38). LOSAT was slower in one: `rpstblastn`, a single 300-kb genome segment vs CDD (0.6×). By peak memory it used more in two, both vs Swiss-Prot: `blastp`, 10,000 proteins (153%), and `blastp-fast`, 23,879 proteins (301%); by private memory it was above BLAST+ in 34 of the 126 searches (213% and 469% in those two).

LOSAT's output was the same as BLAST+'s in every search of the figure. Left out are one search that BLAST+ had not finished after 12.4 hours (LOSAT: 62.0 s) and four `-subject` searches, which BLAST+ runs on one thread. In one of these, `tblastx` with genetic code 4, LOSAT used 571 against BLAST+'s 279 MiB at 16 threads and the outputs differ on purpose, because BLAST+ translates `-subject` sequences with code 1 ([Differences](differences.md#a-local--subject-search-of-tblastx-and-tblastn-uses--db_gencode)).

With 2,000 simulated 250-nt reads against *E. coli* MG1655, LOSAT was faster in `megablast`, `dc-megablast` and `blastn` at every read identity from 70% to 100%, by 8.8× (`megablast` at 75%) to 23× (`blastn` at 100%), and wrote the same output.

## Inside published tools

Many tools call BLAST+ programs by name. Once the names made by `losat --install-shims` come first on `PATH`, they run LOSAT unchanged ([Coming from NCBI BLAST+](from-ncbi-blast.md)).

<img class="figure-for-light" src="images/fig2_real_pipelines.png" alt="Run time and peak memory of published tools with LOSAT as a share of the same runs with BLAST+" width="100%">
<img class="figure-for-dark" src="images/fig2_real_pipelines_dark.png" alt="Run time and peak memory of published tools with LOSAT as a share of the same runs with BLAST+" width="100%">

**Figure 2.** Time and peak memory of 14 published tools in 21 complete runs with LOSAT `6739af03d`, as a share of the same runs with BLAST+ 2.17.0. **a**, Time of the whole run: the grey bar is the BLAST+ run (100%); in the LOSAT run's bar, the right part (strong orange) is time inside BLAST calls and the left part (muted) the rest of the tool. Beside it stand the speedup and both times, BLAST+ → LOSAT. **b**, Peak memory; the line at 100% is the BLAST+ run's. Tools in bold ran on full-size data, the others on their own test data.

| Tool and data | Threads | LOSAT / BLAST+ | Whole tool | BLAST step | Time in BLAST | Memory, share of BLAST+'s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AMRFinderPlus (full E. coli) | 16 | 1.38 / 28.7 s | 21× | 30× | 98% | 30% (1/3.4) |
| OrthoFinder (3 eukaryotes) | 16 | 68.4 / 205 s | 3.0× | 3.7× | 91% | 99.9% |
| Kaptive (2 Klebsiella) | 16 | 9.02 / 22.1 s | 2.4× | 2.8× | 90% | 64% (1/1.6) |
| pyani ANIb (4 genomes) | 12 | 54.7 / 94.7 s | 1.7× | 2.5× | 72% | 93% (1/1.1) |
| MOB-suite (mob_recon) | 16 | 14.3 / 24.3 s | 1.7× | 3.0× | 61% | 49% (1/2.0) |
| Prokka (E. coli MG1655) | 16 | 49.1 / 74.7 s | 1.5× | 2.7× | 53% | 100.4% |
| OrthoFinder (ExampleData) | 16 | 13.4 / 19.9 s | 1.5× | 2.9× | 47% | 91% (1/1.1) |
| BUSCO (S. cerevisiae R64) | 16 | 339 / 348 s | 1.03× | 3.6× | 2.5% | 99% (1/1.01) |
| ABRicate (9 DBs) | 8 | 8.19 / 16.6 s | 2.0× | – | 83% | 47% (1/2.1) |
| BUSCO (test eukaryota) | 16 | 38.9 / 39.6 s | 1.02× | – | 2.0% | 99.8% |
| AMRFinderPlus (test DNA) | 16 | 0.81 / 2.47 s | 3.0× | 3.9× | 87% | 54% (1/1.8) |
| AMRFinderPlus (test prot) | 16 | 1.37 / 2.89 s | 2.1× | 5.2× | 64% | 70% (1/1.4) |
| Biopython (blastx + XML) | 1 | 6.06 / 11.1 s | 1.8× | 1.9× | 97% | 18% (1/5.7) |
| mlst (4 E. coli genomes) | 16 | 6.15 / 10.3 s | 1.7× | 2.7× | 68% | 51% (1/2.0) |
| ECTyper (E. coli Sakai) | 16 | 6.81 / 8.95 s | 1.3× | 1.9× | 48% | 98% (1/1.02) |
| mlst (3 test genomes) | 16 | 1.08 / 2.31 s | 2.1× | – | 68% | 44% (1/2.3) |
| ABRicate (ncbi DB) | 8 | 1.12 / 2.24 s | 2.0× | – | 84% | 38% (1/2.6) |
| SISTR (Salmonella 00_0163) | 16 | 7.76 / 10.5 s | 1.3× | – | 44% | 91% (1/1.1) |
| ViPTreeGen (Begomovirus 40) | 16 | 4.60 / 5.04 s | 1.1× | – | 9.2% | 30% (1/3.4) |
| ViPTreeGen (ssDNA 8) | 16 | 3.87 / 4.09 s | 1.1× | – | 4.5% | 61% (1/1.6) |
| Easyfig (E. coli phage ex2) | 1 | 3.91 / 3.98 s | 1.02× | – | 2.1% | 65% (1/1.5) |

Every run was faster with LOSAT, but BLAST's part of the run sets the limit. In BUSCO on the yeast genome, the BLAST step was 3.6× faster but only 2.5% of the run, so the whole run was 1.03× faster. Peak memory was lower with LOSAT in every run except Prokka (E. coli MG1655), at 100.4% of BLAST+'s, where another step set the peak. By private memory, the median share was 94% (1/1.1).

With dates, folder names, version lines and OrthoFinder's orthogroup numbers masked, the tools' results were the same as with BLAST+ in all 21 runs. During development, LOSAT also matched BLAST+ in the BLAST steps of [28 tools](https://github.com/satoshikawato/LOSAT/blob/ba5e3891d8/benchmarks/v0.2.0/snapshot/downstream_tools.tsv); in BUSCO and QIIME 2, where BLAST+'s output varies with threads, LOSAT wrote BLAST+'s 1-thread output.

## Threads

Every search program takes `-num_threads N` (default `1`), and LOSAT uses the threads for `-db` and `-subject` searches alike. BLAST+ runs a `-subject` search on one thread and prints `'num_threads' is currently ignored when 'subject' is specified.` With 16 threads and the same output, LOSAT was 21× faster than BLAST+ in `blastn -subject` of two *E. coli* genomes and 46× faster in `blastp -subject` of 3,000 human against 6,600 yeast proteins.

LOSAT's output does not depend on `-num_threads`: it matches BLAST+ 2.17.0's 1-thread output, apart from the version line (tested at 1, 2 and 4 threads on the release test set and up to 16 here). You can raise `-num_threads` without checking results again.

`-mt_mode` is accepted for compatibility and does not change the output either. `blastn`, `blastp`, `blastx` and `tblastn` take `0` (auto), `1` (split by queries) or `2` (split by database); `rpsblast` and `rpstblastn` take `0` (split by database volumes) or `1` (split by queries); `tblastx` and `psiblast` have no `-mt_mode`, as in BLAST+.

BLAST+ lowers `-num_threads` to the number of CPUs with a warning; LOSAT does neither.

With 16 threads instead of 1, LOSAT ran 11× (`psiblast`) to 16× (`megablast`) faster, and BLAST+ 4.1× to 17×, in 9 standard searches. The two programs scaled alike in six of them; BLAST+ fell behind in `tblastn` (4.1× against 16×, Figure 3**c**), `rpsblast` (7.0× against 14×) and `rpstblastn` (7.2× against 16×). At equal thread counts, LOSAT was 1.2× to 85× faster than BLAST+ in the 9 searches.

<img class="figure-for-light" src="images/fig3_scaling.png" alt="LOSAT and BLAST+ wall time and peak memory across database size, number of queries, and threads" width="100%">
<img class="figure-for-dark" src="images/fig3_scaling_dark.png" alt="LOSAT and BLAST+ wall time and peak memory across database size, number of queries, and threads" width="100%">

**Figure 3.** Wall time (top) and peak memory (bottom) of LOSAT `6739af03d` (orange, filled) and BLAST+ 2.17.0 (grey, open, dashed), warm, on log scales. In the memory panels, points and lines show private memory (`RssAnon`), which the system cannot drop, and the band above them reaches up to peak memory (`max RSS`); for BLAST+ the band is mostly database pages that it maps and the system can drop. **a**, Database size at 16 threads: lines join parts of one database, from 1/128 to all of it, `ref_prok_rep_genomes` in `megablast` (circles) and UniRef50 in `blastp` (diamonds); `core_nt` in `megablast` is a database of its own. **b**, Number of queries at 16 threads in the same two modes. **c**, 1 to 16 threads in `blastp` and `tblastn` (triangles).

## Memory

Memory grows with the size of the query batch, the size of a database volume and `-num_threads`. A `-subject` search, which BLAST+ runs on one thread, can use more memory in LOSAT: `tblastx` of three 1.9-Mb genomes used 571 against BLAST+'s 279 MiB at 16 threads (build `6739af03d`), others above 64 threads ([Threads with `-subject`](differences.md#threads-with--subject)). When memory runs out, a LOSAT search aborts, where BLAST+ ends with exit status `4` ([Differences](differences.md#a-write-that-fails-a-closed-pipe-memory)). Then lower `-num_threads` or split the query file.

In `megablast`, `blastp` and `blastx`, private memory grows little with the database (Figure 3**a**). From 1/128 of `ref_prok_rep_genomes` to all of it, 133× as much data, LOSAT's `megablast` private memory grew 1.6× (218 to 343 MiB) and BLAST+'s grew 1.4× (189 to 261 MiB; its peak RSS, with mapped pages, grew 60×). The number of queries matters more (Figure 3**b**): in `megablast`, private memory rose from 24.3 MiB for 1,000 reads to 743 MiB for 10,000,000 (BLAST+: 37.1 MiB to 8.5 GiB). In `blastp`, LOSAT's rose from 10.3 MiB for 10 proteins to 2.0 GiB for 10,000 and BLAST+'s from 20.3 to 972 MiB; LOSAT used less up to 1,000 proteins and more from 3,000 (213% at 10,000). LOSAT's output was BLAST+'s in every search of Figure 3. With 20 proteins, `tblastn` needed 13.9 MiB of private memory on *E. coli* and 1.1 GiB on GRCh38 (BLAST+: 18.6 MiB and 5.4 GiB).

Under a hard Linux memory limit with no swap (Figure 7), LOSAT kept 16 threads on the whole query down to 0.5 GiB on 1M reads (`megablast`) and zebrafish (`tblastn`), and down to 1 GiB on 10M reads. BLAST+ had to drop threads or split the query there (LOSAT 2.1× to 22× faster). On large mapped databases (`ref_prok_rep_genomes`, `core_nt`), both kept 16 threads (LOSAT 2.3× to 3.2× faster). On GRCh38 `tblastn`, LOSAT was stopped at 0.5 GiB (1 to 16 threads) and used 4 threads at 1 GiB (BLAST+: 2). On many protein queries (`blastp-fast`, 23,879 proteins vs Swiss-Prot), LOSAT needed more memory and did not finish the whole query at 1 or 2 GiB (killed at every thread count), while BLAST+ finished at 16 threads without splitting. At 4 GiB, the next limit tried, LOSAT finished the whole query at 16 threads. In ten parts, it finished at 16 threads at 1 and 2 GiB, 3.8× faster than BLAST+ ([Under a memory limit](https://github.com/satoshikawato/LOSAT/blob/main/benchmarks/v0.2.0/README.md#7-under-a-memory-limit-figure-7)).

<img class="figure-for-light" src="images/fig7_memory_limit.png" alt="Wall time of LOSAT and BLAST+ under hard memory limits in seven searches, and private memory at 1×, 10× and 100× queries" width="100%">
<img class="figure-for-dark" src="images/fig7_memory_limit_dark.png" alt="Wall time of LOSAT and BLAST+ under hard memory limits in seven searches, and private memory at 1×, 10× and 100× queries" width="100%">

**Figure 7.** Wall time under a hard memory limit (**a**–**g**) and private memory as query count grows (**h**) for LOSAT `6739af03d` (orange, filled) and BLAST+ 2.17.0 (grey, open, dashed), on log scales. In **a**–**g**, each point is the fastest setting that finished (16 threads on the whole query unless marked otherwise: "8 thr" is threads, "10 parts" or "100 parts" is the query split into that many parts run one after the other, "none" is no limit); lines join tested limits that finished. In **g**, LOSAT's points at 1 and 2 GiB are split runs; the whole query was killed there. A cross (×) in the bottom band marks a limit where every setting tried was stopped by the memory limit. A limit without any mark was not tried. **h**, Peak private memory (`RssAnon`) of the warm 16-thread runs from Figure 3**b** at 1×, 10× and 100× queries (1× = 100,000 reads in `megablast`, 100 proteins in `blastp`).

Across the 21 published-tool runs of Figure 2 under the same kind of hard memory limit (all processes of each tool together), LOSAT finished at a smaller limit than BLAST+ in three: AMRFinderPlus on a full *E. coli* genome (0.375 against 0.75 GiB, 50% (1/2.0)), SISTR (0.375 against 0.5 GiB, 75% (1/1.3)), and pyani ANIb on 4 genomes (1.5 against 2 GiB, 75% (1/1.3)). In 18 runs both programs finished at the same smallest limit (11 of them at 0.25 GiB, the lowest tried), and in none did LOSAT need a larger one. Where another step of the tool set the memory (as in BUSCO, ECTyper, Prokka and OrthoFinder on three eukaryotes), the smallest limit was the tool's own rather than BLAST's; equal limits also occur where both programs finish from the same step of the tested list ([Published tools under a memory limit](https://github.com/satoshikawato/LOSAT/blob/main/benchmarks/v0.2.0/README.md#published-tools)).

## LOSAT or a faster aligner

LOSAT is made to give BLAST+'s result: the same options, scores, E-values, hits and [output formats](output-formats.md). DIAMOND, MMseqs2 and vsearch use methods of their own, made for speed on many queries, and report fewer or other hits.

<img class="figure-for-light" src="images/fig4_vs_heuristics.png" alt="LOSAT, BLAST+, DIAMOND and MMseqs2 on SCOPe40 and UniRef50" width="100%">
<img class="figure-for-dark" src="images/fig4_vs_heuristics_dark.png" alt="LOSAT, BLAST+, DIAMOND and MMseqs2 on SCOPe40 and UniRef50" width="100%">

**Figure 4.** LOSAT `6739af03d` (orange circles), BLAST+ 2.17.0 (grey squares), DIAMOND 2.2.9 (blue triangles) and MMseqs2 20.ae60e (purple diamonds) at 32 threads. **a**, SCOPe40: more sensitive (AUC1) to the right, faster per query upwards. Dotted lines join LOSAT to BLAST+ in the same mode. A point joined to a faint one ran 200,000 queries or more, and the faint point is the same setting on 10,000, the number of all other points; "indexed" is `-s 7.5` with a precomputed index, "max-seqs 100k" `-s 7.5 --max-seqs 100000`. **b**, UniRef50 with 1,000 queries: time, peak memory and, on the right, the share of BLAST+ `blastp`'s hits found.

SCOPe40 tests sensitivity with proteins of known families (Figure 4**a**). AUC1 is the share of a query's family found before the first wrong hit, averaged over queries. LOSAT's output, and so its AUC1, was the same as BLAST+'s: 0.617 with `blastp`, 3.9× faster, and 0.477 with `blastp-fast`, 5.7× faster. DIAMOND and MMseqs2 can be far faster: DIAMOND's default ran 3,338× faster than BLAST+ `blastp`, with AUC1 0.279. Small differences in AUC1 mean nothing, because the programs ran different numbers of queries.

On UniRef50 (Figure 4**b**), LOSAT's output was the same as BLAST+'s in both modes. Read the times together with the last column, the share of BLAST+ `blastp`'s hits found:

| Program and setting | 100 queries | 1,000 queries | Memory, 1,000 queries | BLAST+ hits found, 1,000 queries |
| --- | ---: | ---: | ---: | ---: |
| BLAST+ `blastp` | 1,068 s | 10,692 s | 16 GiB | 100% |
| LOSAT `blastp` | 379 s | 3,621 s | 0.30 GiB | 100% |
| BLAST+ `blastp-fast` | 91.7 s | 860 s | 16 GiB | 86.2% |
| LOSAT `blastp-fast` | 24.9 s | 207 s | 0.30 GiB | 86.2% |
| DIAMOND default | 44.0 s | 59.7 s | 5.5 GiB | 59.2% |
| DIAMOND `--more-sensitive` | 182 s | 249 s | 7.4 GiB | 85.7% |
| DIAMOND `--ultra-sensitive` | 964 s | 1,758 s | 5.5 GiB | 90.4% |
| MMseqs2 `-s 5.7` (no index) | 236 s | 249 s | 103 GiB | 81.8% |
| MMseqs2 `-s 7.5` (no index) | 260 s | 341 s | 117 GiB | 85.8% |
| MMseqs2 `-s 5.7` (precomputed index) | 13.4 s | 26.8 s | 103 GiB | 81.8% |
| MMseqs2 `-s 7.5` (precomputed index) | 90.8 s | 173 s | 200 GiB | 85.8% |

On SILVA 144 at 16 threads, LOSAT's output was the same as BLAST+'s in all three searches. `vsearch` found 56% of BLAST+'s hits on the 1,000 amplicons:

| Search against SILVA 144 | Program | Time | Memory |
| --- | --- | ---: | ---: |
| 1M shotgun reads (megablast) | LOSAT | 16.8 s | 298 MiB |
| 1M shotgun reads (megablast) | BLAST+ | 59.3 s | 5.7 GiB |
| 1,000 amplicons (QIIME 2) | LOSAT | 437 s | 48.5 MiB |
| 1,000 amplicons (QIIME 2) | BLAST+ | 1,006 s | 533 MiB |
| 1,000 amplicons (QIIME 2) | vsearch | 348 s | 15 GiB |
| 10,000 amplicons (QIIME 2) | LOSAT | 4,407 s | 59.2 MiB |
| 10,000 amplicons (QIIME 2) | BLAST+ | 10,024 s | 582 MiB |

Choose DIAMOND or MMseqs2 for very many protein queries, or vsearch where your amplicon workflow uses it, if you do not need BLAST+'s exact hits. Choose LOSAT when a pipeline, protocol or comparison needs them.

## WebAssembly

The serial build (`wasm32-wasip1`) writes the same bytes as the native Linux x64 program, so it matches BLAST+ 2.17.0 on the release test set apart from the version line. The threaded build (`wasm32-wasip1-threads`) takes `-num_threads`; it is tested in CI, but the release does not claim BLAST+'s output for it ([Platforms and WebAssembly](platforms.md)). Both are slower than native LOSAT, partly because WebAssembly's vector instructions are narrower; WebAssembly `tblastx` gains little from threads.

<img class="figure-for-light" src="images/fig5_webassembly.png" alt="Wall time and peak memory of native LOSAT, WebAssembly LOSAT, and BLAST+ at 16 threads" width="100%">
<img class="figure-for-dark" src="images/fig5_webassembly_dark.png" alt="Wall time and peak memory of native LOSAT, WebAssembly LOSAT, and BLAST+ at 16 threads" width="100%">

**Figure 5.** Time (**a**) and peak memory (**b**) at 16 threads of LOSAT in WebAssembly (`wasm32-wasip1-threads` in Node.js, teal triangles), native LOSAT (orange circles), both build `6739af03d`, and native BLAST+ 2.17.0 (grey squares) in 9 of the standard searches; log scales, better to the left. The percentages are WebAssembly's speed as a share of native LOSAT's.

`psiblast`, `rpsblast` and `rpstblastn` were not run as WebAssembly. Of the other 9 modes, the threaded build was faster than native BLAST+ in 6 at 16 threads (not in `megablast`, `blastx`, `tblastx`) and 7 at 1 thread, and used less memory in 5 (16 threads):

| Search | 1 thread: WebAssembly / native / BLAST+ | Of native speed | 16 threads: WebAssembly / native / BLAST+ | Of native speed |
| --- | ---: | ---: | ---: | ---: |
| `megablast` | 1,767 / 542 / 943 s | 31% | 74.4 / 29.3 / 47.5 s | 39% |
| `dc-megablast` | 378 / 231 / 1,175 s | 61% | 41.9 / 32.5 / 121 s | 77% |
| `blastn` | 880 / 643 / 1,506 s | 73% | 96.5 / 41.5 / 98.7 s | 43% |
| `blastn-short` | 838 / 609 / 694 s | 73% | 56.0 / 40.5 / 59.9 s | 72% |
| `blastp` | 454 / 324 / 938 s | 71% | 32.1 / 20.4 / 67.6 s | 64% |
| `blastp-fast` | 347 / 198 / 854 s | 57% | 38.3 / 13.3 / 58.8 s | 35% |
| `blastx` | 1,107 / 798 / 1,964 s | 72% | 172 / 49.5 / 126 s | 29% |
| `tblastn` | 805 / 534 / 11,731 s | 66% | 52.5 / 33.9 / 2,876 s | 64% |
| `tblastx` | 110 / 74.6 / 149 s | 68% | 52.7 / 5.06 / 9.74 s | 10% |
