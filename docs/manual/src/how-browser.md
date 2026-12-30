# How LOSAT runs in a browser

LOSAT Web and the `losat` package for web pages run the command line's search engine inside a browser tab. There is nothing to install, and queries, databases and results stay on your computer. A tab gives a program less than an operating system does: at most 4 GiB of memory, no direct access to files, and threads only on pages that meet certain conditions. This page shows how LOSAT works inside those limits, and what that costs in speed.

| In a browser tab | What LOSAT does |
| --- | --- |
| No program is installed | [One engine](#one-engine-compiled-twice), compiled from the command line's source |
| A search usually runs on a server | [The search runs in the tab](#your-sequences-stay-in-the-tab); sequences are not sent anywhere |
| At most 4 GiB of memory, and no mapped files | [Reads the database in place](#a-database-larger-than-the-tabs-memory), piece by piece |
| Threads only on isolated pages | [Uses them where the page allows](#threads-in-a-tab), and one thread elsewhere |
| Vector instructions of 128 bits | [The same steps, more slowly](#what-it-costs-speed) than the native program |

## One engine, compiled twice

LOSAT Web is not a JavaScript rewrite. It compiles the command line's Rust search code to WebAssembly—a binary format browsers run—with a thin adapter and the same option tables.

<img src="images/browser-one-engine.svg" alt="LOSAT's search code is one source, compiled twice: to the losat command and, with an adapter that connects it to the page, to the WebAssembly engine of LOSAT Web in a browser tab. The same arguments give the same output bytes in both; tests compare 22 searches at 1 to 32 threads in Chromium, Firefox and WebKit." width="100%">

**One source, two programs.** The tests run 22 searches of `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` in the three browsers and compare their `-outfmt` 0, 6 and 7 output, byte for byte, with that of the `losat` command built from the same source. WebKit is the one that comes with the test tool Playwright, not Safari.

Eighteen of those 22 match stored BLAST+ 2.17.0 output apart from LOSAT's version line and message words; seven database searches match its `-outfmt` 6 at 1 and 4 threads. Browser `psiblast` tests compare single outputs with the command line; Node.js compares `-outfmt` 0, 6, 7 and PSSMs. Each engine file's SHA-256 is checked before use.

## Your sequences stay in the tab

NCBI's Web BLAST runs on NCBI's servers to search hosted databases without downloads. LOSAT Web runs in your tab: sequences, names, file names, options and results stay in the browser. Remote options (`-remote`, `-entrez_query`, `blast_formatter -rid`) are refused.

<img src="images/browser-data-stay.svg" alt="Inside the browser tab, LOSAT Web takes your sequences, your database and your options, searches and shows the results; none of these is sent. Three things cross the tab's edge: the page and the engine come in from LOSAT's own site before a search; an accession goes out to NCBI, EBI, UniProt or CNCB and a sequence comes back, only when you ask for a sequence or an example set; and on losat.app the visit count sends the page address and browser data to Google Analytics." width="100%">

**What crosses the edge of the tab.** Orange arrows leave the tab, grey ones enter it. The visit count of losat.app sends the page's address and title, browser data, an approximate place and a random number for the browser, and none of your sequences, names or options.

The page loads from its own site and checks for newer releases on open and at most hourly. Outside downloads happen only on request: accessions (no cookies or referrer; "Fastest" asks each site for one fixed public record first), example sets, or NCBI WindowMasker counts. Blocking analytics does not change searches.

Results stay in private browser storage under token names (on disk until LOSAT Web next opens in that browser), or tab memory up to 512 MB. Reloading clears the form, results and chosen files; downloaded examples and counts stay until deleted.

## A database larger than the tab's memory

A browser tab gives WebAssembly at most 4 GiB of memory, and a page cannot map a file into it. On the command line, BLAST+ maps the database files into its memory, and the system loads the pages that the search reads. NCBI's `ref_prok_rep_genomes` takes 27 GB on disk. In a `megablast` search of it at 16 threads, BLAST+ had 25 GiB in memory at its peak, most of it mapped database.

LOSAT does not need the database in memory: on the command line it already reads a database in blocks of up to 1 MiB into buffers that it uses again ([The database: read in pieces, not mapped](why-faster.md#the-database-read-in-pieces-not-mapped)). The browser engine is the same code, so it reads the same blocks. You choose the database folder, the files stay where they are, and for each block the engine asks the browser for those bytes of the file. No database file is copied whole into the tab's memory or into the browser's storage, and nothing is sent to a server.

<img src="images/browser-database-pieces.svg" alt="Left, BLAST+ on the command line: a 27-GB database on disk is mapped into the program's memory, 25 GiB at the peak, far more than the 4 GiB that a tab can hold. Right, LOSAT in a browser tab: the database folder stays on disk and one piece at a time is read into the tab's memory, which can hold 4 GiB; LOSAT's WebAssembly build, run in Node.js, peaked at 568 MiB in this search." width="100%">

**A 27-GB database and the 4 GiB of a tab.** In each panel the bars are drawn to one scale. Both searches are `megablast` against `ref_prok_rep_genomes` at 16 threads. LOSAT's value is that of its WebAssembly build run in Node.js.

A small read through the browser takes about a millisecond, far longer than a read by the operating system. When LOSAT reads a file in order, it therefore asks for more than the next block. It also keeps some of what it has read, as an operating system keeps files in its cache: up to 8 MiB per thread, and up to 120 MiB per search for bytes that are asked for again.

What has to fit in the 4 GiB is the rest: the queries, the lookup tables and the alignments. A FASTA file given as `-subject` is not read in pieces. It is loaded whole, so LOSAT Web takes one of up to 2.1 GB and offers **Make database** for a larger one. The database that this makes is read in pieces like any other.

## Threads in a tab

Multiple threads need shared memory, one block all threads access. Browsers allow it only on a cross-origin isolated page—served with two isolation headers, as `losat.app` is. Searches run in workers so the page stays free.

<img src="images/browser-threads.svg" alt="Left, an isolated page like losat.app, whose two headers allow shared memory: one search runs on 8 threads that share one memory of up to 4 GiB; up to 32 threads are possible, and Auto uses at most half of the processors and fewer for a small input. Right, a page without the two headers: the same search runs on one thread with its own memory, gives the same output, and Run details say why: this page is not cross-origin isolated." width="100%">

**Threads need shared memory.** Each numbered square is a thread, a worker of the browser that searches beside the page. The two headers are `Cross-Origin-Opener-Policy: same-origin` and `Cross-Origin-Embedder-Policy: require-corp`.

"Auto" picks 1 thread under 20,000 bytes, up to 8 under 1,000,000, and up to 32 from there (at most half the processors). The threaded engine reserves 4 GiB less 64 KiB, stepping down to 1 GiB. Without isolation, 1 GiB, or thread support, it runs serially and notes why in **Run details** after **Serial because**.

## What it costs: speed

Published WebAssembly timings are Node.js runs of LOSAT v0.2.0's threaded command module, not a browser ([WebAssembly](performance.md#webassembly)). In those nine searches, it reached 57%–73% of native LOSAT at 1 thread (`megablast`: 31%) and 29%–77% at 16 (`tblastx`: 10%), faster than native BLAST+ 2.17.0 in 7 of 9 at 1 thread and 6 of 9 at 16.

<!-- BROWSER-TIMINGS -->

WebAssembly's 128-bit vectors handle half AVX2's cells (8 or 16 vs 16 or 32); their share of the gap was not measured. Node.js runs found v0.2.0 costs fixed since: allocation-lock waits in 16-thread `blastx` (16.45 to 7.66 s, 100 genes vs Swiss-Prot) and an older table in 16-thread `megablast` (5.47 to 3.59 s, contigs on one `ref_prok_rep_genomes` volume). In 8-thread `tblastx` (493 nt vs 4.6 Mb), single-thread translation took 28.6%–36.2% (also native; now shared). First searches run while the browser optimizes code (Node.js threads contend on one counter), so later runs can be faster.

## Limits

LOSAT Web is a **Preview** outside the release's NCBI parity claim, like the threaded WASI module (only the serial WASI command module is inside it). It omits `deltablast`, `rpsblast`, `rpstblastn`, `rpsbproc`, `blastdbcmd`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck` and `cleanup-blastdb-volumes.py`. The `losat` package is built from the repository, not npm.

FASTA inputs (decompressed, joined) cap at 2.1 GB. With short names, about 6 million 150-nt reads fit; 9 million reads or 3.6 million 350-aa proteins fail ("This input needs more memory than the browser can give."), and searches need more memory than loading. Databases have no size cap here, only 1,024 open files at once (untested: "Too many open files, please raise the open file limit").

Feature tables (untested) list Chrome/Edge 97, Firefox 114 and Safari 16.4 for searches, Firefox 145 for threads, Chrome/Edge 108 for disk results. Safari itself has not been tested; tests run Playwright's WebKit, not Safari. No real phone or tablet (iPhone, iPad, or others), Windows 10/11, Intel Mac or older browser has been tested.

## How we know

Engine or web changes run about 700 real-engine tests in Chromium, Firefox and Playwright's WebKit on Ubuntu 24.04 from one commit, checking outputs, requests and database searches (folder in Chromium, files elsewhere). Manual runs passed 2026-12-21 on Windows Server 2025 (Chromium, Edge, Firefox 159) and macOS 15.8.3 arm64 (Chromium 159, WebKit 27.2).

The [WebAssembly](performance.md#webassembly) table timed LOSAT v0.2.0 (`6739af03d`) in Node.js on two Xeon Gold 6338 CPUs, pinned to one, warm cache (median of three); BLAST+ 2.17.0 ran alongside for 5 rows and from the main benchmark for 13 (native within 2%).
