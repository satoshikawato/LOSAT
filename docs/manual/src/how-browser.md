# How LOSAT runs in a browser

LOSAT Web and the `losat` package for web pages run the command line's search engine inside a browser tab. There is nothing to install, and queries, databases and results stay on your computer. A tab gives a program less than an operating system does: at most 4 GiB of memory, no direct access to files, and threads only on pages that meet certain conditions. This page shows how LOSAT works inside those limits, and what that costs in speed.

| In a browser tab | What LOSAT does |
| --- | --- |
| No program is installed | [One engine](#one-engine-compiled-twice), compiled from the command line's source |
| A search usually runs on a server | [The search runs in the tab](#your-sequences-stay-in-the-tab); sequences are not sent anywhere |
| At most 4 GiB of memory, and no mapped files | [Reads the database in place](#a-database-larger-than-the-tabs-memory), piece by piece |
| Threads only on isolated pages | [Uses them where the page allows](#threads-in-a-tab), and one thread elsewhere |
| Narrower vector instructions than the native program can use | [Computes 8 or 16 cells of an alignment at once](#what-it-costs-speed), not 16 or 32 |

## One engine, compiled twice

LOSAT Web is not a JavaScript rewrite. It is the command line's Rust search code, compiled to WebAssembly, a binary format that browsers can run. An adapter connects it to the page and passes it your options as the same list of arguments that the `losat` command takes. The engine checks them with the command line's own tables. The adapter adds no search code of its own.

<img src="images/browser-one-engine.svg" alt="LOSAT's search code is one source, compiled twice: to the losat command and, with an adapter that connects it to the page, to the WebAssembly engine of LOSAT Web in a browser tab. The same arguments give the same output bytes in both; tests compare 22 searches at 1 to 32 threads in Chromium, Firefox and WebKit." width="100%">

**One source, two programs.** The tests run 22 searches of `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx` in the three browsers and compare their `-outfmt` 0, 6 and 7 output, byte for byte, with that of the `losat` command built from the same source. WebKit is the one that comes with the test tool Playwright, not Safari.

Eighteen of those 22 searches have stored output from NCBI BLAST+ 2.17.0, and LOSAT Web matches it in the formats stored for them, apart from LOSAT's version line and message words. Seven database searches in the three browsers match BLAST+ 2.17.0's stored `-outfmt` 6 output on the same terms, at 1 and 4 threads. For PSI-BLAST, the browser tests compare single outputs with those of the `losat` command. Its `-outfmt` 0, 6 and 7 and its PSSM files are compared with the command's in Node.js, a program that runs WebAssembly outside a browser. There, some of the reports are also compared with stored BLAST+ 2.17.0 output. Before running an engine file, the page checks its SHA-256 checksum and refuses any other file.

## Your sequences stay in the tab

NCBI's Web BLAST runs on NCBI's servers, so you can search hosted databases without downloading them. LOSAT Web runs in your tab instead. Your sequences, their names, file names, results and search options stay in the browser, except for the accession, taxonomy ID or public file address of a download you ask for. The options `-remote`, `-entrez_query` and `blast_formatter -rid`, which would use NCBI's servers, are refused.

<img src="images/browser-data-stay.svg" alt="Inside the browser tab, LOSAT Web takes your sequences, your database and your options, searches and shows the results; none of these is sent. The figure shows three things that cross the tab's edge: the page and the engine come in from LOSAT's own site before a search; an accession goes out to NCBI, EBI, UniProt or CNCB and a sequence comes back, only when you ask for a sequence or an example set; and on losat.app the visit count sends the page address, the type of browser and other details of the visit, listed below the figure, to Google Analytics." width="100%">

**What crosses the edge of the tab.** Of the arrows that cross its edge, orange ones leave and grey ones enter. The visit count of losat.app sends Google the page's address and title, the page you came from, the type of browser, operating system and device, the language, the screen size and a random number that stands for the browser. It also reports events, such as how long the page was in use or a press on a link. From your IP address, Google works out an approximate place, such as the city ([details](https://github.com/satoshikawato/LOSAT/blob/main/docs/web/analytics.md)). None of your sequences, names or options is sent with it.

LOSAT's own files come from its own site, which the page also checks for a newer release when opened and at most once an hour when shown again. The losat.app site also loads Google's visit counter, though blocking it does not change searches. Everything else is fetched only when you ask: sequences by accession, without cookies; larger example sets by public file address; or NCBI's WindowMasker counts, for which NCBI gets the taxonomy ID.

While the tab is open, results stay in private browser storage under names that say nothing about your data. After you close the tab they stay on disk until LOSAT Web is next opened in that browser. Where the browser does not allow private storage, results stay in the tab's memory, up to 512 MB. Reloading clears the form, results and access to chosen files, while downloaded examples and WindowMasker counts stay until you delete them.

## A database larger than the tab's memory

A browser tab gives WebAssembly at most 4 GiB of memory, and a page cannot map a file into it. On the command line, BLAST+ maps the database files into its memory, and the system loads the pages that the search reads. NCBI's `ref_prok_rep_genomes` takes 27 GB on disk. In a `megablast` search of it at 16 threads, BLAST+ had 25 GiB in memory at its peak, most of it mapped database. The system can take these pages back, so BLAST+ does not need 25 GiB; what a tab lacks is the mapping.

LOSAT does not need the database in memory: on the command line it already reads a database in blocks of up to 1 MiB, or a longer sequence whole, into buffers that it uses again ([The database: read in pieces, not mapped](why-faster.md#the-database-read-in-pieces-not-mapped)). The browser engine is the same code, so it reads the database in the same way. You choose the database folder, the files stay where they are, and for each block the engine asks the browser for those bytes of the file. The database is never copied whole into the tab's memory or into the browser's storage, and none of it is sent to a server. The browser tests use small databases. In WebAssembly, LOSAT has so far searched a database of more than 4 GiB only in Node.js, not in a browser.

<img src="images/browser-database-pieces.svg" alt="Left, BLAST+ on the command line: a 27-GB database on disk is mapped into the program's memory, 25 GiB at the peak, far more than the 4 GiB that a tab can hold. Right, LOSAT's WebAssembly build, run in Node.js: the database folder stays on disk, pieces of it are read into the program's memory in blocks of up to 1 MiB or one longer sequence, and the search peaks at 568 MiB, inside the 4 GiB that a tab allows." width="100%">

**A 27-GB database and the 4 GiB of a tab.** In each panel the bars are drawn to one scale, except the marker of the piece. Both searches are `megablast` against `ref_prok_rep_genomes` at 16 threads. LOSAT's value is that of its WebAssembly build run in Node.js.

A small read through the browser takes about a millisecond. When LOSAT reads a file in order, it therefore asks for more than the next block. It also keeps some of what it has read, as an operating system keeps files in its cache: up to 8 MiB per thread, and up to 120 MiB per search for bytes that are asked for again.

What has to fit in the 4 GiB is the rest: the queries, the lookup tables and the alignments. A FASTA file given as `-subject` is not read in pieces. It is loaded whole, so LOSAT Web takes one of up to 2.1 GB and offers **Make database** for a larger one. The database that this makes is read in pieces like any other.

## Threads in a tab

Running on several threads needs shared memory, one block of memory that all threads can access together. Browsers allow shared memory only on a cross-origin isolated page. The site sends such a page with two HTTP headers, short instructions to the browser that keep the page separate from other sites. Searches run in browser workers, background threads beside the page, so the page stays free.

<img src="images/browser-threads.svg" alt="Left, an isolated page like losat.app, whose two headers allow shared memory: one search runs on 8 threads that share one memory of up to 4 GiB; up to 32 threads are possible, and Auto uses at most half of the processors and fewer for a small input. Right, a page without the two headers: the same search runs on one thread with its own memory, gives the same output, and Run details say why: this page is not cross-origin isolated." width="100%">

**Threads need shared memory.** Each numbered square is one thread. On losat.app, the two headers that enable shared memory are `Cross-Origin-Opener-Policy: same-origin` and `Cross-Origin-Embedder-Policy: require-corp`.

With **Threads** on Auto, LOSAT Web uses one thread for a small input and more for a larger one. It picks at most half of the processors the browser reports, and never more than 32. You can also choose a number yourself, up to the browser's reported processors and at most 32.

A threaded search reserves room for up to 4 GiB of memory. This is an upper limit, not memory in use. Where the browser refuses, LOSAT asks for less, down to 1 GiB. If the page is not isolated, if not even 1 GiB can be reserved, or if the browser lacks the thread support LOSAT uses, the search runs on one thread instead. The output is the same, and **Run details** shows why after **Serial because**.

## What it costs: speed

The table in [WebAssembly](performance.md#webassembly) times nine searches. Its WebAssembly runs were not made in a browser. They are runs of LOSAT v0.2.0's command-line program for several threads, compiled to WebAssembly, in Node.js. Native LOSAT is the ordinary `losat` program, compiled for the processor. WebAssembly reached 57% to 73% of native LOSAT's speed at 1 thread, except `megablast` at 31%. At 16 threads it reached 29% to 77%, except `tblastx` at 10%. It was faster than native BLAST+ 2.17.0 in 7 of the 9 searches at 1 thread and in 6 at 16.

Since v0.2.0, three costs were found and removed. The first two were timed before and after the fix, with development builds in Node.js. For the third, this page gives only its share of the search before the fix, measured with a development build of LOSAT's WebAssembly engine:

- **Threads waiting for memory in `blastx`.** In threaded WebAssembly, all threads share one lock when asking for memory. Reusing two working areas per thread cut a 16-thread search of 100 genes against Swiss-Prot from 16.45 to 7.66 seconds.
- **Extra memory reads in `megablast`.** With a large query batch, WebAssembly followed a chain of reads for each word instead of using native LOSAT's packed lookup table. Switching to the packed table cut a 16-thread search of bacterial draft contigs against one `ref_prok_rep_genomes` volume from 5.47 to 3.59 seconds.
- **One thread translating a long subject in `tblastx`.** On a 493-nucleotide cDNA against a 4.6-megabase genome at 8 threads, one thread translated the whole subject while the others waited. That step took 28.6% to 36.2% of the search before all free threads were put to work on it. Native LOSAT had this cost too. It has not been shown to be the reason for `tblastx`'s 10% in v0.2.0.

To extend a hit with gaps, BLAST fills a matrix of scores. Vector instructions compute several cells of it at once ([Gapped alignment](why-faster.md#gapped-alignment-many-cells-per-instruction)). WebAssembly's compute 8 or 16 cells, and native LOSAT's compute 16 or 32 on processors that have AVX2. In a browser, the first search on a page runs while the browser is still optimizing the engine's code, so later searches of the same kind can be faster.

No speed comparison of LOSAT in a browser with native LOSAT or with BLAST+ has been published yet. Also missing are timings of the nine searches after the three fixes above, WebAssembly timings for `psiblast`, and a measurement of how much of the gap comes from the narrower vector instructions.

## Limits

LOSAT Web is a **Preview**: the release's claim to match BLAST+ does not cover it. Of LOSAT's WebAssembly builds, the claim covers only the command-line program for one thread, which runs outside the browser, for example in Node.js. LOSAT Web omits `deltablast`, `rpsblast`, `rpstblastn`, `rpsbproc`, `blastdbcmd`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck` and `cleanup-blastdb-volumes.py`. The `losat` package is built from the repository, not published on npm.

A FASTA input can hold at most 2.1 GB of text after decompression, counted across all inputs joined in one run. Even below 2.1 GB, many records can exceed browser memory: with short names and enough computer memory, LOSAT Web accepts about 6 million 150-nucleotide reads, while 9 million fail with "This input needs more memory than the browser can give." A search needs more memory than loading does, so an accepted input can still fail. LOSAT Web sets no limit of its own on a database's size; at most 1,024 of its files can be open at once, and no test has reached that.

According to the compatibility tables of MDN, a reference site for web developers, and not to our tests, a search needs at least Chrome or Edge 97, Firefox 114 or Safari 16.4. Among those browsers, several threads raise the minimum for Firefox to 145, and keeping results on disk raises it for Chrome and Edge to 108. Safari itself has not been tested, because the tests run Playwright's WebKit rather than Safari. No real phone or tablet, including iPhones and iPads, has been tested, nor have Windows 10, Windows 11, Intel Macs or older browsers.

## How we know

On every change to the engine or web files, automated checks build the serial and threaded browser engines and the native `losat` command from the same source. They run about 700 real-engine tests in each of Chromium, Firefox and WebKit on Ubuntu 24.04, checking search outputs, network requests and database searches. Windows and macOS are not run on every change. The same tests, started by hand on 2026-12-21, passed on Windows Server 2025 in Chromium 159, Microsoft Edge 159 and Firefox 159, and on macOS 15.8.3 on arm64 in Chromium 159 and WebKit 27.2.

The [WebAssembly](performance.md#webassembly) timings compare LOSAT v0.2.0 in Node.js with native LOSAT of the same build and native BLAST+ 2.17.0 on Linux, taking the median of three runs with the database already in the system's cache. Machine details, how the BLAST+ rows were matched, and full tables appear in the [v0.2.0 benchmark report](https://github.com/satoshikawato/LOSAT/blob/main/benchmarks/v0.2.0/README.md).
