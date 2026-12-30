# How LOSAT runs in a browser

[LOSAT Web](https://losat.app) runs BLAST searches in a browser tab, on your own computer. There is nothing to install, and you do not upload your sequences. This page explains how that works.

| Question | Short answer |
| --- | --- |
| Is it the same LOSAT as on the command line? | [Yes](#the-same-search-code-as-the-command-line). The same search gives the same report. |
| Are my sequences sent anywhere? | [No](#your-sequences-stay-on-your-computer). The search runs on your computer. |
| Can I search a large database? | [Yes](#large-databases). LOSAT reads it from your disk in pieces. |
| How fast is it? | [Slower than the `losat` command](#speed), but it uses several processor cores. |
| What is missing? | [Some programs, and searches at NCBI](#what-losat-web-cannot-do). |

## The same search code as the command line

A browser cannot run an ordinary program such as `losat`. It can run WebAssembly, a program format that browsers understand. LOSAT's search code is therefore compiled twice: once into the `losat` command, and once into WebAssembly for LOSAT Web. There is no separate web version of the search.

<img src="images/browser-one-engine.svg" alt="LOSAT's search code is one source, compiled twice: to the losat command and to WebAssembly, a format that browsers can run, for LOSAT Web. The same arguments give the same output bytes in both; tests compare 22 searches at 1 to 32 threads in Chromium, Firefox and WebKit." width="100%">

**One source, two programs.** Give both the same sequences and the same options, and they write the same report. **Run details** shows the `losat` command that repeats your search.

Automated tests check this. They run 22 searches in Chromium, Firefox and WebKit and compare every byte of the reports (`-outfmt` 0, 6 and 7) with those of the `losat` command. For 18 of these searches there are also stored reports of NCBI BLAST+ 2.17.0. LOSAT Web's reports match them, apart from LOSAT's version line and the words of its messages.

## Your sequences stay on your computer

NCBI's Web BLAST sends your query to NCBI and searches there. LOSAT Web searches in the browser tab. Your sequences, databases, file names, options and results are not sent to a server.

<img src="images/browser-data-stay.svg" alt="Inside the browser tab, LOSAT Web takes your sequences, your database and your options, searches and shows the results; none of these is sent. The figure shows three things that cross the tab's edge: the page and the engine come in from LOSAT's own site before a search; an accession goes out to NCBI, EBI, UniProt or CNCB and a sequence comes back, only when you ask for a sequence or an example set; and on losat.app the visit count sends the page address, the type of browser and other details of the visit, listed below the figure, to Google Analytics." width="100%">

**What enters and leaves the browser tab.** Orange arrows leave it, and grey arrows enter it.

LOSAT Web contacts a sequence database only when you ask it to: to fetch a sequence by its accession, to load an example set, or to download NCBI's WindowMasker counts. That site then sees what you asked for, such as the accession.

losat.app counts its visits with Google Analytics. Google receives the page's address and title, the page you came from, the type of browser, operating system and device, the language, the screen size and a random number that stands for the browser. It is also told of events, such as how long the page was in use or a press on a link. From your IP address, Google works out an approximate place, such as the city ([details](https://github.com/satoshikawato/LOSAT/blob/main/docs/web/analytics.md)). None of your sequences, names or options is sent with it.

Results are kept on your disk, in storage that belongs to the browser. Reloading the page clears them, and so does opening LOSAT Web again later. Download the results you want to keep.

## Large databases

A browser tab can use at most 4 GiB of memory for a search, and many BLAST databases are larger than that. LOSAT does not load the whole database. You choose the database folder, and the files stay where they are. LOSAT reads a piece of up to 1 MiB, or one longer sequence, searches it, and goes on to the next.

<img src="images/browser-database-pieces.svg" alt="Left, BLAST+ on the command line: a 27-GB database on disk is mapped into the program's memory, 25 GiB at the peak, far more than the 4 GiB that a tab can hold. Right, LOSAT's WebAssembly build, run in Node.js: the database folder stays on disk, pieces of it are read into the program's memory in blocks of up to 1 MiB or one longer sequence, and the search peaks at 568 MiB, inside the 4 GiB that a tab allows." width="100%">

**A 27-GB database and the 4 GiB of a tab.** Both searches are `megablast` against NCBI's `ref_prok_rep_genomes` at 16 threads. BLAST+ lets the operating system bring the database into memory, and the system can take that memory back when it is needed elsewhere.

LOSAT's value in the figure, 568 MiB, was measured with its WebAssembly program in Node.js, which runs WebAssembly outside a browser. The tests in browsers use small databases, and a database of more than 4 GiB has not been tried in a browser yet.

Your queries and the alignments that are found must fit in the 4 GiB. So must subject sequences given as a FASTA file. For a FASTA file of more than 2.1 GB, LOSAT Web offers **Make database**, and the database it makes is then read in pieces.

## Speed

LOSAT runs more slowly as WebAssembly than as the `losat` command. We timed nine searches with LOSAT v0.2.0:

| | 1 thread | 16 threads |
| --- | --- | --- |
| Speed compared with the `losat` command | 57% to 73% (`megablast`: 31%) | 29% to 77% (`tblastx`: 10%) |
| Faster than NCBI BLAST+ 2.17.0 | in 7 of 9 searches | in 6 of 9 searches |

These times were measured in Node.js, not in a browser ([full table](performance.md#webassembly)). A speed comparison in browsers has not been published yet.

LOSAT Web can use several processor cores at once. With **Threads** on Auto, a small search uses one thread, and a larger one uses up to half of the processors that the browser reports, at most 32. You can also set the number yourself. If your browser does not allow several threads, the search uses one. The report is the same, and **Run details** gives the reason.

## What LOSAT Web cannot do

- **Search NCBI's databases at NCBI.** You need the database, or the subject sequences, on your computer. `-remote` and `-entrez_query` are refused.
- **Run every program.** `deltablast`, `rpsblast`, `rpstblastn`, `rpsbproc` and `blastdbcmd` are among those that only the command line has ([full list](web.md#what-runs-in-losat-web)).
- **Read very large FASTA inputs.** The limit is 2.1 GB of text, or about 6 million reads of 150 nucleotides. Beyond that, split the query into smaller files.
- **Run in old browsers.** It needs Chrome or Edge 97, Firefox 114 or Safari 16.4, or a later version. These numbers come from published compatibility tables, not from our tests. Safari itself, phones and tablets have not been tested.

To use the same engine in a web page of your own, see [WebAssembly and Browser](libraries/webassembly.md).
