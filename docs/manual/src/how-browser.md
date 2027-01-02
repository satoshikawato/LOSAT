<!-- description: LOSAT Web runs BLAST searches in your browser without uploading sequences. See how reports match losat, how large databases work, and how long searches take. -->

# How LOSAT runs in a browser

[LOSAT Web](https://losat.app) runs BLAST searches in a browser tab on your own computer. There is nothing to install, and you do not upload your sequences.

| Question | Short answer |
| --- | --- |
| Same results as `losat`? | [Yes](#same-program-same-results). Same search code, same report. |
| Do my sequences leave my computer? | [No](#your-sequences-stay-on-your-computer). The search runs in your tab. |
| Can I search a large database? | [Yes](#searching-large-databases). LOSAT reads it from disk in pieces. |
| How long will I wait? | [Longer than with `losat`](#how-long-a-search-takes): about 1.6 to 12 times as long in Chromium (base of Chrome and Edge) and 1.7 to 24 in Firefox (nine searches, development version of LOSAT). Some were quicker than command-line BLAST+, others slower. |
| What is missing? | [Some programs and NCBI server searches](#what-losat-web-cannot-do). |
| Which browser? | [Minimum versions and tested browsers](#browser-requirements). |

## Same program, same results

A browser cannot run a command-line program such as `losat` directly. Instead, LOSAT Web uses WebAssembly, a format that lets browsers run a full program in a tab. LOSAT Web runs the same search code as the `losat` command and checks your options the same way; it is not a second program rewritten for the web.

<img src="images/browser-one-engine.svg" alt="LOSAT's search code is written once, built as both the losat command and LOSAT Web in a browser tab. For the same version, sequences, and options, both write the same report; tests compare their reports on 22 searches at 1 to 32 threads in Chromium, Firefox, and Playwright's WebKit." width="100%">

**One search code, two ways to run it.** Give the same version of `losat` and LOSAT Web the same sequences and options, and they write the same report.

Automated tests run 22 searches (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`) from 1 to 32 threads (parallel tasks across processor cores). In Chromium, Firefox, and Playwright's WebKit, LOSAT Web writes the same pairwise and tabular reports (`-outfmt` 0, 6, 7) as the `losat` command of the same version. Chrome and Edge are built on Chromium; Playwright's WebKit is a test browser, not Safari. Eighteen of the 22 searches also match NCBI BLAST+ 2.17.0 in the formats with stored BLAST+ output, apart from LOSAT's version line and the words of its messages. For `psiblast`, browser tests compare some outputs of small runs against `losat`.

## Your sequences stay on your computer

NCBI's Web BLAST uploads your query to NCBI's servers and searches there. LOSAT Web runs the search in your browser tab instead. Your sequences, their names, databases, file names, options, and results are not sent to any server.

<img src="images/browser-data-stay.svg" alt="Inside the browser tab, LOSAT Web takes your sequences, database, and options, runs the search, and displays the results without sending them out. Outside the tab, the page and program load from LOSAT's site before a search; accessions go to NCBI, EBI, UniProt, or CNCB and sequences come back only when you ask; and on losat.app a visit counter sends the page address, browser type, and other visit details listed below to Google Analytics." width="100%">

**What stays in your tab and what uses the network.** Across the tab's edge, orange arrows go out and grey arrows come in.

LOSAT Web contacts an external sequence site only when you ask: to fetch a sequence by accession (from NCBI, EBI, UniProt, or CNCB, without cookies), load an example set, or download NCBI's WindowMasker counts. Of what you give LOSAT Web, only the accession, taxonomy ID, or public file address goes out; the site it contacts also sees your IP address, as with any web page.

losat.app counts visits with Google Analytics. Google receives the page's address and title, the page you came from, the type of browser, operating system and device, the language, the screen size, and a random number that stands for your browser. Google is also told of events, such as how long the page was in use or when you click a link. From your IP address, Google works out an approximate place, such as the city ([details](https://github.com/satoshikawato/LOSAT/blob/main/docs/web/analytics.md)). None of your sequences, sequence names, file names, options, or results are sent to Google, and blocking Google Analytics does not affect searches.

Results stay on your disk in private browser storage (or in tab memory, up to 512 MB, if private storage is blocked). Reloading the page clears the form, your results, and access to files you picked (you simply pick them again); opening LOSAT Web again later removes stored results from closed tabs. Download any results you want to keep, or save completed searches with [**Save session**](web.md#keeping-searches-and-sessions) to reopen later (one file holding your sequences, not databases).

## Searching large databases

Keep your BLAST database on your computer and pick it with **Choose folder…** or **Choose files…**. A browser tab allows at most 4 GiB of memory for a search, yet many databases are larger. LOSAT Web does not need the whole database in memory: your files stay on disk, and the search takes pieces of up to 1 MiB (or one longer sequence whole), just as the `losat` command does. The browser keeps what was read while there is room, at most 1 GiB besides the search's 4 GiB, so a smaller database that many queries go through may stay in memory whole.

<img src="images/browser-database-pieces.svg" alt="Left, command-line BLAST+ searching a 27-GB database: the operating system keeps database files in memory as they are read, peaking at 25 GiB, well above the 4 GiB a browser tab allows. Right, a development version of LOSAT in Chromium: the 27-GB database stays on disk, pieces of up to 1 MiB or one longer sequence are read in, and the search peaks at 292 MiB inside the 4-GiB limit, while the whole browser peaks at 5.0 GiB." width="100%">

**A 27-GB database and a tab's 4-GiB limit.** Both sides show a 16-thread `megablast` search of NCBI's `ref_prok_rep_genomes` (right: a development version of LOSAT in Chromium). BLAST+ lets the operating system keep database files in memory as they are read (25 GiB peak)—memory the system can take back when needed, though a tab cannot open files that way.

Both Chromium and Firefox searched that 27-GB database (development version, 16 threads) with the same report as `losat`. In Chromium, the search's own memory—the part capped at 4 GiB—peaked at 292 MiB. Separately, the whole browser used more: 5.0 GiB in Chromium and 6.0 GiB in Firefox (an upper estimate: browsers run as several programs, sharing memory that counts more than once). Other searches below needed up to 2.9 GiB for the search (Chromium) and 8.1 GiB for the whole browser.

Queries, alignments, and FASTA subject files must still fit inside a tab's 4 GiB. A FASTA file's sequences stay in memory during a search (up to 2.1 GB of text); for a larger subject file, **Make database** builds a BLAST database in your browser so LOSAT can read it in pieces.

## How long a search takes

We timed [nine searches](performance.md#speed-and-memory-by-program) on one Linux workstation (development version of LOSAT, 16 threads); your computer will differ. In seven, Chromium took about 1.6 to 3.7 times as long as `losat` and Firefox 1.7 to 4.8. `blastp-fast` took about 7 times as long in Chromium and 9 in Firefox, `tblastx` 12 and 24.

Against command-line BLAST+ 2.17.0 on the same computer (also 16 threads), the search engine in Chromium was quicker in five, took about as long in `blastn`, and was slower in three; in Firefox, quicker in four and slower in five. Each row has its own sequences and database; compare along a row. [Other searches of the same kind can differ widely](performance.md#many-searches-one-mode-at-a-time).

| Search | `losat` | Chromium | Firefox | BLAST+ |
| --- | ---: | ---: | ---: | ---: |
| `megablast` | 21 s | 78 s | 85 s | 49 s |
| `dc-megablast` | 31 s | 50 s | 59 s | 120 s |
| `blastn` | 41 s | 99 s | 133 s | 93 s |
| `blastn-short` | 29 s | 47 s | 50 s | 60 s |
| `blastp` | 18 s | 57 s | 89 s | 66 s |
| `blastp-fast` | 13 s | 93 s | 120 s | 58 s |
| `blastx` | 46 s | 79 s | 97 s | 123 s |
| `tblastn` | 34 s | 56 s | 67 s | 2,876 s |
| `tblastx` | 4.5 s | 53 s | 108 s | 9.5 s |

Browser times omit the form and result view. LOSAT Web can take longer. We timed two searches in LOSAT Web itself, in Chromium: `blastp` took 66 s, against 57 s in the table and about as long as BLAST+; `tblastx` took 53 s, as in the table. The operating system already held the database files in memory; reading from disk is not counted and adds time. Each browser time is a tab's first search; later runs of the same kind can be quicker once the browser optimizes the program. `psiblast` was not timed; BLAST+'s `tblastn` time comes from the [benchmark table](performance.md#speed-and-memory-by-program).

LOSAT Web can use several processor cores (threads) at once without freezing the page. With **Threads** on **Auto**, a small search uses 1 thread, and a larger one uses up to half of the processors your browser reports, at most 32; you can also pick a number up to that processor count (at most 32). If your browser does not allow multiple threads, the search uses 1 thread with the same report, and **Run details** explains why.

## What LOSAT Web cannot do

- **Search NCBI's databases at NCBI.** A BLAST database must be on your computer (subject sequences can also be fetched); `-remote`, `-entrez_query`, and `blast_formatter -rid` are refused.
- **Run every LOSAT program.** `deltablast`, `rpsblast`, `rpstblastn`, `rpsbproc`, and `blastdbcmd` are among the programs not in LOSAT Web ([full list](web.md#what-runs-in-losat-web)).
- **Load very large FASTA files directly.** The limit is 2.1 GB of text after decompression, or less for millions of short sequences (about 8 million 150-nucleotide reads fit when sequence names are short; 9 million are refused). Split large queries; use **Make database** for large subjects. One very long sequence can be too long to search even within 2.1 GB. With a short query and up to 8 threads, the limit for one subject sequence is about 1.9 billion letters in BLASTN, 1.4 billion in TBLASTX, and 1.3 billion in TBLASTN. A longer query or more threads can lower it (with 16 or more threads, BLASTN does not complete at 1.9 billion letters).

## Browser requirements

From published compatibility tables (not our own tests), LOSAT Web needs at least:

| Feature | Chrome / Edge | Firefox | Safari |
| --- | ---: | ---: | ---: |
| Running a search | 97+ | 114+ | 16.4+ |
| Multiple threads | 97+ | 145+ | 16.4+ |
| Keeping results on disk while the tab is open | 108+ | 114+ | 16.4+ |

Automated tests run in Chromium, Firefox, and Playwright's WebKit (not Safari itself). Safari itself, phones, and tablets have not been tested.

To use LOSAT in a web page of your own, see [WebAssembly and Browser](libraries/webassembly.md).
