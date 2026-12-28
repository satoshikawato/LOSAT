# Why LOSAT is one small file

LOSAT v0.2.0 puts all 22 of its programs in one 42.9 MB executable. In NCBI BLAST+ 2.17.0, 20 of them are separate executables totaling 606.9 MB, 14 times as much. Most of the gap has one cause: every BLAST+ file carries its own copy of the shared parts, while LOSAT holds them once. LOSAT's code itself is not smaller.

All sizes are for the published Linux x86_64 files unless noted (1 MB = 1,000,000 bytes, 1 KB = 1,000 bytes). [How the sizes were measured](#how-the-sizes-were-measured) lists what is compared.

## The same parts in 20 files

<img src="images/compact-programs.svg" alt="Bars of the 20 BLAST+ programs, from 21.9 to 36.1 MB each and 606.9 MB in all, and one bar of 42.9 MB for losat with all 22 programs. Every BLAST+ bar is made of the same kinds of parts: BLAST itself, data types and their input and output, a general base, and in most of them network code.">

**The 20 BLAST+ files and `losat` on one scale.** Colors group each BLAST+ file's code by purpose. In every one of the 20 programs, at least 98.8% of the examined bytes also appear in another.

For one program alone, BLAST+ is smaller (`blastp` is 36.1 MB). For any two of the 20, LOSAT is smaller: even `dustmasker` and `blastdb_aliastool`, the two smallest, total 43.9 MB.

## Shared parts in every file, or once

BLAST+ is built on the NCBI C++ Toolkit. Each published file holds its own copy of the Toolkit parts it uses, so each runs without the others. As a result, 20 files hold 20 sets of shared parts.

In LOSAT, you run `blastp` as `losat blastp` or through a link or file named `blastp` ([Coming from NCBI BLAST+](from-ncbi-blast.md)). The name chooses the program, while one set of shared parts serves all 22.

<img src="images/compact-layout.svg" alt="Left, BLAST+: the files blastp (36.1 MB), blastn (36.1 MB) and segmasker (22.4 MB) each hold 14 to 57 KB of their own and a full set of shared parts. Right, LOSAT: one file of 42.9 MB, in which the name chooses the program and one set of parts serves all of them.">

**BLAST+ repeats shared parts in every file; LOSAT holds them once.** On the left, "own" counts functions and data found in none of the other 19 BLAST+ files (only 14 KB of `segmasker`'s 22.4 MB). On the right, it is that program's module in `losat`. Because the two are counted differently, do not compare them.

## BLAST+ in one file would be about the same size

Across the 20 files, the examined functions and data total 249.0 MB. Counting items with the same name, kind and size once lowers that to 16.6 MB, one fifteenth. Scaling the 606.9 MB total by that factor gives an estimate of about 40 MB for all 20 in one file, close to LOSAT's 42.9 MB.

<img src="images/compact-once.svg" alt="Three bars: the 20 BLAST+ files, 607 MB; BLAST+ with every shared part counted once, about 40 MB, an estimate; LOSAT, 42.9 MB.">

**Holding parts once makes the difference, not the programming language.** The dashed bar is an estimate from that calculation; nobody built such a file.

## One program against LOSAT

`losat` has 1.8 times `blastp`'s machine code (the instructions the processor runs). Two things explain why: it holds all 22 programs, and its search code keeps specialized versions for different kinds of search, which makes searches faster ([Why LOSAT is faster and uses less memory](why-faster.md)). In that search code, 207 functions exist in 1,297 versions, 5.5 MB together.

<img src="images/compact-sections.svg" alt="Contents of blastp and losat in MB: machine code 19.4 and 34.5; constant data 4.5 and 2.6; names of functions and others 6.6 and 2.8; tables for exceptions 4.2 and 1.9; other 1.3 and 1.2.">

**What is inside `blastp` and `losat`.** `losat` has more machine code, but less than half as much space for "names of functions and others" and for "tables for exceptions" (data used to handle errors).

Of `blastp`'s examined code, about 20% is BLAST itself, 42% is data types and their input/output, 22% is a general base, and 15% is network code. LOSAT reads and writes the formats its programs need and has no network code, so searches on NCBI's servers (`-remote`) are not available.

## Downloads

| Release file | BLAST+ 2.17.0 | LOSAT v0.2.0 | LOSAT / BLAST+ |
| --- | ---: | ---: | ---: |
| Linux x86_64 | 296.0 MB | 17.0 MB | 1/17 |
| Linux aarch64 | 243.4 MB | 14.9 MB | 1/16 |
| macOS arm64 | 205.5 MB | 14.1 MB | 1/15 |
| macOS x86_64 | 218.8 MB | 16.5 MB | 1/13 |
| Windows x86_64 | 143.4 MB | 15.4 MB | 1/9 |

The BLAST+ archives also hold programs that LOSAT does not provide. On Bioconda (linux-64), the `blast` package is 160.2 MB and the `losat` package is 11.5 MB. LOSAT's one-thread WebAssembly download is 9.5 MB.

## How the sizes were measured

- The 606.9 MB total covers the 20 BLAST+ executables whose programs LOSAT provides. Including `blastn_vdb`, `tblastn_vdb`, `blast_vdb_cmd` and `blast_formatter_vdb`, all 24 executables total 757.5 MB.
- LOSAT's other two programs are `cleanup-blastdb-volumes.py` (a 6 KB script in BLAST+) and `rpsbproc` (distributed separately by NCBI).
- Shared parts and purposes come from functions and data that BLAST+ files export by name, covering 74% to 79% of each program's machine code. In functions counted as the same in `blastp` and `blastn`, 97% of the bytes match at the same place. Purpose groups are ours, by library and name; about 2% of `blastp`'s exported code could not be assigned.
- `losat --install-shims` creates the 22 program names: links to `losat` on Linux and macOS, and copies of `losat.exe` on Windows in v0.2.0.
- Measured on 28 December 2026 with `readelf`, `nm` and `size`.
