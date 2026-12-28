# Why LOSAT is one small file

LOSAT v0.2.0 is one 42.9 MB executable that holds all of its 22 programs. NCBI BLAST+ 2.17.0 has 20 of them as separate executables of 606.9 MB in all, 14 times as much. Most of the difference has one cause: each BLAST+ executable carries its own copy of the same parts, and LOSAT holds its parts once. LOSAT's code itself is not smaller.

All sizes are of the published Linux x86_64 files unless stated otherwise; 1 MB is 1,000,000 bytes. [How the sizes were measured](#how-the-sizes-were-measured) names what is compared.

## The same parts in 20 files

<img src="images/compact-programs.svg" alt="Bars of the 20 BLAST+ programs, from 21.9 to 36.1 MB each and 606.9 MB in all, and one bar of 42.9 MB for losat with all 22 programs. Every BLAST+ bar is made of the same kinds of parts: BLAST itself, data types and their input and output, a general base, and in most of them network code.">

**One bar for each BLAST+ program, and LOSAT at the same scale.** The colors divide each program's code by purpose. In every program, at least 98.8% of the code examined is also in another of the 20.

If you need only one program, BLAST+ is smaller: `blastp` is 36.1 MB. From the second search program on, LOSAT is smaller.

## Parts in every file, or once

BLAST+ is built on the NCBI C++ Toolkit, a large library that many NCBI programs share. In the published files, each program contains the parts of the library that it uses (static linking). Each file therefore runs without the others, and 20 files hold 20 sets of parts.

LOSAT is a single executable. It runs `blastp` when you call `losat blastp`, or when you call it through a link named `blastp` ([Coming from NCBI BLAST+](from-ncbi-blast.md)). Another program adds only the code that no other program has.

<img src="images/compact-layout.svg" alt="Left, BLAST+: the files blastp (36.1 MB), blastn (36.1 MB) and segmasker (22.4 MB) each hold 14 to 57 KB of their own and a full set of shared parts. Right, LOSAT: one file of 42.9 MB, in which the name chooses the program and one set of parts serves all of them.">

**What each program adds.** On the left, "own" is code that none of the other 19 BLAST+ programs has. On the right, it is the size of the program's module in LOSAT. The two are counted differently, so do not compare them with each other. `segmasker` is 22.4 MB, and only 14 KB of it is its own.

## BLAST+ in one file would be about as small

Functions and data that have the same name, kind and size in several of the 20 programs were counted once. That turns 249.0 MB into 16.6 MB, one fifteenth. If the whole files shrank as much, BLAST+ would take about 40 MB, close to LOSAT's 42.9 MB.

<img src="images/compact-once.svg" alt="Three bars: the 20 BLAST+ files, 607 MB; BLAST+ with every shared part counted once, about 40 MB, an estimate; LOSAT, 42.9 MB.">

**The packing makes the difference, not the programming language.** The middle bar is a calculation. Nobody built such a file.

## One program against LOSAT

LOSAT's executable is larger than any single BLAST+ program. It has 1.8 times the machine code of `blastp`, for two reasons: it holds every program, and it keeps specialized versions of the same function for different kinds of search, which makes searches faster ([Why LOSAT is faster and uses less memory](why-faster.md)). In the search code, 207 functions exist in 1,297 versions, 5.5 MB together.

<img src="images/compact-sections.svg" alt="Contents of blastp and losat in MB: machine code 19.4 and 34.5; constant data 4.5 and 2.6; names of functions and others 6.6 and 2.8; tables for exceptions 4.2 and 1.9; other 1.3 and 1.2.">

**The contents of `blastp` and of `losat`.** LOSAT has more machine code, and less than half of the names and of the tables for exceptions.

LOSAT also leaves out general parts that a BLAST search does not need. About 20% of the code of `blastp` is BLAST itself. Another 42% is data types and their input and output, made to handle whole GenBank records, 22% is a general base, and 15% is network code. LOSAT reads and writes only the formats that its programs need. It has no network code, so searches on NCBI's servers (`-remote`) are not available.

## Downloads

| Release file | BLAST+ 2.17.0 | LOSAT v0.2.0 | LOSAT / BLAST+ |
| --- | ---: | ---: | ---: |
| Linux x86_64 | 296.0 MB | 17.0 MB | 1/17 |
| Linux aarch64 | 243.4 MB | 14.9 MB | 1/16 |
| macOS arm64 | 205.5 MB | 14.1 MB | 1/15 |
| macOS x86_64 | 218.8 MB | 16.5 MB | 1/13 |
| Windows x86_64 | 143.4 MB | 15.4 MB | 1/9 |

The BLAST+ archives also hold programs that LOSAT does not provide. On Bioconda (linux-64), the `blast` package is 160.2 MB and the `losat` package 11.5 MB. LOSAT's WebAssembly file for one thread is a 9.5 MB download.

## How the sizes were measured

- The 606.9 MB are the 20 BLAST+ executables whose programs LOSAT provides. `blastn_vdb`, `tblastn_vdb`, `blast_vdb_cmd` and `blast_formatter_vdb` are left out; with them, the 24 executables are 757.5 MB.
- LOSAT's other two programs are `cleanup-blastdb-volumes.py`, a script of 6 KB in BLAST+, and `rpsbproc`, which NCBI distributes separately.
- The shared parts and the purposes come from the functions and data that the BLAST+ files export by name, 74% to 79% of their machine code. For functions counted as the same in `blastp` and `blastn`, 97% of the bytes are equal. The division by purpose is ours, by library and name; 2% of `blastp` could not be assigned.
- `losat --install-shims` makes the 22 program names. On Linux and macOS they are links and take no space. On Windows, v0.2.0 makes a copy of `losat.exe` for each name.
- Measured on 28 December 2026 with `readelf`, `nm` and `size`.
