<!-- description: See why LOSAT puts its 22 programs in one small executable while NCBI BLAST+ ships 20 of them separately. Compare shared code layouts and download sizes. -->

# Why LOSAT is one small file

LOSAT v0.2.0 puts all 22 of its programs in one 42.9 MB executable. In NCBI's release of BLAST+ 2.17.0, 20 of them are separate executables totaling 606.9 MB, 14 times as much. Most of the gap has one cause: the programs have most of their parts in common, and each of those BLAST+ files holds its own copy of them, while LOSAT holds them once. LOSAT's code itself is not smaller.

All sizes are for the Linux x86_64 release files unless noted (1 MB = 1,000,000 bytes, 1 KB = 1,000 bytes). [How the sizes were measured](#how-the-sizes-were-measured) lists what is compared.

## The same parts in 20 files

<img src="images/compact-programs.svg" alt="Bars of the 20 BLAST+ programs, from 21.9 to 36.1 MB each and 606.9 MB in all, and one bar of 42.9 MB for losat with all 22 programs. Every BLAST+ bar is made of the same kinds of parts: BLAST itself, data types and their input and output, a general base, and in most of them network code.">

**The 20 BLAST+ files and `losat` on one scale.** The colors show how the functions and data listed by name in each BLAST+ program, about 40% of the file, divide by purpose. "Data types" are mainly NCBI's records for sequences, annotations and literature; the "general base" is general-purpose code, for example for text, files and compression. In each of the 20 programs, at least 98.8% of the listed bytes belong to functions and data that another of the 20 also has.

In `blastp`, about 20% of the listed bytes are BLAST itself, 42% data types and their input/output, 22% the general base and 15% network code.

For one program alone, BLAST+ is smaller (`blastp` is 36.1 MB). For any two of the 20, LOSAT is smaller: even `dustmasker` and `blastdb_aliastool`, the two smallest, total 43.9 MB.

## Shared parts in every file, or once

BLAST+ is built on the NCBI C++ Toolkit, NCBI's collection of code for its programs. The programs in NCBI's release archives each hold their own copy of the Toolkit parts they use, so each runs without the others.

In LOSAT, you run `blastp` as `losat blastp` or through a link or file named `blastp` ([Coming from NCBI BLAST+](from-ncbi-blast.md)). The name chooses the program, while one set of shared parts serves all 22. `losat --install-shims` creates the 22 names: links to the one file on Linux and macOS, but copies of `losat.exe` on Windows in v0.2.0, where each name takes the space of the whole file.

<img src="images/compact-layout.svg" alt="Left, BLAST+: the files blastp (36.1 MB), blastn (36.1 MB) and segmasker (22.4 MB) each hold 14 to 57 KB of their own and their own copy of the shared parts. Right, LOSAT: one file of 42.9 MB, in which the name chooses the program and one set of parts serves all of them.">

**BLAST+ repeats shared parts in every file; LOSAT holds them once.** On the left, "own" means listed functions and data that none of the other 19 BLAST+ programs has. The boxes are not to scale.

## An estimate: BLAST+ in one file

Across the 20 files, the listed functions and data total 249.0 MB. Counting items with the same name, kind and size once lowers that to 16.6 MB, one fifteenth. Scaling the 606.9 MB total by that factor gives an estimate of about 40 MB for all 20 in one file, close to LOSAT's 42.9 MB.

<img src="images/compact-once.svg" alt="Three bars: the 20 BLAST+ files, 607 MB; BLAST+ with every shared part counted once, about 40 MB, an estimate; LOSAT, 42.9 MB.">

**Holding the parts once, not the programming language, explains most of the difference.** The dashed bar is an estimate from that calculation; nobody built such a file.

## One program against LOSAT

`losat` has 1.8 times `blastp`'s machine code (the instructions the processor runs). Two of the reasons, not all of them: it holds every program, and it keeps several versions of many functions, made for speed. In its search code, 207 functions exist in 1,297 versions, 5.5 MB together. Each version is made for one combination of settings, such as the size of the lookup table or the processor's instructions, so the steps that a search repeats most need not check those settings.

<img src="images/compact-sections.svg" alt="Contents of blastp and losat in MB: machine code 19.4 and 34.5; constant data 4.5 and 2.6; names of functions and others 6.6 and 2.8; tables for exceptions 4.2 and 1.9; other 1.3 and 1.2.">

**What is inside `blastp` and `losat`.** `losat` has more machine code, but less than half as much space for "names of functions and others" and for "tables for exceptions" (data used to handle errors).

LOSAT reads and writes the formats its programs need. It has no network code, so searches on NCBI's servers (`-remote`) are not available.

## Downloads

| Release file | BLAST+ 2.17.0 | LOSAT v0.2.0 | LOSAT / BLAST+ |
| --- | ---: | ---: | ---: |
| Linux x86_64 | 296.0 MB | 17.0 MB | 1/17 |
| Linux aarch64 | 243.4 MB | 14.9 MB | 1/16 |
| macOS arm64 | 205.5 MB | 14.1 MB | 1/15 |
| macOS x86_64 | 218.8 MB | 16.5 MB | 1/13 |
| Windows x86_64 | 143.4 MB | 15.4 MB | 1/9 |

The table lists the `.tar.gz` archives (`.zip` for LOSAT on Windows). The BLAST+ archives also hold programs that LOSAT does not provide. On Bioconda (linux-64), the `blast` package is 160.2 MB (build 3 of 21 December 2026) and the `losat` package is 11.5 MB. LOSAT's serial WebAssembly (WASI) archive is 9.5 MB ([Platforms and WebAssembly](platforms.md)).

## How the sizes were measured

- The 606.9 MB total covers the 20 BLAST+ executables whose programs LOSAT provides. Including `blastn_vdb`, `tblastn_vdb`, `blast_vdb_cmd` and `blast_formatter_vdb`, all 24 executables total 757.5 MB.
- LOSAT's other two programs are `cleanup-blastdb-volumes.py` (a 6 KB script in BLAST+) and `rpsbproc` (distributed separately by NCBI).
- Shared parts and purposes come from the functions and data listed by name in each BLAST+ file, covering 74% to 79% of its machine code. Purpose groups are ours, by library and name; about 2% of `blastp`'s listed bytes could not be assigned.
- Functions counted as the same were compared byte by byte: 97% of the bytes are equal in `blastp` and `blastn`, and 92% in `blastp` and `segmasker`. The rest is addresses: references to places in the file, which differ from file to file. A second calculation over all code, names and constant data gives 39.5 MB, the same estimate of about 40 MB.
- Measured on 28 December 2026 with `readelf`, `nm` and `size`.
