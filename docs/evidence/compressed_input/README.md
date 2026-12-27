# Compressed `-in` files: what makeblastdb 2.17.0 reads (probe of 2026-11-04)

Line GZ (`losat-baselines/gzinput-20261103/`), NCBI BLAST+ 2.17.0 (the local oracle, `$NCBI_BIN`),
two one-record FASTA files `a.fa` (37 bases) and `b.fa` (32 bases). Only the lines that matter are
quoted; the runs are reproducible with the commands shown.

```text
$ gzip -kc a.fa > a.fa.gz; gzip -kc b.fa > b.fa.gz; cat a.fa.gz b.fa.gz > ab.fa.gz
$ makeblastdb -in ab.fa.gz -dbtype nucl -out db_gz     # exit 0
Adding sequences from FASTA; added 2 sequences in 0.000401974 seconds.
$ blastdbcmd -db db_gz -info | grep sequences
        2 sequences; 69 total bases

$ bzip2 -kc a.fa > a.fa.bz2; bzip2 -kc b.fa > b.fa.bz2; cat a.fa.bz2 b.fa.bz2 > ab.fa.bz2
$ makeblastdb -in ab.fa.bz2 -dbtype nucl -out db_bz2   # exit 0, no warning
Adding sequences from FASTA; added 1 sequences in 0.00503087 seconds.
$ blastdbcmd -db db_bz2 -info | grep sequences
        1 sequences; 37 total bases

$ zstd -q a.fa -o a.fa.zst; zstd -q b.fa -o b.fa.zst; cat a.fa.zst b.fa.zst > ab.fa.zst
$ makeblastdb -in ab.fa.zst -dbtype nucl -out db_zst   # exit 0, no warning
Adding sequences from FASTA; added 1 sequences in 0.000159025 seconds.
$ blastdbcmd -db db_zst -info | grep sequences
        1 sequences; 37 total bases
```

The second bzip2 stream and the second zstd frame are lost silently (`PD-LOSAT-NCBI-DEFECTS`,
makeblastdb exception 7). `losat makeblastdb` reads every stream and frame: 2 sequences for all
three files, the files of `db_parts.*` equal to those of the plain input
(`LOSAT/tests/cli_smoke.rs`, `makeblastdb_reads_compressed_inputs_as_makeblastdb_does`).

Text under a compressed name (`cp a.fa text.fa.bz2`; the same for `.zst` and `.gz`): makeblastdb
warns twice (`CBZip2Decompressor::Process ... 'Magic' leading bytes are missed`,
`CZstdDecompressor::Process ... Unknown frame descriptor`, `CZipDecompressor::Process ... data
error`), says the file does NOT appear to be FASTA (processing anyway), and ends with
`BLAST failed to write output`, exit 6. The NCBI search programs read `a.fa.gz`, `a.fa.bz2` and
`a.fa.zst` as text: `BLAST query error: CFastaReader: Near line 1, there's a line that doesn't look
like plausible data, but it's not marked as defline or comment.`, exit 1.

## Files cut short (probe of 2026-12-23)

Line RL4, item compressed-cut-gz-bz2 (`losat-baselines/release-v020-20261025/work/v021/compressed-cut-gz-bz2/probe/`:
`gen.py` writes the inputs, `run.sh` runs makeblastdb 2.17.0 on each, `cmp.py` compares its database
with makeblastdb's on the plain prefix). Inputs: random FASTA (30 records of 8,000 to 30,000 bases,
`bz2.compress(.., 1)`: six blocks of about 27 KB of the file each), low-entropy FASTA
(`LOSAT/tests/compressed/cut_blocks.fa.bz2`: ten blocks of about 2 KB, 98 KB of output each), one
small block (`one_block.fa.bz2`), a whole stream followed by a second one, and gzip files
(Python's `gzip.compress(.., 6, mtime=0)`) of the random FASTA, of the first stream's data followed
by that (two members) and of a tiny text; each cut at a stream's or block's header, inside a block,
at the byte that holds a block's last symbol (its end-of-block code) and one byte after it, inside
the trailer.

`.bz2`: makeblastdb builds the database of the bytes its libbzip2 gave out before the end of the
file, exit status 0, or says `No sequences added`, exit status 1, where none came; in all 29 cases
it does what it does with the plain prefix of that length (the same `.nsq` and `.nhr`, or no
database in both).

| File ends | makeblastdb builds |
| :-- | :-- |
| inside the stream's header (2 or 4 bytes), in the first block's header or inside the first block | no bytes: `No sequences added`, exit status 1 |
| at the byte that holds a block's last symbol | the blocks before it, and of that block only what the room of the 16 KiB call that took the byte held: `cut_blocks.fa.bz2` cut after 2,032 bytes (block 1) gives 16,384, after 4,024 (block 2) 98,299, after 19,783 (block 10) 883,520 |
| one byte or more after it, or inside a later block | every block whose last symbol lies before the end: `cut_blocks.fa.bz2` cut inside block 5 gives 392,614 bytes (blocks 1 to 4) |
| at the byte of the last symbol of a block that fits in one call | the whole block (`one_block.fa.bz2`: 8,415 bytes) |
| inside the stream's 10-byte trailer | the whole data (the stream's CRC is not checked) |
| after a whole first stream, anywhere in the second | the first stream only (18,168 bytes): makeblastdb reads one stream (exception 7) |

LOSAT before the change refused all 28 files cut short (`is named .bz2 but is not bzip2 data
(decompression not finished but EOF reached)`, exit status 1). It now reads them as makeblastdb
does, in makeblastdb's 16 KiB reads and calls of the decoder (`NcbiReads`, `Bzip2Streams` in
`LOSAT/src/blastinput/compressed.rs`), and reads a later stream by the same rule from the
stream's own start (exception 7; from the last three files 18,168 + 99,165, 18,168 + 16,384 and
18,168 bytes). The rule depends on
makeblastdb's buffer sizes, not on the decoder's: libbz2-rs-sys driven in makeblastdb's calls gives
makeblastdb's count in all 29 cases.

`.gz`: makeblastdb builds the whole data from a file that lacks only trailer bytes, and refuses a
file cut in a member's header, right after it or inside its deflate data (`BLAST failed to write
output`, exit status 6, after the decompressor's warning), but in one case, where the data ends
there without an error: the last member, from the first byte of its header to the end of the file,
is shorter than 4 KiB, and at least one byte of it after the header is inflated, with no error and
no byte out (a file of fewer than 10 bytes, too short for any header, is inflated from its first
byte as a zlib stream). makeblastdb's `CZipDecompressor` keeps a rest under 4 KiB for the header
check until the end of the file (`c++/src/util/compress/api/zlib.cpp:1412-1430`), and its `Finish`
inflates it in one `Process` whose lack of output ends the data (`:1607-1630`). The members before
it are then read (a whole member, then a header and 1 deflate byte: exit status 0 in both, the first
member's database); with none before it, makeblastdb says `No sequences added`, exit status 1 (the
tiny file of a header and 1 deflate byte; a file of 1 byte). A header alone fails (no deflate byte
to inflate), and so do a header and 2 deflate bytes (they inflate to a byte) and a file of 4,096
bytes, a long header (`FNAME`) and 1 deflate byte (4,095 bytes: `No sequences added`). LOSAT already
read the 12 files so (`GzipMembers`, whose `end_of_input` ends the data by the same test): the same
databases, the same refusals with exit status 1 (`PD-LOSAT-DATABASE-SEARCH`, `-input_type`); and so
the 9 files of the probes of 2026-12-25
(`losat-baselines/release-v020-20261025/work/v021/compressed-cut-gz-bz2/rv3/gzprobe/` and
`fix2/gzprobe/`).

## Damaged files: the format test's warning (probe of 2026-12-27)

Line RL4, item compressed-cut-gz-bz2 (`losat-baselines/release-v020-20261025/work/v021/compressed-cut-gz-bz2/b9_damaged/`:
`gen.py`, `gen_b10.py`, `gen_b10b.py` and `gen_zw.py` write the 38 inputs of `in/`; `ncbi.txt` has
makeblastdb 2.17.0's exit status and whether it warned, `o/` its output). Damaged, not cut short:
makeblastdb refuses every one (`BLAST failed to write output`, exit status 6; LOSAT in its own words,
exit status 1). `Input file x does NOT appear to be FASTA (processing anyway)` comes before that
where the format test (`CFormatGuess`, which asks for 8,096 bytes) meets the fault:

| File | Fault | Warning |
| :-- | :-- | :-- |
| `.bz2`, one block of 8,415 bytes (`one_block.fa.bz2`) | the block's CRC | yes |
| `.bz2`, blocks of 98 KB (`cut_blocks.fa.bz2`) | the first block's magic number | yes |
| the same | the first block's CRC, met after 98,146 bytes | no |
| `.bz2`, a block of 3,000 or 5,000 bytes, then one of 3,000 or 9,000, all in the file's first 16 KiB and in 16 KiB of output | the second block's CRC | yes |
| `.bz2`, a block of 5,000 bytes, then one of 15,000; one of 17,000, then one of 5,000 | the second block's CRC, met after 16 KiB of output | no |
| `.bz2`, a block of 5,000 bytes, then one of 90,000 | inside the second block, 16,500, 20,000 or 30,000 bytes into the file | yes |
| `.gz`, deflated | an invalid block after 20, 33, 5,000, 8,096 or 12,000 bytes | yes |
| the same | after 16,384, 16,385, 20,000 or 70,000 bytes | no |
| `.gz`, one stored block | an invalid block after 8,000, 12,000 or 16,000 bytes | yes |
| the same | after 16,384 or 20,000 bytes | no |
| `.gz` of fewer than 4 KiB that inflates to 8,096 to 16,383 bytes | cut short in its deflate data, or an invalid block or a member cut short after the whole first member | yes |
| the same, inflating to 26,638 or 30,000 bytes | the same | no |
| `.gz` of 4,096 bytes or more (4,096, 4,200, 12,464) | cut short in its deflate data | no |
| `.zst`, raw blocks, window 2 MiB or 1 KiB | a block of the reserved type after 20, 33, 5,000, 8,096 or 12,000 bytes (1 KiB: 20, 5,000 or 12,000) | yes |
| the same | after 16,384, 16,385, 20,000 or 70,000 bytes (1 KiB: 16,384 or 20,000) | no |

The three rows before the `.zst` rows (some of their files cut short, not damaged) and the `.bz2`
files damaged after their first stream, below, are 23 more files of the same day (`rv8/p/` beside
`b9_damaged/`: `gen.py`, `gen2.py`, `ncbi_p.txt`, `ncbi_p2.txt`).

So the test sees no byte at all where one of the calls of the decompressor that it makes fails (16 KiB
of the file, 16 KiB of output each; a `.gz` file's first 4 KiB in a call of their own; at the end of
the file, where a `.gz` file's last member of fewer than 4 KiB is inflated, one read goes on over as
many calls as give bytes and have room, `streambuf.cpp:265-309`), also where the calls before gave
some: the failing call throws out of `istream::read`
(`c++/src/util/compress/api/streambuf.cpp:377-441`), whose `gcount()` is then 0
(`c++/src/util/format_guess.cpp:650-657`). LOSAT kept the bytes before the fault and gave no warning
for most of the `.gz` and `.bz2` files above. Its test now makes the same calls
(`CompressedInput::appears_fasta` in `LOSAT/src/writedb/makeblastdb.rs`) and warns for the same
`.gz` and `.bz2` files.

A `.bz2` file differs where its first stream gives fewer than 8,096 bytes and what follows it is
damaged or no bzip2 data within the calls that the test makes (a short later stream with a wrong
CRC, 40 bytes of text, 512 zero bytes; not a fault far into a long later stream): makeblastdb does not read it (exception 7), warns of nothing and builds the first stream's database,
exit status 0; LOSAT reads every stream, refuses the file as before, and now warns before that, since
its test meets the fault.

`.zst` is unchanged and still differs in both directions, since LOSAT's zstd decoder does not give its
bytes in libzstd's calls: with the 2 MiB window LOSAT also warns after 16,384 to 70,000 bytes, where
makeblastdb does not, and with the 1 KiB window it gives no warning after 5,000 and 12,000 bytes,
where makeblastdb does. The build is refused in both.
