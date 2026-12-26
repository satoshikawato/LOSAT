# Compressed input fixtures

- `mask_nucl.fna.zst`: `../seqdb/mask_nucl.fna` compressed by the Zstandard CLI v1.5.7
  (`zstd -19 -q -c ../seqdb/mask_nucl.fna > mask_nucl.fna.zst`): one frame of one compressed
  block (Huffman-coded literals and FSE-coded sequences) with its content size and an XXH64
  checksum. LOSAT only decodes zstd, and the tests' own frames
  (`blastinput::compressed::test_data::zstd_frames`) hold raw blocks without a checksum, so this
  is the only input whose intact form reaches the decoder's entropy stages and the checksum
  check of `ZstdFrames`.
- `prot.faa.zst`: `../seqdb/prot.faa` compressed by the same CLI from standard input
  (`zstd -19 -q -c < ../seqdb/prot.faa > prot.faa.zst`), the form that `cat f | zstd` writes: a
  frame without a content size (a Window_Descriptor instead, 8 MiB) and with an XXH64 checksum.

- `blocks.fna.zst`: three records (`>c0` to `>c2`, each 1,500 lines of 80 letters of `ACGT` drawn
  by Python's `random.Random(11)`, 364,512 bytes) compressed by the same CLI from standard input
  (`zstd -3 -c -q`): a frame without a content size (a Window_Descriptor of 2 MiB) and with an
  XXH64 checksum, of three compressed blocks (44,175, 42,479 and 33,094 bytes, whose headers
  start at bytes 6, 44,184 and 86,666). It is cut at and inside those blocks by the tests of a
  zstd file cut short in `LOSAT/src/blastinput/compressed_push_tests.rs`.
- `cut_blocks.fa.bz2`: 24 records of 40,000 letters each (a 53-letter unit repeated, 1 % of
  the letters changed), compressed by Python 3's `bz2.compress(data, 1)` (libbzip2 1.0.8): one
  stream of ten blocks (level 1), each about 2 KB of the file. `one_block.fa.bz2`: 2 records
  of 3,483 and 4,918 random letters, `bz2.compress(data, 9)`: one stream of one block. Both are
  the files of makeblastdb 2.17.0's probes of `.bz2` files cut short (2026-12-23, line RL4, item
  compressed-cut-gz-bz2); the tests cut them where those probes did and read the plain bytes
  from the whole file: `bzip2_files_cut_short_give_what_makeblastdb_reads` in
  `LOSAT/src/blastinput/compressed_push_tests.rs` and
  `makeblastdb_reads_a_bzip2_file_cut_short_as_makeblastdb_does` in `LOSAT/tests/cli_smoke.rs`.

`mask_nucl.fna.zst` and `prot.faa.zst` are read by the tests in
`LOSAT/src/blastinput/damaged_input_tests.rs`.
