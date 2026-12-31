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
- `blocks.fna.zst`: `../db_search/bnqloc_q.fna` compressed by the same CLI with a window of 1 KiB
  (`zstd -3 -q -c --zstd=wlog=10 < ../db_search/bnqloc_q.fna > blocks.fna.zst`): one frame of five
  compressed blocks, as a file of more than 128 KiB has with the usual window. Read whole and cut
  at every byte by `LOSAT/src/blastinput/compressed_push_tests.rs`.
- `cut_blocks.fa.bz2`: 24 records of 40,000 letters each (a 53-letter unit repeated, 1 % of
  the letters changed), compressed by Python 3's `bz2.compress(data, 1)` (libbzip2 1.0.8): one
  stream of ten blocks (level 1), each about 2 KB of the file. `one_block.fa.bz2`: 2 records
  of 3,483 and 4,918 random letters, `bz2.compress(data, 9)`: one stream of one block. Both are
  files of makeblastdb 2.17.0's probes of 2026-12-23 and 2026-12-27
  (`docs/evidence/compressed_input/README.md`); `LOSAT/tests/cli_smoke.rs` reads them whole,
  damaged and cut short.

`mask_nucl.fna.zst` and `prot.faa.zst` are read by the tests in
`LOSAT/src/blastinput/damaged_input_tests.rs`.
